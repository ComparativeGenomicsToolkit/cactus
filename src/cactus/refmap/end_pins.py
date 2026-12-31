#!/usr/bin/env python3

"""
End pins for a pangenome alignment: the contig ends that are exact copies of an end of a reference contig are aligned
to it as constraints, so that their paths begin (or end) on the very nodes the reference's does.

This is for input that was cut up before the alignment: the assemblies are cut at anchors, sequences that every
haplotype shares exactly, each piece of the genome is aligned on its own, and the graphs are put back together.  If
every haplotype's piece starts with the left anchor and ends with the right one, and those ends are aligned to each
other, each graph starts and ends on one stretch of nodes that all its paths share, and two neighbours are joined
there.  Nothing but the pin makes that so: minigraph's mappings can stop short of a contig's end, a mapping that
reaches it can be filtered, and caf can melt the short chain an end makes.  Per alignment job, just before
cactus_consolidated:

1. Every end of every contig of the reference event is a candidate, read from the end inward (the 3' end on the
   reverse strand).  Its seed is its first min_length bp.  An end is passed over if its contig is under
   2 * min_length bp, if its seed has an N or is a repeat of a unit of at most half its length (a microsatellite, a
   perfect telomere), if it is a telomere (telomere_end(): its seed needn't be a perfect repeat, as at 19 of CHM13's
   48 chromosome ends, and other telomeres start with the same 20bp by chance), if another reference end has the same
   seed, or if it is one of skip_ends (the ends that the telomere anchors took).
2. A contig end of any other genome is pinned to the reference end whose seed it starts with, read the same way: so
   a contig is pinned whichever strand it is on, its 5' end to a reference 3' end if it is reversed.  The pin is the
   longest stretch from the end inward that is the same in both, up to max_length, up to half of either contig (the
   pins of a contig's two ends can't overlap) and up to the first N.  It covers the whole anchor, whatever its length,
   and whatever else the two share behind it.
3. Not pinned: an end in skip_ends; the two ends of a contig that both match one reference end; and the ends of
   two contigs of one genome that match the same reference end (the anchor is not single copy there: the alignment
   is left to place them).
4. Each reference end with a pin gets a target, id=<minigraph event>|pin_<reference contig>_5p or _3p, added to the
   minigraph genome: the reference's own sequence there, on its forward strand, as long as the longest pin (a _sub_
   in the name is written _sub-, as for the telomere targets).  The reference end and each pinned end are aligned to
   it, all matches, on one PAF line each, tagged ct:i:1: a constraint for cactus_consolidated, annealed without a
   filter and again after the last melting, so that it is kept whatever chain it ends up in.  The other PAF lines
   are left as they are: they pair the same bases, and bring the minigraph's own segment into the block.

Contig ends that match no reference end (a contig that breaks inside the piece, a chromosome end) are left alone, so
input that was not cut at anchors has next to nothing to pin: of the 38,453 contigs of 463 HPRC assemblies, against
CHM13, the 230 whole mitochondria that start or end at the same base as its own.  That takes passing over every
reference telomere, not just the ones with a perfect repeat for a seed: the other 19 match 536 more contigs by their
telomeres alone.  The telomere anchors would take those ends before the pins do, but the PAF filter (below) runs
before either, and would take the contigs for pieces.

A pin joins a contig's end to the reference's over what the two share exactly, which stops at the first difference:
the rest of the contig's end still has to be mapped.  Where a cut falls a few kb from a rearrangement, minigraph's
graph chaining loses the alignment of the stretch between the two (a flank that chains to the piece's other flank
across the rearrangement is discarded as secondary to it, and one whose link to its neighbour costs more than it
scores is dropped), and nothing later can align it.  So with end pins on, the contigs are mapped with minigraph's
gc-rescue option, which keeps such a stretch: it is in the config's minigraphMapOptions, and added to a config's that
lack it (end_pin_map_options()).

What it keeps is a short mapping block, as are the blocks of a piece on either side of a rearrangement inside it, and
the PAF filter drops every block under minGAFBlockLength (250 kb) of a contig longer than that, unless its record is
at least minShortGAFBlockIdentity (98.5%) identical: it would take the contig's ends back out, and the whole contig if
none of its blocks is kept.  So the contigs that get a pin have
a minimum block length of their own (endPinMinGAFBlockLength, 0: pinned_block_length()), and the filter finds them
before the alignment with pinned_contigs().  A contig without a pin is filtered as ever, so input that was not cut
is: the pin, not the option, says that a contig is a piece.

Copyright (C) 2026 by Glenn Hickey

Released under the MIT license, see LICENSE.txt
"""

import collections
import logging
import os
import time
import zlib

from cactus.refmap.telomere_anchors import (CONSTRAINT_TAG, DEFAULT_MOTIFS, WINDOW, fasta_ends, fasta_names, make_motif,
                                            process_pool, reverse_complement, telomere_fraction, write_minigraph_fasta)

logger = logging.getLogger(__name__)

PIN_MAPQ = 60
ENDS = ('5p', '3p')
# the minigraph mapping option that goes with end pins
RESCUE_OPTION = '--gc-rescue'

# why a reference end made no target, and why a contig end that matches one was not pinned, in the log's order
REFERENCE_REASONS = ['short_contig', 'n_in_seed', 'low_complexity', 'telomere', 'shared_seed', 'telomere_anchored',
                     'no_pins']
REASONS = ['telomere_anchored', 'both_ends_match', 'two_contigs_match']

# what pin_ends() returns per pinned contig end (the reference's included)
PIN_KEYS = ['event', 'contig', 'end', 'length', 'reference_contig', 'reference_end', 'pin_bp', 'strand', 'q_start',
            'q_end', 'target', 'target_length', 't_start', 't_end']


def inward(head, tail):
    """ a contig's ends read from the end inward, upper case, given its first and last bases (bytes): its 5' end as
    it is and its 3' end reverse complemented, by ENDS """
    return {'5p': head.decode('latin-1').upper(), '3p': reverse_complement(tail.decode('latin-1').upper())}


def low_complexity(seed):
    """ whether seed is a repeat of a unit of at most half its length (its last copy may be partial) """
    return any(seed[p:] == seed[:-p] for p in range(1, len(seed) // 2 + 1))


def telomere_end(s, min_length, motifs=DEFAULT_MOTIFS):
    """ whether contig end s, read from the end inward, starts with the telomere repeat of any of motifs (G strand
    units), perfect or not: at least half of its seed (its first min_length bp, or WINDOW if that is less) is in k-mers
    of the unit, in any phase, and at least half of its first WINDOW bp in whole units.  It takes both: an anchor can
    lie right next to a telomere, and a seed is short enough to have some of the k-mers by chance """
    window = s[:WINDOW]
    seed = window[:min_length]
    for motif in map(make_motif, motifs):
        if telomere_fraction(window, motif) < 0.5:
            continue
        k = max(5, min(motif.p - 1, 6))   # as make_motif()'s edge k-mers, less the variants that aren't k bp long
        cycle = motif.unit * (k // motif.p + 2)
        covered = set()
        for i in range(len(seed) - k + 1):
            if seed[i:i + k] in cycle:
                covered.update(range(i, i + k))
        if 2 * len(covered) >= len(seed):
            return True
    return False


def shared_prefix(a, b, limit):
    """ bp that a and b share from their starts, up to limit """
    limit = min(limit, len(a), len(b))
    if a[:limit] == b[:limit]:
        return limit
    lo, hi = 0, limit   # a[:lo] == b[:lo] and a[:hi] != b[:hi]
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if a[:mid] == b[:mid]:
            lo = mid
        else:
            hi = mid
    return lo


def reference_ends(contigs, min_length, max_length, skip_ends=(), motifs=DEFAULT_MOTIFS):
    """ the reference's contig ends that can be pinned to, given its contigs as fasta_ends() gives them with
    n >= max_length.  Returns (seeds, reads, reasons): seeds maps a seed to its end, (contig, end); reads maps an end
    to its sequence read inward, as far as a pin may go (max_length, half the contig, the first N); reasons counts
    the ends passed over, by REFERENCE_REASONS.  motifs: the telomere motifs (telomere_end()) """
    reasons = collections.Counter()
    by_seed = collections.defaultdict(list)
    reads = {}
    for name, length, head, tail in contigs:
        cap = min(max_length, length // 2)
        for end, s in inward(head, tail).items():
            s = s[:cap]
            n = s.find('N')
            s = s if n < 0 else s[:n]
            if cap < min_length:
                reasons['short_contig'] += 1
            elif len(s) < min_length:
                reasons['n_in_seed'] += 1
            elif low_complexity(s[:min_length]):
                reasons['low_complexity'] += 1
            elif (name, end) in skip_ends:
                reasons['telomere_anchored'] += 1
            elif telomere_end(s, min_length, motifs):
                reasons['telomere'] += 1
            else:
                by_seed[s[:min_length]].append((name, end))
                reads[name, end] = s
    seeds = {}
    for seed, ends in by_seed.items():
        if len(ends) > 1:
            reasons['shared_seed'] += len(ends)
            for key in ends:
                del reads[key]
        else:
            seeds[seed] = ends[0]
    return seeds, reads, reasons


def scan_genome(event, path, min_length, max_length, seeds, reads):
    """ (event, n_contigs, matches, error) for one genome's fasta: matches holds (contig, length, end, reference end,
    pin bp) per contig end that starts, read inward, with the seed of a reference end (see reference_ends()).  A
    fasta that can't be read gives (event, 0, [], the error) """
    matches = []
    n_contigs = 0
    try:
        for name, length, head, tail in fasta_ends(path, max_length):
            n_contigs += 1
            cap = min(max_length, length // 2)
            if cap < min_length:
                continue
            for end, s in inward(head, tail).items():
                key = seeds.get(s[:min_length])
                if key is not None:
                    matches.append((name, length, end, key, shared_prefix(s, reads[key], cap)))
    except (OSError, EOFError, zlib.error) as e:
        return event, 0, [], '{}: {}'.format(path, e)
    return event, n_contigs, matches, None


def target_name(minigraph_event, ref_contig, end):
    """ the name of the target of reference contig ref_contig's end (5p or 3p); a _sub_ in pin_<ref_contig> is written
    _sub-, so that hal2vg doesn't read the target as a subpath """
    return 'id={}|{}_{}'.format(minigraph_event, ('pin_' + ref_contig).replace('_sub_', '_sub-'), end)


def pin_line(d):
    """ the PAF line that pins contig end d (a dict of PIN_KEYS, but for the coordinates) to its target; fills in d's
    strand and coordinates.  The target is the reference's forward strand: its 5p target starts at the reference's
    end, and its 3p target ends there """
    L, T = d['pin_bp'], d['target_length']
    d['q_start'], d['q_end'] = (0, L) if d['end'] == '5p' else (d['length'] - L, d['length'])
    d['t_start'], d['t_end'] = (0, L) if d['reference_end'] == '5p' else (T - L, T)
    d['strand'] = '+' if d['end'] == d['reference_end'] else '-'
    fields = [d['contig'], d['length'], d['q_start'], d['q_end'], d['strand'], d['target'], T, d['t_start'],
              d['t_end'], L, L, PIN_MAPQ, 'cg:Z:{}='.format(L), 'gi:f:1.0000', 'rc:Z:' + d['reference_contig'],
              'tp:A:P', CONSTRAINT_TAG]
    return '\t'.join(map(str, fields)) + '\n'


def find_pins(log_name, fasta_paths, reference, minigraph_event, min_length, max_length, skip_ends, threads,
              motifs=DEFAULT_MOTIFS):
    """ which contig ends pin to which reference ends, for pin_ends() and pinned_contigs(), whose arguments these are
    (log_name names the caller in the log; skip_ends is a set).  Returns None if the reference's fasta can't be read
    (it is logged), otherwise (pinned, reads, ref_length, n_contigs, genomes, ref_reasons, reasons): pinned maps a
    reference end, (contig, end), to its pins, each a dict of event, contig, end, length and pin_bp; reads is
    reference_ends()'s; ref_length maps a reference contig to its length; n_contigs counts the contigs of genomes, the
    events scanned; ref_reasons and reasons count the reference ends without a pin and the matching ends not pinned,
    by REFERENCE_REASONS and REASONS """
    try:
        ref_contigs = list(fasta_ends(fasta_paths[reference], max_length))
    except (OSError, EOFError, zlib.error) as e:
        logger.warning('{}: {}: {}; nothing pinned'.format(log_name, fasta_paths[reference], e))
        return None
    seeds, reads, ref_reasons = reference_ends(ref_contigs, min_length, max_length, skip_ends, motifs)
    ref_length = {name: length for name, length, _, _ in ref_contigs}

    # the other genomes' ends that start with a reference end's seed
    genomes = sorted(event for event in fasta_paths if event not in (minigraph_event, reference))
    matches = []   # (event, contig, length, end, reference end, pin bp)
    n_contigs = 0
    if seeds:
        input_bytes = sum(os.path.getsize(fasta_paths[e]) for e in genomes if os.path.isfile(fasta_paths[e]))
        with process_pool(threads, len(genomes), input_bytes) as pool:
            scans = [pool.submit(scan_genome, event, fasta_paths[event], min_length, max_length, seeds, reads)
                     for event in genomes]
            for scan in scans:
                event, n, found, error = scan.result()
                if error is not None:
                    logger.warning('{}: {}; its contigs are not pinned'.format(log_name, error))
                n_contigs += n
                matches += [(event,) + m for m in found]

    # which of them to pin
    reasons = collections.Counter()
    per_contig = collections.Counter((contig, key) for _, contig, _, _, key, _ in matches)
    per_genome = collections.defaultdict(set)   # (event, reference end) -> its contigs that match it
    for event, contig, _, _, key, _ in matches:
        per_genome[event, key].add(contig)
    pinned = collections.defaultdict(list)   # reference end -> its pins
    for event, contig, length, end, key, bp in matches:
        if (contig, end) in skip_ends:
            reasons['telomere_anchored'] += 1
        elif per_contig[contig, key] > 1:
            reasons['both_ends_match'] += 1
        elif len(per_genome[event, key]) > 1:
            reasons['two_contigs_match'] += 1
        else:
            pinned[key].append(dict(event=event, contig=contig, end=end, length=length, pin_bp=bp))
    ref_reasons['no_pins'] = len(reads) - len(pinned)

    return pinned, reads, ref_length, n_contigs, genomes, ref_reasons, reasons


def pin_ends(label, fasta_paths, out_paf_path, out_minigraph_path, reference, minigraph_event='_MINIGRAPH_',
             min_length=20, max_length=10000, skip_ends=(), threads=1, motifs=DEFAULT_MOTIFS):
    """ pin the contig ends that are exact copies of an end of a contig of event reference to targets
    pin_<reference contig>_5p and pin_<reference contig>_3p of the minigraph genome (see the top of this file).
    label names the job in the log, if not None.  fasta_paths maps each event, minigraph_event and reference
    included, to its fasta, plain or gzipped, whose headers are the PAF's names (id=<event>|<contig>).  An end pins
    with at least min_length bp, and at most max_length.  skip_ends: (contig, end) pairs, end being 5p or 3p, that
    are neither pinned nor pinned to.  motifs: the telomere motifs (G strand units) whose arrays at a reference end
    are not pinned to either.  If anything is pinned, writes out_paf_path, one PAF line (tagged ct:i:1) per
    pinned end and per reference end they are pinned to, and out_minigraph_path, the minigraph fasta (plain) with
    the targets appended; otherwise it writes neither.  The fastas are scanned by up to threads processes (fewer for
    small inputs; spawned, so a script that calls this with threads > 1 needs the usual if __name__ == '__main__'
    guard).  Returns a dict of PIN_KEYS per line, in the lines' order """
    start_time = time.time()
    log_name = 'end pins' if label is None else 'end pins for {}'.format(label)
    if min_length < 1 or max_length < min_length:
        raise ValueError('end pins need 1 <= min_length <= max_length, not {} and {}'.format(min_length, max_length))
    if reference not in fasta_paths or reference == minigraph_event:
        logger.warning('{}: no reference genome ({}); nothing pinned'.format(log_name, reference))
        return []
    skip_ends = set(skip_ends)
    mg_path = fasta_paths[minigraph_event]
    target_prefix = target_name(minigraph_event, '', '')[:-1]   # that every target's name starts with
    existing = [name for name in fasta_names(mg_path) if name.startswith(target_prefix)]
    if existing:
        logger.warning('{}: the minigraph fasta already has {} targets, such as {}; nothing pinned'.format(
            log_name, len(existing), min(existing)))
        return []

    found = find_pins(log_name, fasta_paths, reference, minigraph_event, min_length, max_length, skip_ends, threads,
                      motifs)
    if found is None:
        return []
    pinned, reads, ref_length, n_contigs, genomes, ref_reasons, reasons = found

    # a target per reference end with pins, the reference's own line first
    reference_prefix = 'id={}|'.format(reference)
    pins, targets = [], []
    for key in sorted(pinned):
        name, end = key
        T = max(d['pin_bp'] for d in pinned[key])
        ref_contig = name[len(reference_prefix):] if name.startswith(reference_prefix) else name
        target = target_name(minigraph_event, ref_contig, end)
        read = reads[key][:T]
        targets.append((target, read if end == '5p' else reverse_complement(read)))
        own = dict(event=reference, contig=name, end=end, length=ref_length[name], pin_bp=T)
        for d in [own] + sorted(pinned[key], key=lambda d: (d['event'], d['contig'], d['end'])):
            d.update(reference_contig=ref_contig, reference_end=end, target=target, target_length=T)
            pins.append(d)

    if pins:
        with open(out_paf_path, 'w', encoding='utf-8', errors='surrogateescape') as out:
            for d in pins:
                out.write(pin_line(d))
        write_minigraph_fasta(mg_path, out_minigraph_path, targets)

    def counts(counter, order):
        return ', '.join('{} {}'.format(r, counter[r]) for r in order if counter[r]) or 'none'
    if reasons['two_contigs_match']:
        logger.warning('{}: {} contig ends are not pinned, as another contig of their genome matches the same '
                       'reference end'.format(log_name, reasons['two_contigs_match']))
    logger.info('{}: {} contigs in {} genomes; {}; reference ends without a target: {}; matching ends not pinned: '
                '{}; {:.1f}s'.format(log_name, n_contigs, len(genomes), pin_summary(pins),
                                     counts(ref_reasons, REFERENCE_REASONS), counts(reasons, REASONS),
                                     time.time() - start_time))
    return [{k: d[k] for k in PIN_KEYS} for d in pins]


def pinned_contigs(fasta_paths, reference, minigraph_event='_MINIGRAPH_', min_length=20, max_length=10000, threads=1,
                   motifs=DEFAULT_MOTIFS):
    """ the contigs with an end that pin_ends() pins, as a set of (event, contig), given its fastas (the minigraph
    genome's is not needed, nor read) and lengths.  This is what can be said before the alignment: without skip_ends,
    so with any end that the telomere anchors go on to take and that starts with something other than telomere.
    The reference's own contigs are not in it """
    if min_length < 1 or max_length < min_length:
        raise ValueError('end pins need 1 <= min_length <= max_length, not {} and {}'.format(min_length, max_length))
    if reference not in fasta_paths or reference == minigraph_event:
        return set()
    found = find_pins('end pins', fasta_paths, reference, minigraph_event, min_length, max_length, set(), threads,
                      motifs)
    if found is None:
        return set()
    return {(d['event'], d['contig']) for pins in found[0].values() for d in pins}


def pinned_block_length(graphmap_node):
    """ The minimum mapping block length of the contigs that get a pin, or None if it is that of every other contig.

    With endPins on in the config's <graphmap> node, it is endPinMinGAFBlockLength (0 unless given) wherever that is
    less than minGAFBlockLength: the PAF filter then keeps a pinned contig's mapping blocks from that length on, and
    has to find the pinned contigs (pinned_contigs()).  With endPins off, or with nothing to gain (minGAFBlockLength
    is no higher: it is 0 for a split against a reference-only graph), it is None, and the filter is as it ever was.
    """
    from cactus.shared.common import getOptionalAttrib
    if not getOptionalAttrib(graphmap_node, 'endPins', typeFn=bool, default=False):
        return None
    min_block = getOptionalAttrib(graphmap_node, 'minGAFBlockLength', typeFn=int, default=0)
    pin_block = getOptionalAttrib(graphmap_node, 'endPinMinGAFBlockLength', typeFn=int, default=0)
    return pin_block if pin_block < min_block else None


def end_pin_map_options(graphmap_node, map_options=()):
    """ The options that end pins add to minigraph's mapping options (map_options: those it has already, as a list).

    With endPins on in the config's <graphmap> node, and endPinRescue not turned off, that is RESCUE_OPTION, unless it
    is there already, as it is in the config's own minigraphMapOptions: minigraph then keeps the alignments that its
    graph chaining otherwise loses although they overlap no other alignment of the contig, such as the flank between a
    cut and a rearrangement a few kb from it.  So the pins get it whatever a config's mapping options are.  It takes
    the minigraph that cactus builds (build-tools/downloadPangenomeTools): an older one exits on the option.
    """
    from cactus.shared.common import getOptionalAttrib
    if not getOptionalAttrib(graphmap_node, 'endPins', typeFn=bool, default=False):
        return []
    if not getOptionalAttrib(graphmap_node, 'endPinRescue', typeFn=bool, default=True):
        return []
    return [] if RESCUE_OPTION in map_options else [RESCUE_OPTION]


def pin_summary(pins):
    """ a line for the log about pin_ends()'s pins """
    targets = {d['target']: d['target_length'] for d in pins}
    if not targets:
        return 'no end pins'
    lengths = sorted(targets.values())
    return '{} contig ends pinned to {} reference end{} over {}bp'.format(
        len(pins) - len(targets), len(targets), '' if len(targets) == 1 else 's',
        lengths[0] if lengths[0] == lengths[-1] else '{}-{}'.format(lengths[0], lengths[-1]))
