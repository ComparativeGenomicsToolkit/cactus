#!/usr/bin/env python3

"""
cactus-phast helpers for chunking a MAF (.maf / .maf.gz / .taf / .taf.gz)
into reference-coordinate chunks using a taffy index (.tai).

The Toil job functions here read options.refGenome and options.chunkCores off
the cactus-phast options namespace, so they're not standalone-reusable without
passing a compatible options object. The pure helpers (parse_bed_ranges,
_slice_region, plan_chunks, plan_chunks_in_regions) take plain arguments;
parse_bed_ranges in particular is also imported by cactus-hal2maf so the two
tools interpret --bedRanges identically.

The model:
  - A single sequential job builds a .tai if the user didn't supply one.
  - A planning step turns the reference-genome sequence lengths into a flat
    list of chunk specs (contig, start, end), each at most chunk_size bp on
    a single contig.
  - A single multi-core 'chunker' job localizes the source MAF once, runs
    one `taffy view -m -r contig:start-end -c -o chunk.maf.gz` per chunk
    via GNU parallel, and writes each chunk to the Toil file store.
  - Downstream stages take a chunk file ID (or a small list of consecutive
    chunk file IDs for joint 4d-site extraction) and run a linear, single-
    process pipeline against it. No further parallel orchestration needed.
"""

import os
import shlex

from toil.realtimeLogger import RealtimeLogger

from cactus.shared.common import cactus_call
from cactus.shared.common import hal_stats_command, is_hal_format3


# One sequential taffy pass over a MAF, as seconds plus seconds per GB.  Fitted to the 94
# taffy index and taffy coverage jobs of the VGP 577-way MAF export, whose MAFs ran from 4.5 to
# 351 GB and whose runtimes ran from 16 minutes to 19 hours.  The intercept is what makes this
# work: cost per GB is far higher on a small MAF (169 s/GB at the median against 608 at the
# worst), so a slope-only model tuned to cover the small ones asks three times too much of the
# big ones.  These values leave every one of the 94 inside its request once cactus_walltime()'s
# factor is applied.  taffy view gets the same treatment -- it is the same single pass.
TAFFY_SECS_BASE = 3000
TAFFY_SECS_PER_GB = 200

# Smallest MAF in that fit.  Below it the intercept is pure extrapolation and would hand an
# evolver-sized test MAF the better part of an hour, so it is tapered to zero.
TAFFY_RAMP_GB = 4.5


def taffy_walltime_secs(maf_bytes):
    """ estimated seconds for one sequential taffy pass (index, coverage, view) over a MAF """
    maf_gb = maf_bytes / 1e9
    ramp = min(1.0, maf_gb / TAFFY_RAMP_GB) if TAFFY_RAMP_GB > 0 else 1.0
    return TAFFY_SECS_BASE * ramp + TAFFY_SECS_PER_GB * maf_gb

# The .tai index and .cov.tsv that taffy writes beside a MAF are small next to the MAF itself:
# the largest coverage table of that export was 560 MB against a 386 GB MAF.  Jobs that only
# move one of those get a size in this proportion rather than the MAF's own.
TAFFY_SIDE_OUTPUT_FRACTION = 0.01


# cactus-phast and cactus-maf2bigmaf keep one row per genome per block with mafDuplicateFilter, which
# drops whole rows.  That is what they want of a genome's paralogous copies, rows over the same
# columns, but not of one copy written as several rows, each over its own columns: all but one of
# them are dropped, and what they align with them.  hal maf (HAL format 3) writes such split rows by
# default, as it does not cut a block where one genome's row breaks at an insertion or an inversion.
# So a cactus-hal2maf MAF of a format 3 alignment should be --outType single (one row per genome) or
# raw (blocks cut at every break), not norm (the default): from evolver's norm MAF on simHuman, without
# ancestors, the filter takes 4 to 8% of the reference columns that each genome covers.
#
# write_split_rows_check() makes the stage that these tools put ahead of the filter on a format 3
# alignment.  It passes the MAF through as it is, and counts the columns that a genome has bases in
# but that the longest of its rows in the block does not: the filter loses at least those.
# judge_split_rows() adds up what the stages counted (cactus-phast runs one for each chunk, too little
# to judge by itself) and fails if it is more than SPLIT_ROWS_MAX_FRACTION of the bases below the
# reference row.  Measured on evolver, apes, ten mammals and two fish references: 0.6 to 7% of a norm
# MAF, at most 0.02% of a raw one, none of a single one.  A norm MAF can have few enough to pass: 0.05%
# with only chimp and rhesus on human, or 0.017% on the apes with --maximumBlockLengthToMerge 200 (but
# 2 to 3% on evolver and the ten mammals).
# A few of them are nothing to stop for (a raw MAF has some, where a paralog ends inside a block, and
# that of a small region may hold little else): SPLIT_ROWS_MIN_BASES.
SPLIT_ROWS_MAX_FRACTION = 0.001
SPLIT_ROWS_MIN_BASES = 1000
# A stage stops, to not read all of a big MAF to refuse it, if it has lost this much when it looks, every
# 1e6 bases.  Only well over the limit, as it is judging a part.  Of 1 Mb chunks (cactus-phast's default),
# all 20 of 20 Mb of apes' chr1 and all 8 of 8 Mb of chr21 in ten mammals stop if they are norm, where
# looking every 1e7 bases would stop none.  Of 223 raw ones, none came to more than 0.075% at any look
SPLIT_ROWS_STOP_FRACTION = 0.01

SPLIT_ROWS_PERL = r"""
use strict; use warnings;
my ($counts_path, $stop_fraction) = @ARGV;
my $step = 1e6;     # bases between looks at whether to stop
my ($lost, $bases, $blocks, $first, $next) = (0, 0, 0, "", $step);
my (@rows, %count, $repeated);      # of the current block: s lines, rows per genome, any with several

sub write_counts {      # one short line, appended whole: other stages may be writing theirs
    open(my $counts, ">>", $counts_path) or die "$counts_path: $!\n";
    print $counts join("\t", $lost, $bases, $blocks, $first), "\n";
    close $counts or die "$counts_path: $!\n";
}

sub end_block {
    if ($repeated) {
        my (%covered, %longest);
        for (@rows) {
            my ($name, $size, $text) = (split " ")[1, 3, 6];
            $name =~ s/\..*//;
            next if $count{$name} < 2;
            # the bitwise or of two rows has a - only where both do
            $covered{$name} = exists $covered{$name} ? $covered{$name} | $text : $text;
            $longest{$name} = $size if $size > ($longest{$name} || 0);
        }
        my $n = 0;
        $n += ($covered{$_} =~ tr/-//c) - $longest{$_} for keys %covered;
        if ($n) {
            $first = join ":", (split " ", $rows[0])[1, 2] unless $blocks++;
            $lost += $n;
        }
    }
    @rows = (); %count = (); $repeated = 0;
    if ($bases >= $next) {
        if ($lost > $stop_fraction * $bases) {
            write_counts();
            print STDERR "split_rows_check.pl: stopped early, at $lost of $bases bases\n";
            exit 3;
        }
        $next = $bases + $step;
    }
}

while (<STDIN>) {
    # the genome is the name up to its first dot, as mafDuplicateFilter has it; the first row is the reference
    if (/^s\s+([^.\s]+)\S*\s+\d+\s+(\d+)/) {
        $bases += $2 if @rows;
        $repeated = 1 if $count{$1}++;
        push @rows, $_;
    } elsif (/^a/) {
        end_block();
    }
    print;
}
end_block();
write_counts();
"""


def write_split_rows_check(work_dir):
    """ Write SPLIT_ROWS_PERL to work_dir and return the command (an argument list) that runs it: a
    pipeline stage that copies a MAF from stdin to stdout and counts, for judge_split_rows(), the
    bases that mafDuplicateFilter would drop with split rows.  It exits 3, before the end of the MAF,
    if there are far too many. """
    script_path = os.path.join(work_dir, 'split_rows_check.pl')
    with open(script_path, 'w') as script_file:
        script_file.write(SPLIT_ROWS_PERL)
    return ['perl', script_path, os.path.join(work_dir, 'split_rows_counts.tsv'), str(SPLIT_ROWS_STOP_FRACTION)]


def judge_split_rows(work_dir, tool, name_map=None):
    """ Raise, in the name of `tool`, if mafDuplicateFilter drops too much with split rows (see
    SPLIT_ROWS_MAX_FRACTION) of the MAF that went through write_split_rows_check(work_dir)'s stage, in
    one run of it or many.  To be called whether or not they succeeded (in a finally): it says why one
    has stopped.  `name_map` is get_sed_rename_scripts()'s, if the MAF went through the first of them. """
    counts_path = os.path.join(work_dir, 'split_rows_counts.tsv')
    if not os.path.exists(counts_path):
        return  # no stage got as far as writing its counts: something else failed, or there was no MAF
    with open(counts_path) as counts_file:
        counts = [line.rstrip('\n').split('\t') for line in counts_file]
    lost, bases, blocks = (sum(int(count[i]) for count in counts) for i in range(3))
    if lost > SPLIT_ROWS_MIN_BASES and lost > SPLIT_ROWS_MAX_FRACTION * bases:
        position = next(count[3] for count in counts if count[3])
        for genome, new_name in (name_map or {}).items():
            if position.startswith(new_name + '.'):
                position = genome + position[len(new_name):]
                break
        raise RuntimeError(
            '{}: mafDuplicateFilter keeps one row per genome in each block, and would lose at least {} of the {} aligned '
            'bases read of this MAF ({:.2f}%).  In {} blocks (such as the one at {}), rows of one genome follow each '
            'other, over different columns.  A MAF made by cactus-hal2maf with --outType single avoids this.  Two genomes '
            'whose names are the same up to the first dot also cause it, as they are one to mafDuplicateFilter.'.format(
                tool, lost, bases, 100 * lost / bases, blocks, position))


def taffy_index_job(job, maf_id, maf_basename):
    """ Build a .tai for the given source MAF. Single sequential pass. """
    work_dir = job.fileStore.getLocalTempDir()
    maf_path = os.path.join(work_dir, maf_basename)
    RealtimeLogger.info("Reading MAF file from job store to {}".format(maf_path))
    job.fileStore.readGlobalFile(maf_id, maf_path)
    RealtimeLogger.info('Building taffy index for {}'.format(maf_basename))
    cactus_call(parameters=['taffy', 'index', '-i', maf_path])
    return job.fileStore.writeGlobalFile(maf_path + '.tai')


def get_ref_sequence_lengths(hal_path, ref_genome):
    """ Run halStats --sequenceStats (hal stats for HAL format 3) and return {contig: length}.
    Both print the sequence's name and length first. """
    res = cactus_call(parameters=hal_stats_command(hal_path) + [hal_path, '--sequenceStats', ref_genome],
                      check_output=True)
    lengths = {}
    for line in res.strip().split('\n')[1:]:
        toks = line.strip().split(',')
        if len(toks) == 4:
            lengths[toks[0].strip()] = int(toks[1].strip())
    return lengths


def get_aligned_ref_contigs(hal_path, ref_genome):
    """ Return the set of `ref_genome` sequence names that have at least one base
    aligned to the parent genome, via halAlignedExtract. Sequences absent from
    the result are completely unaligned — in the MAF they only ever appear as
    reference-only columns, which phyloP cannot score. halAlignedExtract is a
    single linear scan of the reference's top-segment array (it touches no other
    genome and no bottom segments). The aligned-region BED can be huge, so it's
    streamed through a single-pass awk that emits each contig name once — no
    O(n log n) sort. Because halAlignedExtract reports only alignment to the
    PARENT, this is equivalent to "appears in a multi-row MAF column" only for a
    LEAF reference; callers must restrict it to leaf references (an internal node
    can align to its descendants, which this does not see). For a parentless
    genome (the HAL root) halAlignedExtract exits 0 with empty output — it does
    not error — so this would return an empty set; callers must guard against
    that too.  On HAL format 3, hal stats --sequenceStats counts each sequence's bases
    aligned to the parent (its fourth column), which gives the same set at no cost. """
    if is_hal_format3(hal_path):
        res = cactus_call(parameters=['hal', 'stats', hal_path, '--sequenceStats', ref_genome],
                          check_output=True)
        aligned = set()
        for line in res.strip().split('\n')[1:]:
            toks = [tok.strip() for tok in line.split(',')]
            if len(toks) == 4 and toks[3].isdigit() and int(toks[3]) > 0:
                aligned.add(toks[0])
        return aligned
    res = cactus_call(parameters=[['halAlignedExtract', hal_path, ref_genome],
                                  ['awk', '!seen[$1]++{print $1}']],
                      check_output=True)
    return set(name for name in res.split('\n') if name.strip())


def _slice_region(contig, start, end, chunk_size):
    """ Slice [start, end) on `contig` into chunks of ~chunk_size bp. The last
    piece may absorb a small remainder rather than create a tiny tail chunk
    (only if doing so keeps it under 1.5x chunk_size). Returns a list of
    (contig, s, e) tuples in ascending order. """
    L = end - start
    if L <= 0:
        return []
    if L <= chunk_size:
        return [(contig, start, end)]
    # L > chunk_size, so n is always >= 1 here.
    n = L // chunk_size
    last = L - (n - 1) * chunk_size
    # Avoid a final chunk much larger than chunk_size; absorbing was for tiny
    # remainders, but if `last` would exceed 1.5x, split off another chunk.
    if last > chunk_size * 1.5:
        n += 1
        last = L - (n - 1) * chunk_size
    out = []
    for i in range(n):
        s = start + i * chunk_size
        size = chunk_size if i < n - 1 else last
        out.append((contig, s, s + size))
    return out


def plan_chunks(ref_sequence_lengths, chunk_size):
    """ Slice each reference contig into chunks of ~chunk_size bp. Big contigs
    get split; small contigs become their own single-chunk piece (no cross-
    contig packing — each chunk is one contiguous range on one contig).

    Returns a list of (contig, start, end) tuples ordered by (contig, start). """
    chunks = []
    for contig in sorted(ref_sequence_lengths.keys()):
        chunks += _slice_region(contig, 0, ref_sequence_lengths[contig], chunk_size)
    return chunks


def parse_bed_ranges(bed_path):
    """ Parse a BED file into a list of (sequence, start, end) tuples from the
    first three whitespace-separated columns (0-based, half-open). Blank lines,
    '#' comments, and 'track'/'browser' header lines (matched on the first token,
    so a contig literally named e.g. 'track1' is NOT skipped) are ignored, as are
    lines with fewer than three columns. A line with >=3 columns whose start/end
    aren't integers is a hard error naming the file and the offending line text
    (rather than a bare ValueError escaping). Shared by cactus-hal2maf and
    cactus-phast so both interpret --bedRanges identically. """
    ranges = []
    with open(bed_path, 'r') as bed_file:
        for line in bed_file:
            if not line.strip() or line.startswith('#'):
                continue
            toks = line.split()
            if toks[0] in ('track', 'browser') or len(toks) < 3:
                continue
            try:
                ranges.append((toks[0], int(toks[1]), int(toks[2])))
            except ValueError:
                raise RuntimeError('unparseable BED line in {}: {!r}'.format(
                    bed_path, line.rstrip('\n')))
    return ranges


def plan_chunks_in_regions(bed_regions, ref_sequence_lengths, chunk_size):
    """ Like plan_chunks, but restricted to `bed_regions` (a list of
    (contig, start, end) parsed from a BED). Each region is clamped to its
    contig's length; regions on the same contig that overlap or touch are merged
    (so chunks never produce duplicate reference positions); the merged spans are
    then sliced into chunks of ~chunk_size bp. Regions whose contig is absent
    from `ref_sequence_lengths` are dropped.

    Returns (chunks, dropped_contigs, clamped) where chunks is the
    (contig, start)-ordered chunk list, dropped_contigs is the sorted list of BED
    contigs not present in the reference, and clamped is the list of input
    (contig, start, end) intervals that extended past [0, contig_length] (so they
    were clamped, or dropped if nothing remained). Note: in-bounds intervals that
    are empty (end <= start) are silently dropped and appear in neither list. """
    by_contig = {}
    dropped = set()
    clamped = []
    for (contig, start, end) in bed_regions:
        if contig not in ref_sequence_lengths:
            dropped.add(contig)
            continue
        L = ref_sequence_lengths[contig]
        s = max(0, start)
        e = min(end, L)
        if start < 0 or end > L:
            clamped.append((contig, start, end))
        if e > s:
            by_contig.setdefault(contig, []).append((s, e))
    chunks = []
    for contig in sorted(by_contig.keys()):
        spans = sorted(by_contig[contig])
        cs, ce = spans[0]
        merged = []
        for (s, e) in spans[1:]:
            if s <= ce:            # overlapping or touching -> extend
                ce = max(ce, e)
            else:
                merged.append((cs, ce))
                cs, ce = s, e
        merged.append((cs, ce))
        for (s, e) in merged:
            chunks += _slice_region(contig, s, e, chunk_size)
    return chunks, sorted(dropped), clamped


def filter_chunks_to_indexed(chunks, tai_path, ref_genome):
    """ Drop chunk specs whose contig has no entry in the source .tai. The
    .tai's named-seq lines look like `<refGenome>.<contig>\t...`; chunks for
    contigs that don't appear are unalignable (no MAF blocks) and would
    cause taffy view to fail with 'Region not found in taffy index'. """
    prefix = ref_genome + '.'
    present = set()
    with open(tai_path) as f:
        for line in f:
            tok = line.split('\t', 1)[0]
            if tok.startswith(prefix):
                present.add(tok[len(prefix):])
    return [c for c in chunks if c[0] in present]


def chunker_job(job, options, maf_id, tai_id, source_basename, chunks, filter_cmd=None,
                check_split_rows=False):
    """ Single multi-core job: localize the source MAF + .tai once, then run
    one `taffy view -m -r contig:start-end` per chunk via GNU parallel.
    Returns a list of (contig, start, end, chunk_id) tuples in plan order.
    This is the only job in the workflow that holds the full source MAF and
    the only job that uses GNU parallel.

    `filter_cmd`, if given, is a shell pipeline fragment spliced between
    taffy view and bgzip — e.g. `<strip-perl> | mafDuplicateFilter -k -m -`.
    With None, the chunks are emitted as taffy view's bgzipped output.

    `check_split_rows` puts write_split_rows_check()'s stage ahead of filter_cmd, so that the job
    fails if the filter's mafDuplicateFilter would drop too much of the chunks, all together, with
    split rows.

    Chunks for contigs whose ref range has no aligned MAF blocks (sparse
    alt / random / unplaced contigs, centromeric gaps) come back as a
    header-only MAF; downstream consumers' _maf_has_blocks check skips
    them. """
    work_dir = job.fileStore.getLocalTempDir()
    src_path = os.path.join(work_dir, source_basename)
    tai_path = src_path + '.tai'
    RealtimeLogger.info('Reading source MAF from job store to {}'.format(src_path))
    job.fileStore.readGlobalFile(maf_id, src_path)
    job.fileStore.readGlobalFile(tai_id, tai_path)

    if filter_cmd and check_split_rows:
        filter_cmd = '{} | {}'.format(' '.join(shlex.quote(arg) for arg in write_split_rows_check(work_dir)), filter_cmd)

    cmd_file = os.path.join(work_dir, 'chunker.cmds')
    chunk_paths = []
    with open(cmd_file, 'w') as f:
        for i, (contig, start, end) in enumerate(chunks):
            # Encode region coords in the filename so any downstream error
            # message immediately tells you which slice of the MAF blew up.
            chunk_path = os.path.join(work_dir, 'chunk.{}_{}-{}.maf.gz'.format(contig, start, end))
            chunk_paths.append(chunk_path)
            region = '{}.{}:{}-{}'.format(options.refGenome, contig, start, end)
            if filter_cmd:
                # bash -o pipefail wrapper so any failure in taffy view /
                # filter_cmd / bgzip propagates to parallel's --halt.
                pipeline = 'taffy view -m -r {region} -i {src} | {filt} | bgzip > {out}'.format(
                    region=shlex.quote(region),
                    src=shlex.quote(src_path),
                    filt=filter_cmd,
                    out=shlex.quote(chunk_path))
                f.write('bash -o pipefail -c {}\n'.format(shlex.quote(pipeline)))
            else:
                f.write('taffy view -m -c -r {region} -i {src} -o {out}\n'.format(
                    region=shlex.quote(region),
                    src=shlex.quote(src_path),
                    out=shlex.quote(chunk_path)))

    n_par = options.chunkCores or 1
    RealtimeLogger.info('Chunking source MAF into {} chunks with -j {}'.format(
        len(chunks), n_par))
    try:
        cactus_call(parameters=['bash', '-c',
            'set -eo pipefail && cat {} | parallel --halt now,fail=1 -j {} \'{{}}\''.format(
                shlex.quote(cmd_file), n_par)])
    finally:
        if check_split_rows:
            judge_split_rows(work_dir, 'cactus-phast')

    # Free the source MAF + .tai before the upload loop so peak local disk
    # during writeGlobalFile is just the chunks (not src + chunks).
    os.remove(src_path)
    os.remove(tai_path)

    # writeGlobalFile each chunk and pair the file IDs back with their plan
    # entries; remove the local copy as we go to keep disk pressure bounded.
    out = []
    for (contig, start, end), chunk_path in zip(chunks, chunk_paths):
        chunk_id = job.fileStore.writeGlobalFile(chunk_path)
        out.append((contig, start, end, chunk_id))
        os.remove(chunk_path)
    return out


def group_chunks_for_fit(chunks_with_ids, group_size):
    """ Partition the chunker's output into consecutive same-contig groups of
    size <= group_size for joint 4d-site extraction. Each group is a list of
    (contig, start, end, chunk_id) tuples on the same contig. Groups never
    cross contig boundaries. """
    groups = []
    current = []
    current_contig = None
    for spec in chunks_with_ids:
        contig = spec[0]
        if current and (contig != current_contig or len(current) >= group_size):
            groups.append(current)
            current = []
        current_contig = contig
        current.append(spec)
    if current:
        groups.append(current)
    return groups
