#!/usr/bin/env python3

"""
Unit tests for the end pins of pangenome alignments (end_pins.py): which contig ends are pinned to which reference
ends, on either strand, how far each pin goes, the targets, and the ends that are passed over, on small synthetic
pieces cut at shared anchors.  Every run's outputs go through verify_outputs(), which reads the sequences back and
checks each line against them, independently of the module.

These are fast and offline.
"""

import gzip
import os
import random
import shutil
import tempfile
import unittest

import xml.etree.ElementTree as ET

from cactus.refmap.telomere_anchors import DEFAULT_MOTIFS
from cactus.refmap.end_pins import (PIN_KEYS, RESCUE_OPTION, end_pin_map_options, low_complexity, pin_ends, pin_summary,
                                    pinned_block_length, pinned_contigs, shared_prefix, target_name, telomere_end)

MG = '_MINIGRAPH_'
REF = 'REF'

# the outermost bases, read inward, of the CHM13 chromosome ends whose first 20bp are not a perfect telomere repeat
CHM13_ENDS = {
    'chr1p': 'CACCCTAAACCCTAACCCCTAACCCTAACCCTAACCCTAACCCTAACCCTAACCCCTAAA'
             'CCCTAACCCTAACCCTAACCCTAACCCTAACCCTAACCCT',
    'chr2q': 'CTAACCCTAACCCTAAACCCCTAAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTA'
             'ACCCTAACCCTAACCCTAACCCTAACCTAACCCTAACCCT',
    'chr3p': 'TCTAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTAAC'
             'CCTAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTA',
    'chr4p': 'ATAACCCTAACCCTAACCCTAACCCTAACCCTCAAACCCTAACCCTAACCCTAACCCTAA'
             'CCCTAAACCCATAACCCTAACCCTAAACCCTAACCCTACC',
    'chr5q': 'CTAACCTAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTAACCC'
             'TAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTAAC',
    'chr6p': 'CCTAACCAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTAACCC'
             'TAACCCTAACCCTAACCCTAACCCTAACCCTAACCTAACC',
    'chr6q': 'AACCTAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTA'
             'ACCCTAACCCTAACCCTAACCCTAACCCTAACCCTAACCC',
    'chr7q': 'TAACCCTAACCCTAACCCCTAACCCTAACCCTAACCCTAACCCTACCACCCTAACCCTAA'
             'CCCTAACCCTAACCCTAACCCCTAACCCTAACCCCTAACC',
    'chr8p': 'CTAACCCCTAACCCTAAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTAA'
             'CCCTAACCCTAACCCTAACCCTAACCCTAACCCTAACCCT',
    'chr10p': 'CTAACCCTAACCCTAACCTAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTAACCC'
              'TAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTAAC',
    'chr12q': 'CCTAACCCAACCCTAACCCTAACCCTAACCCTAACTCCTAACCCTAACCCTAACCCTAAC'
              'CCTAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTA',
    'chr13p': 'CCCCTAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTA'
              'ACCCTAACCCTAACCCTAACCCTAACCCACCCTAACCCTA',
    'chr17p': 'CCTAACCCTAACCCATAACCCTAACCCTAACCTACCCTAACCCTAACCCTAACCCTAACC'
              'TAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTAAC',
    'chr17q': 'AACCCTAACCTAACCCTAACTAACCTAACCCTAACCCTAACCCTAACCCTAACCCAACCC'
              'TAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTAAC',
    'chr19p': 'TAACCCTAACCCTAACACCCTAACCCTAACCTACCCTAACCCTAACCCTAACCCTAACCC'
              'TAACCCTAACCCTAACCCTAACCCTAACCCCTAACCCTAA',
    'chr21p': 'AAACCCGTAACCCTAACCCGTAACCCTAACCGTCTAACCCTAACCTAACCCTAACCCTAA'
              'CCCTAAACCCTAACCCTAACCCTAACCCTAACCCTAACCC',
    'chr22p': 'AAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTAACCC'
              'TAAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTAA',
    'chr22q': 'TAACCCTAACCTAACCCTAACCCTAACCCTAACCTAACCCTAACCTAACCCTAACCCTAA'
              'CCCTAACCCTAACCCCTAACCCTAATCCCTAACCTTAACC',
    'chrXp': 'ACCTAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTAA'
             'CCCTAAACCCTAACCCTAACCCTAACCCTAACCCTAACCC',
}


def rc(s):
    return s.translate(str.maketrans('ACGTacgtNn', 'TGCAtgcaNn'))[::-1]


def random_dna(rng, n):
    return ''.join(rng.choice('ACGT') for _ in range(n))


def other_base(rng, b):
    return rng.choice([c for c in 'ACGT' if c != b.upper()])


def write_fasta(path, records, gz=False, width=60):
    data = ''.join('>{}\n{}'.format(name, ''.join(seq[i:i + width] + '\n' for i in range(0, len(seq), width)))
                   for name, seq in records).encode()
    with (gzip.open if gz else open)(path, 'wb') as f:
        f.write(data)


def read_fasta(path):
    with open(path, 'rb') as f:
        data = f.read()
    if data[:2] == b'\x1f\x8b':
        data = gzip.decompress(data)
    out = []
    for rec in data.decode().split('>')[1:]:
        lines = rec.split('\n')
        out.append((lines[0].split()[0], ''.join(l.strip() for l in lines[1:])))
    return out


def verify_outputs(test, fasta_paths, out_paf, out_mg, pins, min_length, max_length):
    """ check the pin lines and the targets against the sequences: every line is all matches between the bases it
    names, starts at its contig's end and at the reference's end of its target, and can't be extended (the next pair
    of bases differ, or the pin is at max_length or half of either contig, or at an N); every target is the
    reference's own end, and has its line """
    seqs = {}
    for event, path in fasta_paths.items():
        if event != MG:
            for name, seq in read_fasta(path):
                seqs[name] = seq.upper()
    mg_in = read_fasta(fasta_paths[MG])
    if not pins:
        test.assertFalse(os.path.exists(out_paf))
        test.assertFalse(os.path.exists(out_mg))
        return
    mg_out = read_fasta(out_mg)
    test.assertEqual(mg_out[:len(mg_in)], mg_in)
    targets = dict(mg_out[len(mg_in):])
    test.assertEqual(len(targets), len(mg_out) - len(mg_in))
    with open(out_paf) as f:
        lines = [l.rstrip('\n').split('\t') for l in f]
    test.assertEqual(len(lines), len(pins))
    with_reference_line = set()
    for t, d in zip(lines, pins):
        test.assertEqual(sorted(d), sorted(PIN_KEYS))
        name, ql, qs, qe, strand, target, tl, ts, te, matches, block = t[0], int(t[1]), int(t[2]), int(t[3]), t[4], \
            t[5], int(t[6]), int(t[7]), int(t[8]), int(t[9]), int(t[10])
        test.assertEqual((name, ql, qs, qe, strand, target, tl, ts, te),
                         tuple(d[k] for k in ('contig', 'length', 'q_start', 'q_end', 'strand', 'target',
                                              'target_length', 't_start', 't_end')))
        L = qe - qs
        test.assertEqual((matches, block, te - ts, d['pin_bp']), (L, L, L, L))
        test.assertIn('cg:Z:{}='.format(L), t[12:])
        test.assertIn('ct:i:1', t[12:])
        test.assertIn('tp:A:P', t[12:])
        test.assertIn('rc:Z:' + d['reference_contig'], t[12:])
        q, tseq = seqs[name], targets[target]
        test.assertEqual((len(q), len(tseq)), (ql, tl))
        test.assertGreaterEqual(L, min_length)
        # the bases are the same, on the strand the line says
        piece = q[qs:qe]
        test.assertEqual(piece if strand == '+' else rc(piece), tseq[ts:te])
        test.assertNotIn('N', piece)
        # the query's interval is at one of its ends, and the target's at the reference's end
        end = d['end']
        test.assertEqual((qs, qe), (0, L) if end == '5p' else (ql - L, ql))
        ref_end = d['reference_end']
        test.assertTrue(target.endswith('_' + ref_end))
        test.assertEqual((ts, te), (0, L) if ref_end == '5p' else (tl - L, tl))
        test.assertEqual(strand, '+' if end == ref_end else '-')
        # the target is the reference's own end
        ref_name = 'id={}|{}'.format(REF, d['reference_contig'])
        ref = seqs[ref_name]
        test.assertEqual(tseq, ref[:tl] if ref_end == '5p' else ref[len(ref) - tl:])
        if name == ref_name:
            test.assertEqual((d['event'], end, L, strand), (REF, ref_end, tl, '+'))
            with_reference_line.add(target)
            continue
        # the pin is as long as it can be
        test.assertIn(target, with_reference_line)
        if L < min(max_length, ql // 2, len(ref) // 2):
            inward_q = q if end == '5p' else rc(q)
            inward_r = ref if ref_end == '5p' else rc(ref)
            test.assertEqual(inward_q[:L], inward_r[:L])
            test.assertTrue(inward_q[L] != inward_r[L] or 'N' in (inward_q[L], inward_r[L]))
    test.assertEqual(with_reference_line, set(targets))
    # a target is as long as its longest pin
    for target, tseq in targets.items():
        test.assertEqual(len(tseq), max(d['pin_bp'] for d in pins if d['target'] == target and d['event'] != REF))


class Piece:
    """ a piece of a reference contig between two anchors, and haplotype copies of it """

    def __init__(self, seed=1, body_bp=3000, left_bp=31, right_bp=45):
        self.rng = random.Random(seed)
        self.left, self.right = random_dna(self.rng, left_bp), random_dna(self.rng, right_bp)
        self.body = random_dna(self.rng, body_bp)
        self.ref = self.left + self.body + self.right

    def haplotype(self, left=True, right=True, reverse=False, snps=30):
        """ a copy of the piece with snps in its body, the first and last base of which always differ from the
        reference's (so that the pins are the anchors exactly); without an anchor it starts or ends with other
        sequence instead """
        body = list(self.body)
        for i in [0, len(body) - 1] + self.rng.sample(range(1, len(body) - 1), snps):
            body[i] = other_base(self.rng, body[i])
        s = (self.left if left else random_dna(self.rng, 50)) + ''.join(body) + \
            (self.right if right else random_dna(self.rng, 50))
        return rc(s) if reverse else s


class PinTestCase(unittest.TestCase):

    def setUp(self):
        self.work_dir = tempfile.mkdtemp(prefix='end_pinsTest_')
        self.piece = Piece()
        self.n = 0

    def tearDown(self):
        shutil.rmtree(self.work_dir)

    def run_pins(self, contigs, mg_records=None, gz=False, verify=True, reference=REF, **kwargs):
        """ contigs: [(event, contig name, sequence)], named id=<event>|<contig name> in the fastas.  Returns (pins,
        fasta_paths, out paf, out mg) """
        self.n += 1
        records = {}
        for event, name, seq in contigs:
            records.setdefault(event, []).append(('id={}|{}'.format(event, name), seq))
        records[MG] = mg_records if mg_records is not None else [('id={}|s1'.format(MG), self.piece.ref)]
        fasta_paths = {}
        for event, recs in records.items():
            fasta_paths[event] = os.path.join(self.work_dir, '{}.{}.fa'.format(event, self.n))
            write_fasta(fasta_paths[event], recs, gz=gz)
        out_paf = os.path.join(self.work_dir, 'pins.{}.paf'.format(self.n))
        out_mg = os.path.join(self.work_dir, 'mg.{}.fa'.format(self.n))
        pins = pin_ends('test', fasta_paths, out_paf, out_mg, reference, minigraph_event=MG, **kwargs)
        if verify:
            verify_outputs(self, fasta_paths, out_paf, out_mg, pins, kwargs.get('min_length', 20),
                           kwargs.get('max_length', 10000))
        if mg_records is None and not kwargs.get('skip_ends'):
            # the contigs the PAF filter is told of before the alignment, without the minigraph genome, are the
            # contigs that get a pin
            lengths = {k: v for k, v in kwargs.items() if k in ('min_length', 'max_length')}
            others = {event: path for event, path in fasta_paths.items() if event != MG}
            self.assertEqual(pinned_contigs(others, reference, minigraph_event=MG, **lengths),
                             {(d['event'], d['contig']) for d in pins if d['event'] != reference})
        return pins, fasta_paths, out_paf, out_mg

    def pinned(self, pins):
        """ {(event, contig name, end): (reference end, pin bp, strand)} of the haplotypes' pins """
        return {(d['event'], d['contig'].split('|', 1)[1], d['end']): (d['reference_end'], d['pin_bp'], d['strand'])
                for d in pins if d['event'] != REF}


class TestPins(PinTestCase):

    def test_both_ends(self):
        p = self.piece
        contigs = [(REF, 'chr1', p.ref), ('A', 'a1', p.haplotype()), ('B', 'b1', p.haplotype())]
        pins, _, _, out_mg = self.run_pins(contigs)
        self.assertEqual(self.pinned(pins), {('A', 'a1', '5p'): ('5p', 31, '+'), ('A', 'a1', '3p'): ('3p', 45, '+'),
                                             ('B', 'b1', '5p'): ('5p', 31, '+'), ('B', 'b1', '3p'): ('3p', 45, '+')})
        self.assertEqual(dict(read_fasta(out_mg)[1:]), {'id={}|pin_chr1_5p'.format(MG): p.left,
                                                        'id={}|pin_chr1_3p'.format(MG): p.right})
        self.assertEqual(pin_summary(pins), '4 contig ends pinned to 2 reference ends over 31-45bp')

    def test_reversed_contig(self):
        p = self.piece
        contigs = [(REF, 'chr1', p.ref), ('A', 'a1', p.haplotype(reverse=True)), ('B', 'b1', p.haplotype())]
        pins, _, _, _ = self.run_pins(contigs)
        self.assertEqual(self.pinned(pins), {('A', 'a1', '3p'): ('5p', 31, '-'), ('A', 'a1', '5p'): ('3p', 45, '-'),
                                             ('B', 'b1', '5p'): ('5p', 31, '+'), ('B', 'b1', '3p'): ('3p', 45, '+')})

    def test_contig_break(self):
        # a haplotype in two contigs: only the ends at the anchors are pinned
        p = self.piece
        h = p.haplotype()
        contigs = [(REF, 'chr1', p.ref), ('A', 'a1', h[:1500]), ('A', 'a2', h[1700:])]
        pins, _, _, _ = self.run_pins(contigs)
        self.assertEqual(self.pinned(pins), {('A', 'a1', '5p'): ('5p', 31, '+'), ('A', 'a2', '3p'): ('3p', 45, '+')})

    def test_one_anchor_missing(self):
        p = self.piece
        contigs = [(REF, 'chr1', p.ref), ('A', 'a1', p.haplotype(right=False)), ('B', 'b1', p.haplotype(left=False))]
        pins, _, _, out_mg = self.run_pins(contigs)
        self.assertEqual(self.pinned(pins), {('A', 'a1', '5p'): ('5p', 31, '+'), ('B', 'b1', '3p'): ('3p', 45, '+')})

    def test_nothing_to_pin(self):
        p = self.piece
        contigs = [(REF, 'chr1', p.ref), ('A', 'a1', p.haplotype(left=False, right=False))]
        pins, _, out_paf, out_mg = self.run_pins(contigs)
        self.assertEqual(pins, [])
        self.assertEqual(pin_summary(pins), 'no end pins')

    def test_pin_goes_past_the_anchor(self):
        # the pin is everything the two share from the end, not just the anchor
        p = self.piece
        h = list(p.ref)
        h[200] = other_base(p.rng, h[200])
        h[-301] = other_base(p.rng, h[-301])
        contigs = [(REF, 'chr1', p.ref), ('A', 'a1', ''.join(h)), ('B', 'b1', p.haplotype())]
        pins, _, _, out_mg = self.run_pins(contigs)
        self.assertEqual(self.pinned(pins), {('A', 'a1', '5p'): ('5p', 200, '+'), ('A', 'a1', '3p'): ('3p', 300, '+'),
                                             ('B', 'b1', '5p'): ('5p', 31, '+'), ('B', 'b1', '3p'): ('3p', 45, '+')})
        # the targets are as long as the longest pin, and the shorter pins are at the reference's end of them
        self.assertEqual({name: len(seq) for name, seq in read_fasta(out_mg)[1:]},
                         {'id={}|pin_chr1_5p'.format(MG): 200, 'id={}|pin_chr1_3p'.format(MG): 300})
        b3 = [d for d in pins if d['event'] == 'B' and d['end'] == '3p'][0]
        self.assertEqual((b3['t_start'], b3['t_end']), (255, 300))

    def test_max_length_and_half_contig(self):
        # a copy of the reference is pinned up to max_length, or up to half of it: the two pins don't overlap
        p = self.piece
        contigs = [(REF, 'chr1', p.ref), ('A', 'a1', p.ref)]
        pins, _, _, _ = self.run_pins(contigs, max_length=100)
        self.assertEqual(self.pinned(pins), {('A', 'a1', '5p'): ('5p', 100, '+'), ('A', 'a1', '3p'): ('3p', 100, '+')})
        pins, _, _, _ = self.run_pins(contigs)
        half = len(p.ref) // 2
        self.assertEqual(self.pinned(pins), {('A', 'a1', '5p'): ('5p', half, '+'), ('A', 'a1', '3p'): ('3p', half, '+')})
        # half of the shorter contig
        short = p.ref[:400]
        pins, _, _, _ = self.run_pins([(REF, 'chr1', p.ref), ('A', 'a1', short)])
        self.assertEqual(self.pinned(pins), {('A', 'a1', '5p'): ('5p', 200, '+')})

    def test_min_length(self):
        # an end that shares less than min_length with the reference's is not pinned
        p = self.piece
        h = list(p.haplotype())
        h[15] = other_base(p.rng, h[15])
        contigs = [(REF, 'chr1', p.ref), ('A', 'a1', ''.join(h))]
        pins, _, _, _ = self.run_pins(contigs)
        self.assertEqual(self.pinned(pins), {('A', 'a1', '3p'): ('3p', 45, '+')})
        pins, _, _, _ = self.run_pins(contigs, min_length=16)
        self.assertEqual(self.pinned(pins), {('A', 'a1', '3p'): ('3p', 45, '+')})
        pins, _, _, _ = self.run_pins(contigs, min_length=15)
        self.assertEqual(self.pinned(pins), {('A', 'a1', '5p'): ('5p', 15, '+'), ('A', 'a1', '3p'): ('3p', 45, '+')})
        # contigs too short to pin, the reference's or the haplotype's
        pins, _, _, _ = self.run_pins([(REF, 'chr1', p.ref), ('A', 'a1', p.ref[:39])])
        self.assertEqual(pins, [])
        pins, _, _, _ = self.run_pins([(REF, 'chr1', p.ref[:39]), ('A', 'a1', p.ref)])
        self.assertEqual(pins, [])
        with self.assertRaises(ValueError):
            self.run_pins(contigs, min_length=30, max_length=20)

    def test_soft_masked_and_gzipped(self):
        p = self.piece
        contigs = [(REF, 'chr1', p.ref[:500].lower() + p.ref[500:]), ('A', 'a1', p.haplotype().lower()),
                   ('B', 'b1', p.haplotype(reverse=True))]
        pins, _, _, out_mg = self.run_pins(contigs, gz=True)
        self.assertEqual(len(self.pinned(pins)), 4)
        self.assertEqual(dict(read_fasta(out_mg))['id={}|pin_chr1_5p'.format(MG)], p.left)   # targets are upper case

    def test_n_stops_a_pin(self):
        p = self.piece
        ref = p.ref[:100] + 'N' + p.ref[101:]
        contigs = [(REF, 'chr1', ref), ('A', 'a1', ref)]
        pins, _, _, _ = self.run_pins(contigs)
        self.assertEqual(self.pinned(pins)[('A', 'a1', '5p')], ('5p', 100, '+'))
        # an N in the seed: the end is not pinned to
        ref = p.ref[:10] + 'N' + p.ref[11:]
        pins, _, _, _ = self.run_pins([(REF, 'chr1', ref), ('A', 'a1', ref)])
        self.assertEqual(sorted(self.pinned(pins)), [('A', 'a1', '3p')])

    def test_low_complexity_end(self):
        # a reference end that is a telomere, or any short repeat, is not pinned to
        p = self.piece
        for unit in ('CCCTAA', 'A', 'ACACACACAT'):
            repeat = (unit * 20)[:100]
            ref = repeat + p.ref
            pins, _, _, _ = self.run_pins([(REF, 'chr1', ref), ('A', 'a1', repeat + p.haplotype())])
            self.assertEqual(sorted(self.pinned(pins)), [('A', 'a1', '3p')])

    def test_telomere_end(self):
        """ a reference end that is a telomere is not pinned to, though its seed is not a perfect repeat and another
        telomere starts with it, while the cut at the contig's other end is """
        p = self.piece
        tel = CHM13_ENDS['chr1p'] + 'CCCTAA' * 100
        contigs = [(REF, 'chr1', tel + p.ref), ('A', 'a1', tel + p.haplotype()),
                   ('B', 'b1', rc(tel + random_dna(p.rng, 2000)))]
        pins, fasta_paths, _, _ = self.run_pins(contigs)
        self.assertEqual({(d['contig'], d['end'], d['reference_end']) for d in pins if d['event'] != REF},
                         {('id=A|a1', '3p', '3p')})
        # b1 is only a telomere: nothing says that it is a piece, so the PAF filter is not told of it
        self.assertEqual(pinned_contigs(fasta_paths, REF, minigraph_event=MG), {('A', 'id=A|a1')})
        # of another motif alone, it is an end like any other
        self.assertEqual(pinned_contigs(fasta_paths, REF, minigraph_event=MG, motifs=['TTTAGGG']),
                         {('A', 'id=A|a1'), ('B', 'id=B|b1')})

    def test_anchor_next_to_a_telomere(self):
        """ an anchor is pinned whatever lies behind it """
        p = self.piece
        contigs = [(REF, 'chr1', p.left + 'CCCTAA' * 100 + p.body + p.right),
                   ('A', 'a1', p.left + 'CCCTAA' * 90 + p.haplotype(left=False))]
        pins, _, _, _ = self.run_pins(contigs)
        self.assertEqual({d['end'] for d in pins if d['event'] == 'A'}, {'5p', '3p'})

    def test_skip_ends(self):
        # ends that the telomere anchors took: a reference end is not pinned to, a haplotype's is not pinned
        p = self.piece
        contigs = [(REF, 'chr1', p.ref), ('A', 'a1', p.haplotype()), ('B', 'b1', p.haplotype())]
        pins, _, _, _ = self.run_pins(contigs, skip_ends=[('id=REF|chr1', '5p'), ('id=B|b1', '3p')])
        self.assertEqual(self.pinned(pins), {('A', 'a1', '3p'): ('3p', 45, '+')})

    def test_shared_seed(self):
        # two reference ends with the same seed are not pinned to
        p, q = self.piece, Piece(seed=2)
        ref2 = p.left + q.body + q.right
        contigs = [(REF, 'chr1', p.ref), (REF, 'chr2', ref2), ('A', 'a1', p.haplotype()), ('A', 'a2', q.haplotype())]
        pins, _, _, _ = self.run_pins(contigs)
        self.assertEqual(self.pinned(pins), {('A', 'a1', '3p'): ('3p', 45, '+'), ('A', 'a2', '3p'): ('3p', 45, '+')})
        self.assertEqual({d['reference_contig'] for d in pins}, {'chr1', 'chr2'})

    def test_both_ends_of_a_contig_match(self):
        # a contig that starts with the anchor and ends with its reverse complement
        p = self.piece
        h = p.haplotype(right=False) + rc(p.left)
        contigs = [(REF, 'chr1', p.ref), ('A', 'a1', h), ('B', 'b1', p.haplotype())]
        pins, _, _, _ = self.run_pins(contigs)
        self.assertEqual(sorted(self.pinned(pins)), [('B', 'b1', '3p'), ('B', 'b1', '5p')])

    def test_two_contigs_of_a_genome_match(self):
        p = self.piece
        contigs = [(REF, 'chr1', p.ref), ('A', 'a1', p.haplotype()), ('A', 'a2', p.haplotype(right=False)),
                   ('B', 'b1', p.haplotype())]
        pins, _, _, _ = self.run_pins(contigs)
        self.assertEqual(sorted(self.pinned(pins)), [('A', 'a1', '3p'), ('B', 'b1', '3p'), ('B', 'b1', '5p')])

    def test_several_reference_contigs(self):
        # each reference contig's ends have targets of their own; a _sub_ in a name is written _sub-
        p, q = self.piece, Piece(seed=2)
        contigs = [(REF, 'chr1_sub_0_3076', p.ref), (REF, 'chr2', q.ref), ('A', 'a1', p.haplotype()),
                   ('A', 'a2', q.haplotype(reverse=True))]
        pins, _, _, out_mg = self.run_pins(contigs)
        self.assertEqual({(d['contig'], d['target']) for d in pins if d['event'] != REF},
                         {('id=A|a1', 'id={}|pin_chr1_sub-0_3076_5p'.format(MG)),
                          ('id=A|a1', 'id={}|pin_chr1_sub-0_3076_3p'.format(MG)),
                          ('id=A|a2', 'id={}|pin_chr2_5p'.format(MG)), ('id=A|a2', 'id={}|pin_chr2_3p'.format(MG))})
        self.assertEqual(target_name(MG, 'chr1_sub_0_3076', '5p'), 'id={}|pin_chr1_sub-0_3076_5p'.format(MG))
        self.assertEqual({d['reference_contig'] for d in pins}, {'chr1_sub_0_3076', 'chr2'})

    def test_no_reference(self):
        p = self.piece
        contigs = [(REF, 'chr1', p.ref), ('A', 'a1', p.haplotype())]
        for reference in (None, 'other', MG):
            pins, _, _, _ = self.run_pins(contigs, reference=reference)
            self.assertEqual(pins, [])

    def test_existing_targets(self):
        # a minigraph fasta that was pinned before is not pinned again
        p = self.piece
        contigs = [(REF, 'chr1', p.ref), ('A', 'a1', p.haplotype())]
        pins, fasta_paths, _, out_mg = self.run_pins(contigs)
        self.assertEqual(len(pins), 4)
        pins, _, _, _ = self.run_pins(contigs, mg_records=read_fasta(out_mg))
        self.assertEqual(pins, [])

    def test_order(self):
        # the lines are in the order of the targets, each reference end before the ends pinned to it
        p = self.piece
        contigs = [('B', 'b1', p.haplotype()), ('A', 'a1', p.haplotype(reverse=True)), (REF, 'chr1', p.ref)]
        pins, _, _, _ = self.run_pins(contigs)
        self.assertEqual([(d['event'], d['reference_end']) for d in pins],
                         [(REF, '3p'), ('A', '3p'), ('B', '3p'), (REF, '5p'), ('A', '5p'), ('B', '5p')])


class TestMapOptions(unittest.TestCase):
    """ what end pins add to minigraph's mapping options """

    def options(self, attribs, map_options='-c -xasm --par-align'):
        node = ET.fromstring('<graphmap {}/>'.format(' '.join('{}="{}"'.format(k, v) for k, v in attribs.items())))
        return end_pin_map_options(node, map_options.split())

    def test_off_by_default(self):
        self.assertEqual(self.options({}), [])
        self.assertEqual(self.options({'endPins': '0'}), [])
        # the rescue goes with the pins: on its own it does nothing
        self.assertEqual(self.options({'endPins': '0', 'endPinRescue': '1'}), [])
        self.assertEqual(self.options({'endPinRescue': '1'}), [])

    def test_on_with_pins(self):
        self.assertEqual(RESCUE_OPTION, '--gc-rescue')
        self.assertEqual(self.options({'endPins': '1'}), [RESCUE_OPTION])
        self.assertEqual(self.options({'endPins': '1', 'endPinRescue': '1'}), [RESCUE_OPTION])
        self.assertEqual(self.options({'endPins': 'true'}), [RESCUE_OPTION])

    def test_turned_off(self):
        self.assertEqual(self.options({'endPins': '1', 'endPinRescue': '0'}), [])

    def test_not_added_twice(self):
        self.assertEqual(self.options({'endPins': '1'}, '-c -xasm --par-align --gc-rescue'), [])

    def test_default_config(self):
        """ the shipped config maps with the rescue as it is, so the pins have nothing to add to it; they add it to
        mapping options without it """
        from cactus.shared.common import cactusRootPath
        node = ET.parse(os.path.join(cactusRootPath(), 'cactus_progressive_config.xml')).getroot().find('graphmap')
        map_options = node.get('minigraphMapOptions').split()
        self.assertEqual(node.get('endPins'), '0')
        self.assertIn(RESCUE_OPTION, map_options)
        self.assertEqual(end_pin_map_options(node, map_options), [])
        node.set('endPins', '1')
        self.assertEqual(end_pin_map_options(node, map_options), [])
        self.assertEqual(end_pin_map_options(node, [o for o in map_options if o != RESCUE_OPTION]), [RESCUE_OPTION])


class TestPinnedContigs(PinTestCase):
    """ the contigs with a pin, as the PAF filter finds them before the alignment """

    def test_pinned_and_not(self):
        p = self.piece
        contigs = [(REF, 'chr1', p.ref), ('A', 'a1', p.haplotype()), ('B', 'b1', p.haplotype(right=False)),
                   ('C', 'c1', p.haplotype(left=False, right=False)), ('C', 'c2', p.haplotype(reverse=True))]
        _, fasta_paths, _, _ = self.run_pins(contigs)
        # one pinned end is enough; the reference's own contigs are not in it
        self.assertEqual(pinned_contigs(fasta_paths, REF, minigraph_event=MG),
                         {('A', 'id=A|a1'), ('B', 'id=B|b1'), ('C', 'id=C|c2')})

    def test_not_cut(self):
        """ input that was not cut at anchors: nothing is pinned, so nothing is told to the filter """
        p = self.piece
        contigs = [(REF, 'chr1', p.ref), ('A', 'a1', p.haplotype(left=False, right=False)),
                   ('B', 'b1', random_dna(p.rng, 500))]
        pins, fasta_paths, _, _ = self.run_pins(contigs)
        self.assertEqual(pins, [])
        self.assertEqual(pinned_contigs(fasta_paths, REF, minigraph_event=MG), set())

    def test_anchor_not_single_copy(self):
        """ the ends that pin_ends() passes over are not pinned here either """
        p = self.piece
        contigs = [(REF, 'chr1', p.ref), ('A', 'a1', p.haplotype(right=False)), ('A', 'a2', p.haplotype(right=False)),
                   ('B', 'b1', p.haplotype())]
        _, fasta_paths, _, _ = self.run_pins(contigs)
        self.assertEqual(pinned_contigs(fasta_paths, REF, minigraph_event=MG), {('B', 'id=B|b1')})

    def test_telomere_anchored_end_counts(self):
        """ an end the telomere anchors take is not pinned, but its contig is still a piece for the filter, which
        runs before them """
        p = self.piece
        contigs = [(REF, 'chr1', p.ref), ('A', 'a1', p.haplotype(right=False))]
        pins, fasta_paths, _, _ = self.run_pins(contigs, skip_ends=[('id=A|a1', '5p')])
        self.assertEqual(pins, [])
        self.assertEqual(pinned_contigs(fasta_paths, REF, minigraph_event=MG), {('A', 'id=A|a1')})

    def test_no_reference(self):
        p = self.piece
        _, fasta_paths, _, _ = self.run_pins([(REF, 'chr1', p.ref), ('A', 'a1', p.haplotype())])
        self.assertEqual(pinned_contigs(fasta_paths, 'NOT_THERE', minigraph_event=MG), set())
        self.assertEqual(pinned_contigs(fasta_paths, MG, minigraph_event=MG), set())
        with self.assertRaises(ValueError):
            pinned_contigs(fasta_paths, REF, minigraph_event=MG, min_length=0)


class TestBlockLength(unittest.TestCase):
    """ the minimum mapping block length of the contigs with a pin """

    def length(self, attribs):
        node = ET.fromstring('<graphmap {}/>'.format(' '.join('{}="{}"'.format(k, v) for k, v in attribs.items())))
        return pinned_block_length(node)

    def test_off_without_pins(self):
        self.assertIsNone(self.length({'minGAFBlockLength': '250000'}))
        self.assertIsNone(self.length({'minGAFBlockLength': '250000', 'endPins': '0', 'endPinMinGAFBlockLength': '0'}))

    def test_with_pins(self):
        self.assertEqual(self.length({'minGAFBlockLength': '250000', 'endPins': '1'}), 0)
        self.assertEqual(self.length({'minGAFBlockLength': '250000', 'endPins': '1', 'endPinMinGAFBlockLength': '0'}), 0)
        self.assertEqual(self.length({'minGAFBlockLength': '250000', 'endPins': '1',
                                      'endPinMinGAFBlockLength': '10000'}), 10000)

    def test_nothing_to_gain(self):
        # the same length, a higher one, or no minimum at all (a split against a reference-only graph)
        self.assertIsNone(self.length({'minGAFBlockLength': '250000', 'endPins': '1',
                                       'endPinMinGAFBlockLength': '250000'}))
        self.assertIsNone(self.length({'minGAFBlockLength': '250000', 'endPins': '1',
                                       'endPinMinGAFBlockLength': '500000'}))
        self.assertIsNone(self.length({'minGAFBlockLength': '0', 'endPins': '1'}))
        self.assertIsNone(self.length({'endPins': '1'}))

    def test_default_config(self):
        from cactus.shared.common import cactusRootPath
        node = ET.parse(os.path.join(cactusRootPath(), 'cactus_progressive_config.xml')).getroot().find('graphmap')
        self.assertIsNone(pinned_block_length(node))
        node.set('endPins', '1')
        self.assertEqual(pinned_block_length(node), 0)


class TestBlockFilter(unittest.TestCase):
    """ the PAF line filter (cactus_graphmap.filter_paf_lines()) with pinned contigs """

    def setUp(self):
        self.work_dir = tempfile.mkdtemp(prefix='end_pinsTest_')

    def tearDown(self):
        shutil.rmtree(self.work_dir)

    @staticmethod
    def line(query, query_len, start, end, block, mapq=60, target='id=_MINIGRAPH_|s1'):
        n = end - start
        return '\t'.join(map(str, [query, query_len, start, end, '+', target, 10 ** 7, start, end, n, n, mapq,
                                    'gl:i:{}'.format(block), 'gi:f:1.000', 'tp:A:P'])) + '\n'

    def run_filter(self, lines, **kwargs):
        from cactus.refmap.cactus_graphmap import filter_paf_lines
        paf = os.path.join(self.work_dir, 'in.paf')
        out = os.path.join(self.work_dir, 'out.paf')
        with open(paf, 'w') as f:
            f.writelines(lines)
        read, kept = filter_paf_lines(paf, out, 250000, 5, 0.5, 0, -1, reference='REF', **kwargs)
        with open(out) as f:
            return f.readlines(), read, kept

    def lines(self):
        long_piece = [self.line('id=A|a1', 400000, 0, 3000, 3000), self.line('id=A|a1', 400000, 3000, 190000, 187000),
                      self.line('id=A|a1', 400000, 210000, 400000, 190000)]
        whole = [self.line('id=B|b1', 5000000, 0, 300000, 300000), self.line('id=B|b1', 5000000, 300000, 320000, 20000)]
        short = [self.line('id=C|c1', 30000, 0, 3000, 3000)]
        ref = [self.line('id=REF|chr1', 400000, 0, 1000, 1000)]
        low_mapq = [self.line('id=A|a1', 400000, 190000, 195000, 5000, mapq=1)]
        return long_piece, whole, short, ref, low_mapq

    def test_without_pins(self):
        """ every block under 250 kb of a contig longer than that goes, and a contig with no other goes with them """
        long_piece, whole, short, ref, low_mapq = self.lines()
        out, read, kept = self.run_filter(long_piece + whole + short + ref + low_mapq)
        self.assertEqual(out, whole[:1] + short + ref)
        self.assertEqual(read['id=A|a1'], 4)
        self.assertNotIn('id=A|a1', kept)

    def test_pinned_contig_keeps_its_blocks(self):
        long_piece, whole, short, ref, low_mapq = self.lines()
        out, read, kept = self.run_filter(long_piece + whole + short + ref + low_mapq, pinned={'id=A|a1'},
                                          pin_min_block=0)
        # the other contigs are filtered as before, and the pinned one by everything but the block length
        self.assertEqual(out, long_piece + whole[:1] + short + ref)
        self.assertEqual(kept['id=A|a1'], 3)

    def test_pinned_block_length(self):
        long_piece, whole, short, ref, low_mapq = self.lines()
        out, _, _ = self.run_filter(long_piece + whole, pinned={'id=A|a1'}, pin_min_block=10000)
        self.assertEqual(out, long_piece[1:] + whole[:1])

    def test_short_pinned_contig(self):
        """ a pinned contig no longer than minGAFBlockLength is exempt as it is: its lines stay with the others """
        long_piece, whole, short, ref, low_mapq = self.lines()
        pinned_paf = os.path.join(self.work_dir, 'pinned.paf')
        out, _, _ = self.run_filter(whole + short + ref, pinned={'id=C|c1'}, pin_min_block=0,
                                    pinned_paf_path=pinned_paf)
        self.assertEqual(out, whole[:1] + short + ref)
        self.assertEqual(os.path.getsize(pinned_paf), 0)

    def test_pinned_lines_apart(self):
        """ given a second file, the pinned contigs' lines go there, for an overlap filter of their own """
        long_piece, whole, short, ref, low_mapq = self.lines()
        pinned_paf = os.path.join(self.work_dir, 'pinned.paf')
        out, _, kept = self.run_filter(long_piece + whole + short + ref + low_mapq, pinned={'id=A|a1'},
                                       pin_min_block=0, pinned_paf_path=pinned_paf)
        self.assertEqual(out, whole[:1] + short + ref)
        with open(pinned_paf) as f:
            self.assertEqual(f.readlines(), long_piece)
        self.assertEqual(kept['id=A|a1'], 3)


class TestHelpers(unittest.TestCase):

    def test_low_complexity(self):
        for s in ('AAAAAAAAAAAAAAAAAAAA', 'CCCTAACCCTAACCCTAACC', 'ACGTACGTAAACGTACGTAA'):
            self.assertTrue(low_complexity(s), s)
        for s in ('ACGTTGCAAGGCTTAGCATC', 'CCCTAACCCTAACCCTAACG', 'ACGTACGTAACACGTACGTA'):
            self.assertFalse(low_complexity(s), s)

    def test_telomere_end(self):
        for name, s in CHM13_ENDS.items():
            self.assertFalse(low_complexity(s[:20]), name)
            self.assertTrue(telomere_end(s, 20), name)
        rng = random.Random(4)
        for g in DEFAULT_MOTIFS:
            unit = rc(g)
            for i in range(len(unit)):   # in any phase
                self.assertTrue(telomere_end((unit * 30)[i:], 20), (g, i))
            # read the wrong way, next to an anchor, or an anchor's own sequence
            self.assertFalse(telomere_end(g * 30, 20), g)
            self.assertFalse(telomere_end(random_dna(rng, 31) + unit * 30, 20), g)
            self.assertFalse(telomere_end(unit * 4 + random_dna(rng, 200), 20), g)
        self.assertFalse(any(telomere_end(random_dna(rng, 200), 20) for _ in range(2000)))
        self.assertFalse(telomere_end('', 20))

    def test_shared_prefix(self):
        rng = random.Random(3)
        for _ in range(200):
            a = random_dna(rng, rng.randrange(0, 60))
            b = a[:rng.randrange(0, len(a) + 1)] + random_dna(rng, rng.randrange(0, 60))
            limit = rng.randrange(0, 80)
            expected = 0
            while expected < min(limit, len(a), len(b)) and a[expected] == b[expected]:
                expected += 1
            self.assertEqual(shared_prefix(a, b, limit), expected)


if __name__ == '__main__':
    unittest.main()
