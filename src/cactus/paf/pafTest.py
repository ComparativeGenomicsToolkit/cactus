#!/usr/bin/env python3

"""
Copyright (C) 2009-2021 by Benedict Paten (benedictpaten@gmail.com)

Released under the MIT license, see LICENSE.txt
"""

import unittest
from sonLib.bioio import newickTreeParser
from cactus.paf.paf import *
from cactus.paf.last_scoring import apply_long_gap, apply_scores_to_config, abpoa_exact_depth, parse_train_file
from cactus.paf.last_scoring import write_pair_hmm_train_file, pick_train_partners, minigraph_wfa_penalties
from cactus.paf.pair_hmm_training import maximise, combined_gap, LONG_GAP_OPEN, LONG_GAP_EXTEND
from cactus.paf.local_alignment import chain_alignments_splitting_ingroups_and_outgroups
from cactus.paf.local_alignment import chain_tile_trim_filter_one_contig
from cactus.paf.local_alignment import chain_alignments, paf_query_bases
from cactus.paf.local_alignment import CHAIN_MEM_PER_PAF_BYTE, CHAIN_MEM_PER_QUERY_BASE
from cactus.shared.common import makeURL, cactusRootPath, cactus_call
from toil.common import Toil
from toil.job import Job
from toil.realtimeLogger import RealtimeLogger
import collections
import itertools
import logging
import os
import shutil
import tempfile
import types
import unittest.mock
import xml.etree.ElementTree as ET

class TestCase(unittest.TestCase):
    def setUp(self):
        self.tree_string = "((simCow:0.1,simDog:0.2)anc1:0.3,(simChimp:0.4,simHuman:0.5)anc2:0.2)anc0:0.1;"
        self.tree = newickTreeParser(self.tree_string)

    def test_get_event_pairs(self):
        leaves = get_leaves(self.tree)
        self.assertEqual(6, len(list(get_event_pairs(self.tree, leaves))))
        distances = get_distances(self.tree)
        for species_a, species_b, distance in get_event_pairs(self.tree, leaves):
            self.assertTrue(species_a in leaves)
            self.assertTrue(species_b in leaves)
            self.assertEqual(distances[(species_a, species_b)], distance)

    def test_get_distances(self):
        distances = get_distances(self.tree)
        cow = get_node(self.tree, "simCow")
        human = get_node(self.tree, "simHuman")
        dog = get_node(self.tree, "simDog")
        anc2 = get_node(self.tree, "anc2")
        self.assertAlmostEqual(distances[(cow, human)], 0.1+0.3+0.5+0.2)
        self.assertAlmostEqual(distances[(cow, dog)], 0.1+0.2)
        self.assertAlmostEqual(distances[(dog, cow)], 0.1+0.2)
        self.assertAlmostEqual(distances[(anc2, human)], 0.5)
        self.assertAlmostEqual(distances[(anc2, cow)], 0.1+0.3+0.2)

    def test_get_node(self):
        for i in "simCow", "simDog", "simChimp", "simHuman", "anc1", "anc2", "anc0":
            self.assertEqual(i, get_node(self.tree, i).iD)

    def test_get_subtree_nodes(self):
        self.assertEqual({ "simCow", "simDog", "simChimp", "simHuman", "anc1", "anc2", "anc0" }, { i.iD for i in get_subtree_nodes(self.tree) })

    def test_get_leaves(self):
        self.assertEqual({ "simCow", "simDog", "simChimp", "simHuman" }, { i.iD for i in get_leaves(self.tree) })

class ChainSecondariesTest(unittest.TestCase):
    """ the secondary alignments chain_tile_trim_filter_one_contig outputs with <blast outputSecondaryAlignments="1">:
    the alignments paffy tile puts above level 1, and the primaries whose chains score too low.  It needs paffy on the
    PATH """
    LENGTH = 100000
    ALN_LEN = 45000

    class FileStore:
        """ just enough of a toil file store, its file ids are paths """
        def __init__(self, work_dir):
            self.work_dir = work_dir
        def getLocalTempDir(self):
            return tempfile.mkdtemp(dir=self.work_dir)
        def readGlobalFile(self, file_id, path=None):
            return shutil.copyfile(file_id, path) if path else file_id
        def writeGlobalFile(self, path):
            return path
        def deleteGlobalFile(self, file_id):
            pass

    def setUp(self):
        self.work_dir = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.work_dir)
        env = unittest.mock.patch.dict(os.environ, {'CACTUS_BINARIES_MODE': 'local'})
        env.start()
        self.addCleanup(env.stop)

    def _chain(self, output_secondaries, tags=()):
        """ return {(query contig, target genome, tp tag)}, given the alignments with the extra tags """
        input_path = os.path.join(self.work_dir, 'input.paf')
        with open(input_path, 'w') as paf_file:
            # chr1 aligns to A and, less well, to B over the same bases, so B's alignment is tiled above A's.  chr2's
            # only alignment, to C, is too short to chain to minPrimaryChainScore
            for contig, target, length, identity, score in [('chr1', 'A', self.ALN_LEN, 0.95, 40000),
                                                            ('chr1', 'B', self.ALN_LEN, 0.80, 20000),
                                                            ('chr2', 'C', 5000, 0.95, 4000)]:
                matches = int(length * identity)
                paf_file.write('\t'.join(str(x) for x in [
                    'id=Q|' + contig, self.LENGTH, 0, length, '+', 'id={}|chr1'.format(target), self.LENGTH, 0, length,
                    matches, length, 255] + list(tags) + ['AS:i:{}'.format(score),
                                                          'cg:Z:{}={}X'.format(matches, length - matches)]) + '\n')
        params = ET.parse(os.path.join(cactusRootPath(), 'cactus_progressive_config.xml')).getroot()
        params.find('blast').attrib['outputSecondaryAlignments'] = str(int(output_secondaries))
        job = types.SimpleNamespace(fileStore=self.FileStore(self.work_dir), memory=2**30)
        with open(chain_tile_trim_filter_one_contig(job, input_path, 'Anc0', params)) as paf_file:
            return {(toks[0].split('|')[1], toks[5].split('|')[0][3:], [t[5:] for t in toks[12:] if t.startswith('tp:A:')][0])
                    for toks in (line.rstrip('\n').split('\t') for line in paf_file)}

    def test_secondaries(self):
        self.assertEqual(self._chain(output_secondaries=True), {('chr1', 'A', 'P'), ('chr1', 'B', 'S'), ('chr2', 'C', 'S')})

    def test_secondaries_tagged_primary(self):
        """ minimap2 tags its alignments tp:A:P, which paffy keeps whatever level it tiles them at """
        self.assertEqual(self._chain(output_secondaries=True, tags=['tp:A:P']),
                         {('chr1', 'A', 'P'), ('chr1', 'B', 'S'), ('chr2', 'C', 'S')})

    def test_no_secondaries(self):
        self.assertEqual(self._chain(output_secondaries=False), {('chr1', 'A', 'P')})

    def test_tagged_by_mapper(self):
        """ minimap2 tags the alignments it did not pick tp:A:S and inversions tp:A:I (and the inverted copies keep the
        tag), but a primary is whatever paffy tile puts at level 1, with or without secondaries """
        for tag in ['tp:A:S', 'tp:A:I']:
            with self.subTest(tag=tag):
                self.assertEqual(self._chain(output_secondaries=True, tags=[tag]),
                                 {('chr1', 'A', 'P'), ('chr1', 'B', 'S'), ('chr2', 'C', 'S')})
                self.assertEqual(self._chain(output_secondaries=False, tags=[tag]), {('chr1', 'A', 'P')})

class ChainMemoryTest(unittest.TestCase):
    """ the memory chain_alignments requests for each chain_tile_trim_filter_one_contig it schedules.  paffy tile
    keeps a count for every base of every query sequence in its input, however few the alignments, so the request
    has to grow with those sequences as well as with the paf.  It needs paffy on the PATH """
    QUERIES = {'id=Q|big': 30000000, 'id=Q|small1': 4000000, 'id=Q|small2': 5000000, 'id=Q|small3': 3000000}
    TARGETS = {'id=T|chr1': 50000000}
    ALN_LEN = 1000

    class Job:
        """ just enough of a toil job to schedule on: it keeps the children it is given """
        def __init__(self, work_dir):
            self.fileStore = ChainSecondariesTest.FileStore(work_dir)
            self.memory = 2**30
            self.children = []
        def addChildJobFn(self, fn, *args, **kwargs):
            self.children.append((fn, args, kwargs))
            return types.SimpleNamespace(rv=lambda: None)
        def addFollowOnJobFn(self, fn, *args, **kwargs):
            return types.SimpleNamespace(rv=lambda: None)

    def setUp(self):
        self.work_dir = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.work_dir)
        self._set_env(max_memory=2**40, default_memory=1)

    def _set_env(self, max_memory, default_memory):
        # cactus sets these from its command line
        env = unittest.mock.patch.dict(os.environ, {'CACTUS_BINARIES_MODE': 'local',
                                                    'CACTUS_MAX_MEMORY': str(max_memory),
                                                    'CACTUS_DEFAULT_MEMORY': str(default_memory)})
        env.start()
        self.addCleanup(env.stop)

    def _write_paf(self):
        """ write a few alignments of each query to the target, and return the path """
        paf_path = os.path.join(self.work_dir, 'in.paf')
        with open(paf_path, 'w') as paf_file:
            for query, query_length in self.QUERIES.items():
                for start in 0, 2 * self.ALN_LEN:
                    paf_file.write('\t'.join(str(x) for x in [
                        query, query_length, start, start + self.ALN_LEN, '+',
                        'id=T|chr1', self.TARGETS['id=T|chr1'], start, start + self.ALN_LEN,
                        self.ALN_LEN, self.ALN_LEN, 255, 'AS:i:900', 'cg:Z:{}='.format(self.ALN_LEN)]) + '\n')
        return paf_path

    def _schedule(self, include_inverted, split):
        """ run chain_alignments on _write_paf's alignments and return, for each chain_tile_trim_filter_one_contig
        it schedules, (the query sequences of its input, the input's size, the memory requested) """
        paf_path = self._write_paf()
        params = ET.parse(os.path.join(cactusRootPath(), 'cactus_progressive_config.xml')).getroot()
        if split:
            # split whatever the size: a file for each contig of 10 Mb or more, the shorter ones in files of up to 10 Mb
            params.find('blast').set('chainSplitMinSize', '0')
            params.find('blast').set('chainContigGroupSize', '10000000')
        job = self.Job(self.work_dir)
        chain_alignments(job, [paf_path], ['Anc0-Q_vs_T'], 'Anc0', params,
                         include_inverted_alignments=include_inverted, delete_inputs=False)
        scheduled = []
        for fn, args, kwargs in job.children:
            self.assertIs(fn, chain_tile_trim_filter_one_contig)
            with open(args[0]) as paf_file:
                scheduled.append(({line.split('\t')[0] for line in paf_file}, os.path.getsize(args[0]),
                                  kwargs['memory']))
        return scheduled

    def _check_memory(self, scheduled):
        lengths = dict(self.QUERIES, **self.TARGETS)
        for queries, paf_size, memory in scheduled:
            self.assertEqual(memory, CHAIN_MEM_PER_PAF_BYTE * paf_size +
                             CHAIN_MEM_PER_QUERY_BASE * sum(lengths[query] for query in queries), queries)

    def test_paf_query_bases(self):
        """ each query sequence is counted once, however many alignments it has """
        paf_path = os.path.join(self.work_dir, 'q.paf')
        with open(paf_path, 'w') as paf_file:
            for query, query_length in [('a', 1000), ('b', 500), ('a', 1000)]:
                paf_file.write('{}\t{}\t0\t100\t+\tt\t7000\t0\t100\t100\t100\t255\n'.format(query, query_length))
        self.assertEqual(paf_query_bases(paf_path), 1500)
        open(paf_path, 'w').close()
        self.assertEqual(paf_query_bases(paf_path), 0)

    def test_unsplit(self):
        """ one job for the whole paf: every query in it counts, and with the inverted alignments so does the target """
        for include_inverted in False, True:
            with self.subTest(include_inverted=include_inverted):
                scheduled = self._schedule(include_inverted, split=False)
                self.assertEqual([queries for queries, paf_size, memory in scheduled],
                                 [set(self.QUERIES) | (set(self.TARGETS) if include_inverted else set())])
                self._check_memory(scheduled)

    def test_split(self):
        """ one job per paffy split_file output: a long contig on its own, or a group of short ones.  Each job's
        request counts only the contigs of its file, and is far more than a multiple of the few hundred bytes of paf """
        scheduled = self._schedule(include_inverted=True, split=True)
        self.assertEqual(sorted(sorted(queries) for queries, paf_size, memory in scheduled),
                         [['id=Q|big'], ['id=Q|small1', 'id=Q|small2'], ['id=Q|small3'], ['id=T|chr1']])
        self._check_memory(scheduled)
        for queries, paf_size, memory in scheduled:
            self.assertGreater(memory, 1000 * paf_size)

    def test_split_order(self):
        """ split_file is streamed the alignments then their inverses, without writing either out, and each file it
        writes has the lines of its contigs in that order: as before, when it read both from one file """
        paf_path = self._write_paf()
        # and the other way round, so that there are contigs with lines from both
        with open(paf_path, 'a') as paf_file:
            for start in 0, 2 * self.ALN_LEN:
                paf_file.write('\t'.join(str(x) for x in [
                    'id=T|chr1', self.TARGETS['id=T|chr1'], start + 5 * self.ALN_LEN, start + 6 * self.ALN_LEN, '-',
                    'id=Q|big', self.QUERIES['id=Q|big'], start + 5 * self.ALN_LEN, start + 6 * self.ALN_LEN,
                    self.ALN_LEN, self.ALN_LEN, 255, 'AS:i:900', 'cg:Z:{}='.format(self.ALN_LEN)]) + '\n')
        job = self.Job(self.work_dir)
        params = ET.parse(os.path.join(cactusRootPath(), 'cactus_progressive_config.xml')).getroot()
        params.find('blast').set('chainSplitMinSize', '0')
        chain_alignments(job, [paf_path], ['Anc0-Q_vs_T'], 'Anc0', params, delete_inputs=False)
        with open(paf_path) as paf_file:
            lines = list(paf_file)
        lines += cactus_call(parameters=['paffy', 'invert', '--inputFile', paf_path], check_output=True).splitlines(True)
        split_line_count = 0
        for fn, args, kwargs in job.children:
            with open(args[0]) as paf_file:
                split_lines = list(paf_file)
            queries = {line.split('\t')[0] for line in split_lines}
            self.assertEqual(split_lines, [line for line in lines if line.split('\t')[0] in queries])
            split_line_count += len(split_lines)
        self.assertEqual(split_line_count, len(lines))

    def test_clamped(self):
        """ the request still honours --defaultMemory and --maxMemory """
        self._set_env(max_memory=2**40, default_memory=2**32)
        self.assertEqual([memory for queries, paf_size, memory in self._schedule(False, split=False)], [2**32])
        self._set_env(max_memory=2**20, default_memory=1)
        self.assertEqual([memory for queries, paf_size, memory in self._schedule(False, split=False)], [2**20])

class LastScoringTest(unittest.TestCase):
    """ how a last-train model is scaled for abPOA (cactus.paf.last_scoring) """
    ROWS = {'A': [5, -32, -26, -34], 'C': [-32, 7, -30, -26], 'G': [-26, -30, 7, -32], 'T': [-34, -26, -32, 5]}

    def model(self, gap_open, gap_extend):
        # the HPRC oct9 CHM13 chr2 model's matrix (that chromosome learned an extension of 2, the rest 1)
        d = {i: dict(zip('ACGT', self.ROWS[i])) for i in 'ACGT'}
        d['GAP-OPEN'], d['GAP-EXTEND'] = gap_open, gap_extend
        return d

    @staticmethod
    def gaps(d):
        return d['GAP-OPEN'], d['GAP-EXTEND'], d['GAP-OPEN-2'], d['GAP-EXTEND-2']

    @staticmethod
    def config():
        return ET.fromstring('<cactus><bar><poa partialOrderAlignmentWindow="10000" partialOrderAlignmentTrainedGapOpen2Factor="3" '
                             'partialOrderAlignmentTrainedGapExtension2Factor="30"/><minipoa/></bar></cactus>')

    @staticmethod
    def write_train(path, gap_open, gap_extend, rows):
        with open(path, 'w') as f:
            f.write('#last -a {0}\n#last -A {0}\n#last -b {1}\n#last -B {1}\n'.format(gap_open, gap_extend))
            f.write('       A      C      G      T\n')
            for i in 'ACGT':
                f.write('{} {}\n'.format(i, ' '.join(str(v) for v in rows[i])))

    def test_extension_one_unchanged(self):
        # the usual model: scaled 30x and nothing else, as before
        d = self.model(43, 1)
        self.assertEqual(apply_long_gap(d, 3, 30), 1)
        self.assertEqual(self.gaps(d), (1290, 30, 3870, 1))
        self.assertEqual(d['A']['C'], -960)

    def test_extension_two_reduced(self):
        # scaled 30x, every score is even: halved, the same model with abPOA's usual extension of 30
        d = self.model(43, 2)
        self.assertEqual(apply_long_gap(d, 3, 30), 2)
        self.assertEqual(self.gaps(d), (645, 30, 1935, 1))
        self.assertEqual([d['A'][j] for j in 'ACGT'], [75, -480, -390, -510])

    def test_reduction_is_exact(self):
        # whatever the extension, the result is the 30x model divided by a common factor
        for ext in range(1, 9):
            d, ref = self.model(43, ext), self.model(43, ext)
            div = apply_long_gap(d, 3, 30)
            self.assertEqual(div, {1: 1, 2: 2, 3: 3, 4: 2, 5: 5, 6: 6, 7: 1, 8: 2}[ext])
            self.assertEqual(self.gaps(d), (43 * 30 // div, ext * 30 // div, 43 * 90 // div, ext // div))
            for i in 'ACGT':
                for j in 'ACGT':
                    self.assertEqual(d[i][j] * div, ref[i][j] * 30)

    def test_config_gets_reduced_scores(self):
        root = self.config()
        apply_scores_to_config(self.model(43, 2), root, label='chr2')
        poa, minipoa = root.find('bar/poa'), root.find('bar/minipoa')
        self.assertEqual([poa.attrib['partialOrderAlignmentGapOpenPenalty1'], poa.attrib['partialOrderAlignmentGapExtensionPenalty1'],
                          poa.attrib['partialOrderAlignmentGapOpenPenalty2'], poa.attrib['partialOrderAlignmentGapExtensionPenalty2']],
                         ['645', '30', '1935', '1'])
        self.assertEqual(poa.attrib['partialOrderAlignmentSubMatrix'].split()[:5], ['75', '-480', '-390', '-510', '-390'])
        self.assertEqual((minipoa.attrib['minipoaGapOpenPenalty'], minipoa.attrib['minipoaGapExtensionPenalty']), ('645', '30'))

    def test_config_log(self):
        # dividing a model is exact, so nothing is warned about, and the override line keeps the prefix logs are grepped for
        RealtimeLogger.getLogger()  # outside a workflow its first use sets it to CRITICAL, which would undo assertLogs
        with self.assertLogs('toil-rt', level='INFO') as logs:
            apply_scores_to_config(self.model(43, 2), self.config(), label='chr2')
        self.assertEqual([r.getMessage() for r in logs.records if r.levelno >= logging.WARNING], [])
        override = [r.getMessage() for r in logs.records if r.getMessage().startswith(
            'Overriding abPOA scores with trained values: GapOpen 645; GapExtend 30; GapOpen2 1935; GapExtend2 1; SubMatrix 75 ')]
        self.assertEqual(len(override), 1)
        self.assertIn('chr2: learned gap extension 2; all scores multiplied by 30, then divided by their common factor 2', override[0])

    def test_exact_depth(self):
        # abPOA's own numbers for a trained model at the 10 kb window: far beyond any window's graph
        d = self.model(47, 1)
        apply_long_gap(d, 3, 30)
        mat = [d[i][j] for i in 'ACGT' for j in 'ACGT'] + [-990, 210, -990, 210, 150]
        self.assertGreater(abpoa_exact_depth(mat, *self.gaps(d), 10000), 100 * 10000)
        # four times the scores leaves less than 50 windows of depth, which is warned about
        self.assertLess(abpoa_exact_depth([4 * v for v in mat], *[4 * g for g in self.gaps(d)], 10000), 50 * 10000)
        # convex gaps whose two pieces have the same open + extension (110): the larger extension (60) still counts,
        # as in abPOA's simd_abpoa_score_range(), which gives this depth
        self.assertEqual(abpoa_exact_depth([10 if i % 6 == 0 else -20 for i in range(25)], 100, 10, 50, 60, 10000), 19509843)

    def test_unusable_model_rejected(self):
        # an extension below 1, a negative open, or any match score of 0 or less (here A and T, the others positive)
        zero_at = {i: [0 if i == j and i in 'AT' else v for j, v in zip('ACGT', self.ROWS[i])] for i in 'ACGT'}
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, 'model.train')
            self.write_train(path, 43, 1, self.ROWS)
            self.assertEqual(parse_train_file(path)['GAP-EXTEND'], 1)
            for gap_open, gap_extend, rows in [(43, 0, self.ROWS), (-1, 1, self.ROWS), (43, 1, zero_at)]:
                self.write_train(path, gap_open, gap_extend, rows)
                with self.assertRaises(RuntimeError):
                    parse_train_file(path)

class PairHmmTrainFileTest(unittest.TestCase):
    """ how a cPecan pair HMM becomes a .train file and abPOA's scores (cactus.paf.last_scoring) """

    @staticmethod
    def hmm(short_open=1e-4, short_extend=0.5, long_open=3e-5, long_extend=0.9565, identity=0.998):
        # five states, match and a short and a long gap in each sequence; transitions[from * 5 + to]
        T = [[0.0] * 5 for _ in range(5)]
        T[0] = [1 - 2 * short_open - 2 * long_open, short_open, short_open, long_open, long_open]
        for g in (1, 2):
            T[g][g], T[g][0] = short_extend, 1 - short_extend
        for g in (3, 4):
            T[g][g], T[g][0] = long_extend, 1 - long_extend
        # transitions twice as likely as each transversion, A/T a little commoner than C/G
        freq = {0: 0.27, 1: 0.23, 2: 0.23, 3: 0.27}
        match = [[freq[x] * identity if x == y else (1 - identity) * (2 if (x + y) % 2 == 0 else 1) / 16
                  for y in range(4)] for x in range(4)]
        total = sum(map(sum, match))
        emissions = [match[x][y] / total for x in range(4) for y in range(4)] + [1 / 16] * 64
        return [v for row in T for v in row], emissions

    def write_and_parse(self, tmp, transitions, emissions, **kwargs):
        path = os.path.join(tmp, 'model.train')
        write_pair_hmm_train_file(path, transitions, emissions, 'test', 3, 30, **kwargs)
        return parse_train_file(path)

    def test_trained_long_gap_is_second_piece(self):
        # a long state of 23bp on average is a real long gap: dearer to open, cheaper to extend, and kept as it is
        with tempfile.TemporaryDirectory() as tmp:
            d = self.write_and_parse(tmp, *self.hmm())
        self.assertGreater(d['GAP-OPEN-2'], d['GAP-OPEN'])
        self.assertLess(d['GAP-EXTEND-2'], d['GAP-EXTEND'])
        self.assertNotEqual(d['GAP-OPEN-2'], 3 * d['GAP-OPEN'])
        for i in 'ACGT':
            self.assertGreater(d[i][i], 0)
            for j in 'ACGT':
                self.assertEqual(d[i][j], d[j][i])
        # apply_scores_to_config leaves the two pieces as they are (but for a common factor), where a one-piece model's
        # second piece is made from its first
        root = LastScoringTest.config()
        pieces = LastScoringTest.gaps(dict(d))
        single = d['GAP-OPEN-SINGLE'], d['GAP-EXTEND-SINGLE']
        # one piece for both states: opened more often than the short state alone, and extended more cheaply
        self.assertLess(single[1], d['GAP-EXTEND'])
        apply_scores_to_config(d, root)
        poa = root.find('bar/poa')
        got = [int(poa.attrib[k]) for k in ('partialOrderAlignmentGapOpenPenalty1', 'partialOrderAlignmentGapExtensionPenalty1',
                                            'partialOrderAlignmentGapOpenPenalty2', 'partialOrderAlignmentGapExtensionPenalty2')]
        factor = pieces[0] // got[0]
        self.assertEqual([g * factor for g in got], list(pieces))
        # minipoa gets the gaps as one piece, both states as one (the same factor applied)
        minipoa = root.find('bar/minipoa')
        self.assertEqual(minipoa.attrib['minipoaGapOpenPenalty2'], '0')
        self.assertEqual(int(minipoa.attrib['minipoaGapOpenPenalty']) * factor, single[0])
        self.assertEqual(int(minipoa.attrib['minipoaGapExtensionPenalty']) * factor, single[1])

    def test_single_gap_for_minigraph(self):
        # minigraph's penalties come from the gaps as one piece: with the short state's alone (2bp on average, so a
        # dear extension, which everything is divided by) the mismatch and gap open would come out far lower
        with tempfile.TemporaryDirectory() as tmp:
            d = self.write_and_parse(tmp, *self.hmm(short_open=1.3e-4, short_extend=0.525, long_open=3e-5, long_extend=0.9565))
        short_only = dict(d)
        del short_only['GAP-OPEN-SINGLE'], short_only['GAP-EXTEND-SINGLE']
        x, o, e = minigraph_wfa_penalties(d)
        x_short, o_short, _ = minigraph_wfa_penalties(short_only)
        self.assertEqual(e, 1)
        self.assertGreater(x, x_short)
        self.assertGreater(o, o_short)

    def test_short_long_state_falls_back(self):
        # a "long" state of under 10bp on average is a second short gap: the first piece is both states as one, and
        # the second is made from it with the factors, as apply_long_gap makes one
        with tempfile.TemporaryDirectory() as tmp:
            d = self.write_and_parse(tmp, *self.hmm(long_extend=0.79))
            held = self.write_and_parse(tmp, *self.hmm(), long_gap_trained=False)
        self.assertEqual((d['GAP-OPEN-2'], d['GAP-EXTEND-2']), (3 * d['GAP-OPEN'], max(1, d['GAP-EXTEND'] // 30)))
        # held at cPecan's default, the long state is not trained, so the second piece is made the same way, from the
        # short state alone
        self.assertEqual((held['GAP-OPEN-2'], held['GAP-EXTEND-2']), (3 * held['GAP-OPEN'], max(1, held['GAP-EXTEND'] // 30)))
        self.assertGreater(held['GAP-EXTEND'], d['GAP-EXTEND'])
        # with no real long gap, the one piece is the first: both states as one, or the short state when held
        self.assertEqual((d['GAP-OPEN-SINGLE'], d['GAP-EXTEND-SINGLE']), (d['GAP-OPEN'], d['GAP-EXTEND']))
        self.assertEqual((held['GAP-OPEN-SINGLE'], held['GAP-EXTEND-SINGLE']), (held['GAP-OPEN'], held['GAP-EXTEND']))

    def test_combined_gap_keeps_mean_length(self):
        transitions, _ = self.hmm(short_open=1e-4, short_extend=0.5, long_open=1e-4, long_extend=0.75)
        open_prob, extend_prob = combined_gap(transitions)
        self.assertAlmostEqual(open_prob, 2e-4)
        # gaps of 2 and 4bp on average, opened as often: 3bp
        self.assertAlmostEqual(1 / (1 - extend_prob), 3.0)

    def test_maximise_holds_long_gap(self):
        # expected counts with a long state that looks like a short one: held at cPecan's unless train_long_gap
        transitions, emissions = self.hmm(long_extend=0.5)
        held, _ = maximise([v * 1000 for v in transitions], [v * 1000 for v in emissions])
        self.assertAlmostEqual(held[0 * 5 + 3], LONG_GAP_OPEN)
        self.assertAlmostEqual(held[3 * 5 + 3], LONG_GAP_EXTEND)
        trained, _ = maximise([v * 1000 for v in transitions], [v * 1000 for v in emissions], train_long_gap=True)
        self.assertAlmostEqual(trained[3 * 5 + 3], 0.5, places=3)
        for t in (held, trained):
            for i in range(5):
                self.assertAlmostEqual(sum(t[i * 5:i * 5 + 3]) + sum(t[i * 5 + 3:i * 5 + 5]), 1.0 if i < 3 else
                                       1.0 + (LONG_GAP_OPEN if t is held else 0.0), places=6)

    def test_pick_train_partners(self):
        # the candidates are the genomes of typical size, in seq_order (by mash distance), and the partners the ones
        # nearest the middle of them; a fragment and an oversized assembly are never picked
        class Fasta:
            def __init__(self, size):
                self.size = size
        sizes = {'ref': 10**8, 'a': 10**8, 'b': 10**8, 'tiny': 10**5, 'c': 10**8, 'd': 10**8, 'huge': 5 * 10**8,
                 'e': 10**8, 'f': 10**8}
        seq_id_map = {name: Fasta(size) for name, size in sizes.items()}
        order = ['ref', 'a', 'b', 'tiny', 'c', 'd', 'huge', 'e', 'f']
        self.assertEqual(pick_train_partners('ref', order, seq_id_map, 4), ['b', 'c', 'd', 'e'])
        self.assertEqual(pick_train_partners('ref', order, seq_id_map, 1), ['d'])
        self.assertEqual(pick_train_partners('ref', order, seq_id_map, 10), ['a', 'b', 'c', 'd', 'e', 'f'])
        self.assertEqual(pick_train_partners('ref', ['ref', 'tiny'], seq_id_map, 4), [])

class IngroupChainingTest(unittest.TestCase):
    """ chain_alignments_splitting_ingroups_and_outgroups on a star of four ingroups that make two mutually closest
    pairs, (A,B) and (C,D), plus an outgroup O.  Chained all together, the six ingroup pairs let each base keep only
    its best partner, so the primaries never align the pairs to each other.  The pair secondaries made for
    multifurcations do.  This runs small Toil workflows, and needs paffy on the PATH. """
    GENOMES = ['A', 'B', 'C', 'D']
    CHERRIES = [{'A', 'B'}, {'C', 'D'}]
    LENGTH = 100000
    STARTS = (0, 50000)
    ALN_LEN = 45000

    def setUp(self):
        self.work_dir = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.work_dir)
        # cactus sets these from its command line
        env = unittest.mock.patch.dict(os.environ, {'CACTUS_BINARIES_MODE': 'local',
                                                    'CACTUS_MAX_MEMORY': str(2**32),
                                                    'CACTUS_DEFAULT_MEMORY': str(2**28)})
        env.start()
        self.addCleanup(env.stop)

    def _write_paf(self, name, query, target, identity, score_per_kb):
        """ two colinear alignments of query to target, as lastz would give for a pair of genomes, with their
        mismatches in the middle so that paffy trim leaves them whole """
        path = os.path.join(self.work_dir, name + '.paf')
        with open(path, 'w') as paf_file:
            for start in self.STARTS:
                matches = int(self.ALN_LEN * identity)
                paf_file.write('\t'.join(str(x) for x in [
                    'id={}|chr1'.format(query), self.LENGTH, start, start + self.ALN_LEN, '+',
                    'id={}|chr1'.format(target), self.LENGTH, start, start + self.ALN_LEN,
                    matches, self.ALN_LEN, 255, 'AS:i:{}'.format(score_per_kb * self.ALN_LEN // 1000),
                    'cg:Z:{}={}X{}='.format(matches // 2, self.ALN_LEN - matches, matches - matches // 2)]) + '\n')
        return path

    def _chain_lines(self, pair_secondaries, output_secondaries=False):
        """ chain the star's alignments and return [(query genome, target genome, tp tag, aligned query bases)], in the
        order of the output """
        params = ET.parse(os.path.join(cactusRootPath(), 'cactus_progressive_config.xml')).getroot()
        params.find('blast').set('outputSecondaryAlignments', '1' if output_secondaries else '0')
        # one file per ingroup pair, the first of the pair the target, as make_paf_alignments makes them
        ingroup_paths, ingroup_names, ingroup_distances = [], [], []
        for a, b in itertools.combinations(self.GENOMES, 2):
            cherry = {a, b} in self.CHERRIES
            ingroup_paths.append(self._write_paf('{}_vs_{}'.format(a, b), b, a, 0.95 if cherry else 0.80,
                                                 900 if cherry else 500))
            ingroup_names.append('Anc0-{}_vs_{}'.format(a, b))
            ingroup_distances.append(0.1 if cherry else 0.3)
        # the outgroup is the query, the ingroup the target
        outgroup_path = self._write_paf('O_vs_A', 'O', 'A', 0.85, 700)
        run = '{}.{}'.format(int(pair_secondaries), int(output_secondaries))
        out_path = os.path.join(self.work_dir, 'out.{}.paf'.format(run))
        options = Job.Runner.getDefaultOptions(os.path.join(self.work_dir, 'js.{}'.format(run)))
        options.disableCaching = True
        options.maxCores = 2
        # with outputSecondaryAlignments the pairs must not be chained again, so they get no distances to be ordered by,
        # which makes chaining them fail
        with Toil(options) as toil:
            ingroup_ids = [toil.importFile(makeURL(path)) for path in ingroup_paths]
            outgroup_ids = [toil.importFile(makeURL(outgroup_path))]
            out_id = toil.start(Job.wrapJobFn(chain_alignments_splitting_ingroups_and_outgroups,
                                              ingroup_ids, ingroup_names, outgroup_ids, ['Anc0-og_0'], 'Anc0', params,
                                              ingroup_alignment_distances=None if output_secondaries else ingroup_distances,
                                              pair_secondaries=pair_secondaries))
            toil.exportFile(out_id, makeURL(out_path))
        lines = []
        with open(out_path) as paf_file:
            for line in paf_file:
                toks = line.rstrip('\n').split('\t')
                tp = [tok[5:] for tok in toks[12:] if tok.startswith('tp:A:')][0]
                lines.append((toks[0].split('|')[0][3:], toks[5].split('|')[0][3:], tp, int(toks[3]) - int(toks[2])))
        return lines

    def _chain(self, pair_secondaries, output_secondaries=False):
        """ {(query genome, target genome, tp tag): aligned query bases} of _chain_lines """
        pairs = collections.Counter()
        for query, target, tp, aligned in self._chain_lines(pair_secondaries, output_secondaries):
            pairs[(query, target, tp)] += aligned
        return pairs

    PRIMARIES = {('A', 'B', 'P'), ('B', 'A', 'P'), ('C', 'D', 'P'), ('D', 'C', 'P'), ('O', 'A', 'P')}

    def test_pair_secondaries_align_every_ingroup_pair(self):
        pairs = self._chain(pair_secondaries=True)
        aligned = len(self.STARTS) * self.ALN_LEN
        # the primaries are unchanged, and the secondaries add every pair they leave out, once
        self.assertEqual({k for k in pairs if k[2] == 'P'}, self.PRIMARIES)
        self.assertEqual({k for k in pairs if k[2] == 'S'},
                         {(a, b, 'S') for a, b in itertools.permutations(self.GENOMES, 2) if {a, b} not in self.CHERRIES})
        for a, b in itertools.permutations(self.GENOMES, 2):
            self.assertEqual(pairs[(a, b, 'P')] + pairs[(a, b, 'S')], aligned, '{} to {}'.format(a, b))
        self.assertEqual(pairs[('O', 'A', 'P')], aligned)

    def test_pair_secondaries_with_tile_secondaries(self):
        """ with outputSecondaryAlignments="1" the chaining's own secondaries already hold every pair's alignments, so
        the pairs are not chained again """
        lines = self._chain_lines(pair_secondaries=True, output_secondaries=True)
        self.assertEqual(lines, self._chain_lines(pair_secondaries=False, output_secondaries=True))
        self.assertEqual({(query, target, tp) for query, target, tp, aligned in lines},
                         self.PRIMARIES | {(a, b, 'S') for a, b in itertools.permutations(self.GENOMES, 2)
                                           if {a, b} not in self.CHERRIES})

    def test_pooled_chaining_splits_cherries(self):
        """ why multifurcations get pair secondaries: if this starts aligning across the pairs, paffy tile has changed
        and multifurcationPairSecondaries may no longer be needed """
        pairs = self._chain(pair_secondaries=False)
        self.assertEqual(set(pairs), self.PRIMARIES)

if __name__ == '__main__':
    unittest.main()