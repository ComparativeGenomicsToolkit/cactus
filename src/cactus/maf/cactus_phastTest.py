#!/usr/bin/env python3

"""
Unit tests for cactus-phast's phyloFit underflow screen (fit_neutral_model): the SS-file helpers,
and the pilot / screen / check / refit logic with phyloFit replaced by a stand-in that says which
columns underflow.  Also for what cactus-phast, cactus-maf2bigmaf and cactus-hal2maf do for a HAL
format 3 alignment: the check for split rows (needs perl, stand-ins for the other tools), the batches
of intervals, and the memory and walltime for them, for the order that cactus-hal2maf exports intervals in, and for the
sed scripts that rename genomes for mafDuplicateFilter.  Fast and offline -- no phast binaries.

The end-to-end workflows are smoke-tested in test/evolverTest.py.
"""

import argparse
import os
import random
import shlex
import shutil
import subprocess
import tempfile
import unittest
import xml.etree.ElementTree as ElementTree
from collections import Counter
from unittest import mock

import cactus.maf.cactus_hal2maf as cactus_hal2maf
import cactus.maf.cactus_maf2bigmaf as cactus_maf2bigmaf
import cactus.maf.cactus_phast as cactus_phast
import cactus.maf.maf_chunk as maf_chunk
from cactus.maf.cactus_phast import (
    read_ss_header, read_ss_counts, iter_ss_tuples, write_ss_subset, sample_ss_counts,
    fit_neutral_model, hal_local_path, rename_newick, read_genome_renames, column_log2_probs,
    read_colprobs, below)
from cactus.maf.cactus_hal2maf import (
    count_overlapping, genomes_between, get_sed_rename_scripts, hal2maf_workflow, hal3_batches, hal3_maf_memory,
    hal3_maf_output_bytes, hal3_maf_walltime, order_intervals)
from cactus.maf.maf_chunk import chunker_job, judge_split_rows, write_split_rows_check
from cactus.progressive.multiCactusTree import MultiCactusTree
from cactus.shared.common import HAL3_PACK_MAGIC, cactus_walltime, makeURL
from sonLib.nxnewick import NXNewick
from toil.fileStores import FileID


class TestRenameGenomes(unittest.TestCase):

    def test_rename_newick(self):
        tree = '((Homo_sapiens:0.0067,Pan:0.0068)Anc1:0.01,(Homo_sapiens2:0.1,Mus:0.2)Anc2:0.3)Root;'
        self.assertEqual(rename_newick(tree, {'Homo_sapiens': 'hg38', 'Anc2': 'Glires', 'Root': 'R'}),
                         '((hg38:0.0067,Pan:0.0068)Anc1:0.01,(Homo_sapiens2:0.1,Mus:0.2)Glires:0.3)R;')
        # names that look like branch lengths are only matched as names
        self.assertEqual(rename_newick('(a:1,b:1)c;', {'1': 'x', 'a': 'A'}), '(A:1,b:1)c;')

    def test_read(self):
        d = tempfile.mkdtemp()
        try:
            p = os.path.join(d, 'r.txt')
            with open(p, 'w') as f:
                f.write('# HAL name, MAF name\nHomo_sapiens\thg38\n\nMus_musculus mm39  # mouse\n')
            self.assertEqual(read_genome_renames(p), {'Homo_sapiens': 'hg38', 'Mus_musculus': 'mm39'})
            for bad in ('a b c\n', 'a x\na y\n', 'a x\nb x\n'):
                with open(p, 'w') as f:
                    f.write(bad)
                with self.assertRaises(RuntimeError):
                    read_genome_renames(p)
        finally:
            shutil.rmtree(d)


class FakeJob:
    """ what a job function needs of Toil: a file ID is the path of a file in work_dir """

    def __init__(self, work_dir):
        self.work_dir = work_dir
        self.fileStore = self

    def getLocalTempDir(self):
        return tempfile.mkdtemp(dir=self.work_dir)

    def readGlobalFile(self, file_id, path, mutable=False):
        shutil.copy(file_id, path)

    def writeGlobalFile(self, path):
        return shutil.copy(path, os.path.join(self.getLocalTempDir(), os.path.basename(path)))


class TestSplitRowsCheck(unittest.TestCase):
    """ maf_chunk's write_split_rows_check, the stage that cactus-phast and cactus-maf2bigmaf run ahead
    of mafDuplicateFilter on the MAF of a HAL format 3 alignment, and judge_split_rows """

    HEADER = '##maf version=1 scoring=N/A\n# hal (a:1,b:1)r;\n\n'

    def setUp(self):
        self.work_dir = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.work_dir)

    @staticmethod
    def block(*rows):
        return 'a\n' + ''.join('s\t{}\t{}\t{}\t+\t1000\t{}\n'.format(name, start, len(text.replace('-', '')), text)
                               for name, start, text in rows) + '\n'

    def split_maf(self, lost, bases):
        """ a block with this many bases below the reference row, this many of them only in the shorter of b's rows """
        n = bases - lost
        return self.HEADER + self.block(('a.chr1', 0, bases * 'A'), ('b.chr1', 0, n * 'A' + lost * '-'),
                                        ('b.chr1', 900, n * '-' + lost * 'A'))

    def check(self, *mafs):
        """ run the stage on each, and judge them together: the exit codes, outputs and message """
        work_dir = tempfile.mkdtemp(dir=self.work_dir)
        rcs, outs, message = [], [], ''
        for maf in mafs:
            p = subprocess.run(write_split_rows_check(work_dir), input=maf.encode(), stdout=subprocess.PIPE)
            rcs.append(p.returncode)
            outs.append(p.stdout.decode())
        try:
            judge_split_rows(work_dir, 'some-tool')
        except RuntimeError as e:
            message = str(e)
        return rcs, outs, message

    def assertPasses(self, *mafs):
        self.assertEqual(self.check(*mafs), ([0] * len(mafs), list(mafs), ''))

    def assertRefuses(self, lost, bases, *mafs):
        rcs, outs, message = self.check(*mafs)
        self.assertEqual((rcs, outs), ([0] * len(mafs), list(mafs)))
        self.assertTrue(message.startswith('some-tool: '), message)
        self.assertIn('at least {} of the {} aligned bases'.format(lost, bases), message)
        self.assertIn('--outType single', message)
        return message

    def test_single_copy(self):
        with mock.patch.object(maf_chunk, 'SPLIT_ROWS_MIN_BASES', 0):
            self.assertPasses(self.HEADER + self.block(('a.chr1', 0, 'ACGTACGTACGT'), ('b.chr1', 5, 'ACGT----ACGT'),
                                                       ('c.chr2', 7, '----ACGT----')))
            self.assertPasses(self.HEADER)
            self.assertPasses('')

    def test_paralogs(self):
        # copies of b over the same columns, or inside them: one row has a base in every column that any has
        with mock.patch.object(maf_chunk, 'SPLIT_ROWS_MIN_BASES', 0):
            self.assertPasses(self.HEADER + self.block(('a.chr1', 0, 'ACGTACGTACGT'), ('b.chr1', 5, 'ACGTACGTACGT'),
                                                       ('b.chr1', 500, 'ACGTACGTACG-'), ('b.chr3', 9, '--GTAC------')))

    def test_split_rows(self):
        # b's copy in two rows, either side of an insertion: 12 columns, 6 in either row
        good = self.block(('a.chr1', 0, 'ACGTACGTACGT'), ('b.chr1', 5, 'ACGTACGTACGT'))
        bad = self.block(('a.chr1', 12, 'ACGTACGTACGT'), ('b.chr1', 17, 'ACGTAC------'), ('b.chr1', 90, '------GTACGT'))
        with mock.patch.object(maf_chunk, 'SPLIT_ROWS_MIN_BASES', 0):
            message = self.assertRefuses(6, 24, self.HEADER + good + bad)
            self.assertIn('In 1 blocks (such as the one at a.chr1:12)', message)
            # rows that overlap, neither with all the columns
            self.assertRefuses(4, 16, self.HEADER + self.block(('a.chr1', 0, 'ACGTACGTACGT'), ('b.chr1', 5, 'ACGTACGT----'),
                                                               ('b.chr1', 90, '----ACGTACGT')))
            # one inside a gap of the other
            self.assertRefuses(4, 10, self.HEADER + self.block(('a.chr1', 0, 'ACGTACGTACGT'), ('b.chr1', 5, 'ACG------CGT'),
                                                               ('b.chr1', 90, '----ACGT----')))

    def test_genome_is_the_name_up_to_its_first_dot(self):
        # as for mafDuplicateFilter: GCA_1.2.chr1 and GCA_1.2.chr2 are one genome, GCA_2.1.chr1 another
        ref = ('hg38.chr1', 0, 'ACGTACGTACGT')
        with mock.patch.object(maf_chunk, 'SPLIT_ROWS_MIN_BASES', 0):
            self.assertRefuses(6, 12, self.HEADER + self.block(ref, ('GCA_1.2.chr1', 5, 'ACGTAC------'),
                                                               ('GCA_1.2.chr2', 9, '------GTACGT')))
            self.assertPasses(self.HEADER + self.block(ref, ('GCA_1.2.chr1', 5, 'ACGTAC------'),
                                                       ('GCA_2.1.chr1', 9, '------GTACGT')))

    def test_limits(self):
        # more than 1000 bases
        self.assertPasses(self.split_maf(1000, 10000))
        self.assertRefuses(1001, 10000, self.split_maf(1001, 10000))
        # and more than 0.1% of them
        self.assertPasses(self.split_maf(2000, 2000000))
        self.assertRefuses(2001, 2000000, self.split_maf(2001, 2000000))

    def test_many_small_mafs_are_judged_together(self):
        self.assertPasses(*10 * [self.split_maf(100, 2000)])
        self.assertRefuses(1100, 22000, *11 * [self.split_maf(100, 2000)])
        # one bad one among good ones
        self.assertPasses(self.split_maf(1500, 5000), *20 * [self.split_maf(0, 100000)])
        self.assertRefuses(1500, 1005000, self.split_maf(1500, 5000), *10 * [self.split_maf(0, 100000)])

    def big_maf(self, lost, n_blocks=300):
        """ blocks with 10000 bases below the reference row each, this many of them only in the shorter of b's rows """
        return self.HEADER + n_blocks * self.split_maf(lost, 10000)[len(self.HEADER):]

    def test_big_maf_is_refused_early(self):
        # after 1 of its 3 million bases
        maf = self.big_maf(5000)
        (rc, ), (out, ), message = self.check(maf)
        self.assertEqual(rc, 3)
        self.assertTrue(maf.startswith(out))
        self.assertLess(len(out), 0.35 * len(maf))
        self.assertIn('at least 500000 of the 1000000 aligned bases', message)
        # but read to its end if it is not far over the limit, as the rest may have fewer
        self.assertRefuses(15000, 3000000, self.big_maf(50))
        # or if it is not that long
        self.assertRefuses(495000, 990000, self.big_maf(5000, 99))

    def test_nothing_counted(self):
        # no stage has run, or none got as far as writing its counts, which another error will explain
        judge_split_rows(self.work_dir, 'some-tool')

    def chunk(self, maf, n_chunks, check_split_rows=True):
        """ run cactus-phast's chunker_job for n_chunks chunks, each of them this whole MAF """
        maf_path = os.path.join(self.work_dir, 'in.maf')
        with open(maf_path, 'w') as maf_file:
            maf_file.write(maf)
        bin_dir = os.path.join(self.work_dir, 'bin')
        os.makedirs(bin_dir, exist_ok=True)
        # taffy view -m -r REGION -i MAF, bgzip, and parallel --halt now,fail=1 -j N {}
        for tool, script in (('taffy', 'cat "$6"'), ('bgzip', 'cat'), ('parallel', 'bash -e')):
            with open(os.path.join(bin_dir, tool), 'w') as tool_file:
                tool_file.write('#!/bin/sh\nexec {}\n'.format(script))
            os.chmod(tool_file.name, 0o755)
        chunks = [('chr1', i, i + 1) for i in range(n_chunks)]
        with mock.patch.object(maf_chunk, 'cactus_call', lambda parameters: subprocess.run(parameters, check=True)), \
             mock.patch.dict(os.environ, PATH=bin_dir + os.pathsep + os.environ['PATH']):
            out = chunker_job(FakeJob(self.work_dir), argparse.Namespace(refGenome='a', chunkCores=2), maf_path, maf_path,
                              'in.maf', chunks, filter_cmd='cat', check_split_rows=check_split_rows)
        self.assertEqual([chunk[:3] for chunk in out], chunks)
        for chunk in out:
            with open(chunk[3]) as chunk_file:
                self.assertEqual(chunk_file.read(), maf)

    def test_phast_judges_all_its_chunks_together(self):
        maf = self.split_maf(100, 2000)
        self.chunk(maf, 10)
        with self.assertRaisesRegex(RuntimeError, 'cactus-phast: .*at least 1100 of the 22000 aligned bases'):
            self.chunk(maf, 11)
        self.chunk(maf, 11, check_split_rows=False)
        self.chunk(self.split_maf(0, 2000), 11)
        self.chunk(maf, 0)

    def test_phast_says_why_a_chunk_was_stopped_early(self):
        # not just that the command failed
        with self.assertRaisesRegex(RuntimeError, 'cactus-phast: .*at least 500000 of the 1000000 aligned bases'):
            self.chunk(self.big_maf(5000), 1)

    def bigmaf(self, job_function, maf, genomes=('a', 'b'), ref_genome='a', check_split_rows=True):
        """ run one of cactus-maf2bigmaf's two jobs that read the MAF, with cat for each tool that is not a
        system one.  Returns the text that came out of each of the job's pipelines """
        maf_path = os.path.join(self.work_dir, 'in.maf')
        with open(maf_path, 'w') as maf_file:
            maf_file.write(maf)
        texts = []
        def fake_cactus_call(parameters, outfile=None):
            if isinstance(parameters[0], list):
                commands = [command if command[0] in ('cat', 'perl', 'sed', 'sort') else ['cat'] for command in parameters]
                pipeline = ' | '.join(' '.join(shlex.quote(arg) for arg in command) for command in commands)
                p = subprocess.run(['bash', '-c', 'set -eo pipefail && ' + pipeline], check=True, stdin=subprocess.DEVNULL,
                                   stdout=subprocess.PIPE)
                texts.append(p.stdout.decode())
            else:
                self.assertEqual(parameters[0], 'bedToBigBed')
                open(parameters[-1], 'w').close()
        options = argparse.Namespace(mafFile='in.maf', outFile='out.bb', refGenome=ref_genome, maxRefNFrac=None)
        with mock.patch.object(cactus_maf2bigmaf, 'cactus_call', fake_cactus_call):
            job_function(FakeJob(self.work_dir), maf_path, maf_path, genomes, options, check_split_rows)
        return texts

    def test_maf2bigmaf_refuses_in_both_jobs(self):
        for job_function in cactus_maf2bigmaf.maf2bigmaf, cactus_maf2bigmaf.maf2bigmaf_summary:
            with self.assertRaisesRegex(RuntimeError, 'cactus-maf2bigmaf: .*at least 2000 of the 20000 aligned bases'):
                self.bigmaf(job_function, self.split_maf(2000, 20000))
            # stopped early, it says why, not just that the command failed
            with self.assertRaisesRegex(RuntimeError, 'cactus-maf2bigmaf: .*at least 500000 of the 1000000 aligned bases'):
                self.bigmaf(job_function, self.big_maf(5000))
            self.bigmaf(job_function, self.split_maf(2000, 20000), check_split_rows=False)
            self.bigmaf(job_function, self.split_maf(0, 20000))

    def test_maf2bigmaf_tells_apart_genomes_with_similar_names(self):
        n = 10000
        for names in ('m.1', 'm.2'), ('m_1', 'm.1'):
            maf = self.HEADER + self.block(('a.chr1', 0, 2 * n * 'A'), (names[0] + '.chr1', 0, n * 'A' + n * '-'),
                                           (names[1] + '.chr1', 0, n * '-' + n * 'A'))
            for job_function in cactus_maf2bigmaf.maf2bigmaf, cactus_maf2bigmaf.maf2bigmaf_summary:
                self.bigmaf(job_function, maf, genomes=('a', ) + names)
            # they have their names back in the bigMaf
            texts = self.bigmaf(cactus_maf2bigmaf.maf2bigmaf, maf, genomes=('a', ) + names)
            rows = [line.split('\t')[1] for line in texts[0].split('\n') if line.startswith('s\t')]
            self.assertEqual(sorted(rows), sorted(['a.chr1'] + [name + '.chr1' for name in names]))
        # to mafDuplicateFilter, m.1 and m.2 would be one genome, whose rows cover different columns
        self.assertRefuses(n, 2 * n, maf.replace('m_1', 'm.2'))

    def test_maf2bigmaf_message_has_the_names_of_the_maf(self):
        # its jobs give genomes other names for mafDuplicateFilter
        maf = self.split_maf(2000, 20000).replace('a.chr1', 'GCA_1.2.chr1')
        for job_function in cactus_maf2bigmaf.maf2bigmaf, cactus_maf2bigmaf.maf2bigmaf_summary:
            with self.assertRaisesRegex(RuntimeError, r'the one at GCA_1\.2\.chr1:0\)'):
                self.bigmaf(job_function, maf, genomes=('GCA_1.2', 'b'), ref_genome='GCA_1.2')


class TestSedRenameScripts(unittest.TestCase):
    """ cactus_hal2maf.get_sed_rename_scripts: alphanumeric names for mafDuplicateFilter and hgLoadMafSummary, and back """

    GENOMES = ['hg38', 'mouse_1', 'mouse.1', 'mouse.2', 'mouse', 'mouse.1.2', 'mouse-1', 'dog#1', 'a.b', 'aXb', 'a/b', 'a&b',
               'a\\b', 'a\\.b', 'a*b', 'aab', 'a[b]', 'ab', '^a', 'a$', 'a+b', 'a?b', 'a|b', '(ab)', 'a{2}', 'aa', "a'b", 'a"b']

    def setUp(self):
        self.work_dir = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.work_dir)

    def sed(self, script_path, text):
        return subprocess.run(['sed', '-f', script_path], input=text.encode(), stdout=subprocess.PIPE, check=True).stdout.decode()

    def test_every_genome_gets_its_own_name_and_has_it_back(self):
        for seed in range(5):
            genomes = random.Random(seed).sample(self.GENOMES, len(self.GENOMES))
            maf = ''.join('s\t{}.chr1.x\t0\t4\t+\t9\tACGT\n'.format(genome) for genome in genomes)
            before, after, name_map = get_sed_rename_scripts(self.work_dir, genomes)
            renamed = self.sed(before, maf)
            names = [line.split('\t')[1] for line in renamed.splitlines()]
            self.assertEqual(names, [name_map.get(genome, genome) + '.chr1.x' for genome in genomes])
            self.assertEqual(len(set(name.split('.')[0] for name in names)), len(genomes))
            self.assertEqual(self.sed(after, renamed), maf)
            # the summary, where the genome is a column
            before, after, name_map = get_sed_rename_scripts(self.work_dir, genomes, out_bed=True)
            bed = 'chr1\t0\t4\t{}\t1\n'
            self.assertEqual(self.sed(after, ''.join(bed.format(name_map.get(genome, genome)) for genome in genomes)),
                             ''.join(bed.format(genome) for genome in genomes))

    def test_nothing_to_rename(self):
        self.assertIsNone(get_sed_rename_scripts(self.work_dir, ['hg38', 'simHuman_chr6']))


class TestHal3Batches(unittest.TestCase):
    """ cactus_hal2maf.hal3_batches: the intervals that each hal maf job of cactus-hal2maf exports """

    @staticmethod
    def intervals(*lengths):
        return [('chr{}'.format(i), 0, length) for i, length in enumerate(lengths)]

    def lengths(self, batches):
        return [[end - start for _, start, end in batch] for batch in batches]

    def test_one_batch(self):
        for batch_count in (None, 1):
            self.assertEqual(self.lengths(hal3_batches(self.intervals(5, 0, 7), batch_count)), [[5, 0, 7]])
        self.assertEqual(self.lengths(hal3_batches(self.intervals(100), 8)), [[100]])
        self.assertEqual(self.lengths(hal3_batches(self.intervals(0), 8)), [[0]])

    def test_balance(self):
        self.assertEqual(self.lengths(hal3_batches(self.intervals(10, 10, 10, 10), 2)), [[10, 10], [10, 10]])
        self.assertEqual(self.lengths(hal3_batches(self.intervals(10, 10, 10, 10), 9)), [[10], [10], [10], [10]])
        self.assertEqual(self.lengths(hal3_batches(self.intervals(100, 1, 1, 1), 2)), [[100], [1, 1, 1]])
        self.assertEqual(self.lengths(hal3_batches(self.intervals(1, 1, 1, 100), 2)), [[1, 1, 1], [100]])

    def test_every_interval_once_in_order(self):
        rng = random.Random(1)
        for _ in range(500):
            intervals = self.intervals(*[int(10 ** rng.uniform(0, 6)) - 1 for _ in range(rng.randint(1, 40))])
            batch_count = rng.randint(1, 50)
            batches = hal3_batches(intervals, batch_count)
            self.assertEqual([interval for batch in batches for interval in batch], intervals)
            self.assertLessEqual(len(batches), batch_count)
            self.assertTrue(all(batches))
            sizes = [sum(lengths) for lengths in self.lengths(batches)]
            longest = max(end - start for _, start, end in intervals)
            self.assertLessEqual(max(sizes), sum(sizes) / min(batch_count, len(intervals)) + longest)


class TestOrderIntervals(unittest.TestCase):
    """ cactus_hal2maf.order_intervals: each sequence's intervals together, by start """

    def test_in_order(self):
        # sequences not in alphabetical order; and overlapping, repeated, adjacent and empty intervals: all as they were
        intervals = [('chr2', 0, 100), ('chr2', 50, 80), ('chr2', 50, 60), ('chr2', 50, 60), ('chr2', 60, 90), ('chr2', 95, 95),
                     ('chr2', 95, 120), ('chr10', 5, 10), ('chr1', 0, 10)]
        self.assertEqual(order_intervals(intervals), intervals)
        self.assertEqual(order_intervals([]), [])

    def test_any_order(self):
        self.assertEqual(order_intervals([('chr2', 100, 200), ('chr1', 1000, 1010), ('chr2', 9, 300), ('chr1', 200, 210)]),
                         [('chr2', 9, 300), ('chr2', 100, 200), ('chr1', 200, 210), ('chr1', 1000, 1010)])
        rng = random.Random(1)
        intervals = [('chr1', start, start + rng.randint(0, 200)) for start in range(0, 100000, 100)]
        shuffled = list(intervals)
        rng.shuffle(shuffled)
        self.assertEqual(order_intervals(shuffled), intervals)

    def test_count_overlapping(self):
        # adjacent and empty intervals, and other sequences, do not overlap
        self.assertEqual(count_overlapping([('chr2', 0, 100), ('chr2', 50, 50), ('chr2', 100, 200), ('chr1', 0, 150),
                                            ('chr1', 150, 160)]), 0)
        # repeated, contained, and past the end of the last one but not of the one before
        self.assertEqual(count_overlapping([('chr2', 0, 100), ('chr2', 0, 100), ('chr2', 10, 20), ('chr2', 30, 120),
                                            ('chr2', 120, 130), ('chr1', 10, 20), ('chr1', 19, 30)]), 4)
        self.assertEqual(count_overlapping([]), 0)


class TestHal3Memory(unittest.TestCase):
    """ cactus_hal2maf.hal3_maf_memory, and the genomes that it counts """

    # genomes with rows, genomes read, genomes in the HAL, sequences of those read, cores: the MB that
    # hal maf --singleCopy took, at most
    measured = [(15, 15, 15, 21497, 1, 232), (15, 15, 15, 21497, 6, 1115),                  # apes
                (23, 23, 23, 867042, 1, 740), (23, 23, 23, 867042, 6, 2607), (23, 23, 23, 867042, 8, 3382),     # ten mammals
                (57, 57, 57, 125177, 1, 1314), (57, 57, 57, 125177, 4, 3852), (57, 57, 57, 125177, 6, 5128),    # fish
                (57, 57, 57, 125177, 8, 6381), (29, 57, 57, 125177, 1, 729)]
    # the genomes of the last two, several times over
    copies = [(95, 95, 95, 4235086, 3, 6802), (95, 95, 95, 4235086, 4, 8741), (95, 95, 95, 4235086, 6, 11683),
              (203, 203, 203, 9287152, 3, 12511), (203, 203, 203, 9287152, 4, 15628), (617, 617, 617, 28653405, 1, 16153),
              (273, 273, 273, 550701, 1, 4152), (273, 273, 273, 550701, 4, 13751), (597, 597, 597, 1188987, 1, 8703),
              (617, 1191, 1191, 2359178, 1, 10510), (5, 15, 1191, 31520, 1, 927), (5, 15, 1191, 31520, 3, 2476)]

    @staticmethod
    def memory(n_row_genomes, n_read_genomes, n_genomes, n_sequences, cores):
        return hal3_maf_memory(n_row_genomes, n_read_genomes, n_genomes, n_sequences, argparse.Namespace(batchCores=cores))

    def test_few_genomes(self):
        for cores in (1, 8):
            self.assertEqual(self.memory(5, 9, 15, 0, cores), (2 + cores) * 2**30)
            self.assertEqual(self.memory(23, 23, 23, 10**6, cores), (2 + cores) * 2**30 + 250 * 10**6)
        self.assertEqual(self.memory(5, 9, 15, 0, None), 3 * 2**30)
        self.assertEqual(self.memory(60, 60, 60, 0, 4), 6 * 2**30)
        self.assertEqual(self.memory(61, 61, 61, 0, 4), 2 * 2**30 + 4 * 61 * 17 * 2**20)

    def test_many_genomes(self):
        self.assertEqual(self.memory(577, 1153, 1153, 10**6, 8), 2 * 2**30 + 250 * 10**6 + 8 * (577 * 10 + 1153 * 7) * 2**20)
        self.assertEqual(self.memory(10, 20, 1000, 0, 1), 2 * 2**30 + (10 * 10 + 20 * 4 + 1000 * 3) * 2**20)

    def test_measured(self):
        """ well over what hal maf took, over it for copies of the same genomes too, and never less than what was
        asked for whatever the genomes """
        for measured, margin in ((self.measured, 1.6), (self.copies, 1.08)):
            for *genomes, cores, megabytes in measured:
                memory = self.memory(*genomes, cores)
                self.assertGreater(memory, margin * megabytes * 2**20)
                self.assertGreaterEqual(memory, (2 + cores) * 2**30)

    def test_genomes_between(self):
        tree = MultiCactusTree(NXNewick().parseString('(((a:1,b:1)ab:1,c:1)abc:1,(d:1,e:1)de:1)root;', addImpliedRoots=False))
        for genomes, between in (('a', 'a'), ('a b', 'a b ab'), ('a ab', 'a ab'), ('a c', 'a ab abc c'), ('c b ab', 'c abc ab b'),
                                 ('a d', 'a ab abc root de d'), ('d e', 'd de e'), ('b root', 'b ab abc root'),
                                 ('a b c d e', 'a b ab c abc d e de root')):
            self.assertEqual(genomes_between(tree, set(genomes.split())), set(between.split()))


class TestHal3Walltime(unittest.TestCase):
    """ cactus_hal2maf.hal3_maf_walltime: for --outType single, hal maf works out whole stretches of 500 kb of
    the reference, once each, or a share of them for short intervals """

    lengths = {'chr1': 100000000, 'chr2': 100000000, 'end': 1200000, 'short': 23999, 'longer': 24000}
    lengths.update({'contig{}'.format(i): 10000 for i in range(1000)})

    def secs(self, intervals, out_type='single', cores=1, only_orthologs=False):
        options = argparse.Namespace(batchCores=cores, onlyOrthologs=only_orthologs)
        return hal3_maf_walltime(intervals, ['genome'] * 23, options, out_type, self.lengths)

    def assertStretches(self, intervals, stretches, **options):
        """ single takes 1.8 times norm, and 0.016 s per genome for each stretch more """
        self.assertAlmostEqual(self.secs(intervals, **options),
                               1.8 * self.secs(intervals, 'norm', **options) + 0.016 * 23 * stretches / options.get('cores', 1))

    def test_scattered(self):
        # as measured on ten mammals, with their ancestors: 1.6 s of CPU, 0.5 s of it norm's
        intervals = [('chr1', 16000000 + i * 600000, 16001000 + i * 600000) for i in range(50)]
        self.assertAlmostEqual(self.secs(intervals), 5, delta=0.1)
        for out_type in ('norm', 'raw', 'single-ref'):
            self.assertAlmostEqual(self.secs(intervals, out_type), 0.2, delta=0.1)
        self.assertAlmostEqual(self.secs(intervals, cores=4), 5 / 4, delta=0.1)
        self.assertEqual(self.secs(intervals, cores=None), self.secs(intervals))
        # hal maf --onlyOrthologs has less of a short cut: 7.3 s
        self.assertAlmostEqual(self.secs(intervals, only_orthologs=True), 18.8, delta=0.1)

    def test_dense(self):
        # 2 s of CPU: the two stretches are all in the intervals
        self.assertAlmostEqual(self.secs([('chr1', i * 1000, (i + 1) * 1000) for i in range(25000, 26000)]), 8.3, delta=0.1)
        # 14 s: 20 intervals in each of 50 stretches.  Little less with 3 cores, as they wait for the same stretch
        intervals = [('chr1', i * 25000, i * 25000 + 1000) for i in range(640, 1640)]
        self.assertAlmostEqual(self.secs(intervals), 26, delta=0.5)
        self.assertAlmostEqual(self.secs(intervals, cores=3), 21, delta=0.5)
        self.assertAlmostEqual(self.secs(intervals, cores=16), 6.2, delta=0.5)

    def test_whole_sequences(self):
        for seqs in (['chr1', 'chr2'], ['end'], ['contig{}'.format(i) for i in range(1000)]):
            self.assertStretches([(seq, 0, self.lengths[seq]) for seq in seqs], 0)
            self.assertStretches([(seq, 0, self.lengths[seq]) for seq in seqs], 0, cores=16)

    def test_stretches(self):
        """ with --onlyOrthologs, which has all of each """
        for intervals, stretches in (
                ([('chr1', 0, 1000), ('chr1', 499000, 500000)], 0.996),         # one,
                ([('chr1', 0, 1000), ('chr1', 500000, 501000)], 1.996),         # two next to each other,
                ([('chr1', 0, 1000), ('chr2', 0, 1000)], 1.996),                # and of two sequences
                ([('chr1', 499000, 501000)], 1.996),
                ([('chr1', 100000, 2100000)], 1),
                ([('end', 1100000, 1101000), ('contig1', 0, 1000)], 0.398 + 0.018),     # shorter ones
                ([('chr1', 1000, 1000), ('chr1', 2000, 1000)], 0),              # nothing to export
                ([('chr1', 0, 500000)] * 3 + [('chr1', 500000, 501000)], 0.998)):
            self.assertStretches(intervals, stretches, only_orthologs=True)
        for cores in (1, 2):
            self.assertStretches([('end', i, i + 1000) for i in (1000000, 1100000)], 0.4 * cores - 0.004, cores=cores,
                                 only_orthologs=True)
        # three intervals in one and one in another: the first takes the time of up to 3 cores
        for cores, stretches in ((1, 2), (2, 3), (3, 4), (16, 4)):
            self.assertStretches([('chr1', i * 1000, i * 1000 + 1000) for i in (0, 2, 4, 500)], stretches - 0.008, cores=cores,
                                 only_orthologs=True)

    def test_shares(self):
        """ of a stretch, for intervals so short that --quickCopies may do without """
        for length, share in ((1000, 0.25), (5000, 0.5), (13000, 1), (13001, 1), (80000, 1)):
            for start in (0, 200000):
                self.assertStretches([('chr1', start, start + length)], share - length / 500000)
            # in two stretches, a share of both
            self.assertStretches([('chr1', 499000, 499000 + length)], share * (1 if length == 1000 else 2) - length / 500000)
        # several add up, to one for each core
        for n, cores, stretches in ((2, 1, 0.5), (4, 1, 1), (5, 1, 1), (5, 2, 1.25), (12, 2, 2), (12, 16, 3)):
            self.assertStretches([('chr1', i * 2000, i * 2000 + 1000) for i in range(n)], stretches - n * 0.002, cores=cores)
        self.assertStretches([('chr1', 0, 1000), ('chr1', 100000, 200000)], 1 - 0.202)
        self.assertStretches([('chr1', 0, 1000), ('chr1', 100000, 200000)], 1.25 - 0.202, cores=2)
        # no share of a sequence under 8 times as long as the interval and 2 kb, but all of it
        self.assertStretches([('short', 5000, 6000)], (23999 - 1000) / 500000)
        self.assertStretches([('longer', 5000, 6000)], (24000 * 0.25 - 1000) / 500000)
        self.assertStretches([('longer', 5000, 6001)], (24000 - 1001) / 500000)
        self.assertStretches([('short', 5000, 5900)], (23999 * 3900 / 16000 - 900) / 500000)
        self.assertStretches([('short', i, i + 1000) for i in (0, 5000, 10000)], (23999 * 2 - 3000) / 500000, cores=2)


class RunningJob(FakeJob):
    """ a job that runs the jobs it is given at once, and lists them all with what they ask of Toil """

    def __init__(self, work_dir, jobs):
        super().__init__(work_dir)
        self.jobs = jobs

    def addChildJobFn(self, fn, *args, **resources):
        self.jobs.append((fn, args, resources))
        job = RunningJob(self.work_dir, self.jobs)
        job.result = fn(job, *args)
        return job

    addFollowOnJobFn = addChildJobFn

    def addFollowOn(self, job):
        pass

    def rv(self, *path):
        return self.result[path[0]] if path else self.result


class TestHal2mafWorkflow(unittest.TestCase):
    """ cactus_hal2maf.hal2maf_workflow, up to the jobs that export the MAF """

    lengths = {'chr1': 700000, 'chr2': 9000}
    tree = '((a:1,b:1)anc1:1,c:1)anc0;'
    n_sequences = {'anc0': 10000, 'anc1': 1000, 'a': 2, 'b': 10, 'c': 100}

    def fake_cactus_call(self, parameters, check_output):
        """ halStats, or hal stats """
        if parameters[-1] == '--tree':
            return self.tree + '\n'
        if parameters[-2:] == ['--sequenceStats', 'a']:
            return 'SequenceName, Length, NumTopSegments, NumBottomSegments\n' + ''.join(
                '{}, {}, 9, 0\n'.format(*sequence) for sequence in self.lengths.items())
        self.assertEqual(parameters[:2] + [os.path.basename(p) for p in parameters[2:]], ['hal', 'stats', 'a.hal'])
        return '\nhal format 3\n{}\n\nGenomeName, NumChildren, Length, NumSequences, NumRuns, GenomeFileBytes, DnaBytes\n'.format(
            self.tree) + ''.join('{}, 2, 50000, {}, 7, 90, 20000\n'.format(*genome) for genome in self.n_sequences.items())

    def jobs(self, format3, bed=None, env={}, **options):
        """ the arguments and resources of each job of hal2maf_batch, or hal3_maf for a HAL format 3 alignment """
        options = argparse.Namespace(**{**dict(
            halFile='a.hal', outputMAF='a.maf', refGenome='a', refSequence=None, start=None, length=None,
            bedRanges='a.bed' if bed else None, chunkSize=1000, batchSize=None, batchCount=2, batchCores=4, batchMemory=None,
            batchParallelHal2maf=4, batchParallelTaf=4, outType=['norm', 'raw', 'single'], rootGenome=None, targetGenomes=None,
            noAncestors=True, onlyOrthologs=False, fractionSharedRows=None, filterGapCausingDupes=False,
            maximumBlockLengthToMerge=None, maximumGapLength=None, index=False), **options})
        work_dir = tempfile.mkdtemp()
        try:
            hal, bed_path = os.path.join(work_dir, 'a.hal'), os.path.join(work_dir, 'a.bed')
            with open(hal, 'wb') as f:
                f.write(HAL3_PACK_MAGIC if format3 else b'HDF5')
            with open(bed_path, 'w') as f:
                f.write(''.join('{}\t{}\t{}\n'.format(*interval) for interval in bed or []))
            jobs = []
            with mock.patch.object(cactus_hal2maf, 'cactus_call', self.fake_cactus_call), \
                 mock.patch.object(cactus_hal2maf, 'hal2maf_batch', lambda job, *args: None), \
                 mock.patch.object(cactus_hal2maf, 'hal3_maf', lambda job, *args: None), \
                 mock.patch.object(cactus_hal2maf, 'hal2maf_merge_all', lambda job, *args: None), \
                 mock.patch.dict(os.environ, {'CACTUS_DEFAULT_MEMORY': '0', 'CACTUS_MAX_MEMORY': str(2**40), **env}):
                hal2maf_workflow(RunningJob(work_dir, jobs), FileID(hal, 5), bed_path if bed else None, options, None)
                exporter = cactus_hal2maf.hal3_maf if format3 else cactus_hal2maf.hal2maf_batch
                return [(args, resources) for fn, args, resources in jobs if fn is exporter]
        finally:
            shutil.rmtree(work_dir)

    def test_order(self):
        """ the intervals reach the batches in order, from a BED file as from --start and --length """
        intervals = [('chr2', 5000, 6000), ('chr1', 600000, 601000), ('chr2', 100, 600), ('chr1', 2000, 3000), ('chr2', 4000, 5000),
                     ('chr2', 100, 600)]
        in_order = [intervals[i] for i in (2, 5, 4, 0, 3, 1)]     # the one given twice is exported twice
        for format3 in (False, True):
            for options in (dict(bed=intervals), dict(refSequence=[i[0] for i in intervals], start=[i[1] for i in intervals],
                                                      length=[i[2] - i[1] for i in intervals])):
                jobs = self.jobs(format3, outType=['norm'], **options)
                self.assertEqual(len(jobs), 2)
                self.assertEqual([interval for args, _ in jobs for interval in args[1]], in_order)
        # whole sequences stay in the order that they are given, or have in the genome
        for ref_sequence, order in ((['chr2', 'chr1'], ['chr2', 'chr1']), (None, ['chr1', 'chr2'])):
            jobs = self.jobs(True, outType=['norm'], refSequence=ref_sequence)
            self.assertEqual([interval for args, _ in jobs for interval in args[1]],
                             [(seq, 0, self.lengths[seq]) for seq in order])

    def test_overlap_warning(self):
        """ intervals that overlap are warned of when there is to be an index, and exported as they are all the same """
        overlapping = [('chr2', 4000, 5000), ('chr1', 100, 200), ('chr2', 0, 4500), ('chr2', 200, 300)]
        apart = [('chr2', 4000, 5000), ('chr1', 100, 200), ('chr2', 0, 4000), ('chr1', 200, 300)]
        for format3 in (False, True):
            for options, warning in ((dict(bed=overlapping), '2 of the 4 intervals to export overlap '), (dict(bed=apart), None),
                                     (dict(refSequence=['chr2', 'chr2']), '1 of the 2 intervals to export overlap '), ({}, None)):
                exports = []
                for index in (False, True):
                    with mock.patch.object(cactus_hal2maf, 'RealtimeLogger') as logger:
                        jobs = self.jobs(format3, index=index, **options)
                    warnings = [call.args[0] for call in logger.warning.call_args_list]
                    self.assertEqual(len(warnings), 1 if index and warning else 0)
                    self.assertTrue(not warnings or warnings[0].startswith(warning), warnings)
                    exports.append([(args[1], resources) for args, resources in jobs])
                self.assertEqual(exports[0], exports[1])

    def test_memory(self):
        def memory(format3, **options):
            jobs = self.jobs(format3, **options)
            self.assertEqual(len(jobs), 2 * (3 if format3 else 1))
            requests = set(resources['memory'] for _, resources in jobs)
            self.assertEqual(len(requests), 1)
            return requests.pop()
        gigabyte, megabyte = 2**30, 2**20
        self.assertEqual(memory(True), 6 * gigabyte + 250 * 11112)
        self.assertEqual(memory(True, batchCores=None), 3 * gigabyte + 250 * 11112)
        # hal2maf's is from the size of the HAL, and the numbers of its commands
        self.assertEqual(memory(False), 3 * gigabyte)
        self.assertEqual(memory(False, batchParallelTaf=16), 6 * gigabyte)
        for format3 in (False, True):
            self.assertEqual(memory(format3, batchMemory=12345), 12345)
            self.assertEqual(memory(format3, env={'CACTUS_MAX_MEMORY': '67890'}), 67890)
        # by the genomes with rows (a is the reference), those between them, and all five
        with mock.patch.object(cactus_hal2maf, 'HAL3_MAF_MEMORY_PER_THREAD', 0):
            for options, n_row_genomes, read_genomes in (
                    (dict(), 3, 'a b c anc1 anc0'), (dict(noAncestors=False), 5, 'a b c anc1 anc0'),
                    (dict(targetGenomes='b'), 2, 'a b anc1'), (dict(targetGenomes='c'), 2, 'a c anc1 anc0'),
                    (dict(rootGenome='anc1', noAncestors=False), 3, 'a b anc1')):
                n_sequences = sum(self.n_sequences[genome] for genome in read_genomes.split())
                self.assertEqual(memory(True, **options), 2 * gigabyte + 250 * n_sequences +
                                 4 * (10 * n_row_genomes + 4 * len(read_genomes.split()) + 3 * 5) * megabyte)

    def test_hal3_command(self):
        """ what hal maf is asked for, by output type """
        config = argparse.Namespace(xmlRoot=ElementTree.fromstring('<c><graphmap assemblyName="_MINIGRAPH_"/></c>'))
        options = argparse.Namespace(halFile='a.hal', outputMAF='a.maf', refGenome='a', rootGenome=None, targetGenomes=None,
                                     noAncestors=True, onlyOrthologs=False, maximumGapLength=50, maximumBlockLengthToMerge=None)
        norm = ['--noAncestors', '--joinGap', '50']
        work_dir = tempfile.mkdtemp()
        try:
            hal = os.path.join(work_dir, 'a.hal')
            open(hal, 'w').close()
            job = FakeJob(work_dir)
            job.cores, job.memory = 4, 2**30
            for out_type, args in (('norm', norm), ('single-ref', norm + ['--refSingleCopy']),
                                   ('single', norm + ['--singleCopy', '--quickCopies']),
                                   ('raw', ['--noAncestors', '--joinGap', '0', '--breakFrac', '0'])):
                def fake_cactus_call(parameters, job_memory):
                    self.assertEqual(parameters[:2] + parameters[4:7:2] + parameters[8:],
                                     ['hal', 'maf', '--refGenome', '--refTargets', '--threads', '4'] + args)
                    open(parameters[3], 'w').close()
                with mock.patch.object(cactus_hal2maf, 'cactus_call', fake_cactus_call):
                    cactus_hal2maf.hal3_maf(job, hal, [('chr1', 0, 9)], ['a', 'b'], options, config, out_type)
        finally:
            shutil.rmtree(work_dir)

    def test_hal3_requests(self):
        """ of each job, for a batch and output type: with walltimes in microseconds, as they are short """
        env = {'CACTUS_WALLTIME_FACTOR': '1e6', 'CACTUS_MIN_WALLTIME': '0', 'CACTUS_MAX_WALLTIME': '0'}
        batches = [[('chr1', 600000, 601000), ('chr1', 610000, 611000)], [('chr2', 0, 1000), ('chr2', 1000, 2000)]]
        for options in (dict(batchCores=1), dict(), dict(batchCores=None), dict(onlyOrthologs=True)):
            found = [(args[1], args[5], {name: resources[name] for name in ('cores', 'disk', 'walltime')})
                     for args, resources in self.jobs(True, sum(batches, []), env, **options)]
            options = argparse.Namespace(**{**dict(batchCores=4, onlyOrthologs=False, outputMAF='a.maf'), **options})
            expected = []
            for batch in batches:
                # a, b and c have rows, of the five genomes
                out_bytes = hal3_maf_output_bytes(batch, 3, options, as_maf=True)
                for out_type in ('norm', 'raw', 'single'):
                    secs = hal3_maf_walltime(batch, ['genome'] * 5, options, out_type, self.lengths)
                    with mock.patch.dict(os.environ, env):
                        expected.append((batch, out_type, {
                            'cores': options.batchCores, 'disk': 5 + out_bytes,
                            'walltime': cactus_walltime(secs, io_bytes=5 + out_bytes)}))
            self.assertEqual(found, expected)


class TestHalLocalPath(unittest.TestCase):

    def test_path_round_trips_through_makeURL(self):
        # makeURL quotes the path ('#' would otherwise start a fragment)
        self.assertEqual(hal_local_path(makeURL('/data/my#dir/x y.hal')), '/data/my#dir/x y.hal')
        self.assertEqual(hal_local_path(makeURL('rel.hal')), os.path.abspath('rel.hal'))

    def test_url_is_not_local(self):
        self.assertIsNone(hal_local_path('https://example.org/data/a.hal'))
        self.assertIsNone(hal_local_path('s3://bucket/a.hal'))


def write_ss(path, names, columns):
    """ Write an unordered, single-column SS file (as msa_view --aggregate --unordered-ss does)
    from a list of column strings. """
    tuples = sorted(Counter(columns).items())
    with open(path, 'w') as f:
        f.write('NSEQS = {}\nLENGTH = {}\nTUPLE_SIZE = 1\nNTUPLES = {}\nNAMES = {}\n'
                'ALPHABET = ACGT\nNCATS = -1\n\n'.format(len(names), len(columns), len(tuples),
                                                       ','.join(names)))
        for i, (col, n) in enumerate(tuples):
            f.write('{}\t{}\t{}\n'.format(i, col, n))


def read_columns(path):
    """ The columns of an SS file with their counts. """
    return Counter({col: n for _, col, n in iter_ss_tuples(path)})


class TestSSFiles(unittest.TestCase):

    def setUp(self):
        self.dir = tempfile.mkdtemp()
        self.ss = os.path.join(self.dir, 'in.ss')
        write_ss(self.ss, ['a', 'b', 'c'], ['AAA'] * 5 + ['ACG'] * 3 + ['TTT'] * 2 + ['GCA'])

    def tearDown(self):
        shutil.rmtree(self.dir)

    def test_counts(self):
        # tuples are sorted by column: AAA, ACG, GCA, TTT
        self.assertEqual(read_ss_counts(self.ss), [5, 3, 1, 2])
        lines, fields = read_ss_header(self.ss)
        self.assertEqual(fields['LENGTH'], '11')
        self.assertEqual(lines[-1], '')

    def test_subset_drops_and_renumbers(self):
        out = os.path.join(self.dir, 'out.ss')
        self.assertEqual(write_ss_subset(self.ss, out, [5, 0, 1, 2]), (8, 3))
        self.assertEqual(read_ss_counts(out), [5, 1, 2])
        self.assertEqual(read_columns(out), Counter({'AAA': 5, 'GCA': 1, 'TTT': 2}))
        _, fields = read_ss_header(out)
        self.assertEqual((fields['LENGTH'], fields['NTUPLES'], fields['NAMES']), ('8', '3', 'a,b,c'))

    def test_sample(self):
        counts = read_ss_counts(self.ss)
        s = sample_ss_counts(counts, 6, 1)
        self.assertEqual(sum(s), 6)
        self.assertTrue(all(0 <= x <= c for x, c in zip(s, counts)))
        self.assertEqual(s, sample_ss_counts(counts, 6, 1))
        self.assertEqual(sample_ss_counts(counts, 11, 1), counts)

    def test_bad_counts(self):
        bad = os.path.join(self.dir, 'bad.ss')
        with open(self.ss) as f, open(bad, 'w') as out:
            out.write(f.read().replace('LENGTH = 11', 'LENGTH = 12'))
        with self.assertRaises(RuntimeError):
            read_ss_counts(bad)


class FakePhyloFit:
    """ Stands in for run_phyloFit and column_log2_probs.  A "model" is a file naming the SS it
    was fit to; under any model, the columns in `junk` have a log2 likelihood of -5000 (as an
    underflowed one would) and the rest -50.  With always_bad, tuple 0 of whatever is scored is
    also -5000.  Records the SS of every fit. """

    def __init__(self, junk, always_bad=False):
        self.junk = set(junk)
        self.always_bad = always_bad
        self.fits = []

    def run_phyloFit(self, options, ss_path, tree_path, out_root, label='phyloFit'):
        self.fits.append((label, ss_path))
        with open(out_root + '.mod', 'w') as f:
            f.write(ss_path + '\n')
        return out_root + '.mod'

    def column_log2_probs(self, options, ss_path, mod_path, out_root):
        probs = [-5000.0 if col in self.junk else -50.0 for _, col, _ in iter_ss_tuples(ss_path)]
        if self.always_bad:
            probs[0] = -5000.0
        return probs


def all_columns(n_species):
    """ Every column of n_species bases over ACGT, once each. """
    cols = ['']
    for _ in range(n_species):
        cols = [c + b for c in cols for b in 'ACGT']
    return cols


class TestUnderflowScreen(unittest.TestCase):

    def setUp(self):
        self.dir = tempfile.mkdtemp()
        self.work = os.path.join(self.dir, 'work')
        os.mkdir(self.work)
        names = ['a', 'b', 'c', 'd', 'e']
        # 1024 distinct columns, 2048 in all, plus 2 junk ones (0.1%)
        self.clean_cols = all_columns(5) * 2
        self.junk = ['ACGTN', 'TGCAN']
        self.ss = os.path.join(self.dir, 'all.4d.ss')
        write_ss(self.ss, names, self.clean_cols + self.junk)
        self.clean_ss = os.path.join(self.dir, 'clean.4d.ss')
        write_ss(self.clean_ss, names, self.clean_cols)

    def tearDown(self):
        shutil.rmtree(self.dir)

    def fit(self, ss, fake, keep=False, pilot_columns=1000):
        opts = argparse.Namespace(keepUnderflowColumns=keep, phyloFitCores=1)
        with mock.patch.object(cactus_phast, 'run_phyloFit', fake.run_phyloFit), \
             mock.patch.object(cactus_phast, 'column_log2_probs', fake.column_log2_probs), \
             mock.patch.object(cactus_phast, 'PILOT_COLUMNS', pilot_columns):
            mod = fit_neutral_model(self.work, opts, ss, 'tree.nh')
        with open(mod) as f:
            return f.read().strip()  # the SS the returned model was fit to

    def assertClean(self, ss_path):
        self.assertEqual(read_columns(ss_path), Counter(self.clean_cols))

    def test_nothing_to_screen(self):
        fake = FakePhyloFit(self.junk)
        self.assertEqual(self.fit(self.clean_ss, fake), self.clean_ss)
        self.assertEqual(fake.fits, [('phyloFit', self.clean_ss)])

    def test_keep_underflow_columns(self):
        fake = FakePhyloFit(self.junk)
        self.assertEqual(self.fit(self.ss, fake, keep=True), self.ss)
        self.assertEqual(len(fake.fits), 1)

    def test_check_refits_without_underflowing_columns(self):
        # 2050 columns is under PILOT_MIN_FACTOR pilots: fit everything, the check catches the
        # junk, refit
        fake = FakePhyloFit(self.junk)
        fit_ss = self.fit(self.ss, fake)
        self.assertEqual([label for label, _ in fake.fits], ['phyloFit', 'phyloFit'])
        self.assertEqual(fake.fits[0][1], self.ss)
        self.assertEqual(fit_ss, fake.fits[1][1])
        self.assertClean(fit_ss)

    def test_pilot_screens_underflowing_columns(self):
        fake = FakePhyloFit(self.junk)
        fit_ss = self.fit(self.ss, fake, pilot_columns=100)
        pilot_fits = [ss for label, ss in fake.fits if label == 'phyloFit-pilot']
        self.assertTrue(pilot_fits)
        self.assertEqual(read_ss_header(pilot_fits[0])[1]['LENGTH'], '100')
        # the screen left the junk out, so the real fit ran once, on the clean columns
        self.assertEqual([ss for label, ss in fake.fits if label == 'phyloFit'], [fit_ss])
        self.assertEqual(os.path.basename(fit_ss), 'train.ss')
        self.assertClean(fit_ss)

    def test_too_much_left_out(self):
        # junk that's 25% of the columns is not a few extreme columns
        fake = FakePhyloFit(all_columns(5)[:256])
        with self.assertRaises(RuntimeError):
            self.fit(self.clean_ss, fake)
        with self.assertRaises(RuntimeError):
            self.fit(self.clean_ss, fake, pilot_columns=100)

    def test_gives_up(self):
        # a different tuple underflows every time: refit MAX_UNDERFLOW_REFITS times, then fail
        fake = FakePhyloFit([], always_bad=True)
        with self.assertRaises(RuntimeError):
            self.fit(self.clean_ss, fake)
        self.assertEqual(len(fake.fits), cactus_phast.MAX_UNDERFLOW_REFITS + 1)
        # only the input and the latest refit's subset are left
        self.assertEqual(sorted(f for f in os.listdir(self.work) if f.endswith('.ss')),
                         ['phyloFit.{}.ss'.format(cactus_phast.MAX_UNDERFLOW_REFITS)])


class TestColumnLog2Probs(unittest.TestCase):
    """ column_log2_probs with phyloFit replaced: it must score a unit-count copy of the SS
    (LENGTH == NTUPLES; otherwise phyloFit reads past its buffer) and map line j to tuple j. """

    def setUp(self):
        self.dir = tempfile.mkdtemp()
        self.ss = os.path.join(self.dir, 'in.ss')
        write_ss(self.ss, ['a', 'b', 'c'], ['AAA'] * 5000 + ['ACG'] * 3 + ['TTT'] * 2 + ['GCA'])

    def tearDown(self):
        shutil.rmtree(self.dir)

    def fake_phyloFit(self, parameters, **kwargs):
        scored = parameters[-1]
        out_root = parameters[parameters.index('--out-root') + 1]
        _, fields = read_ss_header(scored)
        self.scored_fields = fields
        self.scored_columns = read_columns(scored)
        with open(out_root + '.colprobs', 'w') as f:
            for j, (_, col, _) in enumerate(iter_ss_tuples(scored)):
                f.write('{}\t{:.6f}\n'.format(j, -float(len(set(col)))))

    def test_scores_unit_count_copy(self):
        with mock.patch.object(cactus_phast, 'cactus_call', self.fake_phyloFit):
            probs = column_log2_probs(argparse.Namespace(phyloFitCores=1), self.ss, 'm.mod',
                                      os.path.join(self.dir, 'out'))
        self.assertEqual(self.scored_fields['LENGTH'], self.scored_fields['NTUPLES'])
        self.assertEqual(self.scored_columns, Counter({'AAA': 1, 'ACG': 1, 'GCA': 1, 'TTT': 1}))
        # tuples are AAA, ACG, GCA, TTT, scored -(distinct bases)
        self.assertEqual(probs, [-1.0, -3.0, -3.0, -1.0])
        self.assertFalse(os.path.exists(os.path.join(self.dir, 'out.unit.ss')))

    def test_read_colprobs_checks_lines(self):
        p = os.path.join(self.dir, 'x.colprobs')
        with open(p, 'w') as f:
            f.write('0\t-1.5\n1\t-999999999.000000\n2\tnan\n')
        probs = read_colprobs(p, 3)
        self.assertEqual(probs[:2], [-1.5, -999999999.0])
        self.assertTrue(below(probs[2], -700))
        self.assertTrue(below(probs[1], -700))
        self.assertFalse(below(probs[0], -700))
        with self.assertRaises(RuntimeError):
            read_colprobs(p, 4)
        with open(p, 'w') as f:
            f.write('0\t-1.5\n2\t-1.5\n')
        with self.assertRaises(RuntimeError):
            read_colprobs(p, 2)


if __name__ == '__main__':
    unittest.main()
