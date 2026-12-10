#!/usr/bin/env python3

"""
Tests of cactus-hspz, and of the blast phase's use of it, that need no GPU: a stand-in for hspZ finds the HSPs
with lastz, so everything but hspZ itself is run, and the alignments must be the ones lastz finds on its own.
The blast phase's other GPU aligner, KegAlign, has stand-ins too, for what Cactus does about its run_kegalign.

Released under the MIT license, see LICENSE.txt
"""

import os
import random
import re
import shutil
import stat
import subprocess
import sys
import tempfile
import unittest
import unittest.mock
import xml.etree.ElementTree as ET

from cactus.paf import cactus_hspz

# `hspZ run` with lastz finding the HSPs.  It writes them as hspZ names its files, with all of a query's HSPs to
# one reference bin on one strand in one file, so that lastz extends them as it would on its own.  It puts
# neither of the things lastz needs into the files, so that cactus-hspz has to: the queries of a file are in
# the reverse of the genome's order, and the targets are dealt over two reference bins
FAKE_HSPZ = r'''#!/usr/bin/env python3
import os, subprocess, sys
sys.path.insert(0, {src!r})
from cactus.paf.cactus_hspz import two_bit_names

args = sys.argv[1:]
assert args[0] == 'run', args
opts, flags, i = {{}}, [], 1
while i < len(args):
    if args[i] in ('--notransition', '--noentropy'):
        flags.append(args[i])
        i += 1
    else:
        opts[args[i]] = args[i + 1]
        i += 2
reference, query, out = opts.pop('--reference'), opts.pop('--query'), opts.pop('--output')
with open(os.environ['FAKE_HSPZ_LOG'], 'a') as log_file:
    log_file.write(' '.join(args) + '\n')
del opts['--gpus'], opts['--threads'], opts['--max-hits']
lastz_opts = ['{{}}={{}}'.format(k, v) for k, v in opts.items()] + flags
os.makedirs(out)
hsp_count = 0
query_order = {{name: i for i, name in enumerate(two_bit_names(query))}}
target_order = {{name: i for i, name in enumerate(two_bit_names(reference))}}
for strand in 'plus', 'minus':
    hsps = os.path.join(out, 'hsps.' + strand)
    subprocess.check_call(['lastz', reference + '[multiple][nameparse=darkspace]', query + '[nameparse=darkspace]',
                           '--nogapped', '--strand=' + strand, '--writesegments=' + hsps] + lastz_opts,
                          stdout=subprocess.DEVNULL)
    files = {{}}
    with open(hsps) as hsps_file:
        for line in hsps_file:
            fields = line.split()
            if fields and not fields[0].startswith('#'):
                key = (query_order[fields[3]] // 3, target_order[fields[0]] % 2)
                files.setdefault(key, []).append((-query_order[fields[3]], '\t'.join(fields) + '\n'))
    os.remove(hsps)
    for (interval, reference_bin), lines in files.items():
        lines.sort(key=lambda line: line[0])
        name = 'tmp{{}}.block0.r{{}}.{{}}.segments'.format(interval + 1, reference_bin, strand)
        with open(os.path.join(out, name), 'w') as segments_file:
            segments_file.writelines(line for _, line in lines)
        hsp_count += len(lines)
# what it says it found, as hspZ does, or not (FAKE_HSPZ_COUNT=none), or one more than that (FAKE_HSPZ_COUNT=more)
report = os.environ.get('FAKE_HSPZ_COUNT')
if report != 'none':
    sys.stderr.write('#raw HSPs: {{}}\n#HSPs: {{}}\n'.format(hsp_count + 7, hsp_count + (report == 'more')))
'''

# run_kegalign as KegAlign has it, in what matters here: it runs the lastz commands that kegalign prints as it reads
# them, through a process substitution, and nothing of how kegalign ended reaches it.  It is given what lastz is,
# after the two genomes, and the GPUs and threads that end it
FAKE_RUN_KEGALIGN = r"""#!/bin/bash
set -e
echo "$*" >> "$FAKE_KEGALIGN_LOG"
target=$1
query=$2
shift 2
opts=("$@")
n=${#opts[@]}
[ "${opts[$((n - 4))]}" = --num_gpu ] && [ "${opts[$((n - 2))]}" = --num_threads ]
opts=("${opts[@]:0:$((n - 4))}")
pids=""
while IFS= read -r line; do
    eval "$line" & pids="$pids $!"
done < <(${FAKE_KEGALIGN_PATH:-kegalign} "$target" "$query" "${opts[@]}" | cat)
wait $pids || true
for strand in plus minus; do
    if [ -e kegalign.$strand.paf ]; then
        cat kegalign.$strand.paf
        rm kegalign.$strand.paf
    fi
done
"""

# kegalign's part of that: the lastz commands, here one for each strand.  FAKE_KEGALIGN_END has it end after the
# first as a kegalign that the kernel kills for memory does ("kill"), or with an exit status ("exit")
FAKE_KEGALIGN = r"""#!/bin/bash
target=$1
query=$2
shift 2
for strand in plus minus; do
    echo "lastz '$target[multiple][nameparse=darkspace]' '$query[nameparse=darkspace]' --strand=$strand $* > kegalign.$strand.paf"
    if [ $strand = plus ]; then
        case "$FAKE_KEGALIGN_END" in
            kill) kill -9 $$ ;;
            exit) exit 3 ;;
        esac
    fi
done
"""

LASTZ_OPTIONS = ['--step=2', '--ambiguous=iupac,100,100', '--ydrop=4000', '--hspthresh=2400', '--gappedthresh=2600']


def reverse_complement(sequence):
    return sequence.translate(str.maketrans('ACGTacgt', 'TGCAtgca'))[::-1]


class TestCase(unittest.TestCase):
    def setUp(self):
        self.work_dir = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.work_dir)
        # the stand-ins for hspZ, run_kegalign and kegalign, and cactus-hspz as this checkout has it whether or not
        # it is installed
        bin_dir = self.bin_dir = os.path.join(self.work_dir, 'bin')
        os.mkdir(bin_dir)
        src = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(cactus_hspz.__file__))))
        scripts = {'hspZ': FAKE_HSPZ.format(src=src),
                   'run_kegalign': FAKE_RUN_KEGALIGN,
                   'kegalign': FAKE_KEGALIGN,
                   'cactus-hspz': '#!/bin/sh\nexec {} -m cactus.paf.cactus_hspz "$@"\n'.format(sys.executable)}
        for name, script in scripts.items():
            path = os.path.join(bin_dir, name)
            with open(path, 'w') as script_file:
                script_file.write(script)
            os.chmod(path, os.stat(path).st_mode | stat.S_IXUSR)
        # where the stand-ins write what they were run with
        self.hspz_log = os.path.join(bin_dir, 'hspz.log')
        self.kegalign_log = os.path.join(bin_dir, 'kegalign.log')
        env = unittest.mock.patch.dict(os.environ, {'PATH': bin_dir + os.pathsep + os.environ['PATH'],
                                                    'FAKE_HSPZ_LOG': self.hspz_log,
                                                    'FAKE_KEGALIGN_LOG': self.kegalign_log,
                                                    'CACTUS_BINARIES_MODE': 'local',
                                                    'CACTUS_MAX_MEMORY': str(2**32),
                                                    'CACTUS_DEFAULT_MEMORY': str(2**28)})
        env.start()
        self.addCleanup(env.stop)
        self.target, self.query = self._write_genomes(' a description')

    def _write_genomes(self, description):
        """ Two genomes of several sequences, named as cactus names them, which align on both strands: the
        query's are pieces of the target's, with substitutions and indels, every other one reversed, in
        another order.  One has a run of Ns and a soft-masked stretch.  The description follows each name """
        rng = random.Random(7)
        ancestor = ''.join(rng.choice('ACGT') for i in range(120000))
        mutated = []
        for i, base in enumerate(ancestor):
            x = rng.random()
            if x < 0.10:
                mutated.append(rng.choice('ACGT'))
            elif x < 0.105:
                mutated.append(base + ''.join(rng.choice('ACGT') for j in range(rng.randint(1, 8))))
            elif x >= 0.11:
                mutated.append(base)
        mutated = ''.join(mutated)
        targets = [('id=T|chr{}'.format(i), ancestor[start:start + 30000]) for i, start in enumerate(range(0, 120000, 30000))]
        queries = []
        for i, start in enumerate(range(0, len(mutated), 17000)):
            piece = mutated[start:start + 17000]
            queries.append(('id=Q|contig{}'.format(i), reverse_complement(piece) if i % 2 else piece))
        rng.shuffle(queries)
        name, sequence = queries[1]
        queries[1] = (name, sequence[:5000] + 'N' * 40 + sequence[5040:9000].lower() + sequence[9000:])
        paths = []
        for genome, sequences in ('target', targets), ('query', queries):
            paths.append(os.path.join(self.work_dir, genome + '.fa'))
            with open(paths[-1], 'w') as fasta_file:
                for name, sequence in sequences:
                    fasta_file.write('>{}{}\n'.format(name, description))
                    for i in range(0, len(sequence), 80):
                        fasta_file.write(sequence[i:i + 80] + '\n')
        return paths

    def _require(self, *tools):
        """ Skip a test that runs tools that are not there: cactus-hspz needs lastz and faToTwoBit """
        for tool in ('lastz', 'faToTwoBit') + tools:
            if shutil.which(tool) is None:
                self.skipTest('{} is not in the PATH'.format(tool))

    def _lastz(self, options):
        """ The alignments lastz finds on its own, as a sorted list of PAF lines """
        return sorted(subprocess.check_output(
            ['lastz', self.target + '[multiple][nameparse=darkspace]', self.query + '[nameparse=darkspace]',
             '--format=paf:wfmash'] + options, universal_newlines=True).splitlines())

    def _paf_lines(self, path):
        with open(path) as paf_file:
            return sorted(paf_file.read().splitlines())

    def test_parse_args(self):
        """ Each lastz option goes to the stage it is for """
        opts = cactus_hspz.parse_args(['t.fa', 'q.fa', '--gpus=2', '--threads=3', '--step=2', '--notransition',
                                       '--hspthresh=2400', '--ambiguous=iupac,100,100', '--ydrop=4000',
                                       '--hspz:diagonal-runs', '--hspz:seq-block-size=250000000',
                                       '--lastz:allocate:traceback=1.99G'])
        self.assertEqual(opts['genomes'], ['t.fa', 'q.fa'])
        self.assertEqual((opts['gpus'], opts['threads']), (2, 3))
        # with the hits of a chunk fixed, which hspZ would otherwise take from the memory of the GPU
        self.assertEqual(opts['hspz'], ['--step', '2', '--notransition', '--hspthresh', '2400', '--diagonal-runs',
                                        '--seq-block-size', '250000000', '--max-hits', '50331648'])
        # lastz's own rule, which it cannot apply itself: an alignment has to score what an HSP has to
        self.assertEqual(opts['lastz'], ['--ambiguous=iupac,100,100', '--ydrop=4000', '--allocate:traceback=1.99G',
                                         '--format=paf:wfmash', '--gappedthresh=2400'])
        opts = cactus_hspz.parse_args(['t.fa', 'q.fa', '--hspthresh=2400', '--gappedthresh=2600', '--format=maf',
                                       '--hspz:max-hits=0'])
        self.assertEqual(opts['lastz'], ['--gappedthresh=2600', '--format=maf'])
        self.assertEqual(opts['hspz'], ['--hspthresh', '2400', '--max-hits', '0'])
        for bad in (['t.fa'], ['t.fa', 'q.fa', '--queryhspbest=300000'], ['t.fa', 'q.fa', '--gpus=all'],
                    ['t.fa', 'q.fa', '--segmentsOut=a', '--segmentsIn=b'], ['t.fa', 'q.fa', '--segmentsOut=a', '--output=b']):
            with self.assertRaises(cactus_hspz.HspzError):
                cactus_hspz.parse_args(bad)

    def test_segment_files(self):
        """ hspZ's files are taken in the order of their query intervals, the plus strand first """
        names = ['tmp10.block0.r1.plus.segments', 'tmp2.block0.r0.minus.segments', 'tmp2.block0.r0.plus.segments',
                 'tmp2.block0.r0.plus.split2.segments', 'tmp1.block1.r0.plus.segments']
        segments_dir = os.path.join(self.work_dir, 'segments')
        os.mkdir(segments_dir)
        for name in names + ['plan.tsv']:
            open(os.path.join(segments_dir, name), 'w').close()
        self.assertEqual([(os.path.basename(path), strand) for path, strand in cactus_hspz.segment_files(segments_dir)],
                         [('tmp2.block0.r0.plus.segments', 'plus'), ('tmp2.block0.r0.plus.split2.segments', 'plus'),
                          ('tmp2.block0.r0.minus.segments', 'minus'), ('tmp10.block0.r1.plus.segments', 'plus'),
                          ('tmp1.block1.r0.plus.segments', 'plus')])
        self.assertEqual(cactus_hspz.segment_files(os.path.join(self.work_dir, 'none')), [])

    def test_alignments_are_lastzs(self):
        """ cactus-hspz gives the alignments lastz gives from the same HSPs, on both strands """
        self._require()
        out_path = os.path.join(self.work_dir, 'out.paf')
        self.assertEqual(cactus_hspz.main([self.target, self.query, '--gpus=1', '--threads=2', '--output=' + out_path,
                                           '--workDir=' + self.work_dir] + LASTZ_OPTIONS), 0)
        alignments = self._paf_lines(out_path)
        self.assertEqual(alignments, self._lastz(LASTZ_OPTIONS))
        strands = set(line.split('\t')[4] for line in alignments)
        self.assertEqual(strands, {'+', '-'})
        self.assertGreater(sum(int(line.split('\t')[9]) for line in alignments), 80000)
        # nothing is left behind but the alignments
        self.assertEqual(sorted(os.listdir(self.work_dir)), ['bin', 'out.paf', 'query.fa', 'target.fa'])

    def test_two_halves(self):
        """ hspZ alone, and then lastz alone on the segment files it left, give what the two give together """
        self._require()
        segments_dir = os.path.join(self.work_dir, 'segments')
        batch_dir = os.path.join(segments_dir, cactus_hspz.BATCH_DIR.format(0))
        out_path = os.path.join(self.work_dir, 'out.paf')
        common = ['--workDir=' + self.work_dir] + LASTZ_OPTIONS
        self.assertEqual(cactus_hspz.main([self.target, self.query] + common + ['--gpus=1', '--threads=2',
                                                                                '--segmentsOut=' + segments_dir]), 0)
        # hspZ's files and nothing else: no alignments yet, and one batch without --batchSize
        self.assertEqual(sorted(os.listdir(self.work_dir)), ['bin', 'query.fa', 'segments', 'target.fa'])
        self.assertEqual(os.listdir(segments_dir), [cactus_hspz.BATCH_DIR.format(0)])
        self.assertGreater(len(cactus_hspz.segment_files(batch_dir)), 2)
        with open(self.hspz_log) as log_file:
            self.assertEqual(len(log_file.read().splitlines()), 1)
        # the batch has the genomes: lastz's half takes none
        self.assertEqual(cactus_hspz.main(common + ['--threads=2', '--segmentsIn=' + batch_dir, '--output=' + out_path]), 0)
        self.assertEqual(self._paf_lines(out_path), self._lastz(LASTZ_OPTIONS))
        # lastz's half did not run hspZ, and left hspZ's files as they were
        with open(self.hspz_log) as log_file:
            self.assertEqual(len(log_file.read().splitlines()), 1)
        self.assertEqual(sorted(os.listdir(self.work_dir)), ['bin', 'out.paf', 'query.fa', 'segments', 'target.fa'])
        with open(os.devnull, 'w') as devnull, unittest.mock.patch.object(sys, 'stderr', devnull):
            # hspZ's half does not write over what is there, and lastz's needs it to be, and takes its genomes from it
            self.assertEqual(cactus_hspz.main([self.target, self.query] + common + ['--segmentsOut=' + segments_dir]), 1)
            self.assertEqual(cactus_hspz.main(common + ['--segmentsIn=' + os.path.join(self.work_dir, 'none')]), 1)
            self.assertEqual(cactus_hspz.main([self.target, self.query] + common + ['--segmentsIn=' + batch_dir]), 1)

    def test_batches(self):
        """ The alignments of hspZ's half's batches, each extended by a lastz half of its own and put together in
        their order, are those of the two halves in one, in the same order, however many batches there are """
        self._require()
        out_path = os.path.join(self.work_dir, 'out.paf')
        common = ['--workDir=' + self.work_dir, '--threads=2'] + LASTZ_OPTIONS
        # the files of a query bin, reference bin and strand in runs of one or two
        with unittest.mock.patch.object(cactus_hspz, 'RUN_SEGMENT_BYTES', 9000):
            self.assertEqual(cactus_hspz.main([self.target, self.query, '--output=' + out_path] + common), 0)
            with open(out_path) as out_file:
                together = out_file.read()
            self.assertEqual(sorted(together.splitlines()), self._lastz(LASTZ_OPTIONS))
            counts = set()
            # runs of 5,840 to 7,975 bytes: one batch, four, and one for each run
            for batch_size in 0, 13000, 1:
                segments_dir = os.path.join(self.work_dir, 'segments')
                self.assertEqual(cactus_hspz.main([self.target, self.query, '--segmentsOut=' + segments_dir] + common +
                                                  (['--batchSize={}'.format(batch_size)] if batch_size else [])), 0)
                batches = sorted(os.listdir(segments_dir), key=lambda name: int(name[len('batch'):]))
                self.assertEqual(batches, [cactus_hspz.BATCH_DIR.format(i) for i in range(len(batches))])
                counts.add(len(batches))
                alignments = ''
                for batch in batches:
                    batch_dir = os.path.join(segments_dir, batch)
                    runs = cactus_hspz.read_runs(batch_dir)
                    self.assertTrue(len(runs) == 1 or batch_size == 0 or
                                    sum(os.path.getsize(path) for strand, paths in runs for path in paths) <= batch_size)
                    # its work, for its walltime: of reading the sequences of each run, and extending its segments
                    with open(os.path.join(batch_dir, cactus_hspz.LASTZ_WORK_FILE)) as work_file:
                        self.assertGreater(int(work_file.read()), 0)
                    self.assertEqual(cactus_hspz.main(common + ['--segmentsIn=' + batch_dir, '--output=' + out_path]), 0)
                    with open(out_path) as out_file:
                        alignments += out_file.read()
                self.assertEqual(alignments, together)
                shutil.rmtree(segments_dir)
            self.assertEqual(len(counts), 3)

    def test_runs(self):
        """ lastz extends consecutive files of one query bin, reference bin and strand at once, up to
        RUN_SEGMENT_BYTES; and a batch's runs must be of each of its segment files once """
        names = ['tmp2.block0.r0.plus.segments', 'tmp1.block0.r0.plus.segments', 'tmp1.block0.r0.plus.split1.segments',
                 'tmp3.block0.r0.plus.segments', 'tmp1.block0.r0.minus.segments', 'tmp1.block0.r1.plus.segments',
                 'tmp10.block1.r0.plus.segments']
        segments_dir = os.path.join(self.work_dir, 'segments')
        os.mkdir(segments_dir)
        for name in names + ['plan.tsv']:
            open(os.path.join(segments_dir, name), 'w').close()
        sizes = dict(zip(names, [4, 3, 2, 5, 1, 1, 1]))
        with unittest.mock.patch.object(cactus_hspz, 'RUN_SEGMENT_BYTES', 9):
            runs = cactus_hspz.plan_runs(segments_dir, sizes)
        self.assertEqual(runs, [('plus', ['tmp1.block0.r0.plus.segments', 'tmp1.block0.r0.plus.split1.segments',
                                          'tmp2.block0.r0.plus.segments']),
                                ('plus', ['tmp3.block0.r0.plus.segments']),
                                ('minus', ['tmp1.block0.r0.minus.segments']),
                                ('plus', ['tmp1.block0.r1.plus.segments']),
                                ('plus', ['tmp10.block1.r0.plus.segments'])])
        # one file that is more than a run takes is a run alone
        with unittest.mock.patch.object(cactus_hspz, 'RUN_SEGMENT_BYTES', 2):
            self.assertEqual(len(cactus_hspz.plan_runs(segments_dir, sizes)), 7)
        # batches of consecutive runs, by their bytes (9, 5, 1, 1, 1)
        batches = cactus_hspz.plan_batches(runs, sizes, 6)
        self.assertEqual([[run[1][0] for run in batch] for batch in batches],
                         [['tmp1.block0.r0.plus.segments'], ['tmp3.block0.r0.plus.segments', 'tmp1.block0.r0.minus.segments'],
                          ['tmp1.block0.r1.plus.segments', 'tmp10.block1.r0.plus.segments']])
        self.assertEqual(len(cactus_hspz.plan_batches(runs, sizes, 0)), 1)
        self.assertEqual(len(cactus_hspz.plan_batches(runs, sizes, 1)), 5)
        self.assertEqual(cactus_hspz.plan_batches([], sizes, 6), [[]])
        # the work of a run, for the walltime of its batch: reading the sequences of a bin of each genome, and
        # extending its segments
        from types import SimpleNamespace
        genome = SimpleNamespace(lengths=[10**9])
        opts = cactus_hspz.parse_args(['t', 'q'])
        self.assertAlmostEqual(cactus_hspz.run_work(0, genome, genome, opts), 8)
        self.assertAlmostEqual(cactus_hspz.run_work(10**6, genome, genome, opts),
                               8 + 10**6 * cactus_hspz.LASTZ_SECONDS_PER_SEGMENT_BYTE)

        def write_runs(lines):
            with open(os.path.join(segments_dir, cactus_hspz.RUNS_FILE), 'w') as runs_file:
                runs_file.write(lines)
        lines = ''.join('{}\t{}\n'.format(strand, ' '.join(run)) for strand, run in runs)
        write_runs(lines)
        self.assertEqual(cactus_hspz.read_runs(segments_dir),
                         [(strand, [os.path.join(segments_dir, name) for name in run]) for strand, run in runs])
        for bad, message in ((lines[:-1], 'not a whole runs file'),
                             (lines.replace(' tmp2.block0.r0.plus.segments', ''), 'are not of its 7 segment files'),
                             (lines + 'plus\ttmp3.block0.r0.plus.segments\n', 'are not of its 7 segment files'),
                             (lines.replace('minus\t', 'plus\t'), 'not all of that strand'),
                             (lines.replace('plus\t', 'both\t', 1), 'is not a runs file')):
            write_runs(bad)
            with self.assertRaisesRegex(cactus_hspz.HspzError, message):
                cactus_hspz.read_runs(segments_dir)

    def test_manifest(self):
        """ lastz's half runs on what hspZ's left only if all of it is there as it was left, and nothing else is:
        a seed file lost or cut short between the two would otherwise be alignments lost, and no error """
        self._require()
        common = ['--workDir=' + self.work_dir] + LASTZ_OPTIONS
        self.assertEqual(cactus_hspz.main([self.target, self.query] + common + [
            '--threads=2', '--segmentsOut=' + os.path.join(self.work_dir, 'segments')]), 0)
        segments_dir = os.path.join(self.work_dir, 'segments', cactus_hspz.BATCH_DIR.format(0))
        names = sorted(os.listdir(segments_dir))
        # the genomes, as lastz reads them, are in the batch, and the manifest has them too
        self.assertLess(set(cactus_hspz.TWO_BIT_FILES), set(names))
        manifest_path = os.path.join(segments_dir, cactus_hspz.MANIFEST_FILE)
        with open(manifest_path) as manifest_file:
            manifest = manifest_file.read().splitlines()
        # every file hspZ's half left but the manifest, which is last
        self.assertEqual(manifest[0], '{}\t{}'.format(cactus_hspz.MANIFEST_HEADER, len(names) - 1))
        self.assertEqual([line.split('\t')[0] for line in manifest[1:]], [n for n in names if n != cactus_hspz.MANIFEST_FILE])
        biggest = max((path for path, strand in cactus_hspz.segment_files(segments_dir)), key=os.path.getsize)
        biggest = os.path.basename(biggest)

        def cut(path, size):
            with open(path, 'r+b') as cut_file:
                cut_file.truncate(size)

        def half_lines(path):
            with open(path) as in_file:
                lines = in_file.readlines()
            with open(path, 'w') as out_file:
                out_file.writelines(lines[:len(lines) // 2])

        def change_digit(path):
            with open(path, 'r+b') as changed_file:
                data = changed_file.read()
                i = re.search(rb'[0-9]', data).start()
                changed_file.seek(i)
                changed_file.write(b'1' if data[i:i + 1] == b'0' else b'0')

        def write(path, text):
            with open(path, 'w') as out_file:
                out_file.write(text)

        def manifest_lines(lines):
            return lambda path: write(path, ''.join(line + '\n' for line in lines))

        damages = [(biggest, lambda path: cut(path, os.path.getsize(path) // 2 + 7), 'not as hspZ\'s half left it'),
                   (biggest, half_lines, 'not as hspZ\'s half left it'),
                   (biggest, change_digit, 'not as hspZ\'s half left it'),
                   (biggest, os.remove, 'files hspZ\'s half left are not in'),
                   (cactus_hspz.LASTZ_MEMORY_FILE, lambda path: write(path, '1\n'), 'not as hspZ\'s half left it'),
                   (cactus_hspz.RUNS_FILE, half_lines, 'not as hspZ\'s half left it'),
                   (cactus_hspz.TWO_BIT_FILES[0], lambda path: cut(path, os.path.getsize(path) - 100), 'not as hspZ\'s half left it'),
                   (cactus_hspz.TWO_BIT_FILES[1], os.remove, 'files hspZ\'s half left are not in'),
                   ('tmp99.block0.r0.plus.segments', lambda path: shutil.copy(os.path.join(os.path.dirname(path), biggest), path),
                    'files hspZ\'s half did not leave'),
                   (cactus_hspz.MANIFEST_FILE, os.remove, 'has no manifest'),
                   (cactus_hspz.MANIFEST_FILE, manifest_lines(manifest[:-1]), 'not a whole manifest'),
                   (cactus_hspz.MANIFEST_FILE, manifest_lines(manifest[1:]), 'not a whole manifest'),
                   (cactus_hspz.MANIFEST_FILE, lambda path: cut(path, os.path.getsize(path) - 10), 'not a whole manifest')]
        copy_dir = os.path.join(self.work_dir, 'copy')
        out_path = os.path.join(self.work_dir, 'out.paf')
        stderr_path = os.path.join(self.work_dir, 'stderr')
        for name, damage, message in damages:
            shutil.copytree(segments_dir, copy_dir)
            damage(os.path.join(copy_dir, name))
            with open(stderr_path, 'w') as stderr_file, unittest.mock.patch.object(sys, 'stderr', stderr_file):
                self.assertEqual(cactus_hspz.main(common + ['--segmentsIn=' + copy_dir, '--output=' + out_path]), 1)
            with open(stderr_path) as stderr_file:
                errors = stderr_file.read()
            self.assertIn('cactus-hspz: error: ', errors)
            self.assertIn(message, errors)
            # before lastz ran on any of them
            self.assertNotIn('running lastz', errors)
            shutil.rmtree(copy_dir)
        # what is as it was left gives every alignment
        self.assertEqual(cactus_hspz.main(common + ['--threads=2', '--segmentsIn=' + segments_dir, '--output=' + out_path]), 0)
        self.assertEqual(self._paf_lines(out_path), self._lastz(LASTZ_OPTIONS))

    def test_no_alignments(self):
        """ hspZ makes no files when it finds nothing, and the output is then empty """
        self._require()
        with open(self.query, 'w') as fasta_file:
            fasta_file.write('>id=Q|contig0\n{}\n'.format('ACGGT' * 400))
        out_path = os.path.join(self.work_dir, 'out.paf')
        self.assertEqual(cactus_hspz.main([self.target, self.query, '--output=' + out_path,
                                           '--workDir=' + self.work_dir] + LASTZ_OPTIONS), 0)
        self.assertEqual(os.path.getsize(out_path), 0)
        # in two halves, hspZ's leaves a directory with no segment files in it, and what a lastz would need
        segments_dir = os.path.join(self.work_dir, 'segments')
        common = ['--workDir=' + self.work_dir] + LASTZ_OPTIONS
        self.assertEqual(cactus_hspz.main([self.target, self.query] + common + ['--segmentsOut=' + segments_dir]), 0)
        batch_dir = os.path.join(segments_dir, cactus_hspz.BATCH_DIR.format(0))
        self.assertEqual(os.listdir(segments_dir), [cactus_hspz.BATCH_DIR.format(0)])
        self.assertEqual(sorted(os.listdir(batch_dir)), sorted([cactus_hspz.LASTZ_MEMORY_FILE, cactus_hspz.LASTZ_WORK_FILE,
                                                                cactus_hspz.RUNS_FILE, cactus_hspz.MANIFEST_FILE] +
                                                               list(cactus_hspz.TWO_BIT_FILES)))
        os.remove(out_path)
        self.assertEqual(cactus_hspz.main(common + ['--segmentsIn=' + batch_dir, '--output=' + out_path]), 0)
        self.assertEqual(os.path.getsize(out_path), 0)

    def test_failure(self):
        """ A failure of hspZ or of lastz is cactus-hspz's """
        self._require()
        out_path = os.path.join(self.work_dir, 'out.paf')
        args = [self.target, self.query, '--output=' + out_path, '--workDir=' + self.work_dir] + LASTZ_OPTIONS
        messages = {}
        # lastz does not have the first option, and the stand-in gives hspZ's to lastz, which does not have the second
        for option in '--lastz:nosuchoption', '--hspz:nosuchoption=1':
            with tempfile.TemporaryFile('w+') as stderr, unittest.mock.patch.object(sys, 'stderr', stderr):
                self.assertEqual(cactus_hspz.main(args + [option]), 1)
                stderr.flush()
                stderr.seek(0)
                messages[option] = stderr.read()
        # where it is hspZ that failed, what it needs, and what to run where it does not have it
        hint = '<blast gpuAligner="kegalign">'
        self.assertNotIn(hint, messages['--lastz:nosuchoption'])
        self.assertIn(hint, messages['--hspz:nosuchoption=1'])
        self.assertEqual(sorted(os.listdir(self.work_dir)), ['bin', 'out.paf', 'query.fa', 'target.fa'])
        # an hspZ that ends well, but whose segment files do not hold all the HSPs it says it found, or that does not
        # say, has failed too, in either way of running it
        segments_dir = os.path.join(self.work_dir, 'segments')
        common = [arg for arg in args if not arg.startswith('--output=')]
        for report, message in ('more', 'hspZ says it found '), ('none', 'hspZ did not say how many HSPs'):
            for way in '--output=' + out_path, '--segmentsOut=' + segments_dir:
                with tempfile.TemporaryFile('w+') as stderr, unittest.mock.patch.object(sys, 'stderr', stderr), \
                     unittest.mock.patch.dict(os.environ, {'FAKE_HSPZ_COUNT': report}):
                    self.assertEqual(cactus_hspz.main(common + [way]), 1)
                    stderr.seek(0)
                    errors = stderr.read()
                self.assertIn('cactus-hspz: error: ' + message, errors)
                self.assertNotIn('running lastz', errors)
                self.assertFalse(os.path.exists(segments_dir))

    def test_gpu_aligner(self):
        """ hspZ is the GPU aligner of the configuration, and KegAlign that of one that says so, or that is from
        before it could """
        from cactus.paf.local_alignment import get_gpu_aligner
        from cactus.shared.common import cactusRootPath

        params = ET.parse(os.path.join(cactusRootPath(), 'cactus_progressive_config.xml')).getroot()
        blast = params.find('blast')
        self.assertEqual(get_gpu_aligner(params), 'hspz')
        for aligner in 'hspz', 'kegalign':
            self.assertIsNotNone(blast.find(aligner + 'Arguments'))
        blast.set('gpuAligner', 'KegAlign')
        self.assertEqual(get_gpu_aligner(params), 'kegalign')
        del blast.attrib['gpuAligner']
        self.assertEqual(get_gpu_aligner(params), 'kegalign')
        blast.set('gpuAligner', 'segalign')
        with self.assertRaises(RuntimeError):
            get_gpu_aligner(params)

    def test_hspz_cores(self):
        """ The job that has the GPUs asks for the cores hspZ has a use for, and no more than a lastz job's """
        from cactus.paf.local_alignment import get_hspz_cores
        from cactus.shared.common import cactusRootPath

        params = ET.parse(os.path.join(cactusRootPath(), 'cactus_progressive_config.xml')).getroot()
        blast = params.find('blast')
        hspz_cpu = int(blast.attrib['hspzCpu'])
        # Toil's default, as for a lastz job, where --lastzCores has not said
        self.assertIsNone(get_hspz_cores(params))
        for lastz_cores in 1, hspz_cpu, 4 * hspz_cpu:
            blast.set('cpu', str(lastz_cores))
            self.assertEqual(get_hspz_cores(params), min(lastz_cores, hspz_cpu))
        del blast.attrib['hspzCpu']
        self.assertEqual(get_hspz_cores(params), 4 * hspz_cpu)

    def test_hspz_lastz_memory(self):
        """ The job that runs lastz after hspZ has what its lastz processes, one a core, need between them, and what
        cactus-hspz needs: by the longest sequences if cactus-hspz says they need more than a lastz has needed """
        from collections import namedtuple
        from cactus.paf.local_alignment import get_hspz_lastz_memory, LASTZ_MEMORY_PER_CORE, CACTUS_HSPZ_MEMORY
        Genome = namedtuple('Genome', 'size')
        gib = 2**30
        human, mouse = Genome(3130929248), Genome(2755506813)
        with unittest.mock.patch.dict(os.environ, {'CACTUS_MAX_MEMORY': str(2**50), 'CACTUS_DEFAULT_MEMORY': str(2 * gib)}):
            # two genomes of 0.6 Mbp: four lastz in what any job has
            self.assertEqual(get_hspz_lastz_memory(None, 4, Genome(600000), Genome(600000)), 2 * gib)
            # human and mouse on 32 cores, which had 38.8 GiB by Slurm's samples
            self.assertEqual(32 * LASTZ_MEMORY_PER_CORE + CACTUS_HSPZ_MEMORY, 50 * gib)
            self.assertEqual(get_hspz_lastz_memory(None, 32, human, mouse), 50 * gib)
            # and by what cactus-hspz says their longest sequences need, which is more: the most a reference bin can
            # hold (500 Mbp and a chr1) and chr1 of the query, each twice
            per_lastz = int(2.1 * (500000000 + 248956422 + 248956422)) + 2**27
            self.assertGreater(per_lastz, LASTZ_MEMORY_PER_CORE)
            self.assertEqual(get_hspz_lastz_memory(None, 32, human, mouse, per_lastz), 32 * per_lastz + CACTUS_HSPZ_MEMORY)
            # salamanders, whose chromosomes are of 2.1 Gbp: a lastz on two of them had 8.04 GiB, and 32 ran out of
            # the 146.8 GiB of a job when a lastz was thought to hold them once
            per_lastz = int(2.1 * (2146314909 + 2146314909)) + 2**27
            self.assertGreater(per_lastz, 8.04 * gib)
            self.assertEqual(get_hspz_lastz_memory(None, 32, Genome(24 * 10**9), Genome(23 * 10**9), per_lastz),
                             32 * per_lastz + CACTUS_HSPZ_MEMORY)
            # --lastzMemory, if it is more
            self.assertEqual(get_hspz_lastz_memory(200 * gib, 32, human, mouse), 200 * gib)
            self.assertEqual(get_hspz_lastz_memory(20 * gib, 32, human, mouse), 50 * gib)
            # without <blast cpu> the job has Toil's default cores: one lastz
            self.assertEqual(get_hspz_lastz_memory(None, None, human, mouse), LASTZ_MEMORY_PER_CORE + CACTUS_HSPZ_MEMORY)
        # never more than --maxMemory
        with unittest.mock.patch.dict(os.environ, {'CACTUS_MAX_MEMORY': str(32 * gib), 'CACTUS_DEFAULT_MEMORY': str(2 * gib)}):
            self.assertEqual(get_hspz_lastz_memory(None, 32, human, mouse), 32 * gib)

    def test_hspz_memory(self):
        """ hspZ's job has 6 bytes a base of the pair: it had 4.3 at the most on 16 whole-genome pairs """
        from collections import namedtuple
        from cactus.paf.local_alignment import get_hspz_memory
        Genome = namedtuple('Genome', 'size')
        gib = 2**30
        with unittest.mock.patch.dict(os.environ, {'CACTUS_MAX_MEMORY': str(2**50), 'CACTUS_DEFAULT_MEMORY': str(gib)}):
            self.assertEqual(get_hspz_memory(Genome(3130929248), Genome(2755506813)), 6 * (3130929248 + 2755506813))
            self.assertEqual(get_hspz_memory(Genome(600000), Genome(600000)), 2 * gib)

    def test_chunk_size(self):
        """ hspZ takes whole genomes, which KegAlign cannot: each aligner's chunk size, and what depends on it """
        from collections import namedtuple
        from cactus.paf.local_alignment import get_chunk_size_attrib, get_lastz_walltime, chunked_alignment_memory
        from cactus.shared.common import cactusRootPath
        Genome = namedtuple('Genome', 'size')
        params = ET.parse(os.path.join(cactusRootPath(), 'cactus_progressive_config.xml')).getroot()
        blast = params.find('blast')
        self.assertEqual(get_chunk_size_attrib(params), 'chunkSize')
        blast.set('mapper', 'fastga')
        self.assertEqual(get_chunk_size_attrib(params), 'bigChunkSize')
        blast.set('mapper', 'lastz')
        blast.set('gpu', '1')
        self.assertEqual(get_chunk_size_attrib(params), 'hspzChunkSize')
        self.assertGreaterEqual(float(blast.attrib['hspzChunkSize']), 1e12)
        # KegAlign has 6 Gbp chunks
        blast.set('gpuAligner', 'kegalign')
        self.assertEqual(get_chunk_size_attrib(params), 'bigChunkSize')
        self.assertEqual(float(blast.attrib['bigChunkSize']), 6e9)
        kegalign = [get_lastz_walltime(1.0, params, Genome(a), Genome(b))
                    for a, b in ((1e9, 1e9), (3.1e9, 2.75e9), (6e9, 6e9), (6e9, 2e9))]
        # as does hspZ in a configuration from before it had a chunk size of its own
        blast.set('gpuAligner', 'hspz')
        hspz_chunk_size = blast.attrib.pop('hspzChunkSize')
        self.assertEqual(get_chunk_size_attrib(params), 'bigChunkSize')
        blast.set('hspzChunkSize', hspz_chunk_size)

        # the walltime of a pair is what it was for both, for genomes as big as KegAlign takes
        default = float(blast.find('lastzWalltime').attrib['default'])
        self.assertEqual([get_lastz_walltime(1.0, params, Genome(a), Genome(b))
                          for a, b in ((1e9, 1e9), (3.1e9, 2.75e9), (6e9, 6e9), (6e9, 2e9))], kegalign)
        self.assertAlmostEqual(kegalign[1], default * 5.85 / 12)
        self.assertAlmostEqual(kegalign[2], default)
        # and past that it grows with the product of the two sizes: as for the pairs of 6 Gbp chunks they would be
        self.assertAlmostEqual(get_lastz_walltime(1.0, params, Genome(24e9), Genome(12e9)), 8 * default)
        self.assertAlmostEqual(get_lastz_walltime(1.0, params, Genome(24e9), Genome(2e9)), default * 26 / 12)

        # faffy chunk does not hold a chunk: the same memory for hspZ as for KegAlign, not hspZ's chunk size
        hspz = chunked_alignment_memory(Genome(1e9), Genome(2e9), params)
        blast.set('gpuAligner', 'kegalign')
        self.assertEqual(hspz, chunked_alignment_memory(Genome(1e9), Genome(2e9), params))
        self.assertLess(hspz, 1e10)

    def test_two_bit(self):
        """ The 2bit files lastz reads from a genome too big for one: files of version 0 with the records, byte for
        byte, of a file of either version """
        self._require()
        short_dir, long_dir = os.path.join(self.work_dir, 'short'), os.path.join(self.work_dir, 'long')
        os.mkdir(short_dir)
        os.mkdir(long_dir)
        short = cactus_hspz.TwoBit(cactus_hspz.make_two_bit(self.query, 'query.2bit', short_dir))
        with unittest.mock.patch.object(cactus_hspz, 'TWO_BIT_LONG_FASTA_BYTES', 0):
            long = cactus_hspz.TwoBit(cactus_hspz.make_two_bit(self.query, 'query.2bit', long_dir))
        self.assertEqual((short.version, long.version), (0, 1))
        self.assertEqual(short.names, long.names)
        self.assertEqual(short.lengths, long.lengths)
        self.assertEqual(sorted(short.lengths)[-1], 17000)
        self.assertEqual(sum(short.lengths), os.path.getsize(self.query) - sum(
            len(line) for line in open(self.query) if line.startswith('>')) - sum(1 for line in open(self.query) if not line.startswith('>')))

        def records(two_bit):
            with open(two_bit.path, 'rb') as two_bit_file:
                data = two_bit_file.read()
            return [data[offset:offset + size] for offset, size in zip(two_bit.offsets, two_bit.sizes)]
        self.assertEqual(records(short), records(long))
        # the records of a file of version 0 come one after the other to its end
        self.assertEqual(short.offsets[-1] + short.sizes[-1], os.path.getsize(short.path))

        # a file lastz reads is the genome's own; one of version 1 is made into files of version 0
        self.assertEqual(cactus_hspz.LastzGenome(short, short_dir).files, ['query.2bit'])
        lastz_genome = cactus_hspz.LastzGenome(long, long_dir)
        self.assertEqual(lastz_genome.files, ['query.part0.2bit'])
        # and so is one that is too big, into several
        with unittest.mock.patch.object(cactus_hspz, 'TWO_BIT_PART_BYTES', 10000):
            parts = cactus_hspz.LastzGenome(long, long_dir)
        self.assertGreater(len(parts.files), 2)
        part_records = []
        for name in parts.files:
            part = cactus_hspz.TwoBit(os.path.join(long_dir, name))
            self.assertEqual(part.version, 0)
            self.assertLessEqual(os.path.getsize(part.path), 10000)
            part_records += records(part)
            self.assertEqual([parts.sequences[sequence][1] for sequence in part.names], [parts.files.index(name)] * len(part.names))
        self.assertEqual(part_records, records(short))
        self.assertEqual([parts.sequences[name][0] for name in short.names], list(range(len(short.names))))
        self.assertEqual([parts.sequences[name][2] for name in short.names], short.lengths)

    def test_prepare_segments(self):
        """ A segment file is extended a run of lastz for each 2bit file of each genome its sequences are in, and
        each set of its targets that lastz takes at once """
        from types import SimpleNamespace
        # targets t0 to t3 of 10 bases in two files, queries q0 to q2 in two
        target = SimpleNamespace(files=['target.part0.2bit', 'target.part1.2bit'],
                                 sequences={'t{}'.format(i): (i, i // 2, 10) for i in range(4)})
        query = SimpleNamespace(files=['query.part0.2bit', 'query.part1.2bit'],
                                sequences={'q0': (0, 0, 10), 'q1': (1, 0, 10), 'q2': (2, 1, 10)})
        segments = [('t1', 'q2'), ('t0', 'q1'), ('t0', 'q0'), ('t1', 'q0'), ('t3', 'q1'), ('t0', 'q1')]
        segments_path = os.path.join(self.work_dir, 'tmp1.block0.r0.plus.segments')
        with open(segments_path, 'w') as segments_file:
            segments_file.write('#name1\tstrand1\tzstart1\tname2\tstrand2\tzstart2\tlength\tscore\n')
            for i, (t, q) in enumerate(segments):
                segments_file.write('{}\t+\t{}\t{}\t+\t{}\t5\t500\n'.format(t, i, q, i))
        prefix = os.path.join(self.work_dir, 'job0')

        def read(run):
            files = {}
            for suffix in 'targets', 'queries', 'segments':
                with open('{}.{}'.format(run, suffix)) as run_file:
                    files[suffix] = [line.split()[:4:3] if suffix == 'segments' else line.strip() for line in run_file]
            return files
        runs = cactus_hspz.prepare_segments(segments_path, target, query, prefix)
        self.assertEqual([run[:2] for run in runs], [('target.part0.2bit', 'query.part0.2bit'), ('target.part0.2bit', 'query.part1.2bit'),
                                                     ('target.part1.2bit', 'query.part0.2bit')])
        self.assertEqual(read(runs[0][2]), {'targets': ['t0', 't1'], 'queries': ['q0', 'q1'],
                                            'segments': [['t0', 'q0'], ['t1', 'q0'], ['t0', 'q1'], ['t0', 'q1']]})
        self.assertEqual(read(runs[1][2]), {'targets': ['t1'], 'queries': ['q2'], 'segments': [['t1', 'q2']]})
        self.assertEqual(read(runs[2][2]), {'targets': ['t3'], 'queries': ['q1'], 'segments': [['t3', 'q1']]})
        # t0 and t1 are more than lastz takes at once (each counts a base more)
        with unittest.mock.patch.object(cactus_hspz, 'LASTZ_MAX_SEQUENCE', 21):
            runs = cactus_hspz.prepare_segments(segments_path, target, query, prefix)
        self.assertEqual([read(run[2])['targets'] for run in runs], [['t0'], ['t1'], ['t1'], ['t3']])
        self.assertEqual([read(run[2])['queries'] for run in runs], [['q0', 'q1'], ['q0'], ['q2'], ['q1']])
        with unittest.mock.patch.object(cactus_hspz, 'LASTZ_MAX_SEQUENCE', 22):
            self.assertEqual(len(cactus_hspz.prepare_segments(segments_path, target, query, prefix)), 3)
        # all in one file each, as for any genome lastz takes whole: one run, as there has always been
        for genome in target, query:
            genome.files = genome.files[:1]
            genome.sequences = {name: (order, 0, length) for name, (order, part, length) in genome.sequences.items()}
        runs = cactus_hspz.prepare_segments(segments_path, target, query, prefix)
        self.assertEqual(len(runs), 1)
        self.assertEqual(read(runs[0][2])['queries'], ['q0', 'q1', 'q2'])

    def test_big_genomes(self):
        """ Genomes cut into several 2bit files for lastz, and segment files extended a part at a time, give the
        alignments lastz gives """
        self._require()
        out_path = os.path.join(self.work_dir, 'out.paf')
        prepared, prepare_segments = [], cactus_hspz.prepare_segments

        def prepare(*args):
            prepared.append(prepare_segments(*args))
            return prepared[-1]
        # files of two sequences, and no two of the targets, which are of 30000 bases, at once
        with unittest.mock.patch.object(cactus_hspz, 'TWO_BIT_PART_BYTES', 20000), \
             unittest.mock.patch.object(cactus_hspz, 'LASTZ_MAX_SEQUENCE', 40000), \
             unittest.mock.patch.object(cactus_hspz, 'prepare_segments', prepare):
            self.assertEqual(cactus_hspz.main([self.target, self.query, '--gpus=1', '--threads=2', '--output=' + out_path,
                                               '--workDir=' + self.work_dir] + LASTZ_OPTIONS), 0)
        self.assertEqual(len(set(run[0] for runs in prepared for run in runs)), 2)
        self.assertGreater(len(set(run[1] for runs in prepared for run in runs)), 1)
        self.assertGreater(max(len(runs) for runs in prepared), 1)
        self.assertEqual(self._paf_lines(out_path), self._lastz(LASTZ_OPTIONS))
        self.assertEqual(sorted(os.listdir(self.work_dir)), ['bin', 'out.paf', 'query.fa', 'target.fa'])

    def test_too_long(self):
        """ A sequence longer than lastz takes is an error before hspZ runs """
        self._require()
        with unittest.mock.patch.object(cactus_hspz, 'LASTZ_MAX_SEQUENCE', 25000), \
             unittest.mock.patch.object(sys, 'stderr', new_callable=lambda: open(os.path.join(self.work_dir, 'err'), 'w+')) as err:
            self.assertEqual(cactus_hspz.main([self.target, self.query, '--workDir=' + self.work_dir] + LASTZ_OPTIONS), 1)
            err.seek(0)
            message = err.read()
        self.assertIn('id=T|chr0 of the target is of 30000 bases, and lastz takes no sequence of more than 24999', message)
        self.assertFalse(os.path.exists(self.hspz_log))

    def test_lastz_memory(self):
        """ hspZ's half says how much memory a lastz of the lastz half will need, by the longest sequences """
        self._require()
        segments_dir = os.path.join(self.work_dir, 'segments')
        self.assertEqual(cactus_hspz.main([self.target, self.query, '--workDir=' + self.work_dir,
                                           '--segmentsOut=' + segments_dir] + LASTZ_OPTIONS), 0)
        with open(os.path.join(segments_dir, cactus_hspz.BATCH_DIR.format(0), cactus_hspz.LASTZ_MEMORY_FILE)) as memory_file:
            # all four targets of 30000 bases, which are fewer than a reference bin of hspZ's, and the longest query,
            # each forwards and reversed
            self.assertEqual(int(memory_file.read()), int(2.1 * (120000 + 17000)) + 2**27)
        target, query = (cactus_hspz.TwoBit(cactus_hspz.make_two_bit(genome, name, self.work_dir))
                         for genome, name in ((self.target, 't.2bit'), (self.query, 'q.2bit')))
        opts = cactus_hspz.parse_args(['t', 'q', '--hspz:seq-block-size=40000'])
        self.assertEqual(cactus_hspz.lastz_memory(target, query, opts), int(2.1 * (70000 + 17000)) + 2**27)
        with unittest.mock.patch.object(cactus_hspz, 'LASTZ_MAX_SEQUENCE', 50000):
            self.assertEqual(cactus_hspz.lastz_memory(target, query, opts), int(2.1 * (50000 + 17000)) + 2**27)

    def test_lastz_cores(self):
        """ Without --lastzCores, hspZ's lastz jobs get 16 cores, or fewer if --maxCores or the machine has fewer;
        KegAlign still needs it on a cluster, and takes a whole single machine without it """
        from argparse import Namespace
        from cactus.shared.common import cactusRootPath
        from cactus.shared.configWrapper import ConfigWrapper, HSPZ_LASTZ_CORES
        def cores(aligner='hspz', batch='slurm', lastz_cores=None, max_cores=None, cpus=64):
            config = ET.parse(os.path.join(cactusRootPath(), 'cactus_progressive_config.xml')).getroot()
            config.find('blast').attrib['gpuAligner'] = aligner
            options = Namespace(gpu='1', fastga=False, batchSystem=batch, lastzCores=lastz_cores, lastzMemory=None,
                                maxCores=max_cores)
            with unittest.mock.patch('cactus.shared.configWrapper.cactus_cpu_count', return_value=cpus):
                ConfigWrapper(config).initLastz(options)
            masker = [n for n in config.findall('preprocessor') if n.attrib.get('preprocessJob') == 'lastzRepeatMask'][0]
            return config.find('blast').attrib.get('cpu'), masker.attrib.get('cpu')
        self.assertEqual(HSPZ_LASTZ_CORES, 16)
        # the masker, which runs KegAlign, gets nothing it did not before
        self.assertEqual(cores(), ('16', None))
        self.assertEqual(cores(max_cores=8), ('8', None))
        self.assertEqual(cores(max_cores=sys.maxsize), ('16', None))
        self.assertEqual(cores(lastz_cores=32), ('32', '32'))
        self.assertEqual(cores(batch='single_machine'), ('16', '64'))
        self.assertEqual(cores(batch='single_machine', cpus=6), ('6', '6'))
        self.assertEqual(cores(batch='single_machine', max_cores=12), ('12', '12'))
        self.assertEqual(cores(aligner='kegalign', batch='single_machine'), ('64', '64'))
        self.assertEqual(cores(aligner='kegalign', lastz_cores=32), ('32', '32'))
        with self.assertRaisesRegex(RuntimeError, '--lastzCores must be used with --gpu and KegAlign'):
            cores(aligner='kegalign')

    def test_docker_gpus(self):
        """ A GPU job in Docker has the GPUs the batch system gave it """
        from cactus.shared.common import dockerCommand
        def gpus(**env):
            with unittest.mock.patch.dict(os.environ, env):
                for name in 'SLURM_JOB_GPUS', 'CUDA_VISIBLE_DEVICES':
                    if name not in env:
                        os.environ.pop(name, None)
                call = dockerCommand(tool='cactus', work_dir=self.work_dir, parameters=['true'], dockstore='quay.io/x', gpus=1)[0]
            return call[call.index('--gpus') + 1]
        self.assertEqual(gpus(), '1')
        # on a single machine, Toil's
        self.assertEqual(gpus(CUDA_VISIBLE_DEVICES='3'), '"device=3"')
        self.assertEqual(gpus(SLURM_JOB_GPUS='5,6', CUDA_VISIBLE_DEVICES='0,1'), '"device=5,6"')

    def test_kegalign_memory(self):
        """ KegAlign's job has kegalign and a lastz for each of its cores at once, which is more than the size of
        a small pair says """
        from collections import namedtuple
        from cactus.paf.local_alignment import get_kegalign_memory, LASTZ_MEMORY_PER_CORE, KEGALIGN_MEMORY_PER_BASE
        Genome = namedtuple('Genome', 'size')
        gib = 2**30
        gar, chicken = Genome(1212624635), Genome(1061026024)
        human, mouse = Genome(3130929248), Genome(2755506813)
        by_size = lambda a, b: 15 * (a.size + b.size)
        with unittest.mock.patch.dict(os.environ, {'CACTUS_MAX_MEMORY': str(2**50), 'CACTUS_DEFAULT_MEMORY': str(2 * gib)}):
            # gar and chicken on 32 cores, which had 31.8 GiB by their size and needed 45.5
            memory = get_kegalign_memory(by_size(gar, chicken), 32, gar, chicken)
            self.assertEqual(memory, KEGALIGN_MEMORY_PER_BASE * (gar.size + chicken.size) + 32 * LASTZ_MEMORY_PER_CORE)
            self.assertLess(by_size(gar, chicken), 45.5 * gib)
            self.assertGreater(memory, 1.25 * 45.5 * gib)
            # human and mouse: the size of the pair has it
            self.assertEqual(get_kegalign_memory(by_size(human, mouse), 32, human, mouse), by_size(human, mouse))
            # as it does on few cores
            self.assertEqual(get_kegalign_memory(by_size(gar, chicken), 4, gar, chicken), by_size(gar, chicken))
            # and a lastz cannot hold more than its genomes: four on 0.6 Mbp each, in what any job has
            self.assertEqual(get_kegalign_memory(2 * gib, 4, Genome(600000), Genome(600000)), 2 * gib)
            # without <blast cpu> the job has Toil's default cores: one lastz
            self.assertEqual(get_kegalign_memory(by_size(gar, chicken), None, gar, chicken), by_size(gar, chicken))
        # never more than --maxMemory
        with unittest.mock.patch.dict(os.environ, {'CACTUS_MAX_MEMORY': str(32 * gib), 'CACTUS_DEFAULT_MEMORY': str(2 * gib)}):
            self.assertEqual(get_kegalign_memory(by_size(gar, chicken), 32, gar, chicken), 32 * gib)

    def test_kegalign_status(self):
        """ run_kegalign exits 0 whatever becomes of kegalign, whose output it reads through a process substitution:
        Cactus has to find out how kegalign ended, or a part of the alignments passes for all of them """
        from cactus.shared.common import cactus_call_kegalign, KEGALIGN_STATUS_DIR

        self._require()
        self.target, self.query = self._write_genomes('')
        expected = self._lastz(LASTZ_OPTIONS)
        run_dir = os.path.join(self.work_dir, 'run')
        os.mkdir(run_dir)
        shutil.copy(self.target, os.path.join(run_dir, 'T.fa'))
        shutil.copy(self.query, os.path.join(run_dir, 'Q.fa'))
        command = ['run_kegalign', 'T.fa', 'Q.fa', '--format=paf:wfmash'] + LASTZ_OPTIONS + ['--num_gpu', '1', '--num_threads', '2']
        out_path = os.path.join(run_dir, 'out.paf')

        def call(**env):
            file_store = unittest.mock.Mock()
            if os.path.exists(out_path):
                os.remove(out_path)
            with unittest.mock.patch.dict(os.environ, env):
                cactus_call_kegalign(command, out_path, run_dir, file_store)
            return file_store

        # a kegalign that gets to its end: lastz's alignments, and nothing of Cactus's left behind
        call()
        self.assertGreater(len(expected), 0)
        self.assertEqual(self._paf_lines(out_path), expected)
        self.assertFalse(os.path.exists(os.path.join(run_dir, KEGALIGN_STATUS_DIR)))

        # the stand-in is as run_kegalign is: with its kegalign killed part of the way it exits 0, says nothing
        # that could be looked for, and has some of the alignments
        killed = subprocess.run(command, cwd=run_dir, env=dict(os.environ, FAKE_KEGALIGN_END='kill'),
                                stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
        self.assertEqual(killed.returncode, 0)
        self.assertEqual(killed.stderr, '')
        some = sorted(killed.stdout.splitlines())
        self.assertTrue(0 < len(some) < len(expected), (len(some), len(expected)))
        self.assertTrue(set(some) < set(expected))

        # which Cactus does not take: killed, as the kernel kills what is over its memory
        with self.assertRaisesRegex(RuntimeError, r'exited 0 but kegalign was ended by signal 9 \(SIGKILL\).*--lastzMemory'):
            call(FAKE_KEGALIGN_END='kill')
        self.assertFalse(os.path.exists(out_path))
        # or with an exit status of its own
        with self.assertRaisesRegex(RuntimeError, r'exited 0 but kegalign exited 3:'):
            call(FAKE_KEGALIGN_END='exit')
        self.assertFalse(os.path.exists(out_path))
        # or by a run_kegalign that does not run the kegalign of its PATH, so that nothing says how it ended
        with self.assertRaisesRegex(RuntimeError, r'exited 0 but kegalign did not leave an exit status'):
            call(FAKE_KEGALIGN_PATH=os.path.join(self.bin_dir, 'kegalign'))
        self.assertFalse(os.path.exists(out_path))
        # and after any of them, one that gets to its end is taken
        call()
        self.assertEqual(self._paf_lines(out_path), expected)

    def test_blast_job(self):
        """ With <blast gpu> the blast phase runs hspZ in one job, has lastz extend what it found in the next, or
        in several, each through cactus-hspz, with the hspzArguments of the pair's divergence, and gets lastz's
        alignments.  With gpuAligner="kegalign" its lastz job runs run_kegalign, and without gpu, lastz """
        from toil.common import Toil
        from toil.job import Job
        from cactus.paf.local_alignment import run_hspz, run_lastz
        from cactus.shared.common import makeURL, cactusRootPath

        self._require('paffy')
        # as cactus has them by the blast phase: a name and nothing else, which is what paffy goes by
        self.target, self.query = self._write_genomes('')
        alignments, issued = {}, {}
        for aligner in 'lastz', 'kegalign', 'hspz', 'hspz-batches':
            params = ET.parse(os.path.join(cactusRootPath(), 'cactus_progressive_config.xml')).getroot()
            blast = params.find('blast')
            blast.find(aligner.split('-')[0] + 'Arguments').set('default', ' '.join(LASTZ_OPTIONS))
            if aligner != 'lastz':
                blast.set('gpu', '1')
            if aligner.startswith('hspz'):
                # the GPU aligner of the configuration as it is
                self.assertEqual(blast.attrib['gpuAligner'], 'hspz')
                # the cores of the lastz jobs that follow hspZ's, which is the one started here: no more than
                # hspZ's has, so that Toil could run one there, in the job that has the GPUs
                blast.set('cpu', '2')
                if aligner == 'hspz-batches':
                    # a lastz job for each run of hspZ's files
                    blast.set('hspzBatchSize', '1')
            else:
                blast.set('gpuAligner', 'kegalign')
            out_path = os.path.join(self.work_dir, aligner + '.paf')
            options = Job.Runner.getDefaultOptions(os.path.join(self.work_dir, 'js.' + aligner))
            options.disableCaching = True
            options.maxCores = 2
            options.logFile = os.path.join(self.work_dir, aligner + '.log')
            with Toil(options) as toil:
                target_id = toil.importFile(makeURL(self.target))
                query_id = toil.importFile(makeURL(self.query))
                # a distance past every divergence class's, for the default arguments
                out_id = toil.start(Job.wrapJobFn(run_hspz if aligner.startswith('hspz') else run_lastz, 'T_0', target_id,
                                                  'Q_0', query_id, 10.0, params, cores=2))
                toil.exportFile(out_id, makeURL(out_path))
            with open(out_path) as out_file:
                alignments[aligner] = out_file.read()
            with open(options.logFile) as log_file:
                issued[aligner] = re.findall(r"Issued job '(\w+)'", log_file.read())
            # each GPU aligner ran for its own configuration only
            self.assertEqual(os.path.exists(self.kegalign_log), aligner != 'lastz')
            self.assertEqual(os.path.exists(self.hspz_log), aligner.startswith('hspz'))
        # once, with the job's GPU and cores
        with open(self.kegalign_log) as log_file:
            kegalign_runs = log_file.read().splitlines()
        self.assertEqual(len(kegalign_runs), 1)
        self.assertRegex(kegalign_runs[0], r'^T_0\.fa Q_0\.fa --format=paf:wfmash {} --num_gpu 1 --num_threads 2(\.0)?$'.format(
            re.escape(' '.join(LASTZ_OPTIONS))))
        with open(self.hspz_log) as log_file:
            hspz_runs = log_file.read().splitlines()
        # by the first of the jobs only, once in each run
        self.assertEqual(len(hspz_runs), 2)
        for hspz_run in hspz_runs:
            self.assertTrue(hspz_run.endswith('--gpus 1 --threads 2 --step 2 --hspthresh 2400 --max-hits {}'.format(
                cactus_hspz.MAX_HITS)), hspz_run)
        # and the lastz jobs were ones the leader issued, with what they ask for, which is no GPU: a job that Toil runs
        # in the allocation of the one before it (as it does an only successor that fits there) is not issued
        self.assertEqual(issued['hspz'], ['run_hspz', 'run_hspz_lastz', 'merge_hspz_batches', 'merge_hspz_alignments'])
        self.assertEqual(issued['hspz-batches'][0], 'run_hspz')
        self.assertGreater(issued['hspz-batches'].count('run_hspz_lastz'), 3)
        self.assertEqual(issued['hspz-batches'][-2:], ['merge_hspz_batches', 'merge_hspz_alignments'])
        self.assertGreater(len(alignments['lastz']), 0)
        for aligner in 'kegalign', 'hspz', 'hspz-batches':
            self.assertEqual(sorted(alignments[aligner].splitlines()), sorted(alignments['lastz'].splitlines()))
        # in the same order however many lastz jobs there were
        self.assertEqual(alignments['hspz-batches'], alignments['hspz'])


if __name__ == '__main__':
    unittest.main()
