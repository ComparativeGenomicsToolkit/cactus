import gzip
import os
import random
import shutil
import subprocess
import tempfile
import unittest

from cactus.preprocessor.checkPreprocessedSequence import check_sequence_preserved
from cactus.preprocessor.checkPreprocessedSequence import fasta_digest, hardmask_ok, iter_fasta

SANITIZER = shutil.which('cactus_sanitizeFastaHeaders')

"""Tests the guard that stops a preprocessor from quietly altering the sequence.

Renaming, soft-masking, re-wrapping and reordering are all things the preprocessors
legitimately do and must be accepted.  A changed, truncated, dropped or added
sequence is data corruption and must be fatal.
"""


class TestCase(unittest.TestCase):
    def setUp(self):
        self.tempDir = tempfile.mkdtemp()
        random.seed(1)
        self.records = [('chr1', self.randomSequence(5000)),
                        ('chr2', self.randomSequence(3000)),
                        ('chr3', self.randomSequence(700))]
        self.inputPath = self.writeFasta('in.fa', self.records)

    def tearDown(self):
        shutil.rmtree(self.tempDir, ignore_errors=True)

    def randomSequence(self, length):
        return ''.join(random.choice('ACGT') for _ in range(length))

    def writeFasta(self, name, records, wrap=60):
        path = os.path.join(self.tempDir, name)
        with open(path, 'w') as fh:
            for header, sequence in records:
                fh.write('>%s\n' % header)
                for i in range(0, len(sequence), wrap):
                    fh.write(sequence[i:i + wrap] + '\n')
        return path

    def check(self, name, records, wrap=60, allow_hardmask=False):
        """Run the guard against a fasta built from records, returning the error text."""
        path = self.writeFasta(name, records, wrap)
        try:
            check_sequence_preserved(self.inputPath, path, event_name='testGenome',
                                     step_name='red', allow_hardmask=allow_hardmask)
        except RuntimeError as e:
            return str(e)
        return None

    # things the preprocessors are allowed to do

    @unittest.skipIf(SANITIZER is None, 'cactus_sanitizeFastaHeaders not on PATH')
    def testSanitizerKeepingHeaders(self):
        """ cactus-preprocess runs cactus_sanitizeFastaHeaders -k: the headers as they were, the IUPAC codes made N
        (case kept) as fold_ambiguity does """
        records = [('chr1 a description', 'ACGTRYKMSWBDHVNUacgtrykmswbdhvnu'), ('chr2', ''), ('chr3', 'ACGTN')]
        in_path = self.writeFasta('iupac.fa', records)
        out_path = os.path.join(self.tempDir, 'iupac.out.fa')
        with open(out_path, 'w') as out_file:
            subprocess.check_call([SANITIZER, in_path, 'human', '-k'], stdout=out_file)
        with open(out_path) as out_file:
            out = out_file.read().split('\n')
        # the empty sequence is dropped, as cactus drops it
        self.assertEqual([line for line in out if line.startswith('>')], ['>chr1 a description', '>chr3'])
        self.assertEqual(out[1], 'ACGTNNNNNNNNNNNNacgtnnnnnnnnnnnn')
        self.assertEqual(list(iter_fasta(out_path)), list(iter_fasta(in_path, fold_ambiguity=True))[0::2])

    def testIdentical(self):
        self.assertIsNone(self.check('same.fa', self.records))

    def testRenamed(self):
        renamed = [('renamed%d' % i, s) for i, (_, s) in enumerate(self.records)]
        self.assertIsNone(self.check('renamed.fa', renamed))

    def testSoftMasked(self):
        masked = [(n, s[:100].lower() + s[100:]) for n, s in self.records]
        self.assertIsNone(self.check('masked.fa', masked))

    def testRewrapped(self):
        self.assertIsNone(self.check('wrap80.fa', self.records, wrap=80))
        self.assertIsNone(self.check('wrap7.fa', self.records, wrap=7))

    def testReordered(self):
        self.assertIsNone(self.check('reordered.fa', list(reversed(self.records))))

    def testRenamedReorderedAndMasked(self):
        mixed = [('x', self.records[2][1].lower()),
                 ('y', self.records[0][1]),
                 ('z', self.records[1][1])]
        self.assertIsNone(self.check('mixed.fa', mixed))

    # things that are corruption

    def testTruncatedByOneBase(self):
        cut = [(n, s[:-1]) if n == 'chr2' else (n, s) for n, s in self.records]
        self.assertIn('changed the length', self.check('cut1.fa', cut))

    def testTruncatedHeavily(self):
        cut = [(n, s[:100]) if n == 'chr1' else (n, s) for n, s in self.records]
        error = self.check('cut2.fa', cut)
        self.assertIn('changed the length', error)
        self.assertIn('chr1', error)

    def testSequenceDropped(self):
        self.assertIn('changed the number', self.check('dropped.fa', self.records[:2]))

    def testSequenceAdded(self):
        extra = self.records + [('chr4', self.randomSequence(400))]
        self.assertIn('changed the number', self.check('added.fa', extra))

    def testBaseSubstituted(self):
        def substitute(sequence):
            replacement = 'T' if sequence[10] != 'T' else 'A'
            return sequence[:10] + replacement + sequence[11:]
        changed = [(n, substitute(s)) if n == 'chr3' else (n, s) for n, s in self.records]
        self.assertIn('changed the bases', self.check('substituted.fa', changed))

    # hard-masking, which is allowed only where it is configured

    def testHardMaskAllowed(self):
        hardMasked = [(n, s[:50] + 'N' * 200 + s[250:]) for n, s in self.records]
        self.assertIsNone(self.check('hard.fa', hardMasked, allow_hardmask=True))
        self.assertIn('changed the bases', self.check('hard2.fa', hardMasked))

    def testHardMaskDoesNotExcuseOtherChanges(self):
        altered = [(n, s[:50] + 'N' * 200 + 'ACGT' + s[254:]) if n == 'chr1' else (n, s)
                   for n, s in self.records]
        self.assertIn('not hard-masking',
                      self.check('hard3.fa', altered, allow_hardmask=True))

    def testHardMaskOkHelper(self):
        self.assertTrue(hardmask_ok(b'ACGTACGT', b'ACGTACGT'))
        self.assertTrue(hardmask_ok(b'ACGTACGT', b'ACNNACGT'))
        self.assertFalse(hardmask_ok(b'ACGTACGT', b'ACGTACGA'))
        self.assertFalse(hardmask_ok(b'ACGTACGT', b'ACGTACG'))

    # the digest itself

    def testDigestIgnoresCaseAndWrapping(self):
        wrapped = self.writeFasta('w.fa', self.records, wrap=13)
        masked = self.writeFasta('m.fa', [(n, s.lower()) for n, s in self.records])
        expected = [(l, c) for _, l, c in fasta_digest(self.inputPath)]
        self.assertEqual(expected, [(l, c) for _, l, c in fasta_digest(wrapped)])
        self.assertEqual(expected, [(l, c) for _, l, c in fasta_digest(masked)])

    def testDigestLengths(self):
        self.assertEqual([('chr1', 5000), ('chr2', 3000), ('chr3', 700)],
                         [(n, l) for n, l, _ in fasta_digest(self.inputPath)])

    def testGzipped(self):
        """cactus keeps the whole genomes bgzipped, so either side may be gzipped, in one
        stream or in several (as bgzip writes it)"""
        with open(self.inputPath, 'rb') as fh:
            data = fh.read()
        one_stream = os.path.join(self.tempDir, 'in.fa.gz')
        with open(one_stream, 'wb') as fh:
            fh.write(gzip.compress(data))
        streams = os.path.join(self.tempDir, 'in.streams.fa.gz')
        with open(streams, 'wb') as fh:
            for i in range(0, len(data), 1000):
                fh.write(gzip.compress(data[i:i + 1000]))
        self.assertEqual(fasta_digest(self.inputPath), fasta_digest(one_stream))
        self.assertEqual(fasta_digest(self.inputPath), fasta_digest(streams))
        masked = self.writeFasta('m.fa', [(n, s.lower()) for n, s in self.records])
        check_sequence_preserved(one_stream, masked)
        check_sequence_preserved(masked, streams)
        # and a change is still caught through the compression
        changed = [(n, s[:100] + ('A' if s[100] != 'A' else 'C') + s[101:]) for n, s in self.records]
        with self.assertRaises(RuntimeError):
            check_sequence_preserved(one_stream, self.writeFasta('c.fa', changed))


ANALYSER = shutil.which('cactus_analyseAssembly')


@unittest.skipIf(ANALYSER is None, 'cactus_analyseAssembly is not built')
class AnalyseAssemblyTest(unittest.TestCase):
    """cactus_analyseAssembly's stats, which it collates as it reads the fasta rather than
    holding each sequence, whose memory a chromosome-scale sequence sets"""
    def setUp(self):
        self.tempDir = tempfile.mkdtemp()
        random.seed(2)
        self.sequences = [''.join(random.choice('ACGTacgtNn-') for _ in range(n)) for n in (5000, 0, 3000, 700, 1)]
        # text before the first header, spaces and tabs in a sequence, a header at the end with no sequence
        text = 'not a header\n'
        for i, sequence in enumerate(self.sequences):
            text += '>s{} description\n'.format(i)
            for j in range(0, len(sequence), 60):
                text += sequence[j:j + 30] + (' ' if j % 120 else '\t') + sequence[j + 30:j + 60] + '\n'
        text += '>end'
        self.sequences.append('')
        self.data = text.encode()

    def tearDown(self):
        shutil.rmtree(self.tempDir, ignore_errors=True)

    def write(self, name, data):
        path = os.path.join(self.tempDir, name)
        with open(path, 'wb') as fh:
            fh.write(data)
        return path

    def stats(self, path):
        words = subprocess.check_output([ANALYSER, path], text=True).split()
        return {key.rstrip(':'): value for key, value in zip(words[0::2], words[1::2]) if key != 'Input-sample:'}

    def expected(self):
        lengths = sorted(len(s) for s in self.sequences)
        total = sum(lengths)
        n50 = accumulated = 0
        for length in reversed(lengths):
            n50 = length
            accumulated += length
            if accumulated >= total // 2:
                break
        masked = sum(1 for s in self.sequences for c in s if c in 'Nn' or c.lower() == c)
        ns = sum(s.count('N') + s.count('n') for s in self.sequences)
        return {'Total-sequences': str(len(lengths)), 'Total-length': str(total),
                'Proportion-repeat-masked': '{:f}'.format(masked / total), 'ProportionNs': '{:f}'.format(ns / total),
                'Total-Ns': str(ns), 'N50': str(n50), 'Median-sequence-length': str(lengths[len(lengths) // 2]),
                'Max-sequence-length': str(lengths[-1]), 'Min-sequence-length': str(lengths[0])}

    def testPlain(self):
        self.assertEqual(self.expected(), self.stats(self.write('in.fa', self.data)))

    def testGzipped(self):
        """in one gzip stream, in several (as bgzip writes it) and from stdin"""
        self.assertEqual(self.expected(), self.stats(self.write('in.fa.gz', gzip.compress(self.data))))
        streams = b''.join(gzip.compress(self.data[i:i + 1000]) for i in range(0, len(self.data), 1000))
        self.assertEqual(self.expected(), self.stats(self.write('streams.fa.gz', streams)))
        words = subprocess.check_output([ANALYSER, '-'], input=streams).decode().split()
        self.assertEqual(self.expected(), {k.rstrip(':'): v for k, v in zip(words[2::2], words[3::2])})

    def testTruncatedOrInvalid(self):
        """a gzipped fasta that ends part way through or goes on after its gzip stream with something else, or a
        character that is not a base, is an error, not stats for less than the whole fasta"""
        truncated = self.write('truncated.fa.gz', gzip.compress(self.data)[:-100])
        trailing = self.write('trailing.fa.gz', gzip.compress(self.data) + b'>x\nACGT\n')
        invalid = self.write('invalid.fa', self.data.replace(b'\n', b'\r\n'))
        for path in (truncated, trailing, invalid):
            with self.assertRaises(subprocess.CalledProcessError):
                subprocess.check_output([ANALYSER, path], stderr=subprocess.DEVNULL)


if __name__ == '__main__':
    unittest.main()
