#!/usr/bin/env python3

"""
Unit tests for the pure (non-Toil) logic behind extending a pangenome: the PanSN <-> cactus name
round trip on a published GAF, and splitting a merged GAF back into the per-genome pieces it was
concatenated from.

Both exist because minigraph GAF is in stable coordinates, which adding genomes to a graph does not
change, so a genome's existing mappings can be re-derived against the extended graph instead of
being recomputed.  That only holds if the published GAF round trips exactly, which is what these
pin down.

These are fast and offline.  The end-to-end extension is covered by evolverTest.py.

TestGafOverlapFilterConfig pins down which GAF overlap filter command each <graphmap> setting runs
(the exact filter, gaffilter -x, is on by default; "0" must give the stock command).

TestAddGenomeToSeqFile, at the end, checks that the seqfile cactus-graphmap adds the minigraph
assembly to keeps the pangenome default branch length.
"""

import copy
import gzip
import os
import re
import shutil
import tempfile
import unittest
import xml.etree.ElementTree as ET

from cactus.shared.common import cactusRootPath
from cactus.shared.configWrapper import ConfigWrapper
from cactus.progressive.progressive_decomposition import parse_seqfile
from cactus.refmap.cactus_graphmap import (
    gaf_from_pansn, gaf_to_pansn, pansn_to_event_map, split_gaf_file_by_event, trim_unstable_gaf,
    gaf_to_unstable_commands, overlap_filter_exact, check_overlap_filter_config, apply_mgsplit_filter_overrides,
    one_to_one_filter_options,
    add_genome_to_seqfile)


# a stable GAF line as minigraph writes it: query name, then a path of stable segments with
# orientation marks, then the tags.  only columns 1 and 6 carry sequence names
def gaf_line(query, path, tags='60\ttp:A:P\tcm:i:100'):
    return '{}\t1000\t0\t900\t+\t{}\t2000\t10\t910\t880\t900\t{}\n'.format(query, path, tags)


class TestPansnToEventMap(unittest.TestCase):

    def test_haploid_and_diploid(self):
        self.assertEqual(pansn_to_event_map({'S288C', 'HG002#1', 'HG002#2'}),
                         {'S288C#0': 'S288C', 'HG002#1': 'HG002#1', 'HG002#2': 'HG002#2'})

    def test_explicit_hap_zero_beats_bare_name(self):
        # event_to_pansn_prefix maps both S288C and S288C#0 onto S288C#0.  whichever wins, the map
        # has to be single valued or the round trip would be ambiguous
        prefix_map = pansn_to_event_map({'S288C', 'S288C#0'})
        self.assertEqual(len(prefix_map), 1)
        self.assertIn(prefix_map['S288C#0'], ('S288C', 'S288C#0'))

    def test_dots_in_the_sample(self):
        # a '.' is never a haplotype in a genome name: the old SAMPLE.N spelling is only read in the seqfile
        self.assertEqual(pansn_to_event_map({'KOLF2.1J', 'GCA_054883195.1', 'HG002.1'}),
                         {'KOLF2.1J#0': 'KOLF2.1J', 'GCA_054883195.1#0': 'GCA_054883195.1', 'HG002.1#0': 'HG002.1'})

    def test_non_numeric_suffix_is_part_of_the_sample(self):
        # HG002.pat is not a haplotype suffix, so the whole thing is the sample
        self.assertEqual(pansn_to_event_map({'HG002.pat'}), {'HG002.pat#0': 'HG002.pat'})


class TestGafPansnRoundTrip(unittest.TestCase):

    def round_trip(self, names, cactus_gaf):
        """ cactus -> PanSN -> cactus, which is the path a reused GAF actually takes """
        with tempfile.TemporaryDirectory() as work_dir:
            in_path = os.path.join(work_dir, 'in.gaf')
            pansn_path = os.path.join(work_dir, 'pansn.gaf')
            back_path = os.path.join(work_dir, 'back.gaf')
            with open(in_path, 'w') as in_file:
                in_file.write(cactus_gaf)
            gaf_to_pansn(in_path, pansn_path)
            gaf_from_pansn(names, pansn_path, back_path)
            with open(pansn_path) as pansn_file, open(back_path) as back_file:
                return pansn_file.read(), back_file.read()

    def test_forward_and_back(self):
        names = {'S288C', 'SK1'}
        gaf = gaf_line('id=SK1|chrI', '>id=S288C|chrI>id=S288C|chrII')
        pansn, back = self.round_trip(names, gaf)
        self.assertIn('SK1#0#chrI', pansn)
        self.assertIn('>S288C#0#chrI>S288C#0#chrII', pansn)
        self.assertEqual(back, gaf)

    def test_reverse_steps(self):
        names = {'HG002#1', 'HG002#2', 'GRCh38'}
        gaf = gaf_line('id=HG002#2|chr1', '<id=GRCh38|chr1>id=HG002#1|chr1<id=GRCh38|chr1')
        pansn, back = self.round_trip(names, gaf)
        self.assertIn('<GRCh38#0#chr1>HG002#1#chr1<GRCh38#0#chr1', pansn)
        self.assertEqual(back, gaf)

    def test_stable_subrange_on_a_step(self):
        # a step can name a sub-interval of the stable sequence; only the name part is rewritten
        names = {'S288C', 'SK1'}
        gaf = gaf_line('id=SK1|chrI', '>id=S288C|chrI:100-2000')
        pansn, back = self.round_trip(names, gaf)
        self.assertIn('>S288C#0#chrI:100-2000', pansn)
        self.assertEqual(back, gaf)

    def test_contig_name_containing_a_hash(self):
        # PanSN phase blocks put a fourth '#' field on a path name.  going back, only the first two
        # '#' belong to the prefix
        names = {'HG002#1', 'GRCh38'}
        gaf = gaf_line('id=HG002#1|chr1#0', '>id=GRCh38|chr1#0')
        pansn, back = self.round_trip(names, gaf)
        self.assertIn('HG002#1#chr1#0', pansn)
        self.assertEqual(back, gaf)

    def test_dots_in_the_sample(self):
        names = {'KOLF2.1J', 'GCA_054883195.1'}
        gaf = gaf_line('id=KOLF2.1J|chr1', '>id=GCA_054883195.1|chr1<id=KOLF2.1J|chr1')
        pansn, back = self.round_trip(names, gaf)
        self.assertIn('KOLF2.1J#0#chr1', pansn)
        self.assertIn('>GCA_054883195.1#0#chr1<KOLF2.1J#0#chr1', pansn)
        self.assertEqual(back, gaf)

    def from_pansn(self, names, gaf):
        with tempfile.TemporaryDirectory() as work_dir:
            in_path = os.path.join(work_dir, 'in.gaf')
            out_path = os.path.join(work_dir, 'out.gaf')
            with open(in_path, 'w') as in_file:
                in_file.write(gaf)
            gaf_from_pansn(names, in_path, out_path)
            with open(out_path) as out_file:
                return out_file.read()

    def test_genome_spelled_with_its_hap_zero_is_updated(self):
        # a cactus-named GAF from a cactus that kept the #0 of a genome given as S288C#0, read against a
        # seqfile whose names are normalized to S288C
        gaf = gaf_line('id=SK1|chrI', '>id=S288C#0|chrI<id=SK1|chrI')
        self.assertEqual(self.from_pansn({'S288C', 'SK1'}, gaf), gaf_line('id=SK1|chrI', '>id=S288C|chrI<id=SK1|chrI'))

    def test_dot_is_not_a_haplotype(self):
        # the old SAMPLE.N spelling is only read in a seqfile, so in a GAF it is a genome of that name
        gaf = gaf_line('id=HG002.1|chr1', '>id=GRCh38|chr1<id=HG002.1|chr1')
        self.assertEqual(self.from_pansn({'HG002#1', 'GRCh38'}, gaf), gaf)

    def test_contig_name_containing_a_pipe(self):
        names = {'S288C', 'SK1'}
        gaf = gaf_line('id=SK1|ctg|1', '>id=S288C|chrI')
        pansn, back = self.round_trip(names, gaf)
        self.assertEqual(back, gaf)

    def test_already_cactus_named_gaf_passes_through(self):
        # an older cactus published the GAF in its own naming; reading one back must not mangle it
        names = {'S288C', 'SK1'}
        gaf = gaf_line('id=SK1|chrI', '>id=S288C|chrI')
        with tempfile.TemporaryDirectory() as work_dir:
            in_path = os.path.join(work_dir, 'in.gaf')
            out_path = os.path.join(work_dir, 'out.gaf')
            with open(in_path, 'w') as in_file:
                in_file.write(gaf)
            gaf_from_pansn(names, in_path, out_path)
            with open(out_path) as out_file:
                self.assertEqual(out_file.read(), gaf)

    def test_unknown_prefix_is_left_alone(self):
        # a contig that merely looks like a PanSN prefix belongs to no genome and must not be
        # rewritten into a name that exists in no graph
        gaf = gaf_line('weird#name#ctg', '>other#thing#ctg')
        with tempfile.TemporaryDirectory() as work_dir:
            in_path = os.path.join(work_dir, 'in.gaf')
            out_path = os.path.join(work_dir, 'out.gaf')
            with open(in_path, 'w') as in_file:
                in_file.write(gaf)
            gaf_from_pansn({'S288C'}, in_path, out_path)
            with open(out_path) as out_file:
                self.assertEqual(out_file.read(), gaf)


class TestSplitGafByEvent(unittest.TestCase):

    def split(self, gaf_text, names, gzipped=False):
        work_dir = tempfile.mkdtemp()
        gaf_path = os.path.join(work_dir, 'merged.gaf.gz' if gzipped else 'merged.gaf')
        if gzipped:
            with gzip.open(gaf_path, 'wt') as gaf_file:
                gaf_file.write(gaf_text)
        else:
            with open(gaf_path, 'w') as gaf_file:
                gaf_file.write(gaf_text)
        shard_dir = os.path.join(work_dir, 'shards')
        os.makedirs(shard_dir)
        shard_paths, dropped = split_gaf_file_by_event(gaf_path, names, shard_dir)
        contents = {}
        for event, shard_path in shard_paths.items():
            with open(shard_path) as shard_file:
                contents[event] = shard_file.read()
        return contents, dropped

    def test_partition_is_exact(self):
        # every line lands in exactly one shard, in order: this is what makes the re-derived PAF
        # identical to the original when nothing has been added
        names = {'S288C', 'SK1', 'Y12'}
        lines = [gaf_line('S288C#0#chrI', '>S288C#0#chrI'),
                 gaf_line('S288C#0#chrII', '>S288C#0#chrII'),
                 gaf_line('SK1#0#chrI', '>S288C#0#chrI'),
                 gaf_line('Y12#0#chrI', '>S288C#0#chrI')]
        contents, dropped = self.split(''.join(lines), names)
        self.assertEqual(set(contents), names)
        self.assertEqual(dropped, set())
        self.assertEqual(contents['S288C'], lines[0] + lines[1])
        self.assertEqual(contents['SK1'], lines[2])
        self.assertEqual(''.join(contents[e] for e in ['S288C', 'SK1', 'Y12']), ''.join(lines))

    def test_gzipped_input(self):
        names = {'S288C'}
        line = gaf_line('S288C#0#chrI', '>S288C#0#chrI')
        contents, dropped = self.split(line, names, gzipped=True)
        self.assertEqual(contents, {'S288C': line})

    def test_interleaved_records_still_group(self):
        # append mode means the grouping does not depend on the concatenation order
        names = {'S288C', 'SK1'}
        a1 = gaf_line('S288C#0#chrI', '>S288C#0#chrI')
        b1 = gaf_line('SK1#0#chrI', '>S288C#0#chrI')
        a2 = gaf_line('S288C#0#chrII', '>S288C#0#chrII')
        contents, _ = self.split(a1 + b1 + a2, names)
        self.assertEqual(contents['S288C'], a1 + a2)
        self.assertEqual(contents['SK1'], b1)

    def test_diploid_haplotypes_are_separate_shards(self):
        names = {'HG002#1', 'HG002#2'}
        h1 = gaf_line('HG002#1#chr1', '>GRCh38#0#chr1')
        h2 = gaf_line('HG002#2#chr1', '>GRCh38#0#chr1')
        contents, _ = self.split(h1 + h2, names)
        self.assertEqual(contents, {'HG002#1': h1, 'HG002#2': h2})

    def test_hap_zero_spelling_finds_its_genome(self):
        names = {'S288C', 'SK1'}
        a = gaf_line('id=S288C#0|chrI', '>id=S288C#0|chrI')
        b = gaf_line('id=SK1|chrI', '>id=S288C#0|chrI')
        contents, dropped = self.split(a + b, names)
        self.assertEqual(contents, {'S288C': a, 'SK1': b})
        self.assertEqual(dropped, set())

    def test_dot_is_not_a_haplotype(self):
        # id=HG002.1| is a genome named HG002.1, which is not in the seqfile
        names = {'HG002#1', 'HG002#2'}
        h1 = gaf_line('id=HG002.1|chr1', '>id=GRCh38|chr1')
        h2 = gaf_line('id=HG002#2|chr1', '>id=GRCh38|chr1')
        contents, dropped = self.split(h1 + h2, names)
        self.assertEqual(contents, {'HG002#2': h2})
        self.assertEqual(dropped, {'HG002.1'})

    def test_genome_not_in_seqfile_is_dropped_and_reported(self):
        names = {'S288C'}
        keep = gaf_line('S288C#0#chrI', '>S288C#0#chrI')
        drop = gaf_line('GONE#0#chrI', '>S288C#0#chrI')
        contents, dropped = self.split(keep + drop, names)
        self.assertEqual(contents, {'S288C': keep})
        self.assertEqual(dropped, {'GONE'})

    def test_cactus_named_gaf_splits_too(self):
        names = {'S288C', 'SK1'}
        a = gaf_line('id=S288C|chrI', '>id=S288C|chrI')
        b = gaf_line('id=SK1|chrI', '>id=S288C|chrI')
        contents, dropped = self.split(a + b, names)
        self.assertEqual(contents, {'S288C': a, 'SK1': b})
        self.assertEqual(dropped, set())


class TestTrimUnstableGaf(unittest.TestCase):
    """ gaf2paf reads a record's path start as an offset into its first step.  Extending a graph
    splits nodes, so a reused mapping's offset can end up past the first of the finer nodes that
    replaced the one it was made against -- which gaf2paf asserts on.  Trimming the steps that hold
    none of the alignment puts the offsets back where gaf2paf expects them. """

    NODE_LENS = {'s1': 100, 's2': 50, 's3': 200, 's4': 30, 's5': 80}

    def trim(self, records):
        """ run trim_unstable_gaf over (path, path_len, path_start, path_end) tuples, returning the
        same tuples back """
        with tempfile.TemporaryDirectory() as work_dir:
            lengths_path = os.path.join(work_dir, 'lens.tsv')
            with open(lengths_path, 'w') as lengths_file:
                for node, length in self.NODE_LENS.items():
                    lengths_file.write('{}\t{}\n'.format(node, length))
            in_path = os.path.join(work_dir, 'in.gaf')
            out_path = os.path.join(work_dir, 'out.gaf')
            with open(in_path, 'w') as in_file:
                for path, path_len, path_start, path_end in records:
                    in_file.write('q\t1000\t0\t900\t+\t{}\t{}\t{}\t{}\t880\t900\t60\tcg:Z:900M\n'.format(
                        path, path_len, path_start, path_end))
            trimmed = trim_unstable_gaf(in_path, out_path, lengths_path)
            out = []
            with open(out_path) as out_file:
                for line in out_file:
                    toks = line.rstrip('\n').split('\t')
                    out.append((toks[5], int(toks[6]), int(toks[7]), int(toks[8])))
            return out, trimmed

    def assert_gaf2paf_invariant(self, record):
        """ what gaf2paf assumes: the start offset is inside the first step and the end offset is
        inside the last, and the steps still add up to the stated path length """
        path, path_len, path_start, path_end = record
        steps = [s[1:] for s in re.findall(r'[<>][^<>]+', path)]
        node_lens = [self.NODE_LENS[s] for s in steps]
        self.assertEqual(sum(node_lens), path_len)
        self.assertLess(path_start, node_lens[0])
        self.assertGreater(path_end, path_len - node_lens[-1])

    def test_nothing_to_trim_passes_through(self):
        # the mapping was made against this very graph: every offset is already in its end step
        record = ('>s1>s2>s3', 350, 40, 300)
        out, trimmed = self.trim([record])
        self.assertEqual(out, [record])
        self.assertEqual(trimmed, 0)

    def test_offset_past_the_first_step(self):
        # s1+s2 replaced one 150bp node, so an offset of 120 into it now lands in s2
        out, trimmed = self.trim([('>s1>s2>s3', 350, 120, 300)])
        self.assertEqual(trimmed, 1)
        self.assertEqual(out, [('>s2>s3', 250, 20, 200)])
        self.assert_gaf2paf_invariant(out[0])

    def test_alignment_ends_before_the_last_steps(self):
        out, trimmed = self.trim([('>s3>s2>s1', 350, 10, 200)])
        self.assertEqual(trimmed, 1)
        self.assertEqual(out, [('>s3', 200, 10, 200)])
        self.assert_gaf2paf_invariant(out[0])

    def test_trims_both_ends(self):
        out, trimmed = self.trim([('>s1>s2>s3>s4>s5', 460, 150, 350)])
        self.assertEqual(trimmed, 1)
        # s1 and s2 are wholly before the start, s4 and s5 wholly after the end
        self.assertEqual(out, [('>s3', 200, 0, 200)])
        self.assert_gaf2paf_invariant(out[0])

    def test_offsets_keep_their_span(self):
        # trimming moves the window, it must never resize it
        for record in [('>s1>s2>s3', 350, 120, 300), ('>s1>s2>s3>s4>s5', 460, 150, 350)]:
            out, _ = self.trim([record])
            self.assertEqual(out[0][3] - out[0][2], record[3] - record[2])

    def test_reverse_steps_trim_the_same_way(self):
        # the offsets run along the path as written, so orientation does not enter into it
        out, trimmed = self.trim([('<s1<s2<s3', 350, 120, 300)])
        self.assertEqual(trimmed, 1)
        self.assertEqual(out, [('<s2<s3', 250, 20, 200)])

    def test_single_step_is_never_emptied(self):
        out, trimmed = self.trim([('>s1', 100, 100, 100)])
        self.assertEqual(out, [('>s1', 100, 100, 100)])
        self.assertEqual(trimmed, 0)

    def test_non_path_lines_pass_through(self):
        # a stable path (no orientation marks) is not ours to touch
        with tempfile.TemporaryDirectory() as work_dir:
            lengths_path = os.path.join(work_dir, 'lens.tsv')
            open(lengths_path, 'w').write('s1\t100\n')
            in_path = os.path.join(work_dir, 'in.gaf')
            out_path = os.path.join(work_dir, 'out.gaf')
            text = gaf_line('q', 'chr1')
            open(in_path, 'w').write(text)
            self.assertEqual(trim_unstable_gaf(in_path, out_path, lengths_path), 0)
            with open(out_path) as out_file:
                self.assertEqual(out_file.read(), text)


class TestGafOverlapFilterConfig(unittest.TestCase):
    """ the gaf2unstable | gaffilter command stable_gaf_to_paf() runs, per <graphmap> setting """

    # what the default <graphmap> (minMAPQ 5, minGAFBlockLength 250000, minIdentity 0.5, ratio 5,
    # min length ratio 0.25) gives with the exact filter off: the command every release before it ran
    STOCK = [['gaf2unstable', 'g.gaf', '-g', 'g.gfa', '-o', 'g.len'],
             ['gaffilter', '-', '-r', '5.0', '-m', '0.25', '-q', '5', '-b', '250000', '-i', '0.5']]

    def config(self, **attribs):
        root = ET.parse(os.path.join(cactusRootPath(), 'cactus_progressive_config.xml')).getroot()
        root.find('graphmap').attrib.update(attribs)
        return root

    def commands(self, root, reference='S288C'):
        return gaf_to_unstable_commands(root, 'g.gaf', 'g.gfa', 'g.len', reference)

    def test_exact_is_the_default(self):
        root = self.config()
        self.assertTrue(overlap_filter_exact(root))
        self.assertTrue(check_overlap_filter_config(root))
        cmd, junctions_path, summary_path = self.commands(root)
        self.assertEqual(cmd[0], self.STOCK[0] + ['-n', 'g.gfa.node_table.tsv'])
        self.assertEqual(cmd[1], self.STOCK[1] + ['-x', '--exact-nodes', 'g.gfa.node_table.tsv', '--exact-ref', 'S288C',
                                                  '--a0-paf-ratio', '5.0', '--a0-paf-min-overlap', '0.0', '--gap', '31000',
                                                  '--win-ident', '0.01', '--junctions', 'g.gaf.junctions.tsv',
                                                  '--exact-summary', 'g.gaf.exact.log'])
        self.assertEqual((junctions_path, summary_path), ('g.gaf.junctions.tsv', 'g.gaf.exact.log'))

    def test_off_is_stock(self):
        # "0", and a config from before the attribute existed, both run the stock filter, unchanged
        root = self.config(GAFOverlapFilterExact='0')
        self.assertFalse(check_overlap_filter_config(root))
        self.assertEqual(self.commands(root), (self.STOCK, None, None))
        del root.find('graphmap').attrib['GAFOverlapFilterExact']
        self.assertEqual(self.commands(root), (self.STOCK, None, None))

    def test_no_overlap_filter(self):
        # with GAFOverlapFilterRatio 0 there is no overlap filter to make exact: no error, no gaffilter
        root = self.config(GAFOverlapFilterRatio='0')
        self.assertFalse(overlap_filter_exact(root))
        self.assertEqual(self.commands(root), (self.STOCK[0], None, None))
        root = self.config()
        apply_mgsplit_filter_overrides(root)
        self.assertFalse(overlap_filter_exact(root))
        self.assertEqual(self.commands(root)[1:], (None, None))

    def test_one_to_one_filter(self):
        # off at 0, and for a config from before the attribute existed
        root = self.config(PAFOneToOneFilter='0')
        self.assertIsNone(one_to_one_filter_options(root, 'S288C'))
        del root.find('graphmap').attrib['PAFOneToOneFilter']
        self.assertIsNone(one_to_one_filter_options(root, 'S288C'))
        # on by default: the margin, the graph's nodes as the only targets that take part, the reference left alone
        root = self.config()
        self.assertEqual(one_to_one_filter_options(root, 'S288C'),
                         ['--margin', '0.005', '--target-prefix', 'id=_MINIGRAPH_|', '--ref', 'S288C'])
        self.assertEqual(one_to_one_filter_options(root), ['--margin', '0.005', '--target-prefix', 'id=_MINIGRAPH_|'])
        root = self.config(PAFOneToOneFilter='1', PAFOneToOneFilterMargin='0.02', PAFOneToOneFilterOptions='--pad 10000 -q 5')
        self.assertEqual(one_to_one_filter_options(root, 'S288C', 'mg'),
                         ['--margin', '0.02', '--target-prefix', 'id=mg|', '--ref', 'S288C', '--pad', '10000', '-q', '5'])
        for value in ('-0.01', 'x', ''):
            with self.assertRaises(RuntimeError):
                one_to_one_filter_options(self.config(PAFOneToOneFilter='1', PAFOneToOneFilterMargin=value))
        # mgSplit's reference-only pass turns it off with the other mapping filters
        root = self.config(PAFOneToOneFilter='1')
        apply_mgsplit_filter_overrides(root)
        self.assertIsNone(one_to_one_filter_options(root, 'S288C'))

    def test_exact_options(self):
        root = self.config(GAFOverlapFilterExactRatio='2', GAFOverlapFilterExactGuard='1', GAFOverlapFilterExactGap='21000',
                           GAFOverlapFilterExactOptions='--min-remainder 5000', collapse='all')
        gaffilter = self.commands(root, reference=None)[0][1]
        self.assertNotIn('--exact-ref', gaffilter)
        # collapsing skips filter_paf's -p stage, which the exact filter's notion of "new" models
        self.assertEqual(gaffilter[gaffilter.index('--a0-paf-ratio') + 1], '0')
        for opts in (['--exact-ratio', '2'], ['--guard'], ['--gap', '21000'], ['--min-remainder', '5000']):
            i = gaffilter.index(opts[0])
            self.assertEqual(gaffilter[i:i + len(opts)], opts)

    def test_win_ident(self):
        # on at 0.01 by default; any other margin is passed on as written
        gaffilter = self.commands(self.config(GAFOverlapFilterExactWinIdent='0.05'))[0][1]
        i = gaffilter.index('--win-ident')
        self.assertEqual(gaffilter[i:i + 2], ['--win-ident', '0.05'])
        # 0, empty, and a config from before the attribute existed all leave it off
        for value in ('0', '', None):
            root = self.config(GAFOverlapFilterExactWinIdent=value or '')
            if value is None:
                del root.find('graphmap').attrib['GAFOverlapFilterExactWinIdent']
            self.assertTrue(check_overlap_filter_config(root))
            self.assertNotIn('--win-ident', self.commands(root)[0][1])
        for value in ('-0.01', 'x'):
            with self.assertRaisesRegex(RuntimeError, 'GAFOverlapFilterExactWinIdent> must be a number'):
                check_overlap_filter_config(self.config(GAFOverlapFilterExactWinIdent=value))
        # it is a gaffilter -x option, so the stock filter neither checks nor passes it
        root = self.config(GAFOverlapFilterExact='0', GAFOverlapFilterExactWinIdent='x')
        self.assertFalse(check_overlap_filter_config(root))
        self.assertEqual(self.commands(root), (self.STOCK, None, None))
        with self.assertRaises(RuntimeError):
            check_overlap_filter_config(self.config(GAFOverlapFilterExactRatio='0'))

    def test_trim_removed(self):
        # gaffilter -t is gone: a config that still asks for it fails rather than silently getting -x
        for value in ('1', 'true'):
            with self.assertRaisesRegex(RuntimeError, 'GAFOverlapFilterTrim> has been removed'):
                check_overlap_filter_config(self.config(GAFOverlapFilterTrim=value))
            with self.assertRaises(RuntimeError):
                self.commands(self.config(GAFOverlapFilterTrim=value, GAFOverlapFilterExact='0'))
        # turned off (or its tuning attributes left behind) is harmless
        root = self.config(GAFOverlapFilterTrim='0', GAFOverlapFilterTrimEdge='5000', GAFOverlapFilterTrimMinMAPQ='20',
                           GAFOverlapFilterExact='0')
        self.assertEqual(self.commands(root), (self.STOCK, None, None))


class TestAddGenomeToSeqFile(unittest.TestCase):
    """ cactus-graphmap adds the minigraph assembly to the seqfile cactus-align then reads (the
    chrom-graphmap/*.gm.seqfile of --mgSplit).  the tree cactus-align gets must have the pangenome
    default branch length, which picks <caf annealingRounds>, rather than SeqFile's own 1.0 """

    def setUp(self):
        self.temp_dir = tempfile.mkdtemp()
        config_root = ET.parse(os.path.join(cactusRootPath(), 'cactus_progressive_config.xml')).getroot()
        # the seqfiles below use the old HG002.N spelling of a haplotype
        config_root.find('graphmap').set('dotHaplotypes', '1')
        self.config = ConfigWrapper(config_root)
        self.pg_len = self.config.getDefaultBranchLen(pangenome=True)

    def tearDown(self):
        shutil.rmtree(self.temp_dir)

    def write_seqfile(self, lines):
        path = os.path.join(self.temp_dir, 'seqfile.txt')
        with open(path, 'w') as seq_file:
            seq_file.write('\n'.join(lines) + '\n')
        return path

    def branch_lengths(self, path):
        mc_tree = parse_seqfile(path, self.config, pangenome=True)[0]
        return {mc_tree.getName(leaf) : mc_tree.getWeight(mc_tree.getParent(leaf), leaf) for leaf in mc_tree.getLeaves()}

    def test_no_tree(self):
        # written back without a tree, so cactus-align makes its own star tree
        self.assertNotEqual(self.pg_len, 1.0)
        path = self.write_seqfile(['CHM13\tchm13.fa', 'HG002.1\tpat.fa', '*HG002#2\tmat.fa'])
        add_genome_to_seqfile(path, 'mg.fa', '_MINIGRAPH_', self.pg_len)
        with open(path) as seq_file:
            self.assertEqual(seq_file.read(), 'CHM13\tchm13.fa\nHG002.1\tpat.fa\n*HG002#2\tmat.fa\n_MINIGRAPH_\tmg.fa\n')
        self.assertEqual(self.branch_lengths(path), {name : self.pg_len for name in ['CHM13', 'HG002#1', 'HG002#2', '_MINIGRAPH_']})

    def test_tree(self):
        # a given tree keeps its lengths, and the minigraph assembly and a missing branch get the pangenome default
        path = self.write_seqfile(['(CHM13:0.01,HG002.1,HG002.2:0.03);', 'CHM13\tchm13.fa', 'HG002.1\tpat.fa', 'HG002.2\tmat.fa'])
        add_genome_to_seqfile(path, 'mg.fa', '_MINIGRAPH_', self.pg_len)
        self.assertEqual(self.branch_lengths(path), {'CHM13' : 0.01, 'HG002#1' : self.pg_len, 'HG002#2' : 0.03, '_MINIGRAPH_' : self.pg_len})
        # adding it again changes nothing
        with open(path) as seq_file:
            before = seq_file.read()
        add_genome_to_seqfile(path, 'mg.fa', '_MINIGRAPH_', self.pg_len)
        with open(path) as seq_file:
            self.assertEqual(seq_file.read(), before)


if __name__ == '__main__':
    unittest.main()
