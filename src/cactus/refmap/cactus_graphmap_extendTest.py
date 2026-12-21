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

TestAddGenomeToSeqFile checks that the seqfile cactus-graphmap adds the minigraph assembly to keeps
the pangenome default branch length.

TestMinigraphMapBatch checks the batched per-chromosome mapping's pure parts (<graphmap minigraphMapBatchBytes>):
how the genomes are cut into batches, how the attributes are read, the memory model and the cores it fits a
batch to, and how a batch's output is split back into each genome's, open-file limit included.

TestDelFilterWarnings checks how cactus reads the deletions filter-paf-deletions reports leaving in, from
its stderr, and which of them it warns about (a big one that few contigs assert), and in what words.

TestPruneOtherContigs, at the end, checks the prune of what a --mgSplit wholeGenomeRef construction
added to other chromosomes' reference (<graphmap_split pruneOtherContigs>): which segments and links
go, that the reference never does, that both namings and the --otherContig lump are handled, and
that anything but an rGFA is refused.
"""

import copy
import gzip
import os
import random
import re
import resource
import shutil
import sys
import tempfile
import types
import unittest
import xml.etree.ElementTree as ET

from cactus.shared.common import cactusRootPath, cactus_slurm_max_cores
from cactus.shared.configWrapper import ConfigWrapper
from cactus.progressive.progressive_decomposition import parse_seqfile
from cactus.refmap.cactus_graphmap import (
    gaf_from_pansn, gaf_to_pansn, pansn_to_event_map, split_gaf_file_by_event, trim_unstable_gaf,
    gaf_to_unstable_commands, overlap_filter_exact, check_overlap_filter_config, apply_mgsplit_filter_overrides,
    one_to_one_filter_options, divergent_stretch_filter_options, divergent_stretch_rehome, paf_unalign_options,
    add_genome_to_seqfile, rehome_options_given, check_paf_unalign_tool, rehome_batches, split_paf_lines_by_event,
    minigraph_map_batches, minigraph_map_batch_config, minigraph_map_batch_memory, minigraph_map_batch_fit_cores,
    minigraph_map_batch_limits,
    split_lines_by_event, rebase_junction_rows, JUNCTION_COLUMNS, MINIGRAPH_MAP_BATCH_MAX_GENOMES,
    parse_delfilter_left_in, delfilter_warnings, read_delfilter_warnings, DELFILTER_LEFT_IN_PREFIX,
    DELFILTER_WARNING_PREFIX)
from cactus.refmap.cactus_graphmap_split import (
    prune_other_contigs_gfa, prune_other_contigs_enabled, prune_other_contigs_memory, prune_other_contigs_plan,
    prune_other_contigs_report, prune_own_contigs, scan_rgfa, gfa_ref_contig, PRUNE_MIN_MEMORY)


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
        # (the divergent step, also on by default, is off here: test_divergent_stretch_filter has the two together)
        # off at 0, and for a config from before the attribute existed
        root = self.config(PAFOneToOneFilter='0', PAFDivergentStretchFilter='0')
        self.assertIsNone(one_to_one_filter_options(root))
        self.assertIsNone(paf_unalign_options(root, 'S288C'))
        del root.find('graphmap').attrib['PAFOneToOneFilter']
        self.assertIsNone(paf_unalign_options(root, 'S288C'))
        # on by default: the step and its margin, the graph's nodes as the only targets that take part, the reference left alone
        root = self.config(PAFDivergentStretchFilter='0')
        self.assertEqual(paf_unalign_options(root, 'S288C'),
                         ['--one-to-one', '--margin', '0.005', '--target-prefix', 'id=_MINIGRAPH_|', '--ref', 'S288C'])
        self.assertEqual(paf_unalign_options(root), ['--one-to-one', '--margin', '0.005', '--target-prefix', 'id=_MINIGRAPH_|'])
        root = self.config(PAFOneToOneFilter='1', PAFOneToOneFilterMargin='0.02', PAFOneToOneFilterOptions='--pad 10000 -a 2000',
                           PAFDivergentStretchFilter='0')
        self.assertEqual(paf_unalign_options(root, 'S288C', 'mg'),
                         ['--one-to-one', '--margin', '0.02', '--pad', '10000', '-a', '2000', '--target-prefix', 'id=mg|', '--ref', 'S288C'])
        for value in ('-0.01', 'x', ''):
            with self.assertRaises(RuntimeError):
                paf_unalign_options(self.config(PAFOneToOneFilter='1', PAFOneToOneFilterMargin=value))
        # mgSplit's reference-only pass turns it off with the other mapping filters
        root = self.config(PAFOneToOneFilter='1')
        apply_mgsplit_filter_overrides(root)
        self.assertIsNone(paf_unalign_options(root, 'S288C'))

    def test_divergent_stretch_filter(self):
        # on by default, with the one-to-one filter: one paf-unalign run of both steps
        root = self.config()
        self.assertEqual(divergent_stretch_filter_options(root), ['--divergent', '--min-rate', '0.03', '--max-distance', '100000'])
        self.assertEqual(paf_unalign_options(root, 'S288C'),
                         ['--one-to-one', '--margin', '0.005', '--divergent', '--min-rate', '0.03', '--max-distance', '100000',
                          '--target-prefix', 'id=_MINIGRAPH_|', '--ref', 'S288C'])
        # off at 0, and for a config from before the attribute existed
        self.assertIsNone(divergent_stretch_filter_options(self.config(PAFDivergentStretchFilter='0')))
        del root.find('graphmap').attrib['PAFDivergentStretchFilter']
        self.assertIsNone(divergent_stretch_filter_options(root))
        # on its own
        root = self.config(PAFOneToOneFilter='0', PAFDivergentStretchFilter='1', PAFDivergentStretchFilterMinRate='0.05',
                           PAFDivergentStretchFilterMaxDistance='10000', PAFDivergentStretchFilterOptions='--min-bins 4 -k 100')
        self.assertEqual(paf_unalign_options(root, 'S288C'),
                         ['--divergent', '--min-rate', '0.05', '--max-distance', '10000', '--min-bins', '4', '-k', '100',
                          '--target-prefix', 'id=_MINIGRAPH_|', '--ref', 'S288C'])
        for attrib, values in (('PAFDivergentStretchFilterMinRate', ('-0.01', '1.5', 'x', '')),
                               ('PAFDivergentStretchFilterMaxDistance', ('-1', '1.5', 'x', ''))):
            for value in values:
                with self.assertRaises(RuntimeError):
                    paf_unalign_options(self.config(PAFDivergentStretchFilter='1', **{attrib: value}))
        # mgSplit's reference-only pass turns it off with the other mapping filters
        root = self.config(PAFDivergentStretchFilter='1')
        apply_mgsplit_filter_overrides(root)
        self.assertIsNone(paf_unalign_options(root, 'S288C'))

    def test_divergent_stretch_rehome(self):
        # on by default, with the divergent step, whose command line it leaves alone (its own options are added by
        # the job, which has the files)
        root = self.config()
        self.assertTrue(divergent_stretch_rehome(root))
        self.assertEqual(paf_unalign_options(root, 'S288C'),
                         paf_unalign_options(self.config(PAFDivergentStretchRehome='0'), 'S288C'))
        # off at 0, and for a config from before the attribute existed
        self.assertFalse(divergent_stretch_rehome(self.config(PAFDivergentStretchRehome='0')))
        del root.find('graphmap').attrib['PAFDivergentStretchRehome']
        self.assertFalse(divergent_stretch_rehome(root))
        # and off without the divergent step
        self.assertFalse(divergent_stretch_rehome(self.config(PAFDivergentStretchRehome='1', PAFDivergentStretchFilter='0')))
        # mgSplit's reference-only pass turns it off with the other mapping filters
        root = self.config()
        apply_mgsplit_filter_overrides(root)
        self.assertFalse(divergent_stretch_rehome(root))

    def test_rehome_options_without_rehome(self):
        # the rehome step's options, long, short, with a value attached or not, and none of the divergent step's
        options = '--bin-rate 0.05 --rehome-min-gain 0.02 -G g.gfa --seqfile=s.txt -j4 --threads 2 -M mm2'
        self.assertEqual(rehome_options_given(self.config(PAFDivergentStretchFilterOptions=options)),
                         ['--rehome-min-gain', '-G', '--seqfile=s.txt', '-j4', '--threads', '-M'])
        self.assertEqual(rehome_options_given(self.config(PAFDivergentStretchFilterOptions='--bin-rate 0.05 --divergent-bin 500')), [])
        # with the rehome step off, they are refused before anything is mapped
        with self.assertRaisesRegex(RuntimeError, r'options of the rehome step \(--rehome-min-gain\)'):
            check_paf_unalign_tool(self.config(PAFDivergentStretchRehome='0',
                                               PAFDivergentStretchFilterOptions='--rehome-min-gain 0.02'))
        # without the divergent step, its options are not passed at all, so they do not matter
        check_paf_unalign_tool(self.config(PAFOneToOneFilter='0', PAFDivergentStretchFilter='0', PAFDivergentStretchRehome='0',
                                           PAFDivergentStretchFilterOptions='--rehome-min-gain 0.02'))

    def test_rehome_batches(self):
        class FileID(str):
            def __new__(cls, name, size):
                file_id = str.__new__(cls, name)
                file_id.size = size
                return file_id
        seq_id_map = {'c': FileID('c', 40), 'a': FileID('a', 30), 'b': FileID('b', 30), 'd': FileID('d', 150),
                      'e': FileID('e', 10), 'ref': None}
        # sorted by event, cut where the next genome would take a batch over the limit; a genome over it alone
        self.assertEqual([sorted(batch) for batch in rehome_batches(seq_id_map, 100)], [['a', 'b', 'c'], ['d'], ['e']])
        self.assertEqual(rehome_batches(seq_id_map, 100)[0]['a'].size, 30)
        # all in one when they fit, as they do in any small run
        self.assertEqual([sorted(batch) for batch in rehome_batches(seq_id_map, 260)], [['a', 'b', 'c', 'd', 'e']])
        self.assertEqual(rehome_batches({'ref': None}, 100), [{}])

    def test_split_paf_lines_by_event(self):
        lines = ['id=b|c1\t10\t0\t5\t+\tid=_MINIGRAPH_|s1\n', 'id=a|c1\t10\t0\t5\t+\tid=_MINIGRAPH_|s1\n',
                 'id=ref|chr1\t10\t0\t5\t+\tid=_MINIGRAPH_|s1\n', 'c|c2\t10\t0\t5\t+\tid=_MINIGRAPH_|s2\n',
                 'id=b|c2\t10\t0\t5\t+\tid=_MINIGRAPH_|s2\n', 'a\t10\t0\t5\t+\tid=_MINIGRAPH_|s2\n']
        temp_dir = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, temp_dir)
        paf_path = os.path.join(temp_dir, 'in.paf')
        with open(paf_path, 'w') as paf_file:
            paf_file.write(''.join(lines))
        out_paths = [os.path.join(temp_dir, 'out.{}.paf'.format(i)) for i in range(2)]
        split_paf_lines_by_event(paf_path, out_paths, {b'a': 0, b'b': 1, b'c': 1})
        outs = []
        for out_path in out_paths:
            with open(out_path) as out_file:
                outs.append(out_file.read())
        # by the query's genome, with or without id=, in their order; one of no batch's genome to the first
        self.assertEqual(outs[0], lines[1] + lines[2] + lines[5])
        self.assertEqual(outs[1], lines[0] + lines[3] + lines[4])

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



class TestDelFilterWarnings(unittest.TestCase):
    """ filter-paf-deletions reports each deletion it leaves in on stderr, a tab-separated line apiece;
    cactus warns about those of delFilter bp or more that fewer than delFilterMinSupport contigs assert """

    @staticmethod
    def left_in(query, ref_path, size, support, drop_matches=1366170):
        return '\t'.join([DELFILTER_LEFT_IN_PREFIX, query, '142631419', '2229030', '2239856', '724828', '2229030',
                          str(drop_matches), ref_path, '5097', '77819143', str(size), str(support)]) + '\n'

    def stderr(self):
        # the chr9 scaffolding error of a 232-sample HPRC build, among a consensus deletion, a small one
        # (that -s found) and the tool's other output
        return ['[filter-paf-deletions]: Loaded graph\n',
                '[filter-paf-deletions]: detected deletion of size 77793519 with overlap 150319 on ref path id=CHM13|chr9\n',
                '  I=5838779: id=NA18967#1|JBKABW010000009.1\t142631419\t2227511\t2229030\t+\tid=_MINIGRAPH_|s35941\n',
                self.left_in('id=NA18967#1|JBKABW010000009.1', 'id=CHM13|chr9', 77793519, 1),
                self.left_in('id=HG002#1|chr9', 'id=CHM13|chr9', 30000000, 5),
                self.left_in('id=HG002#2|ctg7', 'id=CHM13|chr9', 600000, 1, drop_matches=400000),
                DELFILTER_LEFT_IN_PREFIX + '\ttoo\tfew\tcolumns\n',
                'CACTUS-LOGGED-MEMORY-IN-KB: 7044916\n']

    def test_parse(self):
        rows = parse_delfilter_left_in(self.stderr())
        self.assertEqual([(r['query'], r['size'], r['support']) for r in rows],
                         [('id=NA18967#1|JBKABW010000009.1', 77793519, 1), ('id=HG002#1|chr9', 30000000, 5),
                          ('id=HG002#2|ctg7', 600000, 1)])
        self.assertEqual(rows[0], {'query': 'id=NA18967#1|JBKABW010000009.1', 'query_len': 142631419,
                                   'junction_start': 2229030, 'junction_end': 2239856, 'drop_start': 724828,
                                   'drop_end': 2229030, 'drop_matches': 1366170, 'ref_path': 'id=CHM13|chr9',
                                   'ref_start': 5097, 'ref_end': 77819143, 'size': 77793519, 'support': 1})

    def test_older_tool(self):
        # a build that predates the report: no warning, and no error
        old = [line for line in self.stderr() if not line.startswith(DELFILTER_LEFT_IN_PREFIX)]
        self.assertEqual(parse_delfilter_left_in(old), [])
        self.assertEqual(delfilter_warnings(parse_delfilter_left_in(old), 10000000, 2, 0.01, 1000000), [])

    def test_warnings(self):
        rows = parse_delfilter_left_in(self.stderr())
        warnings = delfilter_warnings(rows, 10000000, 2, 0.01, 1000000)
        self.assertEqual(len(warnings), 1)
        warning = warnings[0]
        self.assertNotIn('\n', warning)
        for text in ['77.79 Mb (77,793,519 bp) deletion of chr9:5097-77819143 (CHM13)', 'only 1 input contig asserts (delFilterMinSupport is 2)',
                     'contig JBKABW010000009.1 of NA18967#1 (142,631,419 bp)', 'jump across it at query 2229030-2239856',
                     'query 724828-2229030 of that contig, 1,366,170 matched bases',
                     'delFilterThreshold (777,935) and delFilterMaxRemove (1,000,000)',
                     'The join stays in the graph', 'one snarl spanning at least chr9:5097-77819143',
                     'so does the clipped graph unless clipping removes the junction',
                     'scaffolding error', 'split it at the junction',
                     'cactus-graphmap-join --delEdgeFilter N, for an N below 77,793,519', 'keeping every base',
                     'Raising delFilterMaxRemove above 1,366,170', 'drops out of the clipped graph']:
            self.assertIn(text, warning)
        # the support and size thresholds are the config's
        self.assertEqual(len(delfilter_warnings(rows, 10000000, 6, 0.01, 1000000)), 2)
        self.assertEqual(len(delfilter_warnings(rows, 500000, 2, 0.01, 1000000)), 2)
        self.assertEqual(len(delfilter_warnings(rows, 77793520, 2, 0.01, 1000000)), 0)
        self.assertIn('delFilterMaxRemove is off', delfilter_warnings(rows, 10000000, 2, 0.01, None)[0])

    def test_log_head(self):
        # filter_paf_deletions() puts them at the head of its log, for the export to find
        warnings = delfilter_warnings(parse_delfilter_left_in(self.stderr()), 500000, 2, 0.01, 1000000)
        with tempfile.TemporaryDirectory() as temp_dir:
            log_path = os.path.join(temp_dir, 'mg.paf.filter.log')
            with open(log_path, 'w') as log_file:
                for warning in warnings:
                    log_file.write(DELFILTER_WARNING_PREFIX + warning + '\n')
                log_file.write(''.join(self.stderr()))
            self.assertEqual(read_delfilter_warnings(log_path), warnings)
            with open(log_path, 'w') as log_file:
                log_file.write(''.join(self.stderr()))
            self.assertEqual(read_delfilter_warnings(log_path), [])


def rgfa_segment(name, seq, sn, sr, so=0):
    """ an rGFA S line as minigraph writes it """
    return 'S\t{}\t{}\tLN:i:{}\tSN:Z:{}\tSO:i:{}\tSR:i:{}\n'.format(name, seq, len(seq), sn, so, sr)

def rgfa_link(a, b, sr):
    return 'L\t{}\t+\t{}\t+\t0M\tSR:i:{}\n'.format(a, b, sr)


class TestPruneOtherContigs(unittest.TestCase):
    """ the prune of a --mgSplit wholeGenomeRef graph, built for one chromosome but against the whole
    reference, back to what that chromosome's construction could have added to its own reference
    (prune_other_contigs_plan) """

    # CHM13's chr4, chr10 and chr22, each as linear rank-0 segments, plus what chr4's haplotypes added:
    #   s9          a bubble on chr4                                  kept
    #   s10-s11     a component on chr10 alone (eg D4Z4 units)        dropped, with its 3 links
    #   s12         bridging chr4's s3 and chr22's s7                 kept, its link onto s7 dropped
    #   s13         attached to nothing                               dropped
    #   s14         a component on chr22 alone                        dropped, with its link
    # and three sample links between rank-0 segments: a deletion on chr4 (kept), a deletion on chr10
    # and a translocation from chr4 onto chr10 (both dropped)
    SEGMENTS = [('s1', 'ACGTACGTAC', 'chr4', 0), ('s2', 'ACGTACGTAC', 'chr4', 0), ('s3', 'ACGTACGTAC', 'chr4', 0),
                ('s4', 'GGGGCCCCAA', 'chr10', 0), ('s5', 'GGGGCCCCAA', 'chr10', 0), ('s6', 'GGGGCCCCAA', 'chr10', 0),
                ('s7', 'TTTTAAAA', 'chr22', 0), ('s8', 'TTTTAAAA', 'chr22', 0),
                ('s9', 'AAA', 'HG1#1|ctg1', 1),
                ('s10', 'CCCCCCCCCCCC', 'HG1#1|ctg1', 1), ('s11', 'CCCCCCCC', 'HG1#1|ctg1', 1),
                ('s12', 'GGGGG', 'HG2#1|ctg7', 2),
                ('s13', 'TT', 'HG2#1|ctg9', 2),
                ('s14', 'AAAAAAA', 'HG1#1|ctg3', 1)]
    LINKS = [('s1', 's2', 0), ('s2', 's3', 0), ('s4', 's5', 0), ('s5', 's6', 0), ('s7', 's8', 0),
             ('s1', 's9', 1), ('s9', 's2', 1),
             ('s4', 's10', 1), ('s10', 's11', 1), ('s11', 's5', 1),
             ('s3', 's12', 2), ('s12', 's7', 2),
             ('s8', 's14', 1),
             ('s1', 's3', 1),
             ('s4', 's6', 2),
             ('s3', 's4', 2)]
    KEPT_SEGMENTS = {'s1', 's2', 's3', 's4', 's5', 's6', 's7', 's8', 's9', 's12'}
    KEPT_LINKS = {('s1', 's2'), ('s2', 's3'), ('s4', 's5'), ('s5', 's6'), ('s7', 's8'), ('s1', 's9'), ('s9', 's2'),
                  ('s3', 's12'), ('s1', 's3')}

    def setUp(self):
        self.work_dir = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.work_dir)

    def write_gfa(self, segments, links, name='g.gfa', pansn=False, gzipped=False):
        """ the toy graph, named as the cactus pipeline names it (id=CHM13|chr4) or in PanSN (CHM13#0#chr4) """
        def sn(name, rank):
            if rank == 0:
                return 'CHM13#0#' + name if pansn else 'id=CHM13|' + name
            return name.replace('|', '#') if pansn else 'id=' + name
        text = 'H\tVN:Z:1.0\n'
        text += ''.join(rgfa_segment(n, seq, sn(c, r), r) for n, seq, c, r in segments)
        text += ''.join(rgfa_link(a, b, r) for a, b, r in links)
        path = os.path.join(self.work_dir, name + ('.gz' if gzipped else ''))
        with (gzip.open(path, 'wt') if gzipped else open(path, 'w')) as gfa_file:
            gfa_file.write(text)
        return path

    def read_gfa(self, path):
        """ (S names, L (from, to) pairs, every line) of a GFA """
        with open(path) as gfa_file:
            lines = gfa_file.readlines()
        segs = set(line.split('\t')[1] for line in lines if line.startswith('S\t'))
        links = set(tuple(line.split('\t')[1:4:2]) for line in lines if line.startswith('L\t'))
        return segs, links, lines

    def prune(self, chrom, segments=None, links=None, bin_ref_contigs=None, **kwargs):
        in_path = self.write_gfa(segments or self.SEGMENTS, links or self.LINKS, **kwargs)
        out_path = os.path.join(self.work_dir, 'pruned.gfa')
        summary = prune_other_contigs_gfa(in_path, out_path, chrom, bin_ref_contigs)
        return summary, self.read_gfa(out_path)

    def assert_reference_kept(self, segments, links, kept_segs, kept_links):
        # every rank-0 segment and rank-0 link survives, whatever else goes
        self.assertTrue(set(n for n, _, _, r in segments if r == 0) <= kept_segs)
        self.assertTrue(set((a, b) for a, b, r in links if r == 0) <= kept_links)

    def test_other_chromosome_material_goes(self):
        summary, (segs, links, lines) = self.prune('chr4')
        self.assertEqual(segs, self.KEPT_SEGMENTS)
        self.assertEqual(links, self.KEPT_LINKS)
        self.assert_reference_kept(self.SEGMENTS, self.LINKS, segs, links)
        # anything that is neither S nor L is copied, and what is kept is copied unchanged and in order
        self.assertEqual(lines[0], 'H\tVN:Z:1.0\n')
        with open(os.path.join(self.work_dir, 'g.gfa')) as gfa_file:
            self.assertEqual([line for line in gfa_file if line in lines], lines)
        self.assertEqual(summary['own_contigs'], ['chr4'])
        self.assertEqual(summary['dropped_components'], {'chr10': (1, 2, 20), 'chr22': (1, 1, 7), 'none': (1, 1, 2)})
        self.assertEqual(summary['bridging_components'], {'chr22,chr4': (1, 1, 5)})
        self.assertEqual(summary['links_to_dropped_segments'], 4)
        self.assertEqual(summary['sample_links_onto_other_contigs'], {'chr10': 2, 'chr22': 1})
        self.assertEqual((summary['dropped_segments'], summary['dropped_bp'], summary['dropped_links']), (4, 29, 7))
        report = prune_other_contigs_report(summary)
        self.assertIn('dropped 1 non-reference component(s) attached only to chr10: 2 segments, 20 bp', report)
        self.assertIn('kept 1 bridging component(s) attached to chr22,chr4: 1 segments, 5 bp (their sample links onto '
                      'other contigs are dropped)', report)
        self.assertIn('dropped 1 non-reference component(s) attached to no reference contig: 1 segments, 2 bp', report)
        self.assertEqual(report[-1], 'kept 10 of 14 segments (29 bp dropped) and 9 of 16 links')

    def test_from_the_other_side(self):
        # chr10's graph keeps the chr10 component and the chr10 deletion, and loses chr4's bubble, the
        # bridge (which touches no chr10 reference), the chr4 deletion and the translocation, whose
        # other end is on chr4's reference
        summary, (segs, links, _) = self.prune('chr10')
        self.assertEqual(segs, {'s1', 's2', 's3', 's4', 's5', 's6', 's7', 's8', 's10', 's11'})
        self.assertEqual(links, {('s1', 's2'), ('s2', 's3'), ('s4', 's5'), ('s5', 's6'), ('s7', 's8'),
                                 ('s4', 's10'), ('s10', 's11'), ('s11', 's5'), ('s4', 's6')})
        self.assertEqual(summary['bridging_components'], {})
        self.assertEqual(summary['sample_links_onto_other_contigs'], {'chr4': 2})

    def test_pansn_and_gzip_prune_the_same(self):
        _, cactus = self.prune('chr4')
        for kwargs in ({'pansn': True}, {'gzipped': True}, {'pansn': True, 'gzipped': True}):
            summary, pruned = self.prune('chr4', **kwargs)
            self.assertEqual(pruned[:2], cactus[:2])
            self.assertEqual(summary['dropped_links'], 7)

    def test_contig_names(self):
        self.assertEqual(gfa_ref_contig('id=CHM13|chr4'), 'chr4')
        self.assertEqual(gfa_ref_contig('CHM13#0#chr4'), 'chr4')
        self.assertEqual(gfa_ref_contig('S288C#chrIV'), 'chrIV')
        self.assertEqual(gfa_ref_contig('chr4'), 'chr4')
        self.assertEqual(gfa_ref_contig('id=CHM13|chrUn#1'), 'chrUn#1')

    def test_other_contig_lump(self):
        # the --otherContig bin (chrOther) owns the contigs its own reference fasta holds: chrUn_a and
        # chrUn_b, not chr1.  A sample link between its two contigs is its own, and stays
        segments = [('a1', 'ACGT', 'chrUn_a', 0), ('a2', 'ACGT', 'chrUn_a', 0), ('b1', 'GGCC', 'chrUn_b', 0),
                    ('c1', 'TTTTTTTT', 'chr1', 0), ('c2', 'TTTTTTTT', 'chr1', 0),
                    ('x1', 'AA', 'HG1#1|u1', 1), ('x2', 'CCC', 'HG1#1|u2', 1)]
        links = [('a1', 'a2', 0), ('c1', 'c2', 0), ('a1', 'x1', 1), ('x1', 'a2', 1), ('c1', 'x2', 1), ('x2', 'c2', 1),
                 ('a2', 'b1', 1), ('b1', 'c1', 1)]
        calls = []
        def bin_ref_contigs():
            calls.append(1)
            return {'id=CHM13|chrUn_a', 'id=CHM13|chrUn_b', 'id=CHM13|chrUn_gone'}
        summary, (segs, kept_links, _) = self.prune('chrOther', segments, links, bin_ref_contigs)
        self.assertEqual(calls, [1])
        self.assertEqual(summary['own_contigs'], ['chrUn_a', 'chrUn_b'])
        self.assertEqual(segs, {'a1', 'a2', 'b1', 'c1', 'c2', 'x1'})
        self.assertEqual(kept_links, {('a1', 'a2'), ('c1', 'c2'), ('a1', 'x1'), ('x1', 'a2'), ('a2', 'b1')})
        self.assert_reference_kept(segments, links, segs, kept_links)
        # a plain set does as well as the function
        self.assertEqual(self.prune('chrOther', segments, links, {'chrUn_a', 'chrUn_b'})[1][:2], (segs, kept_links))

    def test_named_chromosome_never_reads_the_fasta(self):
        def bin_ref_contigs():
            raise AssertionError('the bin reference fasta is only for the --otherContig lump')
        self.assertEqual(self.prune('chr4', bin_ref_contigs=bin_ref_contigs)[1][0], self.KEPT_SEGMENTS)
        self.assertEqual(prune_own_contigs('chr4', ['chr4', 'chr10'], bin_ref_contigs), {'chr4'})

    def test_no_own_contig_is_an_error(self):
        with self.assertRaisesRegex(RuntimeError, 'nothing to prune it back to'):
            self.prune('chrOther', bin_ref_contigs={'chrUn_x'})
        with self.assertRaises(RuntimeError):
            self.prune('chr5')

    def test_nothing_to_prune(self):
        # only chr4's own material: nothing goes, and the job leaves the graphs as they were
        segments = [s for s in self.SEGMENTS if s[0] in ('s1', 's2', 's3', 's4', 's9')]
        links = [l for l in self.LINKS if l[0] in ('s1', 's2', 's9') and l[1] in ('s2', 's3', 's9')]
        scan = scan_rgfa(self.write_gfa(segments, links))
        prune = prune_other_contigs_plan(scan, {'chr4'})
        self.assertFalse(prune.dropped())
        self.assertEqual(prune_other_contigs_report(prune.summary)[-1], 'kept 5 of 5 segments (0 bp dropped) and 5 of 5 links')

    def test_not_an_rgfa(self):
        path = os.path.join(self.work_dir, 'plain.gfa')
        with open(path, 'w') as gfa_file:
            gfa_file.write('S\ts1\tACGT\nS\ts2\tACGT\nL\ts1\t+\ts2\t+\t0M\n')
        with self.assertRaisesRegex(RuntimeError, 'Segment s1 .* has no SR:i: tag: it is not an rGFA'):
            scan_rgfa(path)
        two_segments = rgfa_segment('s1', 'ACGT', 'id=CHM13|chr4', 0) + rgfa_segment('s2', 'ACGT', 'id=CHM13|chr4', 0)
        # a link without its rank could be a sample link onto another chromosome, which the prune
        # would then keep, so it is refused as a segment without one is
        with open(path, 'w') as gfa_file:
            gfa_file.write(two_segments + 'L\ts1\t+\ts2\t+\t0M\n')
        with self.assertRaisesRegex(RuntimeError, 'Link s1 \\+ s2 \\+ .* has no SR:i: tag: it is not an rGFA'):
            scan_rgfa(path)
        # a path can name a segment the prune drops, and the prune does not know how to cut one
        for path_line in ('W\tHG1\t1\tctg1\t0\t8\t>s1>s2\n', 'P\tHG1#1#ctg1\ts1+,s2+\t*\n'):
            with open(path, 'w') as gfa_file:
                gfa_file.write(two_segments + rgfa_link('s1', 's2', 0) + path_line)
            with self.assertRaisesRegex(RuntimeError, 'has {} lines'.format(path_line[0])):
                scan_rgfa(path)
        with open(path, 'w') as gfa_file:
            gfa_file.write(rgfa_segment('s1', 'ACGT', 'id=CHM13|chr4', 0) + rgfa_link('s1', 's2', 0))
        with self.assertRaisesRegex(RuntimeError, 'have no S line'):
            scan_rgfa(path)

    def test_config(self):
        root = ET.parse(os.path.join(cactusRootPath(), 'cactus_progressive_config.xml')).getroot()
        node = root.find('graphmap_split')
        # on in the default config, and in one without the attribute
        self.assertEqual(node.get('pruneOtherContigs'), '1')
        self.assertTrue(prune_other_contigs_enabled(root))
        del node.attrib['pruneOtherContigs']
        self.assertTrue(prune_other_contigs_enabled(root))
        for value in ('0', 'false', 'False'):
            node.set('pruneOtherContigs', value)
            self.assertFalse(prune_other_contigs_enabled(root))
        node.set('pruneOtherContigs', 'true')
        self.assertTrue(prune_other_contigs_enabled(root))
        # it applies to every chromosome or none: a list of them is refused rather than read as on
        for value in ('chr4,chr21', ''):
            node.set('pruneOtherContigs', value)
            with self.assertRaisesRegex(RuntimeError, 'must be 0 or 1'):
                prune_other_contigs_enabled(root)

    def test_memory(self):
        # 6x the longest reference contig, with a floor: CHM13 (chr1, 248 Mbp) is under the floor, a
        # genome with a 2 Gbp chromosome is not
        self.assertEqual(prune_other_contigs_memory(None), PRUNE_MIN_MEMORY)
        self.assertEqual(prune_other_contigs_memory(248387328), PRUNE_MIN_MEMORY)
        self.assertEqual(prune_other_contigs_memory(2 * 10**9), 12 * 10**9)


class TestMinigraphMapBatch(unittest.TestCase):

    def lengths(self, batches):
        return [len(batch) for batch in batches]

    def check_batches(self, sizes, batch_bytes, max_genomes=MINIGRAPH_MAP_BATCH_MAX_GENOMES):
        """ the properties every cut must have: each genome once and in order, no empty batch, both caps held
        (a genome over the byte cap alone), and the same batches for the same sizes whatever the names """
        batches = minigraph_map_batches(sizes, batch_bytes, max_genomes)
        self.assertEqual([event for batch in batches for event in batch], [event for event, _ in sizes])
        size_of = dict(sizes)
        for batch in batches:
            self.assertTrue(batch)
            self.assertLessEqual(len(batch), max_genomes)
            if len(batch) > 1:
                self.assertLessEqual(sum(size_of[event] for event in batch), batch_bytes)
        renamed = minigraph_map_batches([('x{}'.format(i), size) for i, (_, size) in enumerate(sizes)], batch_bytes, max_genomes)
        self.assertEqual(self.lengths(renamed), self.lengths(batches))
        return batches

    def test_batches(self):
        self.assertEqual(minigraph_map_batches([], 100), [])
        self.assertEqual(self.check_batches([('a', 10), ('b', 20)], 100), [['a', 'b']])
        # even shares of what is left: no small extra batch at the end, whether the byte cap or the genome cap binds
        self.assertEqual(self.lengths(self.check_batches([(i, 10**8) for i in range(31)], int(1.4e9))), [10, 11, 10])
        self.assertEqual(self.lengths(self.check_batches([(i, 16569) for i in range(1201)], int(4e9))), [400, 401, 400])
        self.assertEqual(self.lengths(self.check_batches([(i, 16569) for i in range(500)], int(4e9))), [500])
        self.assertEqual(self.lengths(self.check_batches([(i, 16569) for i in range(501)], int(4e9))), [251, 250])
        # a genome over the byte cap is a batch of its own, and does not break up the genomes after it
        self.assertEqual(self.check_batches([('a', 10), ('b', 500), ('c', 10), ('d', 10)], 100), [['a'], ['b'], ['c', 'd']])
        # genomes of no bytes are shared out by count
        self.assertEqual(self.lengths(self.check_batches([(i, 0) for i in range(1001)], 100)), [334, 334, 333])
        self.assertEqual(self.lengths(self.check_batches([('a', 0), ('b', 50), ('c', 0), ('d', 60)], 100)), [3, 1])
        rng = random.Random(1)
        for _ in range(200):
            sizes = [(i, rng.choice([0, rng.randint(1, 300)])) for i in range(rng.randint(1, 60))]
            self.check_batches(sizes, rng.randint(1, 1000), rng.randint(1, 20))

    def config(self, **attribs):
        return ET.fromstring('<cactus><graphmap {}/></cactus>'.format(
            ' '.join('{}="{}"'.format(name, value) for name, value in attribs.items())))

    def test_config(self):
        # without the attributes: off, on default_cores, at least 1 (a cpu="0" config must not raise in the mapping)
        self.assertEqual(minigraph_map_batch_config(self.config()), (0, 1))
        self.assertEqual(minigraph_map_batch_config(self.config(), 6), (0, 6))
        self.assertEqual(minigraph_map_batch_config(self.config(), 0), (0, 1))
        self.assertEqual(minigraph_map_batch_config(self.config(minigraphMapBatchBytes='4e9', minigraphMapBatchCores='32'), 6),
                         (4000000000, 32))
        self.assertEqual(minigraph_map_batch_config(self.config(minigraphMapBatchBytes='1500000000.5', minigraphMapBatchCores='3.2e1')),
                         (1500000000, 32))
        for name, value in (('minigraphMapBatchBytes', '4GB'), ('minigraphMapBatchBytes', '-1'), ('minigraphMapBatchBytes', '0.5'),
                            ('minigraphMapBatchBytes', 'inf'), ('minigraphMapBatchCores', '0'), ('minigraphMapBatchCores', '1.5'),
                            ('minigraphMapBatchCores', '')):
            with self.assertRaisesRegex(RuntimeError, '<graphmap {}> must be'.format(name)):
                minigraph_map_batch_config(self.config(**{name: value}), 6)
        # the stock config: on, 4e9 bytes on 32 cores
        config_path = os.path.join(cactusRootPath(), 'cactus_progressive_config.xml')
        self.assertEqual(minigraph_map_batch_config(ET.parse(config_path).getroot()), (4000000000, 32))

    def test_memory_and_cores(self):
        gfa = 3 * 10**9
        sizes = [250 * 10**6] * 16 + [10**6]
        memory = [minigraph_map_batch_memory(gfa, sizes, cores) for cores in range(1, 40)]
        self.assertEqual(memory, sorted(memory))
        # the graph and its index, then the genomes mapped at once: the biggest, one per core, and 1.25 GB a core
        self.assertEqual(memory[0], 10 * gfa + 42 * 250 * 10**6 + 125 * 10**7)
        self.assertEqual(memory[15], 10 * gfa + 42 * 16 * 250 * 10**6 + 16 * 125 * 10**7)
        # past the batch's genomes, only the cores add
        self.assertEqual(memory[38] - memory[16], (39 - 17) * 125 * 10**7)
        # a batch on a 32-core node: 40 GB more than 10x + 42x
        self.assertEqual(minigraph_map_batch_memory(gfa, sizes[:15], 32), 10 * gfa + 42 * 15 * 250 * 10**6 + 400 * 10**8)
        # the most cores that fit, 0 for none
        self.assertEqual(minigraph_map_batch_fit_cores(gfa, sizes, 32, 10**15), 32)
        self.assertEqual(minigraph_map_batch_fit_cores(gfa, sizes, 32, memory[5]), 6)
        self.assertEqual(minigraph_map_batch_fit_cores(gfa, sizes, 32, memory[5] - 1), 5)
        self.assertEqual(minigraph_map_batch_fit_cores(gfa, sizes, 32, memory[0]), 1)
        self.assertEqual(minigraph_map_batch_fit_cores(gfa, sizes, 32, memory[0] - 1), 0)

    def test_limits(self):
        G = 10**9
        big = 2 * 10**12
        # (batch system, slurm nodes known, max cores, max memory) -> (cores, memory) for a batch of 32 cores whose
        # genomes would each ask 4 cores and at most 30 GB on their own
        def limits(system, known=False, max_cores=sys.maxsize, max_memory=sys.maxsize, batch_cores=32):
            return minigraph_map_batch_limits(system, batch_cores, 4, 30 * G, max_cores, max_memory, known)
        # the nodes are known: fitted to them, and to --maxCores and --maxMemory, which are in max_cores and max_memory
        self.assertEqual(limits('slurm', True, 256, big), (32, big))
        self.assertEqual(limits('slurm', True, 16, big), (16, big))
        self.assertEqual(limits('single_machine', False, 8, 64 * G), (8, 64 * G))
        self.assertEqual(limits('singleMachine', False, 64, 512 * G, batch_cores=48), (48, 512 * G))
        # anywhere else, what the one-genome jobs would ask, whether or not --maxCores and --maxMemory are given
        for system in ('lsf', 'gridengine', 'kubernetes', 'torque', 'htcondor'):
            self.assertEqual(limits(system), (4, 30 * G))
            self.assertEqual(limits(system, max_cores=512, max_memory=4 * big), (4, 30 * G))
            # and no more than they allow
            self.assertEqual(limits(system, max_cores=2, max_memory=20 * G), (2, 20 * G))
            self.assertEqual(limits(system, batch_cores=3), (3, 30 * G))
        # Slurm without sinfo: as anywhere else, even with --maxCores and --maxMemory
        self.assertEqual(limits('slurm', False), (4, 30 * G))
        self.assertEqual(limits('Slurm', False, 64, big), (4, 30 * G))
        # never below one core
        self.assertEqual(minigraph_map_batch_limits('lsf', 32, 0, 30 * G), (1, 30 * G))

    def test_split_lines_by_event(self):
        temp_dir = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, temp_dir)
        # more genomes than files a job may have open: only one is open at a time
        events = ['G{}#1'.format(i) for i in range(1000)]
        in_path = os.path.join(temp_dir, 'batch.gaf')
        with open(in_path, 'w') as in_file:
            for i, event in enumerate(events):
                # genome 7 has no records
                for j in range(0 if i == 7 else 1 + i % 3):
                    in_file.write(gaf_line('id={}|ctg{}'.format(event, j), '>s1'))
        prefixes = {'id={}|'.format(event): event for event in events}
        out_paths = {event: os.path.join(temp_dir, 'g{}.gaf'.format(i)) for i, event in enumerate(events)}
        soft, hard = resource.getrlimit(resource.RLIMIT_NOFILE)
        resource.setrlimit(resource.RLIMIT_NOFILE, (min(256, soft), hard))
        try:
            counts = {}
            split_lines_by_event(in_path, prefixes, out_paths, counts=counts)
        finally:
            resource.setrlimit(resource.RLIMIT_NOFILE, (soft, hard))
        self.assertEqual(resource.getrlimit(resource.RLIMIT_NOFILE), (soft, hard))
        for i, event in enumerate(events):
            with open(out_paths[event]) as out_file:
                lines = out_file.readlines()
            self.assertEqual(len(lines), 0 if i == 7 else 1 + i % 3)
            self.assertTrue(all(line.startswith('id={}|'.format(event)) for line in lines))
        self.assertNotIn(events[7], counts)
        self.assertEqual(sum(counts.values()), sum(0 if i == 7 else 1 + i % 3 for i in range(1000)))
        # records that come back out of order raise when they have to be in order, and are gathered when not
        with open(in_path, 'w') as in_file:
            for event in (events[0], events[1], events[0]):
                in_file.write(gaf_line('id={}|ctg'.format(event), '>s1'))
        some = {event: out_paths[event] for event in events[:2]}
        with self.assertRaisesRegex(RuntimeError, 'comes back after the next genome started'):
            split_lines_by_event(in_path, prefixes, some)
        split_lines_by_event(in_path, prefixes, some, ordered=False)
        with open(some[events[0]]) as out_file:
            self.assertEqual(len(out_file.readlines()), 2)
        # and a record of no genome of the batch always raises
        with open(in_path, 'w') as in_file:
            in_file.write(gaf_line('id=other|ctg', '>s1'))
        with self.assertRaisesRegex(RuntimeError, 'names no genome of its batch'):
            split_lines_by_event(in_path, prefixes, some)

    def test_rebase_junction_rows(self):
        temp_dir = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, temp_dir)
        def row(query, p_idx, q_idx, act):
            values = {name: str(i) for i, name in enumerate(JUNCTION_COLUMNS)}
            values.update(query=query, p_idx=str(p_idx), q_idx=str(q_idx), act=act)
            return '\t'.join(values[name] for name in JUNCTION_COLUMNS) + '\n'
        in_path = os.path.join(temp_dir, 'batch.junctions.tsv')
        with open(in_path, 'w') as in_file:
            in_file.write(row('id=a#1|c1', 0, 1, 'keep'))
            in_file.write(row('id=b#1|c1', 5, 7, 'trim:6:100'))
            in_file.write(row('id=b#1|c2', 8, 9, 'drop'))
        prefixes = {'id=a#1|': 'a#1', 'id=b#1|': 'b#1', 'id=c#1|': 'c#1'}
        out_paths = {event: os.path.join(temp_dir, event) for event in ('a#1', 'b#1', 'c#1')}
        # each index counts the batch's GAF: less the genome's first record's, it counts the genome's own
        rebase_junction_rows(in_path, prefixes, out_paths, {'a#1': 0, 'b#1': 5, 'c#1': 10})
        with open(out_paths['a#1']) as out_file:
            self.assertEqual(out_file.read(), row('id=a#1|c1', 0, 1, 'keep'))
        with open(out_paths['b#1']) as out_file:
            self.assertEqual(out_file.read(), row('id=b#1|c1', 0, 2, 'trim:1:100') + row('id=b#1|c2', 3, 4, 'drop'))
        with open(out_paths['c#1']) as out_file:
            self.assertEqual(out_file.read(), '')
        with open(in_path, 'w') as in_file:
            in_file.write('id=a#1|c1\t1\t2\n')
        with self.assertRaisesRegex(RuntimeError, 'unexpected junction row'):
            rebase_junction_rows(in_path, prefixes, out_paths, {'a#1': 0, 'b#1': 5, 'c#1': 10})


class TestSlurmMaxCores(unittest.TestCase):
    """ cactus_slurm_max_cores() on partitions as Toil's PartitionSet parses sinfo, without running it """

    def partition_set(self, *partitions):
        try:
            from toil.batchSystems.slurm import SlurmBatchSystem
        except ImportError:
            self.skipTest('no Toil Slurm batch system')
        class Partitions(SlurmBatchSystem.PartitionSet):
            def __init__(self):
                # Toil's own get_partition(), on these partitions: (name, gres, time limit, priority, cpus)
                self.all_partitions = [SlurmBatchSystem.PartitionInfo(name, gres, time, priority, cpus, '1000000')
                                       for name, gres, time, priority, cpus in partitions]
                self._get_gpu_partitions()
        return Partitions()

    def max_cores(self, partition_set, slurm_partition=None, slurm_pe=None, slurm_time=None):
        options = types.SimpleNamespace(slurm_partition=slurm_partition, slurm_pe=slurm_pe, slurm_time=slurm_time)
        return cactus_slurm_max_cores(options, partition_set)

    def test_partitions_a_job_can_land_on(self):
        hour, day = 3600, 86400
        # short jobs go to the 16-core partition, long ones to the 64-core one: a job may land on either.  The GPU
        # partition is never picked while one without GPUs has the time, and "big" never, as "long" has the same time
        # at a lower priority
        cluster = self.partition_set(('short', False, hour, 500, '16'), ('long', False, 14 * day, 500, '64'),
                                     ('gpu', True, 7 * day, 500, '128'), ('big', False, 14 * day, 600, '256'))
        self.assertEqual(self.max_cores(cluster), 16)
        self.assertEqual(self.max_cores(cluster, slurm_partition='long'), 64)
        self.assertEqual(self.max_cores(cluster, slurm_partition='gpu'), 128)
        # a job of more than one core goes to --slurmPE before --slurmPartition
        self.assertEqual(self.max_cores(cluster, slurm_partition='short', slurm_pe='big'), 256)
        # --slurmTime gives every job that time limit, so one partition
        self.assertEqual(self.max_cores(cluster, slurm_time=2 * day), 64)
        # a partition that is not there does not narrow it
        self.assertEqual(self.max_cores(cluster, slurm_partition='nope'), 16)
        # a GPU partition is picked when it alone has the time
        self.assertEqual(self.max_cores(self.partition_set(('short', False, hour, 500, '16'),
                                                           ('gpu', True, 7 * day, 500, '8'))), 8)
        # emerald: nodes that differ are written 256+, the fewest; a partition of nodes with and without GPUs is two
        # lines; partitions whose time is unlimited parse to inf
        emerald = self.partition_set(('short', False, hour, 500, '256+'), ('medium', False, 12 * hour, 500, '256+'),
                                     ('long', False, 14 * day, 500, '256+'), ('gpu', True, 7 * day, 5000, '256'),
                                     ('high_priority', True, 7 * day, 65000, '256'),
                                     ('high_priority', False, 7 * day, 65000, '256+'),
                                     ('forever', False, float('inf'), 500, '512'))
        self.assertEqual(self.max_cores(emerald), 256)
        self.assertEqual(self.max_cores(emerald, slurm_partition='high_priority'), 256)
        self.assertEqual(self.max_cores(emerald, slurm_partition='forever'), 512)
        # nothing known
        self.assertIsNone(self.max_cores(self.partition_set()))
        self.assertIsNone(self.max_cores(self.partition_set(('short', False, hour, 500, 'n/a'))))


if __name__ == '__main__':
    unittest.main()
