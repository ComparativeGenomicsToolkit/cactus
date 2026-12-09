#!/usr/bin/env python3
"""Uses RED to mask repeats
"""

import math
import os
import re
import sys
import shutil

from cactus.shared.common import cactus_cpu_count

from sonLib.bioio import catFiles

from cactus.shared.common import cactus_call
from cactus.shared.common import RoundedJob
from cactus.shared.common import cactusRootPath
from cactus.shared.common import getOptionalAttrib
from cactus.shared.common import makeURL
from cactus.shared.common import get_faidx_subpath_rename_cmd
from cactus.shared.common import cactus_clamp_memory
from cactus.shared.common import cactus_walltime
from cactus.shared.common import fasta_raw_size, read_fasta_plain, write_fasta_like, fasta_gzip_secs
from cactus.preprocessor.checkPreprocessedSequence import check_sequence_preserved
from cactus.preprocessor.maskingCommon import masked_base_count
from cactus.preprocessor.maskingCommon import extract_masking_bed, soft_mask_intervals
from cactus.preprocessor.maskingCommon import log_masking_delta

from toil.realtimeLogger import RealtimeLogger


def red_memory_estimate(fasta_size, longest_record_bytes, count_cap=False, sketch=False):
    """Peak memory Red needs for a fasta of this shape, in bytes.

    Red's footprint is the k-mer table plus a fixed cost per base of the *longest
    single sequence*, not of the genome.  It reads one sequence at a time and,
    while scanning one, holds it three times over -- the raw record, the encoded
    copy it scans, and the original bases it writes back out -- plus a four-byte
    score per base, so about seven bytes per base of that one sequence.  The table
    is four bytes per k-mer with k = floor(log4(genome size)) clamped to [12, 15],
    so it tops out at 4 GiB however large the genome gets.

    longest_record_bytes is a record of the fasta including its header and
    newlines, so it already runs a little above the base count; the multiplier
    below adds the rest of the margin.  Checked against Red at 27e4480, where
    table + 7 * longest lands within 4% of the real peak at every scale and the
    multiplier leaves about 30% on top of that:

        genome                    k   longest   table+7L    estimate   measured
        chr14, 101 Mbp, 1 seq    13    101 Mb     0.99 GB     1.37 GB    1.03 GB
        chr15-19, 422 Mbp, 5     14    100 Mb     1.78 GB     2.35 GB    1.82 GB
        chr1-6, 1.24 Gbp, 6      15    248 Mb     6.06 GB     7.88 GB    6.10 GB

    The estimate used to be 12 * the fasta size, from before Red was rewritten to
    stream sequences and to stop building a Viterbi matrix it never read.  On a
    chromosome-scale assembly that overshoots badly, because the whole genome
    stands in for what is really the longest chromosome: the salamander fastas in
    the VGP runs asked for 231-331 GiB, used 57-73 GiB, and should now want tens of
    GB.  Over about 2.5 GB of input this estimate is below the old one even in the
    worst case, a genome delivered as a single sequence, where the two agree that
    the longest sequence is the whole thing.

    With -cap (count_cap), Red also keeps one bit per table entry flagging the
    k-mers counted above the cap, 1/32 of the table: 128 MiB at k=15.  Measured on
    CHM13 chr15-19 at k=14, the peak went from 1.78 GB to 1.81 GB.

    With -sketch 1, Red first counts the genome into two count-min sketches, one
    after the other, each 2 x 2^bits cells with bits = ceil(log2(size)) + 1 clamped
    to [20, 30], one byte a cell (two above about 12 Gbp), while it holds one record.
    Each is freed before Red builds its own table, so it only matters for small
    genomes, where it can exceed Red's table.  What it keeps through Red's run is
    its masked intervals, 8 bytes each, budgeted here at one per 250 bp of genome:
    1.3 GB on a 40 Gbp lungfish.
    """
    # Red picks k from the non-N genome size; using the file size can only round it
    # up, which errs towards a bigger table than Red will really allocate.
    k = min(15, max(12, int(math.log(max(fasta_size, 4), 4))))
    table_bytes = 4 * (4 ** k)
    if count_cap:
        table_bytes += (4 ** k) // 8
    peak = table_bytes + 8 * longest_record_bytes
    if sketch:
        bits = max(20, min(30, math.ceil(math.log2(max(fasta_size, 2))) + 1))
        cell_bytes = 2 if 128 * fasta_size / 5.923e9 > 255 else 1
        peak = max(peak, 2 * (2 ** bits) * cell_bytes + longest_record_bytes)
        peak += 8 * (fasta_size // 250)
    return int(1.25 * peak)


# How much faster Red is than it was when the VGP 577-way logs were made.  Named because
# FasTAN borrows Red's rate and has to multiply this back out -- it got no such speedup.
RED_SPEEDUP = 3.0

# Seconds of Red per GB of input fasta.  Across the 625 Red runs of the VGP 577-way (0.13 to
# 10 Gb of genome) the p99 was 2799 s/Gb and the worst 5147 s/Gb.  Everything else this job
# runs -- the prefilter, the softmask/hardmask conversions, extracting and applying the
# intervals -- came to well under 100 s each even on the largest genome, and is covered by
# cactus_walltime()'s safety factor.
RED_SECS_PER_GB = 2799 / RED_SPEEDUP

# Red -cap took 21% longer than Red without it on CHM13 chr15-19 (90 s -> 108 s, k=14).  The
# rate above predates -cap, so its p99 cannot be counted on to absorb a cost every run pays.
RED_CAP_SLOWDOWN = 1.25

# Red -sketch 1 reads the genome five more times (once to size it, then a count pass and a scoring
# pass per sketch).  On a 0.38 Gbp pufferfish genome it added 140 s to Red's 108 s, 365 s/Gb, linear in the genome; 600
# leaves room for slower nodes.  Added to Red's rate rather than multiplied, because it does not
# depend on how hard the genome is for Red.
RED_SKETCH_SECS_PER_GB = 600


class RedMaskJob(RoundedJob):
    def __init__(self, fastaID, redOpts, eventName=None, unmask=False, longestRecordSize=None):
        # uncompressed: the whole genomes are kept bgzipped
        fasta_size = fasta_raw_size(fastaID)
        # Without a measurement, fall back to assuming the whole input is one
        # sequence, which is the worst case for Red's memory.
        if longestRecordSize is None:
            longestRecordSize = fasta_size
        opts = redOpts.split() if redOpts else []
        count_cap = '-cap' in opts
        sketch = '-sketch' in opts and opts[opts.index('-sketch') + 1:][:1] == ['1']
        memory = cactus_clamp_memory(red_memory_estimate(fasta_size, longestRecordSize,
                                                         count_cap=count_cap, sketch=sketch))
        disk = 5*(fasta_size)
        secs_per_gb = RED_SECS_PER_GB * (RED_CAP_SLOWDOWN if count_cap else 1.0) + \
            (RED_SKETCH_SECS_PER_GB if sketch else 0.0)
        RoundedJob.__init__(self, memory=memory, disk=disk, preemptable=True,
                            walltime=cactus_walltime(secs_per_gb * fasta_size / 1e9 + fasta_gzip_secs(fastaID),
                                                     io_bytes=2 * fasta_size))
        self.fastaID = fastaID
        self.redOpts = redOpts
        self.eventName = eventName if eventName else 'seq'
        self.unmask = unmask

    def run(self, fileStore):
        """
        mask repeats with RED.  RED ignores existing masking, so the intervals it reports
        are merged with the ones the input already carried.

        Only the intervals are taken from RED's output; the sequence itself always comes
        from our own copy of the input.  RED writes its output with no error checking of
        any kind, so a full disk gives a silently truncated file and a zero exit status,
        and applying one file's coordinates to another file's sequence would then drop
        masking off the end without a word.  Working from the input instead means a bad
        RED can cost us masking but never sequence.  It is also checked for outright, so
        it should not get that far.
        """
        # download fasta.  Red is given every contig: it passes through the ones it cannot score
        # (empty, all N, no 20 bases without an N) rather than failing on them, so small contigs
        # get masked too
        work_dir = fileStore.getLocalTempDir()
        red_in_dir = os.path.join(work_dir, 'red-in-{}'.format(self.eventName))
        red_out_dir = os.path.join(work_dir, 'red-out-{}'.format(self.eventName))
        os.makedirs(red_in_dir)
        os.makedirs(red_out_dir)
        in_fa_path = os.path.join(red_in_dir, '{}.fa'.format(self.eventName))
        red_msk_path = os.path.join(red_out_dir, '{}.msk'.format(self.eventName))
        out_fa_path = os.path.join(work_dir, '{}.mask.fa'.format(self.eventName))
        gzipped = read_fasta_plain(fileStore, self.fastaID, in_fa_path)

        if os.path.getsize(in_fa_path) == 0:
            RealtimeLogger.info('Skipping Red for {} because there is no sequence to give it'.format(self.eventName))
            return write_fasta_like(fileStore, in_fa_path, gzipped)

        # measure the masking the input already carried, for the log line below
        pre_mask_size = masked_base_count(in_fa_path)

        # run red
        red_cmd = ['Red', '-gnm', red_in_dir, '-msk', red_out_dir]
        if self.redOpts:
            red_cmd += self.redOpts.split()
        cactus_call(parameters=red_cmd)

        # RED has been seen returning less sequence than it was given, so make sure
        # its output still describes the same bases before believing its intervals
        check_sequence_preserved(in_fa_path, red_msk_path, event_name=self.eventName,
                                 step_name='Red')

        # take the intervals RED masked.  this picks up the N runs as well, which is
        # harmless: they end up soft-masked rather than left as upper case Ns
        red_bed = os.path.join(work_dir, '{}.red.masking.bed'.format(self.eventName))
        extract_masking_bed(red_msk_path, red_bed)

        # and apply them to the input, not to RED's output.  see maskingCommon
        soft_mask_intervals(in_fa_path, red_bed, out_fa_path, unmask=self.unmask)

        log_masking_delta('Red', self.eventName, pre_mask_size,
                          masked_base_count(out_fa_path))

        return write_fasta_like(fileStore, out_fa_path, gzipped)
