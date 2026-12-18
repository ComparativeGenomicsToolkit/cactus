#!/usr/bin/env python3
"""Uses FasTAN to mask repeats
"""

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
from cactus.preprocessor.maskingCommon import prefilter_cmd, masked_base_count
from cactus.preprocessor.maskingCommon import soft_mask_intervals, log_masking_delta
from cactus.preprocessor.redMasking import RED_SECS_PER_GB, RED_SPEEDUP

from toil.realtimeLogger import RealtimeLogger


# FasTAN is active="0" by default and has never run in a logged workflow, so there is no rate
# for it.  This job is RedMaskJob's twin -- same bed extraction, same interval application, one
# different repeat masker in the middle, plus a prefilter Red no longer needs -- so Red's measured
# rate stands in.
# RED_SECS_PER_GB has Red's 3x speedup divided out of it, and FasTAN has no claim to that
# discount, so it is multiplied back: this is Red's rate as measured, before Red got faster.
# --doubleTime buys the retry if FasTAN turns out slower still.
FASTAN_SECS_PER_GB = RED_SECS_PER_GB * RED_SPEEDUP


class FasTANMaskJob(RoundedJob):
    def __init__(self, fastaID, fastanOpts, fastanPrefilterOpts, eventName=None, unmask=False):
        # uncompressed: the whole genomes are kept bgzipped
        fasta_size = fasta_raw_size(fastaID)
        memory = cactus_clamp_memory(12*fasta_size)
        disk = 5*(fasta_size)
        RoundedJob.__init__(self, memory=memory, disk=disk, preemptable=True,
                            walltime=cactus_walltime(FASTAN_SECS_PER_GB * fasta_size / 1e9 + fasta_gzip_secs(fastaID),
                                                     io_bytes=2 * fasta_size))
        self.fastaID = fastaID
        self.fastanOpts = fastanOpts
        self.fastanPrefilterOpts = fastanPrefilterOpts
        self.eventName = eventName if eventName else 'seq'
        self.unmask = unmask

    def run(self, fileStore):
        """
        mask repeats with FasTAN.  FasTAN ignores existing masking.  So if unmask is false, the old 
        masking will be explicitly merged back in. 
        """
        # download fasta
        work_dir = fileStore.getLocalTempDir()
        raw_fa_path = os.path.join(work_dir, '{}.fa'.format(self.eventName))
        in_fa_path = os.path.join(work_dir, '{}.filter.fa'.format(self.eventName))
        out_1aln_path = os.path.join(work_dir, '{}.mask.1aln'.format(self.eventName))
        gzipped = read_fasta_plain(fileStore, self.fastaID, raw_fa_path)

        # get rid of small or single-base contigs that might crash FasTAN
        filter_cmd = prefilter_cmd(raw_fa_path, self.fastanPrefilterOpts)
        cactus_call(parameters=filter_cmd, outfile=in_fa_path)

        if os.path.getsize(in_fa_path) > 0:
            # measure the masking the input already carried, for the log line below
            pre_mask_size = masked_base_count(raw_fa_path)

            # run FasTAN: -a writes the alignments of the repeats it finds to out_1aln_path (-o)
            fastan_cmd = ['FasTAN', '-a', '-o' + out_1aln_path, in_fa_path]
            if self.fastanOpts:
                fastan_cmd += self.fastanOpts.split()
            cactus_call(parameters=fastan_cmd)

            # extract the BED
            out_bed = out_1aln_path + '.bed'
            cactus_call(parameters=['tanbed', out_1aln_path], outfile=out_bed)

            # and apply it to the input, not to anything FasTAN wrote.  see maskingCommon
            mask_fa_path = os.path.join(work_dir, '{}.mask.fa'.format(self.eventName))
            soft_mask_intervals(raw_fa_path, out_bed, mask_fa_path, unmask=self.unmask)

            log_masking_delta('FasTAN', self.eventName, pre_mask_size,
                              masked_base_count(mask_fa_path))
        else:
            RealtimeLogger.info('Skipping FasTAN for {} because contigs are too small'.format(self.eventName))
            mask_fa_path = raw_fa_path

        return write_fasta_like(fileStore, mask_fa_path, gzipped)
