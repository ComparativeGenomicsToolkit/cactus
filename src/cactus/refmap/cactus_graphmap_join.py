#!/usr/bin/env python3

"""This script will take the output of cactus-align-batch (which was run on the output of cactus-graphmap-split).  This would be
a set of .vg files, one for each chromosome.  It will do the following in order to make a single output graph
- clip unmapped regions out of each graph
- join the ids of the clipped graph
- convert each clipped graph to gfa
- merge the gfas into a whole-genome graph
- convert the gfa into a gbwt/gbwt-graph pair
- export the gbwt to xg
- export the xg/gbwt to vcf

so the final output will be
- set of clipped vg graphs
- graph.gfa.gz
- graph.gbwt
- graph.gg
- graph.xg
- graph.snarls
- graph.vcf.gz
- graph.vcf.gz.tbi
"""
import os, sys
from argparse import ArgumentParser
import xml.etree.ElementTree as ET
import copy
import timeit
import re
import subprocess
import gzip
import shutil
import json
import tarfile

from operator import itemgetter
from collections import defaultdict, Counter

from cactus.progressive.seqFile import SeqFile
from cactus.progressive.multiCactusTree import MultiCactusTree
from cactus.shared.common import setupBinaries, importSingularityImage, cactus_walltime
from cactus.shared.common import cactusRootPath
from cactus.shared.configWrapper import ConfigWrapper
from cactus.shared.common import makeURL, catFiles
from cactus.shared.common import vg_chrom_name
from cactus.shared.common import normalize_pangenome_name, resolve_pangenome_name, pangenome_name_sample, split_pangenome_name
from cactus.shared.common import enableDumpStack
from cactus.shared.common import cactus_override_toil_options, add_cactus_toil_options
from cactus.shared.common import cactus_call
from cactus.shared.common import getOptionalAttrib, findRequiredNode
from cactus.shared.common import unzip_gz, write_s3
from cactus.shared.common import cactus_clamp_memory
from cactus.shared.common import clean_jobstore_files
from cactus.shared.common import read_global_file_mutable
from cactus.shared.version import cactus_commit
from cactus.preprocessor.fileMasking import get_mask_bed_from_fasta
from toil.job import Job
from toil.common import Toil
from toil.statsAndLogging import logger
from toil.statsAndLogging import set_logging_from_options
from toil.realtimeLogger import RealtimeLogger
from cactus.shared.common import cactus_cpu_count
from cactus.refmap.panacus import run_panacus
from cactus.refmap.pangenome_exclusions import path_coverage_job, ref_gaps_job, compute_exclusions_sizing_job
from cactus.refmap.pangenome_exclusions import check_baseline_header, GREF_SAMPLE_PREFIX
from cactus.progressive.cactus_prepare import human2bytesN

from sonLib.nxnewick import NXNewick
from sonLib.bioio import getTempDirectory, getTempFile, catFiles

import pysam

# --- per-job walltime estimates ---------------------------------------------------------------
#
# Nearly every job below scales with the size of the per-chromosome VG files that came in, so the
# estimates are expressed as seconds per GB of those files.  They were fit on three whole-genome
# HPRC runs -- hprc-v2.0-mc-chm13-join, hprc-v2.1-mc-chm13 and its eval variant -- each 25
# chromosomes of 0.005 to 33.4 GB summing to 408 GB, by grouping every logged command by the
# worker temp dir it ran in to recover per-job totals.  Each number sits at or just above the
# worst per-GB ratio the three produced; --walltimeFactor is the margin on top of that.  They are
# also all 64-core measurements, so a run with far fewer --indexCores is slower than this and
# gets there through --doubleTime.

def scaled_walltime(secs_per_gb, size_bytes, io_multiple=2):
    """ Walltime for a job whose cost tracks the size of what it reads: secs_per_gb of compute per
    GB of size_bytes -- one chromosome's graph, or the sum over all of them -- plus io_multiple
    times that many bytes staged through the jobstore.  size_bytes must be a real FileID size (a
    promise has none). """
    return cactus_walltime(secs_per_gb * size_bytes / 1e9, io_bytes=int(size_bytes * io_multiple))

# clip_vg, the whole load/GFAffix/clip/normalise/validate pipeline.  n=75: the 'full' phase (the
# only one that runs GFAffix) came to 597-630 s/GB at p50 and 729-951 s/GB at p99, the 'clip'
# phase to 336-443 and 454-590.  the largest chromosome, 33.4 GB, took 6.1 hours in 'full'.  three
# vg clip passes (-d 1 twice and -s, about 120 s/GB together) were added to 'clip' after this was
# measured, and one (-Sk, about 40 s/GB) to 'full'.  two of the three (-d 1 and -s after -D) went
# again when -D (--delEdgeFilter, off by default) moved to 'full', where its time is not counted
CLIP_VG_SECS_PER_GB = {'full' : 840, 'clip' : 720}

# vg_clip_vg: vg clip three times plus vg validate.  n=75, 292-349 s/GB at p50, 382-440 at the max.
# a fourth vg clip pass (-d 1, about 38 s/GB) was added after this was measured
VG_CLIP_VG_SECS_PER_GB = 500

# --pgrealign runs three jobs per chromosome.  measured on the 30-haplotype HPRC graph of the v4.0.0
# bigeval run, whose 24 chromosome vgs of 0.13-1.07 GB each ran everything in one job of 32 threads:
# - pgrealign_vg runs everything up to pgrealign extract, and plans the realignment.  its commands took
#   280-590 s/GB (p50 416) and peaked at 3.5-5.1x the vg's size, in vg snarls.  only vg convert, vg
#   snarls and pgrealign catalog use the threads, and the jobs kept under two cores busy, so it asks
#   for at most PGREALIGN_EXTRACT_MAX_CORES of --indexCores, and its rate allows for those three taking
#   longer with them.  on HPRC v2.1 (464 genomes, vgs to 31 GiB) the same commands peak at 1.2-2.2x
#   (chr1: 48 GiB, in vg snarls), so the peak is a fixed part plus a smaller multiple: see the
#   memory section below
PGREALIGN_EXTRACT_SECS_PER_GB = 1000
PGREALIGN_EXTRACT_MAX_CORES = 4
# - pgrealign_realign runs pgrealign realign, whose cost depends on the tandem repeats, not on bytes:
#   pgrealign's plan of it gives the memory its largest region needs and how long it would take with a
#   given number of workers and memory, and pgrealign_vg asks for the job's memory, cores and walltime
#   from those.  the regions' memory, not the cores, limits how many are aligned at once: with 32
#   workers and no more memory than the largest region's, the jobs kept 14 cores busy.  so the job
#   asks for twice the largest region's memory (as that run's single job did, which kept half of it
#   for the other stages), and for the most cores, of --indexCores halved any number of times, of
#   which the plan says the regions keep at least PGREALIGN_REALIGN_EFFICIENCY busy.  replayed on
#   that run's regions with the time each took, that keeps 87% of the cores asked for busy, for 45% as
#   it ran, in the same time.  since then pgrealign shares abPOA runs within a region and its plan
#   allows for it: chrY's realign job, 8 cores, kept 73% of them busy and ran in 83% of the plan's
#   seconds, of which cactus_walltime allows 2.5 times
PGREALIGN_REALIGN_EFFICIENCY = 0.7
# - pgrealign_replace runs vg convert -f (the vg_to_gfa rate, 250 s/GB) and pgrealign replace, one
#   thread of python that took 460-1740 s/GB (p50 870) and peaked at 5.3-13.3x the vg's size, then
#   reads both GFAs for their lengths.  only vg convert uses the threads.  on HPRC v2.1, replace
#   peaks at 1.1-1.8x the vg (chr1: 35 GiB), so its memory too is a fixed part and a multiple (below)
PGREALIGN_REPLACE_SECS_PER_GB = 2500
PGREALIGN_REPLACE_MAX_CORES = 2
# - pgrealign_verify, which runs by default, runs pgrealign verify: vg stats, vg paths -M and vg paths -F
#   on each of two vgs, hashing every base of every path in one thread.  192 s/GB on the 2,000-haplotype
#   chr20 (3.5 hours, of a 66 GB vg)
PGREALIGN_VERIFY_SECS_PER_GB = 300

# centrolign_vg runs what pgrealign_vg does up to extract, then centrolign_groups, but none of the
# alignment, which the centrolign_region jobs do, so it needs a fraction of pgrealign_vg's time and
# memory.  on oct9's 464-haplotype chr12 (a 17.1 GB vg, 32 threads) its commands took 1667 s, 97 s/GB,
# and peaked at 1.5x the vg's size, in vg snarls.  it reads the vg once and writes little else.  the
# threads only speed up vg convert, vg snarls and pgrealign, so it asks for at most
# CENTROLIGN_EXTRACT_MAX_CORES of --indexCores
CENTROLIGN_EXTRACT_SECS_PER_GB = 300
# centrolign_arrays loads the vg once, for vg paths -F, then runs pgrealign targets, which reads it once
# more through vg convert -f and scans its walks in one thread.  on oct9's graphs (463 haplotypes) pgrealign
# targets took 1.6 to 21 minutes a chromosome, 33 to 48 s per GB of vg (chrY 83), kept 1.1 of 4 cores
# busy, and peaked at vg convert's memory, about 1.15x the vg's size (38.6 GB for chr1)
CENTROLIGN_ARRAYS_SECS_PER_GB = 150
CENTROLIGN_ARRAYS_CORES = 2
CENTROLIGN_EXTRACT_MEMORY_PER_VG = 3
CENTROLIGN_EXTRACT_MAX_CORES = 16
# centrolign_replace runs vg convert -f and pgrealign replace, which streams the GFA but keeps a map of
# every node's id.  on run4's 4-haplotype graphs (0.1-0.4 GB) it took 113-152 s/GB and 2.9-4.4x the
# vg's size, mostly fixed costs at that size; vg convert -f alone took 20 s/GB and 1.2x the vg on oct9's
# chr12.  it writes the realigned GFA, several times the vg's size.  only vg convert and pgrealign
# replace use the threads, so it asks for at most CENTROLIGN_REPLACE_MAX_CORES of --indexCores
CENTROLIGN_REPLACE_SECS_PER_GB = 300
CENTROLIGN_REPLACE_MEMORY_PER_VG = 3
CENTROLIGN_REPLACE_MAX_CORES = 8
# centrolign_region: one centrolign run on a group of n alleles, B Mb in all, with upstream's main (in
# the submodule since dbe8dc2) at 16 threads.  its time follows the number of alleles more than their
# length: 146 groups of 2-64 alleles and 0.15-262 Mb, from oct9's chr3 and chr4 active arrays and
# chr21's alpha-satellite arrays (alleles of 50 kb to 6 Mb), took 22 s to 8.6 h.  59-64 alleles took
# 2.7-3 h whether they were 45 Mb or 158 in all, and 26-28 alleles of 2-2.5 Mb as long as 26-29 of
# 21-128; 8.4n + 2.2n^2 + 10.6B s fits 136 of the groups, all but the largest of chr21's monomeric
# arrays, to within 0.66-2.2 times.  those took longer for their size, 2.2-4.7 h for 36-64 alleles of
# about 100 kb each and 8.6 h for one group of 64, and the same group took up to 1.9 times as long in
# one join as in another (1.15 at the median).  the estimate was 20n + 6n^2 + 25B s, which was at least
# the time of all but two of the groups' 251 runs (0.78 and 0.84 of those).  an earlier estimate of
# 120 s + 25 s per Mb*sqrt(allele), fit to a fork's build on active arrays alone, gave those monomeric
# groups 30-75 minutes, and none of the eight finished in twice that.  the quadratic term was fit to
# groups of at most 64, and larger groups do not follow it: with 57d4e69, seven groups of 69-462 alleles
# took 35-126 s per allele at 16 threads, 12.9 h for 462 alleles of 94 Mb where it asked for 15 days.  so
# the estimate is now 400n + 25B s, which is at least the time of every one of that build's 95 timed
# groups (2-467 alleles) and of all but one of the 683 timed before it (the monomeric group of 64 above)
# memory: centrolign starts by aligning each allele to itself to calibrate its scoring, as many
# at once as it has threads.  before 57d4e69, groups of 8-14 alleles, all calibrating at once, ran out
# of memory there at 840-880 bytes per bp of the group, and peaked at up to 2060 (chr14).  with 57d4e69,
# the 226 groups of up to 16 alleles, each calibrating all of its alleles at once at 16 threads, peaked
# at no more than 16 GiB plus 230 bytes per bp of the group, and 790 bytes per bp all told (chr21, 9
# alleles of 22.5 Mb), so the job gets CENTROLIGN_CALIBRATE_BYTES_PER_BP for each bp of its longest
# alleles, one per thread.  past that, memory follows the number of alleles
# more than their bp.  with the input trimmed to the array (centrolignTrimMargin), chr12-21's groups of
# 20-62 peaked at 1.0-1.4 GiB per allele whatever their length, and one monomeric array's groups of 36-64
# at 1.3-1.8 (upstream's main, before 57d4e69).  with 57d4e69 the rate per allele belongs to the array
# whatever the size of the group (centrolignMaxGroup), and goes with the share of an allele's 31-mers
# that occur at most twice in it, as centrolign_groups counts them (r, distinct ones per bp, over the
# group): chr17's HSat3 array, r 0.13, peaked at 1.3-2.0 GiB per allele in groups of 54-60 and at 1.9
# in one group of 462 (872 GiB), where chr19's and chr21's arrays, r 0.01-0.03, took 0.1-0.5 in groups
# of 40-467 and up to 1.1 in smaller ones (bp per allele explains neither).  so a group gets 16 GiB, plus
# for each allele 0.25 GiB and 15 GiB times r, at most CENTROLIGN_MEMORY_PER_ALLELE (2.5): over all 248
# groups of that build (2-467 alleles) the peak was at most 0.92 of that and 0.22 at the median, and one
# group of a chr19 locus asks 216-323 GiB for peaks of 45-140, where 800 + 6n bytes per bp and 2.5 GiB
# per allele asked 1.15 TiB.  the slope rests on one array of high r, and the cap per allele keeps an
# array of r over 0.15 at the old rate: CHM13's copies of chr21's monomeric arrays have r 0.36-0.90.  a
# group asking for more than --maxMemory gets --maxMemory, with a warning, as it may run out of memory
# hours in, which is fatal; the warning names the --centrolignMaxGroup whose groups would fit.  cores: before 57d4e69, jobs of 32 threads kept 2-5 cores busy on average (4-8 at 48-64
# alleles).  with it, groups of 36 alleles and up kept 11-14 of 16 busy, and one group of 461-467 kept
# 26-28 of 32: chr19:38.82's took 22,516 s at 32 threads against 46,404 at 16, for about the same
# memory (47.0 and 46.6 GB).  so a group asks for --indexCores, but for no more cores than it has alleles
CENTROLIGN_CALIBRATE_BYTES_PER_BP = 1000
CENTROLIGN_MEMORY_PER_ALLELE = int(2.5 * 2**30)
CENTROLIGN_MEMORY_PER_ALLELE_BASE = 2**28
CENTROLIGN_MEMORY_PER_RARE_PER_BP = 15 * 2**30
CENTROLIGN_MIN_MEMORY = 16 * 2**30
CENTROLIGN_SECS_PER_ALLELE = 400
CENTROLIGN_SECS_PER_MB = 25

# vg_to_og: vg convert -f | grep, then odgi build.  n=75, 307-310 s/GB at p50, 357-370 at the max
VG_TO_OG_SECS_PER_GB = 400

# vg_to_gfa: vg convert -f.  n=225 (25 chromosomes x 3 phases), 161-196 s/GB at p99 and 212-228 at
# the max.  the unchopped variant streams through an extra vg mod -u, which no logged run
# exercised, so its +40% is a guess.  the GFA written back is several times the VG, hence the
# wider I/O multiple at those call sites
VG_TO_GFA_SECS_PER_GB = 250
VG_TO_GFA_UNCHOPPED_SECS_PER_GB = 350

# drop_graph_event: one vg paths -d over the full-phase graph, written back out.  it post-dates
# these logs, so it is taken from vg convert -f on the same graphs, which loads and re-serialises
# the same way at 36-230 s/GB, at the fast end of that since -d does much less in between
DROP_GRAPH_EVENT_SECS_PER_GB = 60

# snarl_stats: vg stats -R --snarl-sample.  n=75, 24-26 s/GB at p50 and 38-64 at p99 (the high
# ratios are the small chromosomes, where fixed overhead dominates); the max was 1119 s on 33.4 GB
SNARL_STATS_SECS_PER_GB = 60

# make_odgi_viz: odgi sort, odgi paths -L and odgi viz.  n=75, 76-83 s/GB at p50, 132-158 at p99.
# --draw instead runs odgi layout and odgi draw, which the option's own help calls very slow and
# which appear in no log at all, so 4x the viz number is a guess
ODGI_VIZ_SECS_PER_GB = 150
ODGI_DRAW_SECS_PER_GB = 600

# compute_gref_paths: vg paths -L, vg paths -u, which rewrites the graph, and vg paths -E for the
# lengths of what it added.  --gref was in no logged run; this is below the
# measured band for the per-chromosome jobs that load, modify and re-serialise a graph (292-590
# s/GB), because it gets --indexCores and can short-circuit
COMPUTE_GREF_PATHS_SECS_PER_GB = 200

# path_coverage_job: vg paths -E -v (n=75, ~20 s/GB at the top) followed by interval merging in
# python, which issues no command and so is invisible in the logs.  3x the measured half
PATH_COVERAGE_SECS_PER_GB = 60

# ref_gaps_job: vg depth -m0, in no logged run.  its real driver is the length of the reference
# contig -- it emits one line per reference base -- and that is not in scope at the call site, so
# this is per GB of VG instead, at ~5x the slowest per-chromosome vg command measured on this data
REF_GAPS_SECS_PER_GB = 150

# deconstruct, keyed on the phase graph (make_vcf is itself a job, so its ids are resolved).
# n=75, 59-80 s/GB at p50 but 127-256 at the max: the spread is wide because deconstruct tracks
# snarl and allele structure, not just bytes
DECONSTRUCT_SECS_PER_GB = 300

# vcfbub and chunked_vcfwave, per GB of the graph deconstruct ran on -- the VCFs they read are
# promises at the call site, but scale with the same panel.  n=75 each: vcfbub 7-10 s/GB at p50
# and 11-24 at the max; chunked_vcfwave (its own bcftools pipeline and chunk bgzips, not the
# vcfwave jobs it fans out to) 11-24 at p50 and 13-37 at p99
VCFBUB_SECS_PER_GB = 20
CHUNKED_VCFWAVE_SECS_PER_GB = 40

# join_vg: one vg ids -j over every chromosome, 3308-4909 s on 408 GB of graph (8-12 s/GB).  it
# reads all of them mutable and writes all of them back, so the staging term is the bigger half
JOIN_VG_SECS_PER_GB = 15

# make_vg_indexes: merge the per-chromosome GFAs, then vg gbwt --gbz-format, bgzip and vg snarls.
# n=9, 7.0-9.1 ks over 408 GB, i.e. ~22 s/GB, at 64 cores.  the unchopped call site asks for one
# core, and its bgzip of a whole-genome GFA is what does not survive that (371-553 s at 64
# threads), hence the separate single-core number
MAKE_VG_INDEXES_SECS_PER_GB = 25
MAKE_VG_INDEXES_1CORE_SECS_PER_GB = 60

# extract_gbz_fasta: vg paths -F over the whole-genome GBZ, once per --vcfReference.  508-522 s
# over 408 GB in all three runs (1.27 s/GB); 4x that covers staging the GBZ, which is a promise
# here and so cannot go in io_bytes
EXTRACT_GBZ_FASTA_SECS_PER_GB = 5

# extract_vg_fasta: the same extraction done as one vg paths -F per chromosome, staging every
# chromosome VG first.  neither call site was exercised, so the compute term is 25 graph loads
# benchmarked against vg paths -E -v on the same graphs (86-666 s each); the staging is the
# honest dominant term and is exactly known here
EXTRACT_VG_FASTA_SECS_PER_GB = 20

# make_xg: vg convert -x, in no logged run.  this is just above the top of the range of the
# whole-genome index builds measured on the identical GBZ (vg gbwt, vg index -j, vg snarls, vg
# haplotypes: 5-19 s/GB), XG being the largest of those formats
MAKE_XG_SECS_PER_GB = 30

# make_giraffe_indexes: vg index -j and vg minimizer.  n=3, 2604-3279 s over 408 GB (6.4-8.0
# s/GB) at 64 cores.  12 leaves room for the second, long-read minimizer pass --lrGiraffe adds,
# which none of the runs built
MAKE_GIRAFFE_INDEXES_SECS_PER_GB = 12

# make_haplo_index: vg index -j, vg gbwt -r and vg haplotypes -H, by the phase of the graph it
# indexes.  'clip': n=3, 8.5-12.1 ks over
# 408 GB (21-30 s/GB) at 64 cores, and in the v4.0.0 release run, hprc-nov9-mc-chm13, 12.8 ks on the
# clip graph and 10.2 ks on the gref graph made from it, over 406 GB.  'full': n=1, that run's full
# graph, 75.1 ks (185 s/GB), 67.9 ks of it in vg haplotypes.  vg haplotypes builds each chromosome on
# one thread, so the slowest one sets its time, and that follows no size in scope here: its snarls
# files were 266 MB (clip, 7.7 ks), 534 MB (an earlier --clip 10000000000 graph, 28.1 ks) and 603 MB
# (full, 67.9 ks).  at the 'clip' rate that job was given 15.2 h and killed.  90 is half the measured
# rate, not at or above it as the header has these, so with only the one run the factor is all the
# margin there is: it gives the job 30.7 h, 1.5x what it took
MAKE_HAPLO_INDEX_SECS_PER_GB = {'full' : 90, 'clip' : 35}

# make_giraffe_indexes starts with vg index -j, as does make_haplo_index unless it is handed the giraffe
# job's .dist, and it is what needs the most memory on a big graph.  it tracks the snarl decomposition,
# so the size of the snarls file make_vg_indexes writes predicts it, and vg haplotypes along with it.  on
# HPRC (64 cores) vg index -j --no-nested-distance used 307.5Gi on the full graph, whose snarls file is
# 614 MB (538 bytes per byte), after being killed at 128Gi and 256Gi; vg haplotypes then reached 259Gi
# (453 bytes per byte).  vg index -j was killed at 128Gi on a --clip 10000000000 graph (534 MB
# of snarls), and used all of a 128Gi limit without going over on three clip graphs (237-268 MB).  the
# GBZ is no guide: a filter graph's is twice the size of its clip graph's, from the haplotypes cut into
# fragments, while its nested vg index -j took 103.8Gi.  nor is index_mem, which comes from the input
# vgs, the same for every phase.  this is about 20% over the full graph
INDEX_MEMORY_PER_SNARLS_BYTE = 640

# make_haplo_index on the full graph needs more than that, for vg haplotypes: on two builds of HPRC v2.1
# with --mgSplit and --pgrealign (466 haplotypes, 64 cores, full snarls files of 602 and 601 MB) it was
# killed within minutes at the 358Gi that 640 gives, then ran in twice that, reaching 518.1Gi on the
# first (924 bytes per byte; vg index -j took 267-278Gi there).  on the clip graphs of both (267 MB of
# snarls) vg index -j was the larger, at 113-117Gi, with vg haplotypes at 63-65Gi, so those keep the
# rate above.  1100 is about 20% over the full graph
HAPLO_INDEX_MEMORY_PER_SNARLS_BYTE = {'full' : 1100, 'clip' : INDEX_MEMORY_PER_SNARLS_BYTE}

# odgi_squeeze: no logged run asked for a whole-genome --odgi.  squeeze concatenates graphs that
# are already built, so it belongs at the odgi sort end of the measured odgi work (286-707 s per
# chromosome) rather than the odgi build end (4.2-9.8 ks); staging every .og dominates either way
ODGI_SQUEEZE_SECS_PER_GB = 10

# merge_snarl_stats and merge_gref_segs: concatenate the per-chromosome TSVs, sort, compress.
# merge_snarl_stats was measured once at 177 s over 408 GB of graph (0.43 s/GB).  the real driver
# is the TSV bytes, which are promises here, so this is per GB of graph at ~5x that observation
MERGE_CHROM_TSV_SECS_PER_GB = 2

# run_panacus, per GB of graph and per phase: no logged run passed --panacus.  each phase is one
# bgzip -d of a merged GFA that make_vg_indexes' own bgzip and grep passes put at 400-550 GB,
# then one panacus histgrowth pass over it per countType (2 by default)
PANACUS_SECS_PER_GB = 20

# compute_exclusions_job: interval work in python over every chromosome's coverage table, whose
# only command is a tar.  it post-dates these logs, so this is reasoned from shape, not measured
COMPUTE_EXCLUSIONS_SECS_PER_GB = 15

# vcf_cat over a whole genome, per GB of graph -- the per-chromosome VCFs are promises, which is
# why the disk request is reckoned the same way.  measured: bcftools query/merge/concat came to
# 10-13 ks on the raw VCFs, 2.3-3.2 ks on the bub ones and ~0.8 ks on the wave ones, up to ~30
# s/GB.  the rest covers fix_vcf_ploidies, which is pure python and so absent from the logs
VCF_CAT_SECS_PER_GB = 45

# merge_hal runs halMergeChroms, whose time per GB of chromosome HAL falls with its threads until
# its one thread that reads and writes the file is the limit.  merging HPRC chr22 and chr15 (21.9 GB,
# 466 genomes) took 74.8, 19.6, 10.3, 5.9 and 4.1 s/GB with 1, 4, 8, 16 and 32 threads, and no less
# with 64: under MERGE_HAL_SECS_PER_GB + MERGE_HAL_THREAD_SECS_PER_GB / threads each time
MERGE_HAL_SECS_PER_GB = 2
MERGE_HAL_THREAD_SECS_PER_GB = 75
MERGE_HAL_MAX_CORES = 32

# merge_sv_gfa, per GB of gzipped minigraph GFA: pure python, so it issues no command and is
# invisible in the logs.  this was 500, reasoned from python gzip's speed, until the v4.0.0 release
# run, hprc-nov9-mc-chm13, where the job took 37 min on 0.89 GB from 25 chromosomes (2.4 ks/GB)
# after being killed at the 30 min --minWalltime.  n=1, and 1500 is below that rate: it leaves the
# request (59 min there) 1.6x over what it took and inside an hour-long short partition
MERGE_SV_GFA_SECS_PER_GB = 1500

# vcf_cat of the vcfwave chunks, per GB of the raw VCF they were cut from.  n=75, 205-272 s/GB at
# p50 and 289-341 at the max, single-core (that call site asks for no cores)
VCF_CAT_CHUNK_SECS_PER_GB = 400

# vcfnorm, per GB of the VCF that drives it.  the vcfwave site is measured n=75 at 4.9-6.7 ks per
# GB of raw VCF at p50 and 5.9-7.9 at p99, nearly all of it in the closing bcftools norm |
# vcffixup | bgzip.  the vcfbub site (bcftoolsNorm, off in every logged run) keys off the bub VCF
# instead, which is only ~0.6x the raw one at HPRC scale, so its number is scaled up to match
VCFNORM_WAVE_SECS_PER_GB = 7000
VCFNORM_BUB_SECS_PER_GB = 12000

# vcfwave, per MB of its bgzipped chunk and per core.  pooled over the 5577 chunks of three runs:
# 25998 MB in 1835 hours, i.e. 254 s/MB.  that is ~5x the median rate, because those runs used
# the vcflib build from before commit 8f76312f, whose pathological tail is baked into the
# aggregate; that build also ignored --vcfwaveCores, which is why this is a single-thread rate
VCFWAVE_SECS_PER_MB = 254
# and a floor under that, per chunk.  a chunk's time is set by the longest alleles in it, which its
# bytes do not predict: in the v4.0.0 release run, hprc-nov9-mc-chm13 (5282 chunks at 8 threads),
# the median chunk took 17 s and the p99 9 min, but 9 chunks of 3-12 MB took 33-100 min against the
# 30 min --minWalltime that every chunk under ~22 MB got, for 12 --doubleTime retries between them.
# 6 of the 9 took under an hour, and a seventh took 58 min once and was killed at an hour once.
# 1420 s, with the staging term, comes to 59-60 min at the default --walltimeFactor, which Slurm,
# counting in whole minutes, makes an hour: as long as a request can be and still land in an
# hour-long short partition
VCFWAVE_CHUNK_SECS = 1420

# cat_stats: concatenate the per-chromosome clip and path stats and gzip them.  those TSVs are
# promises at the call site and nothing in scope stands in for them, so this is a flat number.
# it is well above what the logs imply (the equivalent tar there ran in 1.4-2.1 s) because
# path-stats can reach millions of rows on a heavily fragmented panel
CAT_STATS_SECS = 600

# Memory of the per-chromosome jobs, as (fixed bytes, multiple of the chromosome's input vg): the
# graph cactus-align wrote, which sizes every phase's job (see vg_memory).  Measured from the peak
# each command reports (/usr/bin/time's largest process, times the summed-to-largest ratio of its
# pipe, the larger of what 30-genome chr1 and HPRC v2.1 chr21 measured: 1.24 for the clip phase's
# clip-vg pipe, 1.37 for the filter phase's vg clip pipe, 1.23 for the full phase's clip-vg pipe and
# 1.0 for its import) in the 18,000 per-chromosome jobs of 88 runs: 71 of the 30-genome HPRC graph
# (vgs of 0.1-1.1 GiB), the four HPRC v2.0 joins (v2.9.7, 458-464 genomes) and 13 HPRC v2.1 runs
# (v4.0.0 and the builds before it, 458-464 genomes, vgs to 31 GiB).  The peak is a smaller multiple
# of a bigger graph -- the full phase peaks in vg mod -u at 8-14x the vg on the 30-genome graph but
# 4.7x on v2.1's chr1 (146 GiB of 31 GiB) -- so a fixed part covers the small graphs and the
# multiple the big ones.  Each covers the worst job seen at any scale with at least 1.3x to spare,
# and the multiple alone covers the worst job on a vg over 15 GiB by 1.39x or more, so that holds as
# the fixed part fades.  The 20x and 22x these replace gave 3-6x on HPRC, and at 2,000 haplotypes
# would have asked for more than any node has for every large chromosome.  The worst jobs, and what
# is left:
# - clip_vg 'full': chrX of v2.1, 63.6 GiB from 10.3 GiB (6.2x; chr1 4.7x, the 30-genome chr2 10.6x
#   of 0.8 GiB).  1.30x at worst, 1.65x on v2.1's chr1
CLIP_VG_MEMORY = {'full' : (6 * 2**30, 7.5),
# - clip_vg 'clip': chr17 of v2.1, 3.9x with the pipe; 3.4x on the 30-genome graph.  1.54x
                  'clip' : (0, 6)}
# - vg_clip_vg: chrX of v2.0, 5.7x with the pipe (no v2.1 run filtered at that scale).  1.41x
VG_CLIP_VG_MEMORY = (0, 8)
# - vg_to_gfa: vg convert -f, 1.3x typically, 1.95x at most (chrY of v2.0, 1.4 GiB).  1.54x.  the
#   unchopped variant streams the graph through vg mod -u first, which no run measured, so it keeps 16x
VG_TO_GFA_MEMORY = (0, 3)
VG_TO_GFA_UNCHOPPED_MEMORY = (0, 16)
# - snarl_stats: vg stats -R, 4.2x of the 30-genome chr1, 2.5x of v2.0's chr2 (75 GiB).  1.68x
SNARL_STATS_MEMORY = (4 * 2**30, 4)
# - compute_gref_paths: vg paths -u, 2.96x at most (chr6 of v2.1).  1.69x
COMPUTE_GREF_PATHS_MEMORY = (0, 5)
# - path_coverage_job: vg paths -E, 1.3x typically, 1.94x at most (chrX of v2.1).  1.55x
PATH_COVERAGE_MEMORY = (0, 3)
# - ref_gaps_job: see its call site.  raised from 1.75x: the GRCh38 eval's chr2 peaked at 61.6 GiB
#   of 29.6 GiB, which that left 1.10x, and its chrX at 2.7x of 10.3 GiB.  1.67x
REF_GAPS_MEMORY = (16 * 2**30, 3)
# - pgrealign_vg: 5.1x of the 30-genome chr7, but 1.5x of v2.1's chr1 (vg snarls).  1.58x
PGREALIGN_EXTRACT_MEMORY = (4 * 2**30, 2.5)
# - pgrealign_replace: 8.3x of the 30-genome chr2 (6.6 GiB), but 1.1x of v2.1's chr1.  1.51x
PGREALIGN_REPLACE_MEMORY = (8 * 2**30, 2.5)
# - pgrealign_verify: pgrealign verify, which loads one vg at a time.  1.26x of the 2,000-haplotype chr20
#   (77.5 GiB of 61.7 GiB); the fixed part is for small graphs, which no run measured on its own.  2.4x
PGREALIGN_VERIFY_MEMORY = (4 * 2**30, 3)
# - join_vg, of the largest vg: vg ids -j peaks at 1.2x of it on the 30-genome graph and 1.46x on
#   HPRC (45 GiB of 31 GiB).  1.71x
JOIN_VG_MEMORY = (0, 2.5)
# - deconstruct: vg deconstruct -a, at 64 threads, from the commands' own peaks.  it used to get
#   index_mem, which comes from every chromosome's vg together: 760 GiB for each chromosome of HPRC
#   v2.1, but only 407 GiB for a lone 2,000-haplotype chr20, which one of its deconstructs ran out of
#   (its retry, with twice that, reached 415 GiB).  the peak tracks the chromosome, at 3.8-3.9x the
#   graph as loaded at p50 at both scales: 5.0-5.2x the input vg at p50 over the 200 of HPRC v2.1
#   (oct9 and dec7, where the input vgs are still on disk), 5.43x at most on one over 15 GiB (chr4
#   of dec7, 129 GiB of 23.8 GiB), and 5.1x on the 2,000-haplotype chr20.  chrM's 2.1 GiB of a 5 MB
#   vg is the fixed part.  1.46x at worst, and 1.58x on the 2,000-haplotype chr20
DECONSTRUCT_MEMORY = (4 * 2**30, 8)

# Memory of the jobs that stream VCFs, which grows with neither the graph nor the panel.  the most
# slurm recorded for each, over the 4,885 of them run on our cluster since 2026-11-01 (HPRC v2.1
# whole-genome joins through the 2,000-haplotype chr20), and the per-command peaks in the v2.1 logs
# agree.  they used to be sized from the graph or the VCF, and so asked for up to 426 GiB
# (vcf_cat), 176 GiB (vcfbub) and 61 GiB (vcfnorm)
# - vcfbub: 6.2 GiB at most (2,000-haplotype chr20), 4.7 GiB on v2.1.  2.6x
VCFBUB_MEMORY = 16 * 2**30
# - vcf_cat, of the chromosomes' VCFs or of vcfwave's chunks: 3.2 GiB at most over 1,783.  2.5x
VCF_CAT_MEMORY = 8 * 2**30
# - vcfnorm: 0.5 GiB at most over 1,443, though it is the longest of them (11.9 h on the
#   2,000-haplotype chr20, mostly in merge_duplicates.py).  8x
VCFNORM_MEMORY = 4 * 2**30

def vg_memory(size_bytes, memory):
    """ the fixed part of memory, a (fixed bytes, multiple) pair of the constants above, plus its
    multiple of size_bytes, the input vg's size """
    return int(memory[0] + memory[1] * size_bytes)

def affix_tool(config):
    """ what collapses the affixes that sibling nodes share in the full phase: "vg" (vg mod
    --collapse-affixes) or "gfaffix", as <graphmap_join affixTool> says, or None when
    <graphmap_join gfaffix="0"> turns affix collapse off """
    join_xml_node = findRequiredNode(config.xmlRoot, "graphmap_join")
    if not getOptionalAttrib(join_xml_node, "gfaffix", typeFn=bool, default=True):
        return None
    tool = getOptionalAttrib(join_xml_node, "affixTool", typeFn=str, default="vg")
    if tool not in ['vg', 'gfaffix']:
        raise RuntimeError('affixTool must be vg or gfaffix, not "{}"'.format(tool))
    return tool


def main():
    parser = Job.Runner.getDefaultArgumentParser()
    add_cactus_toil_options(parser)

    parser.add_argument("--vg", required=False, nargs='+', default=None, help = "Input vg files (PackedGraph or HashGraph format)")
    parser.add_argument("--vgFull", nargs='+', default=None,
                        help="Pre-processed 'full' phase VG files (from --chrom-vg full). Bypasses all processing. Incompatible with --vg")
    parser.add_argument("--vgClip", nargs='+', default=None,
                        help="Pre-processed 'clip' phase VG files (from --chrom-vg clip). Bypasses all processing. Incompatible with --vg")
    parser.add_argument("--vgFilter", nargs='+', default=None,
                        help="Pre-processed 'filter' phase VG files (from --chrom-vg filter). Bypasses all processing. "
                        "Filter threshold inferred from .dX.vg filename pattern. Incompatible with --vg")
    parser.add_argument("--hal", nargs='+', default = [], help = "Input hal files (for merging)")
    parser.add_argument("--sv-gfa", nargs='+', default= [], help = "Input minigraph gfa files to merge (from cactus-minigraph --batch)")
    parser.add_argument("--outDir", required=True, type=str, help = "Output directory")
    parser.add_argument("--outName", required=True, type=str, help = "Basename of all output files")
    parser.add_argument("--reference", required=True, nargs='+', type=str, help = "Reference event name(s). The first will be the \"true\" reference and will be left unclipped and uncollapsed. It also should have been used with --reference in all upstream commands. Other names will be promoted to reference paths in vg")

    graphmap_join_options(parser)
        
    #Progressive Cactus Options
    parser.add_argument("--configFile", dest="configFile",
                        help="Specify cactus configuration file",
                        default=os.path.join(cactusRootPath(), "cactus_progressive_config.xml"))
    parser.add_argument("--latest", dest="latest", action="store_true",
                        help="Use the latest version of the docker container "
                        "rather than pulling one matching this version of cactus")
    parser.add_argument("--containerImage", dest="containerImage", default=None,
                        help="Use the the specified pre-built containter image "
                        "rather than pulling one from quay.io")
    parser.add_argument("--binariesMode", choices=["docker", "local", "singularity"],
                        help="The way to run the Cactus binaries", default=None)

    options = parser.parse_args()

    setupBinaries(options)
    set_logging_from_options(options)
    enableDumpStack()

    if options.outDir and not options.outDir.startswith('s3://'):
        if not os.path.isdir(options.outDir):
            os.makedirs(options.outDir)

    #make sure our options make sense and fill in sensible defaults
    options = graphmap_join_validate_options(options)

    # Sort input files by normalized chromosome name for consistent ordering
    # regardless of the order they were passed on the command line.
    # The sort key strips the .vg extension, the .raw tag and any .full or .dN suffix.
    def join_sort_key(path):
        return re.sub(r'\.(full|d\d+)$', '', vg_chrom_name(path))
    sort_order = sorted(range(len(options.vg)), key=lambda i: join_sort_key(options.vg[i]))
    options.vg = [options.vg[i] for i in sort_order]
    if options.hal:
        options.hal = [options.hal[i] for i in sort_order]
    if options.sv_gfa:
        options.sv_gfa = [options.sv_gfa[i] for i in sort_order]
    if options.bypass:
        if options._vgFull_paths:
            options._vgFull_paths = [options._vgFull_paths[i] for i in sort_order]
        if options._vgClip_paths:
            options._vgClip_paths = [options._vgClip_paths[i] for i in sort_order]
        if options._vgFilter_paths:
            options._vgFilter_paths = [options._vgFilter_paths[i] for i in sort_order]

    # cactus-align writes its per-chromosome graphs as <chrom>.raw.vg.  importing them is the only
    # thing that needs the name they have on disk -- everything downstream uses options.vg to name
    # the outputs -- so keep the real paths aside and drop the tag here.  that keeps every output
    # named after the chromosome alone, and inputs predating the tag are unaffected
    options._vgRaw_paths = options.vg
    options.vg = [os.path.join(os.path.dirname(p), vg_chrom_name(p) + '.vg') for p in options.vg]

    # Mess with some toil options to create useful defaults.
    cactus_override_toil_options(options)

    # say this up front rather than at the end of the join, when it is too late to add the option.
    # only reachable here: cactus-pangenome computes the sizes itself and never comes through main()
    if not options.inputContigSizes:
        logger.warning(
            'No --inputContigSizes given, so NO CLIPPING REPORT will be written: measuring how much '
            'input sequence is missing from the graphs needs the input contig lengths, and the '
            'graphs alone do not carry them. Pass --inputContigSizes '
            '<outDir>/<outName>.input-contig-sizes.tsv.gz from the cactus-pangenome run that '
            'produced these graphs. Reference gaps and the graph statistics are written either way.')

    logger.info('Cactus Command: {}'.format(' '.join(sys.argv)))
    logger.info('Cactus Commit: {}'.format(cactus_commit))
    start_time = timeit.default_timer()
    graphmap_join(options)
    end_time = timeit.default_timer()
    run_time = end_time - start_time
    logger.info("cactus-graphmap-join has finished after {} seconds".format(run_time))

def graphmap_join_options(parser):
    """ we share these options with cactus-pangenome """
    parser.add_argument("--clip", type=int, default=10000, help = "Generate clipped graph by removing anything longer than this amount that is unaligned to the underlying minigraph. Set to 0 to disable (must also set --filter 0 as well). [default=10000]")
    
    parser.add_argument("--clipFlank", type=int, help = "Trim the tangled fringe outward from each clipped interval by up to this many bp. 0 to disable (overrides config option of same name)")

    parser.add_argument("--filter", type=int, default=2, help = "Generate a frequency filtered graph (from the clipped graph) by removing any sequence present in fewer than this many sequences. Set to 0 to disable. [default=2]")

    parser.add_argument("--gfa", nargs='*', default=None, help = "Produce a GFA for given graph type(s) if specified. Valid types are 'full', 'clip', and 'filter'. If no type specified 'clip' will be used ('full' used if clipping disabled). Multiple types can be provided separated by a space. [--gfa clip assumed by default]")

    parser.add_argument("--unchopped-gfa", nargs='*', default=None, help = "Many vg tools require nodes have lengths of at most 1024bp, so by default all output graphs are chopped in this way. This option will produce GFA files where this limit is not imposed - their nodes are as long as the graph toplogy allows. These files will have the .unchopped.gfa.gz suffix and *not* be compatible with any other graph files or VCFs which are all based on the chopped vg coordinates. Valid types are 'full', 'clip', and 'filter'. If no type specified 'clip' will be used ('full' used if clipping disabled). Multiple types can be provided separated by a space. [--gfa clip assumed by default]")
    
    parser.add_argument("--gbz", nargs='*', default=None, help = "Generate GBZ/snarls indexes for the given graph type(s) if specified. Valid types are 'full', 'clip' and 'filter'. If no type specified 'clip' will be used ('full' used if clipping disabled). Multiple types can be provided separated by a space. --giraffe will also produce these (and other) indexes")

    parser.add_argument("--xg", nargs='*', default=None, help = "Generate XG index (from GBZ) for the given graph type(s) if specified. Valid types are 'full', 'clip' and 'filter'. If no type specified 'clip' will be used ('full' used if clipping disabled). Multiple types can be provided separated by a space.")    

    parser.add_argument("--odgi", nargs='*', default=None, help = "Generate ODGI (.og) versions for the given graph type(s) if specified. Valid types are 'full', 'clip' and 'filter'. If no type specified 'full' will be used. Multiple types can be provided separated by a space.")

    parser.add_argument("--viz", nargs='*', default=None, help = "Generate 1D ODGI visualizations of each chromosomal graph for the given graph type(s) if specified. Valid types are 'full', 'clip' (but NOT `filter`). If no type specified 'full' will be used. Multiple types can be provided separated by a space.")

    parser.add_argument("--draw", nargs='*', default=None, help = "Generate 2D ODGI visualizations of each chromosomal graph for the given graph type(s) if specified. WARNING: EXPERIMENTAL OPTION. More work needs to be done to figure out the best ODGI parameters to use, and it can be quite slow in the meantime. For larger graphs, use --chrom-og and run the drawing by hand in order to avoid having draw issues prevent you from getting the rest of your output. Valid types are 'full', 'clip' (but NOT `filter`). If no type specified 'full' will be used. Multiple types can be provided separated by a space.")
    
    parser.add_argument("--chrom-vg", nargs='*', default=None, help = "Produce a directory of chromosomal graphs is vg format for the graph type(s) specified. Valid typs are 'full', 'clip' and 'filter'. If no type specified 'clip' will be used ('full' used if clipping disabled). Multiple types can be provided separated by a space.  The output will be the <outDir>/<outName>.chroms/ directory")

    parser.add_argument("--chrom-og", nargs='*', default=None, help = "Produce a directory of chromosomal graphs is odgi format for the graph type(s) specified. Valid typs are 'full', 'clip' and 'filter'. If no type specified 'full' will be used. Multiple types can be provided separated by a space.  The output will be the <outDir>/<outName>.chroms/ directory")
    
    parser.add_argument("--vcf", nargs='*', default=None, help = "Generate a VCF from the given graph type(s). Valid types are 'full', 'clip' and 'filter'. If no type specified, 'clip' will be used ('full' used if clipping disabled). Multipe types can be provided separated by space")
    parser.add_argument("--vcfReference", nargs='+', default=None, help = "If multiple references were provided with --reference, this option can be used to specify a subset for vcf creation with --vcf. By default, --vcf will create VCFs for the first reference only")
    parser.add_argument("--vcfbub", type=int, default=100000, help = "Use vcfbub to flatten nested sites (sites with reference alleles > this will be replaced by their children)). Setting to 0 will disable, only prudcing full VCF [default=100000].")
    parser.add_argument("--vcfwave", nargs='*', default=None, help = "Create a vcfwave-normalized VCF for the given graph type(s), each of which must also be a --vcf type. vcfwave realigns alt alleles to the reference, and can help correct messy regions in the VCF. This option will output an additional VCF with 'wave' in its filename, other VCF outputs will not be affected. If no type specified, every --vcf type gets one. Valid types are 'full', 'clip' and 'filter'. Multiple types can be provided separated by space")
    parser.add_argument("--vcfwaveCores", type=int, help = "Number of cores for each vcfwave job [default=4].", default=4)
    parser.add_argument("--vcfwaveMemory", type=human2bytesN, help = "Upper bound on the memory reserved for each vcfwave job [default=32Gi].", default=32000000000)
    parser.add_argument("--vcfL", type=float, default=None,
                        help="[EXPERIMENTAL] Pass `-L <FLOAT>` to vg deconstruct: traversals whose "
                        "length-weighted Jaccard similarity is at least this are merged into a single "
                        "allele. Merged samples are genotyped as the allele they were merged into, "
                        "so the VCF no longer describes the samples exactly. The normal VCFs are "
                        "still written, with clustered copies of the raw and vcfbub ones (including "
                        "--gref's, but not --vcfwave's) beside them, named with an L<NN> tag where NN "
                        "is the value times 100 (e.g. 0.95 -> .L95.vcf.gz)")
    parser.add_argument("--snarlStats", action="store_true", help = "Write a table of snarl statistics (vg stats -R) for every graph type that is output. A type is output when any output option (--gfa, --gbz, --vcf, --giraffe, --chrom-vg, --odgi etc.) is applied to it, so for example \"--gbz full clip --snarlStats\" writes one table for the full graph and one for the clip graph")
    parser.add_argument("--panacus", nargs='*', default=None, help = "Run panacus (pangenome coverage/growth statistics with a native interactive-HTML plot) on the GFA of the given graph type(s). Valid types are 'full', 'clip' and 'filter'. If no type specified, 'clip' will be used ('full' used if clipping disabled). Multiple types can be provided separated by space. Please cite panacus (https://github.com/codialab/panacus) if you use these outputs")

    parser.add_argument("--giraffe", nargs='*', default=None, help = "Generate Giraffe (.dist, .shortread.withzip.min, .shortread.zipcodes) indexes for the given graph type(s). Valid types are 'full', 'clip' and 'filter'. If not type specified, 'filter' will be used (will fall back to 'clip' than full if filtering, clipping disabled, respectively). Multiple types can be provided seperated by a space. NOTE: do not use this option if you want to use haplotype sampling. Use --haplo instead.")

    parser.add_argument("--lrGiraffe", nargs='*', default=None, help = "Generate Long Read Giraffe (.dist, .longread.withzip.min, .longread.zipcodes) indexes for the given graph type(s). Valid types are 'full', 'clip' and 'filter'. If not type specified, 'filter' will be used (will fall back to 'clip' than full if filtering, clipping disabled, respectively). Multiple types can be provided seperated by a space. NOTE: do not use this option if you want to use haplotype sampling. Use --haplo instead.")

    parser.add_argument("--haplo", nargs='*', default=None, help = "Generate haplotype subsampling (.ri, .hapl) indexes for the given graph type(s). Haplotype subsampling is a new, better alternative filtering by allele frequency. Valid types are 'full' and 'clip'. If not type specified, 'clip' will be used ('full' will be used if clipping disabled). Multiple types can be provided seperated by a space. NOTE: you normally want to use this option without --giraffe!")
    
    parser.add_argument("--indexCores", type=int, default=None, help = "cores for general indexing, VCF constructions and merging the chromosome HALs (defaults to the same as --maxCores)")

    
    parser.add_argument("--indexMemory", type=human2bytesN,
                        help="Memory in bytes for each indexing and vcf construction job (defaults to an estimate based on the input data size). If specified will also be used to upper-bound per-chromosome memory estimates -- ie no job will request more than this much memory."
                        "Standard suffixes like K, Ki, M, Mi, G or Gi are supported (default=bytes))", default=None)   
    
    parser.add_argument("--inputContigSizes", type=str, default=None,
                        help="Contig size table written by cactus-pangenome as "
                        "<outDir>/<outName>.input-contig-sizes.tsv.gz. Needed for the clipping "
                        "report when running cactus-graphmap-join standalone (no effect with "
                        "--vgFull/--vgClip/--vgFilter). NOTE: this is not the same file as "
                        "<outDir>/chrom-subproblems/contig_sizes.tsv.")

    parser.add_argument("--collapse", help = "Incorporate minimap2 self-alignments.", action='store_true', default=False)

    parser.add_argument("--hdf5Codec", choices=["deflate", "lz4", "zstd", "none"], default=None,
                        help="HDF5 compression codec for HAL output (overrides config XML, default=deflate)")

    parser.add_argument("--delEdgeFilter", type=int, default=None, help = "Cut long joins on the first reference genome (vg clip -D): where a path steps between two places N bp or more apart on it, such as the join a misassembled contig makes between two distant parts of a chromosome. By default, only joins that a single haplotype makes are cut, and only those with 500 kb or more of their span under no join that 3 or more make. Applied when making the full graph, and removes no sequence: one edge is cut per join, and each path that used it is split there. No reference's path is split. The clip and filter graphs are made from the full graph, so they lack those edges too. 0 disables. [default from config: delEdgeFilter in <graphmap_join>, 0]")

    parser.add_argument("--gref", nargs='?', const='full', default=None, choices=['full', 'clip', 'filter'],
                        help="[EXPERIMENTAL] Add graph reference (gref) paths, which vg paths -u makes to cover the "
                        "sequence off the reference: a gref_<reference> copy of each reference contig, and "
                        "fragments hanging off them. They are computed on the graphs of the given type ('full' "
                        "if no type is given) and are part of those graphs and of every type clipped from them, "
                        "and so of their gfa, gbz, hapl, giraffe indexes and chromosome graphs, where a gref "
                        "coordinate means the same thing in all of them. Each --vcf type that has them also "
                        "gets a .gref VCF of the sites on the fragments, which its VCF lacks: bcftools concat "
                        "the two for a VCF of the whole graph. With --vgFull, --vgClip or --vgFilter nothing is "
                        "computed: the graphs keep any gref paths they were made with, and --gref names the "
                        "first type given that has them, for the .gref VCFs. [default: disabled]")
    parser.add_argument("--minGrefLen", type=int, default=None,
                        help="Minimum graph reference fragment length [default from config: 50]")
    parser.add_argument("--pgrealign", nargs='?', const=True, default=None, metavar='TARGETS',
                        help="[EXPERIMENTAL] Realign each chromosome's tandem repeats with pgrealign "
                        "(https://github.com/benedictpaten/pgrealign) before the full graph is "
                        "normalized. TARGETS, if given, is a BED of the intervals to realign instead, "
                        "on the first --reference's contigs (named as the contig field of its path "
                        "names, such as chr1). Per-chromosome reports go in <outDir>/<outName>.stats/")
    parser.add_argument("--centrolign", nargs='?', const=True, default=None, metavar='TARGETS',
                        help="[EXPERIMENTAL] Realign the tandem arrays of each chromosome that its graph leaves "
                        "unaligned, such as the active alpha-satellite arrays of centromeres, with centrolign "
                        "(https://github.com/jeizenga/centrolign) before the full graph is normalized. "
                        "TARGETS, if given, is a BED of the intervals to realign instead, such as the "
                        "reference's active arrays, on the first --reference's contigs (named as the contig "
                        "field of its path names, such as chr1). With --pgrealign too, pgrealign leaves "
                        "these intervals to centrolign. Per-chromosome reports go in <outDir>/<outName>.stats/")
    parser.add_argument("--centrolignMaxGroup", type=int, default=None,
                        help="[EXPERIMENTAL] The most haplotypes of an array that --centrolign aligns together, in "
                        "one job: larger groups align more haplotypes to each other but need more time and memory. "
                        "0 for no limit [default from config: centrolignMaxGroup in <graphmap_join>, 128]")

def graphmap_join_defaults(options):
    """ fill in the graphmap-join option defaults for tools (ie cactus-panpatch) that run the join
    workflow but do not put graphmap_join_options() on their command line.  the defaults are pulled
    from the parser itself so that this can't silently rot when an option is added above.  options
    already present (ie declared by the caller) are left alone """
    parser = ArgumentParser()
    graphmap_join_options(parser)
    for name, value in vars(parser.parse_args([])).items():
        if not hasattr(options, name):
            setattr(options, name, value)
    return options

def graphmap_join_config_overrides(options, config_node):
    """ apply the command-line options that override <graphmap_join> (and <hal>) config attributes.
    shared by cactus-graphmap-join and cactus-pangenome, which load the config separately """
    if getattr(options, 'clipFlank', None) is not None:
        findRequiredNode(config_node, "graphmap_join").attrib["clipFlank"] = str(options.clipFlank)
    if getattr(options, 'delEdgeFilter', None) is not None:
        findRequiredNode(config_node, "graphmap_join").attrib["delEdgeFilter"] = str(options.delEdgeFilter)
    if getattr(options, 'centrolignMaxGroup', None) is not None:
        findRequiredNode(config_node, "graphmap_join").attrib["centrolignMaxGroup"] = str(options.centrolignMaxGroup)
    if getattr(options, 'hdf5Codec', None):
        findRequiredNode(config_node, "hal").attrib["hdf5Codec"] = options.hdf5Codec

def graphmap_join_validate_options(options):
    """ make sure the options make sense and fill in sensible defaults """

    # the exclusion report only reads this table in its very last job, so check it here instead:
    # the easy mistake is passing chrom-subproblems/contig_sizes.tsv, which lives in the same output
    # tree, and finding out about it after the whole join has run
    if getattr(options, 'inputContigSizes', None) and not options.inputContigSizes.startswith('s3://'):
        check_baseline_header(options.inputContigSizes)

    # detect bypass mode
    vg_full = getattr(options, 'vgFull', None)
    vg_clip = getattr(options, 'vgClip', None)
    vg_filter = getattr(options, 'vgFilter', None)
    bypass = bool(vg_full or vg_clip or vg_filter)

    if bypass and options.vg:
        raise RuntimeError('--vg cannot be used with --vgFull, --vgClip, or --vgFilter')
    if not bypass and not options.vg:
        raise RuntimeError('--vg is required (or use --vgFull/--vgClip/--vgFilter to bypass processing)')

    options.bypass = bypass

    if bypass:
        # All bypass lists must have same length
        bypass_lists = [('--vgFull', vg_full), ('--vgClip', vg_clip), ('--vgFilter', vg_filter)]
        bypass_lengths = [(name, len(lst)) for name, lst in bypass_lists if lst]
        if len(set(l for _, l in bypass_lengths)) > 1:
            raise RuntimeError('all bypass vg options must specify the same number of files: {}'.format(
                ', '.join('{} has {}'.format(n, l) for n, l in bypass_lengths)))

        # Infer filter threshold from --vgFilter filenames
        if vg_filter:
            inferred_filters = set()
            for path in vg_filter:
                m = re.search(r'\.d(\d+)\.vg$', os.path.basename(path))
                if not m:
                    raise RuntimeError('--vgFilter file {} does not match expected .dX.vg naming pattern'.format(path))
                inferred_filters.add(int(m.group(1)))
            if len(inferred_filters) > 1:
                raise RuntimeError('--vgFilter files have inconsistent filter thresholds: {}'.format(inferred_filters))
            options.filter = inferred_filters.pop()

        # Build available_types and store bypass paths
        options.bypass_available_types = set()
        options._vgFull_paths = vg_full or []
        options._vgClip_paths = vg_clip or []
        options._vgFilter_paths = vg_filter or []
        if vg_full:
            options.bypass_available_types.add('full')
        if vg_clip:
            options.bypass_available_types.add('clip')
        if vg_filter:
            options.bypass_available_types.add('filter')

        # Set options.vg for iteration/naming (use normalized paths from first available bypass)
        raw_paths = vg_full or vg_clip or vg_filter
        options.vg = [re.sub(r'\.(full|d\d+)\.vg$', '.vg', p) for p in raw_paths]

        # Set options.clip/options.filter for downstream defaulting logic.
        # The actual thresholds were already applied to the input files, these just
        # need to be truthy/falsy for the output type defaults to work correctly.
        if 'clip' in options.bypass_available_types:
            options.clip = options.clip if options.clip is not None and options.clip != 0 else 1
        else:
            options.clip = 0
        if 'filter' not in options.bypass_available_types:
            options.filter = 0

        # Disallow options that don't apply in bypass mode
        if getattr(options, 'collapse', False):
            raise RuntimeError('--collapse cannot be used with bypass options (--vgFull/--vgClip/--vgFilter)')
        for realign_option in ('pgrealign', 'centrolign'):
            if getattr(options, realign_option, None):
                raise RuntimeError('--{} cannot be used with bypass options: it realigns the graphs '
                                   'before the full phase, which bypass mode skips'.format(realign_option))
        if getattr(options, 'delEdgeFilter', None):
            raise RuntimeError('--delEdgeFilter cannot be used with bypass options: it cuts edges when '
                               'the full graph is made, which bypass mode skips')
    else:
        options.bypass_available_types = {'full', 'clip', 'filter'}
        options._vgFull_paths = []
        options._vgClip_paths = []
        options._vgFilter_paths = []

    if options.hal and len(options.hal) != len(options.vg):
        raise RuntimeError("--hal and --vg should specify the same number of files")
    if options.sv_gfa and len(options.sv_gfa) != len(options.vg):
        raise RuntimeError("--sv-gfa and --vg should specify the same number of files")
    if options.sv_gfa:
        for svgfa in options.sv_gfa:
            if not svgfa.endswith('.gfa.gz'):
                raise RuntimeError("Only files ending with .gfa.gz can be input with --sv-gfa")

    # apply cpu override
    if options.batchSystem.lower() in ['single_machine', 'singleMachine']:
        if not options.indexCores:
            options.indexCores = sys.maxsize
        options.indexCores = min(options.indexCores, max(1, cactus_cpu_count() - 1), int(options.maxCores) if options.maxCores else sys.maxsize)
    else:
        if not options.indexCores:
            raise RuntimeError("--indexCores required run *not* running on single machine batch system")

    # sanity check the workflow options and apply defaults
    if options.filter and not options.clip and not options.bypass:
        raise RuntimeError('--filter cannot be used without also disabling --clip.')

    # 0 disables the flank trim; a negative would too, but only by falling through the same test,
    # so say so rather than let it look like the negative clipFlankThreshold that means "calibrate"
    if getattr(options, 'clipFlank', None) is not None:
        if options.clipFlank < 0:
            raise RuntimeError('--clipFlank cannot be negative (0 disables it).')
        if options.clipFlank and not options.clip and not options.bypass:
            raise RuntimeError('--clipFlank cannot be used with --clip disabled: it trims outward '
                               'from the intervals --clip removes.')

    # if no graph output specified, default to gfa.gz
    if not options.gfa and not options.unchopped_gfa and not options.xg and not options.gbz:
        options.gfa = ['clip'] if options.clip else ['full']
    options.gfa = list(set(options.gfa)) if options.gfa else []
    for gfa in options.gfa:
        if gfa not in ['clip', 'filter', 'full']:
            raise RuntimeError('Unrecognized value for --gfa: {}. Must be one of {{clip, filter, full}}'.format(gfa))
        if gfa == 'clip' and not options.clip:
            raise RuntimeError('--gfa cannot be set to clip since clipping is disabled')
        if gfa == 'filter' and not options.filter:
            raise RuntimeError('--gfa cannot be set to filter since filtering is disabled')

    if options.unchopped_gfa == []:
        options.unchopped_gfa = ['clip'] if options.clip else ['full']
    options.unchopped_gfa = list(set(options.unchopped_gfa)) if options.unchopped_gfa else []
    for gfa in options.unchopped_gfa:
        if gfa not in ['clip', 'filter', 'full']:
            raise RuntimeError('Unrecognized value for --unchopped-gfa: {}. Must be one of {{clip, filter, full}}'.format(gfa))
        if gfa == 'clip' and not options.clip:
            raise RuntimeError('--unchopped-gfa cannot be set to clip since clipping is disabled')
        if gfa == 'filter' and not options.filter:
            raise RuntimeError('--unchopped-gfa cannot be set to filter since filtering is disabled')
        
    if options.gbz == []:
        options.gbz = ['clip'] if options.clip else ['full']
    options.gbz = list(set(options.gbz)) if options.gbz else []
    for gbz in options.gbz:
        if gbz not in ['clip', 'filter', 'full']:
            raise RuntimeError('Unrecognized value for --gbz: {}. Must be one of {{clip, filter, full}}'.format(gbz))
        if gbz == 'clip' and not options.clip:
            raise RuntimeError('--gbz cannot be set to clip since clipping is disabled')
        if gbz == 'filter' and not options.filter:
            raise RuntimeError('--gbz cannot be set to filter since filtering is disabled')

    if options.xg == []:
        options.xg = ['clip'] if options.clip else ['full']
    options.xg = list(set(options.xg)) if options.xg else []
    for xg in options.xg:
        if xg not in ['clip', 'filter', 'full']:
            raise RuntimeError('Unrecognized value for --xg: {}. Must be one of {{clip, filter, full}}'.format(xg))
        if xg == 'clip' and not options.clip:
            raise RuntimeError('--xg cannot be set to clip since clipping is disabled')
        if xg == 'filter' and not options.filter:
            raise RuntimeError('--xg cannot be set to filter since filtering is disabled')
        if xg not in options.xg:
            raise RuntimeError('Specifying --xg {} requires also specifying --gbz {}'.format(xg, xg))

    if options.odgi == []:
        options.odgi = ['full']
    options.odgi = list(set(options.odgi)) if options.odgi else []
    for odgi in options.odgi:
        if odgi not in ['clip', 'filter', 'full']:
            raise RuntimeError('Unrecognized value for --odgi: {}. Must be one of {{clip, filter, full}}'.format(odgi))
        if odgi == 'clip' and not options.clip:
            raise RuntimeError('--odgi cannot be set to clip since clipping is disabled')
        if odgi == 'filter' and not options.filter:
            raise RuntimeError('--odgi cannot be set to filter since filtering is disabled')
        
    if options.viz == []:
        options.viz = ['full']
    options.viz = list(set(options.viz)) if options.viz else []
    for viz in options.viz:
        if viz not in ['clip', 'full']:
            raise RuntimeError('Unrecognized value for --viz: {}. Must be one of {{clip, full}}'.format(viz))
        if viz == 'clip' and not options.clip:
            raise RuntimeError('--viz cannot be set to clip since clipping is disabled')
        if viz == 'filter' and not options.filter:
            raise RuntimeError('--viz cannot be set to filter since filtering is disabled')

    if options.draw == []:
        options.draw = ['full']
    options.draw = list(set(options.draw)) if options.draw else []
    for draw in options.draw:
        if draw not in ['clip', 'full']:
            raise RuntimeError('Unrecognized value for --draw: {}. Must be one of {{clip, full}}'.format(draw))
        if draw == 'clip' and not options.clip:
            raise RuntimeError('--draw cannot be set to clip since clipping is disabled')
        if draw == 'filter' and not options.filter:
            raise RuntimeError('--draw cannot be set to filter since filtering is disabled')                

    if options.chrom_vg == []:
        options.chrom_vg = ['clip'] if options.clip else ['full']
    options.chrom_vg = list(set(options.chrom_vg)) if options.chrom_vg else []
    for chrom_vg in options.chrom_vg:
        if chrom_vg not in ['clip', 'filter', 'full']:
            raise RuntimeError('Unrecognized value for --chrom-vg: {}. Must be one of {{clip, filter, full}}'.format(chrom_vg))
        if chrom_vg == 'clip' and not options.clip:
            raise RuntimeError('--chrom-vg cannot be set to clip since clipping is disabled')
        if chrom_vg == 'filter' and not options.filter:
            raise RuntimeError('--chrom-vg cannot be set to filter since filtering is disabled')

    if options.chrom_og == []:
        options.chrom_og = ['full']
    options.chrom_og = list(set(options.chrom_og)) if options.chrom_og else []
    for chrom_og in options.chrom_og:
        if chrom_og not in ['clip', 'filter', 'full']:
            raise RuntimeError('Unrecognized value for --chrom-og: {}. Must be one of {{clip, filter, full}}'.format(chrom_og))
        if chrom_og == 'clip' and not options.clip:
            raise RuntimeError('--chrom-og cannot be set to clip since clipping is disabled')
        if chrom_og == 'filter' and not options.filter:
            raise RuntimeError('--chrom-og cannot be set to filter since filtering is disabled')                
    
    if options.vcf == []:
        options.vcf = ['clip'] if options.clip else ['full']
    options.vcf = list(set(options.vcf)) if options.vcf else []    
    for vcf in options.vcf:
        if vcf not in ['clip', 'filter', 'full']:
            raise RuntimeError('Unrecognized value for --vcf: {}. Must be one of {{clip, filter, full}}'.format(vcf))
        if vcf == 'clip' and not options.clip:
            raise RuntimeError('--vcf cannot be set to clip since clipping is disabled')
        if vcf == 'filter' and not options.filter:
            raise RuntimeError('--vcf cannot be set to filter since filtering is disabled')        

    # if someone used --vcfReference they probably want --vcf too
    if options.vcfReference and not options.vcf:
        raise RuntimeError('--vcfReference cannot be used without --vcf')

    # --vcfwave on its own waves every --vcf type, as it did when it was a flag.  each type it names
    # must be a --vcf type: the wave VCF is made from that graph's VCF
    if options.vcfwave is not None:
        if not options.vcf:
            raise RuntimeError('--vcfwave cannot be used without --vcf')
        if options.vcfwave == []:
            options.vcfwave = list(options.vcf)
        options.vcfwave = list(set(options.vcfwave))
        for wave in options.vcfwave:
            if wave not in ['clip', 'filter', 'full']:
                raise RuntimeError('Unrecognized value for --vcfwave: {}. Must be one of {{clip, filter, full}}'.format(wave))
            if wave not in options.vcf:
                raise RuntimeError('--vcfwave {} requires --vcf {}, as the wave VCF is made from that VCF'.format(
                    wave, wave))

        if options.batchSystem == 'single_machine':
            options.vcfwaveCores = min(options.vcfwaveCores, cactus_cpu_count())
    else:
        options.vcfwave = []

    if options.panacus == []:
        options.panacus = ['clip'] if options.clip else ['full']
    options.panacus = list(set(options.panacus)) if options.panacus else []
    for panacus_type in options.panacus:
        if panacus_type not in ['clip', 'filter', 'full']:
            raise RuntimeError('Unrecognized value for --panacus: {}. Must be one of {{clip, filter, full}}'.format(panacus_type))
        if panacus_type == 'clip' and not options.clip:
            raise RuntimeError('--panacus cannot be set to clip since clipping is disabled')
        if panacus_type == 'filter' and not options.filter:
            raise RuntimeError('--panacus cannot be set to filter since filtering is disabled')

    if options.giraffe == []:
        options.giraffe = ['filter'] if options.filter else ['clip'] if options.clip else ['full']
    options.giraffe = list(set(options.giraffe)) if options.giraffe else []        
    for giraffe in options.giraffe:
        if giraffe not in ['clip', 'filter', 'full']:
            raise RuntimeError('Unrecognized value for --giraffe: {}. Must be one of {{clip, filter, full}}'.format(giraffe))
        if giraffe == 'clip' and not options.clip:
            raise RuntimeError('--giraffe cannot be set to clip since clipping is disabled')
        if giraffe == 'filter' and not options.filter:
            raise RuntimeError('--giraffe cannot be set to filter since filtering is disabled')

    if options.lrGiraffe == []:
        options.lrGiraffe = ['filter'] if options.filter else ['clip'] if options.clip else ['full']
    options.lrGiraffe = list(set(options.lrGiraffe)) if options.lrGiraffe else []        
    for lrGiraffe in options.lrGiraffe:
        if lrGiraffe not in ['clip', 'filter', 'full']:
            raise RuntimeError('Unrecognized value for --lrGiraffe: {}. Must be one of {{clip, filter, full}}'.format(lrGiraffe))
        if lrGiraffe == 'clip' and not options.clip:
            raise RuntimeError('--lrGiraffe cannot be set to clip since clipping is disabled')
        if lrGiraffe == 'filter' and not options.filter:
            raise RuntimeError('--lrGiraffe cannot be set to filter since filtering is disabled')        

    if options.haplo == []:
        options.haplo = ['clip'] if options.clip else ['full']
    options.haplo = list(set(options.haplo)) if options.haplo else []        
    for haplo in options.haplo:
        if haplo not in ['clip', 'full']:
            raise RuntimeError('Unrecognized value for --haplo: {}. Must be one of {{clip, full}}'.format(haplo))
        if haplo == 'clip' and not options.clip:
            raise RuntimeError('--haplo cannot be set to clip since clipping is disabled')
        # you always want a gbz with haplo
        if haplo not in options.gbz:
            logger.warning("Activating --gbz {} since --haplo {} was specified".format(haplo, haplo))
            options.gbz.append(haplo)
        
    # validate --gref, the graph type the graph reference paths are computed on, after which they are
    # part of it and of every graph clipped from it (see gref_graph_types)
    if options.gref is not None:
        # in bypass mode the graphs are given, not made: see the bypass checks below
        if options.gref == 'clip' and not options.clip and not options.bypass:
            raise RuntimeError('--gref clip requires clipping to be enabled (--clip must not be 0)')
        if options.gref == 'filter' and not options.filter and not options.bypass:
            raise RuntimeError('--gref filter requires filtering to be enabled (--filter must not be 0)')
        # collapsing makes the reference path self-cyclic, which vg paths -u rejects.  --collapse
        # and --collapseRefPAF are mutually exclusive, so both have to be checked; a --configFile
        # that sets graphmap/@collapse directly is caught later, in the workflow, since the config
        # is not loaded yet here
        if getattr(options, 'collapse', False) or getattr(options, 'collapseRefPAF', None):
            raise RuntimeError('--gref is not compatible with --collapse or --collapseRefPAF '
                               '(vg paths -u requires acyclic reference paths)')

    # check the --pgrealign targets now rather than after the alignment that cactus-pangenome runs
    # first.  the workflow imports them from a job, whose working directory is not the user's
    pgrealign_targets = getattr(options, 'pgrealign', None)
    if isinstance(pgrealign_targets, str) and '://' not in pgrealign_targets:
        if not os.path.isfile(pgrealign_targets):
            raise RuntimeError('--pgrealign targets file {} not found'.format(pgrealign_targets))
        options.pgrealign = os.path.abspath(pgrealign_targets)
    centrolign_targets = getattr(options, 'centrolign', None)
    if isinstance(centrolign_targets, str) and '://' not in centrolign_targets:
        if not os.path.isfile(centrolign_targets):
            raise RuntimeError('--centrolign targets file {} not found'.format(centrolign_targets))
        options.centrolign = os.path.abspath(centrolign_targets)

    if getattr(options, 'centrolignMaxGroup', None) is not None and options.centrolignMaxGroup < 0:
        raise RuntimeError('--centrolignMaxGroup must be at least 0, got {}'.format(options.centrolignMaxGroup))

    # validate --vcfL
    if options.vcfL is not None:
        if options.vcfL <= 0.0 or options.vcfL > 1.0:
            raise RuntimeError('--vcfL value must be in (0.0, 1.0], got {}'.format(options.vcfL))
        if not options.vcf:
            raise RuntimeError('--vcfL cannot be used without --vcf')
        if options.vcfwave:
            logger.warning('--vcfL is not applied to the --vcfwave output (vcfwave undoes exactly the '
                           'allele merging that -L does), so the .wave.vcf.gz will be unclustered.')

    # Prevent some useless compute due to default param combos
    output_types = options.gfa + options.gbz + options.odgi + options.chrom_vg + options.chrom_og + options.vcf + \
        options.giraffe + options.lrGiraffe + options.viz + options.draw + options.panacus
    if options.clip and 'clip' not in output_types and 'filter' not in output_types:
        options.clip = None
    if options.filter and 'filter' not in output_types:
        options.filter = None

    # --snarlStats is a flag: a table for every graph type that is output.  it used to take graph types, a bare
    # flag meaning clip, and was not counted above: "--gbz full --snarlStats" made no clip graph, so it wrote no
    # table at all, without a word.  from here on options.snarlStats is the list of those types
    options.snarlStats = [t for t in ['full', 'clip', 'filter'] if t in output_types] if options.snarlStats else []

    # a --gref type whose graphs are not made, as nothing is asked of them or of those after them,
    # has nothing to add the gref paths to
    if options.gref and not options.bypass and \
       ((options.gref == 'clip' and not options.clip) or (options.gref == 'filter' and not options.filter)):
        logger.warning('--gref {} has no effect: no {} graph output was requested, so the {} graphs are not '
                       'made'.format(options.gref, options.gref, options.gref))
        options.gref = None

    if options.bypass:
        # Disallow per-chromosome outputs in bypass mode
        for opt_name, opt_val in [('--chrom-vg', options.chrom_vg), ('--chrom-og', options.chrom_og),
                                   ('--viz', options.viz), ('--draw', options.draw),
                                   ('--odgi', options.odgi)]:
            if opt_val:
                raise RuntimeError('{} cannot be used with bypass options (--vgFull/--vgClip/--vgFilter). '
                                 'You already have the per-chromosome files.'.format(opt_name))

        # Validate all requested output types are available from bypass inputs
        all_output_types = set()
        for opt_list in [options.gfa, options.unchopped_gfa, options.gbz, options.xg,
                         options.odgi, options.vcf, options.giraffe, options.lrGiraffe,
                         options.haplo, options.snarlStats, options.panacus]:
            all_output_types.update(opt_list)
        unavailable = all_output_types - options.bypass_available_types
        if unavailable:
            raise RuntimeError('Output type(s) {} requested but not available from bypass inputs. '
                             'Available types: {}'.format(unavailable, options.bypass_available_types))

        # in bypass mode the gref paths are the ones the graphs were made with: nothing computes them,
        # as they get from one graph type to the next by being clipped along with it, and nothing is
        # clipped.  --gref says which of the graphs given have them
        if options.gref and not gref_graph_types(options):
            raise RuntimeError('--gref {} names no graph type given with --vgFull, --vgClip or --vgFilter, '
                               'or any clipped from it. Graphs given that way keep the graph reference '
                               'paths they were made with: give --gref the first type of them that has '
                               'them'.format(options.gref))
        if options.gref and not any(gref_type in options.vcf for gref_type in gref_graph_types(options)):
            logger.warning('--gref {} has no effect here: with --vgFull, --vgClip or --vgFilter it only says '
                           'which graph types get .gref VCFs, and none of {} is a --vcf type'.format(
                               options.gref, ', '.join(gref_graph_types(options))))

    return options

def graphmap_join_resolve_references(options, dot_haplotypes, references_resolved=False):
    """ make --reference and --vcfReference genome names, as the seqfile's are normalized.  this needs
    the config's <graphmap dotHaplotypes>, so it comes after graphmap_join_validate_options().
    cactus-pangenome has resolved the references against its seqfile already (references_resolved);
    cactus-graphmap-join has no seqfile, so it reads them as a seqfile's names are read.  each
    --vcfReference must be one of the references.  graphmap_join_workflow turns them all into the vg
    samples they belong to """
    if not references_resolved:
        for i, ref in enumerate(options.reference):
            options.reference[i] = normalize_pangenome_name(ref, dot_haplotypes)
            if '#' not in ref and options.reference[i] != ref:
                # with no seqfile at hand, a haplotype 0 genome whose name ends in .N can't be told
                # from the old spelling of a haplotype, so say which way it went
                logger.warning('--reference {} is read as {}, haplotype {} of {}, as <graphmap dotHaplotypes="1">.  '
                               'If it is the genome named {} (haplotype 0), give it as {}#0'.format(
                                   ref, options.reference[i], *split_pangenome_name(options.reference[i])[::-1],
                                   ref, ref))

    if not options.vcfReference:
        options.vcfReference = [options.reference[0]]
    else:
        for i, vcfref in enumerate(options.vcfReference):
            resolved_vcfref = resolve_pangenome_name(vcfref, options.reference, dot_haplotypes)
            if resolved_vcfref is None:
                raise RuntimeError('--vcfReference {} invalid because {} was not specified as a --reference'.format(vcfref, vcfref))
            options.vcfReference[i] = resolved_vcfref

    # In bypass mode, VCF normalization extracts fasta from VG files which only
    # works for the first (primary) reference
    if options.bypass and options.vcf and options.vcfReference != [options.reference[0]]:
        raise RuntimeError('--vcfReference can only specify the first reference ({}) in bypass mode'.format(
            options.reference[0]))

def graphmap_join(options):
    with Toil(options) as toil:
        importSingularityImage(options)
        #Run the workflow
        if options.restart:
            wf_output = toil.restart()
        else:
            options.cactusDir = getTempDirectory()

            #load cactus config
            configNode = ET.parse(options.configFile).getroot()
            config = ConfigWrapper(configNode)
            config.substituteAllPredefinedConstantsWithLiterals(options)

            if options.collapse:
                findRequiredNode(configNode, "graphmap").attrib["collapse"] = 'all'

            graphmap_join_config_overrides(options, configNode)

            graphmap_join_resolve_references(options, config.getDotHaplotypes())

            # load up the hals
            hal_ids = []
            for hal_path in options.hal:
                hal_ids.append(toil.importFile(makeURL(hal_path)))

            # load the minigraph gfas
            sv_gfa_ids = []
            for sv_gfa_path in options.sv_gfa:
                sv_gfa_ids.append(toil.importFile(makeURL(sv_gfa_path)))

            # optional baseline for the exclusion report
            contig_sizes_id = None
            if options.inputContigSizes:
                contig_sizes_id = toil.importFile(makeURL(options.inputContigSizes))

            if options.bypass:
                bypass_full_ids = [toil.importFile(makeURL(p)) for p in options._vgFull_paths]
                bypass_clip_ids = [toil.importFile(makeURL(p)) for p in options._vgClip_paths]
                bypass_filter_ids = [toil.importFile(makeURL(p)) for p in options._vgFilter_paths]
                vg_ids = bypass_full_ids or bypass_clip_ids or bypass_filter_ids
                wf_output = toil.start(Job.wrapJobFn(graphmap_join_workflow, options, config,
                                                      vg_ids, hal_ids, sv_gfa_ids,
                                                      bypass_full_ids, bypass_clip_ids, bypass_filter_ids,
                                                      contig_sizes_id=contig_sizes_id,
                                                      walltime=cactus_walltime()))
            else:
                # load up the vgs (from their real paths: options.vg has had the .raw tag stripped)
                vg_ids = []
                for vg_path in options._vgRaw_paths:
                    vg_ids.append(toil.importFile(makeURL(vg_path)))

                # run the workflow
                wf_output = toil.start(Job.wrapJobFn(graphmap_join_workflow, options, config, vg_ids,
                                                     hal_ids, sv_gfa_ids,
                                                     contig_sizes_id=contig_sizes_id,
                                                     walltime=cactus_walltime()))


        #export the split data
        export_join_data(toil, options, wf_output[0], wf_output[1], wf_output[2], wf_output[3], wf_output[4], wf_output[5],
                         wf_output[6])

def vcflib_checks(job, options, config_node):
    """ run the vcflib checks"""
    # the vcflib tools are in the binary release and docker image, but not in a pip install from
    # source, so check they're available before any expensive jobs run
    if options.vcfwave and options.vcf:
        vcfwave_check_job = job.addFollowOnJobFn(check_vcfwave, walltime=cactus_walltime())
        job = vcfwave_check_job

    merge_dup = getOptionalAttrib(findRequiredNode(config_node, "graphmap_join"), "mergeDuplicatesOptions", typeFn=str, default=None) not in [None, "0"]
    wave_norm = getOptionalAttrib(findRequiredNode(config_node, "graphmap_join"), "vcfwaveNorm", typeFn=bool, default=True)
    bub_norm = getOptionalAttrib(findRequiredNode(config_node, "graphmap_join"), "bcftoolsNorm", typeFn=bool, default=False)
    if options.vcf and (bub_norm or (options.vcfwave and wave_norm)):
        vcfleftshift_check_job = job.addFollowOnJobFn(check_vcfleftshift, walltime=cactus_walltime())
        job = vcfleftshift_check_job
    if options.vcf and merge_dup and (bub_norm or (options.vcfwave and wave_norm)):
        vcffixup_check_job = job.addFollowOnJobFn(check_vcffixup, walltime=cactus_walltime())
        job = vcffixup_check_job
    return job
        
def graphmap_join_workflow(job, options, config, vg_ids, hal_ids, sv_gfa_ids,
                           bypass_full_ids=None, bypass_clip_ids=None, bypass_filter_ids=None,
                           contig_sizes_id=None, split_log_id=None):

    root_job = Job(walltime=cactus_walltime())
    job.addChild(root_job)

    root_job = vcflib_checks(root_job, options, config.xmlRoot)

    # check affixTool here rather than in each chromosome's full phase
    affix_tool(config)

    # from here on a reference is the vg sample of the reference genome (HG002 for HG002#1), which
    # is how vg selects it.  the genome names themselves are still needed to report on the reference
    # alongside the other genomes, by name
    options.referenceEvents = list(options.reference)
    options.reference = list(dict.fromkeys(pangenome_name_sample(ref) for ref in options.reference))
    if options.vcfReference:
        options.vcfReference = list(dict.fromkeys(pangenome_name_sample(ref) for ref in options.vcfReference))

    # get the single machine memory
    config.setSystemMemory(options)    

    # use --indexMemory to cap memory on some jobs
    max_mem = options.indexMemory if options.indexMemory else sys.maxsize
    if not options.indexMemory:
        max_mem = cactus_clamp_memory(max_mem)
    
    # keep og ids in separate structure indexed on chromosome
    og_chrom_ids = {'full' : defaultdict(list), 'clip' : defaultdict(list), 'filter' : defaultdict(list)}
    # have a lot of trouble getting something working for small contigs, hack here:
    og_min_size = max(2**31, int(sum(vg_id.size for vg_id in vg_ids) / len(vg_ids)) * 32)

    # graph reference paths (--gref) are computed on the --gref graph type, after which they are part
    # of the graph.  each later phase clips the graph with them in it, which cuts them down to what
    # it keeps without letting them decide anything (see clip_vg): the graph it makes is the one it
    # would have made without them, plus what is left of them.  so every graph of gref_types, and
    # every output made from one, has them.  in bypass mode nothing is computed, and the graphs come
    # with the ones they were made with
    gref_sample = None
    gref_types = gref_graph_types(options)
    if options.gref:
        # the option-level check in graphmap_join_validate_options runs before the config is
        # loaded, so it cannot see a --configFile (or --collapseRefPAF) that sets this attribute.
        # catch it here, before any gref work is scheduled, rather than letting every
        # compute_gref_paths job die on a cyclic reference path
        if getOptionalAttrib(findRequiredNode(config.xmlRoot, "graphmap"), "collapse",
                             typeFn=str, default="none") in ["all", "reference"]:
            raise RuntimeError('--gref is not compatible with collapsed graphs (graphmap/@collapse '
                               'is set in the config): vg paths -u requires acyclic reference paths')
        # gref only works with the primary reference (whose paths are guaranteed acyclic)
        gref_sample = gref_sample_name(options.reference[0])
    # what compute_gref_paths returns, per chromosome, by name (see add_gref_jobs), and the job it is
    # all ready after.  in bypass mode, nothing
    gref_out = None
    gref_root_job = None

    # the per-chromosome odgi graphs of a phase, for --odgi, --chrom-og, --viz and --draw
    og_memory_factor = {'full' : 32, 'clip' : 32, 'filter' : 64}
    def add_og_job(parent_job, phase, vg_path, vg_id, input_vg_id):
        """ make the odgi graph of one chromosome of the phase from vg_id, after parent_job """
        if phase in options.odgi + options.chrom_og + options.viz + options.draw:
            og_job = parent_job.addFollowOnJobFn(vg_to_og, options, config, vg_path, vg_id,
                                                 disk=input_vg_id.size * 16,
                                                 memory=min(max(og_min_size, input_vg_id.size * og_memory_factor[phase]),
                                                            max_mem),
                                                 walltime=scaled_walltime(VG_TO_OG_SECS_PER_GB,
                                                                          input_vg_id.size, io_multiple=3))
            og_chrom_ids[phase]['og'].append(og_job.rv())

    def add_gref_jobs(after_job, phase, source_vg_ids):
        """ add the gref paths to each chromosome graph of the phase, source_vg_ids, once after_job is
        done.  returns the job they are ready after and compute_gref_paths' promises by name: the
        graphs with them are 'vg'.  the phase's odgi graphs are made from those """
        root = Job(walltime=cactus_walltime())
        after_job.addFollowOn(root)
        out = defaultdict(list)
        for vg_path, vg_id, input_vg_id in zip(options.vg, source_vg_ids, vg_ids):
            # one core: the 54 of these run on our cluster since 2026-11-01 asked for 32 or 64 and kept
            # one busy, through 1.0 h on the 2,000-haplotype chr20
            gref_job = root.addChildJobFn(compute_gref_paths, config, options, vg_path, vg_id, options.reference[0],
                                          disk=input_vg_id.size * 20,
                                          memory=max(2**31, min(vg_memory(input_vg_id.size, COMPUTE_GREF_PATHS_MEMORY), max_mem)),
                                          cores=1,
                                          walltime=scaled_walltime(COMPUTE_GREF_PATHS_SECS_PER_GB,
                                                                   input_vg_id.size))
            for i, name in enumerate(['vg', 'segs', 'fai']):
                out[name].append(gref_job.rv(i))
            add_og_job(gref_job, phase, vg_path, gref_job.rv(0), input_vg_id)
        return root, out

    if options.bypass:
        # Use pre-processed VG IDs directly -- skip all processing
        full_vg_ids = bypass_full_ids or []
        output_full_vg_ids = full_vg_ids
        full_vg_empty = [False] * len(output_full_vg_ids)
        clip_vg_ids = bypass_clip_ids or []
        clipped_stats = None
        filter_vg_ids = bypass_filter_ids or []

        workflow_phases = []
        if full_vg_ids:
            workflow_phases.append(('full', full_vg_ids, root_job))
        if clip_vg_ids:
            workflow_phases.append(('clip', clip_vg_ids, root_job))
        if filter_vg_ids:
            workflow_phases.append(('filter', filter_vg_ids, root_job))
        prev_job = root_job
    else:
        # the --pgrealign targets, when a file names them (otherwise each chromosome finds its own)
        pgrealign_targets_id = None
        if isinstance(options.pgrealign, str):
            pgrealign_targets_id = job.fileStore.importFile(makeURL(options.pgrealign))
        # and the --centrolign targets, likewise (otherwise a centrolign_arrays job finds each chromosome's)
        centrolign_targets_id = None
        if isinstance(options.centrolign, str):
            centrolign_targets_id = job.fileStore.importFile(makeURL(options.centrolign))

        # run the "full" phase to do pre-clipping stuff
        full_vg_ids = []
        realign_stats = []
        assert len(options.vg) == len(vg_ids)
        # with --pgrealign or --centrolign, a pgrealign_verify job also checks the realigned graph's paths,
        # unless the config's pgrealignVerify or centrolignVerify turns it off.  with both, the one check
        # is of the graph that both realigned, so it runs unless both turn it off
        realign_options = [o for o in ('--pgrealign', '--centrolign') if getattr(options, o[2:])]
        verify_option = None
        verify_inputs = []
        if any(getOptionalAttrib(findRequiredNode(config.xmlRoot, "graphmap_join"), o[2:] + "Verify",
                                 typeFn=bool, default=True) for o in realign_options):
            verify_option = ' and '.join(realign_options)
        # the most memory a pgrealign_realign job may ask for, and the largest a centrolign_region job
        # may have
        pgrealign_max_mem = cactus_clamp_memory(max_mem)
        for vg_path, vg_id in zip(options.vg, vg_ids):
            full_resources = dict(disk=vg_id.size * 20,
                                  memory=max(2**31, min(vg_memory(vg_id.size, CLIP_VG_MEMORY['full']), max_mem)),
                                  walltime=scaled_walltime(CLIP_VG_SECS_PER_GB['full'], vg_id.size))
            if realign_options:
                # pgrealign_vg or centrolign_vg runs on the graph cactus-align wrote and hands the full phase
                # the realigned graph as a GFA, which it reads in place of the vg.  pgrealign_vg
                # is the first of pgrealign's jobs, and starts the others (pgrealign_realign, pgrealign_replace).
                # with both, pgrealign_vg runs first, leaving the --centrolign intervals alone, and centrolign_vg
                # runs on the GFA it made: what pgrealign realigned around an array stays on its nodes
                # when centrolign_vg cuts each haplotype down to its copy of the array.  each job follows
                # the one before it
                realign_job = None
                chrom_targets_id = centrolign_targets_id
                if options.centrolign and not centrolign_targets_id:
                    # --centrolign with no targets: this chromosome's arrays, found from its graph and reference
                    realign_job = root_job.addChildJobFn(
                        centrolign_arrays, options, config, vg_path, vg_id, cores=CENTROLIGN_ARRAYS_CORES,
                        disk=vg_id.size * 3,
                        memory=cactus_clamp_memory(min(max(2**33, vg_id.size * CENTROLIGN_EXTRACT_MEMORY_PER_VG),
                                                       max_mem)),
                        walltime=scaled_walltime(CENTROLIGN_ARRAYS_SECS_PER_GB, vg_id.size))
                    chrom_targets_id = realign_job.rv()
                if options.pgrealign:
                    pgrealign_args = [pgrealign_vg, options, config, vg_path, vg_id, pgrealign_targets_id,
                                      pgrealign_max_mem]
                    pgrealign_resources = dict(
                        exclude_id=chrom_targets_id,
                        cores=min(options.indexCores, PGREALIGN_EXTRACT_MAX_CORES), disk=vg_id.size * 40,
                        memory=cactus_clamp_memory(min(vg_memory(vg_id.size, PGREALIGN_EXTRACT_MEMORY), max_mem)),
                        walltime=scaled_walltime(PGREALIGN_EXTRACT_SECS_PER_GB, vg_id.size, io_multiple=6))
                    realign_job = realign_job.addFollowOnJobFn(*pgrealign_args, **pgrealign_resources) \
                        if realign_job else root_job.addChildJobFn(*pgrealign_args, **pgrealign_resources)
                    realign_stats.append(realign_job.rv(1))
                if options.centrolign:
                    centrolign_resources = dict(
                        cores=min(options.indexCores, CENTROLIGN_EXTRACT_MAX_CORES), disk=vg_id.size * 40,
                        memory=cactus_clamp_memory(min(max(2**33, vg_id.size * CENTROLIGN_EXTRACT_MEMORY_PER_VG),
                                                       max_mem)),
                        walltime=scaled_walltime(CENTROLIGN_EXTRACT_SECS_PER_GB, vg_id.size))
                    if options.pgrealign:
                        realign_job = realign_job.addFollowOnJobFn(
                            centrolign_vg, options, config, vg_path, vg_id, chrom_targets_id, pgrealign_max_mem,
                            gfa_id=realign_job.rv(0), gfa_realigned=realign_job.rv(2), **centrolign_resources)
                    elif realign_job:
                        realign_job = realign_job.addFollowOnJobFn(
                            centrolign_vg, options, config, vg_path, vg_id, chrom_targets_id, pgrealign_max_mem,
                            **centrolign_resources)
                    else:
                        realign_job = root_job.addChildJobFn(
                            centrolign_vg, options, config, vg_path, vg_id, chrom_targets_id, pgrealign_max_mem,
                            **centrolign_resources)
                    realign_stats.append(realign_job.rv(1))
                full_job = realign_job.addFollowOnJobFn(clip_vg, options, config, vg_path, vg_id, 'full',
                                                        gfa_id=realign_job.rv(0), gfa_realigned=realign_job.rv(2),
                                                        keep_realigned=bool(verify_option), **full_resources)
                if verify_option:
                    verify_inputs.append((vg_path, vg_id, full_job.rv(2)))
            else:
                full_job = Job.wrapJobFn(clip_vg, options, config, vg_path, vg_id, 'full', **full_resources)
                root_job.addChild(full_job)
            full_vg_ids.append(full_job.rv(0))
            # with --gref full, the odgi graphs are made from the graphs with the gref paths instead
            if options.gref != 'full':
                add_og_job(full_job, 'full', vg_path, full_job.rv(0), vg_id)

        prev_job = root_job

        # check the realigned graphs' paths.  nothing uses the result, so these run beside join_vg and all
        # that comes after it, and hold none of it up: a graph that fails its check fails the workflow, but
        # only once the jobs that don't depend on the check are done
        for vg_path, vg_id, realigned_vg_id in verify_inputs:
            root_job.addFollowOnJobFn(pgrealign_verify, vg_path, vg_id, realigned_vg_id, verify_option,
                                      disk=vg_id.size * 4,
                                      memory=cactus_clamp_memory(min(vg_memory(vg_id.size, PGREALIGN_VERIFY_MEMORY),
                                                                     max_mem)),
                                      walltime=scaled_walltime(PGREALIGN_VERIFY_SECS_PER_GB, vg_id.size))

        # join the ids
        join_job = prev_job.addFollowOnJobFn(join_vg, options, config, full_vg_ids,
                                             disk=sum([f.size for f in vg_ids]),
                                             memory=max(2**31, min(vg_memory(max(f.size for f in vg_ids), JOIN_VG_MEMORY), max_mem)),
                                             walltime=scaled_walltime(JOIN_VG_SECS_PER_GB,
                                                                      sum(f.size for f in vg_ids)))
        full_vg_ids = [join_job.rv(i) for i in range(len(vg_ids))]
        prev_job = join_job
        # the job the full graphs are ready after, which is where the full phase's outputs start
        full_ready_job = join_job

        # gref paths computed on the full graph, which everything after this gets with them
        if options.gref == 'full':
            gref_root_job, gref_out = add_gref_jobs(join_job, 'full', full_vg_ids)
            full_vg_ids = gref_out['vg']
            prev_job = full_ready_job = gref_root_job

        # take out the _MINIGRAPH_ paths
        full_vg_empty = []
        if 'full' in options.chrom_vg:
            output_full_vg_ids = []
            for vg_path, vg_id, full_vg_id in zip(options.vg, vg_ids, full_vg_ids):
                drop_graph_event_job = full_ready_job.addFollowOnJobFn(drop_graph_event, config, vg_path, full_vg_id,
                                                                       disk=vg_id.size * 3,
                                                                       memory=cactus_clamp_memory(min(vg_id.size * 6, max_mem)),
                                                                       walltime=scaled_walltime(DROP_GRAPH_EVENT_SECS_PER_GB,
                                                                                                vg_id.size))
                output_full_vg_ids.append(drop_graph_event_job.rv(0))
                full_vg_empty.append(drop_graph_event_job.rv(1))
        else:
            output_full_vg_ids = full_vg_ids
            full_vg_empty = [False] * len(full_vg_ids)

        # run the "clip" phase to do the clip-vg clipping
        clip_vg_ids = []
        clipped_stats = None
        if options.clip or options.filter:
            clip_root_job = Job(walltime=cactus_walltime())
            prev_job.addFollowOn(clip_root_job)
            clip_vg_stats = []
            assert len(options.vg) == len(full_vg_ids) == len(vg_ids)
            for vg_path, vg_id, input_vg_id in zip(options.vg, full_vg_ids, vg_ids):
                clip_job = Job.wrapJobFn(clip_vg, options, config, vg_path, vg_id, 'clip',
                                         gref_sample=gref_sample if options.gref == 'full' else None,
                                         disk=input_vg_id.size * 20,
                                         memory=max(2**31, min(vg_memory(input_vg_id.size, CLIP_VG_MEMORY['clip']),
                                                               max_mem)),
                                         walltime=scaled_walltime(CLIP_VG_SECS_PER_GB['clip'], input_vg_id.size))
                clip_root_job.addChild(clip_job)
                clip_vg_ids.append(clip_job.rv(0))
                clip_vg_stats.append(clip_job.rv(1))
                if options.gref != 'clip':
                    add_og_job(clip_job, 'clip', vg_path, clip_job.rv(0), input_vg_id)

            # join the stats (pgrealign's or centrolign's are gathered with them, as they go in the same
            # directory)
            clipped_stats = clip_root_job.addFollowOnJobFn(cat_stats, clip_vg_stats + realign_stats,
                                                           walltime=cactus_walltime(CAT_STATS_SECS)).rv()
            prev_job = clip_ready_job = clip_root_job

            # gref paths computed on the clip graph, which everything after this gets with them
            if options.gref == 'clip':
                gref_root_job, gref_out = add_gref_jobs(clip_root_job, 'clip', clip_vg_ids)
                clip_vg_ids = gref_out['vg']
                prev_job = clip_ready_job = gref_root_job
        elif realign_stats:
            clipped_stats = join_job.addFollowOnJobFn(cat_stats, realign_stats,
                                                      walltime=cactus_walltime(CAT_STATS_SECS)).rv()

        # run the "filter" phase to do the vg clip clipping
        filter_vg_ids = []
        if options.filter:
            filter_root_job = Job(walltime=cactus_walltime())
            prev_job.addFollowOn(filter_root_job)
            assert len(options.vg) == len(clip_vg_ids) == len(vg_ids)
            for vg_path, vg_id, input_vg_id in zip(options.vg, clip_vg_ids, vg_ids):
                filter_job = filter_root_job.addChildJobFn(vg_clip_vg, options, config, vg_path, vg_id,
                                                           disk=input_vg_id.size * 20,
                                                           memory=max(2**31, min(vg_memory(input_vg_id.size, VG_CLIP_VG_MEMORY), max_mem)),
                                                           walltime=scaled_walltime(VG_CLIP_VG_SECS_PER_GB,
                                                                                    input_vg_id.size))
                filter_vg_ids.append(filter_job.rv())
                if options.gref != 'filter':
                    add_og_job(filter_job, 'filter', vg_path, filter_job.rv(), input_vg_id)

            prev_job = filter_ready_job = filter_root_job

            # gref paths computed on the filter graph, the last there is
            if options.gref == 'filter':
                gref_root_job, gref_out = add_gref_jobs(filter_root_job, 'filter', filter_vg_ids)
                filter_vg_ids = gref_out['vg']
                prev_job = filter_ready_job = gref_root_job

    # set up our whole-genome output
    out_dicts = []

    # optional hal merge
    if hal_ids:
        merge_cores = min(options.indexCores, MERGE_HAL_MAX_CORES)
        hal_merge_job = job.addChildJobFn(merge_hal, options, config, hal_ids,
                                          cores=merge_cores,
                                          disk=sum(f.size for f in hal_ids) * 2,
                                          memory=min(max(f.size for f in hal_ids) * 2, max_mem),
                                          walltime=scaled_walltime(MERGE_HAL_SECS_PER_GB +
                                                                   MERGE_HAL_THREAD_SECS_PER_GB / merge_cores,
                                                                   sum(f.size for f in hal_ids)))
        hal_id_dict = hal_merge_job.rv()
        out_dicts.append(hal_id_dict)
        # delete the chromosome hals
        hal_merge_job.addFollowOnJobFn(clean_jobstore_files, file_ids=hal_ids, walltime=cactus_walltime())

    # optional minigraph gfa merge
    if sv_gfa_ids:
        sv_gfa_merge_job = job.addChildJobFn(merge_sv_gfa, options, sv_gfa_ids,
                                             disk=sum(f.size for f in sv_gfa_ids) * 3,
                                             walltime=scaled_walltime(MERGE_SV_GFA_SECS_PER_GB,
                                                                      sum(f.size for f in sv_gfa_ids)))
        sv_gfa_id_dict = sv_gfa_merge_job.rv()
        out_dicts.append(sv_gfa_id_dict)
        # delete the chromosome gfas
        sv_gfa_merge_job.addFollowOnJobFn(clean_jobstore_files, file_ids=sv_gfa_ids, walltime=cactus_walltime())

    if options.indexMemory:
        index_mem = options.indexMemory
    else:
        # hacky heuristic to get memory for vg jobs, where vg minimizer is tricky as
        # it's not really based on graph size so much (ie simple graphs can take lots of mem)
        # the last factor has no upper bound: make_vg_indexes' vg gbwt -G took 592Gi on HPRC's 378Gi of
        # input, 1.57x, so a bigger panel must not drop to 1x.  but no more than any node has, which
        # would leave the jobs pending forever
        index_mem = sum(f.size for f in vg_ids)
        for tot_size, fac in zip([1e6, 1e9, 10e9, 50e9, 100e9, float('inf')], [1000, 32, 10, 6, 5, 2]):
            if index_mem < tot_size:
                index_mem *= fac
                break
        index_mem = cactus_clamp_memory(index_mem)
    max_system_memory = config.getSystemMemory()
    if max_system_memory and index_mem > max_system_memory:
        RealtimeLogger.info("Clamping index memory {} to system limit of {}".format(index_mem, max_system_memory))
        index_mem = max_system_memory

    # keep track of unclipped reference fastas for bcftools norm
    need_ref_fasta = (options.vcfbub and getOptionalAttrib(findRequiredNode(config.xmlRoot, "graphmap_join"), "bcftoolsNorm", typeFn=bool, default=False)) or\
        (options.vcfwave and getOptionalAttrib(findRequiredNode(config.xmlRoot, "graphmap_join"), "vcfwaveNorm", typeFn=bool, default=True))
    ref_fasta_job = None

    if options.bypass and need_ref_fasta and options.vcf:
        # in bypass mode, extract reference fasta from the first available bypass vg set
        ref_vg_ids = bypass_full_ids or bypass_clip_ids or bypass_filter_ids
        # vg paths -F runs on one chromosome at a time, so the biggest sets the memory: 6x, as for the
        # vg paths in drop_graph_event
        ref_fasta_job = root_job.addFollowOnJobFn(extract_vg_fasta, options, ref_vg_ids,
                                                   disk=sum(f.size for f in vg_ids) * 2,
                                                   memory=cactus_clamp_memory(min(max(f.size for f in vg_ids) * 6, max_mem)),
                                                   walltime=scaled_walltime(EXTRACT_VG_FASTA_SECS_PER_GB,
                                                                            sum(f.size for f in vg_ids),
                                                                            io_multiple=1))

    if not options.bypass:
        # each phase's graphs, with the gref paths if it is one of gref_types, and the job they are
        # ready after
        workflow_phases = [('full', full_vg_ids, full_ready_job)]
        if options.clip:
            workflow_phases.append(('clip', clip_vg_ids, clip_ready_job))
        if options.filter:
            workflow_phases.append(('filter', filter_vg_ids, filter_ready_job))

    # the graph types that get a .gref VCF: those with gref paths that are --vcf types.  it holds the
    # sites the first reference's VCF lacks, so it is made beside that one, or not at all
    gref_vcf_types = [gref_type for gref_type in gref_types if gref_type in options.vcf] \
        if options.reference[0] in (options.vcfReference or []) else []

    # the gref fragments' sequence, to normalize the .gref VCFs with as the reference's normalizes the
    # others.  it comes from the graphs of the first type that has the gref paths: those they were
    # computed on, where every fragment is in one piece, unless they came in with --vgClip or
    # --vgFilter, in which case gref_fragments_fasta puts the pieces back in place
    gref_fasta_job = None
    if need_ref_fasta and gref_vcf_types:
        gref_source_vg_ids, gref_source_job = next((wp_vg_ids, wp_root_job) for wp_name, wp_vg_ids, wp_root_job
                                                   in workflow_phases if wp_name == gref_types[0])
        # sized as in the bypass call above
        gref_fasta_job = gref_source_job.addFollowOnJobFn(extract_vg_fasta, options, gref_source_vg_ids,
                                                          vcf_ref=gref_sample, gref_fragments=True,
                                                          disk=sum(f.size for f in vg_ids) * 2,
                                                          memory=cactus_clamp_memory(min(max(f.size for f in vg_ids) * 6, max_mem)),
                                                          walltime=scaled_walltime(EXTRACT_VG_FASTA_SECS_PER_GB,
                                                                                   sum(f.size for f in vg_ids),
                                                                                   io_multiple=1))
    # the gref contigs' lengths, for the .gref VCF headers: the .fai compute_gref_paths wrote of each
    # chromosome, or in bypass mode one of the graphs the gref FASTA comes from, by gref_contig_fai,
    # which refuses one without gref paths.  so every .gref VCF of a run, and its FASTA, give a contig
    # one length
    gref_fai_ids = gref_out['fai'] if gref_out else None
    gref_fai_root_job = None
    if options.bypass and gref_vcf_types:
        gref_source_vg_ids, gref_source_job = next((wp_vg_ids, wp_root_job) for wp_name, wp_vg_ids, wp_root_job
                                                   in workflow_phases if wp_name == gref_types[0])
        gref_fai_root_job = Job(walltime=cactus_walltime())
        gref_source_job.addFollowOn(gref_fai_root_job)
        gref_fai_ids = []
        for vg_path, source_vg_id in zip(options.vg, gref_source_vg_ids):
            # sized as extract_vg_fasta is, for one chromosome
            gref_fai_job = gref_fai_root_job.addChildJobFn(gref_contig_fai, options, vg_path, source_vg_id, gref_sample,
                                                           disk=source_vg_id.size * 2,
                                                           memory=cactus_clamp_memory(min(source_vg_id.size * 6, max_mem)),
                                                           walltime=scaled_walltime(EXTRACT_VG_FASTA_SECS_PER_GB,
                                                                                    source_vg_id.size,
                                                                                    io_multiple=1))
            gref_fai_ids.append(gref_fai_job.rv())

    # Account for input sequence that isn't in the output graphs.  This only ever measures the
    # phases that were actually built -- it never causes a phase to run.
    #
    # Skipped entirely in two cases.  cactus-panpatch throws the join output away, so there is
    # nothing to measure.  And bypass mode starts from graphs that were already clipped elsewhere:
    # with no earlier phase to difference against, every class is unmeasurable, and a report saying
    # so with empty BED files is worse than no report -- it reads as "nothing was excluded" on runs
    # where megabases were.
    exclusion_coverage = {}
    exclusion_refgap_ids = {}
    do_exclusions = not getattr(options, 'noJoinExport', False) and not options.bypass

    # collected across the phase loop; a single combined panacus report is built afterwards
    panacus_phase_dicts = {}
    panacus_merge_jobs = []

    for workflow_phase, phase_vg_ids, phase_root_job in workflow_phases:

        # make a gfa for each
        gfa_root_job = Job(walltime=cactus_walltime())
        phase_root_job.addFollowOn(gfa_root_job)
        gfa_ids = []
        current_out_dict = None
        do_gbz = workflow_phase in options.gbz + options.giraffe + options.lrGiraffe + options.xg
        if workflow_phase == 'full' and need_ref_fasta and not options.bypass:
            do_gbz = True
        if do_gbz or workflow_phase in options.gfa or workflow_phase in options.panacus:
            assert len(options.vg) == len(phase_vg_ids) == len(vg_ids)
            for vg_path, vg_id, input_vg_id in zip(options.vg, phase_vg_ids, vg_ids):
                gfa_job = gfa_root_job.addChildJobFn(vg_to_gfa, options, config, vg_path, vg_id,
                                                     disk=input_vg_id.size * 10,
                                                     memory=min(max(2**31, vg_memory(input_vg_id.size, VG_TO_GFA_MEMORY)),
                                                                max_mem),
                                                     walltime=scaled_walltime(VG_TO_GFA_SECS_PER_GB,
                                                                              input_vg_id.size, io_multiple=5))
                gfa_ids.append(gfa_job.rv())

            gfa_merge_job = gfa_root_job.addFollowOnJobFn(make_vg_indexes, options, config, gfa_ids,
                                                          tag=workflow_phase + '.',
                                                          do_gbz=do_gbz,
                                                          cores=options.indexCores,
                                                          disk=sum(f.size for f in vg_ids) * 6,
                                                          memory=index_mem,
                                                          walltime=scaled_walltime(MAKE_VG_INDEXES_SECS_PER_GB,
                                                                                   sum(f.size for f in vg_ids)))
            out_dicts.append(gfa_merge_job.rv())
            prev_job = gfa_merge_job
            current_out_dict = gfa_merge_job.rv()
            if workflow_phase == 'full' and need_ref_fasta and not options.bypass:
                # we need fasta references from the gbz for vcf normalization
                ref_fasta_job = gfa_merge_job.addFollowOnJobFn(extract_gbz_fasta, options, current_out_dict,
                                                               tag=workflow_phase + '.',
                                                               memory=index_mem,
                                                               disk=sum(f.size for f in vg_ids) * 2,
                                                               # one vg paths -F pass per --vcfReference
                                                               walltime=scaled_walltime(
                                                                   EXTRACT_GBZ_FASTA_SECS_PER_GB * max(1, len(options.vcfReference or [])),
                                                                   sum(f.size for f in vg_ids), io_multiple=0.5))
        # optional unchopped gfa
        if workflow_phase in options.unchopped_gfa:
            unchopped_gfa_ids = []
            for vg_path, vg_id, input_vg_id in zip(options.vg, phase_vg_ids, vg_ids):
                unchopped_gfa_job = gfa_root_job.addChildJobFn(vg_to_gfa, options, config, vg_path, vg_id, unchopped=True,
                                                               disk=input_vg_id.size * 10,
                                                               memory=min(max(2**31, vg_memory(input_vg_id.size,
                                                                                               VG_TO_GFA_UNCHOPPED_MEMORY)),
                                                                          max_mem),
                                                               walltime=scaled_walltime(VG_TO_GFA_UNCHOPPED_SECS_PER_GB,
                                                                                        input_vg_id.size, io_multiple=5))
                unchopped_gfa_ids.append(unchopped_gfa_job.rv())

            unchopped_gfa_merge_job = gfa_root_job.addFollowOnJobFn(make_vg_indexes, options, config, unchopped_gfa_ids,
                                                                    tag=workflow_phase + '.unchopped.',
                                                                    do_gbz=False,
                                                                    cores=1,
                                                                    disk=sum(f.size for f in vg_ids) * 3,
                                                                    walltime=scaled_walltime(MAKE_VG_INDEXES_1CORE_SECS_PER_GB,
                                                                                             sum(f.size for f in vg_ids)))
            out_dicts.append(unchopped_gfa_merge_job.rv())                
            

        # optional xg
        if workflow_phase in options.xg:
            xg_job = prev_job.addFollowOnJobFn(make_xg, config, options.outName, current_out_dict,
                                               tag=workflow_phase + '.',
                                               cores=options.indexCores,
                                               disk = sum(f.size for f in vg_ids) * 10,
                                               memory=index_mem,
                                               walltime=scaled_walltime(MAKE_XG_SECS_PER_GB,
                                                                        sum(f.size for f in vg_ids),
                                                                        io_multiple=1))
            out_dicts.append(xg_job.rv())

        # optional vcf
        if workflow_phase in options.vcf:
            for vcf_ref in options.vcfReference:
                vcf_job = gfa_root_job.addFollowOnJobFn(make_vcf, config, options, workflow_phase,
                                                        vg_ids, vcf_ref, phase_vg_ids,
                                                        ref_fasta_job.rv() if ref_fasta_job else None, walltime=cactus_walltime())
                if ref_fasta_job:
                    ref_fasta_job.addFollowOn(vcf_job)
                out_dicts.append(vcf_job.rv())

                if options.vcfL is not None:
                    # --vcfL adds a clustered VCF alongside the ones above (see make_vcf)
                    l_job = gfa_root_job.addFollowOnJobFn(make_vcf, config, options, workflow_phase,
                                                          vg_ids, vcf_ref, phase_vg_ids,
                                                          ref_fasta_job.rv() if ref_fasta_job else None,
                                                          decon_L=options.vcfL, walltime=cactus_walltime())
                    if ref_fasta_job:
                        ref_fasta_job.addFollowOn(l_job)
                    out_dicts.append(l_job.rv())

            # and the .gref VCF beside them, of the sites on the gref contigs: deconstructed against the
            # gref paths and left with the fragments' sites, which are all the reference's VCF lacks
            # (see deconstruct).  the lengths of the contigs, which clipping may have cut, come from
            # gref_fai_ids
            if workflow_phase in gref_vcf_types:
                for decon_L in [None] + ([options.vcfL] if options.vcfL is not None else []):
                    gref_vcf_job = gfa_root_job.addFollowOnJobFn(make_vcf, config, options, workflow_phase,
                                                                 vg_ids, gref_sample, phase_vg_ids,
                                                                 gref_fasta_job.rv() if gref_fasta_job else None,
                                                                 vcftag=workflow_phase + '.gref', decon_L=decon_L,
                                                                 contig_fai_ids=gref_fai_ids,
                                                                 gref_fragments=True, walltime=cactus_walltime())
                    if gref_fasta_job:
                        gref_fasta_job.addFollowOn(gref_vcf_job)
                    if gref_fai_root_job:
                        gref_fai_root_job.addFollowOn(gref_vcf_job)
                    out_dicts.append(gref_vcf_job.rv())

        # optional giraffe
        giraffe_job = None
        if workflow_phase in options.giraffe + options.lrGiraffe:
            # this job only reads the snarls file's size, and runs the indexing as a child with the
            # memory it calls for (see index_job_memory).  vg minimizer's memory tracks the graph's
            # sequence, not the panel: 73.6Gi on a 6-genome GRCh38 graph and 79.5Gi on all of
            # HPRC, where index_mem is 30.6Gi and 760Gi.  so 3x index_mem, capped at 128Gi
            giraffe_job = gfa_merge_job.addFollowOnJobFn(make_giraffe_indexes, options, config, current_out_dict,
                                                         short_read=workflow_phase in options.giraffe,
                                                         long_read=workflow_phase in options.lrGiraffe,
                                                         tag=workflow_phase + '.',
                                                         sizing=dict(index_mem=index_mem, index_mem_factor=3,
                                                                     disk=sum(f.size for f in vg_ids) * 16,
                                                                     walltime=scaled_walltime(MAKE_GIRAFFE_INDEXES_SECS_PER_GB,
                                                                                              sum(f.size for f in vg_ids),
                                                                                              io_multiple=0.5)),
                                                         walltime=cactus_walltime())
            out_dicts.append(giraffe_job.rv())
            
        # optional haplo index
        if workflow_phase in options.haplo:
            prec_job = giraffe_job if giraffe_job else gfa_merge_job
            # sized like the giraffe job above.  vg haplotypes saturates like vg minimizer: 31.8Gi on
            # a 6-genome GRCh38 graph and 73.8Gi on all of HPRC, so 1.5x index_mem, capped at 128Gi
            # (that was a clip graph: on a big full graph it needs more than vg index -j does, see
            # HAPLO_INDEX_MEMORY_PER_SNARLS_BYTE)
            haplo_job = prec_job.addFollowOnJobFn(make_haplo_index, options, config, current_out_dict,
                                                  giraffe_job.rv() if giraffe_job else None,
                                                  tag=workflow_phase + '.',
                                                  sizing=dict(index_mem=index_mem, index_mem_factor=1.5,
                                                              per_snarls_byte=HAPLO_INDEX_MEMORY_PER_SNARLS_BYTE[workflow_phase],
                                                              disk=sum(f.size for f in vg_ids) * 16,
                                                              walltime=scaled_walltime(MAKE_HAPLO_INDEX_SECS_PER_GB[workflow_phase],
                                                                                       sum(f.size for f in vg_ids),
                                                                                       io_multiple=0.5)),
                                                  walltime=cactus_walltime())
            out_dicts.append(haplo_job.rv())

        # optional full-genome odgi
        if workflow_phase in options.odgi:
            odgi_job = gfa_root_job.addChildJobFn(odgi_squeeze, config, options.vg, og_chrom_ids[workflow_phase]['og'],
                                                  tag=workflow_phase + '.', disk=sum(f.size for f in vg_ids) *4,
                                                  memory=index_mem, cores=options.indexCores,
                                                  walltime=scaled_walltime(ODGI_SQUEEZE_SECS_PER_GB,
                                                                           sum(f.size for f in vg_ids)))
            out_dicts.append(odgi_job.rv())                                                  

        # optional viz
        other_contig = getOptionalAttrib(findRequiredNode(config.xmlRoot, "graphmap_split"), "otherContigName", typeFn=str, default="chrOther")
        if workflow_phase in options.viz + options.draw:
            do_viz = workflow_phase in options.viz
            do_draw = workflow_phase in options.draw
            for vg_path, input_vg_id, og_id in zip(options.vg, vg_ids, og_chrom_ids[workflow_phase]['og']):
                # chrOther can contain tons of components, not sure if it ever makes sense to try to visualize
                if not os.path.basename(vg_path).startswith(other_contig + '.'):
                    viz_job = gfa_root_job.addChildJobFn(make_odgi_viz, config, options, vg_path, og_id, tag=workflow_phase,
                                                         viz=do_viz, draw=do_draw,                                                     
                                                         cores=options.indexCores, disk = input_vg_id.size * 10,
                                                         memory=min(max(og_min_size, input_vg_id.size * 32), max_mem),
                                                         walltime=scaled_walltime(ODGI_DRAW_SECS_PER_GB if do_draw
                                                                                  else ODGI_VIZ_SECS_PER_GB,
                                                                                  input_vg_id.size))
                else:
                    viz_job = None
                if do_viz:
                    og_chrom_ids[workflow_phase]['viz'].append(viz_job.rv(0) if viz_job else None)
                if do_draw:
                    og_chrom_ids[workflow_phase]['draw'].append(viz_job.rv(1) if viz_job else None)

        # optional snarl stats table
        if workflow_phase in options.snarlStats:
            snarl_stats_ids = []
            for vg_path, vg_id, input_vg_id in zip(options.vg, phase_vg_ids, vg_ids):
                # one core: vg stats -R kept one busy in each of the 494 of these run on our cluster
                # since 2026-11-01, which asked for 32 or 64
                snarl_stats_job = gfa_root_job.addChildJobFn(snarl_stats, options, config, vg_path, vg_id,
                                                             disk=input_vg_id.size * 2,
                                                             memory=cactus_clamp_memory(min(vg_memory(input_vg_id.size, SNARL_STATS_MEMORY), max_mem)),
                                                             cores=1,
                                                             walltime=scaled_walltime(SNARL_STATS_SECS_PER_GB,
                                                                                      input_vg_id.size))
                snarl_stats_ids.append(snarl_stats_job.rv())

            snarl_stats_merge_job = gfa_root_job.addFollowOnJobFn(merge_snarl_stats, options.vg, snarl_stats_ids,
                                                                  tag=workflow_phase + '.',
                                                                  disk=sum(f.size for f in vg_ids) * 2,
                                                                  walltime=scaled_walltime(MERGE_CHROM_TSV_SECS_PER_GB,
                                                                                           sum(f.size for f in vg_ids),
                                                                                           io_multiple=0.1))
            out_dicts.append(snarl_stats_merge_job.rv())

        # collect this phase's merged GFA; a single combined panacus report is built after the loop
        if workflow_phase in options.panacus:
            panacus_phase_dicts[workflow_phase] = current_out_dict
            panacus_merge_jobs.append(gfa_merge_job)

    # one combined panacus report covering every requested graph type (each a distinct !Gfa section).
    # run_panacus consumes every phase's merged GFA, so it must be a follow-on of *all* their merge
    # jobs: Toil promises do not by themselves create scheduling edges (a promise only resolves once
    # its producing job has structurally run before the consumer), so the merge jobs must be real
    # predecessors here -- otherwise run_panacus can start early and hit an unfulfilled promise.
    if panacus_phase_dicts:
        panacus_job = Job.wrapJobFn(run_panacus, options, config, panacus_phase_dicts,
                                    cores=options.indexCores,
                                    disk=sum(f.size for f in vg_ids) * 6 * len(panacus_phase_dicts),
                                    memory=index_mem,
                                    # every phase is a full decompress-and-scan of its own merged GFA
                                    walltime=scaled_walltime(PANACUS_SECS_PER_GB * len(panacus_phase_dicts),
                                                             sum(f.size for f in vg_ids),
                                                             io_multiple=0.5 * len(panacus_phase_dicts)))
        for merge_job in panacus_merge_jobs:
            merge_job.addFollowOn(panacus_job)
        out_dicts.append(panacus_job.rv())

    # the gref segment table: where each fragment of the cover came from
    if gref_out:
        gref_segs_merge_job = gref_root_job.addFollowOnJobFn(merge_gref_segs, options.vg, gref_out['segs'],
                                                            disk=sum(f.size for f in vg_ids),
                                                            walltime=scaled_walltime(MERGE_CHROM_TSV_SECS_PER_GB,
                                                                                     sum(f.size for f in vg_ids),
                                                                                     io_multiple=0.1))
        out_dicts.append(gref_segs_merge_job.rv())

    # All of the exclusion work hangs off one barrier, and that barrier is a descendant of
    # root_job -- which is a child of `job`.  That placement is load-bearing: export_join_data is
    # invoked from a follow-on of `job` (cactus_pangenome.py), and a job's follow-ons only run once
    # its entire child subtree is done.  Hanging this off `job` directly instead would make the two
    # siblings in the same phase, and the export would deserialise an unresolved promise and fail.
    exclusion_ids = None
    if do_exclusions and workflow_phases:
        deepest_root_job = workflow_phases[-1][2]
        excl_root_job = Job(walltime=cactus_walltime())
        deepest_root_job.addFollowOn(excl_root_job)

        exclusion_coverage = {}
        for workflow_phase, phase_vg_ids, _phase_root_job in workflow_phases:
            phase_coverage = []
            assert len(options.vg) == len(phase_vg_ids)
            for vg_path, phase_vg_id, input_vg_id in zip(options.vg, phase_vg_ids, vg_ids):
                chrom_name = os.path.splitext(os.path.basename(vg_path))[0]
                cov_job = excl_root_job.addChildJobFn(
                    path_coverage_job, config, vg_path, phase_vg_id, chrom_name, workflow_phase,
                    disk=input_vg_id.size * 3,
                    memory=cactus_clamp_memory(min(max(2**31, vg_memory(input_vg_id.size, PATH_COVERAGE_MEMORY)), max_mem)),
                    walltime=scaled_walltime(PATH_COVERAGE_SECS_PER_GB, input_vg_id.size))
                phase_coverage.append((cov_job.rv(0), cov_job.rv(1), cov_job.rv(2), cov_job.rv(3)))
            exclusion_coverage[workflow_phase] = phase_coverage

        # the reference is never clipped, so its exclusions can't be measured by absence.  They're
        # inferred instead as runs with no other assembly aligned -- on the clip graph, or the full
        # graph when there is no clip phase (bypass never gets here, so full is always first).
        # Never on the filter graph, even when it is the deepest: the filter phase removes rare
        # alleles by design, so reference covered only by rare alleles reads as unaligned there.
        # On evolverPrimates, where nearly every simulated variant is private to one genome, the d2
        # graph put 98.8% of the reference in gaps and raised the WARNING; the clip graph has no
        # gap at all.  On the yeast test the two agree to within 154bp.
        refgap_phase, refgap_vg_ids, _ = next((p for p in workflow_phases if p[0] == 'clip'),
                                              workflow_phases[0])
        ref_gap_min = getOptionalAttrib(findRequiredNode(config.xmlRoot, "graphmap_join"),
                                        "refGapMinLength", typeFn=int, default=10000)
        if ref_gap_min > 0 and options.reference:
            ref_event = options.referenceEvents[0]
            gap_ids = []
            for vg_path, phase_vg_id, input_vg_id in zip(options.vg, refgap_vg_ids, vg_ids):
                chrom_name = os.path.splitext(os.path.basename(vg_path))[0]
                gap_job = excl_root_job.addChildJobFn(
                    ref_gaps_job, config, options, vg_path, phase_vg_id, chrom_name, ref_event,
                    refgap_phase == 'full', drop_gref=refgap_phase in gref_types,
                    disk=input_vg_id.size * 4,
                    # `vg depth -m0` walks the reference at ~53 bytes per base, plus the rest of
                    # the graph on top.  the second term is noise at 6 genomes (which is why this
                    # was flat 16Gi) but not at panel scale: on 460 HPRC haplotypes everything from
                    # chr17 up blew through 16Gi and chr1 peaked at 52.4Gi.  net of the walk those
                    # 24 peaks are 1.16x-1.34x the input file size, and 16Gi covers the walk to a
                    # 324Mbp reference contig.  the multiple is 3x (REF_GAPS_MEMORY): on the
                    # GRCh38 eval graph the rest reached 1.65x (chr2, 61.6Gi of a 29.6GiB vg, which
                    # 1.75x covered by only 10%) and 1.9x (chrX, 28Gi of 10.3GiB), and as the walk
                    # does not grow with the haplotypes, the multiple alone has to cover the rest
                    # at 2,000 of them.  a longer contig still gets there through --doubleMem
                    memory=cactus_clamp_memory(min(vg_memory(input_vg_id.size, REF_GAPS_MEMORY), max_mem)),
                    walltime=scaled_walltime(REF_GAPS_SECS_PER_GB, input_vg_id.size))
                gap_ids.append(gap_job.rv())
            exclusion_refgap_ids[ref_event] = gap_ids

        chrom_names = [os.path.splitext(os.path.basename(p))[0] for p in options.vg]
        # this job streams one chromosome at a time, so its peak memory tracks the largest
        # chromosome rather than the whole panel.  the frequency filter can still fragment a
        # chromosome into ~10^3 intervals per Mbp of reference, so the memory comes from the coverage
        # tables themselves, once they exist (see compute_exclusions_sizing_job)
        exclusion_job = excl_root_job.addFollowOnJobFn(
            compute_exclusions_sizing_job, config, options, exclusion_coverage, contig_sizes_id,
            split_log_id, exclusion_refgap_ids, chrom_names, max_mem,
            sum(f.size for f in vg_ids) * 2,
            scaled_walltime(COMPUTE_EXCLUSIONS_SECS_PER_GB, sum(f.size for f in vg_ids), io_multiple=0.25),
            walltime=cactus_walltime())
        exclusion_ids = exclusion_job.rv()

    return (output_full_vg_ids, clip_vg_ids, clipped_stats, filter_vg_ids, out_dicts, og_chrom_ids,
            exclusion_ids, full_vg_empty)

def clip_vg(job, options, config, vg_path, vg_id, phase, gfa_id=None, gfa_realigned=False, keep_realigned=False,
            gref_sample=None):
    """ run clip-vg.  in the full phase, gfa_id is the graph --pgrealign or --centrolign made of vg_id,
    which is used in its place (None for a graph that was left as it is), gfa_realigned says whether
    it was changed, and keep_realigned whether its paths are to be checked (pgrealign_verify)

    returns the clipped graph, the stats (clip phase only, otherwise None) and, for pgrealign_verify to
    check against vg_id, the realigned graph as a vg, its affixes collapsed (None unless gfa_realigned and
    keep_realigned; vg_id is then left for pgrealign_verify to delete).  gref_sample, in the
    clip phase, says vg_id has the graph reference paths of that sample (see compute_gref_paths).
    clip-vg and vg clip cut them down as they go without letting them decide anything, so the graph
    comes out as it would have without them, plus what is left of them.  they, and any other gref
    sample vg made (see make_vg_indexes), are kept out of the path stats, which are of the input
    genomes
    """
    assert phase in ['full', 'clip']
    assert not gref_sample or phase == 'clip'
    
    work_dir = job.fileStore.getLocalTempDir()
    vg_path = os.path.join(work_dir, os.path.basename(vg_path))
    job.fileStore.readGlobalFile(vg_id, vg_path)

    clipped_path = vg_path + '.clip'

    # everything below selects on --reference[0], so if it has no path here the graph quietly empties
    # out and some tool several steps later fails on the empty stream with an error that names
    # neither the reference nor this file.  say it plainly instead
    if options.reference:
        graph_samples = sorted(set(p.split('#')[0] for p in
                                   cactus_call(parameters=['vg', 'paths', '-x', vg_path, '-L'],
                                               check_output=True).split('\n') if p.strip()))
        if options.reference[0] not in graph_samples:
            raise RuntimeError(
                'reference sample "{}" has no path in {}. The samples in that graph are: {}. '
                'Check --reference against the graph: it must name a sample that is actually present, '
                'and for a per-chromosome run it must be present in this chromosome.'.format(
                    options.reference[0], os.path.basename(vg_path), ', '.join(graph_samples)))

    # the gref paths go through clip-vg and then vg clip, which both have to carry them
    if gref_sample:
        require_gref_clipping('clip-vg')
        require_gref_clipping('vg clip')

    join_xml_node = findRequiredNode(config.xmlRoot, "graphmap_join")
    graph_event = getOptionalAttrib(findRequiredNode(config.xmlRoot, "graphmap"), "assemblyName", default="_MINIGRAPH_")

    # optional affix collapse -- only happens in full.  gfa_id, from pgrealign_replace or centrolign_replace,
    # is the graph realigned and already in GFA, which takes the place of the vg here whether or not
    # affixes are collapsed
    affixes = affix_tool(config) if phase == 'full' else None
    realigned_vg_id = None
    assert not gfa_id or phase == 'full'
    if affixes or gfa_id:
        normalized_path = vg_path + ('.affixed' if affixes else '.realigned')
        gfa_in_path = vg_path + '.gfa'
        if gfa_id:
            job.fileStore.readGlobalFile(gfa_id, gfa_in_path)
        if affixes == 'gfaffix':
            # the GFA round trip: GFAffix reads and writes GFA, and doesn't unchop, so vg does that after
            gfa_out_path = normalized_path + '.gfa'
            if not gfa_id:
                cactus_call(parameters=['vg', 'convert', '-f', vg_path], outfile=gfa_in_path, job_memory=job.memory)
            # GFAffix supports W-lines as reference paths since v0.2.0
            fix_cmd = ['gfaffix', gfa_in_path, '--output_refined', gfa_out_path, '--check_transformation', '--threads', str(job.cores)]
            if options.reference:
                # a regex, matched anywhere in the path name, and a sample name can have a '.' in it
                fix_cmd += ['--dont_collapse', '^' + options.reference[0].replace('.', '[.]') + '#']
            cactus_call(parameters=fix_cmd, job_memory=job.memory)
            conv_cmd = [['vg', 'convert', '-g', '-p', gfa_out_path], ['vg', 'mod', '-u', '-']]
        else:
            # vg mod collapses the affixes on the graph in memory, then unchops.  -z (a path name prefix)
            # leaves the reference's nodes as they are: none is divided, merged into another or renumbered
            mod_cmd = ['vg', 'mod']
            if affixes:
                mod_cmd += ['--collapse-affixes']
                if options.reference:
                    mod_cmd += ['-z', options.reference[0] + '#']
            mod_cmd += ['-u']
            if gfa_id:
                conv_cmd = [['vg', 'convert', '-g', '-p', gfa_in_path], mod_cmd + ['-']]
            else:
                conv_cmd = mod_cmd + [vg_path]
        cactus_call(parameters=conv_cmd, outfile=normalized_path, job_memory=job.memory)
        if gfa_realigned and keep_realigned:
            realigned_vg_id = job.fileStore.writeGlobalFile(normalized_path)
        vg_path = normalized_path

    # run clip-vg no matter what, but we don't actually remove anything in full
    cmd = []
    clip_vg_cmd = ['clip-vg', vg_path, '-f']

    # don't clip the (first) reference, also enforces it's in forward orientation (for rGFA)
    clip_vg_cmd += ['-e', options.reference[0]]

    # our vg file has minigraph sequences -- we'll filter them out, along with any nodes
    # that don't appear in a non-minigraph path
    clip_vg_cmd += ['-d', graph_event]
    if phase == 'full':
        # but... in the full graph we'll leave the minigraph path fragments that are aligned to anything else in the vg's
        # since we'll need them to run the actual clipping
        clip_vg_cmd += ['-L']
        # forwardize nodes no path visits forward.  clip-vg flips each such node in place: it keeps
        # its id but is stored reverse complemented, which is only safe here, since every later
        # phase starts from the graph this one writes.  the clip phase must never pass -F -- a node
        # has to mean the same thing (id and stored strand) in the full, clip and filter graphs, so
        # clipping may drop a node but never change one
        clip_vg_cmd += ['-F']

    if phase == 'clip':
        if options.clip:
            clip_vg_cmd += ['-u', str(options.clip)]
            if getOptionalAttrib(join_xml_node, "clipNonMinigraph", typeFn=bool, default=True):
                clip_vg_cmd += ['-a', graph_event]
            # sever inversions that clipping left with one junction (see the config)
            inversion_min = getOptionalAttrib(join_xml_node, "clipInversionMin", typeFn=int, default=0)
            if inversion_min > 0:
                clip_vg_cmd += ['-I', str(inversion_min)]
            # trim the tangled fringe left where an aligner extended anchors into a repeat
            flank = getOptionalAttrib(join_xml_node, "clipFlank", typeFn=int, default=0)
            if flank > 0:
                clip_vg_cmd += ['-k', str(flank),
                                '-T', str(getOptionalAttrib(join_xml_node, "clipFlankThreshold",
                                                            typeFn=float, default=-1.0))]

    # disable reference cycle check if desiired
    if getOptionalAttrib(findRequiredNode(config.xmlRoot, "graphmap"), "collapse", typeFn=str, default="none") in ["all", "reference"]:
        clip_vg_cmd += ['-c']

    cmd.append(clip_vg_cmd)

    # enforce chopping
    max_node_len = getOptionalAttrib(join_xml_node, "maxNodeLength", typeFn=int, default=-1)
    if phase == 'full':
        if max_node_len > 0:
            cmd.append(['vg', 'mod', '-X', str(max_node_len), '-'])
    
    if options.reference:
        if phase == 'full' and getOptionalAttrib(join_xml_node, "pathNormalize", typeFn=bool, default=True):
            # run path normalization (important to do before vg clip -d1)
            # if node-chopping isn't enabled, we take the time to mod before/after since path normalization requires chopping
            if max_node_len <= 0 or max_node_len > 1024:
                cmd.append(['vg', 'mod', '-X', '1024', '-'])
            norm_command = ['vg', 'paths', '-x', '-', '-n', '-Q', options.reference[0], '-t', str(job.cores)]
            cmd.append(norm_command)
            if max_node_len <= 0 or max_node_len > 1024:
                cmd.append(['vg', 'mod', '-u', '-'])
                if max_node_len > 1024:
                    cmd.append(['vg', 'mod', '-X', str(max_node_len), '-'])
            
        # GFAffix can leave uncovered nodes with --dont_collapse (affixTool="gfaffix").  We filter out here so they dont cause trouble later
        # Also: any kind of clipping or path dropping can leave uncovered edges, so we remove them with vg clip        
        clip_cmd = ['vg', 'clip', '-d', '1', '-', '-P', options.reference[0]]
        cmd.append(clip_cmd)
        remove_stubs = phase == 'clip' and getOptionalAttrib(join_xml_node, "removeStubs", typeFn=bool, default=True)
        if remove_stubs:
            # todo: could save a little time by making vg clip smart enough to do two things at once
            stub_cmd = ['vg', 'clip', '-sS', '-', '-P', options.reference[0]]

            # todo: do we want to add the minigraph prefix to keep stubs from minigraph? but I don't think it makes stubs....
            # this also takes off what the full phase's deletion-edge filter (below) left dangling
            cmd.append(stub_cmd)

        if remove_stubs:
            # -S or -s can leave a cycle (a telomeric repeat cut off a reference end, say) as a component of
            # its own, as can an edge the full phase's deletion-edge filter cut, and vg haplotypes rejects
            # those. -d drops every component with no reference path. only the first reference counts, so a
            # component that carries just another reference goes too
            cmd.append(['vg', 'clip', '-d', '1', '-', '-P', options.reference[0]])

        # vg haplotypes needs the reference paths to end in tips: the distance index for --haplo roots
        # its snarl tree on reference[0]'s ends, and an end that lies on a cycle makes a top-level chain
        # that loops.  -S cuts the edges off the outer sides of the end nodes, and -k keeps every node:
        # a piece hanging off an end stays attached to it (a dead end with no tip gets one cut in), so the
        # full graph loses a few edges but no sequence, and no node is cut off from the reference.  it goes
        # after -d 1, which could otherwise remove a node that a kept piece hangs from
        if phase == 'full' and getOptionalAttrib(join_xml_node, "fullStubbify", typeFn=bool, default=True):
            cmd.append(['vg', 'clip', '-Sk', '-', '-P', options.reference[0]])

    # Deletion-edge filter (--delEdgeFilter, <graphmap_join delEdgeFilter>, off by default): vg clip -D finds
    # the joins, where a path steps between two anchors delEdgeFilter bp or more apart on the first
    # reference, such as the join a misassembled contig makes between two distant parts of a chromosome,
    # which otherwise makes one snarl as big as that span.  It cuts those its support rule picks (by
    # default, joins that a single haplotype makes, with 500 kb or more of their span under no join that
    # 3 or more make), one edge each, and repeats on the cut graph until it picks none.  It never cuts an
    # edge a reference path walks, and --protect-prefix keeps the other references' paths whole too.
    # It runs here, in the full phase, without -m and with no -d 1 after it, so it removes no sequence: a
    # path that used a cut edge is split there into pieces named as subranges, and the exclusion report
    # merges pieces that abut, so it counts nothing as lost.  (A piece of graph that only cut edges joined
    # to the rest stays in the full graph, as a component of its own.)  The clip phase starts from this
    # graph, so its graphs lack the cut edges too, and its -sS and final -d 1 take off what a cut left
    # dangling or on its own.  It used to run in the clip phase, after -sS and with -m minFilterFragment,
    # and the -s after it kept every reference's nodes.  So the clip graph now keeps the pieces next to a
    # cut that are shorter than minFilterFragment, and -D can pick other edges around a junction in the
    # full graph than in the clipped one.  -D is not run again in the clip phase, though clipping can
    # remove joins that supported one it left, so a second run could pick more.
    # It goes after -Sk, which cuts the edges off the outer sides of the reference ends: otherwise sequence
    # joined to the outside of an end looks like it spans to the end of the chromosome, and -D can cut an
    # ordinary insertion's edge instead.  And before vg ids -s, so that the ids are sorted on the graph as
    # it is written, with the edges cut (so they differ from the ids of a graph made without the filter)
    del_edge_filter = getOptionalAttrib(join_xml_node, "delEdgeFilter", typeFn=int, default=0)
    if phase == 'full' and options.reference and del_edge_filter > 0:
        # a reference here is a vg sample, and its paths are SAMPLE#HAP#CONTIG: the '#' keeps a sample whose
        # name only begins with a reference's (GRCh38x for GRCh38) from being protected with it
        protect_opts = []
        for ref in options.reference[1:]:
            protect_opts += ['--protect-prefix', ref + '#']
        cmd.append(['vg', 'clip', '-', '-D', str(del_edge_filter), '-P', options.reference[0]] + protect_opts)

    # and we sort by id on the first go-around
    if phase == 'full':
        cmd.append(['vg', 'ids', '-s', '-'])

    clip_stderr = cactus_call(parameters=cmd, outfile=clipped_path, job_memory=job.memory,
                              returnStdErr=True)

    # worth it
    cactus_call(parameters=['vg', 'validate', clipped_path])

    if phase == 'full':
        if not realigned_vg_id:
            job.fileStore.deleteGlobalFile(vg_id)
        if gfa_id:
            job.fileStore.deleteGlobalFile(gfa_id)

    # keep some stats of the chromosomal vg file:
    # Path Lengths
    if phase == 'clip':
        chr_name = os.path.splitext(os.path.basename(vg_path))[0]
        path_stats_path = vg_path + '.path-stats.tsv'
        path_stats_cmd = [['vg', 'paths', '-E', '-v', clipped_path]]
        if gref_sample:
            # every gref sample: vg names a fragment it cannot trace back to the reference after the
            # sample it came from (see make_vg_indexes)
            path_stats_cmd.append(['awk', 'index($1, "{}") != 1'.format(GREF_SAMPLE_PREFIX)])
        path_stats_cmd.append(['awk', '{{print "{}\t" $0}}'.format(chr_name)])
        cactus_call(parameters=path_stats_cmd, outfile=path_stats_path)
        # Nodes, edges and total length.  vg prints these one per line; transpose to a single row
        # per chromosome so the table can be read as a table
        graph_stats_path = vg_path + '.graph-stats.tsv'
        vg_stats = cactus_call(parameters=['vg', 'stats', '-l', '-z', clipped_path], check_output=True)
        stat_of = {}
        for stat_line in vg_stats.split('\n'):
            toks = stat_line.split()
            if len(toks) == 2:
                stat_of[toks[0]] = toks[1]
        with open(graph_stats_path, 'w') as graph_stats_file:
            graph_stats_file.write('{}\t{}\t{}\t{}\n'.format(
                chr_name, stat_of.get('nodes', 'NA'), stat_of.get('edges', 'NA'),
                stat_of.get('length', 'NA')))
        # sample-stats and contig-stats are written by the exclusion report instead: they need the
        # input contig lengths, which are not available here
        # -T calibrates against each graph, and the threshold it lands on decides how much
        # sequence -k removes.  It is reported on clip-vg's stderr, which cactus_call only surfaces
        # when a command fails, so record it here or it is lost.  The threshold gets its own column
        # because that is the number worth reading down; the whole message is kept beside it so a
        # rewording upstream costs the column rather than the record.
        flank_stats_path = vg_path + '.flank-stats.tsv'
        calib_line, threshold = 'flank trimming not run', 'NA'
        for err_line in (clip_stderr or '').split('\n'):
            if 'Flank calibration' in err_line:
                calib_line = err_line.split(']:', 1)[-1].strip()
                match = re.search(r'using threshold ([0-9.eE+-]+)', calib_line)
                if match:
                    threshold = match.group(1)
                break
        with open(flank_stats_path, 'w') as flank_stats_file:
            flank_stats_file.write('{}\t{}\t{}\n'.format(chr_name, threshold, calib_line))
        # -I (clipInversionMin) likewise says on stderr how many one-sided inversions it found and how
        # many it severed.  Same treatment: the counts get columns, the message rides along
        inversion_stats_path = vg_path + '.inversion-stats.tsv'
        severed, found, severed_line = 'NA', 'NA', 'inversion severing not run'
        for err_line in (clip_stderr or '').split('\n'):
            if 'Severed' in err_line and 'reverse-strand runs' in err_line:
                severed_line = err_line.split(']:', 1)[-1].strip()
                match = re.search(r'Severed (\d+) of (\d+) reverse-strand runs', severed_line)
                if match:
                    severed, found = match.groups()
                break
        with open(inversion_stats_path, 'w') as inversion_stats_file:
            inversion_stats_file.write('{}\t{}\t{}\t{}\n'.format(chr_name, severed, found, severed_line))
        out_stats = { 'path-stats.tsv' : job.fileStore.writeGlobalFile(path_stats_path),
                      'graph-stats.tsv' : job.fileStore.writeGlobalFile(graph_stats_path),
                      'flank-stats.tsv' : job.fileStore.writeGlobalFile(flank_stats_path),
                      'inversion-stats.tsv' : job.fileStore.writeGlobalFile(inversion_stats_path) }
    else:
        out_stats = None
    return job.fileStore.writeGlobalFile(clipped_path), out_stats, realigned_vg_id

def pgrealign_verify(job, vg_path, before_id, after_id, option='--pgrealign'):
    """ check that every path of after_id, the vg clip_vg made from the GFA that pgrealign_replace or
    centrolign_replace (as option says) wrote, then collapsed the affixes of, spells what it did in
    before_id, the vg that cactus-align wrote, and has the same name and metadata, failing the job if
    not.  Checking the two vgs, rather than the GFAs the realigning jobs read and wrote, spares vg parsing
    GFA, and covers the affix collapse and the conversion too.  after_id is None for a graph that was not
    realigned, which leaves nothing to check.  Both files are deleted once they pass """
    if not after_id:
        return
    work_dir = job.fileStore.getLocalTempDir()
    before_path = os.path.join(work_dir, os.path.basename(vg_path))
    after_path = before_path + '.realigned'
    job.fileStore.readGlobalFile(before_id, before_path)
    job.fileStore.readGlobalFile(after_id, after_path)
    report_path = after_path + '.pgrealign-verify.json'
    try:
        cactus_call(parameters=['pgrealign', 'verify', '--before', before_path, '--after', after_path,
                                '-o', report_path], check_output=True, job_memory=job.memory)
    except RuntimeError:
        # pgrealign verify writes its report, then exits 1 when the paths differ
        if not os.path.isfile(report_path):
            raise
        with open(report_path) as report_file:
            report = json.load(report_file)
        raise RuntimeError('{} changed paths of {}: {} missing {}, {} extra {}, {} differing {}, '
                           'metadata identical: {}'.format(
                               option, os.path.basename(before_path), report['paths_missing'],
                               report['paths_missing_names'], report['paths_extra'], report['paths_extra_names'],
                               report['paths_differ'], report['paths_differ_names'], report['metadata_identical']))
    with open(report_path) as report_file:
        report = json.load(report_file)
    RealtimeLogger.info('pgrealign verify {}: {} paths, {} bp, unchanged'.format(
        os.path.basename(before_path), report['paths'], report['bases']))
    job.fileStore.deleteGlobalFile(before_id)
    job.fileStore.deleteGlobalFile(after_id)

def gfa_sequence_length(gfa_path):
    """ the total length of a GFA's nodes, from its S lines, which vg convert -f and pgrealign replace
    both write before any path, so the paths, nearly all of the file, are not read """
    length = 0
    with open(gfa_path) as gfa_file:
        for line in gfa_file:
            if line[0] == 'S':
                length += len(line.split('\t', 3)[2].rstrip('\n'))
            elif line[0] in 'PW':
                break
    return length

def pgrealign_call(job, *args):
    """ run a pgrealign stage, and return the summary it prints, as JSON """
    return json.loads(cactus_call(parameters=['pgrealign'] + [str(a) for a in args],
                                  check_output=True, job_memory=job.memory))

def pgrealign_options(config, name):
    """ the options the config gives a pgrealign stage, as a list """
    opts = getOptionalAttrib(findRequiredNode(config.xmlRoot, "graphmap_join"), name, typeFn=str, default='')
    return opts.split() if opts else []

def pgrealign_realign_reserve(packages_size):
    """ the memory of a pgrealign_realign job that is not its regions': realign's own, which holds every
    package (about 9 times the compressed file, as python objects; extract writes it at gzip level 1,
    which compresses these packages about 3.2 times) and each result as it is made """
    return max(2**31, 9 * packages_size)

def pgrealign_realign_budget(memory, reserve):
    """ the GB that the regions pgrealign realign aligns at once may fill (its --max-memory) in a job of
    this much memory: all but the reserve, less a tenth, as a region's estimate is an upper bound in
    practice, not a guarantee """
    return max(0.0, memory - reserve) * 0.9 / 2**30

def pgrealign_reference_contigs(job, vg_path, ref, label, fasta_path=None):
    """ the contigs that the reference sample ref has as one whole path each in the graph vg_path,
    which are those pgrealign can anchor targets on.  pgrealign names targets by contig alone: the last
    field of <ref>#<haplotype>#<contig>.  a contig the reference has in pieces, or as a subrange, is
    left out, with a warning naming label.  with fasta_path, the reference's sequence is written there
    too (for pgrealign catalog), as one load of the graph does for both """
    ref_paths = defaultdict(list)
    if fasta_path is None:
        for line in cactus_call(parameters=['vg', 'paths', '-M', '-S', ref, '-x', vg_path],
                                check_output=True).split('\n'):
            toks = line.split('\t')
            if len(toks) >= 7 and not line.startswith('#'):
                ref_paths[toks[4]].append(toks[6])
    else:
        cactus_call(parameters=[['vg', 'paths', '-F', '-S', ref, '-x', vg_path],
                                ['sed', '-e', 's/^>[^#]*#[^#]*#/>/']], outfile=fasta_path)
        with open(fasta_path) as ref_fa_file:
            for line in ref_fa_file:
                if line.startswith('>'):
                    # vg spells a subrange in the name, as <contig>[<start>-<end>]
                    name = line[1:].split()[0]
                    ref_paths[name.split('[')[0]].append(name[name.find('['):] if '[' in name else 'NO_SUBRANGE')
    contigs = sorted(c for c, subranges in ref_paths.items() if subranges == ['NO_SUBRANGE'])
    if len(contigs) < len(ref_paths):
        RealtimeLogger.warning('{}: leaving {} of {} as it is, as {} is not one whole path there'.format(
            label, ', '.join(sorted(set(ref_paths) - set(contigs))), os.path.basename(vg_path), ref))
    return contigs

def read_target_bed(path):
    """ the intervals of a BED of targets (gzipped if named .gz), in file order, as [(chrom, start, end,
    id, score)], with the ids pgrealign gives them (its catalog.read_catalog): a line's name, when no other
    line has it; otherwise <name>_<chrom>_<start>, or R_<chrom>_<start> for a line with no name, with _2,
    _3, ... appended where that would repeat an id already given.  score is the line's fifth column, or
    None when that is not a number """
    rows = []
    with (gzip.open(path, 'rt') if path.endswith('.gz') else open(path)) as bed_file:
        for line in bed_file:
            if not line.strip() or line.startswith(('#', 'track', 'browser')):
                continue
            toks = line.rstrip('\r\n').split('\t')
            name = toks[3] if len(toks) > 3 and toks[3] not in ('', '.') else None
            try:
                score = float(toks[4])
            except (IndexError, ValueError):
                score = None
            # nan and the infinities are not scores to order by
            rows.append((toks[0], int(toks[1]), int(toks[2]), name,
                         score if score is not None and abs(score) < float('inf') else None))
    names = Counter(name for _, _, _, name, _ in rows if name is not None)
    given = set(name for name, count in names.items() if count == 1)
    targets = []
    for chrom, start, end, name, score in rows:
        if name is not None and names[name] == 1:
            targets.append((chrom, start, end, name, score))
            continue
        base = '{}_{}_{}'.format(name or 'R', chrom, start)
        target_id, k = base, 1
        while target_id in given:
            k += 1
            target_id = '{}_{}'.format(base, k)
        given.add(target_id)
        targets.append((chrom, start, end, target_id, score))
    return targets

def write_target_bed(targets, path):
    """ write [(chrom, start, end, id, score)] to the BED path, in order, each line named by its id, with
    its score as a fifth column unless that is None """
    with open(path, 'w') as bed_file:
        for chrom, start, end, target_id, score in targets:
            toks = [chrom, str(start), str(end), target_id]
            if score is not None:
                # in full, so that it reads back as the same number
                toks.append(str(int(score)) if float(score).is_integer() else repr(float(score)))
            bed_file.write('\t'.join(toks) + '\n')

def read_region_rows(path):
    """ the rows of a pgrealign regions.tsv(.gz), as {column: value} """
    with (gzip.open(path, 'rt') if path.endswith('.gz') else open(path)) as regions_file:
        header = None
        for line in regions_file:
            toks = line.rstrip('\n').split('\t')
            if line.startswith('#'):
                header = [toks[0][1:]] + toks[1:]
            elif line.strip():
                yield dict(zip(header, toks))

# regions_one_target_each: pgrealign regions merges the regions of targets whose anchors overlap, or that a
# walk goes straight between (one walk is enough), and anchors them again as one.  for centrolign that is
# never what is wanted: extract then cuts each haplotype down to the span from its first target to its last,
# so centrolign aligns everything between them, and a merged region that cannot be anchored again within
# --max-span is too_long, which loses every target in it.  on oct9's chr21, pgrealign targets finds a
# beta-satellite and an HSat1A array on the p-arm as well as the active array; regions merged the three into
# one region from 0.47 to 11.31 Mb, over --max-span (10 Mb), so nothing was realigned, where the active
# array alone anchors in 499 kb.  chr22's six arrays other than its active one merged the same way, into
# one region of 10.48 Mb.
# which of them is realigned goes by score, which for the arrays pgrealign targets finds is the haplotype
# sequence that goes around the array (centrolign_arrays).  the rule before, to leave out the target whose
# own region held the most reference beyond it, kept 36 of the 62 arrays found in oct9, but left out the
# active arrays of chr5, chr15 and chr22 for arrays of 247-312 kb next to them, as an active array's
# anchors are rarely close to it, and chose between chr3's on 10 bp (454 against 444).  by score, 36 are
# kept too, with an active array among them on each of the eight chromosomes where arrays would share a
# region.  neither the length nor the share of haplotypes that go around (pgrealign targets' score) does that:
# both keep chr21's HSat1A array (836 kb, 0.96) over its active one (488 kb, 0.87), which by haplotype
# sequence is the larger (582 Mb against 360 Mb)
def regions_one_target_each(regions_call, targets_path, contig, work_dir, out_path):
    """ pgrealign regions for the targets of the BED targets_path on contig, as regions_call(bed_path,
    out_path) makes them, but with no region holding more than one target.  when some region would hold
    several, the targets are taken one at a time, the highest score first (the longest first, if a target
    of the contig has no score; between equals the longer, then the earlier in the BED), and a target is
    left out when it would share a region with those taken before it.  returns the summary of the regions
    made, with every target of the contig in its count, and the ones left out under left_out ([id, why])
    and in its status counts (as left_out) """
    targets = [t for t in read_target_bed(targets_path) if t[0] == contig]
    def shared_targets(regions_path):
        return [row['targets'].split(',') for row in read_region_rows(regions_path) if ',' in row['targets']]

    bed_path = os.path.join(work_dir, '{}.targets.bed'.format(contig))
    write_target_bed(targets, bed_path)
    result = regions_call(bed_path, out_path)
    left_out = []
    if shared_targets(out_path):
        scored = all(t[4] is not None for t in targets)
        kept = []       # indexes into targets, in BED order
        for i in sorted(range(len(targets)), key=lambda i: (-targets[i][4] if scored else 0,
                                                            targets[i][1] - targets[i][2], i)):
            taken = sorted(kept + [i])
            taken_bed_path = os.path.join(work_dir, '{}.targets{}.bed'.format(contig, i))
            taken_out_path = os.path.join(work_dir, '{}.targets{}.regions.tsv.gz'.format(contig, i))
            write_target_bed([targets[k] for k in taken], taken_bed_path)
            taken_result = regions_call(taken_bed_path, taken_out_path)
            # those taken before share no region, so a region with several targets has this one
            shared = set(target_id for ids in shared_targets(taken_out_path) for target_id in ids)
            if shared:
                left_out.append([targets[i][3], 'would share a region with {}'.format(
                    ','.join(targets[k][3] for k in kept if targets[k][3] in shared))])
            else:
                kept, result = taken, taken_result
                shutil.copyfile(taken_out_path, out_path)
    result['targets'] = len(targets)
    if left_out:
        result['left_out'] = left_out
        result['status']['left_out'] = len(left_out)
        RealtimeLogger.info('centrolign {}: left out {} so that no region holds two targets: {}'.format(
            contig, len(left_out), '; '.join('{} ({})'.format(*l) for l in left_out)))
    return result

def pgrealign_regions_extract(job, vg_path, gfa_path, ref, contigs, targets_path, work_dir, report_dir, summary,
                              regions_opts, extract_opts, one_target_per_region=False):
    """ anchor the targets of targets_path on each of contigs (pgrealign prepare and regions, on one
    snarl decomposition of the graph vg_path), into report_dir/regions.tsv.gz, then extract the
    haplotypes of the regions that anchored (pgrealign extract) from gfa_path, the same graph as GFA,
    into report_dir/extract, which is returned.  summary gets each contig's regions summary and the
    extract summary.  with one_target_per_region, no region holds two targets (regions_one_target_each) """
    threads = str(job.cores)
    # one snarl decomposition of the whole graph serves every contig: prepare skips the snarls it
    # finds already made, and writes the reference path's positions beside them
    snarls_path = os.path.join(work_dir, os.path.splitext(os.path.basename(vg_path))[0] + '.snarls.pb')
    cactus_call(parameters=['vg', 'snarls', '-T', '-P', ref + '#', '-t', threads, vg_path],
                outfile=snarls_path, job_memory=job.memory)
    prep_dir = os.path.join(work_dir, 'prepare')
    os.makedirs(prep_dir)
    summary['regions'] = {}
    regions_path = os.path.join(report_dir, 'regions.tsv.gz')
    with gzip.open(regions_path, 'wt') as regions_file:
        for i, contig in enumerate(contigs):
            # (prepare prints the paths it writes, but as a container sees them in docker mode)
            contig_snarls_path = os.path.join(prep_dir, contig + '.snarls.pb')
            os.link(snarls_path, contig_snarls_path)
            pgrealign_call(job, 'prepare', '--graph', gfa_path, '--contig', contig, '--ref-sample', ref,
                           '-o', prep_dir, '-t', threads)
            contig_regions_path = os.path.join(prep_dir, contig + '.regions.tsv.gz')
            # (the graph is read only to anchor on the nodes few haplotypes go around, --max-bypass)
            def regions_call(bed_path, out_path, contig=contig, contig_snarls_path=contig_snarls_path):
                return pgrealign_call(job, 'regions', '--targets', bed_path, '--contig', contig,
                                      '--snarls', contig_snarls_path,
                                      '--ref', os.path.join(prep_dir, contig + '.ref.tsv.gz'),
                                      '--graph', gfa_path, '--ref-sample', ref, '-t', threads,
                                      '-o', out_path, *regions_opts)
            if one_target_per_region:
                summary['regions'][contig] = regions_one_target_each(regions_call, targets_path, contig, prep_dir,
                                                                     contig_regions_path)
            else:
                summary['regions'][contig] = regions_call(targets_path, contig_regions_path)
            # one table for the graph: the first contig's header, then every contig's rows
            with gzip.open(contig_regions_path, 'rt') as contig_regions_file:
                for line in contig_regions_file:
                    if i == 0 or not line.startswith('#'):
                        regions_file.write(line)

    extract_dir = os.path.join(report_dir, 'extract')
    if any(r['status'].get('ok') for r in summary['regions'].values()):
        # (the reference indexes in prep_dir are read only with --exit-edges)
        summary['extract'] = pgrealign_call(job, 'extract', '--graph', gfa_path, '--regions', regions_path,
                                            '-o', extract_dir, '--ref-sample', ref, '-t', threads,
                                            '--ref-dir', prep_dir, *extract_opts)
    return extract_dir

def bed_without_overlaps(bed_path, exclude_path, out_path, pad=0):
    """ copy the intervals of bed_path (a BED or a pgrealign catalogue, gzipped if named .gz) that
    overlap no interval of the BED exclude_path, each of those taken pad bp wider on either side, to
    out_path, with the lines that are not intervals, as a catalogue's header is.  returns the number of
    intervals left out """
    def open_bed(path, mode='rt'):
        return gzip.open(path, mode) if path.endswith('.gz') else open(path, mode[0])
    def interval(line):
        toks = line.split('\t')
        if line.startswith(('#', 'track', 'browser')) or len(toks) < 3:
            return None
        return toks[0], int(toks[1]), int(toks[2])
    exclude = defaultdict(list)
    with open_bed(exclude_path) as exclude_file:
        for line in exclude_file:
            if interval(line):
                contig, start, end = interval(line)
                exclude[contig].append((start - pad, end + pad))
    left_out = 0
    with open_bed(bed_path) as bed_file, open_bed(out_path, 'wt') as out_file:
        for line in bed_file:
            if interval(line):
                contig, start, end = interval(line)
                if any(start < e and s < end for s, e in exclude[contig]):
                    left_out += 1
                    continue
            out_file.write(line)
    return left_out

def pgrealign_vg(job, options, config, vg_path, vg_id, targets_id=None, max_mem=None, exclude_id=None):
    """ realign one chromosome graph with pgrealign, ahead of the full phase: the tandem repeats that
    pgrealign catalog finds on each of its reference paths, or the intervals of targets_id (the
    --pgrealign TARGETS BED), but none that overlaps an interval of exclude_id (the --centrolign TARGETS
    BED, which centrolign_vg realigns after these jobs), or lies within centrolignTrimMargin of one.
    returns the graph as GFA, realigned, for clip_vg or centrolign_vg to use in place of the
    vg, or None if no region was replaced; the stats: this chromosome's row of pgrealign-stats.tsv and
    an archive of pgrealign's reports; and whether any region was replaced, for clip_vg to check the
    paths only then.  a graph pgrealign cannot work on, such as an unplaced bin with no reference path,
    is left as it is.

    this is the first of three jobs: it runs every stage up to extract, which need few cores and little
    memory, then plans the realignment, which says what pgrealign_realign needs, and starts that job
    with it, and pgrealign_replace after it, whose results it returns """
    in_vg_path = vg_path
    work_dir = job.fileStore.getLocalTempDir()
    vg_path = os.path.join(work_dir, os.path.basename(vg_path))
    job.fileStore.readGlobalFile(vg_id, vg_path)
    chrom = os.path.splitext(os.path.basename(vg_path))[0]
    ref = options.reference[0]
    threads = str(job.cores)

    # everything under report_dir goes in the archive, except the two tables only replace reads
    report_dir = os.path.join(work_dir, chrom + '.pgrealign')
    os.makedirs(report_dir)
    summary = {'chrom': chrom}

    # pgrealign streams the graph as GFA
    gfa_path = os.path.join(work_dir, chrom + '.gfa')
    cactus_call(parameters=['vg', 'convert', '-f', '-t', threads, vg_path], outfile=gfa_path,
                job_memory=job.memory)

    # pgrealign anchors its targets on one whole reference path per contig.  Without a targets BED,
    # pgrealign catalog also needs the reference's sequence
    ref_fa_path = None if targets_id else os.path.join(work_dir, chrom + '.ref.fa')
    contigs = pgrealign_reference_contigs(job, vg_path, ref, 'pgrealign', fasta_path=ref_fa_path)
    summary['contigs'] = contigs

    if contigs:
        if targets_id:
            targets_path = os.path.join(work_dir, 'targets.bed' + ('.gz' if options.pgrealign.endswith('.gz') else ''))
            job.fileStore.readGlobalFile(targets_id, targets_path)
        else:
            targets_path = os.path.join(report_dir, 'catalog.bed.gz')
            summary['catalog'] = pgrealign_call(job, 'catalog', '--reference', ref_fa_path,
                                                '--contigs', ','.join(contigs), '--trfind', 'trfind',
                                                '-j', threads, '-o', targets_path,
                                                *pgrealign_options(config, 'pgrealignCatalogOptions'))
        if exclude_id:
            # centrolign_vg replaces each haplotype's copy of its interval, with a margin on either side
            # (centrolignTrimMargin), so what pgrealign made there would be thrown away
            all_targets_path = targets_path
            targets_path = os.path.join(work_dir, 'targets.kept.bed' + ('.gz' if targets_path.endswith('.gz') else ''))
            exclude_path = os.path.join(work_dir, 'centrolign-targets.bed' + centrolign_targets_suffix(options))
            job.fileStore.readGlobalFile(exclude_id, exclude_path)
            margin = getOptionalAttrib(findRequiredNode(config.xmlRoot, "graphmap_join"), 'centrolignTrimMargin',
                                       typeFn=int, default=20000)
            summary['targets_left_to_centrolign'] = bed_without_overlaps(all_targets_path, exclude_path, targets_path,
                                                                         pad=max(0, margin))

        extract_dir = pgrealign_regions_extract(job, vg_path, gfa_path, ref, contigs, targets_path, work_dir,
                                                report_dir, summary,
                                                pgrealign_options(config, 'pgrealignRegionsOptions'),
                                                pgrealign_options(config, 'pgrealignExtractOptions'))

    if not summary.get('extract', {}).get('status', {}).get('ok'):
        # nothing to realign
        return pgrealign_finish(job, summary, report_dir, gfa_path, None)

    # whether a region is realigned depends on its package and the config alone, never on the machine,
    # the batch system or the job: realign has no time limit, and its limits are sizes of the alignment
    # (--max-cells, --max-work), pgrealign's own or those pgrealignRealignOptions sets, which leave a
    # region too big for them as it is (too_big).  The memory and time it needs follow from them, and
    # its plan gives both, for pgrealign_realign to ask for
    packages_path = os.path.join(extract_dir, 'packages.jsonl.gz')
    realign_opts = ['--abpoa', 'abpoa'] + pgrealign_options(config, 'pgrealignRealignOptions')
    def plan_with(cores, budget_gb=None):
        return pgrealign_call(job, 'realign', '--packages', packages_path, '--plan', '-j', cores,
                              *(['--max-memory', '{:.3f}'.format(budget_gb)] if budget_gb else []), *realign_opts)
    plan = plan_with(1)
    # the job's memory covers the regions realign aligns at once, which must hold the largest region it
    # admits (need_gb), and holds nearly twice that where it can, so that the others are not held back
    # while that one runs
    reserve = pgrealign_realign_reserve(os.path.getsize(packages_path))
    need = plan['need_gb'] * 2**30
    memory = min(cactus_clamp_memory(max(2**33, int(2 * need) + reserve)), max_mem or sys.maxsize)
    budget_gb = pgrealign_realign_budget(memory, reserve)
    if budget_gb < plan['need_gb']:
        raise RuntimeError('pgrealign {}: realign needs a job of {:.1f} GiB, {} GB of it for region {}, and --maxMemory '
                           'allows a job at most {:.1f} GiB.  Raise --maxMemory, or lower pgrealign realign\'s '
                           '--max-cells (pgrealignRealignOptions in the config), which bounds every region\'s '
                           'memory but changes which are realigned'.format(
                               chrom, (need / 0.9 + reserve) / 2**30, plan['need_gb'], plan['largest'],
                               memory / 2**30))
    # and as many cores as the plan says its regions keep busy within that memory
    cores = options.indexCores
    while True:
        plan = plan_with(cores, budget_gb)
        if cores == 1 or plan['cpu_seconds'] >= PGREALIGN_REALIGN_EFFICIENCY * cores * plan['seconds']:
            break
        cores = max(1, cores // 2)
    summary['realign_plan'] = dict(plan, cores=cores, max_memory=round(budget_gb, 3))
    RealtimeLogger.info('pgrealign {}: realign admits {} regions and leaves {} too_big ({}); its largest, {}, '
                        'needs {} GB, and with {} cores and {:.1f} GB for its regions it should take about {} s'.format(
                            chrom, plan['admitted'], sum(plan['too_big'].values()), json.dumps(plan['too_big']),
                            plan['largest'], plan['need_gb'], cores, budget_gb, plan['seconds']))

    # the reports so far, for pgrealign_replace: the packages on their own, as pgrealign_realign reads
    # nothing else
    report_tar_path = os.path.join(work_dir, chrom + '.pgrealign.tar')
    with tarfile.open(report_tar_path, 'w') as report_tar:
        report_tar.add(report_dir, arcname=os.path.basename(report_dir),
                       filter=lambda info: None if info.name.endswith('/extract/packages.jsonl.gz') else info)
    report_id = job.fileStore.writeGlobalFile(report_tar_path)
    packages_id = job.fileStore.writeGlobalFile(packages_path)

    join_xml_node = findRequiredNode(config.xmlRoot, "graphmap_join")
    do_qc = getOptionalAttrib(join_xml_node, 'pgrealignQC', typeFn=bool, default=False)
    realign_job = job.addChildJobFn(pgrealign_realign, config, chrom, packages_id, reserve,
                                    cores=cores, memory=memory, disk=2**31 + 4 * packages_id.size,
                                    walltime=cactus_walltime(plan['seconds'], io_bytes=2 * packages_id.size))
    # qc aligns as realign does, so with it the job asks for as much, and no walltime, as how long it takes is not planned
    replace_job = realign_job.addFollowOnJobFn(
        pgrealign_replace, options, config, in_vg_path, vg_id, report_id, packages_id, summary, realign_job.rv(),
        cores=cores if do_qc else min(options.indexCores, PGREALIGN_REPLACE_MAX_CORES), disk=vg_id.size * 40,
        memory=cactus_clamp_memory(min(max(vg_memory(vg_id.size, PGREALIGN_REPLACE_MEMORY),
                                           memory if do_qc else 0), max_mem or sys.maxsize)),
        walltime=None if do_qc else scaled_walltime(PGREALIGN_REPLACE_SECS_PER_GB, vg_id.size, io_multiple=6))
    return replace_job.rv(0), replace_job.rv(1), replace_job.rv(2)

def pgrealign_realign(job, config, chrom, packages_id, reserve):
    """ the second of a chromosome's --pgrealign jobs: align the regions pgrealign_vg extracted, with
    the cores and memory it asked for from realign's plan.  returns the alignments (msas.jsonl.gz), their
    manifest, and realign's summary """
    work_dir = job.fileStore.getLocalTempDir()
    packages_path = os.path.join(work_dir, 'packages.jsonl.gz')
    job.fileStore.readGlobalFile(packages_id, packages_path)
    msas_path = os.path.join(work_dir, 'msas.jsonl.gz')
    # the budget decides only how many regions run at once: a job that Toil starts again with more
    # memory runs more of them
    budget_gb = pgrealign_realign_budget(job.memory, reserve)
    summary = pgrealign_call(job, 'realign', '--packages', packages_path, '-o', msas_path, '-j', job.cores,
                             '--max-memory', '{:.3f}'.format(budget_gb), '--abpoa', 'abpoa',
                             *pgrealign_options(config, 'pgrealignRealignOptions'))
    # every region realign leaves as it is, by status (too_big, not_homologous, ...), where it is seen
    realigned = summary['realigned']
    left = {status: n for status, n in realigned.items() if status != 'ok'}
    if left:
        RealtimeLogger.warning('pgrealign {}: realign left {} of {} regions as they were: {}'.format(
            chrom, sum(left.values()), sum(realigned.values()), json.dumps(left)))
    return (job.fileStore.writeGlobalFile(msas_path),
            job.fileStore.writeGlobalFile(msas_path + '.manifest.json'), summary)

def pgrealign_replace(job, options, config, vg_path, vg_id, report_id, packages_id, summary, realigned):
    """ the last of a chromosome's --pgrealign jobs: splice the regions pgrealign_realign aligned
    (realigned, what it returned) into the graph, and write the stats.  summary and the reports
    (report_id, packages_id) are pgrealign_vg's.  returns what pgrealign_vg does """
    work_dir = job.fileStore.getLocalTempDir()
    vg_path = os.path.join(work_dir, os.path.basename(vg_path))
    job.fileStore.readGlobalFile(vg_id, vg_path)
    chrom = summary['chrom']
    ref = options.reference[0]
    threads = str(job.cores)
    gfa_path = os.path.join(work_dir, chrom + '.gfa')
    cactus_call(parameters=['vg', 'convert', '-f', '-t', threads, vg_path], outfile=gfa_path,
                job_memory=job.memory)

    with tarfile.open(job.fileStore.readGlobalFile(report_id)) as report_tar:
        # (python 3.14 extracts with this filter, and 3.12 warns without it; older ones may not have it)
        report_tar.extractall(work_dir, **({'filter': 'data'} if hasattr(tarfile, 'data_filter') else {}))
    report_dir = os.path.join(work_dir, chrom + '.pgrealign')
    extract_dir = os.path.join(report_dir, 'extract')
    job.fileStore.readGlobalFile(packages_id, os.path.join(extract_dir, 'packages.jsonl.gz'))
    msas_id, msas_manifest_id, summary['realign'] = realigned
    msas_path = os.path.join(report_dir, 'msas.jsonl.gz')
    job.fileStore.readGlobalFile(msas_id, msas_path)
    job.fileStore.readGlobalFile(msas_manifest_id, msas_path + '.manifest.json')

    realigned_gfa_path = None
    if summary['realign']['realigned'].get('ok'):
        realigned_gfa_path = os.path.join(work_dir, chrom + '.realigned.gfa')
        summary['replace'] = pgrealign_call(job, 'replace', '--graph', gfa_path, '--extract', extract_dir,
                                            '--msas', msas_path, '-o', realigned_gfa_path, '-t', threads)
        # (pgrealignVerify is checked by pgrealign_verify, on the vg clip_vg makes from this GFA)
        if getOptionalAttrib(findRequiredNode(config.xmlRoot, "graphmap_join"), 'pgrealignQC', typeFn=bool,
                             default=False):
            summary['qc'] = pgrealign_call(job, 'qc', '--extract', extract_dir, '--msas', msas_path,
                                           '-o', os.path.join(report_dir, 'qc.tsv'), '--graph', gfa_path,
                                           '--ref-sample', ref, '-j', threads, '-t', threads, '--abpoa', 'abpoa',
                                           '--max-memory', '{:.1f}'.format(max(1.0, job.memory / 2**30 / 2)))
    return pgrealign_finish(job, summary, report_dir, gfa_path, realigned_gfa_path)

def pgrealign_finish(job, summary, report_dir, gfa_path, realigned_gfa_path):
    """ what a chromosome's --pgrealign jobs return, from the last of them to run: the realigned GFA's
    id (None if realigned_gfa_path is, as nothing was replaced), the chromosome's row of
    pgrealign-stats.tsv with the archive of its reports (report_dir), and whether anything was replaced """
    work_dir = os.path.dirname(report_dir)
    chrom = summary['chrom']
    summary['length_before'] = gfa_sequence_length(gfa_path)
    summary['length_after'] = gfa_sequence_length(realigned_gfa_path) if realigned_gfa_path else summary['length_before']
    with open(os.path.join(report_dir, 'summary.json'), 'w') as summary_file:
        json.dump(summary, summary_file, indent=1)
    # everything under report_dir goes in the archive, except the two tables only replace reads
    report_skip = {'occurrences.tsv.gz', 'interiors.tsv.gz'}
    archive_path = os.path.join(work_dir, 'pgrealign.{}.tar.gz'.format(chrom))
    with tarfile.open(archive_path, 'w:gz') as archive:
        archive.add(report_dir, arcname=os.path.basename(report_dir),
                    filter=lambda info: None if os.path.basename(info.name) in report_skip else info)

    # one row per chromosome; see STATS_HEADERS for the columns
    def status_count(stage, key, status):
        return sum(s.get(key, {}).get(status, 0) for s in
                   (summary.get(stage, {}).values() if stage == 'regions' else [summary.get(stage, {})]))
    replace_stats = summary.get('replace', {})
    realign_counts = summary.get('realign', {}).get('realigned', {})
    row = [chrom, len(summary['contigs']), sum(r.get('targets', 0) for r in summary.get('regions', {}).values()),
           status_count('regions', 'status', 'ok'), status_count('regions', 'status', 'too_long'),
           status_count('extract', 'status', 'ok'), status_count('extract', 'status', 'invariant'),
           status_count('extract', 'status', 'complex'), status_count('extract', 'status', 'no_runs'),
           realign_counts.get('ok', 0), sum(n for s, n in realign_counts.items() if s != 'ok'),
           replace_stats.get('nodes_removed', 0), replace_stats.get('nodes_added', 0),
           summary['length_before'], summary['length_after']]
    stats_path = os.path.join(work_dir, 'pgrealign-stats.tsv')
    with open(stats_path, 'w') as stats_file:
        stats_file.write('\t'.join(str(v) for v in row) + '\n')
    RealtimeLogger.info('pgrealign {}: {}'.format(chrom, json.dumps({k: v for k, v in summary.items()
                                                                     if k not in ('catalog', 'qc')})))

    return (job.fileStore.writeGlobalFile(realigned_gfa_path) if realigned_gfa_path else None,
            {'pgrealign-stats.tsv': job.fileStore.writeGlobalFile(stats_path),
             os.path.basename(archive_path): job.fileStore.writeGlobalFile(archive_path)},
            realigned_gfa_path is not None)

def neighbor_joining(names, dist):
    """ a Newick tree of names by neighbor-joining on dist, {a: {b: distance}} for every pair """
    nodes = {n: n for n in names}
    d = {a: {b: (0.0 if a == b else dist[a][b]) for b in names} for a in names}
    next_id = 0
    while len(nodes) > 2:
        active = list(nodes)
        n = len(active)
        r = {a: sum(d[a][b] for b in active) for a in active}
        best = None
        for i, a in enumerate(active):
            for b in active[i + 1:]:
                q = (n - 2) * d[a][b] - r[a] - r[b]
                if best is None or q < best[0]:
                    best = (q, a, b)
        _, a, b = best
        la = max(0.0, 0.5 * d[a][b] + (r[a] - r[b]) / (2 * (n - 2)))
        lb = max(0.0, d[a][b] - la)
        new = '_nj{}'.format(next_id)
        next_id += 1
        d[new] = {new: 0.0}
        for c in active:
            if c not in (a, b):
                d[new][c] = d[c][new] = 0.5 * (d[a][c] + d[b][c] - d[a][b])
        nodes[new] = '({}:{:.6f},{}:{:.6f})'.format(nodes[a], la, nodes[b], lb)
        del nodes[a], nodes[b]
    a, b = list(nodes)
    return '({}:{:.6f},{}:{:.6f});'.format(nodes[a], d[a][b] / 2, nodes[b], d[a][b] / 2)

# centrolign_groups: an array's haplotypes are compared by the 31-mers that occur at most twice in each,
# as centrolign anchors on matches that are rare in both sequences.  measured on centrolign's own
# alignments of seven chromosomes' arrays (125-412 HPRC haplotypes each): pairs sharing over 25% of
# their rare 31-mers were almost always aligned to each other, and cutting an average-linkage tree where
# it falls below 20% split the haplotypes into groups whose separate alignments, read off the whole one,
# made the graph 0-2% bigger and left each haplotype's aligned share as it was.  splitting groups down to
# 64 haplotypes made it 1-10% bigger; aligning 64 haplotypes of chr12 as five groups of up to 16 made it
# 2% bigger, in an eighth of the wall time (the groups run in parallel) and a quarter of the memory.
# the groups are the clusters of that tree at the cut, built from the leaves up so that a cap on their
# size fills them: cutting the tree from the root down until every cluster fit under 64 left chr21's
# active array (420 haplotypes) in 29 groups, 7% of its pairs of haplotypes sharing one, where merging up
# to 64 leaves 9 groups and 13%.  on the same 240 pairs, agreement with centrolign's own pairwise
# alignments (F1) went from 0.15 to 0.20 over all pairs, and from 0.58 to 0.55 for the pairs that share a
# group either way, for 1.4 times the centrolign time.
# the cap (centrolignMaxGroup) is 128 by default.  by that F1 over all pairs of oct9's arrays, the same
# pairs at each cap: chr21's active array 0.230 at 64, 0.254 at 128 and 0.299 with no cap (one group of
# 384; 0.091 before centrolign), its longest centrolign job taking 1.4, 8.8 and 31.6 h; chr9's 0.282 at
# 128 and 0.326 with no cap (0.016 before), in joins of 8.8 and 26.1 h; chr17's HSat3 array 0.261, 0.340
# and 0.629 (0.175 before).  with no cap a group can need more than twice the memory it asks for, which
# fails the join: chr19's of 293 alleles (1.1 Gb) ran out at 196 and at 391 GiB, and chr9's of 313 at
# 189, where chr9's four of 73-125 at a cap of 128 peaked at 38-80 GiB of the 80-142 they asked for
CENTROLIGN_RARE_K = 31
CENTROLIGN_RARE_MAX_COUNT = 2

def centrolign_rare_kmers(seq):
    """ the sorted distinct k-mers (CENTROLIGN_RARE_K, 2 bits a base, forward strand) of seq that occur in
    it at most CENTROLIGN_RARE_MAX_COUNT times, skipping any with a base other than ACGT """
    import numpy as np
    k = CENTROLIGN_RARE_K
    codes = np.full(256, 255, dtype=np.uint8)
    for i, base in enumerate(b'ACGT'):
        codes[base] = codes[base + 32] = i
    bases = codes[np.frombuffer(seq.encode(), dtype=np.uint8)]
    n = len(bases) - k + 1
    if n <= 0:
        return np.zeros(0, dtype=np.uint64)
    kmers = np.zeros(n, dtype=np.uint64)
    bad = np.zeros(n, dtype=bool)
    for j in range(k):
        window = bases[j:j + n]
        bad |= window == 255
        kmers = (kmers << np.uint64(2)) | (window & 3).astype(np.uint64)
    distinct, counts = np.unique(kmers[~bad], return_counts=True)
    return distinct[counts <= CENTROLIGN_RARE_MAX_COUNT]

def centrolign_shared_kmers(kmer_sets):
    """ the matrix of how many k-mers each pair of kmer_sets (sorted distinct arrays, as
    centrolign_rare_kmers returns) has in common, with each set's own size on the diagonal.  it is the
    product of the 0/1 matrix of sets by k-mers with its transpose, over only the k-mers that two or more
    sets hold, taken a block of k-mers at a time so that every pair is counted at BLAS speed, not one
    pair at a time """
    import numpy as np
    n = len(kmer_sets)
    shared = np.zeros((n, n))
    sizes = [len(s) for s in kmer_sets]
    if sum(sizes) > 0:
        kmers = np.concatenate(kmer_sets)
        owner = np.repeat(np.arange(n, dtype=np.int32), sizes)
        order = np.argsort(kmers, kind='stable')
        kmers = kmers[order]
        owner = owner[order]
        del order
        # number the distinct k-mers in sorted order, and keep those of two or more sets
        first = np.empty(len(kmers), dtype=bool)
        first[0] = True
        np.not_equal(kmers[1:], kmers[:-1], out=first[1:])
        del kmers
        column = np.cumsum(first) - 1
        del first
        keep = np.bincount(column)[column] > 1
        owner = owner[keep]
        column = column[keep]
        del keep
        if len(column) > 0:
            column = np.cumsum(np.r_[True, column[1:] != column[:-1]]) - 1
        # blocks of up to 2^26 cells, with no more columns than float32 counts exactly
        width = min(max(1, 2**26 // n), 2**24)
        block = np.zeros((n, width), dtype=np.float32)
        start = 0
        while start < len(column):
            left = column[start]
            end = np.searchsorted(column, left + width)
            block[:] = 0
            block[owner[start:end], column[start:end] - left] = 1
            shared += block @ block.T
            start = end
    np.fill_diagonal(shared, sizes)
    return shared

def centrolign_groups(alleles, min_similarity, max_group, max_group_bp=0, rare_kmers=None):
    """ split alleles ([{'id', 'seq'}], with sequence) into the groups that centrolign aligns apart:
    the similarity of two alleles is the share of their rare k-mers (centrolign_rare_kmers, or rare_kmers,
    one set per allele in the same order, when the caller has them) that they
    have in common, of the smaller set, and groups are clusters by average linkage on it: the two most
    similar clusters are merged, as long as their mean similarity is at least min_similarity and
    together they have at most max_group alleles and max_group_bp bases (0: no limit, for either).
    a pair too big to merge is passed over, and each of the two can still take a smaller cluster, so
    the limits leave groups that are nearly full and not the halves of a tree cut top-down.  an allele
    left alone joins the group of two or more it has the highest mean similarity to, if that is above 0
    and the group has room, as alone it would go in unaligned.  returns [(ids, guide tree)], largest
    first: the tree is neighbor-joining on 1 - similarity, and None for a group of one """
    import numpy as np
    n = len(alleles)
    if n == 0:
        return []
    if rare_kmers is None:
        rare_kmers = [centrolign_rare_kmers(a['seq']) for a in alleles]
    shared = centrolign_shared_kmers(rare_kmers)
    sizes = np.diag(shared)
    smaller = np.minimum.outer(sizes, sizes)
    sim = np.divide(shared, smaller, out=np.zeros((n, n)), where=smaller > 0)
    np.fill_diagonal(sim, 1.0)
    max_group = max_group if max_group > 0 else n
    lengths = np.array([len(a['seq']) for a in alleles], dtype=np.int64)
    max_group_bp = max_group_bp if max_group_bp > 0 else int(lengths.sum())

    # average linkage: a merged cluster's similarity to the rest is the size-weighted mean of its two
    # parts'.  link has every pair of clusters, and candidate only the pairs that fit within the limits
    link = sim.copy()
    np.fill_diagonal(link, -np.inf)
    candidate = np.where(lengths[:, None] + lengths[None, :] <= max_group_bp, link, -np.inf) if max_group > 1 \
                else np.full((n, n), -np.inf)
    members = [[i] for i in range(n)]
    size = np.ones(n)
    bp = lengths.copy()
    while True:
        x, y = np.unravel_index(np.argmax(candidate), candidate.shape)
        if not candidate[x, y] >= min_similarity:
            break
        merged = (size[x] * link[x] + size[y] * link[y]) / (size[x] + size[y])
        members[x] += members[y]
        members[y] = None
        size[x] += size[y]
        bp[x] += bp[y]
        size[y] = bp[y] = 0
        link[x, :] = link[:, x] = merged
        link[y, :] = link[:, y] = -np.inf
        link[x, x] = -np.inf
        fits = np.where((size[x] + size <= max_group) & (bp[x] + bp <= max_group_bp), link[x], -np.inf)
        candidate[x, :] = candidate[:, x] = fits
        candidate[y, :] = candidate[:, y] = -np.inf
    groups = [m for m in members if m is not None]
    joined = [g for g in groups if len(g) > 1]
    for g in [g for g in groups if len(g) == 1]:
        best = max(((sim[g[0], h].mean(), k) for k, h in enumerate(joined)
                    if len(h) < max_group and lengths[h].sum() + lengths[g[0]] <= max_group_bp), default=None)
        if best is not None and best[0] > 0:
            joined[best[1]].append(g[0])
        else:
            joined.append(g)
    groups = joined
    result = []
    for members in sorted(groups, key=len, reverse=True):
        ids = [alleles[i]['id'] for i in members]
        if len(ids) == 1:
            tree = None
        elif len(ids) == 2:
            tree = '({},{});'.format(*ids)
        else:
            tree = neighbor_joining(ids, {alleles[i]['id']: {alleles[j]['id']: 1.0 - sim[i, j] for j in members}
                                          for i in members})
        result.append((ids, tree))
    return result

# centrolign_arrays: the arrays --centrolign realigns when it is given no targets, which pgrealign targets
# finds from the graph and the reference's sequence: the tandem arrays that the graph's haplotypes go
# around on sequence no other haplotype has.  a target's windows must score centrolignMinScore on average
# (the share of the haplotypes spanning a window that go around it so), and the 31-mers of its tandem
# stretches must be single-copy in it in centrolignMinSingleCopy of cases at least.  on oct9's graphs that
# gives 62 arrays, 154 Mb of CHM13: all 26 active alpha-satellite arrays, and HSat1-3, beta satellite,
# inactive higher-order arrays and 7 arrays on chromosome arms.  centrolign in one group, F1 over all pairs
# against its own pairwise alignments, MC -> centrolign: chr17's HSat3 (score 0.47) 0.175 -> 0.629,
# chr19:39.94 (0.33) 0.071 -> 0.157, chr19:53.10 (0.21) 0.232 -> 0.177, hence a score of 0.25; DXZ4
# (single-copy 0.0023) 0.064 -> 0.064, and 0.080 -> 0.024 against edlib, while chr6's active array is at
# 0.0037, hence 0.003
CENTROLIGN_MIN_SCORE = 0.25
CENTROLIGN_MIN_SINGLE_COPY = 0.003

def centrolign_targets_suffix(options):
    """ how the --centrolign targets file's name ends when it is gzipped (the arrays centrolign_arrays
    finds are not) """
    return '.gz' if isinstance(options.centrolign, str) and options.centrolign.endswith('.gz') else ''

def centrolign_arrays(job, options, config, vg_path, vg_id):
    """ find the arrays that --centrolign realigns in one chromosome graph when it is given no targets:
    the tandem arrays, at least centrolignMinArray bp long, that the graph leaves unaligned, where its
    haplotypes go around the reference on sequence no other haplotype has, on each contig the reference
    has as one whole path (pgrealign targets).  returns the file ID of a BED of them, on the reference's
    contigs, which is empty for a graph with none """
    work_dir = job.fileStore.getLocalTempDir()
    vg_path = os.path.join(work_dir, os.path.basename(vg_path))
    job.fileStore.readGlobalFile(vg_id, vg_path)
    chrom = os.path.splitext(os.path.basename(vg_path))[0]
    join_xml_node = findRequiredNode(config.xmlRoot, "graphmap_join")
    min_length = getOptionalAttrib(join_xml_node, 'centrolignMinArray', typeFn=int, default=100000)
    gap = getOptionalAttrib(join_xml_node, 'centrolignArrayGap', typeFn=int, default=20000)
    min_score = getOptionalAttrib(join_xml_node, 'centrolignMinScore', typeFn=float, default=CENTROLIGN_MIN_SCORE)
    min_single_copy = getOptionalAttrib(join_xml_node, 'centrolignMinSingleCopy', typeFn=float,
                                        default=CENTROLIGN_MIN_SINGLE_COPY)

    ref_fa_path = os.path.join(work_dir, chrom + '.ref.fa')
    contigs = pgrealign_reference_contigs(job, vg_path, options.reference[0], 'centrolign', fasta_path=ref_fa_path)
    bed_path = os.path.join(work_dir, chrom + '.centrolign-arrays.bed')
    found = []
    if contigs:
        found = pgrealign_call(job, 'targets', '--graph', vg_path, '--reference', ref_fa_path,
                               '--contigs', ','.join(contigs), '--ref-sample', options.reference[0],
                               '--min-length', str(min_length), '--gap', str(gap), '--min-score', str(min_score),
                               '--min-single-copy', str(min_single_copy), '-t', str(job.cores),
                               '-o', bed_path)['by_target']
    arrays = [t for t in found if t['status'] == 'kept']
    # pgrealign's BED again, with a score for each array: the bp of the runs of the haplotypes that go
    # around it, which is the sequence the graph leaves unaligned there.  where two arrays would share a
    # region, the one with the higher score is realigned (regions_one_target_each)
    write_target_bed([(a['chrom'], a['start'], a['end'], a['id'], a['run_bp']) for a in arrays], bed_path)
    RealtimeLogger.info('centrolign {}: found {} arrays, {} bp, on {}: {}{}'.format(
        chrom, len(arrays), sum(a['length'] for a in arrays), ', '.join(contigs) or 'no contig',
        ', '.join('{chrom}:{start}-{end} (score {score:.2f}, single-copy {single_copy:.4f})'.format(**a)
                  for a in arrays),
        ''.join('; left out {chrom}:{start}-{end} ({status}: score {score:.2f}, single-copy {single_copy:.4f})'.format(**t)
                for t in found if t['status'] != 'kept')))
    return job.fileStore.writeGlobalFile(bed_path)

def centrolign_vg(job, options, config, vg_path, vg_id, targets_id, max_mem, gfa_id=None, gfa_realigned=False):
    """ realign the centromeres of one chromosome graph with centrolign, ahead of the full phase: each
    interval of targets_id (the --centrolign TARGETS BED) that pgrealign regions anchors between two
    nodes of the reference path, with the haplotypes that pgrealign extract finds passing through both.
    this job finds and extracts the regions, splits each region's alleles into groups (centrolign_groups),
    then runs a centrolign_region job for each group of two or more, sized by its alleles up to max_mem,
    and centrolign_replace after them, whose (GFA, stats, replaced) it returns, as pgrealign_vg does.  a
    graph with no region to realign comes back as it went in.  with --pgrealign too, gfa_id is the graph
    as pgrealign_vg returned it, which this job works on in place of vg_id, and gfa_realigned whether
    pgrealign_vg changed it, in which case what this job returns counts as realigned too """
    in_vg_path = vg_path
    work_dir = job.fileStore.getLocalTempDir()
    vg_path = os.path.join(work_dir, os.path.basename(vg_path))
    if gfa_id and gfa_realigned:
        # every step below, and centrolign_replace, starts from a vg.  (pgrealign_vg returns no GFA for a
        # graph it left as it was)
        in_gfa_path = os.path.join(work_dir, 'pgrealign.gfa')
        job.fileStore.readGlobalFile(gfa_id, in_gfa_path)
        cactus_call(parameters=['vg', 'convert', '-g', '-p', '-t', str(job.cores), in_gfa_path], outfile=vg_path,
                    job_memory=job.memory)
        os.remove(in_gfa_path)
        vg_id = None
    else:
        job.fileStore.readGlobalFile(vg_id, vg_path)
    chrom = os.path.splitext(os.path.basename(vg_path))[0]
    ref = options.reference[0]
    join_xml_node = findRequiredNode(config.xmlRoot, "graphmap_join")

    def config_opts(name):
        opts = getOptionalAttrib(join_xml_node, name, typeFn=str, default='')
        return opts.split() if opts else []

    report_dir = os.path.join(work_dir, chrom + '.centrolign')
    os.makedirs(report_dir)
    summary = {'chrom': chrom}
    # extract cuts each haplotype's sequence of a region down to its copy of the target, found by the
    # target's k-mers on the reference, with this much on either side: the rest stays on its nodes.  it
    # cuts between nodes, and an unaligned stretch of a contig can be one node of megabases, so the graph
    # is chopped first, as the full phase would chop it anyway, and replace works on the chopped graph
    trim_margin = getOptionalAttrib(join_xml_node, 'centrolignTrimMargin', typeFn=int, default=20000)
    max_node_len = getOptionalAttrib(join_xml_node, 'maxNodeLength', typeFn=int, default=-1)
    if trim_margin >= 0 and max_node_len > 0:
        chopped_path = os.path.join(work_dir, 'chopped', os.path.basename(vg_path))
        os.makedirs(os.path.dirname(chopped_path))
        cactus_call(parameters=['vg', 'mod', '-X', str(max_node_len), vg_path], outfile=chopped_path,
                    job_memory=job.memory)
        vg_path = chopped_path
        vg_id = None
    if vg_id is None:
        vg_id = job.fileStore.writeGlobalFile(vg_path)
    gfa_path = os.path.join(work_dir, chrom + '.gfa')
    cactus_call(parameters=['vg', 'convert', '-f', '-t', str(job.cores), vg_path], outfile=gfa_path,
                job_memory=job.memory)

    packages = []
    contigs = pgrealign_reference_contigs(job, vg_path, ref, 'centrolign')
    summary['contigs'] = contigs
    targets_path = os.path.join(work_dir, 'targets.bed' + centrolign_targets_suffix(options))
    job.fileStore.readGlobalFile(targets_id, targets_path)
    if not isinstance(options.centrolign, str):
        # the arrays centrolign_arrays found go in the archive, and a graph with none is left as it is
        shutil.copy(targets_path, os.path.join(report_dir, 'arrays.bed'))
        with open(targets_path) as targets_file:
            summary['arrays'] = sum(1 for line in targets_file if line.strip())
        if not summary['arrays']:
            contigs = []
    if contigs:
        # the targets, each named by the id pgrealign gives it, so that regions_one_target_each can leave one
        # out by its id, and extract finds the rest by the same ids
        named_targets_path = os.path.join(work_dir, 'targets.named.bed')
        write_target_bed(read_target_bed(targets_path), named_targets_path)
        trim_opts = ['--trim-targets', named_targets_path, '--trim-margin', str(trim_margin)] \
            if trim_margin >= 0 else []
        extract_dir = pgrealign_regions_extract(job, vg_path, gfa_path, ref, contigs, named_targets_path, work_dir,
                                                report_dir, summary, config_opts('centrolignRegionsOptions'),
                                                config_opts('centrolignExtractOptions') + trim_opts,
                                                one_target_per_region=True)
        packages_path = os.path.join(extract_dir, 'packages.jsonl.gz')
        if os.path.isfile(packages_path):
            # the archive leaves out packages.jsonl.gz, as it holds every allele's sequence, so
            # packages.tsv keeps the rest: why a region is complex, and the sizes that size its job
            with gzip.open(packages_path, 'rt') as packages_file, \
                 open(os.path.join(extract_dir, 'packages.tsv'), 'w') as packages_tsv:
                packages_tsv.write('#id\tstatus\talleles\tallele_bp\tfragments\tfragment_bp\tkept_fragments\t'
                                   'kept_fragment_bp\texit_runs\tkept_nodes\ttrim\tcomplex\n')
                for pkg in map(json.loads, packages_file):
                    packages_tsv.write('{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n'.format(
                        pkg['id'], pkg['status'], len(pkg['alleles']), sum(len(a['seq']) for a in pkg['alleles']),
                        len(pkg['fragments']), sum(len(f['seq']) for f in pkg['fragments']),
                        pkg.get('kept_fragments', '.'), pkg.get('kept_fragment_bp', '.'),
                        pkg.get('exit_runs', '.'), pkg.get('kept_nodes', '.'),
                        json.dumps(pkg['trim'], separators=(',', ':')) if 'trim' in pkg else '.',
                        '; '.join(pkg['complex']) or '.'))
                    if pkg['status'] == 'ok':
                        packages.append(pkg)
    if not packages:
        return centrolign_report(job, work_dir, chrom, report_dir, summary, gfa_path, gfa_path, gfa_realigned)

    # each region's alleles are split into groups (centrolign_groups), each group of two or more is aligned
    # in a job of its own, sized by it, and replace splices the alignments in after them all.  (the group
    # jobs' follow-on, and not this job's, so that clip_vg, which follows this job, waits for it)
    min_similarity = getOptionalAttrib(join_xml_node, 'centrolignGroupSimilarity', typeFn=float, default=0.2)
    max_group = getOptionalAttrib(join_xml_node, 'centrolignMaxGroup', typeFn=int, default=128)
    max_group_bp = getOptionalAttrib(join_xml_node, 'centrolignMaxGroupBp', typeFn=int, default=0)
    region_root_job = Job()
    job.addChild(region_root_job)
    region_results = []
    for i, pkg in enumerate(packages):
        alleles = [a for a in pkg['alleles'] if a['seq']]
        record = {'id': pkg['id'], 'method': 'centrolign', 'alleles': len(alleles),
                  'allele_bp': sum(len(a['seq']) for a in alleles), 'fragments': len(pkg['fragments']),
                  'fragment_bp': sum(len(f['seq']) for f in pkg['fragments']),
                  'kept_fragments': pkg.get('kept_fragments', 0), 'kept_fragment_bp': pkg.get('kept_fragment_bp', 0)}
        # centrolign reads any base but ACGTN as a gap, which would change the haplotypes' sequence
        unsupported = [a['id'] for a in alleles if re.search('[^ACGTNacgtn]', a['seq'])]
        rare_kmers = [] if unsupported else [centrolign_rare_kmers(a['seq']) for a in alleles]
        rare_count = {a['id']: len(k) for a, k in zip(alleles, rare_kmers)}
        groups = [] if unsupported else centrolign_groups(alleles, min_similarity, max_group, max_group_bp,
                                                          rare_kmers=rare_kmers)
        del rare_kmers
        if unsupported:
            record = dict(record, status='unsupported_bases', message='bases other than ACGTN in ' + ','.join(unsupported))
        elif not groups or len(groups[0][0]) < 2:
            record = dict(record, status='too_few_alleles',
                          message='no two of {} allele(s) share enough rare k-mers'.format(len(alleles)))
        RealtimeLogger.info('centrolign {}: region {} has {} alleles ({} bp) in groups of {}, {} fragments '
                            'to put back unaligned and {} kept on their nodes'.format(
            chrom, pkg['id'], len(alleles), record['allele_bp'], ','.join(str(len(g)) for g, t in groups),
            len(pkg['fragments']), record['kept_fragments']))
        if 'status' in record:
            region_results.append((record, [], None))
            continue
        record['groups'] = [len(g) for g, t in groups]
        # the alleles of no group go in unaligned, each a node and a path of its own, as do the fragments
        # unless extract kept them on their nodes (--keep-fragments): pgrealign replace links each to the
        # anchor(s) it starts or ends at.  the fragments include the minigraph paths through the region.
        # put back unaligned, their copies are on no other path, so clip_vg's full phase drops them and the
        # clip phase finds no minigraph alignment in the region, so clips all but the reference there.
        # kept, they stay on the nodes they share with the other fragments, which the clip phase keeps.
        # either way, the realigned alleles share no node with minigraph, so are clipped there
        by_id = {a['id']: a for a in alleles}
        unaligned_path = os.path.join(work_dir, 'region{}.unaligned.gfa'.format(i))
        with open(unaligned_path, 'w') as unaligned_file:
            for seq_id, seq in [(g[0], by_id[g[0]]['seq']) for g, t in groups if len(g) == 1] + \
                    [(f['id'], f['seq']) for f in pkg['fragments'] if f['seq']]:
                unaligned_file.write('S\tunaligned_{0}\t{1}\nP\t{0}\tunaligned_{0}+\t*\n'.format(seq_id, seq))
        group_results = []
        for j, (ids, tree) in enumerate(g for g in groups if len(g[0]) > 1):
            package_path = os.path.join(work_dir, 'region{}.group{}.alleles.json.gz'.format(i, j))
            with gzip.open(package_path, 'wt') as package_file:
                json.dump([by_id[x] for x in ids], package_file)
            allele_bp = sum(len(by_id[x]['seq']) for x in ids)
            cores = min(options.indexCores, len(ids))
            # calibration aligns up to one allele per thread to itself at once
            calibrate_bp = sum(sorted((len(by_id[x]['seq']) for x in ids), reverse=True)[:cores])
            rare_per_bp = sum(rare_count[x] for x in ids) / allele_bp
            per_allele = min(CENTROLIGN_MEMORY_PER_ALLELE,
                             CENTROLIGN_MEMORY_PER_ALLELE_BASE + CENTROLIGN_MEMORY_PER_RARE_PER_BP * rare_per_bp)
            memory = int(max(CENTROLIGN_MIN_MEMORY + len(ids) * per_allele,
                             calibrate_bp * CENTROLIGN_CALIBRATE_BYTES_PER_BP))
            group_memory = cactus_clamp_memory(min(memory, max_mem))
            if group_memory < memory:
                # running out of memory is fatal, and only smaller groups avoid it: so the warning gives the
                # most alleles that a group like this one could have and fit, by the same estimate
                fits = min(len(ids) - 1, max(2, int((group_memory - CENTROLIGN_MIN_MEMORY) // per_allele)))
                RealtimeLogger.warning('centrolign {}: region {} group {} ({} alleles, {} bp) may need {:.1f} GiB, '
                                       'but asks for at most {:.1f} GiB (--maxMemory or --indexMemory).  If it '
                                       'runs out of memory, rerun with --centrolignMaxGroup {} or less, so that '
                                       'its groups fit'.format(chrom, pkg['id'], j, len(ids), allele_bp,
                                                               memory / 2**30, group_memory / 2**30, fits))
            group_job = region_root_job.addChildJobFn(
                centrolign_region, config, job.fileStore.writeGlobalFile(package_path),
                '{}.group{}'.format(pkg['id'], j), tree,
                cores=cores, disk=max(2**30, allele_bp * 20),
                memory=group_memory,
                walltime=cactus_walltime(CENTROLIGN_SECS_PER_ALLELE * len(ids) +
                                         CENTROLIGN_SECS_PER_MB * allele_bp / 1e6))
            group_results.append(group_job.rv())
        region_results.append((record, group_results, job.fileStore.writeGlobalFile(unaligned_path)))

    # replace reads the extract tables, and the archive gets the reports so far: {path in report_dir: ID}
    report_ids = {}
    for root, _, names in os.walk(report_dir):
        for name in names:
            path = os.path.join(root, name)
            report_ids[os.path.relpath(path, report_dir)] = job.fileStore.writeGlobalFile(path)
    replace_job = region_root_job.addFollowOnJobFn(
        centrolign_replace, options, config, in_vg_path, vg_id, report_ids,
        summary, region_results, gfa_realigned, cores=min(options.indexCores, CENTROLIGN_REPLACE_MAX_CORES),
        disk=vg_id.size * 40,
        memory=cactus_clamp_memory(min(max(2**33, vg_id.size * CENTROLIGN_REPLACE_MEMORY_PER_VG), max_mem)),
        walltime=scaled_walltime(CENTROLIGN_REPLACE_SECS_PER_GB, vg_id.size, io_multiple=6))
    return replace_job.rv(0), replace_job.rv(1), replace_job.rv(2)

def centrolign_region(job, config, alleles_id, label, tree):
    """ align one group of a region's alleles (centrolign_groups) with centrolign, on the group's guide
    tree.  alleles_id is a gzipped JSON list of the alleles ({'id', 'seq'}).  returns the group's record
    ({'group': label, ...}), the file ID of the alignment's GFA and the file ID of its log """
    work_dir = job.fileStore.getLocalTempDir()
    alleles_path = os.path.join(work_dir, 'alleles.json.gz')
    job.fileStore.readGlobalFile(alleles_id, alleles_path)
    with gzip.open(alleles_path, 'rt') as alleles_file:
        alleles = json.load(alleles_file)
    join_xml_node = findRequiredNode(config.xmlRoot, "graphmap_join")
    start = timeit.default_timer()
    fasta_path = os.path.join(work_dir, 'alleles.fa')
    with open(fasta_path, 'w') as fasta_file:
        for a in alleles:
            fasta_file.write('>{}\n{}\n'.format(a['id'], a['seq']))
    tree_path = os.path.join(work_dir, 'tree.nwk')
    with open(tree_path, 'w') as tree_file:
        tree_file.write(tree + '\n')
    centrolign_opts = getOptionalAttrib(join_xml_node, 'centrolignOptions', typeFn=str, default='')
    gfa_path = os.path.join(work_dir, 'group.gfa')
    log = cactus_call(parameters=['centrolign', '-t', str(job.cores), '-v', '2', '--force-gfa-output',
                                  '-T', tree_path] + (centrolign_opts.split() if centrolign_opts else []) +
                      [fasta_path], outfile=gfa_path, returnStdErr=True, job_memory=job.memory)
    record = {'group': label, 'alleles': len(alleles), 'allele_bp': sum(len(a['seq']) for a in alleles),
              'seconds': round(timeit.default_timer() - start, 1)}
    log_path = os.path.join(work_dir, 'group.log')
    with open(log_path, 'w') as log_file:
        log_file.write('# {}\n# guide tree: {}\n{}'.format(json.dumps(record), tree, log or ''))
    RealtimeLogger.info('centrolign {}: {}'.format(label, json.dumps(record)))
    return record, job.fileStore.writeGlobalFile(gfa_path), job.fileStore.writeGlobalFile(log_path)

def centrolign_replace(job, options, config, vg_path, vg_id, report_ids, summary, region_results,
                       gfa_realigned=False):
    """ splice the alignments of the centrolign_region jobs into the chromosome graph vg_id with
    pgrealign replace, and return what centrolign_vg returns (see centrolign_report).  report_ids are
    the files of centrolign_vg's report directory, by their paths in it; region_results are, in the
    order of the regions' packages, (record, [group job returns], file ID of the unaligned alleles'
    and fragments' GFA), with a status in the record already for a region it does not align.
    gfa_realigned says that vg_id is not the graph cactus-align wrote, as pgrealign_vg changed it """
    work_dir = job.fileStore.getLocalTempDir()
    vg_path = os.path.join(work_dir, os.path.basename(vg_path))
    job.fileStore.readGlobalFile(vg_id, vg_path)
    chrom = os.path.splitext(os.path.basename(vg_path))[0]
    # the same GFA that centrolign_vg extracted from, as vg convert numbers the nodes as the vg does
    gfa_path = os.path.join(work_dir, chrom + '.gfa')
    cactus_call(parameters=['vg', 'convert', '-f', '-t', str(job.cores), vg_path], outfile=gfa_path,
                job_memory=job.memory)
    report_dir = os.path.join(work_dir, chrom + '.centrolign')
    for rel_path, file_id in report_ids.items():
        path = os.path.join(report_dir, rel_path)
        os.makedirs(os.path.dirname(path), exist_ok=True)
        job.fileStore.readGlobalFile(file_id, path)
    aln_dir = os.path.join(report_dir, 'centrolign')
    os.makedirs(aln_dir)

    # msas.jsonl.gz names each aligned region's GFA, relative to itself, in place of an MSA's rows: its
    # groups' alignments side by side, their node names kept apart by a prefix, then its unaligned
    # alleles and fragments
    msas_path = os.path.join(report_dir, 'msas.jsonl.gz')
    statuses = defaultdict(int)
    with gzip.open(msas_path, 'wt') as msas_file:
        for i, (record, group_results, unaligned_id) in enumerate(region_results):
            if 'status' not in record:
                gfa_name = 'region{}.gfa'.format(i)
                with open(os.path.join(aln_dir, gfa_name), 'w') as region_gfa:
                    for j, (group_record, group_gfa_id, group_log_id) in enumerate(group_results):
                        job.fileStore.readGlobalFile(group_log_id, os.path.join(
                            aln_dir, 'region{}.group{}.log'.format(i, j)))
                        prefix = 'g{}_'.format(j)
                        with open(job.fileStore.readGlobalFile(group_gfa_id)) as group_gfa:
                            for line in group_gfa:
                                toks = line.rstrip('\n').split('\t')
                                if toks[0] == 'S':
                                    toks[1] = prefix + toks[1]
                                elif toks[0] == 'L':
                                    toks[1] = prefix + toks[1]
                                    toks[3] = prefix + toks[3]
                                elif toks[0] == 'P':
                                    toks[2] = ','.join(prefix + s for s in toks[2].split(','))
                                else:
                                    continue
                                region_gfa.write('\t'.join(toks) + '\n')
                    with open(job.fileStore.readGlobalFile(unaligned_id)) as unaligned_gfa:
                        shutil.copyfileobj(unaligned_gfa, region_gfa)
                record = dict(record, status='ok', gfa=os.path.join('centrolign', gfa_name),
                              seconds=round(sum(g[0]['seconds'] for g in group_results), 1),
                              max_group_seconds=max(g[0]['seconds'] for g in group_results))
            statuses[record['status']] += 1
            msas_file.write(json.dumps(record) + '\n')
    summary['centrolign'] = dict(statuses)
    summary['centrolign_alleles'] = sum(r['alleles'] for r, g, u in region_results if g)
    summary['centrolign_fragments'] = sum(r['fragments'] for r, g, u in region_results if g)
    summary['centrolign_kept_fragments'] = sum(r['kept_fragments'] for r, g, u in region_results if g)
    summary['centrolign_groups'] = [r['groups'] for r, g, u in region_results if g]
    left = {s: n for s, n in statuses.items() if s != 'ok'}
    if left:
        RealtimeLogger.warning('centrolign {}: left {} of {} regions as they were: {}'.format(
            chrom, sum(left.values()), len(region_results), json.dumps(left)))

    out_gfa_path = gfa_path
    if statuses.get('ok'):
        out_gfa_path = os.path.join(work_dir, chrom + '.realigned.gfa')
        summary['replace'] = pgrealign_call(job, 'replace', '--graph', gfa_path, '--extract',
                                            os.path.join(report_dir, 'extract'), '--msas', msas_path,
                                            '-o', out_gfa_path, '-t', str(job.cores))
    return centrolign_report(job, work_dir, chrom, report_dir, summary, gfa_path, out_gfa_path, gfa_realigned)

def centrolign_report(job, work_dir, chrom, report_dir, summary, gfa_path, out_gfa_path, gfa_realigned=False):
    """ the return of centrolign_vg: the chromosome graph as GFA, out_gfa_path, for clip_vg to use in
    place of the vg; its stats, a row of centrolign-stats.tsv and an archive of report_dir (without
    the interiors, which only replace reads, the packages, which hold every allele's sequence, and the
    alignments' GFAs; the occurrences stay, as they map the guide trees' allele ids to haplotypes); and
    whether it was realigned, so differs from gfa_path, or was already (gfa_realigned) """
    summary['length_before'] = gfa_sequence_length(gfa_path)
    summary['length_after'] = gfa_sequence_length(out_gfa_path)
    with open(os.path.join(report_dir, 'summary.json'), 'w') as summary_file:
        json.dump(summary, summary_file, indent=1)
    archive_path = os.path.join(work_dir, 'centrolign.{}.tar.gz'.format(chrom))
    report_skip = {'interiors.tsv.gz', 'packages.jsonl.gz'}
    with tarfile.open(archive_path, 'w:gz') as archive:
        archive.add(report_dir, arcname=os.path.basename(report_dir),
                    filter=lambda info: None if os.path.basename(info.name) in report_skip or
                    info.name.endswith('.gfa') else info)

    # one row per chromosome; see STATS_HEADERS for the columns
    regions = summary.get('regions', {}).values()
    extract_status = summary.get('extract', {}).get('status', {})
    aligned = summary.get('centrolign', {})
    replace_stats = summary.get('replace', {})
    row = [chrom, len(summary.get('contigs', [])), sum(r.get('targets', 0) for r in regions),
           sum(r['status'].get('ok', 0) for r in regions),
           sum(n for r in regions for s, n in r['status'].items() if s != 'ok'),
           extract_status.get('ok', 0), sum(n for s, n in extract_status.items() if s != 'ok'),
           aligned.get('ok', 0), sum(n for s, n in aligned.items() if s != 'ok'),
           summary.get('centrolign_alleles', 0), summary.get('centrolign_fragments', 0),
           summary.get('centrolign_kept_fragments', 0),
           replace_stats.get('nodes_removed', 0), replace_stats.get('nodes_added', 0),
           summary['length_before'], summary['length_after']]
    stats_path = os.path.join(work_dir, 'centrolign-stats.tsv')
    with open(stats_path, 'w') as stats_file:
        stats_file.write('\t'.join(str(v) for v in row) + '\n')
    RealtimeLogger.info('centrolign {}: {}'.format(chrom, json.dumps(summary)))
    return job.fileStore.writeGlobalFile(out_gfa_path), \
        {'centrolign-stats.tsv': job.fileStore.writeGlobalFile(stats_path),
         os.path.basename(archive_path): job.fileStore.writeGlobalFile(archive_path)}, \
        gfa_realigned or out_gfa_path != gfa_path

def vg_clip_vg(job , options, config, vg_path, vg_id):
    """ run vg clip, chaining multiple invocations if desired.  graph reference paths in vg_id are cut
    down as clip_vg's are (see there)
    """
    # the clip graph has gref paths if they were computed on it or on the full graph
    if options.gref in ['full', 'clip']:
        require_gref_clipping('vg clip')
    work_dir = job.fileStore.getLocalTempDir()
    vg_path = os.path.join(work_dir, os.path.basename(vg_path))
    job.fileStore.readGlobalFile(vg_id, vg_path)
    clipped_path = vg_path + '.clip'

    ref_opts = []
    for ref in options.reference:
        ref_opts += ['-P', ref]
    clip_cmd = [['vg', 'clip', vg_path, '-d', str(options.filter)] + ref_opts]
    min_fragment = getOptionalAttrib(findRequiredNode(config.xmlRoot, "graphmap_join"), "minFilterFragment", typeFn=int, default=None)
    if min_fragment:
        clip_cmd[0] += ['-m', str(min_fragment)]
        # the min-fragment option works as post-processing, so the fragments it drops can leave
        # uncovered nodes: clean them out
        clip_cmd.append(['vg', 'clip', '-d', '1', '-'] + ref_opts)

    if getOptionalAttrib(findRequiredNode(config.xmlRoot, "graphmap_join"), "removeStubs", typeFn=bool, default=True):
        # this command can leave fragments smaller than min-fragment
        stub_cmd = ['vg', 'clip', '-sS', '-']
        if options.reference:
            stub_cmd += ['-P', options.reference[0]]
        clip_cmd.append(stub_cmd)
        # -S or -s can leave a cycle as a component of its own: drop those
        clip_cmd.append(['vg', 'clip', '-d', '1', '-'] + ref_opts)

    cactus_call(parameters=clip_cmd, outfile=clipped_path, job_memory=job.memory)

    # worth it
    cactus_call(parameters=['vg', 'validate', clipped_path])

    return job.fileStore.writeGlobalFile(clipped_path)
    
def join_vg(job, options, config, clipped_vg_ids):
    """ run vg ids -j
    """
    work_dir = job.fileStore.getLocalTempDir()
    vg_paths = []

    assert len(options.vg) == len(clipped_vg_ids)
    for vg_path, vg_id in zip(options.vg, clipped_vg_ids):
        vg_path = os.path.join(work_dir, os.path.basename(vg_path))
        read_global_file_mutable(job, vg_id, vg_path)
        vg_paths.append(vg_path)
        
    cactus_call(parameters=['vg', 'ids', '-j'] + vg_paths, job_memory=job.memory)

    return [job.fileStore.writeGlobalFile(f) for f in vg_paths]

def drop_graph_event(job, config, vg_path, full_vg_id):
    """ take the _MINIGRAPH_ paths out of a chrom-vg full output graph.  returns (file_id, is_empty):
    an empty unplaced (chrOther) bin drops to an empty/unloadable graph the caller must skip """
    work_dir = job.fileStore.getLocalTempDir()
    full_vg_path = os.path.join(work_dir, os.path.splitext(os.path.basename(vg_path))[0]) + '.full.vg'
    job.fileStore.readGlobalFile(full_vg_id, full_vg_path)
    out_path = full_vg_path + '.drop'
    graph_event = getOptionalAttrib(findRequiredNode(config.xmlRoot, "graphmap"), "assemblyName", default="_MINIGRAPH_")
    
    cactus_call(parameters=['vg', 'paths', '-d', '-S', graph_event, '-x', full_vg_path], outfile=out_path)

    # a "clean" reference-free haplotype can leave an unplaced (chrOther) bin whose only content is
    # the minigraph, so once that's dropped the graph is empty.  flag an empty/unloadable result --
    # a 0-byte file, a graph vg can't load ("VPKG::load_one: Correct input type not found"), or a
    # valid graph with 0 nodes -- so the caller can skip it instead of handing it to panpatch
    is_empty = os.path.getsize(out_path) == 0
    if not is_empty:
        try:
            node_count = -1
            for line in cactus_call(parameters=['vg', 'stats', '-z', out_path], check_output=True).split('\n'):
                toks = line.split()
                if len(toks) == 2 and toks[0] == 'nodes':
                    node_count = int(toks[1])
            is_empty = node_count == 0
        except RuntimeError:
            is_empty = True
    return job.fileStore.writeGlobalFile(out_path), is_empty
    
def vg_to_gfa(job, options, config, vg_path, vg_id, unchopped=False):
    """ run gfa conversion """
    work_dir = job.fileStore.getLocalTempDir()
    vg_path = os.path.join(work_dir, os.path.basename(vg_path))
    job.fileStore.readGlobalFile(vg_id, vg_path)
    out_path = vg_path + '.unchopped.gfa' if unchopped else vg_path + '.gfa'

    input_path = '-' if unchopped else os.path.basename(vg_path)
    cmd = ['vg', 'convert', '-f', input_path]
    if getOptionalAttrib(findRequiredNode(config.xmlRoot, "graphmap"), "collapse", typeFn=str, default="none") not in ["all", "reference"]:
        cmd += ['-Q', options.reference[0], '-B']
    if unchopped:
        cmd = [['vg', 'mod', '-u', os.path.basename(vg_path)], cmd]
    
    cactus_call(parameters=cmd, outfile=out_path, work_dir=work_dir, job_memory=job.memory)

    return job.fileStore.writeGlobalFile(out_path)

def vg_to_og(job, options, config, vg_path, vg_id):
    """ run odgi conversion """
    work_dir = job.fileStore.getLocalTempDir()
    vg_path = os.path.join(work_dir, os.path.basename(vg_path))
    job.fileStore.readGlobalFile(vg_id, vg_path)
    gfa_path = vg_path + '.gfa'
    graph_event = getOptionalAttrib(findRequiredNode(config.xmlRoot, "graphmap"), "assemblyName", default="_MINIGRAPH_")
    cactus_call(parameters=[['vg', 'convert', '-f', '-W', os.path.basename(vg_path)],
                            ['grep', '-v', '^P	{}'.format(graph_event)]],
                outfile=gfa_path, work_dir=work_dir, job_memory=job.memory)
    og_path = vg_path + '.og'
    cactus_call(parameters=['odgi', 'build', '-g', os.path.basename(gfa_path), '-o',
                            os.path.basename(og_path), '-t', str(job.cores)], work_dir=work_dir, job_memory=job.memory)
    return job.fileStore.writeGlobalFile(og_path)

def make_vg_indexes(job, options, config, gfa_ids, tag="", do_gbz=False, do_snarls=True):
    """ merge of the gfas, then make gbz / snarls / trans

    the merged GFA declares --reference reference-sense, and any graph reference (gref) samples the
    graphs declare.  those are reference-sense wherever vg paths -u made them, and a graph given
    with --vgClip, say, has the ones it was made with, whether or not --gref is given.  left out,
    they would be haplotypes in the gbz, which could not be deconstructed against them.  vg names
    the fragments it cannot trace back to the reference after the sample they came from
    (gref_<sample>), so there can be more than one
    """
    work_dir = job.fileStore.getLocalTempDir()
    vg_paths = []
    merge_gfa_path = os.path.join(work_dir, '{}merged.gfa'.format(tag))

    graph_event = getOptionalAttrib(findRequiredNode(config.xmlRoot, "graphmap"), "assemblyName", default="_MINIGRAPH_")
    
    # merge the gfas
    assert len(options.vg) == len(gfa_ids)
    gfa_paths = []
    gref_samples = []
    for vg_path, gfa_id in zip(options.vg, gfa_ids):
        gfa_path = os.path.join(work_dir, os.path.basename(vg_path) +  '.gfa')
        job.fileStore.readGlobalFile(gfa_id, gfa_path, mutable=True)
        gfa_paths.append(gfa_path)
        with open(gfa_path, 'r') as gfa_file:
            for tok in gfa_file.readline().rstrip('\n').split('\t'):
                if tok.startswith('RS:Z:'):
                    gref_samples += [sample for sample in tok[len('RS:Z:'):].split()
                                     if sample.startswith(GREF_SAMPLE_PREFIX) and sample not in gref_samples]
    for i, (vg_path, gfa_path) in enumerate(zip(options.vg, gfa_paths)):
        if i == 0:
            # make sure RS tag reflects only the reference samples
            cmd = [['head', '-1', gfa_path], ['sed', '-e', '1s/{}//'.format(graph_event)]]
            gfa_header = cactus_call(parameters=cmd, check_output=True).strip().split('\t')
            for j in range(len(gfa_header)):
                if gfa_header[j].startswith('RS:Z:'):
                    gfa_header[j] = 'RS:Z:' + ' '.join(options.reference + gref_samples)
            with open(merge_gfa_path, 'w') as merge_gfa_file:
                merge_gfa_file.write('\t'.join(gfa_header) + '\n')
        # strip out header and minigraph paths
        cmd = ['grep', '-v', r'^H\|^W	{}'.format(graph_event), gfa_path]
        cactus_call(parameters=cmd, outfile=merge_gfa_path, outappend=True, job_memory=job.memory)
        os.remove(gfa_path)
    for gfa_id in gfa_ids:
        job.fileStore.deleteGlobalFile(gfa_id)

    # make the gbz
    if do_gbz:
        gbz_path = os.path.join(work_dir, '{}merged.gbz'.format(tag))
        gbz_cmd = ['vg', 'gbwt', '-G', merge_gfa_path, '--gbz-format', '-g', gbz_path]
        # sanity check to make sure the gbz didn't chop anything
        # skip when using --vgClip/--vgFilter/--vgFull bypass as input graphs may not be chopped
        check_trans = not options.bypass and 0 < getOptionalAttrib(findRequiredNode(config.xmlRoot, "graphmap_join"), "maxNodeLength", typeFn=int, default=-1) <= 1024
        if check_trans:
            trans_path = os.path.join(work_dir, '{}merged.gbz.trans'.format(tag))
            gbz_cmd += ['--translation', trans_path]        
        cactus_call(parameters=gbz_cmd, job_memory=job.memory)
        if check_trans:
            with open(trans_path, 'r') as trans_file:
                for line in trans_file:
                    node_id, trans_id = line.strip().split()[1:3]
                    if node_id != trans_id:
                        raise RuntimeError('GBZ translated {} to {}, but since chopping is enabled this should not have happened. Please report this bug!!'.format(node_id, trans_id))

    # zip the gfa
    cactus_call(parameters=['bgzip', merge_gfa_path, '--threads', str(job.cores)])
    gfa_path = merge_gfa_path + '.gz'

    # make the snarls
    if do_gbz and do_snarls:
        snarls_path = os.path.join(work_dir, '{}merged.snarls'.format(tag))
        snarls_cmd = ['vg', 'snarls', gbz_path, '-T', '-P', options.reference[0], '-t', str(job.cores)]
        cactus_call(parameters=snarls_cmd, outfile=snarls_path, job_memory=job.memory)

    out_dict = { '{}gfa.gz'.format(tag) : job.fileStore.writeGlobalFile(gfa_path) }
    if do_gbz:
        out_dict['{}gbz'.format(tag)] = job.fileStore.writeGlobalFile(gbz_path)
        if do_snarls:
            out_dict['{}snarls'.format(tag)] =  job.fileStore.writeGlobalFile(snarls_path)
    return out_dict

# rewrite a PanSN path name down to the locus, which is what `vg deconstruct -C` uses for CHROM
# and therefore what a reference FASTA header has to be.  a plain sed on SAMPLE#...# only works for
# the 3-field form: 2-field names (SAMPLE#CONTIG, seen on older graphs) do not match it at all and
# come through with the prefix still attached, and 4-field names (SAMPLE#HAP#CONTIG#PHASE) would
# lose the wrong part.  subranges are dropped too, since deconstruct reports base contig names
PANSN_TO_LOCUS_AWK = (r'/^>/ {n = split(substr($0, 2), a, "#"); '
                      r'locus = (n >= 3 ? a[3] : (n == 2 ? a[2] : a[1])); '
                      r'sub(/\[[0-9]+-[0-9]+\]$/, "", locus); print ">" locus; next} {print}')

# the piece of a contig a path is: a vg graph names it with a subrange, [START-END], and a GBZ names a
# reference path's piece by its offset alone, [START] (the one at offset 0 has neither)
PATH_PIECE_RE = re.compile(r'^(.*)\[(\d+)(?:-\d+)?\]$')

def path_locus(path_name):
    """ the locus of a path name, as PANSN_TO_LOCUS_AWK gives it, and the offset of the piece of it the
    path is """
    match = PATH_PIECE_RE.match(path_name)
    base, offset = (match.group(1), int(match.group(2))) if match else (path_name, 0)
    toks = base.split('#')
    return toks[min(len(toks), 3) - 1], offset

def reference_fasta(graph_path, vcf_ref, fa_path, bgzip_threads=None, job_memory=None):
    """ write the contigs of vcf_ref in graph_path (a vg or a GBZ) to fa_path (bgzipped if bgzip_threads
    is given), named as vg deconstruct -C names them.  a contig that is in pieces is put back together,
    each piece at its offset and N between them, so that a site's position in the VCF is its position in
    the FASTA.  only the first reference is never cut: another is in pieces wherever the full phase cut
    an edge it uses (fullStubbify, --delEdgeFilter), and in the clip graph also wherever clipping took
    some of it out """
    bgzip_cmd = [['bgzip', '--threads', str(bgzip_threads)]] if bgzip_threads else []
    offsets = {}
    for path_name in cactus_call(parameters=['vg', 'paths', '-x', graph_path, '-L', '-S', vcf_ref],
                                 check_output=True, job_memory=job_memory).split('\n'):
        if path_name.strip():
            locus, offset = path_locus(path_name.strip())
            offsets.setdefault(locus, []).append(offset)
    in_pieces = set(locus for locus, locus_offsets in offsets.items() if locus_offsets != [0])
    if not in_pieces:
        cactus_call(parameters=[['vg', 'paths', '-x', graph_path, '-S', vcf_ref, '-F'],
                                ['awk', PANSN_TO_LOCUS_AWK]] + bgzip_cmd,
                    outfile=fa_path, job_memory=job_memory)
        return
    RealtimeLogger.info('Putting {} contig(s) of {} back together from the pieces {} has them in: {}'.format(
        len(in_pieces), vcf_ref, os.path.basename(graph_path), ', '.join(sorted(in_pieces)[:10])))
    pieces_path = fa_path + '.pieces'
    cactus_call(parameters=['vg', 'paths', '-x', graph_path, '-S', vcf_ref, '-F'], outfile=pieces_path,
                job_memory=job_memory)
    # the contigs that are whole go straight through, the pieces of the others wait for the end
    pieces = {}
    plain_path = fa_path + '.plain' if bgzip_cmd else fa_path
    with open(pieces_path, 'r') as pieces_file, open(plain_path, 'w') as fa_file:
        locus = None
        for line in pieces_file:
            if line.startswith('>'):
                locus, offset = path_locus(line[1:].split()[0])
                if locus in in_pieces:
                    pieces.setdefault(locus, []).append((offset, []))
                else:
                    fa_file.write('>{}\n'.format(locus))
            elif locus in in_pieces:
                pieces[locus][-1][1].append(line.strip())
            else:
                fa_file.write(line)
        for locus, locus_pieces in pieces.items():
            locus_pieces = [(offset, ''.join(seq_lines)) for offset, seq_lines in locus_pieces]
            seq = bytearray(b'N' * max(offset + len(piece) for offset, piece in locus_pieces))
            for offset, piece in locus_pieces:
                seq[offset:offset + len(piece)] = piece.encode()
            fa_file.write('>{}\n{}\n'.format(locus, seq.decode()))
    os.remove(pieces_path)
    if bgzip_cmd:
        cactus_call(parameters=bgzip_cmd[0] + ['-c', plain_path], outfile=fa_path)
        os.remove(plain_path)

def check_fasta_headers(fa_path, vcf_ref):
    """ fail here, before anything expensive, if the headers are not bare contig names

    a header still carrying '#' will not match the CHROM deconstruct emits, and the only symptom
    is vcfleftshift reporting the contig missing, once every deconstruct, vcfbub and
    vcfwave job has been paid for
    """
    bad = []
    opener = gzip.open if fa_path.endswith('.gz') else open
    with opener(fa_path, 'rt') as fa_file:
        for line in fa_file:
            if line.startswith('>'):
                name = line[1:].strip().split()[0]
                if '#' in name:
                    bad.append(name)
    if bad:
        raise RuntimeError(
            'could not reduce the {} reference path names to bare contig names for the '
            'normalization FASTA: got {} (and {} more). This usually means the graph\'s reference '
            'paths are not valid PanSN (SAMPLE#HAPLOTYPE#CONTIG). vg deconstruct will emit bare '
            'contig names as CHROM, so bcftools norm would not find them.'.format(
                vcf_ref, ', '.join(bad[:3]), max(0, len(bad) - 3)))

def extract_gbz_fasta(job, options, index_dict, tag):
    """ get the reference fasta files from the unclipped gbz so they can be used with bcftools norm
    """
    work_dir = job.fileStore.getLocalTempDir()
    gbz_path = os.path.join(work_dir, tag + os.path.basename(options.outName) + '.gbz')
    job.fileStore.readGlobalFile(index_dict['{}gbz'.format(tag)], gbz_path)

    out_dict = {}
    for vcf_ref in options.vcfReference:
        fa_ref_path = os.path.join(work_dir, vcf_ref + '.fa.gz')
        reference_fasta(gbz_path, vcf_ref, fa_ref_path, bgzip_threads=job.cores, job_memory=job.memory)
        check_fasta_headers(fa_ref_path, vcf_ref)
        out_dict[vcf_ref] = job.fileStore.writeGlobalFile(fa_ref_path)

    return out_dict

def extract_vg_fasta(job, options, vg_ids, vcf_ref=None, gref_fragments=False):
    """ get the reference fasta from per-chromosome vg files for bcftools norm.
    vcf_ref specifies the sample name to extract (default: primary vcfReference).
    gref_fragments says vcf_ref is a gref sample, and asks for its fragments alone, the contigs
    a .gref VCF has its sites on (see gref_fragments_fasta)
    """
    work_dir = job.fileStore.getLocalTempDir()
    if vcf_ref is None:
        vcf_ref = options.vcfReference[0]
    fa_ref_path = os.path.join(work_dir, vcf_ref + '.fa.gz')

    # extract reference paths from each chromosome vg and concatenate
    chrom_fa_paths = []
    for i, vg_id in enumerate(vg_ids):
        vg_path = os.path.join(work_dir, 'chr{}.vg'.format(i))
        job.fileStore.readGlobalFile(vg_id, vg_path)
        chrom_fa_path = os.path.join(work_dir, 'chr{}.fa'.format(i))
        if gref_fragments:
            gref_fragments_fasta(vg_path, vcf_ref, chrom_fa_path)
        else:
            reference_fasta(vg_path, vcf_ref, chrom_fa_path, job_memory=job.memory)
        chrom_fa_paths.append(chrom_fa_path)

    catFiles(chrom_fa_paths, fa_ref_path + '.tmp')
    cactus_call(parameters=['bgzip', '--threads', str(job.cores), '-c', fa_ref_path + '.tmp'],
                outfile=fa_ref_path)
    check_fasta_headers(fa_ref_path, vcf_ref)

    return {vcf_ref: job.fileStore.writeGlobalFile(fa_ref_path)}

def make_xg(job, config, out_name, index_dict, tag='', drop_haplotypes=False):
    """ make the xg from the gbz
    """
    work_dir = job.fileStore.getLocalTempDir()
    gbz_path = os.path.join(work_dir, tag + os.path.basename(out_name) + '.gbz')
    xg_path = os.path.join(work_dir, tag + os.path.basename(out_name) + '.xg')
    job.fileStore.readGlobalFile(index_dict['{}gbz'.format(tag)], gbz_path)

    # make the xg
    xg_cmd = ['vg', 'convert', '-x', gbz_path, '-t', str(job.cores)]
    if drop_haplotypes:
        xg_cmd += ['-H']
    cactus_call(parameters=xg_cmd, outfile=xg_path)

    return { '{}xg'.format(tag) : job.fileStore.writeGlobalFile(xg_path) }

def make_vcf(job, config, options, workflow_phase, input_vg_ids, vcf_ref, vg_ids, ref_fasta_dict, vcftag=None, decon_L=None,
             contig_fai_ids=None, gref_fragments=False):
    """ make the raw vcf with deconstruct. optionally add in the bub and wave vcfs too
    this is done in parallel on each chrom .vg graph

    input_vg_ids, one per vg, are the graphs cactus-align wrote, whose sizes size deconstruct's
    memory as they do every per-chromosome job's (see DECONSTRUCT_MEMORY)

    workflow_phase is the graph type (full, clip or filter) of the vgs: the wave VCF is made if it is
    one of the --vcfwave types

    a decon_L (--vcfL) run adds clustered copies of the raw and bub VCFs beside the unclustered
    ones.  it never makes a wave VCF: -L has already merged away the alleles vcfwave would
    realign

    gref_fragments makes the .gref VCFs, of the sites on the gref fragments: vcf_ref is the gref
    sample of the first reference, and deconstruct keeps only those sites.  contig_fai_ids, one per
    vg, give the fragments' whole lengths, from the graph the gref paths were computed on (see
    compute_gref_paths), for the VCF header
    """
    root_job = Job(walltime=cactus_walltime())
    job.addChild(root_job)
    if vcftag is None:
        vcftag = vcf_ref + '.' + workflow_phase if vcf_ref != options.reference[0] else workflow_phase
    if decon_L is not None:
        # keep clustered VCFs from being mistaken for the normal ones sitting beside them
        vcftag += '.L{}'.format(int(round(decon_L * 100)))
    do_wave = workflow_phase in (options.vcfwave or []) and decon_L is None
    # --indexMemory promises that no job asks for more
    max_mem = options.indexMemory if options.indexMemory else sys.maxsize
    raw_vcf_tbi_ids, bub_vcf_tbi_ids, wave_vcf_tbi_ids = [], [], []
    for i, (vg_path, vg_id, input_vg_id) in enumerate(zip(options.vg, vg_ids, input_vg_ids)):
        deconstruct_job = root_job.addChildJobFn(deconstruct, config, options.outName,
                                                 vcf_ref, vg_id, decon_L,
                                                 tag=os.path.splitext(os.path.basename(vg_path))[0] + '.' + vcftag + '.',
                                                 contig_fai_id=contig_fai_ids[i] if contig_fai_ids else None,
                                                 gref_base=options.reference[0] if gref_fragments else None,
                                                 cores=options.indexCores,
                                                 disk = vg_id.size * 6,
                                                 memory=cactus_clamp_memory(min(vg_memory(input_vg_id.size, DECONSTRUCT_MEMORY),
                                                                                max_mem)),
                                                 walltime=scaled_walltime(DECONSTRUCT_SECS_PER_GB, vg_id.size))

        raw_vcf_id, raw_tbi_id = deconstruct_job.rv(0), deconstruct_job.rv(1)
        raw_vcf_tbi_ids.append((raw_vcf_id, raw_tbi_id))

        if options.vcfbub:
            vcfbub_job = deconstruct_job.addFollowOnJobFn(vcfbub, config, options.outName, vcf_ref,
                                                          raw_vcf_id, raw_tbi_id,
                                                          options.vcfbub,
                                                          ref_fasta_dict,
                                                          tag=os.path.splitext(os.path.basename(vg_path))[0] + '.' + vcftag + '.',
                                                          disk = vg_id.size * 6,
                                                          memory=cactus_clamp_memory(min(VCFBUB_MEMORY, max_mem)),
                                                          walltime=scaled_walltime(VCFBUB_SECS_PER_GB, vg_id.size,
                                                                                   io_multiple=0.5))
            bub_vcf_id, bub_tbi_id = vcfbub_job.rv(0), vcfbub_job.rv(1)
            bub_vcf_tbi_ids.append((bub_vcf_id, bub_tbi_id))

        if do_wave:
            vcfwave_job = deconstruct_job.addFollowOnJobFn(chunked_vcfwave, config, options.outName, vcf_ref,
                                                           raw_vcf_id, raw_tbi_id,
                                                           options.vcfbub,
                                                           ref_fasta_dict,
                                                           tag=os.path.splitext(os.path.basename(vg_path))[0] + '.' + vcftag + '.',
                                                           max_mem=max_mem,
                                                           cores=options.vcfwaveCores,
                                                           disk=vg_id.size * 6,
                                                           memory=cactus_clamp_memory(min(options.vcfwaveMemory, max_mem)),
                                                           walltime=scaled_walltime(CHUNKED_VCFWAVE_SECS_PER_GB,
                                                                                    vg_id.size, io_multiple=0.5))
            wave_vcf_id, wave_tbi_id = vcfwave_job.rv(0), vcfwave_job.rv(1)
            wave_vcf_tbi_ids.append((wave_vcf_id, wave_tbi_id))

    # these feed bcftools concat and the bgzip that fix_vcf_ploidies ends on.  concat is where
    # most of it goes and it stops getting faster at six threads (3.5x at four, 4.5x at six,
    # nothing after), so asking for more than that only makes the job harder to schedule.  the
    # extra 10x of disk is room for the uncompressed copy that pass leaves for bgzip -- reckoned
    # against the graphs like the rest of the request, the VCFs themselves still being promises here
    cat_cores = min(options.indexCores, 6)
    merge_vcf_job = root_job.addFollowOnJobFn(vcf_cat, raw_vcf_tbi_ids, vcftag + '.raw.',
                                              fix_ploidies=True,
                                              cores = cat_cores,
                                              disk = sum(f.size for f in vg_ids) * 26,
                                              memory = cactus_clamp_memory(min(VCF_CAT_MEMORY, max_mem)),
                                              walltime=scaled_walltime(VCF_CAT_SECS_PER_GB,
                                                                       sum(f.size for f in vg_ids),
                                                                       io_multiple=0.125))
    out_dict = {'{}.raw.vcf.gz'.format(vcftag) : merge_vcf_job.rv(0),
                '{}.raw.vcf.gz.tbi'.format(vcftag) : merge_vcf_job.rv(1) }
    if bub_vcf_tbi_ids:
        merge_bub_job = root_job.addFollowOnJobFn(vcf_cat, bub_vcf_tbi_ids, vcftag + '.bub.',
                                                  fix_ploidies=True,
                                                  cores = cat_cores,
                                                  disk = sum(f.size for f in vg_ids) * 26,
                                                  memory = cactus_clamp_memory(min(VCF_CAT_MEMORY, max_mem)),
                                                  walltime=scaled_walltime(VCF_CAT_SECS_PER_GB,
                                                                           sum(f.size for f in vg_ids),
                                                                           io_multiple=0.125))
        out_dict['{}.vcf.gz'.format(vcftag)] = merge_bub_job.rv(0)
        out_dict['{}.vcf.gz.tbi'.format(vcftag)] = merge_bub_job.rv(1)
    if wave_vcf_tbi_ids:
        merge_wave_job = root_job.addFollowOnJobFn(vcf_cat, wave_vcf_tbi_ids, vcftag + '.wave.',
                                                   fix_ploidies=True,
                                                   cores = cat_cores,
                                                   disk = sum(f.size for f in vg_ids) * 26,
                                                   memory = cactus_clamp_memory(min(VCF_CAT_MEMORY, max_mem)),
                                                   walltime=scaled_walltime(VCF_CAT_SECS_PER_GB,
                                                                            sum(f.size for f in vg_ids),
                                                                            io_multiple=0.125))
        out_dict['{}.wave.vcf.gz'.format(vcftag)] = merge_wave_job.rv(0)
        out_dict['{}.wave.vcf.gz.tbi'.format(vcftag)] = merge_wave_job.rv(1)
        
    return out_dict

def index_vcf(vcf_path, rt_log_cmd=True):
    """ Index a bgzipped VCF, trying tabix (.tbi) first and falling back to
    bcftools index (.csi) for chromosomes too large for tabix.
    Returns the path to the index file.
    """
    try:
        cactus_call(parameters=['tabix', '-fp', 'vcf', vcf_path], rt_log_cmd=rt_log_cmd)
        return vcf_path + '.tbi'
    except Exception as e:
        cactus_call(parameters=['bcftools', 'index', '-c', vcf_path], rt_log_cmd=rt_log_cmd)
        return vcf_path + '.csi'

def deconstruct(job, config, out_name, vcf_ref, vg_id, decon_L, tag, contig_fai_id=None, gref_base=None):
    """ make the raw vcf

    gref_base, a reference whose gref sample vcf_ref is, makes a .gref VCF: of the sites on the gref
    fragments alone, as those on the copies of gref_base's contigs are gref_base's own VCF's.
    contig_fai_id, a .fai, gives the fragments' lengths for its header, in place of vg's (see
    compute_gref_paths)
    """ 
    work_dir = job.fileStore.getLocalTempDir()
    vg_path = os.path.join(work_dir, os.path.basename(out_name) + '.' + tag + 'vg')    
    job.fileStore.readGlobalFile(vg_id, vg_path)

    # deconstruct will fail if there are no alt paths.  we check for that here
    #
    # a path only counts as an alt if vg would genotype it as a sample, and vg never does that for
    # a reference-sense path -- not only the one -P selects.  ask vg which those are rather than
    # inferring it: in a gref graph the base reference is reference-sense too, so on a contig that
    # only the reference has (chrEBV in the GRCh38 analysis set) counting it as an alt let this
    # check pass and vg then fail with "No paths other than selected reference(s) found"
    ref_sense_paths = set(p.strip() for p in
                          cactus_call(parameters=['vg', 'paths', '-x', vg_path, '-L', '-R'],
                                      check_output=True).split('\n') if p.strip())
    graph_paths = cactus_call(parameters=['vg', 'paths', '-x', vg_path, '-L'], check_output=True).split('\n')
    alt_paths = []
    ref_paths = []
    for graph_path in graph_paths:
        graph_path = graph_path.strip()
        if graph_path:
            if graph_path.startswith(vcf_ref + '#'):
                ref_paths.append(graph_path)
            elif graph_path not in ref_sense_paths:
                alt_paths.append(graph_path)

    if len(ref_paths) == 0:
        # a graph with gref_base but not its gref paths was not made with --gref, which in bypass
        # mode is all there is to go on, and its .gref VCF would be empty rather than wrong
        if gref_base and any(graph_path.strip().startswith(gref_base + '#') for graph_path in graph_paths):
            raise missing_gref_error(tag.rstrip('.'), gref_base, vcf_ref)
        # this can happen in cases where we specified a seoncd reference but get a contig
        # (dictated bt first reference) where it's not present
        RealtimeLogger.warning('No reference found for {} in {}: VCF generation skipped'.format(vcf_ref, tag))
        return None, None
    if len(alt_paths) == 0:
        # deconstruct will fail, but this can legitimately come up, ex chrEBV in GRCh38 analysis set
        RealtimeLogger.warning('No variants found for {}: VCF generation skipped'.format(ref_paths[0]))
        return None, None

    # should be exactly 1 since we're running chrom by chrom, but leave more relaxed check
    assert len(ref_paths) >= 1

    # make the vcf
    vcf_path = os.path.join(work_dir, os.path.basename(out_name) + '.' + tag + 'raw.vcf.gz')
    # -P names the sample in one argument, but vg >= 1.74 only matches reference-sense paths with
    # it.  only --reference[0] is reference-sense in a per-chromosome graph (hal2vg --refGenomes
    # sets that back in cactus-align, from cactus-pangenome --reference), so a reference that was
    # not one when the graph was built needs -p, which takes paths by name whatever their sense and
    # gives identical output where -P works.  enumerate only when we have to: a gref graph has an
    # _alt path per fragment, tens of thousands of them per chromosome, and the whole command goes
    # to `bash -c` as a single argument that the kernel caps at 128k
    decon_cmd = ['vg', 'deconstruct', vg_path, '-C', '-a', '-t', str(job.cores)]
    if any(ref_path in ref_sense_paths for ref_path in ref_paths):
        decon_cmd += ['-P', vcf_ref]
    else:
        enumerated_len = sum(len(ref_path) + 4 for ref_path in ref_paths)
        if enumerated_len > 100000:
            raise RuntimeError(
                '{} needs its {} reference paths in {} named individually, because none of them is '
                'reference-sense and vg deconstruct will not match those by prefix, but that command '
                'would be {} bytes and the limit is about 128k. Pass {} to --reference when building '
                'the graph so its paths come out reference-sense.'.format(
                    vcf_ref, len(ref_paths), os.path.basename(vg_path), enumerated_len, vcf_ref))
        for ref_path in ref_paths:
            decon_cmd += ['-p', ref_path]
    if decon_L is not None:
        decon_cmd += ['-L', str(decon_L)]
    decon_pipeline = [decon_cmd]
    if gref_base:
        # with -C the CHROM of a site is the bare name of the gref path it is on: keep the fragments'
        decon_pipeline.append(['awk', '-F', '\t', '/^#/ || $1 ~ /_[0-9]+_alt$/'])
    decon_pipeline.append(['bgzip', '--threads', str(job.cores)])
    cactus_call(parameters=decon_pipeline, outfile=vcf_path, job_memory=job.memory)

    # -C asks deconstruct for bare contig names, which is what makes this VCF line up with the
    # reference FASTA and with the other VCFs from the same run.  vg silently overrides it when it
    # sees more than one reference sample or haplotype (deconstructor.cpp get_vcf_header), which
    # happens if any reference-sense path name fails to parse as PanSN -- a malformed gref path is
    # enough.  the result is a VCF whose CHROMs are full PanSN for this chromosome and bare for
    # every other one, which nothing downstream detects.  refuse to ship it
    header_contigs = []
    for line in cactus_call(parameters=['bcftools', 'view', '-h', vcf_path], check_output=True).split('\n'):
        if line.startswith('##contig=<ID='):
            length = re.search(r'[<,]length=(\d+)', line)
            header_contigs.append((line[len('##contig=<ID='):].split(',')[0].rstrip('>'),
                                   int(length.group(1)) if length else None))
    pansn_contigs = [contig for contig, _ in header_contigs if '#' in contig]
    if pansn_contigs:
        raise RuntimeError(
            'vg deconstruct ignored -C and emitted PanSN contig names for {} (e.g. {}). That means it found '
            'more than one reference sample or haplotype among the paths selected for {}, which normally indicates a reference-sense '
            'path whose name is not valid PanSN. The resulting VCF would not match the reference FASTA or the '
            'other VCFs from this run, so it is being rejected rather than written. Check the reference-sense '
            'path names in {} with `vg paths -L`.'.format(
                tag.rstrip('.'), pansn_contigs[0], vcf_ref, os.path.basename(vg_path)))

    # a .gref VCF's header lists the fragments, which are all it has sites on, each with its whole
    # length.  vg gives a contig the length of its last piece in the graph, which in a graph clipped
    # from the one the paths were computed on can be short of the whole fragment.  the lengths in the
    # .fai contig_fai_id gives are put back: those of the graph the paths were computed on, from
    # compute_gref_paths, or in bypass mode those of the graphs the gref FASTA comes from (see
    # gref_contig_fai).  with none, the most of each fragment that is left in this graph.
    # bcftools reheader -f drops the contigs its .fai does not list, so it gets the fragments vg wrote
    if gref_base:
        whole_lengths = {}
        if contig_fai_id:
            fai_path = os.path.join(work_dir, os.path.basename(out_name) + '.' + tag + 'contigs.fai')
            job.fileStore.readGlobalFile(contig_fai_id, fai_path)
            with open(fai_path, 'r') as fai_file:
                for line in fai_file:
                    toks = line.rstrip('\n').split('\t')
                    if len(toks) >= 2:
                        whole_lengths[toks[0]] = int(toks[1])
        else:
            whole_lengths = gref_contig_lengths(vg_path, vcf_ref, job_memory=job.memory)
        new_lengths = [(contig, whole_lengths.get(contig, length)) for contig, length in header_contigs
                       if GREF_FRAGMENT_RE.search(contig)]
        if any(length is None for _, length in new_lengths):
            RealtimeLogger.warning('A contig in the {} VCF header has no length: its contigs are left '
                                   'as vg wrote them'.format(tag.rstrip('.')))
        elif new_lengths != header_contigs:
            header_fai_path = os.path.join(work_dir, os.path.basename(out_name) + '.' + tag + 'header.fai')
            with open(header_fai_path, 'w') as header_fai_file:
                for contig, length in new_lengths:
                    header_fai_file.write('{}\t{}\t0\t0\t0\n'.format(contig, length))
            reheader_path = os.path.join(work_dir, os.path.basename(out_name) + '.' + tag + 'reheader.vcf.gz')
            cactus_call(parameters=['bcftools', 'reheader', '-f', header_fai_path, '-o', reheader_path, vcf_path])
            os.replace(reheader_path, vcf_path)

    tbi_path = index_vcf(vcf_path)

    return job.fileStore.writeGlobalFile(vcf_path), job.fileStore.writeGlobalFile(tbi_path)

def copy_vcf_ids(job, vcf_path):
    """ write a fresh (vcf, tbi) id pair for a VCF already on local disk

    used by the empty-VCF short circuits.  returning the ids they were handed aliased one file
    across the raw/bub/wave branches, and vcf_cat deletes every id it is given, so the first of
    those sibling jobs to run could delete a file the others had not read yet
    """
    tbi_path = vcf_path + '.tbi'
    if not os.path.isfile(tbi_path):
        tbi_path = index_vcf(vcf_path)
    return job.fileStore.writeGlobalFile(vcf_path), job.fileStore.writeGlobalFile(tbi_path)

def gref_sample_name(reference):
    """ the sample name `vg paths -u` gives the graph reference paths it creates

    vg picks this, not cactus; compute_gref_paths checks it really turned up, since a mismatch
    gives empty output rather than an error
    """
    return GREF_SAMPLE_PREFIX + reference

def require_gref_clipping(tool):
    """ refuse a clip-vg or vg clip (tool, as it is run) too old to carry graph reference paths through
    clipping.  such a one does not fail on them: it clips them as genomes of their own and lets them
    keep nodes and edges alive, so the graph comes out other than it would have without them.  one
    that carries them says so in its help, which both print exiting 1 """
    tool_help = cactus_call(parameters=['bash', '-c', '{} -h 2>&1 || true'.format(tool)], check_output=True,
                            rt_log_cmd=False)
    if GREF_SAMPLE_PREFIX not in tool_help:
        raise RuntimeError('{} is too old for --gref: it needs a version that carries graph reference ({}) '
                           'paths through clipping, as its -h says when it does'.format(tool, GREF_SAMPLE_PREFIX))

def missing_gref_error(graph_name, reference, gref_sample):
    """ the error for a graph of a --gref type with no gref paths: in bypass mode, one not made with --gref """
    return RuntimeError(
        '{} has paths of {} but no graph reference paths ({}). With --vgFull, --vgClip or --vgFilter, --gref '
        'names the first of the graph types given that was made with --gref, and these graphs were not'.format(
            graph_name, reference, gref_sample))

def gref_contig_fai(job, options, vg_path, vg_id, gref_sample):
    """ in bypass mode, a .fai of the lengths of the gref contigs in one chromosome's graph of the first
    type given that has gref paths, for the .gref VCF headers: their whole lengths if the paths were
    computed on this graph, and otherwise the most of each that is left in it, as in the gref FASTA,
    which comes from the same graphs.  the graph has to have the gref paths """
    work_dir = job.fileStore.getLocalTempDir()
    vg_path = os.path.join(work_dir, os.path.basename(vg_path))
    job.fileStore.readGlobalFile(vg_id, vg_path)
    contig_lengths = gref_contig_lengths(vg_path, gref_sample, job_memory=job.memory)
    if not contig_lengths:
        # as in deconstruct: a chromosome with no path of the reference has nothing to cover
        graph_paths = cactus_call(parameters=['vg', 'paths', '-x', vg_path, '-L'], check_output=True,
                                  job_memory=job.memory).split('\n')
        if any(graph_path.strip().startswith(options.reference[0] + '#') for graph_path in graph_paths):
            raise missing_gref_error(os.path.basename(vg_path), options.reference[0], gref_sample)
    fai_path = vg_path + '.gref.fai'
    with open(fai_path, 'w') as fai_file:
        for contig, length in contig_lengths.items():
            fai_file.write('{}\t{}\t0\t0\t0\n'.format(contig, length))
    return job.fileStore.writeGlobalFile(fai_path)

def gref_graph_types(options):
    """ the graph types whose graphs have graph reference paths: the --gref type and every type
    clipped from it, of those that are made, or in bypass mode given """
    if not options.gref:
        return []
    phase_order = ['full', 'clip', 'filter']
    types = phase_order[phase_order.index(options.gref):]
    if options.bypass:
        return [t for t in types if t in options.bypass_available_types]
    return [t for t in types if t == 'full' or (t == 'clip' and options.clip) or (t == 'filter' and options.filter)]

# the name vg paths -u gives a gref fragment: the reference contig it hangs off, then _<N>_alt.  with
# vg deconstruct -C it is the CHROM of the fragment's sites, which are all a .gref VCF keeps
GREF_FRAGMENT_RE = re.compile(r'_\d+_alt$')

def gref_path_re(gref_sample):
    """ a gref path's name: its contig is group 1 and the start of the piece of it, if it is in pieces
    (a subrange), group 2 """
    return re.compile(r'^{}#[^#]*#([^#\[]+)(?:#\d+)?(?:\[(\d+)(?:-\d+)?\])?$'.format(re.escape(gref_sample)))

def gref_contig_lengths(vg_path, gref_sample, job_memory=None):
    """ the length of each gref contig of the graph, by name: from the start of its first piece to the
    end of its last, a piece being a subrange of the contig (vg paths -E).  that is its whole length
    in the graph the paths were computed on, where every contig is in one piece, and the most of it
    that is left in a graph clipped from that one """
    gref_paths = cactus_call(parameters=['vg', 'paths', '-x', vg_path, '-E', '-S', gref_sample],
                             check_output=True, job_memory=job_memory)
    name_re = gref_path_re(gref_sample)
    lengths = {}
    for line in gref_paths.split('\n'):
        toks = line.split('\t')
        if len(toks) == 2:
            match = name_re.match(toks[0])
            if not match:
                raise RuntimeError('Graph reference path {} in {} is not named {}#<haplotype>#<contig>'.format(
                    toks[0], os.path.basename(vg_path), gref_sample))
            contig = match.group(1)
            lengths[contig] = max(lengths.get(contig, 0), int(match.group(2) or 0) + int(toks[1]))
    return lengths

def gref_fragments_fasta(vg_path, gref_sample, fa_path):
    """ write the gref fragments of the graph to fa_path, each named for its contig, as a .gref VCF's
    CHROM is.  a fragment in pieces, in a graph clipped from the one it was computed on, is put back
    together: each piece where it was, and N between them, so that a site's position in the VCF is its
    position in the FASTA """
    name_re = gref_path_re(gref_sample)
    names_path = fa_path + '.names'
    with open(names_path, 'w') as names_file:
        for path_name in cactus_call(parameters=['vg', 'paths', '-x', vg_path, '-L', '-S', gref_sample],
                                     check_output=True).split('\n'):
            match = name_re.match(path_name.strip())
            if match and GREF_FRAGMENT_RE.search(match.group(1)):
                names_file.write(path_name.strip() + '\n')
    # the pieces of each contig, (start, sequence), in the order vg lists the contigs
    pieces = {}
    if os.path.getsize(names_path) > 0:
        pieces_path = fa_path + '.pieces'
        cactus_call(parameters=['vg', 'paths', '-x', vg_path, '-F', '-p', names_path], outfile=pieces_path)
        name, seq_lines = None, []
        def add_piece():
            if name is not None:
                match = name_re.match(name)
                if not match:
                    raise RuntimeError('vg paths -F wrote a graph reference path {} from {} that is not named '
                                       '{}#<haplotype>#<contig>'.format(name, os.path.basename(vg_path), gref_sample))
                pieces.setdefault(match.group(1), []).append((int(match.group(2) or 0), ''.join(seq_lines)))
        with open(pieces_path, 'r') as pieces_file:
            for line in pieces_file:
                line = line.rstrip('\n')
                if line.startswith('>'):
                    add_piece()
                    name, seq_lines = line[1:].split()[0], []
                else:
                    seq_lines.append(line.strip())
        add_piece()
        os.remove(pieces_path)
    with open(fa_path, 'w') as fa_file:
        for contig, contig_pieces in pieces.items():
            seq = bytearray(b'N' * max(start + len(piece) for start, piece in contig_pieces))
            for start, piece in contig_pieces:
                seq[start:start + len(piece)] = piece.encode()
            fa_file.write('>{}\n{}\n'.format(contig, seq.decode()))

def vcfbub(job, config, out_name, vcf_ref, vcf_id, tbi_id, max_ref_allele, fasta_ref_dict, tag):
    """ make the vcfbub vcf

    .gref VCFs, of the sites on the gref fragments, go through here unchanged.  vg counts LV within
    each reference contig, so a fragment's own top-level sites are at LV=0 just like the
    reference's, and --max-level 0 keeps the same ones of them it would from a VCF of the whole graph
    """
    if vcf_id is None:
        return None, None

    work_dir = job.fileStore.getLocalTempDir()
    vcf_path = os.path.join(work_dir, os.path.basename(out_name) + '.' + tag + 'raw.vcf.gz')
    job.fileStore.readGlobalFile(vcf_id, vcf_path)
    job.fileStore.readGlobalFile(tbi_id, vcf_path + '.tbi')

    # short circuit on empty file (note zcat -> head exits 141, so we can't use cactus_call)
    if int(subprocess.check_output('gzip -dc {} | grep -v ^# | head | wc -l'.format(vcf_path),
                                   shell=True).decode('utf-8').strip()) == 0:
        # hand back an independent copy, not the input ids: vcf_cat deletes every id it is given
        # and the raw/bub/wave cat jobs are siblings, so aliasing them lets one delete a file
        # another has not read yet
        return copy_vcf_ids(job, vcf_path)

    vcfbub_path = os.path.join(work_dir, os.path.basename(out_name) + '.' + tag + 'bub.vcf.gz')
    assert max_ref_allele
    bub_cmd = [['vcfbub', '--input', vcf_path, '--max-ref-length', str(max_ref_allele), '--max-level', '0']]
    if getOptionalAttrib(findRequiredNode(config.xmlRoot, "graphmap_join"), "filterAC0", typeFn=bool, default=False):
        # MAX() because these records are still multi-allelic: bcftools ORs over Number=A fields,
        # so a plain AC=0 would drop the whole site over one unsupported allele, taking the
        # supported ones with it
        bub_cmd.append(['bcftools', 'view', '-e', 'MAX(AC)=0'])
        # ...but -e only decides whether to emit the row, so the unsupported alleles are still
        # sitting in the ones it keeps.  -a drops them, and since vg declares AC/AF Number=A and
        # AT Number=R, bcftools subsets all three in step with ALT and renumbers the GT indices.
        # AN/NS stay right without a fixup pass: trimming changes which alleles ALT lists, not
        # which samples are called.  this matters most at the big tangled sites, where a bubble
        # can carry hundreds of traversals and one called genotype
        #
        # order is load-bearing.  -a first would trim every allele off an all-unsupported site,
        # leaving ALT=. with no AC at all -- and MAX(AC)=0 does not match a missing tag, so the
        # empty record would survive the filter that exists to remove it
        bub_cmd.append(['bcftools', 'view', '-a'])
    bub_cmd.append(['bgzip'])
    cactus_call(parameters = bub_cmd, outfile = vcfbub_path)

    tbi_path = index_vcf(vcfbub_path)

    bub_vcf_id = job.fileStore.writeGlobalFile(vcfbub_path)
    bub_tbi_id = job.fileStore.writeGlobalFile(tbi_path)

    if fasta_ref_dict is not None and \
       getOptionalAttrib(findRequiredNode(config.xmlRoot, "graphmap_join"), "bcftoolsNorm", typeFn=bool, default=False):
        norm_job = job.addChildJobFn(vcfnorm, config, vcf_ref, bub_vcf_id, vcfbub_path, bub_tbi_id, fasta_ref_dict,
                                     disk=bub_vcf_id.size * 6,
                                     walltime=scaled_walltime(VCFNORM_BUB_SECS_PER_GB, bub_vcf_id.size,
                                                              io_multiple=6))
        return norm_job.rv()
    else:
        return bub_vcf_id, bub_tbi_id


def vcfnorm(job, config, vcf_ref, vcf_id, vcf_path, tbi_id, fasta_ref_dict):
    """ split, left-align with vcfleftshift, and run merge_duplicates.py """
    if vcf_id is None:
        return None, None
    work_dir = job.fileStore.getLocalTempDir()
    vcf_path = os.path.join(work_dir, os.path.basename(vcf_path))
    job.fileStore.readGlobalFile(vcf_id, vcf_path)
    job.fileStore.readGlobalFile(tbi_id, vcf_path + '.tbi')
    fa_ref_path = os.path.join(work_dir, vcf_ref + '.fa.gz')
    job.fileStore.readGlobalFile(fasta_ref_dict[vcf_ref], fa_ref_path)

    norm_path = os.path.join(work_dir, 'norm.' + os.path.basename(vcf_path))
    cactus_call(parameters=['bcftools', 'view', '-h', '-Oz', vcf_path], outfile=norm_path)
    view_cmd = ['bcftools', 'view', '-H']
    if getOptionalAttrib(findRequiredNode(config.xmlRoot, "graphmap_join"), "filterAC0", typeFn=bool, default=False):
        view_cmd += ['-e', 'AC=0']
    # left-align with vcfleftshift rather than bcftools norm -f.  norm -f places each record by the
    # reference alone, so it can slide an insertion onto the base of a SNP the same haplotype
    # carries (which merge_duplicates.py then fuses into one SNP+indel allele, losing the SNP), or
    # a deletion across that haplotype's own SNPs.  vcfleftshift trims and shifts the same way,
    # but stops an indel before it reaches another variant on one of its haplotypes.
    # it needs sorted input, which vcfwave's output is not, and moving records can unsort them
    # again.  the two sorts are separate calls, with the sorted records compressed in between,
    # so that their temporary files never take up disk at the same time
    sorted_path = os.path.join(work_dir, 'sorted.' + os.path.basename(vcf_path))
    cactus_call(parameters=[['bcftools', 'norm', '-m', '-any', vcf_path],
                            view_cmd,
                            ['sort', '-k1,1', '-k2,2n', '-s', '-T', work_dir],
                            ['bgzip']], outfile=sorted_path)
    cactus_call(parameters=[['bgzip', '-dc', sorted_path],
                            ['vcfleftshift', '-f', fa_ref_path],
                            ['sort', '-k1,1', '-k2,2n', '-s', '-T', work_dir],
                            ['bgzip']], outfile=norm_path, outappend=True)
    os.remove(sorted_path)
    merge_duplicates_opts = getOptionalAttrib(findRequiredNode(config.xmlRoot, "graphmap_join"), "mergeDuplicatesOptions", typeFn=str, default=None)
    if merge_duplicates_opts not in [None, "0"]:
        merge_path = os.path.join(work_dir, 'merge.' + os.path.basename(vcf_path))
        merge_cmd = ['merge_duplicates.py', '-i', norm_path, '-o', merge_path]
        if merge_duplicates_opts:
            merge_cmd += merge_duplicates_opts.split(' ')
        cactus_call(parameters=merge_cmd)
        norm_path = merge_path

    # join the biallelic records back into multiallelic ones.  "sameref" (the default) joins only the
    # records at a position that share a REF (see join_same_ref_records()); "any" and "both" are
    # bcftools norm -m +any / +both, which pad every allele at a position to its longest REF, so that
    # a SNP or small indel starting where a long deletion does is written as kilobases of REF and
    # ALT; "none" leaves the records biallelic
    join_mode = getOptionalAttrib(findRequiredNode(config.xmlRoot, "graphmap_join"), "vcfJoinMultiallelic",
                                  typeFn=str, default="sameref")
    if join_mode not in ['sameref', 'any', 'both', 'none']:
        raise RuntimeError('vcfJoinMultiallelic must be one of sameref, any, both or none, not "{}"'.format(join_mode))

    # the AC=0 filter above runs before merge_duplicates.py, which then makes AC=0 records of its
    # own: when it concatenates, say, a SNP and an insertion at the same position on one haplotype,
    # it moves those haplotypes onto the new allele but still writes both source records out.  the
    # join would turn every record nobody carries any more into an ALT of the site.
    # merge_duplicates.py writes biallelic records and recomputes their AC, so a plain AC=0 is exact
    filter_ac0 = merge_duplicates_opts not in [None, "0"] and \
        getOptionalAttrib(findRequiredNode(config.xmlRoot, "graphmap_join"), "filterAC0", typeFn=bool, default=False)

    multi_path = os.path.join(work_dir, 'multi.' + os.path.basename(vcf_path))
    if join_mode in ['any', 'both']:
        postmerge_cmd = [['bcftools', 'norm', '-m', '+' + join_mode, norm_path]]
        if filter_ac0:
            postmerge_cmd = [['bcftools', 'view', '-e', 'AC=0', norm_path],
                             ['bcftools', 'norm', '-m', '+' + join_mode, '-']]
    else:
        if filter_ac0:
            filter_path = os.path.join(work_dir, 'filter.' + os.path.basename(vcf_path))
            cactus_call(parameters=['bcftools', 'view', '-e', 'AC=0', '-Oz', '-o', filter_path, norm_path])
            norm_path = filter_path
        if join_mode == 'sameref':
            join_path = os.path.join(work_dir, 'join.' + os.path.basename(vcf_path))
            join_same_ref_records(norm_path, join_path)
            norm_path = join_path
        postmerge_cmd = [['bgzip', '-dc', norm_path]]
    if merge_duplicates_opts not in [None, "0"]:
        # note, we use vcffixup to fix up AC, AF, NS tags.  bcftools +fill-tags is about 1000 times faster
        # and does more, but isn't in the static binary being delivered with cactus so am using vcflib
        # for now (it's not in the binary either, but is already necessary for vcfwave)
        postmerge_cmd.append(['vcffixup', '-'])
    postmerge_cmd.append(['bgzip'])
    cactus_call(parameters=postmerge_cmd, outfile=multi_path)

    tbi_path = index_vcf(multi_path)

    job.fileStore.deleteGlobalFile(vcf_id)
    job.fileStore.deleteGlobalFile(tbi_id)

    return job.fileStore.writeGlobalFile(multi_path), job.fileStore.writeGlobalFile(tbi_path)

def join_same_ref_records(in_vcf_path, out_vcf_path):
    """ join the records at each position that share a REF into one multiallelic record, the way
    bcftools norm -m +any joins records, but leave records with different REFs at a position apart.

    -m +any joins every record at a position, so a SNP or small insertion that starts where a long
    deletion does is padded to that deletion's REF: a 1 bp change written as kilobases of REF and
    ALT, which a plain split (bcftools norm -m -any without -f) leaves as it is.  records that share
    a REF need no padding, so joining only those leaves every allele as small as vcfleftshift made
    it.  the cost is that a position can have more than one record (deletions of different lengths,
    say): a VCF may have those, and they overlap no more than the records starting at different
    positions inside a deletion already do.

    the join follows bcftools' merge_biallelics_to_multiallelic() (vcfnorm.c), so that where all the
    records at a position share a REF the output is what -m +any writes:
      QUAL is the largest; ID is the first record's, with each other record's added if not there;
      FILTER is the first record's plus the other records' filters other than PASS;
      INFO has the first record's keys.  Number=A and Number=R values are gathered per allele (for
      numbers, the first record's and then each later record's own alleles; for strings, from every
      record) and anything else is the first record's value;
      GT takes each later record's alleles into the first record's, never writing a missing allele
      over anything or a ref allele over anything but missing.  a haplotype that already has an ALT
      is a conflict, and its new allele goes to the first slot holding ref or missing, unphased.
    only GT is merged: a group with any other FORMAT field, or an INFO field of Number=G, is written
    out unjoined.  the input is a sorted VCF, plain or gzipped, and the output is gzipped (at level
    1, since bgzip -dc reads it once more to recompress it)
    """
    info_header_re = re.compile(rb'^##INFO=<ID=([^,>]+),Number=([^,>]+),Type=([^,>]+)')
    info_defs = {}

    def open_read(path):
        return gzip.open(path, 'rb') if path.endswith('.gz') else open(path, 'rb')

    def info_items(info):
        if info == b'.':
            return []
        items = []
        for kv in info.split(b';'):
            key, eq, val = kv.partition(b'=')
            items.append((key, val if eq else None))
        return items

    def add_id(ids, new_id):
        # htslib's bcf_add_id(): new_id is added unless it is already there as whole ;-separated entries
        if ids == b'.':
            return new_id
        start = 0
        while True:
            i = ids.find(new_id, start)
            if i < 0:
                break
            end = i + len(new_id)
            if (end == len(ids) or ids[end:end+1] == b';') and (i == 0 or ids[i-1:i] == b';'):
                return ids
            start = i + 1
        return ids + b';' + new_id

    def parse_gt(gt):
        # [allele, phased] per slot, allele -1 for missing.  as in htslib, the first slot is unphased
        slots = []
        phased = False
        start = 0
        for i in range(len(gt) + 1):
            if i == len(gt) or gt[i] in b'|/':
                allele = gt[start:i]
                slots.append([-1 if allele == b'.' else int(allele), phased])
                if i < len(gt):
                    phased = gt[i:i+1] == b'|'
                start = i + 1
        return slots

    def format_gt(slots):
        out = []
        for k, slot in enumerate(slots):
            if slot is None:
                break
            if k > 0:
                out.append(b'|' if slot[1] else b'/')
            out.append(b'.' if slot[0] < 0 else str(slot[0]).encode())
        return b''.join(out)

    def join_rows(rows):
        """ the joined line for rows (lists of fields) that share CHROM, POS and REF, or None to
        write them unjoined """
        has_format = [len(row) > 8 for row in rows]
        if any(has_format) and (not all(has_format) or any(row[8] != b'GT' for row in rows)):
            return None
        if any(row[4] == b'.' for row in rows):
            return None

        # the joined ALTs, and for each row a map from its allele indexes to the joined ones
        alts = rows[0][4].split(b',')
        maps = [list(range(len(alts) + 1))]
        for row in rows[1:]:
            allele_map = [0]
            for alt in row[4].split(b','):
                if alt in alts:
                    allele_map.append(alts.index(alt) + 1)
                else:
                    alts.append(alt)
                    allele_map.append(len(alts))
            maps.append(allele_map)

        qual = b'.'
        best = None
        for row in rows:
            if row[5] != b'.' and (best is None or float(row[5]) > best):
                best, qual = float(row[5]), row[5]

        ids = rows[0][2]
        for row in rows[1:]:
            if row[2] != b'.':
                ids = add_id(ids, row[2])

        filters = [] if rows[0][6] == b'.' else rows[0][6].split(b';')
        for row in rows[1:]:
            for flt in ([] if row[6] == b'.' else row[6].split(b';')):
                if flt != b'PASS' and flt not in filters:
                    filters = [flt] if filters == [b'PASS'] else filters + [flt]

        infos = [dict(info_items(row[7])) for row in rows]
        joined_info = []
        for key, val in info_items(rows[0][7]):
            number, info_type = info_defs.get(key, (b'.', b'String'))
            if val is None or info_type == b'Flag':
                joined_info.append(key)
            elif number == b'G':
                return None
            elif number in [b'A', b'R']:
                skip = 1 if number == b'A' else 0
                vals = [b'.'] * (len(alts) + 1 - skip)
                if info_type in [b'Integer', b'Float']:
                    # bcftools takes the numbers from the first record, then each later one over its alleles
                    first_vals = val.split(b',')
                    if len(first_vals) != len(maps[0]) - skip:
                        return None
                    vals[:len(first_vals)] = first_vals
                    sources = zip(infos[1:], maps[1:])
                else:
                    # and strings from every record
                    sources = zip(infos, maps)
                for info, allele_map in sources:
                    if info.get(key) is None:
                        continue
                    row_vals = info[key].split(b',')
                    if info_type in [b'Integer', b'Float'] and len(row_vals) != len(allele_map) - skip:
                        return None
                    for j in range(skip, min(len(allele_map), len(row_vals) + skip)):
                        vals[allele_map[j] - skip] = row_vals[j - skip]
                joined_info.append(key + b'=' + b','.join(vals))
            else:
                joined_info.append(key + b'=' + val)

        fields = [rows[0][0], rows[0][1], ids, rows[0][3], b','.join(alts), qual,
                  b';'.join(filters) if filters else b'.', b';'.join(joined_info) if joined_info else b'.']

        if has_format[0]:
            # htslib's genotype arrays: every sample padded to the record's widest ploidy with a
            # vector-end (None here), which is where printing a genotype stops
            def gt_arrays(row):
                gts = [parse_gt(gt.partition(b':')[0]) for gt in row[9:]]
                width = max(len(gt) for gt in gts)
                return [gt + [None] * (width - len(gt)) for gt in gts], width

            dest, dest_width = gt_arrays(rows[0])
            for row, allele_map in zip(rows[1:], maps[1:]):
                src, src_width = gt_arrays(row)
                ploidy_changed = dest_width != src_width
                width = max(dest_width, src_width)
                for gts in (dest, src):
                    for gt in gts:
                        gt.extend([None] * (width - len(gt)))
                dest_width = width
                for gt, gt2 in zip(dest, src):
                    for k2 in range(width):
                        if gt2[k2] is None:
                            if ploidy_changed and gt[k2] is not None and gt[k2][0] < 0:
                                gt[k2] = None
                            break
                        allele = gt2[k2][0]
                        if allele < 0:
                            continue
                        if allele == 0 and gt[k2] is not None and gt[k2][0] >= 0:
                            continue
                        joined_allele = allele_map[allele]
                        if gt[k2] is None or gt[k2][0] <= 0:
                            gt[k2] = [joined_allele, gt[k2] is not None and gt[k2][1]]
                        else:
                            for k in range(width):
                                if gt[k] is None or gt[k][0] <= 0:
                                    gt[k] = [joined_allele, False]
                                    break
            fields.append(b'GT')
            fields += [format_gt(gt) for gt in dest]

        return b'\t'.join(fields) + b'\n'

    def write_position(lines, out_file):
        if len(lines) == 1:
            out_file.write(lines[0])
            return
        # the records at this position, grouped by REF in the order they first appear
        groups = {}
        for line in lines:
            row = line.rstrip(b'\n').split(b'\t')
            groups.setdefault(row[3], []).append((line, row))
        for group in groups.values():
            joined = join_rows([row for line, row in group]) if len(group) > 1 else None
            if joined is not None:
                out_file.write(joined)
            else:
                for line, row in group:
                    out_file.write(line)

    with open_read(in_vcf_path) as in_file, gzip.open(out_vcf_path, 'wb', compresslevel=1) as out_file:
        position = None
        lines = []
        for line in in_file:
            if line.startswith(b'#'):
                match = info_header_re.match(line)
                if match:
                    info_defs[match.group(1)] = (match.group(2), match.group(3))
                out_file.write(line)
                continue
            if not line.endswith(b'\n'):
                line += b'\n'
            # CHROM and POS, the bytes up to the second tab
            line_position = line[:line.index(b'\t', line.index(b'\t') + 1)]
            if line_position != position:
                if lines:
                    write_position(lines, out_file)
                position = line_position
                lines = []
            lines.append(line)
        if lines:
            write_position(lines, out_file)

def fix_vcf_ploidies(in_vcf_path, out_vcf_path, threads=1):
    """ since we're deconstructing chromosomes independently, we can have cases where a sample
    is haploid in one chromosome (ex Y) but diploid in other chromosomes.  this will almost
    certainly upset some downstream tools, which will be expecting consistent ploidies
    across the whole vcf (which you would get if deconstructing the whole genome at once).
    this function smooths it over, by doing two scans. 1) find the max ploidy of each sample
    2) add dots to each GT to make sure each line gets this ploidy

    text rather than pysam: a record object per sample dominated the runtime (~1.8k records/s,
    hours for one vcf_cat)

    both scans key off a line's ploidy *signature* rather than walking its samples: the ploidy
    of every column is fixed by where the '|' and '/' separators fall, and a whole-genome VCF
    only ever holds a handful of distinct separator patterns (one for the autosomes, one or two
    more for the sex chromosomes).  reducing the sample columns to that pattern is a single
    C-level pass over the line, so the per-sample python loops run once per distinct signature
    instead of once per record -- ~10x on the scan and an identical result
    """
    # read with gzip rather than pysam.BGZFile: the latter strips the line terminator on
    # iteration, and this relies on passing untouched lines straight through.  gzip reads bgzf fine
    def open_read(path):
        return gzip.open(path, 'rb') if path.endswith('.gz') else open(path, 'rb')

    # pass 2 leaves its output uncompressed for bgzip to pick up at the bottom, the same trade
    # open_gfa_for_rename() makes: compressing in this process (pysam.BGZFile, like python's gzip)
    # is single threaded, ~16 MB/s, and with the scans above no longer costing anything it is
    # what the pass now spends its time on.  it buys that with room for the raw copy on disk
    raw_out_path = out_vcf_path[:-3] if out_vcf_path.endswith('.gz') else out_vcf_path

    # strip a line's sample columns down to just the separators that decide ploidy: '\t' between
    # samples, ':' ending the GT subfield, and '|' and '/' within it (folded together, since only
    # how many there are matters).  translate() checks the delete set against the original byte,
    # so '/' has to survive it to reach the table
    sep_table = bytes.maketrans(b'/', b'|')
    sep_drop = bytes(b for b in range(256) if b not in b'\t:|/')

    def signature_ploidies(sig):
        """ per-sample ploidy of a signature.  the VCF spec requires GT to be the first FORMAT
        subfield, so partition() takes it without building a list.  called once per distinct
        signature, so it is free to be a helper rather than inlined """
        return [gt.partition(b':')[0].count(b'|') + 1 for gt in sig.split(b'\t')]

    # pass 1: the widest genotype each sample column is ever given, and the narrowest, so that
    # the common case of nothing needing to change can skip the rewrite entirely
    max_ploidy = []
    min_ploidy = []
    seen_sigs = set()
    with open_read(in_vcf_path) as in_file:
        for line in in_file:
            if line.startswith(b'#'):
                if line.startswith(b'#CHROM'):
                    n_samples = max(0, len(line.rstrip().split(b'\t')) - 9)
                    max_ploidy = [0] * n_samples
                    min_ploidy = [1 << 30] * n_samples
                continue
            # maxsplit stops once the sample columns are reached: they stay one blob for
            # translate(), and the fields before them are never looked at past FORMAT
            toks = line.split(b'\t', 9)
            if len(toks) < 10:
                continue
            if not (toks[8] == b'GT' or toks[8].startswith(b'GT:')):
                raise RuntimeError('cannot fix ploidies in {}: FORMAT is "{}", but the VCF spec '
                                   'requires GT to come first'.format(in_vcf_path,
                                                                      toks[8].decode('utf-8', 'replace')))
            sig = toks[9].translate(sep_table, sep_drop)
            # a repeat signature carries the ploidies of one already folded in, so it cannot
            # move either bound
            if sig in seen_sigs:
                continue
            seen_sigs.add(sig)
            for i, ploidy in enumerate(signature_ploidies(sig)):
                if ploidy > max_ploidy[i]:
                    max_ploidy[i] = ploidy
                if ploidy < min_ploidy[i]:
                    min_ploidy[i] = ploidy

    # nothing is short, so pass 2 would copy the input through unchanged line by line
    if all(lo == hi for lo, hi in zip(min_ploidy, max_ploidy)):
        shutil.copyfile(in_vcf_path, out_vcf_path)
        return

    # pass 2: pad every short genotype out to that width.  a signature fixes how much padding
    # each column needs, so cache that per signature -- None for the signatures that are already
    # at full width, which on a whole-genome VCF is nearly every line
    pads_by_sig = {}
    unseen = object()
    with open_read(in_vcf_path) as in_file, open(raw_out_path, 'wb') as out_file:
        for line in in_file:
            if line.startswith(b'#') or not max_ploidy:
                out_file.write(line)
                continue
            toks = line.split(b'\t', 9)
            if len(toks) < 10:
                out_file.write(line)
                continue
            sig = toks[9].translate(sep_table, sep_drop)
            pads = pads_by_sig.get(sig, unseen)
            if pads is unseen:
                pads = [hi - ploidy for hi, ploidy in zip(max_ploidy, signature_ploidies(sig))]
                if not any(pad > 0 for pad in pads):
                    pads = None
                pads_by_sig[sig] = pads
            if pads is None:
                out_file.write(line)
                continue
            toks = line.rstrip(b'\n').split(b'\t')
            for i, pad in enumerate(pads):
                if pad > 0:
                    # pysam set .phased when it padded, which rewrote the whole genotype's
                    # separators; keep doing that so the output matches the old behaviour.
                    # field[len(gt):] is the untouched remainder, leading ':' included
                    field = toks[9 + i]
                    gt = field.partition(b':')[0]
                    toks[9 + i] = gt.replace(b'/', b'|') + b'|.' * pad + field[len(gt):]
            out_file.write(b'\t'.join(toks) + b'\n')

    if raw_out_path != out_vcf_path:
        # no filename argument: bgzip given one compresses in place, writing raw_out_path.gz and
        # deleting the original, so out_vcf_path would get an empty stdout and the remove below
        # would fail.  it has to stay a stdin/stdout filter, as in minigraph_gfa_to_pansn
        cactus_call(parameters=['bgzip', '--threads', str(threads)], infile=raw_out_path,
                    outfile=out_vcf_path)
        os.remove(raw_out_path)

def check_vcfwave(job):
    """ check to make sure vcfwave is installed """
    try:
        cactus_call(parameters=['vcfwave', '-h'])
    except:
        raise RuntimeError('--vcfwave option used, but vcfwave could not be run from PATH. vcfwave is in the bin/ directory of the cactus binary release and in the cactus Docker image. In a source checkout, the ./build-tools/downloadVCFWave script (run from the cactus/ directory) builds it into bin/.')

    version = None
    try:
        version_string = cactus_call(parameters=['python3', '--version'], check_output=True)
        version = version_string.strip().split()[1].split('.')
    except:
        pass
    if version and (int(version[0]) < 3 or int(version[1]) < 10):
        raise RuntimeError('--vcfwave option requires python 3.10 or newer (for compatibility with merge_duplicates.py). Using --binaresMode docker or running within the released Cactus docker image will work around this')

def check_vcffixup(job):
    """ check to make sure vcffixup is installed """
    try:
        cactus_call(parameters=[['echo', '##fileformat=VCFv4.2'], ['vcffixup', '-']])
    except:
        raise RuntimeError('vcf normalization with merge_duplicates enabled, but vcffixup (used in postprocessing) could not be run from PATH. vcffixup is in the bin/ directory of the cactus binary release and in the cactus Docker image. In a source checkout, the ./build-tools/downloadVCFWave script (run from the cactus/ directory) builds it into bin/.')

def check_vcfleftshift(job):
    """ check to make sure vcfleftshift is installed """
    try:
        cactus_call(parameters=['vcfleftshift', '-h'])
    except:
        raise RuntimeError('vcf normalization enabled, but vcfleftshift (used to left-align indels) could not be run from PATH. vcfleftshift is in the bin/ directory of the cactus binary release and in the cactus Docker image. In a source checkout, the ./build-tools/downloadVCFWave script (run from the cactus/ directory) builds it into bin/.')

def chunked_vcfwave(job, config, out_name, vcf_ref, vcf_id, tbi_id, max_ref_allele, fasta_ref_dict, tag,
                    max_mem=sys.maxsize):
    """ run vcfwave in parallel chunks.  max_mem is --indexMemory, which no job may ask for more than """
    if vcf_id is None:
        return None, None

    work_dir = job.fileStore.getLocalTempDir()
    vcf_path = os.path.join(work_dir, os.path.basename(out_name) + '.' + vcf_ref + '.' + tag + 'raw.vcf.gz')
    job.fileStore.readGlobalFile(vcf_id, vcf_path)
    job.fileStore.readGlobalFile(tbi_id, vcf_path + '.tbi')

    # short circuit on empty file (note zcat -> head exits 141, so we can't use cactus_call)
    if int(subprocess.check_output('gzip -dc {} | grep -v ^# | head | wc -l'.format(vcf_path),
                                   shell=True).decode('utf-8').strip()) == 0:
        # hand back an independent copy, not the input ids: vcf_cat deletes every id it is given
        # and the raw/bub/wave cat jobs are siblings, so aliasing them lets one delete a file
        # another has not read yet
        return copy_vcf_ids(job, vcf_path)

    # run vcfbub using original HPRC recipe
    # allele splitting added here as vcfwave has history of trouble with multi-allelic sites
    vcfbub_path = os.path.join(work_dir, os.path.basename(out_name) + '.' + vcf_ref + '.' + tag + 'bub.vcf.gz')
    bub_cmd = [['vcfbub', '--input', vcf_path, '-l', '0', '-a', str(max_ref_allele)],
               ['bcftools', 'annotate', '-x', 'INFO/AT'],
               ['bcftools', 'norm', '-m', '-any']]
    if getOptionalAttrib(findRequiredNode(config.xmlRoot, "graphmap_join"), "filterAC0", typeFn=bool, default=False):
        bub_cmd.append(['bcftools', 'view', '-e', 'AC=0'])
    bub_cmd.append(['bgzip', '--threads', str(job.cores)])
    cactus_call(parameters=bub_cmd, outfile=vcfbub_path)

    # count the lines in the vcf
    lines = int(cactus_call(parameters=[['bcftools', 'view', '-H', vcfbub_path], ['wc', '-l']], check_output=True).strip())

    # get the chunk size
    chunk_lines = getOptionalAttrib(findRequiredNode(config.xmlRoot, "graphmap_join"), "vcfwaveChunkLines", typeFn=int, default=None)
    # "<= 0 to disable chunking" per the config, but a negative value used to sail through the
    # truthiness checks below and give one chunk -- and so one vcfwave job -- per VCF record
    if chunk_lines is not None and chunk_lines <= 0:
        chunk_lines = None
    # sanity check
    if chunk_lines and lines / chunk_lines >= 1000:
        chunk_lines = int(lines / 1000)
        
    # make a bunch of chunks, storing their paths here
    chunk_paths = []
    if chunk_lines and lines > chunk_lines:
        header_path = os.path.join(work_dir, 'header.vcf')
        cactus_call(parameters=['bcftools', 'view', '-h', vcfbub_path], outfile=header_path)
        with gzip.open(vcfbub_path, 'rb') as bubfile:
            chunk_file = None
            i = 0
            for line in bubfile:
                line = line.decode()
                if line.startswith('#'):
                    continue
                if i % chunk_lines == 0:
                    chunk_path = os.path.join(work_dir, os.path.basename(out_name) + '.' +
                                              vcf_ref + tag + 'chunk{}.vcf'.format(len(chunk_paths)))
                    if chunk_file:
                        chunk_file.close()
                        cactus_call(parameters=['bgzip', chunk_paths[-1], '--threads', str(job.cores)])
                        chunk_paths[-1] += '.gz'                               
                    shutil.copy(header_path, chunk_path)
                    chunk_file = open(chunk_path, 'a')
                    chunk_paths.append(chunk_path)
                chunk_file.write(line)
                i += 1
            assert chunk_file
            chunk_file.close()
            cactus_call(parameters=['bgzip', chunk_paths[-1], '--threads', str(job.cores)])
            chunk_paths[-1] += '.gz'
    else:
        # no chunks, just use the original
        chunk_paths = [vcfbub_path]
            
    # distribute on the chunks
    root_job = Job(walltime=cactus_walltime())
    job.addChild(root_job)
    chunk_vcf_tbi_ids = []
    for chunk_path in chunk_paths:
        chunk_id = job.fileStore.writeGlobalFile(chunk_path)
        # 800x the chunk covers the bulk of the distribution, but peak RSS really tracks the
        # longest alleles vcfwave realigns rather than the chunk's bytes, and each thread pays
        # that separately -- so the floor catches the tail and scales per thread.  no chunk of
        # two whole-genome HPRC runs, at 24 and 32 threads, exceeded these values.  at 8 threads
        # (the v4.0.0 release run) the per-thread term gave 7.5Gi, which killed one chunk of 5282,
        # and that chunk peaked at 8.2Gi on its retry; hence the 10Gi under it all.
        # job.memory is --vcfwaveMemory, already clamped, and caps all of it
        wave_mem = min(job.memory, max(10 * 2**30, job.cores * 960 * 2**20, chunk_id.size * 800))
        vcfwave_job = root_job.addChildJobFn(vcfwave, config, chunk_path, chunk_id,
                                             disk=chunk_id.size * 10, cores=job.cores,
                                             memory=wave_mem,
                                             walltime=cactus_walltime(
                                                 max(VCFWAVE_CHUNK_SECS,
                                                     VCFWAVE_SECS_PER_MB * chunk_id.size / 1e6 / max(1, job.cores or 1)),
                                                 io_bytes=chunk_id.size * 4))
        chunk_vcf_tbi_ids.append(vcfwave_job.rv())

    # combine the chunks
    # fix_ploidies is off here: vcfwave output is already ploidy-consistent, and the deconstruct
    # bug that once forced it on is fixed (https://github.com/vgteam/vg/pull/4497)
    vcfwave_cat_job = root_job.addFollowOnJobFn(vcf_cat, chunk_vcf_tbi_ids, tag, sort=True,
                                                fix_ploidies=False,
                                                disk=vcf_id.size * 10,
                                                memory=cactus_clamp_memory(min(VCF_CAT_MEMORY, max_mem)),
                                                walltime=scaled_walltime(VCF_CAT_CHUNK_SECS_PER_GB, vcf_id.size,
                                                                         io_multiple=4))

    # normalize the output
    if fasta_ref_dict is not None and \
       getOptionalAttrib(findRequiredNode(config.xmlRoot, "graphmap_join"), "vcfwaveNorm", typeFn=bool, default=True):
        vcfwave_path = os.path.join(work_dir, os.path.basename(out_name) + '.' + vcf_ref + '.' + tag + 'wave.vcf.gz')

        norm_job = vcfwave_cat_job.addFollowOnJobFn(vcfnorm, config, vcf_ref, vcfwave_cat_job.rv(0),
                                                    vcfwave_path, vcfwave_cat_job.rv(1), fasta_ref_dict,
                                                    disk=vcf_id.size*12,
                                                    memory=cactus_clamp_memory(min(VCFNORM_MEMORY, max_mem)),
                                                    walltime=scaled_walltime(VCFNORM_WAVE_SECS_PER_GB, vcf_id.size,
                                                                             io_multiple=6))
        return norm_job.rv()
    else:
        return vcfwave_cat_job.rv()
        
def vcfwave(job, config, vcf_path, vcf_id):
    """ run vcfwave """
    work_dir = job.fileStore.getLocalTempDir()
    vcf_path = os.path.join(work_dir, os.path.basename(vcf_path))
    job.fileStore.readGlobalFile(vcf_id, vcf_path)

    # short circuit on empty file (note zcat -> head exits 141, so we can't use cactus_call)
    if int(subprocess.check_output('gzip -dc {} | grep -v ^# | head | wc -l'.format(vcf_path),
                                   shell=True).decode('utf-8').strip()) == 0:    
        # independent copy, see copy_vcf_ids
        return copy_vcf_ids(job, vcf_path)[0], None

    # run vcfwave
    vcfwave_path = os.path.join(work_dir, 'wave.{}'.format(os.path.basename(vcf_path)))
    wave_opts = getOptionalAttrib(findRequiredNode(config.xmlRoot, "graphmap_join"), "vcfwaveOptions", typeFn=str, default=None)
    assert wave_opts
    cactus_call(parameters=[['gzip', '-dc', vcf_path],
                            ['vcfwave'] + wave_opts.split(' ') + ['-t', str(job.cores)],
                            ['bgzip']], outfile=vcfwave_path)

    job.fileStore.deleteGlobalFile(vcf_id)
    return job.fileStore.writeGlobalFile(vcfwave_path), None

def vcf_cat(job, vcf_tbi_ids, tag, sort=False, fix_ploidies=True):
    """ concat some vcf files, optionally do a (stable) sort of the results """
    vcf_tbi_ids = [vt for vt in vcf_tbi_ids if vt[0] != None]
    if not vcf_tbi_ids:
        return None, None
    work_dir = job.fileStore.getLocalTempDir()
    vcf_paths = []
    sample_sets = []
    all_sample_set = set()
    for i, (vcf_id, tbi_id) in enumerate(vcf_tbi_ids):
        vcf_path = os.path.join(work_dir, '{}.{}vcf.gz'.format(i, tag))
        job.fileStore.readGlobalFile(vcf_id, vcf_path)
        if not sort:
            job.fileStore.readGlobalFile(tbi_id, vcf_path + '.tbi')
        vcf_paths.append(vcf_path)
        samples = cactus_call(parameters=['bcftools', 'query', '-l', vcf_path], check_output=True).strip().split('\n')
        all_sample_set.update(samples)
        sample_sets.append(set(samples))

    all_sample_list = sorted(list(all_sample_set))
    all_sample_list_path = os.path.join(work_dir, 'samples.txt')
    with open(all_sample_list_path, 'w') as sample_list_file:
        for sample in all_sample_list:
            sample_list_file.write(sample + '\n')

    # bcftools concat doesn't work unless every input file has the same samples
    # but his may not happen since deconstruct is run individually on the chroms
    # so we use bcftools merge to add any missing samples to each chromsome
    # then view -S to sort them
    # Note: This only works if the samples are alphabetically sorted coming
    # out of deconstruct (since files with missing samples aren't touched)
    for i, (vcf_path, sample_set) in enumerate(zip(vcf_paths, sample_sets)):
        missing_samples = all_sample_set - sample_set
        if missing_samples:            
            header = cactus_call(parameters=['bcftools', 'view', '-h', vcf_path, '-s', '', '--force-samples'],
                                 check_output=True).strip() + '\tFORMAT'
            for s in missing_samples:
                header += '\t{}'.format(s)
            header += '\n'
            header_path = vcf_path + '.missing-sample-header'
            with open(header_path, 'w') as header_file:
                header_file.write(header)
            cactus_call(parameters=['bgzip', header_path])
            index_vcf(header_path + '.gz')
            updated_vcf_path = vcf_path + '.fix'
            # no --threads on this one: it is bound by the merge upstream of it, which is single
            # threaded whatever you ask for, so the flag buys nothing and only lands in the header
            cactus_call(parameters=[['bcftools', 'merge', vcf_path, header_path + '.gz'],
                                    ['bcftools', 'view', '-S', all_sample_list_path, '-O', 'z']],
                        outfile=updated_vcf_path)
            vcf_paths[i] = updated_vcf_path
        
    cat_vcf_path = os.path.join(work_dir, '{}vcf.gz'.format(tag))
    cactus_call(parameters=['bcftools', 'concat', '-O', 'z', '--threads', str(job.cores)] + \
                [os.path.basename(vcf_path) for vcf_path in vcf_paths],
                work_dir=work_dir, outfile=cat_vcf_path)

    if sort:
        # stable sort, which is apparently not guaranteed by bcftools sort
        # (this could be useful for merge_duplicates.py)
        sort_vcf_path = os.path.join(work_dir, '{}sort.vcf.gz'.format(tag))
        cactus_call(parameters=['bcftools', 'view', '-Oz', '-h', cat_vcf_path], outfile=sort_vcf_path)
        cactus_call(parameters=[['bcftools', 'view', '-H', cat_vcf_path],
                                ['sort', '-k1,1', '-k2,2n', '-s', '-T', work_dir],
                                ['bgzip']], outfile=sort_vcf_path, outappend=True)
        cat_vcf_path = sort_vcf_path

    if fix_ploidies:
        ploidy_vcf_path = os.path.join(work_dir, '{}ploidy.vcf.gz'.format(tag))
        fix_vcf_ploidies(cat_vcf_path, ploidy_vcf_path, threads=job.cores)
        cat_vcf_path = ploidy_vcf_path        

    tbi_path = index_vcf(cat_vcf_path)

    for vcf_id, tbi_id in vcf_tbi_ids:
        job.fileStore.deleteGlobalFile(vcf_id)
        if not sort:
            job.fileStore.deleteGlobalFile(tbi_id)

    return job.fileStore.writeGlobalFile(cat_vcf_path), job.fileStore.writeGlobalFile(tbi_path)
    
def index_job_memory(options, sizing, index_dict, tag):
    """ memory for make_giraffe_indexes or make_haplo_index.  --indexMemory is used as given.  otherwise
    the larger of index_mem_factor * index_mem, capped at 128Gi, which covers vg minimizer and vg
    haplotypes on a small graph without reserving a terabyte on a big panel, and
    INDEX_MEMORY_PER_SNARLS_BYTE times the size of the graph's snarls file, which covers vg index -j on a
    big graph (sizing's per_snarls_byte, when it has one, is used in place of that rate) """
    if options.indexMemory:
        return sizing['index_mem']
    memory = min(int(sizing['index_mem'] * sizing['index_mem_factor']), 128 * 2**30)
    snarls_id = index_dict.get('{}snarls'.format(tag))
    if snarls_id:
        memory = max(memory, snarls_id.size * sizing.get('per_snarls_byte', INDEX_MEMORY_PER_SNARLS_BYTE))
    return cactus_clamp_memory(memory)

def make_giraffe_indexes(job, options, config, index_dict, short_read, long_read, tag='', sizing=None):
    """ make giraffe-specific indexes: distance and minimaer.  with sizing (from graphmap_join_workflow),
    the snarls file, made by the job before this one, has a size at last: run this again as a child with
    the cores, disk and walltime in sizing and the memory that size calls for """
    if sizing:
        return job.addChildJobFn(make_giraffe_indexes, options, config, index_dict, short_read, long_read, tag=tag,
                                 cores=options.indexCores, disk=sizing['disk'], walltime=sizing['walltime'],
                                 memory=index_job_memory(options, sizing, index_dict, tag)).rv()
    work_dir = job.fileStore.getLocalTempDir()
    gbz_path = os.path.join(work_dir, tag + os.path.basename(options.outName) + '.gbz')
    job.fileStore.readGlobalFile(index_dict['{}gbz'.format(tag)], gbz_path)

    # make the distance index
    dist_path = os.path.join(work_dir, tag + os.path.basename(options.outName) + '.dist')
    dist_cmd = ['vg', 'index', '-t', str(job.cores), '-j', dist_path, gbz_path, '-P', options.reference[0]]
    cactus_call(parameters=dist_cmd, job_memory=job.memory)
    out_dict = { '{}dist'.format(tag) : job.fileStore.writeGlobalFile(dist_path) }

    # make the minimizer index
    if short_read:
        min_path = os.path.join(work_dir, tag + os.path.basename(options.outName) + '.shortread.withzip.min')
        zip_path = os.path.join(work_dir, tag + os.path.basename(options.outName) + '.shortread.zipcodes')
        min_opts = getOptionalAttrib(findRequiredNode(config.xmlRoot, "graphmap_join"), "minimizerOptions", default='').split()
        cactus_call(parameters=['vg', 'minimizer'] + min_opts + ['-t', str(job.cores), '-d', dist_path, '-o', min_path, '-z', zip_path, gbz_path], job_memory=job.memory)
        out_dict['{}shortread.withzip.min'.format(tag)] = job.fileStore.writeGlobalFile(min_path)
        out_dict['{}shortread.zipcodes'.format(tag)] = job.fileStore.writeGlobalFile(zip_path)

    # make the long-read minimizer index and zipcodes
    if long_read:
        lr_min_path = os.path.join(work_dir, tag + os.path.basename(options.outName) + '.longread.withzip.min')
        lr_zip_path = os.path.join(work_dir, tag + os.path.basename(options.outName) + '.longread.zipcodes')
        lr_min_opts = getOptionalAttrib(findRequiredNode(config.xmlRoot, "graphmap_join"), "lrMinimizerOptions", default='').split()
        cactus_call(parameters=['vg', 'minimizer'] + lr_min_opts + ['-t', str(job.cores), '-d', dist_path, '-o', lr_min_path, '-z', lr_zip_path, gbz_path], job_memory=job.memory)
        out_dict['{}longread.withzip.min'.format(tag)] = job.fileStore.writeGlobalFile(lr_min_path)
        out_dict['{}longread.zipcodes'.format(tag)] = job.fileStore.writeGlobalFile(lr_zip_path)

    return out_dict

def make_haplo_index(job, options, config, index_dict, giraffe_dict, tag='', sizing=None):
    """ make new haplotype subsampling (.hapl) index.  this generally replaces the giraffe (.min .dist) indexes.
    sizing works as in make_giraffe_indexes """
    if sizing:
        return job.addChildJobFn(make_haplo_index, options, config, index_dict, giraffe_dict, tag=tag,
                                 cores=options.indexCores, disk=sizing['disk'], walltime=sizing['walltime'],
                                 memory=index_job_memory(options, sizing, index_dict, tag)).rv()
    work_dir = job.fileStore.getLocalTempDir()
    gbz_path = os.path.join(work_dir, tag + os.path.basename(options.outName) + '.gbz')
    job.fileStore.readGlobalFile(index_dict['{}gbz'.format(tag)], gbz_path)

    # make or download the distance index
    dist_path = os.path.join(work_dir, tag + os.path.basename(options.outName) + '.dist')
    if giraffe_dict:
        job.fileStore.readGlobalFile(giraffe_dict['{}dist'.format(tag)], dist_path)
    else:
        # note we are using --no-nested-distance here to reduce memory, and its all haplo sampling needs.
        # -P always roots the snarl tree on the true reference: it must be an acyclic linear backbone,
        # so never the graph-reference cover (whose _alt fragments make a top-level chain that loops).
        # -P is a prefix that upweights the end nodes of the paths it matches, so -P gref_<ref> would
        # take in the fragments too.  in a graph with gref paths -P <ref> roots on the reference's
        # own, which the gref copies of them follow node for node
        dist_path += '1'
        dist_cmd = ['vg', 'index', '-t', str(job.cores), '-j', dist_path, gbz_path, '--no-nested-distance',
                    '-P', options.reference[0]]
        cactus_call(parameters=dist_cmd, job_memory=job.memory)
        
    # make the r-index
    # note: we don't bother adding it to the output_dict since it's only used for making the .hapl
    ri_path = os.path.join(work_dir, tag + os.path.basename(options.outName) + '.ri')
    ri_opts = getOptionalAttrib(findRequiredNode(config.xmlRoot, "graphmap_join"), "rindexOptions", default='').split()
    cactus_call(parameters=['vg', 'gbwt'] + ri_opts + ['--num-threads', str(job.cores), '-r', ri_path, '-Z', gbz_path], job_memory=job.memory)

    # make the haplotype index
    hapl_path = os.path.join(work_dir, tag + os.path.basename(options.outName) + '.hapl')
    hapl_opts = getOptionalAttrib(findRequiredNode(config.xmlRoot, "graphmap_join"), "haplOptions", default='').split()
    try:
        cactus_call(parameters=['vg', 'haplotypes'] + hapl_opts + ['-t', str(job.cores), '-H', hapl_path, '-d', dist_path, '-r', ri_path, gbz_path],
                    job_memory=job.memory)
    except Exception as e:
        if options.collapse:
            RealtimeLogger.warning('Unable to produce .hapl index on graph due to collapsing from --collapse')
            return dict()
        else:
            raise e
    return { '{}hapl'.format(tag) : job.fileStore.writeGlobalFile(hapl_path) }

def odgi_squeeze(job, config, vg_paths, og_ids, tag=''):
    """ combine chrom odgis into one big odgi """
    work_dir = job.fileStore.getLocalTempDir()
    merged_path = os.path.join(work_dir, tag + 'og')
    og_paths = []
    for vg_path, og_id in zip(vg_paths, og_ids):
        og_path = os.path.join(work_dir, os.path.basename(os.path.splitext(vg_path)[0]) + '.{}og'.format(tag))
        job.fileStore.readGlobalFile(og_id, og_path)
        og_paths.append(og_path)
    list_path = os.path.join(work_dir, '{}squeeze.input'.format(tag))
    with open(list_path, 'w') as list_file:
        for og_path in og_paths:
            # important to use relative path for docker
            list_file.write(os.path.basename(og_path) +'\n')
    cactus_call(parameters=['odgi', 'squeeze', '-f', list_path, '-o', merged_path, '-t', str(job.cores)],
                work_dir=work_dir, job_memory=job.memory)
    return { '{}og'.format(tag) : job.fileStore.writeGlobalFile(merged_path) }    

        
def make_odgi_viz(job, config, options, vg_path, og_id, tag='', viz=True, draw=True):
    """ use odgi viz and draw to make some images """
    work_dir = job.fileStore.getLocalTempDir()
    og_path = os.path.join(work_dir, os.path.basename(os.path.splitext(vg_path)[0]) + '.{}.og'.format(tag))
    job.fileStore.readGlobalFile(og_id, og_path)

    og_sort_path = og_path + '.sort'
    cactus_call(parameters=['odgi', 'sort', '-i', og_path, '-o', og_sort_path, '-t', str(job.cores)], job_memory=job.memory)

    if viz:     
        # determine prefixes to merge together (ie sample name + haplotype, splitting on #)
        prefix_path = os.path.join(work_dir, 'path_sample_names')
        odgi_paths_output = cactus_call(parameters=['odgi', 'paths', '-i', og_sort_path, '-L'], check_output=True).strip()
        prefixes = set()
        for line in odgi_paths_output.split('\n'):
            m = re.match('.+#[0-9]+#', line)
            if m and m.span()[0] == 0:
                cut_pos = m.span()[1]
            else:
                cut_pos = line.find('#')
            if cut_pos > 0:
                prefixes.add(line[0:cut_pos])

        with open(prefix_path, 'w') as prefix_file:
            for prefix in sorted(list(prefixes)):
                prefix_file.write(prefix + '\n')

        viz_opts = getOptionalAttrib(findRequiredNode(config.xmlRoot, "graphmap_join"), "odgiVizOptions", default='').split()
        viz_png_path = og_path + '.viz.png'
        cactus_call(parameters=['odgi', 'viz', '-i', og_sort_path, '-o', viz_png_path, '-M', prefix_path, '-t', str(job.cores)] + viz_opts, job_memory=job.memory)
        
    if draw:    
        lay_opts = getOptionalAttrib(findRequiredNode(config.xmlRoot, "graphmap_join"), "odgiLayoutOptions", default='').split()
        lay_path = og_path + '.lay'
        cactus_call(parameters=['odgi', 'layout', '-i', og_sort_path, '-o', lay_path, '-t', str(job.cores)] + lay_opts, job_memory=job.memory)
    
        draw_opts = getOptionalAttrib(findRequiredNode(config.xmlRoot, "graphmap_join"), "odgiDrawOptions", default='').split()
        draw_png_path = og_path + '.draw.png'
        cactus_call(parameters=['odgi', 'draw', '-i', og_sort_path, '-c', lay_path, '-p', draw_png_path, '-t', str(job.cores)] + draw_opts, job_memory=job.memory)
    
    return (job.fileStore.writeGlobalFile(viz_png_path) if viz else None,
            job.fileStore.writeGlobalFile(draw_png_path) if draw else None)
    

def snarl_stats(job, options, config, vg_path, vg_id):
    """ use vg stats to make a table of snarls, including reference path intervals where possible"""
    work_dir = job.fileStore.getLocalTempDir()
    vg_path = os.path.join(work_dir, os.path.basename(vg_path))
    job.fileStore.readGlobalFile(vg_id, vg_path)

    snarl_stats_path = vg_path + '.snarl-stats.tsv'
    cactus_call(parameters=['vg', 'stats', '-R', vg_path, '--snarl-sample', options.reference[0], '--threads', str(job.cores)],
                outfile=snarl_stats_path)

    return job.fileStore.writeGlobalFile(snarl_stats_path)

def compute_gref_paths(job, config, options, vg_path, vg_id, vcf_ref):
    """ run vg paths -u on a single per-chromosome VG to add graph reference paths

    returns the graph with them, the segment table, and a .fai of the whole lengths of the gref
    contigs.  from here on the gref paths are part of the graph: each later phase clips it with them
    in it, which cuts them down to what it keeps without letting them decide anything (see clip_vg),
    so each later graph has what is left of them, in these coordinates.  a full graph keeps its
    minigraph paths, which the clip phase still needs (clip-vg -a and -d) and its outputs leave out as
    they always have, but the cover is never taken from them.  vg gives a contig the length of the
    last of its pieces in a graph, so the .fai is what puts the whole length back in the VCF header
    of a graph clipped from this one (see deconstruct)
    """
    work_dir = job.fileStore.getLocalTempDir()
    vg_path = os.path.join(work_dir, os.path.basename(vg_path))
    job.fileStore.readGlobalFile(vg_id, vg_path)

    join_node = findRequiredNode(config.xmlRoot, "graphmap_join")
    min_gref_len = options.minGrefLen if options.minGrefLen is not None else \
        getOptionalAttrib(join_node, "minGrefLen", typeFn=int, default=50)
    gref_sample = gref_sample_name(vcf_ref)

    gref_vg_path = vg_path + '.gref'
    segs_path = vg_path + '.gref-segs.tsv'
    fai_path = vg_path + '.gref.fai'

    # vg paths -u treats "no path matches the prefix" as fatal, but every other per-chromosome
    # consumer of the reference tolerates it (see deconstruct()).  a chromosome with no reference
    # simply has no cover to compute, which is not a reason to fail a multi-day run, so hand the
    # graph back as it is
    graph_paths = [p.strip() for p in
                   cactus_call(parameters=['vg', 'paths', '-x', vg_path, '-L'], check_output=True).split('\n')
                   if p.strip()]
    ref_paths = [p for p in graph_paths if p.startswith(vcf_ref + '#')]
    if not ref_paths:
        RealtimeLogger.warning('No reference {} found in {}: graph reference paths skipped'.format(
            vcf_ref, os.path.basename(vg_path)))
        for empty_path in [segs_path, fai_path]:
            with open(empty_path, 'w'):
                pass
        return vg_id, job.fileStore.writeGlobalFile(segs_path), job.fileStore.writeGlobalFile(fai_path)

    # a graph that has them already would get a second set on top, which vg would not tell apart
    # from the first
    if any(p.split('#')[0] == gref_sample for p in graph_paths):
        raise RuntimeError('{} already has graph reference paths ({}): --gref adds them to a graph that '
                           'has none'.format(os.path.basename(vg_path), gref_sample))

    # vg paths -u skips any -Q match that already looks like a gref path, so a reference contig
    # ending in _<N>_alt would be silently dropped from the cover and its name handed to a
    # synthetic fragment of some other contig.  say so rather than shipping that
    for ref_path in ref_paths:
        locus = ref_path.split('#')[2] if ref_path.count('#') >= 2 else ref_path
        if GREF_FRAGMENT_RE.search(locus):
            raise RuntimeError(
                '--gref cannot be used with a reference contig named {} (in {}): the _<N>_alt suffix is '
                'how cactus and vg identify synthetic graph-reference fragments, so a real contig using '
                'it would be dropped from the cover and its name reused. Rename the contig, or drop '
                '--gref.'.format(locus, os.path.basename(vg_path)))

    # the "full" phase graphs still carry minigraph path fragments (clip_vg keeps them, and
    # drop_graph_event and make_vg_indexes take them out of what gets exported).  vg paths -u would
    # happily source a synthetic reference fragment from one, naming a path in the segment table that
    # exists in nothing the user receives, so they are kept out of the cover.  they stay in the
    # graph, which the clip phase still needs
    graph_event = getOptionalAttrib(findRequiredNode(config.xmlRoot, "graphmap"),
                                    "assemblyName", default="_MINIGRAPH_")
    has_graph_event = any(p.split('#')[0] == graph_event for p in graph_paths)

    cmd = ['vg', 'paths', '-x', vg_path, '-u', '-Q', vcf_ref,
           '--min-gref-len', str(min_gref_len),
           '--gref-segs', segs_path,
           '-t', str(job.cores)]
    if has_graph_event:
        # vg paths -u heeds --exclude-sample in the vg whose vg clip carries gref paths, which says
        # so (see require_gref_clipping): they came together.  an older vg takes the option, which
        # it has for selecting paths, and builds the cover from the sample all the same
        require_gref_clipping('vg clip')
        cmd += ['--exclude-sample', graph_event]
    cactus_call(parameters=cmd, outfile=gref_vg_path, job_memory=job.memory)

    # vg names the new sample itself, and every stage after this one addresses it by the name
    # cactus derived above -- deconstruct -P, extract_vg_fasta -S, the RS tag on the exported
    # graph.  a mismatch would not fail, it would quietly produce nothing, so check it here.  their
    # lengths go in the .fai: here every contig is in one piece, so it is its whole length
    contig_lengths = gref_contig_lengths(gref_vg_path, gref_sample, job_memory=job.memory)
    if not contig_lengths:
        raise RuntimeError(
            'vg paths -u did not create the expected sample {} in {}. Cactus reproduces vg\'s naming '
            'convention (see gref_sample_name) and addresses the sample by that name everywhere after '
            'this, so they have to agree. Check that vg is new enough to name the gref sample itself '
            '(the -N option was removed), and that it still uses this prefix.'.format(
                gref_sample, os.path.basename(vg_path)))
    # a .fai, which is what bcftools reheader -f takes: name, length and three columns it does not read
    with open(fai_path, 'w') as fai_file:
        for contig, length in contig_lengths.items():
            fai_file.write('{}\t{}\t0\t0\t0\n'.format(contig, length))

    if has_graph_event:
        # a vg too old to keep a sample out of the cover with --exclude-sample takes no notice of it
        with open(segs_path, 'r') as segs_file:
            for line in segs_file:
                if not line.startswith('#') and line.split('\t', 1)[0].split('#')[0] == graph_event:
                    raise RuntimeError(
                        'vg paths -u took graph reference path {} from the {} path {} in {}, although '
                        '--exclude-sample asked it not to. vg is too old for --gref: it needs a version '
                        'whose vg paths -u leaves out the samples --exclude-sample names'.format(
                            line.split('\t')[3], graph_event, line.split('\t', 1)[0], os.path.basename(vg_path)))

    return job.fileStore.writeGlobalFile(gref_vg_path), job.fileStore.writeGlobalFile(segs_path), \
        job.fileStore.writeGlobalFile(fai_path)

def merge_gref_segs(job, vg_paths, segs_ids):
    """ concatenate per-chromosome gref segment TSV files, skipping duplicate headers """
    work_dir = job.fileStore.getLocalTempDir()
    merged_path = os.path.join(work_dir, 'gref-segs.tsv')

    # vg writes each table with a '#'-prefixed header naming the columns.  Keep the first one
    # and drop the rest, so the merged file has exactly one header rather than one per
    # chromosome.  Any '#' line is treated as header: vg emits only the one, and a comment
    # line would be no more mergeable.
    wrote_header = False
    with open(merged_path, 'w') as merged_file:
        for vg_path, segs_id in zip(vg_paths, segs_ids):
            segs_path = os.path.join(work_dir, os.path.basename(vg_path) + '.segs.tsv')
            job.fileStore.readGlobalFile(segs_id, segs_path)
            with open(segs_path, 'r') as segs_file:
                for line in segs_file:
                    if line.startswith('#'):
                        if wrote_header:
                            continue
                        wrote_header = True
                    merged_file.write(line)

    cactus_call(parameters=['bgzip', merged_path, '--threads', str(job.cores)])
    return { 'gref.gref-segs.tsv.gz' : job.fileStore.writeGlobalFile(merged_path + '.gz') }

def merge_snarl_stats(job, vg_paths, snarl_stats_ids, tag):
    """ sort (decreasing reference interval sizer) and merge the different stats files """
    work_dir = job.fileStore.getLocalTempDir()
    local_paths = []
    for in_path, in_id in zip(vg_paths, snarl_stats_ids):
        name = os.path.splitext(os.path.basename(in_path))[0] + '.' + tag + 'ss.tsv'
        vg_path = os.path.join(work_dir, name)
        job.fileStore.readGlobalFile(in_id, vg_path)
        local_paths.append(os.path.basename(vg_path))

    merged_stats_path = os.path.join(work_dir, 'merge{}snarl-stats.tsv.gz'.format(tag))
    # the header: each chromosome's table starts with the same one, and the merged table gets it once, on top
    # (it used to be overwritten by the rows, each chromosome's copy of it sorted in among them)
    header_path = os.path.join(work_dir, 'merge{}snarl-stats.header.tsv'.format(tag))
    cactus_call(parameters=['head', '-1', local_paths[0]], outfile=header_path, work_dir=work_dir)

    # sort by interval size
    os.makedirs(os.path.join(work_dir, 'sorttmp'))
    body_path = os.path.join(work_dir, 'merge{}snarl-stats.body.tsv'.format(tag))
    cactus_call(parameters=[['awk', 'FNR > 1 && !/^#/ {print $3-$2 \"\\t\" $0}'] + local_paths,
                            ['sort', '-k1', '-r', '-n', '-T', os.path.join(work_dir, 'sorttmp')],
                            ['cut', '-f2-']],
                outfile=body_path,
                work_dir=work_dir)
    cactus_call(parameters=[['cat', os.path.basename(header_path), os.path.basename(body_path)], ['bgzip']],
                outfile=merged_stats_path, work_dir=work_dir)

    return { '{}snarl-stats.tsv.gz'.format(tag) : job.fileStore.writeGlobalFile(merged_stats_path) }

def merge_hal(job, options, config, hal_ids, remove_minigraph=True):
    """ call halMergeChroms to make one big hal file out of the chromosome hal files """
    work_dir = job.fileStore.getLocalTempDir()
    hal_paths = []
    assert len(options.hal) == len(hal_ids)
    graph_event = getOptionalAttrib(findRequiredNode(config.xmlRoot, "graphmap"), "assemblyName", default="_MINIGRAPH_")
    for in_path, hal_id in zip(options.hal, hal_ids):
        hal_path = os.path.join(work_dir, os.path.basename(in_path))
        job.fileStore.readGlobalFile(hal_id, hal_path)
        hal_paths.append(hal_path)

    merged_path = os.path.join(work_dir, '__merged__.hal')
    assert merged_path not in hal_paths

    # note: cactus_call tries to sort out relative paths by itself for docker.  but the comma-separated list
    # will likely throw it off, so we take care to specify it relative manually.
    # also note: most hal commands need --inMemory to run at scale, but the access patterns for chrom
    # merging are linear enough that it shouldn't be needed
    cmd = ['halMergeChroms',
           ','.join([os.path.basename(p) for p in hal_paths]),
           os.path.basename(merged_path),
           '--progress', '--threads', str(job.cores)]
    if remove_minigraph:
        cmd += ['--ignoreGenomes', graph_event]
    codec = getOptionalAttrib(findRequiredNode(config.xmlRoot, "hal"), "hdf5Codec")
    if codec:
        cmd += ['--hdf5Codec', codec]
    cactus_call(parameters=cmd, work_dir = work_dir, job_memory=job.memory)

    return { 'full.hal' : job.fileStore.writeGlobalFile(merged_path) }

def merge_sv_gfa(job, options, sv_gfa_ids):
    """ do something like vg ids -j but on the minigraph .sv.gfa.gz
    there may be tools for this (even with vg) but this simple python
    version should be fine for now """
    work_dir = job.fileStore.getLocalTempDir()
    if options.sv_gfa:
        assert len(options.sv_gfa) == len(sv_gfa_ids)
    else:
        options.sv_gfa = ['graph-{}.sv.gfa.gz'.format(i) for i in range(len(sv_gfa_ids))]
    merged_gfa_path = os.path.join(work_dir, '_sv_gfa_merged_.gfa.gz')
    offset = 0
    with gzip.open(merged_gfa_path, 'wb') as merged_gfa_file:
        for in_path, sv_gfa_id in zip(options.sv_gfa, sv_gfa_ids):
            sv_gfa_path = os.path.join(work_dir, os.path.basename(in_path))
            assert sv_gfa_path != merged_gfa_path
            job.fileStore.readGlobalFile(sv_gfa_id, sv_gfa_path)
            with gzip.open(sv_gfa_path, 'rb') as sv_gfa_file:
                cur_max = 0
                for line in sv_gfa_file:
                    line = line.decode()
                    if line.startswith('S'):
                        toks = line.split('\t')
                        seq_no = int(toks[1][1:]) + offset
                        toks[1] = 's{}'.format(seq_no)
                        cur_max = max(cur_max, seq_no)
                        merged_gfa_file.write('\t'.join(toks).encode())
                    elif line.startswith('L'):
                        # L lines reference segment IDs in toks[1] (from) and toks[3] (to);
                        # they need the same offset as S lines or edges will silently rewire
                        # to segments from previously-merged chromosomes
                        toks = line.split('\t')
                        toks[1] = 's{}'.format(int(toks[1][1:]) + offset)
                        toks[3] = 's{}'.format(int(toks[3][1:]) + offset)
                        merged_gfa_file.write('\t'.join(toks).encode())
                    else:
                        merged_gfa_file.write(line.encode())
                offset = cur_max

    return { 'sv.gfa.gz' : job.fileStore.writeGlobalFile(merged_gfa_path) }
    
def unclip_hal(job, hal_id_dict, seq_id_map):
    """ run halUnclip """
    work_dir = job.fileStore.getLocalTempDir()
    in_hal_path = os.path.join(work_dir, "in.hal")
    job.fileStore.readGlobalFile(hal_id_dict['hal'], in_hal_path)
    out_hal_path = os.path.join(work_dir, "out.hal")
    seqfile_path = os.path.join(work_dir, "seqfile.txt")
    with open(seqfile_path, "w") as seqfile:
        for event, name_id in seq_id_map.items():
            seqfile.write("{}\t{}\n".format(event, job.fileStore.readGlobalFile(name_id[1])))

    cactus_call(parameters=["halUnclip", in_hal_path, seqfile_path, out_hal_path, "--progress", "--validate"])

    return { 'hal' : job.fileStore.writeGlobalFile(out_hal_path) }

def cat_bed_files(job, bed_ids):
    bed_paths = [job.fileStore.readGlobalFile(bed_id) for bed_id in bed_ids]
    cat_bed_path = job.fileStore.getLocalTempFile()
    catFiles(bed_paths, cat_bed_path)
    renamed_bed_path = cat_bed_path + '.renamed'
    # cactus-preprocess will make a bed like "ID=SAMPLE.1|CONTIG"
    # but by the name its been through cactus/hal it'll be SAMPLE.1.CONTIG
    # so we need to make the same transformation in the bed
    # if the id=| prefix is not present, it's up to the user to make sure it's consistent on input
    with open(cat_bed_path, 'r') as ifile, open(renamed_bed_path, 'w') as ofile:
        for line in ifile:
            if line.startswith('ID='):
                p = line.find('|')
                if p > 3:
                    sample = line[3:p]
                    rest = line[p+1:]
                    line = '{}.{}'.format(sample, rest)
            ofile.write(line)    
    return job.fileStore.writeGlobalFile(renamed_bed_path)

# the per-chromosome stats tables have no self-describing columns otherwise, and the tables are
# concatenated from one file per chromosome, so the header can only be added once at the end
STATS_HEADERS = {
    'path-stats.tsv': '#ref_chrom\tpath\tlength',
    'graph-stats.tsv': '#ref_chrom\tnodes\tedges\tlength',
    'flank-stats.tsv': '#ref_chrom\tflank_threshold\tcalibration',
    'inversion-stats.tsv': '#ref_chrom\tsevered\tfound\tmessage',
    # --pgrealign: per chromosome, the reference contigs it worked on, the targets on them, the
    # regions of each status that regions and extract gave, the regions realign aligned and those
    # it could not (too_big, timeout, ...), the nodes replace took out and put in, and the graph's
    # length before and after
    'pgrealign-stats.tsv': '#ref_chrom\tcontigs\ttargets\tregions_ok\tregions_too_long\textract_ok\t'
                           'extract_invariant\textract_complex\textract_no_runs\trealigned\tnot_realigned\t'
                           'nodes_removed\tnodes_added\tlength_before\tlength_after',
    # --centrolign: per chromosome, the reference contigs it worked on, the targets on them, the
    # regions that regions and extract gave as ok and otherwise, the regions centrolign aligned and
    # those it left (too_few_alleles, unsupported_bases), the alleles of the aligned regions, their
    # fragments put back unaligned and those kept on their nodes, the nodes replace took out and put
    # in, and the graph's length before and after.  the length after still counts the nodes that only
    # minigraph's paths are on, which the full phase drops
    'centrolign-stats.tsv': '#ref_chrom\tcontigs\ttargets\tregions_ok\tregions_other\textract_ok\t'
                            'extract_other\taligned\tnot_aligned\talleles\tfragments\tkept_fragments\t'
                            'nodes_removed\tnodes_added\tlength_before\tlength_after',
}

# path-stats has a row per surviving path fragment, which runs to millions on a filtered graph.
# graph-stats is one row per chromosome and is handier left readable
STATS_GZIP = {'path-stats.tsv'}


def cat_stats(job, stats_dict_list):
    work_dir = job.fileStore.getLocalTempDir()
    stats_dir = os.path.join(work_dir, 'stats')
    os.makedirs(stats_dir, exist_ok=True)
    merged_dict = {}
    # a chromosome whose clip job ran under an older cactus (a --restart after an upgrade) may lack
    # a table the others wrote: take the union of tables and leave that chromosome out of the ones
    # it has no row for, rather than fail here after the clipping that produced them
    keys = sorted(set(key for sd in stats_dict_list for key in sd.keys()))
    for key in keys:
        merged_dict[key] = os.path.join(stats_dir, key)
        catFiles([job.fileStore.readGlobalFile(sd[key]) for sd in stats_dict_list if key in sd], merged_dict[key])
        if key in STATS_HEADERS:
            with open(merged_dict[key], 'r') as body_file:
                body = body_file.read()
            with open(merged_dict[key], 'w') as out_file:
                out_file.write(STATS_HEADERS[key] + '\n')
                out_file.write(body)
    out_dict = {}
    for key in keys:
        if key in STATS_GZIP:
            cactus_call(parameters=['gzip', '-f', merged_dict[key]])
            out_dict[key + '.gz'] = job.fileStore.writeGlobalFile(merged_dict[key] + '.gz')
        else:
            out_dict[key] = job.fileStore.writeGlobalFile(merged_dict[key])
    return out_dict

def export_join_data(toil, options, full_ids, clip_ids, clip_stats, filter_ids, idx_maps, og_chrom_ids,
                     exclusion_ids=None):
    """ download all the output data
    """

    # everything that describes the run rather than being part of the graph goes in one directory.
    # the per-genome BED archives are the exception: they stay whole at the top level so that "what
    # is missing from the graph I am using" is a single file to download or pass on.
    stats_dir = os.path.join(options.outDir, '{}.stats'.format(options.outName))
    if (clip_stats or exclusion_ids) and not stats_dir.startswith('s3://') \
       and not os.path.isdir(stats_dir):
        os.makedirs(stats_dir)

    if exclusion_ids:
        for name, file_id in exclusion_ids['missing'].items():
            toil.exportFile(file_id, makeURL(os.path.join(stats_dir, name)))
        for name, file_id in exclusion_ids['refgaps'].items():
            toil.exportFile(file_id, makeURL(os.path.join(stats_dir, name)))
        for name in ['clipped-by-input-contig.tsv.gz', 'clipped-by-reference-contig.tsv']:
            if exclusion_ids.get(name):
                toil.exportFile(exclusion_ids[name], makeURL(os.path.join(stats_dir, name)))
        # absent when there was no input contig-size table to measure the graphs against
        if exclusion_ids.get('summary.tsv'):
            toil.exportFile(exclusion_ids['summary.tsv'],
                            makeURL(os.path.join(stats_dir, 'clipped-by-genome.tsv')))
        # this one goes at the top level: its whole job is to be impossible to miss, and it only
        # exists when something in the accounting looks wrong
        if exclusion_ids.get('WARNING'):
            toil.exportFile(exclusion_ids['WARNING'],
                            makeURL(os.path.join(options.outDir, '{}.WARNING'.format(options.outName))))

    # make a directory for the chromosomal vgs
    if options.chrom_vg:
        clip_base = os.path.join(options.outDir, '{}.chroms'.format(options.outName))
        if not clip_base.startswith('s3://') and not os.path.isdir(clip_base):
            os.makedirs(clip_base)

        if 'full' in options.chrom_vg:
            # download the "full" vgs
            assert len(options.vg) == len(full_ids)
            for vg_path, full_id,  in zip(options.vg, full_ids):
                name = os.path.splitext(vg_path)[0] + '.full.vg'
                toil.exportFile(full_id, makeURL(os.path.join(clip_base, os.path.basename(name))))

        if 'clip' in options.chrom_vg:
            # download the "clip" vgs
            assert len(options.vg) == len(clip_ids)
            for vg_path, clip_id,  in zip(options.vg, clip_ids):
                name = os.path.splitext(vg_path)[0] + '.vg'
                toil.exportFile(clip_id, makeURL(os.path.join(clip_base, os.path.basename(name))))

        if 'filter' in options.chrom_vg:
            # download the "filter" vgs
            assert len(options.vg) == len(filter_ids)
            for vg_path, filter_id,  in zip(options.vg, filter_ids):
                name = os.path.splitext(vg_path)[0] + '.d{}.vg'.format(options.filter)
                toil.exportFile(filter_id, makeURL(os.path.join(clip_base, os.path.basename(name))))

    # make a directory for the chromosomal ogs
    if options.chrom_og:
        clip_base = os.path.join(options.outDir, '{}.chroms'.format(options.outName))
        if not clip_base.startswith('s3://') and not os.path.isdir(clip_base):
            os.makedirs(clip_base)

        for gtype in options.chrom_og:
            # download all the chromosomal ogs
            tag = 'd{}'.format(options.filter) if gtype == 'filter' else gtype
            og_ids = og_chrom_ids[gtype]['og']
            assert len(options.vg) == len(og_ids)
            for vg_path, og_id in zip(options.vg, og_ids):
                name = os.path.splitext(vg_path)[0] + '{}.og'.format( '.' + tag if tag != 'clip' else '')
                toil.exportFile(og_id, makeURL(os.path.join(clip_base, os.path.basename(name))))

    # make a directory for the viz
    if options.viz + options.draw:
        viz_base = os.path.join(options.outDir, '{}.viz'.format(options.outName))
        if not viz_base.startswith('s3://') and not os.path.isdir(viz_base):
            os.makedirs(viz_base)

        for gtype in options.viz:
            # download all the chromosomal 1D visualizations
            assert len(options.vg) == len(og_chrom_ids[gtype]['viz'])
            tag = 'd{}'.format(options.filter) if gtype == 'filter' else gtype            
            for vg_path, viz_id in zip(options.vg, og_chrom_ids[gtype]['viz']):
                if viz_id:
                    viz_name = os.path.splitext(vg_path)[0] + '{}.viz.png'.format('.' + tag if tag != 'clip' else '')
                    toil.exportFile(viz_id, makeURL(os.path.join(viz_base, os.path.basename(viz_name))))

        for gtype in options.draw:
            # download all the chromosomal 2D visualizations
            assert len(options.vg) == len(og_chrom_ids[gtype]['draw'])
            tag = 'd{}'.format(options.filter) if gtype == 'filter' else gtype            
            for vg_path, draw_id in zip(options.vg, og_chrom_ids[gtype]['draw']):
                if draw_id:
                    draw_name = os.path.splitext(vg_path)[0] + '{}.draw.png'.format('.' + tag if tag != 'clip' else '')
                    toil.exportFile(draw_id, makeURL(os.path.join(viz_base, os.path.basename(draw_name))))
                
    # the per-chromosome graph tables join them there
    if clip_stats:
        for stats_file in clip_stats.keys():
            toil.exportFile(clip_stats[stats_file], makeURL(os.path.join(stats_dir, stats_file)))
        
    # download everything else
    for idx_map in idx_maps:
        for ext, idx_id in idx_map.items():
            # hacky filtering of intermediate indexes that the user doesn't want
            # ex if someone did --vcf clip --gfa full this would filter out clip.gfa etc.
            is_intermediate = False
            for out_ext, out_sel in [('gfa', options.gfa), ('gbz', options.gbz + options.giraffe), ('snarls', options.gbz)]:
                for phase in ['full', 'clip', 'filter']:
                    if '{}.{}'.format(phase, out_ext) in ext and phase not in out_sel:
                        is_intermediate = True
            if not is_intermediate:
                out_ext = ext
                if 'clip.' in out_ext:
                    out_ext = out_ext.replace('clip.', '')
                if 'filter.' in out_ext:
                    out_ext = out_ext.replace('filter.', 'd{}.'.format(options.filter))
                if idx_id is not None:
                    # panacus reports/tables go in the .stats subdirectory; everything else at top level
                    dest_dir = options.outDir
                    if 'panacus' in out_ext:
                        dest_dir = stats_dir
                        if not dest_dir.startswith('s3://') and not os.path.isdir(dest_dir):
                            os.makedirs(dest_dir)
                    toil.exportFile(idx_id, makeURL(os.path.join(dest_dir, '{}.{}'.format(options.outName, out_ext))))
                else:
                    logger.warning('Skipping export of {} because no output was generated. This can happen when a secondary --vcfReference or --reference name does not match any path in the input graphs.'.format(makeURL(os.path.join(options.outDir, '{}.{}'.format(options.outName, out_ext)))))
        
if __name__ == "__main__":
    main()
