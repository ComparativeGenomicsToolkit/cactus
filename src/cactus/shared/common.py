#!/usr/bin/env python3
#Copyright (C) 2009-2011 by Benedict Paten (benedictpaten@gmail.com)
#
#Released under the MIT license, see LICENSE.txt
"""Wrapper functions for assisting in running the various programs of the cactus package.
"""

import os
import sys
import gzip
import shutil
import subprocess
import logging
import pathlib
import uuid
import json
import time
import signal
import hashlib
import tempfile
import math
import threading
import traceback
import errno
import shlex
import re

try:
    import boto3
    import botocore
    has_s3 = True
except:
    has_s3 = False

from urllib.parse import urlparse, quote
from datetime import datetime

from toil.statsAndLogging import logger
from toil.common import Toil
from toil.job import Job
from toil.fileStores import FileID
from toil.realtimeLogger import RealtimeLogger
from toil.lib.humanize import bytes2human, human2bytes
from toil.lib.threading import cpu_count
from sonLib.bioio import popenCatch
from sonLib.bioio import getTempDirectory

from cactus.shared.version import cactus_commit
from toil import physicalMemory    

_log = logging.getLogger(__name__)

subprocess._has_poll = False

# the first bytes of a HAL format 3 alignment packed as one file
HAL3_PACK_MAGIC = b'\x89HAL\r\n\x1a\n'

def is_hal_format3(path):
    """ whether the (local) alignment at path is HAL format 3, a pack or a directory """
    if os.path.isdir(path):
        return os.path.isfile(os.path.join(path, 'manifest'))
    with open(path, 'rb') as f:
        return f.read(len(HAL3_PACK_MAGIC)) == HAL3_PACK_MAGIC

def hal_stats_command(hal_path):
    """ halStats, or for a HAL format 3 alignment `hal stats`, which takes halStats's options and
    prints what it does (the summary's first line is "hal format 3" instead of "hal v2.2") """
    return ['hal', 'stats'] if is_hal_format3(hal_path) else ['halStats']

def check_hal_importable(hal_path):
    """ Toil imports single files, so a HAL format 3 alignment unpacked as a directory cannot be
    an input: raise a RuntimeError saying how to pack it """
    if '://' not in hal_path and os.path.isdir(hal_path):
        raise RuntimeError('{} is a directory (a HAL format 3 alignment unpacked): pack it into one '
                           'file first, with hal pack {} <file>'.format(hal_path, hal_path))

def hal_fasta_command(hal_path):
    """ hal2fasta, or for a HAL format 3 alignment `hal fasta`, which takes hal2fasta's
    arguments and options (<alignment> <genome>, --lineWidth, ...) and writes the same FASTA """
    return ['hal', 'fasta'] if is_hal_format3(hal_path) else ['hal2fasta']

# These two used to come from toil.lib.bioio.  Don't import that module: it loads toil.test,
# which looks for AWS credentials as it is imported, by connecting to the EC2 metadata address
# (169.254.169.254) up to six times with a one second timeout.  Wherever that address times out
# instead of refusing, every cactus command and every Toil worker takes six seconds to start.
def system(command):
    """ Run a command, through the shell if it's a string, raising CalledProcessError if it fails
    """
    logger.debug("Running: {}".format(command))
    subprocess.check_call(command, shell=isinstance(command, str), bufsize=-1)

def getLogLevelString():
    """ The name of the root logger's level, in the form the cactus binaries' --logLevel takes
    """
    return logging.getLevelName(logging.getLogger().getEffectiveLevel())

def cactus_cpu_count():
    """ try the more cluster-friendly cpu counter before reverting to toil's
    https://github.com/ComparativeGenomicsToolkit/cactus/issues/820
    """
    num_cpus = cpu_count()
    try:
        sched_cpus = len(os.sched_getaffinity(0))
        if sched_cpus and sched_cpus < num_cpus:
            num_cpus = sched_cpus
    except:
        pass
    return num_cpus

def cactus_slurm_max_memory(options):
    """ Query the Slurm cluster for the maximum memory (in bytes) available on the nodes that
    jobs could actually be scheduled onto, or None if it can't be determined.

    This is the Slurm analogue of toil.physicalMemory() on single_machine: it lets us clamp
    every job's memory request so we never ask for more than a reachable node can provide.
    Requesting more memory than any eligible node has leaves the job pending forever, which
    deadlocks the whole workflow.

    A job can only run on a node in its target partition, so we use the Toil slurm options to
    narrow things down when we can:
      - if --slurmPartition pins a partition, use that partition's largest node
      - else if --slurmTime is given, ask Toil which partition it would pick for that time limit
      - else fall back to the largest node anywhere on the cluster (prevents the common
        'estimate exceeds every node' deadlock and matches the single_machine behaviour)

    We reuse Toil's own sinfo-based partition parser (PartitionSet), which stores per-node
    memory in MB and fails safe (all_partitions is None) when sinfo isn't available. """
    try:
        from toil.batchSystems.slurm import SlurmBatchSystem
        partition_set = SlurmBatchSystem.PartitionSet()
        partitions = partition_set.all_partitions
    except Exception as e:
        logger.warning('Unable to query Slurm for node memory ({}); not clamping --maxMemory'.format(e))
        return None
    if not partitions:
        return None

    # largest node memory (in MB) for each partition; %m may carry a trailing '+'
    partition_max_mb = {}
    for partition in partitions:
        try:
            mb = int(str(partition.memory).rstrip('+'))
        except (ValueError, TypeError):
            continue
        if mb > 0:
            partition_max_mb[partition.partition_name] = max(partition_max_mb.get(partition.partition_name, 0), mb)
    if not partition_max_mb:
        return None

    # narrow to the partition jobs will actually land on, if the options tell us which
    target_partition = getattr(options, 'slurm_partition', None)
    if not target_partition and getattr(options, 'slurm_time', None):
        try:
            target_partition = partition_set.get_partition(options.slurm_time)
        except Exception:
            target_partition = None

    if target_partition and target_partition in partition_max_mb:
        max_mb = partition_max_mb[target_partition]
        logger.info('Using Slurm partition "{}" to bound maximum job memory'.format(target_partition))
    else:
        max_mb = max(partition_max_mb.values())

    # Slurm reports %m and interprets --mem in binary MB (MiB = 2**20 bytes), and Toil submits
    # --mem=ceil(request_bytes / 2**20), so we convert with 2**20 to keep the whole chain base-2
    # consistent and never round a request above a node's real memory.  We then keep only 95% to
    # leave headroom for memory Slurm reserves per node (e.g. MemSpecLimit); a job asking for a
    # node's full RealMemory can otherwise sit pending forever.
    return int(max_mb * 1024 * 1024 * 0.95)

def cactus_slurm_max_cores(options, partition_set=None):
    """ The most CPUs a job may ask for on the Slurm cluster and still be scheduled, or None if it can't be determined:
    the cores analogue of cactus_slurm_max_memory().  A job that asks for more CPUs than every node of its partition
    has cannot be submitted at all.  A partition's is its biggest node's; sinfo writes a partition whose nodes differ
    as 256+, the fewest of them, which is taken as is.  Toil sends a job of more than one core to --slurmPE if that is
    given, else to --slurmPartition, else to the partition PartitionSet.get_partition() picks for its time limit
    (--slurmTime, or its walltime).  It picks by time alone, so without those options this is the smallest over the
    partitions it can pick for any time: on a cluster whose short partition has 16-core nodes and whose long one 64,
    a 32-core job with a short walltime would go to the short one, and sbatch would refuse it.  (It never picks a GPU
    partition while a partition without GPUs has the time.)  partition_set is for testing: Toil's PartitionSet, which
    runs sinfo, by default """
    try:
        if partition_set is None:
            from toil.batchSystems.slurm import SlurmBatchSystem
            partition_set = SlurmBatchSystem.PartitionSet()
        partitions = partition_set.all_partitions
    except Exception as e:
        logger.warning('Unable to query Slurm for node CPUs ({}); not clamping job cores'.format(e))
        return None
    partition_max_cpus = {}
    for partition in partitions or []:
        try:
            cpus = int(str(partition.cpus).rstrip('+'))
        except (ValueError, TypeError):
            continue
        if cpus > 0:
            partition_max_cpus[partition.partition_name] = max(partition_max_cpus.get(partition.partition_name, 0), cpus)
    if not partition_max_cpus:
        return None
    target_partition = getattr(options, 'slurm_pe', None) or getattr(options, 'slurm_partition', None)
    if not target_partition and getattr(options, 'slurm_time', None):
        try:
            target_partition = partition_set.get_partition(options.slurm_time)
        except Exception:
            target_partition = None
    if target_partition and target_partition in partition_max_cpus:
        return partition_max_cpus[target_partition]
    # the partitions Toil can pick: which one it picks only changes at a partition's time limit
    chosen = set()
    for time_limit in sorted({partition.time_limit for partition in partitions}):
        try:
            chosen.add(partition_set.get_partition(time_limit))
        except Exception:
            continue
    chosen_cpus = [partition_max_cpus[name] for name in chosen if name in partition_max_cpus]
    return min(chosen_cpus) if chosen_cpus else max(partition_max_cpus.values())

def cactus_slurm_max_walltime(options):
    """ Query the Slurm cluster for the longest walltime any reachable partition will accept,
    in seconds, or None if it can't be determined (or if some partition takes unlimited jobs).

    This is the walltime analogue of cactus_slurm_max_memory, and it matters more than it looks:
    when Toil cannot find a partition that fits a job's walltime it does not fall back to a
    default, it raises, which kills the workflow at submission time.  So we clamp every walltime
    estimate to what the cluster can actually run, exactly as we clamp memory to what the biggest
    node can actually provide.

    As with memory, we narrow to the partition jobs will actually land on when --slurmPartition
    pins one. """
    try:
        from toil.batchSystems.slurm import SlurmBatchSystem
        partition_set = SlurmBatchSystem.PartitionSet()
        partitions = partition_set.all_partitions
    except Exception as e:
        logger.warning('Unable to query Slurm for partition time limits ({}); not clamping walltime'.format(e))
        return None
    if not partitions:
        return None

    target_partition = getattr(options, 'slurm_partition', None)
    if target_partition:
        limits = [p.time_limit for p in partitions if p.partition_name == target_partition]
    else:
        limits = [p.time_limit for p in partitions]
    limits = [t for t in limits if t and t > 0]
    if not limits:
        return None
    max_time = max(limits)
    if math.isinf(max_time):
        # some partition takes unlimited jobs, so there is nothing to clamp to
        return None
    return int(max_time)

def cactus_override_toil_options(options):
    """  Mess with some toil options to create useful defaults. """
    if options.retryCount is None and options.batchSystem.lower() not in ['single_machine', 'singleMachine']:
        # If the user didn't specify a retryCount value, make it 5
        # instead of Toil's default (1).
        options.retryCount = 5

    # --doubleMem on unless the user said otherwise: most of cactus's memory requests are
    # estimates, and a retry at twice the memory turns a wrong one into a slower run rather than
    # a failed one.  Toil's default is False, which is indistinguishable after parsing from an
    # explicit "--doubleMem false", so look at the command line for the flag itself.
    if not any(arg == '--doubleMem' or arg.startswith('--doubleMem=') for arg in sys.argv[1:]):
        options.doubleMem = True

    # --doubleTime likewise, and for the same reason: every job's walltime is an estimate too, and
    # a job Slurm kills for running over is retried with twice the time rather than failing the
    # run.  It has to be decided here, before the walltime ceiling below, which keeps room in the
    # longest partition for exactly that retry.  hasattr because only Toil newer than 9.5.0 has
    # the option (see toil-requirement.txt).
    if hasattr(options, 'doubleTime') and \
       not any(arg == '--doubleTime' or arg.startswith('--doubleTime=') for arg in sys.argv[1:]):
        options.doubleTime = True

    if 'CACTUS_INSIDE_CONTAINER' in os.environ and str(os.environ['CACTUS_INSIDE_CONTAINER']) == '1':
        # some people get confused when trying to use their cluster from inside the cactus
        # docker. it doesn't work (without tons of hackery) since slurm isnt in the image
        if options.batchSystem.lower() not in ['single_machine', 'singleMachine']:
            e = RuntimeError('"--batchSystem {}" is not supported from inside the Cactus Docker container. In order to use this batch system, you must run directly from a Python virutalenv on your head node. You can use --binariesMode docker to execute the various binaries using docker, but the cactus command itself must be run directly on your system where it will have access to your cluster environment (ex: sbatch).'.format(options.batchSystem))
            raise e
        if options.binariesMode in ['docker', 'singularity']:
            e = RuntimeError('"--binariesMode {}" is not supported from inside the Cactus Docker container, which does not support nested containerization. So if you are running Cactus from inside a Docker or Singularity container, please do not use the --binariesMode option.'.format(options.binariesMode))
            raise e

    if options.binariesMode in ['docker', 'singularity']:
        # jobs, even when seemingly not using docker, sometimes disappear on
        # slurm when using non-local binaries. to date, the solution has been
        # to boost memory. this override is to help apply this globally to all
        # the little jobs
        opt_default_mem = options.defaultMemory if options.defaultMemory else 0
        if isinstance(opt_default_mem, str):
            opt_default_mem = human2bytes(opt_default_mem)
        options.defaultMemory = int(max(opt_default_mem, 2**32))
    
    if not options.realTimeLogging:
        # Too much valuable debugging information to pass up
        logger.info('Enabling realtime logging in Toil')
        options.realTimeLogging = True

    # toil supports fractional cores but cactus doesn't -- just round here
    if options.defaultCores is not None:
        options.defaultCores = max(1, int(options.defaultCores))

    # store toil memory limits here so we can get at them without carrying options around
    slurm_max_mem = slurm_max_cores = None
    max_mem = human2bytes(str(options.maxMemory)) if options.maxMemory else sys.maxsize
    if options.batchSystem.lower() in ['single_machine', 'singleMachine']:
        max_mem = min(max_mem, physicalMemory())
    elif options.batchSystem.lower() == 'slurm':
        # on slurm, clamp to the largest node available on the cluster (like we do with
        # physical memory on single_machine) so that no job ever requests more memory than
        # any node can provide -- which would leave it pending forever and deadlock the run
        slurm_max_mem = cactus_slurm_max_memory(options)
        if slurm_max_mem:
            if max_mem > slurm_max_mem:
                logger.info('Clamping maximum job memory to {} (95% of the largest usable Slurm node)'.format(bytes2human(slurm_max_mem)))
            max_mem = min(max_mem, slurm_max_mem)
    os.environ['CACTUS_MAX_MEMORY'] = str(max_mem)
    os.environ['CACTUS_DEFAULT_MEMORY'] = str(human2bytes(str(options.defaultMemory)) if options.defaultMemory else 2**31)
    # and the most cores, for the jobs that size their cores to the work rather than to an option (the batched
    # minigraph mapping): --maxCores, the machine on single_machine, the biggest node on Slurm
    max_cores = int(options.maxCores) if options.maxCores else sys.maxsize
    if options.batchSystem.lower() in ['single_machine', 'singlemachine']:
        max_cores = min(max_cores, cactus_cpu_count())
    elif options.batchSystem.lower() == 'slurm':
        slurm_max_cores = cactus_slurm_max_cores(options)
        if slurm_max_cores:
            max_cores = min(max_cores, slurm_max_cores)
    os.environ['CACTUS_MAX_CORES'] = str(max_cores)
    # whether sinfo told us Slurm's nodes.  The batched minigraph mapping fits a batch to them; without them, as on any
    # batch system but single_machine and Slurm, where --maxCores and --maxMemory may be caps on the whole run, a batch
    # asks for no more than the one-genome jobs it stands in for (minigraph_map_batch_limits)
    os.environ['CACTUS_SLURM_NODES_KNOWN'] = '1' if slurm_max_mem and slurm_max_cores else '0'

    # store the walltime knobs here so cactus_walltime() can get at them without carrying
    # options around, and so they propagate to workers just like the memory limits above
    os.environ['CACTUS_WALLTIME_FACTOR'] = str(getattr(options, 'walltimeFactor', WALLTIME_FACTOR))
    os.environ['CACTUS_MIN_WALLTIME'] = str(getattr(options, 'minWalltime', WALLTIME_MIN))
    max_walltime = getattr(options, 'maxWalltime', 0) or 0
    if not max_walltime and options.batchSystem.lower() == 'slurm':
        # no partition can run a job for longer than its time limit, and Toil raises (rather
        # than falling back to a default) when it can't find one that fits, so cap our
        # estimates at what the cluster will actually accept
        slurm_max_walltime = cactus_slurm_max_walltime(options)
        if slurm_max_walltime:
            max_walltime = slurm_max_walltime
            if getattr(options, 'doubleTime', False):
                # ...and that raise happens on the batch system's own thread, which takes the
                # whole workflow down with it, not just the job.  --doubleTime retries a job
                # Slurm killed for running over with twice the walltime, so an estimate sitting
                # at the longest partition's limit turns its own first retry into exactly that
                # crash.  Keep half the ceiling in reserve so the retry still has somewhere to
                # go; a job that needs more than half the longest partition was going to end up
                # there regardless, and only pays for one attempt on the way.
                max_walltime = int(max_walltime / WALLTIME_DOUBLETIME_RESERVE)
            logger.info('Clamping maximum job walltime to {} seconds (from the longest Slurm partition time limit of {})'.format(
                max_walltime, slurm_max_walltime))
    os.environ['CACTUS_MAX_WALLTIME'] = str(int(max_walltime))

    # auto-set cactus_log_memory
    try:
        subprocess.check_call(['/usr/bin/time', '-v', 'ls'], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        os.environ['CACTUS_LOG_MEMORY'] = '1'
    except:
        pass

def cactus_clamp_memory(memory_bytes):
    """ use the environment variables from --maxMemory and --defaultMemory to clamp a given memory value """
    return max(min(int(os.environ['CACTUS_MAX_MEMORY']), int(memory_bytes)), int(os.environ['CACTUS_DEFAULT_MEMORY']))

# ---------------------------------------------------------------------------
# Per-job walltime
# ---------------------------------------------------------------------------
# Slurm picks each job's partition from its time limit, so one global walltime
# (--slurmTime 100:00:00) drops every job -- including the many thousands that finish in
# seconds -- into the slowest queue.  So Cactus estimates a walltime per job, the same way
# it estimates memory, and turns on Toil's --doubleTime so a job that overruns is retried
# with twice the time instead of failing the run.
#
# Call sites pass their best estimate of how long the job actually takes.  The safety
# margin (--walltimeFactor) and the [--minWalltime, --maxWalltime] bounds are applied here,
# centrally, so there is one place to tune and one place for a cluster-specific override.

# Estimated runtime, in seconds, of a job that only schedules other jobs and stages no
# large file.  These finish in well under a second; the number is worker startup overhead
# (and, with --binariesMode singularity, cooking the image).  This is the default, so a
# bare cactus_walltime() is the right call for a coordination job.
WALLTIME_COORDINATION = 120

# Assumed jobstore throughput, in bytes/second, for the io_bytes term.  Staging is what makes an
# otherwise trivial job slow, and a shared cluster filesystem with a few hundred concurrent
# Cactus jobs on it goes nowhere near its headline number: in the first at-scale Slurm run with
# walltimes on (HPRC, 519 concurrent sanitize_fasta_header jobs) the ones that overran were
# spending upwards of 900 s moving ~4 GB each, while their own commands took 240 s.  100 MiB/s
# was the first guess and it was an order of magnitude out under that load.
WALLTIME_IO_RATE = 25 * 1024**2

# Multiplier applied to every estimate, overridable with --walltimeFactor.  The estimates
# at the call sites aim at roughly the p99 of what we have measured on the largest runs we
# have logs for, so this is headroom on top of that.
WALLTIME_FACTOR = 2.5

# Floor for any walltime request, overridable with --minWalltime.  A short partition is an hour
# on the clusters this runs on, so every request below that routes the same way and precision
# under it buys nothing -- while a request that is too short by a minute costs a whole
# --doubleTime retry.  600 was too tight for exactly that reason: 60 of the 519
# sanitize_fasta_header jobs of the run above were killed at ~620 s, and every one then
# succeeded when --doubleTime handed it ~1250 s.  Half the short partition leaves room for the
# staging tail that no size model sees, and still lands in it.
WALLTIME_MIN = 1800

# How much of the longest Slurm partition to keep in reserve for --doubleTime to retry into.
# 2 leaves room for exactly one doubling; see cactus_override_toil_options.
WALLTIME_DOUBLETIME_RESERVE = 2

def cactus_walltime(seconds=WALLTIME_COORDINATION, io_bytes=0):
    """ Turn an estimate of how long a job takes into the walltime to request for it.

    seconds:  estimated compute time, in seconds.  Defaults to the coordination tier, so a
              bare cactus_walltime() is what a job that only schedules other jobs wants.
              Pass None to say the estimate is *unknown* -- that returns None, leaving the
              job on Toil's --defaultWalltime rather than guessing.  A job whose cost is all
              I/O should pass 0 and use io_bytes.
    io_bytes: bytes the job stages in and out of the jobstore, which on a busy shared
              filesystem routinely dwarfs the compute.  Pass real sizes here (a Toil
              FileID has .size); a promise has no size at scheduling time, so where the
              inputs are promises fold the I/O into a constant `seconds` instead.

    Returns None -- meaning no per-job walltime, so the job falls back to Toil's
    --defaultWalltime -- when estimation is turned off with --walltimeFactor 0.

    Mirrors cactus_clamp_memory: the value travels to workers through the environment (see
    cactus_override_toil_options), so this works on the leader and in a worker alike. """
    if seconds is None:
        return None
    factor = float(os.environ.get('CACTUS_WALLTIME_FACTOR', WALLTIME_FACTOR))
    if factor <= 0:
        return None
    estimate = float(seconds)
    if io_bytes:
        estimate += float(io_bytes) / WALLTIME_IO_RATE
    estimate *= factor
    estimate = max(estimate, float(os.environ.get('CACTUS_MIN_WALLTIME', WALLTIME_MIN)))
    max_walltime = float(os.environ.get('CACTUS_MAX_WALLTIME', 0))
    if max_walltime > 0:
        estimate = min(estimate, max_walltime)
    return int(math.ceil(estimate))

def batch_by_size(names, sizes, max_bytes):
    """ split names, in order, into consecutive batches whose sizes add up to at most max_bytes.  a name
    bigger than max_bytes gets a batch to itself.

    for handing many small inputs to a few jobs rather than one job each.  every job is a trip through the
    batch system, so a fan-out of jobs that each do a few seconds of work is paced by how fast they can be
    scheduled rather than by the work: in the HPRC v2.1 run (Slurm, 465 haplotypes), sanitizing every
    chromosome of every haplotype took 89 min as ~11k jobs of 9 s each """
    batches = []
    batch_bytes = 0
    for name, size in zip(names, sizes):
        if not batches or batch_bytes + size > max_bytes:
            batches.append([])
            batch_bytes = 0
        batches[-1].append(name)
        batch_bytes += size
    return batches

class FastaFileID(FileID):
    """ the FileID of a fasta stored compressed, carrying the size it has uncompressed (raw_size) as well as the size
    it is stored at (size, which is what Toil goes by).  the pipeline's resource estimates, and the choices it makes
    by size (which genomes to train a scoring model on, for one), were set on uncompressed fasta, which the size of a
    compressed one can't tell them.  like any FileID, it survives the pickling of job arguments and promises """
    def __init__(self, fileStoreID, size, executable=False, raw_size=None):
        super().__init__(fileStoreID, size, executable)
        self.raw_size = size if raw_size is None else raw_size

    @classmethod
    def with_raw_size(cls, file_id, raw_size):
        """ file_id, carrying raw_size """
        return cls(str(file_id), file_id.size, file_id.executable, raw_size)

def fasta_raw_size(file_id):
    """ the size of a fasta file id uncompressed: what a FastaFileID carries, or the size of any other """
    return getattr(file_id, 'raw_size', file_id.size)

# The bgzip level of the fastas the pangenome pipeline keeps in the jobstore (sanitize_fasta_header with bgzip,
# split_fa_into_contigs).  Extracting a 3.08 GB HPRC haplotype on one core of a cluster node and compressing it:
#   level            1      2      3      4      default (6)
#   seconds         61     73     98    132    250
#   MB             965    939    856    809    804
FASTA_BGZIP_LEVEL = 3
# bytes of uncompressed fasta per second that bgzip compresses at FASTA_BGZIP_LEVEL on one core, from the same test
FASTA_BGZIP_BYTES_PER_SEC = 31e6
# bytes of uncompressed fasta per second that read_fasta_plain() gets back out of bgzip: 610 MB in 4.8 s on one core,
# level 3 (gzip -dc took 4-6 s)
FASTA_GUNZIP_BYTES_PER_SEC = 125e6

def write_fasta_bgzip(file_store, raw_path, out_path=None, threads=1):
    """ write the fasta at raw_path to the jobstore bgzipped (at out_path, raw_path + '.gz' by default), removing
    raw_path.  Returns a FastaFileID, carrying the size it has uncompressed.  The pipeline's C tools read gzip, as
    do minigraph, minimap2, mash and samtools faidx (which needs it to be bgzip) """
    raw_size = os.path.getsize(raw_path)
    out_path = out_path or raw_path + '.gz'
    cactus_call(parameters=['bgzip', '-l', str(FASTA_BGZIP_LEVEL), '--threads', str(max(1, int(threads))), '-c',
                            raw_path], outfile=out_path)
    os.remove(raw_path)
    return FastaFileID.with_raw_size(file_store.writeGlobalFile(out_path), raw_size)

def fasta_is_gzipped(path):
    """ whether the (fasta) file at path is gzipped, bgzipped included, by its first two bytes """
    with open(path, 'rb') as fa_file:
        return fa_file.read(2) == b'\x1f\x8b'

def read_fasta_plain(file_store, file_id, plain_path):
    """ read the fasta file_id to plain_path, uncompressed, for the steps whose tools need a plain file: the
    whole genomes of cactus's own pipelines are kept bgzipped in the jobstore (chunks are not).  Whether it is
    gzipped is told by its first two bytes, read from the jobstore, so a plain one is read straight to plain_path
    as ever.  A gzipped one is decompressed as it streams out of the jobstore, so the compressed copy never
    lands on local disk.  Returns whether it was gzipped, for write_fasta_like() """
    with file_store.readGlobalFileStream(file_id) as stream:
        gzipped = stream.read(2) == b'\x1f\x8b'
    if not gzipped:
        file_store.readGlobalFile(file_id, plain_path)
        return False
    with file_store.readGlobalFileStream(file_id) as stream, gzip.GzipFile(fileobj=stream) as gz_stream, \
         open(plain_path, 'wb') as plain_file:
        shutil.copyfileobj(gz_stream, plain_file, 1 << 22)
    return True

def fasta_gzip_secs(file_id, threads=1, rewrite=True):
    """ seconds a step spends getting the fasta file_id out of bgzip (read_fasta_plain()) and, if rewrite, back
    into it on threads cores (write_fasta_like()).  0 unless it is kept bgzipped, which its FastaFileID tells by a
    raw size bigger than its size, or if it is not yet a file (a promise) """
    if not hasattr(file_id, 'size') or fasta_raw_size(file_id) <= file_id.size:
        return 0
    raw_size = fasta_raw_size(file_id)
    secs = raw_size / FASTA_GUNZIP_BYTES_PER_SEC
    if rewrite:
        secs += raw_size / (FASTA_BGZIP_BYTES_PER_SEC * max(1, threads))
    return secs

def write_fasta_like(file_store, path, gzipped, threads=1):
    """ write the fasta at path to the jobstore as the step's input was stored: bgzipped (write_fasta_bgzip(),
    which removes path) if it was gzipped, as it is """
    if gzipped:
        return write_fasta_bgzip(file_store, path, threads=threads)
    return file_store.writeGlobalFile(path)

def add_cactus_toil_options(parser):
    """ Add cactus-specific options on top of Toil's default argument parser
    (Job.Runner.getDefaultArgumentParser).  Call this right after creating the parser. """
    parser.add_argument("--walltimeFactor", type=float, default=WALLTIME_FACTOR,
                        help="Multiply every per-job walltime Cactus estimates by this factor. "
                             "Raise it if jobs are being killed for running over their time; 0 "
                             "turns the estimates off, leaving every job on Toil's "
                             "--defaultWalltime [default: {}]".format(WALLTIME_FACTOR))
    parser.add_argument("--minWalltime", type=int, default=WALLTIME_MIN,
                        help="Minimum walltime, in seconds, that Cactus requests for a job "
                             "[default: {}]".format(WALLTIME_MIN))
    parser.add_argument("--maxWalltime", type=int, default=0,
                        help="Maximum walltime, in seconds, that Cactus requests for a job "
                             "[default: on Slurm, the longest time limit of any partition the "
                             "jobs could land on, halved when --doubleTime is on to leave room "
                             "for the retry; otherwise none]")


def makeURL(path_or_url):
    """ a local path is quoted on its way into a file:// URL, as Toil unquotes it on the way out:
    a raw '#' would otherwise read as the start of a fragment, and HG002#1.fa be imported from (or
    exported to) HG002 """
    if urlparse(path_or_url).scheme == '':
        return "file://" + quote(os.path.abspath(path_or_url))
    else:
        return path_or_url

# Minigraph-Cactus genome names follow PanSN (https://github.com/pangenome/PanSN-spec): a genome
# is SAMPLE#HAPLOTYPE, the first two fields of the SAMPLE#HAPLOTYPE#CONTIG path names in the
# graph, or just SAMPLE for haplotype 0.  A genome is spelled one way from the seqfile on, SAMPLE
# for haplotype 0 (S288C#0 is S288C) and SAMPLE#HAPLOTYPE for any other, and used as-is
# throughout: in the id=EVENT| fasta prefixes, the HAL and the MAF.  Only the graph's path names
# spell out the #0.
#
# Cactus used to spell the haplotype SAMPLE.HAPLOTYPE.  A seqfile is still read that way while
# <graphmap dotHaplotypes="1"> (the default): a name with no '#' that ends in .N (N all digits) is
# rewritten to SAMPLE#N, and keeping a '.' before trailing digits takes a #0 (GCA_054883195.1#0).
# That is the only place a '.' is ever read as a haplotype: past the seqfile, and anywhere with
# dotHaplotypes="0", it is part of the sample name (KOLF2.1J, GCA_054883195.1)
_PANSN_HAPLOTYPE_RE = re.compile(r'[0-9]+')

def split_dot_haplotype(name):
    """ (SAMPLE, N) if name is SAMPLE.N, the old spelling of a haplotype, else None """
    dot = name.rfind('.')
    if '#' not in name and dot > 0 and _PANSN_HAPLOTYPE_RE.fullmatch(name[dot + 1:]):
        return name[:dot], name[dot + 1:]
    return None

def normalize_pangenome_name(name, dot_haplotypes=False):
    """ the canonical spelling of a pangenome genome name: SAMPLE for haplotype 0, else SAMPLE#HAP
    with HAP without leading zeros (as vg stores it).  dot_haplotypes is for a name as given in a
    seqfile (<graphmap dotHaplotypes>), and reads the old SAMPLE.HAP spelling as SAMPLE#HAP.  raises
    RuntimeError on a name the pipeline cannot carry """
    def invalid(why):
        raise RuntimeError('Genome name "{}" is invalid: {}'.format(name, why))
    if not name:
        invalid('it is empty')
    if name.startswith('.'):
        invalid('it begins with "."')
    if '|' in name or any(c.isspace() for c in name):
        invalid('it contains whitespace or "|"')
    if name.count('#') > 1:
        invalid('a genome name is SAMPLE#HAPLOTYPE (PanSN), so it can contain at most one "#"')
    sample, hash_sep, hap = name.partition('#')
    if hash_sep:
        if not sample:
            invalid('the sample name before "#" is empty')
        if not _PANSN_HAPLOTYPE_RE.fullmatch(hap):
            invalid('the haplotype after "#" must be an integer')
    elif dot_haplotypes and split_dot_haplotype(name):
        sample, hap = split_dot_haplotype(name)
    return '{}#{}'.format(sample, int(hap)) if hap and int(hap) else sample

def split_pangenome_name(name):
    """ (sample, haplotype) of a genome name as spelled from the seqfile on (see
    normalize_pangenome_name), haplotype 0 when it doesn't give one.  a '.' is never read as a
    haplotype here """
    sample, _, hap = name.partition('#')
    if hap and not _PANSN_HAPLOTYPE_RE.fullmatch(hap):
        raise RuntimeError('Genome name "{}" is not SAMPLE#HAPLOTYPE'.format(name))
    return sample, int(hap) if hap else 0

def pangenome_name_to_pansn_prefix(name):
    """ the SAMPLE#HAP prefix of the graph path names for a genome """
    return '{}#{}'.format(*split_pangenome_name(name))

def pangenome_name_sample(name):
    """ the PanSN sample of a genome, which is what vg means by a sample (ex vg deconstruct -P) """
    return split_pangenome_name(name)[0]

def resolve_pangenome_name(name, names, dot_haplotypes=False):
    """ the genome in names (a seqfile's, as normalized) that name, as given on the command line,
    refers to, or None.  a name that is one of them is taken as it is (so GCA_054883195.1 finds a
    haplotype 0 genome of that name), and any other is normalized the way the seqfile's names were
    (so S288C#0 finds S288C and, with dot_haplotypes, HG002.1 finds HG002#1) """
    if name in names:
        return name
    norm = normalize_pangenome_name(name, dot_haplotypes)
    return norm if norm in names else None

def pangenome_file_name(name):
    """ a genome name as it appears in the name of a file that is imported or exported.  A '#' can't
    be got into an S3 or GS key through Toil at all, so it becomes a '.', which keeps the layout of
    the files the same as when the name was spelled HG002.1.  Two of a seqfile's genomes that would
    collide this way (GCA_054883195.1 and GCA_054883195#1) are an error when it is read """
    return name.replace('#', '.')

def pangenome_seqfile_name(name):
    """ a genome name as cactus writes it into a seqfile for a later step to read.  that's the name
    itself, unless it would read as the old SAMPLE.N spelling of a haplotype, when it gets its #0
    back (GCA_054883195.1#0): the seqfile then means the same genomes to a step whatever its
    <graphmap dotHaplotypes> """
    return name + '#0' if split_dot_haplotype(name) else name

# cactus-align tags its raw, per-chromosome hal2vg output as <chrom>.raw.vg.  cactus-graphmap-join
# writes the normalized graphs for the same chromosomes into <outName>.chroms/, and when both were
# called <chrom>.vg the two were easy to mix up
RAW_VG_SUFFIX = '.raw'

def vg_chrom_name(vg_path):
    """ the chromosome name of a per-chromosome vg file: its basename with the .vg extension and
    the .raw tag stripped.  the tag is only removed if it's there, so alignments made before it
    existed (and hand-made inputs) still name their chromosomes the same way """
    base = os.path.splitext(os.path.basename(vg_path))[0]
    if base.endswith(RAW_VG_SUFFIX):
        base = base[:-len(RAW_VG_SUFFIX)]
    return base

def catFiles(filesToCat, catFile):
    """Cats a bunch of files into one file. Ensures a no more than maxCat files
    are concatenated at each step.
    """
    if len(filesToCat) == 0: #We must handle this case or the cat call will hang waiting for input
        open(catFile, 'w').close()
        return
    maxCat = 25
    system("cat %s > %s" % (" ".join(filesToCat[:maxCat]), catFile))
    filesToCat = filesToCat[maxCat:]
    while len(filesToCat) > 0:
        system("cat %s >> %s" % (" ".join(filesToCat[:maxCat]), catFile))
        filesToCat = filesToCat[maxCat:]

def cactusRootPath():
    """
    function for finding external location
    """
    import cactus
    i = os.path.abspath(cactus.__file__)
    return os.path.split(i)[0]

def getLogLevelString2(logLevelString):
    """Gets the log level string for the binary
    """
    if logLevelString == None:
        return getLogLevelString()
    return logLevelString

def getOptionalAttrib(node, attribName, typeFn=None, default=None, errorIfNotPresent=False):
    """Get an optional attrib, or default if not set or node is None
    """
    if node != None and attribName in node.attrib:
        if typeFn != None:
            if typeFn == bool:
                aname = node.attrib[attribName].lower()
                if aname == 'false':
                    return False
                elif aname == 'true':
                    return True
                else:
                    return bool(int(node.attrib[attribName]))
            return typeFn(node.attrib[attribName])
        return node.attrib[attribName]
    if errorIfNotPresent:
        raise RuntimeError("Could not find attribute %s in %s node" % (attribName, node))
    return default

def findRequiredNode(configNode, nodeName):
    """Retrieve an xml node, complain if it's not there."""
    nodes = configNode.findall(nodeName)
    if nodes == None:
        raise RuntimeError("Could not find any nodes with name %s in %s node" % (nodeName, configNode))
    assert len(nodes) == 1, "More than 1 node for %s in config XML" % nodeName
    return nodes[0]

#############################################
#############################################
#All the following provide command line wrappers
#for core programs in the cactus pipeline.
#############################################
#############################################


def _fn(toilDir,
      logLevel=None, retryCount=0,
      batchSystem="single_machine",
      rescueJobFrequency=None,
      buildAvgs=False,
      buildHal=False,
      buildFasta=False,
      toilStats=False,
      maxThreads=None,
      maxCpus=None,
      defaultMemory=None,
      logFile=None):
    logLevel = getLogLevelString2(logLevel)
    args = [toilDir, "--logLevel", logLevel]
    if buildAvgs:
        args += ["--buildAvgs"]
    if buildHal:
        args += ["--buildHal"]
    if buildFasta:
        args += ["--buildFasta"]
    #Jobtree args
    if batchSystem is not None:
        args += ["--batchSystem", batchSystem]
    if retryCount is not None:
        args += ["--retryCount", str(retryCount)]
    if rescueJobFrequency is not None:
        args += ["--rescueJobFrequency", str(rescueJobFrequency)]
    if toilStats:
        args += ["--stats"]
    if maxThreads is not None:
        args += ["--maxThreads", str(maxThreads)]
    if maxCpus is not None:
        args += ["--maxCpus", str(maxCpus)]
    if defaultMemory is not None:
        args += ["--defaultMemory", str(defaultMemory)]
    if logFile is not None:
        args += ["--logFile", logFile]
    return args

def runCactusWorkflow(experimentFile,
                      toilDir,
                      logLevel=None, retryCount=0,
                      batchSystem="single_machine",
                      rescueJobFrequency=None,
                      skipAlignments=False,
                      buildAvgs=False,
                      buildHal=False,
                      buildFasta=False,
                      toilStats=False,
                      maxThreads=None,
                      maxCpus=None,
                      defaultMemory=None,
                      logFile=None,
                      intermediateResultsUrl=None,
                      extraToilArgumentsString=""):
    args = ["--experiment", experimentFile] + _fn(toilDir,
                      logLevel, retryCount, batchSystem, rescueJobFrequency,
                      buildAvgs, buildHal, buildFasta, toilStats, maxThreads, maxCpus, defaultMemory, logFile)
    if intermediateResultsUrl is not None:
        args += ["--intermediateResultsUrl", intermediateResultsUrl]

    import cactus.pipeline.cactus_workflow as cactus_workflow
    cactus_workflow.runCactusWorkflow(args)
    logger.info("Ran the cactus workflow okay")

def runCactusProgressive(seqFile,
                         configFile,
                         toilDir,
                         logLevel=None, retryCount=0,
                         batchSystem="single_machine",
                         rescueJobFrequency=None,
                         skipAlignments=False,
                         buildHal=True,
                         buildAvgs=False,
                         toilStats=False,
                         maxCpus=None):
    opts = Job.Runner.getDefaultOptions(toilDir)
    opts.batchSystem = batchSystem if batchSystem is not None else opts.batchSystem
    opts.logLevel = logLevel if logLevel is not None else opts.logLevel
    opts.maxCores = maxCpus if maxCpus is not None else opts.maxCores
    # Used for tests
    opts.scale = 0.1
    opts.retryCount = retryCount if retryCount is not None else opts.retryCount
    # This *shouldn't* be necessary, but it looks like the toil
    # deadlock-detection still has issues.
    opts.deadlockWait = 3600

    opts.buildHal = buildHal
    opts.buildAvgs = buildAvgs
    opts.buildFasta = True
    if toilStats:
        opts.stats = True
    opts.seqFile = seqFile
    opts.configFile = configFile
    opts.database = 'kyoto_tycoon'
    opts.root = None
    opts.outputHal = '/dev/null'
    opts.intermediateResultsUrl = None
    from cactus.progressive.cactus_progressive import runCactusProgressive as runRealCactusProgressive
    runRealCactusProgressive(opts)

def runToilStats(toil, outputFile):
    system("toil stats %s --outputFile %s" % (toil, outputFile))
    logger.info("Ran the job-tree stats command apparently okay")

def runGetChunks(sequenceFiles, chunksDir, chunkSize, overlapSize, work_dir=None):
    chunks = cactus_call(work_dir=work_dir,
                         check_output=True,
                         parameters=["faffy", "chunk",
                                     "--logLevel", getLogLevelString(),
                                     "--chunkSize", str(chunkSize),
                                     "--overlap", str(overlapSize),
                                     "--dir", chunksDir] + sequenceFiles)
    return [chunk for chunk in chunks.split("\n") if chunk != ""]

def getDockerOrg():
    """Get where we should find the cactus containers."""
    if "CACTUS_DOCKER_ORG" in os.environ:
        return os.environ["CACTUS_DOCKER_ORG"]
    else:
        return "quay.io/comparative-genomics-toolkit"

def getDockerTag(gpu=False):
    """Get what docker tag we should use for the cactus image
    Default: latest release (which is all there is on quay these days)
    otherwise, either forced to be latest or the current cactus commit."""
    if 'CACTUS_DOCKER_TAG' in os.environ:
        return os.environ['CACTUS_DOCKER_TAG']
    elif 'CACTUS_USE_LATEST' in os.environ:
        return "latest"    
    else:
        # must be manually kept current with each release        
        return 'v4.0.0' + ('-gpu' if gpu else '')

def getDockerImage(gpu=False):
    """Get fully specified Docker image name."""
    return "%s/cactus:%s" % (getDockerOrg(), getDockerTag(gpu))

def maxMemUsageOfContainer(containerInfo):
    """Return the max RSS usage (in bytes) of a container, or None if something failed."""
    if containerInfo['id'] is None:
        # Try to get the internal container ID from the docker name
        try:
            id = popenCatch("docker inspect -f '{{.Id}}' %s" % containerInfo['name']).strip()
            containerInfo['id'] = id
        except:
            # Not yet running
            return None
    # Try to check for the maximum memory usage ever used by that
    # container, in a few different possible locations depending on
    # the distribution
    possibleLocations = ["/sys/fs/cgroup/memory/docker/%s/memory.max_usage_in_bytes",
                         "/sys/fs/cgroup/memory/system.slice.docker-%s.scope/memory.max_usage_in_bytes"]
    possibleLocations = [s % containerInfo['id'] for s in possibleLocations]
    for location in possibleLocations:
        try:
            with open(location) as f:
                return int(f.read())
        except IOError:
            # Not at this location, or sysfs isn't mounted
            continue
    return None

# send a time/date stamped message to the realtime logger, truncating it
# if it's too long (so it's less likely to be dropped)
def cactus_realtime_log(msg, max_len = 1500, log_debug=False):
    if len(msg) > max_len:
        msg = msg[:max_len-207] + " <...> " + msg[-200:]
    if not log_debug:
        RealtimeLogger.info("{}: {}".format(datetime.now(), msg))
    else:
        RealtimeLogger.debug("{}: {}".format(datetime.now(), msg))
        
def setupBinaries(options):
    """Ensure that Cactus's C/C++ components are ready to run, and set up the environment."""
    if options.latest:
        os.environ["CACTUS_USE_LATEST"] = "1"
    if options.binariesMode is not None:
        # Mode is specified on command line
        mode = options.binariesMode
    else:
        # Might be specified through the environment, or not, in which
        mode = os.environ.get("CACTUS_BINARIES_MODE")

    def verify_docker():
        # If running without Docker, verify that we can find the Cactus executables
        from distutils.spawn import find_executable
        if find_executable('docker') is None:
            raise RuntimeError("The `docker` executable wasn't found on the "
                               "system. Please install Docker if possible, or "
                               "use --binariesMode local and add cactus's bin "
                               "directory to your PATH.")
    def verify_local():
        from distutils.spawn import find_executable
        if find_executable('cactus_consolidated') is None:
            raise RuntimeError("Cactus isn't using Docker, but it can't find "
                               "the Cactus binaries. Please add Cactus's bin "
                               "directory to your PATH (and run `make` in the "
                               "Cactus directory if you haven't already).")

    if mode is None:
        # there is no mode set, we use local if it's available, otherwise default to docker
        try:
            verify_local()
            mode = "local"
        except:
            verify_docker()
            mode = "docker"
    elif mode == "docker":
        verify_docker()
    elif mode == "local":
        verify_local()
    else:
        assert mode == "singularity"
        jobStoreType, locator = Toil.parseLocator(options.jobStore)
        if jobStoreType == "file":
            # if not using a local jobStore, then don't set the `SINGULARITY_CACHEDIR`
            # in this case, the image will be downloaded on each call
            if options.containerImage:
                imgPath = os.path.abspath(options.containerImage)
                os.environ["CACTUS_USE_LOCAL_SINGULARITY_IMG"] = "1"
            else:
                # When SINGULARITY_CACHEDIR is set, singularity will refuse to store images in the current directory
                if 'SINGULARITY_CACHEDIR' in os.environ:
                    imgPath = os.path.join(os.environ['SINGULARITY_CACHEDIR'], "cactus.img")
                else:
                    imgPath = os.path.join(os.path.abspath(locator), "cactus.img")
            os.environ["CACTUS_SINGULARITY_IMG"] = imgPath
            if options.workDir:
                os.environ['SINGULARITY_TMPDIR'] = os.path.abspath(options.workDir)
            elif 'TMPDIR' in os.environ:
                os.environ['SINGULARITY_TMPDIR'] = os.environ['TMPDIR']
            else:
                os.environ['SINGULARITY_TMPDIR'] = os.path.abspath(locator)

    os.environ["CACTUS_BINARIES_MODE"] = mode

    if options.workDir:
        os.environ['TMPDIR'] = os.path.abspath(options.workDir)

def importSingularityImage(options):
    """Import the Singularity image from Docker if using Singularity."""
    mode = os.environ.get("CACTUS_BINARIES_MODE", "docker")
    localImage = os.environ.get("CACTUS_USE_LOCAL_SINGULARITY_IMG", "0")
    if mode == "singularity" and Toil.parseLocator(options.jobStore)[0] == "file":
        imgPath = os.environ["CACTUS_SINGULARITY_IMG"]
        # If not using local image, pull the docker image
        if localImage == "0":
            # Singularity will complain if the image file already exists. Remove it.
            try:
                os.remove(imgPath)
            except OSError:
                # File doesn't exist
                pass
            # Singularity 2.4 broke the functionality that let --name
            # point to a path instead of a name in the CWD. So we change
            # to the proper directory manually, then change back after the
            # image is pulled.
            # NOTE: singularity writes images in the current directory only
            #       when SINGULARITY_CACHEDIR is not set
            oldCWD = os.getcwd()
            os.chdir(os.path.dirname(imgPath))
            # --size is deprecated starting in 2.4, but is needed for 2.3 support. Keeping it in for now.
            gpu = bool(options.gpu) if 'gpu' in options else False
            try:
                subprocess.check_call(["singularity", "pull", "--size", "2000", "--name", os.path.basename(imgPath),
                                       "docker://" + getDockerImage(gpu=gpu)], stderr=subprocess.PIPE)
            except subprocess.CalledProcessError:
                # Call failed, try without --size, required for singularity 3+
                subprocess.check_call(["singularity", "pull", "--name", os.path.basename(imgPath),
                                       "docker://" + getDockerImage(gpu=gpu)])
            os.chdir(oldCWD)
        else:
            logger.info("Using pre-built singularity image: '{}'".format(imgPath))

def singularityCommand(tool=None,
                       work_dir=None,
                       parameters=None,
                       port=None,
                       file_store=None,
                       gpus=None,
                       cpus=None):

    if parameters is None:
        parameters = []
    if work_dir is None:
        work_dir = os.getcwd()

    base_singularity_call = ['singularity', '--silent', 'exec']

    # Mount workdir as /mnt and work in there.
    # Hope the image actually has a /mnt available.
    # Otherwise this silently doesn't mount.
    # But with -u (user namespaces) we have no luck pointing in-container
    # home at anything other than our real home (like something under /var
    # where Toil puts things).
    # Note that we target Singularity 3+.
    base_singularity_call += ['-u', '-B', '{}:{}'.format(os.path.abspath(work_dir), '/mnt'), '--pwd', '/mnt']
    if gpus:
        base_singularity_call += ['--nv']
    #todo: it seems like this would be useful (eg to hopefully limit squashfs resources) but it doesn't work
    #      on our cluster (crytpic cgroups errors)
    #if cpus:
    #    base_singularity_call += ['--cpus', str(cpus)]
    
    if "CACTUS_SINGULARITY_IMG" in os.environ:
        # old logic: just run a local image
        # (this was toggled by only setting CACTUS_SINGULARITY_IMG when using a local jobstore in cactus_progressive.py)
        base_singularity_call += [os.environ['CACTUS_SINGULARITY_IMG']] 
        base_singularity_call.extend(parameters)
        return base_singularity_call
    else:
        # workaround for kubernetes toil: explicitly make a local image
        # (see https://github.com/vgteam/toil-vg/blob/master/src/toil_vg/singularity.py)

        # Problem: Multiple Singularity downloads sharing the same cache directory will
        # not work correctly. See https://github.com/sylabs/singularity/issues/3634
        # and https://github.com/sylabs/singularity/issues/4555.

        # As a workaround, we have out own cache which we manage ourselves.
        home_dir = str(pathlib.Path.home())
        default_singularity_dir = os.path.join(home_dir, '.singularity')
        cache_dir = os.path.join(os.environ.get('SINGULARITY_CACHEDIR',  default_singularity_dir), 'toil')
        os.makedirs(cache_dir, exist_ok=True)

        # hack to transform back to docker image
        if tool == 'cactus':
            tool = getDockerImage(gpu = bool(gpus))
        # not a url or local file? try it as a Docker specifier
        if not tool.startswith('/') and '://' not in tool:
            tool = 'docker://' + tool

        # What name in the cache dir do we want?
        # We cache everything as sandbox directories and not .sif files because, as
        # laid out in https://github.com/sylabs/singularity/issues/4617, there
        # isn't a way to run from a .sif file and have write permissions on system
        # directories in the container, because the .sif build process makes
        # everything owned by root inside the image. Since some toil-vg containers
        # (like the R one) want to touch system files (to install R packages at
        # runtime), we do it this way to act more like Docker.
        #
        # Also, only sandbox directories work with user namespaces, and only user
        # namespaces work inside unprivileged Docker containers like the Toil
        # appliance.
        sandbox_dirname = os.path.join(cache_dir, '{}.sandbox'.format(hashlib.sha256(tool.encode('utf-8')).hexdigest()))

        if not os.path.exists(sandbox_dirname):
            # We atomically drop the sandbox at that name when we get it

            # Make a temp directory to be the sandbox
            temp_sandbox_dirname = tempfile.mkdtemp(dir=cache_dir)

            # Download with a fresh cache to a sandbox
            download_env = os.environ.copy()
            download_env['SINGULARITY_CACHEDIR'] = file_store.getLocalTempDir() if file_store else tempfile.mkdtemp(dir=work_dir)
            build_cmd = ['singularity', 'build', '-s', '-F', temp_sandbox_dirname, tool]

            cactus_realtime_log("Running the command: \"{}\"".format(' '.join(build_cmd)))
            start_time = time.time()
            subprocess.check_call(build_cmd, env=download_env)
            run_time = time.time() - start_time
            cactus_realtime_log("Successfully ran the command: \"{}\" in {} seconds".format(' '.join(build_cmd), run_time))

            # Clean up the Singularity cache since it is single use
            shutil.rmtree(download_env['SINGULARITY_CACHEDIR'])

            try:
                # This may happen repeatedly but it is atomic
                os.rename(temp_sandbox_dirname, sandbox_dirname)
            except OSError as e:
                if e.errno in (errno.EEXIST, errno.ENOTEMPTY):
                    # Can't rename a directory over another
                    # Make sure someone else has made the directory
                    assert os.path.exists(sandbox_dirname)
                    # Remove our redundant copy
                    shutil.rmtree(temp_sandbox_dirname)
                else:
                    raise

            # TODO: we could save some downloading by having one process download
            # and the others wait, but then we would need a real fnctl locking
            # system here.
        return base_singularity_call + [sandbox_dirname] + parameters


def dockerCommand(tool=None,
                  work_dir=None,
                  parameters=None,
                  rm=True,
                  port=None,
                  dockstore=None,
                  entrypoint=None,
                  gpus=None,
                  cpus=None):
    # This is really dumb, but we have to work around an intersection
    # between two bugs: one in CoreOS where /etc/resolv.conf is
    # sometimes missing temporarily, and one in Docker where it
    # refuses to start without /etc/resolv.conf.
    while not os.path.exists('/etc/resolv.conf'):
        pass

    base_docker_call = ['docker', 'run',
                        '--interactive',
                        '--net=host',
                        '--log-driver=none',
                        '-u', '%s:%s' % (os.getuid(), os.getgid()),
                        '-v', '{}:/data'.format(os.path.abspath(work_dir))]
    if gpus:
        if 'SLURM_JOB_GPUS' in os.environ:
            # this allows slurm to identify which gpus are free
            base_docker_call += ['--gpus', '"device={}"'.format(os.environ['SLURM_JOB_GPUS'])]            
        else:                    
            base_docker_call += ['--gpus', str(gpus)]
    if cpus:
        base_docker_call += ['--cpus', str(cpus)]

    if entrypoint is not None:
        base_docker_call += ['--entrypoint', entrypoint]
    else:
        base_docker_call += ['--entrypoint', '/opt/cactus/wrapper.sh']

    if port is not None:
        base_docker_call += ["-p", "%d:%d" % (port, port)]

    containerInfo = { 'name': str(uuid.uuid4()), 'id': None }
    base_docker_call.extend(['--name', containerInfo['name']])
    if rm:
        base_docker_call.append('--rm')

    docker_tag = getDockerTag(gpu=bool(gpus))
    tool = "%s/%s:%s" % (dockstore, tool, docker_tag)
    call = base_docker_call + [tool] + parameters
    return call, containerInfo

def prepareWorkDir(work_dir, parameters):
    if not work_dir:
        # Make sure all the paths we're accessing are in the same directory
        files = [par for par in parameters if os.path.isfile(par)]
        folders = [par for par in parameters if os.path.isdir(par)]
        work_dirs = set([os.path.dirname(fileName) for fileName in files] + [os.path.dirname(folder) for folder in folders])
        _log.info("Work dirs: %s" % work_dirs)
        if len(work_dirs) > 1:
            work_dir = os.path.commonprefix(list(work_dirs))
        elif len(work_dirs) == 1:
            work_dir = work_dirs.pop()

    #If there are no input files, or if their MRCA is '' (when working
    #with relative paths), just set the current directory as the work
    #dir
    if work_dir is None or work_dir == '':
        work_dir = os.getcwd()
    _log.info("Docker work dir: %s" % work_dir)

    #We'll mount the work_dir containing the paths as /data in the container,
    #so set all the paths to their basenames. The container will access them at
    #/data/<path>
    def adjustPath(path, wd):
        # Hack to relativize paths that are not provided as a
        # single argument (i.e. multiple paths that are
        # space-separated and quoted)
        if wd != '.':
            if not wd.endswith('/'):
                wd = wd + '/'
            return path.replace(wd, '')
        else:
            return path

    if work_dir and os.environ.get('CACTUS_DOCKER_MODE', 1) != "0":
        parameters = [adjustPath(par, work_dir) for par in parameters]
    return work_dir, parameters

# shlex.quote's safe set leaves out '#', so every PanSN file name (HG02257#2.fa) got quoted, and
# with CACTUS_LOG_MEMORY the whole bash -c script is quoted again around it, which logs each one as
# '"'"'HG02257#2.fa'"'"'.  '#' only starts a comment at the beginning of a word, so leave it bare
# anywhere else
_shell_unsafe = re.compile(r'[^\w@%+=:,./#-]', re.ASCII)

def shell_quote(s):
    """ shlex.quote, but without quoting a '#' that is not the first character """
    if s and not s.startswith('#') and _shell_unsafe.search(s) is None:
        return s
    return shlex.quote(s)

def cactus_call(tool=None,
                work_dir=None,
                parameters=None,
                rm=True,
                check_output=False,
                infile=None,
                outfile=None,
                outappend=False,
                stdin_string=None,
                server=False,
                shell=False,
                port=None,
                check_result=False,
                dockstore=None,
                soft_timeout=None,
                job_name=None,
                features=None,
                fileStore=None,
                returnStdErr=False,
                realtimeStderrPrefix=None,
                gpus=None,
                cpus=None,
                job_memory=None,
                rt_log_cmd=True):
    mode = os.environ.get("CACTUS_BINARIES_MODE", "docker")
    if dockstore is None:
        dockstore = getDockerOrg()
    if parameters is None:
        parameters = []
    if tool is None:
        tool = "cactus"
    
    entrypoint = None
    if (len(parameters) > 0) and isinstance(parameters[0], list):
        # We have a list of lists, which is the convention for commands piped into one another.
        flattened = [i for sublist in parameters for i in sublist]
        chain_params = [' '.join(map(shell_quote, q)) for q in parameters]
        parameters = ['bash', '-c', 'set -eo pipefail && ' + ' | '.join(chain_params)]
        if mode == "docker":
            # We want to shell into bash directly rather than going
            # through the default cactus entrypoint.
            entrypoint = '/bin/bash'
            parameters = parameters[1:]
            work_dir, _ = prepareWorkDir(work_dir, flattened)

    if mode in ("docker", "singularity"):
        work_dir, parameters = prepareWorkDir(work_dir, parameters)

    if mode == "docker":
        call, containerInfo = dockerCommand(tool=tool,
                                            work_dir=work_dir,
                                            parameters=parameters,
                                            rm=rm,
                                            port=port,
                                            dockstore=dockstore,
                                            entrypoint=entrypoint,
                                            gpus=gpus, cpus=cpus)
    elif mode == "singularity":
        call = singularityCommand(tool=tool, work_dir=work_dir,
                                  parameters=parameters, port=port, file_store=fileStore,
                                  gpus=gpus, cpus=cpus)
    else:
        assert mode == "local"
        call = parameters

    if stdin_string:
        stdinFileHandle = subprocess.PIPE
    elif infile:
        stdinFileHandle = open(infile, 'r')
    else:
        stdinFileHandle = subprocess.DEVNULL
    stdoutFileHandle = None
    outfile_tmp = None
    outfile_append_size = None
    if outfile and (server or soft_timeout is not None):
        # Both of these return before the staging below is finalised: server
        # hands back a process that is still running, and a soft timeout
        # interrupts one on purpose.  The .part file would be left where it is
        # and outfile would never appear at all, so say so here rather than
        # lose the output quietly.  Nothing passes either combination today.
        raise RuntimeError("cactus_call: outfile cannot be combined with server or soft_timeout")
    # check_output takes stdout for itself below, in which case there is nothing
    # to stage and opening the file would only strand it
    if outfile and not check_output:
        if outappend:
            # cannot be staged, so remember where the file ended in order to be
            # able to roll a failed append back off it below
            outfile_append_size = os.path.getsize(outfile) if os.path.exists(outfile) else 0
            stdoutFileHandle = open(outfile, 'a')
        else:
            # Stage under a temporary name and rename only once the command has
            # both exited cleanly and had its output confirmed on disk.  Tools
            # that do not check their own writes exit 0 after a short write, and
            # the truncated file they leave usually still parses, so the name
            # appearing at all has to be the signal that the output is whole.
            outfile_tmp = outfile + '.part'
            stdoutFileHandle = open(outfile_tmp, 'w')
    if check_output:
        stdoutFileHandle = subprocess.PIPE

    _log.info("Running the command %s" % call)
    if rt_log_cmd:
        rt_message = 'Running the command: \"{}\"'.format(' '.join(call))
        if features:
            rt_message += ' (features={})'.format(features)    
        cactus_realtime_log(rt_message, log_debug = 'ktremotemgr' in call)

    # hack to keep track of memory usage for single machine
    time_v = os.environ.get("CACTUS_LOG_MEMORY") is not None and 'ktserver' not in call and 'redis-server' not in call

    # use /usr/bin/time -v to get peak memory usage
    if time_v:
        if not shell:
            shell = True
            call = ' '.join(shell_quote(t) for t in call)
        call = '/usr/bin/time -f "CACTUS-LOGGED-MEMORY-IN-KB: %M" {}'.format(call)

    # optionally pipe stderr (but only if realtime logging enabled)
    # note the check below if realtime logging is enabled is rather hacky
    pid = None
    if realtimeStderrPrefix and RealtimeLogger.getLogger().level < logging.CRITICAL:
        # Make our pipe
        rfd, wfd = os.pipe()
        rfile = os.fdopen(rfd, 'rb', 0)
        wfile = os.fdopen(wfd, 'wb', 0)
        # And a different pipe for the memory log
        mlrfd, mlwfd = os.pipe()
        mlrfile = os.fdopen(mlrfd, 'rb', 0)
        mlwfile = os.fdopen(mlwfd, 'wb', 0)
                
        # Fork our child process (pid == 0) to catch stderr and log it
        pid = os.fork()
        if pid == 0:
            wfile.close()
            mlrfile.close()
            mem_log_line = ''
            while 1:
                data = rfile.readline()
                if not data:
                    break
                line = data.strip().decode()
                if 'CACTUS-LOGGED-MEMORY-IN-KB:' in line:
                    mem_log_line = line
                else:
                    RealtimeLogger.info('{}: {}'.format(realtimeStderrPrefix, line))                    
            rfile.close()
            mlwfile.write(mem_log_line.encode())
            mlwfile.close()            
            os._exit(0)
        else:
            assert pid > 0
            # main process carries on, but sending stderr to the pipe
            rfile.close()
            mlwfile.close()
            # note that only call_directly below actually does anything with errfile at the moment
            errfile = wfile
    else:
        errfile = subprocess.PIPE

    # hack to keep tmp files local (required to run at all in some singularity setups where /tmp is not writable)
    sub_env = None
    if mode == 'singularity':
        sub_env = os.environ.copy()
        sub_env['TMPDIR']='.'
        sub_env['TEMPDIR']='.'

    process = subprocess.Popen(call, shell=shell, encoding=None,
                               stdin=stdinFileHandle, stdout=stdoutFileHandle,
                               stderr=errfile,
                               bufsize=-1, cwd=work_dir, env=sub_env)

    if server:
        return process

    memUsage = 0
    first_run = True
    start_time = time.time()
    output = stderr = None  # used later to report errors
    while True:
        try:
            # Wait a bit to see if the process is done
            output, stderr = process.communicate(stdin_string.encode() if first_run and stdin_string else None, timeout=10)
        except subprocess.TimeoutExpired:
            if mode == "docker":
                # Every so often, check the memory usage of the container
                updatedMemUsage = maxMemUsageOfContainer(containerInfo)
                if updatedMemUsage is not None:
                    assert memUsage <= updatedMemUsage, "memory.max_usage_in_bytes should never decrease"
                    memUsage = updatedMemUsage
            first_run = False
            if soft_timeout is not None and time.time() - start_time > soft_timeout:
                # Soft timeout has been triggered. Just return early.
                process.send_signal(signal.SIGINT)
                return None
        else:
            break
    if mode == "docker" and job_name is not None and features is not None and fileStore is not None:
        # Log a datapoint for the memory usage for these features.
        fileStore.logToMaster("Max memory used for job %s (tool %s) "
                              "on JSON features %s: %s" % (job_name, parameters[0],
                                                           json.dumps(features), memUsage))

    mem_log_line = None
    if pid and pid > 0:
        # It's not enough that the forked process is exited, it must be waited for or it's
        # deemed a zombine process:
        # https://medium.com/@BeNitinAgarwal/an-init-system-inside-the-docker-container-3821ee233f4b
        # and Toil will complain forever about it:
        # https://github.com/ComparativeGenomicsToolkit/cactus/issues/610#issuecomment-1015759593
        wfile.close()
        mem_log_line = mlrfile.readline().strip().decode()
        mlrfile.close()        
        os.wait()

    if stderr is not None:
        stderr = stderr.decode()
    if output is not None:
        output = output.decode()

    if outfile and not check_output:
        # The child wrote through the descriptor opened above, and stdio in the
        # child reports a failed write only through an exit status the child is
        # free to ignore.  Asking the kernel directly also catches a writeback
        # error deferred past the child's own close, which is the failure that
        # unchecked tools cannot see at all.  Set CACTUS_NO_FSYNC_OUTPUT to skip
        # it if waiting for writeback proves too costly somewhere.
        write_error = None
        try:
            stdoutFileHandle.flush()
            if not os.environ.get("CACTUS_NO_FSYNC_OUTPUT"):
                os.fsync(stdoutFileHandle.fileno())
        except OSError as e:
            # a fifo, a socket or a character device cannot be synchronised at
            # all, which is not a write failure and must not fail the job
            if e.errno not in (errno.EINVAL, errno.ENOTSUP):
                write_error = e
        try:
            stdoutFileHandle.close()
        except OSError as e:
            write_error = write_error if write_error is not None else e

        if write_error is not None or process.returncode != 0:
            if outappend:
                # leave the shared file exactly as this call found it
                try:
                    os.truncate(outfile, outfile_append_size)
                except OSError:
                    pass
            else:
                try:
                    os.remove(outfile_tmp)
                except OSError:
                    pass
        elif not outappend:
            os.replace(outfile_tmp, outfile)

        if write_error is not None:
            raise RuntimeError("Command {} failed to write {}: {}".format(call, outfile, write_error))

    if process.returncode == 0 and rt_log_cmd:
        run_time = time.time() - start_time
        if time_v:
            call = call[len('/usr/bin/time -f "CACTUS-LOGGED-MEMORY-IN-KB: %M" '):]
        rt_message = "Successfully ran{}\"{}\"".format(' ' + realtimeStderrPrefix + ': ' if realtimeStderrPrefix else ': ',
                                                         ' '.join(call) if not shell else call)
        if features:
            rt_message += ' (features={})'.format(features)
        rt_message += " in {} seconds".format(round(run_time, 4))
        utilization = None
        if time_v:
            if stderr:
                for line in stderr.split('\n'):
                    if 'CACTUS-LOGGED-MEMORY-IN-KB:' in line:
                        mem_log_line = line
                        break
            if mem_log_line:
                mem_bytes = int(mem_log_line.split()[-1]) * 1024
                rt_message += ' and {} memory'.format(bytes2human(mem_bytes))
                if job_memory:
                    utilization = float(mem_bytes) / job_memory
        if job_memory:
            rt_message += ' with job-memory {}'.format(bytes2human(job_memory))
        if utilization:
            rt_message += '. Percent utilization: {:.4}{}'.format(100. * utilization, ' **WARNING: limit exceeded**' if utilization > 1 else '')
                
        cactus_realtime_log(rt_message, log_debug = 'ktremotemgr' in call)

    if check_result:
        return process.returncode

    if process.returncode != 0:
        out = "stderr={}".format(stderr) if stderr else ''

        sigill_msg = ''
        if (stderr and 'illegal instruction' in stderr.lower()) or (not stderr and abs(process.returncode) == 4):
            # this (rightfully) trips up many users, try to make logging a little more clear
            # https://github.com/ComparativeGenomicsToolkit/cactus/issues/574
            sigill_msg  = '\n\n\n'
            sigill_msg += '***********************************************************************************\n'
            sigill_msg += '***********************************************************************************\n'
            if stderr:
                sigill_msg += 'ERROR: "illegal instruction" found in stderr. Your CPU is likely' 
            else:
                sigill_msg += 'ERROR: Signal 4 exit code found, this may mean mean your CPU is'
            sigill_msg += 'incompatible with the Cactus binaries.\n'
            sigill_msg += '       This is often due to it being too old to support AVX2 instructions.\n'
            sigill_msg += '       Please see the release notes for more details:\n'
            sigill_msg += '       https://github.com/ComparativeGenomicsToolkit/cactus/releases\n'
            sigill_msg += '***********************************************************************************\n'
            sigill_msg += '***********************************************************************************\n\n\n'
        if realtimeStderrPrefix:
            sigill_msg += realtimeStderrPrefix + ': '
        
        if process.returncode > 0:
            raise RuntimeError("{}Command {} exited {}: {}".format(sigill_msg, call, process.returncode, out))
        else:
            raise RuntimeError("{}Command {} signaled {}: {}".format(sigill_msg, call, signal.Signals(-process.returncode).name, out))

    if check_output:
        return (output, stderr) if returnStdErr else output

    if returnStdErr:
        return stderr

# KegAlign's kegalign prints the lastz commands for the HSPs it finds, and its run_kegalign script runs them as it
# reads them, through a process substitution: the script never sees how kegalign ended.  If kegalign is killed (by
# the kernel, typically, for the memory of its job) or crashes, run_kegalign lets the lastz it has started finish
# and exits 0 with their alignments, which are a part of the alignment that looks like all of it.  kegalign prints
# nothing as it ends, either way, that could be looked for.  So Cactus has run_kegalign find the script below in
# place of kegalign: it runs kegalign, and writes its exit status where cactus_call_kegalign reads it
KEGALIGN_STATUS_DIR = 'kegalign_status'
KEGALIGN_STATUS_SCRIPT = '''#!/bin/bash
# Written by Cactus (cactus_call_kegalign), which puts this ahead of kegalign in the PATH of run_kegalign:
# run_kegalign does not look at the exit status of kegalign, so this writes it down for Cactus to
"$CACTUS_KEGALIGN" "$@"
status=$?
echo "$status" >> "$CACTUS_KEGALIGN_STATUS"
exit $status
'''
# What runs run_kegalign with that script in its PATH.  It is in the directory of the call when it starts, which is
# where a container has the work_dir, and the kegalign it finds is the container's.  No single quotes: the Docker
# image's entrypoint puts each argument between them
KEGALIGN_STATUS_ENV = ('CACTUS_KEGALIGN="$(command -v kegalign)"; CACTUS_KEGALIGN_STATUS="$PWD/{0}/status"; '
                       'PATH="$PWD/{0}:$PATH"; export CACTUS_KEGALIGN CACTUS_KEGALIGN_STATUS PATH; '
                       'exec "$@"').format(KEGALIGN_STATUS_DIR)
# in what run_kegalign and all it runs write to stderr.  bash's report of a lastz that a signal ended has one
KEGALIGN_ERROR_KEYWORDS = ['terminate', 'error', 'fail', 'assert', 'signal', 'abort', 'segmentation', 'sigsegv', 'kill']


def cactus_call_kegalign(parameters, outfile, work_dir, fileStore, gpus=None, cpus=None, job_memory=None):
    """ Run KegAlign's run_kegalign (parameters: the command, which begins with it, and names its files as they
    are in work_dir) for its alignments in outfile, and raise unless it got through all of them, which its exit
    status does not say """
    status_dir = os.path.join(work_dir, KEGALIGN_STATUS_DIR)
    status_path = os.path.join(status_dir, 'status')
    os.makedirs(status_dir, exist_ok=True)
    if os.path.exists(status_path):
        os.remove(status_path)
    script_path = os.path.join(status_dir, 'kegalign')
    with open(script_path, 'w') as script_file:
        script_file.write(KEGALIGN_STATUS_SCRIPT)
    os.chmod(script_path, 0o755)

    messages = cactus_call(parameters=['bash', '-c', KEGALIGN_STATUS_ENV, 'bash'] + parameters, outfile=outfile,
                           work_dir=work_dir, returnStdErr=True, gpus=gpus, cpus=cpus, job_memory=job_memory)

    # one status for each kegalign that run_kegalign ran, which is one
    statuses = []
    if os.path.exists(status_path):
        with open(status_path) as status_file:
            statuses = status_file.read().split()
    shutil.rmtree(status_dir)
    failed = [status for status in statuses if status != '0']
    if failed or not statuses:
        if failed:
            what = 'kegalign exited {}'.format(failed[0])
            signal_number = int(failed[0]) - 128 if failed[0].isdigit() else 0
            if signal_number > 0:
                try:
                    what = 'kegalign was ended by signal {} ({})'.format(signal_number, signal.Signals(signal_number).name)
                except ValueError:
                    pass
            if signal_number == signal.SIGKILL:
                what += ', which is what the kernel does to a job that is over its memory (--lastzMemory gives the job more)'
        else:
            what = ('kegalign did not leave an exit status: it was stopped along with what Cactus runs it with, or '
                    'run_kegalign did not run the kegalign of its PATH')
        fileStore.logToMaster('KegAlign: {}.  The end of what run_kegalign wrote to stderr:\n{}'.format(
            what, '\n'.join(messages.strip().split('\n')[-10:])))
        # a part of the alignments, which nothing should come upon
        os.remove(outfile)
        raise RuntimeError('{} exited 0 but {}: its alignments are not all of them'.format(parameters, what))

    # and whatever else was run may have said that it failed
    for line in messages.lower().split('\n'):
        if not line.startswith('signals delivered'):
            for keyword in KEGALIGN_ERROR_KEYWORDS:
                if keyword in line and 'signals' not in line:
                    fileStore.logToMaster('KegAlign offending line: ' + line)
                    raise RuntimeError('{} exited 0 but keyword "{}" found in stderr'.format(parameters, keyword))

    # run_kegalign writes a line that says so where there are no alignments, which is not the format asked for
    with open(outfile) as alignment_file:
        no_alignments = alignment_file.readline().lower().startswith('no alignment')
    if no_alignments:
        assert os.path.getsize(outfile) < 32
        with open(outfile, 'w'):
            pass

class RunAsFollowOn(Job):
    def __init__(self, job, *args, **kwargs):
        Job.__init__(self, cores=0.1, memory=100000000, preemptable=True)
        self._args = args
        self._kwargs = kwargs
        self.job = job

    def run(self, fileStore):
        return self.addFollowOn(self.job(*self._args, **self._kwargs)).rv()

class RoundedJob(Job):
    """Thin wrapper around Toil.Job to round up resource requirements.

    Rounding is useful to make Toil's Mesos scheduler more
    efficient--it runs a process that is O(n log n) in the number of
    different resource requirements for every offer received, so
    thousands of slightly different requirements will slow down the
    leader and the workflow.
    """
    # Default rounding amount: 100 MiB
    roundingAmount = 100*1024*1024
    def __init__(self, memory=None, cores=None, disk=None, preemptable=None,
                 unitName=None, checkpoint=False, accelerators=None, walltime=None):
        if memory is not None:
            memory = self.roundUp(memory)
        if disk is not None:
            # hack: we may need extra space to cook up a singularity image on the fly
            #       so we add it (1.5G) here.
            # todo: only do this when needed
            disk = 1500*1024*1024 + self.roundUp(disk)
        super(RoundedJob, self).__init__(memory=memory, cores=cores, disk=disk,
                                         preemptable=preemptable, unitName=unitName,
                                         checkpoint=checkpoint, accelerators=accelerators,
                                         walltime=walltime)

    def roundUp(self, bytesRequirement):
        """
        Round the amount up to the next self.roundingAmount.

        >>> j = RoundedJob()
        >>> j.roundingAmount = 100000000
        >>> j.roundUp(1000)
        10000000
        >>> j.roundUp(200000000)
        200000000
        >>> j.roundUp(200000001)
        300000000
        """
        if bytesRequirement % self.roundingAmount == 0:
            return bytesRequirement
        return (bytesRequirement // self.roundingAmount + 1) * self.roundingAmount

    def _runner(self, *args, jobStore=None, fileStore=None, **kwargs):
        # We aren't supposed to override this. Toil can change the signature at
        # any time. But Toil has passed all the arguments by name=value for a
        # while, so we are pretty safe fetching out just the jobStore and
        # fileStore like this.
        if jobStore.config.workDir is not None:
            os.environ['TMPDIR'] = fileStore.getLocalTempDir()

        super(RoundedJob, self)._runner(*args, jobStore=jobStore,
                                        fileStore=fileStore, **kwargs)

def readGlobalFileWithoutCache(fileStore, jobStoreID):
    """Reads a jobStoreID into a file and returns it, without touching
    the cache.

    Works around toil issue #1532.
    """
    f = fileStore.getLocalTempFile()
    fileStore.jobStore.readFile(jobStoreID, f)
    return f

def read_global_file_mutable(job, file_id, path):
    """ readGlobalFile(mutable=True), for a file that will be changed in place.  toil's non-caching
    file store (the default for a file job store) ignores mutable and hardlinks the job store's file,
    which for an imported local file is the user's own input (--symlinkImports).  changing that would
    change the input, as well as the copy a retried job starts from, so anything still sharing its
    inode is copied first """
    job.fileStore.readGlobalFile(file_id, path, mutable=True)
    if os.path.islink(path) or os.stat(path).st_nlink > 1:
        copy_path = path + '.copy'
        shutil.copyfile(path, copy_path)
        os.replace(copy_path, path)
    return path

class ChildTreeJob(RoundedJob):
    """Spreads the child-job initialization work among multiple jobs.

    Jobs with many children can often be a bottleneck (because they
    are written serially into the jobStore in a consistent-write
    fashion). Subclasses of this job will automatically spread out
    that work amongst a tree of jobs, increasing the total work done
    slightly, but reducing the wall-clock time taken dramatically.
    """
    def __init__(self, memory=None, cores=None, disk=None, preemptable=None,
                 unitName=None, checkpoint=False, maxChildrenPerJob=20, walltime=None):
        self.queuedChildJobs = []
        self.maxChildrenPerJob = maxChildrenPerJob
        super(ChildTreeJob, self).__init__(memory=memory, cores=cores, disk=disk,
                                           preemptable=preemptable, unitName=unitName,
                                           checkpoint=checkpoint, walltime=walltime)

    def addChild(self, job):
        self.queuedChildJobs.append(job)
        return job

    def _run(self, *args, **kwargs):
        # We really shouldn't be overriding _run, but we need to to hook in
        # some code after the derived class's run() but before it saves all its
        # child relationships. So we handle our arguments with tweezers,
        # because they could be anything.

        # Pass them along to the real _run, which will call back to our derived
        # class's run()
        ret = super(ChildTreeJob, self)._run(*args, **kwargs)

        # Now we can do our actual work.
        if len(self.queuedChildJobs) <= self.maxChildrenPerJob:
            # The number of children is small enough that we can just
            # add them directly.
            for childJob in self.queuedChildJobs:
                super(ChildTreeJob, self).addChild(childJob)
        else:
            # Too many children, so we have to build a tree to avoid
            # bottlenecking on consistently serializing all the jobs.

            # compute the number of levels (after root) of our job tree
            num_levels = math.floor(math.log(len(self.queuedChildJobs), self.maxChildrenPerJob))

            # fill out all the internal nodes of the tree, where the root is self
            # they will be empty RoundedJobs
            prev_level = [self]
            level = []
            for i in range(num_levels):
                for parent_job in prev_level:
                    # with this check, we allow a partial split of the last level
                    # to account for rounding
                    if len(level) * self.maxChildrenPerJob < len(self.queuedChildJobs):
                        for j in range(self.maxChildrenPerJob):
                            child_job = RoundedJob()
                            if parent_job is self:
                                super(ChildTreeJob, self).addChild(child_job)
                            else:
                                parent_job.addChild(child_job)
                            level.append(child_job)
                    else:
                        level.append(parent_job)

                prev_level = level
                level = []

            # add the leaves.  these will be the jobs in self.queuedChildJobs
            leaves_added = 0
            for parent_job in prev_level:
                num_children = min(len(self.queuedChildJobs) - leaves_added, self.maxChildrenPerJob)
                for j in range(num_children):
                    if parent_job is self:
                        super(ChildTreeJob, self).addChild(self.queuedChildJobs[leaves_added])
                    else:
                        parent_job.addChild(self.queuedChildJobs[leaves_added])
                    leaves_added += 1
            assert leaves_added == len(self.queuedChildJobs)

        return ret

def dumpStacksHandler(signal, frame):
    """Signal handler to print the stacks of all threads to stderr"""
    fh = sys.stderr
    print("###### stack traces {} ######".format(datetime.now().isoformat()), file=fh)
    id2name = dict([(th.ident, th.name) for th in threading.enumerate()])
    for threadId, stack in sys._current_frames().items():
        print("# Thread: {}({})".format(id2name.get(threadId,""), threadId), file=fh)
        traceback.print_stack(f=stack, file=fh)
    print("\n", file=fh)
    fh.flush()

def enableDumpStack(sig=signal.SIGUSR1):
    """enable dumping stacks when the specified signal is received"""
    signal.signal(sig, dumpStacksHandler)

# Single-threaded gzip/bgzip, in bytes of *input* per second.  Compression measured at 21-27
# MB/s on the HPRC PAFs: 1727 s to gzip the 34.4 GiB whole-panel PAF and 868 s to bgzip its
# GAF, against medians of 79 s and 50 s per chromosome.  Decompression at ~38 MB/s of
# compressed input, over the 576 VGP alignments' gzipped PAFs.  Both are rates over whatever
# gzip is handed, so the compressed side of each pair is the smaller number of bytes.
GZIP_COMPRESS_BYTES_PER_SEC = 21e6
GZIP_DECOMPRESS_BYTES_PER_SEC = 38e6

def unzip_gz_walltime(compressed_bytes):
    """ walltime for an unzip_gz job on a file of compressed_bytes.  It writes the decompressed
    file back to the jobstore, which for a PAF or fasta is roughly 3x what it read. """
    return cactus_walltime(compressed_bytes / GZIP_DECOMPRESS_BYTES_PER_SEC,
                           io_bytes=4 * compressed_bytes)

def zip_gz_walltime(uncompressed_bytes):
    """ walltime for a zip_gz job on a file of uncompressed_bytes """
    return cactus_walltime(uncompressed_bytes / GZIP_COMPRESS_BYTES_PER_SEC,
                           io_bytes=2 * uncompressed_bytes)

def unzip_gzs(job, input_paths, input_ids, delete_original=True):
    """ go through a list of files and unzip any that end with .gz and return a list 
    of updated ids.  files that don't end in .gz are just passed through.  relying on the extension
    is pretty fragile but better than nothing """
    unzipped_ids = []
    for input_path, input_id in zip(input_paths, input_ids):
        if input_path.endswith('.gz'):
            unzip_job = job.addChildJobFn(unzip_gz, input_path, input_id, delete_original=delete_original,
                                          disk=10*input_id.size,
                                          walltime=unzip_gz_walltime(input_id.size))
            unzipped_ids.append(unzip_job.rv())
        else:
            unzipped_ids.append(input_id)
    return unzipped_ids

def unzip_gz(job, input_path, input_id, delete_original=True):
    """ unzip a single file """
    work_dir = job.fileStore.getLocalTempDir()
    assert input_path.endswith('.gz')
    fa_path = os.path.join(work_dir, os.path.basename(input_path))
    job.fileStore.readGlobalFile(input_id, fa_path)
    out_fa_path = fa_path[:-3]
    cactus_call(parameters=['gzip', '-dc', os.path.basename(fa_path)], work_dir=work_dir, outfile=out_fa_path)
    if delete_original:
        job.fileStore.deleteGlobalFile(input_id)
    return job.fileStore.writeGlobalFile(fa_path[:-3])

def zip_gzs(job, input_paths, input_ids, list_elems = None, delete_original=True):
    """ zip up some files.  the input_ids can be a list of lists.  if it is, then list_elems
    can be used to only zip a subset (leaving everything else) on each list."""
    zipped_ids = []
    for input_path, input_list in zip(input_paths, input_ids):
        if input_path.endswith('.gz'):
            if isinstance(input_list, list) or isinstance(input_list, tuple):
                output_list = []
                for i, elem in enumerate(input_list):
                    if not list_elems or i in list_elems:
                        output_list.append(job.addChildJobFn(zip_gz, input_path, elem, delete_original=delete_original,
                                                             disk=2*elem.size,
                                                             walltime=zip_gz_walltime(elem.size)).rv())
                    else:
                        output_list.append(elem)
                zipped_ids.append(output_list)
            else:
                zipped_ids.append(job.addChildJobFn(zip_gz, input_path, input_list, delete_original=delete_original,
                                                    disk=2*input_list.size,
                                                    walltime=zip_gz_walltime(input_list.size)).rv())
        else:
            zipped_ids.append(input_list)
    return zipped_ids
    
def zip_gz(job, input_path, input_id, delete_original=True):
    """ zip a single file """
    work_dir = job.fileStore.getLocalTempDir()
    fa_path = os.path.join(work_dir, os.path.basename(input_path))
    if fa_path.endswith('.gz'):
        fa_path = fa_path[:-3]
    job.fileStore.readGlobalFile(input_id, fa_path)
    out_fa_path = fa_path + '.gz'
    cactus_call(parameters=['gzip', '-c', os.path.basename(fa_path)], work_dir=work_dir, outfile=out_fa_path)
    if delete_original:
        job.fileStore.deleteGlobalFile(input_id)
    return job.fileStore.writeGlobalFile(out_fa_path)

def get_aws_region(full_path):
    """ parse aws:region:url  to just get region (toil surely has better way to do this but in rush)"""
    if full_path.startswith('aws:'):
        return full_path.split(':')[1]
    else:
        return None

def write_s3(local_path, s3_path, region=None):
    """ cribbed from toil-vg.  more convenient just to throw hal output on s3
    than pass it as a promise all the way back to the start job to export it locally """
    assert s3_path.startswith('s3://')
    bucket_name, name_prefix = s3_path[5:].split("/", 1)
    botocore_session = botocore.session.get_session()
    botocore_session.get_component('credential_provider').get_provider('assume-role').cache = botocore.credentials.JSONFileCache()
    boto3_session = boto3.Session(botocore_session=botocore_session)

    # Connect to the s3 bucket service where we keep everything
    s3 = boto3_session.client('s3')
    try:
        s3.head_bucket(Bucket=bucket_name)
    except:
        if region:
            s3.create_bucket(Bucket=bucket_name, CreateBucketConfiguration={'LocationConstraint':region})
        else:
            s3.create_bucket(Bucket=bucket_name)

    s3.upload_file(local_path, bucket_name, name_prefix)

def delete_directory(dir_path):
    """ recursively delete a directory, which can be a local path or an s3:// url.  used to clean
    intermediate output out of an output directory (see cactus-panpatch) """
    if dir_path.startswith('s3://'):
        if not has_s3:
            raise RuntimeError('boto3 is required to delete {}'.format(dir_path))
        bucket_name, prefix = dir_path[5:].split('/', 1)
        if not prefix.endswith('/'):
            prefix += '/'
        botocore_session = botocore.session.get_session()
        botocore_session.get_component('credential_provider').get_provider('assume-role').cache = botocore.credentials.JSONFileCache()
        s3 = boto3.Session(botocore_session=botocore_session).client('s3')
        paginator = s3.get_paginator('list_objects_v2')
        for page in paginator.paginate(Bucket=bucket_name, Prefix=prefix):
            keys = [{'Key' : obj['Key']} for obj in page.get('Contents', [])]
            # delete_objects caps out at 1000 keys, which is exactly the page size
            if keys:
                s3.delete_objects(Bucket=bucket_name, Delete={'Objects' : keys})
    elif os.path.isdir(dir_path):
        shutil.rmtree(dir_path)

def get_faidx_subpath_rename_cmd():
    """
    meant to transform chr1:10-15 (1-based inclusive) into chr1_sub_9_15 (0-based end open)
    this is a format that contains no special characters in order to make assembly hubs
    happy.  But it does require conversion going into vg which wants chr[9-15] and
    hal2vg is updated to do this autmatically

    this used to be a GNU sed command (its e flag), but in a basic regex [0-9]+ matches a digit and
    a literal '+', so it never renamed anything.  cactus_sanitizeFastaHeaders does the renaming.
    a pass-through keeps that behaviour, and works with macOS sed, which has no e flag.
    """
    return ['cat']

def clean_jobstore_files(job, file_id_maps=None, file_ids=None, allow_none=False):
    """ clean some intermediate files that are no longer needed out of the jobstore """
    if file_id_maps:
        for file_id_map in file_id_maps:
            for key, file_id in file_id_map.items():
                if file_id or not allow_none:
                    job.fileStore.deleteGlobalFile(file_id)
    if file_ids:
        for file_id in file_ids:
            if file_id or not allow_none:
                job.fileStore.deleteGlobalFile(file_id)
