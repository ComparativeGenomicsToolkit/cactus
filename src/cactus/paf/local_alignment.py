#!/usr/bin/env python3

"""
Generate the alignment file that needs to be input to cactus_consolidated

Copyright (C) 2009-2021 by Benedict Paten, Joel Armstrong and Glenn Hickey

Released under the MIT license, see LICENSE.txt
"""

from toil.job import Job
from toil.statsAndLogging import logger
from toil.realtimeLogger import RealtimeLogger
from sonLib.bioio import newickTreeParser
import glob
import os
import re
import shutil
import math
import copy
import tarfile
import time
from concurrent.futures import ThreadPoolExecutor
from Bio import SeqIO
from cactus.paf.paf import get_event_pairs, get_leaves, get_node, get_distances, multifurcation_pair_secondaries
from cactus.paf.cactus_hspz import LASTZ_MEMORY_FILE, LASTZ_WORK_FILE, BATCH_DIR, BIN_FILE_NAME, TwoBit
from cactus.shared.common import cactus_call, cactus_call_kegalign, getOptionalAttrib, zip_gz, cactus_walltime
from cactus.preprocessor.checkUniqueHeaders import sanitize_fasta_headers
from cactus.preprocessor.unmasking import unmask_contigs_all
from cactus.preprocessor.cactus_preprocessor import clean_if_different
from cactus.shared.common import cactus_clamp_memory
from cactus.shared.common import fasta_raw_size
from cactus.shared.common import getLogLevelString

def get_divergence_class(distance, params):
    """ The <constants><divergences> bucket a pair at the given distance falls in ("one" through
    "five", or "default" for anything more diverged).  It selects the lastz parameters, and with
    them most of the runtime, so the walltime estimate keys off the same bucket. """
    divergences = params.find("constants").find("divergences")
    if getOptionalAttrib(divergences, 'useDefault', typeFn=bool, default=False):
        return "default"
    for i in "one", "two", "three", "four", "five":
        if distance <= float(divergences.attrib[i]):
            return i
    return "default"


def get_gpu_aligner(params):
    """ The aligner that <blast gpu> runs in place of lastz (<blast gpuAligner>): "hspz" for hspZ, whose HSPs
    cactus-hspz has lastz extend, or "kegalign".  A configuration without the attribute is one from before hspZ,
    which has no hspzArguments either, and gets KegAlign as it did """
    aligner = getOptionalAttrib(params.find("blast"), 'gpuAligner', typeFn=str, default='kegalign').lower()
    if aligner not in ('kegalign', 'hspz'):
        raise RuntimeError('<blast gpuAligner> must be kegalign or hspz, not {}'.format(aligner))
    return aligner


def get_chunk_size_attrib(params):
    """ The <blast> attribute with the size of the chunks the genomes are cut into for the aligner the configuration
    runs: hspzChunkSize for hspZ, whose cactus-hspz takes genomes of any size; bigChunkSize for KegAlign, which
    takes no more than 6 Gbp, and FastGA; chunkSize for lastz and minimap2 """
    blast_node = params.find("blast")
    gpu = getOptionalAttrib(blast_node, 'gpu', typeFn=int, default=0)
    fastga = getOptionalAttrib(blast_node, 'mapper', typeFn=str) == 'fastga'
    if gpu and get_gpu_aligner(params) == 'hspz' and 'hspzChunkSize' in blast_node.attrib:
        return 'hspzChunkSize'
    return 'bigChunkSize' if gpu or fastga else 'chunkSize'


def get_hspz_cores(params):
    """ The cores of the job that runs hspZ: <blast hspzCpu>, what hspZ has a use for beside a GPU, which cactus
    lowers to --lastzCores if that is given, and to what there is (ConfigWrapper.initLastz); without it, those of a
    lastz job (<blast cpu>, which is --lastzCores), or None, for Toil's default, without either """
    blast_node = params.find("blast")
    lastz_cores = getOptionalAttrib(blast_node, 'cpu', typeFn=int, default=None)
    hspz_cores = getOptionalAttrib(blast_node, 'hspzCpu', typeFn=int, default=None)
    return hspz_cores or lastz_cores


def get_lastz_walltime(distance, params, chunk_a, chunk_b):
    """ Estimated seconds for one lastz/kegalign job on this pair of chunks.

    <blast><lastzWalltime> holds the per-divergence-class time for a pair of full-sized chunks;
    we scale it by how big these two chunks actually are, so a small genome (whose whole
    sequence is one short chunk) gets a short time rather than the 577-way figure.

    The table was measured on lastz, and is used for whichever mapper is configured: minimap2
    and FastGA are both faster, so it is conservative for them rather than wrong. """
    lastz_params_node = params.find("blast")
    walltime_node = lastz_params_node.find("lastzWalltime")
    if walltime_node is None:
        return None
    lastz_class = get_divergence_class(distance, params)
    base = getOptionalAttrib(walltime_node, lastz_class, typeFn=float, default=None)
    if base is None:
        return None
    gpu = getOptionalAttrib(lastz_params_node, 'gpu', typeFn=int, default=0)
    fastga = getOptionalAttrib(lastz_params_node, 'mapper', typeFn=str) == 'fastga'
    chunk_attr = 'bigChunkSize' if gpu or fastga else 'chunkSize'
    chunk_size = getOptionalAttrib(lastz_params_node, chunk_attr, typeFn=float, default=None)
    if chunk_size and chunk_size > 0:
        # the table was measured on a pair of full chunks; lastz time is roughly linear in the
        # sequence it is handed, so a pair that is half that size gets half the time
        scale = (chunk_a.size + chunk_b.size) / (2.0 * chunk_size)
        if gpu:
            # with a GPU the table is for a pair of full bigChunkSize chunks, and hspZ's chunks can be bigger
            # (hspzChunkSize): a pair of those takes what the pairs of bigChunkSize chunks they would have been cut
            # into would, which past bigChunkSize grows with the product of the two sizes.  hspZ's time does too: on
            # nine pairs with a salamander (of 20 to 29 Gbp, against another or against a genome of 3.8 to 5.4 Gbp, in
            # the default class) it took 13 to 62 s for each Gbp of one genome times Gbp of the other, but 41 to 660 s
            # for each Gbp of the pair.  The table makes that product 119 s, 1.9 times the most any of them took, but
            # the classes are not in the same proportions for hspZ as for lastz: two newts of 24.5 and 23.4 Gbp
            # in class one took 5,744 s, 10 s a Gbp times Gbp, where the table makes it 9.7, so the product cannot come
            # down for the default class without coming down for that one.  By the sum alone, they would have been
            # asked for 3,490 s.  The pairs of busco5 and birds7 (1.1 to 6.8 Gbp, below bigChunkSize) took at most
            # 0.71 of the estimate
            scale = max(scale, chunk_a.size * chunk_b.size / chunk_size**2)
        base *= scale
    return base


def get_lastz_params(genome_A, genome_B, distance, params):
    """ The options of the pair's divergence class, for the aligner that <blast gpu> and gpuAligner make it """
    lastz_params_node = params.find("blast")
    gpu = getOptionalAttrib(lastz_params_node, 'gpu', typeFn=int, default=0)
    hspz = gpu > 0 and get_gpu_aligner(params) == 'hspz'
    kegalign = gpu > 0 and not hspz
    lastz_divergence_node = lastz_params_node.find("hspzArguments" if hspz else "kegalignArguments" if kegalign else "lastzArguments")
    divergences = params.find("constants").find("divergences")
    lastz_params = lastz_divergence_node.attrib[get_divergence_class(distance, params)]
    if not getOptionalAttrib(divergences, 'useDefault', typeFn=bool, default=False):
        logger.info("For distance {} for genomes {}, {} using {} lastz parameters".format(distance, genome_A,
                                                                                          genome_B, lastz_params))
    return lastz_params


# Memory for hspZ's job, for each byte of the pair of genomes it is given, on top of HSPZ_MEMORY_OVERHEAD.  What it
# uses is not in proportion to the pair, by Slurm's samples: up to 3.5 bytes a base on the pairs of birds7 (1.1 to 2.8
# Gbp, 8.1 GiB at most), 1.8 to 3.2 on those of busco5 (1.3 to 6.8 Gbp, 11.4 GiB at most), but 1.2 to 1.45 on the
# pairs with a salamander (24 to 53 Gbp, 69.1 GiB at most, axolotl and a newt).  Bytes a base alone have to be well
# above the small pairs' 3.5, and the 6 they were gave salamanders 4.1 to 5.1 times what they used.  One pair between,
# a caecilian and an ancestor of newts (10.4 Gbp), used 30.6 GiB, 3.15 bytes a base: it is the closest to its request,
# at 1.58 times what it used, where the salamanders have 2.1 to 2.8 times, and the smaller pairs 3.2 or more.  Each
# GPU beyond the first (--gpu N) added about 1.5 GiB on human and mouse, which the overhead covers
HSPZ_MEMORY_PER_BASE = 2.5
HSPZ_MEMORY_OVERHEAD = 24 * 2**30


def get_hspz_memory(genome_A, genome_B):
    """ The memory of hspZ's job (run_hspz), which has cactus-hspz make 2bit files of the pair and run hspZ on them """
    return cactus_clamp_memory(HSPZ_MEMORY_OVERHEAD + HSPZ_MEMORY_PER_BASE * (genome_A.size + genome_B.size))


# Memory for each lastz of the job that runs one a core on hspZ's segments (cactus-hspz --segmentsIn), and at most
# for cactus-hspz itself, which holds a segment file for each.  A lastz holds the sequences of its segments: its targets,
# which are of one of hspZ's reference bins, and one query at a time, each forwards and reversed.  Measured in the
# busco5 run, with 32 cores: 1.2 GiB a lastz at most, with chromosomes of up to 760 Mbp, and 38.8 GiB a job on human and
# mouse, by Slurm's samples.  Genomes whose sequences are longer need more for each, which cactus-hspz works out from
# them: 8.04 GiB for a lastz on two salamander chromosomes of 2.146 Gbp, 32 of which ran out of 146.8 GiB
LASTZ_MEMORY_PER_CORE = 3 * 2**29
CACTUS_HSPZ_MEMORY = 2**31


def get_hspz_lastz_memory(memory, cores, genome_A, genome_B, per_lastz=None):
    """ The memory of the job that runs lastz on hspZ's segments: what its lastz processes, one for each of its cores,
    need between them, each LASTZ_MEMORY_PER_CORE or, if more, what cactus-hspz says the genomes' longest sequences
    need (per_lastz), and cactus-hspz's own; or memory (--lastzMemory), if that is more """
    # a lastz cannot hold more than both genomes twice, forwards and reversed, and what it allocates whatever the
    # sequences (80 MB for its traceback): the bound that matters for small genomes
    size = genome_A.size + genome_B.size
    per_core = min(LASTZ_MEMORY_PER_CORE, 2**27 + 2 * size)
    if per_lastz:
        per_core = max(per_core, per_lastz)
    own = min(CACTUS_HSPZ_MEMORY, 2**27 + size)
    return cactus_clamp_memory(max(memory if memory else 0, (cores if cores else 1) * per_core + own))


# Memory for kegalign itself, for each byte of the pair of genomes it is given.  KegAlign's job runs kegalign and,
# beside it, a lastz on each of the job's cores, and the 15 bytes a base of the pair that a lastz job has is not
# enough for that on a small pair.  Spotted gar and chicken (2.27 Gbp) on 32 cores had 31.8 GiB by it and needed
# 45.5: kegalign 8.3 GiB at most, which is 3.9 bytes a base, and 31 lastz 37.7 GiB between them, the largest 1.4.
# The kernel killed kegalign, or a lastz, ten minutes into the job
KEGALIGN_MEMORY_PER_BASE = 6


def get_kegalign_memory(memory, cores, genome_A, genome_B):
    """ The memory of KegAlign's job, which runs kegalign and, beside it, a lastz for each of the job's cores: by
    the size of the pair (memory), or what those need between them if that is more, as it is for a small pair on
    many cores """
    size = genome_A.size + genome_B.size
    per_core = min(LASTZ_MEMORY_PER_CORE, 2**27 + 2 * size)
    return cactus_clamp_memory(max(memory, KEGALIGN_MEMORY_PER_BASE * size + (cores if cores else 1) * per_core))


# The bytes of alignments a lastz job on hspZ's segments writes (PAF, with a CIGAR string each) for each byte of
# segments: 5.3 on salamander chromosomes
HSPZ_PAF_BYTES_PER_SEGMENT_BYTE = 6


# A lastz job on hspZ's segments moves the indels of its alignments itself (<blast leftAlign>, paffy left_align), against
# the bins of the genomes it has, which it writes out as FASTA (TwoBit.write_fasta): a job for a pair would take a day on
# the alignments of two salamanders, 530 to 880 GB.  On salamander chromosomes (5.9 Gbp) paffy held 1.32 bytes a base,
# and took 6.5 ns a base to read them and 83 ns a byte of alignments to move their indels
HSPZ_LEFT_ALIGN_BYTES_PER_BASE = 1.5
HSPZ_LEFT_ALIGN_SECONDS_PER_BASE = 10e-9
HSPZ_LEFT_ALIGN_SECONDS_PER_PAF_BYTE = 100e-9

# Seconds for the job that puts the lastz jobs' alignments together, beside reading and writing them
HSPZ_MERGE_SECONDS = 600


def run_hspz(job, name_A, genome_A, name_B, genome_B, distance, params):
    """ The GPU half of an alignment with hspZ (<blast gpuAligner="hspz">): its seeding and gap-free extension,
    which leave the HSPs they find as lastz segment files.  lastz's gapped extension of them is most of the
    work, and uses no GPU, so it is not done here, where it would keep the GPUs from the next pair: cactus-hspz
    leaves the segment files in batches, run_hspz_lastz extends each in a job with the cores of a lastz job and no
    GPU (and moves the indels of its alignments, <blast leftAlign>), and merge_hspz_batches puts their alignments
    together, in order, which are this job's """
    work_dir = job.fileStore.getLocalTempDir()
    genome_a_file = os.path.join(work_dir, '{}.fa'.format(name_A))
    genome_b_file = os.path.join(work_dir, '{}.fa'.format(name_B))
    job.fileStore.readGlobalFile(genome_A, genome_a_file)
    job.fileStore.readGlobalFile(genome_B, genome_b_file)

    lastz_params_node = params.find("blast")
    gpu = getOptionalAttrib(lastz_params_node, 'gpu', typeFn=int, default=0)
    cpu = getOptionalAttrib(lastz_params_node, 'cpu', typeFn=int, default=None)
    # cactus-hspz takes the options of both halves, and gives hspZ its own
    hspz_cmd = ['cactus-hspz', os.path.basename(genome_a_file), os.path.basename(genome_b_file)] + \
        get_lastz_params(genome_A, genome_B, distance, params).split(' ') + \
        ['--gpus={}'.format(gpu), '--threads={}'.format(int(job.cores)), '--segmentsOut=segments']
    # the bytes of segment files for each lastz job: all in one without <blast hspzBatchSize>
    batch_size = getOptionalAttrib(lastz_params_node, 'hspzBatchSize', typeFn=int, default=0)
    if batch_size:
        hspz_cmd.append('--batchSize={}'.format(batch_size))
    start = time.time()
    stderr = cactus_call(parameters=hspz_cmd, work_dir=work_dir, gpus=gpu, cpus=int(job.cores), job_memory=job.memory,
                         returnStdErr=True)
    log_cactus_hspz(job, 'run_hspz {} {}'.format(name_A, name_B), stderr, time.time() - start)

    # the batches, in order, and nothing else
    segments_dir = os.path.join(work_dir, 'segments')
    batch_dirs = []
    while os.path.isdir(os.path.join(segments_dir, BATCH_DIR.format(len(batch_dirs)))):
        batch_dirs.append(os.path.join(segments_dir, BATCH_DIR.format(len(batch_dirs))))
    if not batch_dirs or len(batch_dirs) != len(os.listdir(segments_dir)):
        raise RuntimeError('cactus-hspz did not leave batches {} to {} only in {}'.format(
            BATCH_DIR.format(0), BATCH_DIR.format('<n>'), segments_dir))
    lastz_memory = getOptionalAttrib(lastz_params_node, 'lastz_memory', typeFn=int, default=None)
    left_align = get_left_align_mode(lastz_params_node) is not None

    # the bins of the genomes, as lastz reads them, are in each batch whose runs are of them (links to the same files),
    # and go to the job store once
    start = time.time()
    batch_bins = [sorted(name for name in os.listdir(batch_dir) if BIN_FILE_NAME.match(name)) for batch_dir in batch_dirs]
    bin_ids, bin_bytes = {}, {}
    for batch_dir, names in zip(batch_dirs, batch_bins):
        for name in names:
            if name not in bin_ids:
                bin_bytes[name] = os.path.getsize(os.path.join(batch_dir, name))
                bin_ids[name] = job.fileStore.writeGlobalFile(os.path.join(batch_dir, name), cleanup=True)

    def pack(i):
        """ The batch's files but the bins as one file for the job store, a tar, gzipped: segment files are text, of
        6 to 9 times its size, and those of a pair of salamanders 100 to 160 GB """
        segments_tar = os.path.join(work_dir, 'batch{}.tar.gz'.format(i))
        with tarfile.open(segments_tar, 'w:gz', compresslevel=1) as tar:
            tar.add(batch_dirs[i], arcname='segments',
                    filter=lambda info: None if BIN_FILE_NAME.match(os.path.basename(info.name)) else info)
        segment_bytes = sum(os.path.getsize(os.path.join(batch_dirs[i], name)) for name in os.listdir(batch_dirs[i])
                            if not BIN_FILE_NAME.match(name))
        return segments_tar, segment_bytes

    batch_pafs = []
    segment_total, tar_total = 0, 0
    # several batches packed at once, each going to the job store in its turn, and no more packed ahead of that than
    # there are cores to pack them: a tar is on disk beside its batch until it is in the job store
    threads = max(1, int(job.cores))
    with ThreadPoolExecutor(max_workers=threads) as executor:
        packed = {i: executor.submit(pack, i) for i in range(min(2 * threads, len(batch_dirs)))}
        for i, batch_dir in enumerate(batch_dirs):
            segments_tar, segment_bytes = packed.pop(i).result()
            if i + 2 * threads < len(batch_dirs):
                packed[i + 2 * threads] = executor.submit(pack, i + 2 * threads)
            with open(os.path.join(batch_dir, LASTZ_MEMORY_FILE)) as memory_file:
                per_lastz = int(memory_file.read())
            with open(os.path.join(batch_dir, LASTZ_WORK_FILE)) as work_file:
                work = float(work_file.read())
            tar_bytes = os.path.getsize(segments_tar)
            segments_id = job.fileStore.writeGlobalFile(segments_tar, cleanup=True)
            # the batch is in the job store: its files need not stay on disk
            os.remove(segments_tar)
            shutil.rmtree(batch_dir)
            segment_total, tar_total = segment_total + segment_bytes, tar_total + tar_bytes
            # a lastz job has its bins on disk, its tar, its segments unpacked and as its lastz have them, and the
            # alignments twice: each run's until those of the runs before it are done, and all of them together; then,
            # to move their indels, its bins as FASTA, four times the bytes, and the alignments again.  A
            # batch that is the only one asks for more than this job has, in disk at least: Toil runs a
            # job's only successor in the job's own allocation whenever its cores, memory and disk are no more than the
            # job's (it does not look at accelerators, up to Toil 9.6 at least:
            # https://github.com/DataBiosphere/toil/pull/5740 has it do so), and that would be lastz in the allocation
            # with the GPUs
            batch_bin_bytes = sum(bin_bytes[name] for name in batch_bins[i])
            # a 2bit file has four bases a byte
            bin_bases = 4 * batch_bin_bytes
            paf_bytes = HSPZ_PAF_BYTES_PER_SEGMENT_BYTE * segment_bytes
            disk = (job.disk if len(batch_dirs) == 1 else 0) + batch_bin_bytes + tar_bytes + 2 * segment_bytes + 2 * paf_bytes
            memory = get_hspz_lastz_memory(lastz_memory, cpu, genome_A, genome_B, per_lastz)
            seconds = work / (cpu or 1)
            if left_align:
                disk += bin_bases
                memory = max(memory, cactus_clamp_memory(int(HSPZ_LEFT_ALIGN_BYTES_PER_BASE * bin_bases) + 2**28))
                seconds += HSPZ_LEFT_ALIGN_SECONDS_PER_BASE * bin_bases + HSPZ_LEFT_ALIGN_SECONDS_PER_PAF_BYTE * paf_bytes
            batch_pafs.append(job.addChildJobFn(
                run_hspz_lastz, name_A, name_B, distance, params, i, segments_id,
                {name: bin_ids[name] for name in batch_bins[i]}, cores=cpu, disk=disk, memory=memory,
                walltime=cactus_walltime(seconds, io_bytes=tar_bytes + batch_bin_bytes + paf_bytes)).rv())
    job.fileStore.log_to_leader('run_hspz {} {}: {} batches of {} bytes of segment files, {} packed, and {} bins of '
                                '{} bytes to the job store in {:.0f}s'.format(
                                    name_A, name_B, len(batch_dirs), segment_total, tar_total, len(bin_ids),
                                    sum(bin_bytes.values()), time.time() - start))

    # the merge's disk and walltime are by the size of the alignments, which is known when the lastz jobs are done
    return job.addFollowOnJobFn(merge_hspz_batches, name_A, name_B, batch_pafs, walltime=cactus_walltime()).rv()


def log_cactus_hspz(job, what, stderr, seconds):
    """ What cactus-hspz said of each of its steps and how long it took, in a line of the leader's log """
    steps = [line[len('cactus-hspz: '):] for line in (stderr or '').splitlines() if line.startswith('cactus-hspz: ')]
    job.fileStore.log_to_leader('{}: cactus-hspz took {:.0f}s: {}'.format(what, seconds, '; '.join(steps)))


def run_hspz_lastz(job, name_A, name_B, distance, params, batch, segments_id, bin_ids):
    """ lastz's half of an alignment with hspZ, on a batch of the segment files run_hspz left (segments_id, a tar),
    with the bins of the genomes its runs are of, as cactus-hspz made them for lastz (bin_ids, by name): their
    alignments, with <blast leftAlign> applied to them against the bins, which have every sequence they are of.  It
    does each alignment alone, so that they are those it would give on all of a pair's alignments together, against
    the genomes as lastz read them """
    work_dir = job.fileStore.getLocalTempDir()
    alignment_file = os.path.join(work_dir, '{}_{}.paf'.format(name_A, name_B))
    with tarfile.open(job.fileStore.readGlobalFile(segments_id)) as tar:
        tar.extractall(work_dir, **({'filter': 'data'} if hasattr(tarfile, 'data_filter') else {}))
    job.fileStore.deleteLocalFile(segments_id)
    for name, bin_id in sorted(bin_ids.items()):
        job.fileStore.readGlobalFile(bin_id, os.path.join(work_dir, 'segments', name))
    lastz_params_node = params.find("blast")
    cpu = getOptionalAttrib(lastz_params_node, 'cpu', typeFn=int, default=None)
    # the batch has the bins, which its manifest covers as it does the segments
    lastz_cmd = ['cactus-hspz', '--format=paf:wfmash'] + get_lastz_params(name_A, name_B, distance, params).split(' ') + \
        ['--segmentsIn=segments', '--threads={}'.format(int(job.cores))]
    start = time.time()
    stderr = cactus_call(parameters=lastz_cmd, outfile=alignment_file, work_dir=work_dir, cpus=cpu,
                         job_memory=job.memory, returnStdErr=True)
    log_cactus_hspz(job, 'run_hspz_lastz {} {} batch {}'.format(name_A, name_B, batch), stderr, time.time() - start)
    if get_left_align_mode(lastz_params_node) is not None and bin_ids:
        start = time.time()
        fasta_files = []
        for name in sorted(bin_ids):
            fasta_files.append(os.path.join(work_dir, name[:-len('.2bit')] + '.fa'))
            TwoBit(os.path.join(work_dir, 'segments', name)).write_fasta(fasta_files[-1])
        fasta_seconds = time.time() - start
        alignment_file = left_align_paf(alignment_file, fasta_files, lastz_params_node, job)
        job.fileStore.log_to_leader('run_hspz_lastz {} {} batch {}: wrote its {} bins as FASTA in {:.0f}s, and moved the '
                                    'indels of {} bytes of alignments in {:.0f}s'.format(
                                        name_A, name_B, batch, len(fasta_files), fasta_seconds,
                                        os.path.getsize(alignment_file), time.time() - start - fasta_seconds))
    return job.fileStore.writeGlobalFile(alignment_file)


def merge_hspz_batches(job, name_A, name_B, batch_pafs):
    """ Have merge_hspz_alignments put the alignments of an hspZ pair's lastz jobs (batch_pafs) together, with what
    their size needs """
    paf_bytes = sum(paf.size for paf in batch_pafs)
    return job.addChildJobFn(merge_hspz_alignments, name_A, name_B, batch_pafs,
                             # each lastz job's alignments, and them together
                             disk=2 * paf_bytes + 2**30, memory=cactus_clamp_memory(2**31),
                             walltime=cactus_walltime(HSPZ_MERGE_SECONDS, io_bytes=2 * paf_bytes)).rv()


def merge_hspz_alignments(job, name_A, name_B, batch_pafs):
    """ The alignments of an hspZ pair: those of its lastz jobs (batch_pafs), in order, whose indels they moved
    themselves """
    work_dir = job.fileStore.getLocalTempDir()
    alignment_file = os.path.join(work_dir, '{}_{}.paf'.format(name_A, name_B))
    concat_global_files(job, batch_pafs, alignment_file)
    return job.fileStore.writeGlobalFile(alignment_file)


def run_lastz(job, name_A, genome_A, name_B, genome_B, distance, params):
    # Create a local temporary file to put the alignments in.
    work_dir = job.fileStore.getLocalTempDir()
    alignment_file = os.path.join(work_dir, '{}_{}.paf'.format(name_A, name_B))

    # Get the input files
    genome_a_file = os.path.join(work_dir, '{}.fa'.format(name_A))
    genome_b_file = os.path.join(work_dir, '{}.fa'.format(name_B))
    job.fileStore.readGlobalFile(genome_A, genome_a_file)
    job.fileStore.readGlobalFile(genome_B, genome_b_file)
    
    # Get the params to do the alignment
    lastz_params_node = params.find("blast")
    gpu = getOptionalAttrib(lastz_params_node, 'gpu', typeFn=int, default=0)
    cpu = getOptionalAttrib(lastz_params_node, 'cpu', typeFn=int, default=None)        
    hspz = gpu > 0 and get_gpu_aligner(params) == 'hspz'
    kegalign = gpu > 0 and not hspz
    lastz_params = get_lastz_params(genome_A, genome_B, distance, params)
    if hspz:
        raise RuntimeError('With <blast gpuAligner="hspz"> run_hspz aligns a pair, and has run_hspz_lastz extend what '
                           'hspZ found')
    elif kegalign:
        lastz_bin = 'run_kegalign'
        suffix_a, suffix_b = '', ''
        assert gpu > 0
        lastz_params += ' --num_gpu {} --num_threads {}'.format(gpu, job.cores)
    else:
        lastz_bin = 'lastz'
        suffix_a = '[multiple][nameparse=darkspace]'
        suffix_b = '[nameparse=darkspace]'

    # Generate the alignment
    lastz_cmd = [lastz_bin,
                 '{}{}'.format(os.path.basename(genome_a_file), suffix_a),
                 '{}{}'.format(os.path.basename(genome_b_file), suffix_b),
                 '--format=paf:wfmash'] + lastz_params.split(' ')
        
    # note: it's very important to set the work_dir here, because cactus_call is not able to
    # sort out the mount directory by itself, presumably due to square brackets...
    if kegalign:
        # run_kegalign can crash and still exit 0: this looks at more than how it exited
        cactus_call_kegalign(lastz_cmd, alignment_file, work_dir, job.fileStore, gpus=gpu, cpus=cpu, job_memory=job.memory)
    else:
        cactus_call(parameters=lastz_cmd, outfile=alignment_file, work_dir=work_dir, gpus=gpu, cpus=cpu, job_memory=job.memory)

    alignment_file = left_align_paf(alignment_file, [genome_a_file, genome_b_file], lastz_params_node, job)

    # Return the alignment file
    return job.fileStore.writeGlobalFile(alignment_file)

def get_left_align_mode(blast_node):
    """ <blast leftAlign>: "left" or "canonical", or None for none """
    mode = getOptionalAttrib(blast_node, "leftAlign", typeFn=str, default="none")
    if mode in ("none", "0"):
        return None
    if mode not in ("left", "canonical"):
        raise RuntimeError('<blast leftAlign> must be none, left or canonical, not {}'.format(mode))
    return mode


def left_align_paf(alignment_file, fasta_files, blast_node, job):
    """ Apply <blast leftAlign> to a PAF of alignments between the given (uncompressed) fastas, returning the
    PAF to use.  "left" puts each indel at the left of the target's forward strand, which only makes alignments
    agree when every pair shares a strand -- with a sequence aligned to one on its reverse strand it makes the
    transitive closure worse than doing nothing.  "canonical" puts it at whichever end of its repeat reads
    smaller than the reverse complement, which does not depend on the pair or on strand.  Only the cigars change """
    mode = get_left_align_mode(blast_node)
    if mode is None:
        return alignment_file
    out_file = alignment_file + '.left_align'
    cmd = ['paffy', 'left_align', '-i', alignment_file] + (['--canonical'] if mode == "canonical" else []) + fasta_files
    cactus_call(parameters=cmd, outfile=out_file, job_memory=job.memory)
    return out_file


def run_minimap2(job, name_A, genome_A, name_B, genome_B, distance, params):
    # Create a local temporary file to put the alignments in.
    work_dir = job.fileStore.getLocalTempDir()
    alignment_file = os.path.join(work_dir, '{}_{}.paf'.format(name_A, name_B))

    # Get the input files
    genome_a_file = os.path.join(work_dir, '{}.fa'.format(name_A))
    genome_b_file = os.path.join(work_dir, '{}.fa'.format(name_B))
    job.fileStore.readGlobalFile(genome_A, genome_a_file)
    job.fileStore.readGlobalFile(genome_B, genome_b_file)

    minimap2_params = params.find("blast").attrib["minimap2_params"]
    
    # Generate the alignment
    minimap2_cmd = ['minimap2', '-c', genome_a_file, genome_b_file] + minimap2_params.split(' ')
    cactus_call(parameters=minimap2_cmd, outfile=alignment_file, job_memory=job.memory)

    # Return the alignment file
    return job.fileStore.writeGlobalFile(alignment_file)

def run_fastga(job, name_A, genome_A, name_B, genome_B, distance, params):
    # Create a local temporary file to put the alignments in.
    work_dir = job.fileStore.getLocalTempDir()
    fastga_tempdir = os.path.join(work_dir, 'fgatmp')
    os.mkdir(fastga_tempdir)
    
    alignment_file = os.path.join(work_dir, '{}_{}.paf'.format(name_A, name_B))

    # Get the input files
    genome_a_file = os.path.join(work_dir, '{}.fa'.format(name_A))
    genome_b_file = os.path.join(work_dir, '{}.fa'.format(name_B))
    job.fileStore.readGlobalFile(genome_A, genome_a_file)
    job.fileStore.readGlobalFile(genome_B, genome_b_file)

    # Filter out small sequences
    fastga_minlength = int(params.find("blast").attrib["fastga_minlength"])
    if fastga_minlength > 0:
        filter_a_file = os.path.join(work_dir, '{}.f.fa'.format(name_A))
        long_seq_iterator = (r for r in SeqIO.parse(genome_a_file, 'fasta') if len(r.seq) >= fastga_minlength and
                             not all(b in 'nN' for b in r.seq))
        SeqIO.write(long_seq_iterator, filter_a_file, 'fasta')
        filter_b_file = os.path.join(work_dir, '{}.f.fa'.format(name_B))
        long_seq_iterator = (r for r in SeqIO.parse(genome_b_file, 'fasta') if len(r.seq) >= fastga_minlength and
                             not all(b in 'nN' for b in r.seq))
        SeqIO.write(long_seq_iterator, filter_b_file, 'fasta')
    else:
        filter_a_file = genome_a_file
        filter_b_file = genome_b_file

    fastga_params = params.find("blast").attrib["fastga_params"]

    if os.path.getsize(filter_a_file) == 0 or os.path.getsize(filter_b_file) == 0:
        # filtering emptied a file, don't bother aligning
        assert fastga_minlength > 0
        open(alignment_file, 'w').close()
    else:
        # Generate the alignment
        # note: FastGA very picky about spacing and ordering of parameters
        fastga_cmd = ['FastGA']
        if fastga_params:
            fastga_cmd += fastga_params.split(' ')
        # note, deliberately using relative paths in FastGA command line because otherwise
        # get a weird crash, but only when passing in --workDir to cactus
        fastga_cmd += ['-P./{}'.format(os.path.basename(fastga_tempdir)), '-T{}'.format(job.cores),
                       os.path.basename(filter_b_file), os.path.basename(filter_a_file)]
        cactus_call(parameters=fastga_cmd, outfile=alignment_file, job_memory=job.memory, work_dir=work_dir)

        # FastGA doesn't write scores (AS tags in PAF).  So we estimate those from the cigar strings
        # now, as they are important for chaining.
        # todo: While it would be ideal for FastGA to just write these itself, the advantage of
        # doing it here is that we can use consistent scoring with lastz, which means that
        # filled in alignment files (FastGA mixed with lastz) should interoperate better
        # todo: This could in theory be done much faster inside paffy view
        scored_alignment_file = os.path.join(work_dir, '{}_{}_scores.paf'.format(name_A, name_B))
        apply_paf_scores(alignment_file, scored_alignment_file, params)
        alignment_file = scored_alignment_file

    if getOptionalAttrib(params.find('blast'), 'fastga_stats', typeFn=bool, default=False):
        if os.path.getsize(alignment_file) > 0:
            stats = cactus_call(parameters=[['paffy', 'view', genome_b_file, genome_a_file,
                                             '-i', alignment_file, '-s'], ['tail', '-1']],
                                check_output=True)
        else:
            stats = "EMPTY"
        RealtimeLogger.info('paf-stats\tafter-fastga\t{}\t{}\t{}\t{}'.format(name_B, name_A, distance,
                                                                             '\t'.join(stats.strip().split())))
                                                 
    if getOptionalAttrib(params.find('blast'), 'fastga_fill', typeFn=bool, default=False):

        # extract the unaligned regions of genome a
        bed_a_file = os.path.join(work_dir, '{}-unaligned.bed'.format(name_A))
        cactus_call(parameters=[['paffy', 'invert', '-i', alignment_file],
                                ['paffy', 'to_bed', '--excludeAligned', '--binary',
                                 '--minSize', params.find('blast').attrib['trimMinSize'],
                                 '--queryFastaFile', genome_a_file,
                                '--logLevel', getLogLevelString()]],
                    outfile=bed_a_file)

        # extract the unaligned regions of genome b
        bed_b_file = os.path.join(work_dir, '{}-unaligned.bed'.format(name_B))
        cactus_call(parameters=['paffy', 'to_bed', '--excludeAligned', '--binary',
                                '--minSize', params.find('blast').attrib['trimMinSize'],
                                '-i', alignment_file, '--queryFastaFile', genome_b_file,
                                '--logLevel', getLogLevelString()],
                    outfile=bed_b_file)

        # extract the unaligned sequence of genome a
        unaligned_fasta_a_file = os.path.join(work_dir, '{}-unaligned.fasta'.format(name_A))
        cactus_call(parameters=['faffy', 'extract', "-i", bed_a_file, genome_a_file,
                                "--flank", params.find("blast").attrib["trimFlanking"],
                                "--logLevel", getLogLevelString()],
                    outfile=unaligned_fasta_a_file, job_memory=job.memory)
        # extract the unaligned sequence of genome b
        unaligned_fasta_b_file = os.path.join(work_dir, '{}-unaligned.fasta'.format(name_B))        
        cactus_call(parameters=['faffy', 'extract', "-i", bed_b_file, genome_b_file,
                                "--flank", params.find("blast").attrib["trimFlanking"],
                                "--logLevel", getLogLevelString()],
                    outfile=unaligned_fasta_b_file, job_memory=job.memory)

        # flip back to the lastz aligner
        root = Job(walltime=cactus_walltime())
        job.addChild(root)
        params_lastz = copy.deepcopy(params)
        params_lastz.find('blast').attrib['mapper'] = 'lastz'
        params_lastz.find('blast').attrib['cpu'] = '1'
        unaligned_fasta_a_id = job.fileStore.writeGlobalFile(unaligned_fasta_a_file)
        unaligned_fasta_b_id = job.fileStore.writeGlobalFile(unaligned_fasta_b_file)
        lastz_job = root.addChildJobFn(make_chunked_alignments, name_A, unaligned_fasta_a_id,
                                       name_B, unaligned_fasta_b_id, distance, params_lastz,
                                       memory=chunked_alignment_memory(unaligned_fasta_a_id, unaligned_fasta_b_id,
                                                                       params_lastz),
                                       walltime=chunked_alignment_walltime(unaligned_fasta_a_id,
                                                                           unaligned_fasta_b_id))
        # run paffy dechunk a second time, since they contigs were chunked both by extract and chunk
        # this is one dechunk of a whole paf rather than of a chunk of one, and the worst such call
        # in the 577-way blast logs took 600s.  The paf is a promise, so the bytes it stages are
        # proxied by the unaligned sequence that went into it.
        unaligned_size = unaligned_fasta_a_id.size + unaligned_fasta_b_id.size
        dechunk_job = root.addFollowOnJobFn(combine_chunks, [lastz_job.rv()], 1,
                                            dechunk_walltime=cactus_walltime(300, io_bytes=4 * unaligned_size),
                                            walltime=cactus_walltime())
            
        # merge the fastga and lastz alignments together
        # (merge_alignments without has_resources only re-schedules itself, so it is coordination)
        merge_job = dechunk_job.addFollowOnJobFn(merge_alignments, job.fileStore.writeGlobalFile(alignment_file), dechunk_job.rv(),
                                                 walltime=cactus_walltime())

        if getOptionalAttrib(params.find('blast'), 'fastga_stats', typeFn=bool, default=False):
            merge_job.addFollowOnJobFn(log_paf_stats, merge_job.rv(), name_A, genome_A, name_B, genome_B, distance, 'after-lastz',
                                       memory=cactus_clamp_memory(2 * (genome_A.size + genome_B.size)),
                                       disk=2*(genome_A.size + genome_B.size),
                                       # paffy view streams the whole paf against both genomes, the
                                       # same shape as paffy to_bed, which ran at 99 s/GB of paf at
                                       # p99 in the 577-way blast logs.  The paf is a promise here,
                                       # so the estimate scales off the genomes instead.
                                       walltime=cactus_walltime(120 * (genome_A.size + genome_B.size) / 1e9,
                                                                io_bytes=3 * (genome_A.size + genome_B.size)))
        
        return merge_job.rv()

    # Return the alignment file
    return job.fileStore.writeGlobalFile(alignment_file)

def apply_paf_scores(in_paf, out_paf, params):
    """ compute AS tag from cs cigars, then replace with cg cigars
    End result should be FastGA paf in format consistent with lastz
    """
    # homemade cs cigar parser
    class CSCigar:
        def __init__(self, cs):
            self.cs = cs
            self.n = len(cs)
        def __iter__(self):
            self.i = 5
            assert self.cs[:self.i] == 'cs:Z:'
            return self
        def __next__(self):
            if self.i < self.n:
                op = self.cs[self.i]
                nop = self.n
                for j in range(self.i+1, self.n):
                    if self.cs[j] in [':', '*', '-', '+', '=']:
                        nop = j
                        break
                ret = (op, self.cs[self.i+1:nop])
                self.i = nop
                return ret
            else:
                raise StopIteration
            
    # load up the score matrix.  instead of hardcoding, get it from the abpoa params in the config
    # which are pretty much the defaults used in lastz
    poa_scores = params.find('bar').find('poa').attrib['partialOrderAlignmentSubMatrix']
    sub_matrix = { 'A':{}, 'C':{}, 'G':{}, 'T':{}, 'N':{} }
    for i,s in enumerate(poa_scores.split()):
        src = ['A','C','G','T','N'][i % 5]
        dest = ['A','C','G','T','N'][int(i / 5)]
        sub_matrix[src][dest] = int(s)
    gap_open = int(params.find('bar').find('poa').attrib['partialOrderAlignmentGapOpenPenalty1'])
    gap_ext = int(params.find('bar').find('poa').attrib['partialOrderAlignmentGapExtensionPenalty1'])
    avg_match = int(sum([sub_matrix[b][b] for b in ['A','C','G','T']]) / 4)

    # convert the PAF, changing cs to cg cigars and adding scores
    with open(in_paf, 'r') as in_file, open(out_paf, 'w') as out_file:
        for line in in_file:
            toks = line.strip().split('\t')
            cg_cigar = 'cg:Z:'
            score = 0
            # assume FastGA writes cs tag last, but we accept both : or = for matches
            for operator, value in CSCigar(toks[-1]):
                if operator == ':':
                    num_matches = int(value)
                    score += num_matches * avg_match
                    cg_cigar += '{}='.format(value)
                elif operator == '=':
                    num_matches = len(value)
                    for m in value:
                        score += sub_matrix[m.upper()][m.upper()]
                    cg_cigar += '{}='.format(num_matches)
                elif operator == '*':
                    assert len(value) % 2 == 0
                    for i in range(0, len(value), 2):
                        score += sub_matrix[value[i].upper()][value[i+1].upper()]
                        assert sub_matrix[value[i].upper()][value[i+1].upper()] < 0
                    cg_cigar += '{}X'.format(int(len(value) / 2))
                elif operator == '-':
                    score -= gap_open + (len(value) - 1) * gap_ext
                    cg_cigar += '{}D'.format(len(value))
                else:
                    assert operator == '+'
                    score -= gap_open + (len(value) - 1) * gap_ext
                    cg_cigar += '{}I'.format(len(value))
            toks[-1] = 'AS:i:{}'.format(score)
            toks.append(cg_cigar)
            out_file.write('\t'.join(toks) + '\n')
            
def log_paf_stats(job, alignment, name_A, genome_A, name_B, genome_B, distance, tag):
    work_dir = job.fileStore.getLocalTempDir()

    # Get the input files
    genome_a_file = os.path.join(work_dir, '{}.fa'.format(name_A))
    genome_b_file = os.path.join(work_dir, '{}.fa'.format(name_B))
    job.fileStore.readGlobalFile(genome_A, genome_a_file)
    job.fileStore.readGlobalFile(genome_B, genome_b_file)

    alignment_file = os.path.join(work_dir, '{}_{}.paf'.format(name_A, name_B))
    job.fileStore.readGlobalFile(alignment, alignment_file)

    if os.path.getsize(alignment_file) > 0:
        stats = cactus_call(parameters=[['paffy', 'view', genome_b_file, genome_a_file,
                                         '-i', alignment_file, '-s'], ['tail', '-1']],
                            check_output=True)
    else:
        stats = "EMPTY"
    RealtimeLogger.info('paf-stats\t{}\t{}\t{}\t{}\t{}'.format(tag, name_B, name_A, distance,
                                                               '\t'.join(stats.strip().split())))    
# Seconds for one paffy dechunk call, of which combine_chunks makes one per chunk paf it is
# handed.  The 577-way blast logs have 49536 of them averaging 0.5s (p90 0.5s, p99 7.8s), so a
# second a chunk is twice the mean before --walltimeFactor.  What makes these jobs slow is
# downloading the chunks, not dechunking them, and that is the io_bytes term.
DECHUNK_SECS_PER_CHUNK = 1


def combine_chunks(job, chunked_alignment_files, batch_size, dechunk_walltime=None, has_resources=False):
    """ Dechunk the chunk pafs and concatenate them, fanning them out in batches if there are many.  Callers pass the
    pafs as promises, so this first re-schedules itself with disk from their sizes, and dechunk_walltime is the
    walltime of that instance, the one that dechunks. """
    if len(chunked_alignment_files) >= 2 * batch_size:
        # run combine_chunks in batches
        root_job = Job(walltime=cactus_walltime())
        job.addChild(root_job)
        batch_results = []
        for chunk_idx in range(math.ceil(len(chunked_alignment_files) / batch_size)):
            batch = chunked_alignment_files[chunk_idx * batch_size : chunk_idx * batch_size + batch_size]
            batch_bytes = sum([f.size for f in batch])
            # the batch's chunk pafs and the combined paf they make, as below
            batch_results.append(root_job.addChildJobFn(combine_chunks, batch, batch_size, has_resources=True,
                                                        disk=2 * batch_bytes,
                                                        walltime=cactus_walltime(DECHUNK_SECS_PER_CHUNK * len(batch),
                                                                                 io_bytes=2 * batch_bytes)).rv())
        # merge_combined_chunks runs no command at all -- it is a copyfileobj of each batch result --
        # so its time is the staging, which was 23 GB at p90 in the 577-way logs
        total_bytes = sum([f.size for f in chunked_alignment_files])
        return root_job.addFollowOnJobFn(merge_combined_chunks, batch_results,
                                         disk=2*total_bytes,
                                         walltime=cactus_walltime(30, io_bytes=2 * total_bytes)).rv()
    elif not has_resources:
        # The chunk pafs were promises when this job was scheduled, so it got Toil's default disk.  It holds every
        # chunk paf it reads until it is dechunked and the combined paf that grows as it goes, so about twice their
        # bytes: 40.5, 117.6 and 622.2 GiB for the three of a 5-genome salamander run with hspZ, whose chunk is a whole
        # genome.  Now that they have resolved, re-schedule with that.
        total_bytes = sum([f.size for f in chunked_alignment_files])
        return job.addChildJobFn(combine_chunks, chunked_alignment_files, batch_size, has_resources=True,
                                 disk=2 * total_bytes, walltime=dechunk_walltime).rv()
    else:
        # Make combined alignments file
        alignment_file = job.fileStore.getLocalTempFile()
        for i, chunk in enumerate(chunked_alignment_files): # Append each of the chunked alignment files into one file
            cactus_call(parameters=['paffy', 'dechunk', '-i', job.fileStore.readGlobalFile(chunk)],
                        outfile=alignment_file, outappend=True, rt_log_cmd=(i<5 or i>=len(chunked_alignment_files)-5))
            job.fileStore.deleteGlobalFile(chunk) # Cleanup the old files
        return job.fileStore.writeGlobalFile(alignment_file)  # Return the final alignments file copied to the jobstore


def merge_combined_chunks(job, combined_chunks):
    # mege up and return some chunks, deleting them too
    output_path = job.fileStore.getLocalTempFile()
    with open(output_path, 'a') as output_file:
        for i,chunk in enumerate(combined_chunks):
            chunk_path = job.fileStore.readGlobalFile(chunk, mutable=True)
            with open(chunk_path, 'r') as chunk_file:
                shutil.copyfileobj(chunk_file, output_file)
            job.fileStore.deleteGlobalFile(chunk)
    return job.fileStore.writeGlobalFile(output_path)


def chunked_alignment_memory(genome_a, genome_b, params):
    """ Memory for a make_chunked_alignments job.

    faffy chunk holds a whole sequence in memory at a time -- fasta_chunk.c reads through
    fastaReadToFunction, which hands the callback one complete record -- and sonLib grows that
    buffer by allocate-copy-free, so the peak is a few times the LONGEST SEQUENCE rather than the
    chunk size. A chromosome-scale assembly has sequences hundreds of times bigger than a chunk, so
    sizing this off chunkSize under-asks by that same factor and the job gets killed.

    Scale with the input instead, which covers any assembly whose longest sequence is under about a
    quarter of it. The two genomes are chunked one after the other, so take the larger rather than
    the sum. There are only a handful of these jobs per run, so over-asking is cheap next to a
    failed one.
    """
    blast_node = params.find("blast")
    chunk_size = float(blast_node.attrib[get_chunk_size_attrib(params)])
    # hspZ's chunk size, which is there not to cut a genome at all, is no guide to what faffy chunk holds (a sequence
    # at a time, as above)
    chunk_size = min(chunk_size, getOptionalAttrib(blast_node, 'bigChunkSize', typeFn=float, default=chunk_size))
    return cactus_clamp_memory(max(1.2 * chunk_size, fasta_raw_size(genome_a), fasta_raw_size(genome_b)))


# Seconds of faffy chunk per GB of input fasta.  The 577-way blast logs have 8040 chunk calls
# (two per make_chunked_alignments) topping out at 174s, against genomes of up to 10 Gb -- about
# 17 s/Gb at the worst.
CHUNK_SECS_PER_GB = 20


def chunked_alignment_walltime(genome_a, genome_b):
    """ Walltime for a make_chunked_alignments job: one faffy chunk pass over each genome, then a
    writeGlobalFile per chunk.  Both terms scale with the two genomes, which are real FileIDs at
    every call site -- where unmasking has replaced them with promises, pass the pre-unmask sizes,
    which are the same bytes since unmasking only changes case.  Uncompressed: the whole genomes
    are kept bgzipped. """
    seq_size = fasta_raw_size(genome_a) + fasta_raw_size(genome_b)
    return cactus_walltime(CHUNK_SECS_PER_GB * seq_size / 1e9, io_bytes=2 * seq_size)


def make_chunked_alignments(job, event_a, genome_a, event_b, genome_b, distance, params):
    lastz_params_node = params.find("blast")
    gpu = getOptionalAttrib(lastz_params_node, 'gpu', typeFn=int, default=0)
    lastz_cores = getOptionalAttrib(lastz_params_node, 'cpu', typeFn=int, default=None)
    lastz_memory = getOptionalAttrib(lastz_params_node, 'lastz_memory', typeFn=int, default=None)
    chunk_attr = get_chunk_size_attrib(params)
    
    def make_chunks(genome):
        output_chunks_dir = job.fileStore.getLocalTempDir()
        fasta_chunk_cmd = ['faffy', 'chunk',
                           '-c', params.find("blast").attrib[chunk_attr],
                           '-o', params.find("blast").attrib["overlapSize"],
                           '--dir', output_chunks_dir,
                           job.fileStore.readGlobalFile(genome)]
        # faffy prints the path of each chunk as it finishes it, in the order the chunks
        # tile the input.  Use that rather than os.listdir, whose order is arbitrary:
        # it decides which piece of sequence is chunk i, and so what the lastz job named
        # <event>_i actually aligned.  Sorting the names would not fix it either, since
        # they are 0.fa, 1.fa, ... 10.fa and sort lexicographically.
        chunk_paths = cactus_call(parameters=fasta_chunk_cmd, check_output=True).split()
        return [job.fileStore.writeGlobalFile(chunk_path, cleanup=True) for chunk_path in chunk_paths]
    # Chunk each input genome
    chunks_a = make_chunks(genome_a)
    chunks_b = make_chunks(genome_b)

    # Align all chunks from genome_A against all chunks from genome_B
    accelerators = 'cuda:{}'.format(gpu) if gpu else None
    chunked_alignment_files = []
    for i, chunk_a in enumerate(chunks_a):
        for j, chunk_b in enumerate(chunks_b):
            mappers = { "lastz":run_lastz, "minimap2":run_minimap2, "fastga":run_fastga}
            mappingFn = mappers[params.find("blast").attrib["mapper"]]
            cores = lastz_cores
            if mappingFn is run_lastz and gpu and get_gpu_aligner(params) == 'hspz':
                # hspZ has the GPUs in a job of its own, with the few cores it has a use for: it has run_lastz
                # follow it, with lastz_cores and no GPU
                mappingFn = run_hspz
                cores = get_hspz_cores(params)
            if lastz_memory:
                memory = lastz_memory
            elif mappingFn is run_hspz:
                memory = get_hspz_memory(chunk_a, chunk_b)
            else:
                memory = max(200000000, 15*(chunk_a.size+chunk_b.size))
            disk = max(4*(chunk_a.size+chunk_b.size), memory)
            if mappingFn is run_hspz:
                # hspZ's job holds the pair as FASTA and as 2bit, and the segment files and bins it leaves: 5 bytes
                # a base of the pair on two newts (46 Gbp, with 160.8 GB of segment files), more than 4 or its memory
                disk = max(disk, 6*(chunk_a.size+chunk_b.size))
            if mappingFn is run_lastz and gpu and not lastz_memory:
                # KegAlign, which has a lastz on each of the job's cores at once
                memory = get_kegalign_memory(memory, cores, chunk_a, chunk_b)
            chunked_alignment_files.append(job.addChildJobFn(mappingFn, '{}_{}'.format(event_a, i), chunk_a,
                                                             '{}_{}'.format(event_b, j), chunk_b, distance, params,
                                                             cores=cores,
                                                             disk=disk,
                                                             memory=cactus_clamp_memory(memory),
                                                             accelerators=accelerators,
                                                             walltime=cactus_walltime(get_lastz_walltime(distance, params, chunk_a, chunk_b))).rv())

    dechunk_batch_size = getOptionalAttrib(lastz_params_node, 'dechunkBatchSize', typeFn=int, default=1e9)
    # combine_chunks either dechunks the chunk pafs itself or fans them out in batches, so it never
    # runs more than a batch's worth of dechunks.  The chunk pafs are promises here, so the bytes it
    # stages are proxied by the sequence they came from (the paf is about 2x the sequence at p90).
    # The job scheduled here only waits for them to resolve, to size the disk of the one that dechunks.
    dechunks = min(len(chunked_alignment_files), 2 * dechunk_batch_size)
    return job.addFollowOnJobFn(combine_chunks, chunked_alignment_files, dechunk_batch_size,
                                dechunk_walltime=cactus_walltime(DECHUNK_SECS_PER_CHUNK * dechunks,
                                                                 io_bytes=8 * (fasta_raw_size(genome_a) + fasta_raw_size(genome_b))),
                                walltime=cactus_walltime()).rv()  # Combine the chunked alignment files


def invert_alignments(job, alignment_file):
    """ Invert the pafs in the alignment_file """
    alignment_file_local = job.fileStore.readGlobalFile(alignment_file)
    inverted_alignment_file_local = job.fileStore.getLocalTempFile()  # Get a temporary file to store the alignments in
    cactus_call(parameters=['paffy', 'invert', "-i", alignment_file_local], outfile=inverted_alignment_file_local, outappend=True,
                job_memory=job.memory)
    job.fileStore.deleteGlobalFile(alignment_file)
    return job.fileStore.writeGlobalFile(inverted_alignment_file_local)


def make_ingroup_to_outgroup_alignments_0(job, ingroup_event, outgroup_events, event_names_to_sequences, distances, params):
    # Generate the alignments fle
    alignment_file = job.addChildJobFn(make_ingroup_to_outgroup_alignments_1, ingroup_event, outgroup_events,
                                            event_names_to_sequences, distances, params, walltime=cactus_walltime()).rv()

    # Invert the final alignment so that the query is the outgroup and the target is the ingroup.
    # paffy invert holds the alignment and its inverse on local disk at once. The alignment's size
    # is a promise here, so estimate it from the sequence that went into it: on a repeat-rich
    # genome the ingroup-to-outgroups paf runs to several times the sequence, and this job
    # otherwise falls back on the 2 Gi default and overruns it by orders of magnitude.
    alignment_seq_size = (fasta_raw_size(event_names_to_sequences[ingroup_event.iD]) +
                          sum(fasta_raw_size(event_names_to_sequences[outgroup.iD]) for outgroup in outgroup_events))
    alignment_disk = 10 * alignment_seq_size
    # The walltime uses the same proxy for the same reason: paffy invert ran at 65 s/GB of paf at
    # p90 across the 1726 inverts in the 577-way blast logs, and the paf is about 2x its sequence
    # at p90, so ~150 s/GB of sequence.
    return job.addFollowOnJobFn(invert_alignments, alignment_file, disk=alignment_disk,
                                walltime=cactus_walltime(150 * alignment_seq_size / 1e9,
                                                         io_bytes=4 * alignment_seq_size)).rv()


def make_ingroup_to_outgroup_alignments_1(job, ingroup_event, outgroup_events, event_names_to_sequences, distances, params):
    #  a job should never set its own follow-on, so we hang everything off root_job here to encapsulate
    root_job = Job(walltime=cactus_walltime())
    job.addChild(root_job)

    #  align ingroup to first outgroup to produce paf alignments
    outgroup = outgroup_events[0] # The first outgroup
    logger.info("Building alignment between ingroup event: {} and outgroup event: {}".format(ingroup_event.iD, outgroup.iD))
    alignment = root_job.addChildJobFn(make_chunked_alignments,
                                       outgroup.iD, event_names_to_sequences[outgroup.iD],
                                       ingroup_event.iD, event_names_to_sequences[ingroup_event.iD], distances[ingroup_event, outgroup], params,
                                       memory=chunked_alignment_memory(event_names_to_sequences[outgroup.iD],
                                                                       event_names_to_sequences[ingroup_event.iD], params),
                                       disk=4*(fasta_raw_size(event_names_to_sequences[ingroup_event.iD]) +
                                               fasta_raw_size(event_names_to_sequences[outgroup.iD])),
                                       walltime=chunked_alignment_walltime(event_names_to_sequences[outgroup.iD],
                                                                           event_names_to_sequences[ingroup_event.iD])).rv()

    #  post process the alignments and recursively generate alignments to remaining outgroups
    # Memory: paffy to_bed creates SequenceCountArray (2 bytes per base) for query (ingroup) sequences
    ingroup_size = fasta_raw_size(event_names_to_sequences[ingroup_event.iD])
    outgroup_size = fasta_raw_size(event_names_to_sequences[outgroup.iD])
    return root_job.addFollowOnJobFn(make_ingroup_to_outgroup_alignments_2, alignment, ingroup_event, outgroup_events[1:],
                                     event_names_to_sequences, distances, params,
                                     disk=4*(ingroup_size + outgroup_size),
                                     memory=cactus_clamp_memory(4*ingroup_size + 2*outgroup_size),
                                     # _2 runs paffy to_bed over the ingroup-to-outgroup paf and then
                                     # faffy extract over the ingroup fasta: 43 s/GB of (ingroup +
                                     # outgroup) sequence at p99 in the 577-way blast logs, on top of
                                     # staging the paf and the fasta.  The paf is a promise here.
                                     walltime=cactus_walltime(100 * (ingroup_size + outgroup_size) / 1e9,
                                                              io_bytes=3 * (ingroup_size + outgroup_size))).rv() if len(outgroup_events) > 1 else alignment


def make_ingroup_to_outgroup_alignments_2(job, alignments, ingroup_event, outgroup_events,
                                          event_names_to_sequences, distances, params):
    
    # a job should never set its own follow-on, so we hang everything off root_job here to encapsulate
    root_job = Job(walltime=cactus_walltime())
    job.addChild(root_job)

    # identify all ingroup sub-sequences that remain unaligned longer than a threshold as follows:

    # run paffy to_bed to create a bed of aligned coverage
    work_dir = job.fileStore.getLocalTempDir()
    alignments_file = os.path.join(work_dir, '{}.paf'.format(ingroup_event.iD))
    job.fileStore.readGlobalFile(alignments, alignments_file)
    ingroup_seq_file = os.path.join(work_dir, '{}.fa'.format(ingroup_event.iD))
    job.fileStore.readGlobalFile(event_names_to_sequences[ingroup_event.iD], ingroup_seq_file)  # The ingroup sequences    
    bed_file = os.path.join(work_dir, '{}.bed'.format(ingroup_event.iD))  # Get a temporary file to store the bed file in
    messages = cactus_call(parameters=['paffy', 'to_bed', "--excludeAligned", "--binary",
                                       "--minSize", params.find("blast").attrib['trimMinSize'],
                                       "-i", alignments_file, "--queryFastaFile", ingroup_seq_file,
                                       "--logLevel", getLogLevelString()],
                                       outfile=bed_file, returnStdErr=True, job_memory=job.memory)
    logger.info("paffy to_bed event:{}\n{}".format(ingroup_event.iD, messages[:-1]))  # Log paffy to_bed

    # run faffy extract to extract unaligned sequences longer than a threshold creating a reduced subset of A
    seq_file = os.path.join(work_dir, '{}_subseq.fa'.format(ingroup_event.iD))  # Get a temporary file to store the subsequences in
    messages = cactus_call(parameters=['faffy', 'extract', "-i", bed_file, ingroup_seq_file,
                                       "--flank", params.find("blast").attrib['trimFlanking'],
                                       "--logLevel", getLogLevelString()],
                           outfile=seq_file, returnStdErr=True, job_memory=job.memory)
    logger.info("faffy extract event:{}\n{}".format(ingroup_event.iD, messages[:-1]))  # Log faffy extract

    # replace the ingroup sequences with remaining sequences
    event_names_to_sequences[ingroup_event.iD] = job.fileStore.writeGlobalFile(seq_file)

    # recursively make alignments with the remaining outgroups
    alignments2 = root_job.addChildJobFn(make_ingroup_to_outgroup_alignments_1, ingroup_event, outgroup_events,
                                         event_names_to_sequences, distances, params, walltime=cactus_walltime()).rv()

    # _3 with has_resources unset only re-schedules itself once the two pafs have resolved, so it
    # is coordination; the instance that does the merging is sized below
    return root_job.addFollowOnJobFn(make_ingroup_to_outgroup_alignments_3, ingroup_event, event_names_to_sequences[ingroup_event.iD],
                                     alignments, alignments2, walltime=cactus_walltime()).rv()


def make_ingroup_to_outgroup_alignments_3(job, ingroup_event, ingroup_seq_file, alignments, alignments2, has_resources=False):
    # Merge the together two alignment files

    if not has_resources:
        # unpack promises for disk requirement
        paf_size = alignments.size + alignments2.size
        # a paffy dechunk of alignments2 then a cat of both.  cat measured 10 s/GB of paf at p99 in
        # the 577-way blast logs, so staging the two pafs in and the merged one out is the bigger half
        return job.addChildJobFn(make_ingroup_to_outgroup_alignments_3, ingroup_event, ingroup_seq_file, alignments,
                                 alignments2, has_resources=True, disk=3*paf_size,
                                 walltime=cactus_walltime(30 * paf_size / 1e9, io_bytes=3 * paf_size)).rv()

    alignments = job.fileStore.readGlobalFile(alignments)  # Copy the global alignment files locally
    alignments2 = job.fileStore.readGlobalFile(alignments2)

    # use paffy dechunk to correct the subsequence coordinates of alignments2
    alignments2_corrected = job.fileStore.getLocalTempFile()
    messages = cactus_call(parameters=['paffy', 'dechunk', "-i", alignments2, "--query", "--logLevel", getLogLevelString()],
                           outfile=alignments2_corrected, returnStdErr=True, job_memory=job.memory)
    logger.info("paffy dechunk event:{}\n{}".format(ingroup_event.iD, messages[:-1]))  # Log paffy dechunk

    # merge the two alignment files together
    merged_alignments = job.fileStore.getLocalTempFile()
    cactus_call(parameters=['cat', alignments, alignments2_corrected], outfile=merged_alignments, job_memory=job.memory)  # Don't bother to log

    # Delete the file containing the subset of ingroup sequences as we don't need it any longer and it takes up space
    job.fileStore.deleteGlobalFile(ingroup_seq_file)

    return job.fileStore.writeGlobalFile(merged_alignments)


def merge_alignments(job, alignment_file1, alignment_file2, has_resources=False):
    """" Merge together two alignment files """
    if not has_resources:
        # unpack promises for disk requirement
        paf_size = alignment_file1.size + alignment_file2.size
        # one cat, so this is almost all staging: cat itself was 10 s/GB of paf at p99 in the
        # 577-way blast logs against 30 s/GB for reading both pafs and writing the merge
        return job.addChildJobFn(merge_alignments, alignment_file1, alignment_file2, has_resources=True,
                                 disk = 2 * paf_size,
                                 walltime=cactus_walltime(20 * paf_size / 1e9, io_bytes=3 * paf_size)).rv()
        
    # Get a temporary directory to work in
    work_dir = job.fileStore.getLocalTempDir()

    # The merged alignment file
    merged_alignments_file = os.path.join(work_dir, 'output_alignments.paf')

    # Read the files to local disk and merge them together, don't bother to log
    cactus_call(parameters=['cat',
                            job.fileStore.readGlobalFile(alignment_file1, os.path.join(work_dir, 'alignment_1.paf')),
                            job.fileStore.readGlobalFile(alignment_file2, os.path.join(work_dir, 'alignment_2.paf'))],
                outfile=merged_alignments_file, job_memory=job.memory)

    # Remove input from the file store. 
    job.fileStore.deleteGlobalFile(alignment_file1)
    job.fileStore.deleteGlobalFile(alignment_file2)
    
    # Write the merged file back to the job store and return its path
    return job.fileStore.writeGlobalFile(merged_alignments_file)


def chain_alignments_splitting_ingroups_and_outgroups(job, ingroup_alignment_files, ingroup_alignment_names,
                                                      outgroup_alignment_files, outgroup_alignment_names,
                                                      reference_event_name, params, total_sequence_size=0,
                                                      ingroup_alignment_distances=None, pair_secondaries=False,
                                                      pair_secondary_files=None):
    """ Chains/tiles/etc. the ingroup alignments to each other so that every ingroup sequence has a primary alignment to
    another ingroup sequence, and separately each outgroup sequence has a primary alignment to an ingroup.

    If pair_secondaries is set, each ingroup alignment file (pair of ingroups) is first chained on its own as well,
    and the results are added to the output as secondaries, closest pair (by ingroup_alignment_distances) first
    (see multifurcation_pair_secondaries).  They come back here as pair_secondary_files.  With outputSecondaryAlignments
    they are not needed: the chaining's own secondaries hold every pair alignment that is not a primary."""

    # Check we have the expected number of alignment files
    assert len(ingroup_alignment_files) == len(ingroup_alignment_names)
    assert len(outgroup_alignment_files) == len(outgroup_alignment_names)

    # Calculate ingroup / outgroup sizes
    chain_split_min_size = int(params.find("blast").attrib.get("chainSplitMinSize", "1000000000"))
    ingroup_size = sum(f.size for f in ingroup_alignment_files)
    outgroup_size = sum(f.size for f in outgroup_alignment_files)

    # with outputSecondaryAlignments the chaining's own secondaries already hold the pairs' alignments, in chain score
    # order, which aligned the evolver mammals as a star about as well as closest pair first
    if pair_secondaries and int(params.find("blast").attrib["outputSecondaryAlignments"]):
        pair_secondaries = False

    if pair_secondaries:
        # Chain each pair of ingroups on its own, keeping the input files for the chaining of them all together, which
        # deletes them, so it runs after
        pair_order = sorted(range(len(ingroup_alignment_files)),
                            key=lambda i: (ingroup_alignment_distances[i], ingroup_alignment_names[i]))
        pair_secondary_files = []
        for i in pair_order:
            pair_size = ingroup_alignment_files[i].size
            # sized as the ingroup chaining below
            pair_secondary_files.append(job.addChildJobFn(chain_alignments, [ingroup_alignment_files[i]],
                                                          [ingroup_alignment_names[i]], reference_event_name, params,
                                                          total_sequence_size=total_sequence_size,
                                                          delete_inputs=False,
                                                          disk=4 * pair_size,
                                                          cores=chain_inverting_cores(pair_size, chain_split_min_size),
                                                          memory=cactus_clamp_memory(2 * min(pair_size,
                                                                                             chain_split_min_size)),
                                                          walltime=cactus_walltime(140 * pair_size / 1e9,
                                                                                   io_bytes=4 * pair_size)).rv())
        return job.addFollowOnJobFn(chain_alignments_splitting_ingroups_and_outgroups,
                                    ingroup_alignment_files, ingroup_alignment_names,
                                    outgroup_alignment_files, outgroup_alignment_names,
                                    reference_event_name, params, total_sequence_size=total_sequence_size,
                                    pair_secondary_files=pair_secondary_files, walltime=cactus_walltime()).rv()

    # Chain and pick the primary alignments of the ingroups to each other
    # bound the memory requested by the threshold at which split up the paf file by contig
    chained_ingroup_alignments = job.addChildJobFn(chain_alignments, ingroup_alignment_files,
                                                   ingroup_alignment_names, reference_event_name, params,
                                                   total_sequence_size=total_sequence_size,
                                                   # the concatenated pafs, the split of them and their
                                                   # inverses (2x), and room for the inputs in the cache
                                                   # as they download (the pair chaining keeps them)
                                                   disk=4 * ingroup_size,
                                                   cores=chain_inverting_cores(ingroup_size, chain_split_min_size),
                                                   memory=cactus_clamp_memory(2 * min(ingroup_size,
                                                                                      chain_split_min_size)),
                                                   # concat every input paf and paffy split_file it
                                                   # (~69 s/GB, taken from the measured paffy filter,
                                                   # which is the closest thing to it we have timings
                                                   # for), then paffy invert it (65 s/GB of paf at p99
                                                   # in the 577-way blast logs) on the second core,
                                                   # with split_file splitting the inverses as they come
                                                   walltime=cactus_walltime(140 * ingroup_size / 1e9,
                                                                            io_bytes=4 * ingroup_size)).rv()

    # Separately pick the primary of the outgroups to the ingroups. By setting include_inverted_alignments=False
    # we only get outgroup-to-ingroup alignments and not imgroup-to-ouygroup alignments and therefore primary
    # alignments along the outgroup sequences
    chained_outgroup_alignments = job.addChildJobFn(chain_alignments, outgroup_alignment_files,
                                                    outgroup_alignment_names, reference_event_name, params,
                                                    include_inverted_alignments=False,
                                                    total_sequence_size=total_sequence_size,
                                                    disk=6 * outgroup_size,
                                                    memory=cactus_clamp_memory(2 * min(outgroup_size,
                                                                                       chain_split_min_size)),
                                                    # same pipeline as the ingroup side above, minus
                                                    # the paffy invert
                                                    walltime=cactus_walltime(120 * outgroup_size / 1e9,
                                                                             io_bytes=3 * outgroup_size)).rv()

    # Calculate approximately total alignment file size
    total_file_size = sum(alignment_file.size for alignment_file in ingroup_alignment_files + outgroup_alignment_files)

    # Merge the resulting two alignment files into a single set of alignments
    # (both inputs are promises, so this is merge_alignments' coordination instance -- it schedules
    # the sized one, which is where the merging happens)
    merge_job = job.addFollowOnJobFn(merge_alignments, chained_ingroup_alignments, chained_outgroup_alignments,
                                     walltime=cactus_walltime())
    if pair_secondary_files:
        return merge_job.addFollowOnJobFn(add_secondary_alignments, merge_job.rv(), pair_secondary_files,
                                          walltime=cactus_walltime()).rv()
    return merge_job.rv()


def add_secondary_alignments(job, alignment_file, secondary_files, has_resources=False):
    """ Append the alignments of secondary_files, in order, to those of alignment_file as secondaries, leaving out
    the ones that are already there (whatever their chaining tags) """
    if not has_resources:
        # unpack promises for disk requirement
        paf_size = alignment_file.size + sum(f.size for f in secondary_files)
        # the alignments are only streamed through, but the keys of the first file's are kept in memory
        return job.addChildJobFn(add_secondary_alignments, alignment_file, secondary_files, has_resources=True,
                                 disk=2 * paf_size, memory=cactus_clamp_memory(alignment_file.size),
                                 walltime=cactus_walltime(100 * paf_size / 1e9, io_bytes=2 * paf_size)).rv()

    def paf_key(line):
        toks = line.rstrip('\n').split('\t')
        return hash('\t'.join(toks[:9] + [tok for tok in toks[12:] if tok.startswith('cg:')]))

    work_dir = job.fileStore.getLocalTempDir()
    output_path = os.path.join(work_dir, 'output_alignments.paf')
    keys = set()
    with open(output_path, 'w') as output_file:
        with open(job.fileStore.readGlobalFile(alignment_file)) as input_file:
            for line in input_file:
                output_file.write(line)
                keys.add(paf_key(line))
        for secondary_file in secondary_files:
            with open(job.fileStore.readGlobalFile(secondary_file)) as input_file:
                for line in input_file:
                    if paf_key(line) not in keys:
                        line, tagged = re.subn('\ttp:A:.', '\ttp:A:S', line, count=1)
                        output_file.write(line if tagged else line.rstrip('\n') + '\ttp:A:S\n')
    for file_id in [alignment_file] + secondary_files:
        job.fileStore.deleteGlobalFile(file_id)
    return job.fileStore.writeGlobalFile(output_path)

def concat_global_files(job, file_ids, output_path, delete=True):
    """Download and concatenate file_ids into output_path, deleting each from the job store after use if delete."""
    with open(output_path, 'wb') as outf:
        for file_id in file_ids:
            local_path = job.fileStore.readGlobalFile(file_id)
            with open(local_path, 'rb') as inf:
                shutil.copyfileobj(inf, outf)
            if delete:
                job.fileStore.deleteGlobalFile(file_id)


# Seconds per GB of input paf for the whole chain -> tile -> trim -> filter -> rechain -> filter
# pipeline of chain_tile_trim_filter_one_contig.  Pairing per-command seconds against paf bytes in
# 444 of the 577-way blast logs gives 240 s/GB at p90, 351 at p99 and 722 at the worst -- and that
# worst case is a 1.7 GB input, i.e. it is the fixed cost showing through rather than a slow rate.
CHAIN_SECS_PER_GB = 400

# Memory for the same pipeline: bytes per byte of input paf, plus bytes per base of the paf's query sequences.
#
# The paf: paffy chain and paffy tile each hold every record, one feeding the other.  Sampling the resident
# memory of the whole pipeline (which is what a batch system limits; the peak cactus logs is that of its
# largest process) gave 2.8 - 3.8 bytes per byte of paf on alignments of vertebrate genomes as the aligner
# writes them, at 240 - 340 bytes a record, and 5.0 on synthetic records of 145 bytes.
#
# The query sequences: paffy tile keeps a 16-bit count for every base of every query sequence in its input
# (get_alignment_count_array), however few the alignments.  That is 0.5 Gi for a human chr1 and 8.8 Gi for a
# paf with 4.7 Gb of queries, and sizing the job from the paf alone left it out: in each of four runs of a
# five-vertebrate alignment the same 2 of ~120 jobs, on unsplit 0.7 - 0.9 GB pafs with 2.2 and 4.7 Gb of
# queries, were killed at 2.7 - 3.7 Gi and peaked at 4.1 - 6.6 Gi when retried with twice that.  The counts are
# resident only where alignments touch them, which was from 30% of them to all of them on such alignments, so
# this term is a ceiling that is often reached.
CHAIN_MEM_PER_PAF_BYTE = 4
CHAIN_MEM_PER_QUERY_BASE = 2


def paf_query_bases(paf_path):
    """ The total length of the query sequences in the paf at paf_path, each sequence counted once.

    A pass over the file, at 1 - 3 s per GB. """
    query_lengths = {}
    with open(paf_path, 'rb') as paf_file:
        for line in paf_file:
            toks = line.split(b'\t', 2)
            if len(toks) > 2:
                query_lengths[toks[0]] = int(toks[1])
    return sum(query_lengths.values())


def chain_memory(paf_path):
    """ Memory for a chain_tile_trim_filter_one_contig job on the paf at paf_path """
    return cactus_clamp_memory(CHAIN_MEM_PER_PAF_BYTE * os.path.getsize(paf_path) +
                               CHAIN_MEM_PER_QUERY_BASE * paf_query_bases(paf_path))


def chain_inverting_cores(paf_size, chain_split_min_size):
    """ Cores for a chain_alignments job with include_inverted_alignments on paf_size bytes of input.  One that is
    split (it is bigger than chainSplitMinSize) runs paffy invert and paffy split_file at once, so give it a second
    core where there is one: Toil refuses a job that asks for more than --maxCores """
    if paf_size <= chain_split_min_size:
        return 1
    return min(2, int(os.environ.get('CACTUS_MAX_CORES', 2)))


def chain_alignments(job, alignment_files, alignment_names, reference_event_name, params,
                     include_inverted_alignments=True, total_sequence_size=0, delete_inputs=True):
    """Merge all input PAFs, split by query contig, run the full chain/tile/trim/filter
    pipeline per contig in parallel, then merge the results.

    Recapitulates the pipeline showing in paffy/tests/paf_pipeline_test.sh
    """
    work_dir = job.fileStore.getLocalTempDir()
    merged_path = os.path.join(work_dir, 'merged.paf')

    concat_global_files(job, alignment_files, merged_path, delete=delete_inputs)

    chain_split_min_size = int(params.find("blast").attrib.get("chainSplitMinSize", "1000000000"))

    # The alignments are followed by their inverses, in the same order:
    #   paffy invert --inputFile merged.paf | cat merged.paf -
    # which reads the merged paf twice and writes neither half again.  It used to be copied, for invert to read while
    # its output was appended to the original, and split_file then read both back: in a run of five salamander
    # genomes (660 GB of ingroup paf, on one core) the concat and the copy took 1.9 h, the invert 2.25 h and the
    # split_file of the 1.3 TB result 2.0 h.
    if include_inverted_alignments and os.path.getsize(merged_path) <= chain_split_min_size:
        # The inverses may take the total over chainSplitMinSize, which decides whether it is split, so write it
        # out to see: it is at most twice that.  A bigger input is over it whatever the inverses add, and is
        # streamed into split_file below
        merged_with_inverted_path = os.path.join(work_dir, 'merged_with_inverted.paf')
        cactus_call(parameters=[['paffy', 'invert', '--inputFile', merged_path], ['cat', merged_path, '-']],
                    outfile=merged_with_inverted_path, job_memory=job.memory)
        os.replace(merged_with_inverted_path, merged_path)
        include_inverted_alignments = False

    merged_size = os.path.getsize(merged_path)

    if merged_size <= chain_split_min_size:
        # Small input: run the full pipeline in a single job, no split overhead
        merged_memory = chain_memory(merged_path)
        merged_file_id = job.fileStore.writeGlobalFile(merged_path)
        return job.addChildJobFn(
            chain_tile_trim_filter_one_contig, merged_file_id, reference_event_name, params,
            disk=4 * merged_size,
            memory=merged_memory,
            walltime=cactus_walltime(CHAIN_SECS_PER_GB * merged_size / 1e9, io_bytes=2 * merged_size)
        ).rv()

    # Large input: split by query contig and run per-contig jobs in parallel
    contig_group_size = int(params.find("blast").attrib.get("chainContigGroupSize", "10000000"))
    split_prefix = os.path.join(work_dir, 'split_')
    split_cmd = ['paffy', 'split_file', '--query', '--prefix', split_prefix, '--minLength', str(contig_group_size),
                 '--logLevel', getLogLevelString()]
    if include_inverted_alignments:
        # split_file reads the alignments then their inverses from the pipe, the same records in the same order as
        # from a file holding both, so the split files are the same.  Neither half is written out, and paffy invert
        # (82 MB/s of paf in the run above, the slower of the two) runs while split_file (185 MB/s) splits its
        # output, rather than before it: the job asks for a second core when this is the path it will take
        cactus_call(parameters=[['paffy', 'invert', '--inputFile', merged_path], ['cat', merged_path, '-'], split_cmd],
                    job_memory=job.memory)
    else:
        cactus_call(parameters=split_cmd + ['--inputFile', merged_path], job_memory=job.memory)
    os.remove(merged_path)

    # glob's order is the directory's, which differs between filesystems and so between runs: sort, so the merged
    # output (and everything cactus_consolidated does with it) comes out the same.  The names are the contigs', or
    # small_<i> for the files grouping small contigs, and which contig goes in which file depends only on the input
    split_paths = sorted(glob.glob(split_prefix + '*.paf'))
    processed_rvs = []
    # what the merged paf would have been, inverses included where they were only streamed
    merged_size = 0
    for split_path in split_paths:
        split_size = os.path.getsize(split_path)
        merged_size += split_size
        split_memory = chain_memory(split_path)
        split_file_id = job.fileStore.writeGlobalFile(split_path)
        processed_rvs.append(
            job.addChildJobFn(chain_tile_trim_filter_one_contig, split_file_id, reference_event_name, params,
                              disk=4 * split_size,
                              memory=split_memory,
                              walltime=cactus_walltime(CHAIN_SECS_PER_GB * split_size / 1e9,
                                                       io_bytes=2 * split_size)).rv()
        )

    return job.addFollowOnJobFn(merge_processed_alignments, processed_rvs, disk=2 * merged_size,
                                walltime=cactus_walltime(0, io_bytes=2 * merged_size)).rv()


def chain_tile_trim_filter_one_contig(job, split_file_id, reference_event_name, params):
    """Run the full chain → tile → trim → filter → rechain → filter pipeline on one contig split."""
    work_dir = job.fileStore.getLocalTempDir()
    input_path = os.path.join(work_dir, 'input.paf')
    job.fileStore.readGlobalFile(split_file_id, input_path)

    blast = params.find("blast").attrib
    output_path = os.path.join(work_dir, 'output.paf')
    use_secondary_alignments = int(blast["outputSecondaryAlignments"])

    chain_cmd = ['paffy', 'chain',
                 '--maxGapLength', blast["chainMaxGapLength"],
                 '--chainGapOpen', blast["chainGapOpen"],
                 '--chainGapExtend', blast["chainGapExtend"],
                 '--trimFraction', blast["chainTrimFraction"],
                 '--logLevel', getLogLevelString()]
    tile_cmd = ['paffy', 'tile', '--logLevel', getLogLevelString()]
    trim_cmd = ['paffy', 'trim', '--trimIdentity', blast["pafTrimIdentity"]]
    filter_primary_cmd = ['paffy', 'filter', '--maxTileLevel', '1']
    filter_score_cmd = ['paffy', 'filter', '--minChainScore', blast["minPrimaryChainScore"]]
    # cactus_cons tells primaries from secondaries by the tp tag, so each output sets it.  paffy only writes it from
    # the tile level when an alignment came without one, and minimap2's come tagged by its own choice (tp:A:P, tp:A:S
    # or tp:A:I, which the inverted copies keep)
    tag_primary_cmd = ['sed', 's/tp:A:[SI]/tp:A:P/']
    tag_secondary_cmd = ['sed', 's/tp:A:[PI]/tp:A:S/']

    if not use_secondary_alignments:
        # Linear pipeline – collapse into one composite piped call, no temp files
        cactus_call(parameters=[
            chain_cmd + ['--inputFile', input_path],
            tile_cmd,
            trim_cmd,
            filter_primary_cmd,
            chain_cmd[:],
            filter_score_cmd,
            tag_primary_cmd,
        ], outfile=output_path, job_memory=job.memory)
    else:
        # Branch point: trimmed.paf feeds secondary output AND the primary filter
        trimmed_path = os.path.join(work_dir, 'trimmed.paf')
        cactus_call(parameters=[
            chain_cmd + ['--inputFile', input_path],
            tile_cmd,
            trim_cmd,
        ], outfile=trimmed_path, job_memory=job.memory)

        # Secondary alignments (tile level > 1) go first in output.  They have to come from before the primary
        # filter, which drops them
        cactus_call(parameters=[filter_primary_cmd + ['--inputFile', trimmed_path, '--invert'],
                                tag_secondary_cmd],
                    outfile=output_path, job_memory=job.memory)

        # Branch point: filter.paf feeds the rechain
        filter_path = os.path.join(work_dir, 'filter.paf')
        cactus_call(parameters=[filter_primary_cmd + ['--inputFile', trimmed_path]],
                    outfile=filter_path, job_memory=job.memory)
        os.remove(trimmed_path)

        # Branch point: primary_chain.paf feeds both primary filter and secondary demote
        primary_chain_path = os.path.join(work_dir, 'primary_chain.paf')
        cactus_call(parameters=[
            chain_cmd + ['--inputFile', filter_path],
        ], outfile=primary_chain_path, job_memory=job.memory)

        # Filter primaries by chain score
        cactus_call(parameters=[['paffy', 'filter', '--inputFile', primary_chain_path,
                                  '--minChainScore', blast["minPrimaryChainScore"]],
                                tag_primary_cmd],
                    outfile=output_path, outappend=True, job_memory=job.memory)

        # Demoted primaries become secondaries
        prim_filter_cmd = [['paffy', 'filter', '--inputFile', primary_chain_path, '--invert',
                            '--minChainScore', blast["minPrimaryChainScore"]],
                           tag_secondary_cmd,
                           ['sed', 's/tl:i:1/tl:i:2/']]
        cactus_call(parameters=prim_filter_cmd, outfile=output_path, outappend=True)

    processed_alignment_file_id = job.fileStore.writeGlobalFile(output_path)
    job.fileStore.deleteGlobalFile(split_file_id)  # Cleanup the input file

    return processed_alignment_file_id


def merge_processed_alignments(job, processed_file_ids):
    """Concatenate all per-contig output PAFs into a single final PAF."""
    work_dir = job.fileStore.getLocalTempDir()
    output_path = os.path.join(work_dir, 'final.paf')

    concat_global_files(job, processed_file_ids, output_path)
    return job.fileStore.writeGlobalFile(output_path)
        

def sanitize_then_make_paf_alignments(job, event_tree_string, event_names_to_sequences, ancestor_event_string, params,
                                       output_path=None):
    sanitize_job = job.addChildJobFn(sanitize_fasta_headers, event_names_to_sequences, walltime=cactus_walltime())
    paf_job = sanitize_job.addFollowOnJobFn(make_paf_alignments, event_tree_string, sanitize_job.rv(),
                                            ancestor_event_string, params, walltime=cactus_walltime())
    # gzip the output if requested
    if output_path and output_path.endswith('.gz'):
        # gzipping the final paf: one per run in the 577-way blast logs, p50 165s, p99 575s, max
        # 788s.  A constant rather than a formula because the only input here is paf_job.rv(),
        # a promise, which has no size until it resolves.
        gzip_job = paf_job.addFollowOnJobFn(zip_gz, output_path, paf_job.rv(),
                                            walltime=cactus_walltime(900))
        return gzip_job.rv()
    return paf_job.rv()


def make_paf_alignments(job, event_tree_string, event_names_to_sequences, ancestor_event_string, params):
    # a job should never set its own follow-on, so we hang everything off the root_job here to encapsulate
    root_job = Job(walltime=cactus_walltime())
    job.addChild(root_job)

    logger.info("Parsing species tree: {}".format(event_tree_string))
    event_tree = newickTreeParser(event_tree_string)

    ancestor_event = get_node(event_tree, ancestor_event_string)
    ingroup_events = get_leaves(ancestor_event) # Get the set of ingroup events
    # decided by the number of children, before the root may be added to the ingroups below
    num_children = len(ingroup_events)
    pair_secondaries = multifurcation_pair_secondaries(num_children, params)
    if num_children > 3 and not pair_secondaries:
        RealtimeLogger.warning("Multifurcation {} has {} children, which may not all get aligned to each other without "
                               "<blast multifurcationPairSecondaries> (which needs "
                               "pickIngroupPrimaryAlignmentsSeparatelyToOutgroups)".format(ancestor_event_string,
                                                                                           num_children))
    # to be consistent with pre-refactor (and work with updating tests), we include the root when its id is input
    # and just treat it as an ingroup
    root_provided = ancestor_event.iD in event_names_to_sequences and event_names_to_sequences[ancestor_event.iD]
    # When the root's sequence is supplied (cactus-blast/cactus-align --includeRoot), treat it as an
    # outgroup rather than an ingroup, controlled by <blast includeRootAsOutgroup> in the config (on by
    # default).  As an ingroup the root joins the flat all-against-all chaining and can be starved of
    # primary alignments by ingroups that align better to each other than to the (often deeper) root,
    # collapsing the root's coverage to its descendants.  As an outgroup it is instead covered via the
    # ingroup->outgroup scheme and cannot be starved (see chain_alignments_splitting_ingroups_and_outgroups).
    pin_root_as_outgroup = root_provided and getOptionalAttrib(
        params.find("blast"), "includeRootAsOutgroup", typeFn=bool, default=True)
    if root_provided and not pin_root_as_outgroup:
        ingroup_events.append(ancestor_event)
    outgroup_events = [event for event in get_leaves(event_tree) if event not in ingroup_events]  # Set of outgroups
    if pin_root_as_outgroup:
        outgroup_events.append(ancestor_event)
    logger.info("Got ingroup events: {} for ancestor event: {}".format(" ".join([i.iD for i in ingroup_events]),
                                                                       ancestor_event_string))

    # Calculate the total sequence size, uncompressed: the whole genomes are kept bgzipped
    total_sequence_size = sum(fasta_raw_size(event_names_to_sequences[event.iD]) for event in get_leaves(event_tree))

    lastz_params_node = params.find("blast")

    # unmask overly-masked contigs
    unmask_job = None
    input_sequence_map = dict(event_names_to_sequences)
    if getOptionalAttrib(lastz_params_node.find("unmask"), 'action', typeFn=str, default='none') != 'none':
        ingroups = [ingroup.iD for ingroup in ingroup_events]
        # Pass a copy of event_names_to_sequences to unmask_job to avoid circular reference
        unmask_job = root_job.addChildJobFn(unmask_contigs_all, input_sequence_map, ingroups, params, walltime=cactus_walltime())
        for i,ingroup in enumerate(ingroups):
            event_names_to_sequences[ingroup] = unmask_job.rv(i)
        new_root_job = Job(walltime=cactus_walltime())
        root_job.addFollowOn(new_root_job)
        root_job = new_root_job
    
    # for each pair of ingroups make alignments
    ingroup_alignments = []
    # for better logs
    ingroup_alignment_names = []
    ingroup_alignment_distances = []
    for ingroup, ingroup2, distance_a_b in get_event_pairs(ancestor_event, ingroup_events):
        logger.info("Building alignment between event: {} (ingroup) and event: {} (ingroup)".format(ingroup.iD, ingroup2.iD))
        ingroup_alignments.append(root_job.addChildJobFn(make_chunked_alignments,
                                                         ingroup.iD, event_names_to_sequences[ingroup.iD],
                                                         ingroup2.iD, event_names_to_sequences[ingroup2.iD], distance_a_b, params,
                                                         # sized off input_sequence_map, not event_names_to_sequences:
                                                         # unmasking replaces the latter with promises, which have no
                                                         # size until they resolve. Unmasking only changes case, so the
                                                         # pre-unmask size is the right number anyway.
                                                         memory=chunked_alignment_memory(input_sequence_map[ingroup.iD],
                                                                                         input_sequence_map[ingroup2.iD], params),
                                                         disk=2*total_sequence_size,
                                                         walltime=chunked_alignment_walltime(input_sequence_map[ingroup.iD],
                                                                                             input_sequence_map[ingroup2.iD])).rv())
        ingroup_alignment_names.append('{}-{}_vs_{}'.format(ancestor_event_string, ingroup.iD, ingroup2.iD))
        ingroup_alignment_distances.append(distance_a_b)

    distances = get_distances(event_tree)  # Distances between all pairs of nodes

    # Get the outgroup events
    outgroup_events.sort(key=lambda outgroup: distances[ancestor_event, outgroup])  # Sort from closest to furthest
    logger.info("Got outgroup events: {} for ancestor event: {}".format(" ".join([i.iD for i in outgroup_events]),
                                                                        ancestor_event.iD))

    # for each ingroup make alignments to the outgroups
    if int(params.find("blast").attrib["trimIngroups"]):  # Trim the ingroup sequences
        outgroup_alignments = [root_job.addChildJobFn(make_ingroup_to_outgroup_alignments_0, ingroup, outgroup_events,
                                                      dict(event_names_to_sequences), distances, params, walltime=cactus_walltime()).rv()
                                for ingroup in ingroup_events] if len(outgroup_events) > 0 else []
    else:
        outgroup_alignments = [root_job.addChildJobFn(make_chunked_alignments,
                                                      # Ingroup will be the target, outgroup the query
                                                      ingroup.iD, event_names_to_sequences[ingroup.iD],
                                                      outgroup.iD, event_names_to_sequences[outgroup.iD],
                                                      distances[ingroup, outgroup], params,
                                                      memory=chunked_alignment_memory(input_sequence_map[ingroup.iD],
                                                                                      input_sequence_map[outgroup.iD], params),
                                                      disk=2*total_sequence_size,
                                                      walltime=chunked_alignment_walltime(input_sequence_map[ingroup.iD],
                                                                                          input_sequence_map[outgroup.iD])).rv()
                               for ingroup in ingroup_events for outgroup in outgroup_events]
    # for better logs
    outgroup_alignment_names = ['{}-og_{}'.format(ancestor_event_string, i) for i in range(len(outgroup_alignments))]

    # Now do the chaining, either getting ingroup primary alignments separately to primary ingroup to outgroup
    # alignments if the following option is true, otherwise get every sequence to pick its primary alignment without
    # regard to whether the other sequence is an ingroup or an outgroup
    if int(params.find("blast").attrib["pickIngroupPrimaryAlignmentsSeparatelyToOutgroups"]):
        return root_job.addFollowOnJobFn(chain_alignments_splitting_ingroups_and_outgroups,
                                         ingroup_alignments, ingroup_alignment_names,
                                         outgroup_alignments, outgroup_alignment_names,
                                         ancestor_event_string, params,
                                         total_sequence_size=total_sequence_size,
                                         ingroup_alignment_distances=ingroup_alignment_distances,
                                         pair_secondaries=pair_secondaries, walltime=cactus_walltime()).rv()

    # Delete the unmasked fastas (todo: should we do the unmasking somewhere further upstream?)
    for ingroup in ingroup_events:
        root_job.addFollowOnJobFn(clean_if_different, event_names_to_sequences[ingroup.iD], input_sequence_map[ingroup.iD], walltime=cactus_walltime())

    return root_job.addFollowOnJobFn(chain_alignments, ingroup_alignments + outgroup_alignments,
                                     ingroup_alignment_names + outgroup_alignment_names,
                                     ancestor_event_string, params,
                                     total_sequence_size=total_sequence_size,
                                     disk=6 * total_sequence_size,
                                     memory=cactus_clamp_memory(2 * total_sequence_size),
                                     # every alignment file here is a promise, so the sequence is the
                                     # only size in scope: 600 s/GB of it covers the concat, invert
                                     # and split_file at the p99 paf-to-sequence ratio of about 7
                                     walltime=cactus_walltime(600 * total_sequence_size / 1e9,
                                                              io_bytes=8 * total_sequence_size)).rv()


def trim_unaligned_sequences(job, sequences, alignments, params, has_resources=False):
    # Memory: paffy to_bed with --includeInverted creates SequenceCountArray (2 bytes per base) for both
    # query and target sequences. faffy extract and paffy upconvert are streaming.

    if not has_resources:
        seq_size = sum([fasta_raw_size(seq) for seq in sequences])
        # paffy to_bed --includeInverted over the paf, which is the heavier both-ends variant of the
        # 99 s/GB-of-paf p99 measured in the 577-way blast logs, then one faffy extract per sequence
        # and a paffy upconvert, both of which stream at a few s/GB
        return job.addChildJobFn(trim_unaligned_sequences, sequences, alignments, params, has_resources=True,
                                 disk=4*seq_size + 2*alignments.size,
                                 memory=cactus_clamp_memory(4*seq_size + 2*alignments.size),
                                 walltime=cactus_walltime(150 * alignments.size / 1e9 + 10 * seq_size / 1e9,
                                                          io_bytes=2 * seq_size + 2 * alignments.size)).rv()

    work_dir = job.fileStore.getLocalTempDir()
    alignments_file = os.path.join(work_dir, 'alignments.paf')    
    job.fileStore.readGlobalFile(alignments, alignments_file)  # Download the alignments

    # Make a bed of aligned sequence
    # run paffy to_bed to create a bed of aligned coverage
    bed_file = alignments_file + '.bed' # Get a temporary file to store the bed file in
    messages = cactus_call(parameters=['paffy', 'to_bed', "--binary", "--excludeUnaligned", "--includeInverted",
                                       '-i', alignments_file, "--logLevel", getLogLevelString()],
                           outfile=bed_file, returnStdErr=True, job_memory=job.memory)
    # Log paffy to_bed
    logger.info("paffy to_bed:\n{}".format(messages[:-1]))

    trimmed_sequence_files = []
    for i, sequence in enumerate(sequences):
        # run faffy extract to extract unaligned sequences longer than a threshold creating a reduced subset of A
        seq_file = os.path.join(work_dir, '{}.fa'.format(i))
        job.fileStore.readGlobalFile(sequence, seq_file)  # Load original sequence file
        trimmed_seq_file = seq_file + '.trim'  # Get a temporary file to store the extracted subsequences
        messages = cactus_call(parameters=['faffy', 'extract', "-i", bed_file, seq_file, "--skipMissing", "--minSize", "1",
                                           "--flank", params.find("blast").attrib["trimOutgroupFlanking"],
                                           "--logLevel", getLogLevelString()],
                               outfile=trimmed_seq_file, returnStdErr=True, job_memory=job.memory)
        logger.info("faffy extract \n{}".format(messages[:-1]))  # Log faffy extract
        trimmed_sequence_files.append(trimmed_seq_file)

    # Now convert the alignments to refer to the reduced sequences
    trimmed_alignments = alignments_file + '.trim'  # Get a temporary file to store the "trimmed" alignments
    messages = cactus_call(parameters=['paffy', 'upconvert', "-i", alignments_file, "--logLevel", getLogLevelString()] +
                           trimmed_sequence_files, outfile=trimmed_alignments, returnStdErr=True)
    logger.info("paffy upconvert\n{}".format(messages[:-1]))  # Log

    return [job.fileStore.writeGlobalFile(i) for i in trimmed_sequence_files], \
        job.fileStore.writeGlobalFile(trimmed_alignments)  # Return the trimmed sequence files and trimmed alignments


def prepare_cons_inputs(job, seq_id_map, alignments, genome_order, outgroups, params):
    """
    The step between an ancestor's alignments and cactus_consolidated, shared by cactus and cactus-align so that
    both make the ancestor the same way.  Puts seq_id_map in genome_order (get_cons_genome_order(); None keeps its
    order) and, with <blast trimOutgroups>, cuts the outgroups down to what the alignments cover.  Returns
    (seq_id_map, alignments).
    """
    if genome_order is not None:
        ordered = {genome : seq_id_map[genome] for genome in genome_order if genome in seq_id_map}
        ordered.update({genome : seq_id for genome, seq_id in seq_id_map.items() if genome not in ordered})
        seq_id_map = ordered
    if not outgroups or not getOptionalAttrib(params.find("blast"), "trimOutgroups", typeFn=bool, default=False):
        return seq_id_map, alignments
    trim_job = job.addChildJobFn(trim_unaligned_sequences, [seq_id_map[outgroup] for outgroup in outgroups],
                                 alignments, params, walltime=cactus_walltime())
    return trim_job.addFollowOnJobFn(set_trimmed_outgroups, seq_id_map, outgroups, trim_job.rv(),
                                     walltime=cactus_walltime()).rv()


def set_trimmed_outgroups(job, seq_id_map, outgroups, trimmed):
    """ (seq_id_map with the outgroups' sequences replaced by trim_unaligned_sequences' pieces, its alignments) """
    trimmed_sequences, trimmed_alignments = trimmed
    assert len(trimmed_sequences) == len(outgroups)
    seq_id_map = dict(seq_id_map)
    for outgroup, sequence in zip(outgroups, trimmed_sequences):
        seq_id_map[outgroup] = sequence
    return seq_id_map, trimmed_alignments
