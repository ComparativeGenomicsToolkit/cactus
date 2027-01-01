#!/usr/bin/env python3

"""
This is a spiritual successor to hal2mafMP.py (from hal).  putting it here in cactus as cactus already has the setup tools and docker command stuff
needed toil autoscale, and it'll be easier to keep all dependencies managed in submodules.  
"""

import os, sys
import re
import shlex
from argparse import ArgumentParser
import copy
import timeit, time
import math
import xml.etree.ElementTree as ET

from operator import itemgetter

from cactus.progressive.seqFile import SeqFile
from cactus.shared.common import setupBinaries, importSingularityImage, cactus_walltime
from cactus.shared.common import cactusRootPath
from cactus.shared.configWrapper import ConfigWrapper
from cactus.shared.common import makeURL, catFiles
from cactus.shared.common import enableDumpStack
from cactus.shared.common import cactus_override_toil_options, add_cactus_toil_options
from cactus.shared.common import cactus_call
from cactus.shared.common import hal_stats_command, is_hal_format3, check_hal_importable
from cactus.shared.common import system
from cactus.shared.common import getOptionalAttrib, findRequiredNode
from cactus.shared.common import clean_jobstore_files

from cactus.shared.version import cactus_commit
from cactus.progressive.cactus_prepare import human2bytesN
from cactus.progressive.multiCactusTree import MultiCactusTree
from cactus.maf.maf_chunk import parse_bed_ranges
from cactus.maf.maf_chunk import taffy_walltime_secs, TAFFY_SIDE_OUTPUT_FRACTION

from toil.job import Job
from toil.common import Toil
from toil.statsAndLogging import logger
from toil.statsAndLogging import set_logging_from_options
from toil.realtimeLogger import RealtimeLogger
from cactus.shared.common import cactus_cpu_count
from toil.lib.humanize import bytes2human
from sonLib.bioio import getTempDirectory
from cactus.shared.common import cactus_clamp_memory
from sonLib.nxnewick import NXNewick

def main():
    parser = Job.Runner.getDefaultArgumentParser()
    add_cactus_toil_options(parser)

    parser.add_argument("halFile", help = "HAL file to convert to MAF")
    parser.add_argument("outputMAF", help = "Output MAF (will be gzipped if ends in .gz). Suffix with .taf or .taf.gz if you want TAF output")
    parser.add_argument("--batchSize", type=int, help = "Number of chunks for each hal2maf batch (ignored on a HAL format 3 alignment, which is not cut into chunks)", default=None)
    parser.add_argument("--batchCount", type=int, help = "Number of hal2maf batches [default 1 unless --batchSize set]. On a HAL format 3 alignment: number of hal maf jobs for each --outType, each given whole reference sequences (or --bedRanges / --start intervals), so there are never more than there are of those", default=None)
    parser.add_argument("--batchCores", type=int, help = "Number of cores for each hal2maf batch.")
    parser.add_argument("--batchMemory", type=human2bytesN,
                        help="Memory in bytes for each hal2maf batch (defaults to an estimate based on the input data size, or on a "
                        "HAL format 3 alignment on the numbers of --batchCores, genomes and sequences). "
                        "Standard suffixes like K, Ki, M, Mi, G or Gi are supported (default=bytes))", default=None)
    parser.add_argument("--chunkSize", type=int, help = "Size of chunks to operate on [default=100000] (ignored on a HAL format 3 alignment, which is not cut into chunks).", default=100000)
    parser.add_argument("--batchParallelHal2maf", type=int, help = "Number of hal2maf commands to be executed in parallel in batch. Use to throttle down number of concurrent jobs to save memory. [default=batchCores]", default=None)
    parser.add_argument("--batchParallelTaf", type=int, help = "Number of taf normalization command chains to be executed in parallel in batch. Use to throttle down number of concurrent jobs to save memory. [default=batchCores]", default=None)    
    parser.add_argument("--onlyOrthologs", action="store_true", help = "Run hal2maf with --onlyOrthologs option which attempts to  keep only duplications that are also separate in ancestor")

    # newer output type selection option
    parser.add_argument("--outType", nargs='+', default=['norm'], choices=["raw", "norm", "single", "single-ref", "consensus"],
                        help="Which MAFs to write. Multiple selections allowed: with several, each but norm has its type added to the name of the output, before the extension. "
                        "raw: only the columns with a reference base, in small blocks as hal2maf cuts them (no insertions relative to the reference). "
                        "norm: the full alignment on the reference: insertions of up to --maximumGapLength bases are added to the raw columns, and adjacent blocks merged where possible (by taffy norm, or on a HAL format 3 alignment by hal maf itself). A genome can have several rows in a block. "
                        "single: norm with no more than one row per genome in a block. On HDF5, mafDuplicateFilter chooses the row most similar to the others, block by block. On HAL format 3, hal maf --singleCopy keeps each genome's copy most syntenic with the reference (do not run taffy norm on its output, which would put genomes in a block twice). "
                        "single-ref: norm with no more than one row for the reference genome in a block, and any number for the others. "
                        "consensus: norm with all the rows of a genome in a block made into one consensus row by maf_stream (not available on HAL format 3). "
                        "For cactus-phast and cactus-maf2bigmaf, use single (or raw) from a HAL format 3 alignment. [default=norm]")
    # new dupe-handler option

    # toggle taffy indexing
    parser.add_argument("--index", action = "store_true", help = "Produce Taffy index (.tai) of the output", default=False)
    
    # pass through a subset of hal2maf options
    parser.add_argument("--refGenome", required=True,
                        help="name of reference genome (can be an ancestor)",
                        default=None)
    parser.add_argument("--refSequence",
                        help="subset to this contig in reference genome (multiple allowed) [default=all]",
                        nargs='+',
                        default=None)
    parser.add_argument("--start",
                        help="restrict to subrange of --refSequence beginning at this 0-based position (multiple allowed)",
                        type=int,
                        nargs='+',
                        default=None),
    parser.add_argument("--length",
                        help="restrict to subrange of --refSequence using this length (multiple allowed)",
                        type=int,
                        nargs='+',
                        default=None),
    parser.add_argument("--bedRanges",
                        help="coordinates in BED format of sequence ranges in --refGenome to export. The output has those of each "
                        "sequence in order of their start, whatever their order in the file (and the sequences in the order that "
                        "they first come in it)")
    parser.add_argument("--rootGenome",
                        help="name of root genome (none if empty)",
                        default=None)
    parser.add_argument("--targetGenomes",
                        help="comma-separated (no spaces) list of target "
                        "genomes (others are excluded) (vist all if empty)",
                        default=None)
    parser.add_argument("--noAncestors",
                        help="don't write ancestral sequences. IMPORTANT: "
                        "Must be used in conjunction with --refGenome"
                        " to set a non-ancestral genome as the reference"
                        " because the default reference is the root.",
                        action="store_true",
                        default=False)    
    
    # pass through taffy norm options
    parser.add_argument("--maximumBlockLengthToMerge",
                        help="Only merge together any two adjacent blocks if one or both is less than this many bases long, [default: see taffy norm -h]. "
                        "On a HAL format 3 alignment this is hal maf --minBlockLen, which is off by default: blocks are merged whatever their length. "
                        "0 is refused there, as it would not merge the least but the most: use --outType raw for blocks that are not merged",
                        type=int,
                        default=None)
    parser.add_argument("--maximumGapLength",
                         help="Only merge together two adjacent blocks if the total number of unaligned bases between the blocks is less than this many bases, [default: see taffy norm -h]. On a HAL format 3 alignment this is hal maf --joinGap",
                         type=int,
                         default=None)
    parser.add_argument("--fractionSharedRows",
                        help="The fraction of rows between two blocks that need to be shared for a merge, [default: see taffy norm -h] (not available on a HAL format 3 alignment)",
                        type=float,
                        default=None)
    parser.add_argument("--filterGapCausingDupes",
                        help="Turn on (experimental) taffy norm -d filter that removes duplications that would induce gaps > maximumGapLength [default=Off, except when producing --outType single] (not available on a HAL format 3 alignment)",
                        action="store_true")

    # coverage options
    parser.add_argument("--coverage",
                        help="Produce coverage TSV for output alignment",
                        action="store_true")
    parser.add_argument("--coverageSexChroms",
                        help="Add breakdown of sex chromosomes vs autosomes to output coverage, using this space-separated list of sex chromosome. Don't prefix with reference genome name. Ex --coverageSexChroms chrX chrY",
                        nargs='+')
    parser.add_argument("--coverageGapThresholds",
                        help="add breakdown of coverage by maximum gap size using given thresholds. Ex. --overageGapThresholds 10 50 1000 1000000",
                        nargs='+')
                        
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

    if options.batchSize and options.batchCount:
        raise RuntimeError('Only one of --batchSize and --batchCount can be specified')

    if not options.outputMAF.endswith('.maf') and not options.outputMAF.endswith('.maf.gz') and \
       not options.outputMAF.endswith('.taf') and not options.outputMAF.endswith('.taf.gz'):
        raise RuntimeError('Output path must end with .maf, .maf.gz, .taf or .taf.gz')

    if options.noAncestors and not options.refGenome:
        raise RuntimeError('(non-ancestral) --refGenome required with --noAncestors')
    if options.start is not None or options.length is not None:
        if options.start is None or options.length is None or options.refGenome is None or options.refSequence is None:
            raise RuntimeError('in order to use --start or --length, all of --start, --length, --refGenome and --refSequence must be specified')
        if len(options.start) != len(options.length) or len(options.start) != len(options.refSequence):
            raise RuntimeError('--start and --length must have the same number of values as --refSequence')
        if options.bedRanges is not None:
            raise RuntimeError('--start and --length cannot be used with --bedRanges')
    if options.bedRanges and options.refSequence:
        raise RuntimeError('--refSequence cannot be used with --bedRanges')
    if options.bedRanges and not options.bedRanges.endswith('.bed'):
        raise RuntimeError('file passed to --bedRanges must end with .bed')

    # HAL format 3 is exported by hal maf, in --batchCount jobs per output type with no chunks.  A
    # remote HAL's format is only known once it is read, in hal2maf_ranges, which checks again
    check_hal_importable(options.halFile)
    if os.path.isfile(options.halFile) and is_hal_format3(options.halFile):
        hal3_check_options(options, logger)

    if options.coverageSexChroms or options.coverageGapThresholds:
        logger.warning('Toggling --coverage on because --coverageSexChroms and/or --coverageGapThresholds was set')
        options.coverage = True

    # export job needs absolute path
    if not options.outputMAF.startswith('s3://'):
        options.outputMAF = os.path.abspath(options.outputMAF)
        
    # apply cpu override                
    if options.batchCores is None:
        if options.batchSystem.lower() in ['single_machine', 'singleMachine']:
            options.batchCores = cactus_cpu_count()
            if options.maxCores:
                options.batchCores = min(options.batchCores, int(options.maxCores))
            logger.info('Setting batchCores to {}'.format(options.batchCores))
        else:
            raise RuntimeError('--batchCores must be specified for batch systems other than singleMachine')

    if not options.batchParallelHal2maf:
        options.batchParallelHal2maf = options.batchCores
    if options.batchParallelHal2maf > options.batchCores:
        raise RuntimeError('--batchParallelHal2maf cannot exceed the number of batch cores ({})'.format(options.batchCores))
    if not options.batchParallelTaf:
        options.batchParallelTaf = options.batchCores            
    if options.batchParallelTaf > options.batchCores:
        raise RuntimeError('--batchParallelTaf cannot exceed the number of batch cores ({})'.format(options.batchCores))
        
    # Mess with some toil options to create useful defaults.
    cactus_override_toil_options(options)

    logger.info('Cactus Command: {}'.format(' '.join(sys.argv)))
    logger.info('Cactus Commit: {}'.format(cactus_commit))
    start_time = timeit.default_timer()

    if not options.batchCount and not options.batchSize:
        logger.info('Using default batch count of 1')
        options.batchCount = 1
                    
    with Toil(options) as toil:
        importSingularityImage(options)
        #Run the workflow
        if options.restart:
            toil.restart()
        else:
            #load cactus config
            configNode = ET.parse(options.configFile).getroot()
            config = ConfigWrapper(configNode)
            config.substituteAllPredefinedConstantsWithLiterals(options)

            bed_id = toil.importFile(options.bedRanges) if options.bedRanges else None
            hal_id = toil.importFile(options.halFile)
            toil.start(Job.wrapJobFn(hal2maf_workflow, hal_id, bed_id, options, config, walltime=cactus_walltime()))
        
    end_time = timeit.default_timer()
    run_time = end_time - start_time
    logger.info("cactus-hal2maf has finished after {} seconds".format(run_time))

# Core-seconds of hal2maf-plus-taffy per chunk per genome in the alignment.  Fitted to the 824
# batch jobs of the VGP 577-way MAF export (31 references, 209k chunks, 22153 CPU-hours): the
# work in a chunk is set by how many genomes align there, not by how many bases the chunk spans
# -- a fit against chunk length comes out with a negative slope.
HAL2MAF_CORE_SECS_PER_CHUNK_PER_GENOME = 1.2

# A batch cannot finish faster than its slowest single chunk, and chunk cost varies enormously
# (per-chunk hal2maf was p50 71s against p99 1570s on that alignment).  Dividing the total work
# by the core count assumes a balance that does not exist when a batch holds only a few chunks
# per core, which is where every badly-underestimated batch in the fit came from.  This term is
# one slow chunk's worth, again per genome.
HAL2MAF_SLOW_CHUNK_CORE_SECS_PER_GENOME = 2.0


def hal2maf_batch_walltime(batch_chunks, genome_list, options):
    """ estimated seconds for one hal2maf batch: its total work spread over the cores it has,
    plus the one slow chunk that sets the tail.  Covers 98% of the 824 VGP batches once
    cactus_walltime()'s factor is applied; the rest are what --doubleTime is for. """
    n_chunks = len(batch_chunks)
    n_genomes = max(1, len(genome_list))
    slots = max(1, min(options.batchCores or 1, n_chunks))
    return (HAL2MAF_CORE_SECS_PER_CHUNK_PER_GENOME * n_genomes * n_chunks / slots +
            HAL2MAF_SLOW_CHUNK_CORE_SECS_PER_GENOME * n_genomes)


def export_file(job, file_id, out_path):
    """ run toil export in its own job in order to a) do it right away but b) in a separate job (in case it fails) """
    job.fileStore.exportFile(file_id, makeURL(out_path))
    return True
    
def hal2maf_workflow(job, hal_id, bed_id, options, config):

    # halStats itself is seconds; on a HAL of any size this job is a HAL copy and little else
    hal2maf_ranges_job = job.addChildJobFn(hal2maf_ranges, hal_id, bed_id, options, cores=1, disk=hal_id.size,
                                           walltime=cactus_walltime(300, io_bytes=hal_id.size))
    chunks, genome_list = hal2maf_ranges_job.rv(0), hal2maf_ranges_job.rv(1)
    # HAL format 3, the intervals that hal maf exports in place of the chunks, how many genomes have rows, the
    # memory for each hal3_maf, and the lengths of the reference's sequences
    format3, intervals, n_row_genomes, hal3_memory, ref_sequence_lengths = (hal2maf_ranges_job.rv(i) for i in range(2, 7))
    hal2maf_all_job = hal2maf_ranges_job.addFollowOnJobFn(hal2maf_all, hal_id, chunks, genome_list, options, config,
                                                          format3, intervals, n_row_genomes, hal3_memory,
                                                          ref_sequence_lengths, walltime=cactus_walltime())
    hal2maf_merge_job = hal2maf_all_job.addFollowOnJobFn(hal2maf_merge_all, hal2maf_all_job.rv(), options, genome_list,
                                                         format3, disk=hal_id.size, walltime=cactus_walltime())
    hal2maf_ranges_job.addFollowOn(hal2maf_merge_job)
    # note: merge job also handles exporting (and some cleanup), indexing and coverage

def order_intervals(intervals):
    """ the intervals with each sequence's together, by start.  Neither the sequences nor intervals of the
    same start change places, so a list in this order already stays as it is.  The index that taffy makes
    of the output needs it: it only has entries where the position in a sequence goes up, and looks for a
    region from the last entry before it to the first one after """
    sequences = {}
    for seq, _, _ in intervals:
        sequences.setdefault(seq, len(sequences))
    return sorted(intervals, key=lambda interval: (sequences[interval[0]], interval[1]))

def count_overlapping(intervals):
    """ how many of the intervals, as order_intervals() returns them, start within an earlier one of their sequence """
    count, ends = 0, {}
    for seq, start, end in intervals:
        count += start < min(end, ends.get(seq, 0))
        ends[seq] = max(end, ends.get(seq, 0))
    return count

def hal2maf_ranges(job, hal_id, bed_id, options):
    """ get the ranges (in reference *sequence* coordinates) for each hal2maf job """
    work_dir = job.fileStore.getLocalTempDir()
    hal_path = os.path.join(work_dir, os.path.basename(options.halFile.replace(' ', '.')))
    bed_path = os.path.join(work_dir, 'ranges.bed')
    RealtimeLogger.info("Reading HAL file from job store to {}".format(hal_path))    
    job.fileStore.readGlobalFile(hal_id, hal_path)
    if bed_id:
        job.fileStore.readGlobalFile(bed_id, bed_path)
    RealtimeLogger.info("Computing range information")

    format3 = is_hal_format3(hal_path)
    if format3:
        # main() has warned of the options that are ignored, unless the HAL is a URL
        hal3_check_options(options, RealtimeLogger if '://' in options.halFile else None)
    res = cactus_call(parameters=hal_stats_command(hal_path) + [hal_path, '--sequenceStats', options.refGenome],
                      check_output=True)
    ref_sequence_lengths = {}
    for line in res.strip().split('\n')[1:]:
        tokens = line.strip().split(",")
        if len(tokens) == 4:
            ref_sequence_lengths[tokens[0]] = int(tokens[1])

    # upstream error handling should make sure that start/length, if specified, are 1:1 for refsequences
    if options.start:
        assert options.refSequence and options.length and len(options.start) == len(options.refSequence)
    if options.length:
        assert options.start and len(options.length) == len(options.start)

    # collect the ranges to convert, which can be specified using various options
    raw_intervals = []
    if options.start:
        # from --refSequence --start --length
        for seq, start, length in zip(options.refSequence, options.start, options.length):
            raw_intervals.append((seq, start, start + length))
    elif options.bedRanges:
        # from BED file with --bedRanges
        raw_intervals = parse_bed_ranges(bed_path)
    else:
        if options.refSequence:
            # from --refSequence (but not subrange)
            for seq in options.refSequence:
                raw_intervals.append((seq, 0, ref_sequence_lengths[seq] if seq in ref_sequence_lengths else -1))
        else:
            # default to everything
            for seq, length in ref_sequence_lengths.items():
                raw_intervals.append((seq, 0, length))

    # sanity check the invervals
    for seq, start, end in raw_intervals:
        if seq not in ref_sequence_lengths:
            raise RuntimeError('target reference sequence {} not found in genome {}'.format(seq, options.refGenome))
        if start < 0:
            raise RuntimeError('negative start value {} not allowed'.format(start))
        if end > ref_sequence_lengths[seq]:
            raise RuntimeError('invalid range start={} end={} exceeds {} sequence length of {}'.format(start, end, seq, ref_sequence_lengths[seq]))
    raw_intervals = order_intervals(raw_intervals)
    overlapping = count_overlapping(raw_intervals)
    if options.index and overlapping:
        # they are not merged, so the output goes back to where each starts, which the index has no entry for
        RealtimeLogger.warning('{} of the {} intervals to export overlap an earlier one of the same sequence: what they share '
                               'is in the output more than once, and looking up a region with the index (taffy view -r) can '
                               'fail. Merge them first to avoid that'.format(overlapping, len(raw_intervals)))

    # chunk the intervals
    # note this breaks up, but doesn't fuse input chunks
    # todo: if we want to support fusing, then probably need to make sure normalization respects boundaries
    chunks = []
    for seq, start, end in raw_intervals:
        num_chunks = max(1, int((end - start) / options.chunkSize))
        last_chunk_size = int(end - start) - (num_chunks - 1) * options.chunkSize
        # avoid huge chunks
        if last_chunk_size > options.chunkSize * 1.5 and num_chunks:
            num_chunks += 1
            last_chunk_size = int(end - start) - (num_chunks - 1) * options.chunkSize
        for i in range(num_chunks):
            chunk_size = options.chunkSize if i < num_chunks - 1 else last_chunk_size
            chunk_start = start + i * options.chunkSize
            chunk_end = chunk_start + chunk_size
            chunks.append((seq, chunk_start, chunk_end))
    assert chunks

    # get list of genomes sorted by their distance to reference in pre-order traversal
    tree_str = cactus_call(parameters=hal_stats_command(hal_path) + [hal_path, '--tree'], check_output=True).strip()
    mc_tree = MultiCactusTree(NXNewick().parseString(tree_str, addImpliedRoots=False))
    genome_ranks = {}
    for i, node in enumerate(mc_tree.preOrderTraversal()):
        genome_ranks[mc_tree.getName(node)] = i
    genome_list = sorted(list(genome_ranks.keys()),
                         key = lambda genome : abs(genome_ranks[genome] - genome_ranks[options.refGenome]))
    assert genome_list[0] == options.refGenome
    # the genomes that the options leave rows for
    row_root = mc_tree.getNodeId(options.rootGenome) if options.rootGenome else None
    row_genomes = {mc_tree.getName(node) for node in mc_tree.preOrderTraversal(row_root)
                   if mc_tree.isLeaf(node) or not options.noAncestors}
    if options.targetGenomes:
        row_genomes &= set(options.targetGenomes.split(','))
    row_genomes.add(options.refGenome)
    hal3_memory = None
    if format3:
        # ... and those that hal maf reads: the paths between them.  A line of hal stats for each genome has
        # its name, number of children, length and number of sequences
        read_genomes = genomes_between(mc_tree, row_genomes)
        stats = cactus_call(parameters=hal_stats_command(hal_path) + [hal_path], check_output=True)
        stats = [line.split(',') for line in stats.split('\n')]
        hal3_memory = hal3_maf_memory(len(row_genomes), len(read_genomes), len(genome_list),
                                      sum(int(tokens[3]) for tokens in stats if tokens[0] in read_genomes), options)
    return chunks, genome_list, format3, raw_intervals, len(row_genomes), hal3_memory, ref_sequence_lengths

def genomes_between(mc_tree, genomes):
    """ these genomes, and all on the paths between them in the tree """
    lineages = []
    for genome in genomes:
        node, lineage = mc_tree.getNodeId(genome), []
        while node is not None:
            lineage.append(mc_tree.getName(node))
            node = mc_tree.getParent(node)
        lineages.append(lineage)
    common = set.intersection(*map(set, lineages))     # from where they meet up to the root
    meet = next(genome for genome in lineages[0] if genome in common)
    return set().union(*lineages) - common | {meet}

def hal2maf_all(job, hal_id, chunks, genome_list, options, config, format3=False, intervals=None, n_row_genomes=None,
                hal3_memory=None, ref_sequence_lengths=None):
    """ make a job for each batch of chunks (HAL format 3: for each batch of intervals and output type) """
    if format3:
        # a job per output type as well as per batch: each has its own walltime and disk, and one that
        # fails is run again without the others
        batches = hal3_batches(intervals, options.batchCount)
        RealtimeLogger.info('Exporting {} interval(s) of {} with hal maf in {} batch(es), each a job per output type'.format(
            len(intervals), options.refGenome, len(batches)))
        # hal2maf_merge joins several batches as MAF (and makes the TAF, if asked)
        as_maf = len(batches) > 1
        batch_results = []
        for batch in batches:
            out_bytes = hal3_maf_output_bytes(batch, n_row_genomes, options, as_maf)
            batch_results.append({out_type : job.addChildJobFn(
                hal3_maf, hal_id, batch, genome_list, options, config, out_type, as_maf,
                cores=options.batchCores,
                memory=options.batchMemory if options.batchMemory else cactus_clamp_memory(hal3_memory),
                disk=hal_id.size + out_bytes,
                walltime=cactus_walltime(hal3_maf_walltime(batch, genome_list, options, out_type, ref_sequence_lengths),
                                         io_bytes=hal_id.size + out_bytes)).rv() for out_type in options.outType})
        return batch_results
    num_batches = options.batchCount
    if not num_batches:
        # default to 1 unless batch_size is set
        if options.batchSize:
            num_batches = int(len(chunks) / options.batchSize)
            remainder = len(chunks) % options.batchSize
            if remainder:
                num_batches += 1
        else:
            num_batches = 1
        RealtimeLogger.info('Setting batchCount to {}'.format(num_batches))
            
    batch_size = options.batchSize
    if not batch_size:
        batch_size = math.ceil(len(chunks) / num_batches)
        RealtimeLogger.info('Setting batchSize to {}'.format(batch_size))

    # try to figure out memory
    if options.batchMemory:
        batch_memory = options.batchMemory
    else:
        # SLURM cgroup accounting charges mmap'd HAL pages (via HDF5) against the job's
        # memory limit, not just RSS. With many concurrent readers (up to batchParallelHal2maf),
        # the hot page set scales with parallelism — more processes means more of the HAL is
        # simultaneously in use. Use hal/3 as the page cache base (master used hal/33 × k which
        # was 873 GiB for k=32 on a 900 GiB HAL — correct magnitude but wrong model).
        hal_page_cache = max(2 * 1024**3, math.ceil(hal_id.size / 3))
        h2m_per_process = 64 * 1024**2    # hal2maf streaming working set
        taf_per_process = 256 * 1024**2   # taffy norm working set (reads HAL for gap fill)
        h2m_total = hal_page_cache + options.batchParallelHal2maf * h2m_per_process
        taf_total = hal_page_cache + options.batchParallelTaf * taf_per_process
        batch_memory = cactus_clamp_memory(max(h2m_total, taf_total))
        
    chunks_left = len(chunks)
    batch_results = []        
    for i in range(num_batches):
        cur_chunk = i * batch_size
        cur_batch_size = min(chunks_left, batch_size)
        if cur_batch_size:
            batch_chunks = chunks[cur_chunk:cur_chunk+cur_batch_size]
            batch_results.append(job.addChildJobFn(hal2maf_batch, hal_id, batch_chunks,
                                                   genome_list, options, config,
                                                   disk=math.ceil((1 + 1.5 / num_batches)*hal_id.size), cores=options.batchCores,
                                                   memory=batch_memory,
                                                   walltime=cactus_walltime(
                                                       hal2maf_batch_walltime(batch_chunks, genome_list, options),
                                                       io_bytes=hal_id.size)).rv())
        chunks_left -= cur_batch_size
    assert chunks_left == 0
    
    return batch_results

def chunk_name(chunk_num, options, tag=''):
    """ get a readable maf chunk name """
    bname, ext = os.path.splitext(os.path.basename(options.outputMAF))
    assert ext in ['.maf', '.taf', '.gz']
    if ext == '.gz':
        bname, ext2 = os.path.splitext(bname)
        assert ext2 in ['.maf', '.taf']
        ext = ext2 + ext
    # note, we're stuck with keeping chunks in MAF because TAF merging somehow isn't working:
    return '{}_chunk_{}{}{}'.format(bname, chunk_num, tag, ext.replace('taf', 'maf'))
    
def hal2maf_cmd(hal_path, chunk, chunk_num, options, config):
    """ make a hal2maf command for a chunk """

    # we are going to run this relative to work_dir
    hal_path = os.path.basename(hal_path)

    time_cmd = '/usr/bin/time -vp' if os.environ.get("CACTUS_LOG_MEMORY") else '(time -p '
    time_end = '' if os.environ.get("CACTUS_LOG_MEMORY") else ')'
    
    cmd = 'set -eo pipefail && {} hal2maf {} stdout --refGenome {} --refSequence {} --start {} --length {} --maxBlockLen 10000'.format(
        time_cmd, hal_path, options.refGenome, chunk[0], chunk[1], chunk[2]-chunk[1])
    if options.rootGenome:
        cmd += ' --rootGenome {}'.format(options.rootGenome)
    if options.targetGenomes:
        cmd += ' --targetGenomes {}'.format(options.targetGenomes)
    if options.onlyOrthologs:
        cmd += ' --onlyOrthologs'
    if options.noAncestors:
        cmd += ' --noAncestors'
    cmd += '{} 2> {}.h2m.time'.format(time_end, chunk_num)
    # todo: it would be better to filter this out upstream, but shouldn't make any difference here since we're taf normalizing anyway
    cmd += ' | grep -v "^s	{}"'.format(getOptionalAttrib(findRequiredNode(config.xmlRoot, "graphmap"), "assemblyName", default="_MINIGRAPH_"))
    if options.outputMAF.endswith('.gz'):
        cmd += ' | bgzip'        
    cmd += ' > {}'.format(chunk_name(chunk_num, options))
    return cmd

def taf_cmd(hal_path, chunk, chunk_num, genome_list_path, sed_script_paths, options, out_type):
    """ make a taf normalization command for the chunk """
    # we are going to run this relative to work_dir
    hal_path = os.path.basename(hal_path)

    time_cmd = '/usr/bin/time -vp' if os.environ.get("CACTUS_LOG_MEMORY") else '(time -p '
    time_end = '' if os.environ.get("CACTUS_LOG_MEMORY") else ')'
    read_cmd = 'gzip -dc' if options.outputMAF.endswith ('.gz') else 'cat'

    # we don't pipe directly from hal2maf because add_gap_bases (now norm) uses even more memory in hal
    cmd = 'set -eo pipefail && {} {}'.format(read_cmd, chunk_name(chunk_num, options))
    cmd += ' | taffy view'        
    norm_opts = ''
    if options.maximumBlockLengthToMerge is not None:
        norm_opts += '-m {}'.format(options.maximumBlockLengthToMerge)
    if options.maximumGapLength is not None:
        norm_opts += ' -n {}'.format(options.maximumGapLength)
    if options.filterGapCausingDupes or out_type == 'single':
        norm_opts += ' -d '
    if options.fractionSharedRows is not None:
        norm_opts += ' -q {}'.format(options.fractionSharedRows)
    # note: sort must now be run *after* norm which does its own alphabetical thing
    cmd += ' | {} taffy norm -a {} -k {}{} 2> {}.tn.time'.format(time_cmd, hal_path, norm_opts, time_end, chunk_num)
    if sed_script_paths:
        # rename to alphanumeric names
        cmd += ' | sed -f {}'.format(os.path.basename(sed_script_paths[0]))
    if genome_list_path:
        cmd += ' | taffy view | taffy sort -n {} | taffy view -m'.format(os.path.basename(genome_list_path), chunk_num)        
    if out_type == 'single':
        cmd += ' | mafDuplicateFilter -m - -k'
    elif out_type == 'single-ref':
        # -r: only collapse duplicates of the reference genome; -k: keep the first (true reference) row
        cmd += ' | mafDuplicateFilter -m - -k -r'
    elif out_type == 'consensus':
        cmd += ' | maf_stream merge_dups consensus'
        # need to resort after merge_dups
        if genome_list_path:
            cmd += ' | taffy view | taffy sort -n {} | taffy view -m'.format(os.path.basename(genome_list_path))
    if sed_script_paths:
        #rename back to original names
        cmd += ' | sed -f {}'.format(os.path.basename(sed_script_paths[1]))
    if chunk_num != 0:
        cmd += ' | grep -v ^#'
    if options.outputMAF.endswith('.gz'):
        cmd += ' | bgzip'        
    cmd += ' > {}'.format(chunk_name(chunk_num, options, tag='.{}'.format(out_type)))
    return cmd
    
def read_time_mem(timefile_path):
    ''' return a string with some resource usage from the given logfile '''
    mem_usage = '?'
    time_usage = '?'
    do_mem = os.environ.get("CACTUS_LOG_MEMORY")

    with open(timefile_path, 'r') as timefile:
        if do_mem:
            # parse /usr/bin/time -v default output kind of like common.py        
            for line in timefile:
                if 'Maximum resident set size (kbytes):' in line:
                    mem_usage = bytes2human(int(line.split()[-1]) * 1024)
                elif 'Elapsed (wall clock) time (h:mm:ss or m:ss):' in line:
                    time_toks = line.split()[-1].split(':')
                    if len(time_toks) == 2:
                        time_usage = 60 * int(time_toks[0]) + float(time_toks[1])
                    else:
                        time_usage = 3600 * int(time_toks[0]) + 60 * int(time_toks[1]) + float(time_toks[2])
        else:
            time_usage = timefile.readline().strip().split()[1]

    msg = 'in time: {}'.format(time_usage)
    if do_mem:
        msg += ' and memory: {}'.format(mem_usage)
    return msg

def get_rename_map(genome_list, prefix='g'):
    """ map genome names to new alphanumeric placeholder names """

def get_sed_rename_scripts(work_dir, genome_list, out_bed = False, prefix='g'):
    """ get a pair of sciprts to run before/after mafDuplicateFilter or hgMafSummary to
    make sure all genomes alphanumeric """

    # make a map of genome names to unique alphanumeric genome names
    genome_set = set(genome_list)
    name_map = {}
    counter = 0
    for genome in genome_list:
        if not genome.replace('_', '').isalnum():
            assert ' ' not in genome and '\t' not in genome
            new_name = '{}{}'.format(prefix, counter)
            while new_name in genome_set or new_name in name_map:
                counter += 1
                new_name = '{}{}'.format(prefix, counter)
            name_map[genome] = new_name
            counter += 1

    # make a sed script to map from genome to alphanumeric
    if len(name_map) > 0:
        before_script_path = os.path.join(work_dir, 'genome_to_alnum.sed')
        after_script_path = os.path.join(work_dir, 'alnum_to_genome.sed')    
        with open(before_script_path, 'w') as before_script_file, open(after_script_path, 'w') as after_script_file:
            # maftools uses spaces and taffy tabs, we make sure consistent here
            before_script_file.write('s/[ ]\\+/\\t/g\n')
            if not out_bed:
                after_script_file.write('s/[ ]\\+/\\t/g\n')
            for genome in reversed(sorted(name_map.keys())):
                # escape what is special to sed: the pattern of mouse.1 must not match mouse_1
                genome_pattern = re.sub(r'([\\/.*^$[])', r'\\\1', genome)
                genome_replacement = re.sub(r'([\\/&])', r'\\\1', genome)
                before_script_file.write('s/^s\\t{}\\./s\\t{}\\./\n'.format(genome_pattern, name_map[genome]))
                if out_bed:
                    after_script_file.write('s/\\t{}\\t/\\t{}\\t/\n'.format(name_map[genome], genome_replacement))
                else:
                    after_script_file.write('s/^s\\t{}\\./s\\t{}\\./\n'.format(name_map[genome], genome_replacement))

        return (before_script_path, after_script_path, name_map)

    return None
    

def hal2maf_batch(job, hal_id, batch_chunks, genome_list, options, config):
    """ run hal2maf on a batch of chunks in parallel """
    work_dir = job.fileStore.getLocalTempDir()
    hal_path = os.path.join(work_dir, os.path.basename(options.halFile.replace(' ', '.')))
    RealtimeLogger.info("Reading HAL file from job store to {}".format(hal_path))
    job.fileStore.readGlobalFile(hal_id, hal_path)
    # apply any applicable renaming to the genome names
    sed_script_paths = get_sed_rename_scripts(work_dir, genome_list)
    if sed_script_paths:
        renamed_genome_list = []
        for genome in genome_list:
            renamed_genome = sed_script_paths[2][genome] if genome in sed_script_paths[2] else genome
            renamed_genome_list.append(renamed_genome)
    else:
        renamed_genome_list = genome_list
            
    # serialize the list
    genome_list_path = os.path.join(work_dir, 'genome.list')
    with open(genome_list_path, 'w') as genome_list_file:
        for genome in renamed_genome_list:
            genome_list_file.write('{}\n'.format(genome))
        
    h2m_cmds = [hal2maf_cmd(hal_path, chunk, i, options, config) for i, chunk in enumerate(batch_chunks)]

    # do it with parallel
    h2m_cmd_path = os.path.join(work_dir, 'hal2maf_cmds.txt')
    with open(h2m_cmd_path, 'w') as h2m_cmd_file:
        for cmd in h2m_cmds:
            h2m_cmd_file.write(cmd + '\n')
    parallel_cmd = [['cat', h2m_cmd_path],
                    ['parallel', '-j', str(options.batchParallelHal2maf), '{}']]
    RealtimeLogger.info('First of {} commands in parallel batch: {}'.format(len(h2m_cmds), h2m_cmds[0]))
    try:
        cactus_call(parameters=parallel_cmd, work_dir=work_dir)
    except Exception as e:
        logger.error("Parallel hal2maf command failed, dumping all stderr")
        for chunk_num in range(len(batch_chunks)):
            for tag, cmd in [('h2m', 'hal2maf')]:
                stderr_file_path = os.path.join(work_dir, '{}.{}.time'.format(chunk_num, tag))
                if os.path.isfile(stderr_file_path):
                    with open(stderr_file_path, 'r') as stderr_file:
                        for line in stderr_file:
                            logger.error(line.rstrip())
        raise e

    # realtime log the running times in format similar to cactus_call
    # (but breakign up the big piped mess into something more readable)
    for chunk_num in range(len(batch_chunks)):
        chunk_msg = "Successfully ran "
        cmd_toks = h2m_cmds[chunk_num].split(' ')
        for i in range(len(cmd_toks)):
            cmd_toks[i] = cmd_toks[i].rstrip(')')
        for tag, cmd in [('h2m', 'hal2maf')]:
            tag_start = cmd_toks.index(cmd)
            tag_end = cmd_toks.index('2>')        
            tag_cmd = ' '.join(cmd_toks[tag_start:tag_end])
            chunk_msg += "{}{} {} ".format('' if cmd == 'hal2maf' else 'and ', tag_cmd, read_time_mem(os.path.join(work_dir, '{}.{}.time'.format(chunk_num, tag))))
            cmd_toks = cmd_toks[tag_end + 1:]
        RealtimeLogger.info(chunk_msg)

    out_dict = {}
    for out_type in [x for x in options.outType if x != 'raw']:
        # and a separate batch for the taf commands. potentially much less efficient as all will block on the
        # slowest h2m command, but we need to be able to specify fewer cores due to higher memory usage
        taf_cmds = [taf_cmd(hal_path, chunk, i, genome_list_path, sed_script_paths, options, out_type) for i, chunk in enumerate(batch_chunks)]

        # do it with parallel
        taf_cmd_path = os.path.join(work_dir, 'taf_cmds.txt')
        with open(taf_cmd_path, 'w') as taf_cmd_file:
            for cmd in taf_cmds:
                taf_cmd_file.write(cmd + '\n')
        parallel_cmd = [['cat', taf_cmd_path],
                        ['parallel', '-j', str(options.batchParallelTaf), '{}']]
        RealtimeLogger.info('First of {} commands in parallel batch: {}'.format(len(taf_cmds), taf_cmds[0]))
        try:
            cactus_call(parameters=parallel_cmd, work_dir=work_dir)
        except Exception as e:
            logger.error("Parallel taffy command failed, dumping all stderr")
            for chunk_num in range(len(batch_chunks)):
                for tag, cmd in [('tn', 'norm')]:                
                    stderr_file_path = os.path.join(work_dir, '{}.{}.time'.format(chunk_num, tag))
                    if os.path.isfile(stderr_file_path):
                        with open(stderr_file_path, 'r') as stderr_file:
                            for line in stderr_file:
                                logger.error(line.rstrip())
            raise e

        # realtime log the running times in format similar to cactus_call
        # (but breakign up the big piped mess into something more readable)
        for chunk_num in range(len(batch_chunks)):
            chunk_msg = "Successfully ran "
            cmd_toks = taf_cmds[chunk_num].split(' ')
            for i in range(len(cmd_toks)):
                cmd_toks[i] = cmd_toks[i].rstrip(')')
            for tag, cmd in [('tn', 'norm')]:
                tag_start = None
                if cmd in cmd_toks:
                    tag_start = cmd_toks.index(cmd) - 1
                    tag_end = tag_start + cmd_toks[tag_start:].index('2>')        
                    tag_cmd = ' '.join(cmd_toks[tag_start:tag_end])
                if tag_start is not None:
                    chunk_msg += "{}{} {} ".format('' if cmd == 'hal2maf' else 'and ', tag_cmd, read_time_mem(os.path.join(work_dir, '{}.{}.time'.format(chunk_num, tag))))
            RealtimeLogger.info(chunk_msg)

        # merge up the results
        maf_path = os.path.join(work_dir, 'out.{}.'.format(out_type) + os.path.basename(options.outputMAF)).replace('.taf', '.maf')
        catFiles([os.path.join(work_dir, '{}'.format(chunk_name(i, options, '.' + out_type))) for i in range(len(batch_chunks))], maf_path)
        # make sure these files don't confuse the next iteration in case of multiple output types
        for f in [os.path.join(work_dir, '{}'.format(chunk_name(i, options, '.' +out_type))) for i in range(len(batch_chunks))]:
            os.remove(f)
        out_dict[out_type] = job.fileStore.writeGlobalFile(maf_path)

    # manually stitch together the raw maf because we need to remove the headers from all but first chunk
    if 'raw' in options.outType:
        raw_maf_path = os.path.join(work_dir, 'out.raw.' + os.path.basename(options.outputMAF)).replace('.taf', '.maf')
        cat_cmd = 'gzip -dc' if options.outputMAF.endswith('.gz') else 'cat'
        for i in range(len(batch_chunks)):
            cmd = '{} {}'.format(cat_cmd, os.path.join(work_dir, '{}'.format(chunk_name(i, options))))
            if i > 0:
                # sed rather than "grep -v ^#": same lines removed, but grep
                # exits 1 when every line matched, and with pipefail now
                # actually in effect that would fail the stitch on a chunk that
                # happens to contain nothing but headers
                cmd += "| sed '/^#/d'"
            if options.outputMAF.endswith('.gz'):
                cmd += '| bgzip'
            cmd += ' >> {}'.format(raw_maf_path)
            # pipefail as in hal2maf_cmd/taf_cmd above: without it only the last
            # stage's status is seen, and since each chunk is appended to one
            # shared maf a single silent failure corrupts the whole stitch.
            # Those two are safe to write the option inline because cactus_call
            # runs them under bash; this one goes through system(), which
            # is /bin/sh, and that is dash on debian and ubuntu -- including our
            # own container -- where "set -o pipefail" is an illegal option and
            # aborts the shell before the command runs.  So ask for bash here.
            system('bash -c ' + shlex.quote('set -eo pipefail && ' + cmd))
            out_dict['raw'] = job.fileStore.writeGlobalFile(raw_maf_path)
        
    return out_dict            

# HAL format 3: hal maf exports whole intervals on a job's --batchCores threads, in place of the chunks
# and GNU parallel of hal2maf + taffy norm (its output is the same for any number of threads).  The
# numbers below are from windows of 0.5 to 5 Mb of evolver, apes (15 genomes, ancestors included), ten
# mammals (23) and fish (57), at 3 threads, the times on a busy machine (give or take a third).  Beyond
# that they are guesses, but for memory: no other alignment of hundreds of genomes has been measured.
# Core-seconds per reference Mb per genome of the alignment: from 0.006 (a fish that little aligns to) to
# 0.27 (raw, compressed, on evolver).  Few came over this, and cactus_walltime() allows for more
HAL3_MAF_CORE_SECS_PER_MB_PER_GENOME = 0.2
# Memory: --outType single takes the most, up to 1.1 GB for apes and 2.6 GB for ten mammals on 6 threads,
# and 6.2 GB on 8 threads for fish.  Each thread holds all that is aligned to 2 Mb of the reference (hal
# maf's --chunk), which nothing limits: each one after the first took 12 MB per genome for apes, 16 or 17
# for the mammals and 13 for fish.  It is 17 here for a genome with rows, and 7 for one that is only read, as
# those between the ones with rows are.  Of both, 3 are for any genome in the HAL, exported or not: a thread
# keeps open what it last read of up to 4 sequences of each (cursorCount in hal's hal3Walk.cpp), up to 1 GB,
# or from 409 genomes on 2.6 MB each.  All threads share the names and lengths of the sequences (80 to 230
# bytes each) of the genomes read.  Never less than what was asked for before this counted genomes, 1 GB a
# thread, which is the more up to 60 genomes.  All that is at least 1.6 times what those three took.  They
# have up to 57 genomes, ancestors included: for more this is an extrapolation.  The 10 MB for rows are set by
# copies of the same genomes, several times over, up to 1,191.  The least margin is 1.09, for 95 mammals (20 Mb
# of Mouse's chr19) on 4 threads, which took 8.5 GB: 8 MB for rows would not cover them on 6, which took 11.4
HAL3_MAF_MEMORY_BASE = 2 * 1024**3
HAL3_MAF_MEMORY_PER_SEQUENCE = 250
HAL3_MAF_MEMORY_PER_THREAD = 1024**3
HAL3_MAF_MEMORY_PER_THREAD_PER_GENOME = 3 * 1024**2
HAL3_MAF_MEMORY_PER_THREAD_PER_READ_GENOME = 4 * 1024**2
HAL3_MAF_MEMORY_PER_THREAD_PER_ROW_GENOME = 10 * 1024**2
# hal maf --singleCopy (outType single) chains each genome's pieces against the reference to pick
# its copy: up to 2.8 times the CPU of the same export without it (1.4 in the middle)
HAL3_MAF_SINGLE_COPY_COST = 1.8
# and it does so for whole stretches of 500 kb, from the start of each reference sequence (COPY_TILE in
# hal's hal3MafExport.cpp): for each that an interval touches, however little of it.  That took 1.5 ms per
# stretch per genome on apes and 8 to 11 on ten mammals and fish, and up to 18 on a busy machine.  The
# above has it for what is in the intervals
HAL3_MAF_SINGLE_COPY_STRETCH = 500000
HAL3_MAF_SINGLE_COPY_SECS_PER_STRETCH_PER_GENOME = 0.016
# But --quickCopies does so only for the genomes that a look at an interval, if shorter than 75 kb, does
# not settle: the fewer the shorter it is.  An interval of 1 kb took 0.06 to 0.5 of the time of a stretch
# (least on ten mammals, most in human chrY and chr9, where 16 ms is ten times what a stretch takes), one
# of 10 kb 0.5 to 0.8 and one of 40 kb all of it.  So allow for this many bases more than an interval has,
# out of so many: 0.25 for 1 kb, 0.8 for 10 kb, and all from 13 kb
HAL3_MAF_QUICK_COPIES_EXTRA = 3000
HAL3_MAF_QUICK_COPIES_WHOLE = 16000
# And hal maf does not look where that would be the slower, on a sequence less than so many times as long as
# what it would look at: the interval and 1 kb on either side (COPY_LOOKS, COPY_MARGIN in hal3MafExport.cpp)
HAL3_MAF_QUICK_COPIES_LOOKS = 8
HAL3_MAF_QUICK_COPIES_MARGINS = 2000
# Bytes of output per reference base per genome that has rows, for the job's disk (the size of the HAL
# says nothing of it): just over the most measured, 2.87, 0.56, 3.60 and 0.53, all on evolver (raw for
# MAF, norm for TAF).  Most are half of that or less.  Not made any safer, as Toil refuses to run a job
# that asks for more disk than there is, but only warns of one that uses more than it asked for
HAL3_MAF_BYTES_PER_BASE_PER_GENOME = {'.maf': 3, '.maf.gz': 0.6, '.taf': 4, '.taf.gz': 0.6}

def hal3_batches(intervals, batch_count):
    """ the intervals, in order, in at most batch_count runs of about as many bases each.  hal maf
    exports each interval by itself, so the batches' MAFs one after the other hold the blocks of
    one export of them all.  A run is only cut between intervals: an interval is never split,
    which would lose the insertions at the cut (--singleCopy would choose the same copies) """
    batch_count = max(1, min(batch_count or 1, len(intervals)))
    target = sum(end - start for _, start, end in intervals) / batch_count
    batches, size = [[]], 0
    for interval in intervals:
        length = interval[2] - interval[1]
        if batches[-1] and len(batches) < batch_count and size + length / 2 > target * len(batches):
            batches.append([])
        batches[-1].append(interval)
        size += length
    return batches

def hal3_maf_ext(options, as_maf=False):
    """ extension of what hal maf writes: the output's, or .maf[.gz] for a batch to be merged """
    gz = '.gz' if options.outputMAF.endswith('.gz') else ''
    return ('.maf' if as_maf or options.outputMAF.endswith(('.maf', '.maf.gz')) else '.taf') + gz

def hal3_maf_output_bytes(intervals, n_row_genomes, options, as_maf=False):
    """ estimated size of one output type of these intervals """
    ref_bases = sum(end - start for _, start, end in intervals)
    return 2**20 + math.ceil(HAL3_MAF_BYTES_PER_BASE_PER_GENOME[hal3_maf_ext(options, as_maf)] * ref_bases * n_row_genomes)

def hal3_maf_memory(n_row_genomes, n_read_genomes, n_genomes, n_sequences, options):
    """ estimated bytes of memory for one hal3_maf, by the genomes with rows, those that hal maf reads, those
    in the HAL, and the sequences of those that it reads """
    per_thread = max(HAL3_MAF_MEMORY_PER_THREAD,
                     HAL3_MAF_MEMORY_PER_THREAD_PER_GENOME * n_genomes +
                     HAL3_MAF_MEMORY_PER_THREAD_PER_READ_GENOME * n_read_genomes +
                     HAL3_MAF_MEMORY_PER_THREAD_PER_ROW_GENOME * n_row_genomes)
    return (HAL3_MAF_MEMORY_BASE + HAL3_MAF_MEMORY_PER_SEQUENCE * n_sequences +
            per_thread * max(1, options.batchCores or 1))

def hal3_check_options(options, log=None):
    """ the options a HAL format 3 export cannot honour (hal maf has no equivalent): refuse them;
    and, given a log to say it in, warn that those it has no use for (it does not chunk) are ignored """
    for opt, name in [(options.fractionSharedRows is not None, '--fractionSharedRows'),
                      (options.filterGapCausingDupes, '--filterGapCausingDupes')]:
        if opt:
            raise RuntimeError('{} is not supported on a HAL format 3 alignment, which is exported by hal maf '
                               '(it has no equivalent)'.format(name))
    if options.maximumBlockLengthToMerge == 0:
        # taffy norm -m 0 merges nothing, but hal maf --minBlockLen 0 is its default, no lower limit
        raise RuntimeError('--maximumBlockLengthToMerge 0 is not supported on a HAL format 3 alignment, where it would '
                           'merge blocks of any length: use --outType raw for blocks that are not merged')
    if 'consensus' in options.outType:
        raise RuntimeError('--outType consensus is not supported on a HAL format 3 alignment: use single, single-ref '
                           'or norm')
    # --batchParallel* are set to --batchCores by main() when not given
    ignored = [name for opt, name in [(options.batchSize, '--batchSize'),
                                      (options.batchParallelHal2maf not in (None, options.batchCores), '--batchParallelHal2maf'),
                                      (options.batchParallelTaf not in (None, options.batchCores), '--batchParallelTaf'),
                                      (options.chunkSize != 100000, '--chunkSize')] if opt]
    if log and ignored:
        log.warning('Ignoring {} on a HAL format 3 alignment: hal maf exports whole reference sequences (or the '
                    'intervals given) on --batchCores threads, in --batchCount jobs per output type'.format(', '.join(ignored)))

def hal3_single_copy_stretches(intervals, ref_sequence_lengths, n_cores, only_orthologs=False):
    """ how many stretches of HAL3_MAF_SINGLE_COPY_STRETCH bases to allow hal maf --singleCopy --quickCopies
    for, besides the intervals: all of each that they touch (the last of a sequence ends with it) or, if they
    are few and short and their sequence is not, a share of it, less what is in them.  One core works a
    stretch out, and others that come to intervals in it meanwhile wait for it, so it can take the time of
    all the cores.  hal maf keeps the last ones for the intervals to come, and these are in order
    (order_intervals): each is worked out once """
    stretches = {}      # by (sequence, number): its bases, the sum of its intervals' shares, their bases in it
    for seq, start, end in intervals:
        if start >= end:
            continue
        # with --onlyOrthologs a look settles fewer: 1 kb took half the time of a stretch or more
        share = min(1, (end - start + HAL3_MAF_QUICK_COPIES_EXTRA) / HAL3_MAF_QUICK_COPIES_WHOLE)
        if only_orthologs or (ref_sequence_lengths[seq] <
                              HAL3_MAF_QUICK_COPIES_LOOKS * (end - start + HAL3_MAF_QUICK_COPIES_MARGINS)):
            share = 1
        for i in range(start // HAL3_MAF_SINGLE_COPY_STRETCH, (end - 1) // HAL3_MAF_SINGLE_COPY_STRETCH + 1):
            stretch_start = i * HAL3_MAF_SINGLE_COPY_STRETCH
            stretch_end = min(stretch_start + HAL3_MAF_SINGLE_COPY_STRETCH, ref_sequence_lengths[seq])
            _, shares, inside = stretches.get((seq, i), (0, 0, 0))
            stretches[(seq, i)] = (stretch_end - stretch_start, shares + share,
                                   inside + min(end, stretch_end) - max(start, stretch_start))
    return sum(max(0, size * min(shares, n_cores) - inside)
               for size, shares, inside in stretches.values()) / HAL3_MAF_SINGLE_COPY_STRETCH

def hal3_maf_walltime(intervals, genome_list, options, out_type, ref_sequence_lengths):
    """ estimated seconds for hal3_maf: one hal maf run, of one output type, spread over the job's
    cores (nothing runs after it) """
    n_cores = max(1, options.batchCores or 1)
    n_genomes = max(1, len(genome_list))
    ref_mb = sum(end - start for _, start, end in intervals) / 1e6
    core_secs = HAL3_MAF_CORE_SECS_PER_MB_PER_GENOME * ref_mb * n_genomes
    if out_type == 'single':
        core_secs = (core_secs * HAL3_MAF_SINGLE_COPY_COST +
                     HAL3_MAF_SINGLE_COPY_SECS_PER_STRETCH_PER_GENOME * n_genomes *
                     hal3_single_copy_stretches(intervals, ref_sequence_lengths, n_cores, options.onlyOrthologs))
    return core_secs / n_cores

def hal3_maf(job, hal_id, intervals, genome_list, options, config, out_type, as_maf=False):
    """ HAL format 3: make one output type of these intervals with hal maf, on the job's cores.
    raw is hal maf --joinGap 0 --breakFrac 0 (hal2maf's columns and block cuts); norm is hal maf's
    own joining (taffy norm's, with --maximumGapLength as --joinGap and
    --maximumBlockLengthToMerge as --minBlockLen); single-ref is norm with --refSingleCopy; single
    is norm with --singleCopy, which keeps one copy of each genome, the one most syntenic with the
    reference, in place of the HDF5 path's mafDuplicateFilter.  Its output must not be normalized
    again: taffy norm would merge its blocks and put a genome in a block twice.  consensus is
    refused by hal3_check_options.  hal maf writes TAF and BGZF itself """
    work_dir = job.fileStore.getLocalTempDir()
    hal_path = os.path.join(work_dir, os.path.basename(options.halFile.replace(' ', '.')))
    RealtimeLogger.info("Reading HAL file from job store to {}".format(hal_path))
    job.fileStore.readGlobalFile(hal_id, hal_path)
    bed_path = os.path.join(work_dir, 'ranges.bed')
    with open(bed_path, 'w') as bed_file:
        for seq, start, end in intervals:
            bed_file.write('{}\t{}\t{}\n'.format(seq, start, end))
    out_path = os.path.join(work_dir, 'out.{}{}'.format(out_type, hal3_maf_ext(options, as_maf)))

    hal_maf = ['hal', 'maf', hal_path, out_path, '--refGenome', options.refGenome, '--refTargets', bed_path,
               '--threads', str(int(job.cores))]
    if options.rootGenome:
        hal_maf += ['--rootGenome', options.rootGenome]
    if options.targetGenomes:
        hal_maf += ['--targetGenomes', options.targetGenomes]
    if options.onlyOrthologs:
        hal_maf += ['--onlyOrthologs']
    if options.noAncestors:
        hal_maf += ['--noAncestors']
    # the minigraph genome is left out of the blocks rather than deleted from them afterwards
    graph_event = getOptionalAttrib(findRequiredNode(config.xmlRoot, "graphmap"), "assemblyName", default="_MINIGRAPH_")
    if graph_event in genome_list:
        hal_maf += ['--excludeGenomes', graph_event]
    if out_type == 'raw':
        # a block is cut wherever a row breaks, as hal2maf cuts them: otherwise a genome whose
        # row breaks at an insertion gets a second row in the block, which the
        # mafDuplicateFilter -k that cactus-phast and cactus-maf2bigmaf run would drop
        hal_maf += ['--joinGap', '0', '--breakFrac', '0']
    else:
        if options.maximumGapLength is not None:
            hal_maf += ['--joinGap', str(options.maximumGapLength)]
        if options.maximumBlockLengthToMerge is not None:
            hal_maf += ['--minBlockLen', str(options.maximumBlockLengthToMerge)]
        # --quickCopies saves working out whole stretches of 500 kb for short intervals.  It is safe to pass: a
        # genome's copy is taken without that only where hal can tell from what is near that it would be the
        # same, and were that ever wrong, the output would have a run of fewer than 10 reference bases that the
        # whole export leaves out, never a different copy.  "Single copy" in hal's hal3MafExport.h defines both
        hal_maf += {'norm' : [], 'single-ref' : ['--refSingleCopy'], 'single' : ['--singleCopy', '--quickCopies']}[out_type]
    cactus_call(parameters=hal_maf, job_memory=job.memory)
    return job.fileStore.writeGlobalFile(out_path)

def hal3_export_all(job, out_dict, options, genome_list):
    """ HAL format 3: export each output as it is (no merge), with its index and coverage """
    export_job = None
    for out_type in options.outType:
        maf_id = out_dict[out_type]
        maf_size = maf_id.size
        output_name, output_ext = hal2maf_output_name(out_type, options)
        export_job = job.addChildJobFn(export_file, maf_id, output_name + output_ext,
                                       walltime=cactus_walltime(0, io_bytes=2 * maf_size))
        if options.index:
            index_job = job.addChildJobFn(taffy_index, maf_id, output_name + output_ext,
                                          disk=int(1.1 * maf_size),
                                          memory=cactus_clamp_memory(maf_size / 10),
                                          walltime=cactus_walltime(taffy_walltime_secs(maf_size), io_bytes=maf_size))
            index_job.addFollowOnJobFn(export_file, index_job.rv(), output_name + output_ext + '.tai',
                                       walltime=cactus_walltime(0, io_bytes=2 * TAFFY_SIDE_OUTPUT_FRACTION * maf_size))
        if options.coverage:
            coverage_job = job.addChildJobFn(taffy_coverage, maf_id, output_name + output_ext, genome_list, options,
                                             disk=int(1.1 * maf_size),
                                             memory=cactus_clamp_memory(maf_size / 10),
                                             walltime=cactus_walltime(taffy_walltime_secs(maf_size), io_bytes=maf_size))
            coverage_job.addFollowOnJobFn(export_file, coverage_job.rv(), output_name + output_ext + '.cov.tsv',
                                          walltime=cactus_walltime(0, io_bytes=2 * TAFFY_SIDE_OUTPUT_FRACTION * maf_size))
    return export_job.rv()

def hal2maf_output_name(out_type, options):
    """ the output path of an output type, as (name, extension): the given path, with the type
    before the extension when several are made (but never for norm) """
    output_name, output_ext = os.path.splitext(options.outputMAF)
    if output_ext == '.gz':
        output_name, output_ext = os.path.splitext(output_name)
        output_ext += '.gz'
    if out_type != 'norm' and len(options.outType) > 1:
        output_name += '.{}'.format(out_type)
    return output_name, output_ext

def hal2maf_merge_all(job, output_dicts, options, genome_list, format3=False):
    """ merge up the batches, where each one is a dictionary (HAL format 3 with one batch: it
    holds each output whole) """
    if format3 and len(output_dicts) == 1:
        # one batch: hal maf wrote each output whole, in its final format
        return hal3_export_all(job, output_dicts[0], options, genome_list)
    # several: their MAFs are joined as the HDF5 path's batches are, below
    for out_type in options.outType:
        maf_ids = [out_dict[out_type] for out_dict in output_dicts]
        maf_size = sum([maf_id.size for maf_id in maf_ids])
        # a cat of every chunk MAF, so it is pure I/O -- unless the output is TAF, which adds a
        # taffy view pass over the merged file
        merge_secs = taffy_walltime_secs(maf_size) if options.outputMAF.endswith(('.taf', '.taf.gz')) else 0
        merge_job = job.addChildJobFn(hal2maf_merge, maf_ids, options,
                                      disk=int(3 * maf_size),
                                      walltime=cactus_walltime(merge_secs, io_bytes=2 * maf_size))
        # we export ASAP
        output_name, output_ext = os.path.splitext(options.outputMAF)
        if output_ext == '.gz':
            output_name, output_ext = os.path.splitext(output_name)
            output_ext += '.gz'
        if out_type != 'norm' and len(options.outType) > 1:
            output_name += '.{}'.format(out_type)
        # the merged MAF is a promise, so it has no size here; it is a concatenation of the
        # chunk MAFs, so their total is the right stand-in (an upper bound once it is gzipped)
        export_job = merge_job.addFollowOnJobFn(export_file, merge_job.rv(), output_name + output_ext,
                                                walltime=cactus_walltime(0, io_bytes=2 * maf_size))
        merge_job.addFollowOnJobFn(clean_jobstore_files, file_ids=maf_ids, walltime=cactus_walltime())
        if options.index:
            index_job = merge_job.addFollowOnJobFn(taffy_index, merge_job.rv(), output_name + output_ext,
                                                   disk=int(1.1 * maf_size),
                                                   memory=cactus_clamp_memory(maf_size / 10),
                                                   walltime=cactus_walltime(taffy_walltime_secs(maf_size),
                                                                            io_bytes=maf_size))
            index_job.addFollowOnJobFn(export_file, index_job.rv(), output_name + output_ext + '.tai',
                                       walltime=cactus_walltime(0, io_bytes=2 * TAFFY_SIDE_OUTPUT_FRACTION * maf_size))
            
            
        if options.coverage:
            coverage_job = merge_job.addFollowOnJobFn(taffy_coverage, merge_job.rv(), output_name + output_ext,
                                                      genome_list, options,
                                                      disk=int(1.1 * maf_size),
                                                      memory=cactus_clamp_memory(maf_size / 10),
                                                      walltime=cactus_walltime(taffy_walltime_secs(maf_size),
                                                                               io_bytes=maf_size))
            coverage_job.addFollowOnJobFn(export_file, coverage_job.rv(), output_name + output_ext + '.cov.tsv',
                                          walltime=cactus_walltime(0, io_bytes=2 * TAFFY_SIDE_OUTPUT_FRACTION * maf_size))
            
    return export_job.rv()
        
def hal2maf_merge(job, maf_ids, options):
    """ just cat the results """
    work_dir = job.fileStore.getLocalTempDir()
    merged_path = os.path.join(work_dir, 'merged.' + os.path.basename(options.outputMAF)).replace('.taf', '.maf')
    in_paths = []
    for i, maf_id in enumerate(maf_ids):
        in_paths.append(job.fileStore.readGlobalFile(maf_id))
    catFiles(in_paths, merged_path)
    # todo: figure out why converting to taf at the chunk level doesn't work (result can't be parsed)
    if options.outputMAF.endswith('.taf') or options.outputMAF.endswith('.taf.gz'):
        taf_path = os.path.join(work_dir, os.path.basename(options.outputMAF))
        view_cmd = ['taffy', 'view', '-u', '-i', merged_path]
        if taf_path.endswith('.gz'):
            view_cmd += ['-c']
        cactus_call(parameters=view_cmd, outfile=taf_path)
        merged_path = taf_path
        
    return job.fileStore.writeGlobalFile(merged_path)

def taffy_index(job, maf_id, output_path):
    """ run taffy index """
    work_dir = job.fileStore.getLocalTempDir()
    maf_path = os.path.join(work_dir, os.path.basename(output_path))
    job.fileStore.readGlobalFile(maf_id, maf_path)
    
    cactus_call(parameters=['taffy', 'index', '-i', maf_path])

    return job.fileStore.writeGlobalFile(maf_path + '.tai')
    
def taffy_coverage(job, maf_id, output_path, genome_list, options):
    """ compute coverage with taffy coverage """
    work_dir = job.fileStore.getLocalTempDir()
    maf_path = os.path.join(work_dir, os.path.basename(output_path))
    job.fileStore.readGlobalFile(maf_id, maf_path)
    
    cmd = ['taffy', 'coverage', '-r', options.refGenome, '-g', ' '.join(genome_list)]
    if options.coverageSexChroms:
        for contig in options.coverageSexChroms:
            cmd += ['-s', '{}.{}'.format(options.refGenome, contig)]
    if options.coverageGapThresholds:
        for gap in options.coverageGapThresholds:
            cmd += ['-a', str(gap)]

    if maf_path.endswith('.maf') or maf_path.endswith('.maf.gz'):
        cmd = [['taffy', 'view', '-i', maf_path], cmd]
    else:
        cmd += ['-i', maf_path]

    tsv_path = maf_path + '.cov.tsv'
    cactus_call(parameters=cmd, outfile=tsv_path)

    return job.fileStore.writeGlobalFile(tsv_path)
