#!/usr/bin/env python3

"""
This is a script to convert a MAF (from cactus-hal2maf) to BigMaf
"""

import os, sys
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
from cactus.shared.common import hal_stats_command, is_hal_format3
from cactus.shared.common import getOptionalAttrib, findRequiredNode
from cactus.shared.common import cactus_clamp_memory
from cactus.shared.version import cactus_commit
from toil.job import Job
from toil.common import Toil
from toil.statsAndLogging import logger
from toil.statsAndLogging import set_logging_from_options
from toil.realtimeLogger import RealtimeLogger
from cactus.shared.common import cactus_cpu_count
from cactus.maf.cactus_hal2maf import get_sed_rename_scripts
from cactus.maf.maf_chunk import write_split_rows_check, judge_split_rows
from toil.lib.humanize import bytes2human
from sonLib.bioio import getTempDirectory

def main():
    parser = Job.Runner.getDefaultArgumentParser()
    add_cactus_toil_options(parser)

    parser.add_argument("mafFile", help = "MAF file to convert to BigMaf (can be gzipped). For a HAL format 3 alignment, make it with cactus-hal2maf --outType single (or raw): only one row per genome is kept in each block, and a MAF that would lose more than 0.1%% of its aligned bases by that, as most norm MAFs (the default) would, is refused")
    parser.add_argument("outFile", help = "Output bigMaf file (.bb)")
    parser.add_argument("--refGenome", help = "reference genome to get chrom sizes from", required=True)

    
    parser.add_argument("--halFile", help = "HAL file to use to get chrom sizes from. Will also be used to work around dots in genome names", required=True)
    parser.add_argument("--maxRefNFrac",
                        help="Filter out MAF blocks whose reference (first) line has a greater fraction of Ns than the given amount. Should be between 0.0 (filter everything) and 1.0 (filter nothing). [default=0.95]",
                        type=float,
                        default=0.95)
    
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

    if not options.outFile.endswith('.bb'):
        raise RuntimeError('output file path must end with .bb')
    
    # Mess with some toil options to create useful defaults.
    cactus_override_toil_options(options)

    logger.info('Cactus Command: {}'.format(' '.join(sys.argv)))
    logger.info('Cactus Commit: {}'.format(cactus_commit))
    start_time = timeit.default_timer()

    with Toil(options) as toil:
        importSingularityImage(options)
        #Run the workflow
        if options.restart:
            bigmaf_id_dict = toil.restart()
        else:
            #load cactus config
            configNode = ET.parse(options.configFile).getroot()
            config = ConfigWrapper(configNode)
            config.substituteAllPredefinedConstantsWithLiterals(options)
            
            maf_id = toil.importFile(options.mafFile)
            hal_id = None
            if options.halFile:
                hal_id = toil.importFile(options.halFile)
                
            bigmaf_id_dict = toil.start(Job.wrapJobFn(maf2bigmaf_workflow, config, options, maf_id, hal_id, walltime=cactus_walltime()))

        #export the big maf
        out_bm_path = makeURL(options.outFile)
        logger.info("Exporting {}".format(out_bm_path))
        toil.exportFile(bigmaf_id_dict['bb'], out_bm_path)
        #export the big maf summary
        out_bms_path = makeURL(os.path.splitext(options.outFile)[0] + '.summary.bb')
        logger.info("Exporting {}".format(out_bms_path))
        toil.exportFile(bigmaf_id_dict['summary.bb'], out_bms_path)
        
    end_time = timeit.default_timer()
    run_time = end_time - start_time
    logger.info("cactus-maf2bigmaf has finished after {} seconds".format(run_time))


# How much bigger a MAF gets when it is unzipped.  Not measured directly, but it is what the
# disk model below has always implied: a gzipped MAF asks for 7x its own size of local disk to
# hold the compressed input plus the uncompressed stream.
MAF_GZIP_RATIO = 6

# Seconds per GB of *uncompressed* MAF for one run of the UCSC/mafTools chain
# (mafDuplicateFilter | mafFilter | mafToBigMaf | sort | bedToBigBed).  cactus-maf2bigmaf
# appears in none of the mined cluster logs, so this is anchored on the one measured sequential
# pass over a MAF of this kind -- taffy, at 200s per GB of *gzipped* MAF (see
# maf_chunk.TAFFY_SECS_PER_GB), which is ~35s per GB uncompressed -- and scaled up 3x for
# mafTools being slower per byte than taffy and for the external sort, which is a genuine extra
# pass over the whole file rather than another stage of the pipeline.  (cactus_call builds the
# mafTools stages as one shell pipeline, so they overlap rather than running end to end.)  The
# sort is the superlinear step: if these jobs start retrying, raise this rather than widening
# --walltimeFactor for the whole run.
MAF2BIGMAF_SECS_PER_UNCOMPRESSED_GB = 100

# hgLoadMafSummary is the heavier of the pair -- the job's own memory model says so, asking
# mem_mult 1.1 of the MAF against maf2bigmaf's maf_id.size/20.
MAF2BIGMAF_SUMMARY_SECS_PER_UNCOMPRESSED_GB = 130


def maf2bigmaf_workflow(job, config, options, maf_id, hal_id):
    root_job = Job(walltime=cactus_walltime())
    job.addChild(root_job)
    check_tools_job = root_job.addChildJobFn(maf2bigmaf_check_tools, walltime=cactus_walltime())
    genomes_list = None
    # halStats is a metadata read and takes seconds; on a HAL of any size this job is a HAL copy
    # and little else (same shape as hal2maf_ranges)
    chrom_sizes_job = check_tools_job.addFollowOnJobFn(maf2bigmaf_chrom_sizes, options, hal_id,
                                                       disk=hal_id.size,
                                                       walltime=cactus_walltime(300, io_bytes=hal_id.size))
    chrom_sizes_id = chrom_sizes_job.rv(0)
    genomes_list = chrom_sizes_job.rv(1)
    # on a HAL format 3 alignment, both jobs below refuse a MAF that mafDuplicateFilter would drop too
    # many split rows of, as cactus-hal2maf makes by default (see maf_chunk.SPLIT_ROWS_MAX_FRACTION)
    hal_format3 = chrom_sizes_job.rv(2)
    if options.mafFile.endswith('.gz'):
        disk_mult = 7
        mem_mult = 1.1
        gzip_ratio = MAF_GZIP_RATIO
    else:
        disk_mult = 3
        mem_mult = 0.3
        gzip_ratio = 1
    # the two jobs below stream the whole MAF through uncompressed, so that is the volume that
    # sets their runtime.  Not disk_mult, which is peak local disk -- input plus intermediates
    # plus output -- and so counts the same bytes several times over.
    uncompressed_gb = gzip_ratio * maf_id.size / 1e9
    bigmaf_job = chrom_sizes_job.addFollowOnJobFn(maf2bigmaf, maf_id, chrom_sizes_id, genomes_list, options, hal_format3,
                                                  disk=disk_mult * maf_id.size,
                                                  memory=cactus_clamp_memory(maf_id.size / 20),
                                                  walltime=cactus_walltime(MAF2BIGMAF_SECS_PER_UNCOMPRESSED_GB * uncompressed_gb,
                                                                           io_bytes=2 * maf_id.size))
    bigmaf_summary_job = chrom_sizes_job.addFollowOnJobFn(maf2bigmaf_summary, maf_id, chrom_sizes_id, genomes_list, options, hal_format3,
                                                          disk=disk_mult * maf_id.size,
                                                          memory=cactus_clamp_memory(maf_id.size * mem_mult),
                                                          walltime=cactus_walltime(MAF2BIGMAF_SUMMARY_SECS_PER_UNCOMPRESSED_GB * uncompressed_gb,
                                                                                   io_bytes=2 * maf_id.size))
    
    return { 'bb' : bigmaf_job.rv(),  'summary.bb' : bigmaf_summary_job.rv() }

def maf2bigmaf_check_tools(job):
    """ make sure we have the required ucsc commands available on the PATH"""
    for tool in ['mafToBigMaf', 'bedToBigBed', 'hgLoadMafSummary']:
        try:
            cactus_call(parameters=[tool])
        except Exception as e:
            # hacky way to see if the usage info came out of running the command with no arguments
            if "usage:" in str(e):
                continue
        raise RuntimeError('Required tool, {}, not found in PATH. Please download it with wget -q https://hgdownload.soe.ucsc.edu/admin/exe/linux.x86_64/{}'.format(tool, tool))

def maf2bigmaf_chrom_sizes(job, options, hal_id):
    """ get chromsizes from hal, also get a unique token to map underscores and dots to"""
    assert options.refGenome
    
    work_dir = job.fileStore.getLocalTempDir()
    hal_path = os.path.join(work_dir, os.path.basename(options.halFile.replace(' ', '.')))
    RealtimeLogger.info("Reading HAL file from job store to {}".format(hal_path))    
    job.fileStore.readGlobalFile(hal_id, hal_path)
    RealtimeLogger.info("Computing chromosome sizes")

    chrom_sizes = os.path.join(work_dir, options.refGenome + '.chrom_sizes')
    # halStats, or hal stats for HAL format 3
    stats = hal_stats_command(hal_path)
    cactus_call(parameters=stats + [hal_path, '--chromSizes', options.refGenome],
                outfile = chrom_sizes)

    genomes = set(cactus_call(parameters=stats + ['--genomes', hal_path], check_output=True).split())
    
    return job.fileStore.writeGlobalFile(chrom_sizes), genomes, is_hal_format3(hal_path)

# https://genome.ucsc.edu/goldenPath/help/examples/bigMaf.as
bigMaf_as = \
'''table bedMaf
"Bed3 with MAF block"
    (
    string chrom;      "Reference sequence chromosome or scaffold"
    uint   chromStart; "Start position in chromosome"
    uint   chromEnd;   "End position in chromosome"
    lstring mafBlock;   "MAF block"
    )
'''

# https://genome.ucsc.edu/goldenPath/help/examples/mafSummary.as
mafSummary_as = \
'''table mafSummary
"Positions and scores for alignment blocks"
    (
    string chrom;      "Reference sequence chromosome or scaffold"
    uint   chromStart; "Start position in chromosome"
    uint   chromEnd;   "End position in chromosome"
    string src;        "Sequence name or database of alignment"
    float  score;      "Floating point score."
    char[1] leftStatus;  "Gap/break annotation for preceding block"
    char[1] rightStatus; "Gap/break annotation for following block"
    )
'''

def maf2bigmaf(job, maf_id, chrom_sizes_id, genomes_list, options, check_split_rows=False):
    """ do the conversion from https://genome.ucsc.edu/goldenPath/help/bigMaf.html to
    make the BigMaf bigbed file. This takes a lot of disk since it requires making
    an uncompressed BED file intermediary"""
    work_dir = job.fileStore.getLocalTempDir()
    maf_path = os.path.join(work_dir, os.path.basename(options.mafFile.replace(' ', '.')))    
    RealtimeLogger.info("Reading MAF file from job store to {}".format(maf_path))
    job.fileStore.readGlobalFile(maf_id, maf_path, mutable=True)    
    chrom_sizes_path = os.path.join(work_dir, options.refGenome + '.chrom_sizes')    
    job.fileStore.readGlobalFile(chrom_sizes_id, chrom_sizes_path)
    bigmaf_path = os.path.join(work_dir, os.path.basename(options.outFile))
                               
    # make the bigMaf.as file
    bigmaf_as_path = os.path.join(work_dir, 'bigMaf.as')
    assert(maf_path != bigmaf_as_path)
    with open(bigmaf_as_path, 'w') as as_file:
        as_file.write(bigMaf_as)
        
    # make the sed scripts to handle non-alphanumeric characters: mafDuplicateFilter takes a name up to
    # its first dot for the genome, so would keep one row for GCA_1.1 and GCA_1.2 together
    sed_scripts = get_sed_rename_scripts(work_dir, genomes_list)

    cat_cmd = ['gzip', '-dc'] if maf_path.endswith('.gz') else ['cat']

    # make the bigmaf bed file
    bigmaf_bed_path = os.path.join(work_dir, 'bigMaf.bed')
    bigmaf_cmd = [cat_cmd + [maf_path]]
    if sed_scripts:
        bigmaf_cmd.append(['sed', '-f', sed_scripts[0]])
    if check_split_rows:
        bigmaf_cmd.append(write_split_rows_check(work_dir))
    bigmaf_cmd.append(['mafDuplicateFilter', '-km', '-'])
    if options.maxRefNFrac:
        bigmaf_cmd.append(['mafFilter', '-m',  '-', '-N',  str(options.maxRefNFrac)])
    # get rid of single-row (ie ref-only) blcks while we're filtering
    bigmaf_cmd.append(['mafFilter',  '-m',  '-',  '-l',  '2'])    
    if sed_scripts:
        bigmaf_cmd.append(['sed', '-f', sed_scripts[1]])
    bigmaf_cmd += [['mafToBigMaf', options.refGenome, 'stdin', 'stdout'],
                   ['sort', '-k1,1', '-k2,2n']]
    try:
        cactus_call(parameters=bigmaf_cmd, outfile=bigmaf_bed_path)
    finally:
        if check_split_rows:
            judge_split_rows(work_dir, 'cactus-maf2bigmaf', sed_scripts[2] if sed_scripts else None)

    # convert it to bigbed (can't pipe!)
    cactus_call(parameters=['bedToBigBed', '-type=bed3+1', '-as={}'.format(bigmaf_as_path),
                            '-tab', bigmaf_bed_path, chrom_sizes_path, bigmaf_path])
    
    return job.fileStore.writeGlobalFile(bigmaf_path)

def maf2bigmaf_summary(job, maf_id, chrom_sizes_id, genomes_list, options, check_split_rows=False):
    """ do the conversion from https://genome.ucsc.edu/goldenPath/help/bigMaf.html to 
    make the BigMafSummary BigBed """
    work_dir = job.fileStore.getLocalTempDir()
    maf_path = os.path.join(work_dir, os.path.basename(options.mafFile.replace(' ', '.')))    
    RealtimeLogger.info("Reading MAF file from job store to {}".format(maf_path))
    job.fileStore.readGlobalFile(maf_id, maf_path)    
    chrom_sizes_path = os.path.join(work_dir, options.refGenome + '.chrom_sizes')    
    job.fileStore.readGlobalFile(chrom_sizes_id, chrom_sizes_path)
    bigmaf_path = os.path.join(work_dir, os.path.basename(options.outFile))
    summary_path = os.path.splitext(bigmaf_path)[0] + '.summary.bb'
                                       
    # make the mafSummary.as file
    mafsummary_as_path = os.path.join(work_dir, 'mafSummary.as')
    assert(maf_path != mafsummary_as_path)
    with open(mafsummary_as_path, 'w') as as_file:
        as_file.write(mafSummary_as)

    # make the sed scripts to handle non-alphanumeric characters
    sed_scripts = get_sed_rename_scripts(work_dir, genomes_list, out_bed=True)

    cat_cmd = ['gzip', '-dc'] if maf_path.endswith('.gz') else ['cat']

    # make the bigmaf summary file
    ref_name = options.refGenome
    summary_bed_path = os.path.join(work_dir, 'summary.bed')
    summary_cmd = [cat_cmd + [maf_path]]
    if sed_scripts:
        summary_cmd += [['sed', '-f', sed_scripts[0]]]
        if options.refGenome in sed_scripts[2]:
            ref_name = sed_scripts[2][options.refGenome]
    if check_split_rows:
        summary_cmd.append(write_split_rows_check(work_dir))
    summary_cmd += [['mafDuplicateFilter', '-km', '-'],
                    ['hgLoadMafSummary', '-minSeqSize=1', '-test', ref_name, 'bigMafSummary', 'stdin']]
    try:
        cactus_call(parameters=summary_cmd)
    finally:
        if check_split_rows:
            judge_split_rows(work_dir, 'cactus-maf2bigmaf', sed_scripts[2] if sed_scripts else None)
    sort_cmd = [['cut', '-f2-', 'bigMafSummary.tab']]                
    if sed_scripts:
        sort_cmd += [['sed', '-f', sed_scripts[1]]]
    sort_cmd += [['sort', '-k1,1', '-k2,2n']]
    cactus_call(parameters=sort_cmd, outfile=summary_bed_path)    

    # convert it to bigbed (can't pipe!)
    cactus_call(parameters=['bedToBigBed', '-type=bed3+4', '-as={}'.format(mafsummary_as_path),
                            '-tab', summary_bed_path, chrom_sizes_path, summary_path])

    return job.fileStore.writeGlobalFile(summary_path)
