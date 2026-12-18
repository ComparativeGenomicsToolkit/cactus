#!/usr/bin/env python3

#Released under the MIT license, see LICENSE.txt

"""Run the multiple alignment on pairwise alignment input (ie cactus_setup_phase and beyond)

"""
import os
import sys
from argparse import ArgumentParser, SUPPRESS
import xml.etree.ElementTree as ET
import copy
import timeit
import time
import multiprocessing
from operator import itemgetter

from cactus.shared.common import setupBinaries, importSingularityImage, cactus_walltime
from cactus.pipeline.cactus_workflow import cactus_cons_with_resources
from cactus.progressive.progressive_decomposition import compute_outgroups, parse_seqfile, get_subtree, get_spanning_subtree, get_event_set, get_alignment_trees, get_cons_genome_order
from cactus.progressive.cactus_progressive import export_hal
from cactus.paf.local_alignment import prepare_cons_inputs
from cactus.shared.common import makeURL, catFiles, resolve_pangenome_name
from cactus.shared.common import RAW_VG_SUFFIX
from cactus.shared.common import enableDumpStack
from cactus.shared.common import cactus_override_toil_options, add_cactus_toil_options
from cactus.shared.common import findRequiredNode
from cactus.shared.common import getOptionalAttrib
from cactus.shared.common import cactus_call
from cactus.shared.common import write_s3, has_s3, get_aws_region, unzip_gzs, unzip_gz
from cactus.shared.common import cactusRootPath
from cactus.shared.common import cactus_clamp_memory
from cactus.shared.common import unzip_gz_walltime
from cactus.pipeline.cactus_workflow import cons_core_scale
from cactus.shared.common import clean_jobstore_files
from cactus.shared.version import cactus_commit
from cactus.shared.configWrapper import ConfigWrapper
from cactus.refmap.cactus_graphmap import filter_paf, filter_paf_end_pins, filter_paf_needs_sequences
from cactus.refmap.cactus_minigraph import check_sample_names
from cactus.preprocessor.checkUniqueHeaders import sanitize_fasta_headers
from cactus.paf.last_scoring import parse_train_file, apply_scores_to_config

from toil.job import Job
from toil.common import Toil
from toil.statsAndLogging import logger
from toil.statsAndLogging import set_logging_from_options
from cactus.shared.common import cactus_cpu_count
from cactus.progressive.cactus_prepare import human2bytesN

from sonLib.bioio import getTempDirectory, getTempFile

# How much bigger a PAF gets when it is unzipped.  Measured over the 576 VGP 577-way
# alignments, whose gzipped PAFs decompress to about three times their compressed size.
PAF_GZIP_RATIO = 3

# align_toil hosts a whole nested cactus-align on one node.  The size term borrows the
# <consolidated> runtime fit's exponent and raises its coefficient for the HAL export and
# optional hal2vg the nested run also pays for; the startup term is nested-Toil startup alone.
ALIGN_TOIL_STARTUP_SECS = 600
ALIGN_TOIL_SECS_PER_GB = 8000
ALIGN_TOIL_EXPONENT = 0.78

# The pangenome PAF filter, in seconds per GB of PAF.  Two sequential passes over every line.
# The python filter loop in filter_paf() runs no subprocess and so is timed in no log; at ~150
# bytes a line and a split()/int()/float() per line it does ~20 MiB/s, i.e. ~48 s/GB.  The
# optional `gaffilter` overlap pass on top of it measures 45 s/GB across the 52 HPRC v2.0 and
# v2.1 chromosomes (1.46 GB in 66.5 s at the median, 34.4 GB in 1475 s at the worst).
FILTER_PAF_SECS_PER_GB = 95

# hal2vg, in seconds per GB of HAL.  Across the 50 hal2vg jobs of two HPRC pangenomes (177 h
# over 1.1 TB of HAL) the cost per GB is flat: 566 s/GB in aggregate, and the slowest run --
# 8.5 h -- was at most 830 s/GB against the largest HAL in either run, 36.7 GB.  600 puts the
# largest of them at 1.8x what it took.  HAL sizes here are recovered from each job's disk
# request, which is exactly 3x the HAL; the memory request is not usable for this because
# cactus_clamp_memory bounds it, which flattens the small end and manufactures a superlinear
# trend that is not there.  The `vg view -g | gzip` that --outGFA adds ran in none of the
# logged runs, so cactus_walltime()'s factor is what covers it.
HAL2VG_SECS_PER_GB = 600

# hal2vg on HAL format 3: the threads it plans the blocks whose members disagree on (--threads;
# HAL's own API is read on one thread, so on HDF5 it runs on one), at most the consolidated
# jobs' cores.  The rest of hal2vg, building the graph, is serial: on the HPRC v2.1 (oct9)
# alignments, chr21 took 846 s on one thread and 698 s on 8, chr1 4,416 s and 3,512 s.
HAL2VG_FORMAT3_CORES = 8

# hal2vg's memory, as a multiple of the HAL's size: see export_vg
HAL2VG_MEMORY_FACTOR = 10
HAL2VG_FORMAT3_MEMORY_FACTOR = 6
HAL2VG_LEGACY_MEMORY_FACTOR = 30

def main():
    parser = Job.Runner.getDefaultArgumentParser()
    add_cactus_toil_options(parser)

    parser.add_argument("seqFile", help = "Seq file (or chromfile with --batch)")
    parser.add_argument("pafFile", nargs='?', default='', type=str, help = "Pairiwse aliginments (from cactus-blast, cactus-refmap or cactus-graphmap)")
    parser.add_argument("outHal", type=str, help = "Output HAL file (or directory in --batch mode)")
    parser.add_argument("--pathOverrides", nargs="*", help="paths (multiple allowd) to override from seqFile")
    parser.add_argument("--pathOverrideNames", nargs="*", help="names (must be same number as --paths) of path overrides")

    #Pangenome Options
    parser.add_argument("--pangenome", action="store_true",
                        help="Activate pangenome mode (suitable for star trees of closely related samples) by overriding several configuration settings."
                        " The overridden configuration will be saved in <outHal>.pg-conf.xml")

    parser.add_argument("--collapse", help = "Incorporate minimap2 self-alignments.", action='store_true', default=False)
    parser.add_argument("--minIdentity", type=float, help = "Ignore PAF lines with identity (column 10/11) < this (overrides minIdentity in <graphmap> in config)")
    parser.add_argument("--pinEnds", action="store_true", default=False,
                        help="Pin the contig ends that are exact copies of an end of a reference contig to it, so that their paths begin (or end) "
                        "on the same nodes as the reference's.  The pinned contigs also keep their mapping blocks under minGAFBlockLength.  "
                        "For input that was cut at shared anchors, to be aligned piece by piece and put back together: give --pinEnds to "
                        "cactus-graphmap and cactus-graphmap-split too (sets endPins in <graphmap> in config)")
    parser.add_argument("--scoresFile", type=str,
                        help = "File containing scoring parameters (a .train file, as made by cactus-minigraph by default, or from last-train)")
    parser.add_argument("--scoresFromChromfile", action="store_true", default=False,
                        help = "Load scoring parameters from the 4th column of chromfile (as made by cactus-minigraph --batch)")
    
    parser.add_argument("--singleCopySpecies", type=str,
                        help="Filter out all self-alignments in given species")
    parser.add_argument("--barMaskFilter", type=int, default=None,
                        help="BAR's POA aligner will ignore softmasked regions greater than this length. (overrides the mask-filter attribute of whichever base aligner is selected)")
    parser.add_argument("--pafMaskFilter", type=int, default=None,
                        help="softmasked (query) regions greather than this length will be removed from the input PAF before it is processed")
    # note: when changing this, make sure to keep version in cactus-pangenome consistent
    parser.add_argument("--maxLen", type=int, default=None,
                        help="Only align up to this many bases (overrides <bar bandingLimit> and <caf maxRecoverableChainLength> in configuration) [default=10000 with --pangenome]")
    parser.add_argument("--outVG", action="store_true", help = "export pangenome graph in VG (.vg) in addition to HAL")
    parser.add_argument("--outGFA", action="store_true", help = "export pangenome grpah in GFA (.gfa.gz) in addition to HAL")
    parser.add_argument("--batch", action="store_true", help = "Launch batch of alignments.  Input seqfile is expected to be chromfile as generated by cactus-graphmap-slit. IMPORTANT: paffile argument should bot be specified when using this option")    
    parser.add_argument("--reference", nargs='+', type=str, help = "Ensure that given genome is acyclic by deleting all paralogy edges in postprocessing, also do not mask its PAF mappings. If more than one specified, then only first is acyclic, but all will end up as reference-sense in the output vg (if --outVG specified)")
    
    #Progressive Cactus Options
    parser.add_argument("--configFile", dest="configFile",
                        help="Specify cactus configuration file",
                        default=os.path.join(cactusRootPath(), "cactus_progressive_config.xml"))
    parser.add_argument("--root", dest="root", help="Name of ancestral node (which"
                        " must appear in NEWICK tree in <seqfile>) to use as a "
                        "root for the alignment.  Any genomes not below this node "
                        "in the tree may be used as outgroups but will never appear"
                        " in the output.  If no root is specifed then the root"
                        " of the tree is used. ", default=None)
    parser.add_argument("--includeRoot", action="store_true", help="Include the root's sequence in the alignment"
                        " (used only when running alignment update recipes)")
    parser.add_argument("--latest", dest="latest", action="store_true",
                        help="Use the latest version of the docker container "
                        "rather than pulling one matching this version of cactus")
    parser.add_argument("--containerImage", dest="containerImage", default=None,
                        help="Use the the specified pre-built containter image "
                        "rather than pulling one from quay.io")
    parser.add_argument("--binariesMode", choices=["docker", "local", "singularity"],
                        help="The way to run the Cactus binaries", default=None)
    parser.add_argument("--consCores", type=int, 
                        help="Number of cores for each cactus_consolidated job (defaults to all available / maxCores on single_machine)", default=None)
    parser.add_argument("--consMemory", type=human2bytesN,
                        help="Memory in bytes for each cactus_consolidated job (defaults to an estimate based on the input data size). "
                        "Standard suffixes like K, Ki, M, Mi, G or Gi are supported (default=bytes))", default=None)
    parser.add_argument("--consRetainPages", choices=['auto', '0', '1'], default=None,
                        help="Whether cactus_consolidated keeps the memory pages it frees, which is much faster but takes 2-3x the peak memory. "
                        "auto keeps them when the job can be given enough memory for it [default: retain_pages in <consolidated> in the config, auto]")
    parser.add_argument("--chromInfo",
                        help="Two-column file mapping genome (col 1) to comma-separated list of sex chromosomes. This information "
                        "will be used to guide outgroup selection so that, where possible, all chromosomes are present in"
                        " at least one outgroup.")
    parser.add_argument("--branchScale", type=float, default=1.0,
                        help="Scale branch lengths by this factor to adjust alignment sensitivity (e.g., 2.0 = treat branches as 2x longer, more sensitive).  Ancestral reconstruction uses the scaled lengths too")
    parser.add_argument("--hdf5Codec", choices=["deflate", "lz4", "zstd", "none"], default=None,
                        help="HDF5 compression codec for HAL output (overrides config XML, default=deflate)")
    # HAL format 3 is opted into in the config (<hal format="3">); this overrides it, for testing
    parser.add_argument("--halFormat", choices=["hdf5", "3"], default=None, help=SUPPRESS)
    parser.add_argument("--validate", action="store_true",
                        help="Fail if any sequence in the output HAL differs (other than in soft-masking) "
                        "from the sequence that was aligned. cactus-validate runs the same check "
                        "on an existing HAL")

    options = parser.parse_args()

    setupBinaries(options)
    set_logging_from_options(options)
    enableDumpStack()

    if (options.pathOverrides or options.pathOverrideNames):
        if not options.pathOverrides or not options.pathOverrideNames or \
           len(options.pathOverrideNames) != len(options.pathOverrides):
            raise RuntimeError('same number of values must be passed to --pathOverrides and --pathOverrideNames')

    # Todo: do we even need --consCores anymore?
    if options.maxCores is not None and options.maxCores < 2**20 and options.consCores is None:
        options.consCores = int(options.maxCores)
    
    # Try to juggle --maxCores and --consCores to give some reasonable defaults where possible
    if options.batchSystem.lower() in ['single_machine', 'singlemachine']:
        if options.maxCores is not None and options.maxCores < 2**20:
            if int(options.maxCores) <= 0:
                raise RuntimeError('Cactus requires --maxCores >= 1')
        if options.consCores is None:
            if options.maxCores is not None and options.maxCores < 2**20:
                options.consCores = int(options.maxCores)
            else:
                options.consCores = cactus_cpu_count()
        elif options.maxCores is not None and options.maxCores < 2**20 and options.consCores > int(options.maxCores):
            raise RuntimeError('--consCores must be <= --maxCores')
    else:
        if not options.consCores:
            raise RuntimeError('--consCores required for non single_machine batch systems')
    if options.maxCores is not None and options.maxCores < 2**20 and options.consCores > int(options.maxCores):
        raise RuntimeError('--consCores must be <= --maxCores')

    if options.pinEnds and not (options.pangenome and options.reference):
        raise RuntimeError('--pinEnds can only be used with --pangenome and --reference')
    if options.scoresFile and not options.pangenome:
        raise RuntimeError('--scoresFile is only currently supported with --pangenome')
    if options.scoresFromChromfile and (not options.pangenome or not options.batch or options.scoresFile):
        raise RuntimeError('--scoresFromChromfile can only be used with --batch --pangenome and without --scoresFile')
    
    options.buildHal = True
    options.buildFasta = True

    if options.outHal.startswith('s3://'):
        if not has_s3:
            raise RuntimeError("S3 support requires toil to be installed with [aws]")
        # write a little something to the bucket now to catch any glaring problems asap
        test_file = os.path.join(getTempDirectory(), 'check')
        with open(test_file, 'w') as test_o:
                test_o.write("\n")
        region = get_aws_region(options.jobStore) if options.jobStore.startswith('aws:') else None
        write_s3(test_file, options.outHal if options.outHal.endswith('.hal') else os.path.join(options.outHal, 'test'), region=region)
        options.checkpointInfo = (get_aws_region(options.jobStore), options.outHal)
    else:
        options.checkpointInfo = None

    if options.batch:
        # the output hal is a directory, make sure it's there
        if not os.path.isdir(options.outHal):
            os.makedirs(options.outHal)

    if options.batch and options.pafFile:
        raise RuntimeError("pafFile argument must *not* be specified when using --batch")
    if not options.batch and not options.pafFile:
        raise RuntimeError("pafFile argument must be specified when *not* using --batch")

    # Mess with some toil options to create useful defaults.
    cactus_override_toil_options(options)

    logger.info('Cactus Command: {}'.format(' '.join(sys.argv)))
    logger.info('Cactus Commit: {}'.format(cactus_commit))
    start_time = timeit.default_timer()
    with Toil(options) as toil:
        importSingularityImage(options)
        if options.restart:
            results_dict = toil.restart()
        else:
            align_jobs = make_batch_align_jobs(options, toil)
            results_dict = toil.start(Job.wrapJobFn(batch_align_jobs, align_jobs, walltime=cactus_walltime()))

        # when using s3 output urls, things get checkpointed as they're made so no reason to export
        # todo: make a more unified interface throughout cactus for this
        # (see toil-vg's outstore logic which, while not perfect, would be an improvement
        if not options.outHal.startswith('s3://'):
            if options.batch:
                for chrom, results in results_dict.items():
                    toil.exportFile(results[0], makeURL(os.path.join(options.outHal, '{}.hal'.format(chrom))))
                    if options.outVG:
                        toil.exportFile(results[1], makeURL(os.path.join(options.outHal, '{}{}.vg'.format(chrom, RAW_VG_SUFFIX))))
                    if options.outGFA:
                        toil.exportFile(results[2], makeURL(os.path.join(options.outHal, '{}.gfa.gz'.format(chrom))))                    
            else:
                assert len(results_dict) == 1 and None in results_dict
                halID, vgID, gfaID = results_dict[None][0], results_dict[None][1], results_dict[None][2]
                # export the hal
                toil.exportFile(halID, makeURL(options.outHal))
                # export the vg
                if options.outVG:
                    toil.exportFile(vgID, makeURL(os.path.splitext(options.outHal)[0] + '.vg'))
                if options.outGFA:
                    toil.exportFile(gfaID, makeURL(os.path.splitext(options.outHal)[0] + '.gfa.gz'))
                                
    end_time = timeit.default_timer()
    run_time = end_time - start_time
    logger.info("cactus-align has finished after {} seconds".format(run_time))
    
def batch_align_jobs(job, jobs_dict):
    """ todo: clean this up """
    rv_dict = {}
    for chrom, chrom_job in jobs_dict.items():
        rv_dict[chrom] = job.addChild(chrom_job).rv()
    return rv_dict

def make_batch_align_jobs(options, toil, filestore=None, config_wrapper=None):
    """ Make a dicitonary of align jobs """
    if filestore:
        work_dir = filestore.getLocalTempDir()
    
    result_dict = {}    
    if options.batch is True:
        #read the chrom file
        with open(options.seqFile, 'r') as chrom_file:
            for line in chrom_file:
                toks = line.strip().split()
                if len(toks):
                    assert len(toks) in [3,4]
                    chrom, seqfile, alnFile = toks[0], toks[1], toks[2]
                    chrom_options = copy.deepcopy(options)
                    chrom_options.batch = False
                    if options.scoresFromChromfile:
                        assert len(toks) == 4
                        if toks[3] != '*':
                            chrom_options.scoresFile = toks[3]
                    if filestore:
                        seqfile_id = toil.importFile(makeURL(seqfile))
                        local_seqfile = os.path.join(work_dir, os.path.basename(seqfile))
                        toil.readGlobalFile(seqfile_id, local_seqfile)
                    else:
                        local_seqfile = seqfile
                    chrom_options.seqFile = local_seqfile
                    chrom_options.pafFile = alnFile
                    if chrom_options.checkpointInfo:
                        chrom_options.checkpointInfo = (chrom_options.checkpointInfo[0],
                                                        os.path.join(chrom_options.checkpointInfo[1], chrom + '.hal'))
                    chrom_align_job = make_align_job(chrom_options, toil, config_wrapper, chrom)
                    result_dict[chrom] = chrom_align_job
    else:
        result_dict[None] = make_align_job(options, toil)

    return result_dict
    
    
def make_align_job(options, toil, config_wrapper=None, chrom_name=None):

    # load up the seqfile and figure out the outgroups
    if config_wrapper:
        config_node = config_wrapper.xmlRoot
        config_wrapper = ConfigWrapper(config_node)
    else:
        config_node = ET.parse(options.configFile).getroot()
        config_wrapper = ConfigWrapper(config_node)
        config_wrapper.substituteAllPredefinedConstantsWithLiterals(options)
        if options.collapse:
            findRequiredNode(config_node, "graphmap").attrib["collapse"] = 'all'
        if getattr(options, 'minIdentity', None) is not None:
            findRequiredNode(config_node, "graphmap").attrib["minIdentity"] = str(options.minIdentity)
        if getattr(options, 'pinEnds', False):
            findRequiredNode(config_node, "graphmap").attrib["endPins"] = "1"
    if options.pangenome and getOptionalAttrib(config_node.find("graphmap"), "telomereAnchors", typeFn=bool, default=False):
        # telomere motifs that can't be anchored fail here, not in every chromosome's alignment
        from cactus.refmap.telomere_anchors import config_motifs
        config_motifs(config_node.find("graphmap"))
    if hasattr(options, 'hdf5Codec') and options.hdf5Codec:
        config_node.find("hal").attrib["hdf5Codec"] = options.hdf5Codec
    if getattr(options, 'halFormat', None):
        config_node.find("hal").attrib["format"] = options.halFormat
    config_wrapper.setSystemMemory(options)
    mc_tree, input_seq_map, og_candidates = parse_seqfile(options.seqFile, config_wrapper,
                                                          pangenome=options.pangenome)
    if options.pangenome:
        # outgroups not supported in pangenomes
        # also, compute_outgroups() uses about 300 * N^2 bytes which can be huge for big pangenomes
        og_map = {}
    else:
        og_map = compute_outgroups(mc_tree, config_wrapper, set(og_candidates), chrom_info_file = options.chromInfo)
    event_set = get_event_set(mc_tree, config_wrapper, og_map, options.root if options.root else mc_tree.getRootName())
    if options.includeRoot:
        if options.root not in input_seq_map:
            raise RuntimeError("--includeRoot specified but root, {},  not found in input Seqfile".format(options.root))
        event_set.add(options.root)
        # NOTE: we deliberately do NOT add the root to og_map here. Marking the reference event as an
        # outgroup of itself flows into cactus_consolidated's --outgroupEvents AND export_hal's
        # --outgroups, which breaks the c2h/HAL build (the reference is the root whose bottom segments
        # define the alignment; outgroups have no bottom segments). The root-as-outgroup treatment is
        # applied only on the cactus-blast side (see make_paf_alignments / <blast includeRootAsOutgroup>).

    if options.reference and options.pangenome:
        # validate the sample names
        options.reference = check_sample_names(input_seq_map.keys(), options.reference, config_wrapper.getDotHaplotypes())

    # apply path overrides.  this was necessary for wdl which doesn't take kindly to
    # text files of local paths (ie seqfile).  one way to fix would be to add support
    # for s3 paths and force wdl to use it.  a better way would be a more fundamental
    # interface shift away from files of paths throughout all of cactus
    if options.pathOverrides:
        for name, override in zip(options.pathOverrideNames, options.pathOverrides):
            if options.pangenome:
                name = resolve_pangenome_name(name, input_seq_map, config_wrapper.getDotHaplotypes()) or name
            input_seq_map[name] = override

    # infer default root
    if not options.root:
        options.root = mc_tree.getRootName()

    # check --reference input
    if options.reference:
        leaves = [mc_tree.getName(leaf) for leaf in mc_tree.getLeaves()]
        if options.reference[0] not in leaves:
            raise RuntimeError("Genome specified with --reference, {}, not found in tree leaves".format(options.reference[0]))

    # toggle stable
    paf_to_stable = False
    if getOptionalAttrib(findRequiredNode(config_node, "graphmap"), "removeMinigraphFromPAF", typeFn=bool, default=False):
        # remove minigraph event from input
        graph_event = getOptionalAttrib(findRequiredNode(config_node, "graphmap"), "assemblyName", default="_MINIGRAPH_")
        if graph_event in event_set:
            event_set.remove(graph_event)
            mc_tree.removeLeaf(tree.getNodeId(graph_event))
            paf_to_stable = True

    # import the scoring parameters
    scores_id = toil.importFile(makeURL(options.scoresFile)) if options.scoresFile else None

    # apply command line overrides to config
    cafNode = findRequiredNode(config_node, "caf")
    barNode = findRequiredNode(config_node, "bar")
    poaNode = findRequiredNode(barNode, "poa")
    # The engine-specific nodes are named differently, so an override has to know which engine is
    # selected -- writing only to <poa> would make --barMaskFilter a silent no-op under minipoa,
    # and that is the lever that decides whether a repeat-rich run finishes at all.
    engineNode, maskFilterAttr, seedingAttr = poaNode, "partialOrderAlignmentMaskFilter", "partialOrderAlignmentDisableSeeding"
    # pangenome mode has a base aligner of its own (<bar pangenomeBaseAligner>, abpoa by default): pecan, the
    # progressive default, aligns every pair of sequences in an end, and a pangenome's ends hold many
    if options.pangenome:
        barNode.attrib["baseAligner"] = getOptionalAttrib(barNode, "pangenomeBaseAligner", typeFn=str, default="abpoa")
    if getOptionalAttrib(barNode, "baseAligner", typeFn=str, default="pecan") == "minipoa":
        engineNode = findRequiredNode(barNode, "minipoa")
        maskFilterAttr, seedingAttr = "minipoaMaskFilter", "minipoaDisableSeeding"
    if options.singleCopySpecies:
        cafNode.attrib["alignmentFilter"] = "singleCopyEvent:{}".format(options.singleCopySpecies)
    if options.barMaskFilter:
        engineNode.attrib[maskFilterAttr] = str(options.barMaskFilter)

    if options.maxLen is None and options.pangenome:
        # consistent behaviour with cactus-pangenome
        options.maxLen = 10000
        
    if options.maxLen is not None:
        barNode.attrib["bandingLimit"] = str(options.maxLen)
        cafNode.attrib["maxRecoverableChainLength"] = str(int(options.maxLen / 2))

    if options.pangenome:
        # pangenome mode has an ordering of its own for the reference phase too (<reference pangenomeOrdering>, pairs by
        # default): the median ordering has only been tested on progressive alignments
        referenceNode = findRequiredNode(config_node, "reference")
        referenceNode.attrib["ordering"] = getOptionalAttrib(referenceNode, "pangenomeOrdering", typeFn=str, default="pairs")
        # the pair secondaries of multifurcations come from progressive alignment's chaining, which this does not use
        findRequiredNode(config_node, "blast").attrib["multifurcationPairSecondaries"] = "0"
        # turn off the megablock filter as it ruins non-all-to-all alignments
        cafNode.attrib["minimumBlockHomologySupport"] = "0"
        cafNode.attrib["minimumBlockDegreeToCheckSupport"] = "9999999999"
        # turn off mapq filtering
        cafNode.attrib["runMapQFiltering"] = "0"
        # more iterations here helps quite a bit to reduce underalignment
        cafNode.attrib["maxRecoverableChainsIterations"] = "50"
        # turn down minimum block degree to get a fat ancestor
        barNode.attrib["minimumBlockDegree"] = "1"
        # turn off POA seeding
        engineNode.attrib[seedingAttr] = "1"
        # what <bar poaOrientation="reference"> goes by
        if options.reference:
            barNode.attrib["poaReferenceEvent"] = options.reference[0]

    # import the PAF alignments
    paf_id = toil.importFile(makeURL(options.pafFile))
    
    #import the sequences
    input_seq_id_map = {}
    for (genome, seq) in input_seq_map.items():
        if genome in event_set:
            if os.path.isdir(seq):
                tmpSeq = getTempFile()
                catFiles([os.path.join(seq, subSeq) for subSeq in sorted(os.listdir(seq))], tmpSeq)
                seq = tmpSeq
            seq = makeURL(seq)
            input_seq_id_map[genome] = toil.importFile(seq)

    # make the align job that will (optional unzip) -> consolidated -> hal export -> (optional vg/gfa)
    align_job = Job.wrapJobFn(cactus_align,
                              config_wrapper,
                              mc_tree,
                              input_seq_map,
                              input_seq_id_map,
                              paf_id,
                              options.pafFile,
                              options.root,
                              og_map,
                              checkpointInfo=options.checkpointInfo,
                              doVG=options.outVG,
                              doGFA=options.outGFA,
                              referenceEvents=options.reference,
                              pafMaskFilter=options.pafMaskFilter,
                              paf2Stable=paf_to_stable,
                              cons_cores=options.consCores,
                              cons_memory=options.consMemory,
                              cons_retain_pages=getattr(options, 'consRetainPages', None),
                              do_filter_paf=options.pangenome,
                              chrom_name=chrom_name,
                              scores_id=scores_id,
                              branch_scale=options.branchScale,
                              validate=getattr(options, 'validate', False), walltime=cactus_walltime())
    return align_job

def cactus_align(job, config_wrapper, mc_tree, input_seq_map, input_seq_id_map, paf_id, paf_path, root_name, og_map, checkpointInfo, doVG, doGFA, delay=0,
                 referenceEvents=None, pafMaskFilter=None, paf2Stable=False, cons_cores = None, cons_memory = None, cons_retain_pages = None, do_filter_paf=False, chrom_name=None, scores_id=None, branch_scale=1.0,
                 validate=False):

    head_job = Job(walltime=cactus_walltime())
    job.addChild(head_job)

    event_list = input_seq_id_map.keys()

    # unzip the PAF if it's gzipped.  Hold on to the size the alignment will actually have once
    # unzipped: paf_id becomes a promise below, and a promise has no .size, so everything after
    # this point has to size itself from paf_size instead.  (filter_paf's disk and memory were
    # already reading paf_id.size past this rebinding, so a gzipped PAF with --pangenome raised
    # an AttributeError before it ever got as far as scheduling the job.)
    paf_size = paf_id.size
    if paf_path and paf_path.endswith('.gz'):
        unzip_job = head_job.addChildJobFn(unzip_gz, paf_path, paf_id, disk=10*paf_id.size,
                                           walltime=unzip_gz_walltime(paf_id.size))
        paf_id = unzip_job.rv()
        paf_size = int(paf_size * PAF_GZIP_RATIO)

    # parse the scores file into the config
    if scores_id:
        scores_path = os.path.join(job.fileStore.getLocalTempDir(), 'last.train')
        job.fileStore.readGlobalFile(scores_id, scores_path)
        score_dict = parse_train_file(scores_path)
        apply_scores_to_config(score_dict, config_wrapper.xmlRoot, label=chrom_name)

    # enforce unique header prefixes.  for a pangenome, the sequences are kept bgzipped (and cactus_consolidated
    # reads them so): otherwise they are unzipped
    is_pangenome = doVG or doGFA or do_filter_paf
    sanitize_job = head_job.addChildJobFn(sanitize_fasta_headers, input_seq_id_map, pangenome=is_pangenome, bgzip=is_pangenome,
                                          walltime=cactus_walltime())
    new_seq_id_map = sanitize_job.rv()

    # run pangenome-specific paf filter.  this also runs in cactus-graphmap-split, but that stage is
    # skipped by --noSplit (and by anyone running step-by-step without it), so this call cannot assume
    # it has already happened.  running it in both places is harmless: the line filter is stateless
    # per line, and the overlap filter is idempotent -- gaffilter drops a record only when a competitor
    # beats it, so a second pass over its own output has nothing left to remove.
    #
    # what is not harmless is the two call sites disagreeing on arguments.  cactus-graphmap-split
    # passes reference=, which exempts queries belonging to the reference genome from the MAPQ,
    # block-length, identity and score thresholds; this call passed nothing, so an ordinary split
    # run spent the split stage preserving those reference alignments and then dropped them here
    # anyway.  that is the common path, not just --noSplit.  referenceEvents[0] matches the "first
    # reference" convention cactus-graphmap-split already normalises to.
    #
    # with end pins, the contigs that get one have a minimum block length of their own, and the filter reads the
    # sanitized sequences to find them (as it does in cactus-graphmap-split): it then follows the job that makes them
    if do_filter_paf:
        paf_filter_mem = max(paf_size * 10, 2**32)
        filter_reference = referenceEvents[0] if referenceEvents else None
        if filter_paf_needs_sequences(config_wrapper, filter_reference):
            paf_filter_job = sanitize_job.addFollowOnJobFn(filter_paf_end_pins, paf_id, paf_size, config_wrapper,
                                                           filter_reference, new_seq_id_map, walltime=cactus_walltime())
        else:
            paf_filter_job = head_job.addChildJobFn(filter_paf, paf_id, config_wrapper,
                                                    reference=filter_reference,
                                                    disk = paf_size * 10, memory=paf_filter_mem,
                                                    walltime=cactus_walltime(FILTER_PAF_SECS_PER_GB * paf_size / 1e9,
                                                                             io_bytes=2 * paf_size))
        paf_id = paf_filter_job.rv()

    # apply tree scaling to reflect branch scaling and/or uncertainty in ancestor placement/sequences
    scaled_tree = get_alignment_trees(mc_tree, config_wrapper.xmlRoot, branch_scale=branch_scale)

    # get the spanning tree (which is what consolidated wants)
    spanning_tree = get_spanning_subtree(scaled_tree, root_name, config_wrapper, og_map)

    # order the sequences and trim the outgroups (if <blast trimOutgroups>) as cactus does.  A pangenome keeps its order
    genome_order = None if is_pangenome else get_cons_genome_order(mc_tree, root_name, config_wrapper, og_map)
    inputs_job = head_job.addFollowOnJobFn(prepare_cons_inputs, new_seq_id_map, paf_id, genome_order,
                                           og_map.get(root_name, []), config_wrapper.xmlRoot, walltime=cactus_walltime())

    # run consolidated
    cons_job = inputs_job.addFollowOnJobFn(cactus_cons_with_resources, spanning_tree, root_name, config_wrapper.xmlRoot, inputs_job.rv(0), og_map,
                                           inputs_job.rv(1), cons_cores = cons_cores, cons_memory=cons_memory, chrom_name=chrom_name,
                                           cons_retain_pages=cons_retain_pages, walltime=cactus_walltime())
    results = {root_name : (cons_job.rv(1), cons_job.rv(2))}

    # get the immediate subtree (which is all export_hal can use)
    sub_tree = get_subtree(mc_tree, root_name, config_wrapper, og_map, include_outgroups=False)
    
    # run the hal export
    allow_collapse = getOptionalAttrib(findRequiredNode(config_wrapper.xmlRoot, "graphmap"), "collapse", typeFn=str, default="none") in ['reference', 'all']
    # export_hal called without has_resources stages no file: it resolves the c2h/fasta promises
    # into sizes and re-dispatches itself with them, so this pass is coordination.  halAppendCactusSubtree
    # runs in the resourced pass, which sizes its own walltime.
    # cons_job.rv(4) is new_seq_id_map as consolidated aligned it: the minigraph fasta with any telomere anchor targets
    hal_job = cons_job.addFollowOnJobFn(export_hal, sub_tree, config_wrapper.xmlRoot, cons_job.rv(4), og_map, results, event=root_name, inMemory=True,
                                        checkpointInfo=checkpointInfo, acyclicEvent=referenceEvents[0] if referenceEvents and not allow_collapse else None,
                                        memory_override=cons_memory, validate=validate,
                                        walltime=cactus_walltime())

    # clean out some of the  intermediate jobstore files
    hal_job.addFollowOnJobFn(clean_jobstore_files, file_id_maps=[new_seq_id_map, cons_job.rv(4)], file_ids=[paf_id, inputs_job.rv(1)], walltime=cactus_walltime())

    # optionally create the VG
    if doVG or doGFA:
        # as with export_hal above, the pass without a resource_spec only sizes the HAL promise and
        # re-dispatches itself; hal2vg runs in the second pass
        vg_export_job = hal_job.addFollowOnJobFn(export_vg, hal_job.rv(), config_wrapper, doVG, doGFA, referenceEvents,
                                                 checkpointInfo=checkpointInfo, memory_override=cons_memory,
                                                 vg_tag=RAW_VG_SUFFIX if chrom_name else '', max_cores=cons_cores,
                                                 walltime=cactus_walltime())
        vg_file_id, gfa_file_id = vg_export_job.rv(0), vg_export_job.rv(1)
    else:
        vg_file_id, gfa_file_id = None, None
        
    return hal_job.rv(), vg_file_id, gfa_file_id


def export_vg(job, hal_id, config_wrapper, doVG, doGFA, referenceEvents, checkpointInfo=None, resource_spec = False,
              memory_override=None, vg_tag='', max_cores=None):
    """ use hal2vg to convert the HAL to vg format.  vg_tag goes between the name and the .vg
    extension when checkpointing to s3, to match how the file gets named when exported locally.
    On HAL format 3, hal2vg gets up to HAL2VG_FORMAT3_CORES threads, and at most max_cores """

    hal_format3 = getOptionalAttrib(findRequiredNode(config_wrapper.xmlRoot, "hal"), "format", default="hdf5") == "3"
    if not resource_spec:
        # caller couldn't figure out the resrouces from hal_id promise.  do that
        # now and try again
        # hal2vg peaked at 3.0-3.8x the HAL on every chromosome but chrM of a 466-haplotype HPRC graph,
        # and at 2.5-4.0x on a 30-way one, now that it plans where the blocks whose members disagree
        # divide instead of splitting them in the pinch graph, as --legacyConversion still does (6.6-8.3x
        # on the 466-haplotype autosomes, so it keeps the 30x it had).  10x leaves 2.5x room on those
        # graphs, but the multiple grows with the number of haplotypes, so much larger pangenomes may
        # need the minMemory floor below or --consMemory.  On HAL format 3 (HPRC v2.1, oct9) hal2vg
        # peaked lower, at 2.2-2.7x the HAL on chr1 and chr21 (77 and 16 GiB, against 109 and 21 GiB
        # from the HDF5 HALs) and 1.3x on chrY, so 6x leaves at least 2.2x room there
        hal2vg_opts = getOptionalAttrib(findRequiredNode(config_wrapper.xmlRoot, "hal2vg"), "hal2vgOptions", default="")
        if '--legacyConversion' in hal2vg_opts.split():
            hal2vg_factor = HAL2VG_LEGACY_MEMORY_FACTOR
        elif hal_format3:
            hal2vg_factor = HAL2VG_FORMAT3_MEMORY_FACTOR
        else:
            hal2vg_factor = HAL2VG_MEMORY_FACTOR
        vg_memory = hal_id.size * hal2vg_factor if not memory_override else memory_override
        # optional floor from config: hal2vg memory is set from the alignment's cons_memory, which
        # for large unclipped graphs (eg cactus-panpatch reference-free, where a "chromosome" is a
        # whole assembly contig) can be far less than hal2vg --inMemory needs.  cactus-panpatch sets
        # this; it is unset (-> 0, no effect) for cactus-pangenome.  cactus_clamp_memory still bounds
        # the result by --maxMemory so the floor can't make the job unschedulable
        min_memory = getOptionalAttrib(findRequiredNode(config_wrapper.xmlRoot, "hal2vg"), "minMemory",
                                       typeFn=int, default=0)
        cores = max(1, min(HAL2VG_FORMAT3_CORES, max_cores or 1)) if hal_format3 else 1
        return job.addChildJobFn(export_vg, hal_id, config_wrapper, doVG, doGFA, referenceEvents, checkpointInfo,
                                 resource_spec = True, vg_tag=vg_tag,
                                 cores=cores,
                                 disk=hal_id.size * 3,
                                 memory=cactus_clamp_memory(max(vg_memory, min_memory)),
                                 walltime=cactus_walltime(HAL2VG_SECS_PER_GB * hal_id.size / 1e9,
                                                          io_bytes=3 * hal_id.size)).rv()
        
    work_dir = job.fileStore.getLocalTempDir()
    hal_path = os.path.join(work_dir, "out.hal")
    job.fileStore.readGlobalFile(hal_id, hal_path)
    
    graph_event = getOptionalAttrib(findRequiredNode(config_wrapper.xmlRoot, "graphmap"), "assemblyName", default="_MINIGRAPH_")
    hal2vg_opts = getOptionalAttrib(findRequiredNode(config_wrapper.xmlRoot, "hal2vg"), "hal2vgOptions", default="")
    if hal2vg_opts:
        hal2vg_opts = hal2vg_opts.split(' ')
    else:
        hal2vg_opts = []
    ignore_events = []
    if not getOptionalAttrib(findRequiredNode(config_wrapper.xmlRoot, "hal2vg"), "includeMinigraph", typeFn=bool, default=False):
        ignore_events.append(graph_event)
    if not getOptionalAttrib(findRequiredNode(config_wrapper.xmlRoot, "hal2vg"), "includeAncestor", typeFn=bool, default=False):
        ignore_events.append(config_wrapper.getDefaultInternalNodePrefix() + '0')
    if ignore_events:
        hal2vg_opts += ['--ignoreGenomes', ','.join(ignore_events)]
    if not getOptionalAttrib(findRequiredNode(config_wrapper.xmlRoot, "hal2vg"), "prependGenomeNames", typeFn=bool, default=True):
        hal2vg_opts += ['--onlySequenceNames']
    ref_events = graph_event
    if referenceEvents:
        for referenceEvent in referenceEvents:
            ref_events += ',{}'.format(referenceEvent)
    hal2vg_opts += ['--refGenomes', ref_events]
    if hal_format3 and int(job.cores) > 1 and '--threads' not in hal2vg_opts:
        hal2vg_opts += ['--threads', str(int(job.cores))]

    vg_path = os.path.join(work_dir, "out.vg")
    cmd = ['hal2vg', hal_path] + hal2vg_opts

    cactus_call(parameters=cmd, outfile=vg_path, job_memory=job.memory)

    if checkpointInfo:
        write_s3(vg_path, os.path.splitext(checkpointInfo[1])[0] + vg_tag + '.vg', region=checkpointInfo[0])

    gfa_path = os.path.join(work_dir, "out.gfa.gz")
    if doGFA:
        gfa_cmd = [ ['vg', 'view', '-g', vg_path], ['gzip'] ]
        cactus_call(parameters=gfa_cmd, outfile=gfa_path)

        if checkpointInfo:
            write_s3(gfa_path, os.path.splitext(checkpointInfo[1])[0] + '.gfa.gz', region=checkpointInfo[0])

    vg_id = job.fileStore.writeGlobalFile(vg_path) if doVG else None
    gfa_id = job.fileStore.writeGlobalFile(gfa_path) if doGFA else None

    return vg_id, gfa_id

def main_batch():
    """ this is a bit like cactus-align --batch except it will use toil-in-toil to assign each chromosome to a machine.
    pros: much less chance of a problem with one chromosome affecting anything else
          more forgiving for inexact resource specs
          could be ported to Terra
    cons: less efficient use of resources
    """
    parser = Job.Runner.getDefaultArgumentParser()
    add_cactus_toil_options(parser)

    parser.add_argument("chromFile", help = "chroms file")
    parser.add_argument("outHal", type=str, help = "Output directory (can be s3://)")
    parser.add_argument("--alignOptions", type=str, help = "Options to pass through to cactus-align (don't forget to wrap in quotes)")
    parser.add_argument("--alignCores", type=int, help = "Number of cores per align job")
    parser.add_argument("--alignCoresOverrides", nargs="*", help = "Override align job cores for a chromosome. Space-separated list of chrom,cores pairs epxected")
    parser.add_argument("--configOverrides", nargs="*", help = "Override configFile for a chromosome. Space-spearated list of chrom,configFile pairs expected")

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

    options.root=None

    setupBinaries(options)
    set_logging_from_options(options)
    enableDumpStack()

    # Mess with some toil options to create useful defaults.
    cactus_override_toil_options(options)

    if options.outHal and not options.outHal.startswith('s3://'):
        if not os.path.isdir(options.outHal):
            os.makedirs(options.outHal)

    # Turn the overrides into a dict
    cores_overrides = {}
    if options.alignCoresOverrides:
        for o in options.alignCoresOverrides:
            try:
                chrom, cores = o.split(',')
                cores_overrides[chrom] = int(cores)
            except:
                raise RuntimeError("Error parsing alignCoresOverrides \"{}\"".format(o))
    options.alignCoresOverrides = cores_overrides

    logger.warning('**************************  WARNING  ********************************')
    logger.warning('* cactus-align-batch is deprecated and will be eventually disabled. *')
    logger.warning('* Please use cactus-align --batch instead                           *')
    logger.warning('*********************************************************************')
    
    # Turn the config overrides into a dict of chrom->(path, id)
    config_overrides = {}
    if options.configOverrides:
        for o in options.configOverrides:
            try:
                chrom, config_override = o.split(',')
                config_overrides[chrom] = [config_override, None]
            except:
                raise RuntimeError("Error parsing configOverrides \"{}\"".format(o))
    options.configOverrides = config_overrides

    logger.info('Cactus Command: {}'.format(' '.join(sys.argv)))
    logger.info('Cactus Commit: {}'.format(cactus_commit))    
    start_time = timeit.default_timer()
    with Toil(options) as toil:
        importSingularityImage(options)
        if options.restart:
            results_dict = toil.restart()
        else:
            config_id = toil.importFile(makeURL(options.configFile))
            # load the chromfile into memory
            chrom_dict = {}
            with open(options.chromFile, 'r') as chrom_file:
                for line in chrom_file:
                    toks = line.strip().split()
                    if len(toks):
                        assert len(toks) == 3
                        chrom, seqfile, alnFile = toks[0], toks[1], toks[2]
                        chrom_dict[chrom] = toil.importFile(makeURL(seqfile)), toil.importFile(makeURL(alnFile))
                        if chrom in options.configOverrides:
                            options.configOverrides[chrom][1] = toil.importFile(makeURL(options.configOverrides[chrom][0]))
            results_dict = toil.start(Job.wrapJobFn(align_toil_batch, chrom_dict, config_id, options, walltime=cactus_walltime()))

        # when using s3 output urls, things get checkpointed as they're made so no reason to export
        # todo: make a more unified interface throughout cactus for this
        # (see toil-vg's outstore logic which, while not perfect, would be an improvement
        if not options.outHal.startswith('s3://'):
            for chrom, results in results_dict.items():
                toil.exportFile(results[0], makeURL(os.path.join(options.outHal, '{}.hal'.format(chrom))))
                if results[1]:
                    toil.exportFile(results[1], makeURL(os.path.join(options.outHal, '{}.vg'.format(chrom))))
                if results[2]:
                    toil.exportFile(results[2], makeURL(os.path.join(options.outHal, '{}.gfa.gz'.format(chrom))))
                toil.exportFile(results[3], makeURL(os.path.join(options.outHal, '{}.hal.log'.format(chrom))))
            
    end_time = timeit.default_timer()
    run_time = end_time - start_time
    logger.info("cactus-align-batch has finished after {} seconds".format(run_time))

def align_toil_batch(job, chrom_dict, config_id, options):
    """ spawn a toil job for each cactus-align """

    # remember what comes in, as we'll potentially override them
    orig_cores = options.alignCores
    orig_config = options.configFile
    orig_config_id = config_id
    
    results_dict = {}
    for chrom in chrom_dict.keys():
        seq_file_id, paf_file_id = chrom_dict[chrom]
        # apply the overrides from --alignCoresOverrides and --configOverrides
        options.alignCores = options.alignCoresOverrides[chrom] if chrom in options.alignCoresOverrides else orig_cores
        options.configFile = options.configOverrides[chrom][0] if chrom in options.configOverrides else orig_config
        config_id = options.configOverrides[chrom][1] if chrom in options.configOverrides else orig_config_id
        # spawn the chromosome job
        # this job hosts an entire nested cactus-align on one node, so its walltime covers that whole
        # pipeline -- consolidated, the HAL export, optionally hal2vg -- run one after another with no
        # cluster to fan out onto.  Only the paf size is in scope (seq_file_id is the seqfile *text*,
        # a few hundred bytes), so the estimate keys off it, with the exponent of the <consolidated>
        # runtime fit and a coefficient raised over it for the export stages the nested run also pays
        # for.  The nested run is handed --consCores, so it takes the same core scaling.
        # ALIGN_TOIL_STARTUP_SECS is nested-Toil startup only -- deliberately not a floor for the
        # work, which would hand an evolver-sized test PAF hours it cannot use.  It is the roughest
        # estimate here: the seq:paf ratio it assumes is 8x in VGP but 43x in the HPRC pangenome.
        align_job = job.addChildJobFn(align_toil, chrom, seq_file_id, paf_file_id, config_id, options,
                                      cores=options.alignCores,
                                      walltime=cactus_walltime(
                                          ALIGN_TOIL_STARTUP_SECS +
                                          ALIGN_TOIL_SECS_PER_GB * (paf_file_id.size / 1e9) ** ALIGN_TOIL_EXPONENT
                                          * cons_core_scale(options.alignCores),
                                          io_bytes=4 * paf_file_id.size))
        results_dict[chrom] = align_job.rv()

    return results_dict

def align_toil(job, chrom, seq_file_id, paf_file_id, config_id, options):
    """ run cactus-align """
    
    work_dir = job.fileStore.getLocalTempDir()
    config_file = os.path.join(work_dir, 'config.xml')
    job.fileStore.readGlobalFile(config_id, config_file)

    seq_file = os.path.join(work_dir, '{}_seq_file.txt'.format(chrom))
    job.fileStore.readGlobalFile(seq_file_id, seq_file)

    paf_file = os.path.join(work_dir, '{}.paf'.format(chrom))
    job.fileStore.readGlobalFile(paf_file_id, paf_file)

    js = os.path.join(work_dir, 'js')

    if options.outHal.startswith('s3://'):
        out_file = os.path.join(options.outHal, '{}.hal'.format(chrom))
    else:
        out_file = os.path.join(work_dir, '{}.hal'.format(chrom))

    log_file = os.path.join(work_dir, '{}.hal.log'.format(chrom))

    cmd = ['cactus-align', js, seq_file, paf_file, out_file, '--logFile', log_file, '--configFile', config_file] + options.alignOptions.split()
    cores=options.alignCoresOverrides[chrom] if chrom in options.alignCoresOverrides else options.alignCores
    if cores:
        cmd += ['--consCores', str(cores)]
        cmd += ['--maxCores', str(cores)]
    cactus_call(parameters=cmd)

    ret_ids = [None, None, None, None]

    if not options.outHal.startswith('s3://'):
        # we're not checkpoint directly to s3, so we return 
        ret_ids[0] = job.fileStore.writeGlobalFile(out_file)
        out_vg = os.path.splitext(out_file)[0] + '.vg'
        if os.path.exists(out_vg):
            ret_ids[1] = job.fileStore.writeGlobalFile(out_vg)
        out_gfa = os.path.splitext(out_file)[0] + '.gfa.gz'
        if os.path.exists(out_gfa):
            ret_ids[2] = job.fileStore.writeGlobalFile(out_gfa)
        ret_ids[3] = job.fileStore.writeGlobalFile(log_file)
    else:
        write_s3(log_file, out_file + '.log', region=get_aws_region(options.jobStore))            

    return ret_ids

if __name__ == '__main__':
    main()
