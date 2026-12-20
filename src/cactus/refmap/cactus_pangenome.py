#!/usr/bin/env python3

"""
end-to-end pangenome pipeline, which chains:
cactus-minigraph
cactus-graphmap
cactus-graphmap-split
cactus-align --batch
cactus-graphmap-join

data between the stages is exported (and imported where necessary)
to make it easier to recover from errors
"""

import os, sys
from argparse import ArgumentParser, SUPPRESS
import xml.etree.ElementTree as ET
import copy
import timeit, time

from operator import itemgetter

from cactus.progressive.seqFile import SeqFile
from cactus.shared.common import setupBinaries, importSingularityImage, cactus_walltime, FastaFileID, fasta_raw_size
from cactus.shared.common import cactusRootPath
from cactus.shared.configWrapper import ConfigWrapper
from cactus.shared.common import makeURL, pangenome_seqfile_name
from cactus.shared.common import RAW_VG_SUFFIX
from cactus.shared.common import enableDumpStack
from cactus.shared.common import cactus_override_toil_options, add_cactus_toil_options
from cactus.shared.common import cactus_call
from cactus.shared.common import getOptionalAttrib, findRequiredNode
from cactus.shared.common import clean_jobstore_files
from cactus.shared.version import cactus_commit
from cactus.preprocessor.checkUniqueHeaders import sanitize_fasta_headers
from toil.job import Job
from toil.common import Toil
from toil.statsAndLogging import logger
from toil.statsAndLogging import set_logging_from_options
from toil.realtimeLogger import RealtimeLogger
from cactus.shared.common import cactus_cpu_count
from cactus.progressive.cactus_prepare import human2bytesN

from cactus.paf.last_scoring import last_train_enabled
from cactus.refmap.cactus_minigraph import minigraph_construct_workflow, minigraph_construct_batch_workflow
from cactus.refmap.cactus_minigraph import check_sample_names, read_chromfile
from cactus.refmap.cactus_minigraph import minigraph_construct_import_sequences, export_minigraph_construct_output, export_rewrite_artifacts
from cactus.refmap.cactus_minigraph import check_graph_rewrite_config
from cactus.refmap.cactus_graphmap import minigraph_workflow, minigraph_batch_workflow, export_graphmap_output
from cactus.refmap.cactus_graphmap import export_delfilter_warnings
from cactus.refmap.cactus_graphmap import apply_mgsplit_filter_overrides, add_separate_ref_contigs_job
from cactus.refmap.cactus_graphmap import check_overlap_filter_config, check_overlap_filter_tools, minigraph_map_batch_config
from cactus.refmap.cactus_graphmap import short_block_identity
from cactus.refmap.telomere_anchors import config_motifs
from cactus.refmap.cactus_graphmap_split import graphmap_split_workflow, export_split_data, kmer_bin_workflow
from cactus.refmap.cactus_graphmap_split import check_kmer_bin_tool
from cactus.setup.cactus_align import make_batch_align_jobs, batch_align_jobs
from cactus.refmap.cactus_graphmap_join import graphmap_join_workflow, export_join_data, graphmap_join_options, graphmap_join_validate_options, graphmap_join_config_overrides, vcflib_checks
from cactus.refmap.cactus_graphmap_join import graphmap_join_resolve_references
from cactus.refmap.pangenome_exclusions import contig_sizes_job

def pangenome_options(parser):
    """ the options that drive the end-to-end pangenome workflow, everything except the
    graphmap-join output selection (which lives in graphmap_join_options()) and the
    seqfile/outDir/outName/reference which each tool declares itself.  these are shared with
    cactus-panpatch, which runs the same workflow """

    # cactus-minigraph options
    parser.add_argument("--mgCores", type=int, help = "Number of cores for minigraph construction (defaults to the same as --maxCores).")
    parser.add_argument("--mgMemory", type=human2bytesN,
                        help="Memory in bytes for the minigraph construction job (defaults to an estimate based on the input data size). "
                        "Standard suffixes like K, Ki, M, Mi, G or Gi are supported (default=bytes))", default=None)
    parser.add_argument("--lastTrain", action="store_true",
                        help="Deprecated: training the scoring model is now on by default. Use the lastTrain attribute of <graphmap> "
                        "in the config to turn it off", default=False)
    parser.add_argument("--scoresFile", type=str,
                        help = "File containing scoring parameters (a .train file: as cactus-minigraph writes it, or from last-train)")
    parser.add_argument("--mgSplit", action="store_true", default=False,
                        help = "Run minigraph construction and mapping independently on each chromosome. Each chromosome's "
                        "graph is built against the whole primary reference genome, unless wholeGenomeRef is 0 in "
                        "<graphmap_split> in the config")
    # removed: --mgSplit now does what it did.  Still parsed, hidden, only so that passing it fails with
    # a pointer to the config toggle (pangenome_validate_options) rather than argparse's "unrecognized
    # arguments".  options.mgSplitWholeGenomeRef is then set from --mgSplit and the toggle
    # (pangenome_config_overrides), and that is what the workflow reads
    parser.add_argument("--mgSplitWholeGenomeRef", action="store_true", default=False, help=SUPPRESS)
    parser.add_argument("--inGFA", type=str, default=None,
                        help = "Start from this existing minigraph GFA (<outName>.sv.gfa.gz from a previous run, or a published release) "
                        "rather than building one. Genomes in the seqFile that the graph does not have are added to it; if there are "
                        "none, the run resumes from the graph. The seqFile must list every genome in the graph")
    parser.add_argument("--inGAF", type=str, default=None,
                        help = "With --inGFA, reuse the mappings in this GAF (<outName>.gaf.gz from the run that produced the graph) "
                        "rather than running minigraph for the genomes it covers. Without it, every genome is mapped again")
    parser.add_argument("--remap", action="store_true", default=False,
                        help = "With --inGAF, map every genome with minigraph anyway. Costs the full mapping stage, but every genome then "
                        "sees the whole graph, as it would in a from-scratch run")

    # cactus-graphmap options
    parser.add_argument("--mapCores", type=int, help = "Number of cores for minigraph map.  Overrides graphmap cpu in configuration")
    
    parser.add_argument("--delFilter", type=int, help = "Filter out split-mapping-implied deletions > Nbp (default will be \"delFilter\" from the config")
    
    # cactus-graphmap-split options
    parser.add_argument("--refContigs", nargs="*", help = "Subset to these reference contigs (multiple allowed)", default=[])
    parser.add_argument("--otherContig", type=str, help = "Lump all reference contigs unselected by above options into single one with this name")
    parser.add_argument("--permissiveContigFilter", nargs='?', const='0.25', default=None, type=float, help = "If specified, override the configuration to accept contigs so long as they have at least given fraction of coverage (0.25 if no fraction specified). This can increase sensitivity of very small, fragmented and/or diverse assemblies.")
    parser.add_argument("--noSplit", action='store_true', help = "Do not split by ref chromsome. This will require much more memory and potentially produce a more complex graph")
    parser.add_argument("--minIdentity", type=float, help = "Ignore PAF lines with identity (column 10/11) < this (overrides minIdentity in <graphmap> in config)")

    # cactus-align options
    # note: when changing this, make sure to keep option in cactus-align consistent
    parser.add_argument("--maxLen", type=int, default=10000,
                        help="Only align up to this many bases (overrides <bar bandingLimit> and <caf maxRecoverableChainLength> in configuration)[default=10000]")
    parser.add_argument("--consCores", type=int, 
                        help="Number of cores for each cactus_consolidated job (defaults to all available / maxCores on single_machine)", default=None)
    parser.add_argument("--consMemory", type=human2bytesN,
                        help="Memory in bytes for each cactus_consolidated job (defaults to an estimate based on the input data size). "
                        "Standard suffixes like K, Ki, M, Mi, G or Gi are supported (default=bytes))", default=None)   
    parser.add_argument("--consRetainPages", choices=['auto', '0', '1'], default=None,
                        help="Whether cactus_consolidated keeps the memory pages it frees, which is much faster but takes 2-3x the peak memory. "
                        "auto keeps them when the job can be given enough memory for it [default: retain_pages in <consolidated> in the config, auto]")
    parser.add_argument("--validate", action="store_true",
                        help="Fail if any sequence in a chromosome's HAL differs (other than in "
                        "soft-masking) from the sequence that was aligned. cactus-validate runs the "
                        "same check on an existing HAL")

    # cactus-graphmap options
    parser.add_argument("--collapseRefPAF", help ="Incorporate given reference self-alignments in PAF format")

    # cactus-graphmap and cactus-align options
    parser.add_argument("--pinEnds", action="store_true", default=False,
                        help="Pin the contig ends that are exact copies of an end of a reference contig to it, so that their paths begin (or end) "
                        "on the same nodes as the reference's.  The pinned contigs also keep their mapping blocks under minGAFBlockLength, "
                        "and minigraph maps with its gc-rescue option whatever the config's mapping options, which keeps the alignment of a "
                        "contig end that lies beyond a rearrangement.  For input that was cut at shared anchors, to be aligned piece by piece "
                        "and put back together (sets endPins in <graphmap> in config)")

    parser.add_argument("--branchScale", type=float, default=1.0,
                        help="Scale default branch length. This option is more relevant for progressive cactus but larger values can be used here to reduce chaining thresholds in cactus_consolidated.")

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

def pangenome_validate_options(options):
    """ set the defaults and sanity-check the options for the end-to-end pangenome workflow.  shared
    with cactus-panpatch.  note that this makes process-global changes (binaries, logging, toil
    options) so it must be called exactly once, on the options that get passed to Toil() """

    # set defaults
    # most are progressive-specific options, or pangenome options that are not longer recommended
    # they still need to be set to defaults in order to get through the different workflows
    options.pangenome = True
    options.batch = True
    options.refFromGFA = False
    options.maskFilter = None
    options.checkpointInfo = None
    options.gpu = False
    options.root = None
    options.includeRoot = False
    options.pathOverrides = None
    options.singleCopySpecies = None
    options.barMaskFilter = None
    options.pafMaskFilter = None
    options.outVG = True
    options.outGFA = False
    options.chromInfo = None
    # these let cactus-panpatch turn off output it would only throw away (the hal) or write
    # twice (the chromosome vgs)
    options.noHal = False
    options.noJoinExport = False

    setupBinaries(options)
    set_logging_from_options(options)
    enableDumpStack()

    # (cactus-panpatch --batch takes a file of seqfiles instead of a seqfile)
    if options.seqFile and not options.seqFile.startswith('s3://'):
        options.seqFile = os.path.abspath(options.seqFile)

    if options.outDir and not options.outDir.startswith('s3://'):
        if not os.path.isdir(options.outDir):
            os.makedirs(options.outDir)
        options.outDir = os.path.abspath(options.outDir)

    # Mess with some toil options to create useful defaults.
    cactus_override_toil_options(options)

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

    if options.collapseRefPAF:
        if not options.collapseRefPAF.endswith('.paf'):
            raise RuntimeError('file passed to --collapseRefPAF must end with .paf')
        if not options.reference:
            raise RuntimeError('--reference must be used with --collapseRefPAF')
        if options.collapse:
            raise RuntimeError('--collapseRefPAF cannot be used with --collapse')

    if options.mgSplitWholeGenomeRef:
        raise RuntimeError('--mgSplitWholeGenomeRef has been removed: --mgSplit now builds each chromosome\'s graph '
                           'against the whole reference by default.  To build it on the chromosome\'s reference only, '
                           'as --mgSplit used to, set wholeGenomeRef="0" in <graphmap_split> in the config')

    if options.mgSplit and options.noSplit:
        raise RuntimeError('you cannot use both --mgSplit and --noSplit together: pick one')

    if options.inGFA:
        if options.mgSplit:
            raise RuntimeError('--inGFA cannot (yet) be used with --mgSplit: the per-chromosome graphs and mappings would '
                               'have to be carried over too')
        if options.collapse or options.collapseRefPAF:
            raise RuntimeError('--inGFA cannot be used with --collapse or --collapseRefPAF: collapse PAFs are minimap2 '
                               'self-alignments and are not derived from the GAF')
    else:
        if options.inGAF:
            raise RuntimeError('--inGAF requires --inGFA: reusing mappings only makes sense against the graph they '
                               'were made from')
        if options.remap:
            raise RuntimeError('--remap only means something with --inGAF, which is what it overrides')

    # Sort out the graphmap-join options, which can be rather complex
    # pass in dummy values for now, they will get filled in later
    # (but we want to do as much error-checking upfront as possible)
    options.hal = [None]
    options.vg = [None]
    options.sv_gfa = []
    options = graphmap_join_validate_options(options)

    return options

def pangenome_config_overrides(options, config_node):
    """ push the cpu options into the config, and sort out the minigraph cores.  shared with
    cactus-panpatch """
    # a config that cannot run should fail here, not after construction.  zipAlleles with --inGAF
    # is only a problem when the --inGFA graph gets genomes added (and so zipped), which is not
    # known until its SN tags are read: minigraph_construct_run checks it before constructing
    check_graph_rewrite_config(config_node)
    check_overlap_filter_config(config_node)
    minigraph_map_batch_config(config_node)
    short_block_identity(findRequiredNode(config_node, "graphmap"))
    if getOptionalAttrib(findRequiredNode(config_node, "graphmap"), "telomereAnchors", typeFn=bool, default=False):
        config_motifs(findRequiredNode(config_node, "graphmap"))
    if options.mapCores is not None:
        findRequiredNode(config_node, "graphmap").attrib["cpu"] = str(options.mapCores)
    mg_cores = getOptionalAttrib(findRequiredNode(config_node, "graphmap"), "cpu", typeFn=int, default=1)
    if options.batchSystem.lower() in ['single_machine', 'singleMachine']:
        mg_cores = min(mg_cores, cactus_cpu_count(), int(options.maxCores) if options.maxCores else sys.maxsize)
        findRequiredNode(config_node, "graphmap").attrib["cpu"] = str(mg_cores)

    if options.batchSystem.lower() in ['single_machine', 'singleMachine']:
        if not options.mgCores:
            options.mgCores = sys.maxsize
        options.mgCores = min(options.mgCores, cactus_cpu_count(), int(options.maxCores) if options.maxCores else sys.maxsize)
    else:
        if not options.mgCores:
            raise RuntimeError("--mgCores required run *not* running on single machine batch system")

    if options.collapse:
        findRequiredNode(config_node, "graphmap").attrib["collapse"] = 'all'
    if getattr(options, 'pinEnds', False):
        findRequiredNode(config_node, "graphmap").attrib["endPins"] = "1"

    # with --mgSplit, each chromosome's second-pass graph is built against the whole primary
    # reference unless <graphmap_split wholeGenomeRef="0">; the workflow reads the result
    options.mgSplitWholeGenomeRef = getattr(options, 'mgSplit', False) and getOptionalAttrib(
        findRequiredNode(config_node, "graphmap_split"), "wholeGenomeRef", typeFn=bool, default=True)
    # and its first pass bins contigs by k-mers, mapping only those that leaves, unless
    # <graphmap_split kmerBinning="0">
    options.mgSplitKmerBin = getattr(options, 'mgSplit', False) and getOptionalAttrib(
        findRequiredNode(config_node, "graphmap_split"), "kmerBinning", typeFn=bool, default=True)

    # written here, before the --mgSplit deep-copy below, so that the one flag reaches all three
    # consumers: gaffilter -i in cactus-graphmap, and the filter_paf line filter in both
    # cactus-graphmap-split and cactus-align
    if options.minIdentity is not None:
        findRequiredNode(config_node, "graphmap").attrib["minIdentity"] = str(options.minIdentity)

    graphmap_join_config_overrides(options, config_node)

def main():
    parser = Job.Runner.getDefaultArgumentParser()
    add_cactus_toil_options(parser)

    parser.add_argument("seqFile", help = "Seq file (will be modified if necessary to include graph Fasta sequence)")
    parser.add_argument("--outDir", help = "Output directory", required=True)
    parser.add_argument("--outName", help = "Output name (without extension)", required=True)
    parser.add_argument("--reference", required=True, nargs='+', type=str, help = "Reference event name(s). The first will be the \"true\" reference and will be left unclipped and uncollapsed. It also should have been used with --reference in all upstream commands. Other names will be promoted to reference paths in vg")

    pangenome_options(parser)

    # cactus-graphmap-join options
    graphmap_join_options(parser)

    options = parser.parse_args()

    options = pangenome_validate_options(options)

    logger.info('Cactus Command: {}'.format(' '.join(sys.argv)))
    logger.info('Cactus Commit: {}'.format(cactus_commit))
    start_time = timeit.default_timer()

    with Toil(options) as toil:
        importSingularityImage(options)
        #Run the workflow
        if options.restart:
            toil.restart()
        else:
            # load up the seqfile
            config_node = ET.parse(options.configFile).getroot()
            config_wrapper = ConfigWrapper(config_node)
            config_wrapper.substituteAllPredefinedConstantsWithLiterals(options)
            # from here on options.lastTrain is the config's say, not the deprecated flag's.
            # --scoresFile turns it off, as a trained model would only be overridden by it
            options.lastTrain = last_train_enabled(options, config_node)
            graph_event = getOptionalAttrib(findRequiredNode(config_node, "graphmap"), "assemblyName", default="_MINIGRAPH_")

            # load the seqfile
            seqFile = SeqFile(options.seqFile, pangenome=True, dot_haplotypes=config_wrapper.getDotHaplotypes())
            input_seq_map = seqFile.pathMap
            raw_input_seq_order = seqFile.seqOrder

            # validate the sample names
            options.reference = check_sample_names(input_seq_map.keys(), options.reference, config_wrapper.getDotHaplotypes())
            graphmap_join_resolve_references(options, config_wrapper.getDotHaplotypes(), references_resolved=True)

            # make sure the reference is first
            input_seq_order = [options.reference[0]]
            for seq in raw_input_seq_order:
                if seq != options.reference[0]:
                    input_seq_order.append(seq)
            
            # apply cpu override
            pangenome_config_overrides(options, config_node)

            #import the reference collapse paf
            ref_collapse_paf_id = None
            if options.collapseRefPAF:
                ref_collapse_paf_id = toil.importFile(makeURL(options.collapseRefPAF))
                assert options.reference
                findRequiredNode(config_node, "graphmap").attrib["collapse"] = 'reference'

            #import the .train file
            last_scores_id = None
            if options.scoresFile:
                last_scores_id = toil.importFile(makeURL(options.scoresFile))

            #import the pangenome being extended
            in_gfa_id, in_gaf_id = None, None
            if options.inGFA:
                if '://' not in options.inGFA:
                    options.inGFA = os.path.abspath(options.inGFA)
                in_gfa_id = toil.importFile(makeURL(options.inGFA))
                if options.inGAF and not options.remap:
                    if '://' not in options.inGAF:
                        options.inGAF = os.path.abspath(options.inGAF)
                    in_gaf_id = toil.importFile(makeURL(options.inGAF))

            #import the sequences
            input_seq_id_map = {}
            input_path_map = {}
            leaves = set([seqFile.tree.getName(node) for node in seqFile.tree.getLeaves()])
            for (genome, seq) in input_seq_map.items():
                if genome != graph_event and genome in leaves:
                    seq = makeURL(seq)
                    input_seq_id_map[genome] = toil.importFile(seq)
                    input_path_map[genome] = seq
                elif genome in input_seq_order:
                    input_seq_order.remove(genome)                    
            
            toil.start(Job.wrapJobFn(pangenome_end_to_end_workflow, options, config_wrapper, input_seq_id_map, input_path_map, input_seq_order, ref_collapse_paf_id, last_scores_id,
                                     in_gfa_id=in_gfa_id, in_gaf_id=in_gaf_id, walltime=cactus_walltime()))
        
    end_time = timeit.default_timer()
    run_time = end_time - start_time
    logger.info("cactus-pangenome has finished after {} seconds".format(run_time))

def export_minigraph_wrapper(job, options, sv_gfa_id, sv_gfa_path, last_scores_id,
                             input_pansn_gfa_id=None, rewrite_artifacts=None):
    """ export the GFA from minigraph.  sv_gfa_id is the zipped graph when zipAlleles is on, the same
    graph the rest of the pipeline maps against; the graph as minigraph built it, the report and any
    walks GAF go beside it """
    out_gfa_path = os.path.join(options.outDir, os.path.basename(sv_gfa_path))
    job.fileStore.exportFile(sv_gfa_id, makeURL(out_gfa_path))
    export_rewrite_artifacts(job.fileStore, out_gfa_path, input_pansn_gfa_id, rewrite_artifacts)
    if last_scores_id:
        scores_path = makeURL(os.path.join(options.outDir, options.outName + '.train'))
        job.fileStore.exportFile(last_scores_id, makeURL(os.path.join(options.outDir, os.path.basename(scores_path))))        

def export_graphmap_wrapper(job, options, paf_id, paf_path, gaf_id, unfiltered_paf_id, paf_filter_log, junctions_id=None):
    """ export the PAF file from minigraph """
    paf_path = os.path.join(options.outDir, os.path.basename(paf_path))
    job.fileStore.exportFile(paf_id, makeURL(paf_path))
    if gaf_id:
        gaf_name = os.path.splitext(os.path.basename(paf_path))[0] + '.gaf.gz'
        job.fileStore.exportFile(gaf_id, makeURL(os.path.join(options.outDir, gaf_name)))
    if unfiltered_paf_id:
        job.fileStore.exportFile(unfiltered_paf_id, makeURL(paf_path + '.unfiltered.gz'))
        job.fileStore.exportFile(paf_filter_log, makeURL(paf_path + '.filter.log'))        
    if junctions_id:
        job.fileStore.exportFile(junctions_id, makeURL(paf_path + '.junctions.tsv'))
    export_delfilter_warnings(job.fileStore, [paf_filter_log], delfilter_warning_url(options))

def delfilter_warning_url(options):
    """ the deletion filter's warnings go at the top level, where they will be seen.  not <outName>.WARNING:
    the join writes that one, and would overwrite them """
    return os.path.join(options.outDir, '{}.delFilter.WARNING'.format(options.outName))

def update_seqfile(job, options, seq_id_map, seq_path_map, seq_order, gfa_fa_id, gfa_fa_path, graph_event):
    """ put the minigraph gfa.fa file into the seqfile and export both """
    work_dir = job.fileStore.getLocalTempDir()    
    seq_id_map[graph_event] = gfa_fa_id
    seq_path_map[graph_event] = gfa_fa_path
    local_seqfile = os.path.join(work_dir, 'seqfile.txt')
    with open(local_seqfile, 'w') as seqfile:
        for sample in seq_order:
            seqfile.write('{}\t{}\n'.format(pangenome_seqfile_name(sample), seq_path_map[sample]))
        seqfile.write('{}\t{}\n'.format(graph_event, gfa_fa_path))            
    job.fileStore.exportFile(job.fileStore.writeGlobalFile(local_seqfile), makeURL(os.path.join(options.outDir, os.path.basename(options.seqFile))))
    job.fileStore.exportFile(gfa_fa_id, makeURL(os.path.join(options.outDir, os.path.basename(gfa_fa_path))))

    seq_name_map = {}
    for sample,seq_path in seq_path_map.items():
        seq_name_map[sample] = os.path.basename(seq_path)
    return seq_id_map, seq_path_map, seq_name_map

def phony_chromfile(job, options, paf_path):
    """ make a one-chromosome chromfile, used to bypass split workflow while keeping interface unchanged"""
    work_dir = job.fileStore.getLocalTempDir()        
    # note: this is the same path used in update_seqfile()
    seqfile_path = makeURL(os.path.join(options.outDir, os.path.basename(options.seqFile)))
    # note: this is the same path used in export_graphmap_wrapper()
    paf_path = makeURL(os.path.join(options.outDir, os.path.basename(paf_path)))
    chromfile_path = os.path.join(options.outDir, 'chromfile.txt')        
    with open(chromfile_path, 'w') as chromfile:
        chromfile.write('all\t{}\t{}'.format(seqfile_path, paf_path))
    return chromfile_path

def split_reference_ids(job, seq_id_map, references):
    """ separate the whole-genome reference fastas from everything else, so mgSplitWholeGenomeRef
    can hold them back from the post-split cleanup and build the second-pass minigraphs against them.

    only --reference[0] belongs here, and putting a secondary reference in is a decomposition bug.
    everything the split produces is binned to exactly one chromosome; reference[0] is exempt only
    because it *defines* the chromosomes, entering minigraph first and so carrying rank 0 everywhere.
    a whole-genome input at rank > 0 is not chromosome-assigned, and rgfa-split bins its segments by
    the reference contig they align to -- so CHM13's chr13 sequence lands in chr21's subproblem on
    acrocentric homology while its own chr13 subproblem keeps the rest.  the same contig then exists
    in two per-chromosome graphs, at whichever rank the mash ordering gave that construct, and
    merge_sv_gfa (which renumbers segment ids but not ranks) emits it with conflicting SR:i:.
    observed on a 459-genome GRCh38 run: 5 CHM13 contigs, e.g. CHM13#0#chr13 at rank 192 in chr13
    and 335 in chr21.  samples never do this -- they come in pre-split by chromosome, and the
    off-chromosome part of a sample contig is dropped rather than kept in a second subproblem.

    they are already sanitized, as are the per-chromosome fastas the second pass reads alongside them,
    which the split cut from them.  every chromosome shares one file id here, which is why they are held
    back from the cleanup that follows the split rather than cleaned up with each chromosome """
    refs = set(references)
    return {k: v for k, v in seq_id_map.items() if k in refs}, \
           {k: v for k, v in seq_id_map.items() if k not in refs}

def export_split_wrapper(job, wf_output, out_dir, config_node):
    """ toil job wrapper for cactus_graphmap_split's exporter: the files go out in child jobs, one per reference
    contig """
    if not out_dir.startswith('s3://') and not os.path.isdir(out_dir):
        os.makedirs(out_dir)
    export_split_data(job.fileStore, wf_output[0], wf_output[1], wf_output[2], wf_output[3], out_dir, config_node,
                      export_job=job)

def import_minigraph_batch_wrapper(job, options, config_wrapper, chromfile_path, split_id_map=None):
    """ import some data for minigraph batch from the graphmap split chromfile.  split_id_map is the split's
    chrom -> {'fa' : event -> fasta id, ...}: its fastas carry the size they have uncompressed (FastaFileID),
    which the imports of the same files are given, as everything downstream sizes itself by it """
    input_seqfiles = read_chromfile(chromfile_path)
    input_map = minigraph_construct_import_sequences(options, config_wrapper, input_seqfiles, job.fileStore)
    for chrom, (seq_id_map, seq_order) in input_map.items():
        split_fa_ids = split_id_map[chrom].get('fa', {}) if split_id_map and chrom in split_id_map else {}
        for event, fa_id in seq_id_map.items():
            if event in split_fa_ids:
                seq_id_map[event] = FastaFileID.with_raw_size(fa_id, fasta_raw_size(split_fa_ids[event]))
    return input_seqfiles, input_map
            
def export_minigraph_batch_wrapper(job, options, config_node, input_seqfiles, input_seqid_map, minigraph_batch_results,
                                   scores_id=None):
    """ export the output dictionary from minigraph batch construction.  scores_id is a model to use
    for every chromosome (from --scoresFile), in place of the ones they trained """
    out_dir = os.path.join(options.outDir, 'chrom-minigraph')
    if not out_dir.startswith('s3://') and not os.path.isdir(out_dir):
        os.makedirs(out_dir)

    # save to disk
    options.outputGFA = out_dir
    export_minigraph_construct_output(options, input_seqfiles, minigraph_batch_results, job.fileStore)

    # minigraph_batch_results:  chrom-> (gfa_id, pansn_gfa_id, input_pansn_gfa_id, rewrite_artifacts, train_id)
    # filter out the pansn gfas (they were exported above) and continue with the
    # regualar gfas
    output_dict = {}
    pansn_gfas = []
    unpruned_pansn_gfas = {}
    output_file_ids = []
    output_file_maps = []
    scores_id_map = {} # chrom -> the scoring model its mapping uses
    for chrom, val in minigraph_batch_results.items():
        # output_dict maps chrom -> seq_id_map, gfa_id, ref_collapse_paf_id, seqfile, gfa
        output_dict[chrom] = (input_seqid_map[chrom][0], val[0], None, input_seqfiles[chrom][0], 
                              os.path.join(out_dir, chrom + '.sv.gfa.gz'))
        output_file_maps += [input_seqid_map[chrom][0]]
        output_file_ids += [val[0]]
        if options.mgSplitWholeGenomeRef:
            # this graph still carries the whole reference, so the join gets the pruned one the
            # separation pass makes.  it's kept as the fallback for a chromosome that pass bypasses,
            # and export_pruned_minigraph_gfa_wrapper frees whichever copies go unused
            unpruned_pansn_gfas[chrom] = val[1]
        else:
            pansn_gfas += [val[1]]
        # a model borrowed by other chromosomes is one file id, so it's only listed (and deleted) once
        if options.lastTrain and val[4] and val[4] not in output_file_ids:
            output_file_ids += [val[4]]
        if scores_id or val[4]:
            scores_id_map[chrom] = scores_id if scores_id else val[4]
    return output_dict, output_file_maps, output_file_ids, pansn_gfas, unpruned_pansn_gfas, scores_id_map

def export_graphmap_batch_wrapper(job, options, config_node, graphmap_batch_results, input_seqfiles):
    """ export the graphmap results, which are another chromfile alongside new seqfiles and a bunch
    of paf stuff"""
    out_dir = os.path.join(options.outDir, 'chrom-graphmap')
    if not out_dir.startswith('s3://') and not os.path.isdir(out_dir):
        os.makedirs(out_dir)

    # save to disk
    options.outputPAF = out_dir
    # we set this so that the .train files can be carried over from the minigraph chromfile
    options.seqFile = os.path.join(options.outDir, 'chrom-minigraph', 'chromfile.mg.txt')
    export_graphmap_output(options, config_node, input_seqfiles, graphmap_batch_results, job.fileStore,
                           warning_url=delfilter_warning_url(options))

    chromfile_path = os.path.join(out_dir, 'chromfile.gm.txt')

    # put these in easy to delete lists
    output_list = []
    for chrom, gm_output in graphmap_batch_results.items():
        #chrom -> paf_id, gfa_fa_id, gaf_id, unfiltered_paf_id, paf_filter_log, paf_was_filtered, junctions_id,
        # separate_log_id.  anything past that is the pruned PanSN GFA the join has yet to merge: leave it alone
        for fid in gm_output[:8]:
            if fid and fid != True:
                output_list.append(fid)

    return output_list, chromfile_path    
    
def export_pruned_minigraph_gfa_wrapper(job, options, graphmap_batch_results, unpruned_pansn_gfas):
    """ with mgSplitWholeGenomeRef the per-chromosome graph is only chromosome-only once the
    separation pass has cut the rest of the reference out of it, so it's written here rather than in
    export_minigraph_batch_wrapper.  same paths chromfile.mg.txt already names """
    out_dir = os.path.join(options.outDir, 'chrom-minigraph')
    if not out_dir.startswith('s3://') and not os.path.isdir(out_dir):
        os.makedirs(out_dir)
    pansn_gfa_ids = []
    unused_ids = []
    for chrom, gm_output in sorted(graphmap_batch_results.items()):
        pansn_gfa_id = gm_output[8] if len(gm_output) > 8 else None
        if pansn_gfa_id:
            unused_ids.append(unpruned_pansn_gfas.get(chrom))
        else:
            # the separation pass bypassed this chromosome -- a single-contig reference has nothing
            # off-chromosome to prune -- so the graph as built is already the right one
            pansn_gfa_id = unpruned_pansn_gfas.get(chrom)
        if not pansn_gfa_id:
            # chromfile.mg.txt already names this path, and graphmap-join is about to merge whatever
            # is here, so a chromosome silently missing its graph would leave both wrong
            raise RuntimeError('no minigraph GFA to publish for {}: neither the separation pass nor '
                               'the construction it prunes produced one'.format(chrom))
        job.fileStore.exportFile(pansn_gfa_id, makeURL(os.path.join(out_dir, chrom + '.sv.gfa.gz')))
        pansn_gfa_ids.append(pansn_gfa_id)
    # the whole-genome graphs the pruned ones replaced.  freed from a follow-on rather than inline so
    # a retry of this job doesn't trip over its own delete
    if unused_ids:
        job.addFollowOnJobFn(clean_jobstore_files, file_ids=unused_ids, allow_none=True,
                             walltime=cactus_walltime())
    return pansn_gfa_ids

def make_batch_align_jobs_wrapper(job, options, chromfile_path, config_wrapper, last_scores_id):
    """ toil job wrapper for make_batch_align_jobs from cactus_align """
    work_dir = job.fileStore.getLocalTempDir()
    local_chromfile_path = os.path.join(work_dir, 'chromfile.txt')
    chromfile_id = job.fileStore.importFile(makeURL(chromfile_path))
    job.fileStore.readGlobalFile(chromfile_id, local_chromfile_path)
    options.seqFile = local_chromfile_path
    options.scoresFile = None
    if last_scores_id:
        # note: this must be the same as file used in export_minigraph_wrapper()
        scores_path = makeURL(os.path.join(options.outDir, options.outName + '.train'))
        options.scoresFile = scores_path
    align_jobs = make_batch_align_jobs(options, job.fileStore, job.fileStore, config_wrapper)
    return align_jobs
    
def export_align_wrapper(job, options, results_dict):
    """ toil job wrapper for exporting from cactus_align """
    vg_ids = []
    vg_paths = []
    hal_ids = []
    hal_paths = []
    chrom_dir = os.path.join(options.outDir, 'chrom-alignments')
    if not chrom_dir.startswith('s3://') and not os.path.isdir(chrom_dir):
        os.makedirs(chrom_dir)

    for chrom, results in sorted(results_dict.items()):
        hal_path = makeURL(os.path.join(chrom_dir, '{}.hal'.format(chrom)))
        vg_path = makeURL(os.path.join(chrom_dir, '{}{}.vg'.format(chrom, RAW_VG_SUFFIX)))
        # the hal paths are still needed (downstream code assumes there's one per vg), but there's
        # no point writing the files themselves out if we're not going to make a hal (cactus-panpatch)
        if not options.noHal:
            job.fileStore.exportFile(results[0], hal_path)
        job.fileStore.exportFile(results[1], vg_path)
        hal_ids.append(results[0])
        hal_paths.append(hal_path)
        vg_ids.append(results[1])
        # the join gets the file ids directly, and only ever uses these paths to name its outputs,
        # so hand it the untagged name (as cactus-graphmap-join does with its own inputs)
        vg_paths.append(makeURL(os.path.join(chrom_dir, '{}.vg'.format(chrom))))

    join_options = options
    join_options.hal = hal_paths
    join_options.vg = vg_paths

    return join_options, vg_ids, hal_ids

def export_join_wrapper(job, options, wf_output, contig_sizes_id=None):
    """ toil join wrapper for cactus_graphmap_join """
    export_join_data(job.fileStore, options, wf_output[0], wf_output[1], wf_output[2], wf_output[3], wf_output[4], wf_output[5],
                     wf_output[6])
    # the baseline table is exported alongside the report so that a later standalone
    # cactus-graphmap-join can be given it with --inputContigSizes
    if contig_sizes_id:
        # top level rather than in stats/: it is an intermediate of the pipeline, not a report,
        # and it is what --inputContigSizes wants handed back to it
        sizes_path = os.path.join(options.outDir, '{}.input-contig-sizes.tsv.gz'.format(options.outName))
        job.fileStore.exportFile(contig_sizes_id, makeURL(sizes_path))

def pangenome_end_to_end_workflow(job, options, config_wrapper, seq_id_map, seq_path_map, seq_order, ref_collapse_paf_id,
                                  last_scores_id, in_gfa_id=None, in_gaf_id=None):
    """ chain the entire workflow together, doing exports after each step to mitigate annoyance of failures """
    root_job = Job(walltime=cactus_walltime())
    job.addChild(root_job)
    config_node = config_wrapper.xmlRoot
    # a cactus-gfa-tools without the exact overlap filter would otherwise only fail once construction
    # is done and the mapping starts
    check_overlap_filter_tools(config_node)
    if options.mgSplitKmerBin:
        check_kmer_bin_tool()

    # Every file this pipeline exports -- the GFA, the PAF, the seqfile, the whole join output --
    # is produced by a job further down and reaches its export site as a promise, which has no
    # size.  The assemblies that went in are the one real size we have here, and since the
    # pangenome collapses the sequence they share, every one of those outputs is smaller than
    # their total.  So it is used as the bound for the export jobs' I/O below: generous for the
    # small ones, but these run once per workflow, and the alternative is guessing.  The two jobs
    # that pull the split tree back into the jobstore (import_minigraph_batch_wrapper and
    # make_batch_align_jobs_wrapper) move the same sequence in the other direction, so they use it
    # too.
    input_seq_bytes = sum(seq_id.size for seq_id in seq_id_map.values())

    # make sure this is done up front
    root_job = vcflib_checks(root_job, options, config_node)
    
    # sanitize headers (once here, skip in all workflows below)
    sanitize_job = root_job.addFollowOnJobFn(sanitize_fasta_headers, seq_id_map, pangenome=True, bgzip=True, walltime=cactus_walltime())
    seq_id_map = sanitize_job.rv()

    # snapshot the input contig sizes while the sanitized fastas still exist: they are the baseline
    # the exclusion report measures the output graphs against, and they are cleaned out of the
    # jobstore once splitting is done.  it is made a child of the minigraph construction job below,
    # so it runs alongside construction (rather than holding it up: 12 min in the HPRC v2.1 run)
    # but still finishes before anything that follows construction, that cleanup included.
    # the graph event isn't in seq_id_map yet -- update_seqfile adds it further down.
    # skipped when the join output is discarded (cactus-panpatch), where no report is written and
    # this would be one faidx per genome for nothing.
    contig_sizes_id = None
    sizes_job = None
    if not options.noJoinExport:
        sizes_job = Job.wrapJobFn(contig_sizes_job, seq_id_map,
                                  getOptionalAttrib(findRequiredNode(config_node, "graphmap"), "assemblyName",
                                                    default="_MINIGRAPH_"), walltime=cactus_walltime())
        contig_sizes_id = sizes_job.rv()

    assert type(options.reference) == list

    # cactus_minigraph
    # with --mgSplit the whole-genome pass is a means to an end: cactus-minigraph runs --refOnly, so
    # its graph holds the references alone and the mappings below are against that graph.  The real
    # per-chromosome graphs and mappings land in chrom-minigraph/ and chrom-graphmap/, and at the end
    # of the run cactus-graphmap-join merges the former back onto <outName>.sv.gfa.gz.  Published
    # under the plain name these first-pass files would be silently replaced by, or left beside, a
    # graph they do not describe -- so they get a prefix that says what they are
    first_pass_name = options.outName + ('.refonly' if options.mgSplit else '')
    sv_gfa_path = os.path.join(options.outDir, first_pass_name + '.sv.gfa.gz')

    options.batch = False
    options.refOnly = False
    mg_options = copy.deepcopy(options)
    mg_options.refOnly = options.mgSplit
    if mg_options.refOnly:
        mg_options.lastTrain = False
    # With --mgSplit, the whole-genome graphmap only feeds rgfa-split for chromosome
    # binning; the per-chrom graphmap/align below produce the real alignments and
    # apply default filters.  Deep-copy and relax the splitting-stage config so
    # the per-chrom branch still sees defaults.
    if options.mgSplit:
        split_config_node = copy.deepcopy(config_node)
        apply_mgsplit_filter_overrides(split_config_node)
        if options.mgSplitKmerBin:
            # what this pass maps is then pools of the contigs k-mer binning left, which there is no sense in
            # self-aligning.  its self-alignments only ever reach its own split, which the second pass does
            # not read
            findRequiredNode(split_config_node, "graphmap").attrib["collapse"] = "none"
        split_config_wrapper = ConfigWrapper(split_config_node)
    else:
        split_config_node = config_node
        split_config_wrapper = config_wrapper
    # scores_id: a --scoresFile model, for the mapping zipWalks="gaf" runs before the zip
    minigraph_job = sanitize_job.addFollowOnJobFn(minigraph_construct_workflow, mg_options, split_config_node, seq_id_map, seq_order, sv_gfa_path, sanitize=False,
                                                  in_gfa_id=in_gfa_id, scores_id=last_scores_id, walltime=cactus_walltime())
    if sizes_job:
        minigraph_job.addChild(sizes_job)
    sv_gfa_id = minigraph_job.rv(0)
    pansn_sv_gfa_id = minigraph_job.rv(1)
    if not last_scores_id:
        # index 4: minigraph_construct_workflow returns
        # (gfa, pansn_gfa, input_pansn_gfa, rewrite_artifacts, train)
        last_scores_id = minigraph_job.rv(4)
    # only build reference graph on first pass when doing minigraph-by-chrom pipeline
    minigraph_wrapper_job = minigraph_job.addFollowOnJobFn(export_minigraph_wrapper, options, pansn_sv_gfa_id, sv_gfa_path, last_scores_id,
                                                           input_pansn_gfa_id=minigraph_job.rv(2),
                                                           rewrite_artifacts=minigraph_job.rv(3),
                                                           walltime=cactus_walltime(0, io_bytes=2 * input_seq_bytes))

    # cactus_graphmap
    paf_path = os.path.join(options.outDir, first_pass_name + '.paf')
    gfa_fa_path = os.path.join(options.outDir, first_pass_name + '.sv.gfa.fa.gz')
    options.minigraphGFA = sv_gfa_path
    options.outputFasta = gfa_fa_path
    graph_event = getOptionalAttrib(findRequiredNode(config_node, "graphmap"), "assemblyName", default="_MINIGRAPH_")
    gm_options = copy.deepcopy(options)
    if options.mgSplit:
        gm_options.collapse = False
    # with k-mer binning, only the contigs it leaves are mapped.  it needs nothing but the sequences, so it
    # runs alongside the construction of the graph they are mapped to
    map_seq_id_map = seq_id_map
    kmer_bin_job = None
    kmer_bins = None
    if options.mgSplitKmerBin:
        kmer_bin_job = sanitize_job.addFollowOnJobFn(kmer_bin_workflow, split_config_wrapper, seq_id_map, options.reference[0],
                                                     options.permissiveContigFilter, walltime=cactus_walltime())
        map_seq_id_map, kmer_bins = kmer_bin_job.rv(0), kmer_bin_job.rv(1)
    # with --mgSplit this is the reference-only splitting pass, which trains no model: it only gets one from --scoresFile
    graphmap_job = Job.wrapJobFn(minigraph_workflow, gm_options, split_config_wrapper, map_seq_id_map, sv_gfa_id, graph_event, False,
                                 None if options.mgSplitKmerBin else ref_collapse_paf_id, pansn_gfa_input=False,
                                 in_gaf_id=in_gaf_id, scores_id=last_scores_id, walltime=cactus_walltime())
    minigraph_wrapper_job.addFollowOn(graphmap_job)
    if kmer_bin_job:
        kmer_bin_job.addFollowOn(graphmap_job)
    paf_id, gfa_fa_id, gaf_id, unfiltered_paf_id, paf_filter_log = graphmap_job.rv(0), graphmap_job.rv(1), graphmap_job.rv(2), graphmap_job.rv(3), graphmap_job.rv(4)
    graphmap_export_job = graphmap_job.addFollowOnJobFn(export_graphmap_wrapper, options, paf_id, paf_path, gaf_id, unfiltered_paf_id, paf_filter_log,
                                                        junctions_id=graphmap_job.rv(6),
                                                        walltime=cactus_walltime(0, io_bytes=2 * input_seq_bytes))

    # we need to update the seqfile with the phonied in minigraph event
    update_seqfile_job = graphmap_export_job.addFollowOnJobFn(update_seqfile, options, seq_id_map, seq_path_map, seq_order, gfa_fa_id, gfa_fa_path, graph_event,
                                                              walltime=cactus_walltime(0, io_bytes=2 * input_seq_bytes))
    seq_id_map, seq_path_map, seq_name_map = update_seqfile_job.rv(0), update_seqfile_job.rv(1), update_seqfile_job.rv(2)

    if options.noSplit:
        # we phony in the entire alignment as one chromsome called 'all'
        phony_chromfile_job = update_seqfile_job.addFollowOnJobFn(phony_chromfile, options, paf_path, walltime=cactus_walltime())
        chromfile_path = phony_chromfile_job.rv()
        split_export_job = phony_chromfile_job
        # nothing is binned or dropped without a split, so the exclusion report has no split log
        # to attribute causes with
        split_log_id = None
        split_id_map = None
    else:
        # cactus_graphmap_split
        split_job = update_seqfile_job.addFollowOnJobFn(graphmap_split_workflow, options, split_config_wrapper, seq_id_map, seq_name_map, sv_gfa_id,
                                                        sv_gfa_path, paf_id, paf_path, sanitize=False, pansn_gfa_input=False,
                                                        kmer_bins=kmer_bins, walltime=cactus_walltime())
        wf_output = split_job.rv()
        split_log_id = split_job.rv(2)
        # each chromosome's files, its fastas carrying the size they have uncompressed
        split_id_map = split_job.rv(1)
        split_out_path = os.path.join(options.outDir, 'chrom-subproblems')
        # the sequences themselves are exported by its children, which size their own walltimes
        split_export_job = split_job.addFollowOnJobFn(export_split_wrapper, wf_output, split_out_path, split_config_wrapper,
                                                      walltime=cactus_walltime())
        chromfile_path = os.path.join(split_out_path, 'chromfile.txt')

    # with mgSplitWholeGenomeRef the second pass builds each chromosome's graph against the whole
    # reference, so hold the (already sanitized) reference fastas back from the cleanup just below
    wg_ref_id_map = None
    clean_seq_id_map = seq_id_map
    if options.mgSplitWholeGenomeRef:
        split_ref_job = split_export_job.addFollowOnJobFn(split_reference_ids, seq_id_map, options.reference[:1],
                                                          walltime=cactus_walltime())
        wg_ref_id_map, clean_seq_id_map = split_ref_job.rv(0), split_ref_job.rv(1)
        split_export_job = split_ref_job

    # clean out some jobstore files we no longer need
    clean_id_maps = [clean_seq_id_map] if not options.noSplit else []
    if options.mgSplitKmerBin:
        # the fastas of the contigs k-mer binning left for mapping
        clean_id_maps.append(map_seq_id_map)
    clean_jobstore_job = split_export_job.addFollowOnJobFn(clean_jobstore_files, file_id_maps=clean_id_maps if clean_id_maps else None,
                                                           file_ids=[sv_gfa_id, paf_id], walltime=cactus_walltime())

    options.batch = True
    minigraph_pansn_sv_gfa_ids = []
    if options.mgSplit:
        # rerun cactus_minigraph but on a per-chromosome basis
        # the fastas are not sanitized again: they were cut from the sanitized genomes by the split
        minigraph_batch_import_job = clean_jobstore_job.addFollowOnJobFn(import_minigraph_batch_wrapper, options, config_wrapper,
                                                                         chromfile_path, split_id_map,
                                                                         walltime=cactus_walltime(0, io_bytes=2 * input_seq_bytes))
        input_seqfiles = minigraph_batch_import_job.rv(0)
        input_map = minigraph_batch_import_job.rv(1)
        options.outputGFA=''
        minigraph_batch_job = minigraph_batch_import_job.addFollowOnJobFn(minigraph_construct_batch_workflow, options, config_node,
                                                            input_map, None,  sanitize=False,
                                                            construct_ref_id_map=wg_ref_id_map,
                                                            scores_id=last_scores_id if options.scoresFile else None,
                                                            walltime=cactus_walltime())
        minigraph_batch_results = minigraph_batch_job.rv()
        minigraph_batch_export_job = minigraph_batch_job.addFollowOnJobFn(export_minigraph_batch_wrapper, options, config_node,
                                                                          input_seqfiles, input_map, minigraph_batch_results,
                                                                          scores_id=last_scores_id if options.scoresFile else None,
                                                                          walltime=cactus_walltime(0, io_bytes=2 * input_seq_bytes))

        # now rerun cactus_graphmap but on a per-chromosome bassis
        graphmap_input_dict = minigraph_batch_export_job.rv(0)
        minigraph_output_maps = minigraph_batch_export_job.rv(1)
        minigraph_output_ids = minigraph_batch_export_job.rv(2)
        minigraph_pansn_sv_gfa_ids = minigraph_batch_export_job.rv(3)
        unpruned_pansn_sv_gfa_map = minigraph_batch_export_job.rv(4)
        graphmap_batch_job = minigraph_batch_export_job.addFollowOnJobFn(minigraph_batch_workflow, options, config_wrapper,
                                                                         graphmap_input_dict, graph_event, sanitize=False,
                                                                         pansn_gfa_input=False,
                                                                         scores_id_map=minigraph_batch_export_job.rv(5),
                                                                         walltime=cactus_walltime())
        # hold the contigs of any multi-reference-contig bin apart.  the export has to be chained
        # onto this job, not onto graphmap_batch_job alongside it, or it runs while the separation
        # pass's children are still going and reads their promises unresolved
        separate_job = add_separate_ref_contigs_job(graphmap_batch_job, options, config_wrapper, graphmap_input_dict)
        graphmap_batch_results = separate_job.rv()
        prev_batch_job = separate_job
        if options.mgSplitWholeGenomeRef:
            # that pass is what cut the rest of the reference out of each chromosome's graph, so the
            # published .sv.gfa.gz files only exist to write once it's done
            pruned_gfa_export_job = separate_job.addFollowOnJobFn(export_pruned_minigraph_gfa_wrapper, options,
                                                                  graphmap_batch_results, unpruned_pansn_sv_gfa_map,
                                                                  walltime=cactus_walltime(0, io_bytes=2 * input_seq_bytes))
            minigraph_pansn_sv_gfa_ids = pruned_gfa_export_job.rv()
            prev_batch_job = pruned_gfa_export_job
        graphmap_batch_export_job = prev_batch_job.addFollowOnJobFn(export_graphmap_batch_wrapper, options, config_node,
                                                                        graphmap_batch_results, input_seqfiles,
                                                                        walltime=cactus_walltime(0, io_bytes=2 * input_seq_bytes))
        graphmap_file_ids = graphmap_batch_export_job.rv(0)
        chromfile_path = graphmap_batch_export_job.rv(1)
        # clean out the jobstore, as cactus_align reads everything from disk
        clean_jobstore_job = graphmap_batch_export_job.addFollowOnJobFn(clean_jobstore_files, file_ids=graphmap_file_ids, walltime=cactus_walltime())
        clean_jobstore_job = clean_jobstore_job.addFollowOnJobFn(clean_jobstore_files, file_id_maps=minigraph_output_maps,
                                                                 file_ids=minigraph_output_ids, allow_none=True, walltime=cactus_walltime())
        if options.mgSplitWholeGenomeRef:
            # the whole-genome reference fastas held back above: every construct that wanted them
            # has long since run by here
            clean_jobstore_job = clean_jobstore_job.addFollowOnJobFn(clean_jobstore_files,
                                                                     file_id_maps=[wg_ref_id_map], allow_none=True,
                                                                     walltime=cactus_walltime())
        
    # cactus_align
    options.scoresFromChromfile = options.lastTrain and options.mgSplit
    align_jobs_make_job = clean_jobstore_job.addFollowOnJobFn(make_batch_align_jobs_wrapper, options, chromfile_path, config_wrapper,
                                                              last_scores_id,
                                                              walltime=cactus_walltime(0, io_bytes=2 * input_seq_bytes))
    
    align_jobs = align_jobs_make_job.rv()
    align_job = align_jobs_make_job.addFollowOnJobFn(batch_align_jobs, align_jobs, walltime=cactus_walltime())
    results_dict = align_job.rv()
    align_export_job = align_job.addFollowOnJobFn(export_align_wrapper, options, results_dict,
                                                  walltime=cactus_walltime(0, io_bytes=2 * input_seq_bytes))
    join_options, vg_ids, hal_ids = align_export_job.rv(0), align_export_job.rv(1), align_export_job.rv(2)

    # cactus_graphmap_join
    # if we're not making a hal (cactus-panpatch), skip the merge. it's the only thing that reads
    # hal_ids, and it's also the only thing that frees the chromosome hals from the jobstore, so we
    # need to do that ourselves here or they'd leak for the rest of the run
    join_job = align_export_job.addFollowOnJobFn(graphmap_join_workflow, join_options, config_wrapper, vg_ids,
                                                 [] if options.noHal else hal_ids, minigraph_pansn_sv_gfa_ids,
                                                 contig_sizes_id=contig_sizes_id,
                                                 split_log_id=split_log_id, walltime=cactus_walltime())
    join_wf_output = join_job.rv()
    if options.noHal:
        join_job.addFollowOnJobFn(clean_jobstore_files, file_ids=hal_ids, walltime=cactus_walltime())

    # cactus-panpatch exports the chromosome vgs itself (they're the only thing export_join_data
    # would write, given it turns every other output off), so let it skip this to avoid writing
    # the biggest output twice
    if not options.noJoinExport:
        # the biggest export of the run: every chromosome graph, index and VCF the join made
        join_job.addFollowOnJobFn(export_join_wrapper, join_options, join_wf_output,
                                  contig_sizes_id=contig_sizes_id,
                                  walltime=cactus_walltime(0, io_bytes=2 * input_seq_bytes))

    return join_options, join_wf_output, seq_id_map
        
        
