#!/usr/bin/env python3

"""jobs and command for running the minigraph pan-genome building pipeline, which takes
   input: usual list of fasta files + a minigraph-compatible GFA graph
   output: PAF file containing alignment of each input Fasta to the contig sequences of the graph
           (these contig sequences are also output in their own Fasta, which can be treated as an "assembly"
            by the rest of cactus)

"""
import os, sys, re, math
import gzip
from argparse import ArgumentParser
import xml.etree.ElementTree as ET
import copy
import timeit
import shutil

from operator import itemgetter

from cactus.progressive.seqFile import SeqFile
from cactus.shared.common import setupBinaries, importSingularityImage, cactus_walltime, fasta_raw_size
from cactus.shared.common import GZIP_COMPRESS_BYTES_PER_SEC
from cactus.shared.common import cactusRootPath
from cactus.shared.configWrapper import ConfigWrapper
from cactus.shared.common import makeURL, catFiles
from cactus.shared.common import enableDumpStack
from cactus.shared.common import cactus_override_toil_options, add_cactus_toil_options
from cactus.shared.common import cactus_call
from cactus.shared.common import getOptionalAttrib, findRequiredNode
from cactus.shared.common import unzip_gz, zip_gz, write_s3
from cactus.shared.version import cactus_commit
from cactus.preprocessor.checkUniqueHeaders import sanitize_fasta_headers
from cactus.refmap.pangenome_exclusions import event_to_pansn_prefix
from cactus.refmap.end_pins import pinned_block_length
from cactus.paf.last_scoring import parse_train_file, minigraph_wfa_penalties
from toil.job import Job
from toil.common import Toil
from toil.statsAndLogging import logger
from toil.statsAndLogging import set_logging_from_options
from toil.realtimeLogger import RealtimeLogger
from cactus.shared.common import cactus_cpu_count
from cactus.shared.common import cactus_clamp_memory
from cactus.progressive.progressive_decomposition import compute_outgroups, parse_seqfile, get_subtree, get_spanning_subtree, get_event_set
from cactus.refmap.cactus_minigraph import check_sample_names, minigraph_gfa_from_pansn, read_chromfile
from cactus.refmap.cactus_minigraph import GFA_RENAME_SECS_PER_GB, RAW_BYTES_PER_GZ_BYTE
from sonLib.nxnewick import NXNewick
from sonLib.bioio import getTempDirectory, getTempFile

def main():
    parser = Job.Runner.getDefaultArgumentParser()
    add_cactus_toil_options(parser)

    parser.add_argument("seqFile", help = "Seq file (will be modified if necessary to include graph Fasta sequence) (or chromfile with --batch)")
    parser.add_argument("minigraphGFA", nargs='?', default='', type=str,
                        help = "Minigraph-compatible reference graph in GFA format (can be gzipped) (don't specify when using --batch)")
    parser.add_argument("outputPAF", type=str, help = "Output pairwise alignment file in PAF format (or directory in --batch mode)")
    parser.add_argument("--outputFasta", type=str, help = "Output graph sequence file in FASTA format (required if not present in seqFile)")
    parser.add_argument("--maskFilter", type=int, help = "Ignore softmasked sequence intervals > Nbp (overrides config option of same name)")
    parser.add_argument("--delFilter", type=int, help = "Filter out split-mapping-implied deletions > Nbp (default will be \"delFilter\" from the config")
    parser.add_argument("--minIdentity", type=float, help = "Ignore PAF lines with identity (column 10/11) < this (overrides minIdentity in <graphmap> in config)")
    parser.add_argument("--reference", nargs='+', type=str, help = "Reference genome name.  MAPQ filter will not be applied to it")
    parser.add_argument("--refFromGFA", action="store_true", help = "Do not align reference (--reference) from seqfile, and instead extract its alignment from the rGFA tags (must have been used as reference for minigraph GFA construction)")
    parser.add_argument("--mapCores", type=int, help = "Number of cores for minigraph.  Overrides graphmap cpu in configuration")
    parser.add_argument("--collapse", help = "Incorporate minimap2 self-alignments.", action='store_true', default=False)
    parser.add_argument("--collapseRefPAF", help ="Incorporate given (reference-only) self-alignments in PAF format [Experimental]")
    parser.add_argument("--pinEnds", action="store_true", default=False,
                        help="For input that was cut at shared anchors, to be aligned with cactus-align --pinEnds: map with minigraph's "
                        "gc-rescue option whatever the config's mapping options (they have it by default), which keeps the alignment "
                        "of a contig end that lies beyond a rearrangement (sets endPins in <graphmap> in config)")
    parser.add_argument("--inGAF", type=str, default=None,
                        help = "Reuse the mappings in this GAF (from a previous cactus-graphmap or cactus-pangenome run) instead "
                        "of running minigraph for the genomes it covers. For use with a graph made by cactus-minigraph --inGFA")
    parser.add_argument("--remap", action="store_true", default=False,
                        help = "Map every genome with minigraph even if --inGAF already covers it. Slower, but the existing "
                        "genomes then see the nodes contributed by the newly added ones, as they would in a from-scratch run")

    parser.add_argument("--scoresFile", type=str,
                        help = "Scoring model (a .train file, as cactus-minigraph writes it next to the graph) to derive "
                        "minigraph's base-alignment penalties from. With --batch, it overrides the models in the chromfile's "
                        "fourth column. Not used if lastTrainMap is 0 in <graphmap> in the config")
    parser.add_argument("--batch", action="store_true",
                        help="Run independently on set of chromosomea inputs (chromfile as from cactus-minigraph --batch). Note that the output will be a directory and not a PAF")
    parser.add_argument("--mgSplit", action="store_true", default=False,
                        help="Relax block-length, overlap and deletion filters because this PAF will only feed cactus-graphmap-split for chromosome binning (matches the cactus-pangenome --mgSplit / cactus-minigraph --refOnly pipeline). Do not use on per-chromosome (--batch) runs.")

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

    # support but ignore multi reference
    if options.reference:
        options.reference = options.reference[0]    

    if options.collapseRefPAF:
        if not options.collapseRefPAF.endswith('.paf'):
            raise RuntimeError('file passed to --collapseRefPAF must end with .paf')
        if not options.reference:
            raise RuntimeError('--reference must be used with --collapseRefPAF')
        if options.collapse:
            raise RuntimeError('--collapseRefPAF cannot be used with --collapse')
    
    if options.batch and options.minigraphGFA:
        raise RuntimeError("minigraphGFA argument must *not* be specified when using --batch")
    if not options.batch and not options.minigraphGFA:
        raise RuntimeError("minigraphGFA argument must be specified when *not* using --batch")

    if options.batch and options.outputFasta:
        raise RuntimeError("--outputFasta cannot be used with --batch")

    if options.mgSplit and options.batch:
        raise RuntimeError("--mgSplit is for the whole-genome splitting pass and cannot be used with --batch")

    if options.inGAF:
        if options.batch:
            raise RuntimeError("--inGAF cannot be used with --batch")
        if options.collapse or options.collapseRefPAF:
            raise RuntimeError("--inGAF cannot be used with --collapse or --collapseRefPAF: collapse PAFs are minimap2 "
                               "self-alignments and are not derived from the GAF")
    elif options.remap:
        raise RuntimeError("--remap only means something with --inGAF, which is what it overrides")
    
    # Mess with some toil options to create useful defaults.
    cactus_override_toil_options(options)

    if options.batch:
        # the output paf is a directory, make sure it's there
        if not os.path.isdir(options.outputPAF):
            os.makedirs(options.outputPAF)

    logger.info('Cactus Command: {}'.format(' '.join(sys.argv)))
    logger.info('Cactus Commit: {}'.format(cactus_commit))
    start_time = timeit.default_timer()
    graph_map(options)
    end_time = timeit.default_timer()
    run_time = end_time - start_time
    logger.info("cactus-graphmap has finished after {} seconds".format(run_time))

    
def graph_map(options):
    with Toil(options) as toil:
        importSingularityImage(options)
        #Run the workflow
        config_node = ET.parse(options.configFile).getroot()
        config_wrapper = ConfigWrapper(config_node)        
        graph_event = getOptionalAttrib(findRequiredNode(config_node, "graphmap"), "assemblyName", default="_MINIGRAPH_")

        # map chrom name to seqFile, gfa
        input_map = {}
        if options.batch:
            input_map = read_chromfile(options.seqFile)
        else:
            input_map['all'] = options.seqFile, options.minigraphGFA
        
        if options.restart:
            # output_dict maps chrom -> (paf_id, gfa_fa_id, gaf_id, unfiltered_paf_id, paf_filter_log, paf_was_filtered,
            # junctions_id, separate_log_id)
            output_dict = toil.restart()
        else:
            # load the config
            config_wrapper.substituteAllPredefinedConstantsWithLiterals(options)

            # relax splitting-stage filters first; explicit --delFilter / --maskFilter below override
            if options.mgSplit:
                apply_mgsplit_filter_overrides(config_node)

            #apply the maskfilter override
            if options.maskFilter is not None:
                findRequiredNode(config_node, "graphmap").attrib["maskFilter"] = str(options.maskFilter)
            if options.delFilter is not None:
                findRequiredNode(config_node, "graphmap").attrib["delFilter"] = str(options.delFilter)
            if options.minIdentity is not None:
                findRequiredNode(config_node, "graphmap").attrib["minIdentity"] = str(options.minIdentity)
            # a config whose overlap filter settings cannot work together fails here, not per genome
            check_overlap_filter_config(config_node)
            minigraph_map_batch_config(config_node)

            # apply cpu override                
            if options.mapCores is not None:
                findRequiredNode(config_node, "graphmap").attrib["cpu"] = str(options.mapCores)
            mg_cores = getOptionalAttrib(findRequiredNode(config_node, "graphmap"), "cpu", typeFn=int, default=1)
            if options.batchSystem.lower() in ['single_machine', 'singleMachine']:
                mg_cores = min(mg_cores, cactus_cpu_count(), int(options.maxCores) if options.maxCores else sys.maxsize)
                findRequiredNode(config_node, "graphmap").attrib["cpu"] = str(mg_cores)

            # input cut at anchors: minigraph_map_one() adds what end pins need to the mapping options
            if getattr(options, 'pinEnds', False):
                findRequiredNode(config_node, "graphmap").attrib["endPins"] = "1"

            # apply the collapse overrides
            if options.collapse:
                findRequiredNode(config_node, "graphmap").attrib["collapse"] = 'all'
            if options.collapseRefPAF:
                assert options.reference
                if options.batch:
                    raise RuntimeError('--collapseRefPAF not supported with --batch')
                findRequiredNode(config_node, "graphmap").attrib["collapse"] = 'reference'

            if '://' not in options.outputPAF:
                options.outputPAF = os.path.abspath(options.outputPAF)
                
            # get the minigraph "virutal" assembly name
            graph_event = getOptionalAttrib(findRequiredNode(config_node, "graphmap"), "assemblyName", default="_MINIGRAPH_")
                                
            # load up the chromfile / seqfiles
            input_dict = {} # chrom -> seq_id_map, gfa_id, ref_collapse_paf_id, seqfile_path, gfa_path
            scores_id_map = {} # chrom -> trained scoring model
            for chrom, inputs in input_map.items():
                input_seqfile, input_gfa = inputs[0], inputs[1]
            
                seqFile = SeqFile(input_seqfile, defaultBranchLen=config_wrapper.getDefaultBranchLen(pangenome=True), pangenome=True,
                                  dot_haplotypes=config_wrapper.getDotHaplotypes())
                input_seq_map = seqFile.pathMap

                # validate the sample names
                options.reference = check_sample_names(input_seq_map.keys(), options.reference, config_wrapper.getDotHaplotypes())
                
                # check --reference input (a bit redundant to above, but does additional leaf check)
                if options.reference:
                    leaves = [seqFile.tree.getName(leaf) for leaf in seqFile.tree.getLeaves()]
                    if options.reference not in leaves:
                        raise RuntimeError("Genome specified with --reference, {}, not found in tree leaves".format(options.reference))
                if options.refFromGFA:
                    if not options.reference:
                        raise RuntimeError("--reference must be used with --refFromGFA")
                    # ugly, but this option used to be a string
                    # todo: probably best to eventually get rid of this option entirely.
                    options.refFromGFA = options.reference
                    # we're not going to need the fasta for anything, so forget about it now
                    del input_seq_map[options.refFromGFA]
                
                if not options.outputFasta and not options.batch and graph_event not in input_seq_map:
                    raise RuntimeError("{} assembly not found in seqfile so it must be specified with --outputFasta".format(graph_event))

                #import the graph
                gfa_id = toil.importFile(makeURL(input_gfa))

                #import the reference collapse paf
                ref_collapse_paf_id = None
                if options.collapseRefPAF:
                    ref_collapse_paf_id = toil.importFile(options.collapseRefPAF)

                #import the sequences (that we need to align for the given event, ie leaves and outgroups)
                seq_id_map = {}
                fa_id_map = {}
                for (genome, seq) in input_seq_map.items():
                    if genome != graph_event:
                        seq = makeURL(seq)
                        seq_id_map[genome] = toil.importFile(seq)
                        fa_id_map[genome] = seq

                input_dict[chrom] = seq_id_map, gfa_id, ref_collapse_paf_id, input_map[chrom][0], input_map[chrom][1]

                # the scoring model for minigraph's base alignment: a batch chromfile from cactus-minigraph
                # lists each chromosome's in its fourth column ('*' when it has none)
                scores_path = options.scoresFile
                if not scores_path and options.batch and len(input_map[chrom]) > 2 and input_map[chrom][2] != '*':
                    scores_path = input_map[chrom][2]
                if scores_path:
                    scores_id_map[chrom] = toil.importFile(makeURL(scores_path))
                
            #import the mappings to reuse
            in_gaf_id = toil.importFile(makeURL(options.inGAF)) if options.inGAF and not options.remap else None

            # run the workflow
            # output_dict is chrom -> paf_id, gfa_fa_id, gaf_id, unfiltered_paf_id, paf_filter_log, paf_was_filtered,
            # junctions_id, separate_log_id
            output_dict = toil.start(Job.wrapJobFn(minigraph_batch_separate_workflow, options, config_wrapper, input_dict, graph_event, True,
                                                   in_gaf_id=in_gaf_id, scores_id_map=scores_id_map, walltime=cactus_walltime()))

        export_graphmap_output(options, config_node, input_map, output_dict, toil)

def export_graphmap_output(options, config_node, input_map, output_dict, toil, warning_url=None):
    """ warning_url: where the deletion filter's warnings go, if it has any (export_delfilter_warnings()).
    By default, beside the PAF, or in the --batch directory """
    graph_event = getOptionalAttrib(findRequiredNode(config_node, "graphmap"), "assemblyName", default="_MINIGRAPH_")
    filter_log_ids = []
    if options.batch:
        chrom_file_path = os.path.join(options.outputPAF, 'chromfile.gm.txt')
        if chrom_file_path.startswith('s3://'):
            chrom_file_temp_path = getTempFile()
        else:
            chrom_file_temp_path = chrom_file_path                    
        chromfile = open(chrom_file_temp_path, 'w')
        construct_chromfile = read_chromfile(options.seqFile)
    for chrom, output_ids in output_dict.items():
        paf_id, gfa_fa_id, gaf_id, unfiltered_paf_id, paf_filter_log, paf_was_filtered = output_ids[:6]
        # the exact overlap filter's junction log (minigraph_workflow), then the log of the pass that
        # holds multi-reference-contig bins apart (appended by that pass)
        junctions_id = output_ids[6] if len(output_ids) > 6 else None
        separate_log_id = output_ids[7] if len(output_ids) > 7 else None
        if options.batch:
            paf_path = os.path.join(options.outputPAF, chrom + '.paf')
        else:
            paf_path = options.outputPAF

        #export the paf / gaf
        toil.exportFile(paf_id, makeURL(paf_path))
        output_gaf = paf_path[:-4] if paf_path.endswith('.paf') else paf_path
        output_gaf += '.gaf.gz'
        toil.exportFile(gaf_id, makeURL(output_gaf))
        if paf_was_filtered:
            toil.exportFile(unfiltered_paf_id, makeURL(paf_path + ".unfiltered.gz"))
            toil.exportFile(paf_filter_log, makeURL(paf_path + ".filter.log"))
        filter_log_ids.append(paf_filter_log)
        if junctions_id:
            toil.exportFile(junctions_id, makeURL(paf_path + ".junctions.tsv"))
        if separate_log_id:
            toil.exportFile(separate_log_id, makeURL(os.path.join(os.path.dirname(paf_path),
                                                                 'mgSplit.{}.log'.format(chrom))))

        #export the fa and add it to the seqfile
        out_seqfile_path = getTempFile() if options.batch else input_map[chrom][0]
        if gfa_fa_id:
            if options.batch:
                fa_path = paf_path[:-4] + '.sv.gfa.fa.gz'
            else:
                fa_path = options.outputFasta                
            toil.exportFile(gfa_fa_id, makeURL(fa_path))

            # update the input seqfile (in place!)
            if options.batch:
                shutil.copyfile(input_map[chrom][0], out_seqfile_path)
            else:
                assert input_map[chrom][0] == options.seqFile
            add_genome_to_seqfile(out_seqfile_path, makeURL(fa_path), graph_event,
                                  ConfigWrapper(config_node).getDefaultBranchLen(pangenome=True))

        #update the chromfile and copy the seqfile
        if options.batch:
            toil.exportFile(out_seqfile_path, paf_path[:-4] + '.gm.seqfile')
            chromfile.write('{}\t{}\t{}\t{}\n'.format(chrom, paf_path[:-4] + '.gm.seqfile', paf_path, construct_chromfile[chrom][2]))

    if options.batch:
        chromfile.close()
        if chrom_file_path.startswith('s3://'):
            write_s3(chrom_file_temp_path, chrom_file_path)

    if warning_url is None:
        warning_url = os.path.join(options.outputPAF, 'delFilter.WARNING') if options.batch else \
            options.outputPAF + '.delFilter.WARNING'
    export_delfilter_warnings(toil, filter_log_ids, warning_url)

def minigraph_batch_workflow(job, options, config, input_dict, graph_event, sanitize, pansn_gfa_input=True, in_gaf_id=None,
                             scores_id_map=None):
    """ Batch wrapper to run grpahmap independently at the chromosome level.  scores_id_map maps a
    chromosome to the trained scoring model its mapping should use, if any """
    output_dict = {}
    options.mg_chrom_name = None
    for chrom, input_info in input_dict.items():
        seq_id_map, gfa_id, ref_collapse_paf_id, seqfile, gfa = input_info
        if options.batch:
            chrom_options = copy.deepcopy(options)
            chrom_options.minigraphGFA = gfa
            chrom_options.seqFile = seqfile
            chrom_options.outputFasta = 'sv.gfa.fa.gz'
            chrom_options.mg_chrom_name = chrom
        else:
            chrom_options = options
        mgwf_job = job.addChildJobFn(minigraph_workflow, chrom_options, config, seq_id_map, gfa_id, graph_event,
                                     sanitize, ref_collapse_paf_id, pansn_gfa_input, in_gaf_id=in_gaf_id,
                                     scores_id=scores_id_map.get(chrom) if scores_id_map else None,
                                     walltime=cactus_walltime())
        output_dict[chrom] = mgwf_job.rv()
    return output_dict

def add_separate_ref_contigs_job(batch_job, options, config, input_dict):
    """ chain the pass that holds multi-reference-contig bins apart onto a minigraph_batch_workflow
    job, and return it.  it has to hang off the batch job rather than being added inside it: whoever
    reads these results must run after the separation pass's own children, and sibling follow-ons of the
    same job run concurrently, so a follow-on added inside would race with the caller's """
    # imported here because cactus_graphmap_split imports this module
    from cactus.refmap.cactus_graphmap_split import separate_ref_contigs_batch
    reference = options.reference[0] if type(options.reference) is list else options.reference
    return batch_job.addFollowOnJobFn(separate_ref_contigs_batch, config, input_dict, batch_job.rv(), reference,
                                      getattr(options, 'permissiveContigFilter', None),
                                      whole_genome_ref=getattr(options, 'mgSplitWholeGenomeRef', False),
                                      walltime=cactus_walltime())

def minigraph_batch_separate_workflow(job, options, config, input_dict, graph_event, sanitize, pansn_gfa_input=True, in_gaf_id=None,
                                      scores_id_map=None):
    """ minigraph_batch_workflow followed by the separation pass, for callers that just want the final
    result and add nothing after it """
    batch_job = job.addChildJobFn(minigraph_batch_workflow, options, config, input_dict, graph_event, sanitize,
                                  pansn_gfa_input, in_gaf_id=in_gaf_id, scores_id_map=scores_id_map, walltime=cactus_walltime())
    return add_separate_ref_contigs_job(batch_job, options, config, input_dict).rv()

# Walltime estimates for the graphmap jobs.  Everything below was measured on the two HPRC
# pangenome runs, the biggest graphmaps we have logs for: the whole-panel pass of v2.0 (one 8.3
# GiB raw GFA, a 34.4 GiB merged PAF) and the per-chromosome pass of v2.1 (~0.6 GiB of GFA and
# ~2.2 GiB of PAF each).

# The merged minigraph PAF comes out at about 4x the raw GFA it was mapped against: 34.4 GiB
# against 8.3 GiB whole-panel, 2.2 GiB against 0.6 GiB per chromosome.  The PAF is only a promise
# while the workflow is being built, so this is how its size reaches the walltimes of the jobs
# that make it, read it and copy it.
PAF_BYTES_PER_GFA_BYTE = 4

# Seconds per GB of raw GFA for rgfa2paf: 402s on the 8.3 GiB whole-panel GFA against a 112s worst
# case on the 0.6 GiB per-chromosome ones, ie ~40 s/GB on top of a ~90s fixed cost.
RGFA2PAF_SECS_PER_GB = 40

# Seconds per GB of raw GFA for filter_paf_deletions: 4337s for filter-paf-deletions plus ~500s
# for the vg convert that precedes it on the whole-panel GFA, against 802s worst case on the
# per-chromosome ones.
#
# This looks far too high under mgSplitWholeGenomeRef, where the whole job came to 563 s over
# 50 jobs against a graph term of 4386 s.  Do not cut the rate to close that gap: the rate is
# right and the size it is applied to is wrong.  gfa_id_size is the compressed GFA expanded by
# the hardcoded 10 above, which the whole-panel measurement supports (0.83 GiB gz to 8.3 GiB raw)
# but these runs do not -- their 27 unzip_gz jobs report 3.12 GB of raw GFA from a 757 MB input,
# a ratio of 4.12.  Cutting the rate to 120 fits the split runs and leaves the whole-panel case
# asking 1669 s for work that was measured at 4837 s, which is the wrong trade.  The expansion
# ratio is the thing to fix, once it is known why the two graphs differ by 2.4x.
FILTER_PAF_DELETIONS_SECS_PER_GB = 500


def minigraph_workflow(job, options, config, seq_id_map, gfa_id, graph_event, sanitize, ref_collapse_paf_id, pansn_gfa_input=True,
                       in_gaf_id=None, scores_id=None):
    """ Overall workflow takes command line options and returns (paf-id, (optional) fa-id).  scores_id
    is a trained scoring model to derive minigraph's base-alignment penalties from """
    fa_id = None
    gfa_id_size = gfa_id.size
    genome_names = set(seq_id_map.keys())

    # can be a list coming in from cactus-pangenome, but we only need first item
    if type(options.reference) is list:
        options.reference = options.reference[0]

    root_job = Job(walltime=cactus_walltime())
    job.addChild(root_job)

    mg_cores = getOptionalAttrib(findRequiredNode(config.xmlRoot, "graphmap"), "cpu", typeFn=int, default=1)

    # paf-unalign runs after all of the mapping: find out now if it is missing
    check_paf_unalign_tool(config.xmlRoot)

    # enforce unique prefixes and unzip fastas
    if sanitize:
        sanitize_job = root_job.addChildJobFn(sanitize_fasta_headers, seq_id_map, pangenome=True, bgzip=True, walltime=cactus_walltime())
        seq_id_map = sanitize_job.rv()

    # add unique prefixes to the input PAF
    if ref_collapse_paf_id:
        # one awk pass over the PAF, then staging it in and out.  --collapseRefPAF was not used in
        # any of the runs we have logs for, so the ~50 MB/s awk rate is inferred, not measured
        ref_collapse_paf_id = root_job.addChildJobFn(add_paf_prefixes, ref_collapse_paf_id, options.reference,
                                                     disk=2*ref_collapse_paf_id.size,
                                                     walltime=cactus_walltime(20 * ref_collapse_paf_id.size / 1e9,
                                                                              io_bytes=2*ref_collapse_paf_id.size)).rv()

    # convert the GFA from PanSN to Cactus names
    if pansn_gfa_input:
        # the renaming pass decompresses the GFA before bgzipping it back up, so it needs room for
        # the raw copy (reckoned at 10x, as elsewhere) on top of the compressed input and output
        rename_gfa_job = root_job.addChildJobFn(minigraph_gfa_from_pansn, genome_names, options.minigraphGFA, gfa_id,
                                                disk=gfa_id.size*12,
                                                walltime=cactus_walltime(GFA_RENAME_SECS_PER_GB * gfa_id.size / 1e9,
                                                                         io_bytes=2*gfa_id.size))
        new_root_job = Job(walltime=cactus_walltime())
        root_job.addFollowOn(new_root_job)
        root_job = new_root_job
        gfa_id = rename_gfa_job.rv(0)

    # split up any mappings we've been given to reuse, so each genome's re-derivation is its own
    # job just as its mapping would have been
    in_gaf_map = None
    if in_gaf_id:
        # one pass over the reused GAF, splitting it per genome: I/O rather than compute
        split_gaf_job = root_job.addChildJobFn(split_gaf_by_event, in_gaf_id, genome_names, options.inGAF,
                                               disk=12*in_gaf_id.size,
                                               walltime=cactus_walltime(0, io_bytes=RAW_BYTES_PER_GZ_BYTE * in_gaf_id.size))
        in_gaf_map = split_gaf_job.rv()

    zipped_gfa = options.minigraphGFA.endswith('.gz')
    fa_job = None
    if options.outputFasta:
        # convert GFA to fasta.  nothing in this workflow reads it, so it runs alongside the mapping (it is
        # made a child of paf_job below) rather than holding it up as a child of root_job would: on the
        # HPRC v2.1 reference-only graph it took 9 min to the 47 s of the unzip the mapping does wait on
        scale = 5 if zipped_gfa else 1
        # gfatools barely scales with GFA size -- 199s on the whole-panel GFA against a 239s worst
        # case per chromosome -- so a flat compute term plus the staging is the honest shape
        fa_job = Job.wrapJobFn(make_minigraph_fasta, gfa_id, options.outputFasta, graph_event,
                               disk=scale*2*gfa_id_size, memory=cactus_clamp_memory(2*scale*gfa_id_size),
                               walltime=cactus_walltime(300, io_bytes=2*gfa_id_size))
        fa_id = fa_job.rv()

    if zipped_gfa:
        # gaf2paf needs unzipped gfa, so we take care of that upfront
        # gunzip itself is fast (27s for the 0.83 GiB compressed whole-panel GFA); what costs is
        # writing the ~10x bigger raw GFA back to the jobstore
        gfa_unzip_job = root_job.addChildJobFn(unzip_gz, options.minigraphGFA, gfa_id, delete_original=False, disk=5*gfa_id_size,
                                               walltime=cactus_walltime(60, io_bytes=(1 + RAW_BYTES_PER_GZ_BYTE) * gfa_id_size))
        gfa_id = gfa_unzip_job.rv()
        gfa_id_size *= 10
        options.minigraphGFA = options.minigraphGFA[:-3]

    # size of the merged PAF every job below either makes, reads or copies
    paf_bytes = PAF_BYTES_PER_GFA_BYTE * gfa_id_size

    if in_gaf_id:
        # resolving a reused GAF is the same work for every genome, so a GAF that does not belong
        # to this graph fails identically in all of them -- once per genome, after the fan-out, and
        # again on every Toil retry.  Checking a sample up front turns that into one quick failure
        # with something actionable in it.  chained onto the unzip (when there is one) because it
        # needs the same uncompressed graph the per-genome jobs use
        check_parent = gfa_unzip_job if zipped_gfa else root_job
        check_parent.addFollowOnJobFn(check_reusable_gaf, config, in_gaf_id, gfa_id, genome_names,
                                      options.inGAF, options.minigraphGFA,
                                      disk=4*gfa_id_size, memory=cactus_clamp_memory(2*gfa_id_size),
                                      walltime=cactus_walltime(GAF_CHECK_SECS, io_bytes=gfa_id_size + in_gaf_id.size))

    paf_job = Job.wrapJobFn(minigraph_map_all, options, config, gfa_id, seq_id_map, graph_event, in_gaf_map,
                            scores_id=scores_id, walltime=cactus_walltime())
    root_job.addFollowOn(paf_job)
    if fa_job:
        paf_job.addChild(fa_job)

    collapse_paf_id = ref_collapse_paf_id
    if options.reference:
        # extract a PAF directly from the rGFAs tag for the given reference
        # if --refFromGFA is specified, we get the entire alignment from that, otherwise we just take contigs
        # that didn't get mapped by anything else
        gfa2paf_job = Job.wrapJobFn(extract_paf_from_gfa, gfa_id, options.minigraphGFA, options.reference, graph_event, paf_job.rv(0) if not options.refFromGFA else None,
                                    disk=gfa_id_size, memory=cactus_clamp_memory(gfa_id_size),
                                    walltime=cactus_walltime(120 + RGFA2PAF_SECS_PER_GB * gfa_id_size / 1e9,
                                                             io_bytes=gfa_id_size + (0 if options.refFromGFA else paf_bytes)))
        if options.refFromGFA:
            root_job.addChild(gfa2paf_job)
        else:
            paf_job.addFollowOn(gfa2paf_job)
        collapse_mode = getOptionalAttrib(findRequiredNode(config.xmlRoot, "graphmap"), "collapse", typeFn=str, default="none")
        if collapse_mode in ['reference', 'all', 'nonref']:
            collapse_job = paf_job.addChildJobFn(self_align_all, config, seq_id_map, options.reference, collapse_mode, walltime=cactus_walltime())
            
            if ref_collapse_paf_id:
                collapse_paf_id = collapse_job.addFollowOnJobFn(merge_pafs, {"1":collapse_job.rv(), "2":ref_collapse_paf_id},
                                                                disk=gfa_id_size,
                                                                walltime=merge_pafs_walltime(paf_bytes)).rv()
            else:
                collapse_paf_id = collapse_job.rv()
        merge_paf_job = Job.wrapJobFn(merge_pafs,  {"1" : paf_job.rv(0), "2" : gfa2paf_job.rv()}, disk=gfa_id_size,
                                      walltime=merge_pafs_walltime(paf_bytes))
        paf_job.addFollowOn(merge_paf_job)
        gfa2paf_job.addFollowOn(merge_paf_job)
        out_paf_id = merge_paf_job.rv()
        prev_job = merge_paf_job
    else:
        out_paf_id = paf_job.rv(0)
        prev_job = paf_job
    
    # apply the optional deletion filter
    unfiltered_paf_id = None
    filtered_paf_log = None
    paf_was_filtered = False
    del_filter = getOptionalAttrib(findRequiredNode(config.xmlRoot, "graphmap"), "delFilter", int, default=-1)
    if del_filter > 0:
        del_filter_threshold = getOptionalAttrib(findRequiredNode(config.xmlRoot, "graphmap"), "delFilterThreshold", float, default=None)
        del_size_threshold = getOptionalAttrib(findRequiredNode(config.xmlRoot, "graphmap"), "delFilterQuerySizeThreshold", float, default=None)
        del_max_remove = getOptionalAttrib(findRequiredNode(config.xmlRoot, "graphmap"), "delFilterMaxRemove", int, default=None)
        del_min_support = getOptionalAttrib(findRequiredNode(config.xmlRoot, "graphmap"), "delFilterMinSupport", int, default=None)
        del_filter_job = prev_job.addFollowOnJobFn(filter_paf_deletions, out_paf_id, gfa_id, del_filter, del_filter_threshold,
                                                   del_size_threshold, del_max_remove, del_min_support,
                                                   disk=8*gfa_id_size, cores=mg_cores,
                                                   memory=cactus_clamp_memory(30*gfa_id_size),
                                                   walltime=cactus_walltime(600 + FILTER_PAF_DELETIONS_SECS_PER_GB * gfa_id_size / 1e9,
                                                                            io_bytes=gfa_id_size + 2*paf_bytes))
        # the 600s floor is for the tail: per chromosome this gzip has a 79s median but a 1390s
        # worst case, which is contention on the shared filesystem, not PAF size
        unfiltered_paf_id = prev_job.addFollowOnJobFn(zip_gz, 'mg.paf.unfiltered', out_paf_id, delete_original=False,
                                                      disk=gfa_id_size,
                                                      walltime=cactus_walltime(600 + paf_bytes / GZIP_COMPRESS_BYTES_PER_SEC,
                                                                               io_bytes=2*paf_bytes)).rv()
        out_paf_id = del_filter_job.rv(0)
        filtered_paf_log = del_filter_job.rv(1)
        paf_was_filtered = del_filter_job.rv(2)
        prev_job = del_filter_job

    # make each haplotype's mappings one-to-one on the graph (<graphmap PAFOneToOneFilter>, on by default),
    # then un-align the divergent stretches beside a strand switch (<graphmap PAFDivergentStretchFilter>,
    # on by default): one run of paf-unalign.  last of the filters here, so that it judges the lines the
    # others kept, and before the self-alignments are merged in, which are none of its business
    unalign_opts = paf_unalign_options(config.xmlRoot, options.reference, graph_event)
    if unalign_opts is not None:
        # with <graphmap PAFDivergentStretchRehome>, the run also re-homes what the divergent step cut,
        # which needs the graph the PAF's targets are segments of, and the genomes' sequences
        rehome_inputs = (gfa_id, seq_id_map) if divergent_stretch_rehome(config.xmlRoot) else None
        unalign_job = prev_job.addFollowOnJobFn(filter_paf_unalign_sized, out_paf_id, unalign_opts,
                                                rehome_inputs=rehome_inputs, rehome_cores=mg_cores,
                                                walltime=cactus_walltime())
        out_paf_id = unalign_job.rv()
        prev_job = unalign_job

    if collapse_paf_id:
        # note: the collapse paf doesn't get merged into unfiltered_paf
        merge_collapse_job = prev_job.addFollowOnJobFn(merge_pafs, {"1" : out_paf_id, "2" : collapse_paf_id}, disk=gfa_id_size,
                                                       walltime=merge_pafs_walltime(paf_bytes))
        out_paf_id = merge_collapse_job.rv()

    # the last is the exact overlap filter's junction log (None unless <graphmap GAFOverlapFilterExact>)
    return out_paf_id, fa_id if options.outputFasta else None, paf_job.rv(1), unfiltered_paf_id, filtered_paf_log, paf_was_filtered, \
        paf_job.rv(2)

def add_paf_prefixes(job, paf_id, name):
    """ Add prefixes to paf """
    work_dir = job.fileStore.getLocalTempDir()
    paf_path = os.path.join(work_dir, name + ".paf")
    job.fileStore.readGlobalFile(paf_id, paf_path)
    renamed_paf_path = os.path.join(work_dir, name + '.prefixed.paf')
    cmd = ['awk', 'BEGIN{{OFS=\"	\"}} {{$1="id={}|"$1; $6="id={}|"$6; print}}'.format(name, name), paf_path]
    cactus_call(parameters=cmd, outfile=renamed_paf_path)
    return job.fileStore.writeGlobalFile(renamed_paf_path)    
    
def make_minigraph_fasta(job, gfa_file_id, gfa_file_path, name):
    """ Use gfatools to make the minigraph "assembly" """
    # note: using the toil-vg convention of naming working files manually so that logging is more readable
    work_dir = job.fileStore.getLocalTempDir()
    gfa_path = os.path.join(work_dir, "mg.gfa")
    fa_path = os.path.join(work_dir, "minigraph_sequences.fa")
    
    job.fileStore.readGlobalFile(gfa_file_id, gfa_path)
    cmd = [["gfatools", "gfa2fa", gfa_path]]
    if name:
        cmd.append(["sed", "-e", r"s/^>\(.\)/>id={}|\1/g".format(name)])
    if gfa_file_path.endswith('.gz'):
        cmd.append(['bgzip', '--threads', str(job.cores)])
        fa_path += '.gz'
    if len(cmd) == 1:
        cmd = cmd[0]
    cactus_call(outfile=fa_path, parameters=cmd)

    return job.fileStore.writeGlobalFile(fa_path)

def overlap_filter_exact(config_node):
    """ does the GAF overlap filter run as gaffilter -x: <graphmap GAFOverlapFilterExact> (on by
    default; a config without the attribute gets the stock rule), and only while there is an overlap
    filter at all to run (GAFOverlapFilterRatio > 0, which mgSplit's reference-only pass zeroes) """
    graphmap_node = findRequiredNode(config_node, "graphmap")
    return getOptionalAttrib(graphmap_node, "GAFOverlapFilterExact", typeFn=bool, default=False) and \
        getOptionalAttrib(graphmap_node, "GAFOverlapFilterRatio", typeFn=float, default=0) > 0

def check_overlap_filter_config(config_node):
    """ check the GAF overlap filter settings up front: a config that cannot run should fail before
    the hours of construction that come before the mapping.  Returns whether the exact filter is on """
    graphmap_node = findRequiredNode(config_node, "graphmap")
    # gaffilter -t is gone (gaffilter -x replaces it, and is on by default).  A config that still
    # turns it on must not quietly get something else
    if getOptionalAttrib(graphmap_node, "GAFOverlapFilterTrim", typeFn=bool, default=False):
        raise RuntimeError('<graphmap GAFOverlapFilterTrim> has been removed, along with GAFOverlapFilterTrimMinMAPQ '
                           'and GAFOverlapFilterTrimEdge: GAFOverlapFilterExact (gaffilter -x), on by default, replaces '
                           'it.  Remove GAFOverlapFilterTrim from the config (or set it to 0)')
    exact = overlap_filter_exact(config_node)
    if exact:
        exact_ratio = getOptionalAttrib(graphmap_node, "GAFOverlapFilterExactRatio", typeFn=str, default="")
        if exact_ratio:
            try:
                if not float(exact_ratio) > 0:
                    raise ValueError()
            except ValueError:
                raise RuntimeError('<graphmap GAFOverlapFilterExactRatio> must be empty (meaning GAFOverlapFilterRatio) '
                                   'or a number > 0, not "{}"'.format(exact_ratio))
        exact_win_ident(graphmap_node)
    return exact

def exact_win_ident(graphmap_node):
    """ <graphmap GAFOverlapFilterExactWinIdent>, the identity margin by which gaffilter -x --win-ident
    decides a contested segment, as passed on: "" when it is off (0, empty, or a config without it) """
    value = getOptionalAttrib(graphmap_node, "GAFOverlapFilterExactWinIdent", typeFn=str, default="").strip()
    try:
        margin = float(value) if value else 0.
        if not margin >= 0:
            raise ValueError()
    except ValueError:
        raise RuntimeError('<graphmap GAFOverlapFilterExactWinIdent> must be a number >= 0 (0 turns it off), '
                           'not "{}"'.format(value))
    return value if margin > 0 else ""

def exact_filter_options(config_node, node_table_path, reference):
    """ the gaffilter -x options <graphmap> asks for, past the stock -r -m -q -b -i """
    graphmap_node = findRequiredNode(config_node, "graphmap")
    opts = ['-x', '--exact-nodes', node_table_path]
    if reference:
        opts += ['--exact-ref', reference]
    # "new" sequence is what the stock chain would not anchor, and that chain ends in filter_paf's
    # -p stage, which filter_paf skips when collapsing
    paf_ratio = getOptionalAttrib(graphmap_node, "PAFOverlapFilterRatio", typeFn=float, default=0)
    if getOptionalAttrib(graphmap_node, "collapse", typeFn=str, default="none") != "none":
        paf_ratio = 0
    paf_min_overlap = getOptionalAttrib(graphmap_node, "PAFOverlapFilterMinLengthRatio", typeFn=float, default=0)
    opts += ['--a0-paf-ratio', str(paf_ratio), '--a0-paf-min-overlap', str(paf_min_overlap)]
    exact_ratio = getOptionalAttrib(graphmap_node, "GAFOverlapFilterExactRatio", typeFn=str, default="")
    if exact_ratio:
        opts += ['--exact-ratio', exact_ratio]
    if getOptionalAttrib(graphmap_node, "GAFOverlapFilterExactGuard", typeFn=bool, default=False):
        opts += ['--guard']
    opts += ['--gap', str(getOptionalAttrib(graphmap_node, "GAFOverlapFilterExactGap", typeFn=int, default=31000))]
    win_ident = exact_win_ident(graphmap_node)
    if win_ident:
        opts += ['--win-ident', win_ident]
    opts += getOptionalAttrib(graphmap_node, "GAFOverlapFilterExactOptions", typeFn=str, default="").split()
    return opts

def check_overlap_filter_tools(config_node):
    """ with the exact overlap filter on, make sure the cactus-gfa-tools in use has it, rather than
    letting every mapping job fail on an unknown option.  Each tool prints its usage when run without
    arguments (and exits 1, which an old or a new one alike does, hence the || true) """
    if not overlap_filter_exact(config_node):
        return
    script = ('echo gaffilter; gaffilter 2>&1 || true; echo gaf2unstable; gaf2unstable 2>&1 || true; '
              'echo gaf2paf; gaf2paf 2>&1 || true')
    usage = cactus_call(parameters=['bash', '-c', script], check_output=True)
    needles = [('gaffilter -x/--exact', '--exact-nodes'),
               ('gaf2unstable -n/--out-nodes', '--out-nodes'),
               ('gaf2paf kq:Z:', 'kq:Z')]
    if exact_win_ident(findRequiredNode(config_node, "graphmap")):
        needles.append(('gaffilter --win-ident (for GAFOverlapFilterExactWinIdent)', '--win-ident'))
    missing = [what for what, needle in needles if needle not in usage]
    if missing:
        raise RuntimeError('<graphmap GAFOverlapFilterExact="1"> needs {}, which the installed cactus-gfa-tools does '
                           'not have: the commit pinned in build-tools/downloadPangenomeTools must be at or after the '
                           'ones adding them'.format(', '.join(missing)))

def one_to_one_filter_options(config_node):
    """ the options of paf-unalign's one-to-one step that <graphmap PAFOneToOneFilter> asks for, or None
    when it is off (0, or a config from before the attribute existed) """
    graphmap_node = findRequiredNode(config_node, "graphmap")
    if not getOptionalAttrib(graphmap_node, "PAFOneToOneFilter", typeFn=bool, default=False):
        return None
    value = getOptionalAttrib(graphmap_node, "PAFOneToOneFilterMargin", typeFn=str, default="0.005").strip()
    try:
        if not float(value) >= 0:
            raise ValueError()
    except ValueError:
        raise RuntimeError('<graphmap PAFOneToOneFilterMargin> must be a number >= 0, not "{}"'.format(value))
    return (['--one-to-one', '--margin', value] +
            getOptionalAttrib(graphmap_node, "PAFOneToOneFilterOptions", typeFn=str, default="").split())

def divergent_stretch_filter_options(config_node):
    """ the options of paf-unalign's divergent step that <graphmap PAFDivergentStretchFilter> asks for, or
    None when it is off (0, or a config from before the attribute existed) """
    graphmap_node = findRequiredNode(config_node, "graphmap")
    if not getOptionalAttrib(graphmap_node, "PAFDivergentStretchFilter", typeFn=bool, default=False):
        return None
    rate = getOptionalAttrib(graphmap_node, "PAFDivergentStretchFilterMinRate", typeFn=str, default="0.03").strip()
    try:
        if not 0 <= float(rate) <= 1:
            raise ValueError()
    except ValueError:
        raise RuntimeError('<graphmap PAFDivergentStretchFilterMinRate> must be a number from 0 to 1, not "{}"'.format(rate))
    distance = getOptionalAttrib(graphmap_node, "PAFDivergentStretchFilterMaxDistance", typeFn=str, default="100000").strip()
    try:
        if int(distance) < 0:
            raise ValueError()
    except ValueError:
        raise RuntimeError('<graphmap PAFDivergentStretchFilterMaxDistance> must be an integer >= 0, not "{}"'.format(distance))
    return (['--divergent', '--min-rate', rate, '--max-distance', distance] +
            getOptionalAttrib(graphmap_node, "PAFDivergentStretchFilterOptions", typeFn=str, default="").split())

def divergent_stretch_rehome(config_node):
    """ whether <graphmap PAFDivergentStretchRehome> asks paf-unalign to re-home what its divergent step
    cuts: only with that step on, as it re-homes nothing else.  Its options are in
    PAFDivergentStretchFilterOptions, with the divergent step's.  Off for a config from before the
    attribute existed """
    graphmap_node = findRequiredNode(config_node, "graphmap")
    return divergent_stretch_filter_options(config_node) is not None and \
        getOptionalAttrib(graphmap_node, "PAFDivergentStretchRehome", typeFn=bool, default=False)

def paf_unalign_options(config_node, reference=None, graph_event="_MINIGRAPH_"):
    """ the paf-unalign command line that <graphmap PAFOneToOneFilter> and <graphmap
    PAFDivergentStretchFilter> ask for between them, or None when both are off.  With both on, the one
    run does the one-to-one step and then the divergent step on what it leaves.  The lines that take part
    are those mapped to the graph: a self-alignment (<graphmap collapse>) is many-to-one on purpose """
    one_to_one_opts = one_to_one_filter_options(config_node)
    divergent_opts = divergent_stretch_filter_options(config_node)
    if one_to_one_opts is None and divergent_opts is None:
        return None
    opts = (one_to_one_opts or []) + (divergent_opts or []) + ['--target-prefix', 'id={}|'.format(graph_event)]
    if reference:
        # the reference is the graph's own backbone: as in filter_paf, its lines are left alone
        opts += ['--ref', reference]
    return opts

# the options of paf-unalign's rehome step that are not --rehome-*, long and short: the job gives them itself
PAF_UNALIGN_REHOME_LONG_OPTIONS = ('--graph', '--seqfile', '--minimap2', '--threads')
PAF_UNALIGN_REHOME_SHORT_OPTIONS = ('-G', '-S', '-M', '-j')

def rehome_options_given(config_node):
    """ the options of paf-unalign's rehome step in <graphmap PAFDivergentStretchFilterOptions> """
    options = getOptionalAttrib(findRequiredNode(config_node, "graphmap"), "PAFDivergentStretchFilterOptions",
                                typeFn=str, default="").split()
    return [option for option in options if option.startswith('--rehome-') or
            option.split('=')[0] in PAF_UNALIGN_REHOME_LONG_OPTIONS or
            (not option.startswith('--') and option[:2] in PAF_UNALIGN_REHOME_SHORT_OPTIONS)]

def check_paf_unalign_tool(config_node):
    """ with <graphmap PAFOneToOneFilter> or <graphmap PAFDivergentStretchFilter> on, make sure the
    cactus-gfa-tools in use has paf-unalign, rather than finding out after every genome has been
    mapped.  It prints its usage, and exits 1, when run without arguments.  Also that no option of the
    rehome step is given to a divergent step without it, which paf-unalign would only refuse then """
    if paf_unalign_options(config_node) is None:
        return
    if divergent_stretch_filter_options(config_node) is not None and not divergent_stretch_rehome(config_node) and \
       rehome_options_given(config_node):
        raise RuntimeError('<graphmap PAFDivergentStretchFilterOptions> has options of the rehome step ({}), which '
                           'is off (<graphmap PAFDivergentStretchRehome>): remove them, or turn it on'.format(
                               ' '.join(rehome_options_given(config_node))))
    usage = cactus_call(parameters=['bash', '-c', 'paf-unalign 2>&1 || true'], check_output=True)
    if '--one-to-one' not in usage or '--divergent' not in usage:
        raise RuntimeError('<graphmap PAFOneToOneFilter="1"> and <graphmap PAFDivergentStretchFilter="1"> need '
                           'paf-unalign, which the installed cactus-gfa-tools does not have: the commit pinned in '
                           'build-tools/downloadPangenomeTools must be at or after the one adding it (setting both '
                           'to "0" turns the filters off)')
    if divergent_stretch_rehome(config_node) and '--rehome' not in usage:
        raise RuntimeError('<graphmap PAFDivergentStretchRehome="1"> needs the rehome step of paf-unalign, which the '
                           'installed cactus-gfa-tools does not have: the commit pinned in '
                           'build-tools/downloadPangenomeTools must be at or after the one adding it '
                           '(PAFDivergentStretchRehome="0" turns it off)')

# Seconds per GB of PAF for paf-unalign.  Each step reads its input two or three times: 27 s for
# both steps (12 s for the one-to-one step alone, and 0.5 GB of memory) on the 1.2 GB per-chromosome
# PAFs of a 464-haplotype human run, so about 22 s/GB, allowed for five times over
PAF_UNALIGN_SECS_PER_GB = 120
# The flat part of paf-unalign's time with the rehome step (<graphmap PAFDivergentStretchRehome>), in
# place of the 60 s without it: the step took 3 to 5 minutes on 8 threads on each chromosome of a
# 464-haplotype human run, chr1 the longest, so this allows for it about four times over
PAF_UNALIGN_REHOME_SECS = 1200

# The most FASTA, in bytes, that one paf-unalign job with the rehome step is given.  The step reads the
# FASTA files of the genomes with a stretch to map, which at scale is every genome: in an HPRC run of
# 231 samples, each of the 463 haplotypes but the reference had one.  So with more than this, the
# genomes are cut into batches, each batch's lines go to a job of their own with only its FASTA files,
# and the outputs are concatenated.  What paf-unalign does to a haplotype's lines depends only on them,
# the graph and minimap2, so the lines are those of one job; only the new lines' places in the file
# differ (on a whole-genome PAF of 30 HPRC genomes, three batches gave the same 4.3 million lines as one
# job).  Human genomes are about 3.0 GB of FASTA each, so a whole-genome run of 464 haplotypes, about
# 1.4 TB, makes about 11 jobs, while each chromosome of an --mgSplit run of that size (chr1 about 115
# GB) and any small run stays one job
PAF_UNALIGN_REHOME_BATCH_BYTES = 128 * 2**30

def rehome_batches(seq_id_map, max_bytes=PAF_UNALIGN_REHOME_BATCH_BYTES):
    """ the genomes of seq_id_map (event -> FASTA file id, or None for one without a FASTA), sorted by
    event and cut into runs of at most max_bytes of FASTA each, a genome bigger than that a run of its
    own: a list of event -> FASTA file id maps, with at least one (empty when no genome has a FASTA) """
    batches = [{}]
    batch_bytes = 0
    for event, fa_id in sorted((e, f) for e, f in seq_id_map.items() if f):
        if batches[-1] and batch_bytes + fasta_raw_size(fa_id) > max_bytes:
            batches.append({})
            batch_bytes = 0
        batches[-1][event] = fa_id
        batch_bytes += fasta_raw_size(fa_id)
    return batches

def split_paf_lines_by_event(paf_path, out_paths, batch_of):
    """ write each line of paf_path to out_paths[batch_of[event]], event being its query's genome (the
    query name up to its first '|', less any id=), keeping their order.  A line of a genome that
    batch_of does not have, such as one of the reference's that the graph spells, goes to the first """
    out_files = [open(out_path, 'wb') for out_path in out_paths]
    try:
        with open(paf_path, 'rb') as paf_file:
            for line in paf_file:
                tab = line.find(b'\t')
                query = line[:tab] if tab >= 0 else line.rstrip(b'\n')
                bar = query.find(b'|')
                event = query[:bar] if bar >= 0 else query
                if event.startswith(b'id='):
                    event = event[3:]
                out_files[batch_of.get(event, 0)].write(line)
    finally:
        for out_file in out_files:
            out_file.close()

def split_paf_by_event(job, paf_id, batch_events):
    """ split a PAF into one per batch of genomes (split_paf_lines_by_event): batch_events is a list of
    each batch's events.  Returns their file ids, in batch order """
    work_dir = job.fileStore.getLocalTempDir()
    paf_path = job.fileStore.readGlobalFile(paf_id, os.path.join(work_dir, 'mg.paf'))
    batch_of = {event.encode(): i for i, events in enumerate(batch_events) for event in events}
    out_paths = [os.path.join(work_dir, 'mg.{}.paf'.format(i)) for i in range(len(batch_events))]
    split_paf_lines_by_event(paf_path, out_paths, batch_of)
    return [job.fileStore.writeGlobalFile(out_path) for out_path in out_paths]

def filter_paf_unalign(job, paf_id, opts, rehome_inputs=None, log_prefix=''):
    """ run paf-unalign on the merged PAF: cut out of each haplotype's mappings the stretches that
    another, better mapping of the same haplotype also places on the same stretch of a graph node
    (<graphmap PAFOneToOneFilter>), then each contig's divergent stretches beside a strand switch
    (<graphmap PAFDivergentStretchFilter>), whichever of the two opts asks for.  With rehome_inputs,
    the graph's file id and a map of each genome to its FASTA's, the run then re-homes what the
    divergent step cut (<graphmap PAFDivergentStretchRehome>).  log_prefix goes before each line of
    its summary (to say which batch it is of, when there are several) """
    work_dir = job.fileStore.getLocalTempDir()
    paf_path = os.path.join(work_dir, 'mg.paf')
    out_paf_path = os.path.join(work_dir, 'mg.unalign.paf')
    job.fileStore.readGlobalFile(paf_id, paf_path)
    rehome_opts = []
    if rehome_inputs:
        gfa_id, seq_id_map = rehome_inputs
        # the graph and the FASTA files may be gzipped or not: paf-unalign tells by their first bytes.  The
        # seqfile names them relative to work_dir, which is where the command runs, in a container or not
        gfa_path = os.path.join(work_dir, 'mg.gfa')
        job.fileStore.readGlobalFile(gfa_id, gfa_path)
        seqfile_path = os.path.join(work_dir, 'rehome.seqfile')
        with open(seqfile_path, 'w') as seqfile:
            for i, (event, fa_id) in enumerate(sorted((e, f) for e, f in seq_id_map.items() if f)):
                fa_name = 'rehome.{}.fa'.format(i)
                job.fileStore.readGlobalFile(fa_id, os.path.join(work_dir, fa_name))
                seqfile.write('{}\t{}\n'.format(event, fa_name))
        rehome_opts = ['--rehome', '--graph', gfa_path, '--seqfile', seqfile_path, '--minimap2', 'minimap2',
                       '--threads', str(max(1, int(job.cores)))]
    # each step's summary, on stderr, says what it read and how much it cut (or re-homed).  With two
    # steps or more, the PAF between them is written beside the input, and removed
    summary = cactus_call(parameters=['paf-unalign', paf_path] + opts + rehome_opts, outfile=out_paf_path,
                          returnStdErr=True, work_dir=work_dir, job_memory=job.memory)
    for line in (summary or '').split('\n'):
        if line.strip():
            RealtimeLogger.info(log_prefix + line.rstrip())
    return job.fileStore.writeGlobalFile(out_paf_path)

def filter_paf_unalign_resources(paf_bytes, rehome_bytes=None, rehome_cores=1):
    """ the requirements of a filter_paf_unalign job.  It holds the PAF, the PAF between its two steps
    and its filtered copy on disk, and in memory about 50 bytes a line plus the one-to-one step's record
    table, which came to 0.4 of the PAF's size.  With the rehome step (rehome_bytes the graph and the
    FASTA files it is given), it also holds those on disk, and runs minimap2 on rehome_cores threads.
    On the chr1 of a 464-haplotype human run (a 2.7 GB PAF, a 0.8 GB gzipped graph and 28 GB of gzipped
    FASTA), the rehome step took 3 to 5 minutes and 4.9 GB of memory on 8 threads; on the whole-genome
    PAF of a 30-genome human run (1.3 GB, with 91 GB of FASTA), the job took 4.6 minutes and 3.7 GB on
    12.  With GRCh38 as the first reference it takes more: that whole-genome job re-homes 5,393 stretches
    (89.5 Mb) against 1,122 (11.0 Mb), its minimap2 alone took 7.7 and 8.3 GiB on 12 threads in two runs
    (3.7 with CHM13), and the job was killed at the 8 GiB it used to ask in both, peaking at 9.9 and
    11.2 GiB on its retry.  The per-chromosome jobs of --mgSplit, whose graphs hold the whole reference,
    came within 0.1 GiB of 8 in minimap2 alone.  So it asks for the PAF, 8 GiB for paf-unalign's
    reference contigs and minimap2's index of one of them, and 0.75 GiB per thread: minimap2 took 0.16 to
    0.37 GiB more per thread on 12 threads than on 4 for the same stretches.  That is at least 1.6 times
    every peak sacct measured in those 30-genome runs, on 4 and 12 threads """
    rehome = rehome_bytes is not None
    rehome_bytes = rehome_bytes or 0
    return dict(cores=rehome_cores if rehome else 1,
                disk=max(4 * paf_bytes + rehome_bytes, 2**31),
                memory=cactus_clamp_memory(paf_bytes + 2**33 + rehome_cores * 3 * 2**28 if rehome else max(paf_bytes, 2**32)),
                walltime=cactus_walltime((PAF_UNALIGN_REHOME_SECS if rehome else 60) + PAF_UNALIGN_SECS_PER_GB * paf_bytes / 1e9,
                                         io_bytes=4 * paf_bytes + rehome_bytes))

def filter_paf_unalign_sized(job, paf_id, opts, rehome_inputs=None, rehome_cores=1):
    """ filter_paf_unalign, sized off the PAF it is given: whoever schedules it holds a promise.  With
    rehome_inputs and more FASTA than one job is given (rehome_batches), the PAF is split by genome
    first, and each batch filtered in a job of its own (filter_paf_unalign_batches) """
    if not rehome_inputs:
        return job.addChildJobFn(filter_paf_unalign, paf_id, opts, **filter_paf_unalign_resources(paf_id.size)).rv()
    gfa_id, seq_id_map = rehome_inputs
    batches = rehome_batches(seq_id_map)
    if len(batches) == 1:
        rehome_bytes = gfa_id.size + sum(fasta_raw_size(fa_id) for fa_id in batches[0].values())
        return job.addChildJobFn(filter_paf_unalign, paf_id, opts, (gfa_id, batches[0]),
                                 **filter_paf_unalign_resources(paf_id.size, rehome_bytes, rehome_cores)).rv()
    split_job = job.addChildJobFn(split_paf_by_event, paf_id, [sorted(batch) for batch in batches],
                                  disk=max(2 * paf_id.size, 2**31),
                                  walltime=cactus_walltime(60 + PAF_UNALIGN_SECS_PER_GB * paf_id.size / 1e9,
                                                           io_bytes=2 * paf_id.size))
    return split_job.addFollowOnJobFn(filter_paf_unalign_batches, split_job.rv(), opts, gfa_id, batches, rehome_cores,
                                      walltime=cactus_walltime()).rv()

def filter_paf_unalign_batches(job, batch_paf_ids, opts, gfa_id, batches, rehome_cores):
    """ filter_paf_unalign on each batch's lines (split_paf_by_event), with its genomes' FASTA files,
    then the outputs concatenated in batch order """
    out_paf_ids = {}
    for i, (batch_paf_id, batch) in enumerate(zip(batch_paf_ids, batches)):
        rehome_bytes = gfa_id.size + sum(fasta_raw_size(fa_id) for fa_id in batch.values())
        out_paf_ids[i] = job.addChildJobFn(filter_paf_unalign, batch_paf_id, opts, (gfa_id, batch),
                                           log_prefix='batch {} of {}: '.format(i + 1, len(batches)),
                                           **filter_paf_unalign_resources(batch_paf_id.size, rehome_bytes, rehome_cores)).rv()
    return job.addFollowOnJobFn(merge_pafs_sized, out_paf_ids, merged_name='mg.unalign.paf', walltime=cactus_walltime()).rv()

# the columns gaffilter -x writes to its --junctions log, one row per junction between two pieces
# placed apart on the reference (a jump, an inversion or a cross-chromosome join)
JUNCTION_COLUMNS = ['query', 'chrom', 'p_idx', 'p_s', 'p_e', 'q_idx', 'q_s', 'q_e', 'p_new', 'q_new', 'gap', 'kind',
                    'dr', 'c1', 'x1', 'c2', 'x2', 'exempt', 'act']
# two junctions are the same one when both reference endpoints agree to within this (either way round)
JUNCTION_RECURRENCE_TOL = 10000

def junction_recurrence(rows):
    """ for each junction row (a list of JUNCTION_COLUMNS fields), the number of distinct haplotypes
    (the query name up to its first |) with a junction of the same kind whose reference endpoints
    (c1:x1, c2:x2) both lie within JUNCTION_RECURRENCE_TOL of this one's, in either order.  It counts
    the row's own haplotype, so 1 means a singleton.  This is the overlap pilot's supported-jump
    test: a jump two or more haplotypes walk is structure, a singleton is suspect """
    col = {name: i for i, name in enumerate(JUNCTION_COLUMNS)}
    tol = JUNCTION_RECURRENCE_TOL
    ends = []
    buckets = {}
    for i, row in enumerate(rows):
        a = (row[col['c1']], int(row[col['x1']]))
        b = (row[col['c2']], int(row[col['x2']]))
        ends.append((row[col['kind']], row[col['query']].split('|')[0], a, b))
        for c, x in (a, b):
            buckets.setdefault((row[col['kind']], c, x // tol), []).append(i)
    def near(p, q):
        return p[0] == q[0] and abs(p[1] - q[1]) <= tol
    counts = []
    for kind, hap, a, b in ends:
        candidates = set()
        for k in (-1, 0, 1):
            candidates.update(buckets.get((kind, a[0], a[1] // tol + k), ()))
        haps = set()
        for j in candidates:
            kind2, hap2, a2, b2 = ends[j]
            if (near(a, a2) and near(b, b2)) or (near(a, b2) and near(b, a2)):
                haps.add(hap2)
        counts.append(len(haps))
    return counts

def merge_junction_logs(job, junction_id_map):
    """ merge the per-genome junction logs of the exact overlap filter, adding the recurrence column
    (junction_recurrence()), which only all the genomes together can give """
    rows = []
    for event in sorted(junction_id_map):
        if junction_id_map[event]:
            with open(job.fileStore.readGlobalFile(junction_id_map[event])) as junction_file:
                for line in junction_file:
                    if line.strip() and not line.startswith('#'):
                        rows.append(line.rstrip('\n').split('\t'))
    counts = junction_recurrence(rows)
    merged_path = os.path.join(job.fileStore.getLocalTempDir(), 'junctions.tsv')
    with open(merged_path, 'w') as merged_file:
        merged_file.write('#' + '\t'.join(JUNCTION_COLUMNS + ['recurrence']) + '\n')
        for row, count in zip(rows, counts):
            merged_file.write('\t'.join(row + [str(count)]) + '\n')
    RealtimeLogger.info('Exact overlap filter: {} junctions logged across {} genomes, {} of them in a single haplotype'.format(
        len(rows), len(junction_id_map), counts.count(1)))
    return job.fileStore.writeGlobalFile(merged_path)

# minigraph mapping, per job and per GB of sanitized fasta.  Both re-fitted on the 27,097
# mappings of an HPRC v2.1 run, the first at scale with the faster minigraph, which separate
# cleanly into the two populations the line was drawn through: 456 whole-genome haplotypes
# (~3.1 GB of fasta, p50 712 s, p90 1053 s, max 1499 s) and 26,641 per-chromosome ones
# (0.05-0.26 GB, p50 100 s, p99 440 s, max 713 s).  Through those the slope is 250 s/GB at the
# p90 and 330 s/GB at the p99, so 400 sits above the measurement everywhere; 1200 came from the
# slower fork, where the same whole-genome mapping ran to a p90 of 4062 s.
#
# The intercept is the tail allowance, and it used to be sized against a per-chromosome max of
# 3521 s over 11,390 invocations -- 3x its own p99, taken to be cluster contention rather than
# anything the fasta size can see.  That tail is now 713 s against a p99 of 440 s, 1.6x rather
# than 3x, so 2000 was buying a cushion that costs more than it is worth: it put all 18,927
# mapping jobs of that run above an hour, which on a cluster whose shortest partition is an hour
# is the entire scheduling decision.  600 holds every per-chromosome mapping under the hour while
# still covering the observed worst by 3x, and leaves the whole-genome pass -- where the per-GB
# term dominates anyway -- around 2 h against a 1499 s worst.
MINIGRAPH_MAP_SECS = 600
MINIGRAPH_MAP_SECS_PER_GB = 400

# Re-deriving one genome's PAF from a GAF it already has (--inGAF): the same gaf2unstable/gaffilter/
# gaf2paf chain minigraph_map_one runs, without the minigraph.  Those three came to p99 18s and max
# 29s per genome across the HPRC runs (gaf2unstable|gaffilter n=11380), so this is the GAF read and
# the graph load rather than the chain itself, keyed off the shard the way the memory request is.
TRANSLATE_GAF_SECS_PER_GB = 400

# check_reusable_gaf loads the graph and resolves a sample of records against it.
GAF_CHECK_SECS = 600

def minigraph_map_all(job, options, config, gfa_id, fa_id_map, graph_event, in_gaf_map=None, scores_id=None,
                      gaf_only=False):
    """ top-level job to run the minigraph mapping in parallel, returns paf.

    a genome that in_gaf_map already has mappings for has its PAF re-derived from them rather
    than being mapped again -- see translate_gaf_one()

    gaf_only maps every genome exactly the same way but stops at the GAF, returning (None, merged
    PanSN GAF, None).  The third value is otherwise the exact overlap filter's merged junction log
    (merge_junction_logs), or None when <graphmap GAFOverlapFilterExact> is off.  It is how zipAlleles with zipWalks="gaf" gets the walks graphmap would see on the
    graph before it is zipped (cactus_minigraph.zip_alleles_workflow) """
    assert not (gaf_only and in_gaf_map)
    # hang everything on this job, to self-contain workflow
    top_job = Job(walltime=cactus_walltime())
    job.addChild(top_job)

    mg_cores = getOptionalAttrib(findRequiredNode(config.xmlRoot, "graphmap"), "cpu", typeFn=int, default=1)
    # left-aligning writes out the graph's node sequences next to it, and reads them back in along
    # with the genome
    left_align = getOptionalAttrib(findRequiredNode(config.xmlRoot, "graphmap"), "leftAlign", typeFn=bool, default=False)
    # the exact overlap filter needs tools a stale cactus-gfa-tools does not have: find that out once,
    # here, rather than in every mapping job
    exact_filter = not gaf_only and overlap_filter_exact(config.xmlRoot)
    if exact_filter:
        check_overlap_filter_tools(config.xmlRoot)

    # do the mapping
    gaf_id_map = {}
    paf_id_map = {}
    junction_id_map = {}
                
    # the estimate below is anchored on the query, which holds while the graph is no bigger than the
    # chromosome the query came from.  the mgSplitWholeGenomeRef second pass breaks that -- the graph
    # is whole-genome while the query stays one chromosome, so the index dominates and the graph term
    # has to carry it: measured at ~5.5x the (already decompressed) GFA on HPRC, against the 2x below.
    # it must be gated on batch as well as the option: the option's own first pass maps whole-genome
    # queries against a whole-genome graph, where the query anchor still holds and 2x is right
    gfa_coefficient = 6 if options.batch and getattr(options, 'mgSplitWholeGenomeRef', False) else 2
    # ...as long as the inputs are whole genomes.  --mgSplit on inputs that are already one
    # chromosome (useful for benchmarking a chromosome at a time) maps a ~66 Mb chr20 against the
    # 3.13 GB whole-genome reference-only GFA in that first pass: the query term asked ~11 GB, and on
    # 2000 HPRC-style chr20 haplotypes every first try was killed at ~10.6 GB, right after loading the
    # graph.  Their retries at ~21 GB peaked at 13.1-20.6 GB (p50 17.2, n=157): 4.2-6.6x the GFA,
    # whatever the query.  So outside batch the request never drops below 8x the GFA (25 GB there).
    # On whole-genome queries the 72x query term is far bigger (~216 GB asked, 59-69 GB used on
    # HPRC), so nothing changes there.  Batch is left as it was: its graph is the chromosome's own,
    # or a whole-genome one that gets the 6x above
    min_unbatched_gfa_coefficient = 8
    # the mgSplit first pass maps to a graph of the reference alone, where the query anchor does not hold
    # either.  against the CHM13-only graph (3.13 GB), on 10 threads, a whole human haplotype (3.05 GB)
    # peaked at 69.0 GB, where 72x the query asks for 220, and the 0.25 GB of contigs k-mer binning left
    # of 8 haplotypes at 26.4 GB: ~7.2x the graph and ~15x the query.  8x and 20x were asked on that, which
    # a GRCh38-first 30-haplotype run showed to be too little on 12 threads with the minigraph of PR #2147:
    # against the GRCh38-only graph (3.11 GB) its two jobs of leftover contigs (about 0.31 and 0.99 GB) peaked
    # at 40.1 and 52.9 GiB where 29.0 and 41.6 were asked, and both were killed on their first try: ~11.8x
    # the graph and ~20x the query.  (The same graph on 4 threads with the stock minigraph: 28.9 and 35.7 GiB;
    # CHM13-first on 12 threads: 28.0 of the 29.2 asked.)  14x and 24x ask 1.18x both peaks, and are above
    # the floor
    fa_coefficient = 72
    if getattr(options, 'mgSplit', False) and not options.batch:
        gfa_coefficient = 14
        fa_coefficient = 24
    def one_genome_memory(fa_size):
        """ the memory of a minigraph_map_one() job, before cactus_clamp_memory() """
        mem = fa_coefficient*fa_size + gfa_coefficient*gfa_id.size
        if options.batch:
            # the memory heuristc seems to drastically underestimate some chromosomes in batch mode...
            return 2 * mem
        return max(mem, min_unbatched_gfa_coefficient*gfa_id.size)

    # every genome whose contigs can name a step in the GAF's paths, which is more than the
    # genomes being mapped: --refFromGFA takes the reference out of the sequence map
    genome_names = set(fa_id_map.keys())
    # the first reference: the exact overlap filter gives its records the stock rule, as filter_paf does
    reference = None
    if options.reference:
        reference = options.reference if type(options.reference) is str else options.reference[0]
        genome_names.add(reference)
    # the genomes to map, grouped into minigraph calls of about <graphmap minigraphMapBatchBytes> of fasta
    # each (minigraph_map_batch), or each in a job of its own (minigraph_map_one) when that is 0.  Only the
    # per-chromosome pass (batch) is grouped: there every job loads and indexes the same whole-genome
    # graph to map a few contigs on mostly idle cores
    batch_jobs = {}
    batch_bytes, batch_cores = minigraph_map_batch_config(config.xmlRoot, mg_cores) if options.batch else (0, 1)
    if batch_bytes > 0:
        # Toil refuses a job that asks for more than --maxCores or --maxDisk, on any batch system, and none can run
        # one that asks for more cores than a node has (CACTUS_MAX_CORES: --maxCores, the machine, the biggest
        # Slurm node)
        max_cores = int(os.environ.get('CACTUS_MAX_CORES', sys.maxsize))
        if options.maxCores:
            max_cores = min(max_cores, int(options.maxCores))
        if options.batchSystem.lower() in ['single_machine', 'singlemachine']:
            max_cores = min(max_cores, cactus_cpu_count())
        max_disk = int(options.maxDisk) if getattr(options, 'maxDisk', None) else sys.maxsize
        # the most memory a job may ask for (cactus_clamp_memory)
        max_memory = int(os.environ.get('CACTUS_MAX_MEMORY', sys.maxsize))
        slurm_nodes_known = os.environ.get('CACTUS_SLURM_NODES_KNOWN') == '1'
        to_map = [(event, fasta_raw_size(fa_id)) for event, fa_id in fa_id_map.items() if not (in_gaf_map and event in in_gaf_map)]
        batches = minigraph_map_batches(to_map, batch_bytes)
        calls, batched_genomes, cores_cap = 0, 0, batch_cores
        for i, batch in enumerate(batches):
            fa_ids = [fa_id_map[event] for event in batch]
            fa_sizes = [fasta_raw_size(fa_id) for fa_id in fa_ids]
            fa_bytes = sum(fa_sizes)
            batch_name = '{}.batch{}of{}'.format(options.mg_chrom_name, i + 1, len(batches))
            # a batch the run may not ask enough memory for maps fewer genomes at once, on fewer cores
            cores_cap, memory_cap = minigraph_map_batch_limits(options.batchSystem, batch_cores, mg_cores,
                                                               max(one_genome_memory(s) for s in fa_sizes),
                                                               max_cores, max_memory, slurm_nodes_known)
            cores = minigraph_map_batch_fit_cores(gfa_id.size, fa_sizes, cores_cap, memory_cap)
            if cores == 0:
                RealtimeLogger.info('{} would need {} bytes of memory even on one core, more than a job may ask for ({}): '
                                    'its {} genomes are mapped one per job instead'.format(
                                        batch_name, minigraph_map_batch_memory(gfa_id.size, fa_sizes, 1), memory_cap,
                                        len(batch)))
                continue
            if cores < cores_cap:
                RealtimeLogger.info('{} maps on {} cores rather than {}, which would need {} bytes of memory: more than a '
                                    'job may ask for ({})'.format(batch_name, cores, cores_cap,
                                                                 minigraph_map_batch_memory(gfa_id.size, fa_sizes, cores_cap),
                                                                 memory_cap))
            calls += 1
            batched_genomes += len(batch)
            batch_job = top_job.addChildJobFn(minigraph_map_batch, config, batch_name, batch, fa_ids, gfa_id, scores_id=scores_id,
                                              gaf_only=gaf_only, reference=reference,
                                              cores=cores,
                                              memory=cactus_clamp_memory(minigraph_map_batch_memory(gfa_id.size, fa_sizes, cores)),
                                              disk=min(max_disk, 6*fa_bytes + (2 if left_align and not gaf_only else 1)*gfa_id.size),
                                              walltime=cactus_walltime(minigraph_map_batch_secs(fa_bytes, cores, gaf_only),
                                                                       io_bytes=2*fa_bytes + gfa_id.size))
            for event in batch:
                batch_jobs[event] = batch_job
        # the calls issued: a batch too big for a job is not one
        RealtimeLogger.info('Mapping {} genomes of {} in {} minigraph calls of up to {} bytes of fasta on up to {} cores{}'.format(
            batched_genomes, options.mg_chrom_name, calls, batch_bytes, cores_cap,
            ', and {} genomes one per job'.format(len(to_map) - batched_genomes) if batched_genomes < len(to_map) else ''))

    for event, fa_id in fa_id_map.items():
        if event in batch_jobs:
            # each genome's own outputs, cut out of its batch's: the merges below see what they always have
            gaf_id_map[event] = batch_jobs[event].rv(event, 0)
            paf_id_map[event] = batch_jobs[event].rv(event, 1)
            if exact_filter:
                junction_id_map[event] = batch_jobs[event].rv(event, 2)
            continue
        # the fasta's size uncompressed: a pangenome's are bgzipped
        fa_size = fasta_raw_size(fa_id)
        mem = one_genome_memory(fa_size)
        event_name = event
        if options.batch:
            event_name = '{}.{}'.format(event, options.mg_chrom_name)
        if in_gaf_map and event in in_gaf_map:
            # no minigraph: gaf2unstable/gaffilter/gaf2paf against the new graph is the whole job.
            # gaffilter reads its input into memory, as it does when mapping.  the input fasta is
            # only fetched when left-aligning, which needs it to produce what mapping would
            gaf_shard_id = in_gaf_map[event]
            la_fa_id = fa_id if left_align else None
            la_bytes = fa_size + gfa_id.size if left_align else 0
            map_job = top_job.addChildJobFn(translate_gaf_one, config, event_name, gaf_shard_id, gfa_id, genome_names,
                                            fa_file_id=la_fa_id, reference=reference,
                                            disk=12*gaf_shard_id.size + 2*gfa_id.size + la_bytes,
                                            memory=cactus_clamp_memory(24*gaf_shard_id.size + 4*gfa_id.size + la_bytes),
                                            walltime=cactus_walltime(TRANSLATE_GAF_SECS_PER_GB * gaf_shard_id.size / 1e9,
                                                                     io_bytes=2*gaf_shard_id.size + gfa_id.size + la_bytes))
        else:
            map_job = top_job.addChildJobFn(minigraph_map_one, config, event_name, fa_id, gfa_id, scores_id=scores_id,
                                            gaf_only=gaf_only, reference=reference,
                                            cores=mg_cores, disk=5*fa_size + (2 if left_align and not gaf_only else 1)*gfa_id.size,
                                            memory=cactus_clamp_memory(mem),
                                            walltime=cactus_walltime(MINIGRAPH_MAP_SECS + MINIGRAPH_MAP_SECS_PER_GB * fa_size / 1e9,
                                                                     io_bytes=2*fa_size + gfa_id.size))
        gaf_id_map[event] = map_job.rv(0)
        paf_id_map[event] = map_job.rv(1)
        if exact_filter:
            junction_id_map[event] = map_job.rv(2)

    # merge up.  these two are the merges whose inputs scale with the number of genomes, so they get
    # sized off them rather than taking the default; the GAF one also bgzips, so give it the mapping
    # cores instead of leaving bgzip single-threaded.  merge_pafs_sized resolves the promises and
    # sets the real disk and walltime from them, so these two are just the coordination job
    merge_name = getattr(options, 'mg_chrom_name', None) if options.batch else None
    merge_name = merge_name if merge_name else 'merged'
    paf_merge_job = None
    if not gaf_only:
        paf_merge_job = top_job.addFollowOnJobFn(merge_pafs_sized, paf_id_map,
                                                 merged_name='{}.paf'.format(merge_name), walltime=cactus_walltime())
    gaf_merge_job = top_job.addFollowOnJobFn(merge_pafs_sized, gaf_id_map, gzip=True,
                                             merged_name='{}.gaf'.format(merge_name),
                                             gzip_cores=mg_cores, walltime=cactus_walltime())
    # the exact overlap filter's junction logs: each genome's is only its own, and whether a junction
    # recurs in other haplotypes is the first thing a reviewer asks of it
    junctions_id = None
    if exact_filter:
        junctions_id = top_job.addFollowOnJobFn(merge_junction_logs, junction_id_map, walltime=cactus_walltime()).rv()

    return paf_merge_job.rv() if paf_merge_job else None, gaf_merge_job.rv(), junctions_id

# id=EVENT|CONTIG, as it appears in a stable GAF's query column and in each of its path segments
# anchored to a field start (line start or tab) or a path-segment orientation mark, because
# "id=" is only a name prefix in those positions.  unanchored it also fires inside a contig
# name that happens to contain id=...|, rewriting a name that exists in no graph and no input
gaf_pansn_re = re.compile(r'(^|[\t><])id=([^|\t\n<>]+)\|')

def pansn_to_event_map(names):
    """ SAMPLE#HAP -> seqfile event, for the genomes in names.  event_to_pansn_prefix is lossy
    (both S288C and S288C#0 give S288C#0), so going back needs the event names to hand """
    prefix_map = {}
    for event in names:
        prefix_map.setdefault(event_to_pansn_prefix(event), event)
    return prefix_map

def cactus_name_to_event(event, names, prefix_map):
    """ the seqfile event that the EVENT of an id=EVENT| name is, or None.  a GAF from a cactus that
    kept the #0 of a genome given that way (id=S288C#0|) finds the genome (S288C) through prefix_map.
    a '.' is never a haplotype here: id=HG002.1| is the genome HG002.1, not HG002#1 """
    if event in names:
        return event
    try:
        return prefix_map.get(event_to_pansn_prefix(event))
    except RuntimeError:
        return None

# SAMPLE#HAP, as it appears in a published (PanSN) GAF's query column and in each of its path
# segments.  anchored like gaf_pansn_re above, and stopping at the second '#' so that a PanSN
# phase block (SAMPLE#HAP#CONTIG#PHASEBLOCK) is left in the contig part where it belongs
pansn_gaf_re = re.compile(r'(^|[\t><])([^|\t\n<>#]+#[^|\t\n<>#]+)#')

def gaf_from_pansn(names, gaf_path, out_path):
    """ the inverse of gaf_to_pansn(): rewrite a published GAF's PanSN SAMPLE#HAP#CONTIG names back
    to cactus's id=EVENT|CONTIG, so it can be resolved against a cactus-named GFA again.

    a prefix that is not one of the seqfile's genomes is left alone rather than mangled, which
    covers both an already-cactus-named GAF (from a cactus old enough to have published one) and
    any contig name that happens to look like a PanSN prefix.  a genome spelled with its #0 in such
    a GAF (id=S288C#0|) is updated to the seqfile's spelling (id=S288C|) """
    prefix_map = pansn_to_event_map(names)

    def replace(m):
        event = prefix_map.get(m.group(2))
        if event is None:
            return m.group(0)
        return '{}id={}|'.format(m.group(1), event)

    def replace_cactus(m):
        event = cactus_name_to_event(m.group(2), names, prefix_map)
        if event is None or event == m.group(2):
            return m.group(0)
        return '{}id={}|'.format(m.group(1), event)

    with open(gaf_path, 'r') as in_file, open(out_path, 'w') as out_file:
        for line in in_file:
            out_file.write(gaf_pansn_re.sub(replace_cactus, pansn_gaf_re.sub(replace, line)))

def split_gaf_by_event(job, gaf_id, names, gaf_path):
    """ split a published (merged) GAF into one file per genome, returning {event: file id} """
    work_dir = job.fileStore.getLocalTempDir()
    local_gaf_path = os.path.join(work_dir, 'extend.gaf.gz' if gaf_path.endswith('.gz') else 'extend.gaf')
    job.fileStore.readGlobalFile(gaf_id, local_gaf_path)
    shard_dir = os.path.join(work_dir, 'shards')
    os.makedirs(shard_dir)

    shard_paths, dropped = split_gaf_file_by_event(local_gaf_path, names, shard_dir)

    if dropped:
        RealtimeLogger.info('Ignoring mappings in {} for {}name(s) not in the seqfile: {}'.format(
            gaf_path, 'at least ' if len(dropped) >= MAX_DROPPED_NAMES_REPORTED else '{} '.format(len(dropped)),
            ' '.join(sorted(dropped))))
    RealtimeLogger.info('Reusing mappings for {} genome(s) from {}'.format(len(shard_paths), gaf_path))

    return {event: job.fileStore.writeGlobalFile(shard_path) for event, shard_path in shard_paths.items()}

# how many unrecognised names a split reports before it stops collecting them.  the genome part of
# a name is normally one of a handful, but a name in neither naming falls back to its contig
MAX_DROPPED_NAMES_REPORTED = 20

def split_gaf_file_by_event(gaf_path, names, shard_dir):
    """ split a published (merged) GAF into one file per genome, returning ({event: path}, dropped names).

    the merged GAF is a concatenation of the per-genome files, so this puts each genome's mappings
    back exactly as minigraph_map_one() left them -- which is what lets the reused mappings be
    re-derived by the very same code that produced them in the first place.

    genomes in the GAF that are not in names are dropped, not an error: --refFromGFA legitimately
    takes the reference out of the sequence map.  cactus-minigraph --inGFA is where a genome
    missing from the seqfile is caught, because there it is unrecoverable """
    prefix_map = pansn_to_event_map(names)

    def event_of(query_name):
        """ the seqfile event a GAF query column belongs to, or None """
        if query_name.startswith('id='):
            barpos = query_name.find('|')
            return cactus_name_to_event(query_name[3:barpos], names, prefix_map) if barpos > 3 else None
        hashpos = query_name.find('#')
        if hashpos < 0:
            return None
        hashpos2 = query_name.find('#', hashpos + 1)
        if hashpos2 < 0:
            return None
        return prefix_map.get(query_name[:hashpos2])

    shard_paths = {}
    dropped = set()
    # the merged GAF groups each genome's records together, so one handle at a time is enough.
    # append mode keeps it correct even if some other producer interleaved them
    cur_event, cur_file = None, None
    opener = gzip.open if gaf_path.endswith('.gz') else open
    with opener(gaf_path, 'rt') as gaf_file:
        for line in gaf_file:
            tab = line.find('\t')
            if tab < 0:
                continue
            query_name = line[:tab]
            event = event_of(query_name)
            if event is None:
                # report the genome part of the name, in whichever naming it is in.  a name that
                # carries no genome at all falls back to the whole contig, so this is bounded by
                # contig count rather than genome count and needs a cap of its own
                if len(dropped) < MAX_DROPPED_NAMES_REPORTED:
                    dropped.add(query_name[3:query_name.find('|')] if query_name.startswith('id=') and '|' in query_name
                                else query_name.split('#')[0])
                continue
            if event != cur_event:
                if cur_file:
                    cur_file.close()
                if event not in shard_paths:
                    shard_paths[event] = os.path.join(shard_dir, '{}.gaf'.format(event))
                cur_file = open(shard_paths[event], 'a')
                cur_event = event
            cur_file.write(line)
    if cur_file:
        cur_file.close()

    return shard_paths, dropped

def gaf_to_pansn(gaf_path, out_path):
    """ rewrite cactus's internal id=EVENT|CONTIG names as PanSN SAMPLE#HAP#CONTIG

    minigraph_gfa_to_pansn() converts the GFA on the way out, but the GAF was left in cactus
    naming, so the two files cactus publishes sat in different namespaces.  Nothing inside
    cactus was affected -- gaf2unstable runs above on the cactus-named GAF against the
    cactus-named GFA -- but a reader of the published pair could not resolve a GAF path
    segment against the graph it came from.

    Both the query column and the path column are rewritten: id=EVENT| appears in each and
    nowhere else in the record, so a single substitution over the line covers it. """
    with open(gaf_path, 'r') as in_file, open(out_path, 'w') as out_file:
        for line in in_file:
            out_file.write(gaf_pansn_re.sub(lambda m: m.group(1) + event_to_pansn_prefix(m.group(2)) + '#', line))

def minigraph_map_one(job, config, event_name, fa_file_id, gfa_file_id, scores_id=None, gaf_only=False, reference=None):
    """ Run minigraph to map a Fasta file to a GFA graph, producing a GAF output.  scores_id is a
    trained scoring model to derive minigraph's base-alignment penalties from.  gaf_only returns
    (PanSN GAF, None, None): the same GAF as the mapping publishes, without deriving a PAF from it.
    Otherwise returns what stable_gaf_to_paf() does.  reference is the (first) reference event """

    start_time = timeit.default_timer()
    work_dir = job.fileStore.getLocalTempDir()
    gfa_path = os.path.join(work_dir, "mg.gfa")
    fa_path = os.path.join(work_dir, "{}.fa".format(event_name))
    if fa_path == gfa_path or fa_path == gfa_path + ".gz":
        gfa_path += ".1"
    gaf_path = os.path.join(work_dir, "{}.gaf".format(event_name))
    
    job.fileStore.readGlobalFile(gfa_file_id, gfa_path)
    # plain or (bg)gzipped: minigraph, cactus_softmask2hardmask and paffy left_align all read either
    job.fileStore.readGlobalFile(fa_file_id, fa_path)

    cactus_call(parameters=minigraph_map_command(job, config, work_dir, gfa_path, fa_path, gaf_path, scores_id),
                job_memory=job.memory)

    if gaf_only:
        # what stable_gaf_to_paf() below publishes: minigraph's own GAF, renamed to PanSN
        pansn_gaf_path = gaf_path + '.pansn'
        gaf_to_pansn(gaf_path, pansn_gaf_path)
        result = job.fileStore.writeGlobalFile(pansn_gaf_path), None, None
    else:
        result = stable_gaf_to_paf(job, config, gaf_path, gfa_path, fa_path=fa_path, reference=reference)
    RealtimeLogger.info('Mapped {} in {:.1f} s on {} cores'.format(event_name, timeit.default_timer() - start_time, int(job.cores)))
    return result

def minigraph_map_command(job, config, work_dir, gfa_path, fa_path, gaf_path, scores_id=None):
    """ the command minigraph_map_one() and minigraph_map_batch() map with: minigraph with the config's
    mapping options on the job's cores, behind the optional hardmasking of the fasta """
    # parse options from the config
    xml_node = findRequiredNode(config.xmlRoot, "graphmap")
    minigraph_opts = getOptionalAttrib(xml_node, "minigraphMapOptions", str, default="")     
    opts_list = minigraph_opts.split()
    # add required options if not present
    if "-c" not in opts_list:
        opts_list += ["-c"]
    if "-t" not in opts_list:
        opts_list += ["-t", str(int(job.cores))]
    # input cut at anchors (<graphmap endPins>): keep the alignments of contig ends that graph chaining loses
    from cactus.refmap.end_pins import end_pin_map_options
    opts_list += end_pin_map_options(xml_node, opts_list)
    # penalties given in minigraphMapOptions win over the trained ones
    if scores_id and "--wfa-pen" not in opts_list and getOptionalAttrib(xml_node, "lastTrainMap", typeFn=bool, default=False):
        scores_path = os.path.join(work_dir, "mg.train")
        job.fileStore.readGlobalFile(scores_id, scores_path)
        opts_list += ["--wfa-pen", ",".join(str(p) for p in minigraph_wfa_penalties(parse_train_file(scores_path)))]

    cmd = []

    # optional hardmasking of softmasked fasta input (to ignore masked sequence)
    mg_fa_path = fa_path
    mask_filter = getOptionalAttrib(xml_node, "maskFilter", int, default=-1)
    if mask_filter >= 0:
        cmd += [['cactus_softmask2hardmask', fa_path, '-m', str(mask_filter)]]
        mg_fa_path = '-'

    # run minigraph mapping
    cmd += [["minigraph", gfa_path, mg_fa_path, "-o", gaf_path] + opts_list]
    return cmd

# minigraph_map_batch() resources, measured on batches of 4-48 HPRC haplotypes mapped at -t 28-32 to the
# per-chromosome graphs of a 30- and a 464-haplotype run (each holding the whole of CHM13, ~3.2 GB of GFA):
# - peak memory is the graph and its index, ~6.1x the GFA, plus ~33.4 bytes per bp of the contigs being mapped at
#   once (one per thread), not of the whole batch: 87.6 GB for 48 chr20 haplotypes (32 of their 56 contigs at
#   once), 153.9 GB for 16 chr1 haplotypes (32 contigs), 52.4 GB for 4 of them (8 contigs)
# - minigraph used ~7,700 CPU s per GB of chr20 fasta and ~5,300 per GB of chr1 against the 464-haplotype graphs,
#   keeping 77-88% of 32 threads busy.  Graphs of more haplotypes take longer: --walltimeFactor and Toil's
#   --doubleTime are there for that
# - the one-threaded filter chain took 55-95 s per batch: ~55 s of reading the graph, which MINIGRAPH_MAP_SECS
#   covers, and ~12 s per GB of fasta
# Memory was then 7x the GFA + 36x the bytes in flight, which a 30-haplotype cactus-pangenome on Slurm (74 batches
# of up to 1.5 GB on 32 cores) showed to be too little: at 32 threads the graph and its index alone peak at 8.0x the
# GFA (chrM, 16 genomes of 16.5 kb: 24.9 GB, killed at 21.8 GB on its first try), and chromosomes rich in segmental
# duplications take up to ~38 bytes per byte in flight (chr22, 30 genomes, 1.46 GB: 80.7 GB where 74.4 was asked;
# chrY, chr19 and chr14 also reached their request).  10x and 42x ask at least 1.14x every peak measured (median
# 1.4x): those five batches rerun without a limit, the run's other 69, and 32 chr20 haplotypes on graphs of 30, 864
# and 2,000 haplotypes.
# The minigraph of cactus PR #2147 (ffdab9c) takes more at 32 threads.  Over the 30-way's chromosomes, 33 batches of
# 14-30 genomes mapped with each minigraph on the same inputs peaked 8.3 GiB higher with it at the median (0.1 to
# 17.3), up to 86.0 GiB of the 86.2 asked (chr22; chr19 0.94 and chrY 0.93 of theirs, where b6a4990's highest was
# 0.87).  On one node, chr21 as one batch of 30 genomes took 57.7 GiB with b6a4990 and 63.6 with ffdab9c at 32
# threads (63.5 without its --wfa-n-run), but 40.2 and 39.5 at 16.  So it is not a fixed cost per thread: it shows
# when every genome of the batch is in flight at once.  And it did not grow with the bytes in flight (0 to about
# 9 GiB per GB), so a higher factor on those would not fit it: 48x for 42x would leave chr22 at 0.91 of its request
# and add about 22 GB to every chr1 batch.  0.4 GB per core (12.8 GB at 32) asks at least 1.14x every peak of
# either minigraph at 32 threads (ffdab9c's highest is 0.88 of its request).  Measured at 32 and 16 threads only.
# That was on CHM13-first graphs.  A GRCh38-first 30-haplotype run (38 batches of up to 4 GB on 32 cores, minigraph
# a097761) took more: chrY's 14 genomes (0.60 GB) peaked at 78.0 GiB where 64.0 was asked and were killed on their
# first try, and the two chr1 batches of 15 genomes (3.75 GB) reached 180.3 and 175.4 GiB of the 187 asked (0.96
# and 0.93; the CHM13-first run of the same code peaked at 0.88).  Again not in step with the bytes in flight
# (chrY has the fewest), so the margin per core goes up rather than the 42x: 1.25 GB a core (40 GB at 32) asks
# 1.14x chrY's peak and 1.18x chr1's
MINIGRAPH_MAP_BATCH_GFA_MEM = 10
MINIGRAPH_MAP_BATCH_FA_MEM = 42
MINIGRAPH_MAP_BATCH_CORE_MEM = int(1.25e9)
MINIGRAPH_MAP_BATCH_CPU_SECS_PER_GB = 8000
MINIGRAPH_MAP_BATCH_EFFICIENCY = 0.75
MINIGRAPH_MAP_BATCH_FILTER_SECS_PER_GB = 30

# the most genomes in one minigraph_map_batch() call, whatever their bytes: the job reads each genome's fasta and
# writes three files for each, none of which the walltime estimate counts.  It only binds on the smallest
# chromosomes (all of chrM is a few MB), which minigraph_map_batches() shares out like any other
MINIGRAPH_MAP_BATCH_MAX_GENOMES = 500

def minigraph_map_batch_config(config_node, default_cores=1):
    """ (<graphmap minigraphMapBatchBytes>, <graphmap minigraphMapBatchCores>): the most bytes of fasta per batched
    minigraph call, 0 for none, and its cores, default_cores (at least 1) without the attribute.  The bytes may be
    written as a float (4e9) and are taken in whole bytes; the cores must be a whole number.  Anything else raises,
    whether or not batching is on: called up front by the commands that can batch, so that a typo fails at once
    rather than after the construction before the mapping.  Both are checked whatever default_cores is, so the
    mapping, which passes the cores it maps a genome with, can only raise where that check did """
    graphmap_node = findRequiredNode(config_node, "graphmap")
    def parse(name, default, ok, what):
        text = getOptionalAttrib(graphmap_node, name, typeFn=str, default=None)
        if text is None:
            return default
        try:
            value = float(text)
        except ValueError:
            value = math.nan
        if not (math.isfinite(value) and ok(value)):
            raise RuntimeError('<graphmap {}> must be {}, not "{}"'.format(name, what, text))
        return int(value)
    return (parse('minigraphMapBatchBytes', 0, lambda v: v == 0 or v >= 1, 'a number of bytes, 0 or at least 1'),
            parse('minigraphMapBatchCores', max(1, int(default_cores)), lambda v: v >= 1 and v == int(v),
                  'a whole number of cores, at least 1'))

def minigraph_map_batch_memory(gfa_bytes, fa_sizes, cores):
    """ memory for a minigraph_map_batch() job: the graph and its index, which every job pays once, the working
    memory of the contigs minigraph maps at once, one per thread: at most the biggest genomes of the batch, as many
    as it has cores (a genome is a chromosome here, in one or a few contigs), and a margin per thread.  The filter
    chain runs after minigraph has exited and holds less: the graph, its node sequences and the batch's fasta """
    cores = max(1, int(cores))
    in_flight = sum(sorted(fa_sizes, reverse=True)[:cores])
    return max(MINIGRAPH_MAP_BATCH_GFA_MEM * gfa_bytes + MINIGRAPH_MAP_BATCH_FA_MEM * in_flight +
               MINIGRAPH_MAP_BATCH_CORE_MEM * cores,
               3 * gfa_bytes + 2 * sum(fa_sizes))

def minigraph_map_batch_fit_cores(gfa_bytes, fa_sizes, cores, max_memory):
    """ the most cores, up to cores, on which minigraph_map_batch_memory() of a batch is at most max_memory, the
    most a job may ask for, or 0 if it is more even on one.  Fewer cores map fewer genomes at once; what is mapped
    does not depend on them.  Without this, cactus_clamp_memory() would cut the request to max_memory while the
    batch went on to use what the model says it needs """
    for fit in range(max(1, int(cores)), 0, -1):
        if minigraph_map_batch_memory(gfa_bytes, fa_sizes, fit) <= max_memory:
            return fit
    return 0

def minigraph_map_batch_limits(batch_system, batch_cores, one_genome_cores, one_genome_memory, max_cores=sys.maxsize,
                               max_memory=sys.maxsize, slurm_nodes_known=False):
    """ (cores, memory): the most cores a minigraph_map_batch() job asks for, and the most memory it may ask for
    (which minigraph_map_batch_fit_cores() then fits it to, on fewer cores if need be).  batch_cores is
    <graphmap minigraphMapBatchCores>; one_genome_cores and one_genome_memory are what the one-genome jobs the batch
    stands in for would ask (cpu, which --mapCores sets, and the biggest of their memory); max_cores and max_memory
    are CACTUS_MAX_CORES and CACTUS_MAX_MEMORY (--maxCores, --maxMemory, and the machine or the biggest Slurm node).
    On single_machine, and on Slurm when sinfo could be read, those are the nodes' own, and a batch is fitted to them.
    On any other batch system (or Slurm without sinfo) cactus cannot see the nodes, and --maxCores and --maxMemory
    may be caps on the whole run rather than any node's size: a batch asks for no more cores and memory than the
    jobs it stands in for, which a node that could run those can run, and --maxCores and --maxMemory cap it further.
    Decided by the batch system, not by whether a limit happens to be set """
    system = batch_system.lower()
    if system in ('single_machine', 'singlemachine') or (system == 'slurm' and slurm_nodes_known):
        return max(1, min(batch_cores, max_cores)), max_memory
    return max(1, min(batch_cores, one_genome_cores, max_cores)), min(max_memory, one_genome_memory)

def minigraph_map_batch_secs(fa_bytes, cores, gaf_only=False):
    """ walltime estimate for a minigraph_map_batch() job """
    secs = MINIGRAPH_MAP_SECS + MINIGRAPH_MAP_BATCH_CPU_SECS_PER_GB * fa_bytes / 1e9 / (MINIGRAPH_MAP_BATCH_EFFICIENCY * max(1, cores))
    if not gaf_only:
        secs += MINIGRAPH_MAP_BATCH_FILTER_SECS_PER_GB * fa_bytes / 1e9
    return secs

def minigraph_map_batches(sizes, batch_bytes, max_genomes=MINIGRAPH_MAP_BATCH_MAX_GENOMES):
    """ the genomes of sizes, [(event, fasta bytes)] in mapping order, cut into consecutive batches of
    about equal bytes and at most batch_bytes and max_genomes each (a genome bigger than batch_bytes is a
    batch of its own).  Depends on nothing but the sizes and their order """
    if not sizes:
        return []
    total = sum(size for _, size in sizes)
    # the batches share out the bytes, or the genomes when there are no bytes
    weights = [size for _, size in sizes] if total > 0 else [1] * len(sizes)
    left_bytes, left_weight = total, sum(weights)
    batches, batch = [], []
    for i, ((event, size), weight) in enumerate(zip(sizes, weights)):
        # start a new batch when this genome would take the current one past either cap, or more than half
        # of it past the batch's share
        if batch and (batch_size + size > batch_bytes or len(batch) >= max_genomes or batch_weight + weight / 2 > share):
            batches.append(batch)
            left_bytes -= batch_size
            left_weight -= batch_weight
            batch = []
        if not batch:
            # a batch's share is an even share of what the batches before it left, among the fewest batches
            # the caps allow for it.  One share of the whole, cut after cut, piles the cuts' remainders up into
            # a small extra batch at the end (31 genomes of 100 MB at 1.4e9 were 10, 10, 10 and 1 genomes; now
            # 10, 11 and 10), as would boundaries at multiples of that share once a genome over the byte cap
            # has jumped past several of them
            n = max(1, -(-left_bytes // batch_bytes), -(-(len(sizes) - i) // max_genomes))
            share = left_weight / n
            batch_size, batch_weight = 0, 0
        batch.append(event)
        batch_size += size
        batch_weight += weight
    batches.append(batch)
    return batches

class EventSplitWriter:
    """ the per-genome files a batch's output is split into, with only one of them open at a time, so that a
    batch's genomes (up to MINIGRAPH_MAP_BATCH_MAX_GENOMES) never meet the limit on a job's open files (1024 by
    default on Linux).  Each file is made empty up front, so a genome without lines still gets one, and lines
    are appended to it, so a genome whose lines are not contiguous still gets all of them """
    def __init__(self, out_paths):
        self.out_paths = out_paths
        for path in out_paths.values():
            open(path, 'w').close()
        self.event, self.file = None, None

    def write(self, event, text):
        if event != self.event:
            self.close()
            self.file = open(self.out_paths[event], 'a')
            self.event = event
        self.file.write(text)

    def close(self):
        if self.file:
            self.file.close()
        self.event, self.file = None, None

def split_lines_by_event(in_path, prefixes, out_paths, ordered=True, counts=None):
    """ write each line of in_path to out_paths[event], event the one prefixes (id=EVENT| -> EVENT) gives
    its first field (a cactus-named query).  ordered checks that each event's lines are contiguous and
    the events in the order of out_paths, as a GAF or PAF of a batch must have them.  counts, if given,
    gets each event's number of lines """
    order = {event: i for i, event in enumerate(out_paths)}
    out_files = EventSplitWriter(out_paths)
    last = -1
    try:
        with open(in_path, 'r') as in_file:
            for line in in_file:
                bar = line.find('|')
                event = prefixes.get(line[:bar + 1]) if bar >= 0 else None
                if event is None:
                    raise RuntimeError('{}: line names no genome of its batch: {}'.format(in_path, line[:200]))
                if ordered:
                    if order[event] < last:
                        raise RuntimeError('{}: {} comes back after the next genome started'.format(in_path, event))
                    last = order[event]
                out_files.write(event, line)
                if counts is not None:
                    counts[event] = counts.get(event, 0) + 1
    finally:
        out_files.close()

def rebase_junction_rows(in_path, prefixes, out_paths, offsets):
    """ split gaffilter's junction log for a batch into one per genome, as gaffilter writes it for that
    genome alone.  The rows (JUNCTION_COLUMNS) are in query-name order, one genome's contiguous, which is
    its own order; what differs are the record indices (p_idx, q_idx and the one in a trim:IDX: act),
    which count the batch's GAF: offsets gives the batch index of each genome's first record """
    col = {name: i for i, name in enumerate(JUNCTION_COLUMNS)}
    out_files = EventSplitWriter(out_paths)
    try:
        with open(in_path, 'r') as in_file:
            for line in in_file:
                toks = line.rstrip('\n').split('\t')
                bar = toks[0].find('|')
                event = prefixes.get(toks[0][:bar + 1]) if bar >= 0 else None
                if event is None or len(toks) != len(JUNCTION_COLUMNS):
                    raise RuntimeError('{}: unexpected junction row: {}'.format(in_path, line[:200]))
                off = offsets[event]
                for name in ('p_idx', 'q_idx'):
                    toks[col[name]] = str(int(toks[col[name]]) - off)
                act = toks[col['act']]
                if act.startswith('trim:'):
                    parts = act.split(':')
                    parts[1] = str(int(parts[1]) - off)
                    toks[col['act']] = ':'.join(parts)
                out_files.write(event, '\t'.join(toks) + '\n')
    finally:
        out_files.close()

def minigraph_map_batch(job, config, name, events, fa_file_ids, gfa_file_id, scores_id=None, gaf_only=False, reference=None):
    """ map a batch of genomes with one minigraph call over their fastas, concatenated in the given order,
    and run the filter chain (stable_gaf_to_paf_local) once over the batch.  Returns {event: (PanSN GAF id,
    PAF id, junction log id)}, for each genome exactly what minigraph_map_one() returns for it alone:

    - minigraph maps each contig on its own and writes the records in input order;
    - gaffilter decides each query on its own records and those of the other contigs of its haplotype
      (the query name up to its first |, so one genome);
    - gaf2unstable, gaf2paf, paffy left_align, the awk and gaf_to_pansn work line by line.

    What is not per genome is undone here: each genome's GAF, PAF and junction rows are cut out of the
    batch's, and the junction rows' record indices, which count the batch's GAF, are rebased to the
    genome's own (rebase_junction_rows).  gaffilter's summary is logged once, for the whole batch.
    gaf_only gives (PanSN GAF id, None, None) per genome, as minigraph_map_one() does.  name (CHROM.batchIofN)
    names the batch's files and log lines """
    times = [('start', timeit.default_timer())]
    work_dir = job.fileStore.getLocalTempDir()
    gfa_path = os.path.join(work_dir, "mg.gfa")
    fa_path = os.path.join(work_dir, "{}.fa".format(name))
    gaf_path = os.path.join(work_dir, "{}.gaf".format(name))
    job.fileStore.readGlobalFile(gfa_file_id, gfa_path)
    # one plain fasta: the genomes may be kept bgzipped in the jobstore, and a missing last newline would join
    # one genome's last line to the next genome's first header
    with open(fa_path, 'wb') as fa_file:
        for fa_file_id in fa_file_ids:
            with job.fileStore.readGlobalFileStream(fa_file_id) as fa_stream:
                gzipped = fa_stream.read(2) == b'\x1f\x8b'
            last = b'\n'
            with job.fileStore.readGlobalFileStream(fa_file_id) as fa_stream:
                in_stream = gzip.GzipFile(fileobj=fa_stream) if gzipped else fa_stream
                while True:
                    chunk = in_stream.read(1 << 24)
                    if not chunk:
                        break
                    fa_file.write(chunk)
                    last = chunk[-1:]
            if last != b'\n':
                fa_file.write(b'\n')
    RealtimeLogger.info('Mapping {}: {} genomes ({} bytes of fasta) in one minigraph call on {} cores: {}'.format(
        name, len(events), os.path.getsize(fa_path), int(job.cores), ' '.join(events)))
    times.append(('inputs', timeit.default_timer()))

    cactus_call(parameters=minigraph_map_command(job, config, work_dir, gfa_path, fa_path, gaf_path, scores_id),
                job_memory=job.memory)
    times.append(('minigraph', timeit.default_timer()))

    # each genome's records, which gaffilter's record indices count from the batch's first
    prefixes = {'id={}|'.format(event): event for event in events}
    event_paths = {event: os.path.join(work_dir, 'genome{}'.format(i)) for i, event in enumerate(events)}
    counts = {}
    split_lines_by_event(gaf_path, prefixes, {event: path + '.gaf' for event, path in event_paths.items()}, counts=counts)
    offsets, offset = {}, 0
    for event in events:
        offsets[event] = offset
        offset += counts.get(event, 0)

    junctions_path = None
    if not gaf_only:
        paf_path, junctions_path = stable_gaf_to_paf_local(job, config, gaf_path, gfa_path, fa_path=fa_path,
                                                           reference=reference)
        times.append(('filters', timeit.default_timer()))
        split_lines_by_event(paf_path, prefixes, {event: path + '.paf' for event, path in event_paths.items()})
        os.remove(paf_path)
        if junctions_path:
            rebase_junction_rows(junctions_path, prefixes, {event: path + '.junctions.tsv' for event, path in event_paths.items()},
                                 offsets)
    os.remove(gaf_path)
    os.remove(fa_path)

    results = {}
    for event in events:
        path = event_paths[event]
        gaf_to_pansn(path + '.gaf', path + '.gaf.pansn')
        os.remove(path + '.gaf')
        if gaf_only:
            results[event] = (job.fileStore.writeGlobalFile(path + '.gaf.pansn'), None, None)
        else:
            results[event] = (job.fileStore.writeGlobalFile(path + '.gaf.pansn'), job.fileStore.writeGlobalFile(path + '.paf'),
                              job.fileStore.writeGlobalFile(path + '.junctions.tsv') if junctions_path else None)
    times.append(('split', timeit.default_timer()))
    RealtimeLogger.info('Mapped {} in {:.1f} s on {} cores ({})'.format(
        name, times[-1][1] - times[0][1], int(job.cores),
        ', '.join('{} {:.1f} s'.format(step, t - times[i][1]) for i, (step, t) in enumerate(times[1:]))))
    return results

# how many reused GAF records the up-front check resolves before trusting the rest
GAF_REUSE_CHECK_RECORDS = 1000

def check_reusable_gaf(job, config, gaf_file_id, gfa_file_id, genome_names, gaf_path, gfa_path):
    """ Resolve the first few reused mappings against the graph, and fail with a diagnosis if they
    do not fit.

    The pair has to come from the same graphmap run.  The trap is that a --mgSplit run publishes
    <outName>.sv.gfa.gz and <outName>.gaf.gz that look like a pair and are not: the GAF is the
    whole-genome pass against the reference-only first-pass graph, while the GFA is the merged
    per-chromosome graphs.  Same stable coordinates, different node boundaries, so gaf2unstable
    fails on the tiling rather than on a name and the mismatch is not obvious from the error.  The
    other trap is the zip (zipAlleles, on by default): cactus-minigraph --inGFA zips the graph it
    extends, which rewrites the nodes the mappings are anchored to, and nothing here can tell """
    work_dir = job.fileStore.getLocalTempDir()
    gfa_local = os.path.join(work_dir, 'mg.gfa')
    job.fileStore.readGlobalFile(gfa_file_id, gfa_local)
    pansn_head = os.path.join(work_dir, 'check.pansn.gaf')
    head = os.path.join(work_dir, 'check.gaf')
    job.fileStore.readGlobalFile(gaf_file_id, pansn_head + '.full')
    with open(pansn_head, 'w') as out_file:
        opener = gzip.open if gaf_path.endswith('.gz') else open
        with opener(pansn_head + '.full', 'rt') as in_file:
            for i, line in enumerate(in_file):
                if i >= GAF_REUSE_CHECK_RECORDS: break
                out_file.write(line)
    os.remove(pansn_head + '.full')
    gaf_from_pansn(genome_names, pansn_head, head)

    try:
        cactus_call(parameters=['gaf2unstable', head, '-g', gfa_local, '-o', os.path.join(work_dir, 'lens.tsv')],
                    outfile=os.path.join(work_dir, 'check.unstable.gaf'), job_memory=job.memory)
    except RuntimeError as e:
        # name the genomes each side actually talks about: the mismatch above shows up as a GAF
        # whose paths only ever name the references while the graph is full of samples
        step_genomes = set()
        with open(head) as in_file:
            for line in in_file:
                toks = line.split('\t')
                if len(toks) > 5:
                    for step in gaf_step_re.findall(toks[5]):
                        name = step[1:].rsplit(':', 1)[0] if ':' in step else step[1:]
                        step_genomes.add(name[3:name.find('|')] if name.startswith('id=') and '|' in name else name)
        raise RuntimeError(
            'The mappings in {} do not resolve against {}: the two must come from the same graphmap run.\n'
            'The first {} records only ever walk through: {}.\n'
            'A --mgSplit run is the usual way to get a mismatched pair that looks like a matching one: its '
            '<outName>.gaf.gz is the whole-genome pass against the reference-only first-pass graph, while its '
            '<outName>.sv.gfa.gz is the merged per-chromosome graphs.  The other is a graph extended with '
            'cactus-minigraph --inGFA while <graphmap zipAlleles> was on (the default): the zip rewrites the '
            'nodes the mappings are anchored to, so extend it with zipAlleles="0" to reuse them.  Otherwise '
            'drop --inGAF (or add --remap) to map every genome against the extended graph instead -- --inGFA '
            'still saves the construction, which is the expensive half.\nUnderlying error: {}'.format(
                gaf_path, gfa_path, GAF_REUSE_CHECK_RECORDS,
                ' '.join(sorted(step_genomes)[:12]) or '(nothing)', e))

    RealtimeLogger.info('Reused mappings from {} resolve against the graph'.format(gaf_path))

def translate_gaf_one(job, config, event_name, gaf_file_id, gfa_file_id, genome_names, fa_file_id=None, reference=None):
    """ Re-derive one genome's PAF from mappings it already has, against a (possibly extended) graph.

    minigraph GAF is in stable coordinates -- rGFA SN/SO names and offsets -- which adding genomes
    to a graph does not change: new nodes are appended and existing ones are only ever split, so
    the stable sequence a node covers stays exactly where it was.  That makes re-deriving the PAF a
    matter of running the same gaf2unstable/gaf2paf chain minigraph_map_one() runs, against the new
    graph, which gaf2unstable resolves into the new (finer) node ids for free.

    the graph the genome was originally mapped to is not needed, and neither is minigraph.  the
    genome's fasta is only needed for <graphmap leftAlign>, and is passed in only then """

    work_dir = job.fileStore.getLocalTempDir()
    gfa_path = os.path.join(work_dir, "mg.gfa")
    gaf_path = os.path.join(work_dir, "{}.gaf".format(event_name))
    job.fileStore.readGlobalFile(gfa_file_id, gfa_path)

    # the published GAF is PanSN, but gaf2unstable resolves it against the cactus-named GFA.
    # gaf_from_pansn passes through anything already in cactus naming.  note the input cannot be
    # named <gaf>.pansn: that is where stable_gaf_to_paf() writes the copy it publishes
    in_gaf_path = os.path.join(work_dir, "{}.in.gaf".format(event_name))
    job.fileStore.readGlobalFile(gaf_file_id, in_gaf_path)
    gaf_from_pansn(genome_names, in_gaf_path, gaf_path)

    fa_path = None
    if fa_file_id:
        fa_path = os.path.join(work_dir, "{}.fa".format(event_name))
        job.fileStore.readGlobalFile(fa_file_id, fa_path)

    # the reused GAF is published back (PanSN in, PanSN out, unchanged), so a run that extends a
    # pangenome can itself be extended
    return stable_gaf_to_paf(job, config, gaf_path, gfa_path, regranulated=True, fa_path=fa_path, reference=reference)

# a GAF path step: an orientation mark followed by a name that runs to the next mark
gaf_step_re = re.compile(r'[<>][^<>]+')

def trim_unstable_gaf(gaf_path, out_path, node_lengths_path):
    """ drop the path steps of each record that carry none of its alignment, moving the path
    offsets along with them.

    gaf2paf reads a record's path start as an offset into its *first* step.  That holds for a GAF
    gaf2unstable resolved against the graph it was mapped to, where each of minigraph's stable
    steps is one node.  Against a graph that has since been extended, the same stable step resolves
    into the several finer nodes it was split into, and the offset can now reach past the first of
    them -- which gaf2paf asserts on rather than handles.

    The steps it reaches past hold no aligned bases, and gaf2paf emits nothing for them even when it
    does cope, so taking them off the front and back restores the shape gaf2paf expects without
    changing the alignment at all.  When nothing needs trimming -- every mapping that was made
    against the graph it is being resolved against -- every line is passed through untouched.

    Nothing in cactus-gfa-tools does this today.  gaffilter's rebase_path() is the same algorithm in
    C++, but gaffilter does not apply it to the records it passes through, so it does not cover the
    reuse case.  gaf2unstable, which is the thing changing the granularity, is where this belongs if
    it ever moves. """
    node_len = {}
    with open(node_lengths_path) as lengths_file:
        for line in lengths_file:
            toks = line.split()
            if len(toks) >= 2:
                node_len[toks[0]] = int(toks[1])

    def first_step_len(path):
        end = path.find('>', 1)
        alt = path.find('<', 1)
        if alt != -1 and (end == -1 or alt < end):
            end = alt
        return node_len[path[1:] if end == -1 else path[1:end]]

    def last_step_len(path):
        start = max(path.rfind('>'), path.rfind('<'))
        return node_len[path[start + 1:]]

    trimmed_records = 0
    with open(gaf_path) as in_file, open(out_path, 'w') as out_file:
        for line in in_file:
            toks = line.rstrip('\n').split('\t')
            if len(toks) < 12 or not toks[5] or toks[5][0] not in '<>':
                out_file.write(line)
                continue
            path, path_len, path_start, path_end = toks[5], int(toks[6]), int(toks[7]), int(toks[8])
            # the overwhelming majority of records need nothing done, and deciding that needs only
            # the two end steps: with the offsets inside them, nothing in between can be outside
            if path_start < first_step_len(path) and path_end > path_len - last_step_len(path):
                out_file.write(line)
                continue
            steps = gaf_step_re.findall(path)
            lo, hi = 0, len(steps)
            while lo < hi - 1 and node_len[steps[lo][1:]] <= path_start:
                dropped = node_len[steps[lo][1:]]
                path_start -= dropped
                path_end -= dropped
                path_len -= dropped
                lo += 1
            while hi - 1 > lo and path_len - node_len[steps[hi - 1][1:]] >= path_end:
                path_len -= node_len[steps[hi - 1][1:]]
                hi -= 1
            if lo == 0 and hi == len(steps):
                # nothing was outside the alignment after all, so the record stands as it is
                out_file.write(line)
                continue
            toks[5], toks[6], toks[7], toks[8] = ''.join(steps[lo:hi]), str(path_len), str(path_start), str(path_end)
            out_file.write('\t'.join(toks) + '\n')
            trimmed_records += 1

    return trimmed_records

def gaf_to_unstable_commands(config_node, gaf_path, gfa_path, mg_lengths_path, reference=None):
    """ the gaf2unstable command, piped into the GAF overlap filter (gaffilter) when there is one,
    that stable_gaf_to_paf() runs, returned with the exact filter's junction log and summary paths
    (None, None when it is off).  gaf2unstable writes the node lengths gaf2paf needs to
    mg_lengths_path.  Kept apart from the job so that what each <graphmap> setting runs can be
    checked without one """
    xml_node = findRequiredNode(config_node, "graphmap")
    # note: the gfa needs to be uncompressed for this tool to work
    cmd = ['gaf2unstable', gaf_path, '-g', gfa_path, '-o', mg_lengths_path]

    # optional gaf overlap filter
    overlap_ratio = getOptionalAttrib(xml_node, "GAFOverlapFilterRatio", typeFn=float, default=0)
    length_ratio = getOptionalAttrib(xml_node, "GAFOverlapFilterMinLengthRatio", typeFn=float, default=0)
    min_block = getOptionalAttrib(xml_node, "minGAFBlockLength", typeFn=int, default=0)
    min_mapq = getOptionalAttrib(xml_node, "minMAPQ", typeFn=int, default=0)
    min_ident = getOptionalAttrib(xml_node, "minIdentity", typeFn=float, default=0)
    overlap_exact = check_overlap_filter_config(config_node)
    junctions_path = None
    exact_summary_path = None
    if overlap_ratio:
        overlap_cmd = ['gaffilter', '-', '-r', str(overlap_ratio), '-m', str(length_ratio), '-q', str(min_mapq),
                       '-b', str(min_block), '-i', str(min_ident)]
        if overlap_exact:
            # per-segment resolution instead of whole-record deletion.  it needs each node's rank and
            # reference position, which gaf2unstable writes with -n before its first GAF line, so it is
            # complete by the time gaffilter, which reads all of its input first, opens it.  a record
            # it cuts comes out whole with the query intervals it keeps in kq:Z:, which gaf2paf applies
            # line by line, so every line still carries the whole record's block length for filter_paf
            node_table_path = gfa_path + '.node_table.tsv'
            cmd += ['-n', node_table_path]
            junctions_path = gaf_path + '.junctions.tsv'
            exact_summary_path = gaf_path + '.exact.log'
            overlap_cmd += exact_filter_options(config_node, node_table_path, reference) + \
                ['--junctions', junctions_path, '--exact-summary', exact_summary_path]
        cmd = [cmd, overlap_cmd]
    return cmd, junctions_path, exact_summary_path

def stable_gaf_to_paf(job, config, gaf_path, gfa_path, regranulated=False, fa_path=None, reference=None):
    """ Turn a stable-coordinate (ie minigraph output) GAF into the node-coordinate PAF cactus
    consumes, returning (published PanSN gaf id, paf id, junction log id).  Shared by mapping and by
    reuse of an existing mapping, so that the two produce identical output for identical input.

    The junction log is the exact overlap filter's (<graphmap GAFOverlapFilterExact>), None when
    that is off.  reference is the (first) reference event, whose records that filter leaves to the
    stock rule.

    regranulated says the GAF was made against a coarser version of this graph, so its path offsets
    have to be brought back inside their first and last steps -- see trim_unstable_gaf().  It is a
    no-op when the graph has not changed, but it is only asked for on the reuse path so that
    mapping keeps running exactly the commands it always has

    fa_path is the (plain or gzipped) fasta of the mapped genome, which <graphmap leftAlign> needs """

    unstable_paf_path, junctions_path = stable_gaf_to_paf_local(job, config, gaf_path, gfa_path, regranulated=regranulated,
                                                                fa_path=fa_path, reference=reference)
    junctions_id = job.fileStore.writeGlobalFile(junctions_path) if junctions_path else None

    # the gaf is published as-is, so put it in PanSN to match the exported minigraph GFA
    # (the filtering chain above has already consumed gaf_path in its cactus-named form)
    pansn_gaf_path = gaf_path + '.pansn'
    gaf_to_pansn(gaf_path, pansn_gaf_path)
    # nothing reads the cactus-named copy after this, and the job's disk request did not grow
    # to hold both
    os.remove(gaf_path)

    # return the stable gaf (minigraph output), the unstable paf and the exact filter's junction log
    return job.fileStore.writeGlobalFile(pansn_gaf_path), job.fileStore.writeGlobalFile(unstable_paf_path), junctions_id

def stable_gaf_to_paf_local(job, config, gaf_path, gfa_path, regranulated=False, fa_path=None, reference=None):
    """ the filter chain of stable_gaf_to_paf(), on local files: returns the path of the unstable PAF
    and that of the exact overlap filter's junction log (None when that filter is off).  gaf_path is
    left in place.  minigraph_map_batch() runs it once over a whole batch of genomes """

    xml_node = findRequiredNode(config.xmlRoot, "graphmap")

    # convert the gaf into unstable gaf (targets are node sequences), through the overlap filter
    mg_lengths_path = gfa_path + '.node_lengths.tsv'
    unstable_gaf_path = gaf_path + '.unstable'
    cmd, junctions_path, exact_summary_path = gaf_to_unstable_commands(config.xmlRoot, gaf_path, gfa_path,
                                                                       mg_lengths_path, reference)
    try:
        cactus_call(parameters=cmd, outfile=unstable_gaf_path, job_memory=job.memory)
    except RuntimeError as e:
        if not regranulated:
            raise
        # gaf2unstable asserts, rather than reporting, when a record names stable sequence the
        # graph does not have.  Mapping cannot reach that -- the GAF came from this graph -- but
        # reuse can, and the assertion on its own says nothing about which input is wrong
        raise RuntimeError('Failed to resolve reused mappings against this graph. If the GAF names sequence the graph '
                           'does not have, it was made against a different pangenome: the GAF must come from the run '
                           'that produced the graph being reused. Underlying error: {}'.format(e))

    if exact_summary_path:
        with open(exact_summary_path) as summary_file:
            for line in summary_file:
                RealtimeLogger.info('gaffilter {}: {}'.format(os.path.basename(gaf_path), line.rstrip()))

    if regranulated:
        trimmed_path = unstable_gaf_path + '.trimmed'
        trimmed = trim_unstable_gaf(unstable_gaf_path, trimmed_path, mg_lengths_path)
        RealtimeLogger.info('Moved the path offsets of {} reused GAF record(s) back inside their end steps'.format(trimmed))
        os.replace(trimmed_path, unstable_gaf_path)

    # convert the unstable gaf into unstable paf, which is what cactus expects
    # also tack on the unique id to the target column
    graph_event = getOptionalAttrib(findRequiredNode(config.xmlRoot, "graphmap"), "assemblyName", default="_MINIGRAPH_")
    unstable_paf_path = unstable_gaf_path + '.paf'
    unstable_paf_cmd = [['gaf2paf', unstable_gaf_path, '-l', mg_lengths_path]]
    nodes_fa_path = None
    if getOptionalAttrib(xml_node, "leftAlign", typeFn=bool, default=False):
        # put each indel in one place, at the left of its node, however minigraph happened to place it.
        # this has to see the PAF while its targets are still the bare node names gfa2fa writes
        if fa_path is None:
            raise RuntimeError('<graphmap leftAlign> needs the fasta of the mapped genome')
        nodes_fa_path = gfa_path + '.nodes.fa'
        cactus_call(parameters=['gfatools', 'gfa2fa', gfa_path], outfile=nodes_fa_path, job_memory=job.memory)
        unstable_paf_cmd.append(['paffy', 'left_align', nodes_fa_path, fa_path])
    unstable_paf_cmd.append(['awk', 'BEGIN{{OFS=\"	\"}} {{$6="id={}|"$6; print}}'.format(graph_event)])
    cactus_call(parameters=unstable_paf_cmd, outfile=unstable_paf_path, job_memory=job.memory)
    if nodes_fa_path:
        os.remove(nodes_fa_path)

    return unstable_paf_path, junctions_path

# What is left of a merge_pafs job once its staging is accounted for: catFiles runs no command, so
# this is worker startup and the python copy loop.
MERGE_PAF_SECS = 60

def merge_pafs_walltime(merged_bytes, gzip=False, cores=1):
    """ walltime for a merge_pafs job whose output comes to roughly merged_bytes.  The job is all
    I/O -- every input is read out of the jobstore and the concatenation written back -- except
    with gzip=True, which bgzips the result on the way out, threaded when it is given cores.

    io_bytes is 4x rather than 2x because the bytes move twice: once staging in and out of the
    jobstore, and again locally, where catFiles reads every input back and writes the joined
    file.  At 2x the whole-panel merge of the HPRC v2.0 PAF came to under half an hour. """
    secs = MERGE_PAF_SECS
    if gzip:
        secs += merged_bytes / (GZIP_COMPRESS_BYTES_PER_SEC * max(1, cores))
    return cactus_walltime(secs, io_bytes=4*merged_bytes)

def merge_pafs(job, paf_file_id_map, gzip=False, merged_name=None):
    """ merge up some pafs.  merged_name is what the merged file is called on disk: getLocalTempFile()
    would give it an anonymous .tmp, which is all anyone reading the log of the bgzip below would see.

    it is NOT called "name": toil's FunctionWrappingJob pops memory/cores/disk/accelerators/
    preemptible/checkpoint/name out of the kwargs of addChildJobFn before the function is called, and
    uses "name" as the job's unitName.  a parameter with any of those names is silently swallowed """
    paf_paths = [job.fileStore.readGlobalFile(paf_id) for paf_id in paf_file_id_map.values()]
    merged_path = os.path.join(job.fileStore.getLocalTempDir(), merged_name if merged_name else 'merged.paf')
    catFiles(paf_paths, merged_path)
    if gzip:
        cactus_call(parameters=['bgzip', merged_path, '--threads', str(job.cores)])
        merged_path += '.gz'                    
    return job.fileStore.writeGlobalFile(merged_path)

def merge_pafs_sized(job, paf_file_id_map, gzip=False, merged_name=None, gzip_cores=1):
    """ merge_pafs, sized off its inputs.  callers upstream of the mapping jobs hold promises and so
    cannot measure them; by the time this job runs they are resolved.  the merge holds every input
    plus the merged copy, and bgzip then writes a compressed copy alongside.

    gzip_cores is not called "cores" for the reason in merge_pafs above: toil would eat it as this
    job's own resource request and the function would keep its default, leaving the bgzip on one
    thread.  it is passed on as the child's cores, where toil eating it is exactly what we want """
    total_size = sum(paf_id.size for paf_id in paf_file_id_map.values() if paf_id)
    return job.addChildJobFn(merge_pafs, paf_file_id_map, gzip=gzip, merged_name=merged_name,
                             cores=gzip_cores, disk=max(total_size * 3, 2**31),
                             walltime=merge_pafs_walltime(total_size, gzip=gzip, cores=gzip_cores)).rv()

def extract_paf_from_gfa(job, gfa_id, gfa_path, ref_event, graph_event, ignore_paf_id):
    """ make a paf directly from the rGFA tags.  rgfa2paf supports other ranks, but we're only
    using rank=0 here to produce an alignment for the reference genome """
    work_dir = job.fileStore.getLocalTempDir()
    # download the gfa
    gfa_path = os.path.join(work_dir, os.path.basename(gfa_path))
    job.fileStore.readGlobalFile(gfa_id, gfa_path, mutable=True)
    # unzip if needed
    if gfa_path.endswith(".gz"):
        cactus_call(parameters=['bgzip', '-fd', gfa_path, '--threads', str(job.cores)])
        gfa_path = gfa_path[:-3]
    # optional paf whose queries we ignore
    ignore_paf_path = os.path.join(work_dir, os.path.basename(gfa_path) + ".tofilter.paf")
    if ignore_paf_id:
        job.fileStore.readGlobalFile(ignore_paf_id, ignore_paf_path)
    # make the paf
    paf_path = job.fileStore.getLocalTempFile()
    cmd = ['rgfa2paf', gfa_path, '-T', 'id={}|'.format(graph_event)]
    if ref_event:
        cmd += ['-P', 'id={}|'.format(ref_event)]
    if ignore_paf_id:
        cmd += ['-i', ignore_paf_path]
    cactus_call(parameters=cmd, outfile=paf_path)
    return job.fileStore.writeGlobalFile(paf_path)

# Seconds per GB of fasta for a minimap2 -xasm5 self-alignment.  There is no measurement behind
# this one: <graphmap collapse> defaults to "none", so self_align ran in none of the runs we have
# logs for.  It is minigraph's own mapping rate standing in, and wants replacing with a
# measurement the first time --collapse is used at panel scale.
SELF_ALIGN_SECS_PER_GB = 1200

def self_align_all(job, config, seq_id_map, reference, collapse_mode):
    """ run self-alignment. if reference event given, just run on that, otherwise do all genomes """
    assert collapse_mode in ['reference', 'all', 'nonref']
    assert reference or collapse_mode == 'all'
    root_job = Job(walltime=cactus_walltime())
    job.addChild(root_job)
    events = []
    for event in seq_id_map.keys():
        if collapse_mode == 'all' or (collapse_mode == 'reference' and event == reference) or \
           (collapse_mode == 'nonref' and event != reference):
            events.append(event)
    mg_cores = getOptionalAttrib(findRequiredNode(config.xmlRoot, "graphmap"), "cpu", typeFn=int, default=1)
    paf_dict = {}
    for event in events:
        collapse_job = root_job.addChildJobFn(self_align, config, event, seq_id_map[event],
                                              disk=4*fasta_raw_size(seq_id_map[event]),
                                              memory=4*fasta_raw_size(seq_id_map[event]),
                                              cores=mg_cores,
                                              walltime=cactus_walltime(600 + SELF_ALIGN_SECS_PER_GB * fasta_raw_size(seq_id_map[event]) / 1e9,
                                                                       io_bytes=2*fasta_raw_size(seq_id_map[event])))
        paf_dict[event] = collapse_job.rv()

    # every input here is a promise, so the merge is sized the same way the mapping merges are: by
    # a coordination job that runs once they have resolved and can read their real sizes.  what a
    # self-alignment PAF comes to as a fraction of the fasta it came from has never been measured
    # -- <graphmap collapse> defaults to "none" -- and this way it does not have to be guessed
    merge_paf_job = root_job.addFollowOnJobFn(merge_pafs_sized, paf_dict, walltime=cactus_walltime())
    return merge_paf_job.rv()

def self_align(job, config, seq_name, seq_id):
    """ run minimap2 self alignment on a single genome """
    work_dir = job.fileStore.getLocalTempDir()
    seq_name = seq_name.split('|')[-1]
    fa_path = os.path.join(work_dir, seq_name + '.fa')
    job.fileStore.readGlobalFile(seq_id, fa_path)
    cactus_call(parameters=['samtools', 'faidx', fa_path])
    contigs = []
    with open(fa_path + '.fai', 'r') as fai_file:
        for line in fai_file:
            if line.strip():
                contigs.append(line.split()[0])
    paf_path = os.path.join(work_dir, seq_name + '.self.paf')
    xml_node = findRequiredNode(config.xmlRoot, "graphmap")
    minimap_opts = getOptionalAttrib(xml_node, "minimapCollapseOptions", str, default="")     
    for contig in contigs:
        contig_path = os.path.join(work_dir, '{}.{}.fa'.format(seq_name, contig))
        cactus_call(parameters=['samtools', 'faidx', fa_path, contig, '-o', contig_path])
        cmd = ['minimap2', '-t', str(job.cores)] + minimap_opts.split() + [contig_path, contig_path]
        cactus_call(parameters=cmd, outfile=paf_path, outappend=True)
    return job.fileStore.writeGlobalFile(paf_path)        

def apply_mgsplit_filter_overrides(config_node):
    """ Disable the overlap/block-length/deletion filters in the <graphmap> config.
        These filters tidy up alignment blocks but mangle the signal rgfa-split needs
        when the splitting graph contains only the reference (eg --mgSplit / --refOnly):
        palindromic mappings against a single-haplotype chrY all look similarly sized
        and gaffilter axes them.  rgfa-split has its own interval merging.
        Caller deep-copies the config first if it must be preserved for other branches. """
    graphmap_node = findRequiredNode(config_node, "graphmap")
    graphmap_node.attrib["GAFOverlapFilterRatio"] = "0"
    # (the exact filter is an overlap filter too, and needs the ratio)
    graphmap_node.attrib["GAFOverlapFilterExact"] = "0"
    graphmap_node.attrib["PAFOverlapFilterRatio"] = "0"
    # (nor is one haplotype mapping twice to one stretch of the reference something to resolve here:
    # where its contigs go is the question this pass is asking)
    graphmap_node.attrib["PAFOneToOneFilter"] = "0"
    graphmap_node.attrib["PAFDivergentStretchFilter"] = "0"
    graphmap_node.attrib["PAFDivergentStretchRehome"] = "0"
    graphmap_node.attrib["minGAFBlockLength"] = "0"
    graphmap_node.attrib["delFilter"] = "-1"

def short_block_identity(graphmap_node):
    """ <graphmap minShortGAFBlockIdentity>: the identity of its GAF record (gaf2paf's gi:f:) from which filter_paf()
    keeps a mapping block shorter than minGAFBlockLength, or None when it keeps none (above 1, or a config from
    before the attribute existed) """
    value = getOptionalAttrib(graphmap_node, "minShortGAFBlockIdentity", typeFn=str)
    if value is None:
        return None
    try:
        identity = float(value)
        if not identity >= 0:
            raise ValueError()
    except ValueError:
        raise RuntimeError('<graphmap minShortGAFBlockIdentity> must be a number >= 0 (above 1 turns it off), '
                           'not "{}"'.format(value))
    return identity if identity <= 1 else None

def filter_paf_lines(paf_path, filter_paf_path, min_block, min_mapq, min_ident, min_score, max_collapse_ratio,
                     reference=None, pinned=(), pin_min_block=None, pinned_paf_path=None, min_short_ident=None):
    """ filter_paf()'s line filter: the lines of paf_path that pass are written to filter_paf_path.  The lines of the
    query contigs in pinned (the contigs with an end pin, see end_pinned_queries()) that are longer than min_block
    pass with a block length of pin_min_block where the others need min_block, and are written to pinned_paf_path
    instead if one is given.  (A contig no longer than min_block passes with any block length, pinned or not: its
    lines are filtered, and written, as they are without the pins.)  A line whose block is shorter than its
    contig's minimum passes all the same if its GAF record's identity (gi:f:, 1 for a line without one) is at least
    min_short_ident (None: never, see short_block_identity()).  Returns the lines read and the lines kept per query
    contig (a contig with none kept is not in the second) """
    # a contig whose alignments are all filtered out here vanishes from everything downstream: it
    # reaches neither rgfa-split's coverage map nor any chromosome, so it is never assigned, never
    # binned ambiguous, and never logged.  count what goes in and what survives so it can be said
    # out loud rather than inferred from a missing output fasta at the end of the run.
    query_line_counts = {}
    query_kept_counts = {}
    with open(paf_path, 'r') as paf_file, open(filter_paf_path, 'w') as filter_paf_file, \
         open(pinned_paf_path or os.devnull, 'w') as pinned_paf_file:
        for line in paf_file:
            toks = line.split('\t')
            query_name = toks[0]
            query_line_counts[query_name] = query_line_counts.get(query_name, 0) + 1
            target_name = toks[5]
            is_ref = reference and query_name.startswith('id={}|'.format(reference)) and query_name != target_name
            mapq = int(toks[11])
            query_len = int(toks[1])
            # a contig with an end pin has a minimum block length of its own (which matters if it is longer than
            # the others': up to that, a contig is exempt as it is)
            is_pinned = query_len > min_block and query_name in pinned
            line_min_block = pin_min_block if is_pinned else min_block
            ident = float(toks[9]) / (float(toks[10]) + 0.00000001)
            bl = None
            block_ident = 1.
            score = None
            collapse_ratio = None
            for tok in toks[12:]:
                # this is a special tag that was written by gaf2paf in order to preserve the original gaf block length
                # we use it to be able to filter by the gaf block even after it's been broken in the paf
                if tok.startswith('gl:i:'):
                    bl = int(tok[5:])
                # we can also get the identity of the parent gaf block
                # (gaf2paf writes this as a float, gi:f:, not gi:i:)
                if tok.startswith('gi:f:'):
                    block_ident = float(tok[5:])
                    ident = min(ident, block_ident)
                if tok.startswith('AS:i:'):
                    score = int(tok[5:])
            if query_name == target_name and max_collapse_ratio >= 0:
                # compute the distance between the minimap2 self alignment intervals
                # in order to see if they are too far apart via the max ratio
                query_start, query_end = int(toks[2]), int(toks[3])
                target_start, target_end = int(toks[7]), int(toks[8])
                block_length = int(toks[10])
                dist = target_start - query_end if query_start < target_start else query_start - target_end
                if block_length > 0 and dist > 0:
                    collapse_ratio = dist / block_length
            block_ok = bl is None or query_len <= line_min_block or bl >= line_min_block or \
                (min_short_ident is not None and block_ident >= min_short_ident)
            if is_ref or (mapq >= min_mapq and block_ok and ident >= min_ident and \
                          (score is None or score >= min_score) and (collapse_ratio is None or collapse_ratio <= max_collapse_ratio)):
                (pinned_paf_file if is_pinned and pinned_paf_path else filter_paf_file).write(line)
                query_kept_counts[query_name] = query_kept_counts.get(query_name, 0) + 1

    return query_line_counts, query_kept_counts

# Seconds per GB of PAF for filter_paf: gaffilter is measured at 1475s on the 34.4 GiB whole-panel
# PAF and 270s worst case on the 2.2 GiB per-chromosome ones, and the python line-by-line pass that
# always runs adds about as much again at ~60 MB/s.  Lives here, next to the job, because
# cactus-graphmap-split and cactus-align both schedule it.
FILTER_PAF_SECS_PER_GB = 60

def filter_paf(job, paf_id, config, reference=None, seq_id_map=None):
    """ run basic paf-filtering.  these are quick filters that are best to do on-the-fly when reading the paf and
        as such, they are called by cactus-graphmap-split and cactus-align, not here

        both callers must pass the same arguments: depending on --noSplit and on how a step-by-step
        run is driven, this may run before the split, before cactus-align, or both, and those three
        need to agree

        seq_id_map: the sanitized sequences, which both callers give where the contigs with an end pin
        have a minimum block length of their own (filter_paf_needs_sequences()); they are read to find them """
    work_dir = job.fileStore.getLocalTempDir()
    paf_path = os.path.join(work_dir, 'mg.paf')
    filter_paf_path = os.path.join(work_dir, 'mg.paf.filter')
    job.fileStore.readGlobalFile(paf_id, paf_path)

    min_block = getOptionalAttrib(findRequiredNode(config.xmlRoot, "graphmap"), "minGAFBlockLength", typeFn=int, default=0)
    min_mapq = getOptionalAttrib(findRequiredNode(config.xmlRoot, "graphmap"), "minMAPQ", typeFn=int, default=0)
    min_ident = getOptionalAttrib(findRequiredNode(config.xmlRoot, "graphmap"), "minIdentity", typeFn=float, default=0)
    min_score = getOptionalAttrib(findRequiredNode(config.xmlRoot, "graphmap"), "minScore", typeFn=float, default=0)
    max_collapse_ratio = getOptionalAttrib(findRequiredNode(config.xmlRoot, "graphmap"), "maxCollapseDistanceRatio", typeFn=float, default=-1)
    min_short_ident = short_block_identity(findRequiredNode(config.xmlRoot, "graphmap"))
    RealtimeLogger.info("Running PAF filter with minBlock={} minShortBlockIdentity={} minMAPQ={} minIdentity={} minScore={} maxCollapseDistanceRatio={}".format(min_block, min_short_ident, min_mapq, min_ident, min_score, max_collapse_ratio))
    # input cut at anchors (<graphmap endPins>): a contig that gets a pin is a piece, cut at an anchor it shares with
    # the reference.  Its mapping blocks are short because it is, and because the cut is near a rearrangement, so
    # they are kept from endPinMinGAFBlockLength on.  The other contigs are filtered as they are without the pins
    pinned = set()
    pin_min_block = pinned_block_length(findRequiredNode(config.xmlRoot, "graphmap"))
    if pin_min_block is not None and seq_id_map and reference:
        pinned = end_pinned_queries(job, seq_id_map, config, reference)
        RealtimeLogger.info("PAF filter: minBlock={} for the {} contigs with an end pin".format(pin_min_block, len(pinned)))
    pinned_paf_path = filter_paf_path + '.pinned' if pinned else None
    query_line_counts, query_kept_counts = filter_paf_lines(
        paf_path, filter_paf_path, min_block, min_mapq, min_ident, min_score, max_collapse_ratio, reference=reference,
        pinned=pinned, pin_min_block=pin_min_block, pinned_paf_path=pinned_paf_path, min_short_ident=min_short_ident)

    eliminated = sorted(q for q, n in query_line_counts.items() if not query_kept_counts.get(q))
    if eliminated:
        RealtimeLogger.warning(
            'PAF filter removed every alignment of {} query contig(s), which will therefore be '
            'absent from all output graphs without appearing in any chromosome or in the ambiguous '
            'bin. The usual cause is minGAFBlockLength={} exceeding the contig\'s longest alignment '
            'block (contigs shorter than that are exempt). Contigs: {}'.format(
                len(eliminated), min_block, ', '.join(eliminated[:20])))

    overlap_ratio = getOptionalAttrib(findRequiredNode(config.xmlRoot, "graphmap"), "PAFOverlapFilterRatio", typeFn=float, default=0)
    length_ratio = getOptionalAttrib(findRequiredNode(config.xmlRoot, "graphmap"), "PAFOverlapFilterMinLengthRatio", typeFn=float, default=0)
    allow_collapse = getOptionalAttrib(findRequiredNode(config.xmlRoot, "graphmap"), "collapse", typeFn=str, default="none") != "none"

    if overlap_ratio and not allow_collapse:
        # gaffilter's -b is the block length from which a line may put another out (it drops no line itself), and it
        # follows the line filter's minimum.  With short blocks kept by their identity (minShortGAFBlockIdentity),
        # that minimum is in effect 0, and so is -b: at min_block, two short blocks over the same stretch of a contig
        # could not put each other out, and both would stay.  (The exemption was evaluated this way too, as the line
        # filter at minGAFBlockLength 0 behind a pre-filter of the short blocks)
        overlap_min_block = 0 if min_short_ident is not None else min_block
        overlap_pin_min_block = 0 if min_short_ident is not None else pin_min_block
        overlap_filter_paf_path = filter_paf_path + ".overlap"
        cactus_call(parameters=['gaffilter', filter_paf_path, '-p', '-r', str(overlap_ratio), '-m', str(length_ratio),
                                '-b', str(overlap_min_block), '-q', str(min_mapq), '-i', str(min_ident)],
                    outfile=overlap_filter_paf_path, job_memory=job.memory)
        if pinned_paf_path and os.path.getsize(pinned_paf_path) > 0:
            # gaffilter's -b is the length from which a block may put another out, and the filter is within a
            # query contig, so the pinned contigs' lines go through it on their own, with their own length
            cactus_call(parameters=['gaffilter', pinned_paf_path, '-p', '-r', str(overlap_ratio), '-m', str(length_ratio),
                                    '-b', str(overlap_pin_min_block), '-q', str(min_mapq), '-i', str(min_ident)],
                        outfile=overlap_filter_paf_path, outappend=True, job_memory=job.memory)
        filter_paf_path = overlap_filter_paf_path
    elif pinned_paf_path:
        with open(pinned_paf_path, 'rb') as pinned_paf_file, open(filter_paf_path, 'ab') as filter_paf_file:
            shutil.copyfileobj(pinned_paf_file, filter_paf_file)

    return job.fileStore.writeGlobalFile(filter_paf_path)

def end_pinned_queries(job, seq_id_map, config, reference):
    """ the PAF query names (id=EVENT|CONTIG) of the contigs with an end that end pins pin to the reference
    (end_pins.pinned_contigs()), read from the sanitized sequences """
    from cactus.refmap.end_pins import pinned_contigs
    from cactus.refmap.telomere_anchors import config_motifs
    graphmap_node = findRequiredNode(config.xmlRoot, "graphmap")
    mg_event = getOptionalAttrib(graphmap_node, 'assemblyName', default='_MINIGRAPH_')
    # the minigraph genome has no contigs to pin
    seq_paths = {event: job.fileStore.readGlobalFile(seq_id) for event, seq_id in seq_id_map.items() if event != mg_event}
    contigs = pinned_contigs(seq_paths, reference, minigraph_event=mg_event,
                             min_length=getOptionalAttrib(graphmap_node, 'endPinMinLength', typeFn=int, default=20),
                             max_length=getOptionalAttrib(graphmap_node, 'endPinMaxLength', typeFn=int, default=10000),
                             threads=job.cores, motifs=config_motifs(graphmap_node))
    queries = set()
    for event, contig in contigs:
        prefix = 'id={}|'.format(event)
        queries.add(contig if contig.startswith(prefix) else prefix + contig)
    return queries

# Seconds per GB of fasta for end_pinned_queries(), which reads every sequence once for its contigs' ends
END_PIN_SCAN_SECS_PER_GB = 20

def filter_paf_needs_sequences(config, reference):
    """ whether cactus-graphmap-split and cactus-align are to schedule filter_paf() through filter_paf_end_pins(),
    after the job that sanitizes the sequences, rather than as a job sized off the PAF alone: so where the contigs
    with an end pin have a minimum block length of their own (<graphmap endPins> and endPinMinGAFBlockLength) """
    return bool(reference) and pinned_block_length(findRequiredNode(config.xmlRoot, "graphmap")) is not None

def filter_paf_end_pins(job, paf_id, paf_size, config, reference, seq_id_map):
    """ filter_paf() with the sequences, sized off them too: whoever schedules it holds a promise for them """
    mg_event = getOptionalAttrib(findRequiredNode(config.xmlRoot, "graphmap"), 'assemblyName', default='_MINIGRAPH_')
    seq_size = sum(getattr(seq_id, 'size', 0) for event, seq_id in seq_id_map.items() if event != mg_event)
    return job.addChildJobFn(filter_paf, paf_id, config, reference=reference, seq_id_map=seq_id_map,
                             disk=paf_size * 10 + seq_size, memory=cactus_clamp_memory(max(paf_size * 10, 2**32)),
                             walltime=cactus_walltime(60 + (FILTER_PAF_SECS_PER_GB * paf_size +
                                                            END_PIN_SCAN_SECS_PER_GB * seq_size) / 1e9,
                                                      io_bytes=2 * paf_size + seq_size)).rv()

# filter-paf-deletions reports every implied deletion it leaves in the PAF on stderr, whatever -v says: a
# line of this prefix, then these columns, tab-separated (its help says what they are).  A build older than
# that prints none, and then there is simply nothing to warn about
DELFILTER_LEFT_IN_PREFIX = '[filter-paf-deletions] deletion left in'
DELFILTER_LEFT_IN_COLUMNS = ['query', 'query_len', 'junction_start', 'junction_end', 'drop_start', 'drop_end',
                             'drop_matches', 'ref_path', 'ref_start', 'ref_end', 'size', 'support']
# filter_paf_deletions() writes its warnings at the head of its log, a line each behind this, for
# export_delfilter_warnings() to collect
DELFILTER_WARNING_PREFIX = '[cactus-graphmap] WARNING: '

def parse_delfilter_left_in(lines):
    """ the deletions filter-paf-deletions left in its PAF, from the lines of its stderr: a dict each, keyed
    by DELFILTER_LEFT_IN_COLUMNS, the numbers as ints.  Everything else on stderr is ignored """
    rows = []
    for line in lines:
        toks = line.rstrip('\n').split('\t')
        if toks[0] != DELFILTER_LEFT_IN_PREFIX or len(toks) < 1 + len(DELFILTER_LEFT_IN_COLUMNS):
            continue
        row = dict(zip(DELFILTER_LEFT_IN_COLUMNS, toks[1:]))
        try:
            for col in DELFILTER_LEFT_IN_COLUMNS:
                if col not in ('query', 'ref_path'):
                    row[col] = int(row[col])
        except ValueError:
            # a warning is not worth failing the run over
            continue
        rows.append(row)
    return rows

def _genome_and_contig(name):
    """ ('NA18967#1', 'JBKABW010000009.1') for the id=NA18967#1|JBKABW010000009.1 cactus-graphmap names
    sequences with, (None, name) for anything else """
    if name.startswith('id=') and '|' in name:
        genome, contig = name[3:].split('|', 1)
        return genome, contig
    return None, name

def delfilter_warnings(rows, min_size, min_support, filter_threshold=None, max_remove=None):
    """ a warning for each deletion of rows (parse_delfilter_left_in()) of min_size bp or more that fewer
    than min_support contigs assert, one line of text each.  filter_threshold and max_remove are the -m and -M
    filter-paf-deletions ran with (None where it was not given them), for the budgets the warning quotes """
    warnings = []
    for row in rows:
        if row['size'] < min_size or row['support'] >= min_support:
            continue
        genome, contig = _genome_and_contig(row['query'])
        ref_genome, ref_contig = _genome_and_contig(row['ref_path'])
        interval = '{}:{}-{}{}'.format(ref_contig, row['ref_start'], row['ref_end'],
                                       ' ({})'.format(ref_genome) if ref_genome else '')
        junction = 'query {}-{}'.format(row['junction_start'], row['junction_end'])
        drop = 'query {}-{}'.format(row['drop_start'], row['drop_end'])
        # -m is a fraction of the deletion's size, 1 unless given
        ratio_budget = int((filter_threshold if filter_threshold else 1.0) * row['size'])
        if max_remove is not None and max_remove >= 0:
            budgets = 'more than delFilterThreshold ({:,}) and delFilterMaxRemove ({:,}) allow'.format(ratio_budget, max_remove)
        else:
            budgets = 'more than delFilterThreshold ({:,}) allows, and delFilterMaxRemove is off'.format(ratio_budget)
        warnings.append(
            'delFilter left in a {:.2f} Mb ({:,} bp) deletion of {} that only {} input contig{} '
            '(delFilterMinSupport is {}): contig {}{} ({:,} bp), whose mappings jump across it at {}. '
            'Undoing it means removing the mappings of {} of that contig, {:,} matched bases, {}. '
            'This is usually an assembly or scaffolding error in that contig, otherwise a genuine large '
            'rearrangement: inspect the contig at {}. The join stays in the graph: the full (unclipped) graph '
            'gets one snarl spanning at least {}, and so does the clipped graph unless clipping removes the '
            'junction. To keep the snarl out, fix the contig in the input (split it at the junction, or drop '
            'the misplaced piece), or give cactus-pangenome or cactus-graphmap-join --delEdgeFilter N, for an N '
            'below {:,}: that cuts the joins of N bp or more of the reference that a single haplotype makes (by '
            'default), as a misjoin in one contig is, in the full graph and so in the clipped one, '
            'keeping every base. Raising delFilterMaxRemove above '
            '{:,} also removes the snarl, but leaves {} of the contig unaligned, so it drops out of the clipped '
            'graph.'.format(
                row['size'] / 1e6, row['size'], interval, row['support'],
                ' asserts' if row['support'] == 1 else 's assert', min_support,
                contig, ' of {}'.format(genome) if genome else '', row['query_len'], junction,
                drop, row['drop_matches'], budgets,
                junction, interval, row['size'], row['drop_matches'], drop))
    return warnings

def read_delfilter_warnings(log_path):
    """ the warnings filter_paf_deletions() wrote at the head of its log """
    warnings = []
    with open(log_path, 'r') as log_file:
        for line in log_file:
            if not line.startswith(DELFILTER_WARNING_PREFIX):
                break
            warnings.append(line[len(DELFILTER_WARNING_PREFIX):].rstrip('\n'))
    return warnings

def export_delfilter_warnings(toil, filter_log_ids, warning_url):
    """ gather the warnings at the head of filter_paf_deletions()'s logs (filter_log_ids: None for a PAF it
    did not run on) into one file at warning_url, written only if there are any, and return them.  toil is
    the Toil object (the cactus-graphmap leader) or a job's file store (cactus-pangenome) """
    in_job = hasattr(toil, 'readGlobalFile')
    warnings = []
    for log_id in filter_log_ids:
        if not log_id:
            continue
        if in_job:
            warnings += read_delfilter_warnings(toil.readGlobalFile(log_id))
        else:
            log_path = getTempFile()
            toil.exportFile(log_id, makeURL(log_path))
            warnings += read_delfilter_warnings(log_path)
            os.remove(log_path)
    if not warnings:
        return warnings
    warning_path = toil.getLocalTempFile() if in_job else getTempFile()
    with open(warning_path, 'w') as warning_file:
        warning_file.write('cactus-graphmap finished, but its deletion filter (<graphmap delFilter>) left in the '
                           'implied deletion(s) below. Each is at least delFilter bp, yet fewer than '
                           'delFilterMinSupport input contigs assert it, so it is more likely an error in the one '
                           'contig than a real deletion. Nothing failed. The *.paf.filter.log files have the detail.\n\n')
        for warning in warnings:
            warning_file.write('* ' + warning + '\n\n')
    if in_job:
        toil.exportFile(toil.writeGlobalFile(warning_path), makeURL(warning_url))
        RealtimeLogger.warning('{} large deletion(s) left in the mappings, written to {}'.format(len(warnings), warning_url))
    else:
        toil.exportFile(toil.importFile(makeURL(warning_path)), makeURL(warning_url))
        os.remove(warning_path)
        logger.warning('{} large deletion(s) left in the mappings, written to {}'.format(len(warnings), warning_url))
    return warnings

def filter_paf_deletions(job, paf_id, gfa_id, max_deletion, filter_threshold, filter_query_size_threshold, max_remove=None, min_support=None):
    """ run filter-paf-deletions on a paf to break out giant-snarl-making edges.  The deletions it has to
    leave in that delfilter_warnings() picks out are logged, and written at the head of the log """
    work_dir = job.fileStore.getLocalTempDir()
    paf_path = os.path.join(work_dir, 'mg.paf')
    gfa_path = os.path.join(work_dir, 'mg.gfa')
    job.fileStore.readGlobalFile(paf_id, paf_path)
    job.fileStore.readGlobalFile(gfa_id, gfa_path)

    # make the vg graph
    vg_path = gfa_path + '.vg'
    trans_path = gfa_path + '.trans'

    cactus_call(parameters = ['vg', 'convert', '-r', '0', '-g', gfa_path, '-p', '-T', trans_path],
                outfile=vg_path, job_memory=job.memory)

    # call filter-paf-deletionts
    filter_paf_path = paf_path + ".filter"
    filter_log_path = paf_path + ".filter.log"
    filter_paf_cmd = ['filter-paf-deletions', vg_path, trans_path, paf_path, '-d', str(max_deletion), '-v', '-p', '-t', str(job.cores)]
    if filter_threshold:
        filter_paf_cmd += ['-m', str(filter_threshold)]
    if filter_query_size_threshold:
        filter_paf_cmd += ['-s', str(filter_query_size_threshold)]
    if max_remove is not None and max_remove >= 0:
        # the absolute budget for deletions fewer than min_support contigs assert (see the config)
        filter_paf_cmd += ['-M', str(max_remove)]
        if min_support is not None:
            filter_paf_cmd += ['-S', str(min_support)]
    filter_stdout, filter_stderr = cactus_call(parameters=filter_paf_cmd, check_output=True, returnStdErr=True, job_memory=job.memory)
    filter_stderr = filter_stderr or ''
    # the big deletions it had to leave in, said out loud: here, and at the head of the log, where the
    # export finds them for the file it writes (export_delfilter_warnings)
    warnings = delfilter_warnings(parse_delfilter_left_in(filter_stderr.splitlines()), max_deletion,
                                  min_support if min_support is not None else 2, filter_threshold, max_remove)
    for warning in warnings:
        RealtimeLogger.warning(warning)
    with open(filter_log_path, 'w') as filter_log_file:
        for warning in warnings:
            filter_log_file.write(DELFILTER_WARNING_PREFIX + warning + '\n')
        filter_log_file.write(filter_stderr)
    with open(filter_paf_path, 'w') as filter_paf_file:
        for line in filter_stdout:
            filter_paf_file.write(line)
    unfiltered_paf_lines = int(cactus_call(parameters=['wc', '-l', paf_path], check_output=True).strip().split()[0])            
    filtered_paf_lines = int(cactus_call(parameters=['wc', '-l', filter_paf_path], check_output=True).strip().split()[0])
    assert filtered_paf_lines <= unfiltered_paf_lines
    was_filtered = filtered_paf_lines < unfiltered_paf_lines

    # return the results
    return (job.fileStore.writeGlobalFile(filter_paf_path), job.fileStore.writeGlobalFile(filter_log_path), was_filtered)  

def add_genome_to_seqfile(seqfile_path, fasta_path, name, default_branch_len):
    """ hack the auto-generated minigraph assembly back into the seqfile for future use.
    default_branch_len is the pangenome one (<decomposition default_branch_len_pangenome>), which the
    minigraph assembly's branch, and any branch a given tree leaves out, get.  a seqfile without a tree
    is written back without one, so cactus-align gives its star tree the pangenome default itself:
    writing out the star tree here, with SeqFile's default of 1.0, put every pangenome aligned from
    this seqfile (all of --mgSplit) in the wrong <caf annealingRounds> bucket """
    seq_file = SeqFile(seqfile_path, defaultBranchLen=default_branch_len)

    # add the genome to the tree (branching off root)
    in_tree = False
    max_id = 0
    for node in seq_file.tree.preOrderTraversal():
        max_id = max(max_id, node)
        if seq_file.tree.getName(node) == name:
            in_tree = True
            break
    if not in_tree:
        label = max_id + 1
        seq_file.tree.nxDg.add_edge(0, label)
        seq_file.tree.setName(label, name)
        seq_file.tree.setWeight(0, label, seq_file.branchLen)

    # add the sequence to the map
    seq_file.pathMap[name] = fasta_path

    # write the seq file back to disk
    with open(seqfile_path, 'w') as seqfile_handle:
        seqfile_handle.write(seq_file.toString(withTree=not seq_file.implicitTree))

if __name__ == "__main__":
    main()
