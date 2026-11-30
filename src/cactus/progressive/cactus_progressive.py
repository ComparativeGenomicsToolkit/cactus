#!/usr/bin/env python3

#Copyright (C) 2011 by Glenn Hickey
#
#Released under the MIT license, see LICENSE.txt

"""Wrapper to run the cactus_workflow progressively, using the input species tree as a guide

tree.
"""

import logging
import os
import sys
import xml.etree.ElementTree as ET
import timeit
from argparse import ArgumentParser
from base64 import b64encode

from toil.lib.bioio import getTempFile
from cactus.shared.common import cactus_cpu_count, cactus_walltime
from toil.statsAndLogging import logger
from toil.statsAndLogging import set_logging_from_options
from toil.realtimeLogger import RealtimeLogger
from toil.job import Job
from toil.common import Toil

from cactus.shared.common import getOptionalAttrib
from cactus.shared.common import findRequiredNode
from cactus.shared.common import makeURL
from cactus.shared.common import catFiles
from cactus.shared.common import cactus_call
from cactus.shared.version import cactus_commit
from cactus.shared.common import cactusRootPath
from cactus.shared.common import enableDumpStack
from cactus.shared.common import cactus_override_toil_options, add_cactus_toil_options
from cactus.shared.common import write_s3
from cactus.shared.common import cactus_clamp_memory
from cactus.shared.common import clean_jobstore_files
from cactus.pipeline.cactus_workflow import cactus_cons_with_resources, hal_format
from cactus.progressive.progressive_decomposition import compute_outgroups, parse_seqfile, get_subtree, get_spanning_subtree, get_event_set, get_ancestor_scaled_tree
from cactus.preprocessor.cactus_preprocessor import CactusPreprocessor
from cactus.preprocessor.dnabrnnMasking import loadDnaBrnnModel
from cactus.preprocessor.checkUniqueHeaders import sanitize_fasta_headers
from cactus.preprocessor.checkPreprocessedSequence import preprocessed_fasta_id
from cactus.hal.cactus_validate import fail_hal_validation, validate_hal_export
from cactus.paf.local_alignment import make_paf_alignments, trim_unaligned_sequences
from cactus.shared.configWrapper import ConfigWrapper
from cactus.progressive.multiCactusTree import MultiCactusTree
from cactus.shared.common import setupBinaries, importSingularityImage
from cactus.progressive.cactus_prepare import human2bytesN

from sonLib.nxnewick import NXNewick
from sonLib.bioio import getTempDirectory

# Seconds of halAppendCactusSubtree per GiB of the c2h + fasta it reads.  The cost per GiB is
# steady across two very different data sets: the VGP 577-way spent 64.0 h appending ~7.0 TiB
# in 576 subtrees (33 s/GiB on average, p90 41), and the HPRC v2.1 pangenome's 25 chromosome
# subtrees ran p50 2570 s on ~90 GiB apiece (29 s/GiB, p99 61).  export_hal appends every
# subtree of its tree in one serial loop, so it is the average, not the per-append tail, that
# sets a whole-tree export's runtime.
HAL_APPEND_SECS_PER_GIB = 45

def logAssemblyStats(job, message, name, sequenceID, preemptable=True):
    sequenceFile = job.fileStore.readGlobalFile(sequenceID)
    analysisString = cactus_call(parameters=["cactus_analyseAssembly", sequenceFile], check_output=True)
    job.fileStore.logToMaster("%s, got assembly stats for genome %s: %s" % (message, name, analysisString))

def preprocess_all(job, options, config_node, input_seq_id_map):
    ''' run prepreprocessor on every input sequence '''
    root_job = Job(walltime=cactus_walltime())
    job.addChild(root_job)
    events = list(input_seq_id_map.keys())
    seq_ids = list(input_seq_id_map.values())
    preprocessor_job = root_job.addChild(CactusPreprocessor(seq_ids, config_node, eventNames=events))
    pp_seq_ids = {}
    for i, event in enumerate(events):
        pp_seq_ids[event] = preprocessor_job.rv(i)

    # do the logging and checkpointing.  with --intermediateResultsUrl this copies every
    # preprocessed sequence out of the jobstore, so it is an I/O job, not a coordination one;
    # masking does not change a sequence's length, so the inputs are the right size for it
    input_seq_bytes = sum(seq_id.size for seq_id in input_seq_id_map.values())
    root_job.addFollowOnJobFn(save_preprocessed_files, options, config_node, pp_seq_ids,
                              walltime=cactus_walltime(0, io_bytes=2 * input_seq_bytes))
    
    return pp_seq_ids

def save_preprocessed_files(job, options, config_node, seq_id_map):
    ''' checkpoint the the intermediate url; also log the stats '''
    # Save preprocessed sequences
    if options.intermediateResultsUrl is not None:
        for genome, seqID in list(seq_id_map.items()):
            job.fileStore.exportFile(seqID, options.intermediateResultsUrl + '-preprocessed-' + genome)

    # Log the stats for the preprocessed assemblies
    for name, sequence in list(seq_id_map.items()):
        # cactus_analyseAssembly never took more than 121 s in 27,938 runs across the VGP
        # 577-way and the HPRC v2.1 pangenome; downloading the sequence is the rest of the job
        job.addChildJobFn(logAssemblyStats, "After preprocessing", name, sequence,
                          walltime=cactus_walltime(120, io_bytes=sequence.size))

def progressive_schedule(job, options, config_node, seq_id_map, tree, og_map, root_event):
    ''' create job for every internal node, use child dependencies to make tree (+ outgroups)'''

    root_job = Job(walltime=cactus_walltime())
    job.addChild(root_job)

    config_wrapper = ConfigWrapper(config_node)

    # event -> dependencies
    # dependencies are its children + outgroups (which is what get_subtree() returns)
    dep_table = {}
    subtree_event_set = set(tree.getSubtreeRootNames())
    
    iteration_0_events = []
    for node in tree.postOrderTraversal(tree.getNodeId(root_event)):
        event = tree.getName(node)
        if event in subtree_event_set:
            dep_table[event] = []
            subtree = get_subtree(tree, event, config_wrapper, og_map)
            dep_set = set()
            input_count = 0
            for leaf_id in subtree.getLeaves():
                leaf_name = subtree.getName(leaf_id)
                dep_table[event].append(leaf_name)
                if leaf_name in seq_id_map:
                    input_count += 1
            if input_count == len(dep_table[event]):
                iteration_0_events.append(event)
    assert len(dep_table) > 0

    # make the jobs.  jobs must be made after their dependencies.  we just brute force it
    # todo: can speed up with better indexing/updating
    job_table = {}
    fasta_results = seq_id_map
    hal_results = {}
    while len(job_table) != len(dep_table):
        num_jobs_at_iteration_start = len(job_table)
        events = [k for k in dep_table.keys()]
        for event in events:
            if event in job_table:
                continue
            unscheduled_deps = False
            for dep in dep_table[event]:
                if dep not in fasta_results:
                    unscheduled_deps = True
                    break
            if not unscheduled_deps:
                # found an event that a) hasn't been made into a job yet an b) has an existing job for every dep
                event_id_map = {}
                for dep in dep_table[event]:
                    event_id_map[dep] = fasta_results[dep]
                # to be consistent with pre-refactor (and work with updating tests), we include the root when its id is input
                if event in seq_id_map and seq_id_map[event]:
                    event_id_map[event] = seq_id_map[event]                    
                event_job = Job.wrapJobFn(progressive_step, options, config_node, event_id_map, tree, og_map, event, walltime=cactus_walltime())
                job_table[event] = event_job
                for dep in dep_table[event]:
                    if dep in job_table:
                        # add follow-on edge between this job and all jobs that read its results
                        job_table[dep].addFollowOn(event_job)
                hal_results[event] = (event_job.rv(1), event_job.rv(2))
                fasta_results[event] = event_job.rv(3)
        if len(job_table) == num_jobs_at_iteration_start and len(job_table) != len(dep_table):
            raise RuntimeError("Unable to schedule job dependencies.  Please file a bug report on github")

    # hook up or starting jobs (dependent only on input)
    for event in iteration_0_events:
        root_job.addChild(job_table[event])
            
    return hal_results
                
def progressive_step(job, options, config_node, seq_id_map, tree, og_map, event):
    ''' run the blast -> consolidated workflow on an event'''

    # get our subtree (just ingroups and outgroups)
    subtree = get_subtree(tree, event, ConfigWrapper(config_node), og_map)

    # get our events
    subtree_eventmap = {}
    for leaf in subtree.getLeaves():
        subtree_eventmap[subtree.getName(leaf)] = seq_id_map[subtree.getName(leaf)]

    # to be consistent with pre-refactor (and work with updating tests), we include the root when its id is input
    if event in seq_id_map and seq_id_map[event]:
        subtree_eventmap[event] = seq_id_map[event]

    # get the spanning tree (which is what consolidated wants)
    spanning_tree = get_spanning_subtree(tree, event, ConfigWrapper(config_node), og_map)

    # do the blast
    paf_job = job.addChildJobFn(make_paf_alignments, NXNewick().writeString(spanning_tree),
                                subtree_eventmap, event, config_node, walltime=cactus_walltime()).encapsulate()

    outgroups = og_map[event] if event in og_map else []
    # trim the outgroups
    if outgroups and int(config_node.find("blast").attrib["trimOutgroups"]):  # Trim the outgroup sequences
        trim_sequences = paf_job.addChildJobFn(trim_unaligned_sequences,
                                               [subtree_eventmap[i] for i in outgroups], paf_job.rv(), config_node,
                                               walltime=cactus_walltime())
        cons_job = paf_job.addFollowOnJobFn(progressive_step_2, trim_sequences.rv(), options, config_node, subtree_eventmap,
                                            spanning_tree, og_map, event, walltime=cactus_walltime())
        
    else:  # Without outgroup trimming (or if there are no outgroups to trim)
        cons_job = paf_job.addChildJobFn(cactus_cons_with_resources, spanning_tree, event, config_node, subtree_eventmap,
                                         og_map, paf_job.rv(), cons_cores=options.consCores, cons_memory=options.consMemory, cons_retain_pages=getattr(options, 'consRetainPages', None),
                                         intermediate_results_url=options.intermediateResultsUrl, walltime=cactus_walltime())
    # erase the paf since its now longer needed
    cons_job.addFollowOnJobFn(clean_jobstore_files, file_ids=[paf_job.rv()], walltime=cactus_walltime())
    return cons_job.rv()


def progressive_step_2(job, trimmed_outgroups_and_alignments, options, config_node, subtree_eventmap,
                       spanning_tree, og_map, event):
    trimmed_outgroup_seqs, pafs = trimmed_outgroups_and_alignments  # unpack the pafs and outgroup sequences
    # set the outgroup seqs
    for outgroup, sequence in zip(og_map[event] if event in og_map else [], trimmed_outgroup_seqs):
        subtree_eventmap[outgroup] = sequence

    # now do consolidated
    return job.addChildJobFn(cactus_cons_with_resources, spanning_tree, event, config_node, subtree_eventmap, og_map,
                             pafs, cons_cores=options.consCores, cons_memory=options.consMemory, cons_retain_pages=getattr(options, 'consRetainPages', None),
                             intermediate_results_url=options.intermediateResultsUrl, walltime=cactus_walltime()).rv()


def export_hal(job, mc_tree, config_node, seq_id_map, og_map, results, event=None, cacheBytes=None,
               cacheMDC=None, cacheRDC=None, cacheW0=None, chunk=None, inMemory=False,
               checkpointInfo=None, acyclicEvent=None, has_resources=False, memory_override=None,
               validate=False):

    # todo: going through list nonsense because (i think) it helps with promises, should at least clean up
    work_dir = job.fileStore.getLocalTempDir()
    hal_path = os.path.join(work_dir, '{}.hal'.format(event if event else mc_tree.getRootName()))

    assert isinstance(mc_tree, MultiCactusTree)
    subtree_roots = set(mc_tree.getSubtreeRootNames())

    # find subtree if event specified
    root_node = None
    if event is not None:
        assert event in mc_tree.nameToId and not mc_tree.isLeaf(mc_tree.nameToId[event])
        root_node = mc_tree.nameToId[event]

    hal_path = os.path.join(work_dir, '{}.hal'.format(event if event else mc_tree.getRootName()))

    if hal_format(config_node) == "3":
        # HAL format 3: every subproblem wrote a fragment; one hal merge makes the alignment,
        # with the input tree's branch lengths
        fragment_ids = [(mc_tree.getName(node), results[mc_tree.getName(node)][0]) for node in mc_tree.breadthFirstTraversal(root_node)
                        if mc_tree.getName(node) in subtree_roots]
        if not has_resources:
            total_size = sum([file_id.size for _, file_id in fragment_ids])
            # the fragments in, the alignment out (about their total), and room to spare;
            # the merge streams, so memory does not grow with the alignment
            return job.addChildJobFn(export_hal, mc_tree, config_node, seq_id_map, og_map, results, event=event,
                                     checkpointInfo=checkpointInfo, acyclicEvent=acyclicEvent,
                                     has_resources=True, validate=validate,
                                     disk=3 * total_size, memory=memory_override if memory_override else cactus_clamp_memory(2**31),
                                     walltime=cactus_walltime(600, io_bytes=int(2.2 * total_size))).rv()
        fragment_paths = []
        for genome_name, file_id in fragment_ids:
            path = os.path.join(work_dir, '{}.fragment.hal'.format(genome_name))
            job.fileStore.readGlobalFile(file_id, path)
            fragment_paths.append(path)
        # the whole tree below the root, with the input's branch lengths (extractSubTree gives
        # only a node and its children)
        def newick(node):
            kids = mc_tree.getChildren(node)
            text = '(' + ','.join(newick(c) + ('' if mc_tree.getWeight(node, c) is None else ':' + repr(mc_tree.getWeight(node, c)))
                                  for c in kids) + ')' if kids else ''
            return text + mc_tree.getName(node)
        tree = newick(root_node if root_node is not None else mc_tree.getRootId()) + ';'
        config_path = os.path.join(work_dir, 'config.xml')
        ConfigWrapper(config_node).writeXML(config_path)
        with open(config_path, 'rb') as configFile:
            config_b64 = b64encode(configFile.read()).decode()
        cactus_call(parameters=["hal", "merge", hal_path] + fragment_paths +
                    ["--tree", tree, "--meta", "CACTUS_COMMIT=" + cactus_commit,
                     "--meta", "CACTUS_CONFIG=" + config_b64], job_memory=job.memory)
        for path in fragment_paths:
            os.remove(path)
        if acyclicEvent:
            # halRemoveDupes: of the branch above the reference, keep only the canonical copy of
            # each parent base, so the reference's path through the graph is acyclic.  only that
            # genome's .hgn is rewritten
            cactus_call(parameters=["hal", "update", "--inPlace", "--removeDupes", acyclicEvent, hal_path],
                        job_memory=job.memory)
        # --validate: the files and their structure (hal validate), then every genome against
        # the sequence that was aligned, failing from a follow-on as for HDF5 below
        problems = []
        if validate:
            cactus_call(parameters=["hal", "validate", hal_path])
            problems = validate_hal_export(job, hal_path, work_dir, mc_tree, root_node, seq_id_map)
        if checkpointInfo and not problems:
            write_s3(hal_path, checkpointInfo[1], region=checkpointInfo[0])
        hal_id = job.fileStore.writeGlobalFile(hal_path)
        if problems:
            job.addFollowOnJobFn(fail_hal_validation, os.path.basename(hal_path), problems,
                                 walltime=cactus_walltime())
        return hal_id

    if not has_resources:
        fa_file_ids = []
        c2h_file_ids = []
    
    for node in mc_tree.breadthFirstTraversal(root_node):
        genome_name = mc_tree.getName(node)              
        if genome_name in subtree_roots:
            outgroups = og_map[genome_name] if genome_name in og_map else []
            subtree = get_subtree(mc_tree, genome_name, ConfigWrapper(config_node), og_map, include_outgroups=False)
            tree_path = os.path.join(work_dir, '{}.newick'.format(genome_name))
            NXNewick().writeFile(tree_path, nxTree=subtree)
            sub_hal_path = os.path.join(work_dir, '{}.hal.c2h'.format(genome_name))
            hal_fasta_path = os.path.join(work_dir, '{}.hal.fa'.format(genome_name))
            assert genome_name in results
            if not has_resources:
                c2h_file_ids.append(results[genome_name][0])
                fa_file_ids.append(results[genome_name][1])                
            else:
                job.fileStore.readGlobalFile(results[genome_name][0], sub_hal_path)
                job.fileStore.readGlobalFile(results[genome_name][1], hal_fasta_path)
                
                args = ['halAppendCactusSubtree', sub_hal_path, hal_fasta_path, tree_path, hal_path]

                if len(outgroups) > 0:
                    args += ["--outgroups", ",".join(outgroups)]
                if cacheBytes is not None:
                    args += ["--cacheBytes", cacheBytes]
                if cacheMDC is not None:
                    args += ["--cacheMDC", cacheMDC]
                if cacheRDC is not None:
                    args += ["--cacheRDC", cacheRDC]
                if cacheW0 is not None:
                    args += ["--cacheW0", cacheW0]
                if chunk is not None:
                    args += ["--chunk", chunk]
                halElem = config_node.find("hal")
                if halElem is not None:
                    codec = halElem.attrib.get("hdf5Codec")
                    if codec:
                        args += ["--hdf5Codec", codec]
                if inMemory is True:
                    args += ["--inMemory"]

                cactus_call(parameters=args, job_memory=job.memory)

    if not has_resources:
        total_size = sum([file_id.size for file_id in fa_file_ids + c2h_file_ids])
        disk = 3 * total_size
        if validate:
            # the check works through one genome at a time, holding its input fasta
            # and the copy extracted back out of the hal on disk together
            seq_sizes = [preprocessed_fasta_id(file_id).size for file_id in seq_id_map.values() if file_id]
            disk += 2 * max(seq_sizes) if seq_sizes else 0
        # 2x the largest subtree's inputs: halAppendCactusSubtree peaked at 1.15x of that across
        # 576 VGP alignments, and never used more than 23% of the old 5x.  --doubleMem covers a
        # workload outside that envelope.
        mem = cactus_clamp_memory(2 * (max([file_id.size for file_id in fa_file_ids]) + max([file_id.size for file_id in c2h_file_ids])))
        # this is the pass that actually runs halAppendCactusSubtree, once per subtree root, so
        # its cost is the whole c2h+fa volume rather than any one subtree's.  io_bytes reads all
        # of that back out of the jobstore and writes the merged HAL, which came to ~13% of the
        # input on the 577-way.  --validate then walks the finished HAL once more, a genome at a
        # time, against the fasta that went in, so it pays for a second pass over the same volume.
        # allows pass-through of memory override from --consMemory
        if memory_override:
            mem = memory_override
        return job.addChildJobFn(export_hal, mc_tree, config_node, seq_id_map, og_map, results, event=event,
                                 cacheBytes=cacheBytes, cacheMDC=cacheMDC, cacheRDC=cacheRDC, cacheW0=cacheW0,
                                 chunk=chunk, inMemory=inMemory, checkpointInfo=checkpointInfo,
                                 acyclicEvent=acyclicEvent, has_resources=True, validate=validate,
                                 disk=disk, memory=mem,
                                 walltime=cactus_walltime(HAL_APPEND_SECS_PER_GIB * total_size / 2**30,
                                                          io_bytes=int((2.2 if validate else 1.2) * total_size))).rv()

    cactus_call(parameters=["halSetMetadata", hal_path, "CACTUS_COMMIT", cactus_commit])
    config_path = os.path.join(work_dir, 'config.xml')
    ConfigWrapper(config_node).writeXML(config_path)
    with open(config_path, 'rb') as configFile:
        cactus_call(parameters=["halSetMetadata", hal_path, "CACTUS_CONFIG", b64encode(configFile.read()).decode()])

    if acyclicEvent:
        cactus_call(parameters=["halRemoveDupes", hal_path, acyclicEvent], job_memory=job.memory)

    # check the finished file before anyone else can see it, and in particular
    # before it is checkpointed to s3
    problems = validate_hal_export(job, hal_path, work_dir, mc_tree, root_node, seq_id_map) \
        if validate else []

    if checkpointInfo and not problems:
        write_s3(hal_path, checkpointInfo[1], region=checkpointInfo[0])

    hal_id = job.fileStore.writeGlobalFile(hal_path)
    if problems:
        # fail from a follow-on rather than from here.  The alignment does not
        # match its input however many times it is rebuilt, so raising in this
        # job would only have toil redo the whole export five times before
        # giving up.  The workflow still fails, and nothing was published.
        job.addFollowOnJobFn(fail_hal_validation, os.path.basename(hal_path), problems,
                             walltime=cactus_walltime())
    return hal_id
    
def progressive_workflow(job, options, config_node, mc_tree, og_map, input_seq_id_map):
    ''' run the entire progressive workflow '''

    # run the usual unzip / rename, even before preprocessing
    sanitize_job = job.addChildJobFn(sanitize_fasta_headers, input_seq_id_map, walltime=cactus_walltime())
    
    # start with the preprocessor
    if not options.skipPreprocessor:
        pp_job = sanitize_job.addFollowOnJobFn(preprocess_all, options, config_node, sanitize_job.rv(), walltime=cactus_walltime())
        seq_id_map = pp_job.rv()
        sanitize_job = pp_job
    else:
        seq_id_map = sanitize_job.rv()

    # then do the progressive workflow
    root_event = options.root if options.root else mc_tree.getRootName()

    # apply tree scaling to reflect branch scaling and/or uncertainty in ancestor placement/sequences
    scaled_tree = mc_tree
    # ancestral reconstruction (bases and adjacencies) takes --branchScale but not the upweighting,
    # which is for alignment sensitivity only
    reconstruction_tree = mc_tree if options.branchScale == 1.0 else \
        get_ancestor_scaled_tree(mc_tree, root_event, None, branch_scale=options.branchScale)
    findRequiredNode(config_node, 'reference').set('reconstructionTree', NXNewick().writeString(reconstruction_tree))
    upweight_ancestors = getOptionalAttrib(config_node.find('constants').find('divergences'),
                                           'upweightAncestorDistances', typeFn=bool, default=False)
    if options.branchScale != 1.0 or upweight_ancestors:
        max_div = float(config_node.find('constants').find('divergences').attrib['five'])
        scaled_tree = get_ancestor_scaled_tree(mc_tree, root_event, max_div,
                                               branch_scale=options.branchScale,
                                               upweight_ancestors=upweight_ancestors)
    # progressive_schedule builds one job per ancestor, and the get_subtree() it does for each
    # is O(tree size): 31 ms per ancestor measured on the 577-way's 1153-node tree, so ~18 s for
    # the whole of it, plus Toil writing out the 576 job descriptions.  Keying off the ancestor
    # count keeps a tree much bigger than that from being clipped; anything ordinary floors.
    progressive_job = sanitize_job.addFollowOnJobFn(progressive_schedule, options, config_node, seq_id_map, scaled_tree, og_map, root_event,
                                                    walltime=cactus_walltime(0.2 * len(scaled_tree.getSubtreeRootNames())))

    # then do the hal export
    # the first export_hal pass stages nothing: it resolves the c2h/fasta promises into sizes and
    # re-dispatches itself with them, and that resourced pass sizes its own walltime
    hal_export_job = progressive_job.addFollowOnJobFn(export_hal, mc_tree, config_node, seq_id_map, og_map,
                                                      progressive_job.rv(), event=root_event, memory_override=options.consMemory,
                                                      validate=options.validate, walltime=cactus_walltime())

    return hal_export_job.rv()

def main():
    parser = Job.Runner.getDefaultArgumentParser()
    add_cactus_toil_options(parser)

    parser.add_argument("seqFile", help = "Seq file")
    parser.add_argument("outputHal", type=str, help = "Output HAL file")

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
    parser.add_argument("--latest", dest="latest", action="store_true",
                        help="Use the latest version of the docker container "
                        "rather than pulling one matching this version of cactus")
    parser.add_argument("--containerImage", dest="containerImage", default=None,
                        help="Use the the specified pre-built containter image "
                        "rather than pulling one from quay.io")
    parser.add_argument("--binariesMode", choices=["docker", "local", "singularity"],
                        help="The way to run the Cactus binaries", default=None)
    parser.add_argument("--gpu", nargs='?', const='all', default=None, help="toggle on GPU-enabled lastz, and specify number of GPUs (all available if no value provided)")
    parser.add_argument("--lastzCores", type=int, default=None, help="Number of cores for each lastz/segalign job, only relevant when running with --gpu")
    parser.add_argument("--lastzMemory", type=human2bytesN,
                        help="Memory in bytes for each lastz/segalign job (defaults to an estimate based on the input data size). "
                        "Standard suffixes like K, Ki, M, Mi, G or Gi are supported (default=bytes))", default=None)
    parser.add_argument("--fastga", action="store_true",
                        help="[EXPERIMENTAL] use FastGA instead of lastz")    
    parser.add_argument("--consCores", type=int, 
                        help="Number of cores for each cactus_consolidated job (defaults to all available / maxCores on single_machine)", default=None)
    parser.add_argument("--consMemory", type=human2bytesN,
                        help="Memory in bytes for each cactus_consolidated job (defaults to an estimate based on the input data size). "
                        "Standard suffixes like K, Ki, M, Mi, G or Gi are supported (default=bytes))", default=None)
    parser.add_argument("--consRetainPages", choices=['auto', '0', '1'], default=None,
                        help="Whether cactus_consolidated keeps the memory pages jemalloc frees, which is much faster but takes 2-3x the peak memory. "
                        "auto (the default, from <consolidated retain_pages> in the config) keeps them when memory_retain_multiple times the estimate, plus one further estimate of headroom, fits what the job can be given, and asks for that multiple; where that ceiling is unknown (any batch system but single_machine and slurm, unless --maxMemory is given) the pages are returned")
    parser.add_argument("--intermediateResultsUrl",
                        help="URL prefix to save intermediate results like DB dumps to (e.g. "
                        "prefix-dump-caf, prefix-dump-avg, etc.)", default=None)
    parser.add_argument("--skipPreprocessor",
                        help="Do not run any preprocessor jobs",
                        action="store_true")
    parser.add_argument("--maxOutgroups",
                        help="Number of outgroups to use for each alignment. Overrides `max_num_outgroups` from the config XML."
                        " Using many outgroups can significantly increase alignment time, especially around long branchecs.",
                        type=int, default=None)
    parser.add_argument("--chromInfo",
                        help="Two-column file mapping genome (col 1) to comma-separated list of sex chromosomes. This information "
                        "will be used to guide outgroup selection so that, where possible, all chromosomes are present in"
                        " at least one outgroup.")
    parser.add_argument("--maskMode", 
                        help='Masking mode for catus preprocessor, one of {"red", "fastan", "lastz", "none", "default"}.'
                        ' The "default" mode is to use whatever is active in the config.xml.',
                        default='default', choices=["red", "fastan", "lastz", "none", "default"])
    parser.add_argument("--remask",
                        help='Attempt to rescue completely-masked contigs by unmasking then remasking them with the preprocessor.',
                        action='store_true')
    parser.add_argument("--branchScale", type=float, default=1.0,
                        help="Scale branch lengths by this factor to adjust alignment sensitivity (e.g., 2.0 = treat branches as 2x longer, more sensitive).  Ancestral reconstruction uses the scaled lengths too")
    parser.add_argument("--halFormat", choices=["hdf5", "3"], default=None,
                        help="Output HAL format: hdf5 (the default), or 3 (HAL format 3: each subproblem "
                        "is written as a fragment and one hal merge makes the alignment)")
    parser.add_argument("--hdf5Codec", choices=["deflate", "lz4", "zstd", "none"], default=None,
                        help="HDF5 compression codec for HAL output (overrides config XML, default=deflate)")
    parser.add_argument("--validate", action="store_true",
                        help="Before writing the output, check that every sequence in the HAL is "
                        "still identical (modulo soft-masking) to the sequence that was aligned. "
                        "Costs one extra pass over the alignment; cactus-validate runs the same "
                        "check by hand later.")

    options = parser.parse_args()

    setupBinaries(options)
    set_logging_from_options(options)
    enableDumpStack()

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
    
    # Mess with some toil options to create useful defaults.
    cactus_override_toil_options(options)

    start_time = timeit.default_timer()
    logger.info('Cactus Command: {}'.format(' '.join(sys.argv)))
    logger.info('Cactus Commit: {}'.format(cactus_commit))

    with Toil(options) as toil:
        importSingularityImage(options)
        #Run the workflow
        if options.restart:
            hal_id = toil.restart()
        else:

            # load up the seqfile and figure out the outgroups and schedule
            config_node = ET.parse(options.configFile).getroot()
            config_wrapper = ConfigWrapper(config_node)
            config_wrapper.substituteAllPredefinedConstantsWithLiterals(options)
            config_wrapper.setSystemMemory(options)
            config_wrapper.warnLegacyChunkScaling()

            if options.maxOutgroups:
                config_wrapper.setMaxNumOutgroups(options.maxOutgroups)

            # apply gpu override
            config_wrapper.initLastz(options)

            # apply masking override (todo, we could support multiple values)
            if options.maskMode != 'default':
                config_wrapper.setPreprocessorActive("red", options.maskMode == 'red')
                config_wrapper.setPreprocessorActive("lastzRepeatMask", options.maskMode == 'lastz')
                config_wrapper.setPreprocessorActive("dna-brnn", False)
                config_wrapper.setPreprocessorActive("fastan", options.maskMode == 'fastan')

            # toggle remasking
            if options.remask:
                config_node.find("blast").find("unmask").attrib["action"] = "remask"

            # override hal codec
            if options.hdf5Codec:
                config_node.find("hal").attrib["hdf5Codec"] = options.hdf5Codec
            if options.halFormat:
                config_node.find("hal").attrib["format"] = options.halFormat

            mc_tree, input_seq_map, og_candidates = parse_seqfile(options.seqFile, config_wrapper, root_name = options.root)
            logger.info('Tree: {}'.format(NXNewick().writeString(mc_tree)))
            og_map = compute_outgroups(mc_tree, config_wrapper, set(og_candidates), options.root,
                                       chrom_info_file = options.chromInfo)
            og_log = ''
            for source, ogs_dists in og_map.items():
                og_log += ' {}: {}\n'.format(source, ogs_dists)
            logger.info('Outgroups:\n{}'.format(og_log))
            event_set = get_event_set(mc_tree, config_wrapper, og_map, options.root, subtree=False)
            # infer default root
            if not options.root:
                options.root = mc_tree.getRootName()
            # take presence of root as sign we want to include it
            if options.root in input_seq_map and input_seq_map[options.root]:
                event_set.add(options.root)
                        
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
                
            # Make sure we have the dna-brnn model in the filestore if we need it
            loadDnaBrnnModel(toil, config_node)

            # run the whole workflow
            hal_id = toil.start(Job.wrapJobFn(progressive_workflow, options, config_node, mc_tree, og_map, input_seq_id_map, walltime=cactus_walltime()))

        toil.exportFile(hal_id, makeURL(options.outputHal))
    
    end_time = timeit.default_timer()
    run_time = end_time - start_time
    logger.info("Cactus has finished after {} seconds".format(run_time))

if __name__ == '__main__':
    main()
