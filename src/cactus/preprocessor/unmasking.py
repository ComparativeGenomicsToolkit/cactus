#!/usr/bin/env python3
"""Unmasks or remasks contigs that are too heavily masked.
"""
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
import os
from toil.job import Job
from cactus.shared.common import cactus_clamp_memory, catFiles, clean_jobstore_files, cactus_walltime
from cactus.shared.common import cactus_call, getOptionalAttrib
from cactus.shared.common import fasta_raw_size, read_fasta_plain, write_fasta_like, fasta_gzip_secs
from toil.realtimeLogger import RealtimeLogger
from cactus.preprocessor.cactus_preprocessor import CactusPreprocessor

# Seconds per GB of input fasta for the unmask scan.  The inner loop below walks every base of
# every contig in python (`for c in seq_str: ... c.isupper()`), micro-benchmarked at 131 s/GB on
# a 210 MB fasta -- by far the slowest per-byte operation in the preprocessor, ~15x the
# Bio.SeqIO parse-and-rewrite rate on the same file.  Rounded up to 150 because the benchmark
# was one file on one machine; the margin for a contended worker is --walltimeFactor's job, not
# this constant's.  Two mitigations are deliberately not priced in: the loop stops early once
# threshold unmasked bases are seen, and contigs under min_length are skipped -- but the
# heavily-masked contigs this job exists to find are exactly the ones scanned to the end.
UNMASK_SCAN_SECS_PER_GB = 150

# Seconds per GB of fasta for merge_fa: two Bio.SeqIO parse-and-write passes (8-12 s/GB each,
# micro-benchmarked) plus two whole-genome cactus_analyseAssembly runs, which dominate and whose
# tail under heavy concurrency is the worst part of the picture -- n=11392, p99 270 s, max 367 s
# in the HPRC v2.0 pangenome.
MERGE_FA_SECS_PER_GB = 120

def unmask_contigs_all(job, event_names_to_sequences, ingroup_events, params):
    """ unmask the given events and return and updated fasta ids for each ingroup as list """
    root_job = Job(walltime=cactus_walltime())
    job.addChild(root_job)
    output_ids = []
    for event in ingroup_events:
        # uncompressed: the whole genomes are kept bgzipped
        event_size = fasta_raw_size(event_names_to_sequences[event])
        unmask_job = root_job.addChildJobFn(unmask_contigs_one, event, event_names_to_sequences[event], params,
                                            memory=event_size * 2,
                                            disk=event_size * 5,
                                            walltime=cactus_walltime(UNMASK_SCAN_SECS_PER_GB * event_size / 1e9 +
                                                                     fasta_gzip_secs(event_names_to_sequences[event]),
                                                                     io_bytes=3 * event_size))
        output_ids.append(unmask_job.rv())
       
    return output_ids

def unmask_contigs_one(job, event, fasta_id, params):
    """ unmask a single fasta """
    lastz_params_node = params.find("blast")
    unmask_params_node = lastz_params_node.find("unmask")
    unmask_threshold = getOptionalAttrib(unmask_params_node, 'threshold', typeFn=float, default=1.0)
    unmask_threshold_bp = getOptionalAttrib(unmask_params_node, 'threshold_bp', typeFn=int, default=0)
    unmask_action = getOptionalAttrib(lastz_params_node.find("unmask"), 'action', typeFn=str, default='none')
    min_length = getOptionalAttrib(lastz_params_node.find("unmask"), 'min_length', typeFn=int, default=0)
    assert unmask_action in ['unmask', 'remask']

    work_dir = job.fileStore.getLocalTempDir()
    fasta_path = os.path.join(work_dir, '{}.fa'.format(event))
    gzipped = read_fasta_plain(job.fileStore, fasta_id, fasta_path)

    unmasked_contigs = {} # map name to length
    for seq_record in SeqIO.parse(fasta_path, 'fasta'):
        seq = seq_record.seq
        seq_str = str(seq)  # Convert to string once for faster iteration
        if len(seq_str) < min_length:
            continue
        
        threshold = max(unmask_threshold_bp, int(unmask_threshold * len(seq_str)))
        threshold = min(threshold, len(seq_str))
        unmasked_bases = 0
        too_masked = True
        for c in seq_str:
            if c.isupper():
                unmasked_bases += 1
                if unmasked_bases >= threshold:
                    too_masked = False
                    break
        
        if too_masked:
            unmasked_contigs[seq_record.id] = len(seq_str)

    if unmasked_contigs:
        bed_path = os.path.join(work_dir, '{}.unmasked.bed'.format(event))
        with open(bed_path, 'w') as bed_file:
            for contig, length in unmasked_contigs.items():
                bed_file.write('{}\t0\t{}\n'.format(contig, length))
        
        if unmask_action == 'unmask':
            unmasked_fasta_path = os.path.join(work_dir, '{}.unmask.fa'.format(event))
            cactus_call(parameters=['cactus_fasta_softmask_intervals.py', '--origin=zero', '--unmask', bed_path],
                    infile=fasta_path, outfile=unmasked_fasta_path)
            job.fileStore.deleteGlobalFile(fasta_id)
            fasta_id = write_fasta_like(job.fileStore, unmasked_fasta_path, gzipped)
            RealtimeLogger.info('Unmasked {} bp of contigs for {} using thresholds {}, {}'.format(
                sum(x for x in unmasked_contigs.values()), event, unmask_threshold, unmask_threshold_bp))
        else:
            active = {}
            for node in params.findall("preprocessor"):
                # deactivate everything but masking
                if getOptionalAttrib(node, "preprocessJob") not in  ['lastzRepeatMask', 'red', 'fastan']:
                    node.attrib['active'] = '0'
                # figure out which masking needs to unmask first
                elif getOptionalAttrib(node, 'active', typeFn=bool, default=False):
                    active[getOptionalAttrib(node, "preprocessJob")] = node
                    node.attrib['unmask'] = '0'
            if active:
                # note: order here must be same as in preprocessor, since we only want to call unmask once
                for prep in ['lastzRepeatMask', 'red', 'fastan']:
                    if prep in active:
                        active[prep].attrib['unmask'] = '1'
                        break
                # preprocessor is going to delete the input file. we don't want to do that so send in a copy
                copy_fasta_id = job.fileStore.writeGlobalFile(fasta_path)                    
                # run the preprocessor on the whole thing
                pp_job = job.addChild(CactusPreprocessor([copy_fasta_id], params, eventNames=[event]))
                pp_id = pp_job.rv(0)
                # mix in the masking for the to-mask contigs with our original file
                # pp_id is a promise, but it is a preprocessed copy of the same genome, so
                # fasta_id sizes both: two reads in and one write out, plus margin
                fasta_size = fasta_raw_size(fasta_id)
                fa_merge_job = pp_job.addFollowOnJobFn(merge_fa, event, fasta_id, pp_id, set(unmasked_contigs.keys()),
                                                       disk=fasta_size * 4,
                                                       walltime=cactus_walltime(MERGE_FA_SECS_PER_GB * fasta_size / 1e9 + fasta_gzip_secs(fasta_id),
                                                                                io_bytes=4 * fasta_size))
                fasta_id = fa_merge_job.rv()
                # delete the pp_id
                fa_merge_job.addFollowOnJobFn(clean_jobstore_files, file_ids=[pp_id], walltime=cactus_walltime())

            else:
                RealtimeLogger.warning('Remasking activated but no maskers active in preprocessor: doing nothing')

    return fasta_id

def merge_fa(job, event, fasta1_id, fasta2_id, contigs):
    """ splice two fastas together, taking contigs list from second one """
    work_dir = job.fileStore.getLocalTempDir()
    
    fa_1 = os.path.join(work_dir, '{}.fa'.format(event))
    fa_2 = os.path.join(work_dir, '{}.fa.pp'.format(event))
    gzipped = read_fasta_plain(job.fileStore, fasta1_id, fa_1)
    read_fasta_plain(job.fileStore, fasta2_id, fa_2)
    fa_merge = os.path.join(work_dir, '{}-remasked.fa'.format(event))
    with open(fa_merge, 'w') as out_file:
        for seq_record in SeqIO.parse(fa_1, 'fasta'):
            if seq_record.id not in contigs:
                SeqIO.write(seq_record, out_file, 'fasta')
        for seq_record in SeqIO.parse(fa_2, 'fasta'):
            if seq_record.id in contigs:
                SeqIO.write(seq_record, out_file, 'fasta')

    analysisString1 = cactus_call(parameters=["cactus_analyseAssembly", os.path.basename(fa_1)],
                                 work_dir=work_dir, check_output=True)
    job.fileStore.logToMaster("Assembly stats before remasking for %s: %s" % (event, analysisString1))

    analysisString2 = cactus_call(parameters=["cactus_analyseAssembly", os.path.basename(fa_merge)],
                                 work_dir=work_dir, check_output=True)
    job.fileStore.logToMaster("Assembly stats after remasking for %s: %s" % (event, analysisString2))
                
    return write_fasta_like(job.fileStore, fa_merge, gzipped)


    
    
    
    
