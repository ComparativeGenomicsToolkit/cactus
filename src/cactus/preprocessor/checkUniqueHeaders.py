#!/usr/bin/env python3
"""Checks headers are all unique.
"""
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
import os
from cactus.shared.common import cactus_call
from cactus.shared.common import cactus_clamp_memory
from cactus.shared.common import cactus_walltime
from cactus.shared.common import batch_by_size
from cactus.shared.common import write_fasta_bgzip, FASTA_BGZIP_BYTES_PER_SEC

# Seconds per GB of *input* fasta for sanitize_fasta_header, the busiest job this module
# defines.  Rank-pairing its command time against its input size gives 42-49 s/GB at the median
# in three independent runs (VGP 577-way n=5748, HPRC v2.1 n=22221, HPRC v2.0 n=11385), but the
# tail under heavy concurrency is what a walltime has to survive: in HPRC v2.0 the two commands
# this job runs peaked at 367 s and 223 s over ~0.98 GB gzipped inputs.  Those maxima are from
# different instances, so their sum is an upper bound rather than one job's time; 250 s/GB is
# aimed at that bound rather than at the median.
SANITIZE_SECS_PER_GB = 250

# The most input fasta, in bytes as stored, one sanitize_fasta_header_batch job takes on.  A whole genome is
# about this big gzipped, so genomes still get a job each, while the per-chromosome fastas cactus-pangenome
# sanitizes (~3e7 bytes a haplotype gzipped, in HPRC) go ~30 to a job.  HPRC v2.1 sanitized those as two
# rounds of ~11k jobs of 9-15 s, which took 89 and 28 min on Slurm.
SANITIZE_BATCH_BYTES = 1e9

def checkUniqueHeaders(inputFile, outputFile, eventName, checkAlphaNumeric=False, checkUCSC=False, checkAssemblyHub=True):
    """Check that headers are unique and meet certain requirements."""
    seen = set()
    for seq_record in SeqIO.parse(inputFile, 'fasta'):
        header = seq_record.description
        seq = seq_record.seq
        if " " in header or "\t" in header:
            raise RuntimeError("The fasta header '{}' for event '{}' contains spaces or tabs. These characters will cause issues in space-separated formats like MAF, and may not function properly when viewed in a browser. Please remove these characters from the input headers and try again.".format(header, eventName))
        mungedHeader = header.split()[0]
        if mungedHeader.startswith('id=') and mungedHeader.find('|') > 3:
            # ignore unique prefix in this check -- it won't end up in final hal
            mungedHeader = mungedHeader[mungedHeader.find('|') + 1:]            
        if checkAlphaNumeric and "".join([ i for i in mungedHeader if str.isalnum(i) ]) != mungedHeader: #Check is only alpha numeric
            raise RuntimeError("We found a non-alpha numeric character in the fasta header, and the config file (checkAlphaNumeric option) demands that all fasta headers be alpha numeric: '{}' in '{}'".format(header, eventName))
        if checkUCSC:
            mungedHeader = mungedHeader.split('.')[-1]
            if "".join([ i for i in mungedHeader if (str.isalnum(i) or i == '_' or i == '-' or i == ':') ]) != mungedHeader:
                raise RuntimeError("We found a non-alpha numeric, '-', ':' or '_' prefix in the fasta header (UCSC Names option), please modify the first word after the '>' and after the last '.' in every fasta header to only contain alpha-numeric, '_', ':' or '-' characters, or consider using a more lenient option like --checkForAssemblyHub. The offending header: '{}' in '{}'".format(header, eventName))
        if checkAssemblyHub:
            if "".join([ i for i in mungedHeader if (str.isalnum(i) or i == '_' or i == '-' or i == ':' or i == ".") ]) != mungedHeader:
                raise RuntimeError("An invalid character was found in the first word of a fasta header. Acceptable characters for headers in an assembly hub include alphanumeric characters plus '_', '-', ':', and '.'. Please modify your headers to eliminate other characters. The offending header: '{}' in '{}'".format(header, eventName))
        if mungedHeader in seen:
            raise RuntimeError("We found a duplicated fasta header, the first word of each fasta header should be unique within each genome, as this is a requirement for the output HAL file or any MAF file subsequently created. Please modify the input fasta file. Offending duplicate header: '{}' in '{}'".format(header, eventName))
        seen.add(mungedHeader)

        SeqIO.write(seq_record, outputFile, 'fasta')

    
def sanitize_fasta_headers(job, fasta_id_map, pangenome=False, log_stats=True, bgzip=False, keep_headers=False):
    """ input must be map of event -> fasta id.  the fastas are sanitized by child jobs of up to
    SANITIZE_BATCH_BYTES of input each.  with bgzip, they are written bgzipped (as FastaFileIDs that carry
    their size uncompressed), for a pipeline whose every reader of them takes gzip.  with keep_headers, the
    headers are checked but left as they are (cactus_sanitizeFastaHeaders -k) """
    out_fasta_id_map = {}
    events = list(fasta_id_map.keys())
    for batch in batch_by_size(events, [fasta_id_map[event].size for event in events], SANITIZE_BATCH_BYTES):
        batch_id_map = {event : fasta_id_map[event] for event in batch}
        batch_bytes = sum(fasta_id.size for fasta_id in batch_id_map.values())
        # fasta_id.size is the compressed size when the input is gzipped, while the job writes
        # the fasta back out uncompressed -- the same reason disk is 7x -- so io_bytes is 4x.
        # with bgzip, it is then compressed, up to 4x the input when that was gzipped.
        # the fastas are done one at a time, so memory is for the biggest
        bgzip_secs = 4 * batch_bytes / FASTA_BGZIP_BYTES_PER_SEC if bgzip else 0
        batch_job = job.addChildJobFn(sanitize_fasta_header_batch, batch_id_map, pangenome, log_stats, bgzip, keep_headers,
                                      memory=cactus_clamp_memory(max(fasta_id.size for fasta_id in batch_id_map.values()) * 4),
                                      disk=batch_bytes*7,
                                      walltime=cactus_walltime(SANITIZE_SECS_PER_GB * batch_bytes / 1e9 + bgzip_secs,
                                                               io_bytes=4 * batch_bytes))
        for event in batch:
            out_fasta_id_map[event] = batch_job.rv(event)
    return out_fasta_id_map

def sanitize_fasta_header_batch(job, fasta_id_map, pangenome, log_stats, bgzip=False, keep_headers=False):
    """ sanitize_fasta_header on each fasta of a map of event -> fasta id, returning the same map to the
    sanitized fastas """
    return {event : sanitize_fasta_header(job, fasta_id, event, pangenome, log_stats, bgzip, keep_headers)
            for event, fasta_id in fasta_id_map.items()}

def sanitize_fasta_header(job, fasta_id, event, pangenome, log_stats, bgzip=False, keep_headers=False):
    """ run the fasta through cactus_sanitizeFastaHeaders and ungzip if necessary (or bgzip it, with bgzip:
    see sanitize_fasta_headers).
    This doesn't do the full check above (though it could), but will catch serious errors as well as
    make sure everything has a id=EVENT| prefix

    if pangenome is set to true, it will strip everything up to and including last #
    so HG002#0#chr2 would get changed to just chr2 (and then id=HG002| would be prefixed as above)

    this keeps redundant information out of the sequence names, otherwise it can be duplicated
    in the final output.  it also keeps # symbols out of sequence names which can still be
    and issue for, say, hal2assmblyhub.py
    """
    
    work_dir = job.fileStore.getLocalTempDir()
    in_fa_path = os.path.join(work_dir, '{}.fa'.format(event))
    out_fa_path = os.path.join(work_dir, '{}.sanitized.fa'.format(event))
    job.fileStore.readGlobalFile(fasta_id, in_fa_path)
    with open(in_fa_path, 'rb') as in_fa_file:
        # https://stackoverflow.com/questions/3703276/how-to-tell-if-a-file-is-gzip-compressed
        is_gzipped = in_fa_file.read(2) == b'\x1f\x8b'
    pg_opts = (['-p'] if pangenome else []) + (['-k'] if keep_headers else [])
    if is_gzipped:
        cmd = [['gzip', '-dc', in_fa_path], ['cactus_sanitizeFastaHeaders', '-', event] + pg_opts]
    else:
        cmd = ['cactus_sanitizeFastaHeaders', in_fa_path, event] + pg_opts
    cactus_call(parameters=cmd, outfile=out_fa_path)

    if log_stats:
        analysisString = cactus_call(parameters=["cactus_analyseAssembly", os.path.basename(out_fa_path)],
                                     work_dir=work_dir, check_output=True)
        job.fileStore.logToMaster("Assembly stats for %s: %s" % (event, analysisString))

    if bgzip:
        out_fa_id = write_fasta_bgzip(job.fileStore, out_fa_path, threads=job.cores)
    else:
        out_fa_id = job.fileStore.writeGlobalFile(out_fa_path)
    
    job.fileStore.deleteGlobalFile(fasta_id)

    return out_fa_id
    

    
    
