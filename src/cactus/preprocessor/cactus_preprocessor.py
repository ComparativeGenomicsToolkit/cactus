#!/usr/bin/env python3

#Copyright (C) 2009-2011 by Benedict Paten (benedictpaten@gmail.com)
#
#Released under the MIT license, see LICENSE.txt

"""

"""
import os
import sys
import math
import copy
from argparse import ArgumentParser
import xml.etree.ElementTree as ET

from toil.statsAndLogging import logger

from sonLib.bioio import getTempDirectory
from toil.common import Toil
from toil.job import Job
from cactus.shared.common import cactus_call, cactus_walltime, WALLTIME_COORDINATION
from cactus.shared.common import RoundedJob
from cactus.shared.common import getOptionalAttrib, findRequiredNode
from cactus.shared.common import runGetChunks
from cactus.shared.common import makeURL
from cactus.shared.common import readGlobalFileWithoutCache
from cactus.shared.common import fasta_raw_size, read_fasta_plain, write_fasta_like, FastaFileID, fasta_is_gzipped
from cactus.shared.common import fasta_gzip_secs, FASTA_BGZIP_BYTES_PER_SEC
from cactus.shared.common import cactusRootPath
from cactus.shared.configWrapper import ConfigWrapper
from cactus.progressive.seqFile import SeqFile
from cactus.shared.common import setupBinaries, importSingularityImage
from cactus.shared.common import enableDumpStack
from cactus.shared.common import unzip_gzs
from cactus.shared.common import zip_gzs
from cactus.shared.version import cactus_commit
from toil.statsAndLogging import set_logging_from_options
from toil.realtimeLogger import RealtimeLogger

from cactus.shared.common import cactus_override_toil_options, add_cactus_toil_options
from cactus.preprocessor.checkUniqueHeaders import checkUniqueHeaders, sanitize_fasta_headers
from cactus.preprocessor.lastzRepeatMasking.cactus_lastzRepeatMask import LastzRepeatMaskJob
from cactus.preprocessor.lastzRepeatMasking.cactus_lastzRepeatMask import RepeatMaskOptions
from cactus.preprocessor.dnabrnnMasking import DnabrnnMaskJob, loadDnaBrnnModel
from cactus.preprocessor.redMasking import RedMaskJob
from cactus.preprocessor.maskingCommon import longest_record_size
from cactus.preprocessor.fastanMasking import FasTANMaskJob
from cactus.preprocessor.cutHeaders import CutHeadersJob
from cactus.preprocessor.fileMasking import maskJobOverride, FileMaskingJob
from cactus.preprocessor.checkPreprocessedSequence import check_sequence_preserved
from cactus.preprocessor.checkPreprocessedSequence import preprocessed_fasta_id
from cactus.progressive.cactus_prepare import human2bytesN

# Seconds per GB of fasta for the jobs here that make one linear pass over a whole genome.
# Micro-benchmarked on a 210 MB fasta, and unchanged between a 52-scaffold and a 10309-contig
# version of it: the Bio.SeqIO parse-and-rewrite of CheckUniqueHeaders 12 s/GB, the unmaskFasta
# uppercase loop 9 s/GB, checkPreprocessedSequence's crc32 digest 1.5 s/GB per file.  The one
# tool in the group, `faffy merge`, is covered too: faffy chunk and faffy extract managed
# ~33 s/GB across the VGP 577-way (n=8040, p99 67 s on ~2 GB genomes).  40 is the slowest of
# those with margin for a contended cluster worker; cactus_walltime's factor takes the
# effective allowance to 100 s/GB.
FASTA_PASS_SECS_PER_GB = 40

# Seconds per GB of a --maskFile.  See the call site in maskJobOverride below for provenance.
MASK_FILE_SECS_PER_GB = 300

def fasta_pass_walltime(size, passes=1, io_multiple=2, extra_secs=0):
    """ Walltime for a job that makes `passes` linear passes over a fasta of `size` bytes and
    stages `io_multiple` times that size through the jobstore, plus extra_secs (to get it in
    and out of bgzip, see fasta_gzip_secs()).

    size is None where the input is still a promise, which has no size at scheduling time; that
    gives no estimate at all rather than a wrong one, leaving the job on --defaultWalltime. """
    if not size:
        return cactus_walltime(None)
    return cactus_walltime(passes * FASTA_PASS_SECS_PER_GB * size / 1e9 + extra_secs,
                           io_bytes=io_multiple * size)

class PreprocessorOptions:
    def __init__(self, chunkSize, memory, cpu, check, proportionToSample, unmask,
                 preprocessJob, checkAssemblyHub=None, lastzOptions=None, minPeriod=None,
                 gpu=0, lastz_memory=None, dnabrnnOpts=None,
                 dnabrnnAction=None, redOpts=None, fastanOpts=None, fastanPrefilterOpts=None,
                 eventName=None, minLength=None,
                 cutBefore=None, cutBeforeOcc=None, cutAfter=None, inputBedID=None):
        self.chunkSize = chunkSize
        self.memory = memory
        self.cpu = cpu
        self.check = check
        self.proportionToSample=proportionToSample
        self.unmask = unmask
        self.preprocessJob = preprocessJob
        self.checkAssemblyHub = checkAssemblyHub
        self.lastzOptions = lastzOptions
        self.minPeriod = minPeriod
        self.gpu = gpu
        self.gpuLastzInterval = self.chunkSize
        if self.gpu:
            # wga-gpu has a 6G limit, so we always override
            self.chunkSize = 6000000000
        self.lastz_memory= lastz_memory
        self.dnabrnnOpts = dnabrnnOpts
        self.dnabrnnAction = dnabrnnAction
        assert dnabrnnAction in ('softmask', 'hardmask', 'clip')
        self.redOpts = redOpts
        self.fastanOpts = fastanOpts
        self.fastanPrefilterOpts = fastanPrefilterOpts        
        self.eventName = eventName
        self.minLength = minLength        
        self.cutBefore = cutBefore
        self.cutBeforeOcc = cutBeforeOcc
        self.cutAfter = cutAfter
        self.inputBedID = inputBedID

class CheckUniqueHeaders(RoundedJob):
    """
    Check that the headers of the input file meet certain naming requirements.
    """
    def __init__(self, prepOptions, inChunkID):
        # sized uncompressed: unchunked, the chunk is the whole genome, which cactus keeps bgzipped
        in_size = fasta_raw_size(inChunkID)
        disk = 2*in_size
        memory = max(prepOptions.memory, in_size)
        RoundedJob.__init__(self, memory=memory, cores=prepOptions.cpu, disk=disk,
                     preemptable=True,
                     walltime=fasta_pass_walltime(in_size,
                                                  extra_secs=fasta_gzip_secs(inChunkID, prepOptions.cpu)))
        self.prepOptions = prepOptions
        self.inChunkID = inChunkID

    def run(self, fileStore):
        inChunk = os.path.join(fileStore.getLocalTempDir(), 'in.fa')
        gzipped = read_fasta_plain(fileStore, self.inChunkID, inChunk)
        outChunk = fileStore.getLocalTempFile()
        with open(inChunk) as inFile, open(outChunk, 'w') as outFile:
            checkUniqueHeaders(inFile, outFile, self.prepOptions.eventName, checkAssemblyHub=self.prepOptions.checkAssemblyHub)
        # We re-write the file here so that the output's lifecycle
        # matches the other chunked jobs, which usually write a new
        # chunk. 
        return write_fasta_like(fileStore, outChunk, gzipped, threads=self.cores)

class MergeChunks(RoundedJob):
    def __init__(self, prepOptions, chunkIDList, gzipped=False):
        RoundedJob.__init__(self, preemptable=True, walltime=cactus_walltime())
        self.prepOptions = prepOptions
        self.chunkIDList = chunkIDList
        self.gzipped = gzipped

    def run(self, fileStore):
        return self.addFollowOn(MergeChunks2(self.prepOptions, self.chunkIDList, self.gzipped)).rv()

class MergeChunks2(RoundedJob):
    """merge a list of chunks into a fasta file, bgzipped if gzipped (as the genome they were cut from was)"""
    def __init__(self, prepOptions, chunkIDList, gzipped=False):
        total_size = sum([chunkID.size for chunkID in chunkIDList])
        disk = 2*total_size
        RoundedJob.__init__(self, cores=prepOptions.cpu, memory=prepOptions.memory, disk=disk,
                     preemptable=True,
                     walltime=fasta_pass_walltime(total_size,
                                                  extra_secs=total_size / (FASTA_BGZIP_BYTES_PER_SEC *
                                                                           max(1, prepOptions.cpu))
                                                  if gzipped else 0))
        self.prepOptions = prepOptions
        self.chunkIDList = chunkIDList
        self.gzipped = gzipped

    def run(self, fileStore):
        chunkList = [readGlobalFileWithoutCache(fileStore, fileID) for fileID in self.chunkIDList]

        #Docker expects paths relative to the work dir
        chunkList = [os.path.basename(chunk) for chunk in chunkList]
        outSequencePath = fileStore.getLocalTempFile()
        cactus_call(outfile=outSequencePath, stdin_string=" ".join(chunkList),
                    parameters=["faffy", "merge"])
        for chunkID in self.chunkIDList:
            fileStore.deleteGlobalFile(chunkID)
        return write_fasta_like(fileStore, outSequencePath, self.gzipped, threads=self.cores)

class PreprocessSequence(RoundedJob):
    """Cut a sequence into chunks, process, then merge
    """
    def __init__(self, prepOptions, inSequenceID, chunksToCompute=None):
        # uncompressed: cactus keeps the whole genomes bgzipped
        in_size = fasta_raw_size(inSequenceID) if hasattr(inSequenceID, "size") else None
        disk = 3*in_size if in_size else None
        # in the default unchunked config this job is only a genome-sized jobstore round trip,
        # but Toil chains its single mask-job child into it whenever the child's memory, cores
        # and disk fit: the VGP 577-way preprocess log demanded 577 CheckUniqueHeaders and only
        # ever issued 259 of them as batch jobs, so the other ~318 ran inside their parent.  So
        # it has to carry that child's fasta pass and its output as well as our own staging.
        RoundedJob.__init__(self, memory=prepOptions.memory, disk=disk,
                     preemptable=True,
                     walltime=fasta_pass_walltime(in_size, passes=2, io_multiple=3,
                                                  extra_secs=fasta_gzip_secs(inSequenceID)))
        self.prepOptions = prepOptions
        self.inSequenceID = inSequenceID
        self.chunksToCompute = chunksToCompute

    def getChunkedJobForCurrentStage(self, seqIDs, proportionSampled, inChunkID, chunk_i,
                                     inChunkPath=None):
        """
        Give the chunked work to the appropriate job.

        inChunkPath is the local copy of inChunkID, for the jobs whose resource
        requirements depend on something inside the file rather than just its size.
        """
        if self.prepOptions.preprocessJob == "checkUniqueHeaders":
            return CheckUniqueHeaders(self.prepOptions, inChunkID)
        elif self.prepOptions.preprocessJob == "lastzRepeatMask":
            repeatMaskOptions = RepeatMaskOptions(proportionSampled=proportionSampled,
                                                  minPeriod=self.prepOptions.minPeriod,
                                                  lastzOpts=self.prepOptions.lastzOptions,
                                                  gpu=self.prepOptions.gpu,
                                                  cpu=self.prepOptions.cpu,
                                                  lastz_memory=self.prepOptions.lastz_memory,
                                                  gpuLastzInterval=self.prepOptions.gpuLastzInterval,
                                                  eventName='{}_{}'.format(self.prepOptions.eventName, chunk_i))
            return LastzRepeatMaskJob(repeatMaskOptions=repeatMaskOptions,
                                      queryID=inChunkID,
                                      targetIDs=seqIDs)
        elif self.prepOptions.preprocessJob == "dna-brnn":
            return DnabrnnMaskJob(inChunkID,
                                  dnabrnnOpts=self.prepOptions.dnabrnnOpts,
                                  minLength=self.prepOptions.minLength,
                                  action=self.prepOptions.dnabrnnAction,
                                  eventName=self.prepOptions.eventName,
                                  cpu=self.prepOptions.cpu)
        elif self.prepOptions.preprocessJob == "red":
            # Red's memory is set by the longest sequence, not by the total size, so
            # it is worth the one scan of the chunk to find out what that is.
            return RedMaskJob(inChunkID,
                              redOpts=self.prepOptions.redOpts,
                              eventName=self.prepOptions.eventName,
                              unmask=self.prepOptions.unmask,
                              longestRecordSize=longest_record_size(inChunkPath)
                              if inChunkPath else None)
        elif self.prepOptions.preprocessJob == "fastan":
            return FasTANMaskJob(inChunkID,
                                 fastanOpts=self.prepOptions.fastanOpts,
                                 fastanPrefilterOpts=self.prepOptions.fastanPrefilterOpts,
                                 eventName=self.prepOptions.eventName,
                                 unmask=self.prepOptions.unmask)          
        elif self.prepOptions.preprocessJob == "cutHeaders":
            return CutHeadersJob(inChunkID,
                                 cutBefore=self.prepOptions.cutBefore,
                                 cutBeforeOcc=self.prepOptions.cutBeforeOcc,
                                 cutAfter=self.prepOptions.cutAfter)
        elif self.prepOptions.preprocessJob == 'maskFile':
            return FileMaskingJob(inChunkID,
                                  minLength=self.prepOptions.minLength,
                                  action=self.prepOptions.dnabrnnAction,
                                  inputBedID=self.prepOptions.inputBedID,
                                  eventName=self.prepOptions.eventName)
        else:
            raise RuntimeError("Unknown preprocess job %s" % self.prepOptions.preprocessJob)

    def run(self, fileStore):
        logger.info("Preparing sequence for preprocessing")

        inSequence = fileStore.readGlobalFile(self.inSequenceID)
        # the chunks are plain (faffy chunk reads gzip and writes plain), but the genome merged back out of
        # them is stored as this one is
        gzipped = fasta_is_gzipped(inSequence)

        if self.prepOptions.chunkSize <= 0:
            # In this first case we don't need to break up the sequence
            chunked = False
            inChunkList = [inSequence]
        else:
            # chunk it up
            chunked = True
            inChunkDirectory = getTempDirectory(rootDir=fileStore.getLocalTempDir())
            inChunkList = runGetChunks(sequenceFiles=[inSequence], chunksDir=inChunkDirectory,
                                       chunkSize=self.prepOptions.chunkSize,
                                       overlapSize=0)
            inChunkList = [os.path.abspath(path) for path in inChunkList]
        logger.info("Chunks = %s" % inChunkList)

        inChunkIDList = [fileStore.writeGlobalFile(chunk, cleanup=True) for chunk in inChunkList]
        if not chunked:
            # the whole genome, as it was: keep its size uncompressed for the step's resources
            inChunkIDList = [FastaFileID.with_raw_size(inChunkIDList[0], fasta_raw_size(self.inSequenceID))]
        outChunkIDList = []
        #For each input chunk we create an output chunk, it is the output chunks that get concatenated together.
        if not self.chunksToCompute:
            self.chunksToCompute = list(range(len(inChunkList)))
        for i in self.chunksToCompute:
            #Calculate the number of chunks to use
            inChunkNumber = int(max(1, math.ceil(len(inChunkList) * self.prepOptions.proportionToSample)))
            assert inChunkNumber <= len(inChunkList) and inChunkNumber > 0
            #Now get the list of chunks flanking and including the current chunk
            j = max(0, i - inChunkNumber//2)
            inChunkIDs = inChunkIDList[j:j+inChunkNumber]
            if len(inChunkIDs) < inChunkNumber: #This logic is like making the list circular
                inChunkIDs += inChunkIDList[:inChunkNumber-len(inChunkIDs)]
            assert len(inChunkIDs) == inChunkNumber
            if self.prepOptions.gpu:
                # when using gpu lastz, we pass through the proportion directly to segalign
                proportionSampled = self.prepOptions.proportionToSample
            else:
                # otherwise, it's taken from the ratio of chunks
                proportionSampled = float(inChunkNumber)/len(inChunkIDList)
            outChunkIDList.append(self.addChild(self.getChunkedJobForCurrentStage(inChunkIDs, proportionSampled, inChunkIDList[i], i, inChunkList[i])).rv())

        if chunked:
            # Merge results of the chunking process back into a genome-wide file
            return self.addFollowOn(MergeChunks(self.prepOptions, outChunkIDList, gzipped)).rv()
        else:
            # Didn't chunk--we have a genome-wide fasta file
            return outChunkIDList[0]

def unmaskFasta(inFasta, outFasta):
    """Uppercase a fasta file (removing the soft-masking)."""
    with open(outFasta, 'w') as out:
        for line in open(inFasta):
            if len(line) > 0 and line[0] != ">":
                out.write(line.upper())
            else:
                out.write(line)

class BatchPreprocessor(RoundedJob):
    def __init__(self, prepXmlElems, inSequenceID, iteration = 0, inSequenceSize=None):
        self.prepXmlElems = prepXmlElems
        self.inSequenceID = inSequenceID
        self.iteration = iteration
        if inSequenceSize is None and hasattr(inSequenceID, "size"):
            inSequenceSize = fasta_raw_size(inSequenceID)
        # not the coordination tier: a preprocessor with unmask="1" -- dna-brnn in the default
        # config, and whichever masker unmasking.py picks in remask mode -- reads the whole
        # genome out of the jobstore, uppercases it in python and writes it back
        RoundedJob.__init__(self, preemptable=True,
                            walltime=fasta_pass_walltime(inSequenceSize,
                                                         extra_secs=fasta_gzip_secs(inSequenceID)))

    def run(self, fileStore):
        # Parse the "preprocessor" config xml element
        assert self.iteration < len(self.prepXmlElems)

        lastIteration = self.iteration == len(self.prepXmlElems) - 1

        prepNode = self.prepXmlElems[self.iteration]
        checkJob = None
        inSize = fasta_raw_size(self.inSequenceID) if hasattr(self.inSequenceID, "size") else None
        if getOptionalAttrib(prepNode, "active", typeFn = bool, default=True):
            prepOptions = PreprocessorOptions(chunkSize = int(prepNode.get("chunkSize", default="-1")),
                                              preprocessJob=prepNode.attrib["preprocessJob"],
                                              memory = int(prepNode.get("memory", default=0)),
                                              cpu = int(prepNode.get("cpu", default=1)),
                                              check = bool(int(prepNode.get("check", default="0"))),
                                              proportionToSample = getOptionalAttrib(prepNode, "proportionToSample", typeFn=float, default=1.0),
                                              unmask = getOptionalAttrib(prepNode, "unmask", typeFn=bool, default=False),
                                              lastzOptions = getOptionalAttrib(prepNode, "lastzOpts", default=""),
                                              minPeriod = getOptionalAttrib(prepNode, "minPeriod", typeFn=int, default=0),
                                              checkAssemblyHub = getOptionalAttrib(prepNode, "checkAssemblyHub", typeFn=bool, default=False),
                                              gpu = getOptionalAttrib(prepNode, "gpu", typeFn=int, default=0),
                                              lastz_memory = getOptionalAttrib(prepNode, "lastz_memory", typeFn=int, default=None),
                                              dnabrnnOpts = getOptionalAttrib(prepNode, "dna-brnnOpts", default=""),
                                              dnabrnnAction = getOptionalAttrib(prepNode, "action", typeFn=str, default="softmask"),
                                              redOpts = getOptionalAttrib(prepNode, "redOpts", default=""),
                                              fastanOpts = getOptionalAttrib(prepNode, "fastanOpts", default=""),
                                              fastanPrefilterOpts = getOptionalAttrib(prepNode, "fastanPrefilterOpts", default=""),
                                              eventName = getOptionalAttrib(prepNode, "eventName", typeFn=str, default=None),
                                              minLength = getOptionalAttrib(prepNode, "minLength", typeFn=int, default=1),
                                              cutBefore = getOptionalAttrib(prepNode, "cutBefore", typeFn=str, default=None),
                                              cutBeforeOcc = getOptionalAttrib(prepNode, "cutBeforeOcc", typeFn=int, default=None),
                                              cutAfter = getOptionalAttrib(prepNode, "cutAfter", typeFn=str, default=None),
                                              inputBedID = getOptionalAttrib(prepNode, "inputBedID", typeFn=str, default=None))

            if prepOptions.unmask:
                inSequence = os.path.join(fileStore.getLocalTempDir(), 'in.fa')
                gzipped = read_fasta_plain(fileStore, self.inSequenceID, inSequence)
                unmaskedInputFile = fileStore.getLocalTempFile()
                unmaskFasta(inSequence, unmaskedInputFile)
                fileStore.deleteGlobalFile(self.inSequenceID)
                self.inSequenceID = write_fasta_like(fileStore, unmaskedInputFile, gzipped, threads=self.cores)

            ppJob = self.addChild(PreprocessSequence(prepOptions, self.inSequenceID))
            outSeqID = ppJob.rv()
            # make sure the step only masked/renamed, and did not corrupt the sequence.
            # this has to run before clean_if_different, which drops the input file.
            # it pulls both whole genomes out of the jobstore before either crc32 pass starts,
            # so it is an I/O job rather than a coordination one
            checkJob = self.addFollowOnJobFn(check_preprocessed_sequence, self.inSequenceID, outSeqID,
                                             prepOptions.preprocessJob, prepOptions.eventName,
                                             prepOptions.dnabrnnAction,
                                             disk=3*inSize if inSize else None,
                                             walltime=fasta_pass_walltime(
                                                 inSize, extra_secs=2 * fasta_gzip_secs(self.inSequenceID,
                                                                                        rewrite=False)))
            checkJob.addFollowOnJobFn(clean_if_different, self.inSequenceID, outSeqID,
                                      walltime=cactus_walltime())
        else:
            logger.info("Skipping inactive preprocessor {}".format(prepNode.attrib["preprocessJob"]))
            outSeqID = self.inSequenceID

        if lastIteration == False:
            # the next step must wait for the check: a preprocessor with unmask set
            # starts by deleting its input, which is the very file the check reads as
            # its output, and follow-ons of the same job would otherwise race
            previous = checkJob if checkJob is not None else self
            # outSeqID is a promise, so the next iteration cannot size itself off it; no
            # preprocessor changes the sequence length except by clipping, so our input stands in
            return previous.addFollowOn(BatchPreprocessor(self.prepXmlElems, outSeqID, self.iteration + 1,
                                                          inSequenceSize=inSize)).rv()
        else:
            return outSeqID

def check_preprocessed_sequence(job, in_seq_id, out_seq_id, step_name, event_name, mask_action):
    """ fail as soon as a preprocessing step changes the sequence itself, rather than
    just its name, case or line wrapping.  runs on the whole genome, so it also covers
    the chunk/merge round trip of the chunked preprocessors. """
    if in_seq_id == out_seq_id:
        return
    # dna-brnn and maskFile are the only jobs that read "action"; clipping removes
    # sequence by design and hard-masking turns bases into N
    masking_job = step_name in ('dna-brnn', 'maskFile')
    if masking_job and mask_action == 'clip':
        RealtimeLogger.info('Skipping sequence check for {} on {}: clipping removes sequence'.format(
            step_name, event_name))
        return
    # dna-brnn and maskFile return (fasta, bed, merged bed) rather than a bare id
    in_path = job.fileStore.readGlobalFile(preprocessed_fasta_id(in_seq_id))
    out_path = job.fileStore.readGlobalFile(preprocessed_fasta_id(out_seq_id))
    check_sequence_preserved(in_path, out_path, event_name=event_name, step_name=step_name,
                             allow_hardmask=masking_job and mask_action == 'hardmask')

def clean_if_different(job, file_id, other_file_id):
    """ remove file_id from jobstore if its differetn from other_file_id"""
    if file_id != other_file_id:
        job.fileStore.deleteGlobalFile(file_id)
        
############################################################
############################################################
############################################################
##The preprocessor phase, which modifies the input sequences
############################################################
############################################################
############################################################

class CactusPreprocessor(RoundedJob):
    """Modifies the input genomes, doing things like masking/checking, etc.
    """
    def __init__(self, inputSequenceIDs, configNode, eventNames=[]):
        in_bytes = sum([fasta_raw_size(id) for id in inputSequenceIDs if hasattr(id, 'size')])
        # run() only deepcopies the config and adds one child per genome -- it stages nothing.
        # In the VGP 577-way preprocess log this job was issued at 20:58:28 and its 577 children
        # at 21:00:05: 97 s covering the Slurm queue, worker startup and 577 child
        # serializations, so ~0.1 s per child.  0.25 s per child is twice that, and below ~1900
        # genomes it is indistinguishable from the bare coordination tier.
        #
        # The exception is a one-genome fan-out (unmasking.py's remask, cactus_progressive.py's
        # per-ingroup preprocess): Toil chains a lone successor into the same worker, so there
        # the parent has to cover the child's pass over the fasta as well.  A real fan-out does
        # not, and must not price in every genome it schedules.
        chained_bytes = in_bytes if len(inputSequenceIDs) == 1 else 0
        RoundedJob.__init__(self, disk=in_bytes, preemptable=True,
                            walltime=cactus_walltime(WALLTIME_COORDINATION + 0.25 * len(inputSequenceIDs)
                                                     + FASTA_PASS_SECS_PER_GB * chained_bytes / 1e9,
                                                     io_bytes=2 * chained_bytes))
        self.inputSequenceIDs = inputSequenceIDs
        self.configNode = configNode
        self.eventNames = eventNames

    def run(self, fileStore):
        outputSequenceIDs = []
        if self.eventNames:
            assert len(self.eventNames) == len(self.inputSequenceIDs)
            configs = []
            for eventName in self.eventNames:
                conf = copy.deepcopy(self.configNode)
                for node in conf.findall("preprocessor"):
                    node.attrib["eventName"] = eventName
                # if we don't make different configs, the same reference somehow gets passed to mulitple childs below
                configs.append(conf)

        for i, inputSequenceID in enumerate(self.inputSequenceIDs):
            confNode = configs[i] if self.eventNames else self.configNode
            outputSequenceIDs.append(self.addChild(CactusPreprocessor2(inputSequenceID, confNode)).rv())
        return outputSequenceIDs

    @staticmethod
    def getOutputSequenceFiles(inputSequences, outputSequenceDir):
        """Function to get unambiguous file names for each input sequence in the output sequence dir.
        """
        if not outputSequenceDir.startswith("s3://") and not os.path.isdir(outputSequenceDir):
            os.mkdir(outputSequenceDir)
        return [ os.path.join(outputSequenceDir, inputSequences[i].split("/")[-1] + "_%i" % i) for i in range(len(inputSequences)) ]

class CactusPreprocessor2(RoundedJob):
    def __init__(self, inputSequenceID, configNode):
        # the body only adds one BatchPreprocessor child, but Toil chains a single successor
        # into its predecessor when the successor's memory, cores and disk fit, and these two
        # both take the defaults -- so this has to cover a BatchPreprocessor iteration, which
        # reads and rewrites the whole genome when the preprocessor it runs has unmask="1"
        in_size = fasta_raw_size(inputSequenceID) if hasattr(inputSequenceID, "size") else None
        RoundedJob.__init__(self, preemptable=True,
                            walltime=fasta_pass_walltime(in_size, extra_secs=fasta_gzip_secs(inputSequenceID)))
        self.inputSequenceID = inputSequenceID
        self.configNode = configNode

    def run(self, fileStore):
        prepXmlElems = self.configNode.findall("preprocessor")

        if len(prepXmlElems) == 0: #Just cp the file to the output file
            return self.inputSequenceID
        else:
            logger.info("Adding child batch_preprocessor target")
            return self.addChild(BatchPreprocessor(prepXmlElems, self.inputSequenceID, 0)).rv()

def stageWorkflow(outputSequenceDir, configNode, inputSequences, toil, restart=False,
                  outputSequences = [], maskMode=None, maskAction=None,
                  maskFile=None, minLength=None, inputEventNames=None, brnnCores=None,
                  gpu_override=False, options=None):
    #Replace any constants
    if not outputSequences:
        outputSequences = CactusPreprocessor.getOutputSequenceFiles(inputSequences, outputSequenceDir)
    else:
        assert len(outputSequences) == len(inputSequences)

    # Make sure we have the dna-brnn model in the filestore if we need it
    loadDnaBrnnModel(toil, configNode, maskAlpha = maskMode == 'brnn')
        
    if configNode.find("constants") != None:
        ConfigWrapper(configNode).substituteAllPredefinedConstantsWithLiterals(options)
    if maskMode:
        assert maskMode in ['red', 'lastz', 'brnn', 'fastan', 'none']
        red = maskMode == 'red'
        lastz = maskMode == 'lastz'
        brnn = maskMode == 'brnn'
        fastan = maskMode == 'fastan'
        ConfigWrapper(configNode).setPreprocessorActive("red", red)
        ConfigWrapper(configNode).setPreprocessorActive("lastzRepeatMask", lastz)
        ConfigWrapper(configNode).setPreprocessorActive("dna-brnn", brnn)
        ConfigWrapper(configNode).setPreprocessorActive("fastan", fastan)
        if brnn and maskAction == 'clip':
            for node in configNode.findall("preprocessor"):
                if getOptionalAttrib(node, "preprocessJob") == 'dna-brnn':
                    node.attrib["action"] = "clip"
    if brnnCores is not None:
        for node in configNode.findall("preprocessor"):
            if getOptionalAttrib(node, "preprocessJob") == 'dna-brnn':
                node.attrib["cpu"] = brnnCores
    if minLength is not None:
        for node in configNode.findall("preprocessor"):
            node.attrib["minLength"] = minLength
    if not restart:
        inputSequenceIDs = []
        for seq in inputSequences:
            inputSequenceIDs.append(toil.importFile(makeURL(seq)))
        maskFileID = toil.importFile(makeURL(maskFile)) if maskFile else None
        unzip_job = Job.wrapJobFn(unzip_then_pp, configNode, inputSequences, inputSequenceIDs, inputEventNames,
                                  maskFile, maskFileID, maskAction, minLength, walltime=cactus_walltime())
        outputSequenceIDs = toil.start(unzip_job)
    else:
        outputSequenceIDs = toil.restart()
    for seqID, path in zip(outputSequenceIDs, outputSequences):
        try:
            iter(seqID)
            # dna-brnn and maskFile will output a couple of bed files.  we scrape those out here
            toil.exportFile(seqID[0], makeURL(path))
            toil.exportFile(seqID[1], makeURL(path) + '.bed')
            toil.exportFile(seqID[2], makeURL(path) + '.mask.bed')
        except:
            toil.exportFile(seqID, makeURL(path))

def unzip_then_pp(job, config_node, input_fa_paths, input_fa_ids, input_event_names, mask_file_path, mask_file_id, mask_file_action, min_length):
    """ unzip then preprocess.  The unzipping is cactus_sanitizeFastaHeaders, as in cactus, so that the bases
    are preprocessed as cactus preprocesses them (IUPAC codes made N), but with the headers left as they are """
    # with the headers kept, the sanitizer only uses the names in its messages
    names = input_event_names if input_event_names and len(input_event_names) == len(input_fa_ids) else \
        ['input{}'.format(i) for i in range(len(input_fa_ids))]
    unzip_job = job.addChildJobFn(sanitize_fasta_headers, dict(zip(names, input_fa_ids)),
                                  log_stats=False, keep_headers=True, walltime=cactus_walltime())
    if mask_file_id is not None:
        mask_unzip_job = unzip_job.addChildJobFn(unzip_gzs, [mask_file_path], [mask_file_id], walltime=cactus_walltime())
        # a PAF mask file gets one pafcoverage scan of the whole thing; the nearest measured
        # analogue is filter-paf-deletions over a whole-pangenome PAF (HPRC v2.1, n=26, p99
        # 701 s), hence MASK_FILE_SECS_PER_GB.  mask_file_id.size is the *compressed* size when
        # the mask file is gzipped, which is why the rate is this high and why disk is 20x.  For
        # a plain BED the job is pure XML rewriting and this collapses to the walltime floor.
        config_node = mask_unzip_job.addFollowOnJobFn(maskJobOverride, config_node, mask_file_path, mask_unzip_job.rv(0), mask_file_action, min_length,
                                                      disk=mask_file_id.size*20,
                                                      walltime=cactus_walltime(MASK_FILE_SECS_PER_GB * mask_file_id.size / 1e9,
                                                                               io_bytes=4 * mask_file_id.size)).rv()
    pp_job = unzip_job.addFollowOn(CactusPreprocessor([unzip_job.rv(name) for name in names], config_node, eventNames=input_event_names))
    zip_job = pp_job.addFollowOnJobFn(zip_gzs, input_fa_paths,  pp_job.rv(), list_elems = [0], walltime=cactus_walltime())
    return zip_job.rv()
    
def runCactusPreprocessor(outputSequenceDir, configFile, inputSequences, toilDir):
    toilOptions = Job.Runner.getDefaultOptions(toilDir)
    toilOptions.logLevel = "INFO"
    toilOptions.disableCaching = True
    with Toil(toilOptions) as toil:
        stageWorkflow(outputSequenceDir, ET.parse(options.configFile).getroot(), inputSequences, toil, options=toilOptions)

def main():
    parser = Job.Runner.getDefaultArgumentParser()
    add_cactus_toil_options(parser)
    parser.add_argument("inSeqFile", type=str, nargs='?', default=None, help = "Input Seq file")
    parser.add_argument("outSeqFile", type=str, nargs='?', default=None, help = "Output Seq file (ex generated with cactus-prepare)")
    parser.add_argument("--configFile", default=os.path.join(cactusRootPath(), "cactus_progressive_config.xml"))
    parser.add_argument("--inputNames", nargs='*', help='input genome names (not paths) to preprocess (all leaves from Input Seq file if none specified)')
    parser.add_argument("--inPaths", nargs='*', help='Space-separated list of input fasta paths (to be used in place of --inSeqFile')
    parser.add_argument("--outPaths", nargs='*', help='Space-separated list of output fasta paths (one for each inPath, used in place of --outSeqFile)')
    parser.add_argument("--maskMode", type=str, help='Masking mode, one of {"lastz", "brnn", "red", "fastan", "none", "default"}. Default="config".', default='default', choices=["red", "brnn", "fastan", "lastz", "none", "default"])
    parser.add_argument("--maskAction", type=str, help='Masking action, one of {"softmask", "hardmask", "clip"}. Default="softmask"', default='softmask')
    parser.add_argument("--minLength", type=int, help='Minimum interval threshold for masking.  Overrides config')
    parser.add_argument("--maskFile", type=str, help='Add masking from BED or PAF file to sequences, **ignoring all other preprocessors**')
    parser.add_argument("--ignore", nargs='*', help='Space-separate list of genomes from inSeqFile to ignore', default=[])
    parser.add_argument("--brnnCores", type=int, help='Specify number of cores for each dna-brnn job (overriding default value from the config)')
    parser.add_argument("--latest", dest="latest", action="store_true",
                        help="Use the latest version of the docker container "
                        "rather than pulling one matching this version of cactus")
    parser.add_argument("--containerImage", dest="containerImage", default=None,
                        help="Use the the specified pre-built containter image "
                        "rather than pulling one from quay.io")
    parser.add_argument("--binariesMode", choices=["docker", "local", "singularity"],
                        help="The way to run the Cactus binaries", default=None)
    parser.add_argument("--gpu", nargs='?', const='1', default=None, help="toggle on GPU-enabled lastz, and specify the number of GPUs each GPU job is given: 1 if no value is provided, or all the machine has with 'all' (single machine only). NOTE: lastz preprocessing is deprecated and disabled by default so this option will have no effect unless lastz is specifcally enabled in the config (no recommended).")
    parser.add_argument("--lastzCores", type=int, default=None, help="Number of cores for each lastz/segalign job, only relevant when running with --gpu. NOTE: lastz preprocessing is deprecated and disabled by default so this option will have no effect unless lastz is specifcally enabled in the config (no recommended).")
    parser.add_argument("--lastzMemory", type=human2bytesN,
                        help="Memory in bytes for each lastz/segalign job (defaults to an estimate based on the input data size). "
                        "Standard suffixes like K, Ki, M, Mi, G or Gi are supported (default=bytes). NOTE: lastz preprocessing is deprecated and disabled by default so this option will have no effect unless lastz is specifcally enabled in the config (no recommended).", default=None)

    parser.add_argument("--pangenome", action="store_true", help='Do not mask. Just add Cactus-style unique prefixes and strip anything up to and including last #')

    options = parser.parse_args()
    setupBinaries(options)
    set_logging_from_options(options)
    enableDumpStack()

    # Mess with some toil options to create useful defaults.
    cactus_override_toil_options(options)

    # we have two modes: operate directly on paths or rely on the seqfiles.  they cannot be mixed
    if options.inSeqFile or options.outSeqFile:
        if not options.inSeqFile or not options.outSeqFile or options.inPaths or options.outPaths:
            raise RuntimeError('--inSeqFile must be used in conjunction with --outSeqFile and not with --inPaths nor --outPaths')
    elif options.inPaths or options.outPaths:
        if not options.inPaths or not options.outPaths or options.inSeqFile or options.outSeqFile:
            raise RuntimeError('--inPaths must be used in conjunction with --outPaths and not with --inSeqFile nor --outSeqFile')
        if len(options.inPaths) != len(options.outPaths):
            raise RuntimeError('--inPaths and --outPaths must have the same number of arguments')
        if not options.inputNames or len(options.inputNames) != len(options.inPaths):
            raise RuntimeError('--inputNames must be used in conjunction with --inputPaths to specify (exactly) one event name for each input')
    else:
        raise RuntimeError('--inSeqFile/--outSeqFile/--inputNames or --inPaths/--outPaths required to specify input')
    if options.maskAction not in ['softmask', 'hardmask', 'clip']:
        raise RuntimeError('--maskAction must be one of {"softmask", "hardmask", "clip"}')
    if options.maskMode == 'lastz' and options.maskAction != 'softmask':
        raise RuntimeError('only softmasking is supported with lastz')
    if options.maskMode == 'red' and options.maskAction != 'softmask':
        raise RuntimeError('only softmasking is supported with red')
    if options.maskMode == 'fastan' and options.maskAction != 'softmask':
        raise RuntimeError('only softmasking is supported with fastan')        
    if options.maskFile and options.maskFile.endswith('.paf') and not options.inputNames and not options.inSeqFile:
        raise RuntimeError('paf masking requires event names specified wither with an input seqfile or with --inputNames')
    if options.maskFile and options.minLength is None:
        raise RuntimeError('--minLength must be used with --maskFile')
    
    inSeqPaths = []
    outSeqPaths = []
    inNames = options.inputNames

    #load cactus config
    configNode = ET.parse(options.configFile).getroot()
    #we never want to preprocess minigraph sequences
    graph_event = getOptionalAttrib(findRequiredNode(configNode, "graphmap"), "assemblyName", default="_MINIGRAPH_")
    options.ignore.append(graph_event)

    # toggle on the gpu
    config_wrapper = ConfigWrapper(configNode)
    if config_wrapper.isLastzPreprocessorActive():
        config_wrapper.initLastz(options)

    # apply pangenome overrides
    if options.pangenome:
        # don't mask
        options.maskMode = 'none'
        # set cutBefore to #
        # so HG002#1#chrY would turn into id=HG002#1|chrY (so long as event name is HG002#1)
        for node in configNode.findall("preprocessor"):
            if getOptionalAttrib(node, "preprocessJob") == 'cutHeaders':
                node.attrib["cutBefore"] = "#"
    
    # mine the paths out of the seqfiles
    if options.inSeqFile:
        inSeqFile = SeqFile(options.inSeqFile, defaultBranchLen=config_wrapper.getDefaultBranchLen(options.pangenome))
        outSeqFile = SeqFile(options.outSeqFile, defaultBranchLen=config_wrapper.getDefaultBranchLen(options.pangenome))

        if not inNames:
            inNames = [inSeqFile.tree.getName(node) for node in inSeqFile.tree.getLeaves()]

        for inName in inNames:
            if inName in options.ignore:
                # "convenience" functionality: we let the --ignore option update the output seqfile
                # to reflect the fact that we're not touching the original input
                outSeqFile.pathMap[inName] = inSeqFile.pathMap[inName]
                continue
            if inName not in inSeqFile.pathMap or inName not in outSeqFile.pathMap:
                raise RuntimeError('{} not present in input and output Seq files'.format(inName))
            inPath = inSeqFile.pathMap[inName]
            outPath = outSeqFile.pathMap[inName]
            if os.path.isdir(inPath):
                try:
                    os.makedirs(outPath)
                except:
                    pass
                assert os.path.isdir(inPath) == os.path.isdir(outPath)
                # sorted so the two lists pair up the same way on every run, and so a
                # directory of fastas is preprocessed in a stable order
                inSeqPaths += [os.path.join(inPath, seqPath) for seqPath in sorted(os.listdir(inPath))]
                outSeqPaths += [os.path.join(outPath, seqPath) for seqPath in sorted(os.listdir(inPath))]
            else:
                inSeqPaths += [inPath]
                outSeqPaths += [outPath]

        if options.ignore:
            # see comment above
            with open(options.outSeqFile, 'w') as outSF:
                outSF.write(str(outSeqFile))

    # we got path names directly from the command line
    else:
        inSeqPaths = options.inPaths
        outSeqPaths = options.outPaths

    assert outSeqPaths

    if options.ignore and inNames:
        for ignore_event in options.ignore:
            if ignore_event in inNames:
                del inNames[inNames.index(ignore_event)]

    logger.info('Cactus Command: {}'.format(' '.join(sys.argv)))
    logger.info('Cactus Commit: {}'.format(cactus_commit))
    
    with Toil(options) as toil:
        importSingularityImage(options)        
        stageWorkflow(outputSequenceDir=None,
                      configNode=configNode,
                      inputSequences=inSeqPaths,
                      toil=toil,
                      restart=options.restart,
                      outputSequences=outSeqPaths,
                      maskMode=options.maskMode if options.maskMode != 'default' else None,
                      maskAction=options.maskAction,
                      minLength=options.minLength,
                      inputEventNames=inNames,
                      brnnCores=options.brnnCores,
                      options=options)

if __name__ == '__main__':
    main()
