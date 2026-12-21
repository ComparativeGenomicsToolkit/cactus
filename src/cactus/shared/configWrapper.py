#!/usr/bin/env python3

#Copyright (C) 2011 by Glenn Hickey
#
#Released under the MIT license, see LICENSE.txt

""" Interface to the cactus config xml file used
to read the progressive-related fields. it's all
considered optional, with default stored as static
members of the configwrapper class

"""
import xml.etree.ElementTree as ET
from xml.dom import minidom
import sys
from cactus.shared.common import findRequiredNode
from cactus.shared.common import getOptionalAttrib
from cactus.shared.common import cactus_cpu_count
from toil.lib.accelerators import count_nvidia_gpus
from toil import physicalMemory
from toil.statsAndLogging import logger

# The cores of each of hspZ's lastz jobs (cactus-hspz --segmentsIn) when --lastzCores is not given.  A job runs a
# lastz a core, and each lastz holds a bin of each genome, 8.5 GiB on salamanders: a job of 16 cores asked for 138 GiB,
# for hours, and waited long for a place on a busy cluster.  Its seeds are dealt out to more jobs of fewer cores
# instead (<blast hspzBatchSize>), which fit where bigger ones do not, and lose less to a failure
HSPZ_LASTZ_CORES = 4

class ConfigWrapper:
    defaultOutgroupStrategy = 'none'
    defaultDoSelf = 'false'
    defaultCoverageFraction = 0
    defaultSingleCopyStrategy = 'none'
    defaultInternalNodePrefix = 'Anc'
    defaultOutgroupThreshold = None
    defaultOutgroupAncestorQualityFraction = 0.75
    defaultMaxParallelSubtrees = 3
    defaultMaxNumOutgroups = 1

    def __init__(self, xmlRoot):
        self.xmlRoot = xmlRoot

    def writeXML(self, path):
        xmlFile = open(path, "w")
        xmlString = ET.tostring(self.xmlRoot, encoding='unicode')
        xmlString = xmlString.replace("\n", "")
        xmlString = xmlString.replace("\t", "")
        xmlString = minidom.parseString(xmlString).toprettyxml()
        xmlFile.write(xmlString)
        xmlFile.close()

    def getMCElem(self):
        return self.xmlRoot.find("multi_cactus")

    def getOutgroupElem(self):
        mcElem = self.getMCElem()
        if mcElem is not None:
            return mcElem.find("outgroup")

    def getDecompositionElem(self):
        mcElem = self.getMCElem()
        if mcElem is not None:
            return mcElem.find("decomposition")

    def getOutgroupStrategy(self):
        ogElem = self.getOutgroupElem()
        strategy = self.defaultOutgroupStrategy
        if ogElem is not None and "strategy" in ogElem.attrib:
            strategy = ogElem.attrib["strategy"]
        assert strategy == "none" or strategy == "greedy" or \
            strategy == "greedyLeaves" or strategy == "greedyPreference" or \
            strategy == "dynamic" or strategy == "greedyLeavesPreference"
        return strategy

    def getOutgroupThreshold(self):
        ogElem = self.getOutgroupElem()
        threshold = self.defaultOutgroupThreshold
        if (ogElem is not None and\
            "threshold" in ogElem.attrib and\
            ogElem.attrib["threshold"].lower() != 'none'):
                threshold = int(ogElem.attrib["threshold"])
        return threshold

    def getOutgroupAncestorQualityFraction(self):
        ogElem = self.getOutgroupElem()
        fraction = self.defaultOutgroupAncestorQualityFraction
        if (ogElem is not None and\
            "ancestor_quality_fraction" in ogElem.attrib and\
            ogElem.attrib["ancestor_quality_fraction"].lower() != 'none'):
            fraction = float(ogElem.attrib["ancestor_quality_fraction"])
        return fraction

    def getMaxNumOutgroups(self):
        ogElem = self.getOutgroupElem()
        maxNumOutgroups = self.defaultMaxNumOutgroups
        if (ogElem is not None and\
            "strategy" in ogElem.attrib and\
            "max_num_outgroups" in ogElem.attrib):
            maxNumOutgroups = int(ogElem.attrib["max_num_outgroups"])
        return maxNumOutgroups

    def setMaxNumOutgroups(self, maxOutgroups):
        ogElem = self.getOutgroupElem()
        maxNumOutgroups = self.defaultMaxNumOutgroups
        assert ogElem is not None
        ogElem.attrib["max_num_outgroups"] = str(maxOutgroups)
    
    def getExtraChromOutgroups(self):
        ogElem = self.getOutgroupElem()
        extraChromOutgroups = -1
        if (ogElem is not None and\
            "strategy" in ogElem.attrib and\
            "extra_chrom_outgroups" in ogElem.attrib):
            extraChromOutgroups = int(ogElem.attrib["extra_chrom_outgroups"])
        return extraChromOutgroups

    def getOutgroupOverlapPenalty(self):
        ogElem = self.getOutgroupElem()
        overlapPenalty = 0.0
        if (ogElem is not None and\
            "strategy" in ogElem.attrib and\
            "overlap_penalty" in ogElem.attrib):
            overlapPenalty = float(ogElem.attrib["overlap_penalty"])
        return overlapPenalty

    def getOutgroupCladeDiscount(self):
        ogElem = self.getOutgroupElem()
        cladeDiscount = 0.0
        if (ogElem is not None and\
            "strategy" in ogElem.attrib and\
            "clade_discount" in ogElem.attrib):
            cladeDiscount = float(ogElem.attrib["clade_discount"])
        return cladeDiscount

    def getDefaultInternalNodePrefix(self):
        decompElem = self.getDecompositionElem()
        prefix = self.defaultInternalNodePrefix
        if decompElem is not None and\
         "default_internal_node_prefix" in decompElem.attrib:
            prefix = decompElem.attrib["default_internal_node_prefix"]
        assert len(prefix) > 0
        return prefix

    def getDefaultBranchLen(self, pangenome=False):
        decompElem = self.getDecompositionElem()
        if pangenome:
            return float(decompElem.attrib["default_branch_len_pangenome"])
        else:
            return float(decompElem.attrib["default_branch_len"])

    def getDotHaplotypes(self):
        """ <graphmap dotHaplotypes>: whether a pangenome seqfile name with no '#' that ends in .N
        is read as the old spelling of haplotype N (see normalize_pangenome_name).  a config made
        before the attribute existed keeps that old behaviour """
        return getOptionalAttrib(findRequiredNode(self.xmlRoot, "graphmap"), "dotHaplotypes", typeFn=bool, default=True)

    def getBuildHal(self):
        halElem = self.xmlRoot.find("hal")
        if halElem is not None and "buildHal" in halElem.attrib:
            build = halElem.attrib["buildHal"]
            if build == "1" or build.lower() == "true":
                return True
        return False

    def setBuildHal(self, buildHal):
         halElem = self.xmlRoot.find("hal")
         assert halElem is not None
         halElem.attrib["buildHal"] = str(int(buildHal))

    def getBuildFasta(self):
        halElem = self.xmlRoot.find("hal")
        if halElem is not None and "buildFasta" in halElem.attrib:
            build = halElem.attrib["buildFasta"]
            if build == "1" or build.lower() == "true":
                return True
        return False

    def setBuildFasta(self, buildFasta):
        halElem = self.xmlRoot.find("hal")
        assert halElem is not None
        halElem.attrib["buildFasta"] = str(int(buildFasta))

    def getKtserverMemory(self, default=sys.maxsize):
        ktServerElem = self.xmlRoot.find("ktserver")
        if ktServerElem is not None and "memory" in ktServerElem.attrib:
            return int(ktServerElem.attrib["memory"])
        return default

    def getKtserverCpu(self, default=sys.maxsize):
        ktServerElem = self.xmlRoot.find("ktserver")
        if ktServerElem is not None and "cpu" in ktServerElem.attrib:
            return int(ktServerElem.attrib["cpu"])
        return default

    def getDefaultMemory(self):
        constantsElem = self.xmlRoot.find("constants")
        return int(constantsElem.attrib["defaultMemory"])

    def substituteAllPredefinedConstantsWithLiterals(self, options):
        constants = findRequiredNode(self.xmlRoot, "constants")
        defines = constants.find("defines")
        if options.binariesMode in ['docker', 'singularity']:
            # hack to boost default memory to 4 Gigs when using docker            
            for attrib_name in defines.attrib:
                if attrib_name.endswith('Memory'):
                    mem_val = int(defines.attrib[attrib_name])
                    assert not options.defaultMemory or isinstance(options.defaultMemory, int)
                    mem_val = max(mem_val, options.defaultMemory if options.defaultMemory else 2**32)
                    defines.attrib[attrib_name] = str(mem_val)
        def replaceAllConstants(node, defines):
            for attrib in node.attrib:
                if node.attrib[attrib] in defines.attrib:
                    node.attrib[attrib] = defines.attrib[node.attrib[attrib]]
            for child in node:
                replaceAllConstants(child, defines)
        if defines != None:
            replaceAllConstants(self.xmlRoot, defines)
            constants.remove(defines)

    def substituteAllDivergenceContolledParametersWithLiterals(self, maxDivergence):
        constants = findRequiredNode(self.xmlRoot, "constants")
        divergences = constants.find("divergences")
        messages = []
        if divergences != None:
            useDefaultDivergences = getOptionalAttrib(divergences, attribName="useDefault", typeFn=bool, default=False)
            def replaceAllDivergenceParameters(node):
                for child in node:
                    if child.tag == "divergence":
                        attribName = child.attrib["argName"]
                        arg = child.attrib["default"]
                        divergence = sys.maxsize
                        if not useDefaultDivergences:
                            for i in list(child.attrib.keys()):
                                if i in list(divergences.attrib.keys()):
                                    j = float(divergences.attrib[i])
                                    if j < divergence and j >= maxDivergence:
                                        arg = child.attrib[i]
                                        divergence = j
                        messages.append("Made argument %s=%s in tag %s with divergence threshold of %s for longest path of %s (useDefaultDivergences=%s)" % (attribName, arg, node.tag, divergence, maxDivergence, useDefaultDivergences))
                        node.attrib[attribName] = arg
                    else:
                        replaceAllDivergenceParameters(child)
            replaceAllDivergenceParameters(self.xmlRoot)
        return messages

    def turnAllModesOn(self):
        """Switches on check, normalisation etc. to use when debugging/testing
        """
        findRequiredNode(self.xmlRoot, "check").attrib["runCheck"] = "1"
        findRequiredNode(self.xmlRoot, "normal").attrib["iterations"] = "2"

    def turnOffHeaderChecks(self):
        """Turns off the preprocessor stage that checks whether headers can be
        used in an assembly hub."""
        for node in self.xmlRoot.findall("preprocessor"):
            if 'checkAssemblyHub' in node.attrib:
                node.attrib['checkAssemblyHub'] = '0'

    def removePreprocessors(self):
        """Remove all preprocessor elements """
        for node in self.xmlRoot.findall("preprocessor"):
            self.xmlRoot.remove(node)

    def setPreprocessorActive(self, preprocessorJob, state):
        """Set active flag of preprocessor """
        assert state in (True, False)
        set_count = 0
        for node in self.xmlRoot.findall("preprocessor"):
            if getOptionalAttrib(node, "preprocessJob") == preprocessorJob:
                node.attrib["active"] = "1" if state else "0"
                set_count += 1
        return set_count

    def getPreprocessorActive(self, preprocessorJob, default_val=True):
        """Get active flag of preprocessor (first one with name match)"""
        for node in self.xmlRoot.findall("preprocessor"):
            if getOptionalAttrib(node, "preprocessJob") == preprocessorJob:
                return getOptionalAttrib(node, "active", default="1" if default_val else "0") == "1"
        return default_val

    def isLastzPreprocessorActive(self):
        """Determine if lastz (deprecated and disabled-by-default) preprocessing is active """
        for node in self.xmlRoot.findall("preprocessor"):
            if getOptionalAttrib(node, "preprocessJob") == "lastzRepeatMask":
                if getOptionalAttrib(node, "active", default=False, typeFn=bool):
                    return True
        return False

    def initLastz(self, options):
        """ Turn on GPU and / or check options make sense """
        # fastga trumps all.  we explicitly disable gpu if it's on
        if options.fastga:
            findRequiredNode(self.xmlRoot, 'blast').attrib['mapper'] = 'fastga'
        fastga = getOptionalAttrib(findRequiredNode(self.xmlRoot, 'blast'), 'mapper', typeFn=str) == 'fastga'
        fastga_fill = getOptionalAttrib(findRequiredNode(self.xmlRoot, 'blast'), 'fastga_fill', typeFn=bool, default=False)
        
        # first, we override the config with --gpu from the options
        # (we'll never use the options.gpu after -- only the config)
        if options.gpu or fastga:            
            findRequiredNode(self.xmlRoot, "blast").attrib["gpu"] = '0' if fastga else str(options.gpu)
            for node in self.xmlRoot.findall("preprocessor"):
                if getOptionalAttrib(node, "preprocessJob") == "lastzRepeatMask":
                    node.attrib["gpu"] = '0' if fastga else str(options.gpu)
                if fastga and not fastga_fill and getOptionalAttrib(node, "preprocessJob") in ["red", "lastzRepeatMask"]:
                    node.attrib["active"] = '0'                    
            if options.gpu and 'latest' in options and options.latest:
                raise RuntimeError('--latest cannot be used with --gpu')
            if fastga:
                logger.warning('Disabling --gpu because FastGA activated')
                options.gpu = None
            
        # we need to make sure that gpu is set to an integer (replacing 'all' with a count)
        def get_gpu_count():
            if options.batchSystem.lower() in ['single_machine', 'singlemachine']:
                gpu_count = count_nvidia_gpus()
                if not gpu_count:
                    raise RuntimeError('Unable to automatically determine number of GPUs: Please set with --gpu N')
            else:
                raise RuntimeError('--gpu N required to set number of GPUs on non single_machine batch systems')
            return gpu_count

        # ensure integer gpu for blast phase
        lastz_gpu = findRequiredNode(self.xmlRoot, "blast").attrib["gpu"]
        # backward compatible with old boolean logic
        if lastz_gpu.lower() == 'false':
            lastz_gpu = "0"
        elif lastz_gpu.lower() == 'true':
            lastz_gpu = 'all'            
        if lastz_gpu == 'all':
            lastz_gpu = get_gpu_count()
        elif not lastz_gpu.isdigit() or int(lastz_gpu) < 0:
            raise RuntimeError('Invalid value for blast gpu count, {}. Please specify a numeric value with --gpu'.format(lastz_gpu))
        findRequiredNode(self.xmlRoot, "blast").attrib["gpu"] = str(lastz_gpu)

        # ensure integer gpu for lastz repeatmasking in preprocessor phase
        for node in self.xmlRoot.findall("preprocessor"):
            if getOptionalAttrib(node, "preprocessJob") == "lastzRepeatMask":
                pp_gpu = str(node.attrib["gpu"])
                # backward compatible with old boolean logic
                if pp_gpu.lower() == 'false':
                    pp_gpu = "0"
                elif pp_gpu.lower() == 'true':
                    pp_gpu = 'all'
                if pp_gpu == 'all':
                    pp_gpu = get_gpu_count()
                elif not pp_gpu.isdigit() or int(pp_gpu) < 0:
                    raise RuntimeError('Invalid value for repeatmask gpu count, {}. Please specify a numeric value with --gpu'.format(lastz_gpu))
                node.attrib["gpu"] = str(pp_gpu)

        if 'lastzCores' not in options:
            options.lastzCores = None
        if 'lastzMemory' not in options:
            options.lastzMemory = None            
        lastz_cores = options.lastzCores if options.lastzCores else None

        blast_node = findRequiredNode(self.xmlRoot, 'blast')
        gpu = getOptionalAttrib(blast_node, 'gpu', typeFn=int, default=0)
        # hspZ's jobs take the cores they are given, so without --lastzCores its lastz jobs get HSPZ_LASTZ_CORES, up
        # to what there is; and hspZ's own job hspzCpu, up to what there is and to --lastzCores if that is given.  The
        # rules below, for KegAlign and FastGA, still give the cores of the lastz repeat masker, which runs KegAlign
        # with a GPU
        hspz_cores = None
        if gpu and not fastga:
            from cactus.paf.local_alignment import get_gpu_aligner
            if get_gpu_aligner(self.xmlRoot) == 'hspz':
                there = [lastz_cores] if lastz_cores else []
                max_cores = getattr(options, 'maxCores', None)
                if max_cores is not None and max_cores < 2**20:
                    there.append(max_cores)
                if options.batchSystem.lower() in ['single_machine', 'singlemachine']:
                    there.append(cactus_cpu_count())
                if not lastz_cores:
                    hspz_cores = min([HSPZ_LASTZ_CORES] + there)
                if 'hspzCpu' in blast_node.attrib:
                    blast_node.attrib['hspzCpu'] = str(min([int(blast_node.attrib['hspzCpu'])] + there))

        if gpu or fastga:
            if not lastz_cores:
                # segalign still can't contorl the number of cores it uses (!).  So we give all available on
                # single machine.
                # note: we apply the same logic (default to all cpus) for FastGA, at least for now. 
                if options.batchSystem.lower() in ['single_machine', 'singlemachine']:
                    if options.maxCores is not None and options.maxCores < 2**20:
                        lastz_cores = options.maxCores
                    else:
                        lastz_cores = cactus_cpu_count()
                        if fastga:
                            # FastGA will crash if you give it too many cores, and was apparently designed for
                            # at most 8
                            lastz_cores = min(lastz_cores, 8)
                else:
                    if fastga:
                        raise RuntimeError('--lastzCores must be used with FastGA on non-singlemachine batch systems')
                    elif not hspz_cores:
                        raise RuntimeError('--lastzCores must be used with --gpu and KegAlign (gpuAligner="kegalign") on non-singlemachine batch systems')

        if fastga and lastz_cores > 8:
            logger.warning("You specified --lastzCores {} with --fastga but FastGA should only be used with at most 8 cores so it will probably crash".format(lastz_cores))
            
        # override blast cores and memory if specified
        if hspz_cores or lastz_cores:
            findRequiredNode(self.xmlRoot, "blast").attrib["cpu"] = str(hspz_cores or lastz_cores)
        if options.lastzMemory:
            findRequiredNode(self.xmlRoot, "blast").attrib["lastz_memory"] = str(options.lastzMemory)

        # override preprocess-repeatmask cores and memory if specified
        for node in self.xmlRoot.findall("preprocessor"):
            if getOptionalAttrib(node, "preprocessJob") == "lastzRepeatMask":
                if lastz_cores:
                    node.attrib["cpu"] = str(lastz_cores)
                if options.lastzMemory:
                    # there is already a general "memory" option, but we need something lastz-specific
                    node.attrib["lastz_memory"] = str(options.lastzMemory)
                    
        # make absolutely sure realign is never turned on with the gpu.  they don't work together because
        # realign requires small chunks, and segalign needs big chunks
        # realign is cpu based, which is wasteful on a gpu node
        # realign is too slow, and largely negates gpu speed boost
        if getOptionalAttrib(findRequiredNode(self.xmlRoot, "blast"), "gpu", typeFn=int, default=0) and \
           getOptionalAttrib(findRequiredNode(self.xmlRoot, "blast"), "realign", typeFn=bool):
            logger.warning("Switching off blast realignment as it is incompatible with GPU mode")
            findRequiredNode(self.xmlRoot, "blast").attrib["realign"] = "0"

    def setSystemMemory(self, options):
        """ hide the amount of memory available (on single machine) in the config
        so we can make sure to never request more for big jobs """
        if options.batchSystem in ['single_machine', 'singleMachine']:
            constants = findRequiredNode(self.xmlRoot, "constants")
            constants.set('system_memory', str(physicalMemory()))

    def getSystemMemory(self):
        return getOptionalAttrib(findRequiredNode(self.xmlRoot, 'constants'), 'system_memory', typeFn=int, default=None)

    def warnLegacyChunkScaling(self):
        """ slurmChunkScale used to multiply the blast chunkSize on Slurm, LSF and Torque.  chunkSize is now the same on
        every batch system (90 Mbp by default), so the attribute is ignored -- but a config copied from an older release
        still has its 30 Mbp chunkSize, which would now run unscaled: about nine times as many lastz jobs. """
        blast_node = findRequiredNode(self.xmlRoot, 'blast')
        if 'slurmChunkScale' in blast_node.attrib:
            logger.warning('Ignoring <blast slurmChunkScale="{}">: chunkSize ({}) is no longer scaled by batch system. If this config '
                           'was copied from an older release, update chunkSize (the default is now 90000000) and the lastz '
                           '--queryhspbest values with it'.format(blast_node.attrib['slurmChunkScale'], blast_node.attrib.get('chunkSize')))

    def scaleBranchLengths(self, branch_scale):
        """ Scale effective branch lengths by dividing divergence thresholds (higher scale = longer branches = more sensitive) """
        if branch_scale != 1.0:
            constants = findRequiredNode(self.xmlRoot, "constants")
            divergences_node = constants.find("divergences")
            if divergences_node is not None:
                logger.info('Scaling branch lengths by {} (dividing divergence thresholds)'.format(branch_scale))
                for attr_name in ['one', 'two', 'three', 'four', 'five']:
                    if attr_name in divergences_node.attrib:
                        divergences_node.attrib[attr_name] = str(float(divergences_node.attrib[attr_name]) / branch_scale)

