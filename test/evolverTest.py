import os, sys
import pytest
import unittest
import subprocess
import shutil
import gzip
import hashlib
import re
import tarfile
from sonLib.bioio import getTempDirectory, popenCatch, popen
import xml.etree.ElementTree as ET
from xml.dom import minidom

def pgrealign_tables(out_dir, chrom):
    """ the tables a cactus-graphmap-join --pgrealign run archived for chrom: regions, packages and
    alignments, as text, without the seconds each region took to align, which vary from run to run """
    tables = {}
    with tarfile.open(os.path.join(out_dir, 'yeast.stats', 'pgrealign.{}.tar.gz'.format(chrom))) as archive:
        names = set(archive.getnames())
        for name in ['regions.tsv.gz', 'extract/packages.jsonl.gz', 'msas.jsonl.gz']:
            member = '{}.pgrealign/{}'.format(chrom, name)
            if member in names:
                with gzip.open(archive.extractfile(member), 'rt') as table:
                    tables[name] = re.sub(r',"seconds":[0-9.]+', '', table.read())
    return tables

def file_sha256(path):
    with open(path, 'rb') as f:
        return hashlib.sha256(f.read()).hexdigest()

class TestCase(unittest.TestCase):
    def setUp(self):
        self.tempDir = getTempDirectory(os.getcwd())
        unittest.TestCase.setUp(self)
        self.cromwell = False

    def _insert_options_before_redirect(self, line, options):
        """Insert options before any redirect/continuation patterns at the end of the line.
        This handles the case where cactus-prepare generates commands with '2>&1 | tee logfile'
        at the end, and we need to add options before that redirect, not after.
        """
        import re
        # Match redirect patterns: ' 2>&1 | tee ...', ' && \', or ' &' at the end
        redirect_pattern = r'( 2>&1 \| tee .+| && \\| &)$'
        match = re.search(redirect_pattern, line)
        if match:
            # Insert options before the redirect pattern
            return line[:match.start()] + options + match.group(0)
        else:
            # No redirect pattern, just append
            return line + options

    def tearDown(self):
        unittest.TestCase.tearDown(self)
        if self.cromwell:
            # try to catch some cromwell root mode directories that above missies
            # see https://github.com/ComparativeGenomicsToolkit/cactus/issues/255
            os.system("docker run --rm -it -v {}:/data evolvertestdocker/cactus:latest rm -rf {}".format(
                os.path.dirname(self.tempDir.rstrip('/')), os.path.join('/data', os.path.basename(self.tempDir))))
        os.system("rm -rf %s || true" % self.tempDir)

    def _job_store(self, binariesMode):
        return os.path.join(self.tempDir, 'js-{}'.format(binariesMode))

    def _out_hal(self, binariesMode):
        return os.path.join(self.tempDir, 'evolver-{}.hal'.format(binariesMode))

    def _run_evolver(self, binariesMode, configFile = None, seqFile = './examples/evolverMammals.txt', chromInfoDict={},
                     fastga=False, validate=True):
        """ Run the full evolver test, putting the jobstore and output in tempDir
        """
        cmd = ['cactus', self._job_store(binariesMode), seqFile, self._out_hal(binariesMode),
                        '--binariesMode', binariesMode, '--logInfo', '--workDir', self.tempDir]
        if validate:
            cmd += ['--validate']
        if configFile:
            cmd += ['--configFile', configFile]
        if chromInfoDict:
            chromInfoName = os.path.join(self.tempDir, 'chromInfo.txt')
            with open(chromInfoName, 'w') as chromInfoFile:
                for source, ogs in chromInfoDict.items():
                    chromInfoFile.write('{}\t{}\n'.format(source, ogs))
            cmd += ['--chromInfo', chromInfoName]
        if fastga:
            cmd += ['--fastga']
        else: 
            cmd += ['--remask', '--branchScale', '1.25']
            if not configFile:
                # use the same logic cactus does to get default config
                src_config_path = 'src/cactus/cactus_progressive_config.xml' if not configFile else configFile
                configFile = os.path.join(self.tempDir, "config.mc.xml")
                shutil.copyfile(src_config_path, configFile)
                cmd += ['--configFile', configFile]
            xml_root = ET.parse(configFile).getroot()
            # force remasking to happen
            unmask_elem = xml_root.find("blast").find("unmask")
            unmask_elem.attrib["threshold"] = "1.0"            
            with open(configFile, 'w') as mc_config_file:
                xmlString = ET.tostring(xml_root, encoding='unicode')
                xmlString = minidom.parseString(xmlString).toprettyxml()
                mc_config_file.write(xmlString)                

        # todo: it'd be nice to have an interface for setting tag to something not latest or commit
        if binariesMode == 'docker':
            cmd += ['--latest']

        sys.stderr.write('Running {}\n'.format(' '.format(cmd)))
        subprocess.check_call(' '.join(cmd), shell=True)

    def _update_evolver_add_to_node(self, binariesMode, configFile = None, new_leaf='simChimp', new_root='Anc1',
                                    step_by_step = True):
        """ Update the evolver by adding primate to internal node """
        assert new_leaf in ['simChimp', 'simGorilla', 'simOrang']
        assert new_root in ['Anc0', 'Anc1', 'Anc2', 'mr']
        # todo: this is kind of a dumb convention, should refactor:
        hal_path = self._out_hal(binariesMode)
        assert os.path.isfile(hal_path)

        children = subprocess.check_output(['halStats', hal_path, '--children', new_root]).strip().split()
        children = [c.decode("utf-8") for c in children]
        genomes = children + [new_root]

        # make the fasta files
        fa_paths = [os.path.join(self.tempDir, '{}.fa'.format(genome)) for genome in genomes]
        for genome, genome_path in zip(genomes, fa_paths):
            with open(genome_path, 'w') as genome_file:
                subprocess.check_call(['hal2fasta', hal_path, genome], stdout=genome_file)

        with open('./examples/evolverPrimates.txt', 'r') as primates_file:
            for line in primates_file:
                if line.split() and line.split()[0] == new_leaf:
                    new_child_line = line
        assert new_child_line
        # make the seqfile
        # todo: we could fish branch lengths out of the tree, but it's not really relevant to the test
        tree_string = '({}){};'.format(','.join(children + [new_leaf]), new_root)
        seq_file_path = os.path.join(self.tempDir, 'seqfile.{}'.format(new_root))
        with open(seq_file_path, 'w') as seq_file:
            seq_file.write(tree_string + '\n')
            for genome, genome_path in zip(genomes, fa_paths):
                seq_file.write('{}\t{}\n'.format(genome, genome_path))
            seq_file.write(new_child_line)

        # the shipped default config
        mc_config_path = 'src/cactus/cactus_progressive_config.xml' if not configFile else configFile

        # run the alignment
        out_hal = os.path.join(self.tempDir, '{}.hal'.format(new_root))
        if step_by_step:
            out_paf = os.path.join(self.tempDir, '{}.paf'.format(new_root))
            cmd = ['cactus-blast', self._job_store(binariesMode), seq_file_path, out_paf, '--includeRoot', '--root', new_root,
                   '--binariesMode', binariesMode, '--logInfo', '--workDir', self.tempDir, '--configFile', mc_config_path]
            # todo: it'd be nice to have an interface for setting tag to something not latest or commit
            if binariesMode == 'docker':
                cmd += ['--latest']
            sys.stderr.write('Running {}\n'.format(' '.format(cmd)))
            subprocess.check_call(cmd)

            cmd = ['cactus-align', self._job_store(binariesMode), seq_file_path, out_paf, out_hal, '--includeRoot', '--root', new_root,
                   '--binariesMode', binariesMode, '--logInfo', '--workDir', self.tempDir, '--configFile', mc_config_path]
            # todo: it'd be nice to have an interface for setting tag to something not latest or commit
            if binariesMode == 'docker':
                cmd += ['--latest']
            sys.stderr.write('Running {}\n'.format(' '.format(cmd)))
            subprocess.check_call(cmd)
        else:
            cmd = ['cactus', self._job_store(binariesMode), seq_file_path, out_hal,
                   '--binariesMode', binariesMode, '--logInfo', '--workDir', self.tempDir, '--configFile', mc_config_path]
            # todo: it'd be nice to have an interface for setting tag to something not latest or commit
            if binariesMode == 'docker':
                cmd += ['--latest']
            sys.stderr.write('Running {}\n'.format(' '.format(cmd)))
            subprocess.check_call(cmd)

        # update the tree
        cmd = ['halReplaceGenome', hal_path, new_root, '--bottomAlignmentFile', out_hal, '--topAlignmentFile', hal_path]
        sys.stderr.write('Running {}\n'.format(' '.format(cmd)))
        subprocess.check_call(cmd)

    def _update_evolver_add_to_branch(self, binariesMode, configFile = None):
        """ Quicka and dirty add to branch test, adds simGorilla as sister of mr """
        # todo: this is kind of a dumb convention, should refactor:
        hal_path = self._out_hal(binariesMode)
        assert os.path.isfile(hal_path)

        def genome_path(genome):
            return os.path.join(self.tempDir, genome + '.fa')

        # dump a bunch of fasta
        for genome in ['simCow_chr6', 'simDog_chr6', 'simHuman_chr6', 'Anc0', 'Anc1', 'Anc2', 'mr']:
            with open(genome_path(genome), 'w') as genome_file:
                subprocess.check_call(['hal2fasta', hal_path, genome], stdout=genome_file)

        # make the bottom seq_file
        bottom_seq_path = os.path.join(self.tempDir, 'bottom.txt')
        with open(bottom_seq_path, 'w') as bottom_seq_file:
            bottom_seq_file.write('((simHuman_chr6:0.144018,(mr:0.271974,simGorilla:0.2)AncGorilla:0.1)Anc1:0.020593,(simCow_chr6:0.18908,simDog_chr6:0.16303)Anc2:0.032898)Anc0;\n')
            bottom_seq_file.write('simGorilla	https://raw.githubusercontent.com/UCSantaCruzComputationalGenomicsLab/cactusTestData/master/evolver/primates/loci1/simGorilla.chr6\n')
            for genome in ['simCow_chr6', 'simDog_chr6', 'simHuman_chr6', 'Anc0', 'Anc1', 'Anc2', 'mr']:
                bottom_seq_file.write('{}\t{}\n'.format(genome, genome_path(genome)))

        # make the bottom hal
        bottom_hal_path = os.path.join(self.tempDir, 'bottom.hal')
        subprocess.check_call(['cactus', self._job_store(binariesMode), bottom_seq_path, bottom_hal_path, '--root', 'AncGorilla',
                               '--binariesMode', binariesMode, '--logInfo', '--workDir', self.tempDir])

        # dump the new ancestor
        with open(genome_path('AncGorilla'), 'w') as anc_file:
            subprocess.check_call(['hal2fasta', bottom_hal_path, 'AncGorilla'], stdout=anc_file)

        # make the top seq_ile
        top_seq_path = os.path.join(self.tempDir, 'top.txt')
        with open(top_seq_path, 'w') as top_seq_file:
            top_seq_file.write('((simHuman_chr6:0.144018,AncGorilla:0.1)Anc1:0.020593,(simCow_chr6:0.18908,simDog_chr6:0.16303)Anc2:0.032898)Anc0;\n')
            for genome in ['simCow_chr6', 'simDog_chr6', 'simHuman_chr6', 'AncGorilla', 'Anc0', 'Anc1', 'Anc2']:
                top_seq_file.write('{}\t{}\n'.format(genome, genome_path(genome)))

        # make the top hal
        top_hal_path = os.path.join(self.tempDir, 'top.hal')
        subprocess.check_call(['cactus', self._job_store(binariesMode), top_seq_path, top_hal_path, '--root', 'Anc1',
                               '--binariesMode', binariesMode, '--logInfo', '--workDir', self.tempDir])

        # update the hal
        subprocess.check_call(['halAddToBranch', hal_path, bottom_hal_path, top_hal_path, 'Anc1', 'AncGorilla', 'mr', 'simGorilla', '0.1', '0.2'])

    def _run_evolver_in_docker(self, seqFile = './examples/evolverMammals.txt'):

        # --maskMode red: only test that runs cactus inside the released image
        out_hal = self._out_hal('in_docker')
        cmd = ['docker', 'run', '--rm', '-v', '{}:{}'.format(os.path.dirname(out_hal), '/data'),
               '-v', '{}:{}'.format(os.getcwd(), '/workdir'), 
               '-u', '{}:{}'.format(os.getuid(), os.getgid()),
               'evolvertestdocker/cactus:latest',
               'cactus /data/js /workdir/{} /data/{} --maskMode red'.format(seqFile, os.path.basename(out_hal))]
        sys.stderr.write('Running {}\n'.format(' '.format(cmd)))
        subprocess.check_call(' '.join(cmd), shell=True)

    PRIMATES = ['simHuman', 'simChimp', 'simGorilla', 'simOrang']

    def _write_primates_seqfile(self, seq_file_path, genomes=None):
        """ create the primates seqfile at given path, optionally for a subset of the genomes """
        url = 'https://raw.githubusercontent.com/UCSantaCruzComputationalGenomicsLab/cactusTestData/master/evolver/primates/loci1/{}.chr6'
        with open(seq_file_path, 'w') as seq_file:
            for genome in genomes if genomes is not None else self.PRIMATES:
                seq_file.write('{}\t{}\n'.format(genome, url.format(genome)))

    def _write_seqfile_subset(self, in_path, out_path, genomes, tree=None):
        """ copy a seqfile keeping only the named genomes, in the order they appear in it, under the given
        newick tree if there is one (otherwise cactus makes a star tree) """
        keep = set(genomes)
        with open(in_path) as in_file, open(out_path, 'w') as out_file:
            if tree:
                out_file.write(tree + '\n')
            for line in in_file:
                toks = line.split()
                if toks and toks[0] in keep:
                    out_file.write('{}\t{}\n'.format(toks[0], toks[1]))

    def _write_pangenome_config(self, name, graphmap_attribs=None, graphmap_join_attribs=None, graphmap_split_attribs=None):
        """ write a copy of the default config with the given <graphmap> / <graphmap_join> /
        <graphmap_split> attribute overrides applied, and return its path """
        # use the same logic cactus does to get default config
        config_path = 'src/cactus/cactus_progressive_config.xml'
        xml_root = ET.parse(config_path).getroot()
        for elem_name, attribs in [("graphmap", graphmap_attribs), ("graphmap_join", graphmap_join_attribs),
                                   ("graphmap_split", graphmap_split_attribs)]:
            if attribs:
                xml_root.find(elem_name).attrib.update(attribs)
        out_path = os.path.join(self.tempDir, "config.{}.xml".format(name))
        with open(out_path, 'w') as config_file:
            xmlString = ET.tostring(xml_root, encoding='unicode')
            xmlString = minidom.parseString(xmlString).toprettyxml()
            config_file.write(xmlString)
        return out_path

    def _run_evolver_primates_star(self, binariesMode, configFile = None):
        """ Run cactus on the evolver primates with a star topology
        """
        seq_file_path = os.path.join(self.tempDir, 'primates.txt')
        self._write_primates_seqfile(seq_file_path)
        self._run_evolver(binariesMode, configFile=configFile, seqFile=seq_file_path)

    def _run_evolver_decomposed(self, binariesMode, name):
        """ Run the full evolver test, putting the jobstore and output in tempDir
        but instead of doing in in one shot like above, use cactus-prepare, cactus-blast
        and cactus-align to break it into different steps """

        out_dir = os.path.join(self.tempDir, 'output')
        out_seqfile = os.path.join(out_dir, 'evolverMammalsOut.txt')
        in_seqfile = './examples/evolverMammals.txt'
        cmd = ['cactus-prepare', in_seqfile, '--outDir', out_dir, '--outSeqFile', out_seqfile, '--outHal', self._out_hal(name),
               '--jobStore', self._job_store(name), '--maskMode', 'fastan', '--branchScale', '1.33']
        bm_flag = '--binariesMode {}'.format(binariesMode)
        if binariesMode == "docker":
            bm_flag += ' --latest'
        cmd += ['--cactusOptions', '\"{}\"'.format(bm_flag)]

        job_plan = popenCatch(' '.join(cmd))

        for line in job_plan.split('\n'):
            line = line.strip()
            if len(line) > 0 and not line.startswith('#'):
                # do Anc2 in binariesMode docker to broaden test coverage
                if 'Anc2' in line and line.startswith('cactus-'):
                    line = self._insert_options_before_redirect(line, ' --binariesMode docker --latest')
                # make sure lastz preprocessing is somewhere in CI
                if 'cactus-preprocess' in line:
                    line = self._insert_options_before_redirect(line, ' --maskMode lastz')
                sys.stderr.write('Running {}\n'.format(line))
                subprocess.check_call(line, shell=True)

    def _run_evolver_decomposed_wdl(self, name):
        """ Run the full evolver test, putting the jobstore and output in tempDir
        but instead of doing in in one shot, use cactus-prepare to make a wdl
        script and run that locally through cromwell """

        # hack to use docker to remove filetree in teardown, as cromwell
        # can leave root files hanging around there
        self.cromwell = True

        out_seqfile = os.path.join(self.tempDir, 'evolverMammalsOut.txt')
        in_seqfile = './examples/evolverMammals.txt'
        out_wdl = os.path.join(self.tempDir, 'prepared.wdl')
        cmd = ['cactus-prepare', in_seqfile, '--outHal', self._out_hal(name),
               '--jobStore', self._job_store(name), '--wdl',
               '--halAppendBatchSize', '2',
               '--dockerImage', 'evolvertestdocker/cactus:latest',
               '--preprocessCores', '2',
               '--blastCores', '4',
               '--alignCores', '4',
               '--branchScale', '1.67',
               '--remask']

        # specify an output directory
        cw_optionsfile = os.path.join(self.tempDir, 'options.json')
        cw_output = os.path.join(self.tempDir, 'cromwell-output')
        with open(cw_optionsfile, 'w') as cw_opts:
            cw_opts.write('{\n')
            cw_opts.write('    \"final_workflow_outputs_dir\": \"{}\",\n'.format(cw_output))
            cw_opts.write('    \"use_relative_output_paths\": true\n')
            cw_opts.write('}\n')

        # download cromwell
        subprocess.check_call(['wget', '-q', 'https://github.com/broadinstitute/cromwell/releases/download/49/cromwell-49.jar'],
                              cwd=self.tempDir)

        # run cactus-prepare and write the output to a wdl file
        popen(' '.join(cmd), out_wdl)

        # run the wdl script in cromwell
        subprocess.check_call(['java', '-jar', './cromwell-49.jar', 'run',
                               out_wdl, '-o', cw_optionsfile], cwd=self.tempDir)

        # fish the file out of cromwell
        shutil.copyfile(os.path.join(cw_output, os.path.basename(self._out_hal(name))), self._out_hal(name))

    def _run_evolver_decomposed_toil(self, name, binariesMode):
        """ Run the full evolver test, putting the jobstore and output in tempDir
        but instead of doing with "cactus", use "cactus-prepare-toil" to run
        the toil-in-toil workflow """

        out_dir = os.path.join(self.tempDir, 'output')
        in_seqfile = './examples/evolverMammals.txt'
        cmd = ['cactus-prepare-toil', self._job_store(name), in_seqfile, '--outDir', out_dir, '--outHal', self._out_hal(name),
               "--defaultMemory", "16G", "--defaultDisk", "20G", "--alignCores", "4"]
        subprocess.check_call(cmd)

    def _run_evolver_decomposed_script(self, name, binariesMode):
        """ Run the full evolver test, putting the jobstore and output in tempDir
        but instead of doing in in one shot like above, use cactus-prepare to make a bash script """

        out_dir = os.path.join(self.tempDir, 'output')
        out_seqfile = os.path.join(out_dir, 'evolverMammalsOut.txt')
        in_seqfile = './examples/evolverMammals.txt'
        # --noValidate here (cactus-prepare turns --validate on for its cactus-align
        # commands by default) so that the recipe without it stays under test
        cmd = ['cactus-prepare', in_seqfile, '--outDir', out_dir, '--outSeqFile', out_seqfile, '--outHal', self._out_hal(name),
               '--jobStore', self._job_store(name), '--alignCores', '2', '--halAppendBatchSize', '2', '--script',
               '--noValidate']
        bm_flag = '--binariesMode {}'.format(binariesMode)
        if binariesMode == "docker":
            bm_flag += ' --latest'
        cmd += ['--cactusOptions', bm_flag]

        script_file = os.path.join(self.tempDir, 'prepare-script.sh')        
        with open(script_file, 'w') as script:
            subprocess.check_call(cmd, stdout=script)
        subprocess.check_call(['chmod', '+x', script_file])
        subprocess.check_call(['bash', '-c', script_file])        

    def _run_evolver_decomposed_no_outgroup(self, binariesMode):
        """ Run just the mouse-rat alignment.  Inspired by issues arising here
        https://github.com/ComparativeGenomicsToolkit/cactus/pull/216
        https://github.com/ComparativeGenomicsToolkit/cactus/pull/217 """

        out_dir = os.path.join(self.tempDir, 'output')
        out_seqfile = os.path.join(out_dir, 'evolverMammalsOut.txt')
        in_seqfile = os.path.join(self.tempDir, 'evolverMammalsIn.txt')
        with open(in_seqfile, 'w') as inseq:
            inseq.write('(simMouse_chr6:0.084509,simRat_chr6:0.091589);\n')
            inseq.write('simMouse_chr6  https://raw.githubusercontent.com/UCSantaCruzComputationalGenomicsLab/cactusTestData/master/evolver/mammals/loci1/simMouse.chr6\n')
            inseq.write('simRat_chr6 https://raw.githubusercontent.com/UCSantaCruzComputationalGenomicsLab/cactusTestData/master/evolver/mammals/loci1/simRat.chr6\n')

        cmd = ['cactus-prepare', in_seqfile, '--outDir', out_dir, '--outSeqFile', out_seqfile, '--outHal', self._out_hal(binariesMode),
               '--jobStore', self._job_store(binariesMode)]
        job_plan = popenCatch(' '.join(cmd))
        for line in job_plan.split('\n'):
            line = line.strip()
            if len(line) > 0 and not line.startswith('#'):
                # todo interface in prepare
                if line.startswith('cactus-'):
                    options = ' --binariesMode {}'.format(binariesMode)
                    if binariesMode == 'docker':
                        options += ' --latest'
                    line = self._insert_options_before_redirect(line, options)
                if line.startswith('cactus-align'):
                    #Remove all the id prefixes to pretend the cigars came not cactus-blast
                    subprocess.check_call('sed -i -e \'s/id=[0,1]|//g\' {}/Anc0.paf*'.format(out_dir), shell=True)
                sys.stderr.write('Running {}'.format(line))
                subprocess.check_call(line, shell=True)

    def _run_evolver_primates_refmap(self, binariesMode):
        """ primates star test but using refmap pangenome pipeline
        """
        # borrow seqfile from other primates test
        # todo: make a seqfile and add it to the repo
        seq_file_path = os.path.join(self.tempDir, 'primates.txt')
        self._write_primates_seqfile(seq_file_path)

        # the shipped default config
        mc_config_path = 'src/cactus/cactus_progressive_config.xml'

        # do the mapping
        cigar_path = os.path.join(self.tempDir, 'aln.paf')
        cactus_opts = ['--binariesMode', binariesMode, '--logInfo', '--workDir', self.tempDir, '--configFile', mc_config_path]
        # todo: it'd be nice to have an interface for setting tag to something not latest or commit
        if binariesMode == 'docker':
            cactus_opts += ['--latest']

        subprocess.check_call(['cactus-refmap', self._job_store(binariesMode), seq_file_path, "simHuman", cigar_path] + cactus_opts)

        # do the alignment
        subprocess.check_call(['cactus-align', self._job_store(binariesMode), seq_file_path, cigar_path, self._out_hal(binariesMode),
                               '--pangenome', '--maxLen', '20000'] + cactus_opts)


    def _run_evolver_primates_pangenome(self, binariesMode, mgSplit = False, resume = False, train = True):
        """ run the primates start in using high-level cactus-pangenome interface.

        with resume, a graph of every genome in the seqfile is built with the step-by-step tools
        first and handed in with its mappings (--inGFA/--inGAF), so there is nothing to construct and
        nothing to map and the run picks up at cactus-graphmap-split.  it constructs nothing and so
        zips nothing, and keeps the zip (zipAlleles, on by default) on.

        train=False switches off <graphmap lastTrain> (on by default), for the default scoring
        rather than a model trained from the input.

        with mgSplit, each chromosome's graph is built against the whole reference and cut back to the
        chromosome by the separation pass (the default, <graphmap_split wholeGenomeRef>), and zipped
        before that pass """
        # borrow seqfile from other primates test
        # todo: make a seqfile and add it to the repo
        seq_file_path = os.path.join(self.tempDir, 'primates.txt')
        self._write_primates_seqfile(seq_file_path)

        cactus_opts = ['--binariesMode', binariesMode, '--logInfo', '--workDir', self.tempDir]
        # todo: it'd be nice to have an interface for setting tag to something not latest or commit
        if binariesMode == 'docker':
            cactus_opts += ['--latest']
            # tack on a vcfwave test for docker binaries
            cactus_opts += ['--vcf', '--vcfReference', 'simChimp', '--clip', '1000', '--vcfwave']

        # force cactus to use minigraph chunking, and vcfwave chunking
        graphmap_attribs = {"minigraphConstructBatchSize": "2"}
        if not train:
            graphmap_attribs["lastTrain"] = "0"
        mc_config_path = self._write_pangenome_config('mc',
                                                      graphmap_attribs=graphmap_attribs,
                                                      graphmap_join_attribs={"vcfwaveChunkLines": "1000"})
        cactus_opts += ['--configFile', mc_config_path]
            
        out_dir = os.path.dirname(self._out_hal(binariesMode))
        out_name = os.path.splitext(os.path.basename(self._out_hal(binariesMode)))[0]
        cactus_pangenome_cmd = ['cactus-pangenome', self._job_store(binariesMode), seq_file_path, '--reference', 'simHuman', 'simChimp',
                                '--outDir', out_dir, '--outName', out_name, '--odgi', '--chrom-og', '--viz', '--draw', '--haplo']
        if resume:
            # a graph of every genome in the seqfile: nothing to construct, nothing to map
            base = self._build_primates_base_graph(binariesMode, mc_config_path, self.PRIMATES)
            cactus_pangenome_cmd += ['--inGFA', base['gfa'], '--inGAF', base['gaf']]
        else:
            # collapse self-alignments are not derived from the GAF, so they cannot be reused
            cactus_pangenome_cmd += ['--collapse']
        if mgSplit:
            cactus_pangenome_cmd += ['--mgSplit']
        else:
            cactus_pangenome_cmd += ['--noSplit']

        subprocess.check_call(cactus_pangenome_cmd + cactus_opts)
        # cactus-pangenome tacks on the .full to the output name
        subprocess.check_call(['mv', os.path.join(out_dir, out_name + '.full.hal'), os.path.join(out_dir, out_name + '.hal')])

        # make sure it made output
        if binariesMode == 'docker':
            wave_vcf_bytes = os.path.getsize(os.path.join(out_dir, out_name + '.simChimp.wave.vcf.gz'))
            self.assertGreaterEqual(wave_vcf_bytes, 300000)

        if resume:
            # resuming hands the same graph straight back, which holds every genome
            self.assertEqual(self._gfa_genomes(os.path.join(out_dir, out_name + '.sv.gfa.gz')), set(self.PRIMATES))
            # resuming must not rebuild the graph: what comes out is what went in
            self.assertEqual(self._gfa_text(os.path.join(out_dir, out_name + '.sv.gfa.gz')),
                             self._gfa_text(base['gfa']))
            # with the zip on, which zipped the base graph as it was built, and not the resume
            self.assertTrue(os.path.exists(base['gfa'].replace('.sv.gfa.gz', '.sv.unzipped.gfa.gz')),
                            'the base graph was not zipped')
            self.assertFalse(os.path.exists(os.path.join(out_dir, out_name + '.sv.unzipped.gfa.gz')),
                             'resuming constructs nothing, but zipped something')

        if mgSplit:
            # the whole-genome first pass is reference-only, and cactus-graphmap-join later writes
            # the merged per-chromosome graph to <outName>.sv.gfa.gz.  Both have to survive under
            # names that say which is which, or the first pass's mappings are left beside a graph
            # they do not describe -- which is exactly what breaks --inGAF
            refonly_gfa = os.path.join(out_dir, out_name + '.refonly.sv.gfa.gz')
            self.assertTrue(os.path.exists(refonly_gfa), 'no {} from the --mgSplit first pass'.format(refonly_gfa))
            self.assertEqual(self._gfa_genomes(refonly_gfa), {'simHuman', 'simChimp'})
            self.assertEqual(self._gfa_genomes(os.path.join(out_dir, out_name + '.sv.gfa.gz')), set(self.PRIMATES))
            # the first pass's other artifacts travel with it rather than sitting under the plain name
            for ext in ['.paf', '.gaf.gz', '.sv.gfa.fa.gz']:
                self.assertTrue(os.path.exists(os.path.join(out_dir, out_name + '.refonly' + ext)),
                                'first-pass {} not published under the .refonly prefix'.format(ext))
            # the first pass bins by k-mers what it can (<graphmap_split kmerBinning>, on by default), and
            # logs those decisions with rgfa-split's
            with open(os.path.join(out_dir, 'chrom-subproblems', 'minigraph.split.log')) as split_log:
                self.assertTrue(any(' by k-mers: ' in line for line in split_log),
                                'the --mgSplit first pass binned nothing by k-mers')
            # the second pass built each chromosome's graph on the whole reference, zipped it and
            # cut it back to the chromosome in the separation pass
            self._check_pruned_chrom_minigraphs(out_dir)
            self._check_chrom_zip_output(out_dir)

    def _build_primates_base_graph(self, binariesMode, config_path, genomes):
        """ build the graph and mappings for a subset of the primates with the step-by-step tools,
        for a later run to extend.  returns the gfa/gaf paths """
        work_dir = os.path.join(self.tempDir, 'extend-base')
        os.makedirs(work_dir, exist_ok=True)
        seqfile = os.path.join(work_dir, 'primates.txt')
        self._write_primates_seqfile(seqfile, genomes)
        base = {'gfa': os.path.join(work_dir, 'base.sv.gfa.gz'),
                'gaf': os.path.join(work_dir, 'base.gaf.gz'),
                'paf': os.path.join(work_dir, 'base.paf'),
                'fa': os.path.join(work_dir, 'base.sv.gfa.fa.gz')}
        cactus_opts = ['--binariesMode', binariesMode, '--logInfo', '--workDir', self.tempDir,
                       '--configFile', config_path]
        subprocess.check_call(['cactus-minigraph', os.path.join(self.tempDir, 'js-extend-base-mg'), seqfile, base['gfa'],
                               '--reference', 'simHuman', 'simChimp'] + cactus_opts)
        subprocess.check_call(['cactus-graphmap', os.path.join(self.tempDir, 'js-extend-base-gm'), seqfile, base['gfa'],
                               base['paf'], '--outputFasta', base['fa'],
                               '--reference', 'simHuman', 'simChimp'] + cactus_opts)
        return base

    def _gfa_text(self, gfa_path):
        """ the decompressed contents of a (bgzipped) GFA.  compared instead of the file itself
        because bgzip block boundaries depend on the thread count, so two byte-identical graphs
        can have different .gz bytes """
        self.assertTrue(os.path.exists(gfa_path), '{} not found'.format(gfa_path))
        return subprocess.check_output('gzip -dc {}'.format(gfa_path), shell=True)

    def _gfa_genomes(self, gfa_path):
        """ the set of genomes an rGFA's SN tags name """
        genomes = set()
        for line in self._gfa_text(gfa_path).decode().split('\n'):
            if line.startswith('S'):
                for tok in line.split('\t')[4:]:
                    if tok.startswith('SN:Z:'):
                        genomes.add(tok[5:].split('#')[0])
                        break
        return genomes

    def _run_primates_extend_steps(self, binariesMode, seqfile_genomes, extend_genomes, config_path, out_prefix):
        """ cactus-minigraph + cactus-graphmap on seqfile_genomes, then the same two commands again
        on extend_genomes with --inGFA/--inGAF pointed at the first run's output.

        returns (base outputs, extended outputs) as dicts of gfa/paf/gaf paths.  only the two
        stages that --inGFA/--inGAF touch are run: split/align/join are unchanged by them
        and are covered by the end-to-end test below """
        cactus_opts = ['--binariesMode', binariesMode, '--logInfo', '--workDir', self.tempDir,
                       '--configFile', config_path]

        def run_stage(tag, genomes, extend_from):
            out = {}
            work_dir = os.path.join(self.tempDir, '{}-{}'.format(out_prefix, tag))
            os.makedirs(work_dir, exist_ok=True)
            # cactus-graphmap edits the seqfile it is given in place (to add _MINIGRAPH_), so each
            # stage gets its own copy
            seqfile = os.path.join(work_dir, 'primates.txt')
            self._write_primates_seqfile(seqfile, genomes)
            out['gfa'] = os.path.join(work_dir, 'pg.sv.gfa.gz')
            out['paf'] = os.path.join(work_dir, 'pg.paf')
            out['gaf'] = os.path.join(work_dir, 'pg.gaf.gz')
            out['fa'] = os.path.join(work_dir, 'pg.sv.gfa.fa.gz')

            mg_cmd = ['cactus-minigraph', os.path.join(self.tempDir, 'js-{}-{}-mg'.format(out_prefix, tag)),
                      seqfile, out['gfa'], '--reference', 'simChimp']
            gm_cmd = ['cactus-graphmap', os.path.join(self.tempDir, 'js-{}-{}-gm'.format(out_prefix, tag)),
                      seqfile, out['gfa'], out['paf'], '--outputFasta', out['fa'], '--reference', 'simChimp']
            if extend_from:
                mg_cmd += ['--inGFA', extend_from['gfa']]
                gm_cmd += ['--inGAF', extend_from['gaf']]
            subprocess.check_call(mg_cmd + cactus_opts)
            subprocess.check_call(gm_cmd + cactus_opts)
            return out

        base = run_stage('base', seqfile_genomes, None)
        extended = run_stage('ext', extend_genomes, base)
        extended['cactus_opts'] = cactus_opts
        extended['genomes'] = extend_genomes
        return base, extended

    def _remap_onto_extended(self, extended, out_prefix):
        """ re-run cactus-graphmap on an extended graph with --remap, which maps every genome
        instead of reusing any.  returns the PAF path """
        work_dir = os.path.join(self.tempDir, '{}-remap'.format(out_prefix))
        os.makedirs(work_dir, exist_ok=True)
        seqfile = os.path.join(work_dir, 'primates.txt')
        self._write_primates_seqfile(seqfile, extended['genomes'])
        paf = os.path.join(work_dir, 'pg.paf')
        subprocess.check_call(['cactus-graphmap', os.path.join(self.tempDir, 'js-{}-remap'.format(out_prefix)),
                               seqfile, extended['gfa'], paf,
                               '--outputFasta', os.path.join(work_dir, 'pg.sv.gfa.fa.gz'),
                               '--reference', 'simChimp', '--inGAF', extended['gaf'], '--remap']
                              + extended['cactus_opts'])
        return paf

    def _run_evolver_primates_step_by_step_mgsplit(self, binariesMode, train=False):
        """ primates star test but using graphmap pangenome pipeline with chromosome splitting
        (there are no chromosomes to split, but it still bangs most of the interface)
        """
        # borrow seqfile from other primates test
        # todo: make a seqfile and add it to the repo
        seq_file_path = os.path.join(self.tempDir, 'primates.txt')
        self._write_primates_seqfile(seq_file_path)

        cactus_opts = ['--binariesMode', binariesMode, '--logInfo', '--workDir', self.tempDir]
        mg_path = os.path.join(self.tempDir, 'ep.sv.gfa.gz')
        subprocess.check_call(['cactus-minigraph', self._job_store(binariesMode), seq_file_path, mg_path, '--refOnly',
                               '--reference', 'simChimp'] + cactus_opts)

        paf_path = os.path.join(self.tempDir, 'ep.paf')
        fa_path = os.path.join(self.tempDir, 'ep.gfa.fa.gz')
        subprocess.check_call(['cactus-graphmap', self._job_store(binariesMode), seq_file_path, mg_path, paf_path, 
                               '--reference', 'simChimp', '--outputFasta', fa_path] + cactus_opts)

        split_path = os.path.join(self.tempDir, 'chrom-subproblems')
        chromfile_path = os.path.join(split_path, 'chromfile.txt')
        subprocess.check_call(['cactus-graphmap-split', self._job_store(binariesMode), seq_file_path, mg_path, paf_path, 
                               '--reference', 'simChimp', '--outDir', split_path] + cactus_opts)

        batch_mg_path = os.path.join(self.tempDir, 'chrom-minigraph')
        train_opts = []
        if not train:
            # training is on by default, so the untrained variant switches it off in the config
            no_train_config_path = os.path.join(self.tempDir, 'config.notrain.xml')
            xml_root = ET.parse('src/cactus/cactus_progressive_config.xml').getroot()
            xml_root.find('graphmap').attrib['lastTrain'] = '0'
            ET.ElementTree(xml_root).write(no_train_config_path)
            train_opts = ['--configFile', no_train_config_path]
        subprocess.check_call(['cactus-minigraph', self._job_store(binariesMode), chromfile_path, batch_mg_path,  
                               '--reference', 'simChimp', '--batch'] + cactus_opts + train_opts)

        batch_gm_path = os.path.join(self.tempDir, 'chrom-graphmap')
        chromfile_path = os.path.join(batch_mg_path, 'chromfile.mg.txt')        
        subprocess.check_call(['cactus-graphmap', self._job_store(binariesMode), chromfile_path, batch_gm_path,  
                               '--reference', 'simChimp', '--batch'] + cactus_opts)
        # the split's seqfiles have no tree, and adding the minigraph assembly must not write one in, or
        # cactus-align would keep its branch lengths rather than give the pangenome default
        with open(os.path.join(batch_gm_path, 'chromfile.gm.txt')) as gm_chromfile:
            for line in gm_chromfile:
                if line.strip():
                    with open(line.split('\t')[1]) as gm_seqfile:
                        self.assertFalse(gm_seqfile.readline().startswith('('), line.split('\t')[1])

        batch_align_path = os.path.join(self.tempDir, 'chrom-alignments')
        train_opts = ['--scoresFromChromfile'] if train else []
        chromfile_path = os.path.join(batch_gm_path, 'chromfile.gm.txt')        
        subprocess.check_call(['cactus-align', self._job_store(binariesMode), chromfile_path, batch_align_path,  
                               '--reference', 'simChimp', '--batch', '--pangenome', '--outVG'] + cactus_opts + train_opts)

        out_dir = os.path.dirname(self._out_hal(binariesMode))
        out_name = os.path.splitext(os.path.basename(self._out_hal(binariesMode)))[0]
        wave_opts = ['--vcfwave'] if binariesMode == 'docker' else []
        subprocess.check_call(['cactus-graphmap-join', self._job_store(binariesMode),
                               '--vg', os.path.join(batch_align_path, 'simChimp.chr6.raw.vg'),
                               '--hal', os.path.join(batch_align_path, 'simChimp.chr6.hal'),
                               '--sv-gfa', os.path.join(batch_mg_path, 'simChimp.chr6.sv.gfa.gz'),
                               '--gbz', '--reference', 'simChimp', '--vcf', 
                               '--outDir', out_dir, '--outName', out_name] + cactus_opts + wave_opts)

        # cactus-pangenome tacks on the .full to the output name
        subprocess.check_call(['mv', os.path.join(out_dir, out_name + '.full.hal'), os.path.join(out_dir, out_name + '.hal')])

        # make sure it made output
        if binariesMode == 'docker':
            wave_vcf_bytes = os.path.getsize(os.path.join(out_dir, out_name + '.wave.vcf.gz'))
            self.assertGreaterEqual(wave_vcf_bytes, 300000)

            
    def _run_yeast_pangenome_step_by_step(self, binariesMode):
        """ yeast pangenome chromosome by chromosome pipeline
        """

        # make a config that replaces stuff like SC4.chrI with id=SC4|chrI
        # also run dna brnn with softmasking
        orig_seq_file_path = './examples/yeastPangenome.txt'
        seq_file_path = os.path.join(self.tempDir, 'pp', os.path.basename(orig_seq_file_path))
        subprocess.check_call(['cactus-prepare',  orig_seq_file_path, '--outDir', os.path.join(self.tempDir, 'pp'), '--seqFileOnly'])
        cactus_opts = ['--binariesMode', binariesMode, '--logInfo', '--workDir', self.tempDir, '--maxCores', '4']
        subprocess.check_call(['cactus-preprocess', self._job_store(binariesMode),
                               orig_seq_file_path, seq_file_path, '--pangenome'] + cactus_opts, shell=False)

        # fish out the event names
        events = []
        with open(seq_file_path, 'r') as seq_file:
            for line in seq_file:
                toks = line.strip().split()
                if len(toks) == 2:
                    events.append(toks[0])

        # build the minigraph
        mg_path = os.path.join(self.tempDir, 'yeast.sv.gfa.gz')
        mg_cmd = ['cactus-minigraph', self._job_store(binariesMode), seq_file_path, mg_path, '--reference', 'S288C'] + cactus_opts
        subprocess.check_call(mg_cmd)
        self._validate_sv_gfa(mg_path)

        # run graphmap in base mode
        paf_path = os.path.join(self.tempDir, 'yeast.paf')
        fa_path = os.path.join(self.tempDir, 'yeast.sv.gfa.fa')
        # with the exact GAF overlap filter turned off (<graphmap GAFOverlapFilterExact="0">), for the
        # stock gaffilter rule, whole-record deletion.  the tests run through cactus-pangenome keep
        # the default, exact filter.  the target-space filter (<graphmap PAFOneToOneFilter>), the
        # divergent-stretch filter (<graphmap PAFDivergentStretchFilter>) and the re-homing of what it cuts
        # (<graphmap PAFDivergentStretchRehome>) stay on, as they are by default
        stock_filter_config_path = self._write_pangenome_config('stockfilter', graphmap_attribs={'GAFOverlapFilterExact': '0'})
        subprocess.check_call(['cactus-graphmap', self._job_store(binariesMode), seq_file_path, mg_path, paf_path,
                               '--outputFasta', fa_path, '--delFilter', '2000000', '--configFile', stock_filter_config_path,
                               '--logFile', self._yeast_log_path()] + cactus_opts + ['--mapCores', '1'])

        # split into chromosomes
        chroms = ['chrI', 'chrII', 'chrIII', 'chrIV', 'chrV', 'chrVI', 'chrVII', 'chrVIII', 'chrIX', 'chrX', 'chrXI', 'chrXIV', 'chrXV']
        gm_out_dir = os.path.join(self.tempDir, 'chroms')
        subprocess.check_call(['cactus-graphmap-split', self._job_store(binariesMode), seq_file_path, mg_path, paf_path,
                               '--refContigs'] + chroms + ['--minIdentity', '0.55'] +
                              ['--reference', 'S288C', '--maskFilter', '20000', '--otherContig', 'chrOther', '--outDir', gm_out_dir] + cactus_opts)

        # create the vg graph for each chromosome
        chromfile_path = os.path.join(gm_out_dir, 'chromfile.txt')
        ba_path = os.path.join(self.tempDir, 'batch')
        os.makedirs(ba_path, exist_ok=True)
        config_path = os.path.join(self.tempDir, 'config.xml')
        shutil.copyfile('src/cactus/cactus_progressive_config.xml', config_path)
        subprocess.check_call(['cactus-align', self._job_store(binariesMode), chromfile_path, ba_path, '--batch', '--pangenome', '--outVG',
                               '--outVG', '--barMaskFilter', '20000', '--reference', 'S288C', '--binariesMode', binariesMode, '--consCores', '2'])

        # cactus-align --batch tags its raw hal2vg output <chrom>.raw.vg; graphmap-join strips
        # the tag back off when it names its own outputs
        vg_files = [os.path.join(ba_path, c) + '.raw.vg' for c in chroms]
        hal_files = [os.path.join(ba_path, c) + '.hal' for c in chroms]

        # join up the graphs and index for giraffe
        join_path = os.path.join(self.tempDir, 'join')
        # UWOPS034614 is a second reference here but was not one when the graphs above were built,
        # so its paths are haplotype-sense.  that is the case cactus-graphmap-join has to handle on
        # its own, and it is not covered by the tests that pass both references to cactus-pangenome.
        # it is also absent from several chromosomes, which exercises the skip-and-warn path
        subprocess.check_call(['cactus-graphmap-join', self._job_store(binariesMode), '--outDir', join_path, '--outName', 'yeast',
                               '--reference', 'S288C', 'UWOPS034614', '--vcfReference', 'S288C', 'UWOPS034614',
                               '--vg'] +  vg_files + ['--hal'] + hal_files +
                               ['--xg', '--vcf', '--giraffe', 'clip', 'filter', '--lrGiraffe'] + cactus_opts + ['--indexCores', '4'])

    def _run_yeast_pangenome(self, binariesMode, mgSplit=False, wholeGenomeRef=True, collapse=False, gref=None,
                             vcfL=None, extend=None, zipAlleles=True, zipWalks=None,
                             pgrealign=False):
        """ yeast pangenome chromosome by chromosome pipeline, as run through a single invocations.

        extend, if given, is the list of genomes to build a graph out of first, with the
        step-by-step tools, for the run below to extend with --inGFA.  unlike the primates
        tests this exercises the translated PAF through cactus-graphmap-split, which is the one
        downstream stage that reads it before cactus-align

        zipAlleles (the rgfa-zip postprocessor, <graphmap zipAlleles>, on by default; zipWalks picks
        its walk source) and wholeGenomeRef (<graphmap_split wholeGenomeRef>, which with mgSplit
        builds each chromosome's graph on the whole reference, on by default) are config attributes,
        so a config is only written when one of them is asked to differ from the default.  note
        that zipAlleles is a different feature from collapse (--collapse, which incorporates
        minimap2 self-alignments).
        """

        orig_seq_file_path = './examples/yeastPangenome.txt'

        join_path = os.path.join(self.tempDir, 'join')

        cactus_opts = ['--binariesMode', binariesMode, '--logInfo', '--workDir', self.tempDir, '--maxCores', '4']

        chroms = ['chrI', 'chrII', 'chrIII', 'chrIV', 'chrV', 'chrVI', 'chrVII', 'chrVIII', 'chrIX', 'chrX', 'chrXI', 'chrXIV', 'chrXV']
        cactus_pangenome_cmd = ['cactus-pangenome', self._job_store(binariesMode), orig_seq_file_path, '--outDir', join_path, '--outName', 'yeast',
                                '--refContigs'] + chroms + ['--reference', 'S288C', 'DBVPG6044', '--vcf', '--vcfReference','DBVPG6044', 'S288C',
                                                            '--giraffe', 'clip', 'filter', '--lrGiraffe', '--chrom-vg', 'clip', 'filter',
                                                            '--viz', '--chrom-og', 'clip', 'full', '--odgi', '--haplo', 'clip',
                                                            '--xg', '--unchopped-gfa', '--indexCores', '4', '--consCores', '2',
                                                            '--snarlStats']
        if mgSplit:
            cactus_pangenome_cmd += ['--mgSplit']
        if pgrealign:
            cactus_pangenome_cmd += ['--pgrealign']
        # there is no command-line flag for these
        graphmap_attribs = {}
        if not zipAlleles:
            graphmap_attribs['zipAlleles'] = '0'
        if zipWalks:
            graphmap_attribs['zipWalks'] = zipWalks
        graphmap_split_attribs = {} if wholeGenomeRef else {'wholeGenomeRef': '0'}
        config_path = None
        if graphmap_attribs or graphmap_split_attribs:
            config_path = self._write_pangenome_config('rewrite', graphmap_attribs=graphmap_attribs,
                                                       graphmap_split_attribs=graphmap_split_attribs)
            cactus_pangenome_cmd += ['--configFile', config_path]
        # the leader's log, where _check_zip_log reads the zip's summary lines
        cactus_pangenome_cmd += ['--logFile', self._yeast_log_path()]
        if collapse:
            cactus_pangenome_cmd += ['--collapse']
        if gref:
            # gref=True is a bare --gref, which computes the paths on the full graph
            cactus_pangenome_cmd += ['--gref'] + ([gref] if isinstance(gref, str) else [])
            # the full graph's gbz, which the other graphs' gref paths are checked against.  asking for
            # any gbz turns off the default --gfa clip, which the checks read, so it is asked for too
            cactus_pangenome_cmd += ['--gbz', 'full', 'clip', 'filter', '--gfa', 'clip']
        if vcfL is not None:
            cactus_pangenome_cmd += ['--vcfL', str(vcfL)]
        if extend:
            # the base graph is built with the same config as the run that extends it
            base = self._build_yeast_base_graph(binariesMode, orig_seq_file_path, extend, config_path=config_path)
            cactus_pangenome_cmd += ['--inGFA', base['gfa'], '--inGAF', base['gaf']]
        subprocess.check_call(cactus_pangenome_cmd + cactus_opts)

        #compatibility with older test
        subprocess.check_call(['mkdir', '-p', os.path.join(self.tempDir, 'chroms')])
        subprocess.check_call(['mv', os.path.join(join_path, 'chrom-subproblems', 'contig_sizes.tsv'), os.path.join(self.tempDir, 'chroms')])

    def _build_yeast_base_graph(self, binariesMode, seqfile_path, genomes, config_path=None):
        """ build the graph and mappings for a subset of the yeast strains with the step-by-step
        tools, for the run above to extend.  returns the gfa/gaf paths """
        work_dir = os.path.join(self.tempDir, 'extend-base')
        os.makedirs(work_dir, exist_ok=True)
        seqfile = os.path.join(work_dir, 'yeast.txt')
        self._write_seqfile_subset(seqfile_path, seqfile, genomes)
        base = {'gfa': os.path.join(work_dir, 'base.sv.gfa.gz'),
                'gaf': os.path.join(work_dir, 'base.gaf.gz'),
                'paf': os.path.join(work_dir, 'base.paf'),
                'fa': os.path.join(work_dir, 'base.sv.gfa.fa.gz')}
        cactus_opts = ['--binariesMode', binariesMode, '--logInfo', '--workDir', self.tempDir, '--maxCores', '4']
        if config_path:
            cactus_opts += ['--configFile', config_path]
        subprocess.check_call(['cactus-minigraph', os.path.join(self.tempDir, 'js-yeast-base-mg'), seqfile, base['gfa'],
                               '--reference', 'S288C', 'DBVPG6044'] + cactus_opts)
        subprocess.check_call(['cactus-graphmap', os.path.join(self.tempDir, 'js-yeast-base-gm'), seqfile, base['gfa'],
                               base['paf'], '--outputFasta', base['fa'],
                               '--reference', 'S288C', 'DBVPG6044'] + cactus_opts)
        return base

    def _validate_sv_gfa(self, gfa_path):
        """ run `gzip -dc <gfa_path> | vg validate -` and assert it passes.
        catches things like missing edges in the merged minigraph SV GFA.
        """
        self.assertTrue(os.path.exists(gfa_path), 'sv.gfa.gz not found at {}'.format(gfa_path))
        proc = subprocess.run('gzip -dc {} | vg validate -'.format(gfa_path),
                              shell=True, capture_output=True)
        self.assertEqual(proc.returncode, 0,
                         'vg validate failed for {}\nstderr:\n{}'.format(gfa_path, proc.stderr.decode()))

    def _check_exclusion_report(self, join_path, events, expect_report=True):
        """ every input base that is not in a given graph must be accounted for, exactly once, with
        a cause attached.

        expect_report is False for the step-by-step pipeline, whose cactus-graphmap-join runs
        standalone without --inputContigSizes: with no record of the input contig lengths it
        correctly writes no clipping report, only the baseline-free outputs (graph stats, refgaps).
        That case is asserted positively below rather than skipped.

        the headline assertion is closure: for every genome, the bases present in the clipped graph
        plus the bases in that genome's BED must add up to the input length, to the base.  that is
        what makes this a regression test rather than a smoke test -- any double-counting,
        coordinate slip or dropped class breaks it.

        absolute bp depend on --refContigs, so only invariants are asserted here; the pinned numbers
        live in the offline fixture test in pangenome_exclusionsTest.py """
        import gzip
        import tarfile

        stats_dir = os.path.join(join_path, 'yeast.stats')
        self.assertTrue(os.path.isdir(stats_dir), 'no yeast.stats directory')

        # clip-vg -I says on stderr how many one-sided inversions it found and severed; the join
        # parses that line into inversion-stats.tsv.  The default config turns -I on, so every row
        # must carry numbers: NA there means the line was not printed or not parsed
        inversion_stats = os.path.join(stats_dir, 'inversion-stats.tsv')
        self.assertTrue(os.path.isfile(inversion_stats), 'no inversion-stats.tsv in {}'.format(stats_dir))
        with open(inversion_stats) as inversion_file:
            rows = [line.rstrip('\n').split('\t') for line in inversion_file]
        self.assertEqual(rows[0], ['#ref_chrom', 'severed', 'found', 'message'])
        self.assertTrue(len(rows) > 1, 'inversion-stats.tsv has no chromosome rows')
        for row in rows[1:]:
            self.assertEqual(len(row), 4, row)
            for col in row[1:3]:
                self.assertTrue(col.isdigit(), 'clip-vg -I summary not recorded: {}'.format(row))

        if not expect_report:
            # standalone cactus-graphmap-join with no --inputContigSizes: no clipping report, but
            # the outputs that do not need the input contig lengths must still be there
            self.assertFalse(os.path.isfile(os.path.join(stats_dir, 'clipped-by-genome.tsv')),
                             'a clipping report was written without --inputContigSizes')
            self.assertFalse(os.path.exists(os.path.join(join_path, 'yeast.WARNING')))
            self.assertTrue(os.path.isfile(os.path.join(stats_dir, 'graph-stats.tsv')))
            self.assertTrue(os.path.isfile(os.path.join(stats_dir, 'refgaps.bed.gz')))
            return

        def merged_bp(intervals):
            """ deliberately a second implementation, so this test does not verify the module with
            the module's own interval arithmetic """
            total, cur_start, cur_end = 0, None, None
            for start, end in sorted(intervals):
                if cur_end is not None and start <= cur_end:
                    cur_end = max(cur_end, end)
                else:
                    if cur_end is not None:
                        total += cur_end - cur_start
                    cur_start, cur_end = start, end
            return total + (cur_end - cur_start if cur_end is not None else 0)

        def read_archive(tag):
            """ {genome: [(contig, start, end, reason), ...]} out of one clipped archive """
            path = os.path.join(stats_dir, 'clipped{}.beds.tar.gz'.format(tag))
            self.assertTrue(os.path.isfile(path), '{} not found'.format(path))
            out = {}
            with tarfile.open(path, 'r:gz') as tar:
                for member in tar.getmembers():
                    if not member.isfile():
                        continue
                    self.assertTrue(member.name.startswith('clipped{}.beds/'.format(tag)),
                                    'unexpected archive member {}'.format(member.name))
                    event = os.path.basename(member.name)[:-len('.bed')]
                    rows = []
                    for line in tar.extractfile(member).read().decode().splitlines():
                        contig, start, end, reason = line.split('\t')
                        rows.append((contig, int(start), int(end), reason))
                    out[event] = rows
            return out

        def read_table(name):
            """ header names -> list of row dicts, for a plain or gzipped stats table """
            path = os.path.join(stats_dir, name)
            self.assertTrue(os.path.isfile(path), '{} not found'.format(path))
            opener = gzip.open if name.endswith('.gz') else open
            header, rows = None, []
            with opener(path, 'rt') as in_file:
                for line in in_file:
                    line = line.rstrip('\n')
                    if line.startswith('#'):
                        # the column header is the last #-line that is tab-separated; the prose
                        # preamble above it is not
                        if '\t' in line and ' ' not in line:
                            header = line[1:].split('\t')
                        continue
                    rows.append(dict(zip(header, line.split('\t'))))
            return header, rows

        summary_header, summary = read_table('clipped-by-genome.tsv')
        self.assertEqual(summary_header, ['genome', 'reason', 'intervals', 'bp', 'pct_of_input'])

        # only phases that ran are reported.  this test uses --giraffe clip filter, so all three
        raw_summary = open(os.path.join(stats_dir, 'clipped-by-genome.tsv')).read()
        self.assertIn('# phases: full,clip,filter', raw_summary)
        self.assertIn('# outside_baseline_bp: 0', raw_summary)
        self.assertIn('# orphan_paths: 0', raw_summary)
        self.assertNotIn('_MINIGRAPH_', raw_summary)
        self.assertEqual(set(r['genome'] for r in summary) - {'TOTAL'}, set(events))

        full_beds = read_archive('.full')
        clip_beds = read_archive('')
        filter_beds = read_archive('.d2')
        for beds in (full_beds, clip_beds, filter_beds):
            self.assertEqual(set(beds.keys()), set(events))

        # the baseline, at the top level: it is a pipeline intermediate, not a report
        sizes_path = os.path.join(join_path, 'yeast.input-contig-sizes.tsv.gz')
        self.assertTrue(os.path.isfile(sizes_path))
        baseline, input_bp, event_of = {}, {}, {}
        with gzip.open(sizes_path, 'rt') as sizes_file:
            for line in sizes_file:
                if line.startswith('#'):
                    continue
                toks = line.rstrip('\n').split('\t')
                key = (toks[0], toks[2])
                baseline[key] = max(baseline.get(key, 0), int(toks[3]) + int(toks[4]))
                input_bp[toks[0]] = input_bp.get(toks[0], 0) + int(toks[4])
                event_of[toks[1]] = toks[0]
        self.assertEqual(set(input_bp.keys()), set(events))

        # what actually survived into the clipped graph, straight off its W-lines.  graph reference
        # paths (--gref) are in it too, but are no input genome, as the minigraph is not
        coverage = {}
        with gzip.open(os.path.join(join_path, 'yeast.gfa.gz'), 'rt') as gfa_file:
            for line in gfa_file:
                if not line.startswith('W'):
                    continue
                fields = line.split('\t')
                if fields[1] == '_MINIGRAPH_' or fields[1].startswith('gref_'):
                    continue
                coverage.setdefault((fields[1] + '#' + fields[2], fields[3]), []).append(
                    (int(fields[4]), int(fields[5])))
        graph_bp = {}
        for (pansn_prefix, contig), intervals in coverage.items():
            event = event_of[pansn_prefix]
            graph_bp[event] = graph_bp.get(event, 0) + merged_bp(intervals)

        dropped_reasons = {'ambiguous', 'unassigned', 'no_chromosome_graph', 'unaligned'}
        for event in events:
            for beds, allowed in ((full_beds, dropped_reasons),
                                  (clip_beds, dropped_reasons | {'clip'}),
                                  (filter_beds, dropped_reasons | {'clip', 'filter'})):
                for contig, start, end, reason in beds[event]:
                    self.assertLess(start, end)
                    self.assertGreaterEqual(start, 0)
                    self.assertLessEqual(end, baseline[(event, contig)])
                    self.assertNotEqual(reason, 'refgap')
                    self.assertIn(reason, allowed,
                                  '{} in the wrong archive for {}'.format(reason, event))
            # the archives are cumulative
            self.assertLessEqual(len(full_beds[event]), len(clip_beds[event]))
            self.assertLessEqual(len(clip_beds[event]), len(filter_beds[event]))

            # THE closure check, against the graph the unsuffixed archive describes
            clip_bp = sum(e - s for _c, s, e, _r in clip_beds[event])
            self.assertEqual(graph_bp.get(event, 0) + clip_bp, input_bp[event],
                             '{}: clipped graph ({}) + BED ({}) != input ({})'
                             .format(event, graph_bp.get(event, 0), clip_bp, input_bp[event]))

            # the summary must agree with the deepest archive, reason by reason
            by_reason = dict((r['reason'], int(r['bp'])) for r in summary
                             if r['genome'] == event and r['reason'] not in ('TOTAL', 'refgap'))
            bed_by_reason = {}
            for _c, start, end, reason in filter_beds[event]:
                bed_by_reason[reason] = bed_by_reason.get(reason, 0) + end - start
            self.assertEqual(bed_by_reason, dict((k, v) for k, v in by_reason.items() if v))
            total_row = [r for r in summary if r['genome'] == event and r['reason'] == 'TOTAL']
            self.assertEqual(len(total_row), 1)
            self.assertEqual(int(total_row[0]['bp']), sum(by_reason.values()))
            # the BED alone accounts for the whole loss: nothing is summarised away
            self.assertEqual(sum(e - s for _c, s, e, _r in filter_beds[event]),
                             int(total_row[0]['bp']))

        # the reference is never clipped or frequency-filtered, so it can only lose sequence to a
        # chromosome that was not built at all (which --refContigs does on purpose)
        ref_reasons = set(r[3] for r in filter_beds['S288C'])
        self.assertFalse(ref_reasons - {'no_chromosome_graph'},
                         'reference lost sequence to {}'.format(ref_reasons))

        # the two roll-up tables must reconcile with the summary and with each other
        chrom_header, chrom_rows = read_table('clipped-by-reference-contig.tsv')
        contig_header, contig_rows = read_table('clipped-by-input-contig.tsv.gz')
        self.assertEqual(chrom_header[:4], ['ref_chrom', 'genome', 'contigs', 'input_bp'])
        self.assertEqual(contig_header[:4], ['genome', 'contig', 'ref_chrom', 'input_bp'])
        for phase in ['full', 'clip', 'filter']:
            for header in (chrom_header, contig_header):
                self.assertIn('{}_bp'.format(phase), header)
                self.assertIn('{}_frags'.format(phase), header)
        for event in events:
            rolled = sum(int(r['input_bp']) for r in chrom_rows if r['genome'] == event)
            detail = sum(int(r['input_bp']) for r in contig_rows if r['genome'] == event)
            self.assertEqual(rolled, input_bp[event])
            self.assertEqual(detail, input_bp[event])
            surviving = sum(int(r['filter_bp']) for r in chrom_rows if r['genome'] == event)
            total_row = [r for r in summary if r['genome'] == event and r['reason'] == 'TOTAL']
            self.assertEqual(input_bp[event] - surviving, int(total_row[0]['bp']))

        # reference gaps, kept out of the loss totals
        refgap_path = os.path.join(stats_dir, 'refgaps.bed.gz')
        self.assertTrue(os.path.isfile(refgap_path))
        with gzip.open(refgap_path, 'rt') as refgap_file:
            refgap_rows = [l.rstrip('\n').split('\t') for l in refgap_file]
        self.assertGreater(len(refgap_rows), 0)
        for contig, start, end, reason in refgap_rows:
            self.assertEqual(reason, 'refgap')
            self.assertGreaterEqual(int(end) - int(start), 10000)
            self.assertLessEqual(int(end), baseline[('S288C', contig)])

        # the graph tables live here too, with self-describing headers
        graph_header, graph_rows = read_table('graph-stats.tsv')
        self.assertEqual(graph_header, ['ref_chrom', 'nodes', 'edges', 'length'])
        self.assertGreater(len(graph_rows), 0)
        path_header, _path_rows = read_table('path-stats.tsv.gz')
        self.assertEqual(path_header, ['ref_chrom', 'path', 'length'])
        # the old broken clip-vg bed must not have come back
        self.assertFalse(os.path.exists(os.path.join(join_path, 'yeast.stats.tgz')))

        # UWOPS034614 has inter-chromosomal rearrangements that lose it whole chromosomes during
        # splitting, so this dataset must trip the warning heuristics.  if it ever stops doing so,
        # either the detector or the pipeline has changed in a way worth noticing.
        warning_path = os.path.join(join_path, 'yeast.WARNING')
        self.assertTrue(os.path.isfile(warning_path),
                        'expected the yeast run to raise clipping warnings')
        with open(warning_path, 'r') as warning_file:
            warning_text = warning_file.read()
        self.assertIn('UWOPS034614', warning_text)
        self.assertIn('ambiguous', warning_text)
        self.assertNotIn('INTERNAL', warning_text)
        for quiet in ['DBVPG6044', 'Y12', 'YPS128']:
            self.assertNotIn(quiet + ':', warning_text)

    def _check_pruned_chrom_minigraphs(self, join_path):
        """ --mgSplit (with its default <graphmap_split wholeGenomeRef>) builds each chromosome's
        minigraph against the whole reference and cuts it back to the chromosome afterwards, in the
        separation pass.  a separation pass that silently did nothing would leave every chromosome's
        published graph carrying the whole reference (all 16 S288C contigs, for yeast), and the rest
        of the pipeline would not notice, so this is what separates the option working from the
        option merely running. """
        import gzip
        mg_dir = os.path.join(join_path, 'chrom-minigraph')
        self.assertTrue(os.path.isdir(mg_dir), 'no chrom-minigraph directory in {}'.format(join_path))
        gfa_names = sorted(f for f in os.listdir(mg_dir) if f.endswith('.sv.gfa.gz'))
        self.assertTrue(gfa_names, 'no per-chromosome minigraphs in {}'.format(mg_dir))
        for gfa_name in gfa_names:
            chrom = gfa_name[:-len('.sv.gfa.gz')]
            ref_contigs = set()
            with gzip.open(os.path.join(mg_dir, gfa_name), 'rt') as gfa_file:
                for line in gfa_file:
                    if not line.startswith('S\t'):
                        continue
                    toks = line.rstrip('\n').split('\t')
                    sn = [t[5:] for t in toks if t.startswith('SN:Z:')]
                    if sn and 'SR:i:0' in toks:
                        ref_contigs.add(sn[0])
            self.assertTrue(ref_contigs, '{} has no rank-0 reference contigs'.format(gfa_name))
            # names are PanSN here (S288C#0#chrI), so match on the contig suffix
            self.assertEqual(len(ref_contigs), 1,
                             '{} was not pruned back to one reference contig: {}'.format(gfa_name, sorted(ref_contigs)))
            self.assertTrue(next(iter(ref_contigs)).endswith('#' + chrom),
                            '{} kept the wrong reference contig: {}'.format(gfa_name, sorted(ref_contigs)))

    def _check_zip_output(self, join_path, gfa_name='yeast.sv.gfa.gz', walks=False):
        """ with zipAlleles on, the minigraph job exports the zipped graph to the normal path and
        keeps the graph minigraph built beside it, plus rgfa-zip's report, and with zipWalks="gaf"
        the GAF the zip read its walks from.  This holds whether or not the dataset has a zippable
        allele: it pins down the integration -- config read, jobs scheduled, rgfa-zip invoked,
        outputs exported -- and that the walks GAF belongs to the graph that was zipped, which is
        the one thing that differs between the --mgSplit modes. """
        zipped = os.path.join(join_path, gfa_name)
        unzipped = zipped.replace('.sv.gfa.gz', '.sv.unzipped.gfa.gz')
        report = zipped.replace('.sv.gfa.gz', '.sv.zip.tsv')
        walks_gaf = zipped.replace('.sv.gfa.gz', '.sv.unzipped.gaf.gz')
        self.assertTrue(os.path.exists(zipped), 'zipped graph missing: {}'.format(zipped))
        self.assertTrue(os.path.exists(unzipped),
                        'zipAlleles is on but the unzipped graph was not kept: {}'.format(unzipped))
        self.assertTrue(os.path.exists(report), 'zipAlleles is on but no report was written: {}'.format(report))
        if walks:
            self.assertTrue(os.path.exists(walks_gaf), 'zipWalks is gaf but its GAF was not kept: {}'.format(walks_gaf))
            self._check_gaf_resolves(walks_gaf, unzipped)
        else:
            self.assertFalse(os.path.exists(walks_gaf), 'zipWalks is not gaf, but {} was written'.format(walks_gaf))
        # the zip deletes and splits nodes and rewires links, so a bad edit shows up as a dangling or
        # duplicate link
        self._validate_sv_gfa(zipped)

    def _yeast_log_path(self):
        """ the --logFile of _run_yeast_pangenome, and of _run_yeast_pangenome_step_by_step's cactus-graphmap """
        return os.path.join(self.tempDir, 'yeast.pangenome.log')

    def _check_zip_log(self, log_path, names, graphs=None):
        """ the job log has one summary line per zipped graph, named as the zip names it (the
        chromosome with --mgSplit), giving rgfa-zip's own count of the chains and bp it zipped.
        graphs, if given, maps a name to the graph before its zip and the graph exported after it,
        where that is all the zip changed (whole-genome, and --mgSplit with wholeGenomeRef="0"; with
        its default whole-genome reference --mgSplit runs the separation pass in between): the bp
        must then be exactly the non-reference bp the graph lost.  Each zip job is also sized from
        the graph's real size, so the --mem it hands rgfa-zip leaves an aligner process per core """
        import gzip
        import re
        summary_re = re.compile(r'\brgfa-zip on (\S+): zipped (\d+) chain\(s\), (\d+) bp \(')
        cores_re = re.compile(r'\bScheduling rgfa-zip on (\S+): (\d+) cores, ')
        room_re = re.compile(r'\brgfa-zip on (\S+): .* leaves --mem \d+, room for (\d+) aligner process')
        zipped_bp, cores, room = {}, {}, {}
        with open(log_path) as log_file:
            for line in log_file:
                for regex, found in ((summary_re, zipped_bp), (cores_re, cores), (room_re, room)):
                    match = regex.search(line)
                    if match:
                        found[match.group(1)] = int(match.group(3) if regex is summary_re else match.group(2))
        self.assertEqual(sorted(zipped_bp), sorted(names), 'graphs with a zip summary line in {}'.format(log_path))
        self.assertEqual(sorted(cores), sorted(names), 'graphs with a zip scheduling line in {}'.format(log_path))
        for name in names:
            self.assertGreaterEqual(room.get(name, 0), cores[name],
                                    'aligner processes the --mem of the zip of {} leaves, against its cores'.format(name))
        if graphs:
            def alt_bp(gfa_path):
                total = 0
                with gzip.open(gfa_path, 'rt') as gfa_file:
                    for line in gfa_file:
                        if line.startswith('S\t'):
                            toks = line.rstrip('\n').split('\t')
                            tags = dict((t[:5], t[5:]) for t in toks[3:])
                            if int(tags.get('SR:i:', '0')) > 0:
                                total += int(tags['LN:i:']) if 'LN:i:' in tags else len(toks[2])
                return total
            for name, (before, after) in graphs.items():
                self.assertEqual(alt_bp(before) - alt_bp(after), zipped_bp[name],
                                 'the bp rgfa-zip logged for {} against the alt bp {} lost'.format(name, after))

    def _check_chrom_zip_output(self, join_path, walks=False):
        """ under --mgSplit the zip runs on each all-sample chromosome graph, so every
        chrom-minigraph/<chrom>.sv.gfa.gz needs the graph as minigraph built it and the report beside
        it.  With --mgSplit's default whole-genome reference the main export of that graph is
        deferred to the separation pass, and artifacts deferred with it were once never written at
        all: a 460-haplotype run finished with 25 rewritten chromosomes and not one report on disk.
        In that mode the unzipped graph and the walks GAF are both the whole-reference graph before
        the separation pass, and must match.  The reference-only first-pass graph is not zipped and lives outside
        chrom-minigraph, so it is not checked. """
        mg_dir = os.path.join(join_path, 'chrom-minigraph')
        gfa_names = sorted(f for f in os.listdir(mg_dir) if f.endswith('.sv.gfa.gz'))
        self.assertTrue(gfa_names, 'no per-chromosome minigraphs in {}'.format(mg_dir))
        for gfa_name in gfa_names:
            self._check_zip_output(mg_dir, gfa_name=gfa_name, walks=walks)

    def _check_gaf_resolves(self, gaf_path, gfa_path):
        """ every step of every record of a stable-coordinate GAF names a contig of the graph and
        lands on its node boundaries, the query names are PanSN like the graph's, and every genome
        of the graph was mapped: what rgfa-zip needs of the GAF it takes its walks from """
        import gzip
        import re
        nodes = {}
        with gzip.open(gfa_path, 'rt') as gfa_file:
            for line in gfa_file:
                if line.startswith('S\t'):
                    toks = line.rstrip('\n').split('\t')
                    tags = dict((t[:5], t[5:]) for t in toks[3:])
                    length = int(tags['LN:i:']) if 'LN:i:' in tags else len(toks[2])
                    nodes.setdefault(tags['SN:Z:'], {})[int(tags['SO:i:'])] = length
        graph_haps = set('#'.join(sn.split('#')[:2]) for sn in nodes)
        gaf_haps = set()
        records = 0
        with gzip.open(gaf_path, 'rt') as gaf_file:
            for line in gaf_file:
                toks = line.rstrip('\n').split('\t')
                records += 1
                self.assertGreaterEqual(toks[0].count('#'), 2, 'GAF query {} is not PanSN'.format(toks[0]))
                gaf_haps.add('#'.join(toks[0].split('#')[:2]))
                for name, start, end in re.findall(r'[<>]([^<>]+):(\d+)-(\d+)', toks[5]):
                    self.assertIn(name, nodes, '{} names {}, which {} does not have'.format(gaf_path, name, gfa_path))
                    pos = int(start)
                    self.assertIn(pos, nodes[name], '{}:{} is not a node start of {}'.format(name, start, gfa_path))
                    while pos < int(end):
                        self.assertIn(pos, nodes[name], '{}:{}-{} does not tile {}'.format(name, start, end, gfa_path))
                        pos += nodes[name][pos]
                    self.assertEqual(pos, int(end), '{}:{}-{} overruns a node of {}'.format(name, start, end, gfa_path))
        self.assertGreater(records, 0, '{} is empty'.format(gaf_path))
        self.assertEqual(graph_haps - gaf_haps, set(), 'genomes of {} with no record in {}'.format(gfa_path, gaf_path))

    def _check_yeast_pangenome(self, binariesMode, other_ref=None, expect_odgi=False, expect_haplo=False, expect_unchopped_gfa=False, expect_gref=False, vcfL=None, expect_report=True):
        """ yeast pangenome chromosome by chromosome pipeline
        """

        # load up the events
        orig_seq_file_path = './examples/yeastPangenome.txt'
        events = []
        with open(orig_seq_file_path, 'r') as orig_seq_file:
            for line in orig_seq_file:
                toks = line.strip().split()
                if len(toks) == 2:
                    events += [toks[0]]
        assert len(events) == 6

        join_path = os.path.join(self.tempDir, 'join')

        # validate the minigraph SV GFA: catches dropped/dangling edges
        # (e.g. the per-chrom merge_sv_gfa bug under --mgSplit)
        sv_gfa_path = os.path.join(join_path, 'yeast.sv.gfa.gz')
        if os.path.exists(sv_gfa_path):
            self._validate_sv_gfa(sv_gfa_path)
        vcf_paths = [os.path.join(join_path, 'yeast.vcf.gz')]
        if other_ref:
            vcf_paths.append(os.path.join(join_path, 'yeast.{}.vcf.gz'.format(other_ref)))

        # check that we have some alts for each sample in the VCF
        for event in events:
            if event == "S288C" or event == other_ref:
                continue
            refs = [event, other_ref] if other_ref else [event]
            for vcf_path, vcf_ref in zip(vcf_paths, refs):
                vcf_allele_threshold = 40000 if vcf_ref == 'S288C' else 14000
                allele = 1
                event = event.split(".")[0]
                proc = subprocess.Popen('bcftools view {} -s {} -a -H | awk \'{{print $10}}\' | grep {} | wc -l'.format(vcf_path, event, allele),
                                        shell=True, stdout=subprocess.PIPE)
                output, errors = proc.communicate()
                sts = proc.wait()
                num_alleles = int(output.strip())
                self.assertGreaterEqual(num_alleles, vcf_allele_threshold)

        # make sure we have about the right sequence counts in the hal
        hal_path = os.path.join(join_path, 'yeast.full.hal')
        for event in events:
            if event != "_MINIGRAPH_":
                proc = subprocess.Popen('halStats {} --sequenceStats {} | wc -l'.format(hal_path, event), shell=True, stdout=subprocess.PIPE)
                output, errors = proc.communicate()
                sts = proc.wait()
                num_sequences = int(output.strip())
                self.assertGreaterEqual(num_sequences, 11)
                #self.assertLessEqual(num_sequences, 15)

        # make sure the vg is sane
        xg_path = os.path.join(join_path, 'yeast.gbz')
        proc = subprocess.Popen('vg stats -l {} | awk \'{{print $2}}\''.format(xg_path), shell=True, stdout=subprocess.PIPE)
        output, errors = proc.communicate()
        sts = proc.wait()
        num_bases = int(output.strip())
        self.assertGreaterEqual(num_bases, 9000000)
        self.assertLessEqual(num_bases, 11200000)

        # make sure we have the giraffe indexes
        for giraffe_idx in ['yeast.gbz', 'yeast.dist',
                            'yeast.shortread.withzip.min', 'yeast.shortread.zipcodes',
                            'yeast.d2.gbz', 'yeast.d2.dist',
                            'yeast.d2.shortread.withzip.min', 'yeast.d2.shortread.zipcodes',
                            'yeast.d2.longread.withzip.min', 'yeast.d2.longread.zipcodes']:
            idx_bytes = os.path.getsize(os.path.join(join_path, giraffe_idx))
            threshold = 500000 if not giraffe_idx.endswith('.zipcodes') else 4
            self.assertGreaterEqual(idx_bytes, threshold)

        if expect_haplo:
            # make sure we have the haplo indexes:
            for haplo_idx in ['yeast.hapl']:
                idx_bytes = os.path.getsize(os.path.join(join_path, haplo_idx))
                self.assertGreaterEqual(idx_bytes, 9000000)

        if expect_unchopped_gfa:
            # make sure we have the unchopped gfa
            unchopped_gfa_bytes = os.path.getsize(os.path.join(join_path, 'yeast.unchopped.gfa.gz'))
            chopped_gfa_bytes = os.path.getsize(os.path.join(join_path, 'yeast.gfa.gz'))
            self.assertNotEqual(chopped_gfa_bytes, unchopped_gfa_bytes)
            self.assertGreaterEqual(unchopped_gfa_bytes, 8000000)

        # make sure the chrom splitting stats are somewhat sane
        contig_sizes = {}
        with open(os.path.join(self.tempDir, 'chroms', 'contig_sizes.tsv'), 'r') as sizes_file:
            for line in sizes_file:
                if line.startswith('chr'):
                    toks=line.strip().split()
                    contig_sizes[toks[0]] = toks[1:]
        # todo: fix the range here -- it's allowed because the two yeast tests
        # use slightly different workflows to subset the chromosomes
        # (step-by-step splits everything then then only aligns a subsets
        #  the all-at-once splits and aligns the same subset with the simpler interface)
        self.assertLessEqual(len(contig_sizes), 16)
        self.assertGreaterEqual(len(contig_sizes), 13)
        for chr,sizes in contig_sizes.items():
            self.assertEqual(len(sizes), 10)
            self.assertGreaterEqual(int(sizes[9]), 200000)

        self._check_exclusion_report(join_path, events, expect_report=expect_report)

        # make sure the gbz stats are sane
        clip_degree_dist = subprocess.check_output(['vg', 'stats', '-D', os.path.join(join_path, 'yeast.gbz')]).strip().decode('utf-8')
        clip_degree_dist = len(clip_degree_dist.strip().split('\n'))
        self.assertGreaterEqual(clip_degree_dist, 6)

        filter_degree_dist = subprocess.check_output(['vg', 'stats', '-D', os.path.join(join_path, 'yeast.d2.gbz')]).strip().decode('utf-8')
        filter_degree_dist = len(filter_degree_dist.strip().split('\n'))
        self.assertGreaterEqual(filter_degree_dist, 6)
        self.assertLess(filter_degree_dist, clip_degree_dist)

        clip_nodes = int(subprocess.check_output(['vg', 'stats', '-N', os.path.join(join_path, 'yeast.gbz')]).strip().decode('utf-8').strip())
        # the extend run's clip graph is right at 400000 (400121, then 399907 when clip-vg's flank
        # calibration found enough background to trim chrIX), so leave room below it
        self.assertGreaterEqual(clip_nodes, 390000)
        self.assertLessEqual(clip_nodes, 500000)
        xg_clip_nodes = int(subprocess.check_output(['vg', 'stats', '-N', os.path.join(join_path, 'yeast.xg')]).strip().decode('utf-8').strip())
        self.assertEqual(clip_nodes, xg_clip_nodes)

        filter_nodes = int(subprocess.check_output(['vg', 'stats', '-N', os.path.join(join_path, 'yeast.d2.gbz')]).strip().decode('utf-8').strip())
        self.assertGreaterEqual(filter_nodes, 300000)
        self.assertLessEqual(filter_nodes, 400000)

        clip_edges = int(subprocess.check_output(['vg', 'stats', '-E', os.path.join(join_path, 'yeast.gbz')]).strip().decode('utf-8').strip())
        self.assertGreaterEqual(clip_edges, 500000)
        self.assertLessEqual(clip_edges, 650000)

        filter_edges = int(subprocess.check_output(['vg', 'stats', '-E', os.path.join(join_path, 'yeast.d2.gbz')]).strip().decode('utf-8').strip())
        self.assertGreaterEqual(filter_edges, 400000)
        self.assertLessEqual(filter_edges, 500000)

        # make sure the odgi stuff exists
        if expect_odgi:
            self.assertGreaterEqual(os.path.getsize(os.path.join(join_path, 'yeast.full.og')), 75000000)
            for chr in contig_sizes:
                self.assertGreaterEqual(os.path.getsize(os.path.join(join_path, 'yeast.viz', chr + '.full.viz.png')), 700)
                self.assertGreaterEqual(os.path.getsize(os.path.join(join_path, 'yeast.chroms', chr + '.full.og')), 3000000)
                self.assertGreaterEqual(os.path.getsize(os.path.join(join_path, 'yeast.chroms', chr + '.og')), 3000000)

        # make sure the graph reference paths are in the graphs, and their VCFs beside the others
        if expect_gref:
            gref_sample = 'gref_S288C'
            clip_gbz_path = os.path.join(join_path, 'yeast.gbz')
            full_gbz_path = os.path.join(join_path, 'yeast.full.gbz')
            filter_gbz_path = os.path.join(join_path, 'yeast.d2.gbz')

            # they are part of the graphs, so there are no gref graphs of their own
            for gref_graph in ['yeast.gref.gbz', 'yeast.gref.gfa.gz', 'yeast.gref.hapl', 'yeast.full.gref.gbz',
                               'yeast.d2.gref.gbz', 'yeast.gref.snarls']:
                self.assertFalse(os.path.exists(os.path.join(join_path, gref_graph)))

            # computed on the full graph, they are in every graph after it, fragments and all, and
            # reference-sense in each: a haplotype-sense gref path is one the gbz demoted
            for gbz_path in [full_gbz_path, clip_gbz_path, filter_gbz_path]:
                ref_sense = subprocess.check_output(['vg', 'paths', '-x', gbz_path, '-L', '-R']).decode('utf-8').split()
                gref_paths = [p for p in ref_sense if p.startswith(gref_sample + '#')]
                self.assertTrue(any(re.search(r'_\d+_alt(\[|#|$)', p) for p in gref_paths),
                                'no gref fragments in {}'.format(gbz_path))
                hap_sense = subprocess.check_output(['vg', 'paths', '-x', gbz_path, '-L', '-H']).decode('utf-8').split()
                self.assertEqual([p for p in hap_sense if p.startswith('gref_')], [])
            # and so in what is made from them: the chromosome graphs, the haplotype index
            chrom_paths = subprocess.check_output(['vg', 'paths', '-x', os.path.join(join_path, 'yeast.chroms', 'chrI.vg'),
                                                   '-L', '-S', gref_sample]).decode('utf-8').split()
            self.assertGreater(len(chrom_paths), 0)
            if expect_haplo:
                subprocess.check_call(['vg', 'haplotypes', '-i', os.path.join(join_path, 'yeast.hapl'),
                                       '--statistics', 'S288C', clip_gbz_path], stdout=subprocess.DEVNULL)

            # a gref coordinate is the same in every graph: the clip and filter graphs' gref paths are
            # pieces of the full graph's, at their offsets in them, and so are the .gref VCF's REFs
            gref_raw_vcf_path = os.path.join(join_path, 'yeast.gref.raw.vcf.gz')
            gref_bub_vcf_path = os.path.join(join_path, 'yeast.gref.vcf.gz')
            self._check_gref_projection(full_gbz_path, clip_gbz_path, [gref_raw_vcf_path, gref_bub_vcf_path], gref_sample)
            self._check_gref_projection(full_gbz_path, filter_gbz_path, [], gref_sample)

            # the .gref VCFs have the sites on the gref fragments, which the reference's VCF has none
            # of, and nothing else, and the same samples: so the two concatenate into one
            main_vcf_path = os.path.join(join_path, 'yeast.vcf.gz')
            self.assertFalse(any(re.search(r'_\d+_alt$', contig) for contig in self._vcf_contigs_with_records(main_vcf_path)))
            main_samples = subprocess.check_output(['bcftools', 'query', '-l', main_vcf_path])
            for gref_vcf_path in [gref_raw_vcf_path, gref_bub_vcf_path]:
                contigs = self._vcf_contigs_with_records(gref_vcf_path)
                self.assertGreater(len(contigs), 0)
                for contig in contigs:
                    self.assertRegex(contig, r'_\d+_alt$')
                header = subprocess.check_output(['bcftools', 'view', '-h', gref_vcf_path]).decode('utf-8')
                for match in re.finditer(r'##contig=<ID=([^,>]+)', header):
                    self.assertRegex(match.group(1), r'_\d+_alt$')
                self.assertEqual(subprocess.check_output(['bcftools', 'query', '-l', gref_vcf_path]), main_samples)
            all_vcf_path = os.path.join(self.tempDir, 'yeast.all.vcf.gz')
            subprocess.check_call(['bcftools', 'concat', main_vcf_path, gref_bub_vcf_path, '-Oz', '-o', all_vcf_path])
            def count_records(vcf_path):
                return int(subprocess.check_output('bcftools view -H {} | wc -l'.format(vcf_path), shell=True).strip())
            self.assertEqual(count_records(all_vcf_path), count_records(main_vcf_path) + count_records(gref_bub_vcf_path))

            # check that the gref segments table exists and has content
            gref_segs_path = os.path.join(join_path, 'yeast.gref.gref-segs.tsv.gz')
            self.assertTrue(os.path.exists(gref_segs_path))
            self.assertGreaterEqual(os.path.getsize(gref_segs_path), 100)
            num_lines = int(subprocess.check_output(
                'gzip -dc {} | wc -l'.format(gref_segs_path), shell=True).strip())
            self.assertGreater(num_lines, 1)

        if vcfL is not None:
            # --vcfL only ever ADDS VCFs: everything checked above must still be there
            # (it is, or we would not have got here), with clustered copies alongside
            ltag = 'L{}'.format(int(round(vcfL * 100)))
            l_vcf_paths = [os.path.join(join_path, 'yeast.{}.vcf.gz'.format(ltag)),
                           os.path.join(join_path, 'yeast.{}.raw.vcf.gz'.format(ltag))]
            if expect_gref:
                l_vcf_paths += [os.path.join(join_path, 'yeast.gref.{}.vcf.gz'.format(ltag)),
                                os.path.join(join_path, 'yeast.gref.{}.raw.vcf.gz'.format(ltag))]
            for l_vcf_path in l_vcf_paths:
                self.assertTrue(os.path.exists(l_vcf_path))
                l_records = int(subprocess.check_output(
                    'bcftools view -H {} | wc -l'.format(l_vcf_path), shell=True).strip())
                self.assertGreater(l_records, 0)

            # -L merges alleles, so it can only ever remove sites, never invent them
            vcf_pairs = [('yeast.vcf.gz', 'yeast.{}.vcf.gz'.format(ltag))]
            if expect_gref:
                vcf_pairs.append(('yeast.gref.vcf.gz', 'yeast.gref.{}.vcf.gz'.format(ltag)))
            for plain_name, clustered_name in vcf_pairs:
                def count_records(name):
                    return int(subprocess.check_output(
                        'bcftools view -H {} | wc -l'.format(os.path.join(join_path, name)),
                        shell=True).strip())
                self.assertLessEqual(count_records(clustered_name), count_records(plain_name))

            # -L is never composed with vcfwave, so a clustered wave VCF must never appear
            for wave_name in ['yeast.{}.wave.vcf.gz'.format(ltag),
                              'yeast.gref.{}.wave.vcf.gz'.format(ltag)]:
                self.assertFalse(os.path.exists(os.path.join(join_path, wave_name)))

    def _csvstr_to_table(self, csvstr, header_fields):
        """ Hacky csv parse """
        output_stats = {}
        skip = True
        # filter out everything but the csv stats from the halStats output
        for line in csvstr.split('\n'):
            toks = [tok.strip() for tok in str(line).split(',')]
            if skip:
                if all([header in toks for header in header_fields]):
                    skip = False
            elif len(toks) >= len(header_fields):
                output_stats[toks[0]] = toks[1:]
        return output_stats

    def _subset_table(self, csvstr, subset={}):
        """ Hack a truth table to a subset """
        if not subset:
            return csvstr
        lines=csvstr.split('\n')
        ret=''
        for i, line in enumerate(lines):
            if i == 0 or line.split(',')[0].strip() in subset:
                ret += line + '\n'
        return ret

    def _check_stats(self, halPath, delta_pct, subset={}):
        """ Compare halStats otuput of given file to baseline
        """
        # this is just pasted from a successful run.  it will be used to catch serious regressions
        ground_truth = '''GenomeName, NumChildren, Length, NumSequences, NumTopSegments, NumBottomSegments
        Anc0, 2, 545125, 9, 0, 14471
        Anc1, 2, 569645, 6, 16862, 54019
        simHuman_chr6, 0, 601863, 1, 53463, 0
        mr, 2, 611571, 3, 52338, 55582
        simMouse_chr6, 0, 636262, 1, 56172, 0
        simRat_chr6, 0, 647215, 1, 55687, 0
        Anc2, 2, 577109, 15, 17350, 57130
        simCow_chr6, 0, 602619, 1, 56309, 0
        simDog_chr6, 0, 593897, 1, 55990, 0'''

        ground_truth = self._subset_table(ground_truth, subset)

        # run halStats on the evolver output
        proc = subprocess.Popen(['bin/halStats',  halPath], stdout=subprocess.PIPE)
        output, errors = proc.communicate()
        sts = proc.wait()
        self.assertEqual(sts, 0)
        sys.stderr.write("\nComparing stats\n{}\nvs ground truth\n{}\n".format(output.decode("utf-8"), ground_truth))
        output_table = self._csvstr_to_table(output.decode("utf-8"), ['GenomeName', 'NumChildren'])
        truth_table = self._csvstr_to_table(ground_truth, ['GenomeName', 'NumChildren'])

        # make sure the stats are roughly the same
        self.assertEqual(len(truth_table), len(output_table))
        for key, val in truth_table.items():
            self.assertTrue(key in output_table)
            oval = output_table[key]
            self.assertEqual(len(val), len(oval))
            for i in range(len(val)):
                is_leaf = key.startswith('sim')
                # exact comparison for NumChildren and, for leaves, Lengh and NumSequences
                exact_comp = i == 0 or (is_leaf and i in [1,2])
                # no comparison for NumSequences in Ancestors as it seems to be all over the place
                no_comp = i == 2 and not is_leaf
                if exact_comp:
                    self.assertEqual(int(oval[i]), int(val[i]))
                elif not no_comp:
                    delta = delta_pct * int(val[i])
                    self.assertGreaterEqual(int(oval[i]), int(val[i]) - delta)
                    self.assertLessEqual(int(oval[i]), int(val[i]) + delta)

    def _check_coverage(self, halPath, delta_pct, subset={}, columns=3):
        """ Compare halStats otuput of given file to baseline
        """
        # this is just pasted from a successful run.  it will be used to catch serious regressions
        ground_truth = '''Genome, sitesCovered1Times, sitesCovered2Times, sitesCovered3Times
        simMouse_chr6, 636262, 24981, 567
        simRat_chr6, 574916, 21476, 1328
        simHuman_chr6, 459323, 3948, 0
        simCow_chr6, 427278, 4610, 0
        simDog_chr6, 433022, 2905, 0'''

        ground_truth = self._subset_table(ground_truth, subset)

        # run halCoverage on the evolver output
        proc = subprocess.Popen(['bin/halStats',  halPath, '--coverage', 'simMouse_chr6', '--hdf5InMemory'], stdout=subprocess.PIPE)
        output, errors = proc.communicate()
        sts = proc.wait()
        self.assertEqual(sts, 0)
        sys.stderr.write("\n\nComparing coverage\n{}\nvs ground truth\n{}\n".format(output.decode("utf-8"), ground_truth))
        output_table = self._csvstr_to_table(output.decode("utf-8"), ['Genome', 'sitesCovered1Times'])
        truth_table = self._csvstr_to_table(ground_truth, ['Genome', 'sitesCovered1Times'])

        # make sure the stats are roughly the same
        self.assertEqual(len(truth_table), len(output_table))
        for key, val in truth_table.items():
            self.assertTrue(key in output_table)
            oval = output_table[key]
            self.assertEqual(len(val[:columns]), len(oval[:columns]))
            for i in range(columns):
                delta = delta_pct * int(val[i])
                self.assertGreaterEqual(int(oval[i]), int(val[i]) - delta)
                self.assertLessEqual(int(oval[i]), int(val[i]) + delta)

    def _check_maf_accuracy(self, halPath, delta, dataset="mammals", binariesMode="local", subranges=True):
        """ Compare mafComparator output of evolver mammals to baseline.  For mammals, subranges also checks
        cactus-hal2maf's subrange options against hal2maf, and smoke tests cactus-phast, both for the binary tree
        """
        assert dataset in ('mammals', 'primates')
        # this is just pasted from a successful run.  it will be used to catch serious regressions
        baseline_file = 'test/evolver{}-default.comp.xml'.format(dataset.capitalize())
        # this is downloaded in the Makefile
        ground_truth_file = 'test/{}-truth.maf'.format(dataset)

        # run mafComparator on the evolver output. also produce a single-ref output (Anc0 is the
        # reference so it's single-copy regardless, but this exercises the --outType single-ref path)
        subprocess.check_call(['cactus-hal2maf', self._job_store('h2m'), halPath,  halPath + '.maf', '--chunkSize', '10000', '--batchCount', '2',
                               '--refGenome', 'Anc0', '--outType', 'norm', 'single', 'single-ref', '--index', '--binariesMode', binariesMode], shell=False)
        self.assertGreaterEqual(os.path.getsize(halPath + '.maf.tai'), 50)
        # make sure the single-ref output was actually produced
        self.assertGreaterEqual(os.path.getsize(halPath + '.single-ref.maf'), 50)

        # run it with --dupeMode consensus just to make sure it doesn't crash
        # (but only if we have maf_stream, which we probably don't on arm)
        have_maf_stream = False
        try:
            subprocess.check_call('maf_stream', '-h')
            have_maf_stream = True
        except:
            pass
        if have_maf_stream:
            subprocess.check_call(['cactus-hal2maf', self._job_store('h2m'), halPath,  halPath + '.consensus.maf.gz', '--chunkSize', '10000', '--batchCount', '2',
                                   '--refGenome', 'Anc0', '--outType', 'consensus', '--binariesMode', binariesMode], shell=False)

        # run it with --coverage just to make sure it doesn't crash
        subprocess.check_call(['cactus-hal2maf', self._job_store('h2m'), halPath,  halPath + '.taftest.taf.gz', '--chunkSize', '10000', '--batchCount', '2',
                               '--refGenome', 'Anc0', '--coverage', '--binariesMode', binariesMode], shell=False)
        self.assertGreaterEqual(os.path.getsize(halPath + '.taftest.taf.gz'), 5000)
        self.assertGreaterEqual(os.path.getsize(halPath + '.taftest.taf.gz.cov.tsv'), 50)        

        # cactus-hal2maf doesnt support --onlySequenceNames because the genome names are needed by taf_add_gap_bases
        # so we manually filter here
        for genome in subprocess.check_output(['halStats', halPath, '--genomes']).strip().decode('utf-8').split():
            subprocess.check_call(['sed', '-i', '-e', 's/s\t{}\\./s\t/g'.format(genome), halPath + '.maf'])
        subprocess.check_call(['bin/mafComparator', '--maf1', halPath + '.maf', '--maf2', ground_truth_file, '--samples', '100000000', '--out', halPath + 'comp.xml'])

        # grab the two accuracy values out of the XML
        def parse_mafcomp_output(xml_path, ground_truth_file):
            xml_root = ET.parse(xml_path).getroot()
            comp_roots = xml_root.findall("homologyTests")
            assert len(comp_roots) == 2
            first, second = None, None
            for comp_root in comp_roots:
                avg_val = float(comp_root.find("aggregateResults").find("all").attrib["average"])
                if os.path.basename(comp_root.attrib["fileB"]) == os.path.basename(ground_truth_file):
                    first = avg_val
                else:
                    second = avg_val
            assert first is not None and second is not None
            return first, second

        baseline_acc = parse_mafcomp_output(baseline_file, ground_truth_file)
        acc = parse_mafcomp_output(halPath + 'comp.xml', ground_truth_file)

        sys.stderr.write("Comparing mafcomp accuracy {},{} to baseline accuracy {},{} with threshold {}\n".format(acc[0], acc[1], baseline_acc[0], baseline_acc[1], delta))
        self.assertGreaterEqual(acc[0] + delta[0], baseline_acc[0])
        self.assertGreaterEqual(acc[1] + delta[1], baseline_acc[1])

        # check that subranges work in cactus-hal2maf
        if dataset == 'mammals' and subranges:
            ranges_truth_file = os.path.join(self.tempDir, 'ranges-truth.maf')
            ranges = [('simHuman.chr6', 10, 21), ('simHuman.chr6', 100000, 149998), ('simHuman.chr6', 40, 41)]
            first = True
            for seq, start, end in ranges:
                cmd = ['hal2maf', halPath, ranges_truth_file, '--refGenome', 'simHuman_chr6',
                       '--refSequence', seq, '--start', str(start), '--length', str(end-start)]
                if first:            
                    first = False
                else:
                    cmd += ['--append']
                subprocess.check_call(cmd, shell=False)

            ranges_opt_file = os.path.join(self.tempDir, 'ranges-opt.maf')
            cmd = ['cactus-hal2maf', self._job_store('h2m'), halPath, ranges_opt_file, '--refGenome', 'simHuman_chr6', '--chunkSize', '500',
                   '--binariesMode', binariesMode]
            cmd += ['--refSequence'] + [r[0] for r in ranges]
            cmd += ['--start'] + [str(r[1]) for r in ranges]
            cmd += ['--length'] + [str(r[2] - r[1]) for r in ranges]
            subprocess.check_call(cmd, shell=False)

            subprocess.check_call(['bin/mafComparator', '--maf1', ranges_opt_file, '--maf2', ranges_truth_file, '--samples', '100000000', '--out', halPath + 'comp_opt.xml'])
            opt_acc = parse_mafcomp_output(halPath + 'comp_opt.xml', ranges_truth_file)

            # note, the only difference here should be due to normalization, so high baseline
            sys.stderr.write("Comparing option subrange mafcomp accuracy {},{} to baseline accuracy {},{} with threshold {}\n".format(opt_acc[0], opt_acc[1], 0.95, 0.95, 0))
            self.assertGreaterEqual(opt_acc[0], 0.97)
            self.assertGreaterEqual(opt_acc[1], 0.97)

            ranges_bed_file = os.path.join(self.tempDir, 'ranges-bed.maf')
            ranges_bed_input = os.path.join(self.tempDir, 'ranges.bed')
            with open(ranges_bed_input, 'w') as bed_file:
                for seq, start, end in ranges:
                    bed_file.write('{}\t{}\t{}\n'.format(seq, start, end))
            subprocess.check_call(['cactus-hal2maf', self._job_store('h2m'), halPath, ranges_bed_file, '--refGenome', 'simHuman_chr6',
                                   '--chunkSize', '699', '--bedRanges', ranges_bed_input, '--outType', 'raw', '--binariesMode', binariesMode], shell=False)

            subprocess.check_call(['bin/mafComparator', '--maf1', ranges_bed_file, '--maf2', ranges_truth_file, '--samples', '100000000', '--out', halPath + 'comp_bed.xml'])
            bed_acc = parse_mafcomp_output(halPath + 'comp_bed.xml', ranges_truth_file)

            # should be identical since using raw
            sys.stderr.write("Comparing option subrange mafcomp accuracy {},{} to baseline accuracy {},{} with threshold {}\n".format(bed_acc[0], bed_acc[1], 1, 1, 0))
            self.assertGreaterEqual(bed_acc[0], 1)
            self.assertGreaterEqual(bed_acc[1], 1)

            # cactus-phast smoke test, reusing the simHuman_chr6-rooted MAF
            # already produced for the subrange checks above.
            self._check_phast_runs(halPath, ranges_opt_file, binariesMode)

            # the same checks on the alignment converted to HAL format 3, which cactus-hal2maf
            # exports with hal maf and cactus-phast reads with hal stats
            self._check_format3_maf(halPath, ranges, ranges_truth_file, ranges_bed_input, binariesMode,
                                    parse_mafcomp_output)

    # The HAL format 3 checks convert a mammals alignment and rerun the MAF and phast checks on it:
    # once per pytest session, with --binariesMode local, as the phast smoke test
    _format3_done = False

    def _check_format3_maf(self, halPath, ranges, ranges_truth_file, ranges_bed_input, binariesMode,
                           parse_mafcomp_output):
        """ On the alignment converted to HAL format 3 (a pack): cactus-hal2maf's subranges
        against hal2maf's (raw identical, norm to the same threshold), its index, coverage and TAF
        output, and the cactus-phast smoke test """
        if binariesMode != 'local' or TestCase._format3_done:
            return
        TestCase._format3_done = True
        f3_path = os.path.join(self.tempDir, 'format3.hal')
        subprocess.check_call(['hal', 'convert', halPath, f3_path], shell=False)

        # raw is hal maf --joinGap 0 --breakFrac 0: exactly hal2maf's columns, its blocks cut as hal2maf's are
        f3_bed_file = os.path.join(self.tempDir, 'ranges-bed.f3.maf')
        subprocess.check_call(['cactus-hal2maf', self._job_store('h2m-f3'), f3_path, f3_bed_file, '--refGenome', 'simHuman_chr6',
                               '--bedRanges', ranges_bed_input, '--outType', 'raw', '--binariesMode', binariesMode], shell=False)
        subprocess.check_call(['bin/mafComparator', '--maf1', f3_bed_file, '--maf2', ranges_truth_file, '--samples', '100000000',
                               '--out', f3_path + 'comp_bed.xml'])
        bed_acc = parse_mafcomp_output(f3_path + 'comp_bed.xml', ranges_truth_file)
        sys.stderr.write("Comparing format 3 raw subrange mafcomp accuracy {},{} to 1,1\n".format(bed_acc[0], bed_acc[1]))
        self.assertGreaterEqual(bed_acc[0], 1)
        self.assertGreaterEqual(bed_acc[1], 1)

        # norm: the same reference columns, joined across insertions as hal maf does it.  Also single, for
        # cactus-phast below, and in two batches, to be merged
        f3_opt_file = os.path.join(self.tempDir, 'ranges-opt.f3.maf')
        f3_single_file = os.path.join(self.tempDir, 'ranges-opt.f3.single.maf')
        cmd = ['cactus-hal2maf', self._job_store('h2m-f3'), f3_path, f3_opt_file, '--refGenome', 'simHuman_chr6',
               '--outType', 'norm', 'single', '--batchCount', '2', '--binariesMode', binariesMode]
        cmd += ['--refSequence'] + [r[0] for r in ranges]
        cmd += ['--start'] + [str(r[1]) for r in ranges]
        cmd += ['--length'] + [str(r[2] - r[1]) for r in ranges]
        subprocess.check_call(cmd, shell=False)
        subprocess.check_call(['bin/mafComparator', '--maf1', f3_opt_file, '--maf2', ranges_truth_file, '--samples', '100000000',
                               '--out', f3_path + 'comp_opt.xml'])
        opt_acc = parse_mafcomp_output(f3_path + 'comp_opt.xml', ranges_truth_file)
        sys.stderr.write("Comparing format 3 subrange mafcomp accuracy {},{} to 0.97\n".format(opt_acc[0], opt_acc[1]))
        self.assertGreaterEqual(opt_acc[0], 0.97)
        self.assertGreaterEqual(opt_acc[1], 0.97)

        # every output type of the whole alignment, as TAF, with its index and coverage
        f3_taf = os.path.join(self.tempDir, 'format3.taf.gz')
        subprocess.check_call(['cactus-hal2maf', self._job_store('h2m-f3'), f3_path, f3_taf, '--refGenome', 'Anc0',
                               '--outType', 'norm', 'raw', 'single', 'single-ref', '--index', '--coverage',
                               '--binariesMode', binariesMode], shell=False)
        for out_type in ('', '.raw', '.single', '.single-ref'):
            path = os.path.join(self.tempDir, 'format3{}.taf.gz'.format(out_type))
            self.assertGreaterEqual(os.path.getsize(path), 5000)
            self.assertGreaterEqual(os.path.getsize(path + '.tai'), 50)
            self.assertGreaterEqual(os.path.getsize(path + '.cov.tsv'), 50)
        # single (hal maf --singleCopy): no genome twice in a block
        single_maf = subprocess.check_output(['taffy', 'view', '-m', '-i', os.path.join(self.tempDir, 'format3.single.taf.gz')]).decode()
        for block in single_maf.split('\na')[1:]:
            genomes = [line.split()[1].split('.')[0] for line in block.split('\n') if line.startswith('s')]
            self.assertEqual(len(genomes), len(set(genomes)))

        # cactus-phast on the format 3 HAL and its MAF.  It refuses this norm one, whose split rows its
        # mafDuplicateFilter would drop, though no chunk has enough of them to be refused by itself
        refused = subprocess.run(['cactus-phast', self._job_store('phast-refused'), f3_opt_file, f3_path, 'simHuman_chr6',
                                  os.path.join(self.tempDir, 'refused.wig.gz'), '--geneAnnotation', 'test/evolverMammals.cds.gp',
                                  '--batchSystem', 'single_machine', '--maxCores', '4', '--chunkCores', '4', '--chunkSize', '500',
                                  '--retryCount', '0', '--binariesMode', 'local'], stderr=subprocess.PIPE)
        self.assertNotEqual(refused.returncode, 0)
        self.assertIn('with --outType single avoids this', refused.stderr.decode())
        TestCase._phast_smoke_done = False
        self._check_phast_runs(f3_path, f3_single_file, binariesMode)


    # The smoke test invokes cactus-phast with --binariesMode local; only run
    # it on local-mode mammals tests, and only once per pytest session.
    _phast_smoke_done = False

    def _check_phast_runs(self, halPath, maf_path, binariesMode,
                          refGenome="simHuman_chr6", refContig="simHuman.chr6"):
        """ Smoke-check cactus-phast on the evolver mammals HAL using a
        pre-built simHuman_chr6-rooted MAF: build its .tai, run cactus-phast
        end-to-end with a synthetic CDS annotation and one global + one
        lineage-specific --subtree track, then verify the six output files
        are well-formed. Skipped when binariesMode != 'local' (the smoke
        invokes cactus-phast with --binariesMode local), and only runs once
        per pytest session — repeating
        across the 12 mammals tests would just re-exercise the same code. """
        if binariesMode != 'local':
            return
        if TestCase._phast_smoke_done:
            return
        TestCase._phast_smoke_done = True

        subprocess.check_call(['taffy', 'index', '-i', maf_path], shell=False)
        self.assertTrue(os.path.exists(maf_path + '.tai'))

        ann_path = os.path.join(os.getcwd(), 'test', 'evolverMammals.cds.gp')
        out_wig = os.path.join(self.tempDir, 'phast.wig.gz')
        # --subtree Anc0 Anc1: Anc0 is the HAL root → emitted as the global
        # track (no .s tag); Anc1 is the simHuman+mr clade → emitted as the
        # lineage-specific track (.sAnc1.*). Exercises both code paths.
        subprocess.check_call(['cactus-phast', self._job_store('phast'), maf_path, halPath, refGenome,
                               out_wig, '--geneAnnotation', ann_path,
                               '--subtree', 'Anc0', 'Anc1', '--bigwig',
                               '--batchSystem', 'single_machine', '--maxCores', '4',
                               '--chunkCores', '4', '--phyloFitCores', '2',
                               '--binariesMode', 'local'], shell=False)

        out_base = out_wig[:-len('.wig.gz')]
        mod_path = out_base + '.mod'
        ss_path = out_base + '.4d.ss'
        bw_path = out_base + '.bw'
        sub_wig = out_base + '.sAnc1.wig.gz'
        sub_bw = out_base + '.sAnc1.bw'
        for p in (out_wig, mod_path, ss_path, bw_path, sub_wig, sub_bw):
            self.assertTrue(os.path.exists(p), 'Missing cactus-phast output: ' + p)
            self.assertGreater(os.path.getsize(p), 0, 'Empty cactus-phast output: ' + p)

        # phyloFit model: must contain BACKGROUND and RATE_MAT (otherwise phyloFit
        # silently produced something nonsensical).
        with open(mod_path) as f:
            mod_text = f.read()
        self.assertIn('BACKGROUND:', mod_text)
        self.assertIn('RATE_MAT:', mod_text)

        # 4d-site SS: msa_view --4d's empty-output failure mode is LENGTH=0,
        # which would silently downstream into a degenerate model.
        with open(ss_path) as f:
            ss_text = f.read()
        self.assertIn('LENGTH', ss_text)
        for line in ss_text.splitlines():
            if line.startswith('LENGTH'):
                length = int(line.split('=')[1].strip())
                self.assertGreater(length, 0, '4d.ss has LENGTH=0')
                break

        # Per-base wigs must decompress and contain at least one fixedStep header.
        for wig_gz in (out_wig, sub_wig):
            wig_text = subprocess.check_output(['gzip', '-dc', wig_gz]).decode('utf-8')
            self.assertIn('fixedStep chrom={}'.format(refContig), wig_text)

        # bigWig magic: 0x888FFC26 little-endian = 26 fc 8f 88.
        for bw in (bw_path, sub_bw):
            with open(bw, 'rb') as f:
                magic = f.read(4)
            self.assertEqual(magic, b'\x26\xfc\x8f\x88', 'Bad bigWig magic in ' + bw)

    def _check_validate(self, halPath, name, seqFile = './examples/evolverMammals.txt',
                        binariesMode = 'local'):
        """ Run cactus-validate over a finished alignment and insist it is clean.

        This is the standalone command rather than the --validate that ran
        inside the alignment: it reaches the HAL from the outside, replays the
        sequence renaming itself, and has to agree with the original seqfile
        rather than with the preprocessed sequence cactus handed to the aligner.
        """
        subprocess.check_call(['cactus-validate', self._job_store(name + '-validate'),
                               seqFile, halPath, '--binariesMode', binariesMode,
                               '--workDir', self.tempDir])

    def _check_valid_hal(self, halPath, expected_tree=None):
        """ Make sure a hal passes halValidate and has the given tree """

        subprocess.check_call(['halValidate', halPath])
        hal_tree = subprocess.check_output(['halStats', halPath, '--tree']).strip().decode('utf-8')
        if expected_tree:
            self.assertEqual(hal_tree, expected_tree)

    def testEvolverLocal(self):
        """ Check that the output of halStats on a hal file produced by running cactus with --binariesMode local is
        is reasonable
        """
        # run cactus directly, the old school way
        name = "local"
        self._run_evolver(name, chromInfoDict = {'simChow' : 'X,Y',  'simDog' : 'X', 'simRat' : 'Y', 'simHuman' : 'X,Y,Z'})

        # the alignment still holds the sequence it was given
        self._check_validate(self._out_hal(name), name)

        # check the output
        #self._check_stats(self._out_hal(name), delta_pct=0.25)
        #self._check_coverage(self._out_hal(name), delta_pct=0.20)
        self._check_maf_accuracy(self._out_hal(name), delta=(0.05,0.13))

    def testEvolverFastGALocal(self):
        """ Check that the output of halStats on a hal file produced by running cactus with --binariesMode local is
        is reasonable with fastga alignments
        """
        # run cactus directly, the old school way.  This is the one evolver run
        # left without --validate, so that the workflow without it stays under
        # test and the check cannot become load-bearing by accident.
        name = "local"
        self._run_evolver(name, fastga = True, validate = False)

        # check the output
        #self._check_stats(self._out_hal(name), delta_pct=0.25)
        #self._check_coverage(self._out_hal(name), delta_pct=0.20)
        self._check_maf_accuracy(self._out_hal(name), delta=(0.05,0.13))
        
    def testEvolverUpdateNodeLocal(self):
        """ Check that the "add a genome to ancestor" modification steps give sane/valid results """
        name = "local"
        self._run_evolver(name)

        self._update_evolver_add_to_node(name, new_leaf='simChimp', new_root='Anc1', step_by_step = True)
        self._update_evolver_add_to_node(name, new_leaf='simOrang', new_root='mr', step_by_step = False)

        self._check_valid_hal(self._out_hal(name),
                              expected_tree='((simHuman_chr6:0.144018,(simMouse_chr6:0.084509,simRat_chr6:0.091589,simOrang:1)mr:0.271974,simChimp:1)Anc1:0.020593,(simCow_chr6:0.18908,simDog_chr6:0.16303)Anc2:0.032898)Anc0;')

        self._check_maf_accuracy(self._out_hal(name), delta=(0.1,0.13))

    def testEvolverUpdateBranchLocal(self):
        """ Check that the "add a genome to branch" modification steps give sane/valid results """
        name = "local"
        self._run_evolver(name)
        self._update_evolver_add_to_branch(name)

        self._check_valid_hal(self._out_hal(name),
                              expected_tree='((simHuman_chr6:0.144018,((simMouse_chr6:0.084509,simRat_chr6:0.091589)mr:0.171974,simGorilla:0.2)AncGorilla:0.1)Anc1:0.020593,(simCow_chr6:0.18908,simDog_chr6:0.16303)Anc2:0.032898)Anc0;')

        self._check_maf_accuracy(self._out_hal(name), delta=(0.1,0.13))

    # the evolver mammals tree collapsed to a five-way star at the root, each leaf keeping its root-to-leaf path
    # length from examples/evolverMammals.txt (ex simMouse_chr6: 0.084509 + 0.271974 + 0.020593)
    MAMMALS_STAR_TREE = ('(simHuman_chr6:0.164611,simMouse_chr6:0.377076,simRat_chr6:0.384156,'
                         'simCow_chr6:0.221978,simDog_chr6:0.195928)Anc0;')

    def testEvolverMammalsStarLocal(self):
        """ Check that a multifurcation aligns as well as the binary tree, using the evolver mammals collapsed to a
        five-way star with the default config.  Its children make two mutually closest pairs, (simMouse,simRat) and
        (simCow,simDog), which the primary alignments almost never align to each other: without the pair secondaries
        (multifurcationPairSecondaries="0"), human covered 10% of mouse instead of 70%, which the coverage check
        catches.
        """
        name = "local"
        seq_file_path = os.path.join(self.tempDir, 'evolverMammalsStar.txt')
        self._write_seqfile_subset('./examples/evolverMammals.txt', seq_file_path,
                                   ['simHuman_chr6', 'simMouse_chr6', 'simRat_chr6', 'simCow_chr6', 'simDog_chr6'],
                                   tree=self.MAMMALS_STAR_TREE)
        self._run_evolver(name, seqFile=seq_file_path)

        self._check_valid_hal(self._out_hal(name), expected_tree=self.MAMMALS_STAR_TREE)

        # compare to the binary tree's baselines.  coverage is of simMouse, by each other leaf
        self._check_coverage(self._out_hal(name), delta_pct=0.20, columns=1)
        # without the subrange checks, whose normalized-vs-raw thresholds are the binary tree's (normalization moves
        # more of a multifurcation's bigger blocks), and whose phast smoke test needs its Anc1
        self._check_maf_accuracy(self._out_hal(name), delta=(0.05,0.13), subranges=False)


    def testEvolverPrepareWDL(self):

        # run cactus step by step via a WDL workflow made by cactus-prepare
        self._run_evolver_decomposed_wdl("wdl")

        # check the output
        #self._check_stats(self._out_hal("wdl"), delta_pct=0.25)
        #self._check_coverage(self._out_hal("wdl"), delta_pct=0.20)
        self._check_maf_accuracy(self._out_hal("wdl"), delta=(0.05,0.13))

    def testEvolverPrepareToil(self):

        # run cactus step by step via toil in toil
        name = "toil-in-toil"
        self._run_evolver_decomposed_toil(name, "docker")

        # check the output
        #self._check_stats(self._out_hal(name), delta_pct=0.25)
        #self._check_coverage(self._out_hal(name), delta_pct=0.20)
        self._check_maf_accuracy(self._out_hal(name), delta=(0.05,0.13))

    def testEvolverPrepareScript(self):

        # run cactus step by step via toil in bash
        name = "toil-in-bash"
        self._run_evolver_decomposed_script(name, "local")

        # check the output
        #self._check_stats(self._out_hal(name), delta_pct=0.25)
        #self._check_coverage(self._out_hal(name), delta_pct=0.20)
        self._check_maf_accuracy(self._out_hal(name), delta=(0.05,0.13))
        
    def testEvolverDecomposedLocal(self):
        """ Check that the output of halStats on a hal file produced by running cactus with --binariesMode local is
        is reasonable
        """
        # run cactus step by step via the plan made by cactus-prepare
        name = "decomposed"
        self._run_evolver_decomposed("local", name)

        # check the output
        #self._check_stats(self._out_hal(name), delta_pct=0.25)
        #self._check_coverage(self._out_hal(name), delta_pct=0.20)
        self._check_maf_accuracy(self._out_hal(name), delta=(0.05,0.13))

    def testEvolverDocker(self):
        """ Check that the output of halStats on a hal file produced by running cactus with --binariesMode docker is
        is reasonable.  Note: the local image being tested should be set up via CACTUS_DOCKER_ORG (with tag==latest)
        """
        # run cactus
        self._run_evolver("docker")

        # check the output
        #self._check_stats(self._out_hal("docker"), delta_pct=0.25)
        #self._check_coverage(self._out_hal("docker"), delta_pct=0.20)
        self._check_maf_accuracy(self._out_hal("docker"), delta=(0.05,0.13), binariesMode="docker")

    def testEvolverInDocker(self):
        """ Check that the output of halStats on a hal file produced by running cactus in docker
        is reasonable.  Note: the local image being tested should be set up via CACTUS_DOCKER_ORG (with tag==latest)
        """
        # run cactus
        self._run_evolver_in_docker()

        # check the output
        #self._check_stats(self._out_hal("docker"), delta_pct=0.25)
        #self._check_coverage(self._out_hal("docker"), delta_pct=0.20)
        self._check_maf_accuracy(self._out_hal("in_docker"), delta=(0.05,0.13))

    def testEvolverPrepareNoOutgroupDocker(self):

        # run cactus step by step via the plan made by cactus-prepare
        self._run_evolver_decomposed_no_outgroup("docker")

        # check the output
        self._check_stats(self._out_hal("docker"), delta_pct=2.5, subset=['simMouse_chr6', 'simRat_chr6', 'Anc0'])
        self._check_coverage(self._out_hal("docker"), delta_pct=0.20, subset=['simMouse_chr6', 'simRat_chr6', 'Anc0'], columns=1)

    def testEvolverDecomposedMatchesWholeLocal(self):
        """ cactus-prepare's plan (cactus-blast and cactus-align one ancestor at a time) makes the same ancestors as
        one cactus run: the same outgroups, trimmed alike (<blast trimOutgroups>), with the branches to them scaled
        alike (--branchScale, and the upweighting of ancestors) """
        whole, steps = 'whole', 'steps'
        seq_file = './examples/evolverMammals.txt'
        common = ['--branchScale', '1.5']
        subprocess.check_call(['cactus', self._job_store(whole), seq_file, self._out_hal(whole), '--binariesMode', 'local',
                               '--workDir', self.tempDir] + common)
        out_dir = os.path.join(self.tempDir, 'output-steps')
        script_file = os.path.join(self.tempDir, 'steps.sh')
        with open(script_file, 'w') as script:
            subprocess.check_call(['cactus-prepare', seq_file, '--outDir', out_dir,
                                   '--outSeqFile', os.path.join(out_dir, 'evolverMammals.txt'), '--outHal', self._out_hal(steps),
                                   '--jobStore', self._job_store(steps), '--script', '--noValidate',
                                   '--cactusOptions', '--binariesMode local'] + common, stdout=script)
        subprocess.check_call(['bash', script_file])

        def genomes(hal_path):
            return popenCatch('halStats --genomes {}'.format(hal_path)).split()

        def sequence(hal_path, genome):
            fa_path = os.path.join(self.tempDir, '{}.{}.fa'.format(os.path.basename(hal_path), genome))
            subprocess.check_call(['hal2fasta', hal_path, genome, '--outFaPath', fa_path])
            with open(fa_path) as fa_file:
                return fa_file.read()

        self.assertEqual(genomes(self._out_hal(whole)), genomes(self._out_hal(steps)))
        ancestors = [g for g in genomes(self._out_hal(whole)) if not g.startswith('sim')]
        self.assertEqual(len(ancestors), 4)
        differing = [genome for genome in genomes(self._out_hal(whole))
                     if sequence(self._out_hal(whole), genome) != sequence(self._out_hal(steps), genome)]
        self.assertEqual(differing, [], 'genomes that differ between cactus and cactus-prepare\'s steps')

    def testEvolverPrepareNoOutgroupLocal(self):

        # run cactus step by step via the plan made by cactus-prepare
        self._run_evolver_decomposed_no_outgroup("local")

        # check the output
        self._check_stats(self._out_hal("local"), delta_pct=2.5, subset=['simMouse_chr6', 'simRat_chr6', 'Anc0'])
        self._check_coverage(self._out_hal("local"), delta_pct=0.20, subset=['simMouse_chr6', 'simRat_chr6', 'Anc0'], columns=1)

    def testEvolverPOALocal(self):
        """ Check that the output of halStats on a hal file produced by running cactus with --binariesMode local is
        is reasonable... when using POA mode in BAR.
        """
        # use the same logic cactus does to get default config
        config_path = 'src/cactus/cactus_progressive_config.xml'

        xml_root = ET.parse(config_path).getroot()
        bar_elem = xml_root.find("bar")
        bar_elem.attrib["baseAligner"] = "abpoa"

        poa_config_path = os.path.join(self.tempDir, "config.poa.xml")
        with open(poa_config_path, 'w') as poa_config_file:
            xmlString = ET.tostring(xml_root, encoding='unicode')
            xmlString = minidom.parseString(xmlString).toprettyxml()
            poa_config_file.write(xmlString)

        # run cactus directly, the old school way
        name = "local"
        self._run_evolver_primates_star(name, configFile = poa_config_path)

        # check the output
        self._check_maf_accuracy(self._out_hal("local"), delta=(0.0025,0.0075), dataset='primates')

    def _write_base_aligner_config(self, base_aligner):
        """ Copy the shipped config, point <bar> at the given base aligner, and return the path.
        Returns the path so a test can hand it to --configFile.
        """
        config_path = 'src/cactus/cactus_progressive_config.xml'
        xml_root = ET.parse(config_path).getroot()
        bar_elem = xml_root.find("bar")
        bar_elem.attrib["baseAligner"] = base_aligner
        out_path = os.path.join(self.tempDir, "config.{}.xml".format(base_aligner))
        with open(out_path, 'w') as out_file:
            xmlString = ET.tostring(xml_root, encoding='unicode')
            xmlString = minidom.parseString(xmlString).toprettyxml()
            out_file.write(xmlString)
        return out_path

    def testEvolverMinipoaLocal(self):
        """ Same shape as testEvolverPOALocal, but with minipoa as the base aligner instead of
        abpoa.  Same dataset and same tolerance, so the two are directly comparable: this is the
        sharpest accuracy instrument in the suite.
        """
        minipoa_config_path = self._write_base_aligner_config("minipoa")
        name = "local"
        self._run_evolver_primates_star(name, configFile = minipoa_config_path)
        self._check_maf_accuracy(self._out_hal("local"), delta=(0.0025,0.0075), dataset='primates')

    def testEvolverMinipoaMammalsLocal(self):
        """ The mammals head-to-head: testEvolverLocal runs the same data through the default
        config, so running it again with baseAligner="minipoa" compares the two engines and
        nothing else.  Its precision tolerance is 0.01 wider than the other mammals tests': Red's
        -mincopy 8 costs about 0.008 of precision here (and gains about as much recall), which
        takes minipoa from 0.853 to 0.845, just under the threshold the others share (0.8446).
        """
        minipoa_config_path = self._write_base_aligner_config("minipoa")
        name = "local"
        self._run_evolver(name, configFile = minipoa_config_path,
                          chromInfoDict = {'simChow' : 'X,Y',  'simDog' : 'X', 'simRat' : 'Y', 'simHuman' : 'X,Y,Z'})
        self._check_maf_accuracy(self._out_hal(name), delta=(0.06,0.13))

    def testEvolverPecanLocal(self):
        """ testEvolverPOALocal with baseAligner="pecan": the same data and tolerance, so the two
        engines are directly comparable.
        """
        pecan_config_path = self._write_base_aligner_config("pecan")
        name = "local"
        self._run_evolver_primates_star(name, configFile = pecan_config_path)
        self._check_maf_accuracy(self._out_hal("local"), delta=(0.0025,0.0075), dataset='primates')

    def testEvolverRefmapLocal(self):
        """ Use the new minimap pangenome pipeline to create an alignment of the primates, then compare with the baseline
        """
        name = "local"
        self._run_evolver_primates_refmap(name)

        # check the output
        self._check_maf_accuracy(self._out_hal("local"), delta=(0.01,0.01), dataset='primates')

    def testEvolverPrimatesPangenomeDocker(self):
        """ Evolver (star) primates but using the (much much) newer cactus-pangenome interface
        with docker binaries
        """
        name = "docker"
        self._run_evolver_primates_pangenome(name)

        # check the output
        # todo: tune config so that delta can be reduced
        self._check_maf_accuracy(self._out_hal("docker"), delta=(0.025,0.025), dataset='primates')

    def testEvolverPrimatesPangenomeSplitLocal(self):
        """ Evolver (star) primates but using the (much much) newer cactus-pangenome interface, with
        --mgSplit: each chromosome's graph is built on the whole reference, zipped and cut back by the
        separation pass (the reference has one contig, so there is nothing off-chromosome to cut, but
        the route through the export is the whole-reference one).  It also runs with training off
        (<graphmap lastTrain="0">), which the other primates pangenome tests leave on.
        """
        name = "local"
        # and untrained, for the coverage of <graphmap lastTrain="0">
        self._run_evolver_primates_pangenome(name, mgSplit=True, train=False)

        # check the output
        # todo: tune config so that delta can be reduced
        self._check_maf_accuracy(self._out_hal("local"), delta=(0.025,0.025), dataset='primates')
        
    def testPangenomeExtendNullLocal(self):
        """ Extending a pangenome by nothing must reproduce it exactly.

        This is the load-bearing test for reusing mappings: minigraph GAF is in stable coordinates,
        so a genome's existing mappings can be re-derived against the extended graph rather than
        recomputed.  Feeding the graph back unchanged makes "re-derived" and "as originally mapped"
        the same thing, so anything the round trip through PanSN naming, the per-genome GAF split,
        or gaf2unstable/gaf2paf loses shows up here as a difference. """
        # the zip is on (the default): the base graph is zipped before it is mapped, and extending
        # by nothing constructs nothing and so zips nothing, so the reused mappings still fit
        config_path = self._write_pangenome_config('extend-null',
                                                   graphmap_attribs={"minigraphConstructBatchSize": "2"})
        genomes = ['simHuman', 'simChimp']
        base, extended = self._run_primates_extend_steps('local', genomes, genomes, config_path, 'null')

        # no genomes were added, so the graph is the input passed straight through
        self.assertEqual(self._gfa_text(extended['gfa']), self._gfa_text(base['gfa']))
        # the mappings were re-derived from the published GAF rather than remapped, and came out
        # byte for byte the same as minigraph's
        with open(base['paf'], 'rb') as base_paf, open(extended['paf'], 'rb') as ext_paf:
            self.assertEqual(ext_paf.read(), base_paf.read())
        # and the republished GAF is intact, so the extended run can itself be extended
        self.assertEqual(subprocess.check_output('gzip -dc {}'.format(extended['gaf']), shell=True),
                         subprocess.check_output('gzip -dc {}'.format(base['gaf']), shell=True))

        # an unchanged graph is the one graph construction hands back without writing it, so it is
        # the one that can come out at the compression of the file it was read from rather than of
        # the file it is being written to.  everything downstream reads the output suffix
        plain_dir = os.path.join(self.tempDir, 'null-plain')
        os.makedirs(plain_dir, exist_ok=True)
        plain_seqfile = os.path.join(plain_dir, 'primates.txt')
        self._write_primates_seqfile(plain_seqfile, genomes)
        plain_gfa = os.path.join(plain_dir, 'pg.sv.gfa')
        subprocess.check_call(['cactus-minigraph', os.path.join(self.tempDir, 'js-null-plain'),
                               plain_seqfile, plain_gfa, '--reference', 'simChimp',
                               '--inGFA', base['gfa'],
                               '--binariesMode', 'local', '--logInfo', '--workDir', self.tempDir,
                               '--configFile', config_path])
        with open(plain_gfa, 'rb') as plain_file:
            plain_bytes = plain_file.read()
        self.assertFalse(plain_bytes.startswith(b'\x1f\x8b'),
                         'a .gfa output path got gzip bytes: the seed graph kept its input compression')
        self.assertEqual(plain_bytes, self._gfa_text(base['gfa']))

    def testPangenomeExtendConstructionLocal(self):
        """ Extending a graph must build the same graph as constructing it in one go.

        minigraph construction is sequential -- each genome is added to the graph built from the
        ones before it -- which is the whole reason extending is possible.  With the input order
        pinned (minigraphSortInput=none), adding simGorilla and simOrang to a simChimp+simHuman
        graph is the same command sequence cactus already runs when it batches construction, so the
        two graphs should be identical.  If this ever stops holding, the cost model behind
        --inGFA needs revisiting. """
        # the zip (on by default) rewrites the graph's nodes under the mappings this reuses, and an
        # extension zipped on top of a zipped base is not the one-go graph zipped once
        config_path = self._write_pangenome_config('extend-construct',
                                                   graphmap_attribs={"minigraphConstructBatchSize": "2",
                                                                     "minigraphSortInput": "none",
                                                                     "zipAlleles": "0"})
        base, extended = self._run_primates_extend_steps('local', ['simHuman', 'simChimp'], self.PRIMATES,
                                                         config_path, 'construct')

        # the same four genomes, built in the same order, in one run
        scratch_dir = os.path.join(self.tempDir, 'construct-scratch')
        os.makedirs(scratch_dir, exist_ok=True)
        scratch_seqfile = os.path.join(scratch_dir, 'primates.txt')
        self._write_primates_seqfile(scratch_seqfile, self.PRIMATES)
        scratch_gfa = os.path.join(scratch_dir, 'pg.sv.gfa.gz')
        subprocess.check_call(['cactus-minigraph', os.path.join(self.tempDir, 'js-construct-scratch'),
                               scratch_seqfile, scratch_gfa, '--reference', 'simChimp',
                               '--binariesMode', 'local', '--logInfo', '--workDir', self.tempDir,
                               '--configFile', config_path])

        self.assertEqual(self._gfa_genomes(extended['gfa']), set(self.PRIMATES))
        self.assertEqual(self._gfa_text(extended['gfa']), self._gfa_text(scratch_gfa))
        self._validate_sv_gfa(extended['gfa'])

        # the extended graph is strictly bigger than the one it came from, and every genome has
        # mappings in the PAF
        self.assertGreater(len(self._gfa_text(extended['gfa'])), len(self._gfa_text(base['gfa'])))
        with open(extended['paf']) as paf_file:
            paf_queries = set(line.split('\t')[0].split('|')[0] for line in paf_file)
        self.assertEqual(paf_queries, set('id=' + genome for genome in self.PRIMATES))

        # the reused mappings put every alignment at the same place a fresh mapping does.  the
        # graph is identical either way, so the only thing being compared is what reuse did to the
        # coordinates -- the nodes an existing genome was mapped to have been split underneath it
        scratch_paf = os.path.join(scratch_dir, 'pg.paf')
        subprocess.check_call(['cactus-graphmap', os.path.join(self.tempDir, 'js-construct-scratch-gm'),
                               scratch_seqfile, scratch_gfa, scratch_paf,
                               '--outputFasta', os.path.join(scratch_dir, 'pg.sv.gfa.fa.gz'),
                               '--reference', 'simChimp'] + extended['cactus_opts'])
        self.assertEqual(self._paf_coords(extended['paf']), self._paf_coords(scratch_paf))

        # and --remap, which maps everything instead of reusing anything, gives back exactly the
        # from-scratch PAF: same graph, same mappings, nothing carried over
        self.assertEqual(self._paf_bytes(self._remap_onto_extended(extended, 'construct')),
                         self._paf_bytes(scratch_paf))

    def _paf_coords(self, paf_path):
        """ the set of (query, target, coordinate) tuples in a PAF, ignoring the tags.  two PAFs
        that agree here place every alignment identically; only the cigars can still differ, and
        those differ by indel placement in ambiguous runs """
        with open(paf_path) as paf_file:
            return set(tuple(line.rstrip('\n').split('\t')[:12]) for line in paf_file)

    def _paf_bytes(self, paf_path):
        with open(paf_path, 'rb') as paf_file:
            return paf_file.read()

    def testEvolverPrimatesPangenomeResumeLocal(self):
        """ cactus-pangenome --inGFA/--inGAF on a graph that already holds every genome in the
        seqfile: nothing to construct, nothing to map, so the run picks up at
        cactus-graphmap-split.  This is the whole point of --inGFA being an input rather than an
        "extend" flag -- it replaces driving cactus-graphmap-split / cactus-align --batch /
        cactus-graphmap-join by hand.  It runs with the zip on, as it is by default: the base graph
        is zipped as it is built and mapped after, and resuming zips nothing, so its mappings fit. """
        name = "local"
        self._run_evolver_primates_pangenome(name, resume=True)

        # check the output
        # todo: tune config so that delta can be reduced
        self._check_maf_accuracy(self._out_hal("local"), delta=(0.025,0.025), dataset='primates')

    def testEvolverPrimatesPangenomeStepByStepSplitLocal(self):
        """ Evolver primates but using the step-by-step cactus-pangenome interface with splitting
        """
        name = "local"
        self._run_evolver_primates_step_by_step_mgsplit(name, train=True)

        # check the output
        # todo: tune config so that delta can be reduced
        self._check_maf_accuracy(self._out_hal("local"), delta=(0.025,0.025), dataset='primates')

    def testYeastPangenomeStepByStepLocal(self):
        """ Run pangenome pipeline (including contig splitting!) on yeast dataset step by step, mapping
        with the stock GAF overlap filter (<graphmap GAFOverlapFilterExact="0">), with the
        target-space one-to-one filter (<graphmap PAFOneToOneFilter>), the divergent-stretch filter
        (<graphmap PAFDivergentStretchFilter>) and the re-homing of what it cuts (<graphmap
        PAFDivergentStretchRehome>), all on by default """
        name = "local"
        self._run_yeast_pangenome_step_by_step(name)

        # paf-unalign ran, once, on the merged PAF, with both of its steps: each logs what it read and what it cut
        with open(self._yeast_log_path()) as log_file:
            log_lines = log_file.readlines()
        for step in ('one-to-one', 'divergent'):
            summaries = [line for line in log_lines if '[paf-unalign {}]: '.format(step) in line and ' lines in ' in line]
            self.assertEqual(len(summaries), 1, 'expected one paf-unalign {} summary in the cactus-graphmap log'.format(step))
        # and the rehome step, after them in the same run, says how many stretches it was given and what it re-homed
        rehome_lines = [line for line in log_lines if '[paf-unalign rehome]: ' in line]
        for what in (' stretches cut on ', 're-homed '):
            self.assertEqual(len([line for line in rehome_lines if what in line]), 1,
                             'expected one paf-unalign rehome "{}" line in the cactus-graphmap log'.format(what.strip()))

        # the step-by-step join runs standalone without --inputContigSizes, so it writes no
        # clipping report -- only the baseline-free stats
        self._check_yeast_pangenome(name, other_ref='UWOPS034614', expect_report=False)
        # it maps with the stock overlap filter, so none of the exact filter's output may appear
        self._check_exact_overlap_filter_output(self.tempDir, expect_exact=False)

    def testYeastPangenomeLocal(self):
        """ Run pangenome pipeline (including contig splitting!) on yeast dataset using cactus-pangenome,
        with the default config: rgfa-zip (zipAlleles) runs on the whole-genome graph, onto the
        reference only (--no-alt in zipOptions), reading its walks from the graph alone, and the GAF
        overlap filter is the exact one (GAFOverlapFilterExact, gaffilter -x) """
        name = "local"
        self._run_yeast_pangenome(name, collapse=True)

        # check the output
        self._check_yeast_pangenome(name, other_ref='DBVPG6044', expect_odgi=True, expect_haplo=False, expect_unchopped_gfa=True)
        join_path = os.path.join(self.tempDir, 'join')
        self._check_zip_output(join_path)
        self._check_zip_log(self._yeast_log_path(), ['yeast.sv'],
                            graphs={'yeast.sv': (os.path.join(join_path, 'yeast.sv.unzipped.gfa.gz'),
                                                 os.path.join(join_path, 'yeast.sv.gfa.gz'))})
        self._check_exact_overlap_filter_output(join_path)

    def _check_exact_overlap_filter_output(self, paf_dir, expect_exact=True):
        """ the exact GAF overlap filter (<graphmap GAFOverlapFilterExact>, gaffilter -x, on by default)
        exports its junction review log beside the PAF (paf_dir/yeast.paf), and every genome's mapping
        job logs its summary.  With it off there is neither """
        junctions_path = os.path.join(paf_dir, 'yeast.paf.junctions.tsv')
        with open(self._yeast_log_path()) as log_file:
            summaries = [line for line in log_file if 'gaffilter' in line and '-x:' in line and 'records whole' in line]
        if not expect_exact:
            self.assertFalse(os.path.exists(junctions_path))
            self.assertEqual(summaries, [])
            return
        with open(junctions_path) as junctions_file:
            header = junctions_file.readline()
            self.assertTrue(header.startswith('#query') and header.rstrip().endswith('recurrence'))
            for line in junctions_file:
                toks = line.rstrip('\n').split('\t')
                self.assertEqual(len(toks), 20)
                self.assertIn(toks[11], ['cross', 'inv', 'fjump', 'back'])
                self.assertGreaterEqual(int(toks[19]), 1)
        # one per non-reference-only genome mapped (S288C is mapped too: its records get the stock rule)
        self.assertGreaterEqual(len(summaries), 5)

    def testYeastPangenomeExtendLocal(self):
        """ Yeast pangenome built three strains at a time with cactus-pangenome --inGFA.

        Unlike the primates extend tests, this one splits by chromosome, so the reused mappings go
        through cactus-graphmap-split -- the one stage downstream of cactus-graphmap that reads the
        PAF before cactus-align does.  It is checked against exactly the same pinned graph
        statistics as the from-scratch yeast run, because the graph covers the same six strains.

        Reusing mappings needs zipAlleles="0" (the zip would rewrite the nodes they are anchored
        to), so this is also the test that a run with the zip turned off works and zips nothing. """
        name = "local"
        self._run_yeast_pangenome(name, extend=['S288C', 'DBVPG6044', 'SK1'], zipAlleles=False)

        # check the output
        self._check_yeast_pangenome(name, other_ref='DBVPG6044', expect_odgi=True, expect_haplo=False,
                                    expect_unchopped_gfa=True)
        join_path = os.path.join(self.tempDir, 'join')
        for not_written in ['yeast.sv.unzipped.gfa.gz', 'yeast.sv.zip.tsv']:
            self.assertFalse(os.path.exists(os.path.join(join_path, not_written)),
                             'zipAlleles is off, but {} was written'.format(not_written))
        self._check_zip_log(self._yeast_log_path(), [])

    YEAST_URL = 'https://github.com/ComparativeGenomicsToolkit/cactusTestData/raw/master/yeast/{}.fa.gz'
    PANPATCH_TARGET = 'SK1'
    PANPATCH_DONOR = 'DBVPG6044'
    PANPATCH_REFERENCE = 'S288C'

    def _synthetic_contig(self, contig_name, length=60000):
        """ a fasta record of uniformly-random sequence: no homology to yeast, so minigraph leaves it
        unmapped and the pangenome drops it -- which is what exercises panpatch's dropped-contig rescue """
        import random
        rng = random.Random(1234)   # fixed seed: deterministic across runs
        seq = ''.join(rng.choice('ACGT') for _ in range(length))
        lines = ['>{}'.format(contig_name)] + [seq[i:i+80] for i in range(0, len(seq), 80)]
        return '\n'.join(lines) + '\n'

    def _make_yeast_target_with_dropped_contig(self, url, contig_name):
        """ download the target strain and append a synthetic unmappable contig, returning a local
        (uncompressed) fasta.  used to check that a contig the pangenome drops still reaches the output """
        import urllib.request, gzip
        local_gz = os.path.join(self.tempDir, 'panpatch_target.fa.gz')
        urllib.request.urlretrieve(url, local_gz)
        out_fa = os.path.join(self.tempDir, 'panpatch_target.fa')
        with gzip.open(local_gz, 'rt') as inp, open(out_fa, 'w') as out:
            shutil.copyfileobj(inp, out)
            out.write(self._synthetic_contig(contig_name))
        return out_fa

    def _fetch_yeast_target(self):
        """ download the target strain uncompressed, so a test can read its original sequence """
        import urllib.request, gzip
        local_gz = os.path.join(self.tempDir, 'panpatch_orig_target.fa.gz')
        urllib.request.urlretrieve(self.YEAST_URL.format(self.PANPATCH_TARGET), local_gz)
        out_fa = os.path.join(self.tempDir, 'panpatch_orig_target.fa')
        with gzip.open(local_gz, 'rt') as inp, open(out_fa, 'w') as out:
            shutil.copyfileobj(inp, out)
        return out_fa

    def _read_fasta(self, path):
        """ {record name (first token): sequence} for a plain or gzipped fasta """
        import gzip
        opener = gzip.open if path.endswith('.gz') else open
        recs, name, parts = {}, None, []
        with opener(path, 'rt') as f:
            for line in f:
                if line.startswith('>'):
                    if name is not None:
                        recs[name] = ''.join(parts)
                    name, parts = line[1:].split()[0], []
                else:
                    parts.append(line.strip())
        if name is not None:
            recs[name] = ''.join(parts)
        return recs

    def _make_yeast_error_beds(self, target_fa):
        """ write an --assemblyErrorBeds manifest flagging an interior slice of each large target
        contig, returning (manifest path, {contig: (start, end)}).  These stand in for suspected
        assembly errors: cactus-panpatch masks them to N before building the pangenome, and every one
        that does not get patched from the donor has to come back as its original sequence.

        The intervals are placed away from the contig tips on purpose -- masking a tip takes that
        contig's telomere with it, which exercises telomere completion rather than the interior
        gap-fill this is meant to cover. """
        seqs = self._read_fasta(target_fa)
        intervals = {c: (100000, 120000) for c, s in seqs.items() if len(s) > 200000}
        self.assertTrue(intervals, 'no target contig long enough to hold an error interval')

        bed_path = os.path.join(self.tempDir, 'panpatch_errors.bed')
        with open(bed_path, 'w') as f:
            for contig, (start, end) in sorted(intervals.items()):
                f.write('{}\t{}\t{}\n'.format(contig, start, end))
        manifest_path = os.path.join(self.tempDir, 'panpatch_errors.manifest')
        with open(manifest_path, 'w') as f:
            f.write('{}\t{}\n'.format(self.PANPATCH_TARGET, bed_path))
        return manifest_path, intervals

    def _run_yeast_panpatch(self, binariesMode, reference=False, dropped_contig=None,
                            error_bed_manifest=None):
        """ run cactus-panpatch on a couple of yeast strains (reference-free by default, or against
        an external reference), returning the output directory """
        out_dir = os.path.join(self.tempDir, 'panpatch-out')

        rows = []
        if reference:
            rows.append((self.PANPATCH_REFERENCE, self.YEAST_URL.format(self.PANPATCH_REFERENCE)))
        if dropped_contig:
            target_fa = self._make_yeast_target_with_dropped_contig(
                self.YEAST_URL.format(self.PANPATCH_TARGET), dropped_contig)
            rows.append((self.PANPATCH_TARGET, target_fa))
        else:
            rows.append((self.PANPATCH_TARGET, self.YEAST_URL.format(self.PANPATCH_TARGET)))
        rows.append((self.PANPATCH_DONOR, self.YEAST_URL.format(self.PANPATCH_DONOR)))

        seqfile_path = os.path.join(self.tempDir, 'panpatch.seqfile')
        with open(seqfile_path, 'w') as f:
            for name, path in rows:
                f.write('{}\t{}\n'.format(name, path))

        cactus_opts = ['--binariesMode', binariesMode, '--logInfo', '--workDir', self.tempDir,
                       '--maxCores', '4', '--consCores', '2']
        cmd = ['cactus-panpatch', self._job_store(binariesMode), seqfile_path, '--outDir', out_dir,
               '--keepGraphs']
        if reference:
            cmd += ['--reference', self.PANPATCH_REFERENCE]
        if error_bed_manifest:
            cmd += ['--assemblyErrorBeds', error_bed_manifest]
        subprocess.check_call(cmd + cactus_opts)
        return out_dir

    def _check_yeast_panpatch(self, out_dir, reference=False, dropped_contig=None):
        """ check the cactus-panpatch output: a patched fasta carrying the whole target genome, the
        bed/tsv report, the kept graphs, and (if injected) the dropped contig rescued into the fasta """
        import gzip, glob
        target = self.PANPATCH_TARGET

        # reference mode keeps panpatch's haplotype numbering (SK1 is haploid -> hap0); reference-free
        # names the single output for the sample
        if reference:
            fa_paths = sorted(glob.glob(os.path.join(out_dir, '{}.hap*.fa.gz'.format(target))))
        else:
            fa_paths = [os.path.join(out_dir, '{}.fa.gz'.format(target))]
        self.assertTrue(fa_paths, 'no output fasta in {}'.format(out_dir))

        total_len = 0
        headers = []
        for fa_path in fa_paths:
            self.assertTrue(os.path.isfile(fa_path) and os.path.getsize(fa_path) > 0,
                            'missing/empty output fasta {}'.format(fa_path))
            with gzip.open(fa_path, 'rt') as f:
                for line in f:
                    if line.startswith('>'):
                        headers.append(line[1:].strip())
                    else:
                        total_len += len(line.strip())
        # the yeast genome is ~12 Mb; panpatch must carry the target's sequence through to the output
        self.assertGreater(total_len, 10000000, 'patched output is too short ({} bp)'.format(total_len))

        # each fasta is indexed: its .fai lists every record, with the lengths summing to the whole, and
        # the .gzi of its bgzip blocks is there
        fai_names, fai_len = [], 0
        for fa_path in fa_paths:
            self.assertTrue(os.path.isfile(fa_path + '.gzi'), 'missing {}.gzi'.format(fa_path))
            with open(fa_path + '.fai') as f:
                for line in f:
                    fai_names.append(line.split('\t')[0])
                    fai_len += int(line.split('\t')[1])
        self.assertEqual(fai_names, [h.split()[0] for h in headers])
        self.assertEqual(fai_len, total_len)

        # the bed and tsv reports are always written (possibly empty if nothing was patched)
        for ext in ('.bed', '.tsv'):
            report = os.path.join(out_dir, target + ext)
            self.assertTrue(os.path.isfile(report), 'missing report {}'.format(report))

        # --keepGraphs kept the per-chromosome graphs panpatch ran on
        self.assertTrue(glob.glob(os.path.join(out_dir, target + '.chroms', '*.full.vg')),
                        'no kept .full.vg graphs in {}'.format(out_dir))

        if dropped_contig:
            # the unmappable contig was dropped by the pangenome and rescued verbatim into the output
            # (panpatch writes it as SAMPLE#HAP#CONTIG), so no assembly sequence is lost
            self.assertTrue(any(dropped_contig in h for h in headers),
                            'dropped contig {} not carried through to the output'.format(dropped_contig))

    def testYeastPanpatchReferenceLocal(self):
        """ cactus-panpatch against an external reference on yeast, with a synthetic unmappable contig
        injected into the target: it maps to no reference chromosome, so the pangenome drops it and
        panpatch's dropped-contig rescue must carry it through to the output """
        name = "local"
        dropped = 'synthetic_unplaceable_contig'
        out_dir = self._run_yeast_panpatch(name, reference=True, dropped_contig=dropped)
        self._check_yeast_panpatch(out_dir, reference=True, dropped_contig=dropped)

    def testYeastPanpatchErrorBedsLocal(self):
        """ cactus-panpatch --assemblyErrorBeds on yeast: interior slices of the target are flagged as
        suspected assembly errors, so they are masked to N before the pangenome and either patched from
        the donor or reverted.  Checks the property the whole feature rests on -- masking must never
        leave N behind -- plus the gap_origin tagging and the cap lines describing the output. """
        name = "local"
        orig_target = self._fetch_yeast_target()
        manifest, intervals = self._make_yeast_error_beds(orig_target)
        out_dir = self._run_yeast_panpatch(name, error_bed_manifest=manifest)
        self._check_yeast_panpatch(out_dir)

        target = self.PANPATCH_TARGET
        out_fa = os.path.join(out_dir, '{}.fa.gz'.format(target))
        original = self._read_fasta(orig_target)
        patched = self._read_fasta(out_fa)

        # Non-destructive: masking is an input-side trick, so it must not put N into the output.  A
        # masked region is either patched with donor sequence or reverted to its original bases; if the
        # revert regressed, these intervals would come back as the 20kb runs of N they were masked to.
        orig_n = sum(s.upper().count('N') for s in original.values())
        out_n = sum(s.upper().count('N') for s in patched.values())
        self.assertLessEqual(out_n, orig_n,
                             'masking added {} N to the output ({} -> {}): the target revert is not '
                             'restoring masked regions'.format(out_n - orig_n, orig_n, out_n))

        # and specifically: none of the masked intervals survives as a run of N
        longest_orig_n = max([self._longest_n_run(s) for s in original.values()] or [0])
        longest_out_n = max([self._longest_n_run(s) for s in patched.values()] or [0])
        self.assertLessEqual(longest_out_n, max(longest_orig_n, 1000),
                             'output has a {}bp run of N (input longest was {}bp), consistent with a '
                             'masked interval left unreverted'.format(longest_out_n, longest_orig_n))

        report = os.path.join(out_dir, target + '.tsv')
        with open(report) as f:
            report_lines = [l.rstrip('\n') for l in f]
        header = next((l for l in report_lines if l.startswith('chrom\t')), None)
        self.assertIsNotNone(header, 'no header in {}'.format(report))
        self.assertIn('gap_origin', header.split('\t'),
                      'the gap_origin column is missing with --assemblyErrorBeds')

        # the cap lines must describe the delivered assembly: one per output record, measured after the
        # revert -- not the contributing graph paths panpatch reports (which include donor paths)
        cap_names = [l.split()[1] for l in report_lines if l.startswith('#Contig')]
        self.assertTrue(cap_names, 'no #Contig cap lines in {}'.format(report))
        self.assertEqual(sorted(cap_names), sorted(patched.keys()),
                         'cap lines do not match the output records')

    def _longest_n_run(self, seq):
        """ length of the longest run of N in seq (0 if none) """
        import re
        runs = re.findall('[Nn]+', seq)
        return max((len(r) for r in runs), default=0)

    def _write_nested_gref_gfa(self, gfa_path):
        """ write a graph whose gref fragment sits well below the top level of the snarl tree

        REF walks 1-2-3-7-9.  node 10 gives the outer snarl (1,9) a second traversal, so (2,7) is
        its child rather than a top-level site.  the A-P/Q-B insertion hangs off (2,7) and the
        reference never touches it, so it becomes a gref fragment sitting two snarls deep in the
        graph.  vg counts LV within each reference contig, so the P/Q bubble inside that fragment
        comes out of deconstruct at LV=0 -- top level of its own contig -- and survives the same
        `vcfbub --max-level 0` pass the base contigs get.  its PS still names (2,7) on the base
        contig, which is what records that the fragment is nested at all.  a shallower graph (the
        yeast test, for one) puts its fragments directly under a top-level bubble and so does not
        cover the case where the containing bubble is itself nested.
        """
        import random
        random.seed(23)
        def seq(length):
            return ''.join(random.choice('ACGT') for _ in range(length))
        node_seq = {'1': seq(200), '2': seq(100), '3': seq(1), '7': seq(100), '9': seq(200),
                    '10': seq(100), 'A': seq(200), 'P': 'A', 'Q': 'C', 'B': seq(200)}
        edges = [('1', '2'), ('1', '10'), ('10', '9'), ('2', '3'), ('3', '7'), ('2', 'A'),
                 ('A', 'P'), ('A', 'Q'), ('P', 'B'), ('Q', 'B'), ('B', '7'), ('7', '9')]
        walks = [('REF', ['1', '2', '3', '7', '9']),
                 ('S1', ['1', '2', 'A', 'P', 'B', '7', '9']),
                 ('S2', ['1', '2', 'A', 'Q', 'B', '7', '9']),
                 ('S3', ['1', '10', '9'])]
        with open(gfa_path, 'w') as gfa_file:
            # RS marks REF reference-sense, the way cactus's own graphs arrive
            gfa_file.write('H\tVN:Z:1.1\tRS:Z:REF\n')
            for node, node_str in node_seq.items():
                gfa_file.write('S\t{}\t{}\n'.format(node, node_str))
            for src, dest in edges:
                gfa_file.write('L\t{}\t+\t{}\t+\t0M\n'.format(src, dest))
            for sample, path in walks:
                gfa_file.write('W\t{}\t0\tchr1\t0\t{}\t{}\n'.format(
                    sample, sum(len(node_seq[node]) for node in path),
                    ''.join('>' + node for node in path)))

    def _gref_sequences(self, graph_path, gref_sample):
        """ {(contig, start): sequence} of the gref paths in a graph, start being the offset of a
        piece of a path that was cut down to the graph (its subrange), and 0 for a whole one """
        fasta = subprocess.check_output(['vg', 'paths', '-x', graph_path, '-F', '-S', gref_sample]).decode('utf-8')
        chunks, name = {}, None
        for line in fasta.split('\n'):
            if line.startswith('>'):
                name = line[1:].split()[0]
                chunks[name] = []
            elif line.strip():
                chunks[name].append(line.strip())
        name_re = re.compile(r'^{}#\d+#(.+?)(?:\[(\d+)(?:-\d+)?\])?$'.format(re.escape(gref_sample)))
        sequences = {}
        for name, name_chunks in chunks.items():
            match = name_re.match(name)
            self.assertIsNotNone(match, 'unexpected gref path name {}'.format(name))
            sequences[(match.group(1), int(match.group(2) or 0))] = ''.join(name_chunks)
        return sequences

    def _check_gref_projection(self, source_graph, target_graph, target_vcfs, gref_sample):
        """ check the gref paths of target_graph, cut down from those of source_graph (--gref with
        several types): every piece is the source path's sequence at its offset, no two pieces of
        a contig overlap, and the target's gref VCFs are in the source's coordinates -- every REF
        is the source contig's sequence at its POS, and every ##contig the source contig's length.
        returns the number of pieces """
        whole = {}
        for (contig, start), sequence in self._gref_sequences(source_graph, gref_sample).items():
            # the paths are whole in the graph they were computed on
            self.assertEqual(start, 0)
            whole[contig] = sequence
        pieces = self._gref_sequences(target_graph, gref_sample)
        self.assertGreater(len(pieces), 0)
        piece_end = {}
        for (contig, start), sequence in sorted(pieces.items()):
            self.assertIn(contig, whole)
            self.assertEqual(whole[contig][start:start + len(sequence)], sequence,
                             'gref piece {}[{}] is not the source contig\'s sequence there'.format(contig, start))
            self.assertGreaterEqual(start, piece_end.get(contig, 0))
            piece_end[contig] = start + len(sequence)
        for vcf_path in target_vcfs:
            rows = subprocess.check_output(['bcftools', 'query', '-f', '%CHROM\\t%POS\\t%REF\\n', vcf_path]).decode('utf-8')
            for row in rows.split('\n'):
                if row:
                    chrom, pos, ref = row.split('\t')
                    self.assertEqual(whole[chrom][int(pos) - 1:int(pos) - 1 + len(ref)], ref,
                                     '{}: REF at {}:{} is not the source gref sequence'.format(vcf_path, chrom, pos))
            header = subprocess.check_output(['bcftools', 'view', '-h', vcf_path]).decode('utf-8')
            for match in re.finditer(r'##contig=<ID=([^,>]+),length=(\d+)>', header):
                self.assertEqual(int(match.group(2)), len(whole[match.group(1)]),
                                 '{}: ##contig {} does not have the source length'.format(vcf_path, match.group(1)))
        return len(pieces)

    def _write_nested_gref_vg(self, work_dir, with_gref=True):
        """ the graph of _write_nested_gref_gfa as chr1.vg in work_dir, with gref paths computed on it
        as compute_gref_paths does, unless with_gref is False.  returns its path """
        gfa_path = os.path.join(work_dir, 'chr1.gfa')
        self._write_nested_gref_gfa(gfa_path)
        base_vg_path = os.path.join(work_dir, 'chr1.base.vg')
        with open(base_vg_path, 'wb') as vg_file:
            subprocess.check_call(['vg', 'convert', '-g', gfa_path, '-p'], stdout=vg_file)
        vg_path = os.path.join(work_dir, 'chr1.vg')
        if with_gref:
            with open(vg_path, 'wb') as vg_file:
                subprocess.check_call(['vg', 'paths', '-x', base_vg_path, '-u', '-Q', 'REF', '--min-gref-len', '50'],
                                      stdout=vg_file)
        else:
            os.rename(base_vg_path, vg_path)
        return vg_path

    def testGrefBypassLocal(self):
        """ in bypass mode nothing computes gref paths: the graphs have the ones they were made with,
        and --gref names the first type given that has them.  a graph that has none is refused
        rather than given an empty .gref VCF, and so is a --gref type of which no graph is given, and
        one whose graphs have none, though a later type's do """
        binariesMode = 'local'
        work_dir = os.path.join(self.tempDir, 'gref-bypass')
        os.makedirs(work_dir)
        vg_path = self._write_nested_gref_vg(work_dir, with_gref=False)
        def run_join(tag, args):
            join_cmd = ['cactus-graphmap-join', self._job_store(binariesMode) + '-gref-bypass-' + tag,
                        '--outDir', os.path.join(work_dir, 'join-' + tag), '--outName', 'gb',
                        '--reference', 'REF', '--binariesMode', binariesMode, '--workDir', self.tempDir,
                        '--maxCores', '4', '--retryCount', '0'] + args
            return subprocess.run(join_cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE)

        # a graph made without --gref
        result = run_join('none', ['--vgFull', vg_path, '--vcf', 'full', '--gref', 'full'])
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('no graph reference paths', result.stderr.decode('utf-8'))

        # a --gref type with no graph of it or after it
        result = run_join('type', ['--vgFull', vg_path, '--vcf', 'full', '--gref', 'clip'])
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('names no graph type given', result.stderr.decode('utf-8'))

        # a --gref type whose graphs lack them, though a later type's have them.  no .gref VCF is made
        # from the full graph here, but the clip graph's takes its contig lengths (and FASTA) from it
        clip_dir = os.path.join(work_dir, 'clip')
        os.makedirs(clip_dir)
        clip_vg_path = self._write_nested_gref_vg(clip_dir)
        result = run_join('first', ['--vgFull', vg_path, '--vgClip', clip_vg_path, '--vcf', 'clip', '--gref', 'full'])
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('no graph reference paths', result.stderr.decode('utf-8'))

        # the graphs of the --gref type give every .gref VCF of the run its contig lengths (and its
        # FASTA): a clip graph that has lost the end of a fragment still gives its whole length.  the
        # end is cut off with a BED interval, which takes no node with it
        frag_lengths = dict(line.split('\t') for line in subprocess.check_output(
            ['vg', 'paths', '-x', clip_vg_path, '-E', '-S', 'gref_REF']).decode('utf-8').split('\n')
                            if '_alt\t' in line)
        frag, frag_len = max(frag_lengths.items(), key=lambda kv: int(kv[1]))
        cut_dir = os.path.join(work_dir, 'cut')
        os.makedirs(cut_dir)
        cut_bed_path = os.path.join(cut_dir, 'cut.bed')
        with open(cut_bed_path, 'w') as cut_bed:
            cut_bed.write('{}\t{}\t{}\n'.format(frag, int(frag_len) - 100, frag_len))
        cut_vg_path = os.path.join(cut_dir, 'chr1.vg')
        with open(cut_vg_path, 'wb') as cut_vg:
            subprocess.check_call(['clip-vg', clip_vg_path, '-e', 'REF', '-b', cut_bed_path], stdout=cut_vg,
                                  stderr=subprocess.DEVNULL)
        cut_paths = subprocess.check_output(['vg', 'paths', '-x', cut_vg_path, '-L']).decode('utf-8').split()
        self.assertIn('{}[0-{}]'.format(frag, int(frag_len) - 100), cut_paths)
        result = run_join('lengths', ['--vgFull', clip_vg_path, '--vgClip', cut_vg_path, '--vcf', 'full', 'clip',
                                      '--gref', 'full'])
        self.assertEqual(result.returncode, 0, result.stderr.decode('utf-8')[-2000:])
        def contig_lines(vcf_path):
            header = subprocess.check_output(['bcftools', 'view', '-h', vcf_path]).decode('utf-8')
            return [line for line in header.split('\n') if line.startswith('##contig')]
        full_contigs = contig_lines(os.path.join(work_dir, 'join-lengths', 'gb.full.gref.vcf.gz'))
        self.assertIn('##contig=<ID={},length={}>'.format(frag.split('#')[2], frag_len), full_contigs)
        self.assertEqual(contig_lines(os.path.join(work_dir, 'join-lengths', 'gb.gref.vcf.gz')), full_contigs)

    def _vcf_contigs_with_records(self, vcf_path):
        """ the set of CHROMs that actually carry at least one record """
        query = subprocess.check_output('bcftools query -f "%CHROM\\n" {}'.format(vcf_path), shell=True)
        return set(query.decode('utf-8').split())

    def testGrefNestedVcfLocal(self):
        """ --gref on a deliberately deeply-nested graph: flattening the .gref VCF must not empty out
        a gref fragment, the .gref VCF and the reference's must split the graph's sites between them,
        and the graph must be able to deconstruct itself against the gref sample.  the graph comes
        in with --vgFull, with its gref paths made as compute_gref_paths makes them """
        binariesMode = 'local'
        work_dir = os.path.join(self.tempDir, 'gref-nested')
        os.makedirs(work_dir)
        vg_path = self._write_nested_gref_vg(work_dir)

        out_dir = os.path.join(work_dir, 'join')
        join_cmd = ['cactus-graphmap-join', self._job_store(binariesMode) + '-gref',
                    '--vgFull', vg_path, '--outDir', out_dir, '--outName', 'gt',
                    '--reference', 'REF', '--vcf', 'full', '--gref', 'full', '--gbz', 'full',
                    '--clip', '0', '--filter', '0',
                    '--binariesMode', binariesMode, '--logInfo',
                    '--workDir', self.tempDir, '--maxCores', '4']
        # vcfwave ships in the docker image but not the binary release, so only cover that path
        # (which flattens the gref VCF by a second, independent route) when the tool is around
        do_wave = shutil.which('vcfwave') is not None
        if do_wave:
            join_cmd += ['--vcfwave']
        subprocess.check_call(join_cmd)

        # the gref outputs carry their graph type, as the VCFs do: full, here
        main_raw_path = os.path.join(out_dir, 'gt.full.raw.vcf.gz')
        raw_path = os.path.join(out_dir, 'gt.full.gref.raw.vcf.gz')
        bub_path = os.path.join(out_dir, 'gt.full.gref.vcf.gz')

        # guard the fixture itself: if this graph ever stops putting a gref fragment below the top
        # level, the test still passes everything below while covering nothing.  vg counts LV
        # within each reference contig, so a fragment's own sites are LV=0 however deeply the
        # bubble holding them is nested -- what marks the fragment as nested is its PS naming a
        # base-contig site that is itself nested.  those are in the reference's VCF
        level_of = {}
        gref_parents = []
        for vcf_path in [main_raw_path, raw_path]:
            rows = subprocess.check_output(
                'bcftools query -f "%CHROM\\t%ID\\t%INFO/LV\\t%INFO/PS\\n" {}'.format(vcf_path),
                shell=True).decode('utf-8')
            for row in rows.split('\n'):
                fields = row.split('\t')
                if len(fields) != 4:
                    continue
                chrom, snarl_id, level, parent = fields
                level_of[snarl_id] = level
                if chrom.endswith('_alt'):
                    gref_parents.append(parent)
        deep_gref = [parent for parent in gref_parents
                     if level_of.get(parent, '').isdigit() and int(level_of[parent]) >= 1]
        self.assertGreater(len(deep_gref), 0)

        # the .gref VCF has the fragments' sites and nothing else, and flattening drops nested sites
        # but must never leave a fragment with no records at all when the raw VCF had some
        raw_contigs = self._vcf_contigs_with_records(raw_path)
        self.assertGreater(len(raw_contigs), 0)
        for contig in raw_contigs:
            self.assertRegex(contig, r'_\d+_alt$')
        self.assertEqual(self._vcf_contigs_with_records(bub_path), raw_contigs)
        if do_wave:
            self.assertEqual(self._vcf_contigs_with_records(os.path.join(out_dir, 'gt.full.gref.wave.vcf.gz')),
                             raw_contigs)

        # the graph keeps the gref sample reference-sense, so it can be deconstructed against it, and
        # what that gives is the reference's VCF and the .gref VCF together: the sites on the copy of
        # the reference are the reference's own
        gbz_path = os.path.join(out_dir, 'gt.full.gbz')
        gbz_vcf = subprocess.check_output(['vg', 'deconstruct', gbz_path, '-P', 'gref_REF', '-C', '-a']).decode('utf-8')
        def sites(vcf_text):
            return sorted(tuple(line.split('\t')[i] for i in [0, 1, 3, 4])
                          for line in vcf_text.split('\n') if line and not line.startswith('#'))
        split_vcf = ''.join(subprocess.check_output(['bcftools', 'view', '-H', vcf_path]).decode('utf-8')
                            for vcf_path in [main_raw_path, raw_path])
        self.assertEqual(sites(gbz_vcf), sites(split_vcf))

    def _test_vg_bypass(self, binariesMode, expect_gref=False):
        """Test that --vgClip/--vgFilter bypass produces equivalent indexes to the original run.
        expect_gref says the graphs have gref paths, from a run with --gref: they keep them, and
        --gref clip gets the clip graph's .gref VCF from them again """
        import glob
        import re

        join_path = os.path.join(self.tempDir, 'join')
        bypass_path = os.path.join(self.tempDir, 'bypass')

        # Collect the clip chrom VG files from the previous run
        chrom_dir = os.path.join(join_path, 'yeast.chroms')
        clip_vgs = sorted(glob.glob(os.path.join(chrom_dir, '*.vg')))
        # Filter out .full.vg and .d*.vg files to get only clip VGs
        clip_vgs = [f for f in clip_vgs if not re.search(r'\.(full|d\d+)\.vg$', f)]
        self.assertGreater(len(clip_vgs), 0)

        # Also collect filter VGs
        filter_vgs = sorted(glob.glob(os.path.join(chrom_dir, '*.d2.vg')))
        self.assertGreater(len(filter_vgs), 0)

        cactus_opts = ['--binariesMode', binariesMode, '--logInfo', '--workDir', self.tempDir, '--maxCores', '4']

        # Run cactus-graphmap-join with --vgClip and --vgFilter bypass
        bypass_cmd = ['cactus-graphmap-join', self._job_store(binariesMode) + '-bypass',
                      '--vgClip'] + clip_vgs + ['--vgFilter'] + filter_vgs + [
                      '--outDir', bypass_path, '--outName', 'yeast',
                      '--reference', 'S288C', 'DBVPG6044',
                      '--gbz', 'clip', 'filter', '--gfa', 'clip',
                      '--vcf', 'clip',
                      '--indexCores', '4'] + cactus_opts
        if expect_gref:
            bypass_cmd += ['--gref', 'clip']
        subprocess.check_call(bypass_cmd)

        # Compare GBZ stats: bypass clip GBZ should match original clip GBZ
        orig_clip_nodes = int(subprocess.check_output(
            ['vg', 'stats', '-N', os.path.join(join_path, 'yeast.gbz')]).strip())
        bypass_clip_nodes = int(subprocess.check_output(
            ['vg', 'stats', '-N', os.path.join(bypass_path, 'yeast.gbz')]).strip())
        self.assertEqual(orig_clip_nodes, bypass_clip_nodes)

        orig_clip_edges = int(subprocess.check_output(
            ['vg', 'stats', '-E', os.path.join(join_path, 'yeast.gbz')]).strip())
        bypass_clip_edges = int(subprocess.check_output(
            ['vg', 'stats', '-E', os.path.join(bypass_path, 'yeast.gbz')]).strip())
        self.assertEqual(orig_clip_edges, bypass_clip_edges)

        # Compare filter GBZ stats
        orig_filter_nodes = int(subprocess.check_output(
            ['vg', 'stats', '-N', os.path.join(join_path, 'yeast.d2.gbz')]).strip())
        bypass_filter_nodes = int(subprocess.check_output(
            ['vg', 'stats', '-N', os.path.join(bypass_path, 'yeast.d2.gbz')]).strip())
        self.assertEqual(orig_filter_nodes, bypass_filter_nodes)

        # Compare GFA sizes (should be identical)
        orig_gfa_size = os.path.getsize(os.path.join(join_path, 'yeast.gfa.gz'))
        bypass_gfa_size = os.path.getsize(os.path.join(bypass_path, 'yeast.gfa.gz'))
        self.assertEqual(orig_gfa_size, bypass_gfa_size)

        # Compare VCF: bypass clip VCF should have roughly the same number of records
        orig_vcf_records = int(subprocess.check_output(
            'bcftools view -H {} | wc -l'.format(os.path.join(join_path, 'yeast.vcf.gz')),
            shell=True).strip())
        bypass_vcf_records = int(subprocess.check_output(
            'bcftools view -H {} | wc -l'.format(os.path.join(bypass_path, 'yeast.vcf.gz')),
            shell=True).strip())
        self.assertEqual(orig_vcf_records, bypass_vcf_records)

        if expect_gref:
            # the gref paths come through reference-sense, and give the same .gref VCF
            for gbz_name in ['yeast.gbz', 'yeast.d2.gbz']:
                gbz_path = os.path.join(bypass_path, gbz_name)
                ref_sense = subprocess.check_output(['vg', 'paths', '-x', gbz_path, '-L', '-R']).decode('utf-8').split()
                self.assertTrue(any(p.startswith('gref_S288C#') for p in ref_sense))
                hap_sense = subprocess.check_output(['vg', 'paths', '-x', gbz_path, '-L', '-H']).decode('utf-8').split()
                self.assertEqual([p for p in hap_sense if p.startswith('gref_')], [])
            def records(vcf_path):
                return subprocess.check_output(['bcftools', 'view', '-H', vcf_path])
            self.assertEqual(records(os.path.join(bypass_path, 'yeast.gref.vcf.gz')),
                             records(os.path.join(join_path, 'yeast.gref.vcf.gz')))

    def _check_pgrealign(self, binariesMode, references):
        """ the reports of a cactus-pangenome run with --pgrealign, which realigned the tandem repeats it
        found on the reference itself (pgrealign catalog with trfind and TRF), then cactus-graphmap-join
        --pgrealign on two of its chromosome graphs, with a BED of targets.  The full phase fails the
        join unless every path spells what it did before (pgrealignVerify, see pgrealign_verify), so
        what is left to check here is that it realigned something, and reported what it did """
        import glob
        import gzip
        import json
        import tarfile

        join_path = os.path.join(self.tempDir, 'join')
        raw_vgs = sorted(glob.glob(os.path.join(join_path, 'chrom-alignments', '*.raw.vg')))
        self.assertGreater(len(raw_vgs), 2)
        chroms = [os.path.basename(p)[:-len('.raw.vg')] for p in raw_vgs]

        def read_stats(stats_dir):
            with open(os.path.join(stats_dir, 'pgrealign-stats.tsv')) as stats_file:
                header = stats_file.readline().lstrip('#').split()
                return {line.split('\t')[0]: dict(zip(header, line.rstrip('\n').split('\t'))) for line in stats_file}

        # every chromosome, on the tandem repeats pgrealign catalog found.  a graph with no reference
        # path (an unplaced bin) is passed through, as no contigs
        stats_dir = os.path.join(join_path, 'yeast.stats')
        rows = read_stats(stats_dir)
        self.assertEqual(sorted(rows), sorted(chroms))
        self.assertGreater(sum(int(row['contigs']) for row in rows.values()), 2)
        self.assertGreater(sum(int(row['realigned']) for row in rows.values()), 100)
        catalogs = {}
        for chrom, row in rows.items():
            with tarfile.open(os.path.join(stats_dir, 'pgrealign.{}.tar.gz'.format(chrom))) as archive:
                names = set(archive.getnames())
                summary = json.load(archive.extractfile('{}.pgrealign/summary.json'.format(chrom)))
                if row['contigs'] == '0':
                    continue
                for name in ['catalog.bed.gz', 'regions.tsv.gz']:
                    self.assertIn('{}.pgrealign/{}'.format(chrom, name), names)
                with gzip.open(archive.extractfile('{}.pgrealign/catalog.bed.gz'.format(chrom)), 'rt') as catalog:
                    catalogs[chrom] = [line.split('\t')[:3] for line in catalog if not line.startswith('#')]
            # strf finds the short repeats that trfind cannot
            self.assertIn('strf/STR', summary['catalog']['records_by_source_class'])
            self.assertEqual((int(row['length_before']), int(row['length_after'])),
                             (summary['length_before'], summary['length_after']))
            if int(row['realigned']):
                self.assertGreater(int(row['nodes_added']), 0)
            else:
                self.assertEqual(row['length_before'], row['length_after'])

        # two chromosomes, on a plain BED: the first one's catalogue above, and nothing on the second
        bed_chroms = [c for c in chroms if c in catalogs][:2]
        bed_path = os.path.join(self.tempDir, 'pgrealign-targets.bed')
        with open(bed_path, 'w') as bed_file:
            for fields in catalogs[bed_chroms[0]]:
                bed_file.write('\t'.join(fields) + '\n')
        out_path = os.path.join(self.tempDir, 'pgrealign-bed')
        subprocess.check_call(['cactus-graphmap-join', self._job_store(binariesMode) + '-pgrealign-bed',
                               '--vg'] + [raw_vgs[chroms.index(c)] for c in bed_chroms] +
                              ['--outDir', out_path, '--outName', 'yeast', '--reference'] + references +
                              ['--gbz', 'clip', '--pgrealign', bed_path, '--binariesMode', binariesMode,
                               '--logInfo', '--workDir', self.tempDir, '--maxCores', '4', '--indexCores', '4'])
        rows = read_stats(os.path.join(out_path, 'yeast.stats'))
        self.assertEqual(sorted(rows), sorted(bed_chroms))
        self.assertEqual(int(rows[bed_chroms[0]]['targets']), len(catalogs[bed_chroms[0]]))
        self.assertGreater(int(rows[bed_chroms[0]]['realigned']), 0)
        self.assertEqual((rows[bed_chroms[1]]['targets'], rows[bed_chroms[1]]['realigned']), ('0', '0'))

        # the realigned graph depends on the input and the config alone: the same join with half the
        # realign workers and, where the machine has the memory, more of it for the regions realign aligns
        # at once, writes the same regions, packages and alignments, and the same graph
        from toil import physicalMemory
        again_path = os.path.join(self.tempDir, 'pgrealign-bed-again')
        resources = ['--maxCores', '4', '--indexCores', '2']
        if physicalMemory() >= 16 * 2**30:
            resources += ['--defaultMemory', '12G']
        subprocess.check_call(['cactus-graphmap-join', self._job_store(binariesMode) + '-pgrealign-bed-again',
                               '--vg'] + [raw_vgs[chroms.index(c)] for c in bed_chroms] +
                              ['--outDir', again_path, '--outName', 'yeast', '--reference'] + references +
                              ['--gbz', 'clip', '--pgrealign', bed_path, '--binariesMode', binariesMode,
                               '--logInfo', '--workDir', self.tempDir] + resources)
        for chrom in bed_chroms:
            self.assertEqual(pgrealign_tables(out_path, chrom), pgrealign_tables(again_path, chrom))
        self.assertEqual(file_sha256(os.path.join(out_path, 'yeast.gbz')),
                         file_sha256(os.path.join(again_path, 'yeast.gbz')))

    def _check_centrolign(self, binariesMode, references):
        """ cactus-graphmap-join --pgrealign --centrolign on two of the chromosome graphs of a
        cactus-pangenome run, with a BED of one target for centrolign: chrVIII's CUP1 array, a tandem
        repeat long enough for each haplotype's copy of it to be found.  pgrealign leaves the target
        to centrolign and realigns the rest.  The full phase fails the join unless every path spells
        what it did before, after each of the two (pgrealignVerify, centrolignVerify), so what is
        left to check here is that centrolign aligned the target, and reported what it did.

        A haplotype's ends stay on the nodes that half the array's haplotypes visit (pgrealign extract's
        trim-shared, in centrolignExtractOptions).  Here only four haplotypes reach the array and two
        hold a copy of it, one of them on such nodes from end to end, which would leave nothing to
        align: so the nodes that all four visit are the ones kept, and both copies are aligned """
        import json
        import tarfile

        join_path = os.path.join(self.tempDir, 'join')
        chroms = ['chrI', 'chrVIII']
        bed_path = os.path.join(self.tempDir, 'centrolign-targets.bed')
        with open(bed_path, 'w') as bed_file:
            bed_file.write('chrVIII\t205000\t240000\n')
        config_path = os.path.join(self.tempDir, 'config.centrolign.xml')
        xml_root = ET.parse('src/cactus/cactus_progressive_config.xml').getroot()
        join_elem = xml_root.find('graphmap_join')
        self.assertIn('--trim-shared 0.5', join_elem.attrib['centrolignExtractOptions'])
        join_elem.attrib['centrolignExtractOptions'] = join_elem.attrib['centrolignExtractOptions'].replace(
            '--trim-shared 0.5', '--trim-shared 1')
        ET.ElementTree(xml_root).write(config_path)
        out_path = os.path.join(self.tempDir, 'centrolign-bed')
        subprocess.check_call(['cactus-graphmap-join', self._job_store(binariesMode) + '-centrolign-bed', '--vg'] +
                              [os.path.join(join_path, 'chrom-alignments', c + '.raw.vg') for c in chroms] +
                              ['--outDir', out_path, '--outName', 'yeast', '--reference'] + references +
                              ['--gbz', 'full', '--pgrealign', '--centrolign', bed_path, '--configFile', config_path,
                               '--centrolignMaxGroup', '0', '--binariesMode', binariesMode, '--logInfo', '--workDir', self.tempDir,
                               '--maxCores', '4', '--indexCores', '4'])
        self.assertTrue(os.path.isfile(os.path.join(out_path, 'yeast.full.gbz')))

        def read_stats(name):
            with open(os.path.join(out_path, 'yeast.stats', name)) as stats_file:
                header = stats_file.readline().lstrip('#').split()
                return {line.split('\t')[0]: dict(zip(header, line.rstrip('\n').split('\t'))) for line in stats_file}

        rows = read_stats('centrolign-stats.tsv')
        self.assertEqual(sorted(rows), chroms)
        # nothing to do on the chromosome without a target
        self.assertEqual((rows['chrI']['targets'], rows['chrI']['aligned']), ('0', '0'))
        self.assertEqual(rows['chrI']['length_before'], rows['chrI']['length_after'])
        # the target is one region, whose alleles centrolign aligned
        row = rows['chrVIII']
        self.assertEqual((row['targets'], row['regions_ok'], row['extract_ok'], row['aligned'], row['not_aligned']),
                         ('1', '1', '1', '1', '0'))
        self.assertGreaterEqual(int(row['alleles']), 2)
        self.assertGreater(int(row['nodes_added']), 0)
        with tarfile.open(os.path.join(out_path, 'yeast.stats', 'centrolign.chrVIII.tar.gz')) as archive:
            names = set(archive.getnames())
            summary = json.load(archive.extractfile('chrVIII.centrolign/summary.json'))
        for name in ['regions.tsv.gz', 'msas.jsonl.gz', 'extract/packages.tsv']:
            self.assertIn('chrVIII.centrolign/' + name, names)
        self.assertEqual(summary['centrolign'], {'ok': 1})
        # and their ends were left on the nodes every haplotype visits
        self.assertGreater(summary['extract']['shared']['cut_bp'], 0)
        self.assertEqual(summary['extract']['shared']['all_shared'], 0)
        self.assertEqual(summary['centrolign_alleles'], int(row['alleles']))
        self.assertEqual(sum(sum(groups) for groups in summary['centrolign_groups']), int(row['alleles']))
        self.assertEqual((summary['length_before'], summary['length_after']),
                         (int(row['length_before']), int(row['length_after'])))

        # pgrealign ran first, on both chromosomes, and centrolign started from the graphs it wrote
        pg_rows = read_stats('pgrealign-stats.tsv')
        self.assertEqual(sorted(pg_rows), chroms)
        for chrom in chroms:
            self.assertGreater(int(pg_rows[chrom]['realigned']), 0)
            self.assertEqual(pg_rows[chrom]['length_after'], rows[chrom]['length_before'])

    def testYeastPangenomeMgSplitLocal(self):
        """ Run the pangenome pipeline on yeast with --mgSplit and wholeGenomeRef="0" in
        <graphmap_split>, so that each chromosome's graph is built on that chromosome's reference
        only, with rgfa-zip (zipAlleles) on, as it is by default.

        testYeastPangenomeSplitLocal covers --mgSplit's default whole-genome reference, which takes
        a different route through the export (the whole-genome graph only reaches its final path
        after the separation pass).  This covers the original form: the zip is skipped on the reference-only
        first pass and runs on each all-sample chromosome graph, which is exported as it was zipped,
        so the bp each zip logs must be exactly the non-reference bp its chromosome's graph lost.

        It also realigns the tandem repeats with --pgrealign (_check_pgrealign), and one of them with
        --centrolign (_check_centrolign).  The graph checks it shares with the other yeast tests are
        ranges that the realignment stays within. """
        name = "local"
        self._run_yeast_pangenome(name, mgSplit=True, wholeGenomeRef=False, pgrealign=True)

        # check the output
        self._check_yeast_pangenome(name, other_ref='DBVPG6044', expect_odgi=True, expect_haplo=False, expect_unchopped_gfa=True)
        join_path = os.path.join(self.tempDir, 'join')
        self._check_chrom_zip_output(join_path)
        mg_dir = os.path.join(join_path, 'chrom-minigraph')
        chroms = [f[:-len('.sv.gfa.gz')] for f in os.listdir(mg_dir) if f.endswith('.sv.gfa.gz')]
        # only the chromosome graphs: a zip of the reference-only first pass would add a summary line
        self._check_zip_log(self._yeast_log_path(), chroms,
                            graphs={chrom: (os.path.join(mg_dir, chrom + '.sv.unzipped.gfa.gz'),
                                            os.path.join(mg_dir, chrom + '.sv.gfa.gz')) for chrom in chroms})

        # its tandem repeats were realigned with pgrealign
        self._check_pgrealign(name, ['S288C', 'DBVPG6044'])

        # and a tandem repeat with centrolign
        self._check_centrolign(name, ['S288C', 'DBVPG6044'])

    def testYeastPangenomeSplitLocal(self):
        """ Run pangenome pipeline (including contig splitting!) on yeast dataset using cactus-pangenome.

        Uses --mgSplit, which by default builds each chromosome's graph on the whole reference
        (<graphmap_split wholeGenomeRef>): it runs everything the chromosome-only form does and adds
        the whole-genome reference substitution and the separation pass that undoes it, so it is the
        stricter of the two to keep in CI.  rgfa-zip (zipAlleles, on by default) runs on each
        chromosome's graph with zipWalks="gaf": every genome is mapped to that graph before it is
        zipped, which in this mode is the whole-reference graph (less what <graphmap_split
        pruneOtherContigs> took off the other chromosomes) that the separation pass later cuts down,
        so the walks GAF has to match that graph and not the cut-down one. """
        name = "local"
        self._run_yeast_pangenome(name, mgSplit=True, gref=True, vcfL=0.95, zipWalks='gaf')

        # check the output
        self._check_yeast_pangenome(name, other_ref='DBVPG6044', expect_odgi=True, expect_haplo=True, expect_unchopped_gfa=True, expect_gref=True, vcfL=0.95)
        self._check_pruned_chrom_minigraphs(os.path.join(self.tempDir, 'join'))
        self._check_chrom_zip_output(os.path.join(self.tempDir, 'join'), walks=True)
        mg_dir = os.path.join(self.tempDir, 'join', 'chrom-minigraph')
        self._check_zip_log(self._yeast_log_path(), [f[:-len('.sv.gfa.gz')] for f in os.listdir(mg_dir) if f.endswith('.sv.gfa.gz')])

        # Test bypass re-indexing with --vgClip and --vgFilter
        self._test_vg_bypass(name, expect_gref=True)


if __name__ == '__main__':
    unittest.main()
