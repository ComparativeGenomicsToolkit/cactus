from setuptools import setup, find_packages
import os, sys
import subprocess

# FIXME this is duplicated in makefile, we need to sort this out
versionFile = "src/cactus/shared/version.py"
if os.path.exists(versionFile):
    os.remove(versionFile)
# following the abovr
readmeFile = "src/cactus/updating-alignment/src/cactus/update/readme.md"
if os.path.exists(readmeFile):
    os.remove(readmeFile)
git_commit = subprocess.check_output(['git', 'rev-parse', 'HEAD'], encoding="ascii").strip()
with open(versionFile, 'w') as versionFH:
    versionFH.write("cactus_commit = '%s'\n" % git_commit)

setup(
    name = "Cactus",
    version = "4.0.0",
    author = "Benedict Paten",
    package_dir = {'': 'src'},
    packages = find_packages(where='src'),
    include_package_data = True,
    package_data = {
        'cactus': ['*_config.xml', '*.knm']
    },
    # We use the __file__ attribute so this package isn't zip_safe.
    zip_safe = False,

    python_requires = '>=3.10',

    install_requires = [
        'sonlib @ file:./submodules/sonLib',
        # for --pgrealign, which also needs the trfind, trf and abpoa binaries that make builds
        'pgrealign @ file:./submodules/pgrealign',
        'decorator',
        'networkx>=2,!=2.8.1',
        'pytest',
        'biopython',
        'pysam',
        # for the telomere anchors of pangenome alignment (refmap/telomere_anchors.py)
        'edlib'],

    entry_points= {
        'console_scripts': ['cactus = cactus.progressive.cactus_progressive:main',
                            'cactus-preprocess = cactus.preprocessor.cactus_preprocessor:main',
                            'cactus-prepare = cactus.progressive.cactus_prepare:main',
                            'cactus-prepare-toil = cactus.progressive.cactus_prepare:main_toil',
                            'cactus-blast = cactus.blast.cactus_blast:main',
                            'cactus-hspz = cactus.paf.cactus_hspz:main',
                            'cactus-refmap = cactus.refmap.cactus_refmap:main',
                            'cactus-minigraph = cactus.refmap.cactus_minigraph:main',
                            'cactus-graphmap = cactus.refmap.cactus_graphmap:main',
                            'cactus-graphmap-split = cactus.refmap.cactus_graphmap_split:main',
                            'cactus-graphmap-join = cactus.refmap.cactus_graphmap_join:main',
                            'cactus-align = cactus.setup.cactus_align:main',
                            'cactus-validate = cactus.hal.cactus_validate:main',
                            'cactus-align-batch = cactus.setup.cactus_align:main_batch',
                            'cactus-update-prepare = cactus.update.cactus_update_prepare:main',
                            'cactus-hal2seqfile = cactus.update.cactus_hal2seqfile:main',
                            'cactus-terra-helper = cactus.progressive.cactus_terra_helper:main',
                            'cactus-hal2maf = cactus.maf.cactus_hal2maf:main',
                            'cactus-hal2chains = cactus.maf.cactus_hal2chains:main',
                            'cactus-maf2bigmaf = cactus.maf.cactus_maf2bigmaf:main',
                            'cactus-phast = cactus.maf.cactus_phast:main',
                            'cactus-pangenome = cactus.refmap.cactus_pangenome:main',
                            'cactus-panpatch = cactus.refmap.cactus_panpatch:main',
                            'cactus-hal2fasta = cactus.progressive.cactus_prepare:main_hal2fasta',
                            'cactus-halAppendSubtrees = cactus.progressive.cactus_prepare:main_hal_append_subtrees']},)
