# Progressive Cactus

Progressive Cactus is included in the [Cactus Software Package](../README.md).  It can be used to align hundreds of vertebrate genomes.  A phylogenetic tree is required as input in order to define the progressive decomposition. For aligning samples from the *same* species, use the [Minigraph-Cactus](./pangenome.md) pipeline instead. 

Please cite the [Progressive Cactus paper](https://doi.org/10.1038/s41586-020-2871-y) when using Cactus.

Please cite the [HAL paper](https://doi.org/10.1093/bioinformatics/btt128) when using HAL tools. 

## Table of Contents

* [Progressive Cactus Data](#progressive-cactus-data)
* [Quick-start](#quick-start)
* [Interface](#interface)
*    * [Masking](#masking)
*    * [Adjusting Sensitivity](#adjusting-sensitivity)
* [Using the HAL Output](#using-the-hal-output)
     * [Validating the Output](#validating-the-output)
     * [HAL Compression](#hal-compression)
     * [MAF Export](#maf-export)
     * [Conservation Scores](#conservation-scores)
     * [Chains Export](#chains-export)
* [Using Docker](#using-docker)
* [Running in the Cloud](#running-on-the-cloud)
* [Running on a Cluster](#running-on-a-cluster)
* [Running Step-by-step](#running-step-by-step)
* [Running on Terra or Cromwell](#running-on-terra-or-cromwell)
* [Running with SnakeMake](#running-with-snakemake)
* [Updating Alignments](#updating-alignments)
* [GPU Acceleration](#gpu-acceleration)
* [FastGA](#fastga)
* [Advanced Configuration](#advanced-configuration)
* [Pre-Alignment Checklist](#pre-alignment-checklist)
* [Frequently Asked Questions](#frequently-asked-questions)

## Progressive Cactus Data

* Some Progressive Cactus data including the [Zoonomia](https://zoonomiaproject.org/) alignments can be found [here](https://cglgenomics.ucsc.edu/data/cactus/).

## Quick Start

A small test example is included in `cactus/examples/evolverMammals.txt`.  To align these genomes, install the [latest release](https://github.com/ComparativeGenomicsToolkit/cactus/releases) and run from the cactus directory:

```
cactus ./js ./examples/evolverMammals.txt ./evolverMammals.hal
```

The alignment can be inspected with
```
halStats ./evolverMammals.hal

hal v2.2
((simHuman_chr6:0.144018,((simMouse_chr6:0.084509,simRat_chr6:0.091589)mr:0.171974,simGorilla:0.075)AncGorilla:0.1)Anc1:0.020593,(simCow_chr6:0.18908,simDog_chr6:0.16303)Anc2:0.032898)Anc0;

GenomeName, NumChildren, Length, NumSequences, NumTopSegments, NumBottomSegments
Anc0, 2, 535128, 13, 0, 17165
Anc1, 2, 561672, 7, 19963, 24668
simHuman_chr6, 0, 601863, 1, 25791, 0
AncGorilla, 2, 578003, 4, 26318, 57158
mr, 2, 607607, 5, 55240, 60749
simMouse_chr6, 0, 636262, 1, 62021, 0
simRat_chr6, 0, 647215, 1, 61761, 0
simGorilla, 0, 599081, 1, 58887, 0
Anc2, 2, 573075, 19, 20396, 61873
simCow_chr6, 0, 602619, 1, 61912, 0
simDog_chr6, 0, 593897, 1, 61666, 0
```

or converted to MAF with
```
cactus-hal2maf ./js evolverMammals.hal evolverMammals.maf.gz --refGenome simHuman_chr6
```

## Interface

*Note*: See the [step-by-step interface](#running-step-by-step) to see how to run Progressive Cactus one job at a time.

Cactus takes as input a set of **softmasked** genome assemblies in fasta format (they can be gzipped) and a phylogenetic tree relating them. Each input genome should correspond to a leaf in the tree. It outputs a multiple genome alignment in [HAL](https://github.com/ComparativeGenomicsToolkit/hal), which includes ancestral sequences, one for each internal node in the tree.   

To run Cactus, the basic format is:
```
cactus <jobStorePath> <seqFile> <outputHal>
```

The `jobStorePath` is where intermediate files, as well as job metadata, [will be kept by Toil](https://toil.readthedocs.io/en/latest/running/introduction.html#job-store). **It must be accessible to all worker systems.** 

The `seqFile` is a text file containing the locations of the input sequences as well as their phylogenetic tree. The tree will be used to progressively decompose the alignment by iteratively aligning sibling genomes to estimate their parents in a bottom-up fashion. Polytomies (ancestors with more than two children) are allowed, but every pair of their children is aligned, so runtime grows quadratically with their number (see the FAQ below). Cactus uses the predicted branch lengths from the tree to determine appropriate pairwise alignment parameters, allowing closely related species to be aligned more quickly with no loss in accuracy. The file is formatted as follows:

    NEWICK tree
    name1 path1
    name2 path2
    ...
    nameN pathN

An optional * can be placed at the beginning of a name to specify that its assembly is of reference quality. This implies that it can be used as an outgroup for sub-alignments. If no genomes are marked in this way, all genomes are assumed to be of reference quality. The star should only be placed on the name-path lines and not inside the tree.

* The tree must be on a single line. All leaves must be labeled and these labels must be unique. Ancestors may be named, or left blank (in which case the ancestors in the final output will automatically be labeled Anc0, Anc1, etc.) Labels must not contain any spaces.
* Branch lengths that are not specified are assumed to be 1.
* Lines beginning with # are ignored. 
* Sequence paths must point to either a FASTA file or a directory containing 1 or more FASTA files.
* FASTA files may be gzipped (since Cactus v2.2.0)
* Sequence paths must not contain spaces.
* Each name / path pair must be on its own line
* `http://`, `s3://`, etc. URLs may be used.

An example seqfile can be found [here](../examples/evolverMammals.txt).

### Masking

Please ensure your genomes are *soft*-masked, ideally with `RepeatMasker`. We do some basic masking as a preprocessing step to ensure highly repetitive elements are masked when repeat libraries are incomplete, but genomes that aren't properly masked can still take tens of times longer to align that those that are masked. Hard-masking (totally replacing repeats with stretches of Ns) isn't necessary, and is strongly discouraged (you will miss a *lot* of alignments!).

You can specify the type of masking that Cactus performs in its preprocessor via the `--maskMode` option (or editing the configuration XML).  The default mode is currently [red](https://github.com/glennhickey/red), run with `-cap 99.8 -sketch 1 -mincopy 8`.  `-cap 99.8` masks any k-mer occurring far more often than almost all others (above the 99.8th percentile of k-mer counts), and `-sketch 1` masks runs of sequence whose seeds are high-copy across the whole genome.  Together they make assemblies that come with little or no repeat masking practical to align, such as NCBI/GenBank assemblies, which are soft-masked by WindowMasker rather than RepeatMasker.  `-mincopy 8` goes the other way: Red on its own also masks low-copy repeats, such as a gene in a 3- or 4-copy tandem array, which leaves their copies unaligned while saving lastz almost nothing, so any repeat Red finds in fewer than 8 copies is left unmasked.  Set `redOpts=""` in the config to run Red alone.  If you are worried about coverage, especially if your genomes have already gone through `RepeatMasker`, you can try `--maskMode fastan` to use [FastAN](https://github.com/thegenemyers/FASTAN/) instead (note: FasTAN is still in the prototype stage, and I haven't tested it very much in Cactus -- use at your own risk).  Another option is using lastz preprocessing (this was Cactus's original pipeline), but it is much slower and does not catch some repeats such as those found in T2T gorilla.

The `--maskMode` option is available in `cactus`, `cactus-preprocess` and `cactus-prepare`.

#### "Rescuing" completely-masked contigs

It is possible for Cactus to reconstruct ancestral contigs that are completely masked.  These will effectively be invisible to `lastz` and will never align up the tree.  The (very) experimental `--remask` option is added to detect these contigs, unmask them, then remask them from scratch using the cactus preprocessor.  In practice the end result is that some contigs will end up only partially masked and will have a chance at aligning further up the tree.  The details for exactly how a contig is chosen for remasking can be tuned in the config (see the "unmask" element in "blast").  Using `--remask` will likely increase sensitivity, but this could come at the cost of worse running time and/or memory usuage.

### Adjusting Sensitivity

Cactus uses branch lengths in the guide tree to estimate lastz and chaining parameters.  If there is a bias in the guide tree, say all the branch lengths are too short, then Cactus's sensitivity may be unexpectedly low. You can adjust your tree or twiddle with the parameters in the [config XML](#advanced-configuration), but a simpler interface is to use the `--branchScale` option to scale the effective branch lengths.  For example `--branchScale 2.0` will effectively treat the branch lengths as double their actual values, making parameters more sensitive.  You can go in the other direction too:  Use `--branchScale 0.5` to use less-conservative parameters (ie if your branch lengths are too long).  Note that the final HAL output will have the original input tree embedded within it -- the scaling is only used within `cactus_consolidated` and `lastz` alignment. 

### Sex Chromosomes and Diploid Assemblies

The number of genome assemblies for any given species is increasing.  To align several genomes of the same species, you are probably best to use the [Pangenome pipeline](./pangenome.md), but there are cases such as for diploid assemblies where you may want to include multiple genomes from one species in a progressive alignment. An example of such a dataset is the [T2T Primates](https://www.ncbi.nlm.nih.gov/datasets/genome/?taxon=9443&assembly_level=2:3&release_year=2024:2024) from NHGRI. These assemblies are all diploid, in that for each species, two haploid genomes are provided. For species (bonobo and gorilla) for which parental sequencing data was available, the haplotypes could be labeled as maternal or paternal, while for the other species the assignment into haplotypes is based on assembly quality.  The nomenclature for this data is as follows

* primary assembly: most complete version of each autosome plus chrX and chrY
* alternate assembly: other version of each autosome (no sex chromosomes)
* maternal assembly: maternal autosomes (assigned with trio data) plus chrX
* paternal assembly: paternal autosomes (assigned with trio data) plus chrY

Note that all the samples were male. In other projects it's quite possible that the primary assembly does not include a chrY. Also, the same principle applies to other types of chromosomes, such as chrW and chrZ.

In all cases, we want progressive cactus, where possible, to correctly reconstruct sex chromosomes in the ancestors. To do this, each of these chromosomes should be present in at least two genomes in each alignment. The `--chromInfo` option can be used to guide the outgroup selection process to ensure that this is the case. This option specifies a two-column text file mapping input genomes to lists of the sex chromosomes they contain. For example, it may contain something like

```
chimp_primary chrX,chrY
hg38 chrX,chrY
gorilla_maternal chrX
gorilla_paternal chrY
```

Note that genomes with no chromosomes to specify (`chimp_alt` in this example) can be left out of the file (or included in a single column).

Normally, cactus greedily chooses the N (default=2, override with `cactus --maxOutgroups` or in the configuration XML) nearest genomes to the ancestor in question to be outgroups.  When `--chromFile` is specified, it will choose (greedily, by distance) as many extra outgroups are needed to cover the set of specified chromosomes in the ingroups. 

## Using the HAL Output

The `outputHal` file represents the multiple alignment, including all input and inferred ancestral sequences.  It is stored in HAL format, and can be accessed with [HAL tools](https://github.com/ComparativeGenomicsToolkit/Hal), which are all included in Cactus either as static binaries for the binary release, or within the Docker image for the Docker release.

Please [cite HAL](https://doi.org/10.1093/bioinformatics/btt128).

### Validating the Output

The `--validate` option checks every genome in the finished HAL base for base against the sequence that was aligned, and fails the alignment if they differ (differences in soft-masking and in sequence naming are expected and ignored).  It catches, for example, a sequence that was truncated on the way in, which otherwise makes a perfectly valid HAL.  It is available in `cactus`, `cactus-align` and `cactus-pangenome`, and `cactus-prepare` puts it on the `cactus-align` commands it writes by default (`--noValidate` turns that off).

The same check runs on its own against an alignment you already have:

```
cactus-validate ./jobstore seqfile.txt alignment.hal
```

See `cactus-validate --help` for the options, notably `--lengthsOnly` (much faster, and still catches truncation) and `--allowMissing`.

### HAL Compression

By default, HAL files are compressed with `deflate` (gzip). The `--hdf5Codec` option can be used to select a different HDF5 compression codec. The available codecs are `deflate`, `lz4`, `zstd` and `none`. Using `zstd` is recommended for new alignments: it produces smaller files (ex. 24% smaller on a 12-mammal alignment) and is faster to read than `deflate`.  Note that HAL files written with `lz4` or `zstd` require a version of HAL that includes the corresponding codec support to read them.  The `--hdf5Codec` option is available in `cactus`, `cactus-align`, `cactus-prepare`, `cactus-pangenome` and `cactus-graphmap-join`.

### MAF Export

The HAL format represents the alignment in a reference-free, indexed way, but isn't readable by many tools. Many applications will require direct access to alignment columns, which requires "transposing" the row-based HAL format. This is best done by converting to [MAF](https://genome.cse.ucsc.edu/FAQ/FAQformat.html#format5), which can be computationally expensive for larger files.  HAL tools includes a conversion tool called `hal2maf` but it has several limitations:

* `hal2maf` is extremely slow
* `hal2maf` produces very small, fragmented alignment blocks
* `hal2maf` can write multiple rows per block per species, representing paralogies, which are not supported by many tools. Filtering these using `hal2maf --noDupes` often leads to weird breaks in synteny.
* `hal2maf` does not properly support insertions relative to the reference. It has an option for this, `--maxRefGap`, but it is extremely slow and doesn't work properly. 

These issues are all at least partially addressed by a new tool, `cactus-hal2maf`, included in Cactus. It is therefore always recommended to use `cactus-hal2maf` rather than running `hal2maf` directly (or `hal2mafMP.py`).

* `cactus-hal2maf` uses Toil to support distributed computation, which allows very large alignments to be quickly converted on clusters or the cloud.
* `cactus-hal2maf` uses [TAFFY](https://github.com/ComparativeGenomicsToolkit/taffy)-based normalization to merge together adjacent blocks, resulting in far less fragmentation
* `cactus-hal2maf` has a `--outType single` option to greedily filter down to a single row / species, using contiguity and identity to reference which, while not perfect, is much better than before.
* `cactus-hal2maf` uses [TAFFY](https://github.com/ComparativeGenomicsToolkit/taffy) to correctly add insertions back into the alignment directly from the HAL file.

#### cactus-hal2maf options

**Genome Selection**
* `--refGenome` (**required**): A genome from the alignment (can be an ancestor) to use as the MAF reference onto which all other alignments are projected. It will be the first row of each MAF block in the output.
* `--refSequence`: Only process the given chromosome(s) from the reference genome
* `--noAncestors`: Do not included reconstructed ancestors in the output (ex `Anc0` etc)
* `--targetGenomes`: Only include comma-separated list of genomes specified by this option in the output
* `--start` / `--length` : Only process the given subrange(s) of the reference sequence(s)
* `--bedRanges` : Only process the given subranges of reference genome

Subranges can be given in any order: the output has those of each reference sequence in order of their start, and the sequences in the order that they are first given. Subranges are not merged, so what is in several of them is in the output several times. `taffy view -r` can fail on the index (`--index`) of such output, so merge overlapping subranges first.

**Computational Resources**
* `--chunkSize`: The size (in bp) of each chunk on the reference to process in parallel. I typically use `500000` for whole-genome alignments.
* `--batchCount`: The number of Toil jobs to distribute computation to (`1` by default). For example, on a `3gb` genome with `1mb` chunks, there would be `3000` chunks to process.  If `--batchCount` is `10`, then these chunks would be divided into `10` multithreaded jobs, each processing `300` chunks.  If you are running on a single machine, there is little reason to use more than `1` job.
* `--batchSize`: An alternative to `--batchCount`, this will set the number of jobs by specifying the maximum number of chunks for each job.  In the above example `--batchSize 300` would also divide the work into `10` Toil jobs.
* `--batchCores`: Number of threads per Toil job, which determines how many `hal2maf` processes are run.
* `--batchMemory`: Amount of memory to assign to each Toil Job (defaults to an estimate based on the input size).
* `--batchParallelHal2maf`: Number of `hal2maf` jobs to run concurrently. (defaults to `--batchCores`)
* `--batchParallelTaf`: Number of `taffy` normalization jobs to run concurrently. (defaults ot `--batchCores`)

**Normalization**
* `--filterGapCausingDupes`: Filter paralogous rows that would otherwise cause a block to be broken. In practice, it has a negligible effect on coverage, but a very large effect on the number of blocks.  This is on by default when making single copy MAFS (`--outType single`) but can be activated via this option for other types. 
* `--maximumBlockLengthToMerge`: Merge adjacent blocks if one or both is less than this many bases long (see [TAFFY](https://github.com/ComparativeGenomicsToolkit/taffy) documentation for default value and more explanation).
* `--maximumGapLength`: Merge adjacent blocks if the maximum number of unaligned bases between them is less than this value (see [TAFFY](https://github.com/ComparativeGenomicsToolkit/taffy) documentation for default value and more explanation).
* `--fractionSharedRows`: Minimum fraction of shared rows between adjacent blocks in order to merge (see [TAFFY](https://github.com/ComparativeGenomicsToolkit/taffy) documentation for default value and more explanation).

**OnlyOrthologs**
* `--onlyOrthologs`: This `hal2maf` option can be activated using the option of the same name in `cactus-hal2maf`. It restricts the duplication relationships shown to only those orthologous to the reference genome according to the HAL tree. There may be multiple orthologs per genome. This relies on the dating of the duplication in the hal tree (ie in which genome it is explicitly self-aligned) and is still a work in progress. For example, in a tree with `((human,chimp),gorilla)`, if a duplication in human is collapsed (ie a single copy) in the human-chimp ancestor, then it would not show up on the human-referenced MAF using this option. But if the duplication is not collapsed in this ancestor (presumably because each copy has an ortholog in chimp and gorilla), then it will be in the MAF because the duplication event was higher in the tree.

**Output Selection**
`--outType` can be used to produce output MAF/TAFs postprocessed in different ways.  It replaces the `--dupeMode` option and is different in that it can accept multiple values.  For example, you can use it to output the raw, normalized, and single-copy MAF files all in one invocation of `cactus-hal2maf`. The possible values are:
* "raw": No normalization: return the direct output of `hal2maf`
* "norm (default)": Run basic `taffy` normalization as parameterized using the normalization options described above.
* "single" : Uses greedy heuristics to pick the copy for each species that results in fewest mutations and block breaks, in addition to taffy normalization..
* "single-ref" : Like "single" but only filters duplicates of the *reference* genome (keeping the true reference / first row of each block), leaving all other species untouched. Use this when you only need to guarantee the reference is single-copy but want to preserve every other species' paralogous rows.
* "consensus" : Uses [maf_stream merge_dups consensus](https://github.com/ComparativeGenomicsToolkit/maf_stream#resolving-duplicated-entries) to make a single "consensus" row for all duplicate rows. This row won't actually reflect a real sequence in the fasta, but the individual columns will be more sensitive to the true coverage than when using "single".  Recommended when only looking for maximum coverage of columns, without considering duplications.

See [below](#maf-export-from-hal-format-3) for how these differ on an alignment in HAL format 3.

#### MAF export from HAL format 3

An alignment in HAL format 3 (made with `<hal format="3">` in the configuration file, or from an HDF5 HAL with `hal convert`) is exported by `hal maf`, in place of `hal2maf`, `taffy norm` and `mafDuplicateFilter`. The command line is the same, except that:

* The alignment must be a single file, as Cactus writes it: `hal pack <directory> <file>` makes one of an unpacked directory.
* The reference is not cut into chunks. `hal maf` exports whole reference sequences (or the intervals given with `--bedRanges` or `--start`) on `--batchCores` threads, and `--batchCount` is the number of jobs that they are divided among *for each output type*. There are never more jobs than sequences, and each takes at least as long as its longest sequence. The alignment written is the same for any `--batchCores` and `--batchCount`. (For TAF output, more than one batch adds a pass, on one thread, to convert the merged MAF.) `--chunkSize`, `--batchSize`, `--batchParallelHal2maf` and `--batchParallelTaf` are ignored, with a warning.
* The default `--batchMemory` grows with the number of genomes: 2 GB, 250 bytes for each sequence, and for each of `--batchCores` 17 MB per genome exported (7 MB for one that is only read, being between others in the tree, and 3 MB for any other), or 1 GB if that is more. For an alignment of 577 genomes, which has 1,153 with the ancestors, that is 19.1 GB a core for all of them, or 13.5 GB a core with `--noAncestors`. It was only measured on alignments of up to 57 genomes with the ancestors: for more it is an extrapolation, which `--batchMemory` overrides. On Slurm, a job that is killed for running out of memory is retried with twice as much (`--doubleMem`, which Cactus turns on), but on a single machine it is not.
* `--outType norm`, the default, is the full alignment on the reference. When one genome's row breaks (at an insertion too long to include, or an inversion), `hal maf` does not cut the block for it, but continues the genome in another row. So several rows of a genome in a block can be pieces of one copy, as well as paralogs.
* `--outType raw` has the same columns as from an HDF5 HAL, those with a reference base, in blocks cut wherever a row breaks.
* `--outType single` keeps the copy of each genome that is most syntenic with the reference (`hal maf --singleCopy`), where `mafDuplicateFilter` chooses by similarity in each block. Do not run `taffy norm` on the result: merging its blocks can put a genome in a block twice. The copy is chosen for each 500 kb of the reference by itself, from the alignment there and up to 200 kb on either side, whatever the `--bedRanges`. So short intervals that are far apart take several times the CPU of `norm`: 3 to 15 times for 1 to 10 kb every 600 kb. In duplicated DNA a genome's copy can change from one 500 kb to the next. Where the best copy has no base, another can fill in, but fills of fewer than 10 reference bases beside a better copy are left out.
* Use `--outType single` (or `raw`) for `cactus-maf2bigmaf` and `cactus-phast`. Both run `mafDuplicateFilter` to keep one row per genome in each block. That drops nothing from a `single` MAF and little but paralogs from a `raw` one, but where rows of one genome follow each other in a block, over different columns, it drops all but one of them. From the `norm` MAF of the simulated mammals (on `simHuman_chr6`, with `--noAncestors`), it takes 4-8% of the reference columns that each genome covers. So, when the HAL they are given is in format 3, both tools measure this and refuse a MAF that would lose more than 0.1% of its aligned bases (and more than 1000) that way, whatever it was made from. Most `norm` MAFs would. With an HDF5 HAL, nothing is checked.
* `--maximumGapLength` is `hal maf --joinGap`. `--maximumBlockLengthToMerge` is `hal maf --minBlockLen`, which is off by default, where `taffy norm` has 200; `0` is refused. `--outType consensus`, `--filterGapCausingDupes` and `--fractionSharedRows` are not available.

#### TAF output

The output path argument of `cactus-hal2maf` must end with `.maf.gz`, `.maf`, `.taf.gz` or `.taf`. In the latter two cases, the output will be written as [TAF](https://github.com/ComparativeGenomicsToolkit/taffy) instead of MAF. Conversion between MAF and TAF with `taffy view` is lossless, and TAF is much more compressed than MAF. 

#### Random access in MAF files

Files in `.maf.gz`, `.maf`, `.taf.gz` and `.taf` can be quickly queried by reference coordinate interval (analogous to `bcftools view -r`) using `taffy view`.  As in `VCF`, the files must be indexed first.  Use `cactus-hal2maf --index` to generate a `.tai` index of the output alignment file. See the [TAFFY](https://github.com/ComparativeGenomicsToolkit/taffy) documentation for more information on indexing. `taffy` can index and query MAF and TAF files interchangeably, ie an interval from an indexed TAF file can be output to MAF and vice versa.

#### Coverage statistics

A table of alignment coverage and identity statistics with suffix `.cov.tsv` will be generated with `cactus-hal2maf --coverage`. Breakdowns by gap length and sex chromosomes vs autosomes can be added using the `--coverageGapThresholds` and `--coverageSexChroms` options, respectively.  See the `taffy coverage` documentation on the [TAFFY site](https://github.com/ComparativeGenomicsToolkit/taffy) for more details. 

#### cactus-hal2maf examples

##### Small Simulated Test Example

Export the simulated mammals example on a local machine, filtering the output so each genome only appears in at most one row per block

```
cactus-hal2maf ./js evolverMammals.hal evolverMammals.maf.gz --refGenome simHuman_chr6 --chunkSize 1000000 --outType single
```

##### Apes Slurm Example

Exporting a MAF for each reference in an 8-way [ape alignment](https://cglgenomics.ucsc.edu/february-2024-t2t-apes/) on UCSC Slurm cluster:

```
for i in hs1 hg38 GCA_028858775.2 GCA_028885655.2 GCA_028885625.2 GCA_028878055.2 GCA_029281585.2 GCA_029289425.2; do cactus-hal2maf ./js_hal2maf8 ./8-t2t-apes-2023v2.hal ./8-t2t-apes-2023v2.${i}.maf.gz --filterGapCausingDupes --outType norm single --refGenome $i --chunkSize 500000 --batchCores 64 --noAncestors --batchCount 16  --batchSystem slurm --logFile ./8-t2t-apes-2023v2.${i}.gz.log --batchLogsDir batch-logs-8apes --slurmPartition long;done
```

Note that this invocation creates two MAFs per reference (as dictated by the `--outType` option).  Notably, the `.single.maf.gz` files will be filtered so that each genome appears at most once per block, which is often required by browsers and other MAF-reading tools.

##### Zoonomia + Primates Slurm Example

Exporting a MAF on human for the [447-way Zoonomia with extra primates](https://cglgenomics.ucsc.edu/november-2023-nature-zoonomia-with-expanded-primates-alignment/) alignment on the UCSC Slurm cluster:

```
cactus-hal2maf ./js ../447-mammalian-2022v1.hal 447-mammalian-2022v1.maf.gz --chunkSize 100000 --batchCores 96 --batchCount 10 --noAncestors --filterGapCausingDupes --outType norm single --batchParallelTaf 32 --batchSystem slurm --maxLocalJobs 800 --refGenome hg38 --logFile 447-cmammalian-2022v1.maf.gz.log
```

Because the Zoonomia assemblies are so fragmented, and the alignment file is so huge, the TAFFY normalization processes that read the HAL file take lots of memory. To compensate for this, the `--batchParallelTaf 32` flag was used above to throttle down the number of `taffy` processes to run in parallel.

##### Zoonomia + Primates AWS Example

This is an earlier run of the above example on an AWS/EC2 autoscale cluster. 
```
cactus-hal2maf aws:us-west-2:cactus-hprc-jobstore-cow s3://vg-k8s/users/hickey/zoo/447-mammalian-2022v1.hal s3://vg-k8s/users/hickey/zoo/447-mammalian-2022v1.maf.gz --refGenome Homo_sapiens --noAncestors --chunkSize 5000000 --batchCount 20 --batchCores 32 --batchParallelTaf 8 --batchSystem mesos --provisioner aws --defaultPreemptable --nodeStorage 4000 --maxNodes 20 --nodeTypes r5.8xlarge --logFile 447-mammalian-2022v1.maf.gz.log --retryCount 0 --betaInertia 0 --targetTime 1
```

#### BigMaf

[UCSC BigMaf](https://genome.ucsc.edu/goldenPath/help/bigMaf.html) is an indexed version of MAF (see above) that can viewed on the Genome Browser. `cactus-maf2bigmaf` can be used to convert MAF (as output by `cactus-hal2maf`) into BigMaf.

It is recommended to create the maf using the `--noAncestors` options with `cactus-hal2maf`. The Browser does not support duplicates, so `cactus-maf2bigmaf` will automatically filter them out using `mafDuplicateFilter -k`. From an alignment in HAL format 3, make the MAF with `--outType single` (or `raw`): most made with the default, `norm`, are refused, for the reason given [above](#maf-export-from-hal-format-3).

```
cactus-maf2bigmaf ./js ./evolverMammals.maf.gz ./evolverMammals.bigmaf.bb --refGenome simHuman_chr6 --halFile evolverMammals.hal
```

This will produce the BigMaf file `evolverMammals.bigmaf.bb` along with the summary file `evolverMammals.bigmaf.summary.bb` which is used by the browser for zoomed out summary display.

The chromosome sizes of the reference genome must be provided via the original hal file via `--halFile`.

### Conservation Scores

You can compute conservation scores on the MAF or TAF output of `cactus-hal2maf` using `cactus-phast`. `cactus-phast` runs `phyloFit` and `phyloP` from [phast](http://compgen.cshl.edu/phast/) to compute per-baseconservation scores.  This pipeline is modeled on UCSC's [cactus447](https://github.com/ucscGenomeBrowser/kent/blob/master/src/hg/makeDb/doc/hg38/cactus447.txt) recipe.

#### Inputs and outputs

Inputs:
- the alignment as produced by `cactus-hal2maf` — `.maf`, `.maf.gz`, `.taf`, or `.taf.gz` are all accepted (auto-detected by `taffy`). Only one row per genome is used in each block (chosen by `mafDuplicateFilter -k`). From an alignment in HAL format 3, make it with `--outType single` (or `raw`): most made with the default, `norm`, are refused, for the reason given [above](#maf-export-from-hal-format-3).
- the original `.hal` (used for the species tree, the species list, and reference chromosome sizes). It is read by a single job and never copied into the job store: a local path is read in place, so on a cluster it must be on a filesystem the workers share, and an `http(s)://` or `s3://` URL is downloaded straight to that job's local disk. Use a URL for a HAL that can't sit on a shared filesystem, e.g. one larger than its per-file size limit.
- a reference genome name (must match the s-line prefix used in the MAF).
- a gene annotation: a local file or an `http(s)` / `ftp` URL pointing at genePred (`.gp`), GFF / GFF3, GTF, or a UCSC `ncbiRefSeq.txt(.gz)`-style dump. The workflow downloads, converts to genePred, filters to records with `cdsEnd > cdsStart`, and runs `genePredSingleCover` for a non-redundant single-cover annotation.

Outputs (all named after the user-supplied output path with `.r<root>` / `.s<subtree>` tokens added per active flag — see the multi-track section below):
- `<out>.wig.gz` — per-base phyloP scores, anchored at the reference.
- `<out>.bw` — bigwig of the same, when `--bigwig` is set.
- `<out>.mod` — the trained neutral model (sibling to the wig).
- `<out>.4d.ss` — the aggregated 4d-site sufficient-statistics file used to train the model.
- `<out>.name_map.sed` — only written when at least one HAL genome name contains a `.` (phast strips everything after the first `.` to derive its species label). It's a sed script that maps the canonical phast names back to the original HAL genome names, e.g. for restoring full names in the trained tree: `sed -f <out>.name_map.sed <out>.mod`.
- `<inMaf>.tai` — exported next to the output if the workflow had to build one.

Two flags control which part of the tree is used for scoring. They answer different questions and can be combined.

- **`--root <NAME>`** restricts the *whole pipeline* to the subtree rooted at the named internal node. `phyloFit` trains only on those leaves; `phyloP` scores using that clade-only model. Use this when you only care about conservation *within* a clade — e.g. "how conserved is each base among primates?" — and want to ignore everything else. Equivalent to running `cactus-phast` on a clade-only MAF.

- **`--subtree <NAME>`** trains on the *full tree* (or the `--root` clade if `--root` is also set) and at each base computes a likelihood-ratio test asking whether the *named subtree alone* is evolving differently from the rest of the tree. Use this for *lineage-specific* conservation or acceleration — e.g. "is this base accelerated specifically in primates compared to the rest of mammals?". The reference must be a leaf descendant of the named subtree so the per-base score has subtree-side data at each reference position.

Concretely, with a tree like `(((primates)apes)mammals)vertebrates`, ref = human:
- `--root mammals` — train and score within mammals only; non-mammal columns are ignored.
- `--subtree primates` — train on all vertebrates; at each base, test whether primates are evolving differently from non-primate vertebrates.

`--subtree` accepts multiple values to produce several output tracks in one invocation, all sharing the single trained model. As a special case, naming the (effective) tree root produces the standard whole-tree conservation track (no `phyloP --subtree` flag, no `.s` filename token):

```
cactus-phast ... out.wig.gz --subtree mammalsRoot primatesAnc apesAnc
```

produces three tracks alongside one shared `out.mod` / `out.4d.ss`:
- `out.wig.gz` — global (mammalsRoot is the tree root → no `.s` token)
- `out.sprimatesAnc.wig.gz` — primates-vs-rest LRT
- `out.sapesAnc.wig.gz` — apes-vs-rest LRT

Combining flags: `--root primatesAnc --subtree apesAnc` would produce only the lineage-specific track, restricted to the primates clade and named `out.rprimatesAnc.sapesAnc.wig.gz`. Tokens already present in the user-supplied output path aren't duplicated.

#### Phast options

See the phast documentation for more details.

- `--substMod` : substitution model for PhyloFit (default SSREV, the strand-symmetric version of REV, as used by the UCSC 447-way track)
- `--precision` : precision for PhyloFit (default HIGH)
- `--modFreqs` : toggle on `modFreqs` to make make fit model's background frequencies symmetric
- `--method` : phyloP method (default LRT)
- `--phyloPMode` phyloP mode (default CONACC)

`phyloFit` computes column likelihoods without rescaling, so on large trees (hundreds of species) the likelihood of a column with many substitutions can underflow to zero. A few such columns are enough to make its EM stop early and return a nonsense model (on the 447-way, a human-chimp branch length of 4.8) without any error. `cactus-phast` therefore fits a pilot model on a sample of 10,000 4d columns, uses it to find the columns whose likelihood is near the double-precision limit, and trains on the rest (on the 447-way, 43 of 724k columns are left out). Each fit is then checked by re-scoring its training columns, and is redone without any that underflow. On smaller trees nothing is left out, and the model is trained just as a plain `phyloFit` run would train it. Use `--keepUnderflowColumns` to train on every column. `phyloP` scoring is not affected, because its likelihoods are rescaled.

#### Other options

- `--neutralModel <model.mod>` skips training and reuses a model from a prior run.
- `--mode phyloFit` trains and exports the model only (no phyloP scoring).
- `--renameGenomes <renames.txt>` is for a MAF whose genome names differ from the HAL's, e.g. one whose reference was renamed from `Homo_sapiens` to `hg38` after `cactus-hal2maf`. The file has one `HAL-name MAF-name` pair per line (the `halRenameGenomes` format). The HAL's tree and genome list are renamed to match the MAF, so the reference genome, `--root` and `--subtree` are given with the MAF names, which are also the names in the trained model. The HAL itself is not changed.
- `--bedRanges <ranges.bed>` restricts the whole pipeline to the reference ranges in a BED file (same option name and format as `cactus-hal2maf --bedRanges`). Only these ranges are chunked, scored, and (when training) used for 4d-site extraction. Use it to skip contigs you don't want to process — e.g. select only the large chromosomes and leave out tens of thousands of tiny alt/unplaced contigs. BED sequence names must be the reference contig names (the same names used in `--geneAnnotation`), without the genome prefix; coordinates are 0-based half-open and overlapping/touching intervals are merged.
- `--chunkSize <bp>` (default 1 Mb) sets the per-chunk reference-coordinate size. Smaller chunks → more Toil jobs and finer failure isolation, larger chunks → fewer Toil jobs and lower per-job overhead.
- `--fitChunkGroup <int>` (default 10, must be ≥ 1) sets how many consecutive chunks are catted together for one 4d-site extraction job, so `msa_view --4d` amortizes its startup over a useful region size.
- `--chunkCores <int>` number of cores used to chunk up the input MAF
- `--phyloFitCores <int>` number of cores used to train model with `phyloFit`
- `--bigwig` output scores in bigwig (in addition to gzipped wig) format

#### Slurm example

For a 577-way alignment with reference hg38 and a gene annotation pulled directly from UCSC:

```
cactus-phast ./js-vgp \
    ./vgp-577way-v1-hg38.maf.gz ./vgp-577way-v1.hal GCA_000001405.15 \
    ./vgp-577way-v1-hg38.phyloP.wig.gz \
    --geneAnnotation https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/ncbiRefSeq.txt.gz \
    --bigwig --batchSystem slurm --chunkCores 32 --phyloFitCores 32 \
    --modFreqs --precision HIGH \
    --slurmPartition medium
```

### Chains Export

The [UCSC Chain Format](https://genome.ucsc.edu/goldenPath/help/chain.html) is a concise way to represent pairwise alignments, and is used by the Genome Browser and some of its tools. HAL files can be converted into sets of Chain files using `cactus-hal2chains`. Use the `--queryGenomes` and `--targetGenomes` flags to specify one or more query and/or target genomes. Chains between all pairs will be computed (so watch out for large alignments!).  If either `--queryGenomes` or `--targetGenomes` is unspecifiefd, then all leaf genomes in the HAL file will be used.

For example
```
cactus-hal2chains ./js ./evolverMammals.hal chains-dir --queryGenomes simHuman_chr6 
```

will create `./chains-dir` and populate it with a Chain alignment between simHuman and each other leaf genome in evolverMammals.hal.

By default, chains will be created using `halLiftover` [as in CAT](https://github.com/ComparativeGenomicsToolkit/Comparative-Annotation-Toolkit/blob/fc1623da5df1309d2e2f0b9bb0363aaab84708f4/cat/chaining.py#L96-L98). An option `--useHalSynteny` is provided to use that tool instead.

`halLiftover` only follows paralogies that coalesce at or below the most recent common ancestor (MRCA) of the query and target, so it misses homology between gene copies that are separate in the MRCA and only merge further up the tree. Use `--coalescenceLimit` to raise that limit to a given ancestor. It must be at or above the MRCA of every (query, target) pair, which the root always is, and it cannot be used with `--useHalSynteny`.

In order to view your chains on the UCSC Genome Browser, you need to [convert to bigChain](https://genome.ucsc.edu/goldenPath/help/bigChain.html).  Use the `--bigChain` flag to have `cactus-hal2chains` produce `bigChain.bb` and `bigChain.link.bb` output files in addtion to `chain.gz`.

For large HAL files on cluster batch systems (slurm, etc.), the HAL copy required by each chain-building job is often the dominant cost. `cactus-hal2chains` groups (query, target) pairs into batches: each batch is a single Toil job that copies the HAL once and then runs many `halLiftover | axtChain` pipelines concurrently via GNU `parallel`. Use `--batchCount` to send the work to *N* cluster nodes (with `--batchCores` cores per node and `--batchParallelHal2chains` concurrent pipelines within each node), or `--batchSize` to pin the number of pairs per batch. E.g. to build 500 chains across 10 nodes with 50 pipelines per node:
```
cactus-hal2chains ./js ./big.hal chains-dir --batchCount 10 --batchCores 50 --batchParallelHal2chains 50
```
The same batching is applied to the per-genome `halStats`/`hal2fasta` preprocessing, so only one HAL copy per node per stage is needed. Override the per-batch memory with `--batchMemory` if the default estimate isn't right.


### CAT

You can use the alignment to generate gene annotatations for your assemblies, using the [Comparative Annotation Toolkit](https://github.com/ComparativeGenomicsToolkit/Comparative-Annotation-Toolkit).

### Assembly Hubs

HAL alignments can also be displayed in the UCSC genome browser via creation of assembly hubs as described [here](https://github.com/ComparativeGenomicsToolkit/hal#displaying-in-the-ucsc-genome-browser-using-assembly-hubs).  `hal2assemblyHub.py` is included in Cactus. 

## Using Docker

The Cactus Docker image contains everything you need to run Cactus (python environment, all binaries, system dependencies). For example, to run the test data:

```
wget -q https://raw.githubusercontent.com/ComparativeGenomicsToolkit/cactus/master/examples/evolverMammals.txt -O evolverMammals.txt
docker run --user $(id -u):$(id -g) -v $(pwd):/data --rm -it quay.io/comparative-genomics-toolkit/cactus:v4.0.0 cactus /data/jobStore /data/evolverMammals.txt /data/evolverMammals.hal
```

Or you can proceed interactively by running
```
docker run -v $(pwd):/data --rm -it quay.io/comparative-genomics-toolkit/cactus:v4.0.0 bash
cactus /data/jobStore /data/evolverMammals.txt /data/evolverMammals.hal

```

## Running on the cloud

Cactus supports running on AWS using [Toil's autoscaling features](https://toil.readthedocs.io/en/latest/running/cloud/cloud.html). For more details on running in AWS, check out [these instructions](./running-in-aws.md).

Cactus can also be run on Google Cloud Platform via [Terra](#running-on-terra-or-cromwell).

## Running on a cluster

Cactus supports [SLURM](https://github.com/SchedMD/slurm) since [version 2.6.1](https://github.com/ComparativeGenomicsToolkit/cactus/releases/tag/v2.6.1).  To run on SLURM, add `--batchSystem slurm` to your cactus command line and run it from your cluster's head node. For example,

```
cactus ./js ./examples/evolverMammals.txt evolverMammals.hal --batchSystem slurm --consCores 8
```

**IMPORTANT** In order to run cactus, you will need a shared filesystem across the cluster nodes where the jobstore (`./js` in the example above) and output file will be written.

These are the most relevant options for running on a cluster

* `--batchSystem slurm` (required): enable slurm.
* `--consCores` (required): set the number of cores for each `cactus_consolidated` job. 64 is usually a good value here, but you cannot exceed what's available on your system. Memory rises with the core count while runtime barely improves above about 24, so use fewer cores if you are memory-limited.
* `--batchLogsDir` (highly recommended): a scratch directory for additional slurm logging.
* `--workDir`: a local scratch directory available on each worker node (will default to `TEMPDIR` or `TMPDIR`). This could be on a shared filesystem, but it's much better if it's a local, physical disk on the worker node. 
* `--maxMemory` (optional): when running on slurm, Cactus now queries the cluster with `sinfo` at startup and automatically clamps every job's memory request to the largest available node, just as it does using the host's physical memory on `--batchSystem single_machine`. This keeps Toil from scheduling a job that asks for more memory than any node can provide (which would otherwise sit pending forever and stall the workflow), so you no longer need to set this by hand. Pinning `--slurmPartition` (and/or `--slurmTime`) narrows the clamp to the node(s) those jobs will actually run on; you can also still pass `--maxMemory` to impose an even lower ceiling.
* `--consMemory`: Override the memory for each `cactus_consolidated` job. Can be useful if Cactus's estimates are wrong, but a job that runs out of memory is already retried with double the memory by default, so this is rarely needed.
* `--consRetainPages`: Whether `cactus_consolidated` keeps the memory pages it frees rather than returning them to the system (`auto`, `1` or `0`). Keeping them is much faster but takes 2-3x the peak memory. The default, `auto`, keeps them, and requests twice the memory estimate, when three times the estimate fits what the job can be given (the system memory on a single machine, the largest node on Slurm, or `--maxMemory`); otherwise the pages are returned. Corresponds to `<consolidated retain_pages>` in the configuration.
* **Base aligner**: `<bar baseAligner>` in the configuration selects the multiple aligner that BAR uses: `pecan` (the default), `abpoa` or `minipoa`. Pangenome mode uses `<bar pangenomeBaseAligner>` instead, `abpoa` by default. `minipoa` uses less memory than `abpoa`, and is not built on ARM.
* **Large, repeat-rich genomes with `abpoa` or `minipoa`**: turn on the mask filter, which stops an alignment at a long run of masked bases and can save a great deal of time and memory: `partialOrderAlignmentMaskFilter` in `<bar><poa>` or `minipoaMaskFilter` in `<bar><minipoa>` (e.g. `1000`; the default `-1` is off), or `--barMaskFilter` in `cactus-align`. A smaller window (`partialOrderAlignmentWindow`, `minipoaWindow`) saves memory and time too. Neither applies to `pecan`.

On a cluster with partitions and/or time limits, Cactus estimates a walltime for each job from the size of its inputs, the same way it estimates memory, so that short jobs can go to short partitions.  There is nothing you need to set for this: the options below are for when the estimates do not suit your cluster.

* `--doubleTime` (on by default, like `--doubleMem`): if slurm kills a job for running past its walltime, it is retried with double the walltime.  Pass `--doubleTime false` to turn it off.
* `--walltimeFactor`: the multiplier applied to every estimate (default `2.5`).  Raise it if jobs are being killed for running over.  `--walltimeFactor 0` turns per-job walltimes off entirely, which puts every job back on `--defaultWalltime`.
* `--minWalltime`: the smallest walltime requested for a job, in seconds (default `1800`).
* `--maxWalltime`: the largest walltime requested for a job, in seconds.  By default, on Slurm, Cactus queries `sinfo` and uses *half* the longest time limit of any partition your jobs could land on, so that a `--doubleTime` retry still fits (with `--doubleTime false`, the full limit is used).
* `--defaultWalltime`: Toil's fallback for the few jobs Cactus has no estimate for.
* `--slurmPartition / --slurmGPUPartition` to specify the slurm partition where CPU / GPU jobs end up on.  Cactus will try to figure this out on its own from each job's walltime along with whether or not the job needs GPU.  But this option will allow you to override that.
* `--slurmTime`: a global override that forces a single time onto *every* job, ignoring the per-job estimates above (and so the partition routing, and `--doubleTime`).  Use it only as an escape hatch, e.g. if a job's time estimate turns out too low and it keeps getting killed: `--slurmTime 200:00:00`.

You can also use

* `--slurmArgs` to specify any other flags (not covered above) to the slurm `sbatch` the slurm `sbatch` submission commands that Toil uses. See `sbatch --help` for possibilities. For example, if you want to schedule your jobs with lower priority, you can run with `--slurmArgs --nice=5000"`. 

Consider using `cactus-prepare --script` for larger slurm alignments.

### Running on the UCSC Prism cluster

Cactus is already installed.  Activate the environment with

```
source /private/groups/cgl/cactus/venv-cactus-latest/bin/activate
```

Some recommended options: 

```
cactus ./js ./examples/evolverMammals.txt evolverMammals.hal --batchSystem slurm --batchLogsDir batch-logs --consCores 64 --maxMemory 1.4Ti
```

To run the same command step by step,

```
cactus-prepare ./examples/evolverMammals.txt --outDir mammals-prepare --outHal mammals-prepare/evolverMammals.hal --cactusOptions "--maxMemory 1.4Ti --batchSystem slurm" --alignCores 64 --script > mammals.sh
chmod+x mammals.sh
./mammals.sh
```

### Clusters and containers

You cannot run `cactus --batchSystem slurm` from *inside* the Cactus docker container, because the Cactus docker container doesn't contain slurm.  Therefore in order to use slurm, you must be able to `pip install` Cactus inside a virtualenv on the head node. You can still use `--binariesMode docker` or `--binariesMode` singularity to run cactus *binaries* from a container, but the Cactus Python module needs to be installed locally.

In order to use `--gpu`, you *must* use `--binariesMode docker` or `--binariesMode singularity` since the GPU aligners (hspZ and KegAlign) are not included in the binary release.  

### Non-Slurm clusters

Cactus (through Toil) supports many other cluster workload managers in theory, including LSF, GridEngine, Parasol, and Torque, **but unlike slurm they are untested and difficult for us to support**. Add `--batchSystem <batchSystem>`, e.g. `--batchSystem gridEngine`. If your batch system needs additional configuration, Toil exposes some [environment variables](http://toil.readthedocs.io/en/3.10.1/developingWorkflows/batchSystem.html#batch-system-enivronmental-variables) that can help.

## Running step by step

Breaking Cactus up into smaller jobs can be practical, both for development and debugging, and managing larger workflows.  Here is an example of how to break the Evolver Mammals example up into three steps: 1) Preprocessing 2) Blast 3) Multiple Aligment:
```
cactus-prepare examples/evolverMammals.txt --outDir steps-output --outSeqFile steps-output/evovlerMammals.txt --outHal steps-output/evolverMammals.hal --jobStore jobstore
```

It will print the sequence of commands to run the alignment step-by-step.  Blocks of commands within each alignment run can be run in parallel

`cactus-prepare` can also be used to simplify preprocessing sequences without decomposing the remaining workflow:

```
cactus-prepare examples/evolverMammals.txt --outDir steps-output --outSeqFile steps-output/evovlerMammals.txt --outHal steps-output/evolverMammals.hal --jobStore jobstore --preprocessOnly
```

Use the `--script` option to generate a bash script instead of a list of commands.  For exmaple:

```
cactus-prepare examples/evolverMammals.txt --outDir steps-output --outSeqFile steps-output/evovlerMammals.txt --outHal steps-output/evolverMammals.hal --script > mammals.sh
chmod +x mammals.sh
```

`cactus-prepare-toil` shares the interface of `cactus-prepare` except instead of printing the command lines or WDL script, it runs them directly from Toil.  An example use case of this is within UCSC's kubernetes cluster.  Like many computing environments, the number of jobs that can be scheduled is limited, so running `cactus` directly using Toil's `kubernetes` batch system will swamp the cluster.  But if the computation can be broken up into a handful of steps, and a job is only created for each step (as in the Cromwell/WDL method), then it can run through.  So `cactus-prepare-toil` will run as a high-level Toil workflow on the specified batch system, and it will launch jobs for each command (`cactus-preprocess, cactus-blast, cactus-align`), and each one of these jobs will get scheduled on a node and run its command with the `singleMachine` batch system.  Here is an example invocation for kubernetes:

```
cactus-prepare-toil aws:us-west-2:<JOBSTORE-NAME> examples/evolverMammals.txt --binariesMode singularity --batchSystem kubernetes --outHal s3://<BUCKET-NAME>/out.hal --defaultDisk 20G --defaultMemory 12G --defaultCores 4
```

## Running on Terra or Cromwell 

The `--wdl` option in `cactus-prepare` can be used to generate a bespoke [WDL](https://github.com/openwdl/wdl/blob/master/versions/1.0/SPEC.md) script for running the alignment from the input seqFile.  Here is an example on how to run locally in [Cromwell](https://github.com/broadinstitute/cromwell)
```
cactus-prepare examples/evolverMammals.txt --wdl > evolver.wdl
wget https://github.com/broadinstitute/cromwell/releases/download/49/cromwell-49.jar
javac -jar ./cromwell-49.jar run evolver.wdl

```

To run on [Terra](https://terra.bio/), use the `--noLocalInputs` option to make sure no local files are embedded in the script.  Also, care must be taken to specify some minimum resource requirements.

```
cactus-prepare examples/evolverMammals.txt --wdl --noLocalInputs --alignCores 2 --defaultMemory 16G > evolver_terra.wdl

```

Then in Terra's [workspace menu](https://app.terra.bio/#workspaces):

* Create a new workspace if necessary with the "+" button
* Click on the workspace
* Click on the "DATA" tab in the workspace menu and use the "Files" link to upload `examples/evolverMammals.txt` to Goggle Cloud
* Click on the "WORKFLOWS" tab
* Click the "+" button to add a workflow
* Click the link in the bottom right to the "Broad Methods Repository"
* Click the "Create New Method... +" button
* Choose and namespace and name, then either upload or paste `evolver_terra.wdl` as created above and click "Upload"
* If this WDL is valid, you can use the "Export To Workspace" button to link it to the Terra Workspace (using a blank configuration)
* You can select the option to go back to the Terra Workspace, otherwise the workflow should now appear as a card in the Terra "workflows" tab the next time you navigate there or refresh
* To run it, click the workflow then click the "INPUTS" tab, and select the `evolverMammals.txt` file in the Attribute field for Task=`cactus_prepare` Variable=`prep_seq_file`
* Tick "Run workflow with inputs defined by file paths"
* Save and click "RUN ANALYSIS"

In the evolver example, all input sequences are specified in public URLs.  If sequences are not specified as URLs in the seqfile, then they must be uploaded in similar fashion to how the evolverMammals.txt was uploaded and selected in the example above.

Here is an example of some settings that have worked on a mammalian-sized genome alignment on Terra.  It's important to align the [resources](https://cromwell.readthedocs.io/en/stable/RuntimeAttributes) requested (CPU and memory) to N1 instance types as found [here](https://gcloud-compute.com/instances.html).  Note that disk will be rounded up to the [nearest multiple of 375G](https://cromwell.readthedocs.io/en/stable/RuntimeAttributes/#disks), with only [these multiples](https://github.com/ComparativeGenomicsToolkit/cactus/issues/792) supported: `[0, 1, 2, 3, 4, 5, 6, 7, 8, 16, 24]`. In the example below this is:

* **preprocess/blast**: `n1-standard-32 + 8 v100 GPUs`
* **align**: `n1-highmem-64` (can lower to `n1-highmem-32` using `--alignCores 32 --alignMemory 208Gi` for shorter branches/smaller genomes)
* **append**: `n1-highmem-16`

```
cactus-prepare --wdl mammals.txt --noLocalInputs \
               --preprocessDisk 375Gi --preprocessCores 32 --preprocessMemory 120Gi \
               --blastDisk 375Gi --blastCores 32 --gpu 8 --blastMemory 120Gi \
               --alignDisk 375Gi --alignCores 64 --alignMemory 416Gi \
               --halAppendDisk 3000Gi  --defaultMemory 104Gi  > mammals.wdl
```

If the workflow fails for whatever reason, it can be edited (to, say, increase job requirements) then resumed as follows:
* In the Workflows tab, click the scripts link beside "Source:" to go back to the Firecloud page to edit the WDL script
* Edit it and "Save a New Snapshot"
* Back in the Terra Workflows tab for the workflow, refresh the page, and select the new snapshot from the "Snapshots" menu.
* Click the "Save" button, ensure that "Use call caching" is ticked, then "Run Analysis" again to resume the workflow.

**Important note on resuming Terra workflows**

The above instructions to use Terra's call caching do not work reliably anymore.  This is really frustrating, as you can be many days and dollars into a workflow, need to adjust the WDL for whatever reason, and Terra will ignore all intermediate files and restart from scratch when you rerun for reasons only it understands. But if the results are in your GCP bucket somewhere (which they will be as long as you are not explicitly removing them), you can still use them by editing the WDL to incorporate them.  This can be done with `cactus-terra-helper`. You can use the Terra interface (by clicking on pretty much any file) to find the root bucket prefix of all intermediate files of a given run.  Once you have that, run

```
gsutil ls -r gs://<BUCKET/PREFIX> | cactus-terra-helper resume mammals.wdl > mammals-resume.wdl
```

The output script will remove all WDL calls for which output files were found in the bucket, and replace references to them to full paths of the intermediate files.

The same script can be used to download all the logs off Terra, which can be useful.  This command (the `-l` is important) will download the latest version of each log to the present directory. 

```
gsutil ls -l -r gs://<BUCKET/PREFIX> | cactus-terra-helper scrape-logs
```

## Running with SnakeMake

Please see this [Cactus Snakemake](https://github.com/harvardinformatics/cactus-snakemake) interface.  I haven't tried it yet but it seems like an extremely promising alternative to WDL for running large jobs step-by-step, including on clusters.  Credit to Gregg Thomos @gwct.

## Updating Alignments

Cactus supports incrementally updating existing alignments to add, remove, or update genomes. The process involves minor surgery on the output HAL files. See [this document](updating-alignments.md) for details. [cactus-update-prepare](cactus-update-prepare.md) can be used to simplify this process!

## GPU Acceleration

A GPU can do the seeding and gap-free extension of the "blast" phase in place of lastz, which speeds up the runtime considerably, provided the right hardware is available. Unlike with lastz alone, the input sequences do not need to be chunked first, so it also reduces the number of Toil jobs substantially.  The [GPU-enabled Docker releases](https://github.com/ComparativeGenomicsToolkit/cactus/releases) have this turned on by default and require no extra options from the user.  Otherwise, it is enabled in `cactus` using the `--gpu` command line option. One effective way of ensuring that only GPU-enabled parts of the workflow are run on GPU nodes is on Terra with `cactus-prepare --gpu --wdl` (see above example).

Cactus can use either of two GPU aligners, and the GPU-enabled Docker releases contain both:

* [hspZ](https://github.com/hillerlab/hspZ), from the Hiller lab, is the default. See [below](#hspz) for what it needs.
* [KegAlign](https://github.com/galaxyproject/KegAlign), a GPU-accelerated version of lastz, was the default before hspZ, and is the one to use on GPUs that hspZ does not support. See [below](#kegalign) for how to select it.

By default `--gpu` will give all available GPUs to each GPU job. This can be tuned by passing in a numeric value, ex `--gpu 8` to assign 8 GPUs to each GPU job.  In non-single-machine batch systems, it is mandatory to set an exact value with `--gpu`.  

GPUs must
* support CUDA
* have at least 8GB GPU memory (for mammal-sized input)

See the Terra example above for suggested node type on GCP.   

### hspZ

[hspZ](https://github.com/hillerlab/hspZ) is a reimplementation of KegAlign's GPU stage (seeding and gap-free extension) from the Hiller lab. It is what `--gpu` runs unless the [configuration file](../src/cactus/cactus_progressive_config.xml) says otherwise.

hspZ only finds the gap-free alignments (HSPs), and lastz then extends them into gapped alignments, which is most of the work and uses no GPU. Cactus runs the two as separate jobs, so that a GPU is only held for as long as hspZ needs it:

* the hspZ job asks for the GPUs (`--gpu`) and a few cores (`hspzCpu` in the configuration file, 8 by default, or `--lastzCores` if that is fewer)
* the lastz job that follows asks for `--lastzCores` cores and no GPU, and runs that many lastz processes at a time. On a cluster it can run on a node without a GPU

`cactus-hspz target.fa query.fa > out.paf` does both steps outside of Cactus (`--segmentsOut` and `--segmentsIn` do one each); it needs `hspZ`, `lastz` and `faToTwoBit` in the `PATH`. The lastz options hspZ runs with are the `hspzArguments` in the configuration file.

hspZ needs

* a GPU of Nvidia's Turing generation or later (T4, RTX 20xx, A10G, L4, A100...). It does not run on the V100 or P100: use [KegAlign](#kegalign) on those
* an Nvidia driver from the 550 series or later

We've tested hspZ on the Nvidia RTX A5500. In a test on five vertebrate genomes (human, mouse, opossum, chicken and gar), more than 99.99% of its alignments were identical to KegAlign's for each pair of genomes we compared, and its jobs held a GPU for about a tenth as long.

The HSPs hspZ finds depend a little on how it divides its work, which by default it derives from the memory of the GPU. `cactus-hspz` fixes the part of that which is an option (`--max-hits`), so that GPUs of different sizes give the same alignments. Add `--hspz:max-hits=0` to the `hspzArguments` to leave it to hspZ, which may be faster on a GPU with a lot of memory. One dependence remains: on a GPU too small for its default blocks of 500 Mbp, hspZ halves them, and the HSPs are then those of the smaller blocks.

hspZ is a recent tool, and the release Cactus uses is a preview. If it gives you trouble, `gpuAligner="kegalign"` (below) goes back to KegAlign, and please let us know.

### KegAlign

To use [KegAlign](https://github.com/galaxyproject/KegAlign) in place of hspZ, set `gpuAligner="kegalign"` in the `<blast>` element of the [configuration file](../src/cactus/cactus_progressive_config.xml) and pass that file to `cactus` with `--configFile`. Everything else, `--gpu` included, is used as above. A configuration file from a version of Cactus before hspZ, which has no `gpuAligner`, also runs KegAlign.

KegAlign runs lastz itself, so each of its jobs keeps its GPUs, and its `--lastzCores` cores, until lastz is done. It needs 1-2 CPU cores for each GPU for spawning lastz jobs.

KegAlign's `run_kegalign` script exits without an error when its `kegalign` is killed or crashes part of the way through, and leaves the alignments it had got to. Cactus checks how `kegalign` ended, and fails the job if it did not finish. A job that fails with `kegalign was ended by signal 9 (SIGKILL)` ran out of memory: Cactus retries it with twice the memory when the batch system reports that, and `--lastzMemory` sets the memory of these jobs.

We've tested KegAlign on Nvidia V100 and A10G GPUs.

Please [cite KegAlign](https://doi.org/10.1101/2024.09.02.610839) if you use it.

### Using GPU Acceleration on a Cluster

Since the GPU aligners are only released in the GPU-enabled docker image, that's the easiest way to run them. When running on a cluster, this usually means the best way to use them is with `--binariesMode docker --gpu <N>`.  This way cactus is installed locally on your virtual environment and can run slurm commands like `sbatch` (that aren't available in the Cactus container), but the GPU aligner itself will be run from inside Docker.

To run the GPU aligners without Docker, `build-tools/downloadGpuTools`, run from the root of a Cactus source checkout, builds them into its `bin/`: hspZ, and KegAlign as well where a CUDA toolkit (`nvcc`) is installed to compile it with. The comments at the top of that script list what each build needs.

**Important**: Consider using `--lastzMemory` when using GPU acceleration on a cluster. Like `--consMemory`, it lets you override the amount of memory Toil requests which can help with errors if Cactus's automatic estimate is either too low (cluster evicts the job) or too high (cluster cannot schedule the job).  

## FastGA

[FastGA](https://github.com/thegenemyers/FASTGA) is a new, extremely fast whole genome pairwise aligner.  You can use it instead of `lastz` in cactus via the (very experimental) `--fastga` option. `FastGA` only aligns up to about 20% divergence, so any gaps in the `FastGA` will be re-aligned with `lastz`.  You can disable the `lastz` fallback by setting `<blast fastga_fill="0">` in the config XML.

FastGA was designed for use with up to 8 cores. If you use more, there probably won't be much speedup (it's fast enough with 8).  If you use many more, then it will probably crash.  In cactus versions up to and including v2.9.9, it will default to using all the cores on your system, so it's crucial to specify `--lastzCores 8` alongside `--fastga`.  In later releases, it defaults to 8 cores so it is not necessary to specifiy `--lastzCores`.  

## Advanced Configuration

Cactus has hudreds of adjustable parameters. We recommend the defaults in most cases, but you can tune them if you want.  The best way to do this is to make a copy of `src/cactus/cactus_progressive_config.xml`, edit that, and then pass it into your cactus command using the `--configFile` option.

It is important to use a configuration file that matches the Cactus version you are using.  If you are using the binary or src cactus release do:

```
cp <CACTUS-INSTALLATION-DIR>/src/cactus_progressive_config.xml ./config.xml
```

If you are running cactus directly from `docker run`, then do (making sure to use the same docker image that you will use to run cactus):

```
docker run --user $(id -u):$(id -g) -v $(pwd):/data --rm -it quay.io/comparative-genomics-toolkit/cactus:v4.0.0 cp /home/cactus/cactus_env/lib/python3.10/site-packages/cactus/cactus_progressive_config.xml /data/config.xml
```

You can then edit `config.xml` and use it to override cactus's defaults by adding `--configFile config.xml` to any cactus command.  If you are using `docker run -v $(pwd):/data` then you would add `--configFile /data/config.xml` to your command instead. 


## Pre-Alignment Checklist

* Are the input sequences softmasked (ideally with RepeatMasker, but WindowMasker may be sufficient)? For mammals we expect at least 40% of the genome to be masked this way. You can use the `cactus_analyseAssembly` tool (included in cactus, and who's output is logged by Cactus) to check how masked the gnomes are. 
* Have you run a small [test alignment](../examples/evolverMammals.txt) to make sure Cactus is properly installed?
* Do you have at least one outgroup species?

## Frequently Asked Questions

**Q**: I installed the Cactus binary release but there's no `cactus` binary in the `bin/` directory!

**A**: The top-level Cactus interface is a Python package that is installed via `pip install` in a Python `virtualenv`.  So the `cactus` executable will be in the `bin/` direcory of the `virtualenv`. 

**Q**: I'm running under macOS using the Docker functionality and get an error from Docker: `docker: Error response from daemon: Mounts denied: [...]`

**A**: Go to your Docker preferences. In the "File Sharing" tab, double-click the last entry ("/path/to/exported/directory") and type in `/var/folders`. (Don't use the `+` button, it won't work because it resolves symlinks before adding).

The reason you have to do this is that the Docker VM requires explicitly listing the directories that can be bind-mounted. The default temp directory on macOS (`/var/folders/...`) is *symlinked* to a directory that is already listed as bind-mountable, but Docker checks the listing before resolving the symlink, returning an error.

**Q**: Why does cactus write some files to `/tmp` when I specify another location with `--workDir`.  

**A**: This is a bug, but you can work around it by running `export TMPDIR=<your desired path>` before running cactus. 

**Q**: How exactly does Cactus use the branch lengths in the input tree?

**A**: The branch lengths are expected to be denoted in substitutions per site and are used in four ways. 

1) to determine lastz parameters. The pairwise distance between species is measured using the branch lengths, and mapped to a set of lastz parameters using the `<divergences>` (inside `<constants>`) and `<divergence>` (inside `<blast>`) elements in the [configuration XML](../src/cactus/cactus_progressive_config.xml). Faster parameters are used for more closely-related species. If you are aligning human and chimp with the correct branch lengths, their distance will be about 0.02, and it will use the fasest parameters which will be several times faster than if, say, the default branch length of 1 was used. 

2) (since v2.6.0) to determine cactus chaining parameters. Similar to above the `<annealingRounds>` (inside `<caf>`) alements are used to set the minimum chain length based on the divergence. A longer length is used for more closely related species, which will result in more syntenic, less fragmented alignments. Shorter lengths are used at higher divergences to boost sensitvity, allowing that longer synteny may not be possible due to structural changes. 

3) to estimate ancestral bases. Here the relative branch lengths are more important -- the base of a descendant that is much nearer to the ancestor will provide more information and will be wieghted higher when estimating it.  

4) to calculate outgroups.  Branch lengths are taken into account by the greedy heuristic used to find the nearest outgroup to the given ancestral event. 

If you do not know the branch lengths, you can leave them out and Cactus will use its default (1). This will cause the alignment to be slower than necessary but the results shouldn't be affected much.  Otherwise, even inexact branch lengths should be fine.  For closely related species `mash dist` is a very easy way to estimate a pairwise distance (`mash` is now included in Cactus). Often you can use `mash` and already-published trees to come up with your branch lengths. 

We are currently working on incorporating a fast genome tree estimation workflow with Cactus.  

**Q**: How much do I have to worry about uncertainty in my guide tree?

**A**:  Changes in the tree topology will affect the alignment, but like the Progressive Cactus paper shows, it'll be fairly minimal for small, local changes. For most data, there is no single correct tree anyway, due to things like incomplete lineage sorting, hybridization and lateral gene transfer.

That said, cactus can handle multifurcations up to a point: runtime increases quadratically with the number of species in the split. So depending on your genome size, you probably won't be able to go much beyond 5. Versions 2.7.2 to 3.3.0 refused them unless `allow_multifurcations="1"` was set in the config, because groups of children could end up never aligned to each other; the alignments of each pair of children are now also chained on their own to join such groups (`<blast multifurcationPairSecondaries="1">`). In a test on simulated mammals, a five-way multifurcation at the root gave an alignment at least as accurate as the binary tree's.

**Q**: I'm running out of memory, or getting crashes, or very long runtimes in one of the `paf_xxxx` tools (`paf_tile, paf_to_bed` etc.). What can I do?

**A**: This is almost always due to Cactus having found too many pairwise alignments in the all-to-all lastz mapping (blast) phase. The only way to get around this is my softmasking the input genomes before running Cactus. For most species, this is best done with RepeatMasker. We do intend to work on lifting this requirement in the future by making cactus's own repeatmasking more robust. As of v2.6.0, Cactus is more tolerant of repetative sequence but the input still needs to be softmasked. 

**Q**: The `--gpu` option isn't working for me.

**A**: Unless you've set up a GPU aligner yourself (see `build-tools/downloadGpuTools`), the GPU option will only work using the gpu-enabled Docker image (name ending in `-gpu`).  If you are running directly from the container make sure you use `docker run`'s `--gpus` option to enable GPUs in your container. If you are using `singularity`, the option is `--nv`.

**Q**: But what if I want to use `--gpu` on my cluster? When I try from inside the GPU-enabled container, none of my cluster commands (ex `qsub`) are available.

**A**: Install the Cactus binary release as described in the instructions on the Releases page.  But run Cactus with `--binariesMode docker` (or `singularity`).  This will let Cactus run the GPU aligner (and all other binaries) directly from the container, while itself running from the Python virtualenv.

**Q**: I get an error to the effect of `ERROR: No matching distribution found for toil[aws]==xxxx` when trying to install Toil.

**A**: This is probably happening because you are using Python 3.6. Toil and Cactus require Python >= 3.7.  Use `python3 --version` to check your Python version.

**Q**: I get an error to the effect of `toil.batchSystems.abstractBatchSystem.InsufficientSystemResources: The job cactus_cons is requesting 66623310306 bytes of memory, more than the maximum of 34359738368 bytes of memory that SingleMachineBatchSystem was configured with, or enforced by --maxMemory. Scale is set to 1.0.”`.  What's going on?

**A**: As of version 2.6.0, Cactus is now trying to (conservatively) estimate the memory usage of each job, which is required for must cluster schedulers.  This can be annoying if, like in the above scenario, the estimate is too conservative to even try running on your machine.  So you can use the `--consMemory` option to override it.  Ex. use `--consMemory 32Gi` to force Cactus to reserve exactly 32 Gigs for each cactus consolidated job. `--maxMemory` and `--defaultMemory` can also be used to clamp the memory of big jobs from above and below, respectively. 

**Q**: I get a `ModuleNotFoundError: No module named 'backports'` when I run Cactus.

**A**: This is a bug in Toil 7.0 that affects Python3.8.  If you run into this, run `python3 -m pip install -U backports.zoneinfo`