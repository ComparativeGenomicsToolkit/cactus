# The Minigraph-Cactus Pangenome Pipeline

Minigraph-Cactus is included in the [Cactus Software Package](../README.md) and is suitable for aligning similar samples, such as those from the *same species*. See [Progressive Cactus](./progressive.md) for aligning different species. 

Please cite the [Minigraph-Cactus paper](https://doi.org/10.1038/s41587-023-01793-w) when using Minigraph-Cactus.

## Table of Contents

* [Pangenome Data](#pangenome-data)
* [Quick-Start](#quick-start)
* [Recommended Command](#recommended-command)
* [Introduction](#introduction)
* [Interface](#interface)
* [VCF Output](#vcf-output)
* [Graph Reference Paths (--gref)](#graph-reference-paths---gref)
* [Realigning Tandem Repeats (--pgrealign)](#realigning-tandem-repeats---pgrealign)
* [Realigning Centromeres (--centrolign)](#realigning-centromeres---centrolign)
* [Output](#output)
* [Patching Assemblies (cactus-panpatch)](#patching-assemblies-cactus-panpatch)
* [Advanced Configuration](#advanced-configuration)
* [Visualization](#visualization)
* [Pangenome Statistics (panacus)](#pangenome-statistics-panacus)
* [Yeast Graph](#yeast-graph)
* [MHC Graph](#mhc-graph)
* [GRCh38 Alts Graph](#grch38-alts-graph)
* [Human Graph](#hprc-graph)
* [Tutorials](#tutorials)
* [Frequently Asked Questions](#frequently-asked-questions)

## Pangenome Data

Some pangenomes constructed with Minigraph-Cactus, along with all material to reproduce, can be found [here](./mc-pangenomes/README.md). 

## Quick-Start

The Mingraph-Cactus pipeline is run with `cactus-pangenome`. Its input is a text file with two columns, separated by whitespace, denoting sample name and fasta URL, respectively. All output is written to a directory specified with `--outDir`. All output filenames are prefixed with the value of `--outName`.

Begin by making a pangenome for tiny simulated primates:

```
cactus-pangenome ./js ./examples/evolverPrimates.txt --outDir primates-pg --outName primates-pg --reference simChimp --vcf --giraffe --gfa --gbz
```

If it worked properly, the input sequences should show up as contigs in the GFA:
```
zcat primates-pg/primates-pg.gfa.gz | grep '^W' | awk '{print $1 "\t" $2 "\t" $3 "\t" $4 "\t" $5 "\t" $6 }' | more
W	simChimp	0	simChimp.chr6	0	596350
W	simGorilla	0	simGorilla.chr6	0	599081
W	simHuman	0	simHuman.chr6	0	597871
W	simOrang	0	simOrang.chr6	0	591073
```

The reference path, which will be treated differently by some vg tools (for efficiency), will be identified in the header:
```
zcat primates-pg/primates-pg.gfa.gz | head -1
H	VN:Z:1.1	RS:Z:simChimp
```

The VCF will be based on the reference path (simChimp) and have a sample for each haplotype :
```
gzip -dc primates-pg/primates-pg.vcf.gz | grep CHROM -A 1
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	simGorilla	simHuman	simOrang
simChimp.chr6	15	>1>4	T	G	60.0	.	AC=1;AF=0.333333;AN=3;AT=>1>2>4,>1>3>4;NS=3;LV=0	GT	0	0	1
```

The three input files needed for giraffe are produced:
```
ls -hs primates-pg/primates-pg.d2.*
4.8M primates-pg/primates-pg.d2.dist  2.5M primates-pg/primates-pg.d2.gbz  6.1M primates-pg/primates-pg.d2.min
```

By default, `--giraffe` will produce frequency filtered indexes, with a default minimum coverage of 2 (hence the `.d2`). This means only nodes covered by two haplotypes will appear in the index. This helps `vg giraffe` performance considerably (though a version of Giraffe that no longer needs it is under development). The dataset here is too small for this to be useful.  To index the clipped but unfiltered graph, use `--giraffe clip` or use `--giraffe full` to index the full, unclipped graph. See more detailed explanations below. 


## Recommended Command

This is the command we currently recommend for a human pangenome on a Slurm cluster. It is kept up to date as the pipeline changes, so where it differs from an older example further down this page, use this one.

```
cactus-pangenome ./js ./test/bigeval/suites/hprc30.seqfile --outDir hprc30 --outName hprc30 \
    --reference CHM13 GRCh38 \
    --mgSplit --pgrealign --delEdgeFilter 1000000 \
    --gbz --haplo --vcf --vcfwave --snarlStats \
    --batchSystem slurm --batchLogsDir batch-logs --retryCount 5 \
    --consCores 32 --mgCores 12 --mapCores 12 --indexCores 32 --vcfwaveCores 18
```

The seqfile is the 30-haplotype set Cactus is tested on: CHM13, GRCh38 and both haplotypes of 14 HPRC samples. Put your own seqfile and `--reference` in their place.

| Options | Why |
|---|---|
| `--reference CHM13 GRCh38` | The first sample is the reference of the graph and of the VCF. The others are kept whole as reference paths too. See [Multiple Reference Samples](#multiple-reference-samples). |
| `--mgSplit` | Builds and maps the minigraph one chromosome at a time. It is faster on large inputs and handles regions that are homologous to several chromosomes better. See [Running Minigraph on Chromosomes Independently](#running-minigraph-on-chromosomes-independently). |
| `--pgrealign` | Realigns tandem repeats in each chromosome graph. See [Realigning Tandem Repeats](#realigning-tandem-repeats---pgrealign). |
| `--delEdgeFilter 1000000` | Cuts joins of 1 Mb or more that a single haplotype makes, which are usually misassemblies and otherwise leave one giant snarl each. Only edges are cut: the full graph keeps every base. See [Output](#output). |
| `--gbz --haplo --vcf --vcfwave --snarlStats` | The outputs: a GBZ graph, the haplotype sampling indexes for `vg giraffe`, VCFs with and without vcfwave normalization, and a table of snarl sizes. See [Output](#output) and [VCF Output](#vcf-output). |
| `--batchSystem slurm --batchLogsDir batch-logs` | Runs each job through Slurm, from the head node, with extra Slurm logging in a scratch directory. See [Running on Clusters or Cloud](#running-on-clusters-or-cloud). |
| `--retryCount 5` | A failed job is tried up to 5 more times. One that ran out of memory or time is retried with twice as much, which is on by default. |
| `--consCores`, `--mgCores`, `--mapCores`, `--indexCores`, `--vcfwaveCores` | The cores each kind of job asks for. Set them to fit your nodes. See [Pipeline](#pipeline). |

On this input, without `--pgrealign`, the command used about 415 core-hours, and its largest job peaked at about 145 GiB of memory.

## Introduction

Minigraph-Cactus uses [minigraph](https://github.com/lh3/minigraph) to construct a pangenome graph of structural variation in a set of input assemblies. The assemblies are then mapped back to this graph using minigraph.  These mappings are used as input to [Cactus](../README.md) to construct a new graph that contains variants of all sizes, allowing the input assemblies to be encoded as embedded paths in the graph. The graph is output in  pangenome graph formats such as [vg](https://github.com/vgteam/vg) and [GFA](https://github.com/GFA-spec/GFA-spec), in addition to the usual [HAL](https://github.com/ComparativeGenomicsToolkit/hal).

Pangenomes from Minigraph-Cactus are indexable for and ready for read mapping with [vg Giraffe](https://github.com/vgteam/vg/wiki/Mapping-short-reads-with-Giraffe). 

Unlike Progressive Cactus, Minigraph-Cactus does depend on a predetermined reference genome.  This genome is guaranteed to be acyclic and unclipped in the final graph.  Other genomes in the graph can still be used as reference coordinate systems, however.  For example, we achieved great variant calling performance when projecting mapped reads on a CHM13-referenced graph onto GRCh38. 

## Interface

To run the Minigraph-Cactus pangenome pipeline, the basic format is:

```
cactus-pangenome <jobStorePath> <seqFile> --outDir <output directory> --outName <output file prefix> --reference <reference sample name>
```

The `jobStorePath` is where intermediate files, as well as job metadata, [will be kept by Toil](https://toil.readthedocs.io/en/latest/running/introduction.html#job-store). **It must be accessible to all worker systems.** 


The `seqFile` is a two-column  mapping sample names to fasta paths (gzipped fastas are supported). The seqfile is the same as Progressive Cactus, except a tree is not specified.

Unlike for Progressive Cactus, **Minigraph-Cactus ignores softmasking of the input sequences**. You therefore do not need to mask the input. And like Progressive Cactus, **hardmasking is not recommended**.

### Running on Clusters or Cloud

Please see the Progressive Cactus documentation for how to run Cactus on [SLURM](./progressive.md#running-on-a-cluster) and [AWS](./progressive.md#running-on-the-cloud).

### Sample Names

Sample names follow the [PanSN](https://github.com/pangenome/PanSN-spec) convention, where the "`#`" character specifies the haplotype.  For haploid samples, just use the sample name (which is haplotype `0`).  For diploid or polyploid samples, use the form `SAMPLE#HAPLOTYPE` where `HAPLOTYPE` is `1` or `2` for a diploid sample etc:

```
# Diploid sample:
HG002#1  ./HG002.paternal.fa
HG002#2  ./HG002.maternal.fa

# Haploid sample:
CHM13  ./chm13.fa
```

These names are used as-is throughout the pipeline and in its output: the HAL and MAF genomes are `HG002#1`, `HG002#2` and `CHM13`, and the graph paths and VCF samples are their PanSN equivalents (`HG002#1#chr1`, sample `HG002`).  A haploid sample can also be given as `CHM13#0`, which is the same genome as `CHM13`.

A "`.`" can be used anywhere in a sample name (ex `KOLF2.1J`), except for one case kept for backward compatibility: Cactus used to specify haplotypes as `SAMPLE.HAPLOTYPE`, so in the seqfile, a name with no `#` that ends in `.N`, where `N` is an integer, is still read as haplotype `N` and renamed to `SAMPLE#N` (with a warning).  So `HG002.1` is `HG002#1`, and to keep the version of an accession like `GCA_054883195.1` in its name, its haplotype must be given explicitly: `GCA_054883195.1#0`.  This old reading can be switched off by setting `dotHaplotypes="0"` in the `<graphmap>` section of the config (see `--configFile`), and will be off by default in a future release.

Names given on the command line (ex `--reference`) are first looked for as they are among the seqfile's genomes, so `--reference GCA_054883195.1` finds `GCA_054883195.1#0`, and otherwise read as the seqfile's are (`--reference HG002.1` finds `HG002#1`).  `cactus-graphmap-join` has no seqfile to look in, so give it such a name with its haplotype (`--reference GCA_054883195.1#0`).  A HAL made by an older Cactus, which named its haplotypes `SAMPLE.HAPLOTYPE`, can be updated with `halRenameGenomes`.

### Contig Names

Ideally, the sequence/contig names in the input FASTA files should be as simple as possible. Ex:
```
>chr1
AAAA....
>chr2
CCCC....
etc
```
They do not need to be globally unique: the same contig name can be present in more than one input FASTA file.  But the same name can only appear once per file: you cannot have a genome with two `chr1`s (you will get an error almost right away in this case).  Some other things to know about contig names:


* If you have a name of the form `HG002#0#chr1`, then `cactus-pangenome` will automatically ignore everything up to and including the last `#` character (leaving just `chr1`).  The sample name and haplotype will be derived from the Sample Name in the seqfile (as described above). 
* `vg` can sometimes output paths with names like `HG002#0#chr1#0`.  This will be interpreted as `0` and almost surely lead to trouble.  You must manually correct this type of input before running `cactus-pangenome`.
* Path subranges denoted by suffixes of the form `:start-end` (1-based, inclusive) are now supported (v2.8.1). The subrange information will be properly handled in the final output (VCF,GFA,GBZ etc). 
* `:` characters in contig names that are not part of subranges will be automatically replaced with `_` in the output, as they can otherwise confuse the pipeline. 
* Anything after the first space in a contig name is ignored.

### Reference Sample

The `--reference` option must be used to select a "reference" sample.  This sample will:
* Never be clipped.
* Never be self-aligned ie its path in the output graph will be acyclic
* Only visit nodes in their forward orientations
* Be a "reference-sense" path in vg/gbz and will therefore be indexably for fast coordinate lookup
* Be the basis for the output VCF and therefore won't appear as a sample in the VCF
* Be used to divide the graph into chromosomes

It is therefore extremely important that the reference sample's assembly be **chromosome** scale.  If there are many small contigs in the addition to chromosomes in the reference assembly, then please consider specifying the chromosomes with `--refContigs`. If you still want to keep the other contigs, add `--otherContig chrOther` (see explanation below).

### Multiple Alignment Scoring Parameters

By default, the substitution, match and gap scores are trained from the input data, in the minigraph construct phase.  Random pieces of up to four typical input genomes are mapped to the (first) reference sample with `minimap2`, and cPecan's pair HMM is fitted to those alignments.  The scores are then used in the cactus alignment phase to compute the base-level multiple alignment, and to set minigraph's base-alignment penalties in the graphmap phase.  With `--mgSplit`, each chromosome is trained separately, and a chromosome that can't be (too small, or training fails on it) borrows the model of one that was.  Training never fails the run: without any model, the default scores are used.

The default scoring parameters, found in the config XML file, are derived from the HOXD70 matrix used in `lastz` and are most appropriate for very diverged genomes. But for pangenomes these scores can lead to, for example, long runs of transitions that really should be gaps, which the data-derived scores avoid.

Training is controlled by attributes of `<graphmap>` in the config: `lastTrain="0"` turns it off (the name is from LAST's `last-train`, which Cactus used to train with), `lastTrainMap="0"` leaves minigraph's own penalties in place, and `trainPartners`, `trainPieces` and `trainPieceLength` set the sample (by default 1000 pieces of 10kb, from up to four genomes).  The `--lastTrain` option is deprecated: it only turns training on, with a warning.

You can also use the `--scoresFile` to input a `.train` file and use the scores contained in it to override cactus's defaults (training is then skipped): one cactus wrote (`cactus-minigraph` writes its model next to the graph), or one from `last-train`.  Be careful: only fully symmetric scoring matrices are accepted.  With the step-by-step interface, give `cactus-graphmap` and `cactus-align` the model with `--scoresFile`; with `--batch`, `cactus-graphmap` reads it from the chromfile, as `cactus-align` does with `--scoresFromChromfile`.

### Self-Alignment and the Collapse Option

The `--collapse` option, added as an experimental prototype in [v2.9.1](https://github.com/ComparativeGenomicsToolkit/cactus/releases/tag/v2.9.1), can be used to incorporate self-alignments into the pangenome, *including the reference sample*.  This will produce a more compact graph with, for example, tandem duplications being represented as cycles (like PGGB) rather than insertions (like minigraph). It also drops the invariant (see above) that the reference path by acyclic -- with this option, the reference path can contain cycles. The `--collapse` option is implemented by running `minimap2` using options found in the `minimapCollapseOptions` parameter in the configuration XML to align each input *contig* with itself. These self alignments are fed into Cactus alongide the usual sequence-to-minigraph alignments.

Note: Haplotype indexes (`--haplo`) cannot always be built for collapsed graphs. If haplotype indexing fails when using `--collapse`, a warning will be printed in the log and the failing index will not appear in the output (but the program will not crash).

### Multiple Reference Samples

The `--reference` option can accept multiple samples (separated by space). If multiple samples are specified beyond the first, they will be clipped as usual, but end up as "reference-sense" paths in the vg/gbz output.  They can also be used as basis for VCF, and VCF files can be created based on them with the `--vcfReference` sample.

For example, for human data one might consider using `--reference CHM13 GRCh38 GRCh37 --vcfReference CHM13 GRC3h8`.  This will make a graph referenced on CHM13, but will promote GRCh38 and GRCh38 to reference-sense paths so that they could be used, for example, to project BAMs on in `vg giraffe`.  Two VCFs will be output, one based on CHM13 and one based on GRCh38. 

Note: if you are using the step by step interface instead of `cactus-pangenome`, make sure to pass the same `--reference` options to each tool!

### Running Minigraph on Chromosomes Independently

By default, minigraph construction and mapping are performed at the whole-genome level, then split by (reference) chromosome so that Cactus (and some subsequent processing) can be run one chromosome at a time.  The `cactus-pangenome --mgSplit` option runs construction and mapping independently at the chromosome level instead, letting each chromosome pick its own minigraph construction ordering, which can improve accuracy.  It costs extra computation, since construction and mapping run twice, and makes for a more involved workflow: on a CHM13 pangenome of 30 HPRC haplotypes, `--mgSplit` gave 15% fewer small-variant and 7% fewer structural-variant errors against GIAB HG002, for 2.5 times the CPU time.

`--mgSplit` builds each chromosome's graph against the whole primary reference genome, so that a region homologous to several chromosomes (the acrocentric short arms, say) can be filtered out as ambiguous, as it is in the whole-genome pipeline, and prunes the off-chromosome material back out before `cactus-align`.  Setting `wholeGenomeRef="0"` in the `<graphmap_split>` section of the configuration XML builds each chromosome's graph on that chromosome's reference only instead.

`--mgSplit`'s first pass only decides which chromosome each contig goes to, and it bins most contigs by k-mers instead of mapping them, with `rgfa-bin` from [cactus-gfa-tools](https://github.com/ComparativeGenomicsToolkit/cactus-gfa-tools).  A contig goes to a reference chromosome when enough of its k-mers are found once in the reference, on that chromosome, by the same `minQueryCoverages`, `minQueryCoverageThresholds` and `minQueryUniqueness` thresholds that `rgfa-split` applies to its mappings.  Only the rest, mostly acrocentric short arms and small fragments, are mapped with minigraph to the reference-only graph and binned by `rgfa-split`, so `<outName>.refonly.paf` and `<outName>.refonly.gaf.gz` hold only those contigs and the reference.  On the HPRC v1.1 assemblies, 2.5% of the sequence was left to be mapped (1.4% on more contiguous recent assemblies), and no contig went to a different chromosome than mapping sent it to.  Setting `kmerBinning="0"` in `<graphmap_split>` maps every contig instead.  The step-by-step interface below always maps every contig.

The step-by-step interface supports the `wholeGenomeRef="0"` form (the whole-reference one has no step-by-step equivalent), and on the small included example would look like

```
cactus-minigraph js examples/evolverPrimates.txt ep.sv.gfa.gz --refOnly --reference simChimp 
cactus-graphmap js examples/evolverPrimates.txt ep.sv.gfa.gz ep.paf --reference simChimp --mgSplit --outputFasta ep.sv.fa.gz
cactus-graphmap-split js examples/evolverPrimates.txt ep.sv.gfa.gz ep.paf --reference simChimp --mgSplit --outDir out-split
cactus-minigraph js ./out-split/chromfile.txt out-construct --reference simChimp --batch
cactus-graphmap js ./out-construct/chromfile.mg.txt out-map --reference simChimp --batch
cactus-align js ./out-map/chromfile.gm.txt out-align --reference simChimp --outVG --pangenome --batch
cactus-graphmap-join js --vg out-align/*.vg --hal out-align/*.hal --sv-gfa out-construct/*.sv.gfa.gz --reference simChimp --outDir out-join --outName ep --gb
```

### Zipping Alleles onto the Reference (zipAlleles)

minigraph stores an allele as novel sequence whenever it cannot align it to the graph at construction time, even when the allele is a copy of sequence the graph already has, such as an inversion of the reference.  Cactus cannot merge two separate minigraph nodes later, so such an allele stays a giant insertion, and an inversion never reaches the VCF.  So by default Cactus runs `rgfa-zip` (from [cactus-gfa-tools](https://github.com/ComparativeGenomicsToolkit/cactus-gfa-tools)) on the graph after construction: each allele is aligned with `minimap2`, on both strands, to the reference window it bypasses, and where the homology is confident (by default at least 5 kb at 95% gap-compressed identity, in a unique placement) the allele is replaced by the sequence it duplicates.

The zipped graph replaces the constructed one in every later stage, and it is what `<outName>.sv.gfa.gz` holds.  Beside it go `<outName>.sv.unzipped.gfa.gz`, the graph as minigraph built it, and `<outName>.sv.zip.tsv`, `rgfa-zip`'s report, with one row per candidate and its outcome.  With `--mgSplit`, each chromosome's graph is zipped, and these files are in `chrom-minigraph/`, named after the chromosome (the unzipped graph there still holds the whole reference, which is pruned from the final one).  With the step-by-step interface, give `cactus-graphmap-join` the graphs as `--sv-gfa <dir>/*.sv.gfa.gz`: a looser `*.gfa.gz` also matches the unzipped graphs beside them.  If `rgfa-zip` fails, the run fails, with its inputs and log in `<outDir>/zip-failed/`.

Three `<graphmap>` attributes in the configuration XML control it:

* `zipAlleles`: `1` (the default) to run it, `0` to keep the graph as minigraph built it.
* `zipOptions`: options passed to `rgfa-zip`.  The default, `-b 5000 -i 0.95 -G 50 -x asm20 --no-alt`, is `rgfa-zip`'s own defaults (the minimum chain length, the minimum gap-compressed identity, the indel length that splits an alignment, and the `minimap2` preset) plus `--no-alt`, which zips onto the reference only.  Without `--no-alt`, a second pass zips alleles onto parallel alleles with the same bounding nodes.
* `zipWalks`: where `rgfa-zip` gets the haplotype walks it aligns and checks its edits against.  `creator`, the default, rebuilds one walk per minigraph insertion from the graph alone.  `gaf` first maps every input genome to the unzipped graph as `cactus-graphmap` does, and gives `rgfa-zip` the walks observed there (kept as `<outName>.sv.unzipped.gaf.gz`).  That recovers zips the graph alone cannot show to be safe, for the cost of an extra round of mapping.

`zipAlleles` cannot be used with `--inGAF` (without `--remap`) to add genomes to a graph, since the reused mappings would no longer resolve against the zipped graph: set `zipAlleles="0"` for that (see [Starting From an Existing Graph or Mappings](#starting-from-an-existing-graph-or-mappings)).

### Overlapping Mappings (GAFOverlapFilterExact)

`minigraph` can map two parts of a contig to the same place, or one part to two places.  Before the mappings are turned into the PAF `cactus-align` reads, `gaffilter` (from [cactus-gfa-tools](https://github.com/ComparativeGenomicsToolkit/cactus-gfa-tools)) settles every query overlap.  Its original rule deletes a mapping, whole, when it does not beat each mapping overlapping it by `GAFOverlapFilterRatio` (5x, in MAPQ or else block length) and the overlap covers `GAFOverlapFilterMinLengthRatio` (a quarter) of it.  A long mapping that overlaps a paralog by a few tens of kb thus loses all of its length, and that sequence is left unaligned.

By default (`GAFOverlapFilterExact="1"` in `<graphmap>`) it does not delete whole mappings, but resolves each overlap exactly, per query segment (`gaffilter -x`):

* Each query segment between mapping ends goes to the mapping that beats every other mapping claiming it, if there is one, so a mapping keeps everything it does not lose.  Identity is tried first: a mapping that aligns the segment at least 1% more identically than another (`GAFOverlapFilterExactWinIdent`) beats it, whatever their MAPQs and lengths.  A segment nobody wins is left unaligned, as before.
* Sequence the original rule would not have anchored is held to more: at least 98% identity to the reference, and it may not place reference sequence the same haplotype already covers.
* The structure it adds is tested.  Along each contig, the pieces form a colinear backbone and excursions off it.  A new excursion is kept as it is when it is a two-sided rearrangement bounded by the backbone around it (an inversion in place, say).  Otherwise it keeps its sequence, but each junction it would make with the backbone is broken by a query gap of `GAFOverlapFilterExactGap` (31 kb), so that it can only end up as an isolated fragment rather than a jump edge or a giant snarl.

`<outName>.paf.junctions.tsv` beside the PAF (with `--mgSplit`, `chrom-graphmap/<chrom>.paf.junctions.tsv` per chromosome) lists, for review, every junction between two pieces placed apart on the reference, what the filter did with it, and how many haplotypes share it (`recurrence`).

`GAFOverlapFilterExact="0"` gives the original rule, whole-mapping deletion, and `GAFOverlapFilterExactWinIdent="0"` turns the identity test off.  The other `GAFOverlapFilterExact*` attributes are described in the [config](../src/cactus/cactus_progressive_config.xml).

A mapping shorter than `minGAFBlockLength` (250 kb) of a contig longer than that puts out no other mapping here (the exact filter passes it on whole).  `cactus-graphmap-split` and `cactus-align` then drop its PAF lines unless it is at least `minShortGAFBlockIdentity` (98.5%) identical, as sequence that most haplotypes share, such as pericentromeric sequence, can map in short blocks; the short mappings kept settle their overlaps in the PAF by the original rule (`PAFOverlapFilterRatio`), like every other line.  `minShortGAFBlockIdentity` above 1 drops every short mapping, as before.

### Two Mappings to the Same Place (PAFOneToOneFilter)

The overlap filter above makes a contig's mappings one-to-one along the contig.  It does not stop one haplotype from being mapped twice to the same stretch of the graph, by two contigs or by two parts of one.  The haplotype's path then passes through that stretch twice.  That is right for a duplication, where both copies are about as similar to the graph as each other.  It is wrong when one of them is a paralog whose own copy is missing from the graph, or went unmapped: it stands out by its mismatches, and every one of them becomes a variant at the wrong place.

`PAFOneToOneFilter="1"` in `<graphmap>` (the default; `"0"` turns it off) runs the one-to-one step of `paf-unalign` (from [cactus-gfa-tools](https://github.com/ComparativeGenomicsToolkit/cactus-gfa-tools)) once on the merged PAF of each mapping run.  Wherever two or more mappings of one input genome cover the same position of the same minigraph node, the ones whose local mismatch rate is less than `PAFOneToOneFilterMargin` (0.005, so one mismatch per 200 bases) above the best one's are kept, and that stretch is cut out of the others.  The rest of each mapping is kept, and the sequence that was cut is left unaligned there.  The first reference is never cut, and `--mgSplit`'s reference-only pass does not run the filter.  Each run logs how much was covered more than once and how much of that was cut.

### Inversions Between Inverted Repeats (PAFDivergentStretchFilter)

An inversion that arose by recombination between two inverted copies of a repeat has its breakpoints somewhere inside the copies.  minigraph tends to place them at the inner ends instead, so a contig that carries the inversion has its repeat arms mapped forward, each to the copy it does not come from.  They align, at the divergence between the two copies (5-10% is typical), and in the graph every one of those mismatches is a variant at the wrong place.  The right mapping of an arm, the inverted one extended outward into the other copy, is not among the mappings, so no filter can choose it.

`PAFDivergentStretchFilter="1"` in `<graphmap>` (the default; `"0"` turns it off) adds the divergent step to that run of `paf-unalign`, after the one-to-one step and on the mappings it leaves.  It looks for divergent stretches along each contig, one strand at a time: runs of at least three 500 bp bins, each at 2% mismatch or more, and at `PAFDivergentStretchFilterMinRate` (0.03) together.  A stretch is cut out of the mappings when it is on the contig's minority strand (the strand fewer of its bases are mapped on), or within `PAFDivergentStretchFilterMaxDistance` (100 kb) of a mapping of at least 1 kb on that strand.  The rest of each mapping is kept, and the sequence that was cut is left unaligned there.  A divergent stretch with no strand switch near it is left alone, as it is as likely to be real divergence: the HLA class II genes are 5% and more from the reference over tens of kilobases in many haplotypes.  The first reference is never cut, and `--mgSplit`'s reference-only pass does not run the filter.  Each run logs how many stretches it found and how much it un-aligned.

`PAFDivergentStretchRehome="1"` (the default; `"0"` turns it off) also gives the stretches that were cut the mapping they should have had: the rehome step of `paf-unalign`, in the same run.  Each stretch is mapped with minimap2 to the reference contig that the graph's reference segments spell, and a hit on the other strand is kept where it continues the inverted mapping beside the stretch, is clearly better than what was cut (at most half its mismatch rate), and does not overlap what the genome already has mapped.  It is written as new mappings to the graph's reference segments.  A stretch with no such hit stays unaligned.  The step needs the graph and the input genomes' sequences, and runs minimap2 on `<graphmap cpu>` threads.  Its job holds the sequences on disk, uncompressed, up to 128 GiB of them: with more, the genomes are split into batches of up to 128 GiB each, and each batch's mappings are filtered in a job of its own, which gives the same mappings.  A run without `--mgSplit` at HPRC scale (464 haplotypes, some 1.4 TB of sequence) makes about 11 such jobs; with `--mgSplit`, each chromosome's job holds only that chromosome's sequences (about 115 GB for chr1 at that scale), so each stays one job.  Its options (see `paf-unalign`'s usage) go in `PAFDivergentStretchFilterOptions`, and are refused when the step is off.

Re-homing can make the largest snarl of a graph larger.  Where a haplotype carries a large inversion between inverted repeats, the re-homed arms join the sequence on either side of the inversion to each other, so one snarl spans the whole inversion, where before the inverted mapping was there but no snarl enclosed it.  In a 30-genome HPRC test build, a 7.3 Mb pericentric inversion of chr7 in one haplotype made the largest snarl grow from 5.5 to 9.4 Mb, while the counts of snarls over 10 kb and 100 kb went down.

### Subtelomeres and Telomeres (ggs-ends, telomereAnchors)

The last 100-500 kb of a chromosome, its subtelomere, is often a block shared with other chromosome ends, and which block an end carries varies between haplotypes.  In the HPRC v2.1 graph, 81% of 6p ends lost a block of at least 100 kb at the telomere to clipping (68% of 8p, 42% of 9q and 28% of 16p), nearly always one that came from another chromosome's end, and most ends lost 2-20 kb of telomere.  Two default options keep them:

* minigraph's `--ggs-ends` (in `minigraphConstructOptions`, from the pinned [glennhickey/minigraph](https://github.com/glennhickey/minigraph)) adds the part of a contig that overhangs a chromosome end of the graph, if it is at least `--ggs-end-min` (10 kb) long, as a tip of its own.  Stock minigraph leaves such an overhang out of the graph, so `cactus-align` had nothing to align it to and the join clipped it.
* `telomereAnchors="1"` in `<graphmap>` anchors every contig's telomere array to a synthetic telomere for an arm of its reference contig (`tel_<contig>p` or `tel_<contig>q`, added to the `_MINIGRAPH_` genome) in `cactus-align`.  A contig's reference contig is the one that the `rc:Z:` tags of its mappings put most of its aligned bases on (the reference's contigs take their own names), so an alignment job can hold any number of chromosomes.  An array is the job's telomere repeat read inward (`(CCCTAA)n` for `TTAGGG`, with its common variants; see below for other motifs), at least `telomereMinArray` (500 bp) long and starting within `telomereMaxOuter` (3 kb) of the contig end.  It is aligned to the target with its outer end pinned to the target's, the mappings that reached into it are trimmed back to its inner edge, and the alignment is given to CAF as a constraint, which no minimum chain length melts.  The reference's array is pinned one repeat unit further in than the others, so that their telomeres overhang the reference's outermost base by up to 14 bp, which the clip trims, and nearly all of them then pass through it: `vg haplotypes` only samples a chromosome end from the haplotypes whose paths pass through the reference's end.  Telomeres then align across haplotypes whatever subtelomere they hang off, the tips `--ggs-ends` made align among the haplotypes that carry the same block, and the clip keeps both, as they are now aligned to `_MINIGRAPH_`.

The two go together: without the anchors, the join removes the new tips as stubs, and some nearby ends lose more than before.  On 40 HPRC haplotypes of chromosomes 5, 6, 8, 9, 12, 16, 19 and 20 (`--mgSplit`), the clip graph kept 99.9% of the telomere sequence, against 39% without either option (and 28% with `--ggs-ends` alone), and 98% of the subtelomere blocks from other chromosome ends, against none (3 of 131 were still clipped).  618 of the 640 haplotype ends reached the reference's end, so `vg haplotypes` could sample 37-40 of the 40 haplotypes at every chromosome end; with the reference pinned like the others, it was as few as 3.  The clip graph was 0.26% bigger, and clipping away from the chromosome ends did not change.  Sequence past an array that is not telomere (`(TTAAAG)n`, say) is left unaligned, and the array is anchored at its own outer edge.

A haplotype's array is anchored only if the sequence behind it is aligned to the same reference contig: the contig's alignments to it, after the PAF filters, must cover at least `telomereSupportMin` (1 kb) of the `telomereSupportWindow` (50 kb) inward of the array.  Otherwise the telomere would be the only part of its end aligned to the arm, and the clip graph would keep it as a fragment cut off from the rest of its contig.  The alignments that count are those `cactus-align` gets, so a subtelomere that maps better to another chromosome (and is pruned there), fails a filter or was never mapped gives no support.  In the v4.0.0 HPRC graph that was the case for 717 of 18,910 haplotype telomeres: 469 of the 797 at acrocentric p arms, whose subtelomeres map to other acrocentrics, 83 of the 85 at chrYp (CHM13's PAR is masked, so they map to chrX), 113 at 4q and 10q, and 52 elsewhere.  The reference's arrays are anchored regardless.  Set either attribute to 0 to anchor every array.

Each alignment job chooses its telomere motif from `telomereMotifs` in `<graphmap>`.  The default list covers vertebrates and most animals (`TTAGGG`), plants (`TTTAGGG`), most insects (`TTAGG`), nematodes (`TTAGGC`), beetles (`TCAGG`, `TTGGG`), green algae (`TTTTAGGG`), *Cestrum* (`TTTTTTAGGG`), ciliates (`TTGGGG`, `TTTTGGGG`) and *Allium* (`CTCGGTTATGGG`).  A job takes the motif that has a perfect run, read inward from the end, at the most contig ends, provided that is at least 2 ends, at least 4 times as many ends as have such a run read the other way (as a satellite would) and at least 3 times as many as any other motif has.  Otherwise it anchors nothing and says so in the log.  Genomes without regular telomeres (budding yeast, *Drosophila*) choose nothing.  If two motifs come too close, list the right one alone, which every job then takes.  An array must also hold a perfect run of `telomereMinRun` (72 bp) or 12 repeat units, whichever is longer.  That leaves out an interstitial telomeric repeat where a contig breaks next to one (they are degenerate: at most 54 bp perfect in CHM13, against at least 84 bp in the T2T telomeres of 21 HPRC haplotypes), which would otherwise join the telomere to the middle of the chromosome.  These thresholds were set on human data: in the maize Mo17 and tomato VF36 T2T assemblies they leave 11 of 44 telomeres unanchored, and the telomere arrays of the *C. elegans* CB4856 assembly (101-432 bp) are all under `telomereMinArray`.

On 13 *Arabidopsis thaliana* genomes (`--mgSplit`, Col-CC as the reference), every chromosome's job chose `TTTAGGG` and anchored all 104 telomere arrays.  The clip graph kept 99.87% of the telomere sequence, against 69% with neither option (none of any Chr1q telomere), and `vg haplotypes` could sample 95 of the 96 haplotype ends, against 73.  `--ggs-ends` made minigraph's graph construction 57% slower there (30 minutes against 19).  On human chromosomes 16, 19 and 20 of the 40 haplotypes above, one `--noSplit` job anchored the same 245 ends as one job per chromosome, and kept the same 99.91% of the telomere sequence, with the same number of haplotypes reaching each end.  Alignments tagged `ct:i:1` in a pangenome PAF are what `cactus_consolidated` gets as constraints (`--constraintAlignments`), which CAF applies before each annealing round and again after the last melting.

### Input Cut at Shared Anchors (`--pinEnds`)

A pangenome can be built piece by piece: cut every assembly at anchors (sequences that all the haplotypes share exactly, such as unique k-mers or MUMs), align each piece of the genome on its own, and put the graphs back together.  For that, each piece's graph must begin and end on nodes that all of its paths share, and nothing in the alignment guarantees it: a mapping can stop short of a contig's end, and a short alignment at an end can be filtered out.

`--pinEnds` (`cactus-pangenome`, `cactus-graphmap`, `cactus-graphmap-split` and `cactus-align`; `endPins="1"` in `<graphmap>`) guarantees it.  In each alignment job, every contig end that is an exact copy of an end of a contig of the reference (the first `--reference`) is aligned to it, as a constraint that is kept whatever else is filtered.  So if every piece begins with its left anchor and ends with its right one (neighbouring pieces overlap by the anchor), the paths of each piece's graph all begin on the reference's first nodes and end on its last, over at least the anchor, and two neighbours can be joined there.

* A contig end matches a reference end if the two begin with the same `endPinMinLength` bp (20), read from the end inward.  The strand doesn't matter: a reversed contig's 3' end is pinned to the reference's 5' end.
* The pin is everything the two share exactly from the end, up to `endPinMaxLength` bp (10000) and half of either contig: the whole anchor, and whatever identical sequence follows it.
* Contig ends that match no reference end are left as they are: a contig that breaks inside the piece, a haplotype that lacks the anchor, a chromosome end.  The ends that `telomereAnchors` anchored are left to it.
* A reference end is not pinned to if its first `endPinMinLength` bp have an `N`, are a repeat of a short unit (a microsatellite), or are those of another reference end, or if it is a telomere (of any of `telomereMotifs`, whether or not its repeat is perfect).  The two ends of one contig, or two contigs of one genome, that match the same reference end are not pinned.
* The log of each alignment job has an `end pins` line, with how many contig ends it pinned and over how many bp.

A pin covers only what a contig end shares exactly with the reference end, so it stops at the first difference: the rest of the contig's end still has to be mapped.  That mapping is easily lost where a piece was cut within a few kb of a rearrangement, because minigraph's graph chaining discards the alignment of the stretch between the cut and the rearrangement, and nothing later in the pipeline can align it.  Minigraph's `--gc-rescue` option keeps such a stretch.  It is in the default mapping options (`minigraphMapOptions`), and `--pinEnds` adds it to a config whose options lack it (`endPinRescue="0"` in `<graphmap>` turns that off).  In a 30 kb piece of human chr1 where one haplotype has two 12 kb blocks in the other order, 3 kb from each end, that haplotype shared 4 bp of its two 3 kb ends with the reference without either, 799 bp with the pins alone, and all but 10 bp with both.

A piece's mappings are also shorter than a whole chromosome's, and Cactus drops every mapping block under `minGAFBlockLength` (250 kb) of a contig longer than that, unless it is at least `minShortGAFBlockIdentity` (98.5%) identical.  On a piece of more than 250 kb, that could remove the stretch `--gc-rescue` kept, along with the piece's other blocks under 250 kb (those between two rearrangements, for one), and a haplotype with no block kept would drop out of the piece's graph altogether.  So the contigs that get a pin keep their blocks from `endPinMinGAFBlockLength` (0) on.  This goes by the pin, not by the option: a contig with no pinned end is filtered as usual, so on input that was not cut `--pinEnds` changes nothing here.  With `minGAFBlockLength` lowered to 20 kb, to make the 30 kb piece above longer than it, and `minShortGAFBlockIdentity` above 1, the haplotype with the two 12 kb blocks drops out of the graph without `--pinEnds`, and with it the graph is the same as with the default.  Two things to know:

* A piece that holds a satellite array keeps the short alignments inside it that a whole-genome build drops, those under `minShortGAFBlockIdentity`.  Set `endPinMinGAFBlockLength` to a length that suits the pieces to drop the shortest, or to `minGAFBlockLength`'s value to filter the pinned contigs like the others.
* The overlap filter of the mapping stage still goes by `minGAFBlockLength` alone, so there a pinned contig's blocks under 250 kb do not trim its other blocks; where two of them overlap in the contig, the PAF overlap filter settles it instead, which drops the lesser one's lines rather than trimming them.  Pieces of up to 250 kb are not affected: all of their blocks count at every stage, with or without `--pinEnds`.

When running the pipeline step by step:

* Give `--pinEnds` to `cactus-graphmap`, `cactus-graphmap-split` and `cactus-align`: the first maps with `--gc-rescue` whatever the config's mapping options, the second and third keep the pinned contigs' short blocks, and the third pins.
* `--gc-rescue` needs the minigraph that Cactus builds (`build-tools/downloadPangenomeTools`): an older one, such as that of the v4.0.0 release, exits on it.

Each reference end with pins gets a target, `pin_<contig>_5p` or `pin_<contig>_3p`, in the `_MINIGRAPH_` genome of the HAL; the graphs (which don't keep that genome's paths) are otherwise the same.  Cutting the input and joining the graphs is not something Cactus does: the pieces are separate `cactus-pangenome` runs, and they are best joined before `cactus-graphmap-join`'s clipping, which treats the ends of each reference contig as chromosome ends.

### Pipeline

The Minigraph-Cactus pipeline is run via the `cactus-pangenome` command. It consists of five stages which can also be run individually (below). `cactus-pangenome` writes output files into `--outDir` at the end of each stage. So different stages can be rerun with if necessary using the lower-level commands.

**Before running large jobs, it is important to consider the following options:**

* `--mgCores` the number of cores for `minigraph` construction (default: all available)
* `--mgMemory` the amount of memory for `minigraph` construction. The default estimate can be quite conservative (ie high), so if it is too high for your system, you can lower it with this option (default: estimate based on input size). 
* `--mapCores` the number of cores for each `minigraph` mapping job (default: up to 6). With `--mgSplit`, the per-chromosome mapping maps up to 4 GB of a chromosome's genomes in one `minigraph` call on up to 32 cores (`minigraphMapBatchBytes` and `minigraphMapBatchCores` in the `<graphmap>` section of the config). `--mapCores` still sizes the whole-genome mapping before the split, the jobs of genomes whose batch is too big for a job, and the compression of the merged GAF; on batch systems other than Slurm and single machine it also caps the cores of each batch. Set `minigraphMapBatchBytes="0"` to map each genome in a job of its own.
* `--consCores` the number of cores for each `cactus-consolidated` job (default: all available)
* `--consMemory` the amount of memory for each `cactus-consolidated` job. By default, it is estimated from the data. When running on [SLURM](./progressive.md#running-on-a-cluster), Cactus now automatically clamps this (and every other) memory request down to the largest available node, so an over-large estimate will no longer leave the job unschedulable. You can still set `--consMemory` explicitly if an estimate comes out *too low*, though a job that runs out of memory is already retried with double the memory by default (this seems to be more of an issue for non-human data).
* `--indexCores` the number of cores for each `vg` indexing job, and for merging the chromosome HALs (up to 32) (default: all available - 1)
* `--indexMemory` Like `--consMemory` above, you may want to set this when running on a cluster.
* `--consRetainPages`: Whether `cactus-consolidated` keeps the memory pages it frees rather than returning them to the system (`auto`, `1` or `0`). Keeping them is much faster but takes 2-3x the peak memory. The default, `auto`, keeps them when the job can be given enough memory for it (see [Running on a cluster](./progressive.md#running-on-a-cluster)).
* The various output options: `--gbz`, `--gfa`, `--giraffe`, `--vcf`, `--odgi`, etc. which are explained in detail below. If you forget to add one of these and are missing the corresponding output, you will need to rerun `cactus-graphmap-join` (or use `vg` to manually make the file yourself).

**PLEASE NOTE** While many Minigraph-Cactus parameters' default values were tuned on high-quality human assemblies from the HPRC where ample benchmarking data was available, we believe they will be suitable for other datasets and species, so long as the contigs can be mapped with [minigraph](https://github.com/lh3/minigraph). By default, [small contigs are filtered out](https://github.com/ComparativeGenomicsToolkit/cactus/blob/v2.4.4/src/cactus/cactus_progressive_config.xml#L319-L335) during chromosome assignment using more stringent thresholds. This might lead to a surprisingly low sensitivity on small, fragmented, diverse assemblies or difficult-to-assemble regions. Users wishing to *keep* these contigs in their graph can use the following option:

* `--permissiveContigFilter`

The application and impact of this option is demonstrated in the explanation of the Yeast pangenome example below.

You can disable reference chromosome splitting using the `cactus-pangenome --noSplit` option.  This will effectively remove the `cactus-graphmap-split` step from the pipeline, meaning that all chromosomes will be aligned in a single job.  Contigs that map to mulitple chromosomes will not be filtered, potentially resulting in fewer components in the graph.  This all comes at a potentially substantial increase in memory usage for all pipeline stpes beginning with Cactus. 

**Important** The reference genome assembly must be chromosome scale. If your reference assembly also consists of many small fragments (ex GRCh38) then you can use the `--refContigs` option to specify the chromosomes.  Ex for GRCh38 `--refContigs $(for i in $(seq 22); do printf "chr$i "; done ; echo "chrX chrY chrM")`.  If you want to include the remaining reference contig fragments in your graph, add the `--otherContig chrOther` option.  If you do not specify `--refContigs`, they will be determined automatically and all small contigs will be included. For example, if your reference has the following contigs and lengths
```
chr1 1000000
chr2 900000
chr3 500000
chrM 1000
random_1 400000
random_2 5000
random_3 5000 
```
Then the pipeline will automatically determine, using the names and sizes (see the <graphmap-split> section of the configuration XML for details) that the reference contigs are `chr1`, `chr2`, `chr3`, `chrM` and `random_1`. It will make a graph file for each of these, and a single `chrOther` graph file for `random_2` and `random_3`.  All contigs will end up in the final whole-genome indexes.  This logic only affects the chromosome-scale output and workload distribution. If you do not want the `random` contigs in the graph, you would need to specify `--refContigs chr1 chr2 chr3 chrM`. By default, refContigs are limited to 128 in number, contigs that are at least 10% as long as the longest contig or contigs whose name begins with `chr` followed by up to 3 characters (any case).

**Also Important** We do not yet automatically support the *alternate* loci from GRCh38, ex the various HLA contigs.  They must be excluded from the input fasta file to get sane results. They can be included in the graph by providing a separate sample / fasta pair in the input for each contig.  Please [here](#grch38-alts-graph) for an example of how to do so.

The individual parts of the pipeline can be run independently using the following commands.  See also the "step-by-step" yeast example below. 

1) `cactus-minigraph <jobStore> <seqFile> <outputGFA> --reference`: Construct a minigraph in GFA format (may be gzipped) from a set of FASTA files (may also be gzipped).  This is a very thin wrapper over `minigraph -cxggs`.  The reference is added first and the remainder of samples are added in decreasing order of decreasing mash distance to the reference (see the `minigraphSortInput` parameter in the XML config to change or disable this).  Use the `--mgCores` option to specify the number of cores.

2) `cactus-graphmap <jobStore> <seqFile> <inputGFA> <outputPAF> --reference`: Map each input assembly back to the graph using `minigraph`.  The number of cores for each mapping job can be set with `--mapCores`.  With `--batch`, a chromosome's assemblies are mapped together in calls of up to `minigraphMapBatchBytes` (see `--mapCores` above).  

3) **(Optional)** `cactus-graphmap-split <jobStore> <seqFile> <inputGFA> <inputPAF> --reference --outDir`: Split the input assemblies and PAF into chromosomes using the rGFA tags in the GFA. Doing so reduces the memory requirements in the following steps.  It assigns each contig to a single chromosome according to the alignment in the input PAF, so all inter-chromosomal events will be filtered out.  Contigs that can't be assigned to a chromosome are deemed "ambiguous" and not considered in later steps.

4) `cactus-align <jobStore> <seqFile> <inputPAF> <outHal> --reference --pangenome --outVG --maxLen`: Compute the Cactus multiple genome alignment from the assembly-to-graph minigraph mappings. The `--maxLen` parameter specifies the maximum gap between minigraph mappings that Cactus will attempt to fill at once, and is recommended to be set to 10000.  If `cactus-graphmap-split` was used, the `cactus-align` `--batch` interface should be used instead (on the chromfile.txt output rather than seqfile.txt) (see examples below).

5) `cactus-graphmap-join <jobStore>  --vg --outDir --outName --reference`: Produce the final graph and indexes. This should be run whether or not `cactus-graphmap-split` was used.

### Clipping, Filtering and Indexing

`cactus-pangenome` (options also available in `cactus-graphmap-join`) normalizes, clips and filters the graph in addition to producing some useful indexes.  It can produce up to three graphs (now in a single invocation) in addition to the direct minigraph output, and a variety of indexes for any combination of them. The different graphs can be distinguished by their filenames.  Suppose the tool as run with `--outName yeast`, then you may have these files in the output:

* `yeast.sv.gfa.gz`: This graph is output by `minigraph`, then zipped by `rgfa-zip` unless `zipAlleles="0"` (see [above](#zipping-alleles-onto-the-reference-zipalleles); the graph as `minigraph` built it is beside it as `yeast.sv.unzipped.gfa.gz`).  It contains SVs only, and doesn't have embedded paths for the input sequences.
* `yeast.full.gfa.gz`: This is the `full` minigraph-cactus graph. It is normalized, but no sequence is removed. A few edges are cut at the ends of the (first) reference's paths so that each ends in a tip, as `--haplo full` needs, which splits the haplotypes that crossed them (toggled by `fullStubbify` in `<graphmap_join>`). With `--delEdgeFilter N`, long joins are cut too (`vg clip -D`): places where a path steps between two points `N` bp or more apart on the (first) reference, if only one haplotype makes them and 500 kb or more of their span is under no join that 3 or more make (vg's defaults). One edge is cut per join, again splitting the paths that used it without removing any sequence, and no path of any `--reference` is split: a contig misassembled across two distant parts of a chromosome otherwise makes one snarl the size of that span, here and in the graphs clipped from this one unless clipping removes the junction. It is off by default, as a large real rearrangement that few haplotypes carry loses its junction edge the same way, and the clip graph also drops any sequence a cut leaves dangling, as it does other stubs; `--delEdgeFilter 10000000` matches the mapping step's `delFilter`, and `--delEdgeFilter 1000000` is the value tested on HPRC-scale CHM13 graphs, where it took the top-level snarls of 1 Mb or more from 66 to 53, and their summed span from 493 to 339 Mb. It and its indexes will have `.full` in their filenames. 
* `yeast.gfa.gz`. This is the default or `clip` graph. Stretches of sequence `>10kb` that were not aligned to the underlying SV/minigraph are removed, along with up to 50kb of the tangled fringe around each (`--clipFlank`). "Dangling" nodes (ie that don't have an edge on each side) that aren't on the reference path are also removed, so that each chromosome only has two tips in the graph.
* `yeast.d2.gfa.gz`: This `filter` graph is made by removing nodes covered by fewer than 2 haplotypes (this value can be changed using the `--filter` option) from the `clip` graph. **Note** in newer versions of vg, you can usually get away without allele frequency filtering by way of haplotype sampling (using the `--haplo` option (without `--giraffe`)) to make an index for this). 

The `clip` graph is a subgraph of the `full` graph and the `filter` graph is a subgraph of the `clip` graph. Put another way, any node in the `filter` graph exists with the exact same ID and sequence in the `clip` graph, etc. 

The different graphs have different uses. For instance, the current version of `vg giraffe` performs best on the filtered graph (this will hopefully be soon remedied in an update to vg).  For the HPRC v1.0 graph and paper, we used `d9`. When you use `--giraffe`, it will make the giraffe indexes on the filtered graph by default.  But you can override this behaviour to produces the indexes for any of the graphs by passing in any combination of [`full`, `clip` and `filter`] to the `--giraffe` options. For example:

`--giraffe`: Make the giraffe indexes for the filtered graph (default choice).

`--giraffe clip`: Make the giraffe indexes for the clipped graph.

`--giraffe clip filter`: Make the giraffe indexes for both the clipped and filtered graph.

Mapping long reads with giraffe requires a different type of minimizer index, which can be created with the `--lrGiraffe` option.  `--giraffe` and `--lrGiraffe` can be used together or separately.  They create the same `.dist` index which can be used for both short and long read mapping.

The same type of interface applies to all the output specification options: `--vcf`, `--gbz`, `--gfa`, `--xg`, `--giraffe`, `--chrom-vg`, `--odgi`, `--chrom-og`, `--viz`, `--draw`. They can all be used without arguments to apply to the default graph (generally the `clip` graph for everything except `--giraffe` which defaults to the `filter` graph, and anything odgi-related which defaults to `full`), or with any combination of `full`, `clip` and `filter` to be applied to different graphs.

Note that by default, only GFA is output, so the above options need to be used to toggle on any other output types. 

Different clipping and filtering thresholds can be specified using the `--clip` and `--filter` options, respectively. For larger graphs, you probably want to use `--filter N` where `N` represents about 10% of the haplotypes.  It is indeed a shame to remove rarer variants before mapping, but is a necessity to get the best performance out of (the current version) of `vg giraffe`.

### Re-indexing with Pre-processed Graphs

If you have previously run `cactus-pangenome` or `cactus-graphmap-join` with `--chrom-vg` and want to regenerate indexes without repeating the clipping and filtering steps, you can use the bypass input options: `--vgFull`, `--vgClip`, and/or `--vgFilter` (available only in `cactus-graphmap-join`). Each accepts the per-chromosome VG files from a previous `--chrom-vg full`, `--chrom-vg clip`, or `--chrom-vg filter` output respectively, and skips directly to index building. These are incompatible with `--vg` but can be combined with each other. For example:

`cactus-graphmap-join <jobstore> --vgClip yeast.chroms/chr*.vg --outDir reindex --outName yeast --reference S288C --gbz --giraffe`

This will produce GBZ and Giraffe indexes from the pre-clipped chromosome VGs without re-running any graph processing.

For `--vgFilter`, the filter threshold is inferred from the `.dX.vg` filename pattern (e.g., `chr1.d2.vg` implies a filter of 2). All filter VG files must use the same threshold.

Note: per-chromosome output options (`--chrom-vg`, `--chrom-og`, `--viz`, `--draw`) cannot be used with bypass options, as you already have those files from the previous run. Also, bypass options are not compatible with graphs that were originally built with `--collapse`.

### Starting From an Existing Graph or Mappings

`cactus-pangenome --inGFA` starts the pipeline from a minigraph GFA you already have (the `<outName>.sv.gfa.gz` of a previous run) instead of building one, and `--inGAF` reuses that run's mappings (its `<outName>.gaf.gz`).  What happens depends on how the seqfile's genomes compare to the graph's:

| seqfile vs. graph | what happens |
|---|---|
| names genomes the graph lacks | those are added to the graph; everything already there is left alone |
| names exactly the graph's genomes | nothing is constructed: the run resumes from the graph |
| omits a genome the graph has | error: genomes cannot be removed from a minigraph |

So the same two options cover adding genomes to a finished pangenome and re-running the later stages of the pipeline on one.  Either way, the seqfile needs every genome's FASTA, since `cactus-align` reads them, and everything after the minigraph stages is recomputed in full.

**Adding genomes.** `seqfile.txt` lists every genome, the ones already in the graph as well as the new ones:

```
cactus-pangenome ./js ./seqfile.txt --reference GRCh38 --outDir pg2 --outName pg \
  --inGFA pg1/pg.sv.gfa.gz --inGAF pg1/pg.gaf.gz --configFile config.xml
```

`minigraph` construction is iterative in the input genomes and dominates the run time of a large pangenome, so adding 50 genomes to a graph of 450 costs 50 genomes' worth of construction, not 500.  Reusing the mappings with `--inGAF` while adding genomes needs a config that sets `zipAlleles="0"` in `<graphmap>`, as `config.xml` does above (see [Zipping Alleles onto the Reference](#zipping-alleles-onto-the-reference-zipalleles)).  Without `--inGAF`, or with `--remap`, every genome is mapped again and the default config can be used.

**Resuming.** Give the same command a seqfile whose genomes the graph already holds, and there is nothing to construct (or to zip: the graph is used as it is):

```
# resume at cactus-graphmap: re-map everything against the graph, then split, align, join
cactus-pangenome ./js ./seqfile.txt --reference GRCh38 --outDir pg2 --outName pg \
  --inGFA pg1/pg.sv.gfa.gz

# resume at cactus-graphmap-split: re-derive the PAF from the mappings, then split, align, join
cactus-pangenome ./js ./seqfile.txt --reference GRCh38 --outDir pg2 --outName pg \
  --inGFA pg1/pg.sv.gfa.gz --inGAF pg1/pg.gaf.gz
```

The step-by-step interface has the same two options (when adding genomes with `--inGAF`, give both commands the `zipAlleles="0"` config):

```
cactus-minigraph ./js ./seqfile.txt pg2/pg.sv.gfa.gz --reference GRCh38 \
  --inGFA pg1/pg.sv.gfa.gz
cactus-graphmap  ./js ./seqfile.txt pg2/pg.sv.gfa.gz pg2/pg.paf --reference GRCh38 \
  --outputFasta pg2/pg.sv.gfa.fa.gz --inGAF pg1/pg.gaf.gz
```

Things to know:

* **The GFA and the GAF must come from the same run**: a mismatched pair fails when mapping starts, after any construction.  A pangenome made with `--mgSplit` has no such pair: its `<outName>.refonly.*` files are only its reference-only first pass, and its merged `<outName>.sv.gfa.gz` has no GAF to go with it, so extend that with `--inGFA` alone.
* `--inGAF` is optional: without it, every genome is mapped again.  Reusing mappings is much faster, because minigraph's GAF is in stable coordinates, which adding genomes to a graph does not change, so the mappings only need to be converted again.  Do not reuse a GAF made by Cactus v3.3.0 or older: some of its CIGARs are reversed.
* An extended pangenome is not identical to one built all at once.  The new genomes are added to the graph after the existing ones, rather than in the order a single run would have sorted them all into.  And the existing genomes' reused mappings never see the nodes that the new genomes add: `--remap` maps every genome again to avoid that.
* The graph must have been built with a compatible configuration (`minigraphConstructOptions`, the `<graphmap>` `assemblyName`) and with the same `--reference`.
* `--mgSplit` and `--collapse` are not supported with `--inGFA`.

### VCF Output

The `--vcf` option runs `vg deconstruct` to represent the graph as sites of variation along a reference. A single run can write several VCFs, all prefixed with `--outName`:

| Suffix | Enabled by | What it is |
|--------|------------|------------|
| `.raw.vcf.gz` | `--vcf` | The `vg deconstruct` output, with sample ploidies padded so they agree across chromosomes. Nested sites are kept, marked with the `LV` (nesting level) and `PS` (parent snarl) tags. |
| `.vcf.gz` | `--vcf`, `--vcfbub` non-zero | The raw VCF put through [vcfbub](https://github.com/pangenome/vcfbub), which drops sites nested inside a larger site and pops open any site whose **reference** allele is longer than 100kb. **Use this one** unless you want to handle nesting yourself. |
| `.wave.vcf.gz` | `--vcfwave` (see below) | [vcfwave](https://github.com/vcflib/vcflib/blob/master/doc/vcfwave.md) realigns each alt allele against the reference and breaks it into primitive SNPs and indels. Built from the raw VCF, not from `.vcf.gz`: it runs its own `vcfbub` filtering on the longest **allele** rather than the reference allele, so it pops more sites and drops `INFO/AT`. |
| `.L<NN>.vcf.gz`, `.L<NN>.raw.vcf.gz` | `--vcfL` | Allele-clustered copies of the two VCFs above, written *in addition* to them (see below). |
| `.gref.*` | `--gref` | The sites on the synthetic [graph reference](#graph-reference-paths---gref) fragments, which the VCFs above lack, in a set of their own (`.gref.raw.vcf.gz`, `.gref.vcf.gz` and so on) for each `--vcf` type whose graph has them, beside the first `--reference`'s VCFs. Experimental. |

Those suffixes attach to a base name that records which graph and which reference the VCF came from:

* the `clip` graph contributes nothing: `<outName>.vcf.gz`. A bare `--vcf` selects it, except under `--clip 0`, where the default becomes `full`
* `--vcf full` contributes `full`: `<outName>.full.vcf.gz`
* `--vcf filter` contributes `d<N>`, where `N` is the `--filter` threshold: `<outName>.d2.vcf.gz`
* a `--vcfReference SAMPLE` that is *not* the first `--reference` contributes its sample name: `<outName>.SAMPLE.vcf.gz`. VCFs built on the first reference carry no sample component

These combine, so `--reference CHM13 GRCh38 --vcfReference GRCh38 --vcf filter --vcfwave` writes `<outName>.GRCh38.d2.wave.vcf.gz`. The gref VCFs follow the same rule, with `gref` after the graph component: `<outName>.gref.vcf.gz` from the clip graph, `<outName>.full.gref.vcf.gz` from the full one.

Switch off `vcfbub` with `--vcfbub 0` or specify a different threshold with `--vcfbub N`.

The `bcftoolsNorm` config attribute left-aligns indels in the `vcfbub` VCF. It is **off** by default. The wave VCF is normalized by default instead, under `vcfwaveNorm`. Both left-align with `vcfleftshift` (from Cactus's [vcflib fork](https://github.com/glennhickey/vcflib)). It trims and shifts indels the way `bcftools norm -f` does, but never moves an indel onto or across another variant on one of its haplotypes, so it doesn't change any haplotype's sequence.

Normalization then joins the records at each position that share a REF into one multiallelic record. Records with different REFs at a position, such as deletions of different lengths, stay separate, so no allele is padded out to a longer REF. A normalized VCF can therefore have several records at one position. Its records can also overlap: vcfwave decomposes alleles into pieces that can start inside each other's REF. The `vcfbub` VCF has neither, so use it for tools that need non-overlapping variants. To join every record at a position into one, as Cactus used to, set the `vcfJoinMultiallelic` config attribute to `any` (`bcftools norm -m +any`). That pads each allele to the longest REF at its position. The other settings are `both` (`bcftools norm -m +both`, which joins SNPs and indels separately) and `none`.

Also new in v2.8.2, the `--vcfwave` option writes an additional VCF normalized with [vcfwave](https://github.com/vcflib/vcflib/blob/master/doc/vcfwave.md), which does a good job of smoothing out small variants in complex regions but can take a while on larger graphs. `vcfwave` is included in the Cactus docker images and binary release. In a source checkout, `build-tools/downloadVCFWave` builds it into `bin/`. Use `--vcfwaveCores` and `--vcfwaveMemory` to set the cores and memory for each `vcfwave` job.

`--vcfwave` takes graph types like `--vcf` does, and each must also be a `--vcf` type, since the wave VCF is made from that graph's raw VCF. Given no types, it waves every `--vcf` type. So `--vcf full clip --vcfwave clip` writes `<outName>.wave.vcf.gz` but no `<outName>.full.wave.vcf.gz`. A gref VCF is waved when its graph type is a `--vcfwave` type.

The experimental `--vcfL` option passes `-L` to `vg deconstruct`, merging alt alleles whose traversals are at least that similar (length-weighted Jaccard). It is lossy: a merged sample is genotyped as the allele it was merged into, possibly the reference allele, and the difference survives only in the `TS`/`TL` FORMAT fields. So it never replaces the ordinary VCFs; clustered copies appear beside them tagged `L<NN>`, e.g. `--vcfL 0.95` gives `<outName>.L95.vcf.gz`. No clustered `.wave.vcf.gz` is written, since `vcfwave` undoes the merging `-L` does.

A normalized VCF then goes through `merge_duplicates.py` (from the [collapse-bubble](https://github.com/glennhickey/collapse-bubble) submodule), which combines records left at the same position by left-alignment, and `vcffixup` to recompute `AC`/`AF`/`AN`. Set `mergeDuplicatesOptions` to `"0"` to skip the merge.

### Graph Reference Paths (`--gref`)

**Experimental.** Non-reference sequence reaches a reference-based VCF only as ALT alleles, so variation *inside* an insertion or a non-reference SV allele has no reference position of its own: it appears in `.raw.vcf.gz` as nested `LV>0` records, which `vcfbub` then drops from `.vcf.gz`. `--gref` gives that sequence coordinates so it can be addressed directly.

`vg paths -u` computes a *graph reference path cover*: it finds the parts of the graph the reference does not walk, and promotes fragments of the haplotype paths covering them into synthetic reference paths. These form a new sample, `gref_<reference>`, holding a copy of the reference paths plus fragments suffixed `_<N>_alt` (`gref_GRCh38#0#chr1_1_alt`). Deconstructing against that sample gives the non-reference material sites of its own.

```
cactus-pangenome ./js ./seqfile.txt --outDir pg --outName pg --reference GRCh38 --vcf --gref
```

`--gref` takes the graph type to compute the paths on: `full` (the default), `clip` or `filter`. `--minGrefLen` sets the minimum fragment length (default `50`, or the `minGrefLen` config attribute). Only the first `--reference` sample is used, as its paths are the ones guaranteed acyclic. `--gref clip` requires clipping to be enabled, `--gref filter` requires filtering to be enabled, and `--gref` cannot be combined with `--collapse`.

From there on the gref paths are part of the graph. Every graph type after that one has them, from the clipping that makes it, and so does every output made from those graphs: the GFA, GBZ, `.hapl` and Giraffe indexes, `--chrom-vg` and `--chrom-og` graphs, and `--odgi`. There are no separate gref graphs. `clip-vg` and `vg clip` never count a gref path as support for anything, so a clipped graph is the same with or without them, and they cut one wherever they remove a node or an edge it uses. Each piece keeps its offset into the whole path as a subrange: `gref_GRCh38#0#chr1_1_alt[1200-3400]` in vg's path names, the start and end columns of a GFA W line. A gref coordinate therefore names the same base in every graph of a run. That is why the default is `full`: the full, clip and filter graphs then share one set of gref paths. `--gref clip` instead computes a different cover on the clip graph, with fragments numbered and placed differently, and leaves the full graph without one.

The pieces are not filtered by `--minGrefLen`, so they can be shorter than it, and a fragment that clipping removed entirely has no piece. Take gref sequence from the graph the paths were computed on, where every contig is whole: `vg paths -F` on a cut-down graph writes one record per piece.

The gref paths are reference-sense, like the reference's, and nothing made against the reference changes with them in the graph. Its VCFs are the ones the graph would give without them. vg's `surject` and `giraffe` pick the reference's paths as BAM targets rather than the gref paths, unless asked for them (`vg surject -n gref_<reference>`, `vg giraffe --ref-name gref_<reference>`). The panacus statistics, the clipping statistics in `<outName>.stats`, and the reference gaps among them leave the gref paths out, as they are not a genome of the panel. The `--viz` images show them as one more row.

With `--vgFull`, `--vgClip` or `--vgFilter`, nothing is clipped, so nothing computes gref paths. The graphs keep the ones they were made with, which `--chrom-vg` writes along with the rest. `--gref` then names the first of the types given that has them, and each graph of that type or after it must have them. It decides which types get `.gref` VCFs. To add gref paths to graphs that were made without them, run from `--vg`.

| File | What it is |
|------|------------|
| `<outName>.gref.vcf.gz` etc. | The sites on the gref fragments, in a set like the one in the [table above](#vcf-output) (`.raw`, `.wave`, `.L<NN>`), beside the VCFs of each graph type that has gref paths: `<outName>.gref.vcf.gz` beside the clip graph's `<outName>.vcf.gz`, and `<outName>.full.gref.vcf.gz` and `<outName>.d2.gref.vcf.gz` beside the others. |
| `<outName>.gref.gref-segs.tsv.gz` | Where every synthetic fragment came from (see below). There is one table, for the graph the paths were computed on. A clipped graph's pieces are subranges of its fragments. |

Up to v4.0.0, `--gref` took one graph type, `clip` by default, and wrote a gref copy of that graph (`<outName>.gref.gbz`, `.gref.gfa.gz`, `.gref.hapl`) beside the graph without them, and a `.gref.vcf.gz` of all the sites of the gref paths.

A `.gref` VCF is deconstructed against `gref_<reference>` and keeps the sites on the fragments. The sites on the copies of the reference contigs are the reference's VCF's, record for record, so the two VCFs together are the whole graph, except for the fragments `vg` could not trace back to a reference contig. It names those after the sample they came from (`gref_<sample>`, with `.` for `ref_contig` in the segment table below), and their sites are in neither VCF. The two VCFs have the same samples, so to get them in one file, concatenate them:

```
bcftools concat pg.vcf.gz pg.gref.vcf.gz -Oz -o pg.all.vcf.gz
```

Each fragment contig in the `.gref` header has the length the fragment has in the graph the paths were computed on, which is also its length in the FASTA that normalizes the `.gref` VCFs. With `--vgFull`, `--vgClip` or `--vgFilter`, the lengths and the FASTA both come from the graphs of the `--gref` type. They are the whole lengths if those are the graphs the paths were computed on, and otherwise the most of each fragment that is left in them.

The segment table maps a gref coordinate back onto an assembly one. Tab-separated, one row per fragment, with a header naming the columns; the first six are a valid BED6.

```
#source_path   source_start source_end gref_contig             level strand ref_contig    ref_start ref_end top_level_snarl
SAMP2#0#chr1   200          700        gref_REF#0#chr1_1_alt   1     +      REF#0#chr1    0         901     >12>34
```

`gref_REF#0#chr1_1_alt` is `SAMP2#0#chr1:200-700`, placed within `REF#0#chr1:0-901`. `level` is the fragment's nesting depth and `top_level_snarl` the enclosing snarl, spelled as the VCF record ID. The reference span includes the flanking nodes, so the fragment sits strictly inside it rather than filling it. A fragment that could not be traced to the reference gets `.` and `0 0` for `ref_contig`/`ref_start`/`ref_end`, and one that sits on a chain spine rather than inside a snarl gets `.` for `top_level_snarl`.

Two things to know before joining this table to the VCF. `gref_contig` is a full path name while the VCF's CHROM is the bare contig, so strip the `gref_<SAMPLE>#<HAP>#` prefix to match them. And most fragments have no VCF contig at all: a fragment with no variation among the samples produces no record, and so no `##contig` line. The VCF's gref contigs are a subset of this table's, not the same set.

The two VCFs are two coordinate systems, and the same sample sequence appears in both: as an ALT allele at a site of the reference's VCF, and as the reference for a fragment's own records in the `.gref` VCF. `RC`/`RS`/`RD` join them, giving the reference-contig site that contains a fragment's record. `RC=chr22 RS=15470047` on a `chr22_2_alt` record means that fragment sits in the site called at `chr22:15470047`. `RS` is that site's position, not the fragment's own extent, so it can fall before the fragment's `ref_start` in the segment table. The tags survive `vcfbub` and `vcfwave` (`INFO/AT` does not), but the record they name may not be in the reference's VCF. `vcfbub` may have dropped it, the containing site being the larger one and `--vcfbub` popping sites above its length limit; and a site with no variant among the samples has no record to drop. The tags still give its position either way.

So when computing allele frequencies or site counts, do not pool the two VCFs' records, or those of a VCF concatenated from them: that sequence would be counted twice. With `.wave.vcf.gz`, match `RS` with a tolerance: realignment can shift the reference-contig record a few bases from where `RS` points.

`vg` counts `LV` within each reference contig rather than as absolute depth in the snarl tree, so a fragment's own top-level sites are at `LV=0`, and `vcfbub --max-level 0` keeps the same ones in the `.gref.vcf.gz` that it would keep in a VCF of the whole graph.

### Realigning Tandem Repeats (`--pgrealign`)

**Experimental.** [pgrealign](https://github.com/benedictpaten/pgrealign) realigns chosen regions of a graph, by default its tandem repeats. For each region, between two snarl boundary nodes of the reference, it aligns the alleles that the paths spell there to one another and replaces the region's nodes with a graph built from that alignment. Every path spells the same sequence afterwards: only how the paths share nodes inside the realigned regions changes.

`--pgrealign` runs it on each chromosome graph that `cactus-align` wrote, before the join's full phase normalizes it, so the full, clip and filter graphs, and everything built from them, carry the realignment.

```
cactus-pangenome ./js ./seqfile.txt --outDir pg --outName pg --reference CHM13 --vcf --giraffe --pgrealign
```

The regions come from targets on the first `--reference`:

* `--pgrealign` alone finds each chromosome's tandem repeats on its reference path, with `pgrealign catalog`.
* `--pgrealign <BED>` takes the targets from a BED instead. Its contigs are named as the contig field of the reference's path names (`chr1` for `CHM13#0#chr1`), as in pgrealign's CHM13 v2.0 catalogue, [catalogs/chm13v2.0_tr.bed.gz](https://github.com/benedictpaten/pgrealign/tree/main/catalogs).

It writes two kinds of report to `<outName>.stats/`:

| File | Contents |
| --- | --- |
| `pgrealign-stats.tsv` | One row per chromosome: the targets, the regions it realigned and those it did not, the nodes it replaced, and the graph's length before and after. |
| `pgrealign.<chrom>.tar.gz` | pgrealign's own outputs for the chromosome, with a `summary.json` of every stage. |

These `<graphmap_join>` config attributes pass options to the pgrealign stages:

| Attribute | Default | Effect |
| --- | --- | --- |
| `pgrealignCatalogOptions` | `--strf strf` | Options to `pgrealign catalog`, when no BED is given. `--trf <binary>` in place of `--strf strf` runs a TRF binary instead. |
| `pgrealignRegionsOptions` | | Options to `pgrealign regions`, such as `--pad` and `--max-span`. |
| `pgrealignExtractOptions` | | Options to `pgrealign extract`, such as `--max-internal-bp`. |
| `pgrealignRealignOptions` | | Options to `pgrealign realign`, such as `--max-cells`, `--max-work`, `--min-share`, `--centre` and `--max-excess`. `--aligner plegma` aligns with [plegma](https://github.com/kokyriakidis/plegma) in place of abPOA (a test: source builds on Linux x86-64 with AVX2 only). |
| `pgrealignVerify` | `1` | Check that every path of the realigned graph spells what it did before, failing the job if not. |
| `pgrealignQC` | `0` | Run `pgrealign qc` on each chromosome, adding a `qc.tsv` to its outputs. It can take longer than the realignment. |

Things to know:

* Only a reference contig that has one whole path in a chromosome graph is realigned. A graph without one, such as an unplaced bin, passes through unchanged.
* A region is left as it is when it is too big for realign's limits (`--max-cells` and `--max-work`), or when one of its alleles is unrelated to the others or reversed against them, as at an inversion or a non-homologous structural variant. Each chromosome's skipped regions are counted in a warning.
* realign's limits are sizes of the alignment, not of the machine, so the same regions are realigned the same way whatever the machine and its memory. Each chromosome's alignments run in a job of their own, which asks for the memory, cores and time that pgrealign's plan of them gives: memory for twice its largest region (up to about 125 GiB for human graphs), or as much of that as `--maxMemory` allows, and as many of `--indexCores` as its regions keep busy within it. The run stops if `--maxMemory` does not allow for the largest region.
* Clipping can come out slightly differently, as it judges sequence aligned by the nodes it shares with the minigraph paths, which realignment changes.
* It cannot be combined with the `--vgFull`/`--vgClip`/`--vgFilter` bypass options, and it has not been tried with `--collapse`.

### Realigning Centromeres (`--centrolign`)

**Experimental.** [centrolign](https://github.com/jeizenga/centrolign) aligns megabase-scale tandem arrays, such as the active α-satellite arrays of centromeres, which Minigraph-Cactus leaves largely unaligned. `--centrolign` runs it on each chromosome graph that `cactus-align` wrote, before the join's full phase: [pgrealign](https://github.com/benedictpaten/pgrealign) finds each haplotype's copy of an array, centrolign aligns the copies, in groups of similar haplotypes, and the array's nodes are replaced with the graphs centrolign made. Every path spells the same sequence afterwards.

```
cactus-pangenome ./js ./seqfile.txt --outDir pg --outName pg --reference CHM13 --centrolign
```

The arrays are intervals on the first `--reference`:

* `--centrolign` alone finds the tandem arrays of each chromosome that its graph leaves unaligned: those whose haplotypes go around the reference on sequence that no other haplotype has.
* `--centrolign <BED>` takes the intervals from a BED instead. Its contigs are named as the contig field of the reference's path names (`chr12` for `CHM13#0#chr12`).

Things to know:

* The realigned haplotypes, other than the reference, are in the full graph only: clipping removes them from the clip and filter graphs.
* With `--pgrealign` too, pgrealign runs first and leaves the `--centrolign` intervals to centrolign.
* Each array is realigned in a region of its own. Where two arrays' regions would overlap, or a haplotype goes straight from one into the other, only one of them is realigned: the one where the graph leaves the most haplotype sequence unaligned. With a BED, it is the one with the higher score in the BED's fifth column, or the longer one when an interval has no score. The others are listed in the chromosome's `summary.json`.
* `--centrolignMaxGroup N` sets the most haplotypes of an array that are aligned together, in one centrolign job (default 128; 0 for no limit). Haplotypes in different groups are not aligned to each other, so larger groups align more of the array, but a job's time and memory grow with its group.
* `<outName>.stats/` gets a `centrolign-stats.tsv`, with one row per chromosome, and a `centrolign.<chrom>.tar.gz` of each chromosome's reports.
* Its parameters are the `centrolign` attributes of `<graphmap_join>` in the [config](../src/cactus/cactus_progressive_config.xml), which describes each.
* It cannot be combined with the `--vgFull`/`--vgClip`/`--vgFilter` bypass options.

### Haplotype Sampling Instead of Filtering (NEW)

The `.dX` graphs created with `--filter` were necessary for read mapping, but now `vg` supports dynamic haplotype subsampling (ie personalized pangenomes) and, in most cases, filtering is no longer necessary. In order to use haplotype sampling, run `cactus-pangenome / cactus-graphmap-join` with the `--haplo` option (and do not use `--giraffe`). This will create the `giraffe` indexes for the special `.hapl` haplotype index which (with the `.gbz`) is all you need to run `vg giraffe` using the current best practices.

While this process will give better mapping performance than using the `--filter` graphs there is one downside:
* Read mapping will now require an invocation of `kmc` to compute a kmer index (see links below). While this adds complexity, it does not seriously affect runtime (the time used making the kmer index and doing the subsampling is balanced out by faster mappings times).

Further reading:

* [Haplotype Sampling Wiki](https://github.com/vgteam/vg/wiki/Haplotype-Sampling)
* [The Personalized Pangenome Paper](https://doi.org/10.1101/2023.12.13.571553) when using `vg haplotypes` and/or `vg giraffe --haplotype-name`
* [Cactus Tutorials](#tutorials)

### Output

* `hal`: Cactus's [native alignment format](./progressive.md#using-the-hal-output) can be used to convert to MAF, build assembly hubs, run liftover and comparative annotation.
* `gfa`: A [standard text-based graph format](https://github.com/GFA-spec/GFA-spec/blob/master/GFA1.md). Minigraph-Cactus uses GFA 1.1 as it represents haplotypes as [Walks](https://github.com/GFA-spec/GFA-spec/blob/master/GFA1.md#w-walk-line-since-v11). You can use `vg convert -gfW` to convert from GFA 1.1 to 1.0 and `vg convert -gf` to convert from 1.0 to 1.1.
* `vcf`: A [standard text-based format](https://en.wikipedia.org/wiki/Variant_Call_Format) that represents a pangenome graph as sites of variation along a reference. VCFs exported from the graph are nested, and by default `vcfbub` is used to flatten them.
* `vg`: [vg](https://github.com/vgteam/vg)'s native packed-graph format, can be read and written by `vg` but does not scale well with the number of paths.
* `gbz`: A read-only [format that scales extremely efficiently with the number of paths](https://github.com/jltsiren/gbwtgraph/blob/master/SERIALIZATION.md). Readable by `vg` tools and required for `giraffe`.
* `xg` : A read-only format that is indexed on all paths (not just reference paths like `.gbz`). As a consequence, it requires more memory than `.gbz`. Readable by `vg` tools, and ideal for `vg find` and `vg chunk`.
* `snarls`: The start and end nodes of the bubbles in the graph, as well as their nesting relationships.  Used by some `vg` tools like `call` and `deconstruct`.
* `dist`: Snarl distance index required for `vg giraffe`.
* `min`: Minimizer index required for `vg giraffe`.
* `hapl` : Haplotype sampling index. Created with `--haplo` (new alternative to `--filter`) and used for new best practice `vg giraffe` pipeline.
* `stats/`: Tables describing the graph and a complete accounting of input sequence that did *not* make it in. See [Statistics and Clipping Reports](#statistics-and-clipping-reports).
* `og`: [odgi](https://github.com/pangenome/odgi)'s native format, can be read and written by `odgi`. Very useful for [visualization](#visualization).
* `snarl-stats.tsv.gz`: Table with one row per snarl (bubble) in the graph, sorted in decreasing order of the distance they span on the (first) reference sample.  See the table header for a description of each column, and note that snarls can be nested in eachother.  This table is produced with the `--snarlStats` option, for every graph type that is output: `.snarl-stats.tsv.gz` describes the `clip` graph, `.full.snarl-stats.tsv.gz` the `full` graph and `.d<N>.snarl-stats.tsv.gz` the `filter` graph (so `--gbz full clip --snarlStats` writes the first two).

#### Validating the Output

`--validate` checks each chromosome alignment against the sequence that went into it -- see [Validating the Output](./progressive.md#validating-the-output).  `cactus-validate` recognises a pangenome from the HAL itself, so it needs no extra options, but checking the merged `<outName>.full.hal` against your original seqfile needs `--allowMissing`: contigs that were not binned to a reference chromosome are left out of the alignment, and `_MINIGRAPH_` is removed from the merged HAL.

#### Statistics and Clipping Reports

Every run writes a `<outName>.stats/` directory describing what went into the graph and what did
not, plus these files at the top level:

```
<outName>.WARNING                    only exists if something looks wrong -- see below
<outName>.delFilter.WARNING          only exists if a big deletion was left in the mappings -- see below
<outName>.input-contig-sizes.tsv.gz  input contig lengths, as cactus saw them
<outName>.stats/
    clipped-by-genome.tsv               one row per input genome and reason
    clipped-by-reference-contig.tsv     one row per genome per reference contig
    clipped-by-input-contig.tsv.gz      one row per input contig
    clipped.beds.tar.gz                 the intervals themselves, for the clipped graph
    clipped.full.beds.tar.gz            ...for the full graph
    clipped.d2.beds.tar.gz              ...for the frequency-filtered graph
    graph-stats.tsv                     one row per reference contig: nodes, edges, length
    path-stats.tsv.gz                   one row per path in the clipped graph
    refgaps.bed.gz                      reference regions no other assembly aligns to
```

##### What "clipped" means here

Any input base that is **not in the output graph**, whatever removed it. That is broader than the
`--clip` phase alone, and the `reason` column says which stage was responsible:

| reason | meaning |
|-|-|
| `ambiguous` | contig binned to `_AMBIGUOUS_` during chromosome splitting |
| `unassigned` | contig that splitting made no decision about at all |
| `no_chromosome_graph` | contig assigned to a reference contig no graph was built for (e.g. one left out of `--refContigs`) |
| `unaligned` | contig reached its chromosome graph, but some of its sequence is not in the `full` graph |
| `clip` | removed by the clip phase (`--clip`) |
| `filter` | removed by the allele-frequency filter (`--filter`) |

The first four mean the sequence is absent from **every** graph. Only phases that actually ran are
reported: with the default options there is no frequency-filtered graph, so there are no `filter`
rows and no `.d2` files. The report never causes a phase to run.

##### The three tables

They are the same accounting at three zoom levels, and all reconcile with each other.
`clipped-by-genome.tsv` is the headline:

```
genome        reason      intervals  bp        pct_of_input
UWOPS034614   ambiguous   4          3255663   27.714
UWOPS034614   clip        15         389645    3.317
UWOPS034614   TOTAL       25390      4067475   34.625
```

Every reason the run could measure gets a row for every genome, so a `0` means
measured-and-nothing-lost, while a reason with no rows at all means that phase never ran.

The other two say how much of the input survived into each graph, rather than what was lost, so the
columns decrease left to right and the loss at any stage is the drop between adjacent `_bp` columns:

```
#ref_chrom  genome  contigs  input_bp  full_bp  full_frags  clip_bp  clip_frags  filter_bp  filter_frags
chrI        SK1     1        228861    228861   1           214802   1           191745     869
```

`_frags` is how many contiguous pieces the sequence is broken into in that graph, so the example
above shows clipping removing 14,059 bp while leaving one piece, then the frequency filter removing
another 23,057 and shattering it into 869. Paths that abut, as where only an edge was cut (by
`fullStubbify`, `--delEdgeFilter` or `clipInversionMin`), make one piece, and lose no sequence.
A `ref_chrom` of `_NONE_` means the contig reached no chromosome graph at all.

`clipped-by-input-contig.tsv.gz` is the same thing one level down, one row per input contig. It is
most useful for fragmented assemblies, where a genome contributes many contigs to one reference
contig; where each contig maps to its own reference contig it adds little over the rollup.

##### The BED archives

Each `clipped*.beds.tar.gz` unpacks to a directory of one plain 4-column BED per input genome, in
input contig coordinates, usable with `bedtools` as-is:

```
chrVI      0        290867    unassigned
chrI       0        17071     clip
```

They are cumulative, since each graph is built from the previous one: everything missing from the
full graph is also missing from the clipped graph. So `clipped.beds.tar.gz` is what is not in the
clipped graph -- the default output, and what most people want.

The accounting is measured, not estimated: path coverage is read back out of each graph that was
built and subtracted from the input contig lengths, so for every genome `bases in the graph + bases
in that graph's BED == input bases`, exactly.

##### Graph statistics

`graph-stats.tsv` and `path-stats.tsv.gz` describe the clipped graph rather than what was clipped
from it. `graph-stats.tsv` gives the size and complexity of each chromosome graph, where `length`
is the total sequence in the graph -- much less than the sum of the inputs, because shared sequence
is stored once. `path-stats.tsv.gz` has one row per path; a `[start-end]` suffix on a path name
means it is a fragment of a longer input contig.

##### Reference gaps

`refgaps.bed.gz` is different in kind: the reference is never clipped, so it loses nothing. These
are instead regions of the reference that **no other assembly aligns to** (runs of at least
`refGapMinLength`, 10kb by default). This sequence is present in the graph and is never counted as
clipped. They are measured on the clipped graph (or the full graph if there is no clip phase), never
the `--filter` graph, where reference covered only by rare alleles would look unaligned.

##### `<outName>.WARNING`

Cactus writes `<outName>.WARNING` when the accounting looks wrong: a genome largely absent from
every graph, whole input contigs absent, one genome losing far more than the rest of the panel, a
reference little of the panel aligns to, or an accounting that fails to add up. **The file only
exists when there is something to say**, so its absence is the all-clear.

It deliberately stays quiet on losses that are uniform across the panel, since those reflect how the
run was configured rather than a problem: dropping whole chromosomes with `--refContigs` and removing
rare alleles with `--filter` both do that. Each note is a heuristic, so check it against your data --
a genuinely rearranged assembly will trip the first one, correctly.

##### `<outName>.delFilter.WARNING`

Written by the mapping step when its deletion filter (`delFilter` in `<graphmap>`) leaves in an
implied deletion of at least `delFilter` bp that fewer than `delFilterMinSupport` input contigs
assert. It is usually a misjoin in that one contig, and the join stays in the graph: one snarl
spanning the whole interval in the full graph, and in the clipped graph unless clipping removes the
junction. `--delEdgeFilter N` (on `cactus-pangenome` or `cactus-graphmap-join`) cuts such joins of
`N` bp or more that a single haplotype makes (by default) in the full graph, keeping every
base, and so in the graphs clipped from it. Each note names the contig, the query position to
inspect, the reference interval, and what to do. The same notes are
in the log, and `cactus-graphmap` run on its own writes them beside its PAF, as
`<PAF>.delFilter.WARNING` (`delFilter.WARNING` in its output directory with `--batch`).

##### Running `cactus-graphmap-join` on its own

Pass `--inputContigSizes <outName>.input-contig-sizes.tsv.gz` from the `cactus-pangenome` run that
produced the graphs. It is the only record of how much input sequence there was, so **without it no
clipping report is written** -- only `refgaps.bed.gz` and the graph statistics, which do not depend
on it.

#### Node Chopping

As of [v2.9.1](https://github.com/ComparativeGenomicsToolkit/cactus/releases/tag/v2.9.1), all output graphs will have node IDs of at most 1024bp. This is because the `gbz` and `dist` indexes require this (they use 10bits for node offsets), and as a result so do an increasing number of `vg` tools. There is also a major benefit from the simplicity of having all output files sharing the same ID space.

If you must have longer node lengths, perhaps for viewing very large simple graphs in BandageNG, then you can use the `--unchopped-gfa` option to produce additional output graph(s), with `.unchopped.gfa.gz` suffix. The node IDs in these graphs will be incompatible with all other output, including VCF.

If you want to revert to the previous logic of only the `vg giraffe`-specific files having chopped IDs, you can do so by setting `<graphmap_join maxNodeLength="-1">` in the configuration XML.  If you do this, then you can still use `vg gbwt -Z graph.gbz --translation mapping.tsv` to recover the translation between the IDs from the GBZ, or `-O` in `vg call/deconstruct` to toggle which IDs to use from the GBZ.

## Patching Assemblies (cactus-panpatch)

[panpatch](https://github.com/glennhickey/panpatch) uses a pangenome graph to patch an assembly into telomere-to-telomere chromosomes — filling N-gaps, scaffolding contigs, completing telomeres (with panpatch's `-T`, a contig that cannot be given a telomere at both ends reverts to its input) and, given [BEDs of suspected assembly errors](#assembly-error-beds), replacing those regions with donor sequence. `cactus-panpatch` is a Toil workflow that builds the required graphs and runs `panpatch` all in a single script and, with the `--batch` option, can process many samples at once.

`cactus-panpatch` takes a seqfile listing assemblies of the same sample.  The target (to be patched) assembly comes first, with donor assemblies following in priority order.  For example:

```
PAN028-verkko#1   PAN028.hap1.verkko.fa      # <- the assembly to patch (chromosome-scale)
PAN028-verkko#2   PAN028.hap2.verkko.fa
PAN028-hifiasm#1  PAN028.hifiasm.hap1.fa     # <- donor
PAN028-hifiasm#2  PAN028.hifiasm.hap2.fa
```
```
cactus-panpatch ./js seqfile.txt --outDir patched
```

By default patching is reference-free: because Minigraph-Cactus references must be haploid, each target haplotype is patched in its own pangenome (so a diploid sample costs N times a single run), and its output is named for it: `patched/PAN028-verkko.hap1.fa.gz`, `patched/PAN028-verkko.hap2.fa.gz`.

If the target assembly is not chromosome scale (you want the patching to scaffold across its contigs), you can include a chromosome-scale reference genome (ex hs1) as the first line of the seqfile, and then flag it as a reference using the `--reference` option (it must be haploid).

The main options are below. The `cactus-pangenome` construction options (`--mgCores`, `--mapCores`, `--consCores`, `--refContigs` etc.) are accepted too, except `--noSplit`, `--inGFA`, `--inGAF` and `--remap`.

* `--sample`: the sample to patch followed by its donors in priority order, by sample name (default: every non-reference sample in the seqfile, in seqfile order).
* `--outName`: the name of the output files (default: the name of the sample being patched).
* `--excludeBed`: panpatch's `-b`, BED regions of the target to leave untouched.
* `--panpatchOptions`: any other [panpatch option](https://github.com/glennhickey/panpatch#options), as one quoted string, ex `--panpatchOptions "-T --min-cover 0.9"` (`-T` requires a telomere at both ends).
* `--assemblyErrorBeds`, `--maxTargetErrorTandem`: BEDs of suspected assembly errors, and how much of a target interval may be tandem repeat before it is ignored (see [below](#assembly-error-beds)).
* `--keepGraphs`, `--fromGraphs`: keep the chromosome graphs, and patch them again later without rebuilding them (see [below](#re-running-on-kept-graphs)).
* `--keepPangenome`: keep the intermediate `cactus-pangenome` output in `<outDir>/<name>.cactus-scratch/`, which is otherwise deleted once the run has succeeded.
* `--indexMemory`, `--halExportMemory`: an upper bound on the memory of the per-chromosome vg and panpatch jobs, and a lower bound (default 24Gi) on that of the per-chromosome `hal2vg` jobs.

panpatch never swaps rDNA: it carries the human rDNA unit (KY962518.1) built in, as rDNA copies are too alike for any k-mer check to verify a swap. `--panpatchOptions --patch-rdna` turns this off; it has no effect on genomes without human rDNA.

Filling an `N` gap is judged differently from swapping sequence. A gap's length is only a placeholder, so a fill that replaces mostly `N` is held to panpatch's `--max-graft-size-change` only when it makes the contig shorter, however much longer it makes it. A fill may also remove sequence: where the assembly has the same sequence on both sides of a gap, a donor spanning the gap has it once, and its fill keeps one copy (panpatch `--dedup-recovery`; see [Duplicates either side of a gap](https://github.com/glennhickey/panpatch#duplicates-either-side-of-a-gap)). Otherwise, a fill that also replaces real sequence beside the gap may not fall short of that sequence by more than `--max-swap-size-change` (10 kb), as a swap may not change its length by more.

### Patching many samples

`--batch` patches many samples in one workflow; the argument is a chromfile with one `<name> <seqfile>` line per sample (as with `cactus-align --batch`), and works with or without `--reference`:

```
PAN028   PAN028.seqfile.txt
PAN027   PAN027.seqfile.txt
```
```
cactus-panpatch ./js chromfile.txt --outDir patched --batch
```

Each sample writes its own patched FASTA(s), `<name>.bed`, and per-patch report `<name>.tsv` into `--outDir` (reference-free, there is one of each per haplotype: `<name>.hap1.fa.gz`, `<name>.hap1.bed`, `<name>.hap1.tsv`, ...). Each FASTA is bgzipped, with `samtools faidx` indexes beside it (`.fa.gz.fai` and `.fa.gz.gzi`). The report is [panpatch's](https://github.com/glennhickey/panpatch#the-report), with a `gap_origin` column added (see [below](#assembly-error-beds)). Across all samples, a single `panpatch-summary.tsv` rolls those reports up: one row per run (a sample, or one haplotype of it when reference-free) with its input contigs and output records, the telomere-to-telomere contigs (a telomere at both ends and no `N` gap) before and after patching (`input_t2t`, `t2t`), accepted patches by category (`gap_fill`, `scaffold`, `telomere`, and `bed_gap`, the gap fills and telomere patches over error-BED intervals), the `rejected` candidates, and a `TOTAL` row.

Every record of a patched assembly that is one input contig keeps that contig's name (as cactus reads it from the FASTA header), patched or not, so a reference-free output is named exactly like its input; a reference-based patched chromosome is `<chrom>_hap_<N>`. The report and the bed name the assemblies as the seqfile does (`SAMPLE#HAP#CONTIG`). Every input contig is checked to reach the output (as a record of its own, part of a patched record, or taken over by an accepted patch): if one would not, the run fails rather than silently drop it.

Reference-free, each chromosome graph holds one of the target's contigs, and the target's smaller contigs are binned together (`chrOther`), so a gap fill in a chromosome cannot see a small contig that already holds the sequence it puts in: an assembler often leaves the contents of a gap it could not close as a contig of its own. cactus-panpatch therefore gives each chromosome's panpatch the target's contigs outside the chromosome graphs ([`--other-contigs`](https://github.com/glennhickey/panpatch#a-contig-the-patch-takes-in)). A gap fill that takes one of them in whole is kept, and the contig is moved: its own record is left out of the output, and a `moved` report row names it and the record that now holds it. A gap fill that would put in only part of one is not made. To keep the gap and the contig instead, pass `--panpatchOptions "--contained-contigs reject"`. On the HPRC pilot this moved 4 contigs of 274–618 kb, and turned down 3 partial fills on chr14.

The `t2t` columns, and the `#Contig` lines at the end of each `<name>.tsv`, describe the assembly that was actually written: one line per output record, with its telomere status and the `N` gaps left in it (`gaps=`), measured on the final sequence. (You can reproduce them for any assembly with `panpatch --telomere-report <assembly.fa[.gz]>`.)

### Assembly error BEDs

If you have BED files of *suspected assembly errors* — for the target, for donors, or for any subset of them — `--assemblyErrorBeds` will use them to guide the patching. The argument is a manifest with one `<seqfile-event-name> <bed-path>` line per assembly (a subset is fine); the event name is the assembly's first-column name in the seqfile (e.g. `PAN028-verkko#1`), so a single manifest covers every sample in a `--batch`:

```
PAN028-verkko#1   errors/PAN028.hap1.bed     # <- target haplotype 1
PAN028-hifiasm#2  errors/hifiasm.hap2.bed     # <- a donor
```
```
cactus-panpatch ./js chromfile.txt --outDir patched --batch --assemblyErrorBeds manifest.txt
```

The assemblies are not changed: the graphs are built from them as they are, and the intervals are passed to `panpatch --error-bed` (see [Error regions](https://github.com/glennhickey/panpatch#error-regions) in panpatch's README):

* In a **donor**, a flagged interval is never used to patch — its sequence is kept out of every patch.
* In the **target**, a flagged interval is replaced with donor sequence where a donor can be threaded across it, and otherwise left as it is.

Because the flagged sequence is still aligned, a donor that agrees with the target there shares its nodes in the graph, and a patch changes the target only where the donor differs. A donor that is identical across a flagged interval is reported as rejected, with reason `nothing to patch`. A replacement is checked like any other patch.

**Without error BEDs**, panpatch has nothing to tell an error in a donor's assembly from a real difference between the assemblies: it has neither reads nor annotation. On the 18-sample HPRC pilot (TTT targets, hprc-r2 donors of the same samples), run without them, it filled 12 more `N` gaps, and the reads contradicted 7 of them; the donors' QC flags kept all 12 out.

**Contig ends need no special handling in the BEDs.** Nearly every contig end is flagged, mostly because read coverage falls off there, and such a flag often runs far in. panpatch treats it like any other flag. A donor's flagged end goes into no patch, so no telomere patch takes it. A target's flagged end is replaced only by a patch whose flanks can anchor it, and a telomere array cannot: cactus aligns every haplotype's array at an end to one synthetic telomere, so the arrays share nodes, but a tandem repeat pins no position. Half of the 10 kb beside each end of a swap must be unique sequence (panpatch `--min-graft-complexity` and `--graft-complexity-window`), so a swap of the subtelomere needs unique sequence between it and the telomere. On the HPRC pilot, each telomere patch that brought in donor sequence took a donor end its own QC had flagged, and the reads bore the flags out; and 30 swaps of flagged subtelomere at contig ends were anchored on their outer side only by the telomere, of which the reads contradicted 10. panpatch `--error-bed-end-margin N` restores an exemption for flags within N bp of a contig end: ignored on the target, and on a donor by a telomere patch from that end. Telomere patching itself is kept small: a telomere patch may replace at most 20 kb of the target's end (panpatch `-M`), may graft only the donor's telomere array, never more than 2 kb of donor subtelomere nor 2 kb more than it replaces (panpatch `--max-subtelomere-graft`), may not take off more than 1 kb more telomere repeat than it brings in (panpatch `--max-telomere-loss`), and must bring in at least 500 bp of donor sequence (panpatch `--min-telomere-graft`). Telomeres are poorly represented in reads, so read-based QC can rarely vouch for more than that.

**Very long target intervals are ignored.** A target interval longer than 1 Mb, after joining intervals that touch or overlap, is not used (panpatch `--error-bed-max-len`). A QC call that long only says that something is wrong somewhere in it, and a swap that size cannot be verified: a donor of the same haplotype passes every check while it changes bases scattered over megabases. In the HPRC pilot's QC consensus, one error-class interval ran 34.9 Mb, though two tools agreed on only 8 kb of it; a donor then replaced 23.4 Mb of it while differing at 145 bases. A donor's intervals are kept, however long.

**Target intervals in tandem repeats are ignored.** A target interval more than half of which is tandem repeat or `N`, after joining intervals that touch or overlap, is not used (`--maxTargetErrorTandem`, default 0.5; 1 turns this off). cactus-panpatch finds the tandem repeats in the target's own sequence with [FasTAN](https://github.com/thegenemyers/FASTAN), which comes with Cactus, so no satellite annotation is needed. In a satellite array or another tandem repeat, a donor is no more reliable than the target, and none of panpatch's checks can verify a swap: k-mer recovery and flank anchoring pass a copy of any array of the same family. An interval that is mostly `N` flags the gap itself, which is filled (or not) as a gap either way. On the 18-sample HPRC pilot, patching with the error BEDs left unfiltered made exactly the patches that BEDs filtered with a satellite annotation did. The swaps it kept out were in HSat3 on the acrocentric short arms, in alpha and beta satellite next to centromeres, or beside an `N` gap, on intervals 61-90% tandem repeat or `N`; no interval under a swap it kept was over 38%. rDNA, whose unit is too long a period for FasTAN, is left to panpatch, which never swaps it (see above). A donor's intervals are all kept.

BED contig names are the assembly's own fasta-header first token, with coordinates 0-based half-open in that assembly's frame. An event in the manifest that matches no target or donor in any seqfile is an error (the reference is never patched, so it cannot have a BED). This is distinct from `--excludeBed`, which protects a region of the target from being touched at all and is given in graph path-name coordinates.

In the per-patch report, panpatch gives a replaced error interval and a filled `N` gap the same type, `gap-fill`. The `gap_origin` column tells them apart: `bed-gap` for a gap fill, or a telomere patch, whose replaced span overlaps one of the target's error intervals (other than one over 1 Mb, which panpatch ignores, one ignored as tandem repeat, or, with panpatch `--error-bed-end-margin`, a contig-end flag), `N-gap` for any other gap fill, and `.` for every other row. This column is always present in the report — without `--assemblyErrorBeds` every gap-fill is simply an `N-gap`.

The two kinds of interval work differently, so the target's and the donors' BEDs should be filtered differently. A target interval gets replaced, while a donor interval simply can't be used:

* **Target: flag only what you are confident is an error.** Every flagged target interval that a donor can be threaded across, and that differs from it at 300 or more bases within some 2 kb (panpatch `--min-swap-change` and `--swap-change-window`), is swapped for donor sequence, if the swap passes panpatch's other checks. A donor that differs less only exchanges a few short stretches, and on the HPRC pilot the reads backed the target at as many of these as the donor. A loose target BED therefore turns into many swaps, and these add new QC flags (elsewhere as well as on the swaps) about as fast as they remove old ones. For HPRC assemblies, keep what both read types flag: the stretches where a call from the HiFi reads (e.g. Flagger or NucFlag on HiFi) overlaps a call from the ONT reads (e.g. Flagger on ONT). Two tools on the same reads are not independent, as they see the same alignments, while an error that both read types show is unlikely to be an artifact of either. On the HPRC pilot, this kept 375 Mb of the 861 Mb that two or more tools flagged, and gave the same patched assemblies: every swap made had calls from both read types. There is no need to filter out satellite: intervals in tandem repeats are ignored (see above).
* **Donors: flag everything any tool flags.** A flagged donor region is never used: a patch that would need it is not made, and for a telomere patch the report says why (*donor's run to its telomere crosses one of its --error-bed intervals*). Flagging too much of a donor can only cost a patch, but flagging too little can carry that donor's error into the output.

**Short donor contigs are passed over.** panpatch makes no patch from a donor contig, or the piece of one that a chromosome graph holds, shorter than a fifth of the target contig it would patch (panpatch `--min-donor-fraction`; 0 turns it off). A contig that short has too little sequence around the patch to show where it belongs, and in sequence that several chromosomes share, it can be aligned to the wrong one. On the HPRC pilot, the one swap from such a donor (a 6 Mb unplaced contig, on a 47 Mb chr21 contig) put chr13 short-arm sequence on chr21.

### Re-running on kept graphs

Building the graphs is nearly all of the compute; panpatch itself takes minutes. With `--keepGraphs`, the chromosome graphs panpatch ran on are kept in `<outDir>/<name>.chroms/`. A later run with `--fromGraphs <DIR>`, where `<DIR>` is that run's `--outDir`, patches those graphs instead of building them, and writes to an `--outDir` of its own (not `<DIR>`, whose outputs it would otherwise overwrite):

```
cactus-panpatch ./js chromfile.txt --outDir patched --batch --keepGraphs
cactus-panpatch ./js chromfile.txt --outDir patched-strict --batch --fromGraphs patched \
    --assemblyErrorBeds other-manifest.txt
```

The graphs do not depend on `--assemblyErrorBeds`, `--excludeBed` or any panpatch option, so this is the way to compare BEDs or tune panpatch's parameters. Give the same seqfile or chromfile (and `--reference`, `--sample` and `--outName`, if used) as the run that built the graphs. `<DIR>` must be a local directory, and `--fromGraphs` cannot be combined with `--keepGraphs` or `--keepPangenome`.

### Cluster example

```
cactus-panpatch ./js chromfile.txt --outDir patched --batch --assemblyErrorBeds manifest.txt \
    --batchSystem slurm --maxMemory 1.5T --retryCount 10 \
    --consCores 16 --mgCores 32 --mapCores 16
```

Please cite the [panpatch paper](https://doi.org/10.64898/2025.12.14.693655) when using `cactus-panpatch`.

## Advanced Configuration

See [here](./progressive.md#advanced-configuration)

## Visualization

### Sequence Tube Maps

[Sequence Tube Maps](https://github.com/vgteam/sequenceTubeMap) let you use your web browser to display pangenome graphs and their alignments. You should be able to load the gbz output from minigraph-cactus directly into a tube map. Any alignments (in .gam) format from `vg giraffe` can also be viewed, but they will need to be sorted first (a prepare script is [provided](https://github.com/vgteam/sequenceTubeMap#adding-your-own-data)). Note that while you should be able to load your entire graph into the tube map, you can only use it to display relatively small regions at a time.

This is the tool that was used to make most of Figure 1 in the [Minigraph-Cactus paper](https://doi.org/10.1038/s41587-023-01793-w).

Please cite [Sequence Tube Maps](https://doi.org/10.1093%2Fbioinformatics%2Fbtz597) for images you create with it!


### Bandage-NG

[Bandage-NG](https://github.com/asl/BandageNG) is an interactive viewer for graphs in GFA format. It is not included in Cactus, but it is [very easy to install on Mac and Linux](https://github.com/asl/BandageNG/releases).

Depending on the size of the data set, you may need to extract a subregion from the graph in order to display it with Bandage-NG, which generally scales to about 10 or so mb of minigraph-cactus graphs.  You can do this with `vg chunk` on the output `.gbz` file specifying `-O gfa` to set the output format to GFA.

Please see the [GRCh38 Alts Graph](#grch38-alts-graph) section below for how to use `vg chunk` and `Bandage-NG` to view regions of interest in a human pangenome.

Please cite [Bandage-NG](https://github.com/asl/BandageNG) for images your create with it!

### ODGI

[odgi](https://github.com/pangenome/odgi) is a pangenome analysis toolkit and format. As of version [v2.6.1](https://github.com/ComparativeGenomicsToolkit/cactus/releases/tag/v2.6.1), Minigraph-Cactus includes the `odgi` binary and supports output in odgi format via the following `cactus-pangenome` / `cactus-graphmap-join` options:

* `--odgi` : Output the graph to odgi (.og) format.  Valid options are `full` and/or `clip`, with the default being `full` if none are specified (there is no reason to output the `filter` graphs to odgi, and the tiny path fragments can potentially make conversion very slow).
* `--chrom-og`: Output each graph chromosome in odgi (.og) format.  This is recommended if you want to run `odgi` yourself to do any visualization, since you will generally want to deal with one chromosome at a time.  As above, valid options are `full` and `clip`, defaulting to `full` if none specified.

Unlike related options such as `--gbz`, `--xg`, `--chrom-vg` and `--gfa`, the odgi options above default to the `full` graph rather than the `clip` graphs, so the output will contain the unaligned chromosomes.  Those do not seem to hinder visualization, whereas the path fragments that come out of clipping can bog odgi down: chr1 from the clipped 10-chicken pangenome takes several hours to convert, while the full graph is fine.  odgi's coordinate system also does not support path fragments, so its extraction tools only work properly on the full graphs.  This is still a work in progress -- use `--chrom-og clip full` to experiment with both.

#### ODGI Viz

[odgi](https://github.com/pangenome/odgi)'s 1-dimensional visualization is a very efficient way to view pangenome graphs at the chromosome scale. You can use odgi on the `--chrom-og` output described following the instructions from [odgi's manual](https://odgi.readthedocs.io/en/latest/) or use the `--viz` option in `cactus-pangenome` / `cactus-graphmap-join` to automatically produce a .png file for each chromosome in the graph.

Here is an example of using `--viz` in the [yeast example](#yeast-graph) below.

```
cactus-pangenome ./js ./examples/yeastPangenome.txt --reference S288C --outDir yeast-pg --outName yeast-pg --gbz --viz
```

The output is found here:
```
ls -h yeast-pg/yeast-pg.viz
chrI.full.viz.png    chrIV.full.viz.png  chrVI.full.viz.png    chrX.full.viz.png    chrXIII.full.viz.png  chrXVI.full.viz.png
chrII.full.viz.png   chrIX.full.viz.png  chrVII.full.viz.png   chrXI.full.viz.png   chrXIV.full.viz.png
chrIII.full.viz.png  chrV.full.viz.png   chrVIII.full.viz.png  chrXII.full.viz.png  chrXV.full.viz.png
```

And the first two chromosomes look like

<img src="yeast-pg-chrI.full.viz.png" height=50% width=80%>
<img src="yeast-pg-chrII.full.viz.png" height=80% width=80%>

#### ODGI Draw

[odgi](https://github.com/pangenome/odgi)'s 2-dimensional "draw" visualization resembles Bandage-NGs, but can be done at a larger scale. You can produce chromosome images using this functionality with the `--draw` option in `cactus-pangenome` / `cactus-graphmap-join`.

**WARNING** This option is very experimental -- I do not yet know the best set of parameters (and have not had much time to look) for drawing minigraph-cactus graphs.  Please use with caution, especially on larger graphs, since any major issue with drawing may prevent you from obtaining the various other indexes. For large graphs, consider using the `--chrom-og` option to produce the odgi graphs for each chromosome, and then running `draw` yourself following the ODGI [documentation](https://odgi.readthedocs.io/en/latest/).  Please report back any discoveries here!

For example, we can add the 2D layouts to those created above using the following command (note the substantially longer running time):

```
cactus-graphmap-join ./js --vg ./yeast-pg/chrom-alignments/*.vg  --reference S288C --outDir yeast-pg --outName yeast-pg --draw
```

The output is written to the same place as `--viz` (see above):

```
ls -h yeast-pg/yeast-pg.viz/*.draw.png
yeast-pg/yeast-pg.viz/chrI.full.draw.png    yeast-pg/yeast-pg.viz/chrVI.full.draw.png    yeast-pg/yeast-pg.viz/chrXIII.full.draw.png
yeast-pg/yeast-pg.viz/chrII.full.draw.png   yeast-pg/yeast-pg.viz/chrVII.full.draw.png   yeast-pg/yeast-pg.viz/chrXIV.full.draw.png
yeast-pg/yeast-pg.viz/chrIII.full.draw.png  yeast-pg/yeast-pg.viz/chrVIII.full.draw.png  yeast-pg/yeast-pg.viz/chrXV.full.draw.png
yeast-pg/yeast-pg.viz/chrIV.full.draw.png   yeast-pg/yeast-pg.viz/chrX.full.draw.png     yeast-pg/yeast-pg.viz/chrXVI.full.draw.png
yeast-pg/yeast-pg.viz/chrIX.full.draw.png   yeast-pg/yeast-pg.viz/chrXI.full.draw.png
yeast-pg/yeast-pg.viz/chrV.full.draw.png    yeast-pg/yeast-pg.viz/chrXII.full.draw.png
```

And the first chromosome looks like

<img src="yeast-pg-chrI.full.draw.png" height=50% width=80%>

Please cite [ODGI](https://doi.org/10.1093/bioinformatics/btac308) for any images and analysis you use it for.

### VG

[vg](https://github.com/vgteam/vg) has two visualization tools, `vg view -d` and `vg viz`.

`vg view -d` outputs graphs in [GraphViz](https://graphviz.org/) "dot" format, and can be converted to images with `dot -Tpng`. This command only works on very small subgraphs (though you can increase its scope by leaving out bases with `-S`).  As such, it is best used with `vg chunk` to extract subgraphs.

An example for yeast, may look like
```
vg chunk -x yeast-pg/yeast-pg.gbz -S yeast-pg/yeast-pg.snarls -p S288C#0#chrI:100400-100500 | vg view -pd - | dot -Tpng > yeast-pg-chunk-view.png
```

And the result would be 

<img src="yeast-pg-chunk-view.png" height=80% width=80%>

We can pull out a larger region with `vg viz` (note that `vg viz` can also display coverage output from `vg pack` which is not demonstrated here)

```
vg chunk -x yeast-pg/yeast-pg.gbz -S yeast-pg/yeast-pg.snarls -p S288C#0#chrI:100400-101400 | vg viz -x - -o yeast-pg-chunk-viz.png
```

<img src="yeast-pg-chunk-viz.png" height=120% width=100%>

Please cite [vg](https://doi.org/10.1038/nbt.4227) when using these visualizations.

## Pangenome Statistics (panacus)

[panacus](https://github.com/codialab/panacus) computes pangenome coverage and growth statistics: how much sequence is shared across the samples, how the pangenome grows as samples are added, and how big its core is. Passing `--panacus` to `cactus-graphmap-join` (or `cactus-pangenome`) runs panacus on the resulting whole-genome graph and writes both the source table data and a self-contained interactive HTML report of the plots.

```
cactus-pangenome ./js ./seqfile.txt --outDir ./out --outName mygraph --reference GRCh38 --panacus
```

`--panacus` takes an optional list of graph types (`clip`, `full`, `filter`); with no argument it defaults to the clipped graph (`full` if clipping is disabled), matching the other graph-type options like `--gfa` and `--vcf`. The results are written into the **`<outName>.stats/` subdirectory** (along with the other run statistics), for example:

* `<outName>.stats/<outName>.panacus.report.html`: a self-contained interactive report, with a section per requested graph type and count type (`bp`, `node`) holding the coverage histogram, growth and core-size curves, path-similarity heatmap and node distribution
* `<outName>.stats/<outName>.panacus.histgrowth.<count>.tsv`: the source coverage/growth tables, one per count type (the `full` and `filter` graphs' tables are named `<outName>.full.panacus.*` and `<outName>.d<N>.panacus.*`)

panacus renders its plots directly from the graph, so no extra plotting dependencies are needed. The count type(s) reported (`bp`, `node`, `edge`) can be changed with the `panacus` element in the [configuration](#advanced-configuration) XML.

Please [cite panacus](https://doi.org/10.1093/bioinformatics/btae720) when using these statistics.

## Yeast Graph

This is a small test case whose input data is included in cactus that illustrates how to split by chromosome. 

```
cactus-pangenome ./js ./examples/yeastPangenome.txt --reference S288C --outDir yeast-pg --outName yeast-pg --vcf --giraffe
```

All the output will be written to `./yeast-pg` as it is computed and is described below in the context of the equivalent lower-level commands that could be used to compute the same pangenome.

### Yeast: Getting Started

Below is an example of creating a yeast pangenome chromosome by chromosome, referenced on S288C.  

```
# make the seqfile
mkdir -p yeast-pg
cp ./examples/yeastPangenome.txt yeast-pg/

# make the minigraph
cactus-minigraph ./jobstore  ./yeast-pg/yeastPangenome.txt ./yeast-pg/yeast.sv.gfa  --reference S288C

# map back to the minigraph
cactus-graphmap ./jobstore ./yeast-pg/yeastPangenome.txt ./yeast-pg/yeast.sv.gfa ./yeast-pg/yeast.paf \
--outputFasta ./yeast-pg/yeast.sv.gfa.fa  --reference S288C
```

### Yeast: Splitting By Chromosome
Now the PAF and GFA `minigraph` output can be used to partition the graph and mappings based on the reference genome's (S288C's) chromosomes:

```
cactus-graphmap-split ./jobstore ./yeast-pg/yeastPangenome.txt ./yeast-pg/yeast.sv.gfa \
./yeast-pg/yeast.paf --outDir yeast-pg/chroms  --reference S288C
```

This command makes a cactus subproblem for each reference chromosome.  By default, it uses all contigs in the reference.  A subset can be specified using the `--refContigs` option.

In this example, for instance, the `chrI` data can be found as follows.  This is everything required to run `cactus-align` on it as described previously.

```
ls -hs yeast-pg/chroms/chrI/* yeast-pg/chroms/seqfiles/chrI.seqfile 
264K yeast-pg/chroms/chrI/chrI.gfa   44K yeast-pg/chroms/chrI/chrI.paf  4.0K yeast-pg/chroms/seqfiles/chrI.seqfile

yeast-pg/chroms/chrI/fasta:
total 656K
 68K DBVPG6044.0_chrI.fa.gz   68K S288C_chrI.fa.gz   68K UWOPS034614.0_chrI.fa.gz   72K YPS128.0_chrI.fa.gz
244K _MINIGRAPH__chrI.fa      72K SK1.0_chrI.fa.gz   64K Y12.0_chrI.fa.gz
```

Some contigs cannot be assigned to a reference chromosome.  These end up in the `_AMBIGUOUS_` directory:
```
ls -hs yeast-pg/chroms/_AMBIGUOUS_/*
188K yeast-pg/chroms/_AMBIGUOUS_/_AMBIGUOUS_.paf

yeast-pg/chroms/_AMBIGUOUS_/fasta:
total 1.2M
   0 DBVPG6044.0__AMBIGUOUS_.fa.gz     0 S288C__AMBIGUOUS_.fa.gz  1.2M UWOPS034614.0__AMBIGUOUS_.fa.gz     0 YPS128.0__AMBIGUOUS_.fa.gz
   0 _MINIGRAPH___AMBIGUOUS_.fa        0 SK1.0__AMBIGUOUS_.fa.gz     0 Y12.0__AMBIGUOUS_.fa.gz
```

Here we can see that a few contigs from UWOPS034614 were left unplaced (and would be left out of any future cactus jobs).

```
zcat yeast-pg/chroms/_AMBIGUOUS_/fasta/UWOPS034614__AMBIGUOUS_.fa.gz | grep '>'
>id=UWOPS034614|chrXI
>id=UWOPS034614|chrX
>id=UWOPS034614|chrVII
>id=UWOPS034614|chrVIII
```

The reason why these contigs are unassigned to a chromosome can normally be found in `minigraph.split.log`:

```
Query contig is ambiguous: id=UWOPS034614|chrXI  len=792116 cov=0.573045 (vs 0.5) uf=1.47861 (vs 2)
 Reference contig mappings:
  chrVII: 306989
  chrXI: 453918
--
Query contig is ambiguous: id=UWOPS034614|chrVIII  len=738767 cov=0.481758 (vs 0.5) uf=1.06071 (vs 2)
 Reference contig mappings:
  chrVII: 355907
  chrVIII: 335536
--
Query contig is ambiguous: id=UWOPS034614|chrVII  len=632616 cov=0.407576 (vs 0.5) uf= infinity (vs 2)
Assigned contig to chrXI: id=DBVPG6044|chrXI  len=695907 cov=0.972054 (vs 0.5) uf= infinity (vs 2)
Query contig is ambiguous: id=UWOPS034614|chrX  len=1092164 cov=0.49082 (vs 0.25) uf=1.04957 (vs 2)
 Reference contig mappings:
  chrX: 510741
  chrXIII: 536056

```
This log shows that these contigs were omitted because they could not be confidently mapped (presumably due to an inter-chromosomal event) to a single reference chromosome. These filters can be turned down with the `--permissiveContigFilter` option (other either `cactus-graphmap-split` or `cactus-pangenome`).  Using that here will assign all UWOPS034614 contigs to the reference chromosome they best align to. For example, `UWOPS034614|chrXI` would end up in the graph for `chrXI` and the approximately 40% of the contig that better aligns to `chrVII` would most likely end up unaligned and removed in postprocessing. The exact thresholds are explained, and can be adjusted in, the `<graphmap-split>` section of the [cactus config](../src/cactus/cactus_progressive_config.xml).


### Yeast: Batch Aligning the Chromosomes

`cactus-align` can be run individually on each chromosome using the seqFiles created above by way of the `--batch` option.  When this is used, the input is expected to be the "chromfile" created by `cactus-graphmap-split` rather than the usual seqfile. Also, its output parameter is interpreted as an output directory, rather than an output HAL file. 

```
cactus-align ./jobstore ./yeast-pg/chroms/chromfile.txt yeast-pg/chrom-alignments \
--batch --pangenome --reference S288C --outVG 
```

The results are a HAL and VG file for each chromosome.  The `.raw.vg` graphs are the direct
`hal2vg` output: they have not been clipped, filtered or otherwise normalized, which is what
distinguishes them from the `<outName>.chroms/` graphs that `cactus-graphmap-join` makes below.
```
ls -hs yeast-pg/chrom-alignments/
total 72M
920K chrI.hal      1.3M chrIII.hal     1.6M chrIX.hal     1.1M chrVI.hal      1.6M chrVIII.hal     2.0M chrXI.hal      2.9M chrXIII.hal     3.6M chrXV.hal
1.3M chrI.raw.vg   1.3M chrIII.raw.vg  1.7M chrIX.raw.vg  1.2M chrVI.raw.vg   1.3M chrVIII.raw.vg  1.4M chrXI.raw.vg   2.2M chrXIII.raw.vg  3.1M chrXV.raw.vg
2.7M chrII.hal     5.1M chrIV.hal      2.0M chrV.hal      3.1M chrVII.hal     2.1M chrX.hal        3.5M chrXII.hal     2.7M chrXIV.hal      3.2M chrXVI.hal
2.1M chrII.raw.vg  4.4M chrIV.raw.vg   1.6M chrV.raw.vg   2.4M chrVII.raw.vg  1.7M chrX.raw.vg     3.1M chrXII.raw.vg  2.4M chrXIV.raw.vg   2.5M chrXVI.raw.vg
```

`hal2vg` uses a conversion that needs about half the memory of the one in older versions.  To use the old one, add `--legacyConversion` to `hal2vgOptions` in the `<hal2vg>` section of the [cactus config](../src/cactus/cactus_progressive_config.xml).

### Yeast: Joining the Chromosome Alignments

As in the primates example, `cactus-graphmap-join` is used to make the final indexes.  Its use is identical, except multiple graphs are passed as input.  We also pass in the HAL files so it can merge them too.

```
cactus-graphmap-join ./jobstore --vg yeast-pg/chrom-alignments/*.vg --hal yeast-pg/chrom-alignments/*.hal \
--outDir ./yeast-pg --outName yeast-pg --reference S288C --vcf --giraffe clip

```

The GFA, VCF and all `vg giraffe` indexes will now be in `yeast-pg`:
```
ls -hs yeast-pg/yeast-pg*
 21M yeast-pg/yeast-pg.dist      103M yeast-pg/yeast-pg.min             4.3M yeast-pg/yeast-pg.vcf.gz
 38M yeast-pg/yeast-pg.full.hal  4.6M yeast-pg/yeast-pg.raw.vcf.gz      8.0K yeast-pg/yeast-pg.vcf.gz.tbi
 16M yeast-pg/yeast-pg.gbz       8.0K yeast-pg/yeast-pg.raw.vcf.gz.tbi
 14M yeast-pg/yeast-pg.gfa.gz     12K yeast-pg/yeast-pg.input-contig-sizes.tsv.gz
4.0K yeast-pg/yeast-pg.stats

zcat yeast-pg/yeast-pg.gfa.gz | grep '^W' | awk '{print $1 "\t" $2 "\t" $3 "\t" $4 "\t" $5 "\t" $6 }' | grep S288C
W	S288C	0	chrIII	0	341580
W	S288C	0	chrII	0	813597
W	S288C	0	chrI	0	219929
W	S288C	0	chrIV	0	1566853
W	S288C	0	chrIX	0	440036
W	S288C	0	chrVIII	0	581049
W	S288C	0	chrVII	0	1091538
W	S288C	0	chrVI	0	271539
W	S288C	0	chrV	0	583092
W	S288C	0	chrXIII	0	930506
W	S288C	0	chrXII	0	1075542
W	S288C	0	chrXI	0	666862
W	S288C	0	chrXIV	0	777615
W	S288C	0	chrX	0	751611
W	S288C	0	chrXVI	0	954457
W	S288C	0	chrXV	0	1091343

halStats yeast-pg/yeast-pg.full.hal --sequenceStats S288C
SequenceName, Length, NumTopSegments, NumBottomSegments
chrI, 219929, 5766, 0
chrII, 813597, 15896, 0
chrIII, 341580, 7778, 0
chrIV, 1566853, 32488, 0
chrIX, 440036, 10368, 0
chrV, 583092, 12226, 0
chrVI, 271539, 6587, 0
chrVII, 1091538, 19912, 0
chrVIII, 581049, 9996, 0
chrX, 751611, 12635, 0
chrXI, 666862, 11861, 0
chrXII, 1075542, 21991, 0
chrXIII, 930506, 16183, 0
chrXIV, 777615, 17052, 0
chrXV, 1091343, 23011, 0
chrXVI, 954457, 19805, 0
```

### Yeast: Making a UCSC Genome Browser Assembly Hub

The HAL file can be used to produce an assembly hub has follows.  Note that `PYTHONPATH` must set as described in Cactus's installation instructions. 

```
hal2assemblyHub.py ./jobstore ./yeast-pg/yeast-pg.full.hal yeast-pg/hub --shortLabel yeast --longLabel "yeast pangenome"
```

Move `yeast-pg/hub` to somewhere web-accessible, and pass the full URL of `yeast-pg/hub/hub.txt` to the Genome Browser in the "My Data -> Track Hubs" menu.   Select `S288C` as the reference and display the hub.  Right-click on the display and select "Configure yeast track set" to toggle on all the assemblies (and toggle off Anc0 and _MINIGRAPH_).

## MHC Graph

This is an example of how to build a [MHC](https://en.wikipedia.org/wiki/Major_histocompatibility_complex) Pangenome using [Minigraph example data of 61 haplotypes from the HPRC year 1 release](https://zenodo.org/record/6617246#.ZC0OQ-xBxhE). The first step is to convert the [AGC](https://github.com/refresh-bio/agc) archive into a seqfile:
```
# download the agc binary (if you don't already have it)
wget -q https://github.com/refresh-bio/agc/releases/download/v3.0/agc-3.0_x64-linux-noavx.tar.gz
tar zxf agc-3.0_x64-linux-noavx.tar.gz
export PATH=$(pwd)/agc-3.0_x64-linux-noavx/:${PATH}

# download the sequences
wget -q https://zenodo.org/record/6617246/files/MHC-61.agc

# make the seqfile
mkdir -p mhc-fa ; rm -f mhc-seqfile.txt
for s in $(agc listset MHC-61.agc); do printf "${s}\tmhc-fa/${s}.fa\n" >> mhc-seqfile.txt; agc getset MHC-61.agc $s > mhc-fa/${s}.fa; done

# (Optional) clean up the sample names. if you don't do this, adjust --reference accordingly below
sed -i mhc-seqfile.txt -e 's/^MHC-00GRCh38/MHC-GRCh38/g' -e 's/^MHC-CHM13.0/MHC-CHM13/g'

# (Optional) clean up the contig names (replacing numbers with "MHC")
for f in mhc-fa/*.fa; do sed -i ${f} -e 's/#0/#MHC/g' -e 's/#1/#MHC/g' -e 's/#2/#MCH/g'; done
```

The indexed pangenome can now be constructed as follows.  You can set the reference to `MHC-CHM13` instead of `MHC-GRCh38`. `--mapCores 1` is used to increase parallelism. The pipeline should take about 15 minutes on a system with 8 cores. 
```
cactus-pangenome ./js ./mhc-seqfile.txt --outDir mhc-pg --outName mhc --reference MHC-GRCh38 --gbz --giraffe --vcf --mapCores 1
```

## GRCh38 Alts Graph

It's not often utilized as such, but the GRCh38 reference genome is actually a pangenome in and of itself, due to the various alternic loci scaffolds it contains. In general, including these sequences in the input to Cactus (both progressive and pangenome) along with the rest of GRCh38 will cause errors, so it is always important to filter them out. **But, we can use them by adding them back as separate samples.** Proof of concept instructions on doing so, resulting in a pangenome graph constructed from GRCh38 and its alt loci (excluding patches), are below.

The results can be found with the example pangenomes [here](./mc-pangenomes/README.md). 

We first download GRCh38 and extract each alt contig into its own fasta file:
```
wget https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz
gzip -d hg38.fa.gz
samtools faidx hg38.fa
mkdir -p fa
rm -f fa/hg38_no_alts.fa
for contig in $(grep -v _alt hg38.fa.fai | awk '{print $1}'); do samtools faidx hg38.fa $contig >> fa/hg38_no_alts.fa; done
bgzip fa/hg38_no_alts.fa --threads 16
printf "GRCh38\tfa/hg38_no_alts.fa.gz\n" > grch38_alts.seqfile
for contig in $(grep  _alt hg38.fa.fai | awk '{print $1}'); \
do samtools faidx hg38.fa $contig | bgzip > fa/${contig}.fa.gz; \
printf "${contig}\tfa/${contig}.fa.gz\n" >> grch38_alts.seqfile ; done
```

Make the pangenome, setting a very permissive overlap threshold to make sure all contigs get into a chromosome as some of them are very tiny and diverse. You will need about 100Gb of RAM to run this and, if you have fewer than 32 cores, need to adjust some of the settings below. 

```
mkdir -p work
cactus-pangenome ./js ./grch38_alts.seqfile --reference GRCh38 --gbz clip --giraffe clip --vcf --outName grch38-alts-apr13 --outDir grch38-alts --logFile grch38-alts-apr13.log --indexCores 32 --mapCores 8 --consCores 8 --refContigs $(for i in `seq 22`; do printf "chr$i "; done ; echo "chrX chrY chrM") --otherContig chrOther --permissiveContigFilter 0.05 --workDir work
```

The GRCh38 alt loci are concentrated in a handful of regions.  Here's an example of how to pull out [MHC](https://www.ncbi.nlm.nih.gov/grc/human/regions/MHC) and [LRC-KIR](https://www.ncbi.nlm.nih.gov/grc/human/regions/LRC_KIR) (with a little bit of padding):

```
vg chunk -x grch38-alts-apr13.gbz -S grch38-alts-apr13.snarls -p GRCh38#0#chr6:28500120-33490577 -O gfa > mhc.gfa
vg chunk -x grch38-alts-apr13.gbz -S grch38-alts-apr13.snarls -p GRCh38#0#chr19:54015634-55094318 -O gfa > lrc_kir.gfa
```

which can then be visualized with [Bandage-NG](https://github.com/asl/BandageNG).

MHC (partial view)
<img src="grch38-alt-pg-mhc.png" height=30% width=30%>
LRC-KIR
<img src="grch38-alt-pg-lrc_kir.png" height=30% width=30%>>

## HPRC Graph

The [Human Pangenome Reference Consortium](https://humanpangenome.org/data-and-resources/) is producing an ever-growing number of high quality phased assemblies.  This section will demonstrate how to use the Minigraph-Cactus Pangenome Pipeline to construct a Pangenome from them.  Note the instructions here are slightly different than were used to create the v1.0 Minigraph-Cactus pangenome that's been released by the HPRC, as they are based on a more recent and improved version of the pipeline. 

WDL / cactus-prepare support is in progress!

### HPRC v1.1 Graph

Please see [this page](mc-pangenomes/hprc-v1.1-mc.md) for a description of all commands to produce the [v1.1](https://github.com/human-pangenomics/hpp_pangenome_resources/#minigraph-cactus) HPRC Minigraph-Cactus release.  The below instructions are now out of date.

### HPRC Graph: Setup and Name Munging

**Important** The Cactus-Minigraph Pipeline does not support alt contigs in the reference.  If you really want them in your graph, then you will need to pull them out into separate samples (ie one alt contig per region per sample).  Otherwise they will end up as separate reference contigs and not align together.  As such we advice using the GRCh38 fasta file referenced in the `hprc-${VERSION}-mc.seqfile` generated below for any graph using GRCh38 as a reference.  

The fasta sequences for the Year-1 HPRC assemblies are [available here](https://github.com/human-pangenomics/HPP_Year1_Assemblies).  We begin by using them to create an input seqfile for Cactus:

```
export VERSION=may4
wget -q https://raw.githubusercontent.com/human-pangenomics/HPP_Year1_Assemblies/main/assembly_index/Year1_assemblies_v2_genbank.index
grep GRCh38 Year1_assemblies_v2_genbank.index | sed -e 's/_no_alt_analysis_set\t/\t/g' | awk '{print $1 "\t" $2}' > hprc-${VERSION}-mc.seqfile
printf "CHM13v2\thttps://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/analysis_set/chm13v2.0_maskedY_rCRS.fa.gz\n" >> hprc-${VERSION}-mc.seqfile
tail -n +2 Year1_assemblies_v2_genbank.index | awk '{print $1 "#1\t" $2}' | grep -v CHM13 | grep -v GRCh38 >> hprc-${VERSION}-mc.seqfile
tail -n +2 Year1_assemblies_v2_genbank.index | awk '{print $1 "#2\t" $3}' | grep -v CHM13 | grep -v GRCh38 >> hprc-${VERSION}-mc.seqfile
sort -k1 hprc-${VERSION}-mc.seqfile > hprc-${VERSION}-mc.seqfile.sort ; mv hprc-${VERSION}-mc.seqfile.sort hprc-${VERSION}-mc.seqfile
sed hprc-${VERSION}-mc.seqfile -i -e 's%s3://human-pangenomics/working/%https://s3-us-west-2.amazonaws.com/human-pangenomics/working/%g'
```

We have been holding out three samples for evaluation.  This is, of course, optional, but can be done here with:
```
grep -v 'HG002\|HG005\|NA19240' hprc-${VERSION}-mc.seqfile > t && mv t hprc-${VERSION}-mc.seqfile
```

Also, a misjoin in `HG02080#1#JAHEOW010000073.1` was manually corrected by using `samtools faidx` to break it into `HG02080#1#JAHEOW010000073.1_sub_0_7238466` and `HG02080#1#JAHEOW010000073.1_sub_7238466_12869124`.  The `sub_X_Y` (0-based, open-ended like BED) coordinates are understood by the pipeline, and the offsets will be preserved in the GFA W-lines at the end.  If we don't apply this change, then path names with ":"'s will end up in the HAL which will prevent it from working with assembly hubs.  
```
wget -q $(grep 'HG02080#1' hprc-${VERSION}-mc.seqfile | tail -1 | awk '{print $2}') -O HG02080.1.fa.gz
gzip -d HG02080.1.fa.gz
samtools faidx HG02080.1.fa
keep_contigs=$(awk '{print $1}' HG02080.1.fa.fai | grep -v JAHEOW010000073\.1)
samtools faidx HG02080.1.fa ${keep_contigs} > HG02080.1.fix.fa
samtools faidx HG02080.1.fa "HG02080#1#JAHEOW010000073.1:1-7238466" | sed -e 's/\([^:]*\):\([0-9]*\)-\([0-9]*\)/echo "\1_sub_$((\2-1))_\3"/e' >> HG02080.1.fix.fa
samtools faidx HG02080.1.fa "HG02080#1#JAHEOW010000073.1:7238467-12869124" | sed -e 's/\([^:]*\):\([0-9]*\)-\([0-9]*\)/echo "\1_sub_$((\2-1))_\3"/e' >> HG02080.1.fix.fa
bgzip HG02080.1.fix.fa --threads 8
```

If on aws, but the revised sequence in your bucket:
```
aws s3 cp HG02080.1.fix.fa.gz ${MYBUCKET}/fasta/
grep -v 'HG02080#1' hprc-${VERSION}-mc.seqfile > t && mv t hprc-${VERSION}-mc.seqfile
printf "HG02080#1\t${MYBUCKET}/fasta/HG02080.1.fix.fa.gz\n" >> hprc-${VERSION}-mc.seqfile
```
otherwise, just leave it local:
```
grep -v 'HG02080#1' hprc-${VERSION}-mc.seqfile > t && mv t hprc-${VERSION}-mc.seqfile
printf "HG02080#1\t./HG02080.1.fix.fa.gz\n" >> hprc-${VERSION}-mc.seqfile
```

```
head -4 hprc-${VERSION}-mc.seqfile
CHM13v2 https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/analysis_set/chm13v2.0_maskedY_rCRS.fa.gz
GRCh38  https://s3-us-west-2.amazonaws.com/human-pangenomics/working/HPRC_PLUS/GRCh38/assemblies/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz
HG00438#1       https://s3-us-west-2.amazonaws.com/human-pangenomics/working/HPRC/HG00438/assemblies/year1_f1_assembly_v2_genbank/HG00438.paternal.f1_assembly_v2_genbank.fa.gz
HG00438#2       https://s3-us-west-2.amazonaws.com/human-pangenomics/working/HPRC/HG00438/assemblies/year1_f1_assembly_v2_genbank/HG00438.maternal.f1_assembly_v2_genbank.fa.gz
```

### HPRC Graph: Running all at once

The new (as of v2.5.0) `cactus-pangenome` interface can create the pangenome from the seqfile created above in one command.  To run locally (recommended 64 cores, 512Gb RAM, 3Tb disk in current directory -- the below command runs on a SLURM cluster):
```
cactus-pangenome ./js hprc-${VERSION}-mc.seqfile --outDir ./hprc-${VERSION} --outName hprc-${VERSION}-mc-grch38 --gbz --giraffe --vcf --chrom-vg --maxCores 64 --indexCores 32 --mapCores 8 --alignCores 16 --batchSystem slurm
```

To run on a Mesos cluster on AWS (initialized as described [here](./running-in-aws.md), the command is the same as above except buckets (defined in variables above) are specified for the `jobstore` and `outDir`, and a few Toil options are provided to select instance types:
```
cactus-pangenome ${MYJOBSTORE} hprc-${VERSION}-mc.seqfile --outDir ${MYBUCKET} --outName hprc-${VERSION}-mc-grch38 --gbz --giraffe --vcf --chrom-vg --maxCores 64 --indexCores 64 --mapCores 8 --alignCores 16 --batchSystem mesos --provisioner aws --defaultPreemptable --nodeType r5.8xlarge:1.25,r5.16xlarge --nodeStorage 500
```

## HPRC Graph: Running step by step

(This was the only way to run the pipeline prior to v2.5.0)

The steps below are run on AWS/S3, and assume everything is written to s3://MYBUCKET. All jobs are run on r5.8xlarge (32 cores / 256G RAM) nodes. In theory, the entire pipeline could therefore be run on a single machine (ideally with 64 cores).  It would take several days though. They can be run on other batch systems, at least in theory.  Most of the compute-heavy tasks spawn relatively few jobs, and may be amenable to SLURM environments.

The following environment variables must be defined: `MYBUCKET` and `MYJOBSTORE`. All output will be placed in `MYBUCKET`, and `MYJOBSTORE` will be used by TOIL for temporary storage.  For example
```
export VERSION=may4
export MYBUCKET=s3://vg-k8s/vgamb/wg/cactus/GRCh38-f1g-90/${VERSION}
export MYJOBSTORE=aws:us-west-2:cactus-hprc-jobstore
export MINIGRAPH=https://zenodo.org/record/6499594/files/GRCh38-90c.r518.gfa.gz
```

### HPRC Graph (step by step): Mapping to the Graph

Note: since there is already a minigraph available for this data, we just use it instead of constructing it ourselves. See the previous examples for how to construct a minigraph with `cactus-minigraph`.

Now that the sequences are ready, we run `cactus-graphmap` as before.  There is a new option:

`--delFilter N` : Filter out mappings that would induce a deletion bubble of `>N` bases w.r.t. a path in the reference.  If this option is used, the unfiltered paf will also be output (with a `.unfiltered` suffix) as well as a log detailing what was filtered and why (`.filter.log` suffix).  This option is very important as minigraph will produce a small number of split-mappings that can cause chromosome-scale bubbles.  By default, it is set to 1000000.

```
cactus-graphmap ${MYJOBSTORE} hprc-${VERSION}-mc.seqfile ${MINIGRAPH} ${MYBUCKET}/hprc-${VERSION}-mc-grch38.paf \
--outputGAFDir ${MYBUCKET}/gaf-hprc-${VERSION}-mc-grch38 --outputFasta ${MYBUCKET}/fasta/minigraph.grch38.sv.gfa.fa.gz \
--reference GRCh38 --mapCores 16 --delFilter 10000000  --batchSystem mesos --provisioner aws --defaultPreemptable \
--nodeType r5.8xlarge:1.5 --nodeStorage 650 --maxNodes 25 --betaInertia 0 --targetTime 1 \
--logFile hprc-${VERSION}-mc-grch38.paf.log
```

Note:  The `--betaInertia 0 --targetTime 1` options force Toil to create AWS instances as soon as they are needed.

This command uses the spot market by specifying `:1.35` after the node type to bid $1.35/hr (on-demand pricing at time of writing is about $2.00).

### HPRC Graph (step-by-step): Splitting by Chromosome

There are too many reference contigs to make a graph for each because of all the unplaced contigs in GRCh38.  Ideally, we would drop them but it simplifies some downstream pipelines that use tools that expect them to be in BAM headers etc. to just include them in the graph.  To do this, we use the `--otherContig` option to lump them all into a single job, and `--refContigs` to spell out all the contigs we want to treat separately.  Note that the final output will be the same whether or not `--otherContig` is used. This option serves only to reduce the number of output files (and therefore alignment jobs). 

```
cactus-graphmap-split ${MYJOBSTORE}  hprc-${VERSION}-mc.seqfile ${MINIGRAPH} \
${MYBUCKET}/hprc-${VERSION}-mc-grch38.paf --outDir ${MYBUCKET}/chroms-hprc-${VERSION}-mc-grch38 \
--otherContig chrOther --refContigs $(for i in `seq 22`; do echo chr$i; done ; echo "chrX chrY chrM") \
--reference GRCh38  --batchSystem mesos --provisioner aws --defaultPreemptable --nodeType r5.8xlarge \
--nodeStorage 1000 --maxNodes 5 --betaInertia 0 --targetTime 1 --logFile hprc-${VERSION}-mc-grch38.split.log
```

### HPRC Graph (step-by-step): Batch Alignment

The rest of the pipeline is proceeds as in the yeast example. We need to manually download the chromfile though.  We also use a new option

`--maxLen N` : Do not attempt to align more than `N` bases with the Cactus base aligner (activated with `--base`).  This will save aligning too far into anchorless regions, which cannot be properly resolved with base alignment alone.  It is 1000000 by default. 

This command will create a vg and hal file for each chromosome in ${MYBUCKET}/align-batch-grch38/
```

aws s3 cp ${MYBUCKET}/chroms-hprc-${VERSION}-mc-grch38/chromfile.txt .
cactus-align --batch ${MYJOBSTORE} ./chromfile.txt ${MYBUCKET}/align-hprc-${VERSION}-mc-grch38 \
--alignCores 16  --pangenome --maxLen 10000 --reference GRCh38 --outVG \
--batchSystem mesos --provisioner aws --defaultPreemptable --nodeType r5.8xlarge:1.5 --nodeStorage 1000 \
--maxNodes 20 --betaInertia 0 --targetTime 1 --logFile hprc-${VERSION}-mc-grch38.align.log
```

### HPRC Graph: Creating the Whole-Genome Graph

Important:
* we use `--filter 9` and `--giraffe` to make giraffe indexes on the subgraph covered by at least 9/90 haplotypes (filter does not apply to the reference).
* we use `--reference GRCh38 CHM13v2` to specify an additional reference. In this case `CHM13v2` will still be clipped (but not filtered), and it will be treated as a reference path in vg (and therefore easier to query).  You can add `--vcfReference GRCh38 CHM13v2` to make a VCF based on CHM13 too.

```
cactus-graphmap-join ${MYJOBSTORE} --vg $(for j in $(for i in `seq 22`; do echo chr$i; done ; \
echo "chrX chrY chrM chrOther"); do echo ${MYBUCKET}/align-hprc-${VERSION}-mc-grch38/${j}.vg; done) \
--hal $(for j in $(for i in `seq 22`; do echo chr$i; done ; echo "chrX chrY chrM chrOther"); \
do echo ${MYBUCKET}/align-hprc-${VERSION}-mc-grch38/${j}.hal; done) --outDir ${MYBUCKET}/ \
--outName hprc-${VERSION}-mc-grch38 --reference GRCh38 --filter 9 --giraffe --vcf --gbz --gfa \
--vg-chroms --batchSystem mesos --provisioner aws --defaultPreemptable --nodeType r5.16xlarge \
--nodeStorage 1000 --maxNodes 1 --indexCores 63  --logFile hprc-${VERSION}-mc-grch38.join.log 
```

**All sequences clipped out by `cactus-graphmap-join` will be saved in a BED file in the ".stats.gz" file in its output directory.**

### HPRC Graph: Changing the Reference

The selection of the reference genome is very important, as it will be used as the backbone for the graph.  It is the only genome that is guaranteed to not have any cycles nor to ever be clipped, and therefore provides a coordinate system in the graph.  Any input genome can be used as a reference, provided it's consistently passed as the `--reference` option to all the commands.  It also must not have a "." in its genome name.  In practice, there are usually two possible references for the HPRC graphs: GRCh38 and CHM13. 

It is advisable to also pass `--reference CHM13v2 GRCh38 --vcfReference CHM13v2 GRCh38` to `cactus-graphmap-join` to tell it to make a second VCF based on the GRCh38 reference.

Note: some contig names like `chrY` (if it is not included) and options like `--otherContig` will not be necessary for `CHM13`

### HPRC Graph: Other Approaches for Masking or Clipping out Complex Regions

The Pangenome Pipeline supports options to for special handling of masked regions at pretty much every step.  These were added to address various issues during initial development and testing.  The approach of just aligning everything and filtering based on the minigraph described above is much simpler and seems at least as effective.  

**cactus-preprocess**

Most satellite sequence can be detected with `dna-brnn`, which can be run with via the `--maskAlpha --minLength 100000 --brnnCores 8` options in `cactus-preprocess`.  The entire pipeline supports sub-sequence fragments via naming conventions, so the masked sequence can be clipped out instead of masked by using `--clipAlpha` instead of `--maskAlpha`

The minigraph mappings themselves can also be used to derive regions to mask, by finding gaps in the alignments.  This can be done by passing a PAF file (output from `cactus-graphmap`) back into `cactus-preprocess` via the `--maskFile` option.  This option can also accept BED files to mask any user-specified regions.  When using this option, the `--maskAction` option can be used to specify whether masked sequence is clipped out or not.

**cactus-graphmap**

Softmasked input sequence can be ignored by using the `--maskFilter 100000` option.  This will force such sequence to remain unaligned.

**cactus-graphmap-split**

Softmasked input sequence can (and should) be ignored when computing coverage in order to assign contigs to reference chromosomes.  This is done with `--maskFilter 100000`

**cactus-align**

Softmasked input can be ignored (and forced to stay unaligned) with the `--barMaskFilter 100000` option to `cactus-align`.

### HPRC Version 1.0 Graphs

These graphs were created with the [cactus-pangenome.sh script](https://github.com/glennhickey/pg-stuff/blob/c87b9236a20272b127ea2fadffc5428c5bf15c0e/cactus-pangenome.sh) using Cactus commit [6cd9a42cdf40ad61843664ed82c9d5bc26445570](https://github.com/ComparativeGenomicsToolkit/cactus/commit/6cd9a42cdf40ad61843664ed82c9d5bc26445570).  The seqfile input was constructed as above, except chrY was only added to CHM13 for the CHM13-based graph (and chrEBV was never added).  Instead, a decoy graph consisting of chrEBV and all the hs38d1 contigs was added to both graphs in the `cactus-graphmap-join` step.

The other main differences between this pipeline and ${VERSION} are
* Input fasta files were softmasked with dna-brnn regions `>100kb`
* After mapping to the graph, minimizer gaps `>100kb` were masked using a second call to `cactus-preprocess`
* The two sets of masked regions were merged together and clipped out the input sequences.
* The clipped sequences were remapped to the graph once again and the pipeline continued from there
* The `--base` option was never used to perform sequence-to-graph base alignment (it didn't exist)
* The `--delFilter` option didn't exist either, so several large spurious bubbles made it into the graphs
* Much more stringent options were used to assign contigs to chromosomes with `cactus-graphmap-join`.  This was possible to some extent because the contigs were clipped, but also caused more sequence to be classified as ambiguous.
* `cactus-graphmap-join` clipped out sequence that was unaligned to anything else (including minigraph), rather than unaligned to minigraph.  (this is less stringent).
* A few small bugs were fixed in Cactus between the two versions, notably one that caused erroneous tiny duplications and inversions. 

GRCh38 graph command line
```
./cactus-pangenome.sh -j aws:us-west-2:glennhickey-jobstore7 -s ./hprc-year1-f1g.fix.HG02080.1.brnn.leaveout.seqfile \
-m ftp://ftp.dfci.harvard.edu/pub/hli/minigraph/HPRC-f1g/GRCh38-f1g-90.gfa.gz  \
-o s3://vg-k8s/vgamb/wg/cactus/GRCh38-f1g-90/aug11 -n GRCh38-f1g-90-mc-aug11 -r GRCh38 \
-d s3://vg-k8s/vgamb/wg/fasta/hs38d1.decoys.only.vg  -g  -F  -C -M 100000 -K 10000  2>> stderr.aug11.2.log > /dev/null
```

CHM13 graph command line
```
 ./cactus-pangenome.sh -j aws:us-west-2:glennhickey-jobstore-hprc4 -s \
 ./hprc-year1-f1g.chmy.fix.HG02080.1.brnn.leaveout.seqfile \
 -m ftp://ftp.dfci.harvard.edu/pub/hli/minigraph/HPRC-f1g/CHM13-f1g-90.gfa.gz  \
 -o s3://vg-k8s/vgamb/wg/cactus/CHM13-f1g-90/aug11 -n CHM13-f1g-90-mc-aug11  \
 -r CHM13 -v GRCh38 -d s3://vg-k8s/vgamb/wg/fasta/hs38d1.decoys.only.vg  -g  \
 -F -C -M 100000 -K 10000 -y  2>> stderr.aug11.chm13.3.log > /dev/null
```
## Tutorials

* [12/2023 South Africa Refgraph Hackathon](./sa_refgraph_hackathon_2023.md)

## Frequently Asked Questions

Q: Do my input FASTA files need to be masked?

A: No. While *Progressive* Cactus requires input repeats to be softmasked, Minigraph-Cactus does not use masking information. Whether or not your input is softmasked will have zero effect on the output. It is strongly advised not to *hardmask* your input!

Q": `cactus-graphmap-join` keeps crashing with a segfault and/or running out of memory.

A: This is usually because `vg index -j` crashes while computing the distance index for `--giraffe`.  Make sure you did not disable clipping or filtering.  Try to use `--filter N` where `N` is about 10% of your input samples.  If that fails, try on a system with more memory.

Q: Why are the node id's different in my GFA and GBZ

A: See [Node Chopping](#node-chopping) section above. Note: this shouldn't happen when running v2.9.1 or later.

Q: My tools can't read GFA 1.1 and W-lines.

A: As mentioned [above](#output), you can use `vg convert -gfW` to convert from GFA 1.1 to GFA 1.0.

Q: I hate the idea of clipping and filtering sequence from my graph.  Why do I have to do it?!

A: So current toolchains can work with your graphs.  But clipping and filtering is optional in `cactus-pangenome` (and `cactus-graphmap-join`), just specify `full` for the various outputs (keeping in mind that much satellite sequence won't be aligned to anything).

**Q**: I get an error to the effect of `ERROR: No matching distribution found for toil[aws]==xxxx` when trying to install Toil.

**A**: This is probably happening because you are using Python 3.6. Toil and Cactus require Python >= 3.7.  Use `python3 --version` to check your Python version.


**Q**: `cactus-align-batch` spawns too many `cactus-align` jobs and runs out of memory. How do I fix this?

**A**: You can control the number of jobs with `--alignCores` and `--maxCores` which set the cores per align job and total cores, respectively.  So to only do two align jobs at a time using 8 cores total, you can set `--alignCores 4 --maxCores 8`. **Update**: `cactus-align-batch` is now deprecated -- use `cactus-align --batch` instead and control the number of jobs with `--consCores`, just like in progressive cactus.

**Q**: The node IDs referred to in the output VCF don't match the GBZ!

**A**: Indeed they do not (prior to v2.9.1). They refer to the (unchopped) GFA IDs.  Please see the [Node Chopping](#node-chopping) section above. 

**Q**: Some contigs or even entire samples are getting mysteriously dropped from my output. What happened?

**A**: This is probably due to the reference contig assignment thresholds, which are stringent for tiny contigs (`minQueryCoverages` and `minQueryCoverageThresholds` in cactus_progressive_config.xml). With the defaults circa v2.6.7, a contig shorter than 100kb needs at least 75% of its bases mapping to a reference graph component to be included, which can be too strict for diverse inputs or very fragmented assemblies. `chrom-subproblems/minigraph-split-log` in your output directory shows which contigs were filtered and why. Usually `--permissiveContigFilter` resolves it: it applies a 25% threshold at all contig sizes, and takes an optional lower value, ex `--permissiveContigFilter 0.1`. It is available in `cactus-pangenome` and `cactus-graphmap-split`, and is also used in the Yeast example above.
**

**Q**: Can I adjust the `minigraph` parameters?

**A**: Yes, they can be tuned via the `<graphmap>` element in the [configuration XML](./progressive.md#advanced-configuration). The construction parameters are found in the `minigraphConstructOptions` attribuate, and the mapping parameters in `minigraphMapOptions`.