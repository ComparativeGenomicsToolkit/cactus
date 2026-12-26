# Scoring ancestors

Scripts that look at the ancestral genomes in a HAL as genomes: how many pieces they are in, which blocks of them
are joined, and where their descendants are rearranged against them. Alignment scores (coverage, mafComparator, BUSCO)
barely move when an ancestor's order is wrong, so these are what to run after changing the reference phase.

`anc_eval.py` and `tree_cost.py` need `numpy`, and `hal2paf` and `halStats` on the PATH. Every base of every genome
gets a place in an array, so they are for small genomes: the evolver simulations take seconds, yeast a minute.
`synteny_cost.py` is for whole genomes.

## Against the true ancestors of a simulation

The evolver simulations cactus is tested on come with their true alignment, ancestors included, in
[cactusTestData](https://github.com/ComparativeGenomicsToolkit/cactusTestData) (`evolver/*/loci1/all.maf`).

```
cactus ./js examples/evolverMammals.txt mammals.hal
test/ancEval/anc_eval.py mammals.hal cactusTestData/evolver/mammals/loci1/all.maf \
    '((simHuman.chr6,(simMouse.chr6,simRat.chr6)sMouse-sRat.chr6)sH-sM-sR.chr6,(simCow.chr6,simDog.chr6)sCow-sDog.chr6)ancestor.chr6;' \
    --json mammals.json
test/ancEval/compare.py before=before.json after=mammals.json
```

The tree is the truth's, with its ancestors named as the MAF names them. For each ancestor `anc_eval.py` reports how
much of the true ancestor is in the reconstructed one and the other way round, whether their paired bases agree, and,
with the reconstructed ancestor cut into blocks collinear with the true one at several block sizes, how many contigs
and blocks it is in and how many joins between blocks the true ancestor does not have. For each leaf and ancestor
above it, it finds where the leaf is rearranged against the ancestor in the truth and in the HAL, and matches the two:
a rearrangement cactus puts on the wrong branch is one missed and one made up.

The root has no outgroup, so a rearrangement between its two children can only be put on a branch by chance: expect
its errors there.

A change to the ancestors also changes the leaves' alignment a little. `leaf_accuracy.sh` measures it as cactus's
evolver test does (mafComparator against the truth, both ways), and prints precision and recall:

```
test/ancEval/leaf_accuracy.sh mammals.hal cactusTestData/evolver/mammals/loci1/all.maf mammals.leaf
```

## Without a truth

```
test/ancEval/tree_cost.py genomes.hal --scales 5000,50000
```

For each genome, its contigs; for each branch, the child cut into blocks collinear with its parent and the breakpoints
between them counted, by kind (the next block is in another contig, is a second copy, is inverted, or is elsewhere).
A rearrangement belongs to one branch, so an ancestor whose order is nobody's adds breakpoints to every branch it is
on: of two reconstructions of the same genomes, the one with fewer breakpoints over the tree is the more
parsimonious, and the number of contigs should be about the number of chromosomes.

## Whole genomes

`synteny_cost.py` does what `tree_cost.py` does from files made beforehand, one cluster job each, and needs only
python:

```
halStats --tree genomes.hal > DIR/tree.nwk
halStats --chromSizes GENOME genomes.hal > DIR/GENOME.sizes                      # every genome
halSynteny --queryGenome Q --targetGenome T genomes.hal DIR/Q.T.psl               # every pair wanted
test/ancEval/synteny_cost.py DIR --scales 100000,1000000 --layout human
```

It reports each genome's contigs, and the breakpoints of each query against its target. With every leaf against the
ancestors above it and against the other leaves, it also says which breakpoints of a leaf against an ancestor the
leaves themselves vouch for: a leaf rearranged against a leaf below the ancestor's other child and against every leaf
outside the ancestor has changed since the ancestor, so the ancestor should show that breakpoint and no other (where
the leaves outside disagree, the place is left out). `--layout`
prints each ancestor's contigs as stretches of one leaf's chromosomes, which is how to look for a rearrangement that
is known: the fusion that made human chromosome 2 should be in no ancestor.

That test is by parsimony, with the leaves' own alignment as its evidence. Between distant genomes it is rough: on
evolver mammals it finds the same direction of change as the true ancestors do, but not the same numbers.

At the distance of human and mouse it is not to be relied on for whose a change is: blocks of 1 Mb merge breakpoints
that are not the same one, so a leaf is taken to be rearranged against the outgroup where it is not.

### Against AGORA

[AGORA](https://github.com/DyogenIBENS/Agora) reconstructs each ancestor of a species tree as an order of marker
genes, a gene a megabase or so. The VGP's run covers several hundred vertebrates (genomeark,
`downstream_analyses/ancestral_reconstructions/AGORA/`). `agora_cost.py` puts AGORA's genes on a HAL ancestor through
the leaves below it and compares the two gene orders by their adjacencies. An adjacency of the HAL's that AGORA
contradicts (one of its genes has other neighbours in AGORA's ancestor) is a wrong join, or a place where the two
reconstructions disagree: AGORA is not the truth. Each leaf below the ancestor that AGORA has, as SPECIES=GENOME:

```
halStats --chromSizes ANC genomes.hal > DIR/ANC.sizes
halStats --chromSizes GENOME genomes.hal > DIR/GENOME.sizes
test/ancEval/agora_genes_bed.py AGORA/modernGenomes/SPECIES.list.gz DIR/GENOME.sizes > DIR/GENOME.genes.bed
halLiftover --outPSL genomes.hal GENOME DIR/GENOME.genes.bed ANC DIR/GENOME.ANC.psl
test/ancEval/agora_cost.py AGORA AGORA_ANCESTOR=ANC DIR SPECIES=GENOME ... --json ANC.json
```

AGORA_ANCESTOR is AGORA's name for the same ancestor: the last common ancestor of the species in its tree.

## From the reference phase's own view

With `CACTUS_REFERENCE_DUMP=FILE` set, `cactus_consolidated` writes out what the reference phase was given (each
flower's sequences as the chains they pass) and the order it made of them. Two scripts read it:

```
test/ancEval/reference_joins.py DUMP ANCESTOR CHILD,CHILD --min-size 100000
test/ancEval/outgroup_votes.py DUMP ANCESTOR CHILD,CHILD --outgroup GENOME --min-size 10000
```

`reference_joins.py` counts the joins of the order by which genomes have them, and what became of those that no
genome has. `outgroup_votes.py` is the test by parsimony for distant genomes: on the chains that the outgroup and
both children each pass once, it takes each join of the outgroup that one child has and the other is against (the
change is then the other child's own), and counts how often the ancestor has it. An ancestor that leans to one child
shows as more joins lost where that child is the one that changed. Its last lines are the count the other way
round: the joins between those chains that both children have, which are the ancestor's whatever the outgroup does,
by what the ancestor does with them. An ancestor that gives the outgroup too much say loses joins there.
