# Scoring ancestors

Scripts that look at the ancestral genomes in a HAL as genomes: how many pieces they are in, which blocks of them
are joined, and where their descendants are rearranged against them. Alignment scores (coverage, mafComparator, BUSCO)
barely move when an ancestor's order is wrong, so these are what to run after changing the reference phase.

They need `numpy`, and `hal2paf` and `halStats` on the PATH. Every base of every genome gets a place in an array, so
they are for small genomes: the evolver simulations take seconds, yeast a minute.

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

## Without a truth

```
test/ancEval/tree_cost.py genomes.hal --scales 5000,50000
```

For each genome, its contigs; for each branch, the child cut into blocks collinear with its parent and the breakpoints
between them counted, by kind (the next block is in another contig, is a second copy, is inverted, or is elsewhere).
A rearrangement belongs to one branch, so an ancestor whose order is nobody's adds breakpoints to every branch it is
on: of two reconstructions of the same genomes, the one with fewer breakpoints over the tree is the more
parsimonious, and the number of contigs should be about the number of chromosomes.
