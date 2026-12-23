#!/usr/bin/env python3
"""
Compare an ancestor in a HAL with the same ancestor as AGORA reconstructed it: as an order of genes.

  agora_cost.py AGORA_DIR AGORA_ANCESTOR=HAL_ANCESTOR DIR SPECIES=GENOME ... [--also SPECIES ...]

AGORA (Muffato et al.) reconstructs the order of marker genes in each ancestor of a species tree from their order
in the living species.  AGORA_DIR is one of its results as the VGP's are laid out (genomeark, under
downstream_analyses/ancestral_reconstructions/AGORA/):

  AGORA_DIR/ancestralGenomes/<ancestor>.list.gz   block_id, ancestral_gene_name, position, strand, ...
  AGORA_DIR/modernGenomes/<species>.list.gz       chromosome, chromosome.genbank, chromosome.refseq, start, end,
                                                  strand, TSS, ancestral_gene_name, refseq_symbol

DIR must have, for each SPECIES=GENOME (a living species of AGORA's whose assembly is the genome GENOME of the HAL),
GENOME.sizes and GENOME.HAL_ANCESTOR.psl, and HAL_ANCESTOR.sizes.  The PSL places the leaf on the ancestor: either
AGORA's genes lifted over (agora_genes_bed.py, then halLiftover --outPSL, which takes minutes; see README.md) or
synteny blocks (halSynteny, the leaf the query, as synteny_cost.py reads them, which takes hours).  Each gene is put
where the PSL block that covers most of it puts it in the HAL's ancestor, which makes that ancestor an order of genes
too: its contigs, each the genes on it in order.  With several species, a gene goes where the first one that places
it puts it, so give every leaf below the ancestor to place as many genes as can be.

Two orders are compared on the genes both have, by their adjacencies: two genes next to each other on a contig (or
block), whichever way round.  An adjacency of one order is, in the other: there too (shared); not there, but both
its genes are at an end of a contig, so that it would be there were the contigs joined (open); or not there because
one of the genes has other neighbours (contradicted).  Orders compared: AGORA's ancestor, the HAL's, and each
species given (--also: species to compare only, for one whose assembly is not the HAL's).

It also says how AGORA's blocks and the HAL ancestor's contigs fall into each other.  AGORA's markers are a gene a
megabase or so, so this is the karyotype and its large rearrangements, and AGORA is another reconstruction, not
the truth: a disagreement is a place to look.
"""
import argparse, collections, gzip, json, os, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from synteny_cost import read_psl


def read_ancestor(path):
    """ -> [(block, [gene, ...])], biggest block first """
    blocks = collections.OrderedDict()
    with gzip.open(path, 'rt') as f:
        header = f.readline().rstrip('\n').split('\t')
        for line in f:
            t = dict(zip(header, line.rstrip('\n').split('\t')))
            blocks.setdefault(t['block_id'], []).append((int(t['position']), t['ancestral_gene_name']))
    return sorted(((b, [g for _, g in sorted(genes)]) for b, genes in blocks.items()), key=lambda x: -len(x[1]))


def read_modern(path, contigs=None):
    """ -> {gene: (contig, start, end, symbol)} for the genes there once, [(chromosome, [gene, ...])]
    contigs: the names of the HAL genome's contigs, to pick which of the file's names for a chromosome are its """
    rows = []
    with gzip.open(path, 'rt') as f:
        header = f.readline().rstrip('\n').split('\t')
        for line in f:
            rows.append(dict(zip(header, line.rstrip('\n').split('\t'))))
    column = 'chromosome'
    if contigs is not None:
        column = max(('chromosome.refseq', 'chromosome.genbank', 'chromosome'), key=lambda c: sum(r.get(c) in contigs for r in rows))
    count = collections.Counter(r['ancestral_gene_name'] for r in rows)
    genes, chroms = {}, collections.OrderedDict()
    for r in rows:
        if count[r['ancestral_gene_name']] == 1:
            # some of the lists have a coordinate as R wrote it, 6e+05
            genes[r['ancestral_gene_name']] = (r[column], int(float(r['start'])), int(float(r['end'])), r.get('refseq_symbol', ''))
    for g, (c, s, e, _) in sorted(genes.items(), key=lambda x: (x[1][0], x[1][1])):
        chroms.setdefault(c, []).append(g)
    return genes, list(chroms.items())


def place(genes, blocks):
    """ genes {gene: (contig, start, end, ...)} of the query of blocks -> {gene: (target contig, position)} """
    by_contig = collections.defaultdict(list)
    for b in blocks:
        by_contig[b['qc']].append(b)
    placed = {}
    for g, (c, s, e) in ((g, v[:3]) for g, v in genes.items()):
        best = None
        for b in by_contig.get(c, ()):
            shared = min(e, b['qe']) - max(s, b['qs'])
            if shared > 0 and (best is None or (shared, b['aligned']) > (best[0], best[1]['aligned'])):
                best = (shared, b)
        if best is None:
            continue
        b = best[1]
        mid = (max(s, b['qs']) + min(e, b['qe'])) / 2.0
        frac = (mid - b['qs']) / max(1, b['qe'] - b['qs'])
        placed[g] = (b['tc'], int(b['te'] - frac * (b['te'] - b['ts']) if b['rev'] else b['ts'] + frac * (b['te'] - b['ts'])))
    return placed


class Order:
    """ a genome as its contigs, each a list of genes, cut down to the genes wanted """

    def __init__(self, contigs, genes):
        self.contigs = [(c, [g for g in gs if g in genes]) for c, gs in contigs]
        self.contigs = [(c, gs) for c, gs in self.contigs if gs]
        self.where, self.adj = {}, set()
        for c, gs in self.contigs:
            for i, g in enumerate(gs):
                self.where[g] = (c, i, len(gs))
            self.adj.update(frozenset(p) for p in zip(gs, gs[1:]))

    def free(self, g):
        c, i, n = self.where[g]
        return i == 0 or i == n - 1


def compare(a, b):
    """ a, b: [(contig, [gene, ...])] -> counts of the adjacencies of each on their shared genes, by what the other
    makes of them, and the adjacencies themselves """
    genes = set(g for _, gs in a for g in gs) & set(g for _, gs in b for g in gs)
    A, B = Order(a, genes), Order(b, genes)
    out = collections.OrderedDict(genes=len(genes), contigs_a=len(A.contigs), contigs_b=len(B.contigs),
                                  adjacencies_a=len(A.adj), adjacencies_b=len(B.adj), shared=len(A.adj & B.adj))
    detail = {}
    for name, X, Y in (('a', A, B), ('b', B, A)):
        opened, contradicted = [], []
        for p in X.adj - Y.adj:
            g, h = sorted(p)
            (opened if Y.free(g) and Y.free(h) and Y.where[g][0] != Y.where[h][0] else contradicted).append((g, h))
        out['open_' + name], out['contradicted_' + name] = len(opened), len(contradicted)
        detail['open_' + name], detail['contradicted_' + name] = opened, contradicted
    return out, detail, A, B


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('agora'); p.add_argument('ancestor', metavar='AGORA_ANCESTOR=HAL_ANCESTOR'); p.add_argument('dir')
    p.add_argument('species', nargs='+', metavar='SPECIES=GENOME')
    p.add_argument('--also', nargs='*', default=[], metavar='SPECIES')
    p.add_argument('--big', type=int, default=10, help='a block or contig with this many genes is a chromosome, for the karyotype')
    p.add_argument('--dump', help='write the adjacencies the two ancestors disagree on to files with this prefix')
    p.add_argument('--json', help='write the counts here')
    a = p.parse_args()
    agora_name, hal_anc = a.ancestor.split('=', 1)
    ancestor = read_ancestor(os.path.join(a.agora, 'ancestralGenomes', agora_name + '.list.gz'))
    anc_genes = set(g for _, gs in ancestor for g in gs)

    def sizes(genome):
        with open(os.path.join(a.dir, genome + '.sizes')) as f:
            return dict((t[0], int(t[1])) for t in (line.rstrip('\n').split('\t') for line in f) if len(t) == 2)
    anc_sizes = sizes(hal_anc)

    orders, placed, via, coords, agree = collections.OrderedDict(), {}, {}, {}, collections.Counter()
    for spec in a.species:
        species, genome = spec.split('=', 1)
        genes, chroms = read_modern(os.path.join(a.agora, 'modernGenomes', species + '.list.gz'), set(sizes(genome)))
        orders[species] = chroms
        coords[species] = genes
        here = place({g: v for g, v in genes.items() if g in anc_genes},
                     read_psl(os.path.join(a.dir, '%s.%s.psl' % (genome, hal_anc))))
        for g, (c, x) in here.items():
            if g in placed:
                agree['same contig, within 1 Mb' if placed[g][0] == c and abs(placed[g][1] - x) < 1e6 else
                      'same contig' if placed[g][0] == c else 'another contig'] += 1
            else:
                placed[g], via[g] = (c, x), species
        print('%s: %d of its %d genes of %s are in a synteny block against %s' % (
            species, len(here), sum(g in anc_genes for g in genes), agora_name, hal_anc))
    if len(a.species) > 1:
        print('genes placed through more than one species, the later against the first: ' + (
            ', '.join('%s %d' % kv for kv in sorted(agree.items())) or 'none'))
    for species in a.also:
        genes, chroms = read_modern(os.path.join(a.agora, 'modernGenomes', species + '.list.gz'))
        orders[species] = chroms
        coords[species] = genes
    by_contig = collections.defaultdict(list)
    for g, (c, x) in placed.items():
        by_contig[c].append((x, g))
    hal_order = [(c, [g for _, g in sorted(gs)]) for c, gs in sorted(by_contig.items(), key=lambda x: -len(x[1]))]

    def symbol(g):
        for genes in coords.values():
            if g in genes and genes[g][3]:
                return genes[g][3]
        return g

    def leaf_place(g):
        for species, genes in coords.items():
            if g in genes:
                return '%s:%d' % genes[g][:2]
        return ''

    # the karyotype
    print()
    print("%s by AGORA: %d genes in %d blocks, %d of them with %d or more" % (
        agora_name, len(anc_genes), len(ancestor), sum(len(gs) >= a.big for _, gs in ancestor), a.big))
    print("%s in the HAL: %d contigs (%d of 1 Mb or more), %d of AGORA's genes placed on %d of them, %d with %d or more" % (
        hal_anc, len(anc_sizes), sum(n >= 1e6 for n in anc_sizes.values()), len(placed), len(hal_order),
        sum(len(gs) >= a.big for _, gs in hal_order), a.big))
    block_of = dict((g, b) for b, gs in ancestor for g in gs)
    print()
    print("AGORA's blocks, as the contigs of %s their genes are on (contig: genes; a contig named once holds no other block)" % hal_anc)
    contig_blocks = collections.defaultdict(collections.Counter)
    for g, (c, x) in placed.items():
        contig_blocks[c][block_of[g]] += 1
    spread = []
    for b, gs in ancestor:
        if len(gs) < a.big:
            continue
        on = collections.Counter(placed[g][0] for g in gs if g in placed)
        spread.append(len(on))
        cells = ['%s%s:%d' % (c, '*' if len(contig_blocks[c]) > 1 else '', n) for c, n in on.most_common(8)]
        print('  %-5s %4d genes on %3d contigs: %s%s' % (b, len(gs), len(on), '  '.join(cells), '  ...' if len(on) > 8 else ''))
    mixed = [(c, bs) for c, bs in contig_blocks.items() if len(bs) > 1]
    print("  contigs holding AGORA's blocks of %d or more genes: %d, for %d blocks" % (a.big, len(set(
        placed[g][0] for b, gs in ancestor if len(gs) >= a.big for g in gs if g in placed)), len(spread)))
    print("  contigs (*) with genes of more than one of AGORA's blocks: %d" % len(mixed))
    for c, bs in sorted(mixed, key=lambda x: -sum(x[1].values())):
        print('    %-18s %6.1f Mb  %s' % (c, anc_sizes.get(c, 0) / 1e6, '  '.join('%s:%d' % kv for kv in bs.most_common())))

    # the orders against each other
    everything = collections.OrderedDict([(agora_name + ' (AGORA)', ancestor), (hal_anc + ' (HAL)', hal_order)])
    everything.update(orders)
    names = list(everything)
    out = collections.OrderedDict(agora_genes=len(anc_genes), placed=len(placed), hal_contigs_with_genes=len(hal_order),
                                  blocks_spread=spread, mixed_contigs=len(mixed), pairs=collections.OrderedDict())
    print()
    print('adjacencies of the row that the column contradicts / leaves open, of those the row has on the genes they share')
    width = max(len(n) for n in names) + 2
    print(' ' * width + ''.join(n.rjust(max(22, len(n) + 2)) for n in names))
    results = {}
    for x in names:
        cells = []
        for y in names:
            if x == y:
                cells.append('-')
                continue
            r, detail, X, Y = results[(x, y)] = compare(everything[x], everything[y])
            out['pairs']['%s|%s' % (x, y)] = r
            cells.append('%d / %d of %d' % (r['contradicted_a'], r['open_a'], r['adjacencies_a']))
        print(x.ljust(width) + ''.join(c.rjust(max(22, len(n) + 2)) for c, n in zip(cells, names)))

    if a.dump:
        x, y = names[0], names[1]
        r, detail, X, Y = results[(x, y)]
        for key, one, other, what in (('a', X, Y, "AGORA's adjacencies"), ('b', Y, X, "the HAL ancestor's adjacencies")):
            with open('%s.%s.%s.tsv' % (a.dump, hal_anc, 'agora' if key == 'a' else 'hal'), 'w') as f:
                f.write('# %s that the other does not have\n' % what)
                f.write('#what\tgene1\tgene2\tsymbol1\tsymbol2\tin_species1\tin_species2\thas1\thas2\tother1\tother2\n')
                rows = [('contradicted', p) for p in detail['contradicted_' + key]] + [('open', p) for p in detail['open_' + key]]
                for kind, (g, h) in sorted(rows, key=lambda r: (one.where[r[1][0]][0] != one.where[r[1][1]][0], str(one.where[r[1][0]][:2]))):
                    f.write('\t'.join([kind, g, h, symbol(g), symbol(h), leaf_place(g), leaf_place(h)] + [
                        '%s:%d' % o.where[k][:2] for o in (one, other) for k in (g, h)]) + '\n')
    if a.json:
        with open(a.json, 'w') as f:
            json.dump(out, f, indent=1)


if __name__ == '__main__':
    main()
