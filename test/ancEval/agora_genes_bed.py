#!/usr/bin/env python3
"""
AGORA's genes of a living species as a BED of a HAL genome's sequences, for halLiftover (see agora_cost.py):

  agora_genes_bed.py AGORA_DIR/modernGenomes/<species>.list.gz GENOME.sizes > GENOME.genes.bed

GENOME.sizes is halStats --chromSizes GENOME <hal>.  Of the list's three columns of chromosome names (chromosome,
chromosome.genbank, chromosome.refseq), the one that names most of the genome's sequences is used.  Genes that are
on the list more than once are left out.
"""
import collections, gzip, sys

if len(sys.argv) != 3:
    sys.exit(__doc__)
rows = []
with gzip.open(sys.argv[1], 'rt') as f:
    header = f.readline().rstrip('\n').split('\t')
    for line in f:
        rows.append(dict(zip(header, line.rstrip('\n').split('\t'))))
contigs = set(line.split('\t')[0] for line in open(sys.argv[2]))
column = max(('chromosome.refseq', 'chromosome.genbank', 'chromosome'), key=lambda c: sum(r.get(c) in contigs for r in rows))
count = collections.Counter(r['ancestral_gene_name'] for r in rows)
n = 0
for r in rows:
    if count[r['ancestral_gene_name']] == 1 and r[column] in contigs:
        print('%s\t%d\t%d\t%s\t0\t%s' % (r[column], int(float(r['start'])), int(float(r['end'])), r['ancestral_gene_name'],
                                         r['strand'] if r['strand'] in '+-' else '+'))
        n += 1
print('%d of %d genes on the genome (by %s)' % (n, len(rows), column), file=sys.stderr)
