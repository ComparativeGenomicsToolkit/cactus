#!/bin/bash
# leaf_accuracy.sh HAL TRUTH_MAF OUT_PREFIX
#
# Accuracy of the alignment of the leaves (not of the ancestors) against an evolver truth MAF, measured the way
# cactus's evolver test does (test/evolverTest.py, _check_maf_accuracy): cactus-hal2maf on the root with taffy norm,
# genome prefixes taken off the sequence names, then mafComparator against the truth both ways.  Prints precision (the
# share of the HAL's aligned pairs that the truth has) and recall (the share of the truth's that the HAL has), over
# all pairs and for each pair of leaves.
#
# Needs on PATH: cactus-hal2maf (the cactus virtualenv), halStats, taffy and mafComparator (build-tools/downloadMafTools
# builds the last two).  The truth MAFs are cactusTestData's evolver/{mammals,primates}/loci1/all.maf.
set -e
hal=$1; truth=$2; out=$3
rm -rf $out.js $out.maf
root=$(halStats --root $hal)
cactus-hal2maf $out.js $hal $out.maf --chunkSize 10000 --batchCount 2 --refGenome $root --outType norm --binariesMode local > $out.hal2maf.log 2>&1
python3 - $out.maf $(halStats --genomes $hal) <<'PY'
import sys, re
path, genomes = sys.argv[1], sys.argv[2:]
pat = re.compile(r'^s\t(%s)\.' % '|'.join(re.escape(g) for g in sorted(genomes, key=len, reverse=True)))
lines = [pat.sub('s\t', l) for l in open(path)]
open(path, 'w').writelines(lines)
PY
mafComparator --maf1 $out.maf --maf2 $truth --samples 100000000 --out $out.comp.xml > $out.mafcomp.log 2>&1
python3 - $out.comp.xml $truth <<'PY'
import sys, os, xml.etree.ElementTree as ET
root = ET.parse(sys.argv[1]).getroot()
truth = os.path.basename(sys.argv[2])
res = {}
for t in root.findall('homologyTests'):
    kind = 'precision' if os.path.basename(t.attrib['fileB']) == truth else 'recall'
    a = t.find('aggregateResults').find('all')
    res[kind] = (float(a.attrib['average']), int(a.attrib['totalTests']), {})
    for h in t.find('homologyPairTests').findall('homologyTest'):
        s = h.find('aggregateResults').find('all')
        res[kind][2][(h.attrib['sequenceA'], h.attrib['sequenceB'])] = (float(s.attrib['average']) if int(s.attrib['totalTests']) else float('nan'), int(s.attrib['totalTests']))
p, r = res['precision'], res['recall']
print('ALL\tprecision %.6f (%d pairs)\trecall %.6f (%d pairs)\tF1 %.6f' % (p[0], p[1], r[0], r[1], 2 * p[0] * r[0] / (p[0] + r[0])))
for k in sorted(set(p[2]) | set(r[2])):
    a, b = p[2].get(k, (float('nan'), 0)), r[2].get(k, (float('nan'), 0))
    print('%s\t%s\tprecision %.6f (%d)\trecall %.6f (%d)' % (k[0], k[1], a[0], a[1], b[0], b[1]))
PY
rm -rf $out.js
