#!/usr/bin/env python3
"""
What the ancestors of a HAL cost, with no truth to go by: for every branch of its tree, the
child cut into blocks collinear with its parent, and the breakpoints between them counted.

A rearrangement belongs to one branch, so over the whole tree the breakpoints should add up to
about as many as there are real rearrangements, and an ancestor whose order is neither child's
nor the outgroups' adds breakpoints to every branch it is on.  Of two reconstructions of the
same genomes the one with fewer is the more parsimonious (which does not make it right, but an
ancestor that needs more rearrangements than its descendants show between themselves is wrong).

Also, for each ancestor: how many contigs it is in, and how long they are.
"""
import argparse, collections, json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from anc_eval import Hal, synteny, classify, breakpoints, n50, dump_blocks, contig_names

KINDS = ('contig', 'dup', 'inv', 'move')


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('hal')
    parser.add_argument('--scales', default='5000,50000', help='smallest block sizes (aligned bases) to look for rearrangements at')
    parser.add_argument('--json', help='write the counts here')
    parser.add_argument('--dump', help='write the blocks of every branch to files with this prefix')
    args = parser.parse_args()
    scales = [int(s) for s in args.scales.split(',')]
    hal = Hal(args.hal)
    out = collections.OrderedDict(genomes=collections.OrderedDict(), branches=collections.OrderedDict())
    print('%-16s %8s %12s %12s' % ('genome', 'contigs', 'length', 'N50'))
    for g in hal.genomes:
        lengths = [n for _, n in hal.contigs[g]]
        out['genomes'][g] = dict(contigs=len(lengths), length=sum(lengths), n50=n50(lengths), ancestor=g in hal.children)
        print('%-16s %8d %12d %12d%s' % (g, len(lengths), sum(lengths), n50(lengths), '' if g in hal.children else '  (leaf)'))
    totals = {s: collections.Counter() for s in scales}
    print()
    print('%-34s' % 'breakpoints: branch (child > parent)' + ''.join('%28s' % ('>=%d: all (%s)' % (s, '/'.join(KINDS))) for s in scales))
    for child in hal.genomes:
        if child not in hal.parent:
            continue
        parent = hal.parent[child]
        pos, rev = hal.to_ancestor(child, parent)
        by_scale = synteny(pos, rev, hal.starts[child], hal.starts[parent], scales)
        row, cells = collections.OrderedDict(), []
        for s in scales:
            blocks = classify(by_scale[s], hal.length[parent])
            if args.dump:
                dump_blocks('%s.%s.%s.%d.tsv' % (args.dump, child, parent, s), blocks, contig_names(hal, child),
                            contig_names(hal, parent))
            bps = breakpoints(blocks)
            kinds = collections.Counter(bp[2] for bp in bps)
            row[s] = dict(all=len(bps), **{k: kinds[k] for k in KINDS})
            totals[s]['all'] += len(bps)
            for k in KINDS:
                totals[s][k] += kinds[k]
            cells.append('%d (%s)' % (len(bps), '/'.join(str(kinds[k]) for k in KINDS)))
        out['branches']['%s>%s' % (child, parent)] = row
        print('%-34s' % ('%s > %s' % (child, parent)) + ''.join('%28s' % c for c in cells))
    print('%-34s' % 'whole tree' + ''.join('%28s' % ('%d (%s)' % (totals[s]['all'], '/'.join(str(totals[s][k]) for k in KINDS))) for s in scales))
    out['total'] = {s: dict(totals[s]) for s in scales}
    if args.json:
        with open(args.json, 'w') as f:
            json.dump(out, f, indent=1)


if __name__ == '__main__':
    main()
