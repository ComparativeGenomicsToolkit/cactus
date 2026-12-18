#!/usr/bin/env python3
"""
One join of lean_cases.py, chain by chain: each genome's sequences from the marker end u on to the next marker, and
from v back, and the ancestor's order (before the cuts) around u, v and w, with who has each step of it.

  show_case.py DUMP ANCESTOR FLOWER U V [W] [--min-size 10000] [--context 6] [--genomes A,B,C]

A step of the order is a pair of node ends next to each other; the genomes listed after it are those with a sequence
that goes straight from the one to the other (the median scores the order for exactly these, by weight).  A node is
written as its signed number, its size, and M if it is a marker (a chain of --min-size or more that the genomes of
--genomes each pass once).
"""
import argparse, collections, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import reference_joins as rj
import outgroup_votes as ov


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('dump'); p.add_argument('ancestor'); p.add_argument('flower')
    p.add_argument('u', type=int); p.add_argument('v', type=int); p.add_argument('w', type=int, nargs='?')
    p.add_argument('--min-size', type=int, default=10000)
    p.add_argument('--context', type=int, default=6)
    p.add_argument('--genomes', help='the genomes markers are passed once by (default all)')
    a = p.parse_args()
    for header, threads, before, after in rj.flowers(a.dump, a.ancestor):
        if header[1] != a.flower:
            continue
        stubs = set(abs(n) for interval in before for n in (interval[0], interval[-1]))
        size = collections.Counter()
        passes = collections.defaultdict(collections.Counter)
        adj = collections.defaultdict(set)      # frozenset of two ends -> genomes
        weight = {}
        runs = collections.defaultdict(list)
        for th in threads:
            es = th['entries']
            weight[th['event']] = th['weight']
            for node, coord, sz, way in es:
                size[abs(node)] = max(size[abs(node)], sz)
            for e1, e2 in zip(es, es[1:]):
                if e1[3] == 'L' and e2[3] == 'E':
                    adj[frozenset((e1[0], e2[0]))].add(th['event'])
            ps = ov.passages(th, stubs)
            runs[th['event']].append((th['name'], ps))
            for enter, leave, coord, sz in ps:
                passes[th['event']][abs(enter if enter is not None else leave)] += 1
        genomes = a.genomes.split(',') if a.genomes else sorted(weight)
        marker = set(n for n in size if n not in stubs and size[n] >= a.min_size and all(passes[g][n] == 1 for g in genomes))
        def name(t):
            n = abs(t)
            return '%+d(%s%s%s)' % (t, 'stub' if n in stubs else '%.1fk' % (size[n] / 1000.0), ' M' if n in marker else '',
                                    '' if n in stubs else '')
        print('weights: %s' % ', '.join('%s %.3f' % (g, weight[g]) for g in sorted(weight)))
        print()
        # each genome's path from each end of interest to the next marker
        for end, label in ((a.u, 'u'), (a.v, 'v')) + (((a.w, 'w'),) if a.w is not None else ()):
            print('from %s = %s, on to the next marker:' % (label, name(end)))
            for g in sorted(runs):
                for seq, ps in runs[g]:
                    for i, (enter, leave, coord, sz) in enumerate(ps):
                        # the genome passes the end's chain: go on the way out of the end
                        if leave == end or enter == end:
                            step = 1 if leave == end else -1
                            path = []
                            j = i + step
                            while 0 <= j < len(ps) and len(path) < 40:
                                e2, l2, c2, s2 = ps[j]
                                t = e2 if step == 1 else l2
                                if t is None:
                                    path.append('(breaks)')
                                    break
                                path.append(name(t))
                                if abs(t) in marker:
                                    break
                                j += step
                            print('  %-18s %s:%d  %s' % (g, seq, coord, ' '.join(path) if path else '(sequence ends)'))
            print()
        # the order around each
        where = {}
        for i, interval in enumerate(before):
            for j, t in enumerate(interval):
                where[t] = (i, j)
                where[-t] = (i, j)
        for end, label in ((a.u, 'u'), (a.v, 'v')) + (((a.w, 'w'),) if a.w is not None else ()):
            if end not in where:
                print('%s: not in the order' % label)
                continue
            i, j = where[end]
            interval = before[i]
            lo, hi = max(0, j - a.context), min(len(interval), j + a.context + 1)
            print('the order around %s (interval %d of %d, %d terms; terms %d-%d):' % (label, i, len(before), len(interval), lo, hi - 1))
            for k in range(lo, hi):
                t = interval[k]
                mark = ' <-- %s' % label if k == j else ''
                print('    %s%s' % (name(t), mark))
                if k + 1 < hi:
                    who = adj.get(frozenset((-t, interval[k + 1])), set())
                    print('        %s' % (', '.join('%s' % g for g in sorted(who)) or '-'))
            print()
        break


if __name__ == '__main__':
    main()
