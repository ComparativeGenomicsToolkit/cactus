#!/usr/bin/env python3
"""
Whose chromosomes are the reference intervals of an ancestor's top flower?  Each interval runs between two attached
stubs, which caf made at the ends of the sequences it took for chromosomes (caf.proportionOfUnalignedBasesForNewChromosome,
caf.minLengthForChromosome); the matching pairs them, mostly a sequence's two ends together.

  interval_owners.py DUMP ANCESTOR [--cases LEAN.tsv]

Prints, for each genome, how many stubs and intervals are its sequences' and how much of the order is in those
intervals.  With --cases (lean_cases.py --list), for the joins there: which genome's interval each of u and v is in,
by whether the ancestor was right.
"""
import argparse, collections, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import reference_joins as rj


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('dump'); p.add_argument('ancestor')
    p.add_argument('--cases')
    a = p.parse_args()
    for header, threads, before, after in rj.flowers(a.dump, a.ancestor):
        if header[1] != '0' and 'top=1' not in header:
            continue
        stubs = set(abs(n) for interval in before for n in (interval[0], interval[-1]))
        owner = {}
        length = {}
        size = collections.Counter()
        for th in threads:
            es = th['entries']
            for node, coord, sz, way in es:
                size[abs(node)] = max(size[abs(node)], sz)
            for entry, stub in ((es[0], th['stubs'][0]), (es[-1], th['stubs'][1])):
                if abs(entry[0]) in stubs and stub[1] == 'A':
                    owner.setdefault(abs(entry[0]), set()).add((th['event'], th['name'], th['seqlen']))
        per = collections.defaultdict(lambda: [0, 0, 0, 0])   # genome -> stubs, intervals with both stubs its own, nodes, bases
        where = {}
        kinds = collections.Counter()
        for i, interval in enumerate(before):
            o1 = owner.get(abs(interval[0]), set())
            o2 = owner.get(abs(interval[-1]), set())
            g1 = sorted(set(e for e, n, l in o1)) or ['?']
            g2 = sorted(set(e for e, n, l in o2)) or ['?']
            same_seq = bool(set((e, n) for e, n, l in o1) & set((e, n) for e, n, l in o2))
            key = g1[0] if g1 == g2 else '%s/%s' % (g1[0], g2[0])
            kinds[(key, same_seq)] += 1
            per[key][1] += 1
            per[key][2] += len(interval) - 2
            per[key][3] += sum(size[abs(t)] for t in interval[1:-1])
            for t in interval:
                where[t] = (i, key)
                where[-t] = (i, key)
        for s, o in owner.items():
            for e in set(e for e, n, l in o):
                per[e][0] += 1
        print('%s top flower: %d nodes in %d intervals (before the cuts), %d after' % (
            a.ancestor, sum(len(i) for i in before), len(before), len(after)))
        print('%-36s %8s %8s %10s %12s' % ('interval between stubs of', 'stubs', 'intervals', 'nodes', 'Mb of chains'))
        for g in sorted(per, key=lambda g: -per[g][3]):
            print('%-36s %8d %8d %10d %12.1f' % (g, per[g][0], per[g][1], per[g][2], per[g][3] / 1e6))
        print('intervals whose two stubs are the two ends of one sequence: %d of %d' % (
            sum(n for (k, s), n in kinds.items() if s), len(before)))
        if a.cases:
            table = collections.Counter()
            with open(a.cases) as f:
                for line in f:
                    if line.startswith('#'):
                        continue
                    t = line.rstrip('\n').split('\t')
                    if t[0] != header[1]:
                        continue
                    u, v, changed, anc = int(t[1]), int(t[2]), t[5], t[6]
                    wu, wv = where.get(u), where.get(v)
                    if wu is None or wv is None:
                        continue
                    if wu[0] == wv[0]:
                        table[(changed, anc, 'one interval: ' + wu[1])] += 1
                    else:
                        table[(changed, anc, 'apart: ' + ' + '.join(sorted((wu[1], wv[1]))))] += 1
            print()
            print('the joins of lean_cases.py, by the intervals u and v are in (whose stubs):')
            for k in sorted(table):
                print('  %-18s %-2s %5d  %s' % (k[0], k[1], table[k], k[2]))
        break


if __name__ == '__main__':
    main()
