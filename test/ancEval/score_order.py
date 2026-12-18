#!/usr/bin/env python3
"""
The median order's score (medianProblem_score) for a flower of the dump, as the order the reference phase made
(before the cuts) and as changed by an exchange of two intervals' tails: for whether an order the median did not
find scores better than the one it did.  The plain objective only: each genome scores its weight for each pair of
its own nodes next to each other in an interval (passing nodes it lacks) that a sequence of it goes straight
between; no near joins, chromosome ends, read-across, size scale or outgroup shares (as with none of the
CACTUS_MEDIAN_* / CACTUS_REFERENCE_SUPPORT_* switches set).

  score_order.py DUMP ANCESTOR FLOWER [--exchange A B [--insert T,T,...]] ...

--exchange A B: the tail after term A (of its interval) and the tail after term B change places; with --insert,
those terms (taken from wherever they are) go in after B, before A's old tail.  Repeat for more exchanges, applied in
turn.
"""
import argparse, collections, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import reference_joins as rj


def score(order, present, adj, weight, detail=False):
    total = 0.0
    per = collections.Counter()
    for g in weight:
        for interval in order:
            last = None
            for t in interval:
                if abs(t) in present[g]:
                    if last is not None and frozenset((-last, t)) in adj[g]:
                        total += weight[g]
                        per[g] += 1
                    last = t
    return (total, per) if detail else total


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('dump'); p.add_argument('ancestor'); p.add_argument('flower')
    p.add_argument('--exchange', nargs=2, type=int, action='append', default=[])
    p.add_argument('--insert', action='append', default=[])
    a = p.parse_args()
    for header, threads, before, after in rj.flowers(a.dump, a.ancestor):
        if header[1] != a.flower:
            continue
        present = collections.defaultdict(set)
        adj = collections.defaultdict(set)
        weight = {}
        for th in threads:
            g = th['event']
            weight[g] = th['weight']
            es = th['entries']
            for node, coord, sz, way in es:
                present[g].add(abs(node))
            for e1, e2 in zip(es, es[1:]):
                if e1[3] == 'L' and e2[3] == 'E':
                    adj[g].add(frozenset((e1[0], e2[0])))
        order = [list(i) for i in before]
        s0, per0 = score(order, present, adj, weight, True)
        print('the order as made: %.3f  (%s)' % (s0, ', '.join('%s %d' % (g, per0[g]) for g in sorted(per0))))
        print("each genome's adjacencies (stubs included) that the order has: %s" % ', '.join(
            '%s %d of %d (%.1f%%)' % (g, per0[g], n, 100.0 * per0[g] / n if n else 0) for g, n in sorted(
                (g, len(adj[g])) for g in weight)))
        for n, (ta, tb) in enumerate(a.exchange):
            inserts = [int(x) for x in a.insert[n].split(',')] if n < len(a.insert) and a.insert[n] else []
            if inserts:
                for interval in order:
                    interval[:] = [t for t in interval if abs(t) not in set(abs(x) for x in inserts)]
            def find(t):
                for i, interval in enumerate(order):
                    if t in interval:
                        return i, interval.index(t)
                sys.exit('term %d is not in the order (as that term)' % t)
            ia, pa = find(ta)
            ib, pb = find(tb)
            assert ia != ib, 'the two terms are in one interval'
            tail_a, tail_b = order[ia][pa + 1:], order[ib][pb + 1:]
            order[ia] = order[ia][:pa + 1] + tail_b
            order[ib] = order[ib][:pb + 1] + inserts + tail_a
        if a.exchange:
            s1, per1 = score(order, present, adj, weight, True)
            print('changed:          %.3f  (%s)' % (s1, ', '.join('%s %d' % (g, per1[g]) for g in sorted(per1))))
            print('gain: %+.3f; by genome: %s' % (s1 - s0, ', '.join('%s %+d (%+.3f)' % (g, per1[g] - per0[g], weight[g] * (per1[g] - per0[g]))
                                                                  for g in sorted(weight))))
        break


if __name__ == '__main__':
    main()
