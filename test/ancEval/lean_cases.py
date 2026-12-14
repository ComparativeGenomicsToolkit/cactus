#!/usr/bin/env python3
"""
Why does the ancestor side with one child against the other child and the outgroup?  For the joins that
outgroup_votes.py counts (an outgroup's join between two markers that one child has and the other is against),
what each genome does there at the level of every chain, not just the markers: the median order scores a genome
for two chains only when a sequence of it goes from one to the other with no chain between (or, with
CACTUS_REFERENCE_SUPPORT_SKIP, by way of chains of no more than that many bases, at a fraction of the weight).

  lean_cases.py DUMP ANCESTOR CHILD,CHILD --outgroup GENOME [--min-size 10000] [--skip 1000] [--list OUT.tsv]

For each such join (u, v) and the join the changed child has instead (u, w or v, w: the one the ancestor took,
when it took one), each genome's sequences between the two marker ends are read chain by chain:

  direct   a sequence goes from the one end to the other with no chain between
  near     only by way of other chains of no more than --skip bases in all
  far      only by way of more than that
  no       no sequence of the genome goes between the two ends (it has neither marker join)

The cases are counted by which child changed and whether the ancestor was right, with how each genome reads the
join of the two that agree (u, v) and the changed child's join (u, w).  Then, over every marker join of each
genome, how often the genome has it directly: the difference between a reconstructed genome and a real one.
"""
import argparse, collections, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import reference_joins as rj
import outgroup_votes as ov


def chain_paths(runs, has):
    """ marker join (frozenset of two ends) -> (least chains between, least bases between) over the genome's sequences """
    best = {}
    for ps in runs:
        last = None
        between, bases = 0, 0
        for enter, leave, coord, size in ps:
            node = abs(enter if enter is not None else leave)
            if node in has:
                if last is not None and enter is not None:
                    key = frozenset((last, enter))
                    old = best.get(key)
                    if old is None or (between, bases) < old:
                        best[key] = (between, bases)
                last = leave
                between, bases = 0, 0
            elif last is not None:
                if enter is None or leave is None:      # the sequence breaks off inside the chain
                    last = None
                    continue
                between += 1
                bases += size
    return best


def kind(path, skip):
    if path is None:
        return 'no'
    between, bases = path
    if between == 0:
        return 'direct'
    return 'near' if bases <= skip else 'far'


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('dump'); p.add_argument('ancestor'); p.add_argument('children')
    p.add_argument('--outgroup', required=True)
    p.add_argument('--min-size', type=int, default=10000)
    p.add_argument('--skip', type=int, default=1000)
    p.add_argument('--list', metavar='TSV')
    a = p.parse_args()
    children = a.children.split(',')
    genomes = children + [a.outgroup]
    cases = collections.Counter()           # (changed child, ancestor stance, genome, which join, kind)
    ncases = collections.Counter()          # (changed child, ancestor stance)
    order_between = collections.defaultdict(list)   # (changed child, ancestor stance) -> chains the order has between u and v
    overall = collections.Counter()         # (genome, kind) over every marker join of the genome
    rows = []
    for header, threads, before, after in rj.flowers(a.dump, a.ancestor):
        if not any(th['event'] == a.outgroup for th in threads):
            continue
        stubs = set(abs(n) for interval in before for n in (interval[0], interval[-1]))
        runs = collections.defaultdict(list)
        passes = collections.defaultdict(collections.Counter)
        size = collections.Counter()
        for th in threads:
            ps = ov.passages(th, stubs)
            runs[th['event']].append(ps)
            for enter, leave, coord, sz in ps:
                node = abs(enter if enter is not None else leave)
                passes[th['event']][node] += 1
                size[node] = max(size[node], sz)
        has = set(n for n in passes[a.outgroup] if n not in stubs and size[n] >= a.min_size
                  and all(passes[g][n] == 1 for g in genomes))
        if not has:
            continue
        readings, paths = {}, {}
        for g in genomes:
            readings[g] = ov.Reading()
            for ps in runs[g]:
                readings[g].add_run([(e, l) for e, l, c, s in ps], has, None)
            paths[g] = chain_paths(runs[g], has)
            for key in readings[g].adj:
                overall[(g, kind(paths[g].get(key), a.skip))] += 1
        order = ov.Reading()
        for interval in after:
            order.add_run([(t, -t) for t in interval], has, None)
        # the order before the cuts, every chain: where each node end is
        where = {}
        for i, interval in enumerate(before):
            for j, t in enumerate(interval):
                where[t] = (i, j, 'enter')
                where[-t] = (i, j, 'leave')
        for pair in readings[a.outgroup].adj:
            if len(pair) != 2:
                continue
            u, v = sorted(pair, key=lambda e: (abs(e), e))
            if abs(u) in stubs or abs(v) in stubs or abs(u) == abs(v):
                continue
            st = [readings[c].stance(u, v) for c in children]
            if sorted(st) != ['!', '+']:
                continue
            changed = children[st.index('!')]
            anc = order.stance(u, v)
            key = (changed, anc)
            ncases[key] += 1
            # the changed child's join instead: at whichever of the two ends the ancestor took it, else at u
            w_end, w = None, None
            for e in (u, v):
                took = (order.partners[e] & readings[changed].partners[e]) - {u, v}
                if took:
                    w_end, w = e, sorted(took, key=abs)[0]
                    break
            if w is None:
                for e in (u, v):
                    other = readings[changed].partners[e] - {u, v}
                    if other:
                        w_end, w = e, sorted(other, key=abs)[0]
                        break
            for g in genomes:
                cases[key + (g, 'agreed', kind(paths[g].get(frozenset((u, v))), a.skip))] += 1
                if w is not None:
                    cases[key + (g, 'changed', kind(paths[g].get(frozenset((w_end, w))), a.skip))] += 1
            # what the order (before the cuts) has between u and v, if they are in one interval
            pu, pv = where.get(u), where.get(v)
            if pu and pv and pu[0] == pv[0]:
                order_between[key].append(abs(pu[1] - pv[1]) - 1)
            else:
                order_between[key].append(None)
            if a.list:
                rows.append([header[1], u, v, size[abs(u)], size[abs(v)], changed, anc, w_end if w_end is not None else '',
                             w if w is not None else '', size[abs(w)] if w is not None else ''] +
                            ['%s:%s' % (kind(paths[g].get(frozenset((u, v))), a.skip), paths[g].get(frozenset((u, v)), '')) for g in genomes] +
                            ['%s:%s' % (kind(paths[g].get(frozenset((w_end, w))), a.skip), paths[g].get(frozenset((w_end, w)), '')) if w is not None else '' for g in genomes])
    print('%s, markers of %d or more that %s pass once; near: by way of chains of %d bases or fewer in all' % (
        a.ancestor, a.min_size, ', '.join(genomes), a.skip))
    print()
    kinds = ('direct', 'near', 'far', 'no')
    for changed in children:
        for anc, label in (('+', 'ancestor right'), ('!', 'ancestor against'), ('e', 'contig end')):
            key = (changed, anc)
            if not ncases[key]:
                continue
            print('%s changed, %s: %d' % (changed, label, ncases[key]))
            for which, what in (('agreed', 'the join of the two that agree (u, v)'), ('changed', "the changed child's join (u, w)")):
                print('  %s' % what)
                for g in genomes:
                    n = [cases[key + (g, which, k)] for k in kinds]
                    print('    %-18s %s' % (g, '  '.join('%s %4d' % (k, x) for k, x in zip(kinds, n))))
            ob = order_between[key]
            same = [x for x in ob if x is not None]
            if same:
                print('  the order before the cuts, between u and v: %d apart in other intervals; in one interval %d, '
                      'of them with nothing between %d, 1-5 chains %d, more %d' % (
                          len(ob) - len(same), len(same), sum(1 for x in same if x == 0), sum(1 for x in same if 1 <= x <= 5),
                          sum(1 for x in same if x > 5)))
            print()
    print('every marker join of each genome, read chain by chain:')
    for g in genomes:
        n = [overall[(g, k)] for k in kinds[:3]]
        t = sum(n)
        print('  %-18s %6d joins: %s' % (g, t, '  '.join('%s %5.1f%%' % (k, 100.0 * x / t if t else 0) for k, x in zip(kinds, n))))
    if a.list:
        with open(a.list, 'w') as f:
            f.write('\t'.join(['#flower', 'u', 'v', 'size_u', 'size_v', 'changed', 'ancestor', 'w_end', 'w', 'size_w'] +
                              ['uv_' + g for g in genomes] + ['w_' + g for g in genomes]) + '\n')
            for r in rows:
                f.write('\t'.join(str(c) for c in r) + '\n')


if __name__ == '__main__':
    main()
