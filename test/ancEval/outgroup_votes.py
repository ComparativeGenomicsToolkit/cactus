#!/usr/bin/env python3
"""
Does a reconstructed ancestor side with the outgroup and one child against the other child?  From the reference
phase's own view (the dump that reference_joins.py reads), for when the leaves are too far apart for synteny blocks
to say whose a change is.

  outgroup_votes.py DUMP ANCESTOR CHILD,CHILD [--min-size 10000] [--outgroup GENOME] [--markers common|outgroup]
                    [--locate GENOME] [--list OUT.tsv]

The three genomes are compared on markers: the chains that the outgroup and both children each pass exactly once,
of --min-size or more (in the genome where they are longest).  Every other chain is left out of every reading, so
that a small chain two of the genomes share somewhere else does not count as a change.  Take each pair of marker
ends that a sequence of the outgroup goes between (a join of the outgroup).  Each child, and the ancestor's order
(after the reference phase's cuts), then

  +   has the two ends next to each other too
  !   goes on to another marker from one of the ends, or from both
  e   stops at the ends it does not join (a sequence or an interval of the order ends there)
  -   lacks one of the chains (--markers outgroup only)

A join of the outgroup that one child has (+) and the other is against (!) is, by parsimony, the ancestor's: the
change is the other child's own.  The table counts those by which child has the join and by what the ancestor does
with it: + is right, ! is the ancestor against it, e is a contig of the ancestor ending there.  Of the ancestor's
!, 'the changed child's join' counts those where the ancestor has, at one of the two ends, the very join the
changed child has there.  An ancestor that leans to one child shows as more ! where that child is the one that
changed.

The other way round, a join between markers that both children have is the ancestor's whatever the outgroup does.
The last lines count those by what the ancestor does with them, apart for the ones the outgroup is against: an
ancestor that gives the outgroup too much say shows as ! there.

--markers outgroup: the markers are all the chains the outgroup has, of any size, and a join counts when the two
chains are of --min-size or more and nobody passes them more than once; a child can then lack a chain (-), and
nothing is looked for past --scan chains (1000, as far as the reference phase looks along its order).  This is how
the reference phase reads the outgroup, but a child is against a join as soon as it has any chain of the outgroup's
in between, however small.

Joins to a flower's stubs are left out.  --outgroup: the default is the outgroup with most sequences.
--list: the joins where one child is + and the other !, with --locate GENOME's coordinates of the two ends.
"""
import argparse, collections, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import reference_joins as rj


def passages(th, stubs):
    """ the chains a sequence passes, in turn: (end entered by or None, end left by or None, coordinate, size) """
    es = th['entries']
    lo = 1 if es and es[0][3] == 'L' and abs(es[0][0]) in stubs else 0
    hi = len(es) - 1 if es and es[-1][3] == 'E' and abs(es[-1][0]) in stubs else len(es)
    out, i = [], lo
    while i < hi:
        node, coord, size, way = es[i]
        if way == 'E' and i + 1 < hi and es[i + 1][3] == 'L' and es[i + 1][0] == -node:
            out.append((node, -node, coord + th['shift'], size))
            i += 2
        elif way == 'E':
            out.append((node, None, coord + th['shift'], size))
            i += 1
        else:
            out.append((None, node, coord + th['shift'], size))
            i += 1
    return out


class Reading:
    """ joins, read with only the chains of a given set """

    def __init__(self):
        self.adj = set()
        self.partners = collections.defaultdict(set)

    def add_run(self, run, has, scan):
        """ run: (end entered by, end left by) for each chain in turn """
        last, gap = None, 0
        for enter, leave in run:
            node = abs(enter if enter is not None else leave)
            if node not in has:
                gap += 1
                continue
            if last is not None and enter is not None and (scan is None or gap <= scan):
                self.adj.add(frozenset((last, enter)))
                self.partners[last].add(enter)
                self.partners[enter].add(last)
            last, gap = leave, 0

    def stance(self, u, v):
        if frozenset((u, v)) in self.adj:
            return '+'
        if (self.partners[u] - {v}) or (self.partners[v] - {u}):
            return '!'
        return 'e'


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('dump'); p.add_argument('ancestor'); p.add_argument('children')
    p.add_argument('--min-size', type=int, default=10000)
    p.add_argument('--outgroup')
    p.add_argument('--markers', choices=('common', 'outgroup'), default='common')
    p.add_argument('--locate', metavar='GENOME')
    p.add_argument('--list', metavar='TSV')
    p.add_argument('--scan', type=int, default=1000)
    a = p.parse_args()
    children = a.children.split(',')
    assert len(children) == 2
    outgroup = a.outgroup
    if outgroup is None:
        counts = collections.Counter()
        with open(a.dump) as f:
            cur = None
            for line in f:
                if line[0] == 'F':
                    cur = line.split('\t', 3)[2]
                elif line[0] == 'T' and cur == a.ancestor:
                    counts[line.split('\t', 2)[1]] += 1
        outs = [g for g, n in counts.most_common() if g not in children]
        if not outs:
            sys.exit('no outgroup of %s in %s' % (a.ancestor, a.dump))
        outgroup = outs[0]
    table = collections.Counter()
    follows = collections.Counter()
    shared = collections.Counter()
    repeats = joins = markers = 0
    rows = []
    for header, threads, before, after in rj.flowers(a.dump, a.ancestor):
        if not any(th['event'] == outgroup for th in threads):
            continue
        stubs = set(abs(n) for interval in before for n in (interval[0], interval[-1]))
        runs = collections.defaultdict(list)            # genome -> a list of passages for each of its sequences
        passes = collections.defaultdict(collections.Counter)
        size = collections.Counter()
        place = collections.defaultdict(dict)
        for th in threads:
            ps = passages(th, stubs)
            runs[th['event']].append(ps)
            for enter, leave, coord, sz in ps:
                node = abs(enter if enter is not None else leave)
                passes[th['event']][node] += 1
                size[node] = max(size[node], sz)
                for end in (enter, leave):
                    if end is not None:
                        place[th['event']].setdefault(end, '%s:%d' % (th['name'], coord))
        if a.markers == 'common':
            has = set(n for n in passes[outgroup] if n not in stubs and size[n] >= a.min_size
                      and all(passes[g][n] == 1 for g in children + [outgroup]))
            scan = None
            markers += len(has)
        else:
            has = set(passes[outgroup])
            scan = a.scan
        out = Reading()
        for ps in runs[outgroup]:
            out.add_run([(e, l) for e, l, c, s in ps], has, scan)
        if not out.adj:
            continue
        readings = {}
        for c in children:
            readings[c] = Reading()
            for ps in runs[c]:
                readings[c].add_run([(e, l) for e, l, c2, s in ps], has, scan)
        order = Reading()
        for interval in after:
            order.add_run([(t, -t) for t in interval], has, scan)
        if a.markers == 'common':
            for pair in readings[children[0]].adj & readings[children[1]].adj:
                if len(pair) == 2:
                    u, v = tuple(pair)
                    shared[(out.stance(u, v), order.stance(u, v))] += 1
        for pair in out.adj:
            u, v = sorted(pair, key=lambda e: (abs(e), e)) if len(pair) == 2 else (list(pair)[0], list(pair)[0])
            nu, nv = abs(u), abs(v)
            if nu in stubs or nv in stubs or nu == nv or min(size[nu], size[nv]) < a.min_size:
                continue
            if any(passes[g][n] > 1 for g in children + [outgroup] for n in (nu, nv)):
                repeats += 1
                continue
            joins += 1
            st = []
            for c in children:
                st.append('-' if not (passes[c][nu] and passes[c][nv]) else readings[c].stance(u, v))
            anc = order.stance(u, v)
            table[(st[0], st[1], anc)] += 1
            if anc == '!' and sorted(st) == ['!', '+']:
                changed = readings[children[st.index('!')]]
                if any((order.partners[e] & changed.partners[e]) - {u, v} for e in (u, v)):
                    follows[(st[0], st[1])] += 1
            if a.list and sorted(st) == ['!', '+']:
                where = '  '.join(place[a.locate].get(e, '.') for e in (u, v)) if a.locate else ''
                rows.append((min(size[nu], size[nv]), header[1], u, v, children[st.index('+')], anc, where))
    if a.markers == 'common':
        print('%s: %d markers (chains of %d or more that %s and both children each pass once), %d joins of %s between them' % (
            a.ancestor, markers, a.min_size, outgroup, joins, outgroup))
    else:
        print('%s, read as %s reads it: %d joins of %s between chains of %d or more (and %d more at chains passed more than once, left out)' % (
            a.ancestor, outgroup, joins, outgroup, a.min_size, repeats))
    print('children: %s' % ', '.join(children))
    print()
    print('%-34s %8s %8s %8s   %s' % ('the outgroup\'s join, and', 'anc +', 'anc !', 'anc e', '(+ has it, ! against it, e ends there, - lacks a chain)'))
    def line(label, keys):
        n = [sum(table[k + (s,)] for k in keys) for s in '+!e']
        print('%-34s %8d %8d %8d' % (label, n[0], n[1], n[2]))
    line('both children have it', [('+', '+')])
    line('%s has it, %s against' % (children[0][-9:], children[1][-9:]), [('+', '!')])
    line('%s has it, %s against' % (children[1][-9:], children[0][-9:]), [('!', '+')])
    line('both children against', [('!', '!')])
    seen = {('+', '+'), ('+', '!'), ('!', '+'), ('!', '!')}
    others = sorted(set(k[:2] for k in table) - seen)
    for k in others:
        line('children: %s %s' % k, [k])
    for i, c in enumerate(children):
        key = ('+', '!') if i == 0 else ('!', '+')
        right, wrong, ends = (table[key + (s,)] for s in '+!e')
        if right + wrong + ends:
            print("where %s is the child that changed: ancestor right %d, against %d (%.1f%%; the changed child's join in %d), contig end %d" % (
                children[1 - i], right, wrong, 100.0 * wrong / (right + wrong + ends), follows[key], ends))
    if a.markers == 'common':
        print()
        print('%-34s %8s %8s %8s' % ('a join of both children, and', 'anc +', 'anc !', 'anc e'))
        for o, label in (('+', 'the outgroup has it'), ('!', 'the outgroup against'), ('e', 'the outgroup ends there')):
            print('%-34s %8d %8d %8d' % (label, shared[(o, '+')], shared[(o, '!')], shared[(o, 'e')]))
    if a.list:
        with open(a.list, 'w') as f:
            f.write('#size\tflower\tend1\tend2\tchild_with_it\tancestor\twhere\n')
            for row in sorted(rows, key=lambda r: (-r[0], r[1], r[2], r[3])):
                f.write('\t'.join(str(c) for c in row) + '\n')


if __name__ == '__main__':
    main()
