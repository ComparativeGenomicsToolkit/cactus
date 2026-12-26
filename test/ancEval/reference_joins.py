#!/usr/bin/env python3
"""
What each genome makes of each join in a reconstructed ancestor, from the reference phase's own view of them.

  CACTUS_REFERENCE_DUMP=FILE cactus-align ...          (a debugging dump of cactus_consolidated's reference phase)
  reference_joins.py FILE ANCESTOR CHILD,CHILD [--min-size 100000] [--locate GENOME] [--list OUT.tsv]

The dump has, for every flower, each sequence as the chain ends ("nodes") it passes, and the order the reference phase
put the chains in, before and after it broke the joins it found unsupported.  A join is two chain ends next to each
other in that order.  For each join and each genome, the genome either

  D   joins the two ends itself, directly
  -   lacks one of the chains (or passes only part of it): it has no say
  x   has both, and goes on to another chain from one of the ends, or from both
  otherwise it has both and a sequence of it stops at one of the ends:
  T   the sequence itself ends there, at an end the graph holds as a chromosome's (an attached stub)
  t   the sequence itself ends there, and the graph does not hold the end as a chromosome's (a free stub): a contig
      end, or the end of a chromosome like another that the graph already holds one of
  s   the sequence leaves the flower there, for the chain the flower is nested in
  e   the sequence stops there some other way (a piece of an outgroup that was cut there)

The two children of the ancestor are its ingroups, CHILD,CHILD; every other genome is an outgroup.  The table counts
joins by who has them (D), and, for those only one child has, by what the other child and the outgroups do there.
A join that one child has, where the other child's sequences end (T, t), is where a fusion in the one child, or a
fission in the other, would be: the ancestor takes the join for want of anything against it.

What became of a join.  The ends of a join lie in a group of the flower, and what is between them (unaligned sequence,
smaller alignments) is a flower nested in the group, with an order of its own between the two ends.  A join is

  held    in the ancestor: the flower kept it, and so did every flower nested in it
  below   kept by the flower, and broken in one nested in it
  here    broken by the flower itself

Near joins.  A join that no genome has directly may still be one a sequence goes across, passing other chains on
the way that the order has put elsewhere (a small repeated chain can only be in one place): the least such, in
bases of the chains passed, is given with --list (column "near"), and the joins that did not hold are counted by it.

Across (--across).  The order is scored for a genome with the chains the genome lacks left out, so a genome without
one of a join's chains (-) can still have a say there: the nearest chains it does have, either side of the join in the
order (no more than --across-scan chains off, as far as the reference phase itself looks), are ones it

  +   joins itself, directly, by the ends that face each other: the order is as the genome is, there
  ~   goes between by way of other chains of under --across-skip bases in all (a near join)
  !   has apart: the order joins what the genome does not
  -   or it has no chain on one of the sides, before the interval ends: it has no say

At a long distance an outgroup has few of the chains, and this is most of what it has to say.

Ends against joins (a rule being tried, not one cactus has).  For a join, the weight of the genomes that have it (D)
is set against the weight of those with a sequence of --end-min-length or more that itself ends there (T, t), the
weights being the reference phase's own, by distance from the ancestor: a join is "outvoted" when --end-min-genomes
or more genomes end there and outweigh those that have it.

Ends inside chains.  A chain is one node: the order has no join inside it to break.  But a sequence can end inside
one that other sequences pass right through (its end is then in one of the chain's links), and where sequences of
--end-min-genomes or more genomes do, each --end-min-length or more, the ancestor has the chain whole across what
may be a chromosome end.  These are counted, and listed with --list (fate "inside").

--min-size: only joins between chains both this long (in the genome where they are longest).
--locate GENOME: say where each listed join is in this genome's coordinates.
"""
import argparse, collections, sys


def parse_thread(t):
    event, weight, name, start, length = t[1], float(t[2]), t[3], int(t[4]), int(t[5])
    stubs = []
    for s in (t[6], t[7]):
        coord, kind = s.rsplit(':', 1)
        stubs.append((int(coord), kind))
    entries = []
    for e in t[8].split():
        node, coord, size, way = e.split(':')
        entries.append((int(node), int(coord), int(size), way))
    # a piece of an outgroup is named name|length of the whole|offset of the piece
    whole, offset, full = name, 0, None
    parts = name.rsplit('|', 2)
    if len(parts) == 3 and parts[1].isdigit() and parts[2].isdigit():
        whole, full, offset = parts[0], int(parts[1]), int(parts[2])
    real5 = stubs[0][0] <= start - 1 and (full is None or offset == 0)
    real3 = stubs[1][0] >= start + length and (full is None or offset + length >= full)
    return dict(event=event, weight=weight, name=whole, shift=offset - start, entries=entries, stubs=stubs, real=(real5, real3),
                seqlen=full if full is not None else length)


def flowers(path, ancestor):
    """ yields (header fields, threads, order before, order after) for each flower of the ancestor """
    with open(path) as f:
        cur = None
        for line in f:
            t = line.rstrip('\n').split('\t')
            if t[0] == 'F':
                if cur is not None and cur[0][2] == ancestor:
                    yield cur[0], cur[1], cur[2], cur[3]
                cur = [t, [], [], [], False]
            elif t[0] == 'T':
                if cur[0][2] == ancestor:
                    cur[1].append(parse_thread(t))
            elif t[0] == 'B':
                cur[4] = True
            elif t[0] == 'R':
                cur[3 if cur[4] else 2].append([int(x) for x in t[1].split()])
        if cur is not None and cur[0][2] == ancestor:
            yield cur[0], cur[1], cur[2], cur[3]


NEAR_NODES = 50   # the most chains to look past for a sequence that goes from one node end on to another


def joins_of(order):
    return [(-a, b) for interval in order for a, b in zip(interval, interval[1:])]


class Genome:
    """ what one genome's sequences do at each node end of a flower """

    def __init__(self):
        self.adj = set()
        self.partners = collections.defaultdict(set)    # node end -> the chain ends it is joined to
        self.stops = collections.defaultdict(set)       # node end -> T, t, s or e for each sequence that stops there
        self.ends = collections.Counter()               # node end -> the longest sequence that itself ends there (T, t)
        self.near = {}                                  # two node ends -> the least of other chains a sequence passes between them
        self.weight = 0.0
        self.seen = set()                               # node ends passed
        self.size = collections.Counter()               # chain -> the most of it a sequence passes
        self.place = {}                                 # node end -> (sequence, coordinate)

    def add(self, th, stubs):
        es = th['entries']
        self.weight = th['weight']
        # an attached stub is a node, the first or last a sequence passes: the stub alone, when the sequence enters
        # or leaves the flower by it, or the stub and the chain it is the end of (which other sequences pass too)
        first_is_stub = es[0][3] == 'L' and abs(es[0][0]) in stubs
        last_is_stub = es[-1][3] == 'E' and abs(es[-1][0]) in stubs
        for i, (node, coord, size, way) in enumerate(es):
            if (i == 0 and first_is_stub) or (i == len(es) - 1 and last_is_stub):
                continue
            self.seen.add(node)
            self.place.setdefault(node, (th['name'], coord + th['shift']))
            self.size[abs(node)] = max(self.size[abs(node)], size)
            if way == 'L':
                if i + 1 == len(es):
                    self.stop(node, 't' if th['real'][1] else 'e', th)
                elif i + 1 == len(es) - 1 and last_is_stub:
                    self.stop(node, 'T' if th['real'][1] else 's', th)
                elif es[i + 1][3] == 'E':
                    other = es[i + 1][0]
                    self.adj.add(frozenset((node, other)))
                    self.partners[node].add(other)
                    self.partners[other].add(node)
                    # and the node ends further on, by how much of other chains lies between
                    skipped = 0
                    for j in range(i + 3, min(len(es), i + 2 * NEAR_NODES + 2), 2):
                        if es[j][3] != 'E' or (j == len(es) - 1 and last_is_stub):
                            break
                        skipped += es[j - 2][2]
                        key = frozenset((node, es[j][0]))
                        if key not in self.near or skipped < self.near[key]:
                            self.near[key] = skipped
            elif i == 0:
                self.stop(node, 't' if th['real'][0] else 'e', th)
            elif i == 1 and first_is_stub:
                self.stop(node, 'T' if th['real'][0] else 's', th)

    def stop(self, node, kind, th):
        self.stops[node].add(kind)
        if kind in 'Tt':
            self.ends[node] = max(self.ends[node], th['seqlen'])

    def stance(self, a, b):
        if frozenset((a, b)) in self.adj:
            return 'D'
        if a not in self.seen or b not in self.seen:
            return '-'
        if (self.partners[a] - {b}) or (self.partners[b] - {a}):
            return 'x'
        stops = self.stops[a] | self.stops[b]
        for kind in 'Ttse':
            if kind in stops:
                return kind
        return 'x'


    def has(self, node):
        return abs(node) in self.size

    def across(self, interval, i, scan, skip):
        """ what the genome makes of the join after term i of the interval, read with the chains it lacks left out """
        p = q = None
        for j in range(i, max(-1, i - scan), -1):
            if self.has(interval[j]):
                p = interval[j]
                break
        for j in range(i + 1, min(len(interval), i + 1 + scan)):
            if self.has(interval[j]):
                q = interval[j]
                break
        if p is None or q is None:
            return '-'
        key = frozenset((-p, q))
        if key in self.adj:
            return '+'
        if key in self.near and self.near[key] <= skip:
            return '~'
        return '!'


class Nesting:
    """
    Which flower is nested at each node end, and whether a join holds all the way down.

    An end of a flower is, in the flower nested in its group, a stub that the sequences through it enter or leave by,
    at the same coordinates: so an end is known in both by the sequence, coordinate and direction of any sequence
    through it (the least of them is taken).  A stub node of a flower is thus known twice over: as the stub, by the
    coordinates the sequences start or end with (which is how the flower it is nested in knows it), and as a node end,
    by the coordinates they pass it at (which is how the flowers nested in it do); the two differ when the stub is
    the end of a chain, the node then being stub and chain.  The flowers an end is a stub of are nested one in
    another, the larger outside.
    """

    def __init__(self):
        self.flowers = {}                               # flower -> (bases, before, after, node end or stub -> key, stubs)
        self.stub_of = collections.defaultdict(list)    # key -> [(bases, flower, stub node)], larger flowers first
        self.memo = {}

    @staticmethod
    def end_id(node, stubs):
        return abs(node) if abs(node) in stubs else node

    def add(self, header, threads, before, after):
        fid, bases = header[1], int(header[5].split('=')[1])
        stubs = set(abs(n) for interval in before for n in (interval[0], interval[-1]))
        keys, up = {}, {}
        for th in threads:
            es = th['entries']
            for node, coord, size, way in es:
                e = self.end_id(node, stubs)
                k = hash((th['event'], th['name'], coord + th['shift'], way))
                if e not in keys or k < keys[e]:
                    keys[e] = k
            for entry, stub, way in ((es[0], th['stubs'][0], 'L'), (es[-1], th['stubs'][1], 'E')):
                if abs(entry[0]) in stubs and entry[3] == way and stub[1] == 'A':
                    k = hash((th['event'], th['name'], stub[0] + th['shift'], way))
                    if abs(entry[0]) not in up or k < up[abs(entry[0])]:
                        up[abs(entry[0])] = k
        self.flowers[fid] = (bases, before, after, keys, stubs)
        for s, k in up.items():
            self.stub_of[k].append((bases, fid, s))

    def finish(self):
        for l in self.stub_of.values():
            l.sort(key=lambda x: -x[0])

    def nested_at(self, fid, end):
        """ the flower nested at this end of the flower, and the end as a stub of it, or None """
        bases, before, after, keys, stubs = self.flowers[fid]
        k = keys.get(end)
        if k is None:
            return None
        l = self.stub_of.get(k, [])
        for i, (b, f, s) in enumerate(l):
            if f == fid:
                return l[i + 1][1:] if i + 1 < len(l) else None
        return l[0][1:] if l and l[0][0] < bases else None

    def interval_held(self, fid, index):
        key = (fid, index)
        if key not in self.memo:
            bases, before, after, keys, stubs = self.flowers[fid]
            interval = before[index]
            held = any(j[0] == interval[0] and j[-1] == interval[-1] for j in after)
            if held:
                for a, b in zip(interval, interval[1:]):
                    if not self.join_held_below(fid, -a, b):
                        held = False
                        break
            self.memo[key] = held
        return self.memo[key]

    def join_held_below(self, fid, x, y):
        stubs = self.flowers[fid][4]
        for end in (x, y):
            nested = self.nested_at(fid, self.end_id(end, stubs))
            if nested is None:
                continue
            nfid, stub = nested
            before = self.flowers[nfid][1]
            for index, interval in enumerate(before):
                if abs(interval[0]) == stub or abs(interval[-1]) == stub:
                    if not self.interval_held(nfid, index):
                        return False
        return True


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('dump'); p.add_argument('ancestor'); p.add_argument('children')
    p.add_argument('--min-size', type=int, default=0)
    p.add_argument('--locate', metavar='GENOME')
    p.add_argument('--list', metavar='TSV', help='write the joins that are not both children\'s, and those that did not hold, here')
    p.add_argument('--end-min-length', type=int, default=1000000)
    p.add_argument('--end-min-genomes', type=int, default=2)
    p.add_argument('--across', action='store_true', help='say what a genome without one of a join\'s chains makes of it (+ ~ ! -)')
    p.add_argument('--across-scan', type=int, default=1000)
    p.add_argument('--across-skip', type=int, default=1000)
    a = p.parse_args()
    sys.setrecursionlimit(100000)
    children = a.children.split(',')
    assert len(children) == 2
    nesting = Nesting()
    rows, insides, nflowers, events = [], [], 0, collections.Counter()
    for header, threads, before, after in flowers(a.dump, a.ancestor):
        nflowers += 1
        nesting.add(header, threads, before, after)
        stubs = set(abs(n) for interval in before for n in (interval[0], interval[-1]))
        genomes = collections.defaultdict(Genome)
        for th in threads:
            genomes[th['event']].add(th, stubs)
            events[th['event']] += 1
        kept = set(frozenset(j) for j in joins_of(after))
        outgroups = sorted(g for g in genomes if g not in children)
        # sequences that start or end inside a chain: they leave a node they did not enter, or enter one and stop
        inside = collections.defaultdict(dict)   # chain -> genome -> (the end left or entered by, how far inside)
        passes = collections.defaultdict(dict)   # chain -> genome -> ((end entered by, sequence, coordinate), (end left by, ..))
        for th in threads:
            es = th['entries']
            if th['seqlen'] >= a.end_min_length:
                if es[0][3] == 'L' and abs(es[0][0]) not in stubs and th['real'][0]:
                    inside[abs(es[0][0])].setdefault(th['event'], (es[0][0], es[0][1] - th['stubs'][0][0]))
                if es[-1][3] == 'E' and abs(es[-1][0]) not in stubs and th['real'][1]:
                    inside[abs(es[-1][0])].setdefault(th['event'], (es[-1][0], th['stubs'][1][0] - es[-1][1]))
            for e1, e2 in zip(es, es[1:]):
                if e1[3] == 'E' and e2[3] == 'L' and e1[0] == -e2[0]:
                    passes[abs(e1[0])].setdefault(th['event'], ((e1[0], th['name'], e1[1] + th['shift']), (e2[0], th['name'], e2[1] + th['shift'])))
        for chain, enders in inside.items():
            through = [g for g in passes[chain] if g not in enders]
            size = max([g.size[chain] for g in genomes.values()] or [0])
            if len(enders) >= a.end_min_genomes and through and size >= a.min_size:
                where = ''
                if a.locate in passes[chain]:
                    # how far inside the chain the first of the ends is, laid off along this genome's passage of it
                    end, depth = sorted(enders.values(), key=lambda v: v[1])[0]
                    (e_in, name, c_in), (e_out, _, c_out) = passes[chain][a.locate]
                    where = '%s:%d' % (name, c_in + depth if end == e_in else c_out - depth)
                insides.append([size, header[1], chain, '', 'inside', 'ends inside the chain: %s; pass through: %s' % (
                    ','.join(sorted(enders)), ','.join(sorted(through))), '', where,
                    '%.3f' % sum(genomes[g].weight for g in through), '%.3f' % sum(genomes[g].weight for g in enders), len(enders),
                    'outvoted' if sum(genomes[g].weight for g in enders) > sum(genomes[g].weight for g in through) else ''])
        for interval, index, x, y in ((I, i, -I[i], I[i + 1]) for I in before for i in range(len(I) - 1)):
            # the join of a chain to the stub its interval starts or ends with is the parent flower's business
            if abs(x) in stubs or abs(y) in stubs:
                continue
            size = min(max([g.size[abs(n)] for g in genomes.values()] or [0]) for n in (x, y))
            if size < a.min_size:
                continue
            st = {g: genomes[g].stance(x, y) if g in genomes else '-' for g in children + outgroups}
            if a.across:
                for g in st:
                    if st[g] == '-' and g in genomes:
                        st[g] = genomes[g].across(interval, index, a.across_scan, a.across_skip)
            have = [c for c in children if st[c] == 'D']
            outs = ''.join(sorted(set(st[o] for o in outgroups))) or '-'
            out_has = 'D' in outs
            if len(have) == 2:
                who = 'both children' + (' and an outgroup' if out_has else '')
            elif len(have) == 1:
                other = st[[c for c in children if c not in have][0]]
                who = 'one child%s; the other child: %s; outgroups without it: %s' % (
                    ' and an outgroup' if out_has else '', other, outs.replace('D', '') or 'none')
            else:
                who = 'no child%s; children: %s; outgroups without it: %s' % (
                    ', an outgroup' if out_has else ', nobody', ''.join(sorted(st[c] for c in children)), outs.replace('D', '') or 'none')
            where = ''
            g = genomes.get(a.locate) if a.locate else None
            if g is not None:
                where = '  '.join('%s:%d' % g.place[n] if n in g.place else '.' for n in (x, y))
            have_weight = sum(genomes[g].weight for g in st if st[g] == 'D')
            enders = [g for g in st if st[g] in 'Tt' and max(genomes[g].ends[x], genomes[g].ends[y]) >= a.end_min_length]
            ends_weight = sum(genomes[g].weight for g in enders)
            nears = [g.near[frozenset((x, y))] for g in genomes.values() if frozenset((x, y)) in g.near]
            rows.append([size, header[1], x, y, frozenset((x, y)) in kept, who, ' '.join('%s=%s' % (k, v) for k, v in st.items()),
                         where, '%.3f' % have_weight, '%.3f' % ends_weight, len(enders),
                         len(enders) >= a.end_min_genomes and ends_weight > have_weight, len(have),
                         min(nears) if nears else '', 'D' in st.values()])
    nesting.finish()
    table = collections.defaultdict(collections.Counter)
    for row in rows:
        row[4] = 'here' if not row[4] else 'held' if nesting.join_held_below(row[1], row[2], row[3]) else 'below'
        table[row[5]][row[4]] += 1
        if row[11] and row[4] == 'held':
            table[row[5]]['outvoted'] += 1
        row[11] = 'outvoted' if row[11] else ''
    print('%s: %d flowers, %d joins%s; sequences per genome: %s' % (
        a.ancestor, nflowers, len(rows), ' between chains of %d or more' % a.min_size if a.min_size else '',
        ', '.join('%s %d' % kv for kv in sorted(events.items()))))
    print('children: %s' % ', '.join(children))
    print()
    print('%8s %8s %8s %8s  %s' % ('held', 'outvoted', 'below', 'here', 'who has the join (D), and what the others do (see --help: - x T t s e)'))
    total = collections.Counter()
    for who in sorted(table, key=lambda w: (not w.startswith('both'), not w.startswith('one'), w)):
        print('%8d %8d %8d %8d  %s' % (table[who]['held'], table[who]['outvoted'], table[who]['below'], table[who]['here'], who))
        total.update(table[who])
    print('%8d %8d %8d %8d  all' % (total['held'], total['outvoted'], total['below'], total['here']))
    print('(outvoted: of those held, by %d or more genomes with a sequence of %d or more ending there)' % (a.end_min_genomes, a.end_min_length))
    lost = [r for r in rows if r[4] != 'held' and not r[14]]
    print()
    print('joins that no genome has directly and that did not hold: %d; a sequence goes across, past other chains of in all under 1 kb: %d, 1-10 kb: %d, 10-100 kb: %d, more: %d; none does: %d' % (
        len(lost), sum(1 for r in lost if r[13] != '' and r[13] < 1000), sum(1 for r in lost if r[13] != '' and 1000 <= r[13] < 10000),
        sum(1 for r in lost if r[13] != '' and 10000 <= r[13] < 100000), sum(1 for r in lost if r[13] != '' and r[13] >= 100000),
        sum(1 for r in lost if r[13] == '')))
    print()
    print('chains%s that sequences of %d or more genomes end inside (each %d or more) and another genome passes through: %d, the enders outweighing the passers in %d' % (
        ' of %d or more' % a.min_size if a.min_size else '', a.end_min_genomes, a.end_min_length, len(insides), sum(1 for r in insides if r[11])))
    if a.list:
        with open(a.list, 'w') as f:
            f.write('#size\tflower\tend1\tend2\tfate\twho\tstances\twhere\thave_weight\tends_weight\tends\toutvoted\tnear\n')
            for row in sorted(rows + insides, key=lambda r: (-r[0], r[1], r[2], str(r[3]))):
                if row[4] == 'inside' or row[12] < 2 or row[4] != 'held' or row[11]:
                    f.write('\t'.join(str(c) for c in row[:12] + ([row[13]] if len(row) > 13 else [''])) + '\n')


if __name__ == '__main__':
    main()
