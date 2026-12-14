#!/usr/bin/env python3
"""
tree_cost.py for whole genomes: contigs per genome, and breakpoints of one genome against another,
from files made beforehand rather than from the HAL (which takes hours and a big machine):

  DIR/<genome>.sizes             halStats --chromSizes <genome> <hal>
  DIR/<query>.<target>.psl       halSynteny --queryGenome <query> --targetGenome <target> <hal> ...

The synteny blocks of each PSL are joined up and thinned as anc_eval.py does it, for each scale: two
blocks next to each other on the query are one when they are on the same target contig and strand, in
order, with no other block between them on the target; blocks of fewer aligned bases than the scale
are dropped, smallest first.  The breakpoints are what is left between blocks that follow each other
on a query contig, by kind: the target contig changes, one of the blocks is a second copy, the strand
changes, or the order does.

With the query a child and the target its parent this is the cost of a branch, as in tree_cost.py.
With the query a leaf and the target any ancestor above it, the breakpoints are in the leaf's
coordinates, so two reconstructions of the same genomes can be compared place by place (--dump).

With DIR/tree.nwk (halStats --tree <hal>) and leaves against leaves, each ancestor that has an
outgroup is also checked against what the leaves say, by parsimony.  Take a leaf L below ancestor A,
a leaf S below A's other child and the leaves U outside A.  Where L is rearranged against S and
against every U, the change is L's own: A should show it against L.  Where L is rearranged against S
and against no U, the change is on S's side and A should be as L is.  Where the U disagree (the same
place broken twice, or a rearrangement older than A that did not sort with the species) the leaves
do not say, and the place is left out.  So of the breakpoints of L against A: those at a change of
L's own are right, those at a change on S's side are on the wrong branch, those where the leaves do
not say are not counted, and the rest are nobody's.  It needs L.A.psl, L.S.psl and L.U.psl for at
least one U; every U it has a PSL for is used.
"""
import argparse, bisect, collections, glob, json, os, sys

KINDS = ('contig', 'dup', 'inv', 'move')


def n50(lengths):
    lengths = sorted(lengths, reverse=True)
    half, total = sum(lengths) / 2.0, 0
    for n in lengths:
        total += n
        if total >= half:
            return n
    return 0


def read_psl(path):
    """ -> blocks: dicts with qc, qs, qe, tc, ts, te, rev, aligned """
    blocks = []
    with open(path) as f:
        for line in f:
            t = line.rstrip('\n').split('\t')
            if len(t) < 21 or not t[0].isdigit():
                continue
            strand = t[8]
            rev = (strand[0] == '-') != (len(strand) > 1 and strand[1] == '-')
            aligned = sum(int(x) for x in t[18].rstrip(',').split(','))
            blocks.append(dict(qc=t[9], qs=int(t[11]), qe=int(t[12]), tc=t[13], ts=int(t[15]), te=int(t[16]),
                               rev=1 if rev else 0, aligned=aligned))
    return blocks


class Covered:
    """ how much of a stretch of a contig a set of intervals covers """

    def __init__(self, intervals):
        by_contig = collections.defaultdict(list)
        for c, s, e in intervals:
            by_contig[c].append((s, e))
        self.starts, self.ends, self.before = {}, {}, {}
        for c, ivs in by_contig.items():
            ivs.sort()
            starts, ends, before, total = [], [], [], 0
            for s, e in ivs:
                if ends and s <= ends[-1]:
                    if e > ends[-1]:
                        total += e - ends[-1]
                        ends[-1] = e
                else:
                    starts.append(s)
                    ends.append(e)
                    before.append(total)
                    total += e - s
            before.append(total)
            self.starts[c], self.ends[c], self.before[c] = starts, ends, before

    def upto(self, c, x):
        starts = self.starts.get(c)
        if not starts:
            return 0
        i = bisect.bisect_right(starts, x) - 1
        if i < 0:
            return 0
        return self.before[c][i] + min(x, self.ends[c][i]) - starts[i]

    def between(self, c, lo, hi):
        return self.upto(c, hi) - self.upto(c, lo) if hi > lo else 0


def one_to_one(blocks):
    """ where blocks share query (a leaf against a leaf, through a duplication), keep the larger """
    kept, taken = [], collections.defaultdict(list)   # query contig -> sorted, disjoint (start, end)
    for b in sorted(blocks, key=lambda b: -b['aligned']):
        ivs = taken[b['qc']]
        i = bisect.bisect_left(ivs, (b['qs'], b['qs']))
        shared, j = 0, max(0, i - 1)
        while j < len(ivs) and ivs[j][0] < b['qe']:
            shared += max(0, min(ivs[j][1], b['qe']) - max(ivs[j][0], b['qs']))
            j += 1
        if 2 * shared > b['qe'] - b['qs']:
            continue
        kept.append(b)
        # add the interval, joined to any it touches
        s, e = b['qs'], b['qe']
        lo = i
        while lo > 0 and ivs[lo - 1][1] >= s:
            lo -= 1
        hi = lo
        while hi < len(ivs) and ivs[hi][0] <= e:
            s, e = min(s, ivs[hi][0]), max(e, ivs[hi][1])
            hi += 1
        ivs[lo:hi] = [(s, e)]
    return kept


def synteny(blocks, scales, smallest):
    """ -> {scale: blocks in query order}, as anc_eval.synteny makes them from single bases """
    # a block: [qc, qs, qe, tc, ts, te, rev, aligned, pieces (target intervals), first piece, last piece]
    blocks = [[b['qc'], b['qs'], b['qe'], b['tc'], b['ts'], b['te'], b['rev'], b['aligned'], [(b['ts'], b['te'])],
               (b['ts'], b['te']), (b['ts'], b['te'])] for b in blocks]
    ladder, size = set(scales), smallest
    while size < max(scales):
        ladder.add(size)
        size *= 2
    out = {}
    for size in sorted(ladder):
        while True:
            blocks.sort(key=lambda b: (b[0], b[1]))
            covered = Covered((b[3], s, e) for b in blocks for s, e in b[8])
            merged = []
            for cur in blocks:
                if merged:
                    prev = merged[-1]
                    if prev[0] == cur[0] and prev[3] == cur[3] and prev[6] == cur[6]:
                        # the target between the end of prev and the start of cur, the way the query goes
                        if cur[6] == 0:
                            g_lo, g_hi = prev[10][1], cur[9][0]
                        else:
                            g_lo, g_hi = cur[9][1], prev[10][0]
                        if g_hi - g_lo >= -size and covered.between(cur[3], g_lo, g_hi) <= size // 2:
                            merged[-1] = [prev[0], prev[1], max(prev[2], cur[2]), prev[3], min(prev[4], cur[4]),
                                          max(prev[5], cur[5]), prev[6], prev[7] + cur[7], prev[8] + cur[8], prev[9],
                                          cur[10]]
                            continue
                merged.append(cur)
            kept = [b for b in merged if b[7] >= size]
            done = len(kept) == len(blocks)
            blocks = kept
            if done:
                break
        if size in scales:
            out[size] = [dict(qc=b[0], qs=b[1], qe=b[2], tc=b[3], ts=b[4], te=b[5], rev=b[6], aligned=b[7])
                         for b in blocks]
    return out


def classify(blocks):
    """ mark each block with how much of its target interval other blocks also sit on (copies) """
    by_contig = collections.defaultdict(list)
    for b in blocks:
        by_contig[b['tc']].append(b)
    for bs in by_contig.values():
        events = sorted([(b['ts'], 1) for b in bs] + [(b['te'], -1) for b in bs])
        xs, depth_before, total, depth, last = [], [], 0, 0, None
        # total depth integrated up to each event position
        for x, d in events:
            if last is not None:
                total += depth * (x - last)
            xs.append(x)
            depth_before.append(total)
            depth += d
            last = x

        def upto(x):
            return depth_before[bisect.bisect_left(xs, x)]
        for b in bs:
            n = b['te'] - b['ts']
            b['copies'] = round(float(upto(b['te']) - upto(b['ts']) - n) / max(1, n), 3)
    return blocks


def breakpoints(blocks):
    out = []
    for a, b in zip(blocks, blocks[1:]):
        if a['qc'] == b['qc']:
            if a['tc'] != b['tc']:
                kind = 'contig'
            elif a.get('copies', 0) > 0.5 or b.get('copies', 0) > 0.5:
                kind = 'dup'
            elif a['rev'] != b['rev']:
                kind = 'inv'
            else:
                kind = 'move'
            out.append((a['qc'], a['qe'], b['qs'], kind))
    return out


def parse_newick(s):
    """ -> (root, {child: parent}, {name: [children]}); every node must be named """
    s = s.strip().rstrip(';')
    parent, children = {}, collections.defaultdict(list)
    stack, name, i = [[]], '', 0
    while i <= len(s):
        c = s[i] if i < len(s) else ','
        if c == '(':
            stack.append([])
        elif c in ',)':
            if name is not None:
                stack[-1].append(name.split(':')[0].strip())
            name = ''
            if c == ')':
                kids = stack.pop()
                j = i + 1
                while j < len(s) and s[j] not in ',()':
                    j += 1
                node = s[i + 1:j].split(':')[0].strip()
                for k in kids:
                    parent[k] = node
                    children[node].append(k)
                stack[-1].append(node)
                name, i = None, j - 1
        else:
            name = (name or '') + c
        i += 1
    return stack[0][0], parent, children


def leaves_below(node, children):
    return [node] if node not in children else [l for c in children[node] for l in leaves_below(c, children)]


def match(a, b, slop):
    """ pair up breakpoints of a and of b that are within slop of each other on the same contig, one to one
    -> (for each of a, is it paired), (for each of b, is it paired) """
    hit_a, hit_b = [False] * len(a), [False] * len(b)
    by_contig = collections.defaultdict(list)
    for k, bp in enumerate(b):
        by_contig[bp[0]].append(k)
    for ks in by_contig.values():
        ks.sort(key=lambda k: b[k][1:3])
    start = collections.defaultdict(int)
    for i in sorted(range(len(a)), key=lambda i: a[i][:3]):
        c, lo, hi = a[i][:3]
        ks = by_contig.get(c, [])
        j = start[c]
        while j < len(ks) and b[ks[j]][2] < lo - slop:
            j += 1
        start[c] = j
        while j < len(ks) and b[ks[j]][1] <= hi + slop:
            if not hit_b[ks[j]] and b[ks[j]][2] >= lo - slop:
                hit_a[i] = hit_b[ks[j]] = True
                break
            j += 1
    return hit_a, hit_b


def leaves_outside(node, parent, children):
    """ the leaves that are not below node, the nearest first """
    out = []
    while node in parent:
        out += [l for sib in children[parent[node]] if sib != node for l in leaves_below(sib, children)]
        node = parent[node]
    return out


def polarise(root, parent, children, bps, scale):
    """ bps: {(query, target): breakpoints at this scale} -> rows, one per ancestor and leaf below it """
    rows = []
    for anc in children:
        if anc == root:
            continue
        for child in children[anc]:
            others = [l for c in children[anc] if c != child for l in leaves_below(c, children)]
            for leaf in leaves_below(child, children):
                sibs = [s for s in others if (leaf, s) in bps]
                outs = [u for u in leaves_outside(anc, parent, children) if (leaf, u) in bps]
                if not sibs or not outs or (leaf, anc) not in bps:
                    continue
                s = sibs[0]
                vs_s, found = [[x for x in bps[(leaf, g)] if x[3] != 'dup'] for g in (s, anc)]
                votes = [match(vs_s, [x for x in bps[(leaf, u)] if x[3] != 'dup'], scale)[0] for u in outs]
                seen = [sum(v[i] for v in votes) for i in range(len(vs_s))]
                own = [b for b, n in zip(vs_s, seen) if n == len(outs)]       # the leaf's own changes
                sides = [b for b, n in zip(vs_s, seen) if n == 0]             # changes on the other child's side
                unsure = [b for b, n in zip(vs_s, seen) if 0 < n < len(outs)]  # the outgroups disagree
                own_found, right = match(own, found, scale)
                rest = [b for b, r in zip(found, right) if not r]
                wrong = match(rest, sides, scale)[0]
                rest2 = [b for b, w in zip(rest, wrong) if not w]
                at_unsure = match(rest2, unsure, scale)[0]
                nobodys = [b for b, a in zip(rest2, at_unsure) if not a]
                # each breakpoint with what it is: the leaf's own changes (found or missed), then what else was found
                detail = [b + ('own, found' if f else 'own, missed',) for b, f in zip(own, own_found)]
                detail += [b + ('found, on the wrong branch',) for b, w in zip(rest, wrong) if w]
                detail += [b + ("found, where the leaves do not say" if a else "found, nobody's",) for b, a in zip(rest2, at_unsure)]
                rows.append(collections.OrderedDict(
                    ancestor=anc, leaf=leaf, sibling=s, outgroups=outs, own=len(own), other_side=len(sides), unsure=len(unsure),
                    found=len(found), right=sum(right), missed=len(own) - sum(own_found), wrong_branch=sum(wrong),
                    found_unsure=sum(at_unsure), nobodys=len(nobodys), nobodys_contig=sum(b[3] == 'contig' for b in nobodys),
                    detail=sorted(detail)))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('dir')
    parser.add_argument('--scales', default='100000,1000000', help='smallest block sizes (aligned bases) to look for rearrangements at')
    parser.add_argument('--smallest', type=int, default=5000, help="the synteny blocks' own smallest size (halSynteny --minBlockSize)")
    parser.add_argument('--json', help='write the counts here')
    parser.add_argument('--dump', help='write the blocks and breakpoints of every pair to files with this prefix')
    parser.add_argument('--layout', metavar='QUERY', help='for each target this genome has a PSL against, print the target\'s contigs '
                        'as the stretches of QUERY in them, in order, at the largest scale')
    args = parser.parse_args()
    scales = [int(s) for s in args.scales.split(',')]
    out = collections.OrderedDict(genomes=collections.OrderedDict(), pairs=collections.OrderedDict())
    all_bps = {s: {} for s in scales}
    layouts = collections.OrderedDict()
    contig_sizes = {}
    for path in sorted(glob.glob(os.path.join(args.dir, '*.sizes'))):
        with open(path) as f:
            contig_sizes[os.path.basename(path)[:-len('.sizes')]] = dict((t[0], int(t[1])) for t in (line.rstrip('\n').split('\t') for line in f) if len(t) == 2)

    sizes = {}
    for path in sorted(glob.glob(os.path.join(args.dir, '*.sizes'))):
        g = os.path.basename(path)[:-len('.sizes')]
        with open(path) as f:
            sizes[g] = [int(line.split('\t')[1]) for line in f if '\t' in line]
    print('%-20s %8s %8s %8s %10s %10s %10s' % ('genome', 'contigs', '>=1Mb', '>=10Mb', 'Mb', 'N50 Mb', 'largest Mb'))
    for g, lengths in sizes.items():
        row = dict(contigs=len(lengths), contigs_1mb=sum(n >= 1e6 for n in lengths), contigs_10mb=sum(n >= 1e7 for n in lengths),
                   length=sum(lengths), n50=n50(lengths), largest=max(lengths))
        out['genomes'][g] = row
        print('%-20s %8d %8d %8d %10.0f %10.1f %10.1f' % (g, row['contigs'], row['contigs_1mb'], row['contigs_10mb'],
                                                           row['length'] / 1e6, row['n50'] / 1e6, row['largest'] / 1e6))

    print()
    print('%-44s' % 'breakpoints: query > target' + ''.join('%30s' % ('>=%d: all (%s)' % (s, '/'.join(KINDS))) for s in scales))
    for path in sorted(glob.glob(os.path.join(args.dir, '*.psl'))):
        name = os.path.basename(path)[:-len('.psl')]
        pair = [(q, t) for q in sizes for t in sizes if name == q + '.' + t]
        if len(pair) != 1:
            print('skipping %s: not <query>.<target>.psl of genomes with .sizes files' % path, file=sys.stderr)
            continue
        q, t = pair[0]
        by_scale = synteny(one_to_one(read_psl(path)), scales, args.smallest)
        row, cells = collections.OrderedDict(), []
        for s in scales:
            blocks = classify(by_scale[s])
            bps = breakpoints(blocks)
            all_bps[s][(q, t)] = bps
            if q == args.layout and s == max(scales):
                layouts[t] = blocks
            kinds = collections.Counter(bp[3] for bp in bps)
            row[s] = dict(all=len(bps), blocks=len(blocks), aligned=sum(b['aligned'] for b in blocks), **{k: kinds[k] for k in KINDS})
            cells.append('%d (%s)' % (len(bps), '/'.join(str(kinds[k]) for k in KINDS)))
            if args.dump:
                with open('%s.%s.%s.%d.blocks.tsv' % (args.dump, q, t, s), 'w') as f:
                    f.write('#q_contig\tq_start\tq_end\tt_contig\tt_start\tt_end\tstrand\taligned\tcopies\n')
                    for b in blocks:
                        f.write('%s\t%d\t%d\t%s\t%d\t%d\t%s\t%d\t%s\n' % (b['qc'], b['qs'], b['qe'], b['tc'], b['ts'], b['te'],
                                                                         '-' if b['rev'] else '+', b['aligned'], b['copies']))
                with open('%s.%s.%s.%d.breakpoints.tsv' % (args.dump, q, t, s), 'w') as f:
                    f.write('#q_contig\tfrom\tto\tkind\n')
                    for bp in bps:
                        f.write('%s\t%d\t%d\t%s\n' % bp)
        out['pairs']['%s>%s' % (q, t)] = row
        print('%-44s' % ('%s > %s' % (q, t)) + ''.join('%30s' % c for c in cells))
    for t, blocks in layouts.items():
        by_contig = collections.defaultdict(list)
        for b in blocks:
            by_contig[b['tc']].append(b)
        print()
        print('%s: its %d contigs with a block >=%d, as stretches of %s (Mb), in order along each' % (t, len(by_contig), max(scales), args.layout))
        spread = collections.defaultdict(set)
        for tc in sorted(by_contig, key=lambda c: -contig_sizes[t].get(c, 0)):
            bs = sorted(by_contig[tc], key=lambda b: b['ts'])
            for b in bs:
                spread[b['qc']].add(tc)
            print('  %-16s %7.1f  %s' % (tc, contig_sizes[t].get(tc, 0) / 1e6, '  '.join(
                '%s:%.1f-%.1f%s' % (b['qc'], b['qs'] / 1e6, b['qe'] / 1e6, '-' if b['rev'] else '+') for b in bs)))
        joins = sum(len(set(b['qc'] for b in bs)) - 1 for bs in by_contig.values())
        print('  contigs of %s holding parts of more than one contig of %s: %d (extra contigs joined: %d)' % (
            t, args.layout, sum(len(set(b['qc'] for b in bs)) > 1 for bs in by_contig.values()), joins))
        print('  contigs of %s by how many contigs of %s they are spread over: %s' % (args.layout, t, '  '.join(
            '%s:%d' % (qc, len(tcs)) for qc, tcs in sorted(spread.items(), key=lambda x: (-len(x[1]), x[0])))))
        out.setdefault('layout', collections.OrderedDict())[t] = dict(
            contigs=len(by_contig), joins=joins, spread={qc: len(tcs) for qc, tcs in spread.items()})
    tree_path = os.path.join(args.dir, 'tree.nwk')
    if os.path.exists(tree_path):
        with open(tree_path) as f:
            root, parent, children = parse_newick(f.read())
        out['polarised'] = collections.OrderedDict()
        for s in scales:
            rows = polarise(root, parent, children, all_bps[s], s)
            for r in rows:
                detail = r.pop('detail')
                if args.dump:
                    with open('%s.%s.%s.%d.polarised.tsv' % (args.dump, r['leaf'], r['ancestor'], s), 'w') as f:
                        f.write('#contig\tfrom\tto\tkind\twhat\n')
                        for d in detail:
                            f.write('%s\t%d\t%d\t%s\t%s\n' % d)
            out['polarised'][s] = rows
            if not rows:
                continue
            print()
            print("breakpoints >=%d of a leaf against an ancestor, by what the leaves say (see --help)" % s)
            print('%-10s %-18s %-18s %6s %6s %6s %6s %6s %6s %8s %14s  %s' % (
                'ancestor', 'leaf', 'sibling', 'own', 'found', 'right', 'missed', 'wrong', 'unsure', 'nobodys', '(contig ends)', 'outgroups'))
            total = collections.Counter()
            for r in rows:
                print('%-10s %-18s %-18s %6d %6d %6d %6d %6d %6d %8d %14d  %s' % (
                    r['ancestor'], r['leaf'], r['sibling'], r['own'], r['found'], r['right'], r['missed'],
                    r['wrong_branch'], r['found_unsure'], r['nobodys'], r['nobodys_contig'], ','.join(r['outgroups'])))
                total.update({k: v for k, v in r.items() if isinstance(v, int)})
            print('%-48s %6d %6d %6d %6d %6d %6d %8d %14d' % ('all', total['own'], total['found'], total['right'], total['missed'],
                                                           total['wrong_branch'], total['found_unsure'], total['nobodys'],
                                                           total['nobodys_contig']))
            print('recall %.2f  precision %.2f  (unsure: found where the leaves do not say whose the change is, and not counted)' % (
                total['right'] / max(1, total['own']), total['right'] / max(1, total['found'] - total['found_unsure'])))
    if args.json:
        with open(args.json, 'w') as f:
            json.dump(out, f, indent=1)


if __name__ == '__main__':
    main()
