#!/usr/bin/env python3
"""
Score the ancestors cactus reconstructed (in a HAL) against the true ancestors of an evolver
simulation, whose true alignment (leaves and ancestors together) is a MAF.

Everything is reduced to per-base maps "position in genome G -> position in an ancestor of G":
from the truth MAF's columns, and from the HAL's child->parent alignments (hal2paf) composed up
the tree.  A leaf base that has a place in the true ancestor X and a place in the reconstructed
ancestor X' pairs a base of X with a base of X', which is what lets X' be scored as if it were an
assembly of X:

  content     how much of X is in X', and how much of X' is in X
  bases       are the paired bases the same nucleotide
  structure   X' cut into blocks collinear with X: contigs, and joins inside contigs that X lacks
  breakpoints where a leaf is rearranged relative to an ancestor, truth against cactus, so a
              rearrangement cactus puts on the wrong branch counts as one missed and one made up

Truth columns that hold more than one copy of the ancestor (a duplication above it) do not say
which copy a descendant came from, so those bases are left out (counted as "ambiguous").
"""
import argparse
import collections
import json
import re
import subprocess
import sys

import numpy as np

COMP = np.zeros(256, dtype=np.uint8)
for a, b in zip(b'ACGTNacgtn', b'TGCANtgcan'):
    COMP[a] = b
UPPER = np.arange(256, dtype=np.uint8)
for a in b'acgtn':
    UPPER[a] = a - 32


###############################################################################
# trees
###############################################################################

def parse_newick(s):
    """ -> (root name, {child: parent}, {name: [children]}); internal nodes must be named """
    s = s.strip().rstrip(';')
    parent, children = {}, collections.defaultdict(list)
    pos = 0
    anon = [0]

    def node():
        nonlocal pos
        kids = []
        if s[pos] == '(':
            pos += 1
            while True:
                kids.append(node())
                if s[pos] == ',':
                    pos += 1
                    continue
                assert s[pos] == ')', s[pos:]
                pos += 1
                break
        m = re.match(r'[^,():;]*', s[pos:])
        name = m.group(0).strip()
        pos += m.end()
        if s[pos:pos + 1] == ':':
            m = re.match(r':[^,();]*', s[pos:])
            pos += m.end()
        if not name:
            anon[0] += 1
            name = '_anon%d' % anon[0]
        for k in kids:
            parent[k] = name
            children[name].append(k)
        return name

    root = node()
    return root, parent, children


def leaves_below(node, children):
    if node not in children:
        return [node]
    out = []
    for c in children[node]:
        out += leaves_below(c, children)
    return out


def ancestors_of(node, parent):
    out = []
    while node in parent:
        node = parent[node]
        out.append(node)
    return out


###############################################################################
# truth
###############################################################################

class Genomes:
    """ genomes on a tree, each with the position of every base in its parent genome
    (up_pos: -1 where there is none; up_rev: 1 where it is on the other strand) """

    def to_ancestor(self, g, a):
        """ position (and strand) of each base of g in its ancestor a """
        pos, rev = self.up_pos[g].copy(), self.up_rev[g].copy()
        cur = self.parent[g]
        while cur != a:
            have = pos >= 0
            nxt = self.up_pos[cur][pos[have]]
            rev[have] ^= self.up_rev[cur][pos[have]]
            pos[have] = nxt
            cur = self.parent[cur]
        rev[pos < 0] = 0
        return pos, rev


class Truth(Genomes):
    """ the true alignment, from a MAF whose blocks hold the leaves and the ancestors.

    A base's parent is the parent genome's base in its column.  Where a column holds several
    (the parent has copies of this sequence, from a duplication above it) the MAF does not say
    which the base came from, and it is taken to be the one that carries on the alignment of the
    bases around it: first those that continue a neighbour's diagonal exactly, in rounds, then
    whatever is nearest a neighbour's diagonal. """

    def __init__(self, maf_path, tree):
        self.root, self.parent, self.children = parse_newick(tree)
        self.length, self._seq, self.up_pos, self.up_rev, self.starts = {}, {}, {}, {}, {}
        self.blocks = 0
        names = set(self.parent) | {self.root}
        pending = collections.defaultdict(list)   # genome -> (positions, candidate parent positions, strand)

        def flush(rows):
            if not rows:
                return
            self.blocks += 1
            width = len(rows[0][5])
            parsed = collections.defaultdict(list)
            for name, start, size, strand, src_size, text in rows:
                if name not in names:
                    raise RuntimeError('MAF sequence %s is not in the truth tree' % name)
                if name not in self.length:
                    self.length[name] = src_size
                    self.starts[name] = np.array([0, src_size], dtype=np.int64)
                    self._seq[name] = np.zeros(src_size, dtype=np.uint8)
                    if name in self.parent:
                        self.up_pos[name] = np.full(src_size, -1, dtype=np.int64)
                        self.up_rev[name] = np.zeros(src_size, dtype=np.int8)
                buf = np.frombuffer(text.encode(), dtype=np.uint8)
                assert len(buf) == width
                cols = np.flatnonzero(buf != ord('-'))
                assert len(cols) == size, (name, start, size, len(cols))
                bases = UPPER[buf[cols]]
                if strand == '+':
                    fwd = start + np.arange(size)
                    r = 0
                else:
                    fwd = src_size - 1 - (start + np.arange(size))
                    bases = COMP[bases]
                    r = 1
                self._seq[name][fwd] = bases
                parsed[name].append((cols, fwd, r))
            for name, its_rows in parsed.items():
                p_rows = parsed.get(self.parent.get(name))
                if not p_rows:
                    continue
                col_maps = []
                for cols, fwd, r in p_rows:
                    m = np.full(width, -1, dtype=np.int64)
                    m[cols] = fwd
                    col_maps.append((m, r))
                for cols, fwd, r in its_rows:
                    cands = [(m[cols], pr) for m, pr in col_maps]
                    n = sum((c >= 0).astype(np.int16) for c, _ in cands)
                    for c, pr in cands:
                        one = (c >= 0) & (n == 1)
                        self.up_pos[name][fwd[one]] = c[one]
                        self.up_rev[name][fwd[one]] = pr ^ r
                        many = (c >= 0) & (n > 1)
                        if many.any():
                            pending[name].append((fwd[many], c[many], np.full(int(many.sum()), pr ^ r, dtype=np.int8)))

        rows = []
        with open(maf_path) as f:
            for line in f:
                if line.startswith('a'):
                    flush(rows)
                    rows = []
                elif line.startswith('s'):
                    t = line.split()
                    rows.append((t[1], int(t[2]), int(t[3]), t[4], int(t[5]), t[6]))
        flush(rows)
        self.resolved = {}
        for name, parts in pending.items():
            self.resolved[name] = self._resolve(name, *[np.concatenate(x) for x in zip(*parts)])

    def _resolve(self, name, q, cand, cand_rev):
        """ choose among the candidate parents of the bases q (one entry per candidate) """
        pos, rev = self.up_pos[name], self.up_rev[name]
        stats = collections.OrderedDict(bases=len(np.unique(q)), exact=0, nearest=0)
        for exact in [True] * 50 + [False]:
            if len(q) == 0:
                break
            anchors = np.flatnonzero(pos >= 0)
            if len(anchors) == 0:
                break
            i = np.searchsorted(anchors, q)
            dist = np.full(len(q), np.iinfo(np.int64).max, dtype=np.int64)
            for side in (np.clip(i - 1, 0, len(anchors) - 1), np.clip(i, 0, len(anchors) - 1)):
                a = anchors[side]
                predicted = pos[a] + (q - a) * np.where(rev[a] == 1, -1, 1)
                d = np.abs(cand - predicted) + np.where(rev[a] == cand_rev, 0, 1 << 40)
                dist = np.minimum(dist, d)
            order = np.lexsort((dist, q))
            lead = order[np.concatenate(([True], q[order][1:] != q[order][:-1]))]
            if exact:
                lead = lead[dist[lead] == 0]
                if len(lead) == 0:
                    continue
            pos[q[lead]] = cand[lead]
            rev[q[lead]] = cand_rev[lead]
            stats['exact' if exact else 'nearest'] += len(lead)
            left = pos[q] < 0
            q, cand, cand_rev = q[left], cand[left], cand_rev[left]
        return stats

    def seq(self, g):
        return self._seq[g]


###############################################################################
# hal
###############################################################################

def run(cmd):
    return subprocess.check_output(cmd).decode()


class Hal(Genomes):
    """ a HAL's genomes in global coordinates (its sequences end to end), and each genome's
    position in its parent """

    def __init__(self, hal_path):
        self.path = hal_path
        self.root, self.parent, self.children = parse_newick(run(['halStats', '--tree', hal_path]))
        self.genomes = sorted(set(self.parent) | {self.root})
        self.contigs = {}   # genome -> [(name, length)]
        self.offset = {}    # genome -> {sequence name: global start}
        self.starts = {}    # genome -> array of contig starts, plus the genome length
        self.length = {}
        for g in self.genomes:
            contigs = []
            for line in run(['halStats', '--chromSizes', g, hal_path]).splitlines():
                t = line.split('\t')
                if len(t) == 2:
                    contigs.append((t[0], int(t[1])))
            self.contigs[g] = contigs
            off, total = {}, 0
            for name, n in contigs:
                off[name] = total
                total += n
            self.offset[g] = off
            self.length[g] = total
            self.starts[g] = np.array([off[name] for name, _ in contigs] + [total], dtype=np.int64)
        self.up_pos = {g: np.full(self.length[g], -1, dtype=np.int64) for g in self.parent}
        self.up_rev = {g: np.zeros(self.length[g], dtype=np.int8) for g in self.parent}
        self._load_paf()
        self._seq = {}

    def _split_name(self, full):
        i = full.find('.')
        while i >= 0:
            if full[:i] in self.offset and full[i + 1:] in self.offset[full[:i]]:
                return full[:i], full[i + 1:]
            i = full.find('.', i + 1)
        raise RuntimeError('cannot find genome of sequence ' + full)

    def _load_paf(self):
        cigar_re = re.compile(r'(\d+)([MID=X])')
        for line in run(['hal2paf', self.path]).splitlines():
            t = line.split('\t')
            qg, qn = self._split_name(t[0])
            tg, tn = self._split_name(t[5])
            assert self.parent[qg] == tg, (qg, tg)
            qs, qe, ts = int(t[2]), int(t[3]), int(t[7])
            q_off, t_off = self.offset[qg][qn], self.offset[tg][tn]
            reverse = t[4] == '-'
            cigar = [f for f in t[12:] if f.startswith('cg:Z:')][0][5:]
            pos, rev = self.up_pos[qg], self.up_rev[qg]
            tp = t_off + ts
            qp = q_off + (qe if reverse else qs)   # reverse: walk the query down from its end
            for n, op in cigar_re.findall(cigar):
                n = int(n)
                if op in 'M=X':
                    if reverse:
                        pos[qp - n:qp] = tp + n - 1 - np.arange(n)
                        rev[qp - n:qp] = 1
                        qp -= n
                    else:
                        pos[qp:qp + n] = tp + np.arange(n)
                        qp += n
                    tp += n
                elif op == 'I':
                    qp += -n if reverse else n
                else:
                    tp += n
            assert qp == q_off + (qs if reverse else qe), line[:200]

    def seq(self, g):
        if g not in self._seq:
            by_name, name, parts = {}, None, []
            for line in run(['hal2fasta', self.path, g]).splitlines():
                if line.startswith('>'):
                    if name is not None:
                        by_name[name] = ''.join(parts)
                    name, parts = line[1:].split()[0], []
                else:
                    parts.append(line)
            if name is not None:
                by_name[name] = ''.join(parts)
            s = ''.join(by_name[n] for n, _ in self.contigs[g])
            assert len(s) == self.length[g]
            self._seq[g] = np.frombuffer(s.encode(), dtype=np.uint8)
        return self._seq[g]


###############################################################################
# synteny blocks and breakpoints
###############################################################################

def contig_of(starts, pos):
    return np.searchsorted(starts, pos, side='right') - 1


def synteny(pos, rev, q_starts, t_starts, scales):
    """
    Cut a map (query position -> target position and strand, -1 where there is none) into
    blocks in which the query is collinear with the target, for each of the given scales:
    ignoring anything smaller than that many aligned bases.  Two blocks next to each other on
    the query are one block when they are on the same target contig and strand, in order, and no
    other block sits on the target between them (what lies between is then just missing from one
    side: an indel).  Small blocks are dropped smallest first, in rounds of doubling size, so that
    a block cut up by something small inside it is put back together before it is measured.
    -> {scale: list of blocks (dicts) in query order}
    """
    out = {}
    q = np.flatnonzero(pos >= 0)
    if len(q) == 0:
        return {scale: [] for scale in scales}
    t = pos[q]
    r = rev[q].astype(np.int64)
    step = np.where(r[:-1] == 1, -1, 1)
    cut = (q[1:] != q[:-1] + 1) | (r[1:] != r[:-1]) | (t[1:] != t[:-1] + step)
    cut |= contig_of(q_starts, q[1:]) != contig_of(q_starts, q[:-1])
    cut |= contig_of(t_starts, t[1:]) != contig_of(t_starts, t[:-1])
    first = np.concatenate(([0], np.flatnonzero(cut) + 1))
    last = np.concatenate((first[1:], [len(q)])) - 1
    # pieces: gapless runs
    p_ts, p_te = np.minimum(t[first], t[last]), np.maximum(t[first], t[last]) + 1
    keep = np.ones(len(first), dtype=bool)   # pieces still in play
    t_len = int(t_starts[-1])
    # block: [qs, qe, ts, te, rev, qc, tc, aligned, first piece, end piece, target start and end of
    #         its first piece, and of its last]
    blocks = list(zip(q[first].tolist(), (q[last] + 1).tolist(), p_ts.tolist(), p_te.tolist(), r[first].tolist(),
                      contig_of(q_starts, q[first]).tolist(), contig_of(t_starts, p_ts).tolist(),
                      (last - first + 1).tolist(), range(len(first)), range(1, len(first) + 1),
                      p_ts.tolist(), p_te.tolist(), p_ts.tolist(), p_te.tolist()))
    ladder, size = set(scales), 4
    while size < max(scales):
        ladder.add(size)
        size *= 2
    for size in sorted(ladder):
        while True:
            diff = np.zeros(t_len + 1, dtype=np.int64)
            np.add.at(diff, p_ts[keep], 1)
            np.add.at(diff, p_te[keep], -1)
            covered = np.concatenate(([0], np.cumsum(np.cumsum(diff)[:-1] > 0))).tolist()
            merged = []
            for cur in blocks:
                if merged:
                    prev = merged[-1]
                    if prev[5] == cur[5] and prev[6] == cur[6] and prev[4] == cur[4]:
                        # the target between the end of prev and the start of cur, the way the query goes
                        if cur[4] == 0:
                            g_lo, g_hi = prev[13], cur[10]
                        else:
                            g_lo, g_hi = cur[11], prev[12]
                        if g_hi - g_lo >= -size and (g_hi <= g_lo or covered[g_hi] - covered[g_lo] <= size // 2):
                            merged[-1] = (prev[0], cur[1], min(prev[2], cur[2]), max(prev[3], cur[3]), prev[4],
                                          prev[5], prev[6], prev[7] + cur[7], prev[8], cur[9],
                                          prev[10], prev[11], cur[12], cur[13])
                            continue
                merged.append(cur)
            kept = [b for b in merged if b[7] >= size]
            for b in merged:
                if b[7] < size:
                    keep[b[8]:b[9]] = False
            done = len(kept) == len(blocks)
            blocks = kept
            if done:
                break
        if size in scales:
            out[size] = [dict(qs=b[0], qe=b[1], ts=b[2], te=b[3], rev=b[4], qc=b[5], tc=b[6], aligned=b[7])
                         for b in blocks]
    return out


def classify(blocks, t_len):
    """ mark each block with how much of its target interval other blocks also sit on (copies) """
    diff = np.zeros(t_len + 1, dtype=np.int64)
    for b in blocks:
        diff[b['ts']] += 1
        diff[b['te']] -= 1
    total = np.concatenate(([0], np.cumsum(np.cumsum(diff)[:-1])))
    for b in blocks:
        n = b['te'] - b['ts']
        b['copies'] = round(float(total[b['te']] - total[b['ts']] - n) / max(1, n), 3)
    return blocks


def breakpoints(blocks):
    """ the query intervals between blocks that follow each other on a query contig, each with
    what kind of change it is the edge of: 'contig' (the target contig changes), 'dup' (one of
    the two blocks is mostly a copy of target that another block has), 'inv' (the strand
    changes), or 'move' (same strand, out of order) """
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
            out.append((a['qe'], b['qs'], kind))
    return out


def match_breakpoints(truth, test, slop):
    """ pair up intervals that are within slop of each other, one to one
    -> (for each of truth, is it matched), (for each of test, is it matched) """
    order_t = sorted(range(len(truth)), key=lambda i: truth[i][:2])
    order_h = sorted(range(len(test)), key=lambda i: test[i][:2])
    hit_t, hit_h = [False] * len(truth), [False] * len(test)
    j0 = 0
    for i in order_t:
        lo, hi = truth[i][0], truth[i][1]
        while j0 < len(order_h) and test[order_h[j0]][1] < lo - slop:
            j0 += 1
        j = j0
        while j < len(order_h) and test[order_h[j]][0] <= hi + slop:
            k = order_h[j]
            if not hit_h[k] and test[k][1] >= lo - slop:
                hit_h[k] = hit_t[i] = True
                break
            j += 1
    return hit_t, hit_h


def n50(lengths):
    lengths = sorted(lengths, reverse=True)
    half, total = sum(lengths) / 2.0, 0
    for n in lengths:
        total += n
        if total >= half:
            return n
    return 0


###############################################################################
# scoring
###############################################################################

KINDS = ['inv', 'move', 'dup', 'contig']


def dump_blocks(path, blocks, q_names, t_names):
    with open(path, 'w') as f:
        f.write('#query\tqStart\tqEnd\ttarget\ttStart\ttEnd\tstrand\taligned\tcopies\n')
        for b in blocks:
            f.write('%s\t%d\t%d\t%s\t%d\t%d\t%s\t%d\t%s\n' % (
                q_names[b['qc']][0], b['qs'] - q_names[b['qc']][1], b['qe'] - q_names[b['qc']][1],
                t_names[b['tc']][0], b['ts'] - t_names[b['tc']][1], b['te'] - t_names[b['tc']][1],
                '-' if b['rev'] else '+', b['aligned'], b.get('copies', '')))


def contig_names(genomes, g):
    """ [(contig name, global start)] """
    if hasattr(genomes, 'contigs'):
        return [(n, int(genomes.starts[g][i])) for i, (n, _) in enumerate(genomes.contigs[g])]
    return [(g, 0)]


def pair_up(truth, hal, t_anc, h_anc, leaf_names):
    """ every (true ancestor base, reconstructed ancestor base, strand) that some leaf base
    sits on in both, with how many leaf bases do """
    keys = []
    t_len = truth.length[t_anc]
    for t_leaf, h_leaf in leaf_names:
        t_pos, t_rev = truth.to_ancestor(t_leaf, t_anc)
        h_pos, h_rev = hal.to_ancestor(h_leaf, h_anc)
        both = (t_pos >= 0) & (h_pos >= 0)
        keys.append((h_pos[both] * t_len + t_pos[both]) * 2 + (t_rev[both] ^ h_rev[both]))
    key, count = np.unique(np.concatenate(keys), return_counts=True)
    return key // 2 // t_len, (key // 2) % t_len, (key % 2).astype(np.int8), count


def score_ancestor(truth, hal, t_anc, h_anc, leaf_names, scales, dump=None):
    out = collections.OrderedDict()
    t_len, h_len = truth.length[t_anc], hal.length[h_anc]
    h_seq = hal.seq(h_anc)
    contig_lengths = [n for _, n in hal.contigs[h_anc]]
    out['true_length'] = t_len
    out['length'] = h_len
    out['contigs'] = len(contig_lengths)
    out['contig_n50'] = n50(contig_lengths)
    out['largest_contig'] = max(contig_lengths)
    out['N_bases'] = int((UPPER[h_seq] == ord('N')).sum())

    # what the leaves say
    t_has = np.zeros(t_len, dtype=bool)          # true ancestor bases with a leaf descendant
    h_any = np.zeros(h_len, dtype=bool)          # reconstructed bases some leaf below is aligned to
    for t_leaf, h_leaf in leaf_names:
        t_pos, _ = truth.to_ancestor(t_leaf, t_anc)
        h_pos, _ = hal.to_ancestor(h_leaf, h_anc)
        t_has[t_pos[t_pos >= 0]] = True
        h_any[h_pos[h_pos >= 0]] = True
    hp, tp, rv, count = pair_up(truth, hal, t_anc, h_anc, leaf_names)
    t_cov = np.zeros(t_len, dtype=bool)
    t_cov[tp] = True
    h_sup = np.zeros(h_len, dtype=bool)
    h_sup[hp] = True
    out['true_bases_with_leaf_descendant'] = int(t_has.sum())
    out['true_bases_recovered'] = int(t_cov.sum())
    out['recall'] = round(t_cov.sum() / t_len, 4)
    out['recall_of_recoverable'] = round(t_cov.sum() / max(1, t_has.sum()), 4)
    out['bases_ancestral'] = int(h_sup.sum())
    out['precision'] = round(h_sup.sum() / h_len, 4)
    out['bases_not_in_true_ancestor'] = int((h_any & ~h_sup).sum())
    out['bases_no_leaf_below'] = int((~h_any).sum())

    # one true position per reconstructed base: the one most leaves agree on
    order = np.lexsort((tp, -count, hp))
    hp_s, tp_s, rv_s = hp[order], tp[order], rv[order]
    lead = np.concatenate(([True], hp_s[1:] != hp_s[:-1]))
    f_pos = np.full(h_len, -1, dtype=np.int64)
    f_rev = np.zeros(h_len, dtype=np.int8)
    f_pos[hp_s[lead]] = tp_s[lead]
    f_rev[hp_s[lead]] = rv_s[lead]
    # reconstructed bases whose leaves disagree about the true position, and by how much
    n_true = np.bincount(hp, minlength=h_len)
    lo = np.full(h_len, t_len, dtype=np.int64)
    hi = np.full(h_len, -1, dtype=np.int64)
    np.minimum.at(lo, hp, tp)
    np.maximum.at(hi, hp, tp)
    multi = n_true > 1
    out['bases_merging_true_positions'] = int(multi.sum())
    out['bases_merging_distant_true_positions'] = int((multi & (hi - lo > 50)).sum())
    n_recon = np.bincount(tp, minlength=t_len)
    out['true_bases_in_several_places'] = int((n_recon > 1).sum())

    # nucleotides: over everything, and where the leaves all agree on the true position (so a
    # wrong base is not the alignment's fault)
    have = np.flatnonzero(f_pos >= 0)
    t_base = truth.seq(t_anc)[f_pos[have]]
    h_base = UPPER[h_seq[have]]
    h_base = np.where(f_rev[have] == 1, COMP[h_base], h_base)
    known = (t_base != 0) & (h_base != ord('N'))
    same = t_base == h_base
    out['base_identity'] = round(float(same[known].mean()), 4)
    pure = known & (n_true[have] == 1)
    out['base_identity_agreed_columns'] = round(float(same[pure].mean()), 4)

    # structure: the reconstruction as an assembly of the true ancestor
    out['structure'] = collections.OrderedDict()
    by_scale = synteny(f_pos, f_rev, hal.starts[h_anc], truth.starts[t_anc], scales)
    for scale in scales:
        blocks = classify(by_scale[scale], t_len)
        if dump:
            dump_blocks('%s.%s.vs_truth.%d.tsv' % (dump, h_anc, scale), blocks, contig_names(hal, h_anc),
                        contig_names(truth, t_anc))
        contigs = set(b['qc'] for b in blocks)
        s = collections.OrderedDict()
        s['blocks'] = len(blocks)
        s['contigs_with_blocks'] = len(contigs)
        s['false_joins'] = len(blocks) - len(contigs)
        for kind in KINDS[:3]:
            s['false_joins_' + kind] = sum(1 for bp in breakpoints(blocks) if bp[2] == kind)
        s['aligned_in_blocks'] = sum(b['aligned'] for b in blocks)
        s['block_n50'] = n50([b['aligned'] for b in blocks])
        out['structure'][scale] = s
    return out


def score_breakpoints(truth, hal, t_q, h_q, t_anc, h_anc, scales, dump=None):
    """ rearrangements of a genome against an ancestor, in truth and in cactus.  A leaf is the same
    sequence in both, so its breakpoints are matched up by position; an ancestor's are only counted """
    out = collections.OrderedDict()
    t_pos, t_rev = truth.to_ancestor(t_q, t_anc)
    h_pos, h_rev = hal.to_ancestor(h_q, h_anc)
    leaf = h_q not in hal.children
    t_by_scale = synteny(t_pos, t_rev, truth.starts[t_q], truth.starts[t_anc], scales)
    h_by_scale = synteny(h_pos, h_rev, hal.starts[h_q], hal.starts[h_anc], scales)
    for scale in scales:
        t_blocks = classify(t_by_scale[scale], truth.length[t_anc])
        h_blocks = classify(h_by_scale[scale], hal.length[h_anc])
        if dump:
            dump_blocks('%s.%s.%s.truth.%d.tsv' % (dump, h_q, h_anc, scale), t_blocks, contig_names(truth, t_q),
                        contig_names(truth, t_anc))
            dump_blocks('%s.%s.%s.cactus.%d.tsv' % (dump, h_q, h_anc, scale), h_blocks, contig_names(hal, h_q),
                        contig_names(hal, h_anc))
        tb, hb = breakpoints(t_blocks), breakpoints(h_blocks)
        s = collections.OrderedDict(true=len(tb), cactus=len(hb))
        for kind in KINDS:
            s['true_' + kind] = sum(1 for bp in tb if bp[2] == kind)
            s['cactus_' + kind] = sum(1 for bp in hb if bp[2] == kind)
        if leaf:
            hit_t, hit_h = match_breakpoints(tb, hb, max(100, scale))
            s['matched'] = sum(hit_t)
            for kind in KINDS:
                s['true_%s_matched' % kind] = sum(1 for bp, hit in zip(tb, hit_t) if hit and bp[2] == kind)
                s['cactus_%s_matched' % kind] = sum(1 for bp, hit in zip(hb, hit_h) if hit and bp[2] == kind)
        out[scale] = s
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('hal')
    parser.add_argument('truthMaf')
    parser.add_argument('truthTree', help='newick of the truth with its ancestors named as in the MAF')
    parser.add_argument('--scales', default='50,500,5000',
                        help='smallest block sizes (aligned bases) to look for rearrangements at')
    parser.add_argument('--json', help='write the scores here')
    parser.add_argument('--dump', help='write the blocks of every comparison to files with this prefix')
    args = parser.parse_args()
    scales = [int(s) for s in args.scales.split(',')]

    truth = Truth(args.truthMaf, args.truthTree)
    hal = Hal(args.hal)

    # a HAL leaf is the truth leaf named as its one sequence; ancestors pair up by their leaves
    h2t = {}
    for g in hal.genomes:
        if g not in hal.children:
            names = [n for n, _ in hal.contigs[g]]
            if len(names) != 1 or names[0] not in truth.length:
                raise RuntimeError('HAL leaf %s does not match a truth sequence' % g)
            h2t[g] = names[0]
    t_by_leaves = {frozenset(leaves_below(a, truth.children)): a for a in truth.children}
    for g in hal.children:
        key = frozenset(h2t[l] for l in leaves_below(g, hal.children))
        if key in t_by_leaves:
            h2t[g] = t_by_leaves[key]

    result = collections.OrderedDict(truth_duplicated_columns=truth.resolved, ancestors=collections.OrderedDict(),
                                     breakpoints=collections.OrderedDict())
    by_depth = sorted(hal.children, key=lambda g: len(ancestors_of(g, hal.parent)))
    for h_anc in by_depth:
        if h_anc not in h2t:
            continue
        leaf_names = [(h2t[l], l) for l in leaves_below(h_anc, hal.children)]
        scores = score_ancestor(truth, hal, h2t[h_anc], h_anc, leaf_names, scales, args.dump)
        scores['true_name'] = h2t[h_anc]
        result['ancestors'][h_anc] = scores
    for h_q in by_depth[1:] + sorted(g for g in hal.genomes if g not in hal.children):
        for h_anc in ancestors_of(h_q, hal.parent):
            if h_q in h2t and h_anc in h2t:
                result['breakpoints']['%s|%s' % (h_q, h_anc)] = score_breakpoints(
                    truth, hal, h2t[h_q], h_q, h2t[h_anc], h_anc, scales, args.dump)

    if args.json:
        with open(args.json, 'w') as f:
            json.dump(result, f, indent=1)
    report(result, scales, hal)


def ratio(a, b):
    return '%.2f' % (a / b) if b else '   -'


def report(result, scales, hal):
    print('truth columns with several copies of the parent: bases placed on a neighbour\'s diagonal / nearest it')
    for g, s in result['truth_duplicated_columns'].items():
        print('  %-18s %7d %7d %7d' % (g, s['bases'], s['exact'], s['nearest']))
    print()
    anc = result['ancestors']
    names = list(anc)
    print('ancestor'.ljust(38) + ''.join(n.rjust(10) for n in names))
    rows = ['true_length', 'length', 'contigs', 'contig_n50', 'N_bases', 'recall', 'recall_of_recoverable',
            'precision', 'bases_not_in_true_ancestor', 'bases_no_leaf_below',
            'bases_merging_true_positions', 'bases_merging_distant_true_positions',
            'true_bases_in_several_places', 'base_identity', 'base_identity_agreed_columns']
    for r in rows:
        print(r.ljust(38) + ''.join(str(anc[n][r]).rjust(10) for n in names))
    for scale in scales:
        for r in ['blocks', 'contigs_with_blocks', 'false_joins', 'false_joins_inv', 'false_joins_move',
                  'false_joins_dup', 'block_n50']:
            print(('%s (>=%d)' % (r, scale)).ljust(38) +
                  ''.join(str(anc[n]['structure'][scale][r]).rjust(10) for n in names))
    print()
    print('rearrangement breakpoints against an ancestor, per kind: true/cactus, and for leaves (recall, precision)')
    for scale in scales:
        print(' blocks >= %d' % scale)
        total = collections.Counter()
        for key, by_scale in result['breakpoints'].items():
            s = by_scale[scale]
            q, a = key.split('|')
            line = '  %-14s %-5s %s' % (q, a, 'branch' if hal.parent[q] == a else 'path  ')
            for kind in KINDS:
                line += '  %s %3d/%-3d' % (kind, s['true_' + kind], s['cactus_' + kind])
            if 'matched' in s:
                total.update(s)
                line += '   all %3d/%-3d (%s, %s)' % (s['true'], s['cactus'], ratio(s['matched'], s['true']),
                                                     ratio(s['matched'], s['cactus']))
            else:
                line += '   all %3d/%-3d' % (s['true'], s['cactus'])
            print(line)
        line = '  %-27s' % 'leaves (recall, precision)'
        for kind in KINDS:
            line += '  %s (%s, %s)' % (kind, ratio(total['true_%s_matched' % kind], total['true_' + kind]),
                                       ratio(total['cactus_%s_matched' % kind], total['cactus_' + kind]))
        line += '   all %d/%d (%s, %s)' % (total['true'], total['cactus'], ratio(total['matched'], total['true']),
                                           ratio(total['matched'], total['cactus']))
        print(line)


if __name__ == '__main__':
    main()
