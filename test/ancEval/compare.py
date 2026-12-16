#!/usr/bin/env python3
"""
Put the scores of several anc_eval.py runs side by side: compare.py name=scores.json ...
"""
import collections
import json
import sys


def main():
    runs = collections.OrderedDict()
    for arg in sys.argv[1:]:
        name, path = arg.split('=', 1) if '=' in arg else (arg, arg)
        with open(path) as f:
            runs[name] = json.load(f)
    width = max(12, max(len(n) for n in runs) + 2)

    def row(label, values):
        print(label.ljust(44) + ''.join(str(v).rjust(width) for v in values))

    row('', runs)
    first = next(iter(runs.values()))
    scales = list(next(iter(first['ancestors'].values()))['structure'])
    for anc in first['ancestors']:
        print(anc)
        for key in ['contigs', 'contig_n50', 'recall', 'precision', 'base_identity_agreed_columns']:
            row('  ' + key, [r['ancestors'][anc][key] for r in runs.values()])
        for scale in scales[1:]:
            for key in ['blocks', 'false_joins', 'block_n50']:
                row('  %s (>=%s)' % (key, scale), [r['ancestors'][anc]['structure'][scale][key] for r in runs.values()])
    for scale in scales[1:]:
        print('leaf breakpoints, blocks >= %s: true / cactus / matched   recall precision' % scale)
        totals = [collections.Counter() for _ in runs]
        for key in first['breakpoints']:
            if 'matched' not in first['breakpoints'][key][scale]:
                continue
            cells = []
            for total, r in zip(totals, runs.values()):
                s = r['breakpoints'][key][scale]
                total.update(s)
                cells.append('%d/%d/%d' % (s['true'], s['cactus'], s['matched']))
            row('  ' + key.replace('|', ' vs '), cells)
        row('  all', ['%d/%d/%d' % (t['true'], t['cactus'], t['matched']) for t in totals])
        row('  recall', ['%.2f' % (t['matched'] / max(1, t['true'])) for t in totals])
        row('  precision', ['%.2f' % (t['matched'] / max(1, t['cactus'])) for t in totals])
        for kind in ['inv', 'move']:
            row('  %s recall' % kind, ['%.2f' % (t['true_%s_matched' % kind] / max(1, t['true_' + kind])) for t in totals])
            row('  %s precision' % kind,
                ['%.2f' % (t['cactus_%s_matched' % kind] / max(1, t['cactus_' + kind])) for t in totals])
        row('  cactus contig-switch breakpoints', [t['cactus_contig'] for t in totals])


if __name__ == '__main__':
    main()
