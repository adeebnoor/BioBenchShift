#!/usr/bin/env python3
"""H8 (added 2 Dec 2026, secondary, not prespecified) — degree-only popularity baseline for the
BioGRID later-evidence analysis.

README.md and the H4 interpretation boundary note that later-recorded relations favour well-studied
proteins, and that a popularity baseline is needed to separate model behaviour from curation
structure. This script ranks the same 70,041,100-pair historical candidate universe by endpoint
degree alone, log(1 + deg u) * log(1 + deg v) with BioGRID 5.0.250 degrees (the Gate 1 structural
score), and counts relations first recorded in BioGRID 5.0.261 in its top K. No model is fitted and
no frozen result is changed. Ties are broken deterministically by node index; the number of pairs
tied at each K boundary is reported.
"""
from __future__ import annotations

import argparse, json, sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import run_biogrid_temporal_h4 as h4  # noqa: E402

KS = (100, 500, 1000, 5000, 10000, 50000)
ROOT = Path(__file__).resolve().parents[1]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--old', required=True); ap.add_argument('--new', required=True)
    ap.add_argument('--out-prefix', required=True); ap.add_argument('--pool', type=int, default=3000)
    a = ap.parse_args()
    old, _, _, _ = h4.load_human_edges(a.old)
    new, _, _, _ = h4.load_human_edges(a.new)
    nodes = sorted({x for e in old for x in e}); ix = {x: i for i, x in enumerate(nodes)}; n = len(nodes)
    deg = np.zeros(n, dtype=np.int64)
    for u, v in old:
        deg[ix[u]] += 1; deg[ix[v]] += 1
    key = lambda u, v: (min(ix[u], ix[v]), max(ix[u], ix[v]))
    oldset = {key(u, v) for u, v in old}
    ns = set(nodes)
    fut = {key(u, v) for u, v in set(new) - set(old) if u in ns and v in ns}

    order = np.argsort(-deg, kind='stable'); top = order[:a.pool]
    ld = np.log1p(deg[top]); iu = np.triu_indices(a.pool, 1)
    sc = np.outer(ld, ld)[iu]
    lo = np.minimum(top[iu[0]], top[iu[1]]); hi = np.maximum(top[iu[0]], top[iu[1]])
    keep = np.fromiter(((x, y) not in oldset for x, y in zip(lo.tolist(), hi.tolist())), dtype=bool, count=len(lo))
    sc, lo, hi = sc[keep], lo[keep], hi[keep]
    o = np.lexsort((hi, lo, -sc))[:max(KS)]
    # every pair outside the pool scores at most this, so the top list is exact if the K-th score exceeds it
    bound = float(np.log1p(deg[order[0]]) * np.log1p(deg[order[a.pool]]))
    if not sc[o][-1] > bound:
        raise SystemExit('pool too small for an exact top-K list; raise --pool')
    hit = np.fromiter(((x, y) in fut for x, y in zip(lo[o].tolist(), hi[o].tolist())), dtype=bool, count=len(o))
    ref = pd.read_csv(ROOT / 'results' / 'h4b_biogrid_future_yield_table.csv')
    rows = []
    for k in KS:
        r = {'k': k, 'degree_only_hits': int(hit[:k].sum()), 'recall_of_later_added': float(hit[:k].sum() / len(fut)),
             'pairs_tied_at_boundary': int((sc == sc[o][k - 1]).sum())}
        for m in ('SVD', 'NeuralMF', 'LightGCN'):
            r[f'{m}_hits_h4b'] = int(ref[(ref.model == m) & (ref.k == k)].future_hits.iloc[0])
        rows.append(r)
    t = pd.DataFrame(rows)
    p = Path(a.out_prefix); t.to_csv(str(p) + '_table.csv', index=False)
    Path(str(p) + '_summary.json').write_text(json.dumps({'old_release': '5.0.250', 'new_release': '5.0.261', 'historical_nodes': n,
        'historical_edges': len(old), 'later_added_edges': len(fut), 'score': 'log1p(deg_u)*log1p(deg_v), historical degrees',
        'tie_break': 'node index', 'prespecified': False, 'rows': rows}, indent=2) + '\n')
    L = ['# H8 — degree-only popularity baseline for later BioGRID evidence (secondary, not prespecified)', '',
         f'Same {n * (n - 1) // 2 - len(oldset):,}-pair historical candidate universe as H4b; {len(fut):,} relations first recorded in BioGRID 5.0.261. '
         'The degree-only ranking uses historical endpoint degrees only and fits no model. Model columns are the frozen H4b single-fit counts.', '',
         '| K | Degree-only | SVD (matched-selected) | NeuralMF (conventional-selected) | LightGCN | Pairs tied at the degree-only boundary |',
         '|---:|---:|---:|---:|---:|---:|']
    for r in rows:
        L.append(f"| {r['k']:,} | {r['degree_only_hits']} | {r['SVD_hits_h4b']} | {r['NeuralMF_hits_h4b']} | {r['LightGCN_hits_h4b']} | {r['pairs_tied_at_boundary']} |")
    L += ['', 'Interpretation boundary: this analysis was added after the primary results were known. It shows how much later-recorded evidence a pure '
          'popularity ranking recovers; it does not remove curation bias from the later-evidence labels.']
    Path(str(p) + '.md').write_text('\n'.join(L) + '\n'); print('\n'.join(L))


if __name__ == '__main__':
    main()
