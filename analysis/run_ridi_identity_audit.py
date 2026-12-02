#!/usr/bin/env python3
"""H7 (added 2 Dec 2026) — RIDI decision-identity audit of the BioGRID hypothesis queues.

Question: when benchmark design changes which model family is selected (NeuralMF under the
conventional control, SVD under the structure-neutralized control), is the resulting change in the
experimental queue larger than what re-running the *same* selected family would produce, and which
later-confirmed relations enter or leave the queue?

This analysis reuses the frozen H4/H5c protocol exactly (BioGRID 5.0.250 history, 5.0.261 future,
three-initialization ensembles, seeds 71000+i for NeuralMF and 72000+i for SVD, identical candidate
universe). It adds three RIDI quantities from the published ridi-audit package (v1.1.1):

1. Replicate-noise certificate. For each family, epsilon is the largest absolute score change
   between the full ensemble and any leave-one-initialization-out ensemble over the ENTIRE candidate
   universe (computed blockwise). gamma_k is the score gap at the K boundary of the full ensemble.
   The RIDI sufficient zero-turnover certificate holds when gamma_k > 2*epsilon.
2. Cross-selection allocation comparison (ridi_audit.compare_allocations / changed_slots) of the
   conventional-selected and neutralized-selected queues at each K, set against within-family
   leave-one-initialization-out turnover.
3. A paired future-evidence ledger: among relations first recorded in BioGRID 5.0.261, how many
   enter the queue and how many leave it when the selection changes.

Nothing here alters the frozen primary results. Interpretation boundaries of H4/H5c apply.
"""
from __future__ import annotations

import argparse, json, sys
from pathlib import Path

import numpy as np
from scipy import sparse

sys.path.insert(0, str(Path(__file__).resolve().parent))
import run_biogrid_temporal_h4 as h4  # noqa: E402
from run_biogrid_h5_identity import score_block_mf, score_block_svd, keep_top  # noqa: E402

import ridi_audit  # noqa: E402

KS = (100, 500, 1000, 5000)
MAXK = 5001  # one past the largest K so the boundary gap gamma_K is available


def adjacency(nodes, edges):
    ix = {x: i for i, x in enumerate(nodes)}
    rr, cc = [], []
    for a, b in edges:
        i, j = ix[a], ix[b]
        rr += [i, j]
        cc += [j, i]
    n = len(nodes)
    return sparse.csr_matrix((np.ones(len(rr), dtype=np.int8), (rr, cc)), shape=(n, n))


def rank_and_noise(models, scorer, nodes, A, block=256):
    """Ordered top-MAXK ids/scores for the full ensemble and each LOO ensemble, plus
    epsilon = max |full - loo_i| over every candidate pair (upper triangle, non-edges)."""
    n = len(nodes)
    variants = ['full'] + [f'loo{i}' for i in range(len(models))]
    tops = {v: (None, None) for v in variants}
    eps = 0.0
    for start in range(0, n, block):
        stop = min(n, start + block)
        rows = np.arange(start, stop)
        M = np.stack([np.asarray(scorer(m, rows), dtype=np.float64) for m in models], axis=0)
        mask = np.ones((len(rows), n), dtype=bool)
        for r, i in enumerate(rows):
            mask[r, :i + 1] = False
            js = A.indices[A.indptr[i]:A.indptr[i + 1]]
            if len(js):
                mask[r, js] = False
        V = {'full': M.mean(axis=0)}
        for i in range(len(models)):
            V[f'loo{i}'] = M[[j for j in range(len(models)) if j != i]].mean(axis=0)
            d = np.abs(V['full'] - V[f'loo{i}'])[mask]
            if d.size:
                eps = max(eps, float(d.max()))
        for name, S in V.items():
            flat = S.ravel()
            ids = np.flatnonzero(mask.ravel())
            if not len(ids):
                continue
            vals = flat[ids]
            take = min(MAXK, len(vals))
            loc = np.argpartition(vals, -take)[-take:]
            local = ids[loc]
            gid = rows[local // n].astype(np.int64) * n + (local % n).astype(np.int64)
            oi, os_ = tops[name]
            tops[name] = keep_top(oi, os_, gid, vals[loc], k=MAXK)
    return tops, eps


def as_ids(arr):
    return [str(int(x)) for x in arr]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--old', required=True)
    ap.add_argument('--new', required=True)
    ap.add_argument('--out-prefix', required=True)
    ap.add_argument('--inits', type=int, default=3)
    a = ap.parse_args()

    old, _, _, _ = h4.load_human_edges(a.old)
    new, _, _, _ = h4.load_human_edges(a.new)
    nodes = sorted({x for e in old for x in e})
    nodeset = set(nodes)
    ix = {x: i for i, x in enumerate(nodes)}
    n = len(nodes)
    oldset = set(old)
    future = sorted(e for e in set(new) - oldset if e[0] in nodeset and e[1] in nodeset)
    fid = {min(ix[x], ix[y]) * n + max(ix[x], ix[y]) for x, y in future}
    A = adjacency(nodes, old)
    blocked = set(old)

    mf = [h4.fit_mf(old, nodes, blocked, 71000 + s) for s in range(a.inits)]
    svd = [h4.fit_svd(old, nodes, 72000 + s) for s in range(a.inits)]
    mt, meps = rank_and_noise(mf, score_block_mf, nodes, A)
    st, seps = rank_and_noise(svd, score_block_svd, nodes, A)

    out = {'old_release': '5.0.250', 'new_release': '5.0.261', 'historical_nodes': n,
           'historical_edges': len(old), 'later_added_edges': len(future), 'initializations': a.inits,
           'conventional_winner': 'NeuralMF', 'neutralized_winner': 'SVD',
           'ridi_audit_version': getattr(ridi_audit, '__version__', '1.1.1'),
           'epsilon': {'NeuralMF': meps, 'SVD': seps}, 'k': {}}
    rows = []
    for k in KS:
        rec = {}
        for fam, tops, eps in (('NeuralMF', mt, meps), ('SVD', st, seps)):
            ids, sc = tops['full']
            gamma = float(sc[k - 1] - sc[k])
            loo = [as_ids(tops[v][0][:k]) for v in tops if v.startswith('loo')]
            loo_ht = [ridi_audit.changed_slots(loo[i], loo[j]) / k for i in range(len(loo)) for j in range(i + 1, len(loo))]
            full_vs_loo = [ridi_audit.changed_slots(as_ids(ids[:k]), x) / k for x in loo]
            rec[fam] = {'gamma_k': gamma, 'epsilon': eps, 'certified_zero_turnover': bool(gamma > 2 * eps),
                        'loo_pairwise_turnover_mean': float(np.mean(loo_ht)), 'loo_pairwise_turnover_max': float(np.max(loo_ht)),
                        'full_vs_loo_turnover_max': float(np.max(full_vs_loo))}
        conv = as_ids(mt['full'][0][:k])
        neut = as_ids(st['full'][0][:k])
        rep = ridi_audit.compare_allocations(conv, neut)
        cross = ridi_audit.changed_slots(conv, neut) / k
        conv_hits = {int(x) for x in mt['full'][0][:k]} & fid
        neut_hits = {int(x) for x in st['full'][0][:k]} & fid
        rec['cross_selection'] = {
            'turnover': cross,
            'turnover_over_worst_within_family': cross - max(rec['NeuralMF']['loo_pairwise_turnover_max'], rec['SVD']['loo_pairwise_turnover_max']),
            'allocation_report': {kk: (v if isinstance(v, (int, float, str, bool)) or v is None else str(v)) for kk, v in (rep.__dict__ if hasattr(rep, '__dict__') else dict(rep)).items()},
            'future_hits_conventional_queue': len(conv_hits),
            'future_hits_neutralized_queue': len(neut_hits),
            'future_hits_entering_on_switch': len(neut_hits - conv_hits),
            'future_hits_leaving_on_switch': len(conv_hits - neut_hits),
            'future_hits_kept': len(conv_hits & neut_hits),
        }
        out['k'][str(k)] = rec
        rows.append((k, rec))

    p = Path(a.out_prefix)
    p.parent.mkdir(parents=True, exist_ok=True)
    Path(str(p) + '_summary.json').write_text(json.dumps(out, indent=2) + '\n')
    L = ['# H7 — RIDI decision-identity audit of the BioGRID hypothesis queues', '',
         f"BioGRID 5.0.250 history ({len(old):,} edges, {n:,} proteins); **{len(future):,}** relations first recorded in 5.0.261. "
         f"Three-initialization ensembles per family, identical candidate universe. Replicate noise ε (max |full − leave-one-out| over all candidates): "
         f"NeuralMF {meps:.4g}, SVD {seps:.4g}.", '',
         '| K | Cross-selection turnover | Worst within-family LOO turnover | NeuralMF γ_K > 2ε | SVD γ_K > 2ε | Later-confirmed in conventional queue | in neutralized queue | entering on switch | leaving on switch |',
         '|---:|---:|---:|:---:|:---:|---:|---:|---:|---:|']
    for k, r in rows:
        c = r['cross_selection']
        worst = max(r['NeuralMF']['loo_pairwise_turnover_max'], r['SVD']['loo_pairwise_turnover_max'])
        L.append(f"| {k:,} | {c['turnover']:.3f} | {worst:.3f} | {'yes' if r['NeuralMF']['certified_zero_turnover'] else 'no'} | {'yes' if r['SVD']['certified_zero_turnover'] else 'no'} | "
                 f"{c['future_hits_conventional_queue']} | {c['future_hits_neutralized_queue']} | {c['future_hits_entering_on_switch']} | {c['future_hits_leaving_on_switch']} |")
    L += ['', 'Turnover = changed slots / K (ridi-audit `changed_slots`). The certificate column reports the RIDI sufficient zero-turnover condition '
          'for re-running the same family; "no" means the queue identity cannot be certified against replicate noise at that K, so within-family '
          'turnover is reported empirically instead. Later-confirmed relations are evidence recorded later, not proof of biological truth; '
          'pairs never added are persistent-unobserved, not negatives.']
    md = '\n'.join(L) + '\n'
    Path(str(p) + '.md').write_text(md)
    print(md)


if __name__ == '__main__':
    main()
