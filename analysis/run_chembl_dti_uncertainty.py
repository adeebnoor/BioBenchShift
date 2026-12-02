#!/usr/bin/env python3
"""H6b (executed 2 Dec 2026) — prespecified uncertainty and reviewed-target sensitivity for the
ChEMBL 37 external drug–target analysis.

protocols/EXTERNAL_DTI_CHEMBL_PROTOCOL.md prespecified two analyses that the frozen H6 run did not
execute:

* "Bootstrap externally supported relations to obtain 95% confidence intervals for hit-rate/recall
  contrasts at prespecified K values."
* "Reviewed-target sensitivity: restrict GeneID mappings to reviewed UniProtKB/Swiss-Prot."

This script executes both without changing any frozen decision. It reuses the frozen H6 model
fits (seeds 81000+i for NeuralMF and 82000+i for SVD, five initializations, identical candidate
universe) and the frozen H6 evidence file results/h6_chembl_dti_external_eligible_activity_records.csv,
which already holds every ChEMBL 37 activity that passed the frozen evidence rule (human SINGLE
PROTEIN target, binding assay, confidence 9, valid pChEMBL >= 6). ChEMBL activities are therefore
not re-queried.

Compound identifiers: H6 mapped PubChem CID -> InChIKey (PubChem) -> ChEMBL (UniChem). Here the same
structure equivalence is traversed in the other direction through UniChem (ChEMBL molecule, source 1
-> PubChem CID, source 22) for the molecules in the frozen evidence file; the retrieved records are
stored in results/h6b_unichem_chembl_to_pubchem.json. Target identifiers
use the frozen GeneID -> UniProtKB -> ChEMBL mapping functions unchanged.

Before any new quantity is computed the script checks that the regenerated supported-pair counts
(66 and 26) and the SVD and NeuralMF hit counts at every K equal the frozen H6 tables. Agreement is
recorded in the output; any disagreement is reported rather than hidden.

Because the supported set is small, the paired exact (McNemar) test on discordant supported
relations is reported next to the bootstrap interval as a descriptive companion.

Unlabeled ChEMBL pairs are never treated as negatives.
"""
from __future__ import annotations

import argparse, json, sys, time
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binomtest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import run_chembl_dti_external as h6  # noqa: E402
import run_biosnap_dti_gate2_models as dti  # noqa: E402

KS = h6.KS
ROOT = Path(__file__).resolve().parents[1]


def reviewed_gene_targets(genes):
    """GeneID -> ChEMBL targets through reviewed (Swiss-Prot) human UniProtKB entries only."""
    r1 = h6.uniprot_map('GeneID', 'UniProtKB', genes)
    gene_to_acc = defaultdict(set)
    for rec in r1:
        to = rec.get('to')
        if not isinstance(to, dict):
            continue
        if (to.get('organism') or {}).get('taxonId') != 9606:
            continue
        if 'reviewed' not in str(to.get('entryType', '')).lower() or 'unreviewed' in str(to.get('entryType', '')).lower():
            continue
        acc = to.get('primaryAccession')
        if acc:
            gene_to_acc[str(rec.get('from'))].add(str(acc))
    accs = sorted({a for v in gene_to_acc.values() for a in v})
    r2 = h6.uniprot_map('UniProtKB_AC-ID', 'ChEMBL', accs)
    acc_to_target = defaultdict(set)
    for rec in r2:
        to = rec.get('to')
        t = (to.get('id') or to.get('primaryAccession')) if isinstance(to, dict) else to
        if t and str(t).startswith('CHEMBL'):
            acc_to_target[str(rec.get('from'))].add(str(t))
    out = defaultdict(set)
    for g, aa in gene_to_acc.items():
        for a in aa:
            out[g].update(acc_to_target.get(a, set()))
    return {k: sorted(v) for k, v in gene_to_acc.items()}, {k: sorted(v) for k, v in out.items() if v}


def unichem_compound(chembl_id, tries=6):
    err = None
    for i in range(tries):
        try:
            r = h6.SESSION.post('https://www.ebi.ac.uk/unichem/api/v1/compounds',
                                json={'type': 'sourceID', 'compound': chembl_id, 'sourceID': 1}, timeout=90)
            if r.status_code in (429, 500, 502, 503, 504):
                time.sleep(min(2 ** i, 20)); continue
            r.raise_for_status()
            return r.json()
        except Exception as e:  # noqa: BLE001
            err = e; time.sleep(min(2 ** i, 20))
    raise RuntimeError(f'UniChem lookup failed for {chembl_id}: {err}')


MAP_FILE = ROOT / 'results' / 'h6b_unichem_chembl_to_pubchem.json'


def molecule_to_biosnap_drugs(mols, drugs):
    """ChEMBL molecule -> BioSNAP drugs with the same structure record in UniChem (PubChem = source 22).

    Lookups are stored in results/h6b_unichem_chembl_to_pubchem.json (retrieved 2 Dec 2026) and reused,
    so the analysis is reproducible offline; missing molecules are fetched and added to the file.
    """
    cid_to_drug = {h6.parse_cid(d): d for d in drugs}
    cache = json.loads(MAP_FILE.read_text()) if MAP_FILE.exists() else {}
    for m in sorted(mols):
        if m not in cache:
            cache[m] = [{'key': c.get('standardInchiKey'),
                         'pubchem': sorted(x['compoundId'] for x in c.get('sources', []) if x.get('id') == 22)}
                        for c in unichem_compound(m).get('compounds') or []]
            MAP_FILE.write_text(json.dumps(cache, indent=0, sort_keys=True))
    out = defaultdict(set)
    for m in mols:
        for c in cache.get(m, []):
            for v in c['pubchem']:
                if str(v) in cid_to_drug:
                    out[m].add(cid_to_drug[str(v)])
    return out, sum(1 for m in mols if cache.get(m))


def support_from_records(records, mol_drugs, gene_targets, blocked):
    revg = defaultdict(set)
    for g, ts in gene_targets.items():
        for t in ts:
            revg[t].add(g)
    s6, s7 = set(), set()
    for m, t, pv in zip(records.molecule_chembl_id, records.target_chembl_id, records.pchembl_value):
        for d in mol_drugs.get(m, ()):
            for g in revg.get(t, ()):
                if (d, g) in blocked:
                    continue
                s6.add((d, g))
                if pv >= 7.0:
                    s7.add((d, g))
    return s6, s7


def rank_positions(score, mask):
    """1-based rank of every candidate cell under the frozen descending-score ordering."""
    order = h6.ranked_indices(score, mask)
    pos = np.zeros(score.size, dtype=np.int64)
    pos[order] = np.arange(1, len(order) + 1)
    return order, pos


def contrast(ranks_svd, ranks_mf, n_boot, seed):
    """Per-K observed counts, percentile bootstrap CIs over supported relations, exact McNemar."""
    rng = np.random.default_rng(seed)
    n = len(ranks_svd)
    draws = rng.integers(0, n, size=(n_boot, n))
    rows = []
    for k in KS:
        s = (ranks_svd <= k).astype(np.int64)
        m = (ranks_mf <= k).astype(np.int64)
        d = s - m
        bd = d[draws].sum(axis=1)
        lo_h, hi_h = np.percentile(bd, [2.5, 97.5])
        only_s = int(((s == 1) & (m == 0)).sum())
        only_m = int(((s == 0) & (m == 1)).sum())
        p = float(binomtest(only_s, only_s + only_m, 0.5).pvalue) if only_s + only_m else 1.0
        rows.append({'k': k, 'supported_relations': n, 'svd_hits': int(s.sum()), 'neuralmf_hits': int(m.sum()),
                     'hit_difference': int(d.sum()), 'hit_difference_ci_low': float(lo_h), 'hit_difference_ci_high': float(hi_h),
                     'recall_difference': float(d.sum() / n), 'recall_difference_ci_low': float(lo_h / n),
                     'recall_difference_ci_high': float(hi_h / n),
                     'hit_rate_difference': float(d.sum() / k), 'hit_rate_difference_ci_low': float(lo_h / k),
                     'hit_rate_difference_ci_high': float(hi_h / k),
                     'supported_only_in_svd_topk': only_s, 'supported_only_in_neuralmf_topk': only_m,
                     'supported_in_both_topk': int(((s == 1) & (m == 1)).sum()),
                     'mcnemar_exact_p_two_sided': p,
                     'bootstrap_fraction_difference_gt_0': float((bd > 0).mean())})
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--biosnap', required=True)
    ap.add_argument('--out-prefix', required=True)
    ap.add_argument('--inits', type=int, default=5)
    ap.add_argument('--bootstrap', type=int, default=10000)
    ap.add_argument('--seed', type=int, default=20261202)
    a = ap.parse_args()

    edges = dti.parse(a.biosnap)
    drugs = sorted({x for x, _ in edges}); genes = sorted({y for _, y in edges})
    version = json.loads((ROOT / 'results' / 'h6_chembl_dti_external_summary.json').read_text())['chembl_version']
    if version != 'ChEMBL_37':
        raise RuntimeError(f'Protocol requires ChEMBL_37, got {version!r}')

    records = pd.read_csv(ROOT / 'results' / 'h6_chembl_dti_external_eligible_activity_records.csv')
    mol_drugs, n_keys = molecule_to_biosnap_drugs(set(records.molecule_chembl_id), drugs)
    _, gene_targets = h6.target_maps(genes)
    S6, S7 = support_from_records(records, mol_drugs, gene_targets, set(edges))
    rev_acc, rev_targets = reviewed_gene_targets(genes)
    R6, R7 = support_from_records(records, mol_drugs, rev_targets, set(edges))

    L = sorted({x for x, _ in edges}); R = sorted({y for _, y in edges}); blocked = set(edges)
    li = {x: i for i, x in enumerate(L)}; ri = {x: i for i, x in enumerate(R)}
    mf = np.mean([h6.score_mf_matrix(dti.fit_logistic_mf(edges, L, R, blocked, np.random.default_rng(81000 + i)), L, R)
                  for i in range(a.inits)], axis=0)
    svd = np.mean([h6.score_svd_matrix(dti.fit_svd(edges, L, R, 32, 82000 + i), L, R) for i in range(a.inits)], axis=0)
    mask = np.ones((len(L), len(R)), dtype=bool)
    for x, y in blocked:
        mask[li[x], ri[y]] = False
    _, pos_mf = rank_positions(mf, mask)
    _, pos_svd = rank_positions(svd, mask)

    def ranks(S):
        flat = np.array(sorted(h6.flat_support(S, li, ri, len(R))), dtype=np.int64)
        return pos_svd[flat], pos_mf[flat]

    frozen = pd.read_csv(ROOT / 'results' / 'h6_chembl_dti_external_primary_table.csv')
    rs, rm = ranks(S6)
    check = []
    for k in KS:
        f = frozen[frozen.k == k].set_index('model').hits
        check.append({'k': k, 'frozen_svd': int(f['SVD']), 'regenerated_svd': int((rs <= k).sum()),
                      'frozen_neuralmf': int(f['NeuralMF']), 'regenerated_neuralmf': int((rm <= k).sum())})
    reproduced = all(c['frozen_svd'] == c['regenerated_svd'] and c['frozen_neuralmf'] == c['regenerated_neuralmf'] for c in check) \
        and len(S6) == 66 and len(S7) == 26

    tables = {}
    for label, S in (('primary_pchembl_ge_6', S6), ('stringent_pchembl_ge_7', S7),
                     ('reviewed_target_pchembl_ge_6', R6), ('reviewed_target_pchembl_ge_7', R7)):
        x, y = ranks(S)
        tables[label] = contrast(x, y, a.bootstrap, a.seed) if len(x) else []

    out = {'chembl_version': version, 'protocol': 'EXTERNAL_DTI_CHEMBL_PROTOCOL.md', 'executed': '2026-12-02',
           'initializations_per_model': a.inits, 'bootstrap_resamples': a.bootstrap, 'bootstrap_seed': a.seed,
           'bootstrap_unit': 'externally supported relation (resampled with replacement; percentile interval)',
           'frozen_primary_counts_reproduced': bool(reproduced), 'reproduction_check': check,
           'supported_pairs': {'primary_pchembl_ge_6': len(S6), 'stringent_pchembl_ge_7': len(S7),
                               'reviewed_target_pchembl_ge_6': len(R6), 'reviewed_target_pchembl_ge_7': len(R7)},
           'reviewed_mapping': {'genes_with_reviewed_human_accession': len(rev_acc), 'genes_with_chembl_target': len(rev_targets),
                                'genes_with_chembl_target_all_entries': len([g for g, t in gene_targets.items() if t]), 'total_genes': len(genes)},
           'compound_mapping': {'evidence_molecules': int(records.molecule_chembl_id.nunique()), 'with_inchikey': n_keys,
                                'mapped_to_biosnap_drug': len(mol_drugs)},
           'evidence_source': 'results/h6_chembl_dti_external_eligible_activity_records.csv (frozen H6 output)',
           'contrasts': tables}
    p = Path(a.out_prefix); p.parent.mkdir(parents=True, exist_ok=True)
    Path(str(p) + '_summary.json').write_text(json.dumps(out, indent=2) + '\n')
    pd.DataFrame([{'analysis': lab, **r} for lab, rows in tables.items() for r in rows]).to_csv(str(p) + '_table.csv', index=False)

    def block(title, rows):
        L_ = [f'### {title}', '',
              '| K | SVD hits | NeuralMF hits | Difference (95% CI) | Recall difference (95% CI) | Only SVD / only NeuralMF / both | Exact paired p |',
              '|---:|---:|---:|---:|---:|:---:|---:|']
        for r in rows:
            L_.append(f"| {r['k']:,} | {r['svd_hits']} | {r['neuralmf_hits']} | {r['hit_difference']:+d} ({r['hit_difference_ci_low']:+.0f} to {r['hit_difference_ci_high']:+.0f}) | "
                      f"{r['recall_difference']:+.3f} ({r['recall_difference_ci_low']:+.3f} to {r['recall_difference_ci_high']:+.3f}) | "
                      f"{r['supported_only_in_svd_topk']} / {r['supported_only_in_neuralmf_topk']} / {r['supported_in_both_topk']} | {r['mcnemar_exact_p_two_sided']:.3g} |")
        return L_ + ['']

    md = ['# H6b — prespecified uncertainty and reviewed-target sensitivity, ChEMBL 37', '',
          f"Executed 2 Dec 2026 under the frozen `EXTERNAL_DTI_CHEMBL_PROTOCOL.md`, which prespecified both analyses; the frozen H6 run had not executed them. "
          f"ChEMBL release **{version}**; {a.inits}-initialization ensembles with the frozen seeds; identical {int(mask.sum()):,}-pair candidate universe. Evidence is the frozen H6 activity file; ChEMBL activities were not re-queried.", '',
          f"Regenerated primary counts equal the frozen H6 table at every K: **{'yes' if reproduced else 'NO — see reproduction_check in the summary JSON'}**.", '',
          f"Contrast: SVD (structure-neutralized-selected) minus NeuralMF (conventional-selected). Intervals are percentile bootstrap intervals over "
          f"externally supported relations ({a.bootstrap:,} resamples, seed {a.seed}). The exact paired test uses supported relations that are in one top-K list only.", '']
    md += block(f"Primary evidence, pChEMBL ≥ 6 ({len(S6)} supported pairs)", tables['primary_pchembl_ge_6'])
    md += block(f"Stringent potency, pChEMBL ≥ 7 ({len(S7)} supported pairs)", tables['stringent_pchembl_ge_7'])
    md += block(f"Reviewed-target sensitivity (Swiss-Prot mappings only), pChEMBL ≥ 6 ({len(R6)} supported pairs; "
                f"{len(rev_targets):,}/{len(genes):,} genes mapped)", tables['reviewed_target_pchembl_ge_6'])
    md += ['Interpretation boundary: support is independent-source database evidence, not experimental validation; unlabeled pairs are not negatives. '
           'These analyses were run after the primary counts were known and add uncertainty and a mapping sensitivity only; no threshold, mapping, K or evidence rule was changed.']
    text = '\n'.join(md) + '\n'
    Path(str(p) + '.md').write_text(text)
    print(text)


if __name__ == '__main__':
    main()
