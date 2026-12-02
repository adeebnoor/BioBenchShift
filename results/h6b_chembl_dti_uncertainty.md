# H6b — prespecified uncertainty and reviewed-target sensitivity, ChEMBL 37

Executed 2 Dec 2026 under the frozen `EXTERNAL_DTI_CHEMBL_PROTOCOL.md`, which prespecified both analyses; the frozen H6 run had not executed them. ChEMBL release **ChEMBL_37**; 5-initialization ensembles with the frozen seeds; identical 1,017,342-pair candidate universe. Evidence is the frozen H6 activity file; ChEMBL activities were not re-queried.

Regenerated primary counts equal the frozen H6 table at every K: **yes**.

Contrast: SVD (structure-neutralized-selected) minus NeuralMF (conventional-selected). Intervals are percentile bootstrap intervals over externally supported relations (10,000 resamples, seed 20261202). The exact paired test uses supported relations that are in one top-K list only.

### Primary evidence, pChEMBL ≥ 6 (66 supported pairs)

| K | SVD hits | NeuralMF hits | Difference (95% CI) | Recall difference (95% CI) | Only SVD / only NeuralMF / both | Exact paired p |
|---:|---:|---:|---:|---:|:---:|---:|
| 100 | 3 | 0 | +3 (+0 to +7) | +0.045 (+0.000 to +0.106) | 3 / 0 / 0 | 0.25 |
| 500 | 5 | 0 | +5 (+1 to +10) | +0.076 (+0.015 to +0.152) | 5 / 0 / 0 | 0.0625 |
| 1,000 | 6 | 2 | +4 (+0 to +9) | +0.061 (+0.000 to +0.136) | 5 / 1 / 1 | 0.219 |
| 5,000 | 13 | 12 | +1 (-6 to +7) | +0.015 (-0.091 to +0.106) | 6 / 5 / 7 | 1 |
| 10,000 | 15 | 19 | -4 (-11 to +3) | -0.061 (-0.167 to +0.045) | 5 / 9 / 10 | 0.424 |
| 50,000 | 23 | 35 | -12 (-22 to -2) | -0.182 (-0.333 to -0.030) | 8 / 20 / 15 | 0.0357 |

### Stringent potency, pChEMBL ≥ 7 (26 supported pairs)

| K | SVD hits | NeuralMF hits | Difference (95% CI) | Recall difference (95% CI) | Only SVD / only NeuralMF / both | Exact paired p |
|---:|---:|---:|---:|---:|:---:|---:|
| 100 | 2 | 0 | +2 (+0 to +5) | +0.077 (+0.000 to +0.192) | 2 / 0 / 0 | 0.5 |
| 500 | 3 | 0 | +3 (+0 to +7) | +0.115 (+0.000 to +0.269) | 3 / 0 / 0 | 0.25 |
| 1,000 | 3 | 2 | +1 (-2 to +4) | +0.038 (-0.077 to +0.154) | 2 / 1 / 1 | 1 |
| 5,000 | 7 | 5 | +2 (+0 to +5) | +0.077 (+0.000 to +0.192) | 2 / 0 / 5 | 0.5 |
| 10,000 | 8 | 7 | +1 (-3 to +5) | +0.038 (-0.115 to +0.192) | 3 / 2 / 5 | 1 |
| 50,000 | 10 | 12 | -2 (-8 to +4) | -0.077 (-0.308 to +0.154) | 4 / 6 / 6 | 0.754 |

### Reviewed-target sensitivity (Swiss-Prot mappings only), pChEMBL ≥ 6 (66 supported pairs; 1,915/3,648 genes mapped)

| K | SVD hits | NeuralMF hits | Difference (95% CI) | Recall difference (95% CI) | Only SVD / only NeuralMF / both | Exact paired p |
|---:|---:|---:|---:|---:|:---:|---:|
| 100 | 3 | 0 | +3 (+0 to +7) | +0.045 (+0.000 to +0.106) | 3 / 0 / 0 | 0.25 |
| 500 | 5 | 0 | +5 (+1 to +10) | +0.076 (+0.015 to +0.152) | 5 / 0 / 0 | 0.0625 |
| 1,000 | 6 | 2 | +4 (+0 to +9) | +0.061 (+0.000 to +0.136) | 5 / 1 / 1 | 0.219 |
| 5,000 | 13 | 12 | +1 (-6 to +7) | +0.015 (-0.091 to +0.106) | 6 / 5 / 7 | 1 |
| 10,000 | 15 | 19 | -4 (-11 to +3) | -0.061 (-0.167 to +0.045) | 5 / 9 / 10 | 0.424 |
| 50,000 | 23 | 35 | -12 (-22 to -2) | -0.182 (-0.333 to -0.030) | 8 / 20 / 15 | 0.0357 |

Interpretation boundary: support is independent-source database evidence, not experimental validation; unlabeled pairs are not negatives. These analyses were run after the primary counts were known and add uncertainty and a mapping sensitivity only; no threshold, mapping, K or evidence rule was changed.
