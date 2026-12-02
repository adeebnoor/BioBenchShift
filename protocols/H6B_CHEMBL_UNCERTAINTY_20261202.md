# Execution note — H6b ChEMBL uncertainty and reviewed-target sensitivity (2 December 2026)

`EXTERNAL_DTI_CHEMBL_PROTOCOL.md` (frozen 13 September 2026) prespecified two analyses that the frozen
H6 run did not execute: bootstrap 95% confidence intervals for the hit-rate/recall contrasts, and a
reviewed-target (UniProtKB/Swiss-Prot) mapping sensitivity. This note records their execution. It
changes no frozen hypothesis, threshold, mapping rule, K value, evidence definition or result.

## What was run
- Script: `analysis/run_chembl_dti_uncertainty.py`.
- Model fits and seeds exactly as H6: five initializations per family, NeuralMF seeds 81000+i, SVD
  seeds 82000+i, identical 1,017,342-pair candidate universe.
- Evidence: the frozen H6 file `results/h6_chembl_dti_external_eligible_activity_records.csv`
  (ChEMBL 37 activities that passed the frozen rule). ChEMBL activities were not re-queried.
- Bootstrap unit: externally supported relation, resampled with replacement; 10,000 resamples;
  seed 20261202; percentile intervals. An exact paired (McNemar) test on discordant supported
  relations is reported as a descriptive companion.

## Deviations from the H6 retrieval path, and why
1. On 2 December 2026 the PubChem PUG-REST service refused requests from the execution host, so the
   H6 path (PubChem CID → InChIKey → UniChem → ChEMBL) could not be repeated. The same structure
   equivalence was traversed in the other direction through UniChem (ChEMBL, source 1 → PubChem,
   source 22) for the 164 molecules in the frozen evidence file. The retrieved records are stored in
   `results/h6b_unichem_chembl_to_pubchem.json`.
2. The UniProt ID-mapping service was queried on 2 December 2026 and now maps 1,915 of 3,648 genes
   to a ChEMBL target, against 1,897 at the frozen H6 run.

Neither deviation changed the evidence set: the script regenerated the 66 primary and 26 stringent
supported pairs and the SVD and NeuralMF hit counts at every prespecified K, and all equal the frozen
H6 tables (`frozen_primary_counts_reproduced: true` in the summary JSON).

## Timing
These analyses were prespecified but were executed after the primary counts were known. They add
uncertainty and one mapping sensitivity only.

## Outputs
`results/h6b_chembl_dti_uncertainty.md`, `_summary.json`, `_table.csv`.

## Interpretation boundary
Support is independent-source database evidence, not experimental validation. ChEMBL-unlabelled
pairs are not negatives. The intervals are wide because only 66 pairs are supported.
