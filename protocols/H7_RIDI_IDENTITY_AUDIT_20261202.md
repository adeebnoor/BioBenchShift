# Protocol amendment — H7 RIDI decision-identity audit (2 December 2026)

This addendum is added after the 13 September 2026 submission freeze. It does not alter any frozen
hypothesis, result or figure. It adds one secondary analysis that reuses the frozen H4/H5c protocol.

## Question
When benchmark design changes the selected model family on historical BioGRID (NeuralMF under the
conventional control, SVD under the structure-neutralized control), is the change in the experimental
queue larger than re-running the same selected family would produce, and which later-recorded
relations enter or leave the queue?

## Fixed inputs (unchanged)
- BioGRID MV-Physical 5.0.250 (history) and 5.0.261 (later evidence); SHA-256 as in
  `results/h4b_biogrid_inputs.sha256`.
- Model fits and seeds exactly as H5c: three initializations per family, NeuralMF seeds 71000+i,
  SVD seeds 72000+i; identical candidate universe of historical non-edges.

## Added quantities (ridi-audit 1.1.1)
1. Replicate-noise certificate: epsilon = max |full ensemble − leave-one-initialization-out ensemble|
   over every candidate pair; gamma_K = score gap at the K boundary; certified iff gamma_K > 2·epsilon.
2. Cross-selection queue turnover (`changed_slots`/K) against the worst within-family pairwise
   leave-one-initialization-out turnover.
3. Paired later-evidence ledger: relations first recorded in 5.0.261 that enter or leave the queue
   when the selection switches.

K = 100, 500, 1,000, 5,000. Script: `analysis/run_ridi_identity_audit.py`.
Outputs: `results/h7_ridi_identity_audit.md`, `results/h7_ridi_identity_audit_summary.json`.

## Interpretation boundary
Later-recorded relations reflect curation and research activity, not unbiased biological truth;
unrecorded pairs are persistent-unobserved, not negatives. H7 is secondary and confirmatory of H5c/H4b;
it is not a new primary hypothesis.
