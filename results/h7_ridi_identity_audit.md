# H7 — RIDI decision-identity audit of the BioGRID hypothesis queues

BioGRID 5.0.250 history (93,146 edges, 11,844 proteins); **5,635** relations first recorded in 5.0.261. Three-initialization ensembles per family, identical candidate universe. Replicate noise ε (max |full − leave-one-out| over all candidates): NeuralMF 1.211, SVD 0.3456.

| K | Cross-selection turnover | Worst within-family LOO turnover | NeuralMF γ_K > 2ε | SVD γ_K > 2ε | Later-confirmed in conventional queue | in neutralized queue | entering on switch | leaving on switch |
|---:|---:|---:|:---:|:---:|---:|---:|---:|---:|
| 100 | 0.990 | 0.150 | no | no | 0 | 7 | 7 | 0 |
| 500 | 0.986 | 0.148 | no | no | 0 | 20 | 20 | 0 |
| 1,000 | 0.976 | 0.146 | no | no | 3 | 25 | 25 | 3 |
| 5,000 | 0.932 | 0.125 | no | no | 20 | 86 | 82 | 16 |

Turnover = changed slots / K (ridi-audit `changed_slots`). The certificate column reports the RIDI sufficient zero-turnover condition for re-running the same family; "no" means the queue identity cannot be certified against replicate noise at that K, so within-family turnover is reported empirically instead. Later-confirmed relations are evidence recorded later, not proof of biological truth; pairs never added are persistent-unobserved, not negatives.
