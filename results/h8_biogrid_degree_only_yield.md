# H8 — degree-only popularity baseline for later BioGRID evidence (secondary, not prespecified)

Same 70,041,100-pair historical candidate universe as H4b; 5,635 relations first recorded in BioGRID 5.0.261. The degree-only ranking uses historical endpoint degrees only and fits no model. Model columns are the frozen H4b single-fit counts.

| K | Degree-only | SVD (matched-selected) | NeuralMF (conventional-selected) | LightGCN | Pairs tied at the degree-only boundary |
|---:|---:|---:|---:|---:|---:|
| 100 | 0 | 7 | 0 | 0 | 1 |
| 500 | 4 | 18 | 1 | 4 | 1 |
| 1,000 | 5 | 26 | 5 | 5 | 3 |
| 5,000 | 30 | 87 | 22 | 30 | 12 |
| 10,000 | 65 | 159 | 42 | 66 | 5 |
| 50,000 | 212 | 522 | 181 | 241 | 8 |

Interpretation boundary: this analysis was added after the primary results were known. It shows how much later-recorded evidence a pure popularity ranking recovers; it does not remove curation bias from the later-evidence labels.
