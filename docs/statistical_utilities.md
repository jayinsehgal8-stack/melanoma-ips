# Statistical utilities

`melanoma_ips.statistics` contains small, auditable helpers for comparing two
score vectors on the same binary outcomes. These utilities are tested with
synthetic fixtures. They do not preprocess a cohort or reproduce any of the
reported manuscript AUROCs.

## Available functions

- `binary_auroc(y_true, scores)` calculates the positive-versus-negative
  ranking probability. A tied positive-negative pair contributes 0.5.
- `paired_auc_difference(y_true, scores_a, scores_b)` returns AUROC(A) minus
  AUROC(B) using the same observations for both scores.
- `paired_delong(y_true, scores_a, scores_b)` computes the paired DeLong
  normal-approximation confidence interval and two-sided p-value for the
  AUROC difference.
- `pair_ranking_decomposition(...)` summarizes how many positive-negative
  pairs favor A, favor B, or have equal AUROC credit. It also reports the
  fractional credit advantage and the resulting AUROC difference.
- `paired_auc_bootstrap(...)` computes a percentile interval by resampling
  positive and negative patients separately while keeping both score vectors
  paired. The seed and number of replicates are explicit.

Labels must be 0/1 or booleans, scores must be finite, and both outcome classes
must be present. Higher scores are interpreted as stronger evidence for the
positive outcome. The bootstrap interval is an exploratory uncertainty summary;
it does not adjust for architecture selection or multiple comparisons. DeLong
inference is asymptotic and should be interpreted with the same caution.

## Example

```python
from melanoma_ips.statistics import paired_auc_bootstrap

summary = paired_auc_bootstrap(
    y_true=[1, 0, 1, 0],
    scores_a=[0.8, 0.3, 0.6, 0.2],
    scores_b=[0.7, 0.4, 0.5, 0.3],
    n_bootstrap=2000,
    seed=19,
)
```

Run the synthetic tests with `python -m pytest`. Cohort-level analysis requires
separately documented, authorized inputs and preprocessing; no patient data is
included in these fixtures.
