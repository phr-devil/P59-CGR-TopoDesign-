# T03 Handoff — Two-Point Discrimination (TPD) (`THEORY_FREEZE_v1.0`)

## 1. TPD Observation Model
- Two-point contact $p_{\text{TP}} = F_0 \delta_{c_1} + F_0 \delta_{c_2}$ vs single-point contact $p_{\text{SP}} = (2 F_0) \delta_{c_0}$, with $c_0 = (c_1 + c_2) / 2$.
- Kernel $K(x_i, c) = \frac{1}{1 + \|x_i - c\|_2^2}$, saturating observation:
  $$y_i^{\text{TP}} = \min\!\left(1, \frac{F_0 K(x_i, c_1) + F_0 K(x_i, c_2)}{T_i}\right), \quad y_i^{\text{SP}} = \min\!\left(1, \frac{2 F_0 K(x_i, c_0)}{T_i}\right).$$
- Indistinguishability threshold: $2\delta = 1/25$ ($\delta = 1/50$).

## 2. Frozen Benchmarks & Sparse-Sector Counterexample Search Specification

```json
{
  "contract": "THEORY_FREEZE_v1.0",
  "delta": "1/50",
  "two_delta": "1/25",
  "F0": "1/2",
  "benchmarks": [
    {
      "id": "T03_UG6_SHORT_COLLIDE",
      "layout": "UG-6",
      "thresholds": "UG-U",
      "F0": "1/2",
      "c1": ["-1/5", "0"],
      "c2": ["1/5", "0"],
      "c0": ["0", "0"],
      "expected_linf": "1/102",
      "expected_status": "TPD_COLLISION"
    },
    {
      "id": "T03_UG6_WIDE_SEP",
      "layout": "UG-6",
      "thresholds": "UG-U",
      "F0": "1/2",
      "c1": ["-3/5", "0"],
      "c2": ["3/5", "0"],
      "c0": ["0", "0"],
      "check_node_index": 1,
      "check_node": ["0", "-1"],
      "expected_node_diff": "9/118",
      "expected_status": "TPD_SEPARATED"
    }
  ],
  "sparse_sector_counterexample_target": {
    "bio_layout": "BIO-6",
    "bio_thresholds": "BIO-H-orig",
    "ug_layout": "UG-6",
    "ug_thresholds": "UG-U",
    "condition": "linf(BIO-H-orig) <= 1/25 < linf(UG-U)"
  }
}
```
