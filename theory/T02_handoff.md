# T02 / T-R1.1 Handoff — Same-Aperture 2×2 Spatial Centroid Collision & T-R2 Kernel Perturbation (`THEORY_FREEZE_v1.0`)

## 1. Common Contract
- $N = 6$, total threshold budget $B = 6$, $\sigma = 1$, $\delta = 1/50$, $2\delta = 1/25$, $\tau_c = 1/2$, $(2\tau_c)^2 = 1$.
- All sensor nodes lie strictly inside $[-1, 1]^2$.
- Kernel & saturating observation:
  $$K(x_i, c) = \frac{1}{1 + \|x_i - c\|_2^2}, \quad s_i(F, c) = F \cdot K(x_i, c), \quad y_i(F, c) = \min\!\left(1, \frac{s_i(F, c)}{T_i}\right).$$

## 2. Layouts, Thresholds & Verification Targets

```json
{
  "contract": "THEORY_FREEZE_v1.0",
  "n_sensors": 6,
  "budget": "6",
  "sigma": "1",
  "delta": "1/50",
  "two_delta": "1/25",
  "tau_c": "1/2",
  "two_tau_c_sq": "1",
  "layouts": {
    "UG-6": [["-1", "-1"], ["0", "-1"], ["1", "-1"], ["-1", "1"], ["0", "1"], ["1", "1"]],
    "BIO-6": [["0", "0"], ["4/5", "0"], ["2/5", "4/5"], ["-2/5", "4/5"], ["-4/5", "0"], ["0", "-4/5"]]
  },
  "thresholds": {
    "UG-U": ["1", "1", "1", "1", "1", "1"],
    "BIO-U": ["1", "1", "1", "1", "1", "1"],
    "BIO-H": ["4/5", "2", "4/5", "4/5", "4/5", "4/5"],
    "BIO-H-orig": ["3/2", "9/10", "9/10", "9/10", "9/10", "9/10"]
  },
  "high_load_tr11": {
    "F": "5",
    "c_A": ["-3/5", "0"],
    "c_B": ["3/5", "0"],
    "expected_d2": "36/25",
    "expected_ug_u_linf": "0",
    "expected_bio_h_node1_A": "125/148",
    "expected_bio_h_node1_B": "1",
    "expected_bio_h_linf": "23/148"
  },
  "core_region": {
    "radius": "1/4",
    "radius_sq": "1/16",
    "max_pair_d2": "1/4"
  },
  "corner_negative": {
    "F": "1/2",
    "c": ["7/4", "7/4"],
    "ug6_corner_node_index": 5,
    "ug6_corner_node": ["1", "1"],
    "expected_signal": "4/17"
  },
  "kernel_perturbation_tr2": {
    "delta": "1/50",
    "F_max": "6",
    "T_min": "9/10",
    "eps_K": "1/100",
    "expected_delta_eff": "13/150",
    "expected_two_delta_eff": "13/75"
  }
}
```
