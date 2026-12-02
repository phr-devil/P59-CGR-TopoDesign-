# T01 Handoff — 2D Origin Total-Force Estimation & Saturation Lower Bound (`THEORY_FREEZE_v1.0`)

## 1. Forward Model & Geometry
- Spatial domain: $\Omega = [-1, 1]^2$, length scale $\sigma = 1$.
- Kernel matrix / Green's function $K$:
  $$K(x_i, x) = \frac{1}{1 + \|x_i - x\|_2^2}$$
- Sensor coordinates ($N = 4$):
  - $x_0 = (-1, -1)$, $x_1 = (1, -1)$, $x_2 = (-1, 1)$, $x_3 = (1, 1)$.
  - For a point contact force $F$ at the origin $(0, 0)$, $\|x_i - (0,0)\|_2^2 = 2$, so $K(x_i, 0) = 1/3$ and raw sensor signal $s_i(F) = F / 3$.
- Heterogeneous thresholds $\kappa_i = T_i$ (budget $B = \sum_{i=0}^3 T_i = 4$):
  - `U-U`: $T = [1, 1, 1, 1]$
  - `H-S`: $T = [1/4, 1/4, 1/4, 13/4]$

## 2. Saturating Observation Model, Noise & Risk Threshold
- Saturating observation model (hard clip at $1$):
  $$y_i(F) = \min\!\left(1, \frac{s_i(F)}{T_i}\right) = \min\!\left(1, \frac{F}{3 T_i}\right)$$
- Noise bound $\epsilon = \delta$ and total load bounds `[F_min, F_max]`: two loads $F_1, F_2 \in [F_{\min}, F_{\max}]$ are indistinguishable iff
  $$|y_i(F_1) - y_i(F_2)| \le 2\delta \quad \forall i \in \{0, 1, 2, 3\}.$$
- Risk threshold: $\tau_{\text{risk}} = 1/2$.
- Minimax absolute total-force estimation error:
  $$R_{\text{force}}^* = \sup \left\{ \frac{F_2 - F_1}{2} : F_{\min} \le F_1 \le F_2 \le F_{\max},\; \|y(F_1) - y(F_2)\|_\infty \le 2\delta \right\}.$$
- Decision status vs $\tau_{\text{risk}} = 1/2$:
  - `COLLISION` (`FAIL`) when $R_{\text{force}}^* > 1/2$;
  - `SEPARATED` (`PASS` / `NEG_PASS` / `NEG_FAIL` mid-range degradation) when $R_{\text{force}}^* \le 1/2$, certified by a branch-complete Farkas dual certificate.

## 3. Frozen Ground Truths (6 Benchmark Cases)

```json
{
  "contract": "THEORY_FREEZE_v1.0",
  "domain": ["-1", "1"],
  "sigma": "1",
  "n_sensors": 4,
  "budget": "4",
  "sensor_coords": [["-1", "-1"], ["1", "-1"], ["-1", "1"], ["1", "1"]],
  "contact_point": ["0", "0"],
  "kernel_at_origin": ["1/3", "1/3", "1/3", "1/3"],
  "tau_risk": "1/2",
  "profiles": {
    "U-U": ["1", "1", "1", "1"],
    "H-S": ["1/4", "1/4", "1/4", "13/4"]
  },
  "cases": [
    {
      "id": "T01_FULL_UU",
      "profile": "U-U",
      "F_min": "1/4",
      "F_max": "6",
      "delta": "1/50",
      "R_star": "39/25",
      "witness": ["72/25", "6"],
      "handoff_label": "FAIL",
      "cert_status": "COLLISION"
    },
    {
      "id": "T01_FULL_HS",
      "profile": "H-S",
      "F_min": "1/4",
      "F_max": "6",
      "delta": "1/50",
      "R_star": "39/200",
      "witness": ["18/25", "111/100"],
      "handoff_label": "PASS",
      "cert_status": "SEPARATED"
    },
    {
      "id": "T01_ZERO_NOISE_UU",
      "profile": "U-U",
      "F_min": "1/4",
      "F_max": "6",
      "delta": "0",
      "R_star": "3/2",
      "witness": ["3", "6"],
      "handoff_label": "FAIL",
      "cert_status": "COLLISION"
    },
    {
      "id": "T01_LOW_HS",
      "profile": "H-S",
      "F_min": "1/4",
      "F_max": "7/10",
      "delta": "1/50",
      "R_star": "3/200",
      "witness": ["1/4", "7/25"],
      "handoff_label": "PASS",
      "cert_status": "SEPARATED"
    },
    {
      "id": "T01_MID_NEG_UU",
      "profile": "U-U",
      "F_min": "1",
      "F_max": "2",
      "delta": "1/50",
      "R_star": "3/50",
      "witness": ["1", "28/25"],
      "handoff_label": "NEG_PASS",
      "cert_status": "SEPARATED"
    },
    {
      "id": "T01_MID_NEG_HS",
      "profile": "H-S",
      "F_min": "1",
      "F_max": "2",
      "delta": "1/50",
      "R_star": "39/200",
      "witness": ["1", "139/100"],
      "handoff_label": "NEG_FAIL",
      "cert_status": "SEPARATED"
    }
  ]
}
```
