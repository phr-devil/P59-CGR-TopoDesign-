# THEORY_FREEZE_v1.0 — Project P59 Frozen Theoretical Parameter Contract

**Status**: FROZEN (signed off by 59-A / 59-T)  
**Arithmetic Rule**: All coordinates, thresholds, kernel parameters, noise bounds, and ground-truth values are exact rational numbers (`fractions.Fraction`). Floating-point approximations are forbidden in verification.

---

## 1. T01 — 2D Origin Total-Force Estimation & Saturation Lower Bound (6 Cases)
- Domain: $\Omega = [-1, 1]^2$, $\sigma = 1$, kernel $K(x_i, x) = \frac{1}{1 + \|x_i - x\|_2^2}$.
- Sensor nodes ($N = 4$, budget $B = 4$): $\{(-1,-1), (1,-1), (-1,1), (1,1)\}$; squared distance to origin $(0,0)$ is $2$, so $s_i(F) = F / 3$.
- Saturating observation model: $y_i(F) = \min(1, F / (3 T_i))$, risk threshold $\tau = 1/2$.
- Threshold profiles:
  - `U-U`: $T = [1, 1, 1, 1]$ ($\sum T_i = 4$)
  - `H-S`: $T = [1/4, 1/4, 1/4, 13/4]$ ($\sum T_i = 4$)
- Frozen ground truths:
  - `T01_FULL_UU`: `U-U`, $[1/4, 6]$, $\delta = 1/50$, $R^* = 39/25$, witness $(72/25, 6)$, `FAIL` (`COLLISION`)
  - `T01_FULL_HS`: `H-S`, $[1/4, 6]$, $\delta = 1/50$, $R^* = 39/200$, witness $(18/25, 111/100)$, `PASS` (`SEPARATED`)
  - `T01_ZERO_NOISE_UU`: `U-U`, $[1/4, 6]$, $\delta = 0$, $R^* = 3/2$, witness $(3, 6)$, `FAIL` (`COLLISION`)
  - `T01_LOW_HS`: `H-S`, $[1/4, 7/10]$, $\delta = 1/50$, $R^* = 3/200$, witness $(1/4, 7/25)$, `PASS` (`SEPARATED`)
  - `T01_MID_NEG_UU`: `U-U`, $[1, 2]$, $\delta = 1/50$, $R^* = 3/50$, witness $(1, 28/25)$, `NEG_PASS` (`SEPARATED`)
  - `T01_MID_NEG_HS`: `H-S`, $[1, 2]$, $\delta = 1/50$, $R^* = 39/200$, witness $(1, 139/100)$, `NEG_FAIL` (`SEPARATED` vs $\tau=1/2$; mid-range degradation vs `U-U`)

---

## 2. T02 / T-R1.1 — Same-Aperture 2×2 Spatial Centroid Collision & High-Load Patch
- Common contract: $N = 6$, $B = 6$, $\sigma = 1$, $\delta = 1/50$, $2\delta = 1/25$, $\tau_c = 1/2$, $(2\tau_c)^2 = 1$; all sensor nodes lie strictly in $[-1, 1]^2$.
- Kernel & observation: $K(x_i, c) = \frac{1}{1 + \|x_i - c\|_2^2}$, $s_i(F, c) = F \cdot K(x_i, c)$, $y_i(F, c) = \min(1, s_i(F, c) / T_i)$.
- Node coordinates:
  - `UG-6`: `[(-1,-1), (0,-1), (1,-1), (-1,1), (0,1), (1,1)]`
  - `BIO-6`: `[(0,0), (4/5,0), (2/5,4/5), (-2/5,4/5), (-4/5,0), (0,-4/5)]`
- Thresholds (all $\sum T_i = 6$):
  - `UG-U` / `BIO-U`: `[1, 1, 1, 1, 1, 1]`
  - `BIO-H` (approved high-load separation patch): `[4/5, 2, 4/5, 4/5, 4/5, 4/5]`
  - `BIO-H-orig` (original reference thresholds): `[3/2, 9/10, 9/10, 9/10, 9/10, 9/10]`
- Verification targets:
  - **T-R1.1 High-load saturation separation**: $F = 5$, $c_A = (-3/5, 0)$, $c_B = (3/5, 0)$ ($d^2 = 36/25 > 1$). `UG-U` saturates all 6 channels to `1` (`linf = 0`, `COLLISION`); `BIO-H` node 1 `(4/5, 0)` reads `125/148` vs `1`, full-vector `linf = 23/148 > 1/25` (`SEPARATED`).
  - **Core region**: any two points with $\|c\|_2 \le 1/4$ satisfy $d^2 \le 1/4 < 1$.
  - **Corner negative result**: at $F = 1/2, c = (7/4, 7/4)$, `UG-6` corner node `(1, 1)` receives signal $s = 4/17$.

---

## 3. T03 (Two-Point Discrimination TPD) & T-R2 (Kernel Perturbation Propagation Bound)
- TPD model: $p_{\text{TP}} = F_0 \delta_{c_1} + F_0 \delta_{c_2}$ vs $p_{\text{SP}} = (2 F_0) \delta_{c_0}$, $c_0 = (c_1 + c_2)/2$.
  - $s_i^{\text{TP}} = F_0 K(x_i, c_1) + F_0 K(x_i, c_2)$, $y_i^{\text{TP}} = \min(1, s_i^{\text{TP}} / T_i)$.
  - $s_i^{\text{SP}} = 2 F_0 K(x_i, c_0)$, $y_i^{\text{SP}} = \min(1, s_i^{\text{SP}} / T_i)$.
- T03 benchmarks ($F_0 = 1/2$, $2\delta = 1/25$):
  - `T03_UG6_SHORT_COLLIDE`: $c_1 = (-1/5, 0)$, $c_2 = (1/5, 0)$, $c_0 = (0, 0)$ -> `UG-U` full-vector `linf = 1/102 <= 1/25` (`TPD_COLLISION`).
  - `T03_UG6_WIDE_SEP`: $c_1 = (-3/5, 0)$, $c_2 = (3/5, 0)$, $c_0 = (0, 0)$ -> `UG-U` node `(0, -1)` diff `9/118 > 1/25` (`TPD_SEPARATED`).
- T-R2 kernel perturbation propagation bound:
  - $\delta_{\text{eff}} = \delta + \frac{F_{\max} \varepsilon_K}{T_{\min}}$.
  - Check: $\delta = 1/50, F_{\max} = 6, T_{\min} = 9/10, \varepsilon_K = 1/100 \implies \delta_{\text{eff}} = 13/150$, $2\delta_{\text{eff}} = 13/75$.
