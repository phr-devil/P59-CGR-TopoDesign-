"""Unit tests for P59 v4.1 core library (`src/p59_core/`).

Covers:
  1. Readout range [0, 1] & strict pre-evaluation NFE budget guard (N07);
  2. Two-point TPD mechanical superposition BEFORE clipping vs wrong clip-then-average (N06);
  3. Exact budget conservation & permutation invariance;
  4. Dual-mode fault order statistics (nominal d_(1), fixed d_(k+1), arbitrary d_(2k+1));
  5. Dual noise models (constant delta=0.02 & gain noise delta_i = 0.01 + 0.01/T_i);
  6. Full O(N) BnB split-tree disjointness, ordered symmetric volume == 256 (unordered 144),
     and full exact rational leaf replay (N01-N03);
  7. Exact rational reproduction of joint (F, c) counterexamples J16, J36, and J36-F.
"""

from __future__ import annotations

import json
import sys
import unittest
from fractions import Fraction
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.p59_core import (
    BudgetExhaustedError,
    NFETracker,
    arbitrary_substitution_sep_np,
    arbitrary_substitution_sep_q,
    fixed_channel_fault_sep_np,
    fixed_channel_fault_sep_q,
    noise_bound_const_np,
    noise_bound_const_q,
    noise_bound_gain_np,
    noise_bound_gain_q,
    nominal_sep_np,
    nominal_sep_q,
    observe_np,
    observe_q,
    observe_two_point,
    observe_two_point_exact,
    replay_all_leaves_exact,
    run_joint_fc_bnb,
    verify_split_tree_exact,
)

RUN10_JSON = ROOT / "runs" / "10_v3_continuous_bnb" / "run10_results.json"


class TestP59Core(unittest.TestCase):
    def test_readout_bounds_and_strict_nfe_budget_guard(self) -> None:
        X = np.array([[-0.5, -0.5], [0.5, -0.5], [-0.5, 0.5], [0.5, 0.5]])
        T = np.array([0.5, 1.0, 1.0, 1.5])
        pts = np.array([[0.0, 0.0], [1.0, 1.0], [-1.0, 0.5]])
        tracker = NFETracker(budget=6)
        for mode in ("hard", "soft"):
            Y = observe_np(X, T, 5.0, pts, mode=mode, tracker=tracker)
            self.assertEqual(Y.shape, (4, 3))
            self.assertTrue(np.all(Y >= 0.0) and np.all(Y <= 1.0))
        self.assertEqual(tracker.opt_nfe, 6)
        # Next opt eval must raise BEFORE incrementing opt_nfe
        with self.assertRaises(BudgetExhaustedError):
            observe_np(X, T, 5.0, pts, mode="hard", tracker=tracker)
        self.assertEqual(tracker.opt_nfe, 6)
        self.assertEqual(tracker.stop_reason, "budget_exhausted")
        # Post-eval call is tracked separately and does not raise
        observe_np(X, T, 5.0, pts, mode="hard", tracker=tracker, is_post_eval=True)
        self.assertEqual(tracker.post_eval_nfe, 3)

    def test_two_point_tpd_superposition_before_clipping(self) -> None:
        """[N06] Construct an over-saturation case where superpose-then-clip != clip-then-average."""
        # Sensor at (0, 0) with T=0.5, F_total=1.0, c1=(0, 0), c2=(1, 0):
        # Single-point at c1 gives F_total*K(c1)/T ~ 1.0*1.0/0.5 = 2.0 (clips to 1.0!).
        # Wrong clip-then-average: 0.5*clip(2.0) + 0.5*clip(1.0) = 0.5*1.0 + 0.5*1.0 = 1.0.
        # Correct superpose-then-clip: clip(0.5*1.0*(K(c1)+K(c2))/0.5) = clip(1.0 + 0.5) = 1.0,
        # so choose T=0.8:
        #   F*K1/T ~ 1.0/0.8 = 1.25 -> clips to 1.0; F*K2/T ~ 0.5/0.8 = 0.625 -> wrong avg = 0.8125.
        #   Correct superpose-then-clip: 0.5*(1.0 + 0.5)/0.8 = 0.9375 != 0.8125!
        X = np.array([[0.0, 0.0]])
        T = np.array([0.8])
        c1 = np.array([[0.0, 0.0]])
        c2 = np.array([[1.0, 0.0]])
        y_correct = observe_two_point(X, T, 1.0, c1, c2, mode="hard", r_sens=0.0)[0, 0]
        y_wrong = 0.5 * observe_np(X, T, 1.0, c1, mode="hard", r_sens=0.0)[0, 0] + 0.5 * observe_np(X, T, 1.0, c2, mode="hard", r_sens=0.0)[0, 0]
        self.assertAlmostEqual(y_correct, 0.9375, places=12)
        self.assertAlmostEqual(y_wrong, 0.8125, places=12)
        self.assertNotAlmostEqual(y_correct, y_wrong, places=3)

        # Exact rational check
        y_q = observe_two_point_exact([(Fraction(0), Fraction(0))], [Fraction(4, 5)], Fraction(1), (Fraction(0), Fraction(0)), (Fraction(1), Fraction(0)), mode="hard", r_sens=Fraction(0))[0]
        self.assertEqual(y_q, Fraction(15, 16))

    def test_budget_and_permutation_invariance(self) -> None:
        coords = [(Fraction(-1, 2), Fraction(0)), (Fraction(1, 2), Fraction(0)), (Fraction(0), Fraction(1, 2)), (Fraction(0), Fraction(-1, 2))]
        thr = [Fraction(1, 2), Fraction(3, 2), Fraction(1), Fraction(1)]
        self.assertEqual(sum(thr, Fraction(0)), Fraction(4))

        cA, cB = (Fraction(-3, 5), Fraction(0)), (Fraction(3, 5), Fraction(0))
        yA = observe_q(coords, thr, Fraction(5), cA, mode="hard")
        yB = observe_q(coords, thr, Fraction(5), cB, mode="hard")
        d1 = nominal_sep_q([abs(a - b) for a, b in zip(yA, yB)])

        perm = [2, 0, 3, 1]
        yA_p = observe_q([coords[i] for i in perm], [thr[i] for i in perm], Fraction(5), cA, mode="hard")
        yB_p = observe_q([coords[i] for i in perm], [thr[i] for i in perm], Fraction(5), cB, mode="hard")
        d1_p = nominal_sep_q([abs(a - b) for a, b in zip(yA_p, yB_p)])
        self.assertEqual(d1, d1_p)

    def test_dual_mode_fault_order_statistics(self) -> None:
        diffs_q = [Fraction(1, 10), Fraction(1, 2), Fraction(1, 5), Fraction(3, 10), Fraction(1, 100)]
        self.assertEqual(nominal_sep_q(diffs_q), Fraction(1, 2))
        self.assertEqual(fixed_channel_fault_sep_q(diffs_q, k=1), Fraction(3, 10))
        self.assertEqual(arbitrary_substitution_sep_q(diffs_q, k=1), Fraction(1, 5))

        arr = np.array([[0.1, 0.9], [0.5, 0.2], [0.2, 0.8], [0.3, 0.4], [0.01, 0.05]])
        np.testing.assert_allclose(nominal_sep_np(arr), [0.5, 0.9])
        np.testing.assert_allclose(fixed_channel_fault_sep_np(arr, k=1), [0.3, 0.8])
        np.testing.assert_allclose(arbitrary_substitution_sep_np(arr, k=1), [0.2, 0.4])

    def test_dual_noise_models(self) -> None:
        T = np.array([0.5, 1.0, 2.0])
        np.testing.assert_allclose(noise_bound_const_np(T), [0.02, 0.02, 0.02])
        np.testing.assert_allclose(noise_bound_gain_np(T), [0.03, 0.02, 0.015])
        Tq = [Fraction(1, 2), Fraction(1), Fraction(2)]
        self.assertEqual(noise_bound_const_q(Tq), [Fraction(1, 50)] * 3)
        self.assertEqual(noise_bound_gain_q(Tq), [Fraction(3, 100), Fraction(1, 50), Fraction(3, 200)])

    def test_bnb_full_tree_disjointness_ordered_vol256_and_leaf_replay(self) -> None:
        coords_q = [(Fraction(-4, 5), Fraction(-4, 5)), (Fraction(4, 5), Fraction(-4, 5)), (Fraction(-4, 5), Fraction(4, 5)), (Fraction(4, 5), Fraction(4, 5))]
        thr_q = [Fraction(3, 5), Fraction(3, 5), Fraction(7, 5), Fraction(7, 5)]
        X = np.array([[float(x), float(y)] for x, y in coords_q])
        T = np.array([float(t) for t in thr_q])
        res = run_joint_fc_bnb(X, T, F_range=(1.0, 5.0), mode="hard", max_depth=4, record_tree=True)

        tree_audit = verify_split_tree_exact(res.root_pairs, res.split_tree, res.all_leaves)
        self.assertEqual(tree_audit["ordered_vol6"], Fraction(256))
        self.assertEqual(tree_audit["unordered_vol6"], Fraction(144))
        self.assertTrue(tree_audit["all_disjoint_by_tree_induction"])

        replay_counts = replay_all_leaves_exact(coords_q, thr_q, res.all_leaves, mode="hard", noise_model="const")
        self.assertEqual(sum(replay_counts.values()), len(res.all_leaves))
        self.assertAlmostEqual(
            res.certified_sep_rate + res.unresolved_rate + res.collision_witnessed_leaf_fraction,
            1.0,
            places=5,
        )

    def test_reproduce_joint_counterexamples_J16_J36_J36F(self) -> None:
        r10 = json.loads(RUN10_JSON.read_text(encoding="utf-8"))
        two_delta = Fraction(1, 25)

        c16 = r10["certified_models"]["CGR-16-v3"]["config"]
        pts16 = [(Fraction(x), Fraction(y)) for x, y in c16["coords"]]
        thr16 = [Fraction(t) for t in c16["thresholds"]]
        y16_p = observe_q(pts16, thr16, Fraction(2), (Fraction(0), Fraction(0)), mode="hard")
        y16_q = observe_q(pts16, thr16, Fraction(4), (Fraction(-1), Fraction(0)), mode="hard")
        self.assertLessEqual(nominal_sep_q([abs(a - b) for a, b in zip(y16_p, y16_q)]), two_delta)

        c36 = r10["certified_models"]["CGR-36-v3"]["config"]
        pts36 = [(Fraction(x), Fraction(y)) for x, y in c36["coords"]]
        thr36 = [Fraction(t) for t in c36["thresholds"]]
        y36_p = observe_q(pts36, thr36, Fraction(3), (Fraction(1, 5), Fraction(-3, 5)), mode="hard")
        y36_q = observe_q(pts36, thr36, Fraction(4), (Fraction(3, 5), Fraction(-1)), mode="hard")
        self.assertLessEqual(nominal_sep_q([abs(a - b) for a, b in zip(y36_p, y36_q)]), two_delta)

        y36f_p = observe_q(pts36, thr36, Fraction(4), (Fraction(-2, 5), Fraction(-1)), mode="hard")
        y36f_q = observe_q(pts36, thr36, Fraction(5), (Fraction(-2, 5), Fraction(-1)), mode="hard")
        diffs_36f = [abs(a - b) for a, b in zip(y36f_p, y36f_q)]
        self.assertGreater(nominal_sep_q(diffs_36f), two_delta)
        self.assertLessEqual(fixed_channel_fault_sep_q(diffs_36f, k=1), two_delta)


if __name__ == "__main__":
    unittest.main()
