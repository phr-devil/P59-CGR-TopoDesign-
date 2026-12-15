"""Strict order-statistic fault separation metrics for P59 v4.0.

Explicitly distinguishes:
  - Nominal separation                  : d_(1)    (largest channel margin)
  - Fixed-channel k-fault separation    : d_(k+1)  (same unknown faulty channel across both hypotheses)
  - Arbitrary substitution k-fault sep. : d_(2k+1) (independent unknown fault sets across two hypotheses)
"""

from __future__ import annotations

from fractions import Fraction
from typing import Sequence

import numpy as np


def _order_stat_np(margins: np.ndarray, rank_1based: int) -> np.ndarray:
    """Return rank_1based-th largest value along axis=0 of margins shape (N, ...)."""
    n = margins.shape[0]
    if rank_1based < 1 or rank_1based > n:
        raise ValueError(f"rank {rank_1based} out of range for N={n}")
    sorted_asc = np.sort(margins, axis=0)
    return sorted_asc[n - rank_1based]


def nominal_sep_np(margins: np.ndarray) -> np.ndarray:
    return _order_stat_np(margins, 1)


def fixed_channel_fault_sep_np(margins: np.ndarray, k: int = 1) -> np.ndarray:
    return _order_stat_np(margins, k + 1)


def arbitrary_substitution_sep_np(margins: np.ndarray, k: int = 1) -> np.ndarray:
    return _order_stat_np(margins, 2 * k + 1)


def _order_stat_q(margins: Sequence[Fraction], rank_1based: int) -> Fraction:
    if rank_1based < 1 or rank_1based > len(margins):
        raise ValueError(f"rank {rank_1based} out of range for N={len(margins)}")
    s = sorted(margins, reverse=True)
    return s[rank_1based - 1]


def nominal_sep_q(margins: Sequence[Fraction]) -> Fraction:
    return _order_stat_q(margins, 1)


def fixed_channel_fault_sep_q(margins: Sequence[Fraction], k: int = 1) -> Fraction:
    return _order_stat_q(margins, k + 1)


def arbitrary_substitution_sep_q(margins: Sequence[Fraction], k: int = 1) -> Fraction:
    return _order_stat_q(margins, 2 * k + 1)
