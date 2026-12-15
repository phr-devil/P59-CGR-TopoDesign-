"""Global Number-of-Function-Evaluations (NFE) tracker with strict pre-evaluation budget guard."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Optional


class BudgetExhaustedError(Exception):
    """Raised BEFORE running an evaluation that would exceed the hard NFE budget."""


@dataclass
class NFETracker:
    """Exact counter for forward model evaluations with hard pre-eval budget enforcement.

    Strictly separates:
      - `opt_nfe`: all forward state evaluations inside the optimization loop
                   (including any in-loop worst-margin checks), capped at `<= budget`.
      - `post_eval_nfe`: offline post-optimization evaluation calls (never counted
                         against the optimization budget).
    """

    budget: Optional[int] = None
    nfe_calls: int = 0
    opt_nfe: int = 0
    post_eval_nfe: int = 0
    stop_reason: str = "converged"
    history: list[tuple[int, float]] = field(default_factory=list)

    @property
    def nfe_state_evals(self) -> int:
        return self.opt_nfe

    def record(self, n_states: int = 1, is_post_eval: bool = False) -> None:
        n = int(n_states)
        if is_post_eval:
            self.post_eval_nfe += n
            return
        if self.budget is not None and (self.opt_nfe + n > self.budget):
            self.stop_reason = "budget_exhausted"
            raise BudgetExhaustedError(
                f"NFE budget exhausted before eval: opt_nfe={self.opt_nfe} + {n} > budget={self.budget}"
            )
        self.nfe_calls += 1
        self.opt_nfe += n

    def log_margin(self, worst_margin: float) -> None:
        self.history.append((self.opt_nfe, float(worst_margin)))

    def reset(self) -> None:
        self.nfe_calls = 0
        self.opt_nfe = 0
        self.post_eval_nfe = 0
        self.stop_reason = "converged"
        self.history.clear()
