"""P59 v4.1 Single-Source-of-Truth Core Library (`src/p59_core`)."""

from src.p59_core.nfe_tracker import BudgetExhaustedError, NFETracker
from src.p59_core.forward_model import (
    R_SENS_F,
    R_SENS_Q,
    SENS_QUAD_Q,
    area_kernel_np,
    area_kernel_q,
    noise_bound_const_np,
    noise_bound_const_q,
    noise_bound_gain_np,
    noise_bound_gain_q,
    observe_np,
    observe_q,
    observe_two_point,
    observe_two_point_exact,
)
from src.p59_core.fault_metrics import (
    arbitrary_substitution_sep_np,
    arbitrary_substitution_sep_q,
    fixed_channel_fault_sep_np,
    fixed_channel_fault_sep_q,
    nominal_sep_np,
    nominal_sep_q,
)
from src.p59_core.bnb_certifier import (
    JointBnBResult,
    replay_all_leaves_exact,
    run_joint_fc_bnb,
    verify_split_tree_exact,
)

__all__ = [
    "BudgetExhaustedError",
    "NFETracker",
    "R_SENS_F",
    "R_SENS_Q",
    "SENS_QUAD_Q",
    "area_kernel_np",
    "area_kernel_q",
    "noise_bound_const_np",
    "noise_bound_const_q",
    "noise_bound_gain_np",
    "noise_bound_gain_q",
    "observe_np",
    "observe_q",
    "observe_two_point",
    "observe_two_point_exact",
    "nominal_sep_np",
    "nominal_sep_q",
    "fixed_channel_fault_sep_np",
    "fixed_channel_fault_sep_q",
    "arbitrary_substitution_sep_np",
    "arbitrary_substitution_sep_q",
    "JointBnBResult",
    "replay_all_leaves_exact",
    "run_joint_fc_bnb",
    "verify_split_tree_exact",
]
