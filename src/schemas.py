"""Standard data schemas for Project P59.

Zero third-party dependencies by design so that `verify_cert.py` can import
these schemas using only the Python standard library (`fractions.Fraction`,
`dataclasses`, `enum`, `json`, etc.).
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
from enum import Enum
from fractions import Fraction
import json
from typing import Any, Iterable, Literal, Optional, Sequence, Union


RationalLike = Union[Fraction, int, float, str]
KernelType = Literal["boussinesq", "gaussian", "fem_3d"]
ObservableType = Literal["uz", "sigma_zz"]
RiskMode = Literal["linear_gap", "safe_vs_danger"]


def to_fraction(value: RationalLike) -> Fraction:
    """Convert a rational-like value into an exact `fractions.Fraction`.

    For floats, `Fraction(value)` preserves the exact IEEE-754 binary rational
    representation without lossy decimal rounding.
    """
    if isinstance(value, Fraction):
        return value
    if isinstance(value, int):
        return Fraction(value)
    if isinstance(value, str):
        return Fraction(value.strip())
    if isinstance(value, float):
        return Fraction(value)
    raise TypeError(f"Unsupported rational-like value type: {type(value).__name__}")


def to_rational_str(value: RationalLike) -> str:
    """Serialize a rational-like value into canonical exact rational string form."""
    frac = to_fraction(value)
    if frac.denominator == 1:
        return str(frac.numerator)
    return f"{frac.numerator}/{frac.denominator}"


def vector_to_rational_strings(values: Iterable[RationalLike]) -> list[str]:
    """Serialize a 1D sequence of numbers into exact rational strings."""
    return [to_rational_str(v) for v in values]


def rational_strings_to_fractions(values: Sequence[str]) -> list[Fraction]:
    """Deserialize exact rational strings into `fractions.Fraction` objects."""
    return [Fraction(s.strip()) for s in values]


def matrix_to_rational_strings(
    matrix: Sequence[Sequence[RationalLike]],
) -> list[list[str]]:
    """Serialize a 2D matrix into exact rational strings."""
    return [vector_to_rational_strings(row) for row in matrix]


def rational_strings_to_matrix(
    matrix: Sequence[Sequence[str]],
) -> list[list[Fraction]]:
    """Deserialize a 2D matrix of exact rational strings into `Fraction` rows."""
    return [rational_strings_to_fractions(row) for row in matrix]


class CertStatus(str, Enum):
    """Exact certification status.

    Safety rule:
    - `COLLISION` and `SEPARATED` are only certified when `exact_verified=True`.
    - Any numerical ambiguity, unverified infeasibility, or verification failure
      MUST resolve to `UNRESOLVED`.
    """

    COLLISION = "COLLISION"
    SEPARATED = "SEPARATED"
    UNRESOLVED = "UNRESOLVED"


@dataclass
class KernelSpec:
    """Specification for elastic mechanical forward kernel `K` (shape: m x n)."""

    kernel_type: KernelType = "fem_3d"
    domain_size: tuple[float, float] = (0.04, 0.04)  # (Lx, Ly) in meters
    thickness: float = 0.005  # Finite elastic layer thickness H in meters
    youngs_modulus: float = 1.0e5  # Young's modulus E in Pascals
    poissons_ratio: float = 0.45  # Poisson's ratio nu in (-1, 0.5)

    # Analytical kernel parameters
    reg_eps: float = 1.0e-3  # Regularization length for Boussinesq kernel (m)
    sigma: float = 5.0e-3  # Spatial width for Gaussian decay kernel (m)
    amplitude: float = 1.0  # Amplitude multiplier for Gaussian kernel

    # Discretization & sensor/load geometry
    load_points: Optional[list[tuple[float, float]]] = None
    sensor_points: Optional[list[tuple[float, float, float]]] = None
    load_grid: tuple[int, int] = (5, 5)
    sensor_grid: tuple[int, int] = (4, 4)
    sensor_z: Optional[float] = None  # Default: H for uz, 0.0 for sigma_zz

    # 3D FEM mesh settings (used when kernel_type == "fem_3d")
    mesh_nx: int = 8
    mesh_ny: int = 8
    mesh_nz: int = 4

    # Observable convention
    observable: ObservableType = "uz"
    compressive_positive: bool = True

    def validate(self) -> None:
        if self.kernel_type not in ("boussinesq", "gaussian", "fem_3d"):
            raise ValueError(f"Unsupported kernel_type: {self.kernel_type}")
        lx, ly = self.domain_size
        if lx <= 0.0 or ly <= 0.0:
            raise ValueError(f"domain_size must be positive, got {self.domain_size}")
        if self.thickness <= 0.0:
            raise ValueError(f"thickness must be positive, got {self.thickness}")
        if self.youngs_modulus <= 0.0:
            raise ValueError(f"youngs_modulus must be positive, got {self.youngs_modulus}")
        if not (-1.0 < self.poissons_ratio < 0.5):
            raise ValueError(
                f"poissons_ratio must lie in (-1, 0.5), got {self.poissons_ratio}"
            )
        if self.reg_eps <= 0.0 and self.kernel_type == "boussinesq":
            raise ValueError("reg_eps must be positive for regularized boussinesq kernel")
        if self.sigma <= 0.0 and self.kernel_type == "gaussian":
            raise ValueError("sigma must be positive for gaussian kernel")
        if self.observable not in ("uz", "sigma_zz"):
            raise ValueError(f"Unsupported observable: {self.observable}")
        if self.kernel_type == "fem_3d":
            if self.mesh_nx < 1 or self.mesh_ny < 1 or self.mesh_nz < 1:
                raise ValueError("FEM mesh divisions must be >= 1")

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> "KernelSpec":
        d = dict(data)
        if "domain_size" in d and d["domain_size"] is not None:
            d["domain_size"] = tuple(d["domain_size"])
        if "load_grid" in d and d["load_grid"] is not None:
            d["load_grid"] = tuple(d["load_grid"])
        if "sensor_grid" in d and d["sensor_grid"] is not None:
            d["sensor_grid"] = tuple(d["sensor_grid"])
        if "load_points" in d and d["load_points"] is not None:
            d["load_points"] = [tuple(pt) for pt in d["load_points"]]
        if "sensor_points" in d and d["sensor_points"] is not None:
            d["sensor_points"] = [tuple(pt) for pt in d["sensor_points"]]
        return cls(**d)


@dataclass
class TaskRiskSpec:
    """Linear task-risk specification for collision certification.

    All scalar and vector bounds are stored as exact rational strings so both
    the floating-point candidate solver and the exact `Fraction` verifier
    consume identical, lossless problem definitions.

    Supported `mode` values:
    - `"linear_gap"`: task violation holds when `c^T (p1 - p2) >= risk_margin`.
    - `"safe_vs_danger"`: task violation holds when
      `c^T p1 <= safe_upper` AND `c^T p2 >= danger_lower` (with `danger_lower > safe_upper`).
    """

    mode: RiskMode = "linear_gap"
    risk_weights: list[str] = field(default_factory=list)  # exact rational strings for vector c
    total_load_min: str = "0"  # exact rational lower bound on sum(p_k)
    total_load_max: str = "1"  # exact rational upper bound on sum(p_k)
    risk_margin: Optional[str] = None  # required for mode == "linear_gap"
    safe_upper: Optional[str] = None  # required for mode == "safe_vs_danger"
    danger_lower: Optional[str] = None  # required for mode == "safe_vs_danger"
    description: str = ""

    @classmethod
    def from_numeric(
        cls,
        mode: RiskMode,
        risk_weights: Sequence[RationalLike],
        total_load_min: RationalLike = 0,
        total_load_max: RationalLike = 1,
        risk_margin: Optional[RationalLike] = None,
        safe_upper: Optional[RationalLike] = None,
        danger_lower: Optional[RationalLike] = None,
        description: str = "",
    ) -> "TaskRiskSpec":
        return cls(
            mode=mode,
            risk_weights=vector_to_rational_strings(risk_weights),
            total_load_min=to_rational_str(total_load_min),
            total_load_max=to_rational_str(total_load_max),
            risk_margin=None if risk_margin is None else to_rational_str(risk_margin),
            safe_upper=None if safe_upper is None else to_rational_str(safe_upper),
            danger_lower=None if danger_lower is None else to_rational_str(danger_lower),
            description=description,
        )

    def validate(self, n_loads: Optional[int] = None) -> None:
        if self.mode not in ("linear_gap", "safe_vs_danger"):
            raise ValueError(f"Unsupported TaskRiskSpec mode: {self.mode}")
        if not self.risk_weights:
            raise ValueError("risk_weights must be non-empty")
        if n_loads is not None and len(self.risk_weights) != n_loads:
            raise ValueError(
                f"len(risk_weights)={len(self.risk_weights)} does not match n_loads={n_loads}"
            )
        p_min = Fraction(self.total_load_min)
        p_max = Fraction(self.total_load_max)
        if p_min < 0 or p_max < p_min:
            raise ValueError(
                f"Invalid total load bounds: [{self.total_load_min}, {self.total_load_max}]"
            )
        if self.mode == "linear_gap":
            if self.risk_margin is None or Fraction(self.risk_margin) <= 0:
                raise ValueError("linear_gap mode requires positive risk_margin")
        elif self.mode == "safe_vs_danger":
            if self.safe_upper is None or self.danger_lower is None:
                raise ValueError("safe_vs_danger mode requires safe_upper and danger_lower")
            if Fraction(self.danger_lower) <= Fraction(self.safe_upper):
                raise ValueError("safe_vs_danger requires danger_lower > safe_upper")

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> "TaskRiskSpec":
        return cls(**data)


@dataclass
class CertificationResult:
    """Collision certification candidate or exact-verified certificate.

    All witness and dual multiplier vectors are serialized as exact rational
    strings (`"p/q"` or `"n"`) parseable by `fractions.Fraction`.
    """

    status: CertStatus
    exact_verified: bool = False
    candidate_status: Optional[CertStatus] = None
    p1_rational: Optional[list[str]] = None
    p2_rational: Optional[list[str]] = None
    dual_multipliers_rational: Optional[dict[str, list[str]]] = None
    epsilon_rational: str = "0"
    kappa_rational: Optional[list[str]] = None
    solver_info: dict[str, Any] = field(default_factory=dict)
    verification_log: dict[str, Any] = field(default_factory=dict)
    # Branch-tree dual certificate (exact rational strings); see src/verify_cert.py
    dual_certificate: Optional[dict[str, Any]] = None

    def get_p1_fractions(self) -> Optional[list[Fraction]]:
        if self.p1_rational is None:
            return None
        return rational_strings_to_fractions(self.p1_rational)

    def get_p2_fractions(self) -> Optional[list[Fraction]]:
        if self.p2_rational is None:
            return None
        return rational_strings_to_fractions(self.p2_rational)

    def get_dual_fractions(self) -> Optional[dict[str, list[Fraction]]]:
        if self.dual_multipliers_rational is None:
            return None
        return {
            key: rational_strings_to_fractions(vals)
            for key, vals in self.dual_multipliers_rational.items()
        }

    def to_dict(self) -> dict[str, Any]:
        data = asdict(self)
        data["status"] = self.status.value
        data["candidate_status"] = (
            None if self.candidate_status is None else self.candidate_status.value
        )
        return data

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> "CertificationResult":
        d = dict(data)
        d["status"] = CertStatus(d["status"])
        if d.get("candidate_status") is not None:
            d["candidate_status"] = CertStatus(d["candidate_status"])
        return cls(**d)

    def to_json(self, indent: int = 2) -> str:
        return json.dumps(self.to_dict(), indent=indent, ensure_ascii=False)

    @classmethod
    def from_json(cls, payload: str) -> "CertificationResult":
        return cls.from_dict(json.loads(payload))
