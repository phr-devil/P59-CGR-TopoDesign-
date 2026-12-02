"""Run00 Task 2: Local hardware, SciPy/HiGHS, PyTorch/CUDA, and FEM toolchain check."""

from __future__ import annotations

import datetime
import importlib
import importlib.metadata
import platform
import shutil
import subprocess
import sys
from pathlib import Path


FEM_CANDIDATES = [
    ("scikit-fem", "skfem"),
    ("sfepy", "sfepy"),
    ("fenics", "fenics"),
    ("dolfinx", "dolfinx"),
    ("fealpy", "fealpy"),
    ("meshio", "meshio"),
    ("gmsh", "gmsh"),
    ("trimesh", "trimesh"),
    ("pyvista", "pyvista"),
]


def probe_module(dist_name: str, import_name: str) -> str:
    try:
        mod = importlib.import_module(import_name)
        try:
            ver = importlib.metadata.version(dist_name)
        except importlib.metadata.PackageNotFoundError:
            ver = getattr(mod, "__version__", "installed (unknown version)")
        return f"INSTALLED ({ver})"
    except Exception as exc:
        return f"MISSING ({type(exc).__name__}: {exc})"


def probe_nvidia_smi() -> str:
    exe = shutil.which("nvidia-smi")
    if not exe:
        return "nvidia-smi not found on PATH"
    try:
        out = subprocess.check_output(
            [
                exe,
                "--query-gpu=index,name,memory.total,driver_version",
                "--format=csv,noheader",
            ],
            text=True,
            stderr=subprocess.STDOUT,
            timeout=10,
        ).strip()
        return out or "nvidia-smi returned empty output"
    except Exception as exc:
        return f"nvidia-smi failed: {exc}"


def probe_secondary_python(py_exe: Path) -> list[str]:
    if not py_exe.exists() or py_exe.resolve() == Path(sys.executable).resolve():
        return []
    code = (
        "import sys, json\n"
        "info = {'executable': sys.executable, 'python': sys.version.split()[0]}\n"
        "for name, mod in [('numpy','numpy'),('scipy','scipy'),('torch','torch'),('skfem','skfem')]:\n"
        "    try:\n"
        "        m = __import__(mod)\n"
        "        info[name] = getattr(m, '__version__', 'installed')\n"
        "    except Exception as e:\n"
        "        info[name] = f'MISSING ({type(e).__name__})'\n"
        "try:\n"
        "    import torch\n"
        "    info['cuda_available'] = bool(torch.cuda.is_available())\n"
        "    if torch.cuda.is_available():\n"
        "        props = torch.cuda.get_device_properties(0)\n"
        "        info['cuda_device'] = torch.cuda.get_device_name(0)\n"
        "        info['cuda_vram_bytes'] = int(props.total_memory)\n"
        "        info['cuda_vram_gib'] = round(props.total_memory / (1024**3), 3)\n"
        "except Exception:\n"
        "    info['cuda_available'] = False\n"
        "print(json.dumps(info))\n"
    )
    try:
        out = subprocess.check_output([str(py_exe), "-c", code], text=True, timeout=15).strip()
        return [f"Secondary Python detected ({py_exe}):", f"  {out}"]
    except Exception as exc:
        return [f"Secondary Python probe failed ({py_exe}): {exc}"]


def generate_report() -> str:
    lines: list[str] = []
    now = datetime.datetime.now().isoformat(timespec="seconds")
    lines.append("=" * 72)
    lines.append("P59 Run00 Environment & Toolchain Check Report")
    lines.append(f"Timestamp: {now}")
    lines.append("=" * 72)

    # 1. Python & OS
    lines.append("\n[1] Python & Platform")
    lines.append(f"  Executable : {sys.executable}")
    lines.append(f"  Python     : {sys.version}")
    lines.append(f"  Platform   : {platform.platform()}")

    # 2. NumPy & SciPy + HiGHS smoke test
    lines.append("\n[2] NumPy / SciPy / HiGHS")
    try:
        import numpy as np

        lines.append(f"  NumPy      : {np.__version__}")
    except Exception as exc:
        lines.append(f"  NumPy      : MISSING ({exc})")

    try:
        import scipy
        from scipy.optimize import linprog

        lines.append(f"  SciPy      : {scipy.__version__}")
        res = linprog(
            c=[-1.0, -2.0],
            A_ub=[[1.0, 1.0], [1.0, 0.0]],
            b_ub=[4.0, 3.0],
            bounds=[(0.0, None), (0.0, None)],
            method="highs",
        )
        ok = bool(res.success and abs(res.fun - (-8.0)) < 1e-12)
        lines.append(
            f"  HiGHS Smoke: {'PASS' if ok else 'FAIL'} "
            f"(success={res.success}, status={res.status}, fun={res.fun}, x={res.x.tolist() if res.x is not None else None})"
        )
    except Exception as exc:
        lines.append(f"  SciPy/HiGHS: ERROR ({exc})")

    # 3. PyTorch & RTX 4080 CUDA
    lines.append("\n[3] PyTorch & CUDA (RTX 4080)")
    lines.append(f"  nvidia-smi : {probe_nvidia_smi()}")
    try:
        import torch

        cuda_ok = bool(torch.cuda.is_available())
        lines.append(f"  PyTorch    : {torch.__version__}")
        lines.append(f"  CUDA Avail : {cuda_ok}")
        lines.append(f"  CUDA Build : {torch.version.cuda}")
        if cuda_ok:
            dev_count = torch.cuda.device_count()
            lines.append(f"  GPU Count  : {dev_count}")
            for i in range(dev_count):
                props = torch.cuda.get_device_properties(i)
                vram_gib = props.total_memory / (1024**3)
                lines.append(
                    f"  GPU[{i}]     : {torch.cuda.get_device_name(i)} | "
                    f"VRAM={props.total_memory} bytes ({vram_gib:.2f} GiB)"
                )
            # Minimal CUDA tensor smoke test
            x = torch.ones((4, 4), device="cuda")
            s = float((x @ x).sum().item())
            lines.append(f"  CUDA Smoke : PASS (sum(ones(4,4)@ones(4,4))={s})")
    except Exception as exc:
        lines.append(f"  PyTorch    : MISSING in current interpreter ({type(exc).__name__}: {exc})")

    # Check known alternate local Python interpreter if present
    alt_py = Path(r"C:\Users\user\AppData\Local\Programs\Python\Python39\python.exe")
    sec_lines = probe_secondary_python(alt_py)
    if sec_lines:
        lines.append("\n[3b] Alternate Local Python Interpreter Probe")
        lines.extend(f"  {ln}" for ln in sec_lines)

    # 4. FEM libraries
    lines.append("\n[4] FEM Libraries")
    for dist_name, import_name in FEM_CANDIDATES:
        lines.append(f"  {dist_name:<12}: {probe_module(dist_name, import_name)}")

    lines.append("\n" + "=" * 72)
    return "\n".join(lines) + "\n"


def main() -> None:
    report = generate_report()
    out_path = Path(__file__).resolve().parent / "env_report.txt"
    out_path.write_text(report, encoding="utf-8")
    print(report)
    print(f"Saved report to: {out_path}")


if __name__ == "__main__":
    main()
