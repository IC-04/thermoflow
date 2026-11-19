"""Build and run cases of the inherited FVM-CD SIMPLER solver.

The FORTRAN solver is the numerical engine. This module only compiles a
solver + USER pair, writes the run-time input file, launches the executable
in an isolated directory, and reads its raw output arrays.
"""
from __future__ import annotations
import hashlib, pathlib, subprocess
import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
SOLVER_DIR = ROOT / "solvers/fvmcd"
FFLAGS = ["-std=legacy", "-fno-automatic", "-ffixed-line-length-none", "-O2"]


def build(user_file: pathlib.Path, solver_dir: pathlib.Path = SOLVER_DIR,
          extra_flags=()) -> pathlib.Path:
    """Compile solver+user into runs/_bin, cached by a hash of all sources."""
    srcs = [solver_dir / "FVM-CD-SOLVER-2D.FOR", solver_dir / "PARAM.FOR",
            solver_dir / "COMMON.FOR", pathlib.Path(user_file)]
    h = hashlib.sha256()
    for s in srcs:
        h.update(s.read_bytes())
    h.update(" ".join(FFLAGS + list(extra_flags)).encode())
    exe = ROOT / "runs/_bin" / f"{pathlib.Path(user_file).parent.name}-{h.hexdigest()[:12]}"
    if not exe.exists():
        exe.parent.mkdir(parents=True, exist_ok=True)
        r = subprocess.run(["gfortran", *FFLAGS, *extra_flags, "-I", str(solver_dir),
                            str(srcs[0]), str(srcs[3]), "-o", str(exe)],
                           capture_output=True, text=True)
        if r.returncode != 0:
            raise RuntimeError(f"build failed:\n{r.stderr}")
    return exe


def run(exe: pathlib.Path, workdir: pathlib.Path, inputs: list, timeout=3600):
    """Run exe in workdir with case.in built from `inputs` (one per line)."""
    workdir.mkdir(parents=True, exist_ok=True)
    (workdir / "case.in").write_text("\n".join(str(v) for v in inputs) + "\n")
    r = subprocess.run([str(exe)], cwd=workdir, capture_output=True, text=True,
                       timeout=timeout)
    (workdir / "run.log").write_text(r.stdout + r.stderr)
    if r.returncode != 0:
        raise RuntimeError(f"solver failed (exit {r.returncode}) in {workdir}:\n{r.stdout[-2000:]}{r.stderr[-2000:]}")
    return read_summary(workdir)


def read_summary(workdir):
    out = {}
    for line in (workdir / "summary.dat").read_text().splitlines():
        k, v = line.split()
        out[k] = float(v.replace("D", "E"))
    return out


def read_field(path):
    """Read 'x y value' triples written row by row; return x(1D), y(1D), F[iy, ix]."""
    a = np.loadtxt(path)
    if not np.all(np.isfinite(a)):
        raise ValueError(f"non-finite values in {path}")
    xs = np.unique(a[:, 0]); ys = np.unique(a[:, 1])
    F = a[:, 2].reshape(len(ys), len(xs))
    return xs, ys, F
