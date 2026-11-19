"""Grid-refinement study for the inherited 1D conduction case (USER-1D-HC).

Only problem-definition values in the GRID entry (NDX, POWERX) are changed;
the solver and the physics of the supplied case are untouched.

Reference: k T'' = QG on 0<x<L, T(0)=TB, -k T'(L) = h (T(L)-TF)
(the solver source is SC = -QG, i.e. a uniform sink of strength QG).
The analytic solution is re-derived here independently of OUTPUTT.
"""
import pathlib, re, subprocess, sys, json
import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
SOLVER = ROOT / "solvers/fdm1d/SOLVER-FDM-1D-IMP-EXP.FOR"
INC = ROOT / "solvers/fdm1d"
TEMPLATE = ROOT / "cases/fdm1d_conduction_original/USER.FOR"
FFLAGS = ["-std=legacy", "-fno-automatic", "-O2"]

K, H, QG, TB, TF, L = 1.0, 1.0, 2.0, 100.0, 25.0, 1.0


def t_exact(x):
    bi = H * L / K
    c1 = (-(QG * L / K) * (1 + bi / 2) + (H / K) * (TF - TB)) / (1 + bi)
    return QG * x**2 / (2 * K) + c1 * x + TB


def build(workdir, precision):
    exe = workdir / "fdm1d"
    flags = FFLAGS + (["-fdefault-real-8"] if precision == "r8" else [])
    subprocess.run(["gfortran", *flags, "-I", str(INC), str(SOLVER),
                    str(workdir / "USER.FOR"), "-o", str(exe)],
                   check=True, capture_output=True)
    return exe


def run_case(ndx, powerx, precision, base):
    wd = base / f"{precision}_p{powerx}_n{ndx}"
    wd.mkdir(parents=True, exist_ok=True)
    src = TEMPLATE.read_bytes().decode()
    src, n1 = re.subn(r"(\n\tNDX=)\d+", rf"\g<1>{ndx}", src)
    src, n2 = re.subn(r"(\n\tPOWERX=)[-0-9.]+", rf"\g<1>{powerx}", src)
    assert n1 == 1 and n2 == 1
    (wd / "USER.FOR").write_bytes(src.encode())
    exe = build(wd, precision)
    r = subprocess.run([str(exe)], cwd=wd, capture_output=True, text=True, timeout=60)
    if r.returncode != 0:
        raise RuntimeError(f"run failed {wd}: {r.stderr}")
    data = np.loadtxt(wd / "1D-HEAT-CONDUCTION-QGEN.xls")
    x, t = data[:, 0], data[:, 1]
    if not np.all(np.isfinite(t)):
        raise RuntimeError(f"non-finite output in {wd}")
    # recompute x from the grid formula in double precision (file has 5 decimals)
    dd = np.arange(ndx + 1) / ndx
    xg = L * dd**powerx if powerx > 0 else L * (1 - (1 - dd) ** (-powerx))
    assert np.allclose(xg, x, atol=6e-6)
    e = t - t_exact(xg)
    return dict(ndx=ndx, powerx=powerx, precision=precision,
                dx_last=float(xg[-1] - xg[-2]),
                linf=float(np.max(np.abs(e))), e_wall=float(e[-1]))


def main():
    base = ROOT / "runs/fdm1d_refine"
    rows = []
    for precision in ("r4", "r8"):
        for powerx in (1.0, -1.3):
            for ndx in (10, 20, 40, 80, 100):   # NI=111 limits NDX to 110
                rows.append(run_case(ndx, powerx, precision, base))
    print(f"{'prec':4} {'POWERX':>6} {'NDX':>4} {'dx_L':>9} {'Linf':>11} {'order':>6}")
    prev = None
    for r in rows:
        p = ""
        if prev and prev["precision"] == r["precision"] and prev["powerx"] == r["powerx"]:
            p = f"{np.log(prev['linf']/r['linf'])/np.log(prev['dx_last']/r['dx_last']):6.3f}"
        print(f"{r['precision']:4} {r['powerx']:6} {r['ndx']:4d} {r['dx_last']:9.5f} {r['linf']:11.4e} {p:>6}")
        prev = r
    (base / "results.json").write_text(json.dumps(rows, indent=1))


if __name__ == "__main__":
    sys.exit(main())
