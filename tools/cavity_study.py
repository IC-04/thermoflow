"""Lid-driven cavity verification of the inherited FVM-CD SIMPLER solver.

Acceptance targets (fixed before the runs, listed in docs/VERIFICATION.md):
  * Re=100 : max |u - u_Ghia| on the vertical centreline <= 0.01 U_lid (finest grid)
  * Re=1000: | |psi_min| - 0.1189366 | / 0.1189366 <= 3 %   (Botella & Peyret 1998,
             value as quoted in Erturk et al. 2005, Table 1)
  * normalised mass residual < 1e-8 at termination
"""
import json, pathlib, sys
import numpy as np
from scipy.interpolate import CubicSpline, RectBivariateSpline
from scipy.optimize import minimize

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import cdcase

ROOT = cdcase.ROOT
USER = ROOT / "cases/cd_cavity/USER.FOR"
def _read_csv(path):
    lines = [l for l in pathlib.Path(path).read_text().splitlines() if l and not l.startswith("#")]
    names = lines[0].split(",")
    data = np.array([[float(v) for v in l.split(",")] for l in lines[1:]])
    return {n: data[:, k] for k, n in enumerate(names)}


GHIA = _read_csv(ROOT / "benchmarks/ghia1982_tableI_u_centreline.csv")
PSI_BP_RE1000 = 0.1189366
GHIA_PSI = {100: 0.103423, 400: 0.113909, 1000: 0.117929}   # Ghia Table III (as commonly quoted; not used for acceptance)


def centreline_u(wd):
    xu, y, U = cdcase.read_field(wd / "u.dat")
    i = np.argmin(abs(xu - 0.5))
    assert abs(xu[i] - 0.5) < 1e-12, "need an even number of CVs so a u-face lies on x=0.5"
    return y, U[:, i]


def stream_function(wd):
    """psi at CV corners (XU, YV): psi = int_0^y u dy, exact sum over u-CV faces."""
    xu, y, U = cdcase.read_field(wd / "u.dat")
    yv = np.zeros(len(y) - 1)              # faces YV(2..M1)
    for j in range(1, len(y) - 1):         # interior centres Y(2..M2)
        yv[j] = 2 * y[j] - yv[j - 1]
    psi = np.zeros((len(yv), len(xu)))
    for j in range(1, len(y) - 1):
        psi[j] = psi[j - 1] + U[j] * (yv[j] - yv[j - 1])
    return xu, yv, psi


def psi_extremum(xu, yv, psi):
    k = np.unravel_index(np.argmin(psi), psi.shape)
    s = RectBivariateSpline(yv, xu, psi, kx=3, ky=3)
    res = minimize(lambda p: s(p[0], p[1])[0, 0], x0=[yv[k[0]], xu[k[1]]],
                   bounds=[(yv[k[0]-1], yv[k[0]+1]), (xu[k[1]-1], xu[k[1]+1])])
    return float(-res.fun), float(res.x[1]), float(res.x[0]), float(-psi[k])


def case(re, ncv, relax_uv, nrept=40000, tol=1e-10, kscheme=4):
    exe = cdcase.build(USER)
    wd = ROOT / f"runs/cavity/re{re}_n{ncv}_k{kscheme}"
    s = cdcase.run(exe, wd, [float(re), ncv, nrept, relax_uv, 1.0, 10,
                             f"{tol:.1e}".replace("e", "D"), kscheme])
    y, u = centreline_u(wd)
    cs = CubicSpline(y, u)
    col = {100: "Re100", 400: "Re400", 1000: "Re1000"}[re]
    yg, ug = GHIA["y"][1:-1], GHIA[col][1:-1]
    err = cs(yg) - ug
    psi_abs, xc, yc, psi_node = psi_extremum(*stream_function(wd))
    return dict(re=re, ncv=ncv, iterations=int(s["ITERATIONS"]), converged=bool(s["CONVERGED"]),
                resmass=s["RESMASS"], max_du_ghia=float(np.max(abs(err))),
                rms_du_ghia=float(np.sqrt(np.mean(err**2))),
                psi_min_abs=psi_abs, psi_centre=(xc, yc), psi_min_abs_node=psi_node)


def main():
    grids = [24, 48, 96]
    relax = {100: 0.7, 400: 0.6, 1000: 0.5}
    plan = [(re, n, k) for k in (4, 1) for re in (100, 400, 1000) for n in grids]
    plan += [(1000, n, 2) for n in grids]
    rows = []
    for re, n, k in plan:
        try:
            r = case(re, n, relax[re], kscheme=k)
        except (RuntimeError, ValueError) as e:   # record failures instead of hiding them
            r = dict(re=re, ncv=n, kscheme=k, failed=str(e)[-300:])
        r["kscheme"] = k
        rows.append(r)
    out = ROOT / "runs/cavity/results.json"
    out.write_text(json.dumps(rows, indent=1))
    print(f"{'K':>2} {'Re':>5} {'N':>4} {'iters':>6} {'conv':>5} {'resmass':>9} {'max|du|':>8} {'rms|du|':>8} {'|psi|min':>9} {'centre':>16}")
    for r in rows:
        if "failed" in r:
            print(f"{r['kscheme']:2d} {r['re']:5d} {r['ncv']:4d}  FAILED"); continue
        print(f"{r['kscheme']:2d} {r['re']:5d} {r['ncv']:4d} {r['iterations']:6d} {str(r['converged']):>5} {r['resmass']:9.1e} "
              f"{r['max_du_ghia']:8.4f} {r['rms_du_ghia']:8.4f} {r['psi_min_abs']:9.6f} "
              f"({r['psi_centre'][0]:.4f},{r['psi_centre'][1]:.4f})")
    # observed order on |psi_min| (r = 2, uniform grids; CV corners nest exactly)
    for k in (4, 1, 2):
        for re in (100, 400, 1000):
            f = [r.get("psi_min_abs") for r in rows if r["re"] == re and r["kscheme"] == k]
            if len(f) != 3 or None in f:
                continue
            e21, e32 = f[2] - f[1], f[1] - f[0]
            p = np.log(abs(e32 / e21)) / np.log(2)
            mono = (e21 * e32) > 0
            fext = f[2] + e21 / (2**p - 1)
            print(f"K={k} Re={re}: p={p:.2f} monotone={mono} Richardson |psi|_ext={fext:.6f}"
                  + (f"  fine-grid vs Botella-Peyret {100*(f[2]-PSI_BP_RE1000)/PSI_BP_RE1000:+.2f}%" if re == 1000 else ""))


if __name__ == "__main__":
    main()
