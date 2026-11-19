"""de Vahl Davis (1983) natural-convection benchmark with the inherited FVM-CD SIMPLER solver.

Acceptance targets (fixed before running; listed in docs/VERIFICATION.md):
  mean Nu within 1 % (Ra <= 1e5) / 2 % (Ra = 1e6) of Table V, and u_max, w_max within 2 %,
  using the finest grid or the GCI-extrapolated value, with GCI reported on 3 grids.
"""
import json, pathlib, sys
import numpy as np
from scipy.interpolate import CubicSpline, RectBivariateSpline
from scipy.optimize import minimize_scalar, minimize

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import cdcase, gci

ROOT = cdcase.ROOT
USER = ROOT / "cases/cd_natconv/USER.FOR"


def read_ref():
    lines = [l for l in (ROOT / "benchmarks/devahldavis1983_tableV.csv").read_text().splitlines()
             if l and not l.startswith("#")]
    cols = lines[0].split(",")[1:]
    ref = {}
    for l in lines[1:]:
        k, *v = l.split(",")
        ref[k] = {c: (float(x) if x else None) for c, x in zip(cols, v)}
    return ref, {1e3: "Ra1e3", 1e4: "Ra1e4", 1e5: "Ra1e5", 1e6: "Ra1e6"}


def faces_from_nodes(xn):
    """Practice-B grid: xn = [boundary, centres..., boundary] -> faces XU(2..L1)."""
    f = np.zeros(len(xn) - 1)
    for i in range(1, len(xn) - 1):
        f[i] = 2 * xn[i] - f[i - 1]
    return f


def spline_max(xs, fs):
    """Maximum of a cubic spline through (xs, fs), searched only between the neighbours of the
    discrete maximum (a global bounded search can lock onto a spurious local maximum)."""
    cs = CubicSpline(xs, fs)
    k = int(np.argmax(fs))
    lo, hi = xs[max(k - 1, 0)], xs[min(k + 1, len(xs) - 1)]
    r = minimize_scalar(lambda s: -cs(s), bounds=(lo, hi), method="bounded",
                        options={"xatol": 1e-10})
    return float(cs(r.x)), float(r.x)


def postprocess(wd):
    x, y, T = cdcase.read_field(wd / "t.dat")          # T[j, i], incl. boundary nodes
    xu, yc, U = cdcase.read_field(wd / "u.dat")        # U[j, i] at (XU(i), Y(j))
    xc, yv, V = cdcase.read_field(wd / "v.dat")        # V[j, i] at (X(i), YV(j))
    xf, yf = faces_from_nodes(x), faces_from_nodes(y)
    dyc = np.diff(yf)                                   # YCV of interior cells j=2..M2
    jin = slice(1, len(y) - 1)
    # wall heat flux exactly as the solver discretises it: GAM*(T1-T2)/XDIF(2), GAM=1
    q_hot = (T[jin, 0] - T[jin, 1]) / (x[1] - x[0])
    q_cold = (T[jin, -2] - T[jin, -1]) / (x[-1] - x[-2])
    Nu0, Nu1 = float(np.sum(q_hot * dyc)), float(np.sum(q_cold * dyc))
    # local hot-wall Nu: extrema by spline through cell-centre values
    yy = y[jin]
    nu_max, nu_max_z = spline_max(yy, q_hot)
    nu_min, nu_min_z = spline_max(yy, -q_hot)
    nu_min = -nu_min
    # vertical mid-plane x = 0.5 (a u-face): u_max and psi_mid
    ic = int(np.argmin(abs(xu - 0.5))); assert abs(xu[ic] - 0.5) < 1e-12
    ucol = U[:, ic]                                    # at y incl. walls (u=0)
    umax, zu = spline_max(yc, ucol)
    jc = int(np.argmin(abs(yf - 0.5))); assert abs(yf[jc] - 0.5) < 1e-12
    psi_mid = float(np.sum(U[1:jc + 1, ic] * dyc[:jc]))
    # horizontal mid-plane y = 0.5 (a v-face): w_max
    jv = int(np.argmin(abs(yv - 0.5))); assert abs(yv[jv] - 0.5) < 1e-12
    wmax, xw = spline_max(xc, V[jv, :])
    # Nu on vertical mid-plane: int (u T - dT/dx) dy at x = 0.5 face (central interpolation)
    iw = int(np.searchsorted(x, 0.5)) - 1               # last cell centre left of the x=0.5 face
    Tf = 0.5 * (T[jin, iw] + T[jin, iw + 1])
    dTdx = (T[jin, iw + 1] - T[jin, iw]) / (x[iw + 1] - x[iw])
    Nu_half = float(np.sum((U[jin, ic] * Tf - dTdx) * dyc))
    return dict(Nu_mean=Nu0, Nu_cold=Nu1, balance=(Nu0 - Nu1) / Nu0, Nu_half=Nu_half,
                Nu_max=nu_max, Nu_max_z=nu_max_z, Nu_min=nu_min, Nu_min_z=nu_min_z,
                u_max=umax, u_max_z=zu, w_max=wmax, w_max_x=xw, psi_mid=abs(psi_mid))


def case(ra, ncv, power, kscheme, relax=(0.6, 1.0, 0.9), nrept=80000, tol=1e-9):
    exe = cdcase.build(USER)
    wd = ROOT / f"runs/natconv/ra{ra:.0e}_n{ncv}_p{power}_k{kscheme}"
    s = cdcase.run(exe, wd, [f"{ra:.6e}".replace("e", "D"), "0.71D0", ncv, power, nrept,
                             relax[0], relax[1], relax[2], 10, f"{tol:.1e}".replace("e", "D"), kscheme])
    if not s["CONVERGED"]:
        raise RuntimeError(f"not converged in {nrept} iterations: {wd}")
    out = postprocess(wd)
    out.update(ra=ra, ncv=ncv, power=power, kscheme=kscheme, iterations=int(s["ITERATIONS"]),
               resmass=s["RESMASS"], relax=relax)
    return out


def main():
    ref, col = read_ref()
    grids = [40, 60, 90]                 # r = 1.5, same wall-clustering mapping on every grid
    schemes = [int(a) for a in sys.argv[1:]] or [4, 1]
    rows = []
    for k in schemes:
        for ra in (1e3, 1e4, 1e5, 1e6):
            for n in grids:
                for relax in ((0.6, 1.0, 0.9), (0.4, 1.0, 0.7), (0.3, 0.8, 0.5)):
                    try:
                        rows.append(case(ra, n, 1.5, k, relax)); break
                    except (RuntimeError, ValueError) as e:
                        print(f"  K={k} Ra={ra:.0e} N={n} relax={relax}: {str(e).splitlines()[-1][:120]}")
                else:
                    rows.append(dict(ra=ra, ncv=n, kscheme=k, failed=True))
    (ROOT / "runs/natconv").mkdir(parents=True, exist_ok=True)
    (ROOT / f"runs/natconv/results_k{'-'.join(map(str, schemes))}.json").write_text(json.dumps(rows, indent=1))
    qs = ["Nu_mean", "u_max", "w_max", "psi_mid", "Nu_max"]
    for k in schemes:
        print(f"\n=== KSCHEME={k} ===")
        for ra in (1e3, 1e4, 1e5, 1e6):
            rr = [r for r in rows if r["ra"] == ra and r["kscheme"] == k]
            if any(r.get("failed") for r in rr):
                print(f"Ra={ra:.0e}: a grid FAILED"); continue
            refc = col[ra]
            print(f"Ra={ra:.0e}  iters={[r['iterations'] for r in rr]}  heat-balance={[f'{r['balance']:.1e}' for r in rr]}")
            for q in qs:
                f = [r[q] for r in rr]
                g = gci.gci(f[2], f[1], f[0], 1 / grids[2], 1 / grids[1], 1 / grids[0])
                refv = ref[{"Nu_mean": "Nu_mean", "u_max": "u_max", "w_max": "w_max", "psi_mid": "psi_mid_abs", "Nu_max": "Nu_max"}[q]][refc]
                print(f"   {q:8s} {f[0]:9.4f} {f[1]:9.4f} {f[2]:9.4f} | p={g['p']:5.2f} ext={g['phi_ext']:9.4f} "
                      f"GCI={100*g['gci_fine']:5.2f}% | ref={refv:8.3f} fine err={100*(f[2]-refv)/refv:+6.2f}% "
                      f"ext err={100*(g['phi_ext']-refv)/refv:+6.2f}%{' OSC' if g['oscillatory'] else ''}")


if __name__ == "__main__":
    main()
