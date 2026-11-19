"""Verification of the new CHT capability (cases/cht_channel/USER.FOR on the inherited SIMPLER solver).

Acceptance criteria were written down before the runs (docs/THERMOFLOW_PLAN.md):
  V1 composite-wall conduction (3 layers, k ratio ~370) vs exact solution:
       max |T - T_exact| / (T_max - T_top) <= 0.5 % on the medium grid, decreasing with refinement
  V2 laminar channel from rest: dp within 0.5 % of 12 mu U L / H^2 (plane Poiseuille)
  V3 thermally developed Nu, one wall at uniform flux, other adiabatic: within 1 % of 70/13
       (derived below, = 5.385 of Shah & London)
  V4 energy balance |Q_gen - Q_out| / Q_gen < 1e-6 for every converged run
  V5 interface heat-flux continuity (solid side vs fluid side) < 1e-6
"""
import json, pathlib, sys
from fractions import Fraction
import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import cht, gci  # noqa: E402

OUT = cht.ROOT / "runs/cht_verify"


def nu_one_wall_flux_exact():
    """Fully developed laminar flow between plates, uniform flux on y=0, y=H adiabatic.
    theta'' = 6 xi (1-xi) (scaled), theta'(0) = -1, theta'(1) = 0
      -> theta = xi^3 - xi^4/2 - xi + D;  Nu_Dh = 2 / (theta_w - theta_b)
    with theta_b = int 6 xi(1-xi) theta dxi. Exact rational arithmetic."""
    w = lambda n: Fraction(6, (n + 1) * (n + 2))   # int_0^1 6 xi(1-xi) xi^(n-1)... = 6(1/(n+1)-1/(n+2))
    m = lambda n: 6 * (Fraction(1, n + 2) - Fraction(1, n + 3))  # int 6 xi(1-xi) xi^n
    tb_minus_tw = m(3) - Fraction(1, 2) * m(4) - m(1)
    return Fraction(2) / (-tb_minus_tw)


# --------------------------------------------------------------------------- V1
def v1_composite(level):
    n = {"coarse": (10, (4, 8, 12)), "medium": (10, (8, 16, 24)), "fine": (10, (16, 32, 48))}[level]
    c = cht.baseline(xq1=0.0, xq2=0.02, xlen=0.02, umean=0.0, ktop=1, ttop=20.0, tin=20.0,
                     grid_counts=((0, n[0], 0), n[1]), pws=1.0, pwf=1.0, qtot=2000.0 * 0.02 / 0.05)
    m = cht.run(c, f"v1_composite_{level}", base=OUT)
    F = cht.load_fields(OUT / f"v1_composite_{level}")
    y, T = F["y"], F["T"][:, 5]
    qv = c["qtot"] / (c["xlen"] * c["tq"]); qs = qv * c["tq"]
    H, TS, TQ = c["hch"], c["ts"], c["tq"]
    T_fs = c["ttop"] + qs * H / c["k_f"]
    T_qw = T_fs + qs * (TS - TQ) / c["k_wall"]
    ex = np.where(y >= TS, c["ttop"] + qs * (TS + H - y) / c["k_f"],
         np.where(y >= TQ, T_fs + qs * (TS - y) / c["k_wall"],
                  T_qw + qv / (2 * c["k_src"]) * (TQ ** 2 - y ** 2)))
    inner = slice(1, len(y) - 1)
    err = np.max(np.abs(T[inner] - ex[inner])) / (ex.max() - c["ttop"])
    return dict(level=level, ny=int(sum(n[1])), rel_err=float(err), ebal=m["energy_imbalance"],
                T_max=float(T.max()), T_max_exact=float(ex.max()))


# --------------------------------------------------------------------------- V2 + V3
def v23_channel(level):
    nx, nyf = {"coarse": (60, 20), "medium": (90, 32), "fine": (100, 48)}[level]
    nheat = nx * 55 // 60
    c = cht.baseline(xq1=5.0, xq2=60.0, xlen=60.0, ts=0.0, hch=1.0, tq=0.0,
                     rho_f=1.0, mu_f=0.01, cp_f=1.0, k_f=0.01 / 0.7, umean=1.0, tin=0.0,
                     qtot=55.0, kinit=0, grid_counts=((nx - nheat, nheat, 0), (0, 0, nyf)),
                     pwf=1.3, nrept=60000, tol=1e-10)
    m = cht.run(c, f"v23_channel_{level}", base=OUT)
    F = cht.load_fields(OUT / f"v23_channel_{level}")
    x, T = F["x"], F["T"]
    qw = c["qtot"] / (c["xq2"] - c["xq1"])
    Tw = T[0, 1:-1]
    Tb = np.array(m["bulk"]["Tb"])
    xc = x[1:-1]
    nu = qw * 2 * c["hch"] / (c["k_f"] * (Tw - Tb))
    sel = (xc > 35.0) & (xc < 55.0)                      # developed, away from the outlet
    dp_exact = 12 * c["mu_f"] * c["umean"] * c["xlen"] / c["hch"] ** 2
    # velocity profile vs parabola at x = 30
    i = int(np.argmin(np.abs(F["xu"] - 30.0)))
    yy = F["y"][1:-1]; u = F["U"][1:-1, i]
    upar = 6 * c["umean"] * yy * (1 - yy)
    return dict(level=level, nx=nx, nyf=nyf, dp=m["dp"], dp_exact=dp_exact,
                dp_err=(m["dp"] - dp_exact) / dp_exact,
                u_err=float(np.max(np.abs(u - upar)) / (1.5 * c["umean"])),
                Nu_dev=float(np.mean(nu[sel])), Nu_spread=float(np.ptp(nu[sel])),
                ebal=m["energy_imbalance"], iterations=m["iterations"],
                nu_x=xc.tolist(), nu=nu.tolist())


def main():
    nu_ex = nu_one_wall_flux_exact()
    res = {"Nu_exact": float(nu_ex), "Nu_exact_fraction": str(nu_ex)}
    res["V1"] = [v1_composite(l) for l in ("coarse", "medium", "fine")]
    res["V23"] = [v23_channel(l) for l in ("coarse", "medium", "fine")]
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "results.json").write_text(json.dumps(res, indent=1))
    print("Nu exact =", nu_ex, "=", float(nu_ex))
    for r in res["V1"]:
        print(f"V1 {r['level']:6s} ny={r['ny']:3d} rel.err={r['rel_err']:.2e} ebal={r['ebal']:.1e}"
              f" Tmax={r['T_max']:.5f} exact={r['T_max_exact']:.5f}")
    for r in res["V23"]:
        print(f"V2/3 {r['level']:6s} dp err={100*r['dp_err']:+.3f}% u err={100*r['u_err']:.3f}% "
              f"Nu={r['Nu_dev']:.4f} ({100*(r['Nu_dev']/float(nu_ex)-1):+.2f}%) spread={r['Nu_spread']:.1e}"
              f" ebal={r['ebal']:.1e} it={r['iterations']}")


if __name__ == "__main__":
    main()
