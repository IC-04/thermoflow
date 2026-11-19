"""ThermoFlow: driver and post-processing for the conjugate-heat-transfer (CHT) case.

The FORTRAN solver (inherited FVM-CD SIMPLER code + new USER module cases/cht_channel/USER.FOR)
does all numerics. This module only:
  * turns an engineering configuration (dict, SI units) into case.in,
  * runs the executable in its own directory (via cdcase),
  * computes engineering metrics from the raw field files.

Conventions: 2D model, all extensive quantities are per metre of channel width (depth).
"""
from __future__ import annotations
import json, math, pathlib, sys, time
import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import cdcase  # noqa: E402

ROOT = cdcase.ROOT
USER = ROOT / "cases/cht_channel/USER.FOR"
RUNS = ROOT / "runs/cht"

# ----------------------------------------------------------------------------- coolant data
def coolant_props(t_c: float, fluid: str = "INCOMP::MEG-50%") -> dict:
    """Density, cp, k, mu of the coolant at t_c (deg C) from CoolProp (independent data source).
    MEG-50% = 50 % (mass) ethylene glycol / water, CoolProp incompressible-fluid library."""
    import CoolProp.CoolProp as CP
    tk, p = t_c + 273.15, 2e5
    return {k: CP.PropsSI(c, "T", tk, "P", p, fluid)
            for k, c in (("rho", "D"), ("cp", "C"), ("k", "L"), ("mu", "V"))}


def vogel_fit(t_lo=40.0, t_hi=140.0, fluid="INCOMP::MEG-50%"):
    """Least-squares Vogel fit mu = A exp(B/(T - C)) (T in K) to CoolProp data; returns A, B, C, max rel err."""
    from scipy.optimize import curve_fit
    ts = np.linspace(t_lo, t_hi, 41)
    mu = np.array([coolant_props(t, fluid)["mu"] for t in ts])
    f = lambda T, lnA, B, C: lnA + B / (T - C)
    (lnA, B, C), _ = curve_fit(f, ts + 273.15, np.log(mu), p0=(-10.0, 600.0, 150.0), maxfev=20000)
    err = np.max(np.abs(np.exp(f(ts + 273.15, lnA, B, C)) / mu - 1))
    return math.exp(lnA), B, C, float(err)


# ----------------------------------------------------------------------------- configuration
ENVELOPE = 6.0e-3          # fixed jacket-wall + channel build height (m): TS + HCH
GRIDS = {                  # (NX1, NX2, NX3), (NYQ, NYS, NYF)
    "coarse": ((12, 24, 12), (4, 8, 26)),
    "medium": ((17, 34, 17), (6, 11, 36)),
    "fine":   ((25, 50, 25), (8, 16, 52)),
}

def baseline(**over) -> dict:
    """Baseline design. Every number is a representative engineering value, stated in the docs."""
    tin = 50.0
    pr = coolant_props(tin)
    c = dict(
        xq1=0.025, xq2=0.075, xlen=0.100,          # heated span 50 mm in a 100 mm channel
        tq=1.5e-3, hch=2.0e-3,                     # source layer thickness, channel height
        grid="medium", pws=1.3, pwf=1.5,
        qtot=2000.0,                               # W per m width  (= 4 W/cm^2 over the heated span)
        k_src=25.0, rhoc_src=7650 * 470.0,         # heat-generating block: laminated-steel-like
        k_wall=150.0, rhoc_wall=2700 * 900.0,      # housing wall: cast aluminium (representative)
        rho_f=pr["rho"], cp_f=pr["cp"], k_f=pr["k"], mu_f=pr["mu"],
        kmu=0, va=0.0, vb=0.0, vc=0.0,
        umean=0.25, tin=tin, ktop=0, ttop=0.0, kinit=1,
        nrept=40000, rlx_uv=0.7, rlx_p=1.0, rlx_t=1.0, ntswp=6, kscheme=4,
        tol=1e-9, ntstep=0, dtt=1.0, nsnap=0, load=[(0.0, 1.0)],
    )
    c.update(over)
    if "ts" not in over:
        c["ts"] = ENVELOPE - c["hch"]
    return c


def _case_in(c: dict) -> list[str]:
    c = {k: (float(v) if isinstance(v, np.floating) else v) for k, v in c.items()}
    (nx1, nx2, nx3), (nyq, nys, nyf) = c.get("grid_counts") or GRIDS[c["grid"]]
    L = [
        f"{c['xq1']!r} {c['xq2']!r} {c['xlen']!r}   XQ1 XQ2 XLEN",
        f"{nx1} {nx2} {nx3}   NX1 NX2 NX3",
        f"{c['tq']!r} {c['ts']!r} {c['hch']!r}   TQ TS HCH",
        f"{nyq} {nys} {nyf}   NYQ NYS NYF",
        f"{c['pws']!r} {c['pwf']!r}   PWS PWF",
        f"{c['qtot']!r}   QTOT",
        f"{c['k_src']!r} {c['rhoc_src']!r}   CONDQ RHOCQ",
        f"{c['k_wall']!r} {c['rhoc_wall']!r}   CONDS RHOCS",
        f"{c['rho_f']!r} {c['cp_f']!r} {c['k_f']!r} {c['mu_f']!r}   RHOF CPF CONDF VISF",
        f"{c['kmu']} {c['va']!r} {c['vb']!r} {c['vc']!r}   KMU VA VB VC",
        f"{c['umean']!r} {c['tin']!r}   UMEAN TIN",
        f"{c['ktop']} {c['ttop']!r}   KTOP TTOP",
        f"{c['kinit']}   KINIT",
        f"{c['nrept']} {c['rlx_uv']!r} {c['rlx_p']!r} {c['rlx_t']!r} {c['ntswp']} {c['kscheme']}   NREPT RLXUV RLXP RLXT NTSWP KSCHEME",
        f"{c['tol']!r}   TOL",
        f"{c['ntstep']} {c['dtt']!r} {c['nsnap']}   NTSTEP DTT NSNAP",
        f"{len(c['load'])}   NLOAD",
    ] + [f"{t!r} {f!r}" for t, f in c["load"]]
    return [l.replace("e-", "D-").replace("e+", "D+") if False else l for l in L]


def run(c: dict, name: str, base: pathlib.Path = RUNS, force=False) -> dict:
    """Run one configuration (cached on identical case.in) and return its metrics."""
    wd = base / name
    lines = _case_in(c)
    txt = "\n".join(lines) + "\n"
    exe = cdcase.build(USER)
    if (not force and (wd / "metrics.json").exists() and (wd / "case.in").exists()
            and (wd / "case.in").read_text() == txt and (wd / "exe.txt").exists()
            and (wd / "exe.txt").read_text() == exe.name):
        return json.loads((wd / "metrics.json").read_text())
    for f in wd.glob("snap_*.dat"):
        f.unlink()
    t0 = time.perf_counter()
    s = cdcase.run(exe, wd, lines)
    wall = time.perf_counter() - t0
    if s["CONVERGED"] != 1:
        raise RuntimeError(f"{name}: steady solution not converged in {int(s['ITERATIONS'])} iterations")
    if c["ntstep"] and s["NFAILT"] > 0:
        raise RuntimeError(f"{name}: {int(s['NFAILT'])} time steps did not converge")
    m = postprocess(wd, c)
    m.update(summary=s, runtime_s=wall, config={k: v for k, v in c.items()})
    (wd / "metrics.json").write_text(json.dumps(m, indent=1))
    (wd / "exe.txt").write_text(exe.name)
    return m


# ----------------------------------------------------------------------------- post-processing
def faces_from_nodes(xn):
    f = np.zeros(len(xn) - 1)
    for i in range(1, len(xn) - 1):
        f[i] = 2 * xn[i] - f[i - 1]
    return f


def load_fields(wd: pathlib.Path) -> dict:
    x, y, T = cdcase.read_field(wd / "t.dat")
    xu, _, U = cdcase.read_field(wd / "u.dat")
    _, yv, V = cdcase.read_field(wd / "v.dat")
    xp, yp, P = cdcase.read_field(wd / "p.dat")
    g = np.loadtxt(wd / "geom.dat")
    shp = (len(y), len(x))
    return dict(x=x, y=y, T=T, xu=xu, U=U, yv=yv, V=V, xp=xp, yp=yp, P=P,
                solid=g[:, 2].reshape(shp).astype(bool), k=g[:, 3].reshape(shp),
                rhoc=g[:, 4].reshape(shp), qv=g[:, 5].reshape(shp), mu=g[:, 6].reshape(shp),
                xf=faces_from_nodes(x), yf=faces_from_nodes(y))


def postprocess(wd: pathlib.Path, c: dict) -> dict:
    F = load_fields(wd)
    x, y, T, solid = F["x"], F["y"], F["T"], F["solid"]
    xf, yf = F["xf"], F["yf"]
    dx, dy = np.diff(xf), np.diff(yf)              # CV sizes of interior cells
    ii, jj = slice(1, len(x) - 1), slice(1, len(y) - 1)
    Ti = T[jj, ii]
    sol_i = solid[jj, ii]
    fl_rows = np.where(~solid[1:-1, 1])[0] + 1     # fluid rows (node index)
    s = cdcase.read_summary(wd)

    out = dict(name=wd.name)
    q = c["qtot"]
    # --- peak component temperature and location
    if c["ts"] > 0:
        Ts = np.where(sol_i, Ti, -np.inf)
        j, i = np.unravel_index(np.argmax(Ts), Ts.shape)
        out.update(T_max=float(Ts[j, i]), x_Tmax=float(x[1 + i]), y_Tmax=float(y[1 + j]))
        src = F["qv"][jj, ii] > 0
        Tsrc = Ti[src]
        w = (dx[None, :] * dy[:, None])[src]
        out["T_src_mean"] = float(np.sum(Tsrc * w) / np.sum(w))
        out["T_src_spread"] = float(Tsrc.max() - Tsrc.min())                 # uniformity (max-min)
        out["T_src_std"] = float(np.sqrt(np.sum(w * (Tsrc - out["T_src_mean"]) ** 2) / np.sum(w)))
        out["R_th"] = (out["T_max"] - c["tin"]) / q                         # K per (W/m)
        # --- interface: temperature and heat flux along x (solver's harmonic conductance)
        js = int(np.max(np.where(solid[:, 1])[0]))                          # last solid node row
        ks, kf = F["k"][js, ii], F["k"][js + 1, ii]
        ys, yfl = y[js], y[js + 1]
        yi = yf[js]                                                         # interface face (index js-1+1)
        ds, df = yi - ys, yfl - yi
        Ti_int = (ks / ds * T[js, ii] + kf / df * T[js + 1, ii]) / (ks / ds + kf / df)
        q_s = ks * (T[js, ii] - Ti_int) / ds                                # solid side
        q_f = kf * (Ti_int - T[js + 1, ii]) / df                            # fluid side
        out["interface"] = dict(x=x[ii].tolist(), T=Ti_int.tolist(), q=q_f.tolist())
        out["interface_flux_mismatch"] = float(np.max(np.abs(q_s - q_f)) / np.max(np.abs(q_f)))
        out["T_int_max"] = float(Ti_int.max())
    # --- coolant bulk temperature along x (cell-centred u)
    Uc = 0.5 * (F["U"][:, :-1] + F["U"][:, 1:])                            # u at cell centres i=2..L2
    rows = fl_rows
    num = np.sum(Uc[rows, :] * T[rows, 1:-1] * dy[rows - 1, None], axis=0)
    den = np.sum(Uc[rows, :] * dy[rows - 1, None], axis=0)
    with np.errstate(invalid="ignore", divide="ignore"):
        Tb = num / den
    out["bulk"] = dict(x=x[ii].tolist(), Tb=Tb.tolist())
    out["T_out_bulk"] = float(s["TOUTB"])
    out["dT_coolant"] = out["T_out_bulk"] - c["tin"]
    out["Q_removed"] = float(s["QOUT"])
    out["Q_gen"] = float(s["QGEN"])
    out["Q_interface"] = float(s["QINT"])
    out["energy_imbalance"] = float(s["EBAL"])
    # --- pressure drop from the cell-centre pressure, extrapolated to the inlet/outlet faces
    P = F["P"]
    prow = rows - 1                                                         # p.dat starts at J=2
    pin = np.sum(P[prow, 0] * dy[rows - 1]) / np.sum(dy[rows - 1])
    pin2 = np.sum(P[prow, 1] * dy[rows - 1]) / np.sum(dy[rows - 1])
    pout = np.sum(P[prow, -1] * dy[rows - 1]) / np.sum(dy[rows - 1])
    pout2 = np.sum(P[prow, -2] * dy[rows - 1]) / np.sum(dy[rows - 1])
    xc = x[ii]
    p0 = pin + (pin - pin2) * (xc[0] - xf[0]) / (xc[1] - xc[0])
    pL = pout + (pout - pout2) * (xf[-1] - xc[-1]) / (xc[-1] - xc[-2])
    out["dp"] = float(p0 - pL)
    Qv = c["umean"] * c["hch"]                                              # m^2/s per m width
    out["flow_rate"] = Qv
    out["pumping_power"] = out["dp"] * Qv                                    # W per m width
    out["Re_Dh"] = c["rho_f"] * c["umean"] * 2 * c["hch"] / c["mu_f"]
    out["iterations"] = int(s["ITERATIONS"])
    out["converged"] = bool(s["CONVERGED"] == 1)
    out["mass_residual"] = float(s["RESMASS"])
    return out


def history(wd: pathlib.Path) -> dict:
    a = np.loadtxt(wd / "hist.dat")
    keys = "t load Qgen Qint Qout Qcin stor ebal Tmax xTmax yTmax Toutb nit".split()
    return {k: a[:, i] for i, k in enumerate(keys)}


def snapshots(wd: pathlib.Path):
    F = load_fields(wd)
    files = sorted(wd.glob("snap_*.dat"))
    shp = F["T"].shape
    for f in files:
        yield int(f.stem.split("_")[1]), np.loadtxt(f).reshape(shp)


if __name__ == "__main__":
    c = baseline()
    m = run(c, "pilot_baseline", force=True)
    keep = {k: v for k, v in m.items() if not isinstance(v, (dict, list))}
    print(json.dumps(keep, indent=1))
