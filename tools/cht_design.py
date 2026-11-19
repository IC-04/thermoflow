"""ThermoFlow Milestone B: cooling-design study and constrained design optimization.

Problem (fixed in docs/THERMOFLOW_PLAN.md before any design run):
  minimize T_max (steady peak solid temperature) at fixed heat load 2000 W/m
  variables : channel height h in [0.6, 3.0] mm (wall = 6 mm - h), mean velocity U in [0.02, 1.0] m/s,
              housing conductivity k_w in {16, 50, 150, 390} W/m K
  constraints: C1 pumping power <= baseline, C2 Re_Dh <= 2000, C3 coolant rise <= 10 K
Steps: pilot full-factorial sweep -> golden-section search in h along the active pumping constraint
       (U from a secant solve for P = P_cap) -> fine-grid confirmation -> material sensitivity.
"""
import json, math, pathlib, sys
import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import cht, gci  # noqa: E402

OUT = cht.ROOT / "runs/cht_design"
H_LIST = [0.6, 0.8, 1.0, 1.25, 1.5, 2.0, 2.5, 3.0]                  # mm
U_LIST = [0.02, 0.035, 0.05, 0.075, 0.1, 0.15, 0.25, 0.4, 0.6, 1.0]  # m/s
K_LIST = [16.0, 50.0, 150.0, 390.0]
RE_MAX, DTC_MAX = 2000.0, 10.0


def slim(m):
    return {k: v for k, v in m.items() if not isinstance(v, (dict, list))}


def case(h_mm, u, k_w=150.0, grid="medium", tag=""):
    c = cht.baseline(hch=h_mm * 1e-3, umean=u, k_wall=k_w, grid=grid)
    name = f"h{h_mm:.4f}_u{u:.5f}_k{k_w:g}_{grid}{tag}"
    m = cht.run(c, name, base=OUT)
    return slim(m)


def feasible(m, p_cap):
    return (m["pumping_power"] <= p_cap * 1.005 and m["Re_Dh"] <= RE_MAX
            and m["dT_coolant"] <= DTC_MAX)


def u_on_cap(h_mm, p_cap, k_w=150.0, grid="medium"):
    """Mean velocity giving pumping power = p_cap (laminar: P ~ U^2), secant/power-law update."""
    c = cht.baseline(hch=h_mm * 1e-3)
    u = math.sqrt(p_cap * h_mm * 1e-3 / (12 * c["mu_f"] * c["xlen"]))     # plane-Poiseuille estimate
    for _ in range(6):
        m = case(h_mm, u, k_w, grid)
        r = m["pumping_power"] / p_cap
        if abs(r - 1) < 0.005:
            return u, m
        u *= r ** -0.5
    raise RuntimeError(f"pumping-power solve failed at h={h_mm}")


def golden(f, a, b, tol):
    g = (math.sqrt(5) - 1) / 2
    c, d = b - g * (b - a), a + g * (b - a)
    fc, fd = f(c), f(d)
    path = []
    while b - a > tol:
        if fc < fd:
            b, d, fd = d, c, fc
            c = b - g * (b - a); fc = f(c)
        else:
            a, c, fc = c, d, fd
            d = a + g * (b - a); fd = f(d)
    return (c, fc) if fc < fd else (d, fd)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    base = case(2.0, 0.25)
    p_cap = base["pumping_power"]
    res = {"baseline": base, "p_cap": p_cap}

    # 1) pilot sweep
    sweep = []
    for h in H_LIST:
        for u in U_LIST:
            try:
                m = case(h, u)
                m.update(h_mm=h, u=u, feasible=feasible(m, p_cap))
            except RuntimeError as e:
                m = dict(h_mm=h, u=u, failed=str(e)[:200])
            sweep.append(m)
            print(f"h={h:4.2f} U={u:5.3f} " + (f"Tmax={m['T_max']:7.3f} P={m['pumping_power']:.3e} "
                  f"Re={m['Re_Dh']:6.0f} dTc={m['dT_coolant']:5.2f} it={m['iterations']}" if 'T_max' in m else m['failed']))
    res["sweep"] = sweep

    # 2) golden-section search along the pumping-power cap
    evals = {}
    def obj(h):
        u, m = u_on_cap(h, p_cap)
        m.update(h_mm=h, u=u, feasible=feasible(m, p_cap))
        evals[h] = m
        pen = 0.0 if (m["Re_Dh"] <= RE_MAX and m["dT_coolant"] <= DTC_MAX) else 1e3
        print(f"  search h={h:.4f} U={u:.4f} Tmax={m['T_max']:.4f} Re={m['Re_Dh']:.0f} dTc={m['dT_coolant']:.2f}")
        return m["T_max"] + pen
    h_opt, _ = golden(obj, 0.6, 3.0, 0.02)
    # bound check: the lower limit is a candidate too
    obj(0.6)
    best_h = min((h for h in evals if evals[h]["feasible"]), key=lambda h: evals[h]["T_max"])
    res["search"] = [evals[h] for h in sorted(evals)]
    res["optimum"] = evals[best_h]
    print("optimum:", best_h, evals[best_h]["u"], evals[best_h]["T_max"])
    opt = evals[best_h]

    # 3) grid confirmation of baseline and optimum (GCI, Celik et al. 2008)
    conf = {}
    for lab, h, u in (("baseline", 2.0, 0.25), ("optimum", opt["h_mm"], opt["u"])):
        ms = [case(h, u, grid=g) for g in ("fine", "medium", "coarse")]
        hs = [1 / math.sqrt(m["summary"]["NX"] * m["summary"]["NY"]) if "summary" in m else None for m in ms]
        nn = [(cht.GRIDS[g][0], cht.GRIDS[g][1]) for g in ("fine", "medium", "coarse")]
        hs = [1 / math.sqrt(sum(a) * sum(b)) for a, b in nn]
        row = {"grids": [slim(m) for m in ms]}
        for q in ("T_max", "dp", "T_out_bulk"):
            row[q] = gci.gci(*[m[q] for m in ms], *hs)
        conf[lab] = row
        print(lab, {q: (round(row[q]["phi_ext"], 4), round(100 * row[q]["gci_fine"], 3)) for q in ("T_max", "dp")})
    res["confirmation"] = conf

    # 4) material sensitivity (housing conductivity) at baseline and optimum geometry
    mats = []
    for lab, h, u in (("baseline", 2.0, 0.25), ("optimum", opt["h_mm"], opt["u"])):
        for k in K_LIST:
            m = case(h, u, k_w=k)
            m.update(geometry=lab, k_w=k, h_mm=h, u=u)
            mats.append(m)
            print(f"  {lab} k_w={k:5.0f} Tmax={m['T_max']:.3f} spread={m['T_src_spread']:.3f}")
    res["materials"] = mats

    # 5) levers at a glance (all at the same 2000 W/m load)
    lev = {
        "baseline (h 2.0 mm, U 0.25 m/s, Al)": case(2.0, 0.25),
        "double the flow": case(2.0, 0.5),
        "optimized channel, same pump power": case(opt["h_mm"], opt["u"]),
        "copper-like wall (k 390)": case(2.0, 0.25, k_w=390.0),
        "optimized channel + copper-like wall": case(opt["h_mm"], opt["u"], k_w=390.0),
    }
    res["levers"] = lev
    for k, m in lev.items():
        print(f"  {k:40s} Tmax={m['T_max']:.2f}  P/Pcap={m['pumping_power']/p_cap:.2f}")
    json.dump(res, open(OUT / "results.json", "w"), indent=1)


if __name__ == "__main__":
    main()
