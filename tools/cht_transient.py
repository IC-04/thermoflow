"""ThermoFlow Milestone C: transient thermal response to a load cycle (definitions in docs/THERMOFLOW_PLAN.md).

Step 1 of every run is the steady solution at the initial load; then implicit Euler in time for the
energy equation with the steady flow field frozen (exact decoupling for constant properties).
"""
import json, math, pathlib, sys
import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import cht  # noqa: E402

OUT = cht.ROOT / "runs/cht_transient"
T_END = 200.0
RAMP = 1.0
CYCLE = [(0, 1.0), (10, 1.0), (10 + RAMP, 2.5), (40, 2.5), (40 + RAMP, 1.0), (100, 1.0),
         (100 + RAMP, 3.0), (110, 3.0), (110 + RAMP, 0.5), (T_END, 0.5)]


def designs():
    d = json.loads((cht.ROOT / "runs/cht_design/results.json").read_text())
    o = d["optimum"]
    return {"baseline": dict(hch=2.0e-3, umean=0.25),
            "optimized": dict(hch=o["h_mm"] * 1e-3, umean=o["u"])}


def run(label, dt, geom, inertia=1.0, nsnap=0, grid="medium"):
    c = cht.baseline(grid=grid, **geom)
    c.update(ntstep=int(round(T_END / dt)), dtt=dt, nsnap=nsnap, load=CYCLE,
             rhoc_wall=c["rhoc_wall"] * inertia, rhoc_src=c["rhoc_src"] * inertia)
    name = f"{label}_dt{dt:g}_I{inertia:g}_{grid}"
    m = cht.run(c, name, base=OUT)
    h = cht.history(OUT / name)
    return m, h, OUT / name


def metrics(h, t_cont_steady):
    t, T = h["t"], h["Tmax"]
    k = int(np.argmax(T))
    out = dict(T_peak=float(T[k]), t_peak=float(t[k]), T_start=float(T[0]),
               ebal_max=float(np.max(np.abs(h["ebal"][1:]))))
    # boost (10-40 s): peak and recovery to within 1 K of the continuous steady level after 40 s
    b = (t >= 10) & (t <= 45)
    kb = np.argmax(np.where(b, T, -np.inf))
    out.update(T_boost_peak=float(T[kb]), t_boost_peak=float(t[kb]))
    after = np.where((t > 41) & (T <= t_cont_steady + 1.0))[0]
    out["recovery_s"] = float(t[after[0]] - 41.0) if len(after) else float("nan")
    s = (t >= 100) & (t <= 115)
    ks = np.argmax(np.where(s, T, -np.inf))
    out.update(T_short_peak=float(T[ks]), t_short_peak=float(t[ks]))
    return out


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    D = designs()
    res = {"cycle": CYCLE}
    # steady reference levels (load factor 1, 2.5, 3) for the baseline and optimized designs
    steady = {}
    for lab, g in D.items():
        steady[lab] = {}
        for f in (0.5, 1.0, 2.5, 3.0):
            c = cht.baseline(**g); c["qtot"] *= f
            steady[lab][str(f)] = cht.run(c, f"steady_{lab}_f{f:g}", base=OUT)["T_max"]
    res["steady_levels"] = steady
    print("steady T_max levels:", steady)

    # time-step study (baseline design)
    dts = [2.0, 1.0, 0.5, 0.25]
    ts_rows = []
    for dt in dts:
        m, h, _ = run("baseline", dt, D["baseline"])
        r = metrics(h, steady["baseline"]["1.0"]); r["dt"] = dt; r["runtime_s"] = m["runtime_s"]
        r["iters_total"] = m["summary"]["NITSUM"]
        ts_rows.append(r)
        print(f"dt={dt:5.2f} peak={r['T_peak']:.4f} at {r['t_peak']:.2f}s boost={r['T_boost_peak']:.4f} "
              f"recovery={r['recovery_s']:.2f}s ebal={r['ebal_max']:.1e} {m['runtime_s']:.1f}s")
    # Richardson on the three finest steps, per event (dt = 2 s under-resolves the 10 s peak)
    res["timestep"] = dict(rows=ts_rows)
    for key in ("T_boost_peak", "T_short_peak"):
        p = [r[key] for r in ts_rows[1:]]
        order = math.log(abs((p[1] - p[0]) / (p[2] - p[1]))) / math.log(2)
        ext = p[2] + (p[2] - p[1]) / (2 ** order - 1)
        res["timestep"][key] = dict(observed_order=order, extrapolated=ext, err_at_0p5=p[1] - ext)
        print(f"{key}: observed order {order:.3f}, extrapolated {ext:.4f}, error at dt=0.5: {p[1]-ext:+.4f} K")

    # production runs: dt = 0.5 s, snapshots every 1 s
    prod = {}
    for lab, g in D.items():
        for inertia in ((0.5, 1.0, 2.0) if lab == "baseline" else (1.0,)):
            m, h, wd = run(lab, 0.5, g, inertia, nsnap=2 if inertia == 1.0 else 0)
            r = metrics(h, steady[lab]["1.0"])
            r.update(design=lab, inertia=inertia, run=wd.name)
            prod[f"{lab}_I{inertia:g}"] = r
            print(f"{lab:9s} inertia x{inertia:3.1f}: peak {r['T_peak']:.2f} C at {r['t_peak']:.1f}s, "
                  f"boost peak {r['T_boost_peak']:.2f} at {r['t_boost_peak']:.1f}s, recovery {r['recovery_s']:.1f}s, "
                  f"short peak {r['T_short_peak']:.2f}")
    res["production"] = prod
    (OUT / "results.json").write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
