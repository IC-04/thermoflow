"""ThermoFlow extensions (after the three milestones):
  E-A  temperature-dependent coolant viscosity mu(T) (Vogel fit to CoolProp MEG-50 %), two-way coupled
  E-B  heat-source placement along the channel (zero-cost lever)
  E-C  failure detection checks (V8)
"""
import json, pathlib, sys
import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import cht  # noqa: E402

OUT = cht.ROOT / "runs/cht_extras"


def slim(m):
    return {k: v for k, v in m.items() if not isinstance(v, (dict, list))}


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    d = json.loads((cht.ROOT / "runs/cht_design/results.json").read_text())
    o = d["optimum"]
    geoms = {"baseline": dict(hch=2.0e-3, umean=0.25), "optimized": dict(hch=o["h_mm"] * 1e-3, umean=o["u"])}
    res = {}

    # E-A variable viscosity
    va, vb, vc, err = cht.vogel_fit(40.0, 100.0)
    res["vogel"] = dict(A=va, B=vb, C=vc, max_rel_err=err, range_C=[40, 100])
    print(f"Vogel fit mu = {va:.4e} exp({vb:.2f}/(T-{vc:.2f}))  max err {100*err:.2f} %")
    vp = {}
    for lab, g in geoms.items():
        for kmu in (0, 1):
            for grid in (("medium", "fine") if kmu == 1 else ("medium",)):
                c = cht.baseline(grid=grid, **g, kmu=kmu, va=va, vb=vb, vc=vc)
                m = cht.run(c, f"varmu_{lab}_k{kmu}_{grid}", base=OUT)
                vp[f"{lab}_kmu{kmu}_{grid}"] = slim(m)
                print(f"  {lab:9s} kmu={kmu} {grid:6s} Tmax={m['T_max']:.3f} dp={m['dp']:.2f} "
                      f"P={m['pumping_power']:.4e} it={m['iterations']} ebal={m['energy_imbalance']:.1e}")
    res["variable_viscosity"] = vp

    # E-B heat-source placement (50 mm span; start position varied; baseline geometry/flow)
    pl = []
    for x1 in (0.005, 0.015, 0.025, 0.035, 0.045):
        nx1 = int(round(68 * x1 / 0.100)); nx2 = 34; nx3 = 68 - nx1 - nx2
        c = cht.baseline(xq1=x1, xq2=x1 + 0.05, grid_counts=((nx1, nx2, nx3), cht.GRIDS["medium"][1]))
        m = cht.run(c, f"place_x{1000*x1:.0f}mm", base=OUT)
        pl.append(dict(x_start_mm=1000 * x1, **slim(m)))
        print(f"  source at {1000*x1:4.0f}-{1000*x1+50:4.0f} mm: Tmax={m['T_max']:.3f} at x={1000*m['x_Tmax']:.1f} mm")
    res["placement"] = pl

    # E-C failure detection: (a) iteration limit -> 'not converged' must raise;
    #                        (b) unstable relaxation -> non-finite field must raise
    fails = {}
    for lab, over in (("iteration_limit", dict(nrept=30)),
                      ("over_relaxed", dict(rlx_uv=1.9, rlx_p=1.9, kinit=0, umean=0.8))):
        try:
            cht.run(cht.baseline(**over), f"fail_{lab}", base=OUT, force=True)
            fails[lab] = "NOT DETECTED"
        except RuntimeError as e:
            fails[lab] = "detected: " + str(e).splitlines()[0][:120]
        print(f"  {lab}: {fails[lab]}")
    res["failure_detection"] = fails
    (OUT / "results.json").write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
