<p align="center">
  <img src="docs/figures/thermoflow/svg/banner.svg" alt="ThermoFlow: computed temperature field of a heated block in an aluminium wall cooled by a glycol–water channel" width="100%">
</p>

ThermoFlow is a 2D conjugate-heat-transfer (CHT) model of a heat-generating solid cooled by a laminar coolant
channel: the thermal path through a liquid-cooled motor housing or cold plate. Solid and coolant are solved
together with a finite-volume FORTRAN solver (SIMPLER pressure–velocity coupling), and Python drives the case
setup, the design optimization, the transient studies, the verification and the figures.

The question it answers: **which design and operating choices lower peak component temperature most, within a
fixed pumping-power budget?**

> **Code provenance.** The finite-volume solver core in `original/` and `solvers/` was provided in the course
> *Computational Methods in Thermal and Fluid Engineering* and is published here with the instructor's
> permission. It is used unchanged apart from the documented patches in `docs/patches/`. Everything else
> (the CHT module, benchmark cases, patches, Python tooling, studies, verification and figures) was written
> for this project.

## Results

All at 2000 W/m heat load and 50 °C coolant inlet; every number comes from a completed, converged run.

| Question | Result |
|---|---|
| Best way to cut peak temperature without extra pump power? | Narrow the channel to 0.6 mm and use a more conductive wall: **−5.9 K** at the hotspot, **−24 %** thermal resistance |
| What does pumping harder buy instead? | Doubling the flow gives −4.2 K for **4×** the pump power |
| Does the steady optimum hold under an overload cycle? | Yes, and the gap widens: **−8.2 K** during a 30 s, 2.5× boost |
| What limits cooling? | The laminar coolant film: 90 % of the 24 K temperature rise |
| Can the numbers be trusted? | Nu = 5.386 vs exact 70/13 = 5.385; energy balance ≤ 1e-8 in all 140 runs; grid uncertainty on T_max ≤ 0.07 % |

<p align="center">
  <img src="docs/figures/thermoflow/svg/fig06_baseline_vs_optimized.svg" alt="Temperature fields of the starting and optimized designs on a shared colour scale, with a metric table" width="100%">
</p>

## How it works

<p align="center">
  <img src="docs/figures/thermoflow/svg/workflow.svg" alt="Workflow: Python study scripts write case files; the FORTRAN solver with the CHT module computes fields; Python post-processes metrics and builds figures and reports" width="100%">
</p>

- **One energy equation across both materials.** The solid is blocked off inside the flow solver (velocities
  pinned to zero, viscosity raised so wall shear stays exact), and temperature is solved through solid and
  coolant in one system. The interface temperature comes out of the solution instead of being imposed.
- **Exact interface coupling.** The harmonic face conductance 2k<sub>s</sub>k<sub>f</sub>/(Δy<sub>s</sub>k<sub>f</sub> + Δy<sub>f</sub>k<sub>s</sub>)
  is the series resistance of the two half-cells, so heat flux is continuous by construction (measured
  mismatch 3e-12).
- **Boundaries added for this case:** a developed inlet profile, a mass-corrected outflow, and energy
  bookkeeping of generation, outflow, inlet conduction and storage on every iteration.
- **Robust runs:** NaN-safe convergence monitors, an energy-balance stopping test, and failed or unconverged
  runs raise errors instead of producing figures.
- **Coolant properties** for 50/50 glycol–water come from CoolProp, including temperature-dependent viscosity.

<p align="center">
  <img src="docs/figures/thermoflow/svg/fig02_numerical_method.svg" alt="Conceptual drawing of the staggered control volumes, the blocked-off solid, the discretised equations and the SIMPLER loop" width="100%">
</p>

## Physics: where the temperature rise comes from

<p align="center">
  <img src="docs/figures/thermoflow/svg/fig04_flagship_temperature_field.svg" alt="Full conjugate temperature field with heat-flux directions and velocity profiles" width="100%">
</p>

The aluminium wall is nearly isothermal; the thin laminar film of coolant next to it carries 90 % of the
temperature rise. The wall also spreads heat sideways, so 29 % of it enters the coolant outside the footprint
of the heated block.

## Design study: cooling vs pumping power

<p align="center">
  <img src="docs/figures/thermoflow/svg/fig09_cooling_vs_pumping_tradeoff.svg" alt="Peak temperature against pumping power for 80 runs, with the Pareto front and the design levers" width="100%">
</p>

An 80-run sweep over channel height and flow speed, followed by a golden-section search along the
pumping-power cap. Peak temperature keeps falling as the channel narrows, so the optimum sits on the 0.6 mm
manufacturing limit (an active bound, reported as such). Wall conductivity costs no pump work and is worth up
to 14.6 K across the materials tested.

<p align="center">
  <img src="docs/figures/thermoflow/svg/fig08_parameter_response_maps.svg" alt="Response maps of peak temperature over channel height and flow speed, the search path, and the material and placement studies" width="100%">
</p>

## Transient load cycle

<p align="center">
  <img src="docs/figures/thermoflow/anim_transient_load_cycle.gif" alt="Computed temperature fields of both designs through the 200 s load cycle, synchronised with peak temperature" width="100%">
</p>

A 200 s cycle with a 30 s boost at 2.5× load and a 10 s spike at 3×, solved with implicit Euler (Δt = 0.5 s,
time-step error ≤ 0.15 K). The optimized design stays cooler throughout. Doubling the wall's heat capacity
lowers the 10 s spike by 10.6 K but doubles the recovery time, so heat capacity matters for short overloads
and conductance for sustained ones.

<p align="center">
  <img src="docs/figures/thermoflow/svg/fig10_transient_response.svg" alt="Load history, hotspot temperature response, the effect of thermal inertia, and energy bookkeeping" width="100%">
</p>

## Verification

Acceptance criteria were written down in [`docs/THERMOFLOW_PLAN.md`](docs/THERMOFLOW_PLAN.md) before any study
was run.

| Check | Result |
|---|---|
| Three-material conduction vs exact solution | error falls at 2nd order (9.5e-5 → 5.9e-6) |
| Plane Poiseuille pressure drop | within 0.1 % on the fine grid |
| Developed Nusselt number, one wall heated | 5.386 vs exact 70/13 = 5.385 |
| Global energy balance | ≤ 1e-8 in every run |
| Grid convergence index on peak temperature | 0.003 % (baseline), 0.064 % (optimum) |
| Time-step convergence | observed order 0.8–1.0, error ≤ 0.15 K at Δt = 0.5 s |
| Failure detection | divergence and non-convergence both caught |

<p align="center">
  <img src="docs/figures/thermoflow/svg/fig11_numerical_evidence.svg" alt="Exact-solution, grid, time-step, energy-balance and Nusselt-number checks" width="100%">
</p>

<details>
<summary><b>Groundwork on the inherited solver</b></summary>

Before building the CHT case, the solver was made to build reproducibly, audited, and checked against the
lid-driven cavity (Ghia et al., Botella–Peyret) and natural-convection (de Vahl Davis) benchmarks. Each finding
below is demonstrated by a run; details are in [`docs/VERIFICATION.md`](docs/VERIFICATION.md).

| ID | Finding | Action |
|---|---|---|
| F1 | Constants live in unsaved locals across `ENTRY` points, so gfortran produces NaN | compiler flag `-fno-automatic`, no source edit |
| F2, F3 | The 1D explicit path had no node loop and overwrote the user's source slope | patch FDM1D-01, verified against the implicit solution |
| F4 | The convection scheme could not be selected from a problem file | patch CD-01, bit-identical default results |
| F5 | `MAX()` ignores NaN, so a diverged run can report "converged" | explicit NaN tests in every new module, plus a negative test |
| — | Power-law scheme gives −9.6 % on the Re = 1000 cavity \|ψ\| vs Botella–Peyret; central gives −2.1 % | false diffusion measured, scheme choice documented |

</details>

## Documents

- [Technical report (PDF, 7 pages)](docs/ThermoFlow_report.pdf) and its [Markdown source](docs/THERMOFLOW_REPORT.md)
- [One-page poster (PDF)](docs/ThermoFlow_poster.pdf)
- [Study plan and acceptance criteria](docs/THERMOFLOW_PLAN.md)
- [Verification record for the inherited solver](docs/VERIFICATION.md)
- [Figure gallery](docs/figures/thermoflow/README.md)

## Reproduce

Requires gfortran, Python ≥ 3.10, and Google Chrome (only to print the PDFs).

```bash
python3 -m venv .venv && .venv/bin/pip install -r requirements.txt
```

```bash
shasum -a 256 -c original/SHA256SUMS.txt
```

```bash
.venv/bin/python -m pytest -q tests
```

```bash
.venv/bin/python tools/reproduce_thermoflow.py
```

The last command reruns every study (about 4 minutes) and regenerates the figures, the animation, the report and
the poster. The cavity and natural-convection studies are rerun by `tools/cavity_study.py` and
`tools/natconv_study.py`.

```
original/    course-provided source, untouched, with SHA256SUMS.txt
solvers/     working copies of the solvers and the documented patches
cases/       problem modules; cht_channel/ is the CHT case
benchmarks/  reference data with provenance
tools/       Python driver, studies, figures, document build
tests/       automated numerical checks (pytest)
docs/        report, poster, plan, verification, patches, figures
```

## Limits

- **Physics:** 2D, laminar (Re<sub>Dh</sub> ≤ 2000), incompressible. Real cooling jackets are often turbulent, which
  this model does not cover. No buoyancy in the CHT case, no radiation, no contact resistance.
- **Inputs:** geometry and material values are representative, not a specific product.
- **Solver:** grids are capped at 100 × 100 control volumes by the inherited `PARAM` settings.
- **Evidence:** all comparisons are verification against exact solutions or published numerical benchmarks.
  No experimental validation has been done.
