# Verification record

These are measured results. Every number below comes from a run that the scripts in `tools/` reproduce.
Targets were fixed before the runs; each table lists its pre-set target.

How the comparisons are classified:
- **Verification:** comparison against exact solutions or grid-convergence behaviour.
- **Benchmark comparison:** comparison against published high-accuracy *numerical* solutions.
- **Physical validation:** comparison against experiments. **None has been done.**

Toolchain:
- GNU Fortran 16.2.0 (Homebrew GCC), macOS arm64.
- Flags: `-std=legacy -fno-automatic -ffixed-line-length-none -O2`.
- Python 3.15 with numpy 2.5.5, scipy 1.18.1 and matplotlib 3.11.2.

## 1. 1D conduction, inherited case (`USER-1D-HC`, 1D FDM solver)

**Problem and reference.**
- Governing equation k T'' = QG, so `SC = −QG` acts as a uniform **sink**. The file title says "generation".
- Boundary conditions: T(0) = 100, −k T'(L) = h (T(L) − 25), with k = h = L = 1 and QG = 2.
- Analytical solution re-derived independently. The inherited `OUTPUTT` formula is correct; for example T(L) = 62.000.

**Results** (script: `tools/fdm1d_refine.py`).

| Build | Grids (NDX) | Observed order vs Δx at wall | Notes |
|---|---|---|---|
| REAL*8 (`-fdefault-real-8`) | 10–100, uniform and POWERX=−1.3 | 1.000 (uniform), 0.99–1.00 (stretched) | error at wall = Δx_L/2 exactly |
| REAL*4 (as supplied) | same | erratic, −2.8 to 2.3 | round-off dominates once NDX ≥ 40 |

**Interpretation.**
- The exact solution is quadratic, so the 3-point interior stencil is exact even on non-uniform grids.
- All of the error therefore comes from the first-order convective-boundary closure: T(L1) is computed from a one-sided flux balance.
- Figure: `figures/fdm1d_refinement.png`.

## 2. Lid-driven cavity (new `cases/cd_cavity/USER.FOR` with the inherited SIMPLER solver)

**Setup.** Uniform grids of N = 24, 48 and 96 control volumes, with refinement ratio 2 (CV corners nest exactly).

**Termination criteria.**
- Normalised mass residual < 1e-10, and maximum change per iteration < 1e-10.
- Every run that converged ended with mass residual ≤ 5e-13.

**Benchmark sources.**
- Ghia et al. (1982), Table I: centreline u.
- Botella & Peyret (1998): |ψ_min| = 0.1189366 at Re = 1000, as quoted in Erturk et al. (2005), Table 1.

| Re | Scheme | N=96: max \|u − u_Ghia\| | N=96: \|ψ_min\| | Observed order of \|ψ\| | Pre-set target | Outcome |
|---|---|---|---|---|---|---|
| 100 | power law (default) | 0.0040 | 0.10324 | 1.85 | ≤ 0.01 | **pass** |
| 100 | central | 0.0045 | 0.10338 | 2.01 (extrapolated 0.10353, +0.10% vs Ghia 0.103423) | — | — |
| 400 | power law | 0.0139 | 0.11091 | 1.09 | — | — |
| 400 | central | 0.0024 | 0.11310 | 1.64 | — | — |
| 1000 | upwind | 0.0916 | 0.09713 (−18.3% vs B-P) | 0.24 | ≤ 3% | fail |
| 1000 | power law | 0.0448 | 0.10752 (−9.6% vs B-P) | 0.35 | ≤ 3% | **fail** |
| 1000 | central | 0.0063 | 0.11647 (−2.07% vs B-P) | — (N=24 diverged) | ≤ 3% | **pass** |

**Interpretation.**
- At Re = 1000 the shortfall comes from numerical (false) diffusion. The cell Péclet number near the lid is about 10 at N = 96, where power law behaves almost like upwind.
- It is not a pressure–velocity coupling error. Changing *only* the convection scheme on the same grid moves the error from −18% to −2%.
- Central differencing is unbounded for cell Pe > 2: it diverged at N = 24 (cell Pe ≈ 40).
- This is the classic accuracy-versus-boundedness trade-off, measured on the inherited code.
- Upwind and power law are not in the asymptotic range at Re = 1000 on these grids. Their Richardson extrapolations are meaningless and are not used.

Figures: `figures/cavity_centreline.png` and `figures/cavity_re1000_scheme_convergence.png`.

## 3. Differentially heated cavity (new `cases/cd_natconv/USER.FOR`)

**Setup.**
- Pr = 0.71, Boussinesq approximation.
- Buoyancy enters as a source term in `GAMSOR` for the v-equation; the energy equation is solved in scalar slot 5.
- Grids: 40², 60² and 90², all with the same wall-clustered mapping (power 1.5, two zones per direction), refinement ratio 1.5.
- Grid uncertainty: GCI by Celik et al. (2008). The implementation reproduces their worked example.
- Heat balance between hot and cold walls: ≤ 2e-10 relative on every grid at every Ra, so the energy equation conserves heat discretely.

**Power-law scheme (inherited default), finest grid and GCI-extrapolated values.**

| Ra | Nu (90²) | Nu (extrapolated) | GCI | de Vahl Davis | Hortmann et al.* | u_max (90²) | dVD u_max | w_max (90²) | dVD w_max |
|---|---|---|---|---|---|---|---|---|---|
| 1e3 | 1.1179 | 1.1178 | 0.01% | 1.118 | — | 3.6505 | 3.649 | 3.6987 | 3.697 |
| 1e4 | 2.2453 | 2.2448 | 0.03% | 2.243 | 2.245 | 16.177 | 16.178 | 19.631 | 19.617 |
| 1e5 | 4.5235 | 4.5216 | 0.05% | 4.519 | 4.522 | 34.783 | 34.73 | 68.687 | 68.59 |
| 1e6 | 8.8262 | 8.8245 | 0.02% | 8.800 | 8.825 | 64.913 | 64.63 | 220.97 | 219.36 |

\* Hortmann, Perić & Scheuerer (1990), Richardson-extrapolated values, read via Gjesdal et al. (2003), Table 1.
The original paper has not been read.

**Pre-set targets.**
- Mean Nu within 1% (2% at Ra = 10⁶): **pass** at every Ra.
  - Largest deviation from de Vahl Davis: +0.30% (finest grid, Ra = 10⁶).
  - Agreement with Hortmann's extrapolated values: to all digits given.
- u_max and w_max within 2%: **pass**. Largest deviation: +0.73% (w_max at Ra = 10⁶).
- Central differencing gives the same picture, all deviations ≤ 0.75% (largest: w_max at Ra = 10⁶). At these grid Péclet numbers the scheme choice matters far less than in the Re = 1000 cavity.

**Open discrepancy.**
- Local Nu_max at Ra = 10⁶ extrapolates to 17.53 at z = 0.039, with both schemes.
- de Vahl Davis gives 17.925 at 0.0378 (−2.2%), outside his stated 1%. He notes that he used a modified extrapolation for Nu_max.
- No later, verified reference value is in hand yet, so this stays **unresolved**.
- Nu_min at Ra = 10⁶ has a GCI of 4% (power law), so it is not grid-converged on these grids.

Figures: `figures/natconv_fields.png` and `figures/natconv_nu_convergence.png`.

## 4. Automated checks

`python -m pytest tests` runs 8 tests in about 5 seconds. They cover:
- GCI against Celik's worked example;
- the 1D first-order law;
- the supplied 1D case;
- the explicit-path regression (patch FDM1D-01);
- cavity at Re = 100 against Ghia;
- detection of a diverged run (a negative test);
- natural-convection mean Nu and heat balance.

## 5. Conjugate heat transfer: ThermoFlow (new `cases/cht_channel/USER.FOR`)

The criteria were fixed in `docs/THERMOFLOW_PLAN.md` before the runs. The script is `tools/cht_verify.py`, with
grid and time-step data from `tools/cht_design.py` and `tools/cht_transient.py`.

| ID | Check | Result | Criterion | Outcome |
|---|---|---|---|---|
| V1 | Three-layer conduction against the exact solution (block / wall / still coolant, k ratio ≈ 370) | error 9.5e-5, 2.4e-5, 5.9e-6 of ΔT on 24/48/96 cells; order 2.0 | ≤ 0.5 %, decreasing | pass |
| V2 | Channel flow from rest against plane Poiseuille | Δp −0.58 / −0.23 / −0.10 %; u profile within 0.03 % (fine) | ≤ 0.5 % (medium) | pass |
| V3 | Developed Nu, one wall at uniform flux, other adiabatic, against exact 70/13 | 5.3844 / 5.3858 / 5.3864 | ≤ 1 % | pass |
| V4 | Energy balance | ≤ 1e-8 relative in all 140 runs | < 1e-6 | pass |
| V5 | Interface flux continuity | ≤ 3e-12 | < 1e-6 | pass |
| V6 | Grid convergence of T_max (GCI, 3 grids) | baseline 0.003 %, optimum 0.064 % | ≤ 2 % | pass |
| V7 | Time-step convergence of transient peaks | order 0.99 / 0.81; error at Δt = 0.5 s ≤ 0.15 K | < 0.5 K | pass |
| V8 | Failure detection | iteration-limited and over-relaxed (diverging) runs raise errors | must not return results | pass |

**Two problems found and fixed while building the module:**
- With zero flow, the inlet face still conducted heat to T_in. This gave a grid-independent 5.5 % error in V1, and
  the inlet is now adiabatic when U = 0.
- During cooling phases of the transient, an energy-balance tolerance of 1e-9 sat at the round-off floor. The
  imbalance is now normalised by the largest term, with a 1e-7 tolerance for time steps.
