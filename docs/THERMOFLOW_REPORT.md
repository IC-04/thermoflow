# ThermoFlow: finite-volume conjugate heat transfer for electric-powertrain cooling

*Technical showcase report. Every result figure is drawn from saved solver output. The two schematics (Figures 1–2) are labelled as conceptual.*

**Scope in one line:** a 2D, laminar, incompressible conjugate-heat-transfer (CHT) model of a heat-generating solid cooled by a coolant channel. It is solved with a legacy Patankar-type FORTRAN finite-volume (FVM) solver using the SIMPLER algorithm, which I extended for CHT and verified. The work covers a constrained design optimization and a transient load-cycle study.

> **Attribution.** The FORTRAN solver core was provided in my course *Computational Methods in Thermal and Fluid Engineering*; I did not write it. It is used unchanged except for one documented, verified patch (CD-01, scheme selection).
>
> My contributions are the CHT problem module `cases/cht_channel/USER.FOR`, the Python automation, studies and figures, the verification, and this report.

---

## 1. Engineering problem

Electric-motor housings, inverters and battery cold plates share one thermal path:

1. heat generated in a solid component,
2. spreads through a conducting wall,
3. crosses a solid–coolant interface,
4. and is carried away by a liquid coolant.

The design levers are the coolant flow, the channel geometry and the wall material, and they all trade against pump power. This report asks:

**Which design and operating choices reduce peak component temperature most effectively within a pumping-power constraint, and does the preferred design stay preferable under a time-varying load?**

![Application and computational domain](figures/thermoflow/fig01_application_cutaway.png)

*Figure 1 (conceptual).* The modelled 2D section: a 100 mm channel with a heat-generating block (1.5 mm thick, 25–75 mm span) at the bottom of an aluminium-like wall, beneath a laminar coolant channel. The build height (wall + channel) is fixed at 6 mm.

| Item | Value | Note |
|---|---|---|
| Coolant | 50/50 ethylene glycol–water | properties from CoolProp at the 50 °C inlet |
| Heat load | 2000 W per metre of width | 4 W/cm² over the block |
| Baseline flow | 0.25 m/s | Re_Dh ≈ 620 |

All extensive results are per metre of channel width.

## 2. Solver and what was added

![Numerical method](figures/thermoflow/fig02_numerical_method.png)

*Figure 2 (conceptual).* Staggered control volumes, discretised transport equations, and the SIMPLER loop. Grey boxes: inherited solver. Orange boxes: the new problem module.

**The inherited solver provides:**
- staggered-grid FVM with power-law convection–diffusion coefficients;
- SIMPLER pressure–velocity coupling;
- line-by-line TDMA with alternating sweeps;
- harmonic-mean face diffusivities;
- a separate density array for each equation.

**The new CHT problem module (`USER.FOR`) adds, without editing the solver:**

- **Blocked-off solid.** Every u and v node that touches a solid cell gets a linearised sink S_P = −10³⁰, which forces the velocity to zero. The solid also gets μ = 10¹⁰ μ_f, so the harmonic mean returns the exact wall shear μ/(Δy/2) in the first coolant row.
- **One energy equation across both materials.**
  - Γ = k, and the energy equation's density is set to ρc_p.
  - The solver's harmonic face conductance 2k_sk_f/(Δy_s k_f + Δy_f k_s) is the exact series resistance when the interface lies on a control-volume face. Interface temperature and flux therefore come out of the coupled solution; they are not imposed.
- **Inflow and outflow.**
  - Inlet: fully developed parabolic profile, rescaled so the discrete flow rate is exact.
  - Outlet: extrapolated velocity, scaled every iteration for global mass conservation, with no diffusion across the face.
- **Heating, monitoring and reliability.**
  - Volumetric heat source with a time-varying load table.
  - Energy bookkeeping from the discrete fluxes: generation, convected outflow, inlet back-conduction and storage.
  - Every iteration tests every value for NaN/Inf explicitly, because Fortran `MAX()` silently drops NaN (finding F5 from the earlier audit).
  - Convergence requires mass residual, velocity change, temperature change **and** energy imbalance all below tolerance.
- **Transient mode.** Step 1 is the steady solution. Later steps use implicit Euler for energy only, with the flow frozen at its steady solution, which is exact for constant properties.
- **Temperature-dependent viscosity (extension).** μ(T) uses a Vogel fit to CoolProp data, with 1.3 % maximum error over 40–100 °C, and is two-way coupled with the flow.

## 3. Numerical evidence

![Numerical evidence](figures/thermoflow/fig11_numerical_evidence.png)

*Figure 3.* Checks on the new capability. Criteria were fixed in `docs/THERMOFLOW_PLAN.md` before the runs.

| Check | Reference | Result | Criterion |
|---|---|---|---|
| V1 three-layer conduction (k ratio ≈ 370) | exact piecewise solution | error 9.5e-5 → 2.4e-5 → 5.9e-6 of ΔT; order 2.0 | ≤ 0.5 %, decreasing |
| V2 channel flow started from rest | 12μUL/h² | Δp −0.58 / −0.23 / −0.10 % | ≤ 0.5 % (medium) |
| V3 developed Nu, one wall at uniform flux | exact 70/13 = 5.3846 (derived in the script) | 5.3844 / 5.3858 / 5.3864 | ≤ 1 % |
| V4 energy balance | conservation | ≤ 1e-8 in all 140 runs | < 1e-6 |
| V5 interface flux continuity | solid side vs fluid side | ≤ 3e-12 | < 1e-6 |
| V6 grid convergence of T_max | Celik GCI, 3 grids | baseline 0.003 %, optimum 0.064 % | ≤ 2 % |
| V7 time-step convergence | Richardson, 4 steps | order 0.99 / 0.81; error at Δt = 0.5 s ≤ 0.15 K | < 0.5 K |
| V8 failure detection | — | iteration-limited and diverging runs both raise errors | must not return results |

All earlier verification of the inherited solver still passes. That work is the lid-driven cavity against Ghia and Botella–Peyret and natural convection against de Vahl Davis and Hortmann; see `docs/VERIFICATION.md`. The automated suite runs 13 tests in about 9 s.

## 4. Baseline: where the temperature rise comes from

![Flagship temperature field](figures/thermoflow/fig04_flagship_temperature_field.png)

*Figure 4.* Baseline temperature field on the fine grid (100 × 76 control volumes).
- **Hotspot:** 74.2 °C, at the bottom of the block, 60.5 mm downstream.
- **Conduction:** heat-flux arrows show the wall conducting heat out of both ends of the block.

![Interface close-up](figures/thermoflow/fig03_thermal_interface_closeup.png)

*Figure 5.* At the hotspot the 4 mm aluminium wall is nearly isothermal, while the coolant drops about 20 K across a thin thermal boundary layer.

![Hotspot anatomy](figures/thermoflow/fig07_hotspot_profiles.png)

*Figure 6.* Interface temperature, coolant bulk temperature, interface heat flux and local film coefficient along the channel.

**What the baseline shows.** The 24.2 K rise from inlet to hotspot splits as follows:

| Contribution | Temperature rise |
|---|---|
| Coolant film (interface minus local bulk, at x = 60 mm) | 21.7 K (90 %) |
| Conduction through block and wall | 1.7 K |
| Coolant bulk temperature rise | under 1 K |

- **Spreading.** The wall conducts heat axially, so 29 % of the heat enters the coolant outside the block footprint.
- **Where the flux peaks.** Interface flux peaks *upstream* of the block centre, where the coolant is coldest.
- **Where the hotspot sits.** The hotspot sits *downstream* of centre, because the thermal boundary layer thickens along the flow.

The conclusion is that the coolant-side film is the bottleneck. Narrowing the channel or improving spreading should therefore beat simply adding flow.

*Velocity, pressure and viscosity (gallery figure `figures/thermoflow/fig05_velocity_pressure_viscosity.png`).* The internal flow is fully developed laminar, and the pressure falls linearly.
- **Pressure drop.** The optimized design needs 6× the Δp at 1/6 of the flow.
- **Temperature-dependent viscosity.** Viscosity falls by up to 25 % at the hot wall. The velocity profile skews toward that wall, Δp falls by 6.2 %, and T_max falls by 1.0 K. The constant-property results are therefore slightly conservative.

## 5. Design study and constrained optimization

**Problem statement**, defined before the runs:

| Item | Definition |
|---|---|
| Objective | minimize T_max at a fixed 2000 W/m load |
| Variables | channel height h (0.6–3.0 mm, with wall = 6 mm − h), mean velocity U (0.02–1.0 m/s), wall conductivity k_w (16–390 W/m·K) |
| Constraint C1 | pumping power ≤ baseline |
| Constraint C2 | Re_Dh ≤ 2000 (laminar model) |
| Constraint C3 | coolant rise ≤ 10 K |

**Procedure:**
1. An 80-run pilot sweep over h × U.
2. A golden-section search in h along the active pumping-power constraint. At each h, U is found by a secant solve that holds pumping power at the cap within 0.5 %; 13 evaluations in total.
3. A three-grid confirmation of the result.
4. Material and placement sensitivity.

![Response maps](figures/thermoflow/fig08_parameter_response_maps.png)

*Figure 7.* Response maps for the design study.
- **(a)** T_max over (h, U), with pumping-power isolines and constraint regions.
- **(b)** Along the pump-power cap, T_max falls monotonically as the channel narrows. The optimum is therefore the 0.6 mm manufacturing limit (h = 0.6 mm, U = 0.137 m/s), i.e. an active bound.
- **(c)** Wall conductivity is worth up to 12 K across the range tested.
- **(d)** Moving the block changes T_max by at most 1.7 K.

![Trade-off](figures/thermoflow/fig09_cooling_vs_pumping_tradeoff.png)

*Figure 8.* Cooling versus pumping power for all runs, with the Pareto front and the design levers.

| Lever (2000 W/m load) | T_max (°C) | Change (K) | Pump power vs baseline | Coolant rise (K) |
|---|---|---|---|---|
| Baseline: h 2.0 mm, U 0.25 m/s, k 150 | 74.23 | — | 1.0× | 1.1 |
| Double the flow | 70.07 | −4.2 | **4.0×** | 0.6 |
| Optimized channel (h 0.6 mm, U 0.137 m/s) | 71.11 | −3.1 | 1.0× | 6.7 |
| Copper-like wall (k 390) | 71.14 | −3.1 | 1.0× | 1.1 |
| Optimized channel + copper-like wall | **68.36** | **−5.9** | 1.0× | 6.7 |

![Baseline vs optimized](figures/thermoflow/fig06_baseline_vs_optimized.png)

*Figure 9.* Starting and selected designs on matched colour scales.

| Metric (fine grid) | Starting design | Selected design |
|---|---|---|
| T_max | 74.2 °C | 71.1 °C (GCI-extrapolated 71.06 °C) |
| Thermal resistance | baseline | −13 % |
| Block temperature spread | 13.6 K | 11.1 K |
| Coolant flow | baseline | 1/6 |
| Pressure drop | 126 Pa | 764 Pa |
| Pumping power | 62.9 mW/m | 62.7 mW/m |

**Answer to the design question.** At equal pump power, three changes each beat doubling the flow per unit of pump work:
1. A narrower channel reaches a higher film coefficient by thinning the boundary layer rather than by moving more coolant.
2. A more conductive wall spreads the heat further.
3. Combining the two removes 5.9 K, a 24 % lower thermal resistance.

The cost is a 6.7 K coolant temperature rise, which is within the 10 K constraint, and a 6× pressure drop. That pressure drop would matter for pump selection and seals.

## 6. Transient thermal response

**Load history** (block heat flux, 1 s ramps):
- 4 W/cm² continuous,
- a 30 s boost at 2.5×,
- a 10 s peak at 3×,
- then coast at 0.5×.

**Numerics:** implicit Euler with Δt = 0.5 s. The flow is held at its steady solution, which is exact for constant properties.

![Transient](figures/thermoflow/fig10_transient_response.png)

*Figure 10.* Transient response to the load history.
- **(b)** The selected design stays cooler throughout: 8.2 K lower during the boost (101.7 vs 109.9 °C) and 9.4 K lower at the short peak (100.9 vs 110.3 °C).
- **(c, e)** Halving or doubling the heat capacity of the wall and block changes the response sharply.
- **(d)** Heat stored and released by the solid lags behind the heat generated.

| Variant | 63 % response time to the boost | 10 s peak | Recovery after the boost |
|---|---|---|---|
| Baseline | 7.5 s | 110.3 °C | 26.5 s |
| Baseline, ½× heat capacity | 4 s | 118.6 °C | 14 s |
| Baseline, 2× heat capacity | 14 s | 99.7 °C | 50 s |
| Selected design | 8.5 s | 100.9 °C | 29 s |

Recovery is the time to come back within 1 K of the continuous level.

- **Thermal inertia.** The baseline reaches 63 % of the boost step in 7.5 s and 98 % of its steady 2.5× rise by the end of the 30 s boost. The 10 s, 3× peak, however, is clipped: 110.3 °C instead of the steady 122.7 °C.
- **Heat-capacity trade-off.** Doubling the heat capacity lowers the short peak by 10.6 K but doubles recovery time to 50 s. Halving it raises the short peak to 118.6 °C. Heat capacity therefore matters for short overloads, and conductance for sustained ones.
- **Steady optimum under load.** The steady-optimal design keeps its advantage, and the gap grows with load: 3.1 K at 1×, 8.2 K at 2.5×. Its thicker wall (5.4 mm) adds heat capacity on top of the lower resistance.

An animation built from the computed snapshots is at `figures/thermoflow/anim_transient_load_cycle.gif`.

## 7. Findings, limits and next steps

**Findings**
1. The coolant film dominates the thermal resistance: 90 % of the baseline temperature rise.
2. At fixed pump power, channel geometry and wall conductivity are the effective levers; pumping harder is not.
3. Thermal inertia governs short overloads, and the steady-optimal design remains preferable under the load cycle.

**Model limits.** 2D (no width-wise effects); laminar only (Re_Dh ≤ 2000), whereas production jackets are often turbulent, which would raise the film coefficient and change the trade-off; no buoyancy, radiation or contact resistance; constant coolant properties except in the μ(T) extension; representative geometry and material values, not a specific product or measurements; verification only, no experimental validation; grids capped at 100 × 100 control volumes by the inherited solver.

**Natural next steps.** Stator–housing contact resistance (through the module's `LC` hook), ribbed channels with the same blocked-off approach, and comparison with a turbulent-jacket correlation.

**Reproduce.** `.venv/bin/python tools/reproduce_thermoflow.py` reruns the verification, design, transient and extension studies (about 4 minutes; cached on rerun) and regenerates every figure, this PDF and the poster. Each run's inputs (`case.in`) and outputs (`metrics.json`, `hist.dat`, field files) are kept under `runs/`.
