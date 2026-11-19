# ThermoFlow — study definitions (fixed before the runs)

This file records the definitions of the conjugate heat transfer (CHT) application stage *before* any design or
transient result existed:
- the model scope;
- the acceptance criteria;
- the design-optimization problem;
- the transient load history.

Results are reported against it in `docs/THERMOFLOW_REPORT.md`.

## Model (2D, laminar, steady flow; conjugate energy equation)

The model is a representative 2D section through a liquid-cooled wall of electric-powertrain hardware: a
motor-housing cooling jacket or a cold plate.

| Item | Value | Note |
|---|---|---|
| Channel length | L = 100 mm | inlet at x = 0, outlet at x = L |
| Heated span | 25–75 mm | heat-generating block, 1.5 mm thick, at the bottom of the wall |
| Build envelope | wall + channel = 6 mm | fixed; a taller channel means a thinner wall |
| Baseline channel height | h = 2.0 mm | wall 4.0 mm |
| Heat load | 2000 W per m of width | 4 W/cm² over the heated span |
| Heat-generating block | k = 25 W/m·K, ρc = 3.6 MJ/m³·K | laminated-steel-like, representative |
| Housing wall | k = 150 W/m·K, ρc = 2.43 MJ/m³·K | cast aluminium, representative |
| Coolant | 50 % ethylene glycol–water, 50 °C inlet | properties from CoolProp (INCOMP::MEG-50%) |
| Baseline flow | mean velocity 0.25 m/s | Re_Dh ≈ 620, laminar |
| Boundaries | outer faces adiabatic | inlet: fully developed laminar profile; outlet: mass-corrected outflow |

**Not modelled:** turbulence, 3D effects, buoyancy, radiation, contact resistance (unless it is added later),
and coolant property variation (until the variable-viscosity extension).

## Acceptance criteria for the new capability

The CHT verification set is `tools/cht_verify.py`.

| ID | Check | Criterion |
|---|---|---|
| V1 | three-layer conduction (source block, wall, still coolant; k ratio ≈ 370) against the exact solution | error ≤ 0.5 % of the temperature rise on the medium grid, decreasing with refinement |
| V2 | laminar channel started from rest, plane Poiseuille flow | Δp within 0.5 % of 12μUL/H² |
| V3 | fully developed Nu, one wall at uniform flux, other adiabatic | within 1 % of 70/13 = 5.385 (derived exactly in the script) |
| V4 | global energy balance | \|imbalance\| < 1e-6 on every converged run |
| V5 | heat flux continuity across the interface | < 1e-6 |
| V6 | grid sensitivity of the baseline and the selected design (3 grids) | GCI on T_max ≤ 2 %; Δp reported |
| V7 | time-step sensitivity of the transient peak (4 time steps) | first-order convergence observed; reported uncertainty < 0.5 K at the chosen Δt |
| V8 | failure detection | non-finite and unconverged runs must raise an error, not return results |

## Design optimization problem

| Item | Definition |
|---|---|
| Objective | minimize the steady peak solid temperature T_max at the fixed heat load |
| Design variable: channel height h | 0.6–3.0 mm. The lower bound is a manufacturability and fouling limit; wall thickness = 6 mm − h |
| Design variable: flow | mean coolant velocity U, 0.02–1.0 m/s |
| Design variable: housing conductivity | k_w ∈ {16, 50, 150, 390} W/m·K: stainless-like, carbon-steel-like, cast-Al, Cu-like |
| Constraint C1: pumping power | ≤ baseline pumping power, i.e. no extra pump work |
| Constraint C2: laminar regime | Re_Dh ≤ 2000, the validity range of the laminar model |
| Constraint C3: coolant temperature rise | ≤ 10 K |

**Procedure.**
1. **Pilot sweep:** full factorial h × U on the medium grid with the baseline material, giving response maps and the feasible set.
2. **Constrained search:** on the active constraint C1, a golden-section search in h. For each h, U is found by secant iteration so that pumping power equals the cap within 0.5 %.
3. **Confirmation:** baseline and optimum on three grids (V6).
4. **Material sensitivity:** at the optimum geometry.

Also reported for every run: T_max and its location, block temperature spread, coolant outlet temperature,
heat removed, thermal resistance R = (T_max − T_in)/Q, Δp, pumping power, energy imbalance, iterations and
run time.

## Transient load history (frozen steady flow; implicit Euler for energy)

The load factor multiplies the 2000 W/m nominal load. It is piecewise linear, with 1 s ramps:

| Time (s) | Load factor | Phase |
|---|---|---|
| 0–10 | 1.0 | continuous |
| 10–40 | 2.5 | boost, e.g. acceleration |
| 40–100 | 1.0 | continuous |
| 100–110 | 3.0 | short peak |
| 110–200 | 0.5 | coast |

**Questions.**
- Peak T_max during the cycle, time to peak, and recovery time back to within 1 K of the continuous level.
- The effect of thermal inertia: wall heat capacity scaled by 0.5 and 2.
- Whether the steady-optimal design keeps its advantage under the cycle.

**Assumption.** The flow is held at its steady solution. This is exact for constant properties, because the
energy equation does not feed back into the flow, and the channel flush time L/U ≈ 0.4 s is far shorter than
the thermal time scales.
