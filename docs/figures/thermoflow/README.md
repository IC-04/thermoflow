# ThermoFlow figure gallery

**Conditions** (all computed figures unless a figure says otherwise):
- heat load 2000 W per metre of width (4 W/cm² over the heated block);
- 50/50 glycol–water coolant at 50 °C inlet;
- aluminium-like wall, k = 150 W/m·K.

Figures 01 and 02 are conceptual drawings. Everything else is drawn from solver output under `runs/` by
`tools/thermoflow_figures.py` and `tools/thermoflow_media.py`. Every figure also has a vector
twin in [`svg/`](svg/), which the repository README uses.

| File | Shows | Take-away |
|---|---|---|
| [banner.png](banner.png) | README banner: computed baseline temperature field | — |
| [svg/workflow.svg](svg/workflow.svg) | Workflow and code ownership (hand-drawn SVG) | — |
| [fig00_hero.png](fig00_hero.png) | Starting vs optimized temperature fields, with three headline numbers | Same pump power, 5.9 K cooler (combined levers) |
| [fig01_application_cutaway.png](fig01_application_cutaway.png) | *Conceptual:* motor housing and the modelled 2D section, dimensions, boundary conditions | What is modelled and what is assumed |
| [fig02_numerical_method.png](fig02_numerical_method.png) | *Conceptual:* staggered control volumes, blocked-off solid, discretised equations, SIMPLER loop, code ownership | How the inherited solver is extended for CHT |
| [fig03_thermal_interface_closeup.png](fig03_thermal_interface_closeup.png) | Mesh-level close-up at the hotspot and a temperature profile across the wall | The coolant film, not the metal, is the main resistance |
| [fig04_flagship_temperature_field.png](fig04_flagship_temperature_field.png) | Full conjugate temperature field with heat-flux directions and velocity profiles | The wall spreads heat; the hotspot sits downstream of the block centre |
| [fig05_velocity_pressure_viscosity.png](fig05_velocity_pressure_viscosity.png) | Velocity, μ(T), profile skew, linear pressure drop vs analytic | μ(T) lowers Δp by 6 %; constant-property results are conservative |
| [fig06_baseline_vs_optimized.png](fig06_baseline_vs_optimized.png) | Matched-scale fields and a metric table | −3.1 K at equal pump power from the channel change alone |
| [fig07_hotspot_profiles.png](fig07_hotspot_profiles.png) | Interface and bulk temperatures, wall heat flux, local h along x | 29 % of the heat leaves outside the block footprint |
| [fig08_parameter_response_maps.png](fig08_parameter_response_maps.png) | T_max over (h, U) with constraints; search path; material and placement | The optimum sits on the manufacturing limit; material is a free lever |
| [fig09_cooling_vs_pumping_tradeoff.png](fig09_cooling_vs_pumping_tradeoff.png) | T_max vs pumping power for 80 runs, Pareto front, design levers | Geometry and material beat pumping harder |
| [fig10_transient_response.png](fig10_transient_response.png) | Load history, hotspot response, thermal inertia, energy bookkeeping | Short peaks are clipped by heat capacity; the optimum holds |
| [fig11_numerical_evidence.png](fig11_numerical_evidence.png) | Exact-solution, grid, time-step, energy-balance and Nu checks | Every pre-set criterion met |
| [anim_transient_load_cycle.gif](anim_transient_load_cycle.gif) | Computed fields through the 200 s load cycle, synchronised with T_max(t) | — |
| [anim_frame_t40s.png](anim_frame_t40s.png) | High-resolution still at the end of the boost | — |
| [poster_preview.png](poster_preview.png) | Preview of the one-page poster | — |
