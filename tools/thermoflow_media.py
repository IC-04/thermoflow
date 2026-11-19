"""ThermoFlow conceptual diagrams (fig01, fig02), hero banner (fig00) and the transient animation.
fig01/fig02 are CONCEPTUAL drawings (labelled as such); fig00 and the animation are drawn from computed data.
"""
import json, pathlib, sys
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as mp
from matplotlib.animation import FuncAnimation, PillowWriter

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import cht, viz  # noqa: E402
import thermoflow_figures as tf  # noqa: E402
from viz import SURF, INK, INK2, MUTED, GRID, BLUE, ORANGE, AQUA, YELLOW, T_CMAP, MAT

OUT = tf.OUT


def conceptual_tag(fig, x=0.99, y=0.985):
    fig.text(x, y, "CONCEPTUAL SCHEMATIC — not a computed result", ha="right", va="top", fontsize=8,
             color=INK2, bbox=dict(boxstyle="round,pad=0.3", fc=SURF, ec=INK2, lw=0.8))


def dim(ax, p0, p1, text, off=(0, 0), ha="center", va="center", size=8.5):
    ax.annotate("", p1, p0, arrowprops=dict(arrowstyle="<->", color=INK2, lw=0.8, shrinkA=0, shrinkB=0))
    ax.text((p0[0] + p1[0]) / 2 + off[0], (p0[1] + p1[1]) / 2 + off[1], text, fontsize=size, color=INK,
            ha=ha, va=va, bbox=dict(boxstyle="round,pad=0.15", fc=SURF, ec="none"))


# =============================================================================== fig 01 application cutaway
def fig01():
    fig = plt.figure(figsize=(13.5, 5.6))
    conceptual_tag(fig)
    # left: motor end view
    ax = fig.add_axes([0.01, 0.08, 0.3, 0.78]); ax.set_aspect("equal"); ax.axis("off")
    R = dict(housing=1.0, jacket_out=0.9, jacket_in=0.82, stator_out=0.78, stator_in=0.52, rotor=0.49, shaft=0.16)
    ax.add_patch(mp.Circle((0, 0), R["housing"], fc=MAT["wall"], ec=INK2, lw=1))
    th = np.linspace(0, 2 * np.pi, 19)[:-1]
    for t in th:
        ax.add_patch(mp.Wedge((0, 0), R["jacket_out"], np.degrees(t) - 6, np.degrees(t) + 6, width=R["jacket_out"] - R["jacket_in"],
                              fc=MAT["fluid"], ec=BLUE, lw=0.8))
    ax.add_patch(mp.Circle((0, 0), R["stator_out"], fc="#9aa1a9", ec=INK2, lw=1))
    for t in np.linspace(0, 2 * np.pi, 37)[:-1]:
        ax.add_patch(mp.Wedge((0, 0), R["stator_out"] - 0.08, np.degrees(t) - 3.2, np.degrees(t) + 3.2, width=0.15,
                              fc=MAT["source"], ec="none"))
    ax.add_patch(mp.Circle((0, 0), R["stator_in"], fc=MAT["air"], ec=INK2, lw=0.8))
    ax.add_patch(mp.Circle((0, 0), R["rotor"], fc="#c4c8cd", ec=INK2, lw=0.8))
    ax.add_patch(mp.Circle((0, 0), R["shaft"], fc="#8d939a", ec=INK2, lw=0.8))
    # highlight one channel + the modelled slice
    t0 = th[2]
    c, s = np.cos(t0), np.sin(t0)
    ax.plot([0.47 * c, 1.08 * c], [0.47 * s, 1.08 * s], color=ORANGE, lw=2.4)
    ax.add_patch(mp.Wedge((0, 0), 0.92, np.degrees(t0) - 8, np.degrees(t0) + 8, width=0.42, fill=False, ec=ORANGE, lw=1.6))
    ax.text(1.12 * c + 0.02, 1.12 * s, "modelled\n2D section", color=INK, fontsize=9, ha="left", va="bottom", fontweight="bold")
    lab = [("rotor", 0.35, -120, -1.0), ("stator +\nwindings\n(heat source)", 0.66, -95, -0.35),
           ("housing +\naxial channels", 0.86, -55, 0.45)]
    for txt, r, ang, xl in lab:
        a = np.radians(ang)
        ax.annotate(txt, (r * np.cos(a), r * np.sin(a)), xytext=(xl, -1.18), ha="center", va="top",
                    fontsize=8.5, color=INK, arrowprops=dict(arrowstyle="-", color=INK2, lw=0.7))
    ax.set_xlim(-1.2, 1.45); ax.set_ylim(-1.62, 1.3)
    ax.set_title("Electric motor (end view): liquid-cooled housing", fontsize=10.5, loc="left")
    # right: computational domain
    ax = fig.add_axes([0.35, 0.08, 0.64, 0.8])
    E = 4.0
    ax.add_patch(mp.Rectangle((0, 0), 100, 4, fc=MAT["wall"], ec=INK2, lw=1))
    ax.add_patch(mp.Rectangle((25, 0), 50, 1.5, fc=MAT["source"], ec=INK, lw=1))
    ax.add_patch(mp.Rectangle((0, 4), 100, 2, fc=MAT["fluid"], ec=INK2, lw=1))
    yy = np.linspace(4, 6, 40); u = 6 * (yy - 4) / 2 * (1 - (yy - 4) / 2)
    ax.plot(-1 + u / 1.5 * 7 - 7, yy, color=BLUE, lw=1.6, clip_on=False); ax.plot([-8, -8], [4, 6], color=BLUE, lw=0.8, clip_on=False)
    for f in (0.3, 0.5, 0.7):
        yk = 4 + 2 * f; uk = 6 * f * (1 - f) / 1.5 * 7
        ax.annotate("", (-8 + uk, yk), (-8, yk), arrowprops=dict(arrowstyle="-|>", color=BLUE, lw=0.8, mutation_scale=7),
                    annotation_clip=False)
    ax.set_xlim(-14, 136); ax.set_ylim(-2.9, 10.2); ax.set_aspect(E); ax.axis("off")
    ax.text(50, 5.0, "coolant: 50/50 ethylene glycol–water (CoolProp properties), laminar", ha="center", fontsize=9, color=INK)
    ax.text(12.5, 2.75, "housing wall (cast-Al-like)\nk = 150 W/m·K", ha="center", va="center", fontsize=8.5, color=INK)
    ax.text(50, 0.75, "heat-generating block: 2000 W/m (4 W/cm²)", ha="center", va="center", fontsize=8.5, color="white",
            fontweight="bold")
    ax.text(-8, 6.5, "inlet: 50 °C,\ndeveloped profile", ha="center", va="bottom", fontsize=8.5, color=INK)
    ax.text(101, 5.0, "outlet:\nmass-corrected\noutflow", ha="left", va="center", fontsize=8.5, color=INK)
    ax.text(101, 2.0, "solid ends\nadiabatic", ha="left", va="center", fontsize=8.5, color=INK2)
    ax.text(50, 6.25, "top wall: no slip, adiabatic", ha="center", va="bottom", fontsize=8.5, color=INK2)
    ax.text(50, -1.35, "bottom face of the solid: adiabatic", ha="center", va="top", fontsize=8.5, color=INK2)
    ax.plot([0, 100], [4, 4], color=ORANGE, lw=2.2)
    ax.text(97, 3.75, "interface: continuous T and heat flux (solved, not imposed)", ha="right", va="top", fontsize=8,
            color=INK, bbox=dict(boxstyle="round,pad=0.15", fc=SURF, ec=ORANGE, lw=0.8))
    dim(ax, (0, -2.4), (100, -2.4), "L = 100 mm")
    dim(ax, (25, -0.6), (75, -0.6), "heated span 25–75 mm", size=8)
    dim(ax, (122, 4), (122, 6), "h = 2.0 mm", off=(1.5, 0), size=8, ha="left")
    dim(ax, (122, 0), (122, 4), "wall 4.0 mm", off=(1.5, 0), size=8, ha="left")
    dim(ax, (78, 0), (78, 1.5), "1.5", off=(2.5, 0))
    ax.text(-14, 10.1, "Computational domain (2D, x = flow direction, y = across the wall; vertical scale ×4)",
            fontsize=10.5, fontweight="bold", va="top")
    ax.text(-14, 9.35, "Design variables: channel height h (0.6–3 mm, envelope h + wall = 6 mm), coolant velocity, wall conductivity",
            fontsize=9, color=INK2, va="top")
    fig.text(0.01, 0.95, "Application: removing heat from a powertrain component through a liquid-cooled wall",
             fontsize=13, fontweight="bold", va="top")
    viz.caption(fig, "Representative, not a specific product: the 2D section assumes no variation across the channel width; all "
                "extensive results are per metre of width. Values are representative engineering choices recorded in docs/THERMOFLOW_PLAN.md.")
    viz.save(fig, OUT / "fig01_application_cutaway.png"); plt.close(fig)


# =============================================================================== fig 02 method
def fig02():
    fig = plt.figure(figsize=(13.5, 6.4))
    conceptual_tag(fig)
    # (a) staggered CVs + blocked-off solid
    ax = fig.add_axes([0.02, 0.1, 0.33, 0.74]); ax.set_aspect("equal"); ax.axis("off")
    for i in range(4):
        for j in range(4):
            solid = j == 0
            ax.add_patch(mp.Rectangle((i, j), 1, 1, fc=MAT["wall"] if solid else MAT["fluid"], ec=INK2, lw=0.8,
                                      hatch="///" if solid else None))
    ax.plot([0, 4], [1, 1], color=ORANGE, lw=2.6)
    for i in range(4):
        for j in range(4):
            ax.plot(i + 0.5, j + 0.5, "o", color=INK, ms=4)
    ax.text(1.5 + 0.08, 2.5 + 0.1, "P", fontsize=10, fontweight="bold")
    for (dx, dy, t) in ((1, 0, "E"), (-1, 0, "W"), (0, 1, "N"), (0, -1, "S")):
        ax.text(1.5 + dx + 0.08, 2.5 + dy + 0.1, t, fontsize=9)
    for j in range(1, 4):
        for i in range(1, 4):
            ax.annotate("", (i + 0.18, j + 0.5), (i - 0.18, j + 0.5), arrowprops=dict(arrowstyle="-|>", color=BLUE, lw=1.1))
    for i in range(4):
        for j in range(2, 4):
            ax.annotate("", (i + 0.5, j + 0.16), (i + 0.5, j - 0.16), arrowprops=dict(arrowstyle="-|>", color=AQUA, lw=1.1))
    ax.set_xlim(-0.2, 4.2); ax.set_ylim(-1.7, 4.4)
    ax.text(0, 4.15, "a  Staggered control volumes, blocked-off solid", fontsize=10.5, fontweight="bold")
    ax.text(0, -0.15, "solid cells: S_P = −10³⁰ on every u, v node that touches them (u = v = 0);\n"
            "μ_solid = 10¹⁰ μ_f gives exact wall shear through the harmonic mean;\n"
            "orange face: solid–coolant interface (one energy equation crosses it)",
            fontsize=8.3, va="top", color=INK)
    ax.text(4.25, 2.5, "p, T at nodes ●\nu at x-faces →\nv at y-faces ↑", fontsize=8.5, va="center", color=INK)
    # (b) equations
    ax = fig.add_axes([0.38, 0.1, 0.3, 0.74]); ax.axis("off")
    ax.text(0, 1.0, "b  Discretised transport (finite volume)", fontsize=10.5, fontweight="bold", va="top")
    eq = [
        (r"$\nabla\cdot(\rho\,\mathbf{u}\,\phi) = \nabla\cdot(\Gamma\nabla\phi) + S_C + S_P\,\phi$", "general steady convection–diffusion"),
        (r"$a_P\,\phi_P = \sum a_{nb}\,\phi_{nb} + b$", "per control volume, solved line-by-line (TDMA)"),
        (r"$a_E = D_e\,A(|P_e|) + \max(-F_e, 0)$", r"power law: $A = \max(0,(1-0.1|P|)^5)$"),
        (r"$\Gamma_e = \dfrac{2\,\Gamma_P\Gamma_E}{\Gamma_P\,\delta_E + \Gamma_E\,\delta_P}$", "harmonic mean = series resistance at a solid–coolant face"),
        (r"$\phi = u, v$:  $\Gamma = \mu,\ \rho$", "momentum (fluid; blocked in solid)"),
        (r"$\phi = T$:  $\Gamma = k,\ \rho \to \rho c_p$", "energy, solid and coolant together; S = q‴"),
    ]
    for n, (e, note) in enumerate(eq):
        y = 0.86 - n * 0.145
        ax.text(0.0, y, e, fontsize=11.5, va="center")
        ax.text(0.0, y - 0.055, note, fontsize=8.3, color=INK2, va="center")
    # (c) SIMPLER loop
    ax = fig.add_axes([0.7, 0.06, 0.29, 0.8]); ax.axis("off"); ax.set_xlim(0, 1); ax.set_ylim(0, 1)
    ax.text(0, 0.985, "c  Solution procedure per iteration", fontsize=10.5, fontweight="bold", va="top")
    steps = [("BOUND: inlet profile, mass-corrected outflow", ORANGE),
             ("momentum coefficients → pseudo-velocities û, v̂", INK2),
             ("pressure equation (SIMPLER) → p", INK2),
             ("momentum with p → u*, v*", INK2),
             ("pressure-correction p′ → correct u, v", INK2),
             ("energy: solid + coolant, one equation", INK2),
             ("OUTPUT: NaN check, mass, ΔT, energy balance", ORANGE)]
    for n, (t, col) in enumerate(steps):
        y = 0.88 - n * 0.108
        ax.add_patch(mp.FancyBboxPatch((0.02, y - 0.04), 0.9, 0.075, boxstyle="round,pad=0.006,rounding_size=0.015",
                                       fc=SURF, ec=col, lw=1.3))
        ax.text(0.47, y - 0.003, t, ha="center", va="center", fontsize=8.6)
        if n < len(steps) - 1:
            ax.annotate("", (0.47, y - 0.068), (0.47, y - 0.042), arrowprops=dict(arrowstyle="-|>", color=INK2, lw=0.9))
    yl = 0.88 - 6 * 0.108
    ax.plot([0.925, 0.965, 0.965], [yl, yl, 0.88], color=INK2, lw=0.9)
    ax.annotate("", (0.925, 0.88), (0.966, 0.88), arrowprops=dict(arrowstyle="-|>", color=INK2, lw=0.9))
    ax.text(0.985, 0.55, "repeat until converged", fontsize=8, color=INK2, ha="center", rotation=90, va="center")
    # ownership legend
    ax.add_patch(mp.Rectangle((0.02, 0.135), 0.05, 0.025, fc=SURF, ec=INK2, lw=1.3))
    ax.text(0.09, 0.147, "inherited FORTRAN solver (course-provided)", fontsize=8, va="center")
    ax.add_patch(mp.Rectangle((0.02, 0.09), 0.05, 0.025, fc=SURF, ec=ORANGE, lw=1.3))
    ax.text(0.09, 0.102, "new problem module written for this project (USER.FOR)", fontsize=8, va="center")
    fig.text(0.01, 0.95, "Numerical method: Patankar-type finite-volume SIMPLER solver with a blocked-off solid for conjugate heat transfer",
             fontsize=13, fontweight="bold", va="top")
    viz.caption(fig, "The solver core is the inherited course code, used unchanged except one documented patch (CD-01, scheme "
                "selection). Conjugate coupling, inflow/outflow, heating, monitoring and outputs live in the problem-definition "
                "module; Python builds, runs and post-processes the cases.")
    viz.save(fig, OUT / "fig02_numerical_method.png"); plt.close(fig)


# =============================================================================== fig 00 hero
def fig00():
    D, P, T = tf.DES, tf.TRA["production"], tf.VER
    FB, FO = tf.field(tf.RUN_BASE), tf.field(tf.RUN_OPT)
    fig = plt.figure(figsize=(14, 6.2))
    fig.text(0.02, 0.93, "ThermoFlow", fontsize=26, fontweight="bold", va="center")
    fig.text(0.205, 0.925, "Finite-volume conjugate heat transfer for electric-powertrain cooling", fontsize=15, va="center", color=INK)
    fig.text(0.02, 0.855, "Inherited FORTRAN SIMPLER solver, extended and verified  ·  coupled solid + laminar coolant  ·  "
             "automated design optimization  ·  transient load cycle", fontsize=10.5, color=INK2, va="center")
    axs = [fig.add_axes([0.03, 0.47, 0.6, 0.27]), fig.add_axes([0.03, 0.1, 0.6, 0.27])]
    for ax, F, M, lab, col in ((axs[0], FB, tf.M_BASE, "starting design: 2.0 mm channel", BLUE),
                               (axs[1], FO, tf.M_OPT, "optimized: 0.6 mm channel, same pump power", ORANGE)):
        cs = tf.draw_T(ax, F, M["config"])
        ax.plot(M["x_Tmax"] * 1e3, M["y_Tmax"] * 1e3, "o", ms=7, mfc="white", mec=INK, mew=1.4)
        ax.text(M["x_Tmax"] * 1e3 + 2.5, 0.65, f"{M['T_max']:.1f} °C", fontsize=11, fontweight="bold", va="center",
                bbox=dict(boxstyle="round,pad=0.25", fc=SURF, ec=INK, lw=0.8))
        ax.set_xticks([]); ax.set_yticks([])
        for sp in ax.spines.values(): sp.set_visible(False)
        ax.add_patch(mp.Rectangle((0, 6.5), 2.4, 0.6, color=col, clip_on=False))
        ax.text(3.5, 6.8, lab, fontsize=10.5, va="center", fontweight="bold")
    tf.velocity_glyphs(axs[0], FB, tf.M_BASE["config"], stations=(8, 92), width=5)
    cax = fig.add_axes([0.64, 0.12, 0.008, 0.6])
    cb = fig.colorbar(cs, cax=cax, ticks=[50, 60, 70]); cb.set_label("°C", color=INK); cb.outline.set_visible(False)
    dB = P["baseline_I1"]["T_boost_peak"] - P["optimized_I1"]["T_boost_peak"]
    tiles = [(f"−{tf.M_BASE['T_max']-D['levers'][list(D['levers'])[4]]['T_max']:.1f} K",
              "peak temperature at equal pump power\n(optimized channel + copper-like wall;\n−24 % thermal resistance)"),
             (f"−{dB:.1f} K", "hotspot peak during a 30 s, 2.5× overload\n(optimized vs starting design, transient)"),
             (f"{T['V23'][1]['Nu_dev']:.3f}", f"computed Nusselt number vs exact 70/13 = 5.385;\n"
              "energy balance ≤ 1e-8 in all 140+ runs")]
    for n, (big, small) in enumerate(tiles):
        y0 = 0.56 - n * 0.235
        ax = fig.add_axes([0.69, y0, 0.29, 0.2]); ax.axis("off")
        ax.add_patch(mp.FancyBboxPatch((0, 0), 1, 1, boxstyle="round,pad=0,rounding_size=0.06", fc=SURF, ec=GRID, lw=1.2,
                                       transform=ax.transAxes))
        ax.add_patch(mp.Rectangle((0, 0.08), 0.012, 0.84, color=[ORANGE, ORANGE, AQUA][n], transform=ax.transAxes))
        ax.text(0.06, 0.62, big, fontsize=24, fontweight="bold", va="center", transform=ax.transAxes)
        ax.text(0.06, 0.24, small, fontsize=8.8, color=INK2, va="center", transform=ax.transAxes)
    fig.text(0.03, 0.02, "Computed temperature fields (vertical scale ×4), 2000 W/m heat load, 50 °C coolant inlet. 2D laminar model; "
             "per-metre-width results. Solver core: course-provided FORTRAN code; CHT module, studies and visuals: this project.",
             fontsize=8.3, color=INK2)
    viz.save(fig, OUT / "fig00_hero.png"); plt.close(fig)


# =============================================================================== animation
def animation(step_s=2, fps=10):
    P = tf.TRA["production"]
    wds = {k: cht.ROOT / "runs/cht_transient" / P[f"{k}_I1"]["run"] for k in ("baseline", "optimized")}
    F = {k: tf.field(w) for k, w in wds.items()}
    snaps = {k: dict(cht.snapshots(w)) for k, w in wds.items()}
    H = {k: cht.history(w) for k, w in wds.items()}
    dt = 0.5
    steps = sorted(s for s in snaps["baseline"] if (s * dt) % step_s == 0)
    fig = plt.figure(figsize=(9.6, 6.2), dpi=100)
    fig.text(0.03, 0.955, "ThermoFlow · transient load cycle", fontsize=13, fontweight="bold")
    fig.text(0.03, 0.915, "computed fields, implicit Euler Δt = 0.5 s, vertical scale ×4", fontsize=9, color=INK2)
    axf = [fig.add_axes([0.07, 0.6, 0.78, 0.24]), fig.add_axes([0.07, 0.3, 0.78, 0.24])]
    lv = np.linspace(50, 120, 57)
    meshes = []
    for ax, k, col in zip(axf, ("baseline", "optimized"), (BLUE, ORANGE)):
        G = F[k]; X, Y = np.meshgrid(G["x"], G["y"])
        m = ax.pcolormesh(X, Y, G["T"], cmap=T_CMAP, vmin=50, vmax=120, shading="gouraud")
        cfg = json.loads((wds[k] / "metrics.json").read_text())["config"]
        ax.axhline(cfg["ts"] * 1e3, color=INK, lw=1)
        ax.add_patch(mp.Rectangle((25, 0), 50, 1.5, fill=False, ec=INK, lw=0.8, ls=(0, (3, 2))))
        ax.set_xlim(0, 100); ax.set_ylim(0, 6); ax.set_aspect(4); ax.set_yticks([0, 3, 6]); ax.grid(False)
        ax.text(1, 6.4, f"{k}: channel {cfg['hch']*1e3:.1f} mm", fontsize=10, fontweight="bold", va="bottom")
        ax.add_patch(mp.Rectangle((-5, 6.45), 3.5, 0.9, color=col, clip_on=False))
        meshes.append((m, k))
    axf[1].set_xlabel("x (mm)", labelpad=1); axf[0].set_xticklabels([])
    cax = fig.add_axes([0.88, 0.32, 0.012, 0.5]); cb = fig.colorbar(meshes[0][0], cax=cax); cb.set_label("T (°C)")
    ax = fig.add_axes([0.07, 0.07, 0.78, 0.15])
    ax2 = ax.twinx()
    ax2.fill_between(H["baseline"]["t"], 0, H["baseline"]["load"] * 4, color=YELLOW, alpha=0.3, lw=0)
    ax2.set_ylim(0, 40); ax2.set_yticks([4, 12]); ax2.set_ylabel("block flux\n(W/cm², shaded)", fontsize=8.5)
    ax2.spines["right"].set_visible(True); ax2.grid(False)
    for k, col in (("baseline", BLUE), ("optimized", ORANGE)):
        ax.plot(H[k]["t"], H[k]["Tmax"], color=col, lw=1.8)
    ax.set_xlim(0, 200); ax.set_ylim(55, 120); ax.set_ylabel("T_max (°C)"); ax.set_xlabel("time (s)")
    ax.set_zorder(ax2.get_zorder() + 1); ax.patch.set_visible(False)
    cur = ax.axvline(0, color=INK, lw=1)
    dots = {k: ax.plot([], [], "o", color=c, mec=INK, ms=6)[0] for k, c in (("baseline", BLUE), ("optimized", ORANGE))}
    ttxt = fig.text(0.85, 0.955, "", fontsize=12, ha="right", fontweight="bold")
    lab = {k: axf[i].text(99, 0.4, "", fontsize=10, ha="right", fontweight="bold",
                          bbox=dict(boxstyle="round,pad=0.2", fc=SURF, ec=INK, lw=0.6)) for i, k in enumerate(("baseline", "optimized"))}

    def upd(n):
        s = steps[n]; t = s * dt
        for m, k in meshes:
            Tn = snaps[k][s]
            m.set_array(Tn.ravel())
            i = int(np.argmin(np.abs(H[k]["t"] - t)))
            lab[k].set_text(f"T_max {H[k]['Tmax'][i]:.1f} °C")
            dots[k].set_data([t], [H[k]["Tmax"][i]])
        i = int(np.argmin(np.abs(H["baseline"]["t"] - t)))
        cur.set_xdata([t, t]); ttxt.set_text(f"t = {t:5.0f} s   load × {H['baseline']['load'][i]:.1f}")
        return []
    # GIF with one shared 128-colour palette (smooth fields compress poorly with per-frame palettes)
    from PIL import Image
    frames = []
    for n in range(len(steps)):
        upd(n); fig.canvas.draw()
        frames.append(Image.frombuffer("RGBA", fig.canvas.get_width_height(), fig.canvas.buffer_rgba()).convert("RGB"))
    pal = frames[len(frames) // 5].quantize(colors=128, method=Image.Quantize.MEDIANCUT, dither=Image.Dither.NONE)
    q = [f.quantize(palette=pal, dither=Image.Dither.NONE) for f in frames]
    q[0].save(OUT / "anim_transient_load_cycle.gif", save_all=True, append_images=q[1:], duration=int(1000 / fps),
              loop=0, optimize=True, disposal=1)
    upd(int(np.argmin(np.abs(np.array(steps) * dt - 40))))
    fig.savefig(OUT / "anim_frame_t40s.png", dpi=150)
    plt.close(fig)


# =============================================================================== README banner (computed field)
def banner():
    FB, M = tf.field(tf.RUN_BASE), tf.M_BASE
    fig = plt.figure(figsize=(16, 4.2))
    fig.text(0.045, 0.80, "CONJUGATE HEAT TRANSFER  ·  FINITE-VOLUME CFD", fontsize=10.5, color=INK2, va="center")
    fig.text(0.043, 0.60, "ThermoFlow", fontsize=50, fontweight="bold", color=INK, va="center")
    fig.text(0.045, 0.40, "Coupled solid–coolant heat transfer for\nelectric-powertrain cooling", fontsize=17,
             color=INK, va="center", linespacing=1.35)
    fig.add_artist(mp.Rectangle((0.045, 0.235), 0.035, 0.012, color=ORANGE, transform=fig.transFigure))
    fig.text(0.045, 0.15, "FORTRAN SIMPLER solver  ·  Python workflow  ·  design optimization  ·  transient load cycle",
             fontsize=10.5, color=INK2, va="center")
    ax = fig.add_axes([0.47, 0.2, 0.5, 0.66])
    tf.draw_T(ax, FB, M["config"])
    tf.velocity_glyphs(ax, FB, M["config"], stations=(8, 92), width=5)
    ax.plot(M["x_Tmax"] * 1e3, M["y_Tmax"] * 1e3, "o", ms=6, mfc="white", mec=INK, mew=1.2)
    ax.text(M["x_Tmax"] * 1e3 + 2.2, 0.75, f"{M['T_max']:.1f} °C", fontsize=10, fontweight="bold", va="center",
            bbox=dict(boxstyle="round,pad=0.22", fc=SURF, ec=INK, lw=0.7))
    ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values(): sp.set_visible(False)
    fig.text(0.47, 0.245, "Computed temperature field: heated block in an aluminium wall, glycol–water channel above "
             "(vertical scale ×4)", fontsize=9, color=INK2, va="center")
    viz.save(fig, OUT / "banner.png")
    plt.close(fig)


if __name__ == "__main__":
    viz.setup()
    which = sys.argv[1:] or ["banner", "00", "01", "02", "anim"]
    for w in which:
        (animation if w == "anim" else banner if w == "banner" else globals()[f"fig{w}"])()
        print(w, "done")
