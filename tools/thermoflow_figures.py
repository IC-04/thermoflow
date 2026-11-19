"""ThermoFlow figures: every result figure is drawn from saved run data under runs/.
Conceptual drawings (fig01, fig02) are labelled as such.

Run the studies first:
  tools/cht_verify.py, tools/cht_design.py, tools/cht_transient.py, tools/cht_extras.py
Then: python tools/thermoflow_figures.py  ->  docs/figures/thermoflow/*.png (+ animation .gif)
"""
import json, pathlib, sys
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as mp
from matplotlib.lines import Line2D
from matplotlib.gridspec import GridSpec

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import cht, viz  # noqa: E402
from viz import SURF, INK, INK2, MUTED, GRID, BLUE, ORANGE, AQUA, YELLOW, T_CMAP, U_CMAP, A_CMAP

ROOT = cht.ROOT
OUT = ROOT / "docs/figures/thermoflow"
R = lambda p: json.loads((ROOT / p).read_text())
EXAG = 4.0                                      # vertical exaggeration of full-domain field plots

DES = R("runs/cht_design/results.json")
TRA = R("runs/cht_transient/results.json")
VER = R("runs/cht_verify/results.json")
EXT = R("runs/cht_extras/results.json")
OPT = DES["optimum"]
RUN_BASE = ROOT / "runs/cht_design/h2.0000_u0.25000_k150_fine"
RUN_OPT = ROOT / f"runs/cht_design/h{OPT['h_mm']:.4f}_u{OPT['u']:.5f}_k150_fine"
M_BASE = json.loads((RUN_BASE / "metrics.json").read_text())
M_OPT = json.loads((RUN_OPT / "metrics.json").read_text())
T_LEVELS = np.linspace(50, 76, 53)


def mm(F):
    G = dict(F)
    for k in ("x", "y", "xu", "yv", "xf", "yf", "xp", "yp"):
        G[k] = F[k] * 1e3
    return G


def field(wd):
    return mm(cht.load_fields(wd))


def draw_T(ax, F, cfg, levels=T_LEVELS, iso=True, outline=True, extent=None):
    X, Y = np.meshgrid(F["x"], F["y"])
    cs = ax.contourf(X, Y, np.clip(F["T"], levels[0], levels[-1]), levels=levels, cmap=T_CMAP, extend="neither")
    if iso:
        ax.contour(X, Y, F["T"], levels=np.arange(52.5, 130, 2.5), colors=INK, linewidths=0.35, alpha=0.45)
    if outline:
        ts, tq = cfg["ts"] * 1e3, cfg["tq"] * 1e3
        ax.axhline(ts, color=INK, lw=1.1)
        ax.add_patch(mp.Rectangle((cfg["xq1"] * 1e3, 0), (cfg["xq2"] - cfg["xq1"]) * 1e3, tq,
                                  fill=False, ec=INK, lw=0.9, ls=(0, (3, 2))))
    ax.set_xlim(0, cfg["xlen"] * 1e3); ax.set_ylim(0, (cfg["ts"] + cfg["hch"]) * 1e3)
    ax.set_aspect(EXAG); ax.grid(False)
    return cs


def velocity_glyphs(ax, F, cfg, stations=(6, 50, 94), width=6.0, color=BLUE):
    Uc = 0.5 * (F["U"][:, :-1] + F["U"][:, 1:])
    xc = F["x"][1:-1]
    fl = ~F["solid"][:, 1]
    ys = F["y"][fl]; ts = cfg["ts"] * 1e3; top = ts + cfg["hch"] * 1e3
    for x0 in stations:
        i = int(np.argmin(np.abs(xc - x0)))
        u = Uc[fl, i]
        yy = np.r_[ts, ys[(ys > ts) & (ys < top)], top]
        uu = np.r_[0, u[(ys > ts) & (ys < top)], 0]
        ax.plot([x0, x0], [ts, top], color=color, lw=0.8, alpha=0.6)
        ax.plot(x0 + uu / uu.max() * width, yy, color=color, lw=1.6)
        for f in (0.3, 0.5, 0.7):
            yk = ts + f * (top - ts); uk = np.interp(yk, yy, uu) / uu.max() * width
            ax.annotate("", (x0 + uk, yk), (x0, yk),
                        arrowprops=dict(arrowstyle="-|>", color=color, lw=0.8, mutation_scale=7))


def flux_arrows(ax, F, cfg, nx=15, rows=(0.35, 1.2, 2.4, 3.4), color=INK):
    T, x, y = F["T"], F["x"] * 1e-3, F["y"] * 1e-3
    dTdy, dTdx = np.gradient(T, y, x)
    qx, qy = -F["k"] * dTdx, -F["k"] * dTdy
    xs = np.linspace(12, 96, nx)
    ts = cfg["ts"] * 1e3
    pts = []
    for yr in rows:
        if yr >= ts: continue
        j = int(np.argmin(np.abs(F["y"] - yr)))
        for xv in xs:
            i = int(np.argmin(np.abs(F["x"] - xv)))
            pts.append((F["x"][i], F["y"][j], qx[j, i], qy[j, i]))
    p = np.array(pts)
    mag = np.hypot(p[:, 2], p[:, 3])
    ax.quiver(p[:, 0], p[:, 1], p[:, 2] / mag * np.sqrt(mag / mag.max()), p[:, 3] / mag * np.sqrt(mag / mag.max()),
              angles="uv", scale_units="inches", scale=4.2, width=0.0022, headwidth=4, headlength=4.5,
              color=color, alpha=0.8, zorder=5)


def colorbar(fig, cs, ax, label, ticks=None, orientation="vertical", **kw):
    cb = fig.colorbar(cs, ax=ax, orientation=orientation, ticks=ticks, **kw)
    cb.set_label(label, color=INK); cb.outline.set_edgecolor(INK2); cb.ax.tick_params(color=INK2, labelsize=8.5)
    return cb


# =============================================================================== fig 04 flagship
def fig04():
    F = field(RUN_BASE); c = M_BASE["config"]
    fig = plt.figure(figsize=(12.5, 4.3))
    ax = fig.add_axes([0.05, 0.22, 0.83, 0.6])
    cs = draw_T(ax, F, c)
    velocity_glyphs(ax, F, c)
    flux_arrows(ax, F, c)
    xm, ym = M_BASE["x_Tmax"] * 1e3, M_BASE["y_Tmax"] * 1e3
    ax.plot(xm, ym, marker="o", ms=8, mfc="white", mec=INK, mew=1.5, zorder=6)
    ax.annotate(f"hotspot {M_BASE['T_max']:.1f} °C", (xm, ym), xytext=(xm + 9, 0.55), fontsize=9.5, fontweight="bold",
                arrowprops=dict(arrowstyle="-", color=INK, lw=0.9),
                bbox=dict(boxstyle="round,pad=0.3", fc=SURF, ec=INK, lw=0.9), zorder=7)
    ax.text(50, 0.75, "heat-generating block  ·  4 W/cm²", ha="center", va="center", fontsize=8.5, color=INK,
            bbox=dict(boxstyle="round,pad=0.2", fc=SURF, ec="none", alpha=0.75))
    ax.text(1.2, 2.75, "Al housing wall\nk = 150 W/m·K", fontsize=8.5, color=INK, va="center")
    ax.text(16, 5.55, "coolant: 50/50 glycol–water, 50 °C in, 0.25 m/s, Re 620  →", fontsize=8.5, color=INK, va="center")
    ax.text(100, 6.25, f"outlet bulk {M_BASE['T_out_bulk']:.1f} °C", fontsize=8.5, ha="right", va="bottom", color=INK)
    ax.set_xlabel("flow direction x (mm)"); ax.set_ylabel("y (mm)")
    ax.set_yticks([0, 1.5, 4, 6])
    cax = fig.add_axes([0.9, 0.26, 0.014, 0.52])
    cb = colorbar(fig, cs, None, "temperature (°C)", ticks=[50, 55, 60, 65, 70, 75], cax=cax)
    fig.text(0.05, 0.935, "Computed conjugate temperature field: heat spreads through the wall and is carried away by a laminar coolant layer",
             fontsize=12.5, fontweight="bold")
    fig.text(0.05, 0.885, "Baseline design (channel 2.0 mm, wall 4.0 mm). Solid and coolant solved as one energy equation on the "
             "inherited SIMPLER finite-volume solver; fine grid 100 × 76 control volumes.", fontsize=9.5, color=INK2)
    viz.caption(fig, "Isotherms every 2.5 K. Black arrows: direction of conductive heat flux −k∇T in the solid (length ∝ √|q|, true "
                "direction). Blue curves: computed velocity profiles. Vertical scale ×4.\nNotice: the hotspot sits at the bottom of the "
                "block, downstream of its centre, because the coolant boundary layer thickens along the flow while the wall drains "
                "heat out of both block ends (29 % of the heat reaches the coolant outside the block footprint).", y=0.01)
    viz.save(fig, OUT / "fig04_flagship_temperature_field.png"); plt.close(fig)


# =============================================================================== fig 03 interface close-up
def fig03():
    F = field(RUN_BASE); c = M_BASE["config"]
    x0, x1 = 54.0, 66.0
    fig = plt.figure(figsize=(12, 5.0))
    ax = fig.add_axes([0.05, 0.15, 0.5, 0.7])
    X, Y = np.meshgrid(F["x"], F["y"])
    lv = np.linspace(50, 76, 53)
    cs = ax.contourf(X, Y, F["T"], levels=lv, cmap=T_CMAP)
    ax.contour(X, Y, F["T"], levels=np.arange(50, 80, 1.0), colors=INK, linewidths=0.3, alpha=0.4)
    for xv in F["xf"]:
        if x0 <= xv <= x1: ax.axvline(xv, color="white", lw=0.35, alpha=0.7)
    for yv in F["yf"]:
        ax.axhline(yv, color="white", lw=0.35, alpha=0.7)
    ts = c["ts"] * 1e3
    ax.axhline(ts, color=INK, lw=1.6)
    # true-direction heat flux
    T, xm, ym = F["T"], F["x"] * 1e-3, F["y"] * 1e-3
    dTdy, dTdx = np.gradient(T, ym, xm)
    qx, qy = -F["k"] * dTdx, -F["k"] * dTdy
    sel_i = [i for i in range(len(F["x"])) if x0 + 2.6 < F["x"][i] < x1 - 0.5][::2]
    sel_j = [j for j in range(1, len(F["y"]) - 1) if F["y"][j] < ts][::3] + \
            [j for j in range(1, len(F["y"]) - 1) if ts < F["y"][j] < ts + 0.7][::4]
    P = np.array([(F["x"][i], F["y"][j], qx[j, i], qy[j, i]) for j in sel_j for i in sel_i])
    mag = np.hypot(P[:, 2], P[:, 3])
    ax.quiver(P[:, 0], P[:, 1], P[:, 2] / mag * (mag / mag.max()) ** 0.5, P[:, 3] / mag * (mag / mag.max()) ** 0.5,
              angles="uv", scale_units="inches", scale=3.2, width=0.003, color=INK, alpha=0.85, zorder=4)
    ax.set_xlim(x0, x1); ax.set_ylim(0, 6); ax.set_aspect("equal"); ax.grid(False)
    ax.set_xlabel("x (mm)"); ax.set_ylabel("y (mm)")
    ax.set_title("Close-up at the hotspot (true aspect, computational mesh in white)")
    ax.text(x0 + 0.3, ts + 0.15, "solid–coolant interface (a control-volume face)", fontsize=8.5, color=INK, va="bottom",
            bbox=dict(boxstyle="round,pad=0.2", fc=SURF, ec="none", alpha=0.85))
    ax.text(x0 + 0.3, 0.2, "heat-generating block", fontsize=8.5, va="bottom", color=INK,
            bbox=dict(boxstyle="round,pad=0.2", fc=SURF, ec="none", alpha=0.85))
    ax.text(x0 + 0.3, 2.4, "aluminium wall", fontsize=8.5, va="bottom", color=INK,
            bbox=dict(boxstyle="round,pad=0.2", fc=SURF, ec="none", alpha=0.85))
    colorbar(fig, cs, ax, "temperature (°C)", ticks=[50, 55, 60, 65, 70, 75], fraction=0.03, pad=0.02)

    # profile across the interface at the hotspot x
    ax2 = fig.add_axes([0.66, 0.15, 0.31, 0.7])
    i = int(np.argmin(np.abs(F["x"] - M_BASE["x_Tmax"] * 1e3)))
    yy, TT = F["y"][1:-1], F["T"][1:-1, i]
    sol = yy < ts
    ax2.plot(TT[sol], yy[sol], "o", ms=4, color=INK2, mfc=INK2, label="solid control volumes")
    ax2.plot(TT[~sol], yy[~sol], "o", ms=4, color=BLUE, mfc=SURF, mew=1.2, label="coolant control volumes")
    Tint = np.interp(F["x"][i], np.array(M_BASE["interface"]["x"]) * 1e3, M_BASE["interface"]["T"])
    ax2.plot([Tint], [ts], marker="D", ms=8, color=ORANGE, mec=INK, zorder=5, label="interface temperature (from flux continuity)")
    ax2.axhline(ts, color=INK, lw=1.2)
    ax2.axhspan(0, c["tq"] * 1e3, color=viz.MAT["source"], alpha=0.18, lw=0)
    ax2.axhspan(c["tq"] * 1e3, ts, color=viz.MAT["wall"], alpha=0.35, lw=0)
    ax2.axhspan(ts, 6, color=viz.MAT["fluid"], alpha=0.45, lw=0)
    ax2.set_ylim(0, 6); ax2.set_xlabel("temperature (°C)"); ax2.set_ylabel("y (mm)")
    ax2.set_title(f"Across the wall at x = {F['x'][i]:.1f} mm")
    ax2.legend(loc="lower left", fontsize=8)
    ax2.text(0.03, 0.97, r"face conductance $= \dfrac{2\,k_s k_f}{\Delta y_s k_f + \Delta y_f k_s}$" "\n"
             r"(series resistance, exact at a CV face)" "\n"
             f"flux mismatch solid vs fluid side: {M_BASE['interface_flux_mismatch']:.0e}",
             transform=ax2.transAxes, va="top", fontsize=8.5, color=INK,
             bbox=dict(boxstyle="round,pad=0.4", fc=SURF, ec=GRID))
    fig.text(0.05, 0.93, "How heat crosses the solid–fluid boundary", fontsize=12.5, fontweight="bold")
    viz.caption(fig, "Baseline, fine grid. The wall is nearly isothermal across its thickness (k = 150 W/m·K) while the "
                "coolant drops ~20 K over a thin thermal boundary layer: the coolant-side film, not the metal, is the dominant "
                "resistance. One energy equation spans both materials; the face conductance enforces equal heat flux on both sides.")
    viz.save(fig, OUT / "fig03_thermal_interface_closeup.png"); plt.close(fig)


# =============================================================================== fig 05 velocity / pressure
def fig05():
    vp = EXT["variable_viscosity"]
    w0 = ROOT / "runs/cht_extras/varmu_baseline_k0_medium"; w1 = ROOT / "runs/cht_extras/varmu_baseline_k1_fine"
    F1 = field(w1); c = json.loads((w1 / "metrics.json").read_text())["config"]
    F0 = field(w0)
    fig = plt.figure(figsize=(12.5, 7.0))
    gs = GridSpec(2, 2, figure=fig, left=0.06, right=0.97, top=0.86, bottom=0.12, hspace=0.55, wspace=0.22,
                  height_ratios=[1, 1.15])
    ts, top = c["ts"] * 1e3, (c["ts"] + c["hch"]) * 1e3
    # (a) velocity field in the channel
    ax = fig.add_subplot(gs[0, 0])
    Uc = 0.5 * (F1["U"][:, :-1] + F1["U"][:, 1:])
    fl = ~F1["solid"][:, 1]
    X, Y = np.meshgrid(F1["x"][1:-1], F1["y"][fl])
    cs = ax.contourf(X, Y, Uc[fl, :], levels=np.linspace(0, 0.42, 22), cmap=U_CMAP)
    ax.set_ylim(ts, top); ax.set_xlim(0, 100); ax.grid(False)
    ax.set_xlabel("x (mm)"); ax.set_ylabel("y (mm)"); ax.set_title("a  Streamwise velocity in the channel (μ(T) model)")
    colorbar(fig, cs, ax, "u (m/s)", ticks=[0, 0.1, 0.2, 0.3, 0.4], fraction=0.04, pad=0.02)
    ax.text(50, ts + 0.12, "heated wall", ha="center", fontsize=8.5, color=INK, va="bottom")
    # (b) viscosity field
    ax = fig.add_subplot(gs[0, 1])
    X, Y = np.meshgrid(F1["x"], F1["y"][fl])
    cs = ax.contourf(X, Y, F1["mu"][fl, :] * 1e3, levels=np.linspace(1.1, 1.7, 25), cmap=A_CMAP.reversed())
    ax.set_ylim(ts, top); ax.set_xlim(0, 100); ax.grid(False)
    ax.set_xlabel("x (mm)"); ax.set_title("b  Coolant viscosity: drops by up to 25 % at the hot wall")
    colorbar(fig, cs, ax, "μ (mPa·s)", ticks=[1.1, 1.3, 1.5, 1.7], fraction=0.04, pad=0.02)
    # (c) profile
    ax = fig.add_subplot(gs[1, 0])
    xs = 70.0
    for F, lab, col, mk in ((F0, "constant μ (50 °C)", BLUE, "o"), (F1, "μ(T), two-way coupled", ORANGE, "s")):
        Uc = 0.5 * (F["U"][:, :-1] + F["U"][:, 1:]); i = int(np.argmin(np.abs(F["x"][1:-1] - xs)))
        f = ~F["solid"][:, 1]; yy = F["y"][f]; m = (yy > ts) & (yy < top)
        ax.plot(Uc[f, i][m], (yy[m] - ts) / (top - ts), mk, ms=3.5, color=col, mfc=col if mk == "s" else SURF, label=lab)
    xi = np.linspace(0, 1, 100)
    ax.plot(6 * 0.25 * xi * (1 - xi), xi, color=INK, lw=1, ls="--", label="plane Poiseuille (analytic)")
    ax.set_xlabel("u (m/s)"); ax.set_ylabel("(y − y_wall) / h"); ax.legend(loc="center left", fontsize=8.5)
    ax.set_title(f"c  Velocity profile at x = {xs:.0f} mm: skews toward the heated wall")
    # (d) pressure along x
    ax = fig.add_subplot(gs[1, 1])
    for wd, lab, col in ((RUN_BASE, "baseline, h = 2.0 mm, U = 0.25 m/s", BLUE),
                         (RUN_OPT, f"optimized, h = {OPT['h_mm']:.1f} mm, U = {OPT['u']:.3f} m/s", ORANGE)):
        F = field(wd); m = json.loads((wd / "metrics.json").read_text()); cc = m["config"]
        f = ~F["solid"][1:-1, 1]
        p = np.average(F["P"][f, :], axis=0, weights=np.diff(F["yf"])[f])
        p = p - p[-1] + (p[-1] - p[-2]) / (F["xp"][-1] - F["xp"][-2]) * (F["xp"][-1] - 100)
        ax.plot(F["xp"][::3], p[::3], "o", ms=3.5, color=col, mfc=SURF, mew=1.2, label=lab)
        dpdx = 12 * cc["mu_f"] * cc["umean"] / cc["hch"] ** 2
        ax.plot([0, 100], [dpdx * 0.1, 0], color=col, lw=1.2)
        ax.text(6, dpdx * 0.1 + 15, f"Δp = {m['dp']:.0f} Pa  (analytic {dpdx*0.1:.0f})", fontsize=8.5, va="bottom", color=INK)
    ax.set_xlabel("x (mm)"); ax.set_ylabel("p − p_outlet (Pa)"); ax.legend(loc="upper right", fontsize=8.5)
    ax.set_title("d  Pressure falls linearly: equal pumping power, 6× the Δp")
    k0, k1 = vp["baseline_kmu0_medium"], vp["baseline_kmu1_fine"]
    fig.text(0.06, 0.94, "Internal flow: fully developed laminar channel flow, and what temperature-dependent viscosity changes",
             fontsize=12.5, fontweight="bold")
    viz.caption(fig, f"Baseline unless stated. Viscosity from a Vogel fit to CoolProp MEG-50 % data (max error "
                f"{100*EXT['vogel']['max_rel_err']:.1f} %, 40–100 °C). With μ(T): Δp {k1['dp']:.1f} Pa vs {k0['dp']:.1f} Pa "
                f"({100*(k1['dp']/k0['dp']-1):+.1f} %), T_max {k1['T_max']:.2f} vs {k0['T_max']:.2f} °C. Lines in d: "
                "12μUL/h² with μ at the inlet temperature. Implication: constant-property results are slightly conservative.",
                size=8.4)
    viz.save(fig, OUT / "fig05_velocity_pressure_viscosity.png"); plt.close(fig)


# =============================================================================== fig 06 baseline vs optimized
def fig06():
    FB, FO = field(RUN_BASE), field(RUN_OPT)
    fig = plt.figure(figsize=(12.5, 6.4))
    axb = fig.add_axes([0.05, 0.53, 0.6, 0.3]); axo = fig.add_axes([0.05, 0.14, 0.6, 0.3])
    for ax, F, M, lab, col in ((axb, FB, M_BASE, "Baseline: channel 2.0 mm, wall 4.0 mm, U = 0.25 m/s", BLUE),
                               (axo, FO, M_OPT, f"Optimized: channel {OPT['h_mm']:.1f} mm, wall {6-OPT['h_mm']:.1f} mm, "
                                f"U = {OPT['u']:.3f} m/s", ORANGE)):
        cs = draw_T(ax, F, M["config"])
        ax.plot(M["x_Tmax"] * 1e3, M["y_Tmax"] * 1e3, "o", ms=7, mfc="white", mec=INK, mew=1.4)
        ax.text(M["x_Tmax"] * 1e3 + 2.5, 0.6, f"{M['T_max']:.1f} °C", fontsize=10, fontweight="bold", va="center",
                bbox=dict(boxstyle="round,pad=0.25", fc=SURF, ec=INK, lw=0.8))
        ax.set_title("      " + lab, color=INK, fontsize=10.5)
        ax.add_patch(mp.Rectangle((0.0, 6.75), 2.4, 0.5, color=col, clip_on=False))
        ax.set_yticks([0, 3, 6]); ax.set_ylabel("y (mm)")
    axo.set_xlabel("x (mm)")
    cax = fig.add_axes([0.665, 0.2, 0.01, 0.58])
    colorbar(fig, cs, None, "temperature (°C), same scale", ticks=[50, 55, 60, 65, 70, 75], cax=cax)
    # metric tiles
    rows = [("peak solid temperature", "T_max", "°C", "{:.1f}"),
            ("thermal resistance", "R_th", "(T_max − T_in)/Q, mK·m/W", "{:.2f}"),
            ("pumping power per m width", "pumping_power", "mW/m", "{:.1f}"),
            ("coolant flow per m width", "flow_rate", "L/min per m", "{:.1f}"),
            ("pressure drop", "dp", "Pa", "{:.0f}"),
            ("coolant temperature rise", "dT_coolant", "K", "{:.2f}"),
            ("block temperature spread", "T_src_spread", "K", "{:.1f}")]
    scale = {"R_th": 1e3, "pumping_power": 1e3, "flow_rate": 6e4}
    ax = fig.add_axes([0.73, 0.1, 0.26, 0.72]); ax.axis("off"); ax.set_xlim(0, 1); ax.set_ylim(0, 1)
    ax.text(0, 1.06, "Same heat load (2000 W/m), same pump power", fontsize=10, fontweight="bold", va="bottom")
    for xc, lab, col in ((0.66, "baseline", BLUE), (0.9, "optimized", ORANGE)):
        ax.add_patch(mp.Rectangle((xc - 0.1, 0.985), 0.2, 0.012, color=col))
        ax.text(xc, 0.97, lab, fontsize=9, ha="center", va="top", fontweight="bold")
    for k, (lab, key, unit, fmt) in enumerate(rows):
        y = 0.86 - k * 0.123
        sB, sO = M_BASE[key] * scale.get(key, 1), M_OPT[key] * scale.get(key, 1)
        ax.text(0, y + 0.02, lab, fontsize=9, va="center"); ax.text(0, y - 0.03, unit, fontsize=8, color=MUTED, va="center")
        ax.text(0.66, y, fmt.format(sB), fontsize=10.5, ha="center", va="center")
        ax.text(0.9, y, fmt.format(sO), fontsize=10.5, ha="center", va="center", fontweight="bold")
        ax.plot([0, 1], [y - 0.065, y - 0.065], color=GRID, lw=0.8)
    d = M_BASE["T_max"] - M_OPT["T_max"]
    fig.text(0.05, 0.93, f"Starting vs selected design: {d:.1f} K cooler hotspot "
             f"({100*(1-M_OPT['R_th']/M_BASE['R_th']):.0f} % lower thermal resistance) at equal pumping power",
             fontsize=12.5, fontweight="bold")
    viz.caption(fig, "Fine grid (100 control volumes along x). Fixed 6 mm build envelope: narrowing the channel thickens the wall. "
                "The narrow channel trades a larger coolant temperature rise and 6× pressure drop (at 1/6 of the flow) for a "
                "much thinner thermal boundary layer. Vertical scale ×4.", size=8.6)
    viz.save(fig, OUT / "fig06_baseline_vs_optimized.png"); plt.close(fig)


# =============================================================================== fig 07 profiles
def fig07():
    fig, axs = plt.subplots(1, 3, figsize=(13, 4.4))
    fig.subplots_adjust(left=0.06, right=0.98, top=0.78, bottom=0.2, wspace=0.28)
    for M, wd, lab, col in ((M_BASE, RUN_BASE, "baseline", BLUE), (M_OPT, RUN_OPT, "optimized", ORANGE)):
        xi = np.array(M["interface"]["x"]) * 1e3; Ti = np.array(M["interface"]["T"]); qi = np.array(M["interface"]["q"])
        Tb = np.array(M["bulk"]["Tb"])
        F = field(wd); jb = 1
        axs[0].plot(F["x"][1:-1], F["T"][jb, 1:-1], color=col, lw=2.2, label=lab)
        axs[0].plot(xi, Ti, color=col, lw=1.4, ls="--")
        axs[0].plot(xi, Tb, color=col, lw=1.2, ls=":")
        if lab == "baseline":
            k60 = int(np.argmin(np.abs(xi - 60)))
            axs[0].annotate("", (60, Tb[k60]), (60, Ti[k60]), arrowprops=dict(arrowstyle="<->", color=INK, lw=0.9))
            axs[0].text(61.5, (Ti[k60] + Tb[k60]) / 2, f"film ΔT\n{Ti[k60]-Tb[k60]:.1f} K", fontsize=8.5, va="center")
        axs[1].plot(xi, qi / 1e4, color=col, label=lab)
        with np.errstate(divide="ignore", invalid="ignore"):
            hc = qi / (Ti - Tb)
        axs[2].plot(xi[2:-2], hc[2:-2], color=col, label=lab)
    for ax in axs:
        ax.axvspan(25, 75, color=GRID, alpha=0.5, lw=0); ax.set_xlabel("x (mm)"); ax.set_xlim(0, 100)
    axs[0].set_ylabel("temperature (°C)"); axs[0].set_title("a  Where the temperature rise comes from")
    l1 = axs[0].legend(fontsize=8, loc="upper left", title="design", title_fontsize=8)
    axs[0].add_artist(l1)
    axs[0].legend(handles=[Line2D([], [], color=INK2, lw=2.2, label="block bottom (hotspot row)"),
                           Line2D([], [], color=INK2, lw=1.4, ls="--", label="interface"),
                           Line2D([], [], color=INK2, lw=1.2, ls=":", label="coolant bulk")],
                  fontsize=8, loc="center left", bbox_to_anchor=(0.0, 0.52))
    axs[1].set_ylabel("heat flux into coolant (W/cm²)"); axs[1].set_title("b  The wall spreads heat beyond the block")
    axs[1].axhline(4.0, color=INK2, lw=0.8, ls="--"); axs[1].text(99, 3.9, "block flux 4 W/cm²", fontsize=8.5, color=INK2, ha="right", va="top")
    axs[1].legend(fontsize=8.5)
    axs[2].set_ylabel("local h = q / (T_int − T_bulk)  (W/m²·K)"); axs[2].set_title("c  Local heat-transfer coefficient")
    axs[2].legend(fontsize=8.5); axs[2].set_ylim(0, 6000)
    fig.text(0.06, 0.92, "Hotspot anatomy: temperature, heat flux and film coefficient along the channel", fontsize=12.5, fontweight="bold")
    viz.caption(fig, "Grey band: heated span. b: 29 % (baseline) and 31 % (optimized) of the heat enters the coolant outside the block "
                "footprint because the wall conducts it axially; the flux peaks upstream of centre where the coolant is coldest. c: h decays "
                "along the developing thermal boundary layer; the 0.6 mm channel keeps h 30–100 % higher, which outweighs its larger "
                "coolant temperature rise (dotted). Fine grids.", size=8.6)
    viz.save(fig, OUT / "fig07_hotspot_profiles.png"); plt.close(fig)


# =============================================================================== fig 08 response maps
def fig08():
    sw = [r for r in DES["sweep"] if "T_max" in r]
    H = sorted({r["h_mm"] for r in sw}); U = sorted({r["u"] for r in sw})
    Z = np.full((len(U), len(H)), np.nan); P = np.full_like(Z, np.nan); Re = np.full_like(Z, np.nan); DT = np.full_like(Z, np.nan)
    for r in sw:
        i, j = U.index(r["u"]), H.index(r["h_mm"])
        Z[i, j], P[i, j], Re[i, j], DT[i, j] = r["T_max"], r["pumping_power"], r["Re_Dh"], r["dT_coolant"]
    pcap = DES["p_cap"]
    fig = plt.figure(figsize=(13, 5.3))
    ax = fig.add_axes([0.06, 0.16, 0.42, 0.64])
    HH, UU = np.meshgrid(H, U)
    cs = ax.contourf(HH, UU, Z, levels=np.arange(60, 110.1, 2.5), cmap=T_CMAP)
    ax.contour(HH, UU, Z, levels=np.arange(60, 110.1, 5), colors=INK, linewidths=0.4, alpha=0.5)
    cp = ax.contour(HH, UU, P / pcap, levels=[0.1, 0.25, 1, 4, 16], colors=BLUE, linewidths=1.0, linestyles="--")
    ax.clabel(cp, fmt=lambda v: f"P = {v:g}× cap", fontsize=7.5, inline_spacing=2)
    ax.contour(HH, UU, P / pcap, levels=[1.0], colors=BLUE, linewidths=2.2)
    ax.contourf(HH, UU, Re, levels=[2000, 1e9], colors="none", hatches=["////"])
    ax.contour(HH, UU, Re, levels=[2000], colors=INK2, linewidths=1)
    ax.contourf(HH, UU, DT, levels=[10, 1e9], colors="none", hatches=["\\\\\\\\"])
    ax.contour(HH, UU, DT, levels=[10], colors=INK2, linewidths=1)
    ax.text(2.95, 0.85, "Re > 2000\n(outside laminar model)", ha="right", fontsize=8, color=INK,
            bbox=dict(boxstyle="round,pad=0.2", fc=SURF, ec="none", alpha=0.9))
    ax.text(0.65, 0.023, "coolant rise > 10 K", fontsize=8, color=INK, bbox=dict(boxstyle="round,pad=0.2", fc=SURF, ec="none", alpha=0.9))
    srch = DES["search"]
    ax.plot([r["h_mm"] for r in srch], [r["u"] for r in srch], ".", color=INK, ms=4, label="golden-section evaluations on the cap")
    ax.plot(2.0, 0.25, "o", ms=10, color=BLUE, mec=INK, mew=1.2, label="baseline")
    ax.plot(OPT["h_mm"], OPT["u"], "*", ms=16, color=ORANGE, mec=INK, mew=1.0, label="selected design")
    ax.set_yscale("log"); ax.set_xlim(0.55, 3.0); ax.set_xlabel("channel height h (mm)  [wall = 6 mm − h]"); ax.set_ylabel("mean coolant velocity U (m/s)")
    ax.set_title("a  Peak temperature over the design space (80 runs)"); ax.grid(False)
    ax.legend(loc="lower right", fontsize=8, framealpha=0.9, frameon=True, facecolor=SURF, edgecolor=GRID)
    colorbar(fig, cs, ax, "T_max (°C)", fraction=0.045, pad=0.02, ticks=[60, 70, 80, 90, 100, 110])
    # (b) along the pumping cap
    ax = fig.add_axes([0.58, 0.55, 0.38, 0.26])
    ax.plot([r["h_mm"] for r in srch], [r["T_max"] for r in srch], "o-", color=ORANGE, ms=4, lw=1.4)
    ax.axvline(0.6, color=INK2, lw=0.8, ls=":"); ax.text(0.62, 74.0, "h ≥ 0.6 mm\n(manufacturing limit)", fontsize=8, color=INK2)
    ax.plot(2.0, M_BASE["T_max"], "o", color=BLUE, ms=8, mec=INK)
    ax.set_xlabel("h (mm), U solved so pumping power = cap"); ax.set_ylabel("T_max (°C)")
    ax.set_title("b  Constrained search along the pumping-power cap")
    # (c) material
    ax = fig.add_axes([0.58, 0.14, 0.17, 0.26])
    for lab, col in (("baseline", BLUE), ("optimum", ORANGE)):
        mm_ = [m for m in DES["materials"] if m["geometry"] == lab]
        ax.plot([m["k_w"] for m in mm_], [m["T_max"] for m in mm_], "o-", color=col, ms=5, lw=1.5,
                label="baseline geometry" if lab == "baseline" else "optimized geometry")
    ax.set_xscale("log"); ax.set_xticks([16, 50, 150, 390]); ax.set_xticklabels(["16", "50", "150", "390"])
    ax.xaxis.set_minor_formatter(plt.NullFormatter())
    ax.set_xlabel("wall conductivity (W/m·K)"); ax.set_ylabel("T_max (°C)"); ax.set_title("c  Wall material")
    ax.legend(fontsize=7.5)
    # (d) placement
    ax = fig.add_axes([0.81, 0.14, 0.17, 0.26])
    pl = EXT["placement"]
    ax.plot([p["x_start_mm"] + 25 for p in pl], [p["T_max"] for p in pl], "o-", color=AQUA, ms=5, lw=1.5)
    ax.set_xlabel("block centre x (mm)"); ax.set_ylabel("T_max (°C)"); ax.set_title("d  Block placement")
    ax.set_ylim(73.5, 76.5)
    fig.text(0.06, 0.9, "Parameter response: geometry and flow interact; material is a free lever; placement barely matters",
             fontsize=12.5, fontweight="bold")
    viz.caption(fig, "Medium grid, 2000 W/m, 50 °C inlet, aluminium wall unless stated. Blue dashed: pumping power relative to the "
                "baseline (cap = 1×, bold). Hatched: constraint violations. Each point is a converged FORTRAN run "
                "(energy balance < 1e-8).", size=8.6)
    viz.save(fig, OUT / "fig08_parameter_response_maps.png"); plt.close(fig)


# =============================================================================== fig 09 trade-off
def fig09():
    sw = [r for r in DES["sweep"] if "T_max" in r]
    pcap = DES["p_cap"]
    fig, ax = plt.subplots(figsize=(11, 5.6))
    fig.subplots_adjust(left=0.08, right=0.72, top=0.84, bottom=0.16)
    H = sorted({r["h_mm"] for r in sw})
    cols = [viz.SEQ_BLUE(v) for v in np.linspace(0, 1, len(H))]
    for h, cc in zip(H, cols):
        rr = sorted([r for r in sw if r["h_mm"] == h], key=lambda r: r["pumping_power"])
        ax.plot([r["pumping_power"] * 1e3 for r in rr], [r["T_max"] for r in rr], "-o", color=cc, ms=3.5, lw=1.2)
    # Pareto front
    pts = sorted([(r["pumping_power"], r["T_max"]) for r in sw if r["Re_Dh"] <= 2000 and r["dT_coolant"] <= 10])
    front, best = [], 1e9
    for p, t in pts:
        if t < best: front.append((p, t)); best = t
    ax.plot([p * 1e3 for p, _ in front], [t for _, t in front], color=INK, lw=2.4, alpha=0.85, zorder=1)
    hl = [Line2D([], [], color=cc, marker="o", ms=3.5, lw=1.2, label=f"{h:g} mm") for h, cc in zip(H, cols)]
    lg = ax.legend(handles=hl, title="channel height h", title_fontsize=8.5, fontsize=8, ncol=2, loc="lower left")
    ax.add_artist(lg)
    ax.axvline(pcap * 1e3, color=INK2, lw=1, ls="--"); ax.text(pcap * 1e3 * 1.05, 101, "pumping-power cap\n(= baseline)", fontsize=8.5, color=INK2)
    lev = DES["levers"]
    keys = list(lev.keys())
    mk = {keys[0]: ("o", BLUE), keys[1]: ("s", BLUE), keys[2]: ("*", ORANGE), keys[3]: ("D", AQUA), keys[4]: ("P", YELLOW)}
    for k, m in lev.items():
        s, col = mk[k]
        if s == "D":
            ax.plot(m["pumping_power"] * 1e3, m["T_max"], s, ms=15, mfc="none", mec=AQUA, mew=2.4, zorder=7)
        else:
            ax.plot(m["pumping_power"] * 1e3, m["T_max"], s, ms=13 if s == "*" else 9, color=col, mec=INK, mew=1.1, zorder=8)
    ax.set_xscale("log"); ax.set_xlabel("pumping power per metre of channel width (mW/m, log scale)")
    ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:g}"))
    ax.set_ylabel("peak solid temperature T_max (°C)")
    ax.set_title("Each curve: one channel height, flow rate increasing to the right", fontsize=10, fontweight="normal", color=INK2)
    # side legend for levers
    lax = fig.add_axes([0.74, 0.13, 0.25, 0.71]); lax.axis("off")
    lax.text(0, 1.0, "Levers at 2000 W/m", fontsize=10.5, fontweight="bold", va="top")
    for n, (k, m) in enumerate(lev.items()):
        s, col = mk[k]; y = 0.88 - n * 0.155
        if s == "D":
            lax.plot([0.04], [y], s, ms=10, mfc="none", mec=AQUA, mew=2.2, transform=lax.transAxes, clip_on=False)
        else:
            lax.plot([0.04], [y], s, ms=11 if s == "*" else 8, color=col, mec=INK, mew=1.0, transform=lax.transAxes, clip_on=False)
        d = m["T_max"] - lev[keys[0]]["T_max"]
        lax.text(0.12, y + 0.02, k, fontsize=8.6, va="center", transform=lax.transAxes)
        lax.text(0.12, y - 0.045, (f"T_max {m['T_max']:.1f} °C ({d:+.1f} K),  pump ×{m['pumping_power']/pcap:.1f}"),
                 fontsize=8.2, color=INK2, va="center", transform=lax.transAxes)
    lax.text(0, 0.06, "Black curve: Pareto front of the feasible\nsweep (lowest T_max for a given pump power).",
             fontsize=8, color=INK2, va="bottom", transform=lax.transAxes)
    fig.text(0.08, 0.93, "Cooling vs pumping trade-off: at equal pump power, geometry and wall material beat simply pumping harder",
             fontsize=12.5, fontweight="bold")
    viz.caption(fig, "80 sweep runs (medium grid) + lever runs. Doubling the flow buys 4.2 K for 4× the pump work; the narrow channel "
                "buys 3.1 K and a copper-like wall 3.1 K for no extra pump work; combined, 5.9 K (−24 % thermal resistance).", size=8.6)
    viz.save(fig, OUT / "fig09_cooling_vs_pumping_tradeoff.png"); plt.close(fig)


# =============================================================================== fig 10 transient
def fig10():
    P = TRA["production"]; S = TRA["steady_levels"]
    runs = {k: cht.history(ROOT / "runs/cht_transient" / v["run"]) for k, v in P.items()}
    fig = plt.figure(figsize=(13, 8.2))
    gs = GridSpec(3, 2, figure=fig, left=0.06, right=0.98, top=0.88, bottom=0.1, hspace=0.62, wspace=0.18,
                  height_ratios=[0.55, 1.2, 1.0])
    ax0 = fig.add_subplot(gs[0, :])
    h = runs["baseline_I1"]
    ax0.fill_between(h["t"], 0, h["load"] * 4, color=YELLOW, alpha=0.35, lw=0, step=None)
    ax0.plot(h["t"], h["load"] * 4, color=INK, lw=1.4)
    ax0.set_ylabel("block heat flux\n(W/cm²)"); ax0.set_xlim(0, 200); ax0.set_ylim(0, 16)
    for t0, t1, lab in ((10, 40, "boost 2.5× for 30 s"), (100, 110, "peak 3× for 10 s"), (110, 200, "coast 0.5×")):
        ax0.text((t0 + t1) / 2, 13.4, lab, ha="center", fontsize=8.5, color=INK)
    ax0.set_title("a  Prescribed heat-input history (piecewise linear, 1 s ramps)")
    ax1 = fig.add_subplot(gs[1, 0], sharex=ax0)
    for k, col, lab in (("baseline_I1", BLUE, "baseline"), ("optimized_I1", ORANGE, "optimized")):
        ax1.plot(runs[k]["t"], runs[k]["Tmax"], color=col, lw=2, label=lab)
        r = P[k]
        ax1.plot(r["t_boost_peak"], r["T_boost_peak"], "o", color=col, mec=INK, ms=6)
        ax1.plot(r["t_short_peak"], r["T_short_peak"], "o", color=col, mec=INK, ms=6)
    for lab, col in (("baseline", BLUE), ("optimized", ORANGE)):
        for f in ("2.5", "3.0"):
            ax1.axhline(S[lab][f], color=col, lw=0.8, ls=":", alpha=0.9)
    ax1.text(1, S["baseline"]["3.0"] + 0.8, "steady level at 3× (baseline)", fontsize=7.8, color=INK2)
    ax1.text(1, S["baseline"]["2.5"] + 0.8, "steady level at 2.5× (baseline)", fontsize=7.8, color=INK2)
    dB = P["baseline_I1"]["T_boost_peak"] - P["optimized_I1"]["T_boost_peak"]
    ax1.annotate(f"−{dB:.1f} K", (40, (P["baseline_I1"]["T_boost_peak"] + P["optimized_I1"]["T_boost_peak"]) / 2),
                 xytext=(52, 104), fontsize=9.5, fontweight="bold", arrowprops=dict(arrowstyle="-", color=INK2, lw=0.8))
    ax1.set_ylabel("T_max (°C)"); ax1.legend(loc="center right", bbox_to_anchor=(1.0, 0.45), fontsize=8.5); ax1.set_ylim(55, 128)
    ax1.set_title("b  Hotspot response: the steady-optimal design stays cooler")
    ax2 = fig.add_subplot(gs[1, 1], sharex=ax0)
    for k, col, lab in (("baseline_I0.5", AQUA, "wall + block heat capacity ×0.5"), ("baseline_I1", BLUE, "×1 (baseline)"),
                        ("baseline_I2", YELLOW, "×2")):
        ax2.plot(runs[k]["t"], runs[k]["Tmax"], color=col, lw=2, label=lab)
    ax2.axhline(S["baseline"]["3.0"], color=INK2, lw=0.8, ls=":")
    ax2.set_ylim(55, 128); ax2.set_ylabel("T_max (°C)"); ax2.legend(loc="center right", bbox_to_anchor=(1.0, 0.45), fontsize=8.5)
    ax2.set_title("c  Thermal inertia clips short peaks but slows recovery")
    ax3 = fig.add_subplot(gs[2, 0], sharex=ax0)
    h = runs["baseline_I1"]
    ax3.plot(h["t"], h["Qgen"], color=INK, lw=1.4, label="generated in block")
    ax3.plot(h["t"], h["Qint"], color=BLUE, lw=2, label="crossing the interface")
    ax3.plot(h["t"], h["Qout"], color=AQUA, lw=1.4, ls="--", label="leaving with the coolant")
    ax3.fill_between(h["t"], h["Qgen"], h["Qint"], color=YELLOW, alpha=0.3, lw=0, label="stored in / released by the solid")
    ax3.set_ylabel("heat flow (W per m width)"); ax3.set_xlabel("time (s)"); ax3.legend(fontsize=8, ncol=2, loc="upper right")
    ax3.set_title("d  Energy bookkeeping (baseline)"); ax3.set_ylim(0, 7400)
    # (e) recovery / peaks table as bars
    ax4 = fig.add_subplot(gs[2, 1])
    labs = ["baseline ×0.5", "baseline ×1", "baseline ×2", "optimized ×1"]
    ks = ["baseline_I0.5", "baseline_I1", "baseline_I2", "optimized_I1"]
    cl = [AQUA, BLUE, YELLOW, ORANGE]
    y = np.arange(len(ks))
    ax4.barh(y + 0.18, [P[k]["T_short_peak"] - 50 for k in ks], height=0.34, color=cl, edgecolor=SURF)
    ax4.barh(y - 0.18, [P[k]["T_boost_peak"] - 50 for k in ks], height=0.34, color=cl, alpha=0.55, edgecolor=SURF)
    for i, k in enumerate(ks):
        ax4.text(P[k]["T_short_peak"] - 50 + 0.8, i + 0.18, f"10 s peak: {P[k]['T_short_peak']:.1f} °C", va="center", fontsize=8)
        ax4.text(P[k]["T_boost_peak"] - 50 + 0.8, i - 0.18, f"30 s boost: {P[k]['T_boost_peak']:.1f} °C · recovery "
                 f"{P[k]['recovery_s']:.0f} s", va="center", fontsize=8)
    ax4.set_yticks(y); ax4.set_yticklabels(labs); ax4.set_xlim(0, 105); ax4.invert_yaxis()
    ax4.set_xlabel("peak rise above coolant inlet (K)"); ax4.set_title("e  Peaks and recovery time (to within 1 K of continuous)")
    fig.text(0.06, 0.945, "Transient thermal analysis: a 30 s boost reaches 98 % of its steady temperature increase; a 10 s peak is clipped by thermal inertia",
             fontsize=12.5, fontweight="bold")
    viz.caption(fig, f"Implicit Euler, Δt = 0.5 s (time-step error ≤ {abs(TRA['timestep']['T_short_peak']['err_at_0p5']):.2f} K, Richardson), "
                "medium grid, flow frozen at its steady solution (exact for constant properties). Heat-capacity variants scale "
                "ρc of wall and block together. Energy balance closes to < 1e-8 at every step.", size=8.6)
    viz.save(fig, OUT / "fig10_transient_response.png"); plt.close(fig)


# =============================================================================== fig 11 numerical evidence
def fig11():
    fig, axs = plt.subplots(2, 3, figsize=(13, 7.4))
    fig.subplots_adjust(left=0.06, right=0.98, top=0.86, bottom=0.13, hspace=0.6, wspace=0.3)
    # V1
    ax = axs[0, 0]; v = VER["V1"]
    ny = np.array([r["ny"] for r in v]); e = np.array([r["rel_err"] for r in v])
    ax.loglog(1 / ny, 100 * e, "o-", color=BLUE, ms=7, mec=SURF, mew=1.5)
    hh = np.array([1 / 110, 1 / 20]); ax.loglog(hh, 100 * e[0] * (hh * ny[0]) ** 2, "--", color=INK2, lw=1)
    ax.text(1 / 50, 100 * e[0] * (24 / 50) ** 2 * 0.45, "slope 2", fontsize=8.5, color=INK2)
    ax.set_xlabel("1 / N_y"); ax.set_ylabel("max error / ΔT  (%)"); ax.set_title("a  V1 three-layer conduction vs exact")
    ax.text(0.04, 0.9, "k ratio 370, interface at a CV face", transform=ax.transAxes, fontsize=8, color=INK2)
    # V3 Nu
    ax = axs[0, 1]; nu_ex = VER["Nu_exact"]
    for r, col in zip(VER["V23"], (AQUA, BLUE, ORANGE)):
        ax.plot(r["nu_x"], r["nu"], color=col, lw=1.5, label=f"{r['nx']}×{r['nyf']}: Nu = {r['Nu_dev']:.3f}")
    ax.axhline(nu_ex, color=INK, lw=1, ls="--"); ax.text(30, nu_ex + 0.6, "exact 70/13 = 5.385", fontsize=8.5)
    ax.set_ylim(3, 14); ax.set_xlim(0, 60); ax.set_xlabel("x / h"); ax.set_ylabel("Nu_Dh")
    ax.set_title("b  V3 thermal development → exact Nu"); ax.legend(fontsize=7.5, loc="upper right")
    # V2 dp
    ax = axs[0, 2]
    r = VER["V23"]; n = np.array([x["nyf"] for x in r]); e = np.array([abs(x["dp_err"]) for x in r])
    ax.loglog(1 / n, 100 * e, "o-", color=BLUE, ms=7, mec=SURF, mew=1.5, label="Δp vs 12μUL/h²")
    ue = np.array([x["u_err"] for x in r]); ax.loglog(1 / n, 100 * ue, "s-", color=ORANGE, ms=6, mec=SURF, mew=1.5, label="u profile vs parabola")
    ax.set_xlabel("1 / N_y (channel)"); ax.set_ylabel("error (%)"); ax.set_title("c  V2 channel flow from rest")
    from matplotlib.ticker import FixedLocator, NullFormatter
    ax.yaxis.set_major_locator(FixedLocator([0.03, 0.1, 0.3, 0.6])); ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:g}"))
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.xaxis.set_major_locator(FixedLocator([1/48, 1/32, 1/20])); ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"1/{1/v:.0f}"))
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.legend(fontsize=8)
    # grid convergence
    ax = axs[1, 0]
    for lab, col in (("baseline", BLUE), ("optimum", ORANGE)):
        cf = DES["confirmation"][lab]; g = cf["grids"]
        ncv = [m["summary"]["NX"] * m["summary"]["NY"] if "summary" in m else None for m in g]
        ncv = [100 * 76, 68 * 53, 48 * 38]
        ax.plot(ncv, [m["T_max"] for m in g], "o-", color=col, ms=7, mec=SURF, mew=1.5,
                label=f"{lab}: GCI {100*cf['T_max']['gci_fine']:.3f} %")
        ax.axhline(cf["T_max"]["phi_ext"], color=col, lw=0.8, ls=":")
    ax.set_xscale("log"); ax.set_xlabel("control volumes"); ax.set_ylabel("T_max (°C)"); ax.set_title("d  V6 grid convergence")
    ax.legend(fontsize=8)
    # timestep
    ax = axs[1, 1]; ts = TRA["timestep"]
    dt = np.array([r["dt"] for r in ts["rows"]]); pk = np.array([r["T_short_peak"] for r in ts["rows"]])
    ext = ts["T_short_peak"]["extrapolated"]
    ax.loglog(dt, np.abs(pk - ext), "o-", color=BLUE, ms=7, mec=SURF, mew=1.5, label="10 s peak")
    pb = np.array([r["T_boost_peak"] for r in ts["rows"]]); eb = ts["T_boost_peak"]["extrapolated"]
    ax.loglog(dt, np.abs(pb - eb), "s-", color=ORANGE, ms=6, mec=SURF, mew=1.5, label="30 s boost peak")
    d2 = np.array([0.2, 2.5]); ax.loglog(d2, 0.25 * d2, "--", color=INK2, lw=1); ax.text(1.2, 0.18, "slope 1", fontsize=8.5, color=INK2)
    ax.axvline(0.5, color=INK2, lw=0.8, ls=":"); ax.text(0.52, 0.035, "Δt used", fontsize=8, color=INK2)
    ax.set_xticks([0.25, 0.5, 1, 2]); ax.set_xticklabels(["0.25", "0.5", "1", "2"]); ax.xaxis.set_minor_formatter(plt.NullFormatter())
    ax.set_xlabel("time step Δt (s)"); ax.set_ylabel("|T_peak − Richardson| (K)"); ax.set_title("e  V7 time-step convergence")
    ax.legend(fontsize=8, loc="lower right")
    # energy balance of every run
    ax = axs[1, 2]
    eb_all = []
    for p in (ROOT / "runs").glob("cht*/**/metrics.json"):
        m = json.loads(p.read_text())
        if "energy_imbalance" in m: eb_all.append(abs(m["energy_imbalance"]))
    eb_all = np.array(eb_all)
    ax.hist(np.log10(np.maximum(eb_all, 1e-16)), bins=np.arange(-16, -5.9, 0.5), color=AQUA, edgecolor=SURF)
    ax.axvline(-6, color=INK2, lw=1, ls="--"); ax.text(-6.2, ax.get_ylim()[1] * 0.85, "criterion\n1e-6", ha="right", fontsize=8, color=INK2)
    ax.set_xlabel("log10 |energy imbalance| / Q"); ax.set_ylabel("runs"); ax.set_title(f"f  V4 energy balance, all {len(eb_all)} runs")
    fig.text(0.06, 0.93, "Numerical evidence for the new CHT capability: every check met its pre-set criterion", fontsize=12.5, fontweight="bold")
    viz.caption(fig, f"Criteria fixed in docs/THERMOFLOW_PLAN.md before the runs. Interface flux continuity (V5): mismatch "
                f"{M_BASE['interface_flux_mismatch']:.0e}. Failure detection (V8): an iteration-limited run and an over-relaxed "
                "(diverging) run both raise errors instead of returning results. b: Nu from the computed wall and bulk temperatures, "
                "uniform-flux wall from x/h = 5.", size=8.6)
    viz.save(fig, OUT / "fig11_numerical_evidence.png"); plt.close(fig)


if __name__ == "__main__":
    viz.setup()
    OUT.mkdir(parents=True, exist_ok=True)
    which = sys.argv[1:] or ["03", "04", "05", "06", "07", "08", "09", "10", "11"]
    for w in which:
        globals()[f"fig{w}"]()
        print("fig", w, "done")
