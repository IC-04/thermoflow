"""Reproducible figures from run outputs (runs/) -> docs/figures/*.png.

Run the studies first: fdm1d_refine.py, cavity_study.py, natconv_study.py.
Palette: validated categorical slots 1-4 (blue, orange, aqua, yellow) on surface #fcfcfb;
reference data in primary ink; every series direct-labelled (contrast relief for aqua/yellow).
"""
import json, pathlib, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import cdcase, cavity_study, natconv_study

ROOT = cdcase.ROOT
OUT = ROOT / "docs/figures"
SURF, INK, INK2, GRID = "#fcfcfb", "#0b0b0b", "#52514e", "#e4e3df"
S = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100"]
DIVERGING = LinearSegmentedColormap.from_list("coldhot", ["#2a78d6", "#f0efec", "#e34948"])

plt.rcParams.update({
    "figure.facecolor": SURF, "axes.facecolor": SURF, "savefig.facecolor": SURF,
    "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
    "text.color": INK, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
    "axes.spines.top": False, "axes.spines.right": False, "lines.linewidth": 2,
    "font.size": 10, "axes.titlesize": 11, "legend.frameon": False,
})


def label_end(ax, x, y, text, color, dx=4, dy=0):
    ax.annotate(text, (x, y), xytext=(dx, dy), textcoords="offset points",
                color=INK, fontsize=9, va="center",
                bbox=dict(boxstyle="round,pad=0.15", fc=SURF, ec=color, lw=1))


def fig_fdm1d():
    rows = json.loads((ROOT / "runs/fdm1d_refine/results.json").read_text())
    fig, ax = plt.subplots(figsize=(6, 4))
    combos = [("r8", 1.0, "REAL*8, uniform"), ("r8", -1.3, "REAL*8, stretched"),
              ("r4", 1.0, "REAL*4 (as supplied), uniform"), ("r4", -1.3, "REAL*4 (as supplied), stretched")]
    for c, (prec, pw, name) in zip(S, combos):
        rr = [r for r in rows if r["precision"] == prec and r["powerx"] == pw]
        h = np.array([r["dx_last"] for r in rr]); e = np.array([r["linf"] for r in rr])
        ax.loglog(h, e, "-o", color=c, ms=8, mec=SURF, mew=2, label=name)
    h = np.array([2e-3, 0.1]); ax.loglog(h, 0.5 * h, "--", color=INK2, lw=1, label="slope 1:  error = Δx_L / 2")
    ax.set_xlabel("grid spacing at convective wall  Δx_L"); ax.set_ylabel("max |T − T_exact|  (K)")
    ax.set_title("1D conduction (inherited case): first order from the convective BC;\n"
                 "single precision is round-off limited below Δx ≈ 0.02", loc="left")
    ax.set_xlim(1.5e-3, 0.5); ax.legend(loc="lower right", fontsize=8)
    fig.tight_layout(); fig.savefig(OUT / "fdm1d_refinement.png", dpi=160); plt.close(fig)


def fig_cavity():
    names = {2: "upwind", 4: "power law (default)", 1: "central"}
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.6), sharey=True)
    for ax, re in zip(axes, (100, 1000)):
        for c, k in zip(S, (2, 4, 1)):
            wd = ROOT / f"runs/cavity/re{re}_n96_k{k}"
            if not (wd / "u.dat").exists():
                continue
            y, u = cavity_study.centreline_u(wd)
            ax.plot(u, y, color=c, label=f"{names[k]}, 96²")
        col = {100: "Re100", 1000: "Re1000"}[re]
        ax.plot(cavity_study.GHIA[col], cavity_study.GHIA["y"], "o", ms=6, mfc=SURF, mec=INK,
                mew=1.5, label="Ghia et al. (1982)")
        ax.set_title(f"Re = {re}: u on vertical centreline x = 0.5", loc="left")
        ax.set_xlabel("u / U_lid"); ax.legend(loc="lower right", fontsize=8)
    axes[0].set_ylabel("y / L")
    fig.tight_layout(); fig.savefig(OUT / "cavity_centreline.png", dpi=160); plt.close(fig)

    rows = json.loads((ROOT / "runs/cavity/results.json").read_text())
    fig, ax = plt.subplots(figsize=(6, 4.2))
    for c, k in zip(S, (2, 4, 1)):
        rr = [r for r in rows if r["re"] == 1000 and r["kscheme"] == k and "failed" not in r]
        h = np.array([1 / r["ncv"] for r in rr])
        e = np.array([abs(r["psi_min_abs"] - cavity_study.PSI_BP_RE1000) / cavity_study.PSI_BP_RE1000 for r in rr])
        ax.loglog(h, 100 * e, "-o", color=c, ms=8, mec=SURF, mew=2, label=names[k])
        label_end(ax, h[-1], 100 * e[-1], names[k], c, dx=-8, dy=-12)
    ax.axhline(3, color=INK2, lw=1, ls=":"); ax.text(1/95, 3.3, "3 % acceptance target", color=INK2, fontsize=9)
    ax.set_xlabel("h = 1/N"); ax.set_ylabel("|ψ_min| error vs Botella–Peyret  (%)")
    ax.set_title("Lid-driven cavity, Re = 1000: scheme false diffusion\n"
                 "(central at N = 24 diverged: cell Péclet ≈ 40)", loc="left")
    ax.legend(loc="upper left", fontsize=8)
    fig.tight_layout(); fig.savefig(OUT / "cavity_re1000_scheme_convergence.png", dpi=160); plt.close(fig)


def fig_natconv():
    fig, axes = plt.subplots(1, 4, figsize=(13, 3.6))
    for ax, ra in zip(axes, ("1e+03", "1e+04", "1e+05", "1e+06")):
        wd = ROOT / f"runs/natconv/ra{ra}_n90_p1.5_k4"
        x, y, T = cdcase.read_field(wd / "t.dat")
        cs = ax.contourf(x, y, T, levels=np.linspace(0, 1, 21), cmap=DIVERGING)
        xu, yv, psi = cavity_study.stream_function(wd)
        lev = np.linspace(psi.min(), 0, 10)[1:-1]
        ax.contour(xu, yv, psi, levels=lev, colors=INK, linewidths=0.7, linestyles="solid")
        ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([]); ax.grid(False)
        ax.set_title(f"Ra = $10^{ra[-1]}$", loc="left")
    cb = fig.colorbar(cs, ax=axes, shrink=0.85, ticks=[0, 0.5, 1]); cb.set_label("T  (hot wall = 1, left)")
    fig.suptitle("Natural convection, de Vahl Davis cavity, 90² stretched grid: isotherms (colour), streamlines (lines)",
                 x=0.01, ha="left", fontsize=11)
    fig.savefig(OUT / "natconv_fields.png", dpi=160, bbox_inches="tight"); plt.close(fig)

    hort = {1e4: 2.245, 1e5: 4.522, 1e6: 8.825}
    fig, ax = plt.subplots(figsize=(6, 4.2))
    for c, ra, dy in zip(S[1:], (1e4, 1e5, 1e6), (0, 9, -9)):
        hs, es = [], []
        for n in (40, 60, 90):
            r = natconv_study.postprocess(ROOT / f"runs/natconv/ra{ra:.0e}_n{n}_p1.5_k4")
            hs.append(1 / n); es.append(100 * abs(r["Nu_mean"] - hort[ra]) / hort[ra])
        lab = f"Ra = $10^{int(np.log10(ra))}$"
        ax.loglog(hs, es, "-o", color=c, ms=8, mec=SURF, mew=2, label=lab)
        label_end(ax, hs[0], es[0], lab, c, dx=6, dy=dy)
    h = np.array([1/95, 1/38]); ax.loglog(h, 0.15 * (h * 90) ** 2, "--", color=INK2, lw=1)
    ax.text(1/70, 0.15 * (90/70) ** 2 * 0.6, "slope 2", color=INK2, fontsize=9)
    ax.set_xlabel("h = 1/N  (same wall-clustered mapping on every grid)")
    ax.set_ylabel("|Nu − Nu_Hortmann| / Nu_Hortmann  (%)")
    ax.set_title("Mean Nusselt number converges at second order\n(power-law scheme, inherited solver)", loc="left")
    ax.set_xlim(1/110, 1/30); ax.legend(loc="lower right", fontsize=8)
    fig.tight_layout(); fig.savefig(OUT / "natconv_nu_convergence.png", dpi=160); plt.close(fig)


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    fig_fdm1d(); fig_cavity(); fig_natconv()
    print("figures written to", OUT)
