"""Fast numerical regression checks (about 15 s in total).

Each tolerance is justified by a measured result recorded in docs/VERIFICATION.md;
the tests fail on solver failure, non-finite output, false convergence, or error growth.
"""
import pathlib, subprocess, sys, math
import numpy as np
import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
import cdcase, gci, fdm1d_refine, cavity_study, natconv_study  # noqa: E402

BASE = ROOT / "runs/test"


def test_gci_reproduces_celik_2008_table1():
    h = [1 / math.sqrt(n) for n in (18000, 8000, 4500)]
    g = gci.gci(6.063, 5.972, 5.863, *h)
    assert abs(g["p"] - 1.53) < 0.01
    assert abs(g["phi_ext"] - 6.1685) < 2e-3
    assert abs(100 * g["gci_fine"] - 2.2) < 0.05


@pytest.mark.parametrize("powerx", [1.0, -1.3])
def test_fdm1d_first_order_wall_error_double_precision(powerx):
    # exact solution is quadratic -> interior stencil exact; the only error is the first-order
    # convective-BC closure, measured as e_wall = dx_L/2 (QG=2, k=h=1). Allow 2 %.
    r = fdm1d_refine.run_case(20, powerx, "r8", BASE / "fdm1d")
    assert np.isfinite(r["linf"])
    assert abs(r["e_wall"] - 0.5 * r["dx_last"]) < 0.02 * 0.5 * r["dx_last"]


def test_fdm1d_original_single_precision_case_matches_its_analytic_column():
    # the supplied case as distributed (REAL*4, NDX=10, POWERX=-1.3): max error 0.0251 K
    r = fdm1d_refine.run_case(10, -1.3, "r4", BASE / "fdm1d")
    assert r["linf"] < 0.03


def test_fdm1d_explicit_path_patch_FDM1D_01():
    # before patch FDM1D-01 the explicit path left interior nodes at 0 and produced NaN at the wall
    wd = BASE / "fdm1d_explicit"; wd.mkdir(parents=True, exist_ok=True)
    S = ROOT / "solvers/fdm1d"
    exe = wd / "probe"
    subprocess.run(["gfortran", "-std=legacy", "-fno-automatic", "-O2", "-I", str(S),
                    str(S / "SOLVER-FDM-1D-IMP-EXP.FOR"), str(ROOT / "cases/probe_fdm1d_explicit/USER.FOR"),
                    "-o", str(exe)], check=True, capture_output=True)
    subprocess.run([str(exe)], cwd=wd, check=True, capture_output=True, timeout=60)
    d = np.loadtxt(wd / "1D-HEAT-CONDUCTION-QGEN.xls")
    assert np.all(np.isfinite(d))
    d = d[-11:]          # OUTPUTT appends a profile every time step; keep the final one (NDX+1 rows)
    assert np.all(d[1:-1, 1] > 1.0), "interior nodes never updated (pre-patch behaviour)"
    # explicit marching to steady state must reproduce the implicit uniform-grid result
    # (max |explicit - exact| on 10 cells = 0.0499 implicit; allow 0.06)
    assert np.max(np.abs(d[:, 1] - d[:, 2])) < 0.06


def test_cavity_re100_central_matches_ghia():
    r = cavity_study.case(100, 48, 0.7, kscheme=1)
    assert r["converged"] and r["resmass"] < 1e-8
    assert r["max_du_ghia"] < 0.01                     # measured 0.0028
    assert abs(r["psi_min_abs"] - 0.103423) / 0.103423 < 0.01   # measured -0.46 %


def test_divergence_is_detected_not_reported_as_converged():
    # central differencing at Re=1000 on 24^2 (cell Peclet ~40) diverges; MAX() drops NaN, so a naive
    # monitor reports convergence. The USER module must stop with an error instead.
    with pytest.raises((RuntimeError, ValueError)):
        cavity_study.case(1000, 24, 0.5, kscheme=1)


def test_natural_convection_ra1e4_mean_nusselt():
    r = natconv_study.case(1e4, 40, 1.5, 4)
    assert abs(r["balance"]) < 1e-9                     # hot/cold wall heat balance (discrete conservation)
    assert abs(r["Nu_mean"] - 2.245) / 2.245 < 0.005    # Hortmann et al. 1990; measured +0.10 %
    assert abs(r["u_max"] - 16.178) / 16.178 < 0.01     # de Vahl Davis 1983; measured -0.16 %


# ----------------------------------------------------------------------------- CHT (ThermoFlow)
import cht, cht_verify  # noqa: E402


def test_cht_composite_wall_matches_exact_solution():
    # three layers (heated block / aluminium wall / still coolant, k ratio ~370), exact piecewise solution;
    # measured 9.5e-5 of the temperature rise on this grid, second order under refinement
    cht_verify.OUT = BASE / "cht_verify"
    r = cht_verify.v1_composite("coarse")
    assert r["rel_err"] < 5e-3
    assert abs(r["ebal"]) < 1e-6


def test_cht_channel_developed_nusselt_and_pressure_drop():
    # uniform-flux wall + adiabatic wall: exact Nu = 70/13; plane Poiseuille dp. Measured -0.004 % / -0.58 %.
    cht_verify.OUT = BASE / "cht_verify"
    r = cht_verify.v23_channel("coarse")
    assert abs(r["Nu_dev"] / float(cht_verify.nu_one_wall_flux_exact()) - 1) < 0.01
    assert abs(r["dp_err"]) < 0.01


def test_cht_baseline_conservation_and_interface_continuity():
    m = cht.run(cht.baseline(grid="coarse"), "cht_baseline_coarse", base=BASE)
    assert abs(m["energy_imbalance"]) < 1e-6
    assert m["interface_flux_mismatch"] < 1e-6
    assert abs(m["Q_interface"] / m["Q_gen"] - 1) < 1e-6
    assert abs(m["T_max"] - 74.225) < 0.1          # GCI-extrapolated value 74.225 C, coarse measured 74.249


def test_cht_transient_steps_conserve_energy():
    c = cht.baseline(grid="coarse", ntstep=20, dtt=0.5, load=[(0.0, 1.0), (1.0, 2.5), (10.0, 2.5)])
    m = cht.run(c, "cht_transient_short", base=BASE)
    h = cht.history(BASE / "cht_transient_short")
    assert np.all(np.abs(h["ebal"]) < 1e-6)
    assert h["Tmax"][-1] > h["Tmax"][0] + 5          # responds to the 2.5x load step


def test_cht_unconverged_run_is_rejected():
    with pytest.raises(RuntimeError):
        cht.run(cht.baseline(grid="coarse", nrept=30), "cht_unconverged", base=BASE, force=True)
