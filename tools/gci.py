"""Grid Convergence Index, following Celik et al. (2008), J. Fluids Eng. 130:078001.

phi1 = finest grid, phi3 = coarsest; h1 < h2 < h3.
"""
import math


def gci(phi1, phi2, phi3, h1, h2, h3, fs=1.25, maxit=200):
    r21, r32 = h2 / h1, h3 / h2
    e21, e32 = phi2 - phi1, phi3 - phi2
    if e21 == 0 or e32 == 0:
        return dict(p=float("nan"), phi_ext=phi1, gci_fine=0.0, oscillatory=False, note="zero difference")
    s = math.copysign(1.0, e32 / e21)
    p = abs(math.log(abs(e32 / e21))) / math.log(r21)
    for _ in range(maxit):                      # fixed-point iteration, Celik eq. (3)
        q = math.log((r21**p - s) / (r32**p - s))
        pn = abs(math.log(abs(e32 / e21)) + q) / math.log(r21)
        if abs(pn - p) < 1e-12:
            p = pn
            break
        p = pn
    phi_ext = (r21**p * phi1 - phi2) / (r21**p - 1)
    ea21 = abs((phi1 - phi2) / phi1)
    return dict(p=p, phi_ext=phi_ext, ea21=ea21,
                eext21=abs((phi_ext - phi1) / phi_ext),
                gci_fine=fs * ea21 / (r21**p - 1),
                oscillatory=(s < 0))


if __name__ == "__main__":
    # Celik et al. (2008) Table 1, worked example (reattachment length, column phi = x_r/H):
    # N1,N2,N3 = 18000, 8000, 4500 cells -> h = 1/sqrt(N) (2-D); phi = 6.063, 5.972, 5.863
    # expected: p = 1.53, phi_ext = 6.1685, GCI_fine = 2.2 %
    N = (18000, 8000, 4500)
    h = [1 / math.sqrt(n) for n in N]
    out = gci(6.063, 5.972, 5.863, *h)
    print(out)
    assert abs(out["p"] - 1.53) < 0.01 and abs(out["phi_ext"] - 6.1685) < 2e-3 \
        and abs(100 * out["gci_fine"] - 2.2) < 0.05, "GCI implementation does not reproduce Celik Table 1"
    print("Celik et al. (2008) Table 1 reproduced.")
