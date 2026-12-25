#!/usr/bin/env python3
"""
Linear stability of a circularly polarised Alfven wave (the pump) in 1D
Hall-MHD with cold ions and isothermal electrons, for the hybrid case
sim/tasks/04_VERIFICATION/PARAMETRIC_DECAY.

Units: di = 1, VA = 1, 1/Wci = 1, B0 = 1 along x, n0 = 1. With
b = By + i Bz, v = uy + i uz, ux and n:

   dn/dt  = -d(n ux)/dx
   n (dux/dt + ux dux/dx) = -cs^2 dn/dx - d(|b|^2/2)/dx
   n (dv/dt  + ux dv/dx)  = db/dx
   db/dt  = d/dx ( -ux b + v - i hall (db/dx)/n )

The pump b = A exp(i phi), v = V exp(i phi), phi = k x - w t, with
w^2 = k^2 (1 - hall w) and V = -(k/w) A, is an exact solution (left-hand
polarisation for hall = 1; hall = 0 gives ideal MHD, w = k). Perturbations
b = exp(i phi) (A + beta), v = exp(i phi) (V + nu), n = 1 + dn, ux = du
with beta, nu, dn, du ~ exp(i q x + lambda t) give a 6 x 6 real-linear
system for (Re beta, Im beta, Re nu, Im nu, dn, du); its eigenvalues
lambda give the growth rate Re lambda of the density mode of wavenumber q
(the lab-frame wavenumber of dn and du is q; beta and nu sit at k + q and
k - q in the lab frame).

With hall = 0 the result is the decay dispersion relation of Derby (1978)
and Goldstein (1978), checked by --check.

Usage:
   python tools/parametric_decay_theory.py --k 0.3 --A 0.3 --cs2 0.1
          [--hall 1] [--L 0] [--check]
   --L > 0 lists the box modes q = 2 pi m / L as well.
"""

import argparse
import numpy as np


def pump(k, A, hall):
    if hall == 0.0:
        w = k
    else:
        w = (-hall*k*k + np.sqrt((hall*k*k)**2 + 4*k*k))/2
    return w, -(k/w)*A


def matrix(q, k, A, cs2, hall):
    """real-linear operator on (br, bi, nr, ni, dn, du), d/dx -> i q"""
    w, V = pump(k, A, hall)
    D = 1j*q
    I2 = np.eye(2)
    J = np.array([[0.0, -1.0], [1.0, 0.0]])        # multiplication by i
    Kop = 1j*k*np.zeros((2, 2)) + k*J + D*I2       # (i k + d/dx) on a complex field
    M = np.zeros((6, 6), dtype=complex)
    # beta: lambda beta = i w beta + K[ -A du + nu - i hall (K beta - i k A dn) ]
    # i.e. K applied to: -A du e_r + nu - i hall K beta - hall k A dn e_r
    Mb = np.zeros((2, 6), dtype=complex)
    Mb[:, 0:2] += w*J                                # i w beta
    Mb[:, 0:2] += -hall*(Kop @ J @ Kop)              # K(-i hall K beta)
    Mb[:, 2:4] += Kop                                # K nu
    er = np.array([1.0, 0.0])
    Mb[:, 5] += Kop @ (-A*er)                        # K(-A du)
    Mb[:, 4] += Kop @ (-hall*k*A*er)                 # K(-hall k A dn) (i * (-i k A dn) * i?)
    M[0:2] = Mb
    # nu: lambda nu = i w nu + K beta - i k A dn - i k V du
    Mn = np.zeros((2, 6), dtype=complex)
    Mn[:, 2:4] += w*J
    Mn[:, 0:2] += Kop
    Mn[:, 4] += J @ (-k*A*er)
    Mn[:, 5] += J @ (-k*V*er)
    M[2:4] = Mn
    # dn: lambda dn = -i q du
    M[4, 5] = -D
    # du: lambda du = -cs2 i q dn - A i q Re beta
    M[5, 4] = -cs2*D
    M[5, 0] = -A*D
    return M


def growth(q, k, A, cs2, hall):
    lam = np.linalg.eigvals(matrix(q, k, A, cs2, hall))
    i = np.argmax(lam.real)
    return lam[i]


def derby(q, k, A, cs2):
    """growth rate of the Derby / Goldstein relation (hall = 0), pump k = w,
    in units k0 = w0 = 1: (W - K)(W^2 - b K^2)((W + K)^2 - 4) = eta^2 K^2 (W^3 + K W^2 - 3 W + K)
    with W = w/w0, K = q/k0 (wavenumber of the density mode), b = cs2/VA^2"""
    K = q/k
    b = cs2
    e2 = A*A
    # polynomial in W
    p1 = np.poly1d([1.0, -K])
    p2 = np.poly1d([1.0, 0.0, -b*K*K])
    p3 = np.poly1d([1.0, 2*K, K*K - 4.0])
    rhs = e2*K*K*np.poly1d([1.0, K, -3.0, K])
    roots = (p1*p2*p3 - rhs).roots
    return max(r.imag for r in roots)*k


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--k", type=float, default=0.3)
    ap.add_argument("--A", type=float, default=0.3)
    ap.add_argument("--cs2", type=float, default=0.1)
    ap.add_argument("--hall", type=float, default=1.0)
    ap.add_argument("--L", type=float, default=0.0)
    ap.add_argument("--check", action="store_true")
    a = ap.parse_args()

    if a.check:
        for q in np.linspace(0.2, 3.0, 15)*a.k:
            g = growth(q, a.k, a.A, a.cs2, 0.0).real
            print(f"q/k0 = {q/a.k:6.3f}  6x6 (hall 0): {g:.6f}   Derby: {derby(q, a.k, a.A, a.cs2):.6f}")
        return

    w, V = pump(a.k, a.A, a.hall)
    print(f"# pump k = {a.k}, w = {w:.6f}, A = {a.A}, cs2 = {a.cs2}, hall = {a.hall}")
    best = (0.0, 0.0, 0.0)
    for q in np.linspace(0.01, 4.0, 800)*a.k:
        lam = growth(q, a.k, a.A, a.cs2, a.hall)
        if lam.real > best[1]:
            best = (q, lam.real, lam.imag)
    print(f"# fastest: q = {best[0]:.5f} (q/k = {best[0]/a.k:.4f}), gamma = {best[1]:.6f}, Im lambda = {best[2]:.6f}")
    if a.L > 0:
        print("# m   q        gamma      Im lambda")
        for m in range(1, int(4*a.k*a.L/(2*np.pi)) + 1):
            q = 2*np.pi*m/a.L
            lam = growth(q, a.k, a.A, a.cs2, a.hall)
            print(f"{m:3d} {q:.5f} {lam.real:.6f} {lam.imag:.6f}")


if __name__ == "__main__":
    main()
