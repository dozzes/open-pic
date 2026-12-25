#!/usr/bin/env python3
"""Linear theory of the mirror (and oblique ion-cyclotron) instability in the
hybrid model: bi-Maxwellian ions, massless electrons with isothermal pressure,
for the case sim/tasks/04_VERIFICATION/MIRROR_INSTABILITY.

Units: Wci, V_A, d_i (of n0, B0); B0 along z, k = (k_perp, 0, k_par).

Ions: the hot-plasma susceptibility of a non-drifting bi-Maxwellian (Stix,
Waves in Plasmas, 1992, eqs. 11-79, 11-80), normalised (w_pi = Wci = 1):
J_i = sigma E with sigma = -i w chi. Thermal speeds w^2 = 2 T/m, so
w_par^2 = beta_par, w_perp^2 = beta_perp (beta of the ions, in V_A^2).

Electrons: E + u_e x z + i k c_e^2 dn = 0 with dn = k.J_i/w (quasi-neutral
continuity), c_e^2 = Te/(m_i V_A^2); Ampere without displacement current:
i k x b = J_i - u_e, b = k x E/w. Eliminating u_e (perp from Ohm's law, par
free) leaves a 3 x 3 system in E; its determinant is the dispersion function.

Checks (--check):
  cold limit of the tensor vs the cold-plasma one;
  parallel k vs the parallel hybrid relation of sim/lib/linear.lua
    (proton-cyclotron growth of a T_perp > T_par plasma);
  the mirror threshold beta_perp (T_perp/T_par - 1) = 1 (cold electrons)
    from the k -> 0 growth rate changing sign.

Usage:
  python tools/mirror_theory.py --check
  python tools/mirror_theory.py --case                         # rates of the case
  python tools/mirror_theory.py --bpar 1 --A 3 --L 32 --m 6    # box modes
"""
import argparse
import numpy as np
from scipy.special import wofz, ive


def Z(zeta):
    return 1j*np.sqrt(np.pi)*wofz(zeta)


def chi_ion(w, kperp, kpar, bpar, A, nmax=None):
    """Normalised susceptibility tensor of bi-Maxwellian protons (Omega = 1)."""
    wpar = np.sqrt(bpar)
    wperp2 = A*bpar
    Tr = A                                  # T_perp/T_par
    lam = kperp**2*wperp2/2.0
    if nmax is None:
        nmax = int(10 + 3*lam)
    chi = np.zeros((3, 3), complex)
    for n in range(-nmax, nmax + 1):
        if lam > 0:
            G = ive(n, lam)                 # e^-lam I_n(lam)
            Gp = 0.5*(ive(n - 1, lam) + ive(n + 1, lam)) - G
            Gl = G/lam
        else:
            G = 1.0 if n == 0 else 0.0
            Gp = (-1.0 if n == 0 else (0.5 if abs(n) == 1 else 0.0))
            Gl = 0.5 if abs(n) == 1 else 0.0  # n^2 G/lam -> 1/2 for |n| = 1
        zeta = (w - n)/(kpar*wpar)
        Zn = Z(zeta)
        fac = ((w - n)*Tr + n)              # ((w - n) T_perp + n T_par)/T_par
        An = (Tr - 1.0)/w + fac/(w*kpar*wpar)*Zn
        Bn = fac/(w*kpar)*(1.0 + zeta*Zn)
        n2Gl = n*n*Gl if lam > 0 else (Gl if abs(n) == 1 else 0.0)
        nGl = n*Gl if lam > 0 else (n*Gl)
        chi[0, 0] += n2Gl*An
        chi[0, 1] += 1j*n*Gp*An
        chi[0, 2] += kperp*nGl*Bn
        chi[1, 1] += (n2Gl - 2*lam*Gp)*An
        chi[1, 2] += -1j*kperp*Gp*Bn
        chi[2, 2] += 2*(w - n)/(kpar*wperp2)*G*Bn
    chi = chi/w
    chi[1, 0] = -chi[0, 1]
    chi[2, 0] = chi[0, 2]
    chi[2, 1] = -chi[1, 2]
    return chi


def chi_cold(w):
    """Cold protons, normalised."""
    S = -1.0/(w*w - 1.0)
    D = 1.0/(w*(w*w - 1.0))
    P = -1.0/(w*w)
    return np.array([[S, -1j*D, 0], [1j*D, S, 0], [0, 0, P]], complex)


def dispersion_matrix(w, kperp, kpar, sigma, ce2):
    k = np.array([kperp, 0.0, kpar])
    k2 = k @ k
    M = np.zeros((3, 3), complex)
    # columns: E components; dn = k.sigma E / w
    for c in range(3):
        E = np.zeros(3, complex); E[c] = 1.0
        J = sigma @ E
        dn = (k @ J)/w
        G = E + 1j*k*ce2*dn                    # = -u_e x z
        Q = 1j*(k*(k @ E) - k2*E)/w           # i k x b
        M[0, c] = Q[0] - J[0] + G[1]          # Ampere x with u_ex = G_y
        M[1, c] = Q[1] - J[1] - G[0]          # Ampere y with u_ey = -G_x
        M[2, c] = G[2]                        # parallel Ohm
    return M


def D(w, kperp, kpar, bpar, A, ce2=0.0, cold=False):
    chi = chi_cold(w) if cold else chi_ion(w, kperp, kpar, bpar, A)
    sigma = -1j*w*chi
    return np.linalg.det(dispersion_matrix(w, kperp, kpar, sigma, ce2))


def root(f, w0, w1=None, tol=1e-12, it=200):
    w1 = w0*(1 + 1e-3) + 1e-4j if w1 is None else w1
    f0, f1 = f(w0), f(w1)
    for _ in range(it):
        if f1 == f0:
            break
        w2 = w1 - f1*(w1 - w0)/(f1 - f0)
        if abs(w2 - w1) < tol*(1 + abs(w2)):
            return w2
        w0, f0, w1, f1 = w1, f1, w2, f(w2)
    return w1 if abs(f1) < 1e-8 else None


def mirror_root(kperp, kpar, bpar, A, ce2=0.0, gmin=1e-6, gmax=2.0):
    """Growth rate of the non-propagating mirror root w = i gamma, or None.
    D is real on the imaginary axis: the largest gamma where it changes sign
    on a log scan, refined by bisection."""
    f = lambda g: D(1j*g, kperp, kpar, bpar, A, ce2).real
    gs = np.logspace(np.log10(gmin), np.log10(gmax), 120)
    fs = [f(g) for g in gs]
    for i in range(len(gs) - 1, 0, -1):
        if fs[i - 1]*fs[i] < 0:
            lo, hi, flo = gs[i - 1], gs[i], fs[i - 1]
            for _ in range(80):
                mid = np.sqrt(lo*hi)
                fm = f(mid)
                if fm*flo <= 0:
                    hi = mid
                else:
                    lo, flo = mid, fm
            return np.sqrt(lo*hi)
    return None


def parallel_D(w, k, s, bpar, A):
    """sim/lib/linear.lua: D = k^2 - s w - [w/(k a) Z(zeta) + (A - 1)(1 + zeta Z)],
    zeta = (w + s)/(k a), a = sqrt(beta_par); s = +1 right, -1 left hand."""
    a = np.sqrt(bpar)
    zeta = (w + s)/(k*a)
    Zz = Z(zeta)
    return k*k - s*w - (w/(k*a)*Zz + (A - 1.0)*(1.0 + zeta*Zz))


def check():
    ok = True
    # 1. cold limit
    w, kp, kz = 0.37 + 0.01j, 0.4, 0.3
    hot = chi_ion(w, kp, kz, 1e-8, 1.0)
    err = np.abs(hot - chi_cold(w)).max()/np.abs(chi_cold(w)).max()
    print(f"cold limit of the tensor: rel. err {err:.2e}")
    ok &= err < 1e-5
    # Onsager symmetry of the Hermitian part for real w, isotropic
    # 2. parallel proton-cyclotron instability: L wave (s = -1 here, as the
    #    left-hand wave rotates with the ions)
    bpar, A = 1.0, 3.0
    for k in (0.3, 0.5, 0.7):
        wp = root(lambda w: parallel_D(w, k, -1, bpar, A), 0.4 + 0.05j)
        wo = root(lambda w: D(w, 1e-4, k, bpar, A), wp*(1 + 1e-3))
        print(f"parallel k = {k}: linear.lua relation {wp:.6f}, oblique code at k_perp = 1e-4 {wo:.6f}")
        ok &= abs(wo - wp) < 1e-5*abs(wp)
    # 3. mirror threshold (Hellinger 2007; isotropic electrons of beta_e):
    #    Gamma = beta_perp (A - 1) - 1 - (A - 1)^2/(2 (1/beta_par + 1/beta_e))
    for bpar, ce2 in ((1.0, 0.0), (2.0, 0.0), (1.0, 0.5), (2.0, 1.0)):
        be = 2*ce2
        den = 2*(1/bpar + 1/be) if be > 0 else np.inf
        gam = lambda A: A*bpar*(A - 1) - 1 - (A - 1)**2/den
        lo, hi = 1.0001, 10.0
        for _ in range(60):
            mid = 0.5*(lo + hi)
            lo, hi = (lo, mid) if gam(mid) > 0 else (mid, hi)
        At = 0.5*(lo + hi)
        k, th = 0.01, np.radians(85)
        below = mirror_root(k*np.sin(th), k*np.cos(th), bpar, At*0.98, ce2)
        above = mirror_root(k*np.sin(th), k*np.cos(th), bpar, At*1.02, ce2)
        good = below is None and above is not None
        print(f"mirror threshold beta_par = {bpar}, beta_e = {be}: A = {At:.4f}; "
              f"gamma at 0.98 A: {below}, at 1.02 A: {above}")
        ok &= good
    print("CHECK", "PASSED" if ok else "FAILED")


def growth_map(bpar, A, ce2, L, mmax):
    """Mirror growth rates of the box modes (m_par, m_perp) of a periodic L x L box."""
    out = []
    for mz in range(1, mmax + 1):
        for mx in range(1, mmax + 1):
            kz, kx = 2*np.pi*mz/L, 2*np.pi*mx/L
            g = mirror_root(kx, kz, bpar, A, ce2)
            if g is not None:
                out.append((mz, mx, g, np.degrees(np.arctan2(kx, kz))))
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--case", action="store_true",
                    help="growth rates of the MIRROR_INSTABILITY box modes: "
                         "beta_par = 5, A = 1.7, k at tan(theta) = 2 to B0, L = 40 pi")
    ap.add_argument("--bpar", type=float, default=1.0)
    ap.add_argument("--A", type=float, default=3.0)
    ap.add_argument("--ce2", type=float, default=0.0)
    ap.add_argument("--L", type=float, default=32.0)
    ap.add_argument("--m", type=int, default=6)
    a = ap.parse_args()
    if a.check:
        check()
    elif a.case:
        L, cth, sth = 40.0*np.pi, 1.0/np.sqrt(5.0), 2.0/np.sqrt(5.0)
        print("  m   k_di     gamma/Wci")
        for m in range(1, 13):
            k = 2.0*np.pi*m/L
            g = mirror_root(k*sth, k*cth, 5.0, 1.7)
            print(f" {m:2d}  {k:.4f}   " + ("stable" if g is None else f"{g:.6f}"))
    else:
        rows = growth_map(a.bpar, a.A, a.ce2, a.L, a.m)
        rows.sort(key=lambda r: -r[2])
        print(" m_par m_perp  gamma/Wci  theta")
        for mz, mx, g, th in rows[:20]:
            print(f"  {mz:3d}  {mx:3d}   {g:.6f}  {th:5.1f}")
