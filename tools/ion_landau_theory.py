#!/usr/bin/env python3
"""
Ion Landau damping of an ion-acoustic standing wave in the hybrid model,
for the case sim/tasks/04_VERIFICATION/ION_LANDAU_DAMPING.

Maxwellian ions (thermal speed vti = sqrt(Ti/mi)), isothermal massless
electrons (Boltzmann: e phi = Te dn/n0), k along B0. Units: k = 1, c_s =
sqrt(Te/mi) = 1, so t is in 1/(k c_s) and vti = 1/sqrt(Te/Ti).

Dispersion (the dominant pole):  1 + a_s tau (1 + zeta Z(zeta)) = 0,
zeta = w / (sqrt(2) k vti), tau = Te/Ti. a_s = S^2 k_d/k carries the
scheme: the gradient of cell-centred ln n on faces sees k_d = 2 sin(kh/2)/h
and the CIC scatter and gather weigh the ion response by
S^2 = sinc^4(kh/2) (as in ION_ACOUSTIC); a_s = 1 is the continuum.

Initial value problem: dn(x, 0) = A0 cos(k x), ions at rest on average
(the case loads it so). The linearised Vlasov equation for the Fourier
amplitude g(v, t) of f_i,

   dg/dt = -i k v g + i k a_s (e phi/mi) f0'(v),   e phi/mi = c_s^2 dn/n0,

is integrated on a velocity grid (the free streaming exactly, the field
term by RK4): A(t) = Re dn(t)/A0 is the exact linear response, with the
ballistic transient of the initial perturbation and every damped pole.

The case fits the decay rate and the frequency on the extrema of A(t)
after the transient; --fit does the same on the exact curve, to check
that the fit window recovers the pole.

Usage:
   python tools/ion_landau_theory.py --tau 3 [--kh 0.19635] [--fit t1 t2]
"""

import argparse
import numpy as np
from scipy.special import wofz
from scipy.optimize import fsolve


def Z(z):
    return 1j*np.sqrt(np.pi)*wofz(z)


def pole(tau, a_s, z0=1.8 - 0.3j):
    def f(v):
        z = v[0] + 1j*v[1]
        r = 1.0 + a_s*tau*(1.0 + z*Z(z))
        return [r.real, r.imag]
    r = fsolve(f, [z0.real, z0.imag], xtol=1e-13)
    z = r[0] + 1j*r[1]
    return z*np.sqrt(2.0/tau)            # w / (k c_s)


def response(tau, a_s, t_end, dt=0.005, nv=6001, vmax=9.0):
    vti = 1.0/np.sqrt(tau)
    v = np.linspace(-vmax*vti, vmax*vti, nv)
    dv = v[1] - v[0]
    f0 = np.exp(-v*v/(2*vti*vti))/np.sqrt(2*np.pi)/vti
    df0 = -v/(vti*vti)*f0
    g = f0.astype(complex)               # dn(0)/n0 = 1 (linear: A0 scales out)
    rot = np.exp(-1j*v*dt)

    def field(gg):
        dn = np.sum(gg)*dv
        return 1j*a_s*dn*df0

    ts, A = [0.0], [1.0]
    nsteps = int(round(t_end/dt))
    for _ in range(nsteps):
        # Strang: half streaming, RK4 field kick over dt, half streaming
        g = g*np.sqrt(rot)
        k1 = field(g)
        k2 = field(g + 0.5*dt*k1)
        k3 = field(g + 0.5*dt*k2)
        k4 = field(g + dt*k3)
        g = g + dt*(k1 + 2*k2 + 2*k3 + k4)/6
        g = g*np.sqrt(rot)
        ts.append(ts[-1] + dt)
        A.append((np.sum(g)*dv).real)
    return np.array(ts), np.array(A)


def extrema_fit(t, A, t1, t2):
    """decay rate and frequency from the extrema of A in [t1, t2]"""
    te, le = [], []
    for i in range(1, len(A) - 1):
        if t1 <= t[i] <= t2 and abs(A[i]) >= abs(A[i - 1]) and abs(A[i]) > abs(A[i + 1]):
            # parabola through three points for the extremum
            y0, y1, y2 = abs(A[i - 1]), abs(A[i]), abs(A[i + 1])
            den = y0 - 2*y1 + y2
            p = 0.5*(y0 - y2)/den if den != 0 else 0.0
            te.append(t[i] + p*(t[1] - t[0]))
            le.append(np.log(y1 - 0.25*(y0 - y2)*p))
    te, le = np.array(te), np.array(le)
    gamma = -np.polyfit(te, le, 1)[0]
    w = np.pi/np.mean(np.diff(te))
    return gamma, w, te


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tau", type=float, default=3.0)
    ap.add_argument("--kh", type=float, default=0.0)
    ap.add_argument("--fit", type=float, nargs=2, default=None)
    ap.add_argument("--tend", type=float, default=16.0)
    a = ap.parse_args()
    a_s = 1.0
    if a.kh > 0:
        q = a.kh/2
        a_s = (np.sin(q)/q)**4*np.sin(q)/q
    w = pole(a.tau, a_s)
    print(f"# Te/Ti = {a.tau}, a_s = {a_s:.6f}: w/(k c_s) = {w.real:.6f}, gamma/(k c_s) = {w.imag:.6f}")
    t, A = response(a.tau, a_s, a.tend)
    for tt in np.arange(0.0, a.tend + 1e-9, 0.5):
        i = int(round(tt/(t[1] - t[0])))
        print(f"{t[i]:6.2f} {A[i]: .6e}")
    if a.fit:
        g, wf, te = extrema_fit(t, A, *a.fit)
        print(f"# fit on extrema t = {a.fit[0]} .. {a.fit[1]} ({len(te)} extrema): "
              f"gamma = {g:.5f} ({100*(-g/w.imag - 1):+.2f} %), w = {wf:.5f} ({100*(wf/w.real - 1):+.2f} %)")


if __name__ == "__main__":
    main()
