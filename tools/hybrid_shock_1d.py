#!/usr/bin/env python3
"""Independent 1D hybrid code for a piston-driven shock.

Reference values for sim/tasks/04_VERIFICATION/SHOCK_1D_REFERENCE.
Only the model is shared with the engine (kinetic ions, massless isothermal
electrons, uniform resistivity whose friction does not act on the ions); the
code, the grid layout and the time stepping are different: cell-centred
moments and E, B at the cell edges, moments at half steps, velocities
extrapolated to the step, random Maxwellian ions.

The electron force on the ions is u x B of Ohm's law with the ion part taken
from the deposit of v x B, the B every ion feels: the magnetic force on the
ions then cancels against it cell by cell and the total momentum is kept.
With u x B of the averaged u and B instead, a ramp of one cell loses y
momentum (0.28 of the normal flux) and V_s depends on the grid.

Units: lengths di, velocities VA, times 1/Wci, n0 = B0 = 1. The flow enters
at x = 0 with speed U and is reflected by the wall at x = L; B0 is at the
angle theta to x in the x-z plane.

The diagnostics are the ones of sim/lib/shock.lua: the shock is the first
cell where the density averaged over `detect` di exceeds (1 + r_RH)/2; V_s is
the slope of its position over the second half of the run; the other values
are means over the samples of the second half. The y momentum flux of the
downstream window in the shock frame must vanish.

  python tools/hybrid_shock_1d.py                    the case, 4 seeds
  python tools/hybrid_shock_1d.py --h 0.5 --ppc 432  a coarser grid
Needs numpy.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor

import numpy as np


def simulate(seed, a):
    rng = np.random.default_rng(seed)
    h, N = a.h, int(round(a.L/a.h))
    L, w = N*h, 1.0/a.ppc
    bn, bt = np.cos(np.radians(a.theta)), np.sin(np.radians(a.theta))
    vth, Te = np.sqrt(a.beta_i/2), a.beta_e/2
    dt = min(0.005, 0.2*h/12)
    steps = int(round(a.t_end/dt))

    x = (np.arange(N*a.ppc) + 0.5)*h/a.ppc
    v = rng.normal(0, vth, (3, x.size))
    v[0] += a.U
    By, Bz = np.zeros(N + 1), np.full(N + 1, bt)        # at the edges x = i h

    def moments(x, v):
        """n, ux, uy, uz at the cell centres (linear weights, mirrored at the wall)."""
        g = x/h + 0.5
        i = np.minimum(g.astype(int), N)
        f = g - i
        out = []
        for q, sign in ((1.0, 1), (v[0], -1), (v[1], 1), (v[2], 1)):
            s = np.bincount(i, (1 - f)*w*q, N + 2) + np.bincount(i + 1, f*w*q, N + 2)
            s[N] += sign*s[N + 1]
            out.append(s[1:N + 1])
        n = out[0]
        m = [np.maximum(n, 0.05)] + [o/np.maximum(n, 1e-9) for o in out[1:]]
        for q, inflow in zip(m, (1.0, a.U, 0.0, 0.0)):
            q[:2] = inflow
        return m

    def deposited_vxB(x, v, by, bz, n):
        """Mean v x B of the ions of each cell; by, bz at the ions."""
        g = x/h + 0.5
        i = np.minimum(g.astype(int), N)
        f = g - i
        out = []
        for q, sign in ((v[1]*bz - v[2]*by, 1), (v[2]*bn - v[0]*bz, -1), (v[0]*by - v[1]*bn, -1)):
            s = np.bincount(i, (1 - f)*w*q, N + 2) + np.bincount(i + 1, f*w*q, N + 2)
            s[N] += sign*s[N + 1]
            out.append(s[1:N + 1]/n)
        return out

    def E_transverse(By, Bz, m):
        n, ux, uy, uz = m
        by, bz = 0.5*(By[1:] + By[:-1]), 0.5*(Bz[1:] + Bz[:-1])
        Jy, Jz = -np.diff(Bz)/h, np.diff(By)/h
        return -(uz*bn - ux*bz) + Jz*bn/n, -(ux*by - uy*bn) - Jy*bn/n, by, bz, Jy, Jz

    def E_push(By, Bz, m, vxB):
        """E without eta J (the friction does not act on the ions), u x B from the deposit."""
        n, ux, uy, uz = m
        Ey, Ez, by, bz, Jy, Jz = E_transverse(By, Bz, m)
        ln = np.log(n)
        grad = np.zeros(N)
        grad[1:-1] = (ln[2:] - ln[:-2])/(2*h)
        grad[-1] = (ln[-1] - ln[-2])/(2*h)
        E = [-(uy*bz - uz*by) + (Jy*bz - Jz*by)/n - Te*grad, Ey, Ez]
        for e, u, d in zip(E, (uy*bz - uz*by, uz*bn - ux*bz, ux*by - uy*bn), vxB):
            e[2:] += (u - d)[2:]                         # not in the inflow cells
        return E

    def dBdt(By, Bz, m):
        Ey, Ez, _, _, Jy, Jz = E_transverse(By, Bz, m)
        Ey, Ez = Ey + a.eta*Jy, Ez + a.eta*Jz
        r, s = np.zeros(N + 1), np.zeros(N + 1)
        r[1:N], s[1:N] = np.diff(Ez)/h, -np.diff(Ey)/h
        r[N], s[N] = -2*Ez[-1]/h, 2*Ey[-1]/h            # conducting wall
        return r, s

    def faraday(By, Bz, m, substeps=4):
        d = dt/substeps
        for _ in range(substeps):
            k1 = dBdt(By, Bz, m)
            k2 = dBdt(By + d/2*k1[0], Bz + d/2*k1[1], m)
            k3 = dBdt(By + d/2*k2[0], Bz + d/2*k2[1], m)
            k4 = dBdt(By + d*k3[0], Bz + d*k3[1], m)
            By = By + d/6*(k1[0] + 2*k2[0] + 2*k3[0] + k4[0])
            Bz = Bz + d/6*(k1[1] + 2*k2[1] + 2*k3[1] + k4[1])
        return By, Bz

    def gather(q, x):
        e = np.concatenate(([q[0]], q, [-q[-1]]))       # E = 0 at the wall
        g = x/h + 0.5
        i = np.minimum(g.astype(int), N)
        f = g - i
        return e[i]*(1 - f) + e[i + 1]*f

    def reflect(x, v):
        b = x >= L
        x[b] = 2*L - 1e-12 - x[b]
        v[0][b] *= -1

    detect, thr = max(2, int(2.0/h + 0.5)), 0.5*(1 + a.r_rh)
    near, n3, n6 = int(1.0/h), int(3.0/h), int(6.0/h)
    every = max(1, steps//80)
    track, D, Fxy = [], [], []
    m = moments(x, v)
    old = m
    for step in range(1, steps + 1):
        now = [moments(x, v)[0]] + [1.5*m[k] - 0.5*old[k] for k in (1, 2, 3)]
        g = x/h
        i = np.minimum(g.astype(int), N - 1)
        f = g - i
        by, bz = By[i]*(1 - f) + By[i + 1]*f, Bz[i]*(1 - f) + Bz[i + 1]*f
        ex, ey, ez = (gather(q, x) for q in E_push(By, Bz, now, deposited_vxB(x, v, by, bz, now[0])))
        q = dt/2                                         # Boris push
        vm = v + q*np.array([ex, ey, ez])
        t = np.array([np.full_like(by, q*bn), q*by, q*bz])
        vp = vm + np.cross(vm, t, axis=0)
        v = vm + np.cross(vp, 2*t/(1 + (t*t).sum(0)), axis=0) + q*np.array([ex, ey, ez])
        x = x + q*v[0]
        reflect(x, v)
        inside = x > 0
        old, m = m, moments(x[inside], v[:, inside])     # at n + 1/2
        By, Bz = faraday(By, Bz, m)
        x = x + q*v[0]
        reflect(x, v)
        inside = x > 0
        depth = dt*(a.U + 6*vth)                         # the inflow reservoir
        k = rng.poisson(depth*a.ppc/h)
        vn = rng.normal(0, vth, (3, k))
        vn[0] += a.U
        xn = vn[0]*dt - depth*rng.random(k)
        x = np.concatenate((x[inside], xn[xn > 0]))
        v = np.concatenate((v[:, inside], vn[:, xn > 0]), axis=1)

        if step % every or step*dt < 1.5:
            continue
        cell = np.minimum((x/h).astype(int), N - 1)
        n = np.bincount(cell, minlength=N)*w
        hit = np.where(np.convolve(n, np.ones(detect)/detect, "valid")[2:] > thr)[0]
        if hit.size == 0 or (N - hit[0] - 2)*h <= 3.0:
            continue
        s = hit[0] + 2
        track.append((step*dt, s*h))
        if step*dt < 0.5*a.t_end:
            continue
        tr = np.array([p for p in track if p[0] >= 0.25*a.t_end])
        vs = -np.polyfit(tr[:, 0], tr[:, 1], 1)[0]
        b = np.sqrt(bn**2 + (0.5*(By[1:] + By[:-1]))**2 + (0.5*(Bz[1:] + Bz[:-1]))**2)
        back = v[0] + vs < 0
        nr = np.bincount(cell[back], minlength=N)*w
        r = back & (cell <= s) & (cell >= s - near)
        far = np.where(nr[:s + 1] > 0.01)[0]
        grad = (b[2:] - b[:-2])/(2*h)
        a0, b0 = s + int(np.ceil(4/h)), N - int(np.ceil(3/h))
        r2 = (cell >= a0) & (cell < b0)
        flux = ((v[0][r2] + vs)*v[1][r2]).sum()*w/(b0 - a0) - bn*(0.5*(By[1:] + By[:-1]))[a0:b0].mean()
        Fxy.append(flux/((a.U + vs)**2 + (a.beta_i + a.beta_e + bt**2)/2))
        D.append((b[max(1, s - n3):s + n6 + 1].max(), b[a0:b0].mean(),
                  (s - far[0])*h if far.size else 0.0, grad[max(1, s - n3) - 1:s + n3].max(),
                  r.sum(), v[0][r].sum() + vs*r.sum(), v[1][r].sum()))
    tr = np.array([p for p in track if p[0] >= 0.5*a.t_end])
    vs = -np.polyfit(tr[:, 0], tr[:, 1], 1)[0]
    peak, b2, far, grad, cnt, sx, sy = np.array(D).T
    return (vs, peak.mean(), b2.mean(), peak.mean()/b2.mean(), (b2.mean() - 1)/grad.mean(),
            sx.sum()/cnt.sum(), sy.sum()/cnt.sum(), far.mean(), np.mean(Fxy))


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    for name, val in (("h", 0.25), ("L", 45.0), ("t_end", 16.0), ("theta", 85.0), ("U", 3.5),
                      ("beta_i", 0.2), ("beta_e", 0.2), ("eta", 0.025), ("r_rh", 3.32)):
        p.add_argument("--" + name, type=float, default=val)
    p.add_argument("--ppc", type=int, default=216, help="ions per cell")
    p.add_argument("--seeds", type=int, default=4)
    a = p.parse_args()
    with ProcessPoolExecutor(min(a.seeds, 8)) as pool:
        R = np.array(list(pool.map(simulate, range(1, a.seeds + 1), [a]*a.seeds)))
    names = ("V_s / VA", "peak |B| / B0", "B2 / B0", "overshoot", "ramp width / di",
             "reflected v_x / VA (shock frame)", "reflected v_y / VA", "reflected ions reach / di",
             "y momentum flux / normal")
    for q, name in enumerate(names):
        print(f"{name:34s} {R[:, q].mean():8.3f}   seeds {R[:, q].min():.3f} .. {R[:, q].max():.3f}")


if __name__ == "__main__":
    main()
