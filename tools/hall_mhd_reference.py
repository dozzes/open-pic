#!/usr/bin/env python3
"""
Hall-MHD reference solutions for the 2.5D periodic hybrid cases
sim/tasks/04_VERIFICATION/ORSZAG_TANG (--problem ot) and
sim/tasks/04_VERIFICATION/DECAYING_TURBULENCE (--problem turb).

Compressible 2.5D Hall-MHD with an isothermal closure p = cs^2 n, solved
pseudo-spectrally (2/3 dealiasing, RK4, k^4 hyperdiffusion on every field).
Units: di = 1, VA = 1 (guide field B0 = 1, density n0 = 1), 1/Wci = 1.

   dn/dt  = -div(n u)
   dm/dt  = -div(m u) - grad p + J x B,           m = n u, J = curl B
   E      = -u x B + J x B / n + eta J              (grad pe / n is a gradient:
                                                    it drops out of curl E)
   dAz/dt = -Ez,  dBz/dt = -(dEy/dx - dEx/dy),    B_perp = curl(Az z)

Initial states (x, y measured from the corner of the periodic box of side
L, k0 = 2 pi / L), density n = 1, Bz = 1:

 ot:   u = v0 (-sin k0 y, sin k0 x, 0),   B_perp = (-b0 sin k0 y, b0 sin 2 k0 x).

 turb: u = (dPhi/dy, -dPhi/dx), B_perp = (dAz/dy, -dAz/dx) with
          Phi = sum_k (a_u / |k|) cos(k.x + phi_u(k)),
          Az  = sum_k (a_b / |k|) cos(k.x + phi_b(k)),
       over the 14 wave vectors k = k0 (m, n) of a half plane
       (n > 0, or n = 0 and m > 0) with m^2 + n^2 <= kmax^2 (kmax = 3);
       every mode has the same amplitude, scaled to the rms values
       v0 (flow) and b0 (field); the phases are
          phi(m, n) = 2 pi frac(sin(12.9898 m + 78.233 n + s) 43758.5453),
       s = 0.37 for the flow and s = 1.91 for the field (uncorrelated
       flow and field: no cross helicity). The hybrid case loads the same
       formulas (turb_modes() below is the definition).

Output: a table of t, K/E0, W/E0 and, for turb, the share of the magnetic
fluctuation power at |k| > kmax k0 (the cascade), with K = <n u^2 / 2>,
W = <|B|^2 / 2> - 1/2 and E0 = K(0) + W(0) (energies in units of
B0^2/(8 pi) per volume). With --spectrum the shell spectrum of the
magnetic fluctuations at t_end is printed as well.

Usage:
   python tools/hall_mhd_reference.py [--problem ot|turb] [--n 128] [--L 64]
          [--v0 0.5] [--b0 0.5] [--cs2 0.58] [--hall 1] [--t-end 64]
          [--dt 0.02] [--every 4.0] [--nu4 auto] [--eta 0.02] [--kmax 3]
          [--spectrum]
"""

import argparse
import numpy as np


def hash_phase(m, n, s):
    v = np.sin(12.9898*m + 78.233*n + s)*43758.5453
    return 2.0*np.pi*(v - np.floor(v))


def turb_modes(kmax):
    """(m, n, phase of the flow, phase of the field) of the turb problem"""
    out = []
    for n in range(0, kmax + 1):
        for m in range(-kmax, kmax + 1):
            if (n == 0 and m <= 0) or m*m + n*n > kmax*kmax:
                continue
            out.append((m, n, hash_phase(m, n, 0.37), hash_phase(m, n, 1.91)))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--problem", choices=("ot", "turb"), default="ot")
    ap.add_argument("--kmax", type=int, default=3)
    ap.add_argument("--spectrum", action="store_true")
    ap.add_argument("--n", type=int, default=128)
    ap.add_argument("--L", type=float, default=64.0)
    ap.add_argument("--v0", type=float, default=0.5)
    ap.add_argument("--b0", type=float, default=0.5)
    ap.add_argument("--cs2", type=float, default=0.58)
    ap.add_argument("--hall", type=float, default=1.0, help="0 gives ideal MHD")
    ap.add_argument("--eta", type=float, default=0.0,
                    help="magnetic diffusivity in di^2 Wci (the hybrid case: alpha h VA)")
    ap.add_argument("--t-end", type=float, default=64.0)
    ap.add_argument("--dt", type=float, default=0.02)
    ap.add_argument("--every", type=float, default=4.0)
    ap.add_argument("--nu4", type=str, default="auto",
                    help="k^4 diffusion coefficient; auto: rate 1 at the dealiasing cutoff")
    a = ap.parse_args()

    N, L = a.n, a.L
    dx = L/N
    x = np.arange(N)*dx
    X, Y = np.meshgrid(x, x, indexing="ij")
    k0 = 2.0*np.pi/L
    kx = np.fft.fftfreq(N, d=dx)*2.0*np.pi
    ky = np.fft.rfftfreq(N, d=dx)*2.0*np.pi
    KX, KY = np.meshgrid(kx, ky, indexing="ij")
    K2 = KX**2 + KY**2
    kcut = (2.0/3.0)*np.pi/dx
    mask = (np.abs(KX) < kcut) & (np.abs(KY) < kcut)
    nu4 = 1.0/kcut**4 if a.nu4 == "auto" else float(a.nu4)
    damp = nu4*K2**2

    fft = np.fft.rfft2
    ifft = lambda f: np.fft.irfft2(f, s=(N, N))

    def dxf(f): return ifft(1j*KX*f)
    def dyf(f): return ifft(1j*KY*f)

    # state in Fourier space: n, mx, my, mz, Az, Bz
    v0, b0 = a.v0, a.b0
    n = np.ones((N, N))
    if a.problem == "ot":
        ux, uy = -v0*np.sin(k0*Y), v0*np.sin(k0*X)
        Az = b0*(np.cos(k0*Y)/k0 + np.cos(2.0*k0*X)/(2.0*k0))
    else:
        modes = turb_modes(a.kmax)
        cu = v0*np.sqrt(2.0/len(modes))
        cb = b0*np.sqrt(2.0/len(modes))
        ux, uy, Az = np.zeros((N, N)), np.zeros((N, N)), np.zeros((N, N))
        for m, q, pu, pb in modes:
            kk = k0*np.hypot(m, q)
            th = k0*(m*X + q*Y)
            ux += -cu*k0*q/kk*np.sin(th + pu)
            uy += cu*k0*m/kk*np.sin(th + pu)
            Az += cb/kk*np.cos(th + pb)
    Bz = np.ones((N, N))
    S = [fft(n), fft(n*ux), fft(n*uy), fft(0.0*n), fft(Az), fft(Bz)]

    def rhs(S):
        nh, mxh, myh, mzh, Azh, Bzh = S
        n = ifft(nh)
        mx, my, mz = ifft(mxh), ifft(myh), ifft(mzh)
        ux, uy, uz = mx/n, my/n, mz/n
        Bx, By, Bz = ifft(1j*KY*Azh), ifft(-1j*KX*Azh), ifft(Bzh)
        Jx, Jy, Jz = ifft(1j*KY*Bzh), ifft(-1j*KX*Bzh), ifft(K2*Azh)
        p = a.cs2*n
        fx = Jy*Bz - Jz*By
        fy = Jz*Bx - Jx*Bz
        fz = Jx*By - Jy*Bx
        dn = -(1j*KX*fft(mx) + 1j*KY*fft(my))
        dmx = -(1j*KX*fft(mx*ux + p) + 1j*KY*fft(mx*uy)) + fft(fx)
        dmy = -(1j*KX*fft(my*ux) + 1j*KY*fft(my*uy + p)) + fft(fy)
        dmz = -(1j*KX*fft(mz*ux) + 1j*KY*fft(mz*uy)) + fft(fz)
        # E = -u x B + hall * J x B / n
        Ex = -(uy*Bz - uz*By) + a.hall*fx/n
        Ey = -(uz*Bx - ux*Bz) + a.hall*fy/n
        Ez = -(ux*By - uy*Bx) + a.hall*fz/n
        dAz = -fft(Ez)
        dBz = -(1j*KX*fft(Ey) - 1j*KY*fft(Ex))
        out = []
        dAz = dAz - a.eta*K2*Azh
        dBz = dBz - a.eta*K2*Bzh
        for d, s in zip((dn, dmx, dmy, dmz, dAz, dBz), S):
            out.append(mask*d - damp*s)
        return out

    def energies(S):
        nh, mxh, myh, mzh, Azh, Bzh = S
        n = ifft(nh)
        mx, my, mz = ifft(mxh), ifft(myh), ifft(mzh)
        Bx, By, Bz = ifft(1j*KY*Azh), ifft(-1j*KX*Azh), ifft(Bzh)
        K = np.mean(0.5*(mx*mx + my*my + mz*mz)/n)
        W = np.mean(0.5*(Bx*Bx + By*By + Bz*Bz)) - 0.5
        return K, W

    def spectrum(S):
        # magnetic fluctuation power per wave vector (m, n) in units of k0
        Azh, Bzh = S[4], S[5].copy()
        Bzh[0, 0] = 0.0
        P = K2*np.abs(Azh)**2 + np.abs(Bzh)**2
        w = np.full(P.shape, 2.0)                  # rfft: count the other half plane
        w[:, 0] = 1.0
        if N % 2 == 0: w[:, -1] = 1.0
        kk = np.sqrt(K2)/k0
        return P*w, kk

    def high_share(S):
        P, kk = spectrum(S)
        return P[kk > a.kmax + 0.5].sum()/P.sum()

    K0, W0 = energies(S)
    E0 = K0 + W0
    dt = a.dt
    nsteps = int(round(a.t_end/dt))
    every = max(1, int(round(a.every/dt)))
    print("# N=%d L=%g v0=%g b0=%g cs2=%g hall=%g eta=%g nu4=%.3e dt=%g" %
          (N, L, v0, b0, a.cs2, a.hall, a.eta, nu4, dt))
    turb = a.problem == "turb"
    print("# t_Wci, K/E0, W/E0" + (", high-k share of the magnetic power" if turb else ""))
    def line(t, K, W):
        if turb:
            print("%8.3f %.5f %.5f %.5f" % (t, K/E0, W/E0, high_share(S)), flush=True)
        else:
            print("%8.3f %.5f %.5f" % (t, K/E0, W/E0), flush=True)
    line(0.0, K0, W0)
    for s in range(1, nsteps + 1):
        k1 = rhs(S)
        k2 = rhs([u + 0.5*dt*k for u, k in zip(S, k1)])
        k3 = rhs([u + 0.5*dt*k for u, k in zip(S, k2)])
        k4 = rhs([u + dt*k for u, k in zip(S, k3)])
        S = [u + dt/6.0*(q1 + 2.0*q2 + 2.0*q3 + q4)
             for u, q1, q2, q3, q4 in zip(S, k1, k2, k3, k4)]
        if s % every == 0:
            K, W = energies(S)
            line(s*dt, K, W)
    if a.spectrum:
        P, kk = spectrum(S)
        print("# shell spectrum at t_end: k/k0, magnetic power share")
        tot = P.sum()
        for q in range(1, int(kcut/k0) + 1):
            sel = (kk > q - 0.5) & (kk <= q + 0.5)
            print("%4d %.4e" % (q, P[sel].sum()/tot))


if __name__ == "__main__":
    main()
