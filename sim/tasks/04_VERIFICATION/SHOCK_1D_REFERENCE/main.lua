--[[
   THE QUASI-PERPENDICULAR SHOCK AGAINST AN INDEPENDENT 1D CODE

   The shock of SHOCK_QUASI_PERPENDICULAR (theta_Bn = 85 deg, U = 3.5 VA,
   beta_i = beta_e = 0.2, M_A ~ 5), made strictly one-dimensional
   (sim/lib/shock.lua, one_d): n, U and B are averaged over the 4 x 4 row,
   so that the engine solves the problem of the reference.

   Checks (sim/lib/shock.lua):
   - the shock in an independent 1D hybrid code, tools/hybrid_shock_1d.py
     (h = 0.25 di, 216 ions per cell, 4 seeds; engine: three particle seeds):
                                        reference   engine          tolerance
        V_s / VA                          1.914      1.910 .. 1.915   5 %
        |B| downstream / B0               2.775      2.744 .. 2.761   3 %
        overshoot                         1.961      2.013 .. 2.021   8 %
        ramp width / di                   0.385      0.351 .. 0.356  10 %
        reflected ions, shock-frame vx   -1.035     -1.00 .. -0.96   12 %
        reflected ions, vy                6.962      6.98 .. 7.01     7 %
        reach in front of the ramp / di   0.21       0.16 .. 0.22    <= 1 di
   - Rankine-Hugoniot from the measured fluxes, as in SHOCK_QUASI_PERPENDICULAR

   No specular foot. Specular reflection would put the reflected ions up to
   0.68 u1 sin^2/Wci ~ 3.6 di in front of the ramp. Both codes agree that they
   are not reflected specularly here (v_x ~ -1 VA, not -u1 ~ -5.4 VA): they
   turn in the overshoot (|B| ~ 5 B0) and leave the ramp mostly along y, and
   the field turns them back within a cell. The formula does not apply, so
   the foot is checked against the reference code, not against it. V_s and
   |B| downstream are converged in h (the reference at h = 0.5 di: 1.895 and
   2.754); the ramp is one or two cells wide and is not (0.60 di and an
   overshoot of 1.77 at h = 0.5 di), so the comparison is made at equal h.

   Why the averages. The row of 4 x 4 cells carries waves along B (nearly z):
   behind the shock they reach ~0.4 B0 and heat the ions along B to
   T_par ~ 0.8 m VA^2, against ~0.15 in one dimension, so the 3D shock has a
   speed of its own.

   h = 0.25 di, 180 x 4 x 4 cells, 8 particles per cell (128 per layer), the
   resistivity of h = 0.5 di (alpha doubled), t = 16/Wci.
]]

local here = debug.getinfo(1, "S").source:match("^@(.*[/\\])") or "./"
package.path = here .. "../../../lib/?.lua;" .. package.path

require("shock").run{
   name = "SHOCK_1D_REFERENCE", one_d = true,
   theta = 85.0, U = 3.5, beta_i = 0.2, beta_e = 0.2,
   h = 0.25, alpha = 0.1, wall_alpha = 0.5, ppc_side = 2, L = 45.0, t_end = 16.0,
   tol = { mass = 0.05, momentum = 0.05, tangential = 0.05, efield = 0.05 },
   expect = { reference = { V_s = { 1.914, 0.05 }, B2 = { 2.775, 0.03 }, overshoot = { 1.961, 0.08 },
                            ramp = { 0.385, 0.10 }, vx = { -1.035, 0.12 }, vy = { 6.962, 0.07 }, reach = 1.0 } },
}
