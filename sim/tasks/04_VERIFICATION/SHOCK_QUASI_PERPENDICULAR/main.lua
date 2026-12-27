--[[
   SUPERCRITICAL QUASI-PERPENDICULAR SHOCK (theta_Bn = 85 deg, M_A ~ 5)

   A flow of U = 3.5 VA (beta_i = beta_e = 0.2, isothermal electrons) is
   driven into a reflecting wall; the shock runs upstream with V_s ~ 1.5 VA,
   so M_A = (U + V_s)/VA ~ 5, above the first critical Mach number (~2.7):
   the resistivity cannot dissipate the shock and a part of the incoming
   ions is reflected at the ramp (Leroy et al. 1982, JGR 87, 5081).

   Checks (sim/lib/shock.lua):
   - Rankine-Hugoniot from the measured fluxes: mass, normal and tangential
     momentum, tangential E, downstream window vs the inflow, shock frame
   - structure: magnetic overshoot (peak |B| / B2 > 1.3), reflected ions in
     front of the ramp (> 0.1 n0), and a ramp narrower than 2 di
   The compression (2.75) is the Rankine-Hugoniot value for gamma = 2, not
   5/3: the ions are heated across B only.

   - the same shock in an independent 1D hybrid code, tools/hybrid_shock_1d.py
     (h = 0.5 di, 432 ions per cell, 4 seeds; engine: this run):
                                        reference   engine   tolerance
        V_s / VA                          1.854      1.907     5 %
        |B| downstream / B0               2.734      2.725     3 %
        overshoot                         1.758      1.832     8 %
        ramp width / di                   0.593      0.56     10 %
        reflected ions, shock-frame vx   -1.094     -1.17     12 %
        reflected ions, vy                6.508      6.24      7 %
        reach in front of the ramp / di   0.25       0.39     <= 1 di

   No specular foot. Specular reflection would put the reflected ions up to
   0.68 u1 sin^2/Wci ~ 3.6 di in front of the ramp. Both codes agree that they
   are not reflected specularly here (v_x ~ -1 VA, not -u1 ~ -5.4 VA): they
   turn in the overshoot (|B| ~ 5 B0) and leave the ramp mostly along y, and
   the field turns them back within a cell. The formula does not apply, so
   the foot is checked against the reference code, not against it. The ramp
   is about one cell wide and is not converged in h: at h = 0.25 di the
   reference gives a ramp of 0.38 di and an overshoot of 1.98 (and still no
   foot), so the comparison is made at equal h.

   h = 0.5 di, 90 x 4 x 4 cells, 27 particles per cell, t = 16/Wci.
]]

local here = debug.getinfo(1, "S").source:match("^@(.*[/\\])") or "./"
package.path = here .. "../../../lib/?.lua;" .. package.path

require("shock").run{
   name = "SHOCK_QUASI_PERPENDICULAR",
   theta = 85.0, U = 3.5, beta_i = 0.2, beta_e = 0.2,
   h = 0.5, L = 45.0, t_end = 16.0,
   tol = { mass = 0.05, momentum = 0.05, tangential = 0.05, efield = 0.05 },
   expect = { overshoot = 1.3, reflected = 0.1, ramp = 2.0, upstream = { 6.0, 15.0 },
              reference = { V_s = { 1.854, 0.05 }, B2 = { 2.734, 0.03 }, overshoot = { 1.758, 0.08 },
                            ramp = { 0.593, 0.10 }, vx = { -1.094, 0.12 }, vy = { 6.508, 0.07 }, reach = 1.0 } },
}
