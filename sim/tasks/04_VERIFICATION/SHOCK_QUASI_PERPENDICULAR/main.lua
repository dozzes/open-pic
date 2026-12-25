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

   Open discrepancy (reported, not checked): the foot. Specular reflection
   puts the reflected ions up to 0.68 u1 sin^2/Wci ~ 3.6 di in front of the
   ramp; here they stay within ~0.4 di (also at h = 0.25 di and at a cell
   resistivity of 0.3). The cross-shock potential is ~0.55 of the ram
   energy, the ions turn in the overshoot (|B| ~ 5 B0) and leave the ramp
   with v_x ~ -1 VA and v_y ~ 6 VA, so the field turns them back at once;
   test particles in the measured fields do the same (the push agrees with
   the fields). Whether the ramp structure itself is right is open.

   h = 0.5 di, 90 x 4 x 4 cells, 27 particles per cell, t = 16/Wci.
]]

local here = debug.getinfo(1, "S").source:match("^@(.*[/\\])") or "./"
package.path = here .. "../../../lib/?.lua;" .. package.path

require("shock").run{
   name = "SHOCK_QUASI_PERPENDICULAR",
   theta = 85.0, U = 3.5, beta_i = 0.2, beta_e = 0.2,
   h = 0.5, L = 45.0, t_end = 16.0,
   tol = { mass = 0.05, momentum = 0.05, tangential = 0.05, efield = 0.05 },
   expect = { overshoot = 1.3, reflected = 0.1, ramp = 2.0, upstream = { 6.0, 15.0 } },
}
