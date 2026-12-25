--[[
   QUASI-PARALLEL SHOCK (theta_Bn = 30 deg, M_A ~ 4.2)

   A flow of U = 2.9 VA (beta_i = beta_e = 0.5) is driven into a reflecting
   wall; the shock runs upstream with V_s ~ 1.3 VA (M_A ~ 4.2). Ions
   reflected or leaking from the ramp escape upstream along B (the field
   points into the upstream at 30 deg), and these backstreaming ions drive
   right-hand resonant beam waves that steepen and convect back into the
   shock (Burgess 1989; Krauss-Varban & Omidi 1991): a broad, unsteady
   shock with an extended upstream.

   Checks (sim/lib/shock.lua): Rankine-Hugoniot from the measured fluxes
   (time-averaged over the second half; the downstream is turbulent, 10 %;
   the window ends halfway to the wall: the Hall term turns B out of the
   coplanarity plane at the piston, B_y ~ -2 B0, and this rotation spreads
   from the wall at the intermediate speed Bx/sqrt(n2) ~ 0.5 VA),
   upstream-moving ions 10-40 di in front of the shock (> 0.01 n0), and
   transverse waves there (rms dB > 0.1 B0).

   h = 1 di, 150 x 4 x 4 cells, 8 particles per cell, t = 40/Wci.
]]

local here = debug.getinfo(1, "S").source:match("^@(.*[/\\])") or "./"
package.path = here .. "../../../lib/?.lua;" .. package.path

require("shock").run{
   name = "SHOCK_QUASI_PARALLEL",
   theta = 30.0, U = 2.9, beta_i = 0.5, beta_e = 0.5,
   h = 1.0, L = 150.0, t_end = 40.0, ppc_side = 2, B_max = 5.0,
   detect = 5.0, down_gap = 10.0, down_frac = 0.55, wall_gap = 5.0,
   tol = { mass = 0.1, momentum = 0.1, tangential = 0.1, efield = 0.1 },
   expect = { backstream = 0.01, upstream_waves = 0.1, upstream = { 10.0, 40.0 } },
}
