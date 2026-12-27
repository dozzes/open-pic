--[[
   OBLIQUE SHOCK WITH A WHISTLER PRECURSOR (theta_Bn = 45 deg, M_A ~ 1.9)

   A flow of U = 1.0 VA (beta_i = beta_e = 0.1) is driven into a reflecting
   wall; the shock runs upstream with V_s ~ 0.9 VA (M_A ~ 1.9). The fast
   mode is dispersive (whistler) and its group velocity exceeds the phase
   velocity, so a whistler train stands in front of the ramp: in the shock
   frame its phase speed against the upstream flow equals u1, which fixes
   its wavenumber. Cold Hall-MHD with k along the normal:
      (w^2 - k^2 cos^2)(w^2 - k^2) = w^2 k^4 cos^2,  w = k u1
      -> k^2 di^2 = (M^2 - cos^2)(M^2 - 1)/(M^2 cos^2) ~ 2.2^2 (lambda ~ 2.9 di)

   Checks (sim/lib/shock.lua): Rankine-Hugoniot from the measured fluxes,
   and the wavenumber of the precursor (power peak of the out-of-plane b_y
   over 8 di in front of the ramp) within 7 % of the cold Hall-MHD value
   at the measured u1 (measured: 5 %).

   h = 0.4 di (lambda ~ 7 cells), 100 x 4 x 4 cells, 27 particles per
   cell, t = 24/Wci. The cell resistivity is alpha = 0.2 (cell magnetic
   Reynolds number 5; the precursor is damped over ~10 wave periods): with
   alpha = 0.05 a grid-scale mode grows at the ramp from t ~ 12/Wci (and at
   h = 0.25 di already at ~4/Wci) until the run stops on the particle CFL.
   The downstream window spans 1.5 di behind the ramp to a third of the
   shock-wall distance: from the piston wall the Hall term turns B out of
   the coplanarity plane (B_y ~ -1.1 B0), and this rotation spreads at the
   intermediate speed Bx/sqrt(n2) ~ 0.5 VA against V_s ~ 0.75 VA.
]]

local here = debug.getinfo(1, "S").source:match("^@(.*[/\\])") or "./"
package.path = here .. "../../../lib/?.lua;" .. package.path

require("shock").run{
   name = "SHOCK_WHISTLER_PRECURSOR",
   theta = 45.0, U = 1.0, beta_i = 0.1, beta_e = 0.1,
   h = 0.4, L = 40.0, t_end = 24.0, B_max = 4.0, alpha = 0.2,
   down_gap = 1.5, down_frac = 0.33,
   tol = { mass = 0.05, momentum = 0.05, tangential = 0.05, efield = 0.05 },
   expect = { precursor = { window = 8.0, tol = 0.07 }, upstream = { 2.0, 10.0 } },
}
