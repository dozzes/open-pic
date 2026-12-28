--[[
   VERIFICATION: non-resonant ion/ion beam instability

   A warm proton core (n_c = 0.9 n0, at rest, a_c = 0.5 VA) and a warm,
   dense, fast proton beam (n_b = 0.1 n0, v_b = 10 VA along B0 = B0 x,
   a_b = 1 VA; a = sqrt(2 T_par/m)) in a periodic box; the massless
   electrons drift with u_e = n_b v_b = 1 VA, so J = 0 at the start. With
   a dense fast beam the left-hand branch (s = -1) turns unstable at short
   wavelengths: the beam ions are far from the cyclotron resonance
   (w - k v_b - Wci = -5.8 Wci), so the instability is driven by the
   return current, not by resonant ions. The kinetic dispersion relation
   (Z function, parallel_instability.lua) gives the fastest box mode
   m = 5, k d_i = 0.491, w = 0.118 + 0.378 i (Wci). The right-hand
   resonant branch also grows (fastest m = 2, gamma = 0.33), more slowly.

   The waves slow the beam down and heat both populations; the total ion
   momentum along B0 is conserved (there is no field momentum along B0
   in the hybrid model).

   Checks: gamma and w_r of mode m = 5 vs linear theory (5 %), energy
   exchange balanced, the total ion momentum along B0 kept within 1 % of
   the beam momentum, the wave energy saturated at the end (its growth
   rate over the last 8 Wci below 1/4 of the linear one; after the peak,
   at |dB| ~ 2 B0 near t = 32/Wci, it decays), no lost
   particles.

   Grid: h = 0.5 di. w_r is small beside k v_b = 4.9 Wci, so the grid error
   of the frequency, which goes as h^2, weighs much on it: 10 % of w_r at
   h = 1 di, 2.7 % at 0.5 di (the time step and the seed amplitude do not
   matter).

   The flux tubes share one velocity set (tubes = false), so the run stays
   strictly 1D: at |dB| ~ 2 B0 the interleaved sets seed grid-scale
   transverse modes, and the total energy then grew by 14 % and the
   momentum along B0 by 14 % of the beam momentum. The resonant tail does
   not matter here (the instability is non-resonant).
]]

local here = debug.getinfo(1, "S").source:match("^@(.*[/\\])") or "./"
package.path = here .. "../../../lib/?.lua;" .. package.path

local linear = require("linear")
require("parallel_instability").run{
   name = "ION_BEAM_NONRESONANT",
   s = -1,
   species = {
      { group = "core", n = 0.9, v = 0.0,  a = 0.5, A = 1.0, ppc_1d = 6, quiet = true },
      { group = "beam", n = 0.1, v = 10.0, a = 1.0, A = 1.0, ppc_1d = 5, quiet = true },
   },
   cells = 128, h = 0.5, m = 5, guess = linear.C(0.12, 0.38),
   tau = 0.01, t_end = 40.0, substeps = 2,
   seed_amp = 1.0e-4, tol_gamma = 0.05, tol_w = 0.05,
   relax = "saturation", momentum = true, tubes = false,
}
