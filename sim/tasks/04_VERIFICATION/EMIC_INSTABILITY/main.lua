--[[
   VERIFICATION: electromagnetic ion-cyclotron (EMIC) instability

   Protons with a bi-Maxwellian distribution, T_perp/T_par = 3 and
   beta_par = 1, in a periodic box along B0 = B0 x (64 cells of d_i).
   The left-hand ion-cyclotron waves along B0 grow by the cyclotron
   resonance of the hot perpendicular ions; the linear theory (Z function,
   parallel_instability.lua) gives for the box mode m = 6, k d_i = 0.589,
   w = 0.578 + 0.162 i (Wci), close to the fastest mode of the plasma.

   The waves scatter the ions in pitch angle: T_perp falls, T_par rises,
   and the growth stops near marginal stability (Gary et al., JGR 99,
   5903, 1994): here T_perp/T_par goes from 3 to ~1.95 by t = 60/Wci and
   stays there. The resonant ions then form a plateau, so the bi-Maxwellian
   growth rate of the end moments (~0.3 of the start) overstates what is
   left; the end state is judged by the wave energy instead. The field
   energy gained equals the ion energy lost (cold massless electrons carry
   none).

   The seed is linearly polarised, so the same mode going along -k grows
   too (the quiet start is symmetric under v_x -> -v_x).

   Checks: gamma and w_r of mode m = 6 along +k and -k vs linear theory
   (10 %), energy exchange balanced (20 % of dW_B), saturation (the growth
   rate of sum dB^2 over the last 16/Wci below 1/4 of 2 gamma), the
   anisotropy T_perp/T_par - 1 down to at most 0.6 of its start value, no
   lost particles.
]]

local here = debug.getinfo(1, "S").source:match("^@(.*[/\\])") or "./"
package.path = here .. "../../../lib/?.lua;" .. package.path

local linear = require("linear")
require("parallel_instability").run{
   name = "EMIC_INSTABILITY",
   s = -1,
   species = { { group = "protons", n = 1.0, v = 0.0, a = 1.0, A = 3.0, ppc_1d = 6, quiet = true } },
   cells = 64, h = 1.0, m = 6, guess = linear.C(0.58, 0.16),
   tau = 0.02, t_end = 80.0, substeps = 2,
   seed_amp = 1.0e-4,
   relax = "saturation", anisotropy_drop = 0.6, symmetric = true,
}
