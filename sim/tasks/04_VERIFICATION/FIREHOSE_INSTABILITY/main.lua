--[[
   VERIFICATION: parallel (proton) firehose instability

   Protons with T_par > T_perp: beta_par = 4, T_perp/T_par = 0.3, so
   beta_par - beta_perp = 2.8 > 2 (the fluid firehose threshold), in a
   periodic box along B0 = B0 x. The right-hand waves along B0 grow; the
   linear theory (Z function, parallel_instability.lua) gives for the box
   mode m = 4, k d_i = 0.393, w = 0.385 + 0.169 i (Wci), the fastest box
   mode.

   The waves isotropise the protons (T_par falls, T_perp rises) until the
   plasma is near marginal stability; the field energy gained equals the ion
   energy lost. Here beta_par - beta_perp falls from 2.8 to ~1.6 (below the fluid
   threshold), T_perp/T_par from 0.3 to ~0.48.

   The seed is linearly polarised, so the same mode going along -k grows
   too (the quiet start is symmetric under v_x -> -v_x).

   Checks: gamma and w_r of mode m = 4 along +k and -k vs linear theory
   (10 %), energy exchange balanced (20 % of dW_B), the excess of
   beta_par - beta_perp over 2 down to 1/4 of its start value or below the
   threshold, no lost particles.
]]

local here = debug.getinfo(1, "S").source:match("^@(.*[/\\])") or "./"
package.path = here .. "../../../lib/?.lua;" .. package.path

local linear = require("linear")
require("parallel_instability").run{
   name = "FIREHOSE_INSTABILITY",
   s = 1,
   species = { { group = "protons", n = 1.0, v = 0.0, a = 2.0, A = 0.3, ppc_1d = 6, quiet = true } },
   cells = 64, h = 1.0, m = 4, guess = linear.C(0.38, 0.17),
   tau = 0.02, t_end = 80.0, substeps = 2,
   seed_amp = 1.0e-4,
   relax = "firehose", symmetric = true,
}
