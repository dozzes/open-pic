--[[
   FORCE_FREE_RECONNECTION: reconnection of a force-free current sheet

   The GEM setup (GEM_RECONNECTION) with the pressure balance of the Harris
   sheet replaced by a field that rotates across the sheet at constant
   magnitude:
      Bx = B0 tanh(y'/lambda),   Bz = B0 sech(y'/lambda),   |B| = B0,
   uniform density n0 and temperatures, lambda = 1 di. The current
   J = (c/4 pi) curl B is parallel to B (J x B = 0), so the sheet needs no
   pressure gradient; the ions are at rest and the electrons carry the
   current along B (u_e = -J/(n e) is parallel to B: E = 0 apart from eta J).
   The guide field at the X line equals the reconnecting field B0. Box,
   walls and perturbation as in GEM: Lx x Ly = 25.6 x 12.8 di,
      dAz = psi0 cos(2 pi x'/Lx) cos(pi y'/Ly),   psi0 = 0.1 B0 di.

   Reference: with a guide field the Hall reconnection stays fast:
   the rate in Hall MHD does not depend on B_g (Huba 2005, Phys. Plasmas 12,
   012322), in PIC it drops by ~30 % at B_g = B0 (Pritchett & Coroniti
   2004, JGR 109, A01220; Ricci et al. 2004). The Hall quadrupole of the
   antiparallel case turns into a bipolar dBz across the sheet that is
   tilted along the separatrices (Pritchett & Coroniti 2004): the
   quadrupole measure of GEM is reported only.

   Sheet thickness. The equilibrium is exact (ions at rest, J parallel to
   B), but on the grid J x B vanishes only to the truncation error, which
   falls with h/lambda: with lambda = 0.5 di = 1.6 h the sheet pinches
   (band-averaged density +4 % per 1/Wci, half that at h = 0.16 di), with
   lambda = 1 di = 3.1 h the drift stays within 4 % up to t = 4/Wci.
   The quiet start repeats the same row of particles along x, so the
   point-wise density carries grid-scale noise of ~10 % after a few 1/Wci;
   the balance check averages over bands.

   Checks:
     - the force-free equilibrium holds: at x' = +-Lx/4 (|x' -+ Lx/4| <= 1
       di) the band averages of |B| and n in the sheet (|y'| < lambda) and
       in the lobes (2 <= |y'| <= 4 di) stay within 6 % of B0 and n0 up to
       t = 4/Wci;
     - regression, 8 %: the time when psi = 1 B0 di, the peak dpsi/dt (over
       2/Wci), the rate normalised with B_up and V_A,up (averaged over
       |x'| < 1 di, 2 di < |y'| < 4 di and the same 2/Wci) and psi at t_end =
       40/Wci against the values of an earlier run. No published run has
       this setup, and the X-line resistivity sets the rate, so these show
       that the result has not changed, not that it is right;
     - no NaN, no lost particles.

   Measured (h = 0.32 di): balance 0.034 (|B|) and 0.044 (n); psi = 1 at
   t = 14.3/Wci; dpsi/dt stays at 0.05 .. 0.08 B0 VA from t = 4 to 40/Wci
   (peak 0.084 at t = 16) with B_up = 0.76 B0, n_up = 0.82 n0, i.e. a
   normalised rate of 0.134; psi(40) = 2.51 B0 di; the quadrupole measure is
   0.023 B0 with the GEM sign in 51 % of the cells (no quadrupole, as
   expected with a guide field). With lambda = 0.5 di the rate is 0.09 ..
   0.10 B0 VA. GEM_RECONNECTION, with a smaller X-line resistivity, gives
   0.23 B0 VA and a normalised rate of 0.17. The guide field lowers the
   rate, as in PIC (Pritchett & Coroniti 2004), but the two cases differ in
   the density profile, the sheet thickness and alpha_X, so the size of the
   drop is not a test. The dissipation at the X line is the localized eta (see
   reconnection.lua), so the rate here is set by the resistivity model, not
   by electron physics.

   Parameters: h = 0.32 di, 82 x 42 x 6 nodes, 27 particles per cell (quiet
   start), beta_i = 0.4, Te = Ti/4 (isothermal electrons), tau =
   0.025/Wci, field_substeps = 8, static cell resistivity (sim/lib/
   reconnection.lua): background alpha = 0.02, a gaussian of alpha = 0.3
   (2 di x 1 di) at the X line, alpha = 0.25 in the 4 layers next to each
   wall. Runtime ~3 min on 3 threads.

   Output: series_ff_flux.csv (t*Wci, psi/(B0 di), dpsi/dt/(B0 VA),
   quadrupole/B0, max |dBz|/B0 with dBz = Bz - B0 sech(y'/lambda)),
   series_ff_balance.csv (t*Wci, the largest band-averaged | <|B|>/B0 - 1 |
   and | <n>/n0 - 1 | at x' = +-Lx/4), grid planes z = NZ/2 every 5/Wci, verification_result.txt.
]]

local here = debug.getinfo(1, "S").source:match("^@(.*[/\\])") or "./"
package.path = here .. "../../../lib/?.lua;" .. package.path

local plasma    = require("plasma")
local loading   = require("loading")
local callbacks = require("callbacks")
local verify    = require("verify")
local rx        = require("reconnection")

verify.start("FORCE_FREE_RECONNECTION")

local n0 = 1.0e14
local B0 = 100.0
local sp = plasma.species{ dens = n0, B = B0 }
local di = sp.di

local g = rx.box(sp, { h = 0.32, Lx = 25.6, Ly = 12.8, NZ = 6 })
local h, NX, NY, NZ = g.h, g.NX, g.NY, g.NZ
local lam  = 1.0*di
local psi0 = 0.1*B0*di

local function cosh(s) return 0.5*(math.exp(s) + math.exp(-s)) end
local function bz0(yp) return B0/cosh(yp/lam) end
rx.set_B(g, function(xp, yp)
   return B0*lam*math.log(cosh(yp/lam)) + psi0*math.cos(2.0*math.pi*xp/g.Lx)*math.cos(math.pi*yp/g.Ly)
end, bz0)

-- beta_i = 0.4, Te = Ti/4
local kTi = 0.4*B0*B0/(8.0*math.pi*n0)
local Ti  = kTi/plasma.kB
local Te  = 0.25*Ti
plasma.isothermal_electrons(sp, Te)
local vth = math.sqrt(kTi/sp.mi)

local NQ = 3
local d  = h/NQ
local q  = loading.quiet_maxwellian(h, NQ, { vth, vth, vth }, nil, 4711)
pic_particle_groups:create_group("ions", 1.0, 1.0, Diagnostics.save_grid_values)
local parts = 0
local nx, ny, nz = math.floor(g.Lx/d + 1e-9), math.floor(g.Ly/d + 1e-9), math.floor((g.z2 - g.z1)/d + 1e-9)
local w = n0*d*d*d
for i = 0, nx - 1 do
   local x = g.x1 + (i + 0.5)*d
   for j = 0, ny - 1 do
      local y = g.y1 + (j + 0.5)*d
      for k = 0, nz - 1 do
         local z = g.z1 + (k + 0.5)*d
         local vx, vy, vz = q(x, y, z)
         pic_particles:add("ions", DblVector(x, y, z), DblVector(vx, vy, vz), w)
         parts = parts + 1
      end
   end
end

local tau   = 0.025/sp.Wci
local steps = plasma.steps(40.0/(tau*sp.Wci))
pic_parameters.tau = tau
pic_parameters.time_steps = steps
plasma.save_planes{ every = math.floor(5.0/(tau*sp.Wci) + 0.5), x = false, y = false, z = math.floor(NZ/2) }
pic_parameters.push_method      = ParticlePushAlg.Boris
pic_parameters.grid_threshold   = GridThreshold.Min_Density
pic_parameters.dens_cutoff      = 0.05*n0
pic_parameters.field_substeps   = 8
pic_parameters.Spitzer_Te_ref   = 0.0
local ETA = { alpha = 0.02, alpha_x = 0.3, Lx_eta = 2.0, Ly_eta = 1.0, alpha_wall = 0.25 }
rx.resistivity(g, sp, ETA)
plasma.set_scales(sp)

plasma.write_params("lua_params.txt", {
   {"case", "FORCE_FREE_RECONNECTION"}, {"h/di", h/di}, {"tau*Wci", tau*sp.Wci},
   {"grid", NX .. "x" .. NY .. "x" .. NZ}, {"steps", steps}, {"t_end*Wci", steps*tau*sp.Wci},
   {"Lx/di", g.Lx/di}, {"Ly/di", g.Ly/di}, {"lambda/di", lam/di},
   {"beta_i", 0.4}, {"Te/Ti", Te/Ti}, {"vth_i/VA", vth/sp.VA},
   {"psi0/(B0 di)", psi0/(B0*di)}, {"particles", parts},
   {"field_substeps", pic_parameters.field_substeps},
   {"alpha", ETA.alpha}, {"alpha_X", ETA.alpha_x}, {"alpha_wall", ETA.alpha_wall},
})

callbacks.install()
local rec = rx.track(g, sp, { B0 = B0, n0 = n0, tau = tau, bz = bz0, series = "ff_flux",
                               callbacks = callbacks, verify = verify })

-- force balance away from the X and O lines: band averages over
-- |x' -+ Lx/4| <= 1 di in the sheet (|y'| < lambda) and in the lobes
-- (2 di <= |y'| <= 4 di); the averages filter the grid-scale density noise
-- of the quiet start, whose rows are identical in x
local bal = verify.series("ff_balance", { "t_Wci", "dB_B0", "dn_n0" })
local worst = { dB = 0.0, dn = 0.0 }
local function bmod(i, j)
   -- |B| at the node (i, j): Bx sits at (i + 1/2, j), By at (i, j + 1/2)
   local bx = 0.5*(rx.zavg(g, i, j, function(c) return c.B.x end) + rx.zavg(g, i - 1, j, function(c) return c.B.x end))
   local by = 0.5*(rx.zavg(g, i, j, function(c) return c.B.y end) + rx.zavg(g, i, j - 1, function(c) return c.B.y end))
   local bz = rx.zavg(g, i, j, function(c) return c.B.z end)
   return math.sqrt(bx*bx + by*by + bz*bz)
end
local function balance()
   local dB, dn = 0.0, 0.0
   for _, xc in ipairs({ -0.25*g.Lx, 0.25*g.Lx }) do
      for _, band in ipairs({ { 0.0, lam }, { 2.0*di, 4.0*di } }) do
         local sb, sn, m = 0.0, 0.0, 0
         for i = 1, NX - 2 do
            if math.abs(i*h - g.xm - xc) <= di then
               for j = 1, NY - 2 do
                  local ay = math.abs(j*h - g.ym)
                  if ay >= band[1] and ay < band[2] then
                     sb = sb + bmod(i, j)
                     sn = sn + rx.zavg(g, i, j, function(c) return c.NP end)
                     m = m + 1
                  end
               end
            end
         end
         dB = math.max(dB, math.abs(sb/(m*B0) - 1.0))
         dn = math.max(dn, math.abs(sn/(m*n0) - 1.0))
      end
   end
   return dB, dn
end
local every = math.max(1, math.floor(1.0/(tau*sp.Wci) + 0.5))
callbacks.on_end(function()
   local n = pic_parameters.current_time_step
   if n % every ~= 0 then return end
   local t = n*tau*sp.Wci
   local dB, dn = balance()
   bal.add(t, dB, dn)
   if t <= 4.0 + 1e-9 then
      worst.dB = math.max(worst.dB, dB); worst.dn = math.max(worst.dn, dn)
   end
end)

callbacks.on_end(verify.at_last_step(function()
   verify.check("force-free balance: band-averaged | <|B|>/B0 - 1 | at x' = +-Lx/4, t <= 4/Wci", worst.dB, 0.06)
   verify.check("uniform density: band-averaged | <n>/n0 - 1 | at x' = +-Lx/4, t <= 4/Wci", worst.dn, 0.06)
   rec.report{ previous = { t1 = 14.5, rate = 0.082, local_rate = 0.136, psi_end = 2.517, tol = 0.08 },
               parts = parts }
end))
