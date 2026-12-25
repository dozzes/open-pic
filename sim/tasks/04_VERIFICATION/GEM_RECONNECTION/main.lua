--[[
   GEM_RECONNECTION: the GEM magnetic reconnection challenge (Birn et al. 2001)

   A Harris current sheet with a background,
      Bx = B0 tanh(y'/lambda),   n = n0 sech^2(y'/lambda) + nb,
   lambda = 0.5 di, nb = 0.2 n0, Te/Ti = 0.2, n0 k (Ti + Te) = B0^2/(8 pi),
   in a box Lx x Ly = 25.6 x 12.8 di, periodic in x, reflecting walls at
   y' = +-Ly/2. The ions of the sheet drift along z with the share
   Ti/(Ti + Te) of the Harris current; the background is at rest. The flux
   perturbation
      dAz = psi0 cos(2 pi x'/Lx) cos(pi y'/Ly),   psi0 = 0.1 B0 di,
   puts an X line at the box centre (x' = 0) and an O line at x' = +-Lx/2.

   Reconnected flux: psi = max_x Az - min_x Az along the sheet centre
   (Az = -int By dx), 2 psi0 = 0.2 B0 di at t = 0.

   Reference (Birn et al. 2001, Fig. 1): every model with the Hall term
   (Hall MHD, hybrid, full PIC) reconnects fast; in the hybrid run psi
   reaches 1 B0 di at t ~ 15/Wci, grows at up to dpsi/dt ~ 0.3 B0 VA and
   saturates at ~4.3 B0 di after t ~ 28/Wci; resistive MHD stays below
   ~0.5 B0 di. Normalised to the field B_up and the Alfven speed V_A,up
   just upstream of the ion diffusion region the rate is ~0.1 (Shay et al.
   1999; Cassak et al. 2017).

   Hall quadrupole: the electrons carry the current near the X line
   (u_ez > 0 for Jz < 0) and drag the reconnected field lines along +z, so
   Bz = -Q sign(x') sign(y') with Q > 0 around the X line.

   Checks:
     - psi reaches 1 B0 di between t = 8/Wci and 25/Wci (fast onset);
     - the peak rate dpsi/dt (over 2/Wci) is 0.2 .. 0.45 B0 VA;
     - the rate normalised with B_up and V_A,up (means over |x'| < 1 di,
       2 < |y'| < 4 di at the time of the peak) is 0.05 .. 0.3;
     - psi at t_end = 40/Wci is 2.5 .. 5.5 B0 di (saturation by flux supply);
     - the quadrupole: <-Bz sign(x') sign(y')> over |x'| < 5 di,
       0.5 < |y'| < 3 di at the peak is > 0.03 B0, with the right sign in
       at least 65 % of the cells;
     - no NaN, no lost particles.

   Non-ideal terms. With massless electrons Ohm's law breaks the frozen-in
   condition only through eta J, so the X line gets a localized static
   resistivity (reconnection.resistivity: alpha = 0.02 everywhere, a
   gaussian bump alpha_X = 0.3 over 2 x 1 di at the X line, alpha = 1 in
   the four layers next to each wall).

   Grid damping. Without it the run blows up at t ~ 12 .. 32/Wci from a
   checkerboard in Bz at the sheet centre in the outflow (x' ~ +-3 .. 6 di,
   B mostly along y): a 2h mode along B is in the null space of the
   face-averaged Hall term (its whistler frequency is zero), so neither
   the RK4 substeps nor the cell resistivity damp it; it grew with
   h = 0.32, 0.2 and 0.16 di, with tau halved, with the 1-2-1 source
   filter and with larger alpha. The hyper-resistivity E += -eta_h lap(J)
   (pic_parameters.hyper_resistivity, set from alpha_h = 0.1: diffusion
   D lap^2 B with D = alpha_h VA h^3) damps the 1D Nyquist mode at
   16 alpha_h VA/h ~ 5 Wci and a k di = 1 mode at ~0.003 Wci.

   Measured (alpha_h = 0.1): psi = 1 B0 di at t = 9.1/Wci, peak dpsi/dt =
   0.24 B0 VA at t = 13/Wci, upstream B = 0.68 B0 and n = 0.16 n0, so the
   normalised rate is 0.21; psi saturates at 3.1 B0 di after t ~ 22/Wci;
   quadrupole 0.064 B0, right sign in 72 % of the cells. alpha_h = 0.05
   and 0.2 give peak rates 0.24 and 0.21 B0 VA, psi(t_end) 3.17 and 3.03:
   the result depends little on alpha_h. Against Birn et al. the onset is
   earlier and the saturated flux lower (3.1 vs ~4.3 B0 di): the static
   resistive walls and the X-line resistivity remove flux and energy that
   the reference keeps.

   Parameters: h = 0.32 di, 82 x 42 x 6 nodes, 27 + 27 particles per cell
   (sheet and background, quiet start), tau = 0.025/Wci, field_substeps =
   8, dens_cutoff = 0.05 n0. Runtime ~4 min on 10 threads.

   Output: series_gem_flux.csv (t*Wci, psi/(B0 di), dpsi/dt/(B0 VA),
   quadrupole amplitude/B0, max |Bz|/B0), grid planes z = NZ/2 every 5/Wci,
   verification_result.txt.
]]

local here = debug.getinfo(1, "S").source:match("^@(.*[/\\])") or "./"
package.path = here .. "../../../lib/?.lua;" .. package.path

local plasma    = require("plasma")
local loading   = require("loading")
local callbacks = require("callbacks")
local verify    = require("verify")
local rx        = require("reconnection")

verify.start("GEM_RECONNECTION")

local n0 = 1.0e14
local B0 = 100.0
local sp = plasma.species{ dens = n0, B = B0 }
local di = sp.di

local g = rx.box(sp, { h = 0.32, Lx = 25.6, Ly = 12.8, NZ = 6 })
local h, NX, NY, NZ = g.h, g.NX, g.NY, g.NZ
local lam  = 0.5*di
local nb   = 0.2*n0
local psi0 = 0.1*B0*di

local function cosh(s) return 0.5*(math.exp(s) + math.exp(-s)) end
rx.set_B(g, function(xp, yp)
   return B0*lam*math.log(cosh(yp/lam)) + psi0*math.cos(2.0*math.pi*xp/g.Lx)*math.cos(math.pi*yp/g.Ly)
end)

-- n0 k (Ti + Te) = B0^2/(8 pi), Te/Ti = 0.2
local kT  = B0*B0/(8.0*math.pi*n0)
local Ti  = kT*5.0/6.0/plasma.kB
local Te  = kT/6.0/plasma.kB
plasma.isothermal_electrons(sp, Te)
local vth = math.sqrt(plasma.kB*Ti/sp.mi)
-- ion drift of the sheet: the share Ti/(Ti + Te) of Jz = -(c/4 pi) B0/(lambda cosh^2)
local ud  = -(5.0/6.0)*plasma.c*B0/(4.0*math.pi*plasma.e*n0*lam)

-- Two populations on the same lattice (27 sites per cell), each with its
-- own quiet velocity set; the weight carries the density profile.
local NQ = 3
local d  = h/NQ
local qs = loading.quiet_maxwellian(h, NQ, { vth, vth, vth }, nil, 4711)
local qb = loading.quiet_maxwellian(h, NQ, { vth, vth, vth }, nil, 1913)
pic_particle_groups:create_group("sheet", 1.0, 1.0, Diagnostics.save_grid_values)
pic_particle_groups:create_group("backgr", 1.0, 1.0, Diagnostics.save_grid_values)
local parts = 0
local nx, ny, nz = math.floor(g.Lx/d + 1e-9), math.floor(g.Ly/d + 1e-9), math.floor((g.z2 - g.z1)/d + 1e-9)
for i = 0, nx - 1 do
   local x = g.x1 + (i + 0.5)*d
   for j = 0, ny - 1 do
      local y = g.y1 + (j + 0.5)*d
      local ch = cosh((y - g.ym)/lam)
      local ns = n0/(ch*ch)
      for k = 0, nz - 1 do
         local z = g.z1 + (k + 0.5)*d
         local r = DblVector(x, y, z)
         local vx, vy, vz = qs(x, y, z)
         pic_particles:add("sheet", r, DblVector(vx, vy, vz + ud), ns*d*d*d)
         vx, vy, vz = qb(x, y, z)
         pic_particles:add("backgr", r, DblVector(vx, vy, vz), nb*d*d*d)
         parts = parts + 2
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
local ETA = { alpha = 0.02, alpha_x = 0.3, Lx_eta = 2.0, Ly_eta = 1.0, alpha_wall = 1.0, alpha_h = 0.1 }
rx.resistivity(g, sp, ETA)
plasma.set_scales(sp)

plasma.write_params("lua_params.txt", {
   {"case", "GEM_RECONNECTION"}, {"h/di", h/di}, {"tau*Wci", tau*sp.Wci},
   {"grid", NX .. "x" .. NY .. "x" .. NZ}, {"steps", steps}, {"t_end*Wci", steps*tau*sp.Wci},
   {"Lx/di", g.Lx/di}, {"Ly/di", g.Ly/di}, {"lambda/di", lam/di}, {"nb/n0", nb/n0},
   {"Te/Ti", Te/Ti}, {"vth_i/VA", vth/sp.VA}, {"u_drift/VA", ud/sp.VA},
   {"psi0/(B0 di)", psi0/(B0*di)}, {"particles", parts},
   {"field_substeps", pic_parameters.field_substeps},
   {"alpha", ETA.alpha}, {"alpha_X", ETA.alpha_x}, {"alpha_wall", ETA.alpha_wall},
   {"alpha_h", ETA.alpha_h},
})

callbacks.install()
local rec = rx.track(g, sp, { B0 = B0, n0 = n0, tau = tau, series = "gem_flux",
                               callbacks = callbacks, verify = verify })
callbacks.on_end(verify.at_last_step(function()
   rec.report{ t1 = { 8.0, 25.0 }, rate = { 0.2, 0.45 }, local_rate = { 0.05, 0.3 },
               psi_end = { 2.5, 5.5 }, quad = 0.03, quad_share = 0.65, parts = parts }
end))
