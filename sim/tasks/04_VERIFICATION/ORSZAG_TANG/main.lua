--[[
   ORSZAG_TANG: the Orszag-Tang vortex against a Hall-MHD reference

   A doubly periodic box of side L = 64 di with a guide field B0 along z and
   the Orszag-Tang flow and in-plane field (x, y from the box corner,
   k = 2 pi / L):
      u = v0 (-sin k y, sin k x, 0),   B = B0 z + b0 (-sin k y, sin 2k x, 0),
   v0 = 0.5 VA, b0 = 0.5 B0 (equal kinetic and magnetic fluctuation
   energies), uniform density. The vortices steepen into current sheets and
   shocklets; the energy moves from the flow to the field and back.

   Reference: tools/hall_mhd_reference.py, compressible 2.5D resistive
   Hall-MHD with an isothermal closure p = c^2 n, c^2 = Te/mi + 2 Ti/mi =
   0.58 VA^2 (isothermal electrons, beta_e = 1, cold-ish ions vth_i =
   0.2 VA, ion compressions in the plane: gamma = 2) and the magnetic
   diffusivity of the hybrid run (eta c^2/(4 pi) = 0.02 VA h),
   pseudo-spectral 256^2. The 128^2 and 256^2 curves differ by < 0.006 E0;
   ideal MHD (no Hall term) differs by < 0.01 E0, so the curves measure the
   large-scale dynamics. Without resistivity the Hall-MHD curve of W is up
   to 0.06 E0 higher by t = 64/Wci: the Ohmic loss is part of the test.

   Why eta: with no resistivity a grid-scale (Nyquist) mode of Bz grows in
   the hybrid run from t ~ 30/Wci and E_tot rises by 35 % of E0 by
   t = 64/Wci; a cell resistivity alpha = 0.02 removes it.

   Energies, in units of E0 = K(0) + W(0):
      K = sum n mi |U|^2 / 2 dV   (bulk ion flow, from the grid moments;
                                   K(0) from the loaded flow)
      W = sum (|B|^2 - B0^2)/(8 pi) dV
   The hybrid model conserves
      E_tot = sum_p mi w |v|^2 / 2 + W + k Te sum n ln(n/n0) dV + Joule,
   the ion energy (flow and heat) + field + free energy of the isothermal
   electrons (their pressure work goes into their bath) + the Ohmic heat
   int eta J^2 dV dt (also given to the electron bath: the ions move in
   E - eta J).

   Checks:
     - K/E0 and W/E0 follow the reference within 0.025 at every 4/Wci over
       the run (t_end = 64/Wci, about three turnover times L/(2 pi v0));
     - the energy transfer is real: K/E0 at its minimum (t ~ 48/Wci) is
       below 0.35 (reference 0.25);
     - E_tot is conserved within 2 % of E0;
     - no NaN, no lost particles.
   Info: the point symmetry of the initial state (rotation by pi about the
   box corner) is measured as max |Bz(r) - Bz(-r)| / max |Bz - B0|.

   Measured (this setup, ~7 min on 4 threads): max |dK| = 0.017 E0 (K below the
   reference at late times: the ion heating, 0.04 E0, is kinetic), max
   |dW| = 0.005 E0, E_tot within 0.010 E0, Ohmic loss 0.12 E0.

   Parameters: h = di, 66 x 66 x 6 nodes (64 x 64 x 4 cells, periodic in
   all directions), 64 particles per cell with a quiet start, tau =
   0.05/Wci, field_substeps = 2, cell resistivity alpha = 0.02.

   Output: series_ot_energy.csv (t*Wci, K/E0, W/E0, reference K/E0 and W/E0
   (linear between its samples every 4/Wci), ion heat/E0, electron free
   energy/E0, Ohmic heat/E0, E_tot/E0, symmetry error), grid planes
   z = NZ/2 every 1/8 of the run, verification_result.txt.
]]

local here = debug.getinfo(1, "S").source:match("^@(.*[/\\])") or "./"
package.path = here .. "../../../lib/?.lua;" .. package.path

local plasma    = require("plasma")
local loading   = require("loading")
local callbacks = require("callbacks")
local verify    = require("verify")

verify.start("ORSZAG_TANG")

local n0 = 1.0e14
local B0 = 100.0
local sp = plasma.species{ dens = n0, B = B0 }
local di = sp.di

local h = di
local NX, NY, NZ = 66, 66, 6
pic_grid.step = h
pic_grid:resize(NX, NY, NZ)
pic_parameters.periodic_x = true
pic_parameters.periodic_y = true
pic_parameters.periodic_z = true

local x1, x2, y1, y2 = loading.domain(pic_grid)
local L   = x2 - x1
local kw  = 2.0*math.pi/L
local v0  = 0.5*sp.VA
local b0  = 0.5*B0
local vth = 0.2*sp.VA
local Te  = plasma.Te_of_beta(sp, 1.0)
local cs  = plasma.isothermal_electrons(sp, Te)
local c   = plasma.c

-- reference: t*Wci, K/E0, W/E0
-- (tools/hall_mhd_reference.py --n 256 --dt 0.01 --eta 0.02)
local REF = {
   { 0, 0.5000, 0.5000 },
   { 4, 0.5105, 0.4840 },
   { 8, 0.4891, 0.4888 },
   { 12, 0.4554, 0.5135 },
   { 16, 0.4314, 0.5336 },
   { 20, 0.4174, 0.5496 },
   { 24, 0.4132, 0.5529 },
   { 28, 0.3874, 0.5696 },
   { 32, 0.3489, 0.5970 },
   { 36, 0.3179, 0.6188 },
   { 40, 0.2901, 0.6319 },
   { 44, 0.2695, 0.6342 },
   { 48, 0.2502, 0.6279 },
   { 52, 0.2629, 0.5981 },
   { 56, 0.2857, 0.5693 },
   { 60, 0.2916, 0.5569 },
   { 64, 0.2987, 0.5402 },
}
local T_CMP = 64.0

-- Fields on the staggered grid, x' = x - x1 = (i - 1) h at node i.
-- B_perp = curl(Az z) with Az at the Ez points (i + 1/2, j + 1/2), so the
-- discrete div B is zero.
local function Az(i, j)
   local xp, yp = (i - 0.5)*h, (j - 0.5)*h
   return b0*(math.cos(kw*yp)/kw + math.cos(2.0*kw*xp)/(2.0*kw))
end
for i = 0, NX - 1 do
   for j = 0, NY - 1 do
      local bx =  (Az(i, j) - Az(i, j - 1))/h                 -- (i + 1/2, j)
      local by = -(Az(i, j) - Az(i - 1, j))/h                 -- (i, j + 1/2)
      -- E = -u x B / c at the face points
      local ex = -v0*math.sin(kw*(i - 1)*h)*B0/c             -- (i, j + 1/2): -uy Bz
      local ey = -v0*math.sin(kw*(j - 1)*h)*B0/c             -- (i + 1/2, j):  ux Bz
      local xc, yc = (i - 0.5)*h, (j - 0.5)*h                 -- (i + 1/2, j + 1/2)
      local ux, uy = -v0*math.sin(kw*yc), v0*math.sin(kw*xc)
      local ez = -(ux*b0*math.sin(2.0*kw*xc) - uy*(-b0*math.sin(kw*yc)))/c
      for k = 0, NZ - 1 do
         local cell = pic_grid:at(i, j, k)
         cell.B.x, cell.B.y, cell.B.z = bx, by, B0
         cell.E.x, cell.E.y, cell.E.z = ex, ey, ez
      end
   end
end

pic_particle_groups:create_group("ions", 1.0, 1.0, Diagnostics.save_grid_values)
local quiet = loading.quiet_maxwellian(h, 4, { vth, vth, vth }, nil, 4711)
local parts = loading.lattice{ group = "ions", dens = n0, d = h/4,
   v = function(x, y, z)
      local wx, wy, wz = quiet(x, y, z)
      return -v0*math.sin(kw*(y - y1)) + wx, v0*math.sin(kw*(x - x1)) + wy, wz
   end }

local tau   = 0.05/sp.Wci
local steps = plasma.steps(64.0/(tau*sp.Wci))
pic_parameters.tau = tau
pic_parameters.time_steps = steps
plasma.save_planes{ every = math.max(1, math.floor(steps/8)), x = false, y = false, z = math.floor(NZ/2) }
pic_parameters.push_method    = ParticlePushAlg.Boris
pic_parameters.grid_threshold = GridThreshold.Min_Density
pic_parameters.dens_cutoff    = 0.05*n0
pic_parameters.field_substeps = 2
-- a small cell resistivity damps the grid-scale (Nyquist) Bz mode that
-- grows without it after ~40/Wci; ALPHA = diffusion alpha VA h
local ALPHA = 0.02                     -- the reference has the same eta
local eta = plasma.cell_resistivity(sp, h, ALPHA)
pic_parameters.resistivity    = eta
pic_parameters.Spitzer_Te_ref = 0.0
plasma.set_scales(sp)

plasma.write_params("lua_params.txt", {
   {"case", "ORSZAG_TANG"}, {"h/di", h/di}, {"tau*Wci", tau*sp.Wci},
   {"grid", NX .. "x" .. NY .. "x" .. NZ}, {"steps", steps}, {"t_end*Wci", steps*tau*sp.Wci},
   {"L/di", L/di}, {"v0/VA", v0/sp.VA}, {"b0/B0", b0/B0}, {"beta_e", 1.0},
   {"c_s/VA", cs/sp.VA}, {"vth_i/VA", vth/sp.VA}, {"particles", parts},
})

-- Energies (erg) of the interior cells 1..n-2 (each periodic cell once)
local dV = h*h*h
local function grid_energies()
   local K, W, F = 0.0, 0.0, 0.0
   for i = 1, NX - 2 do
      for j = 1, NY - 2 do
         for k = 1, NZ - 2 do
            local cell = pic_grid:at(i, j, k)
            local ux = 0.5*(cell.UP.x + pic_grid:at(i + 1, j, k).UP.x)
            local uy = 0.5*(cell.UP.y + pic_grid:at(i, j + 1, k).UP.y)
            local uz = 0.5*(cell.UP.z + pic_grid:at(i, j, k + 1).UP.z)
            local n  = cell.NP
            K = K + 0.5*sp.mi*n*(ux*ux + uy*uy + uz*uz)
            local b = cell.B
            W = W + (b.x*b.x + b.y*b.y + b.z*b.z - B0*B0)/(8.0*math.pi)
            if n > 0.0 then F = F + plasma.kB*Te*n*math.log(n/n0) end
         end
      end
   end
   return K*dV, W*dV, F*dV
end

local function ion_energy()
   local s = 0.0
   for p = 0, pic_particles.size - 1 do
      local q = pic_particles:at(p)
      if not q.inactive then
         local v = q.v
         s = s + q.ni*(v.x*v.x + v.y*v.y + v.z*v.z)
      end
   end
   return 0.5*sp.mi*s
end

-- point symmetry r -> -r about the box corner: node i <-> 2 - i (period NX - 2)
local function sym_index(i, n)
   return (2 - i - 1) % n + 1
end
local function symmetry_error()
   local d, m = 0.0, 0.0
   local k = math.floor(NZ/2)
   for i = 1, NX - 2 do
      for j = 1, NY - 2 do
         local bz = pic_grid:at(i, j, k).B.z
         local bs = pic_grid:at(sym_index(i, NX - 2), sym_index(j, NY - 2), k).B.z
         d = math.max(d, math.abs(bz - bs))
         m = math.max(m, math.abs(bz - B0))
      end
   end
   return m > 0.0 and d/m or 0.0
end

-- Ohmic power sum eta J^2 dV (erg/s), J = c curl B / (4 pi) at the E points
local function joule_power()
   local s = 0.0
   local k = math.floor(NZ/2)
   for i = 1, NX - 2 do
      for j = 1, NY - 2 do
         local c00 = pic_grid:at(i, j, k)
         local c10 = pic_grid:at(i + 1, j, k)
         local c01 = pic_grid:at(i, j + 1, k)
         local jz = (c10.B.y - c00.B.y - c01.B.x + c00.B.x)/h
         local jx = (c01.B.z - c00.B.z)/h
         local jy = -(c10.B.z - c00.B.z)/h
         s = s + jx*jx + jy*jy + jz*jz
      end
   end
   return eta*(plasma.c/(4.0*math.pi))^2*s*dV*(NZ - 2)
end

local _, W0, F0 = grid_energies()
-- the grid moments are computed in the first step: K(0) of the loaded flow
local K0 = 0.5*sp.mi*n0*v0*v0*L*L*(NZ - 2)*h
local Ei0 = ion_energy()
local E0 = K0 + W0
local Etot0 = Ei0 + W0 + F0
local joule, joule_P, joule_t = 0.0, joule_power(), 0.0
local heat0 = Ei0 - K0

-- reference at t: exact at its samples (exact = true), linear in between
local function ref_at(t)
   for q = 1, #REF - 1 do
      local a, b = REF[q], REF[q + 1]
      if t >= a[1] - 1e-6 and t <= b[1] + 1e-6 then
         local s = (t - a[1])/(b[1] - a[1])
         local exact = math.abs(s) < 1e-6 or math.abs(s - 1.0) < 1e-6
         return a[2] + s*(b[2] - a[2]), a[3] + s*(b[3] - a[3]), exact
      end
   end
   return REF[#REF][2], REF[#REF][3], false
end

local curve = verify.series("ot_energy", { "t_Wci", "K_E0", "W_E0", "K_ref", "W_ref",
                                           "heat_E0", "Fe_E0", "Joule_E0", "Etot_E0", "sym_err" })
local rec = { t = {}, K = {}, W = {}, Et = {}, dK = 0.0, dW = 0.0, Kmin = 1.0, sym = 0.0 }
local function sample(t)
   local K, W, F = grid_energies()
   local Ei = ion_energy()
   local Et = (Ei + W + F + joule)/E0
   local kr, wr, exact = ref_at(t)
   local s = symmetry_error()
   curve.add(t, K/E0, W/E0, kr, wr, (Ei - K - heat0)/E0, F/E0, joule/E0, Et, s)
   table.insert(rec.t, t); table.insert(rec.K, K/E0); table.insert(rec.W, W/E0); table.insert(rec.Et, Et)
   if exact and t <= T_CMP + 1e-6 then
      rec.dK = math.max(rec.dK, math.abs(K/E0 - kr))
      rec.dW = math.max(rec.dW, math.abs(W/E0 - wr))
      if t >= 20 then rec.Kmin = math.min(rec.Kmin, K/E0) end
   end
   if t <= T_CMP + 1e-6 then rec.sym = math.max(rec.sym, s) end
   if K ~= K or W ~= W then rec.nan = true end
end

callbacks.install()
local every = math.max(1, math.floor(2.0/(tau*sp.Wci) + 0.5))   -- every 2/Wci
local every_j = 5
callbacks.on_end(function()
   local n = pic_parameters.current_time_step
   if n % every_j == 0 then                     -- trapezoid in time
      local t, P = n*tau, joule_power()
      joule = joule + 0.5*(P + joule_P)*(t - joule_t)
      joule_P, joule_t = P, t
   end
   if n % every == 0 then sample(n*tau*sp.Wci) end
end)
callbacks.on_end(verify.at_last_step(function()
   verify.info(string.format("initial energies: K = %.4e erg, W = %.4e erg (K/W = %.4f), ion heat = %.4e erg",
      K0, W0, K0/W0, heat0))
   verify.check_true("no NaN in the energies", not rec.nan)
   verify.check("max |K/E0 - reference| over the run", rec.dK, 0.025)
   verify.check("max |W/E0 - reference| over the run", rec.dW, 0.025)
   verify.check_true(string.format("energy transfer: min K/E0 for t*Wci >= 20 = %.3f < 0.35 (reference 0.25)",
      rec.Kmin), rec.Kmin < 0.35)
   local dE = 0.0
   for i = 1, #rec.Et do dE = math.max(dE, math.abs(rec.Et[i] - Etot0/E0)) end
   verify.check("energy budget: max |E_tot + Joule - E_tot(0)| / E0", dE, 0.02)
   verify.info(string.format("point symmetry: max |Bz(r) - Bz(-r)| / max |Bz - B0| over the run: %.3e",
      rec.sym))
   verify.check("lost particles", parts - pic_particles:active_count(), 0)
end))
