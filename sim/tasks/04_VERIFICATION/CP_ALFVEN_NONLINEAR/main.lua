--[[
   VERIFICATION: nonlinear circularly polarised Alfven (ion-cyclotron) wave

   A circularly polarised wave along B0 = B0 x keeps |B| uniform, so it
   exerts no magnetic pressure force along B0 and does not compress the
   plasma: with cold ions and massless cold electrons it is an exact
   nonlinear solution of the hybrid equations at any amplitude, with the
   frequency of the linear dispersion relation (Ferraro 1955; the standard
   nonlinear test of MHD and Hall-MHD codes, e.g. Toth 2000). In units of
   Wci, V_A and d_i, with s = +1 for the left-hand (ion-cyclotron) and
   s = -1 for the right-hand (whistler) polarisation,
      w^2 = k^2 (1 - s w),
      dB  = A (0, cos phi, s sin phi),   phi = k x - w t,
      u   = -(k/w) V_A dB / B0.
   Here A = B0, so |B| = sqrt(2) B0 and the field turns by 45 degrees: a
   linear code is not tested by the amplitude, a nonlinear error (a
   parallel force from u x dB or from the gathered fields) shows up as
   density compressions, harmonics 2k, 3k and a frequency shift.

   Load: the scheme eigenmode of WAVE_DISPERSION (the staggered curl sees
   k_d = 2 sin(k h/2)/h, the CIC scatter and gather weigh the ion response
   by S^2 = sinc^4(k h/2)),
      u = -S (w_d / k_d) / (1 - s w_d) V_A dB / B0,
   w_d the root of w^2 + s (k_d^2 - eps) w - k_d^2 = 0, eps = 1 - S^2.

   The wave is parametrically (decay) unstable: density waves and the
   sidebands grow from round-off with gamma ~ 0.45 Wci at this amplitude
   but stay below 1e-4 by t_end (04_VERIFICATION/PARAMETRIC_DECAY tests
   that instability).

   Parameters: the L wave, box mode m = 4 of a periodic 64 x 4 x 4 box of
   h = 0.5 d_i (L = 32 d_i, k d_i = 0.785, w = 0.53 Wci, period 11.9/Wci),
   8 cold ions per cell on a lattice, tau = 0.01/Wci, 2 field substeps,
   t_end = 64/Wci (5.4 periods).

   Checks: w vs the scheme dispersion (2 %); amplitude within 3 % of its
   start value; |B| uniform to 2 %; density uniform to 1 %; parallel ion
   velocity below 1 % of V_A; harmonics 2k, 3k (either polarisation) and
   the counter-propagating partner below 2 % of the wave; total energy
   (field + ion kinetic) conserved to 1 %; no lost particles.
]]

local here = debug.getinfo(1, "S").source:match("^@(.*[/\\])") or "./"
package.path = here .. "../../../lib/?.lua;" .. package.path

local plasma    = require("plasma")
local loading   = require("loading")
local callbacks = require("callbacks")
local verify    = require("verify")

verify.start("CP_ALFVEN_NONLINEAR")

local n0 = 1.0e14
local B0 = 100.0
local sp = plasma.species{ dens = n0, B = B0 }
local di = sp.di
local _, _, mp = plasma.constants()

local hd    = 0.5                                 -- h / d_i
local h     = hd*di
local cells = 64
local NX    = cells + 2
local NT    = 6                                   -- 4 cells + 2 ghosts across
pic_grid.step = h
pic_grid:resize(NX, NT, NT)
pic_parameters.periodic_x = true
pic_parameters.periodic_y = true
pic_parameters.periodic_z = true

local Lx = cells*hd                               -- in d_i
local m  = 4
local k  = 2.0*math.pi*m/Lx
local s  = 1                                      -- L (ion-cyclotron)
local A  = 1.0*B0

local function scheme_S(kk) local a = kk*hd/2; return (math.sin(a)/a)^2 end
local function scheme_kd(kk) return math.sin(kk*hd/2)/(hd/2) end
local function scheme_w(kk, ss)
   local a   = kk*hd/2
   local kd  = math.sin(a)/(hd/2)
   local eps = 1.0 - (math.sin(a)/a)^4
   local hall = kd*kd - eps
   return (-ss*hall + math.sqrt(hall*hall + 4*kd*kd))/2
end
local w_c = (-s*k*k + math.sqrt(k^4 + 4*k*k))/2  -- continuum
local w_d = scheme_w(k, s)

-- fields: B0 along x plus the wave (By, Bz sit at x = i h)
for i = 0, NX - 1 do
   local phi = k*i*hd
   for j = 0, NT - 1 do
   for kk = 0, NT - 1 do
      local cell = pic_grid:at(i, j, kk)
      cell.B.x, cell.B.y, cell.B.z = B0, A*math.cos(phi), s*A*math.sin(phi)
      cell.E.x, cell.E.y, cell.E.z = 0.0, 0.0, 0.0
   end
   end
end

local f_u = -scheme_S(k)*(w_d/scheme_kd(k))/(1.0 - s*w_d)*sp.VA/B0
pic_particle_groups:create_group("ions", 1.0, 1.0, Diagnostics.save_grid_values)
local parts = loading.lattice{ group = "ions", dens = n0, d = h/2,
   v = function(x, y, z)
      local phi = k*x/di
      return 0.0, f_u*A*math.cos(phi), f_u*s*A*math.sin(phi)
   end }

local tau = 0.01/sp.Wci
local t_end = 64.0
local steps = plasma.steps(t_end/0.01)
pic_parameters.tau = tau
pic_parameters.time_steps = steps
pic_parameters.save_time_steps = steps
pic_parameters.save_grid_x_plains = false
pic_parameters.save_grid_y_plains = false
pic_parameters.save_grid_z_plains = false
pic_parameters.push_method    = ParticlePushAlg.Boris
pic_parameters.grid_threshold = GridThreshold.Min_Density
pic_parameters.dens_cutoff    = 0.05*n0
pic_parameters.field_substeps = 2
plasma.set_scales(sp)

plasma.write_params("lua_params.txt", {
   {"case", "CP_ALFVEN_NONLINEAR"}, {"h/di", hd}, {"tau*Wci", 0.01},
   {"cells", cells .. " x 4 x 4 (periodic)"}, {"particles", parts},
   {"mode", string.format("L, m = %d, k d_i = %.4f", m, k)},
   {"w/Wci continuum", w_c}, {"w/Wci scheme", w_d}, {"A/B0", A/B0},
})

-- transverse averages of By, Bz on the interior nodes
local function profile()
   local by, bz = {}, {}
   for i = 1, NX - 2 do
      local sy, sz = 0.0, 0.0
      for j = 1, NT - 2 do
      for kk = 1, NT - 2 do
         local B = pic_grid:at(i, j, kk).B
         sy, sz = sy + B.y, sz + B.z
      end
      end
      by[i], bz[i] = sy/(NT - 2)^2, sz/(NT - 2)^2
   end
   return by, bz
end

-- projection of polarisation ss at wavenumber kk: (By + i ss Bz) exp(-i kk x)
local function project(by, bz, kk, ss)
   local re, im = 0.0, 0.0
   for i = 1, NX - 2 do
      local c, sn = math.cos(kk*i*hd), math.sin(kk*i*hd)
      re = re + by[i]*c + ss*bz[i]*sn
      im = im + ss*bz[i]*c - by[i]*sn
   end
   return re/cells, im/cells
end

local function energy()
   -- per unit volume, in units of B0^2 / (8 pi)
   local wb = 0.0
   for i = 1, NX - 2 do
   for j = 1, NT - 2 do
   for kk = 1, NT - 2 do
      local B = pic_grid:at(i, j, kk).B
      wb = wb + (B.x - B0)^2 + B.y^2 + B.z^2
   end
   end
   end
   wb = wb/(cells*(NT - 2)^2)/B0^2
   local N, v2 = 0.0, 0.0
   for q = 0, pic_particles.size - 1 do
      local p = pic_particles:at(q)
      if not p.inactive then
         local v = p.v
         N, v2 = N + p.ni, v2 + p.ni*(v.x*v.x + v.y*v.y + v.z*v.z)
      end
   end
   local wk = n0*mp*(v2/N)/2/(B0^2/(8*math.pi))
   return wb, wk
end

local amp_series = verify.series("amplitude", { "t_Wci", "amp", "harm_max", "dn_max", "dB_abs_max", "W_total" })
local T, PH = {}, {}
local last, amp0, W0 = nil, nil, nil
local dev_amp, dev_babs, dev_n, ux_max, harm_max, dev_w = 0.0, 0.0, 0.0, 0.0, 0.0, 0.0

local function sample(full)
   local t = pic_parameters.current_time_step*0.01
   local by, bz = profile()
   local re, im = project(by, bz, k, s)
   local raw = math.atan(im, re)
   local a = raw
   if last ~= nil then
      local d = raw - last.raw
      while d >  math.pi do d = d - 2*math.pi end
      while d < -math.pi do d = d + 2*math.pi end
      a = last.phase + d
   end
   last = { raw = raw, phase = a }
   table.insert(T, t); table.insert(PH, a)
   local amp = math.sqrt(re*re + im*im)
   amp0 = amp0 or amp
   dev_amp = math.max(dev_amp, math.abs(amp/amp0 - 1.0))
   if not full then return end

   -- harmonics and the counter-propagating partner, relative to the wave
   local hm = 0.0
   for _, q in ipairs({ { k, -s }, { 2*k, 1 }, { 2*k, -1 }, { 3*k, 1 }, { 3*k, -1 } }) do
      local r2, i2 = project(by, bz, q[1], q[2])
      hm = math.max(hm, math.sqrt(r2*r2 + i2*i2)/amp)
   end
   harm_max = math.max(harm_max, hm)

   -- |B| and the density on the interior nodes, parallel ion velocity
   local babs0 = math.sqrt(B0^2 + A^2)
   local db, dn = 0.0, 0.0
   for i = 1, NX - 2 do
   for j = 1, NT - 2 do
   for kk = 1, NT - 2 do
      local c = pic_grid:at(i, j, kk)
      db = math.max(db, math.abs(c.B:abs()/babs0 - 1.0))
      dn = math.max(dn, math.abs(c.NP/n0 - 1.0))
      ux_max = math.max(ux_max, math.abs(c.UP.x)/sp.VA)
   end
   end
   end
   dev_babs, dev_n = math.max(dev_babs, db), math.max(dev_n, dn)

   local wb, wk = energy()
   W0 = W0 or (wb + wk)
   dev_w = math.max(dev_w, math.abs((wb + wk)/W0 - 1.0))
   amp_series.add(t, amp/amp0, hm, dn, db, (wb + wk)/W0)
end

callbacks.install()
callbacks.on_begin(function()
   if pic_parameters.current_time_step == 1 and amp0 == nil then sample(true) end
end)
callbacks.on_end(function()
   local st = pic_parameters.current_time_step
   if st % 2 == 0 then sample(st % 100 == 0) end
end)
callbacks.on_end(verify.at_last_step(function()
   local w = -verify.fit_slope(T, PH)
   verify.info(string.format("w = %.5f Wci, scheme %.5f, continuum %.5f (%+.2f %%)", w, w_d, w_c, 100*(w/w_c - 1)))
   verify.check_close("w / Wci vs scheme dispersion", w, w_d, 0.02)
   verify.check("max |amplitude / start - 1|", dev_amp, 0.03)
   verify.check("max ||B| / sqrt(B0^2 + A^2) - 1|", dev_babs, 0.02)
   verify.check("max |n / n0 - 1|", dev_n, 0.01)
   verify.check("max |u_par| / V_A", ux_max, 0.01)
   verify.check("harmonics and partner / wave", harm_max, 0.02)
   verify.check("max |W_total / W_total(0) - 1|", dev_w, 0.01)
   verify.series("measured", { "k_di", "w", "w_scheme", "w_continuum" }).add(k, w, w_d, w_c)
   verify.check("lost particles", parts - pic_particles:active_count(), 0)
end))
