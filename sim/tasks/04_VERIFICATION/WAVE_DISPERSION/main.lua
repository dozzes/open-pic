--[[
   VERIFICATION: dispersion of parallel Alfven / ion-cyclotron (L) and
   whistler (R) waves from k d_i << 1 to k d_i > 1

   Cold ions and massless cold electrons in a periodic box along B0 = B0 x.
   In units of Wci, V_A and d_i the hybrid model gives
      L (Alfven -> ion-cyclotron):  w^2 = k^2 (1 - w)   (w -> 1 at large k)
      R (Alfven -> whistler):       w^2 = k^2 (1 + w)   (w -> k^2 at large k)
   Both branches start as Alfven waves w = k at k d_i << 1 and split at
   k d_i ~ 1 by the Hall term.

   Load: twelve eigenmodes at once, the box modes m = 1, 2, 4, 8, 16, 24
   (k d_i = 0.098 .. 2.36) of both polarisations, each with
      dBy = A cos(phi),  dBz = s A sin(phi),  phi = k x,
   s = +1 for L and -1 for R, A = 1e-3 B0, and the ion velocity of the
   scheme eigenmode (below)
      u = -S (w_d / k_d) / (1 - s w_d) V_A dB / B0
   (Faraday's law gives E ~ (w/k_d) dB, the ions feel S E and respond with
   1/(1 - s w); in the continuum this is u = -(k / w) V_A dB / B0). The waves are linear
   and do not interact. The projection
      Z_s(m) = sum_x (By + i s Bz) exp(-i k x)
   picks out the mode of polarisation s going along +k (the mode of the
   other polarisation going along -k shares it, but is not loaded), with
   arg Z_s = -w t. The frequency is the least-squares slope of the
   unwrapped phase. Polarisation: the phase of each projection must turn
   with the frequency of its own branch and the right sign; an L wave seen
   in the R projection would turn backwards with w_L, and the amplitude of
   each projection stays at A.

   Scheme dispersion (as in PARALLEL_WAVES): the staggered curl sees
   k_d = 2 sin(k h/2)/h, the CIC scatter and gather multiply the ion
   response by S^2 = sinc^4(k h/2) = 1 - eps:
      w^2 -/+ (k_d^2 - eps) w - k_d^2 = 0               (upper sign: L)
   The test compares with it; the continuum values are reported and drawn.

   Parameters: h = 0.5 d_i, 128 x 4 x 4 periodic cells (L = 64 d_i), 8 cold
   ions per cell on a lattice, tau = 0.01/Wci, 2 field sub-steps (the
   whistler at the grid scale), t_end = 64/Wci.

   Checks: w of every mode vs the scheme dispersion (2 %), the amplitude
   of every mode within 5 % of its start value over the whole run (no
   damping, no growth, and no counter-propagating partner of the other
   polarisation, which would beat with it), no lost particles.
]]

local here = debug.getinfo(1, "S").source:match("^@(.*[/\\])") or "./"
package.path = here .. "../../../lib/?.lua;" .. package.path

local plasma    = require("plasma")
local loading   = require("loading")
local callbacks = require("callbacks")
local verify    = require("verify")

verify.start("WAVE_DISPERSION")

local n0 = 1.0e14
local B0 = 100.0
local sp = plasma.species{ dens = n0, B = B0 }
local di = sp.di

local hd    = 0.5                                 -- h / d_i
local h     = hd*di
local cells = 128
local NX    = cells + 2
pic_grid.step = h
pic_grid:resize(NX, 6, 6)
pic_parameters.periodic_x = true
pic_parameters.periodic_y = true
pic_parameters.periodic_z = true

local Lx  = cells*hd                              -- in d_i
local amp = 1.0e-3*B0

local function scheme_S(k)                        -- sinc^2(k h/2): CIC, one way
   local a = k*hd/2
   return (math.sin(a)/a)^2
end
local function scheme_kd(k) return math.sin(k*hd/2)/(hd/2) end
local function scheme_w(k, s)
   local a   = k*hd/2
   local kd  = math.sin(a)/(hd/2)
   local eps = 1.0 - (math.sin(a)/a)^4
   local hall = kd*kd - eps
   return (-s*hall + math.sqrt(hall*hall + 4*kd*kd))/2
end
local function continuum_w(k, s)
   return (-s*k*k + math.sqrt(k^4 + 4*k*k))/2
end

local modes = {}
for _, m in ipairs({ 1, 2, 4, 8, 16, 24 }) do
   local k = 2.0*math.pi*m/Lx
   for _, s in ipairs({ 1, -1 }) do
      table.insert(modes, { m = m, k = k, s = s, w = continuum_w(k, s), wd = scheme_w(k, s),
                            name = string.format("%s m = %d (k d_i = %.3f)", s > 0 and "L" or "R", m, k) })
   end
end

local disp = verify.series("dispersion", { "k_di", "wL_continuum", "wR_continuum", "wL_scheme", "wR_scheme" })
for q = 1, 100 do
   local k = 0.025*q
   disp.add(k, continuum_w(k, 1), continuum_w(k, -1), scheme_w(k, 1), scheme_w(k, -1))
end

-- fields: B0 along x plus all modes (By, Bz sit at x = i h)
for i = 0, NX - 1 do
   local by, bz = 0.0, 0.0
   for _, md in ipairs(modes) do
      local phi = md.k*i*hd
      by = by + amp*math.cos(phi)
      bz = bz + md.s*amp*math.sin(phi)
   end
   for j = 0, 5 do
   for kk = 0, 5 do
      local cell = pic_grid:at(i, j, kk)
      cell.B.x, cell.B.y, cell.B.z = B0, by, bz
      cell.E.x, cell.E.y, cell.E.z = 0.0, 0.0, 0.0
   end
   end
end

pic_particle_groups:create_group("ions", 1.0, 1.0, Diagnostics.save_grid_values)
local parts = loading.lattice{ group = "ions", dens = n0, d = h/2,
   v = function(x, y, z)
      local uy, uz = 0.0, 0.0
      for _, md in ipairs(modes) do
         local f = -scheme_S(md.k)*(md.wd/scheme_kd(md.k))/(1.0 - md.s*md.wd)*sp.VA/B0*amp
         local phi = md.k*x/di
         uy = uy + f*math.cos(phi)
         uz = uz + f*md.s*math.sin(phi)
      end
      return 0.0, uy, uz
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
   {"case", "WAVE_DISPERSION"}, {"h/di", hd}, {"tau*Wci", 0.01},
   {"cells", cells .. " x 4 x 4 (periodic)"}, {"particles", parts},
   {"modes m", "1, 2, 4, 8, 16, 24 (L and R)"}, {"k*di", string.format("%.3f .. %.3f", modes[1].k, modes[#modes].k)},
   {"amp/B0 per mode", amp/B0}, {"field_substeps", 2},
})

-- projections of all modes, averaged over the interior nodes
local function project_all()
   local acc = {}
   for q = 1, #modes do acc[q] = { 0.0, 0.0 } end
   for i = 1, NX - 2 do
      local by, bz = 0.0, 0.0
      for j = 1, 4 do
      for kk = 1, 4 do
         local B = pic_grid:at(i, j, kk).B
         by, bz = by + B.y, bz + B.z
      end
      end
      by, bz = by/16, bz/16
      for q, md in ipairs(modes) do
         local c, sn = math.cos(md.k*i*hd), math.sin(md.k*i*hd)
         -- (By + i s Bz) * (c - i sn)
         acc[q][1] = acc[q][1] + by*c + md.s*bz*sn
         acc[q][2] = acc[q][2] + md.s*bz*c - by*sn
      end
   end
   for q = 1, #modes do acc[q][1], acc[q][2] = acc[q][1]/cells, acc[q][2]/cells end
   return acc
end

local cols = { "t_Wci" }
for q, md in ipairs(modes) do
   md.t, md.phase, md.last = {}, {}, nil
   table.insert(cols, string.format("%s%d", md.s > 0 and "L" or "R", md.m))
end
local amp_series = verify.series("amplitude", cols)

local function sample()
   local t = pic_parameters.current_time_step*0.01
   local z = project_all()
   for q, md in ipairs(modes) do
      local re, im = z[q][1], z[q][2]
      local raw = math.atan(im, re)
      local a = raw
      if md.last ~= nil then
         local d = raw - md.last.raw
         while d >  math.pi do d = d - 2*math.pi end
         while d < -math.pi do d = d + 2*math.pi end
         a = md.last.phase + d
      end
      md.last = { raw = raw, phase = a }
      table.insert(md.t, t)
      table.insert(md.phase, a)
      md.amp = math.sqrt(re*re + im*im)
      md.amp0 = md.amp0 or md.amp
      md.dev = math.max(md.dev or 0.0, math.abs(md.amp/md.amp0 - 1.0))
   end
   if pic_parameters.current_time_step % 20 == 0 then
      local row = { t }
      for _, md in ipairs(modes) do table.insert(row, md.amp/md.amp0) end
      amp_series.add(table.unpack(row))
   end
end

callbacks.install()
sample()
callbacks.on_end(function()
   if pic_parameters.current_time_step % 2 == 0 then sample() end
end)
callbacks.on_end(verify.at_last_step(function()
   local measured = verify.series("measured", { "k_di", "polarisation", "w", "w_scheme", "w_continuum", "amp_max_dev" })
   for _, md in ipairs(modes) do
      local w = -verify.fit_slope(md.t, md.phase)
      verify.info(string.format("%s: w = %.5f, scheme %.5f, continuum %.5f, amplitude end/start %.3f",
                                md.name, w, md.wd, md.w, md.amp/md.amp0))
      verify.check_close(md.name .. ": w / Wci vs scheme", w, md.wd, 0.02)
      verify.check(md.name .. ": max |amplitude / start - 1|", md.dev, 0.05)
      measured.add(md.k, md.s, w, md.wd, md.w, md.dev)
   end
   verify.check("lost particles", parts - pic_particles:active_count(), 0)
end))
