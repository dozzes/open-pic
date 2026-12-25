--[[
   VERIFICATION: parallel ion-cyclotron (L) and whistler (R) waves

   Cold ions, massless isothermal-free electrons, B0 along x. In units of
   Wci, V_A and d_i the hybrid model gives for waves with k parallel to B0
      L (ion-cyclotron):  w^2 = k^2 (1 - w)
      R (whistler):       w^2 = k^2 (1 + w)
   A mode with phase phi = k x - w t has
      dBy = A cos(phi),  dBz = s A sin(phi)     (s = +1: L, s = -1: R)
      u   = -(k / w) * V_A * dB / B0            (ion velocity)
   Both modes are loaded at the same place inside one Gaussian envelope. The
   projection Z_s(t) = sum_x (By + i s Bz) exp(-i k x) picks out mode s alone
   (the other one lands at 2k), and arg Z_s = -w_s t. The frequency is the
   least-squares slope of the unwrapped phase.

   Scheme dispersion. The ion current reaches the grid through the CIC
   scatter and the ions feel E through the CIC gather, so the ion response
   carries S^2 = sinc^4(k h/2) = 1 - eps, while the electron current
   curl(B) is not smoothed. With the staggered curl, k -> k_d = 2 sin(k h/2)/h:
      w^2 -/+ (k_d^2 - eps) w - k_d^2 = 0          (upper sign: L)
   The Hall splitting w_R - w_L is reduced by eps / k^2 ~ (h/d_i)^2 / 6
   (17 % at h = d_i), the product w_R w_L = k_d^2 is not. The test compares
   with this scheme dispersion; the continuum values are reported as info.

   Transverse size: the wave velocity shifts the plasma across the y/z
   boundary layers, so NY = NZ = 7 (three interior cells) distorts the mode;
   13 is converged to < 1 %.

   Amplitude: the loaded eigenvector is the continuum one, so a few % of
   each mode goes to its counter-propagating partner in the same projection
   (frequency -w of the other branch). |Z| then beats with period
   2 pi / (w_L + w_R) ~ 8 / Wci by up to ~10 %; damping or growth would be
   monotonic and larger.

   Checks: w_L and w_R vs scheme dispersion (2 %), amplitude within 15 %, no
   lost particles.
]]

local here = debug.getinfo(1, "S").source:match("^@(.*[/\\])") or "./"
package.path = here .. "../../../lib/?.lua;" .. package.path

local plasma    = require("plasma")
local loading   = require("loading")
local callbacks = require("callbacks")
local verify    = require("verify")

verify.start("PARALLEL_WAVES")

local n0 = 1.0e14
local B0 = 100.0
local sp = plasma.species{ dens = n0, B = B0 }
local di = sp.di

-- Whistler CFL: w_max ~ |k_max|^2 d_i^2 Wci with |k_max|^2 = 3 (pi/h)^2 on a
-- 3-D grid, so w_max tau < 2 needs h >= ~d_i at tau = 0.02/Wci.
local h  = di
local NX, NY, NZ = 129, 13, 13
pic_grid.step = h
pic_grid:resize(NX, NY, NZ)

-- wave parameters (normalized)
local k  = 2*math.pi/16.0                         -- wavelength 16 d_i
local wL = (-k*k + math.sqrt(k^4 + 4*k*k))/2      -- w^2 + k^2 w - k^2 = 0
local wR = ( k*k + math.sqrt(k^4 + 4*k*k))/2      -- w^2 - k^2 w - k^2 = 0
local amp   = 0.02*B0
local x0    = 0.40*(NX - 1)*h                     -- packet centre
local sigma = 12.0*di

local modes = { { s = 1, w = wL, name = "L (ion-cyclotron)" },
                { s = -1, w = wR, name = "R (whistler)" } }

-- scheme dispersion of mode s at wavenumber kk (units d_i, Wci)
local function scheme_w(kk, s)
   local a   = kk*h/di/2
   local kd  = math.sin(a)/(h/di/2)                 -- k seen by the staggered curl
   local eps = 1.0 - (math.sin(a)/a)^4              -- CIC scatter x gather
   local hall = kd*kd - eps
   return (-s*hall + math.sqrt(hall*hall + 4*kd*kd))/2
end
local function continuum_w(kk, s)
   return (-s*kk*kk + math.sqrt(kk^4 + 4*kk*kk))/2
end
for _, m in ipairs(modes) do m.wd = scheme_w(k, m.s) end

local disp = verify.series("dispersion", { "k_di", "wL_continuum", "wR_continuum", "wL_scheme", "wR_scheme" })
for q = 1, 60 do
   local kk = 0.025*q
   disp.add(kk, continuum_w(kk, 1), continuum_w(kk, -1), scheme_w(kk, 1), scheme_w(kk, -1))
end

local function envelope(x) return math.exp(-((x - x0)/sigma)^2/2) end

-- field of both modes at t = 0, x in cm
local function dB(x)
   local A = amp*envelope(x)
   local by, bz = 0.0, 0.0
   for _, m in ipairs(modes) do
      local phi = k*x/di
      by = by + A*math.cos(phi)
      bz = bz + m.s*A*math.sin(phi)
   end
   return by, bz
end

for i = 0, NX - 1 do
   local by, bz = dB(i*h)                         -- By and Bz sit at x = i h
   for j = 0, NY - 1 do
   for kk = 0, NZ - 1 do
      local cell = pic_grid:at(i, j, kk)
      cell.B.x, cell.B.y, cell.B.z = B0, by, bz
      cell.E.x, cell.E.y, cell.E.z = 0.0, 0.0, 0.0
   end
   end
end

pic_particle_groups:create_group("backgr", 1.0, 1.0, Diagnostics.save_grid_values)
local parts = loading.lattice{ group = "backgr", dens = n0, d = h/2,
   v = function(x, y, z)
      local A = amp*envelope(x)
      local uy, uz = 0.0, 0.0
      for _, m in ipairs(modes) do
         local f = -(k/m.w)*sp.VA/B0
         uy = uy + f*A*math.cos(k*x/di)
         uz = uz + f*m.s*A*math.sin(k*x/di)
      end
      return 0.0, uy, uz
   end }

local tau = 0.02/sp.Wci
local steps = plasma.steps(1000)
pic_parameters.tau = tau
pic_parameters.time_steps = steps
pic_parameters.save_time_steps = steps
pic_parameters.save_grid_x_plains = false
pic_parameters.save_grid_y_plains = false
pic_parameters.save_grid_z_plains = true
pic_parameters.push_method    = ParticlePushAlg.Boris
pic_parameters.grid_threshold = GridThreshold.Min_Density
pic_parameters.dens_cutoff    = 0.05*n0
plasma.set_scales(sp)

plasma.write_params("lua_params.txt", {
   {"case", "PARALLEL_WAVES"}, {"h/di", h/di}, {"tau*Wci", tau*sp.Wci},
   {"grid", NX .. "x" .. NY .. "x" .. NZ}, {"particles", parts},
   {"k*di", k}, {"wL/Wci", wL}, {"wR/Wci", wR}, {"amp/B0", amp/B0},
})

-- projection of mode s
local jc, kc = (NY - 1)//2, (NZ - 1)//2
local function project(s)
   local re, im = 0.0, 0.0
   for i = 2, NX - 3 do
      local B = pic_grid:at(i, jc, kc).B
      local c, sn = math.cos(k*i*h/di), math.sin(k*i*h/di)
      -- (By + i s Bz) * (c - i sn)
      re = re + B.y*c + s*B.z*sn
      im = im + s*B.z*c - B.y*sn
   end
   return re, im
end

for _, m in ipairs(modes) do
   m.t, m.phase, m.last = {}, {}, nil
   local re, im = project(m.s)
   m.amp0 = math.sqrt(re*re + im*im)
end

local curve = verify.series("phase", { "t_Wci", "phiL", "phiR", "phiL_scheme", "phiR_scheme", "ampL", "ampR" })
local t0 = nil

local function sample()
   local t = pic_parameters.current_time_step*tau*sp.Wci
   t0 = t0 or t
   for _, m in ipairs(modes) do
      local re, im = project(m.s)
      local a = math.atan(im, re)
      if m.last ~= nil then                        -- unwrap
         local d = a - m.last.raw
         while d >  math.pi do d = d - 2*math.pi end
         while d < -math.pi do d = d + 2*math.pi end
         a = m.last.phase + d
         m.last = { raw = math.atan(im, re), phase = a }
      else
         m.last = { raw = a, phase = a }
      end
      table.insert(m.t, t)
      table.insert(m.phase, a)
      m.amp = math.sqrt(re*re + im*im)
   end
   local L, R = modes[1], modes[2]
   curve.add(t, -(L.phase[#L.phase] - L.phase[1]), -(R.phase[#R.phase] - R.phase[1]),
             L.wd*(t - t0), R.wd*(t - t0), L.amp/L.amp0, R.amp/R.amp0)
end

callbacks.install()
callbacks.on_end(function()
   if pic_parameters.current_time_step % 5 == 0 then sample() end
end)
callbacks.on_end(verify.at_last_step(function()
   local measured = verify.series("measured", { "k_di", "wL", "wR" })
   local got = {}
   for _, m in ipairs(modes) do
      local w = -verify.fit_slope(m.t, m.phase)
      local wd = m.wd
      table.insert(got, w)
      verify.info(string.format("%s: w = %.5f, scheme %.5f, continuum %.5f (%+.1f %%), phase run %.2f rad",
                                m.name, w, wd, m.w, 100*(w/m.w - 1), m.phase[1] - m.phase[#m.phase]))
      verify.check_close(m.name .. ": w / Wci vs scheme dispersion", w, wd, 0.02)
      verify.check_close(m.name .. ": amplitude (end / start)", m.amp/m.amp0, 1.0, 0.15)
   end
   measured.add(k, got[1], got[2])
   verify.check("lost particles", parts - pic_particles:active_count(), 0)
end))
