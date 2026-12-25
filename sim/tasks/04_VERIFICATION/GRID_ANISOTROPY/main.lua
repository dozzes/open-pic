--[[
   VERIFICATION: grid anisotropy of the Alfven / whistler dispersion

   The parallel L and R waves of WAVE_DISPERSION, now along the diagonal of
   the grid: B0 = B0 (1, 1, 0)/sqrt(2) and k = (k, k, 0)/sqrt(2) in a
   periodic 32 x 32 x 4 box of h = 0.5 d_i (L = 16 d_i), so the box modes
   (m, m) have k d_i = 2 pi sqrt(2) m / 16 = 0.555 m. With the field
   unit vectors e1 = (-1, 1, 0)/sqrt(2), e2 = z (b x e1 = e2) each mode is
      dB = A (e1 cos(phi) + s e2 sin(phi)),  phi = k . r,
   s = +1 for L and -1 for R, A = 1e-3 B0, every component at its own
   staggered position (Bx at ((i + 1/2) h, j h), By at (i h, (j + 1/2) h),
   Bz at (i h, j h)), with the ion velocity of the eigenmode of the scheme
   along an axis (WAVE_DISPERSION). The continuum is isotropic: any
   difference from the frequencies along an axis at the same |k| comes from
   the grid.

   Scheme dispersion along the diagonal: each staggered difference sees
   k_i,d = 2 sin(k_i h/2)/h with k_i = k/sqrt(2), so k_d = 2 sqrt(2)
   sin(k h/(2 sqrt(2)))/h, closer to k than along an axis; the CIC scatter
   and gather weigh the ion response by S^2 with S = sinc^2(k_x h/2)
   sinc^2(k_y h/2). The same quadratic as along x,
      w^2 -/+ (k_d^2 - eps) w - k_d^2 = 0,  eps = 1 - S^2 (upper sign: L),
   gives w_diag, reported only: the averages of Ohm's law over the faces
   add terms of the same order (k h)^2 that it leaves out (the R wave of
   k h = 0.83 runs 5 % slower than it).

   Projection: Z_s = sum over the nodes of
      (-Bx e^{-i k.r_x} + By e^{-i k.r_y})/sqrt(2) + i s Bz e^{-i k.r_z},
   arg Z_s = -w t; w is the least-squares slope of the unwrapped phase.

   Checks (modes (m, m), m = 1, 2, 3; k h = 0.28 .. 0.83): w along the
   diagonal vs the scheme along an axis at the same |k| (the anisotropy,
   3 %), the amplitude of every mode within 10 % of its start value, no
   lost particles.
]]

local here = debug.getinfo(1, "S").source:match("^@(.*[/\\])") or "./"
package.path = here .. "../../../lib/?.lua;" .. package.path

local plasma    = require("plasma")
local loading   = require("loading")
local callbacks = require("callbacks")
local verify    = require("verify")

verify.start("GRID_ANISOTROPY")

local n0 = 1.0e14
local B0 = 100.0
local sp = plasma.species{ dens = n0, B = B0 }
local di = sp.di

local hd    = 0.5                                 -- h / d_i
local h     = hd*di
local cells = 32
local NX, NY, NZ = cells + 2, cells + 2, 6   -- the boundary callbacks need 6 nodes
pic_grid.step = h
pic_grid:resize(NX, NY, NZ)
pic_parameters.periodic_x = true
pic_parameters.periodic_y = true
pic_parameters.periodic_z = true

local L   = cells*hd                              -- in d_i
local amp = 1.0e-3*B0
local r2  = math.sqrt(2.0)

-- along an axis (WAVE_DISPERSION)
local function axis_S(k) local a = k*hd/2; return (math.sin(a)/a)^2 end
local function axis_kd(k) return math.sin(k*hd/2)/(hd/2) end
local function quad(kd, S, s)
   local eps  = 1.0 - S*S
   local hall = kd*kd - eps
   return (-s*hall + math.sqrt(hall*hall + 4*kd*kd))/2
end
local function axis_w(k, s) return quad(axis_kd(k), axis_S(k), s) end
-- along the diagonal
local function diag_w(k, s)
   local a  = k/r2*hd/2
   local kd = r2*math.sin(a)/(hd/2)
   local S  = (math.sin(a)/a)^4
   return quad(kd, S, s)
end
local function continuum_w(k, s) return (-s*k*k + math.sqrt(k^4 + 4*k*k))/2 end

local modes = {}
for _, m in ipairs({ 1, 2, 3 }) do
   local k = 2.0*math.pi*r2*m/L
   for _, s in ipairs({ 1, -1 }) do
      table.insert(modes, { m = m, k = k, kx = k/r2, s = s,
                            w = continuum_w(k, s), wa = axis_w(k, s), wd = diag_w(k, s),
                            name = string.format("%s (%d,%d) (k d_i = %.3f)", s > 0 and "L" or "R", m, m, k) })
   end
end

-- fields: positions in d_i; Bx at ((i + 1/2) h, j h), By at (i h, (j + 1/2) h), Bz at (i h, j h)
local b0 = B0/r2
for i = 0, NX - 1 do
for j = 0, NY - 1 do
   local bx, by, bz = b0, b0, 0.0
   for _, md in ipairs(modes) do
      local px = md.kx*((i + 0.5)*hd + j*hd)
      local py = md.kx*(i*hd + (j + 0.5)*hd)
      local pz = md.kx*(i*hd + j*hd)
      bx = bx - amp/r2*math.cos(px)
      by = by + amp/r2*math.cos(py)
      bz = bz + md.s*amp*math.sin(pz)
   end
   for kk = 0, NZ - 1 do
      local cell = pic_grid:at(i, j, kk)
      cell.B.x, cell.B.y, cell.B.z = bx, by, bz
      cell.E.x, cell.E.y, cell.E.z = 0.0, 0.0, 0.0
   end
end
end

pic_particle_groups:create_group("ions", 1.0, 1.0, Diagnostics.save_grid_values)
local parts = loading.lattice{ group = "ions", dens = n0, d = h/2,
   v = function(x, y, z)
      local ux, uy, uz = 0.0, 0.0, 0.0
      for _, md in ipairs(modes) do
         local f = -axis_S(md.k)*(md.wa/axis_kd(md.k))/(1.0 - md.s*md.wa)*sp.VA/B0*amp
         local phi = md.kx*(x + y)/di
         ux = ux - f/r2*math.cos(phi)
         uy = uy + f/r2*math.cos(phi)
         uz = uz + f*md.s*math.sin(phi)
      end
      return ux, uy, uz
   end }

local tau = 0.01/sp.Wci
local t_end = 32.0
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
   {"case", "GRID_ANISOTROPY"}, {"h/di", hd}, {"tau*Wci", 0.01},
   {"cells", cells .. " x " .. cells .. " x 4 (periodic)"}, {"particles", parts},
   {"B0, k", "along (1, 1, 0)"}, {"modes", "(1,1), (2,2), (3,3), L and R"},
   {"amp/B0 per mode", amp/B0}, {"field_substeps", 2},
})

local function project_all()
   local acc = {}
   for q = 1, #modes do acc[q] = { 0.0, 0.0 } end
   for i = 1, NX - 2 do
   for j = 1, NY - 2 do
      local bx, by, bz = 0.0, 0.0, 0.0
      for kk = 1, NZ - 2 do
         local B = pic_grid:at(i, j, kk).B
         bx, by, bz = bx + B.x, by + B.y, bz + B.z
      end
      bx, by, bz = bx/(NZ - 2) - b0, by/(NZ - 2) - b0, bz/(NZ - 2)
      for q, md in ipairs(modes) do
         local px = md.kx*((i + 0.5)*hd + j*hd)
         local py = md.kx*(i*hd + (j + 0.5)*hd)
         local pz = md.kx*(i*hd + j*hd)
         -- (-Bx e^{-i px} + By e^{-i py})/sqrt(2) + i s Bz e^{-i pz}
         acc[q][1] = acc[q][1] + (-bx*math.cos(px) + by*math.cos(py))/r2 + md.s*bz*math.sin(pz)
         acc[q][2] = acc[q][2] + ( bx*math.sin(px) - by*math.sin(py))/r2 + md.s*bz*math.cos(pz)
      end
   end
   end
   local n = (NX - 2)*(NY - 2)
   for q = 1, #modes do acc[q][1], acc[q][2] = acc[q][1]/n, acc[q][2]/n end
   return acc
end

local cols = { "t_Wci" }
for _, md in ipairs(modes) do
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
   if pic_parameters.current_time_step % 4 == 0 then sample() end
end)
callbacks.on_end(verify.at_last_step(function()
   local measured = verify.series("measured", { "k_di", "polarisation", "w_diagonal", "w_axis_scheme",
                                                "w_diagonal_scheme", "w_continuum", "amp_max_dev" })
   for _, md in ipairs(modes) do
      local w = -verify.fit_slope(md.t, md.phase)
      verify.info(string.format("%s: w = %.5f, along an axis %.5f (%+.2f %%), diagonal estimate %.5f, continuum %.5f, amplitude end/start %.3f",
                                md.name, w, md.wa, 100*(w/md.wa - 1), md.wd, md.w, md.amp/md.amp0))
      verify.check_close(md.name .. ": w vs the scheme along an axis", w, md.wa, 0.03)
      verify.check(md.name .. ": max |amplitude / start - 1|", md.dev, 0.1)
      measured.add(md.k, md.s, w, md.wa, md.wd, md.w, md.dev)
   end
   verify.check("lost particles", parts - pic_particles:active_count(), 0)
end))
