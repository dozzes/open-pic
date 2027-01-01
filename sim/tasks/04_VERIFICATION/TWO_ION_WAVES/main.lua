--[[
   VERIFICATION: parallel waves in a plasma with two kinds of ions

   Cold protons and alpha particles (charge 2, mass 4) and massless cold
   electrons in a periodic box along B0 = B0 z. Each kind of ion carries half
   of the charge: n_p = 0.5 n_e, n_a = 0.25 n_e. Units: proton Wci, and V_A
   and d_i of protons with the electron density. With f_j = Z_j n_j / n_e and
   W_j = Z_j / A_j (gyrofrequency of kind j) the hybrid model gives
      sum_j f_j W_j / (W_j - s w) - s k^2 / w = 1,      s = +1 (L), -1 (R)
   The left-hand wave has two branches:
      lower   0 < w < 1/2       Alfven wave -> cyclotron wave of the alphas
      upper   3/4 < w < 1       starts at the cut-off w = sum_j f_j W_(other j)
   The right-hand wave has one. At k -> 0 the lower L and the R wave move at
   the Alfven speed of the whole mass density, here 0.816 V_A.

   What it tests and the one-species cases cannot: every kind of ion moves
   with its own charge and mass, and the density and the mean velocity that
   enter Ohm's law are weighted with the charge (n_e = sum Z_j n_j). Without
   the weight, or with the mass in its place, the frequencies move by tens of
   per cent and the upper branch goes elsewhere.

   Load: ten eigenmodes at once, each with its own box mode m,
      lower L  m = 1, 3, 8      upper L  m = 2, 6, 16
      R        m = 2, 4, 8, 16
      dBx = A cos(phi),  dBy = s A sin(phi),  phi = k z,  A = 1e-3 B0,
   and the ion velocities of the scheme eigenmode
      u_j = -S (w / k_d) W_j / (W_j - s w) V_A dB / B0.
   The two L branches share the projection
      Z_s(m) = sum_z (Bx + i s By) exp(-i k z),
   so no m carries both; a wrong ion response would put energy into the other
   branch and make the amplitude beat.

   Scheme dispersion (as in WAVE_DISPERSION): the staggered curl sees
   k_d = 2 sin(k h/2)/h, the CIC scatter and gather give each ion term the
   factor S^2 = sinc^4(k h/2):
      S^2 sum_j f_j W_j / (W_j - s w) - s k_d^2 / w = 1.
   The test compares with it; the continuum values are reported.

   Parameters: h = 0.5 d_i, 4 x 4 x 128 periodic cells (L = 64 d_i), 8 ions of
   each kind per cell on a lattice, tau = 0.01/Wci, 2 field sub-steps,
   t_end = 50/Wci. The waves go along z (along x in WAVE_DISPERSION).

   Checks: w of every mode vs the scheme dispersion (2 %), the amplitude of
   every mode within 5 % of its start value, n_e = sum Z_j n_j in every cell
   after the first step (1e-6), no lost particles. Later the ten waves push the
   ions along B0 in the second order of A (force (u_j - u_e) x dB); a cold
   plasma has no pressure to resist it. Integrated along z for the linear waves
   above, this force gives max |dn| / n0 = 2.1e-3 at t_end, proportional to A^2;
   the limit at the end is twice that.
]]

local here = debug.getinfo(1, "S").source:match("^@(.*[/\\])") or "./"
package.path = here .. "../../../lib/?.lua;" .. package.path

local plasma    = require("plasma")
local loading   = require("loading")
local callbacks = require("callbacks")
local verify    = require("verify")

verify.start("TWO_ION_WAVES")

local n0 = 1.0e14                                 -- electron density
local B0 = 100.0
local sp = plasma.species{ dens = n0, B = B0 }    -- units: protons of density n_e
local di = sp.di

local ions = {
   { name = "protons", Z = 1.0, A = 1.0, dens = 0.50*n0 },
   { name = "alphas",  Z = 2.0, A = 4.0, dens = 0.25*n0 },
}
for _, q in ipairs(ions) do
   q.f = q.Z*q.dens/n0                            -- share of the charge
   q.W = q.Z/q.A                                  -- gyrofrequency / proton Wci
end

local hd    = 0.5                                 -- h / d_i
local h     = hd*di
local cells = 128
local NZ    = cells + 2
pic_grid.step = h
pic_grid:resize(6, 6, NZ)
pic_parameters.periodic_x = true
pic_parameters.periodic_y = true
pic_parameters.periodic_z = true

local Lz  = cells*hd                              -- in d_i
local amp = 1.0e-3*B0

-- Root of the dispersion relation between w1 and w2; the left-hand side is
-- monotonic between two neighbouring poles (w = 0 and w = W_j).
local function frequency(s, S, kd, w1, w2)
   local function lhs(w)
      local sum = -s*kd*kd/w - 1.0
      for _, q in ipairs(ions) do sum = sum + S*S*q.f*q.W/(q.W - s*w) end
      return s*sum                                -- rises with w for both s
   end
   for _ = 1, 200 do
      local w = 0.5*(w1 + w2)
      if lhs(w) < 0.0 then w1 = w else w2 = w end
   end
   return 0.5*(w1 + w2)
end

local branches = {
   { name = "lower L", col = "Lo", s =  1, w1 = 0.0, w2 = 0.5,   m = { 1, 3, 8 } },
   { name = "upper L", col = "Up", s =  1, w1 = 0.5, w2 = 1.0,   m = { 2, 6, 16 } },
   { name = "R",       col = "R",  s = -1, w1 = 0.0, w2 = 100.0, m = { 2, 4, 8, 16 } },
}

local modes = {}
for _, b in ipairs(branches) do
   for _, m in ipairs(b.m) do
      local k  = 2.0*math.pi*m/Lz
      local a  = 0.5*k*hd
      local md = { m = m, k = k, s = b.s, col = b.col .. m }
      md.S  = (math.sin(a)/a)^2                   -- CIC, one way
      md.kd = math.sin(a)/(0.5*hd)
      md.w  = frequency(b.s, 1.0, k, b.w1, b.w2)
      md.wd = frequency(b.s, md.S, md.kd, b.w1, b.w2)
      md.name = string.format("%s m = %d (k d_i = %.3f)", b.name, m, k)
      table.insert(modes, md)
   end
end

local disp = verify.series("dispersion", { "k_di", "lower_L", "upper_L", "R" })
for q = 1, 100 do
   local k = 0.02*q
   disp.add(k, frequency(1, 1.0, k, 0.0, 0.5), frequency(1, 1.0, k, 0.5, 1.0),
               frequency(-1, 1.0, k, 0.0, 100.0))
end

-- fields: B0 along z plus all modes (Bx and By sit at z = k h)
for kk = 0, NZ - 1 do
   local bx, by = 0.0, 0.0
   for _, md in ipairs(modes) do
      local phi = md.k*kk*hd
      bx = bx + amp*math.cos(phi)
      by = by + md.s*amp*math.sin(phi)
   end
   for i = 0, 5 do
   for j = 0, 5 do
      local cell = pic_grid:at(i, j, kk)
      cell.B.x, cell.B.y, cell.B.z = bx, by, B0
      cell.E.x, cell.E.y, cell.E.z = 0.0, 0.0, 0.0
   end
   end
end

local parts = 0
for _, q in ipairs(ions) do
   pic_particle_groups:create_group(q.name, q.Z, q.A, Diagnostics.save_grid_values)
   parts = parts + loading.lattice{ group = q.name, dens = q.dens, d = h/2,
      v = function(x, y, z)
         local ux, uy = 0.0, 0.0
         for _, md in ipairs(modes) do
            local u = -md.S*(md.wd/md.kd)*q.W/(q.W - md.s*md.wd)*sp.VA*amp/B0
            local phi = md.k*z/di
            ux = ux + u*math.cos(phi)
            uy = uy + u*md.s*math.sin(phi)
         end
         return ux, uy, 0.0
      end }
end

local tau = 0.01/sp.Wci
local steps = plasma.steps(50.0/0.01)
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
   {"case", "TWO_ION_WAVES"}, {"h/di", hd}, {"tau*Wci", 0.01},
   {"cells", "4 x 4 x " .. cells .. " (periodic)"}, {"particles", parts},
   {"n_p/n_e", ions[1].dens/n0}, {"n_alpha/n_e", ions[2].dens/n0},
   {"modes m, lower L", "1, 3, 8"}, {"modes m, upper L", "2, 6, 16"}, {"modes m, R", "2, 4, 8, 16"},
   {"amp/B0 per mode", amp/B0}, {"field_substeps", 2},
})

-- projections of all modes, averaged over the interior
local function project_all()
   local acc = {}
   for q = 1, #modes do acc[q] = { 0.0, 0.0 } end
   for kk = 1, NZ - 2 do
      local bx, by = 0.0, 0.0
      for i = 1, 4 do
      for j = 1, 4 do
         local B = pic_grid:at(i, j, kk).B
         bx, by = bx + B.x, by + B.y
      end
      end
      bx, by = bx/16, by/16
      for q, md in ipairs(modes) do
         local c, sn = math.cos(md.k*kk*hd), math.sin(md.k*kk*hd)
         -- (Bx + i s By) * (c - i sn)
         acc[q][1] = acc[q][1] + bx*c + md.s*by*sn
         acc[q][2] = acc[q][2] + md.s*by*c - bx*sn
      end
   end
   for q = 1, #modes do acc[q][1], acc[q][2] = acc[q][1]/cells, acc[q][2]/cells end
   return acc
end

local cols = { "t_Wci" }
for _, md in ipairs(modes) do
   md.t, md.phase = {}, {}
   table.insert(cols, md.col)
end
local amp_series = verify.series("amplitude", cols)

local function sample()
   local t = pic_parameters.current_time_step*0.01
   local z = project_all()
   for q, md in ipairs(modes) do
      local re, im = z[q][1], z[q][2]
      local raw = math.atan(im, re)
      local phase = raw
      if md.raw ~= nil then                       -- unwrap
         local d = raw - md.raw
         while d >  math.pi do d = d - 2*math.pi end
         while d < -math.pi do d = d + 2*math.pi end
         phase = md.phase[#md.phase] + d
      end
      md.raw = raw
      table.insert(md.t, t)
      table.insert(md.phase, phase)
      md.amp  = math.sqrt(re*re + im*im)
      md.amp0 = md.amp0 or md.amp
      md.dev  = math.max(md.dev or 0.0, math.abs(md.amp/md.amp0 - 1.0))
   end
   if pic_parameters.current_time_step % 20 == 0 then
      local row = { t }
      for _, md in ipairs(modes) do table.insert(row, md.amp/md.amp0) end
      amp_series.add(table.unpack(row))
   end
end

-- The density of the field solver is that of the electrons, sum Z_j n_j = n0.
local function density_error()
   local i1, i2, j1, j2, k1, k2 = verify.interior(pic_grid, 1)
   return verify.max_abs(pic_grid, i1, i2, j1, j2, k1, k2, function(c) return c.NP/n0 - 1.0 end)
end

callbacks.install()
sample()
callbacks.on_end(function()
   if pic_parameters.current_time_step == 1 then
      verify.check("first step: max |NP / sum(Z n) - 1|", density_error(), 1e-6)
   end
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

   verify.check("density ripple at the end, max |NP / n0 - 1|", density_error(), 4e-3)
   verify.check("lost particles", parts - pic_particles:active_count(), 0)
end))
