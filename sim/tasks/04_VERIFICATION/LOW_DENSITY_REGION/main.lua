--[[
   VERIFICATION: whistler limit in a rarefied region (GridThreshold.Local_CFL)

   The grid whistler of WHISTLER_SUBSTEPS has w = K^2 di^2 Wci, and di^2
   Wci = c B/(4 pi e n) grows as the density falls: field_substeps chosen
   for the plasma at large do not hold a rarefied region (a cavity, the
   wake of a body). GridThreshold.Min_Density only keeps n above
   dens_cutoff; GridThreshold.Local_CFL raises the density the field solver
   uses in a cell to
      n_LC = 1.5 * 4 c B tau/(2 n_sub) / (2.8 * 4 pi e h^2),
   i.e. di^2 Wci (4/h^2) tau/(2 n_sub) <= 2.8/1.5 with the discrete bound
   K^2 = 4/h^2 of WHISTLER_SUBSTEPS (simulate.cpp, local_Alfven_CFL; the
   Alfven limit there is void for the frozen ions of this case).

   Setup: periodic box of 8 x 16 x 4 cells, h = 0.5 di, B0 along x, frozen
   ions (mass 1e12 m_p): n0 for the cells 1..4 and 13..16 along y, a slab of
   n_v = 0.16 n0 in the cells 5..12; dens_cutoff 0.01 n0 lies below both.
   tau Wci = 0.25 and n_sub = 4, so in the dense plasma
      y = w_max tau/(2 n_sub) = (4/h^2) di^2 Wci tau/(2 n_sub) = 0.5,
   with the discrete w_max = 4/h^2 for B0 along an axis (WHISTLER_SUBSTEPS),
   and 0.5 n0/n_v = 3.1 > 2 sqrt(2) in the slab: there RK4 amplifies the
   grid whistler. Local_CFL asks for n_LC = 1.5 * 16 * 0.125/(4 * 2.8) =
   0.268 n0 (dense cells, n0 > n_LC, keep their density) and gives the slab
   y = 1.87, the margin 1.5 below the RK4 bound.

   Two phases of at most 20 steps from random noise of 1e-6 B0 on B:
      1. Local_CFL:    the density of the field solver in the slab equals
                       n_LC (within 1e-4), the dense cells keep n0, and the
                       rms of dB does not grow: the slope of ln(rms) fitted
                       over the 20 steps is not positive (within 1e-3 per
                       step), and the rms stays within 3 % of its start
                       (with the density step the operator is no longer
                       normal, and the rms wanders by some 1.6 % in the
                       first steps before it decays);
      2. Min_Density:  the slab keeps n_v and the noise grows 1e3 times
                       (within the 20 steps; the run stops there: some 50
                       times per step on average, and a step later dB is
                       of the order of B0 and the fields overflow), the
                       largest dB sitting in the slab; the rate per step is reported with the RK4 rate
                       of the fastest mode of a uniform plasma of n_v, n_sub
                       ln|R(i y)|^2, an upper bound for the modes the slab
                       confines.
   Reported: the slab density the discrete w_max would need (y = 2 sqrt(2)
   at 0.177 n0), against the 0.268 n0 of Local_CFL (the margin 1.5; the
   continuum bound 12/h^2 that Local_CFL used before asked for 0.804 n0).
]]

local here = debug.getinfo(1, "S").source:match("^@(.*[/\\])") or "./"
package.path = here .. "../../../lib/?.lua;" .. package.path

local plasma    = require("plasma")
local loading   = require("loading")
local callbacks = require("callbacks")
local verify    = require("verify")

verify.start("LOW_DENSITY_REGION")

local n0, B0 = 1.0e14, 100.0
local sp = plasma.species{ dens = n0, B = B0 }

local hd = 0.5
local h  = hd*sp.di
local CX, CY, CZ = 8, 16, 4
local NX, NY, NZ = CX + 2, CY + 2, CZ + 2
pic_grid.step = h
pic_grid:resize(NX, NY, NZ)
pic_parameters.periodic_x = true
pic_parameters.periodic_y = true
pic_parameters.periodic_z = true

local T     = 0.125                         -- Wci tau / 2
local n_sub = 4
local nv    = 0.16                          -- slab density / n0
local amp   = 1.0e-6*B0
local P     = 20

local function in_slab_cell(j) return j >= 5 and j <= 12 end      -- cell index along y
local y_lo, y_hi = 5*h, 13*h                -- the slab in cm (cells start at h)

pic_parameters.tau = 2.0*T/sp.Wci
pic_parameters.time_steps = 3*P
pic_parameters.save_time_steps = 3*P
pic_parameters.save_grid_x_plains = false
pic_parameters.save_grid_y_plains = false
pic_parameters.save_grid_z_plains = false
pic_parameters.push_method    = ParticlePushAlg.Boris
pic_parameters.grid_threshold = GridThreshold.Local_CFL
pic_parameters.cfl_severity   = CFLSeverity.Ignore
pic_parameters.dens_cutoff    = 0.01*n0
pic_parameters.resistivity    = 0.0
pic_parameters.field_substeps = n_sub
plasma.set_scales(sp)

pic_particle_groups:create_group("ions", 1.0, 1.0e12, Diagnostics.save_grid_values)
local d = h/2
local parts = loading.lattice{ group = "ions", dens = n0, d = d,
                               keep = function(x, y, z) return y < y_lo or y >= y_hi end }
parts = parts + loading.lattice{ group = "ions", dens = nv*n0, d = d,
                                 keep = function(x, y, z) return y >= y_lo and y < y_hi end }

local n_LC = 1.5*(4.0/(hd*hd))*T/(2.8*n_sub)         -- / n0, at |B| = B0
local function R2(y) return 1.0 - y^6/72.0 + y^8/576.0 end
local w_max = 4.0/(hd*hd)                             -- Wci at n0
local y_dense = w_max*T/n_sub
local y_slab  = y_dense/nv
local rate_bound = n_sub*math.log(R2(y_slab))

plasma.write_params("lua_params.txt", {
   {"case", "LOW_DENSITY_REGION"}, {"h/di", hd}, {"tau*Wci", 2*T}, {"field_substeps", n_sub},
   {"cells", CX .. " x " .. CY .. " x " .. CZ .. " (periodic)"}, {"particles", parts},
   {"slab", "cells 5..12 along y, n = " .. nv .. " n0"}, {"n_LC/n0", n_LC},
})

local seed = 5
local function reset()
   math.randomseed(seed); seed = seed + 1
   for i = 0, NX - 1 do for j = 0, NY - 1 do for k = 0, NZ - 1 do
      local cell = pic_grid:at(i, j, k)
      cell.B.x = B0 + amp*(2*math.random() - 1)
      cell.B.y = amp*(2*math.random() - 1)
      cell.B.z = amp*(2*math.random() - 1)
   end end end
end

-- rms of dB over the box, the largest |dB| and the y cell where it sits,
-- the densities of the field solver in the slab and outside it
local function measure()
   local rms, big, jbig = 0.0, 0.0, 0
   local s_min, s_max, o_min, o_max = math.huge, 0.0, math.huge, 0.0
   for i = 1, CX do for j = 1, CY do for k = 1, CZ do
      local cell = pic_grid:at(i, j, k)
      local d2 = (cell.B.x - B0)^2 + cell.B.y^2 + cell.B.z^2
      rms = rms + d2
      if d2 > big then big, jbig = d2, j end
      local n = cell.NP/n0
      if in_slab_cell(j) then
         if j >= 6 and j <= 11 then s_min, s_max = math.min(s_min, n), math.max(s_max, n) end
      elseif j <= 3 or j >= 14 then
         o_min, o_max = math.min(o_min, n), math.max(o_max, n)
      end
   end end end
   return math.sqrt(rms/(CX*CY*CZ)), math.sqrt(big), jbig, s_min, s_max, o_min, o_max
end

local phases = {
   { name = "Local_CFL",   gt = GridThreshold.Local_CFL },
   { name = "Min_Density", gt = GridThreshold.Min_Density },
}
local idx, step_in, done = 1, 0, false
local trace = verify.series("rms_dB", { "phase", "step", "rms_over_start", "max_dB_over_B0", "y_cell_of_max",
                                         "n_slab_min", "n_slab_max", "n_out_min", "n_out_max" })

local function begin(ph)
   pic_parameters.grid_threshold = ph.gt
   reset()
   local rms = measure()
   ph.rms0, ph.t, ph.l, ph.rms_max = rms, { 0 }, { 0.0 }, 1.0
end

reset()
callbacks.install()
begin(phases[1])

callbacks.on_end(function()
   if done then return end
   local ph = phases[idx]
   step_in = step_in + 1
   local rms, big, jbig, s_min, s_max, o_min, o_max = measure()
   local r = rms/ph.rms0
   ph.rms_max = math.max(ph.rms_max, r)
   ph.jbig, ph.s_min, ph.s_max, ph.o_min, ph.o_max = jbig, s_min, s_max, o_min, o_max
   table.insert(ph.t, step_in); table.insert(ph.l, math.log(r))
   trace.add(idx, step_in, r, big/B0, jbig, s_min, s_max, o_min, o_max)
   if step_in >= P or r > 1.0e3 then
      ph.steps = step_in
      idx, step_in = idx + 1, 0
      if idx <= #phases then
         begin(phases[idx])
      else
         done = true                                     -- idle: Local_CFL, quiet field
         pic_parameters.grid_threshold = GridThreshold.Local_CFL
         reset()
      end
   end
end)

callbacks.on_end(verify.at_last_step(function()
   verify.check_true("both phases completed", done)
   local lc, md = phases[1], phases[2]
   verify.info(string.format("dense plasma y = %.3f, slab y = %.3f (RK4 bound 2.828); Local_CFL density n_LC = %.4f n0, slab y then %.3f",
      y_dense, y_slab, n_LC, y_dense/n_LC))

   -- phase 1: Local_CFL
   verify.info(string.format("Local_CFL: field-solver density in the slab %.5f .. %.5f n0, outside %.5f .. %.5f n0, rms max/start %.4f over %d steps",
      lc.s_min, lc.s_max, lc.o_min, lc.o_max, lc.rms_max, lc.steps))
   verify.check_close("Local_CFL: slab density = n_LC (min)", lc.s_min, n_LC, 1e-4)
   verify.check_close("Local_CFL: slab density = n_LC (max)", lc.s_max, n_LC, 1e-4)
   verify.check_close("Local_CFL: dense plasma keeps n0 (min)", lc.o_min, 1.0, 1e-6)
   verify.check_close("Local_CFL: dense plasma keeps n0 (max)", lc.o_max, 1.0, 1e-6)
   local g_lc = verify.fit_slope(lc.t, lc.l)
   verify.info(string.format("Local_CFL: rms slope %.2e per step, final rms/start %.4f", g_lc, math.exp(lc.l[#lc.l])))
   verify.check_true("Local_CFL: no growth (fitted slope of ln rms <= 1e-3 per step)", g_lc <= 1.0e-3)
   verify.check("Local_CFL: transient (rms max/start - 1)", lc.rms_max - 1.0, 0.03)
   verify.check_true("Local_CFL: all 20 steps run", lc.steps == P)

   -- phase 2: Min_Density
   local g = verify.fit_slope(md.t, md.l)
   verify.info(string.format("Min_Density: slab density %.5f .. %.5f n0, growth x%.3g in %d steps, rate %.3f per step " ..
      "(uniform n_v bound %.3f), largest dB in y cell %d",
      md.s_min, md.s_max, math.exp(md.l[#md.l]), md.steps, g, rate_bound, md.jbig))
   verify.check_close("Min_Density: slab keeps n_v", md.s_min, nv, 1e-6)
   verify.check_true("Min_Density: the noise grows 1e3 times within 20 steps", md.l[#md.l] > math.log(1.0e3))
   verify.check_true("Min_Density: largest dB in the slab", in_slab_cell(md.jbig))
   verify.check_true("Min_Density: rate below the uniform-n_v RK4 bound", g > 0.0 and g <= rate_bound*1.001)

   local n_need = y_dense/(2.0*math.sqrt(2.0))
   verify.info(string.format("density the discrete w_max = 4/h^2 needs for y = 2 sqrt(2): %.3f n0; Local_CFL raises to %.3f n0 (margin %.2f)",
      n_need, n_LC, n_LC/n_need))
end))
