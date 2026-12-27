--[[
   VERIFICATION: resistive decay of a force-free field in a plasma at rest

   A periodic box of cold ions at rest holds the force-free (Beltrami) field
      B = b (0, sin kx, cos kx),   J = (c/4 pi) curl B = (c k/4 pi) B.
   |B| is uniform and J is parallel to B, so J x B = 0; the electrons carry
   the current along B and the ideal electric field is zero. The only
   field is the resistive one, E = eta J. Exact solution at any amplitude:
      B(t) = B(0) exp(-gamma t),   gamma = eta c^2 k^2/(4 pi) = D k^2,
   and the ions stay at rest: eta J is the friction between the electrons
   and the ions, a force internal to the plasma, so the ions are pushed by
   E - eta J (here zero).

   If the push took the whole E, the ions would reach
      v = (e/mi) int eta J dt = VA (1 - exp(-gamma t))/(k di)
   along B, 0.88 VA at the end of this run: the test separates the two cases
   by many orders of magnitude.

   On the staggered grid By and Bz both sit at x = i h, Ey and Ez half a
   cell further, so the discrete field is force-free as well and decays
   exactly with k -> (2/h) sin(kh/2).

   Checks after 10/Wci: the amplitude against the discrete decay law, the
   particle speeds against the friction speed above, uniform |B| and
   density, no lost particles. Runtime ~1 s.
]]

local here = debug.getinfo(1, "S").source:match("^@(.*[/\\])") or "./"
package.path = here .. "../../../lib/?.lua;" .. package.path

local plasma    = require("plasma")
local loading   = require("loading")
local callbacks = require("callbacks")
local verify    = require("verify")

verify.start("RESISTIVE_DECAY")

local n0 = 1.0e14
local B0 = 100.0
local sp = plasma.species{ dens = n0, B = B0 }

local h = sp.di
local cells = 32
local NX, NY, NZ = cells + 2, 6, 6
pic_grid.step = h
pic_grid:resize(NX, NY, NZ)
pic_parameters.periodic_x = true
pic_parameters.periodic_y = true
pic_parameters.periodic_z = true

local k = 2.0*math.pi/(cells*h)
for i = 0, NX - 1 do
   for j = 0, NY - 1 do
      for m = 0, NZ - 1 do
         local cell = pic_grid:at(i, j, m)
         cell.B.x, cell.B.y, cell.B.z = 0.0, B0*math.sin(k*i*h), B0*math.cos(k*i*h)
         cell.E.x, cell.E.y, cell.E.z = 0.0, 0.0, 0.0
      end
   end
end

pic_particle_groups:create_group("ions", 1.0, 1.0, Diagnostics.save_grid_values)
local parts = loading.lattice{ group = "ions", dens = n0, d = h/2 }

local ALPHA = 0.5                                -- D = alpha VA h
local tau   = 0.05/sp.Wci
local steps = plasma.steps(200)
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
pic_parameters.resistivity    = plasma.cell_resistivity(sp, h, ALPHA)
pic_parameters.Spitzer_Te_ref = 0.0
plasma.set_scales(sp)

local kd    = 2.0/h*math.sin(0.5*k*h)            -- the discrete wavenumber
local gamma = ALPHA*sp.VA*h*kd*kd

plasma.write_params("lua_params.txt", {
   {"case", "RESISTIVE_DECAY"}, {"h/di", h/sp.di}, {"tau*Wci", tau*sp.Wci},
   {"grid", NX .. "x" .. NY .. "x" .. NZ}, {"steps", steps}, {"particles", parts},
   {"k*di", k*sp.di}, {"alpha", ALPHA}, {"gamma/Wci", gamma/sp.Wci},
})

-- amplitude of the helical mode and the largest deviation of |B| from it
local function amplitude()
   local s = 0.0
   for i = 1, NX - 2 do
      local B = pic_grid:at(i, 2, 2).B
      s = s + B.y*math.sin(k*i*h) + B.z*math.cos(k*i*h)
   end
   return s/cells/B0
end
local function max_speed()
   local v2 = 0.0
   for q = 0, pic_particles.size - 1 do
      local p = pic_particles:at(q)
      if not p.inactive then v2 = math.max(v2, p.v.x^2 + p.v.y^2 + p.v.z^2) end
   end
   return math.sqrt(v2)/sp.VA
end

local curve = verify.series("decay", { "t_Wci", "b_B0", "b_theory", "v_max_VA", "v_friction_VA" })
local function friction_speed(t)                 -- the ions pushed by eta J
   return (1.0 - math.exp(-gamma*t))*k/(kd*kd*sp.di)
end

callbacks.install()
callbacks.on_end(function()
   local n = pic_parameters.current_time_step
   if n % 10 == 0 then
      local t = n*tau
      curve.add(t*sp.Wci, amplitude(), math.exp(-gamma*t), max_speed(), friction_speed(t))
   end
end)
callbacks.on_end(verify.at_last_step(function()
   local t = steps*tau
   local b = amplitude()
   verify.info(string.format("eta J would accelerate the ions to %.3f VA by t*Wci = %g", friction_speed(t), t*sp.Wci))
   verify.check_close("amplitude b/B0 vs exp(-gamma t)", b, math.exp(-gamma*t), 1e-3)
   verify.check("max ion speed / speed under eta J", max_speed()/friction_speed(t), 1e-3)
   local i1, i2, j1, j2, k1, k2 = verify.interior(pic_grid, 1)
   verify.check("uniform |B|: max ||B|/b - 1|", verify.max_abs(pic_grid, i1, i2, j1, j2, k1, k2, function(c)
      return math.sqrt(c.B.x^2 + c.B.y^2 + c.B.z^2)/(b*B0) - 1.0
   end), 1e-3)
   verify.check("max |NP - n0| / n0", verify.max_abs(pic_grid, i1, i2, j1, j2, k1, k2, function(c)
      return c.NP/n0 - 1.0
   end), 1e-3)
   verify.check("lost particles", parts - pic_particles:active_count(), 0)
end))
