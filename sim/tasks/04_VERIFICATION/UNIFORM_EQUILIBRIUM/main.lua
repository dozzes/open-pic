--[[
   VERIFICATION: uniform equilibrium

   A uniform plasma at rest in a uniform magnetic field oblique to all grid
   axes, with uniform electron temperature and resistivity. This is an exact
   equilibrium of the hybrid model: curl B = 0, grad Pe = 0, U = 0, so E = 0
   and nothing may change. A quiet lattice loading makes the discrete state
   exact as well, so every deviation must stay at rounding level.

   Checks after the last step (interior cells, 2-cell margin):
     B - B0, E, ion velocity UP, density NP - n0, particle speeds, lost particles.
]]

local here = debug.getinfo(1, "S").source:match("^@(.*[/\\])") or "./"
package.path = here .. "../../../lib/?.lua;" .. package.path

local plasma    = require("plasma")
local loading   = require("loading")
local callbacks = require("callbacks")
local verify    = require("verify")
local em_field  = require("em_field")

verify.start("UNIFORM_EQUILIBRIUM")

local n0 = 1.0e14
local B0 = 100.0
local sp = plasma.species{ dens = n0, B = B0 }

local h = 1.0*sp.di
local N = 21
pic_grid.step = h
pic_grid:resize(N, N, N)

local bx, by, bz = 0.48, 0.60, 0.64      -- unit vector, oblique to all axes
em_field.uniform_field(pic_grid, 0.0, 0.0, 0.0, B0*bx, B0*by, B0*bz)

local Te = 10.0*plasma.eV                -- 10 eV electrons: uniform pressure
for i = 0, N - 1 do
for j = 0, N - 1 do
for k = 0, N - 1 do
   local cell = pic_grid:at(i, j, k)
   cell.Te  = Te
   cell.eta = 1.0e-14                    -- uniform resistivity (s); J = 0
end
end
end

pic_particle_groups:create_group("backgr", 1.0, 1.0, Diagnostics.save_grid_values)
local parts = loading.lattice{ group = "backgr", dens = n0, d = h/2 }

local tau = 0.05/sp.Wci
pic_parameters.tau = tau
pic_parameters.time_steps = 200
pic_parameters.save_time_steps = 200
pic_parameters.save_grid_x_plains = true
pic_parameters.save_grid_y_plains = false
pic_parameters.save_grid_z_plains = false
pic_parameters.push_method    = ParticlePushAlg.Boris
pic_parameters.grid_threshold = GridThreshold.Local_CFL
pic_parameters.cfl_severity   = CFLSeverity.Stop
pic_parameters.dens_cutoff    = 0.05*n0
plasma.set_scales(sp)

plasma.write_params("lua_params.txt", {
   {"case", "UNIFORM_EQUILIBRIUM"}, {"h/di", h/sp.di}, {"tau*Wci", tau*sp.Wci},
   {"grid", N}, {"particles", parts}, {"Te_eV", Te/plasma.eV},
})

local curve = verify.series("deviation", { "t_Wci", "dB_B0", "dE_E", "dUP_VA", "dNP_n0" })
callbacks.install()
callbacks.on_end(function()
   local n = pic_parameters.current_time_step
   if n % 10 ~= 0 then return end
   local g = pic_grid
   local i1, i2, j1, j2, k1, k2 = verify.interior(g, 2)
   local E_scale = sp.VA*B0/plasma.c
   curve.add(n*tau*sp.Wci,
      verify.max_abs(g, i1, i2, j1, j2, k1, k2, function(c)
         return math.max(math.abs(c.B.x - B0*bx), math.abs(c.B.y - B0*by), math.abs(c.B.z - B0*bz))
      end)/B0,
      verify.max_abs(g, i1, i2, j1, j2, k1, k2, function(c) return c.E:abs() end)/E_scale,
      verify.max_abs(g, i1, i2, j1, j2, k1, k2, function(c) return c.UP:abs() end)/sp.VA,
      verify.max_abs(g, i1, i2, j1, j2, k1, k2, function(c) return c.NP - n0 end)/n0)
end)
callbacks.on_end(verify.at_last_step(function()
   local g = pic_grid
   local i1, i2, j1, j2, k1, k2 = verify.interior(g, 2)
   local E_scale = sp.VA*B0/plasma.c

   verify.check("max |B - B0| / B0", verify.max_abs(g, i1, i2, j1, j2, k1, k2, function(c)
      return math.max(math.abs(c.B.x - B0*bx), math.abs(c.B.y - B0*by), math.abs(c.B.z - B0*bz))
   end)/B0, 1e-10)

   verify.check("max |E| / (V_A B0 / c)", verify.max_abs(g, i1, i2, j1, j2, k1, k2, function(c)
      return c.E:abs()
   end)/E_scale, 1e-8)

   verify.check("max |UP| / V_A", verify.max_abs(g, i1, i2, j1, j2, k1, k2, function(c)
      return c.UP:abs()
   end)/sp.VA, 1e-8)

   verify.check("max |NP - n0| / n0", verify.max_abs(g, i1, i2, j1, j2, k1, k2, function(c)
      return c.NP - n0
   end)/n0, 1e-10)

   local v_max = 0.0
   for p = 0, pic_particles.size - 1 do
      local v = pic_particles:at(p).v:abs()
      if v > v_max then v_max = v end
   end
   verify.check("max particle |v| / V_A", v_max/sp.VA, 1e-8)
   verify.check("lost particles", parts - pic_particles:active_count(), 0)
end))
