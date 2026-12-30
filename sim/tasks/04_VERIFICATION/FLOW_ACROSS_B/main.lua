--[[
   VERIFICATION: uniform flow across the magnetic field (open boundaries)

   A cold uniform plasma moves along x with speed V across B0 = B0 z. The
   exact hybrid state is a uniform motional field E = -V x B / c = (0, V B0/c, 0):
   the ions feel E + v x B / c = 0 and fly straight, curl E = 0 keeps B.
   The plasma leaves the box through x = x_max (the engine retires those
   particles) and enters through x = x_min (loading.inflow_x adds lattice
   layers behind the incoming front with the same spacing), so the quiet
   lattice stays exactly uniform while every particle of the initial load is
   replaced about twelve times.

   This exercises the open-boundary bookkeeping: retirement of particles that
   leave the domain, reuse of their storage slots by injected ones, the
   inflow phase, and the uniform deposit of a moving quiet lattice.

   Checks after the last step (interior cells, 3-cell margin):
     B - B0, E - E0, UP - V, NP - n0, particle velocities;
     active particles stay within one lattice layer of the initial count;
     storage does not grow (slots are reused).

   The run is long on purpose (100/Wci). A cold plasma drifting across B must
   be as stable as one at rest, and the engine once had two defects that made
   the round-off grow to O(1) within ~1000 steps:
     - the ions took the convection field -(U x B)/c from the grid, averaged
       over other nodes than the B of their v x B/c, so a ripple of B left a
       force proportional to V (growth ~0.18 Wci at V = 4 VA at any time
       step). The push now takes both from the same nodes;
     - Faraday's law was advanced by an explicit Euler step, which amplifies
       every undamped wave by 1 + (w tau)^2 per step, w with the Doppler shift
       k V. It is an RK4 step now.
   The deviations now stay at round-off, ~4e-13.
]]

local here = debug.getinfo(1, "S").source:match("^@(.*[/\\])") or "./"
package.path = here .. "../../../lib/?.lua;" .. package.path

local plasma    = require("plasma")
local loading   = require("loading")
local callbacks = require("callbacks")
local verify    = require("verify")
local em_field  = require("em_field")

verify.start("FLOW_ACROSS_B")

local n0 = 1.0e14
local B0 = 100.0
local sp = plasma.species{ dens = n0, B = B0 }

local h = 1.0*sp.di
local NX, NY, NZ = 33, 7, 7
pic_grid.step = h
pic_grid:resize(NX, NY, NZ)

local V   = 4.0*sp.VA                        -- super-Alfvenic: E0 is large
local E0y = V*B0/plasma.c
em_field.uniform_field(pic_grid, 0.0, E0y, 0.0, 0.0, 0.0, B0)

local d = h/2
pic_particle_groups:create_group("flow", 1.0, 1.0, Diagnostics.save_grid_values)
local parts = loading.lattice{ group = "flow", dens = n0, d = d, v = DblVector(V, 0.0, 0.0) }
local x1 = loading.domain(pic_grid)
local inj = loading.inflow_x{ group = "flow", dens = n0, d = d, vx = V, x_front = x1 + 0.5*d }
local layer = inj.ny*inj.nz

local tau   = 0.05/sp.Wci                    -- V tau = 0.2 h per step
local steps = plasma.steps(2000)             -- 100/Wci, ~13 box crossings
pic_parameters.tau = tau
pic_parameters.time_steps = steps
pic_parameters.save_time_steps = steps
pic_parameters.save_grid_x_plains = false
pic_parameters.save_grid_y_plains = false
pic_parameters.save_grid_z_plains = true
pic_parameters.push_method    = ParticlePushAlg.Boris
pic_parameters.grid_threshold = GridThreshold.Min_Density
pic_parameters.dens_cutoff    = 0.05*n0
pic_parameters.outflow_x_high = true          -- the flow leaves through x = x_max
plasma.set_scales(sp)

plasma.write_params("lua_params.txt", {
   {"case", "FLOW_ACROSS_B"}, {"h/di", h/sp.di}, {"tau*Wci", tau*sp.Wci},
   {"grid", NX .. "x" .. NY .. "x" .. NZ}, {"particles", parts},
   {"V/VA", V/sp.VA}, {"V*tau/h", V*tau/h}, {"layer", layer},
})

local min_active, max_active, max_size = parts, parts, pic_particles.size

local function deviations()
   local g = pic_grid
   local i1, i2, j1, j2, k1, k2 = verify.interior(g, 3)
   return verify.max_abs(g, i1, i2, j1, j2, k1, k2, function(c)
             return math.max(math.abs(c.B.x), math.abs(c.B.y), math.abs(c.B.z - B0))
          end)/B0,
          verify.max_abs(g, i1, i2, j1, j2, k1, k2, function(c)
             return math.max(math.abs(c.E.x), math.abs(c.E.y - E0y), math.abs(c.E.z))
          end)/E0y,
          verify.max_abs(g, i1, i2, j1, j2, k1, k2, function(c)
             return math.max(math.abs(c.UP.x - V), math.abs(c.UP.y), math.abs(c.UP.z))
          end)/V,
          verify.max_abs(g, i1, i2, j1, j2, k1, k2, function(c) return c.NP - n0 end)/n0
end
local curve = verify.series("deviation", { "t_Wci", "dB_B0", "dE_E0", "dUP_V", "dNP_n0", "active_over_initial" })

callbacks.install()
callbacks.on_end(function()
   inj:step()
   local a = pic_particles:active_count()
   if a < min_active then min_active = a end
   if a > max_active then max_active = a end
   if pic_particles.size > max_size then max_size = pic_particles.size end
   local n = pic_parameters.current_time_step
   if n % 10 == 0 then
      local dB, dE, dU, dN = deviations()
      curve.add(n*tau*sp.Wci, dB, dE, dU, dN, a/parts)
   end
end)
callbacks.on_end(verify.at_last_step(function()
   local g = pic_grid
   local i1, i2, j1, j2, k1, k2 = verify.interior(g, 3)

   verify.check("max |B - B0| / B0", verify.max_abs(g, i1, i2, j1, j2, k1, k2, function(c)
      return math.max(math.abs(c.B.x), math.abs(c.B.y), math.abs(c.B.z - B0))
   end)/B0, 1e-11)

   verify.check("max |E - E0| / E0", verify.max_abs(g, i1, i2, j1, j2, k1, k2, function(c)
      return math.max(math.abs(c.E.x), math.abs(c.E.y - E0y), math.abs(c.E.z))
   end)/E0y, 1e-11)

   verify.check("max |UP - V| / V", verify.max_abs(g, i1, i2, j1, j2, k1, k2, function(c)
      return math.max(math.abs(c.UP.x - V), math.abs(c.UP.y), math.abs(c.UP.z))
   end)/V, 1e-11)

   verify.check("max |NP - n0| / n0", verify.max_abs(g, i1, i2, j1, j2, k1, k2, function(c)
      return c.NP - n0
   end)/n0, 1e-11)

   local dv = 0.0
   for p = 0, pic_particles.size - 1 do
      local part = pic_particles:at(p)
      if not part.inactive then
         local v = part.v
         dv = math.max(dv, math.abs(v.x - V), math.abs(v.y), math.abs(v.z))
      end
   end
   verify.check("max particle |v - V| / V", dv/V, 1e-11)

   verify.info(string.format("injected %d particles (%.2f initial loads), active %d..%d, storage %d",
                             inj.added, inj.added/parts, min_active, max_active, max_size))
   verify.check_true("injected at least ten loads", inj.added >= 10*parts)
   verify.check("active - initial (layers)", math.max(parts - min_active, max_active - parts)/layer, 1.0)
   verify.check("storage growth (layers)", (max_size - parts)/layer, 1.0)
end))
