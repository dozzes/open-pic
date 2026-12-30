--[[
   MOON IN THE WIND: the plasma wake of an unmagnetised absorbing body

   A body of radius R with no field of its own stands in a super-Alfvenic
   flow U = 3 VA along x. Ions that hit the dayside are absorbed (the cells
   inside are absorptive) and a void forms behind the body. The body is an
   insulator, and in vacuum nothing holds the field lines: they pass through
   the body and the void with the flow. The hybrid Ohm's law has no answer
   where there are no ions: U_i = 0 there gives an electron velocity
   U_e = -J/(n e) and no convection field, which stops the field lines and
   piles the flux up on the edges of the void. In the cells with no ions the
   electron fluid is given the velocity of the wind instead (a UE boundary
   override adds U to U_e), so the field lines are carried through at U and
   Ohm's law, with its Hall and pressure terms, stays the same everywhere.
   A conducting body would be solid cells (E = 0, as in FLOW_ON_DIPOLE). The ambient field lies in
   the x-z plane at 45 deg to the flow, B0 = B0 (cos 45, 0, sin 45), with the
   motional field E = -U x B0 / c = (0, U B0z / c, 0).

   The void is refilled along the field by a rarefaction wave: with
   isothermal electrons (Te_isothermal, beta_e = 0.5, c_s = VA/2) the
   ambipolar field -(k Te / e) grad ln n pulls the ions into the wake at
   about the sound speed, so the edges of the wake open at the angle
   ~ c_s / U to the flow (Mach cone of the refilling) and the wake closes
   at a distance ~ R U / c_s = 6 R behind the body. Across B nothing refills
   it, so the wake is elongated across the field and thin along it.

   Electrons isothermal; an anomalous resistivity with a cell magnetic
   Reynolds number of 1 (plasma.cell_resistivity) damps grid-scale whistlers
   on the edges of the wake, where the density falls by 20 times over a
   cell or two (with Reynolds number 4, as in the other flows, the field
   there grows to 2.5 B0 by t = 6/Wci); Local_CFL holds the density floor
   in the void.

   Parameters: h = di, 61 x 41 x 41 cells, R = 4 h at x = 0.3 L, 8 particles
   per cell (quiet lattice, d = h/2); the run lasts 1.2 crossings of the box.

   Output: x, y, z planes through the body centre and an x plane 6 R behind
   it, 10 times per run; monitor.txt; wake.txt: ion density behind the body
   (x - x_c in R) at the end of the run, normalised to n0, counted from the
   particles in a tube |y - y_c|, |z - z_c| <= R/2 round the axis. The grid
   density NP is not a measure of the void: there it is the density floor
   of the field solver (with this tau and resistivity ~0.5 n0 where |B| ~ B0,
   see local_Alfven_CFL), which the field solver, the Hall term and the
   ambipolar field included, sees instead of the vacuum.
]]

local here = debug.getinfo(1, "S").source:match("^@(.*[/\\])") or "./"
package.path = here .. "../../../lib/?.lua;" .. package.path

local plasma    = require("plasma")
local loading   = require("loading")
local callbacks = require("callbacks")
local monitor   = require("monitor")
local em_field  = require("em_field")

local n0 = 1.0e14
local B0 = 100.0
local sp = plasma.species{ dens = n0, B = B0 }

local h = 1.0*sp.di
local NX, NY, NZ = 61, 41, 41
pic_grid.step = h
pic_grid:resize(NX, NY, NZ)

local M_A = 3.0
local U   = M_A*sp.VA
local th  = math.rad(45.0)
local Bx, Bz = B0*math.cos(th), B0*math.sin(th)
local E0y = U*Bz/plasma.c

local Te = plasma.Te_of_beta(sp, 0.5)
local cs = plasma.isothermal_electrons(sp, Te)

local i_p, j_p, k_p = math.floor(0.3*NX), math.floor(NY/2), math.floor(NZ/2)
local cx, cy, cz = (i_p + 0.5)*h, (j_p + 0.5)*h, (k_p + 0.5)*h
local R = 4.0*h

-- An insulating body: absorptive cells.
em_field.uniform_field(pic_grid, 0.0, E0y, 0.0, Bx, 0.0, Bz)
for i = 0, NX - 1 do
for j = 0, NY - 1 do
for k = 0, NZ - 1 do
   local x, y, z = (i + 0.5)*h - cx, (j + 0.5)*h - cy, (k + 0.5)*h - cz
   if x*x + y*y + z*z < R*R then
      pic_grid:at(i, j, k).state = CellState.cs_absorptive
   end
end
end
end
-- Cells that may become empty: the body and the wake behind it.
local void_cells = {}
local wj = math.floor(R/h) + 5
for i = i_p - math.floor(R/h) - 1, NX - 3 do
for j = math.max(2, j_p - wj), math.min(NY - 3, j_p + wj) do
for k = math.max(2, k_p - wj), math.min(NZ - 3, k_p + wj) do
   table.insert(void_cells, pic_grid:at(i, j, k))
end
end
end
local function vacuum_electrons(grid)
   grid:zero_gradient("UE")
   for _, c in ipairs(void_cells) do
      local u = c.UP
      if u.x == 0.0 and u.y == 0.0 and u.z == 0.0 then
         c.UE.x = c.UE.x + U
      end
   end
end

pic_particle_groups:create_group("wind", 1.0, 1.0, Diagnostics.save_grid_values)
local x1, x2 = loading.domain(pic_grid)
local d = h/2
local body = loading.ball(R + 0.5*h, cx, cy, cz)
local parts = loading.lattice{ group = "wind", dens = n0, d = d, v = DblVector(U, 0.0, 0.0),
                               keep = function(x, y, z) return not body(x, y, z) end }
local inj = loading.inflow_x{ group = "wind", dens = n0, d = d, vx = U, x_front = x1 + 0.5*d }

local tau   = monitor.time_step{ sp = sp, h = h, V = U, Te = Te }
local t_end = 1.2*(x2 - x1)/U
local steps = plasma.steps(t_end/tau)
local i_wake = math.min(NX - 3, i_p + math.floor(6.0*R/h))

pic_parameters.tau = tau
pic_parameters.time_steps = steps
plasma.save_planes{ every = steps/10, x = i_wake, y = j_p, z = k_p }
pic_parameters.push_method    = ParticlePushAlg.Boris
pic_parameters.grid_threshold = GridThreshold.Local_CFL
pic_parameters.cfl_severity   = CFLSeverity.Stop
pic_parameters.dens_cutoff    = 0.05*n0
pic_parameters.outflow_x_high = true          -- the flow leaves through x = x_max
pic_parameters.resistivity    = plasma.cell_resistivity(sp, h, 1.0)
pic_parameters.Spitzer_Te_ref = 0.0
plasma.set_scales(sp)

plasma.write_params("lua_params.txt", {
   {"case", "MOON_IN_WIND"}, {"h/di", h/sp.di},
   {"grid", NX .. "x" .. NY .. "x" .. NZ}, {"tau*Wci", tau*sp.Wci},
   {"steps", steps}, {"t_end*Wci", steps*tau*sp.Wci},
   {"M_A", M_A}, {"Te_eV", Te/plasma.eV}, {"c_s/VA", cs/sp.VA}, {"M_s = U/c_s", U/cs},
   {"R/di", R/sp.di}, {"body cell", i_p .. "," .. j_p .. "," .. k_p},
   {"wake closure ~R U/c_s (R)", U/cs}, {"wake plane i", i_wake},
   {"particles", parts},
})

callbacks.install{ UE = vacuum_electrons }
callbacks.on_end(function() inj:step() end)
local mon = monitor.install{ sp = sp, every = math.max(1, math.floor(steps/50)) }
callbacks.on_end(function()
   if pic_parameters.current_time_step ~= steps then return end
   -- ion density in the tube round the axis, bins of h/2 along x
   local half = 0.5*R
   local db = 0.5*h
   local nb = math.floor((x2 - (cx - R))/db)
   local sum = {}
   for b = 0, nb - 1 do sum[b] = 0.0 end
   for n = 0, pic_particles.size - 1 do
      local p = pic_particles:at(n)
      if not p.inactive then
         local r = p.r
         if math.abs(r.y - cy) <= half and math.abs(r.z - cz) <= half then
            local b = math.floor((r.x - (cx - R))/db)
            if b >= 0 and b < nb then sum[b] = sum[b] + p.ni end
         end
      end
   end
   local f = io.open("wake.txt", "w")
   f:write("# (x - x_c)/R   n_i/n0 in |y-y_c|,|z-z_c| <= R/2   (particles, bins of h/2)\n")
   for b = 0, nb - 1 do
      f:write(string.format("%8.3f %10.4f\n", (cx - R + (b + 0.5)*db - cx)/R,
                            sum[b]/(db*4.0*half*half*n0)))
   end
   f:close()
   plasma.log(string.format("injected %d particles, peak |B|/B0 = %.3f, peak NP/n0 = %.3f\n",
                            inj.added, mon.peak.B, mon.peak.n))
end)
