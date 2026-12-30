--[[
   OPEN MAGNETOSPHERE: the dipole of FLOW_ON_DIPOLE in a southward field

   The set-up of FLOW_ON_DIPOLE (a conducting body of radius R with a dipole,
   axis z, equatorial field +z, in a cold flow U = 2 VA along x with the
   stand-off distance r_s = 2 R), but the ambient field is southward,
   B0 = -B0 z, and the motional field is E = (0, -U B0/c, 0).

   On the dayside equator the dipole field (+z) and the ambient field (-z)
   are now antiparallel: the magnetopause is a current sheet with a
   magnetic null on the x axis, and the field lines reconnect there (the
   resistivity of the run breaks the frozen-in condition on the cell scale,
   the Hall term speeds it up). The dipole field lines open, are carried
   over the poles by the flow and reconnect again in the tail: the
   Dungey cycle. Compared with the closed (northward) magnetosphere of
   FLOW_ON_DIPOLE, the dayside magnetopause is eroded and moves inward,
   the cusps widen and the flow reaches the body along the open field lines.

   The vacuum null of dipole plus ambient field on the dayside x axis is at
      r_0 = R (B_eq / B0)^(1/3);
   null.txt logs the position of the null on the dayside x axis (Bz = 0)
   against time.

   Electrons are cold; resistivity, the resistive layer round the body and
   Local_CFL as in FLOW_ON_DIPOLE, and a resistive layer three cells thick
   at the open faces (open_resistivity).

   Parameters: h = di, 61 x 41 x 41 cells, R = 4 h at x = 0.4 L, 8 particles
   per cell (quiet lattice, d = h/2); the run lasts the time the flow takes
   to cross the box.

   Output: x, y, z planes through the planet centre 10 times per run,
   monitor.txt (max|B|/B0 outside the body, max/min NP, max|UP| vs t*Wci),
   null.txt ((x_null - x_c)/R on the dayside x axis vs t*Wci).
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

local M_A = 2.0
local U   = M_A*sp.VA
local E0y = -U*B0/plasma.c                  -- E = -U x B / c, B = -B0 z

-- Planet in the middle of a cell.
local i_p, j_p, k_p = math.floor(0.4*NX), math.floor(NY/2), math.floor(NZ/2)
local cx, cy, cz = (i_p + 0.5)*h, (j_p + 0.5)*h, (k_p + 0.5)*h
local R    = 4.0*h
local r_s  = 2.0*R                           -- wanted stand-off distance
local B_d  = M_A*B0/math.sqrt(2.0)           -- dipole field at the stand-off
local B_eq = B_d*(r_s/R)^3                   -- equatorial surface field

local B_max = em_field.planet_dipole_imf{
   B_eq = B_eq, R = R, cx = cx, cy = cy, cz = cz,
   B_imf = DblVector(0.0, 0.0, -B0), E = DblVector(0.0, E0y, 0.0),
}

pic_particle_groups:create_group("wind", 1.0, 1.0, Diagnostics.save_grid_values)
local x1, x2 = loading.domain(pic_grid)
local d = h/2
-- The magnetosphere starts empty: a flow loaded across the strong dipole field
-- is not in equilibrium with it and drives the field next to the body unstable.
local R_load = r_s + h
local body = loading.ball(R_load, cx, cy, cz)
local parts = loading.lattice{ group = "wind", dens = n0, d = d, v = DblVector(U, 0.0, 0.0),
                               keep = function(x, y, z) return not body(x, y, z) end }
local inj = loading.inflow_x{ group = "wind", dens = n0, d = d, vx = U, x_front = x1 + 0.5*d }

-- The time step resolves the whistler in the compressed field at the
-- magnetopause (~2 B_d); in the stronger, rarefied field next to the body
-- Local_CFL raises the density used by the field solver instead.
local tau   = monitor.time_step{ sp = sp, h = h, V = U, B_max = 2.0*B_d }
local t_end = (x2 - x1)/U
local steps = plasma.steps(t_end/tau)

pic_parameters.tau = tau
pic_parameters.time_steps = steps
plasma.save_planes{ every = steps/10, x = i_p, y = j_p, z = k_p }
pic_parameters.push_method    = ParticlePushAlg.Boris
pic_parameters.grid_threshold = GridThreshold.Local_CFL
pic_parameters.cfl_severity   = CFLSeverity.Stop
pic_parameters.dens_cutoff    = 0.05*n0
pic_parameters.outflow_x_high = true          -- the flow leaves through x = x_max
pic_parameters.resistivity    = plasma.cell_resistivity(sp, h, 0.25)
pic_parameters.Spitzer_Te_ref = 0.0
-- Ions that reach the body pile up in the strongest field of the run; a
-- resistive layer two cells thick round it (cell Reynolds number 0.5, well
-- inside the explicit diffusion limit h/(6 VA tau) ~ 9) keeps that stable.
pic_parameters.body_resistivity = plasma.cell_resistivity(sp, h, 2.0)
-- The open faces copy the fields outward (zero gradient); next to them a
-- grid-scale Hall mode grows where the draped field leaves the box in thin
-- plasma (behind the body, near the lateral faces): in a run twice as long
-- the field there rose to 60 B0 and the run stopped. The same resistive
-- layer in the three cells next to every open face damps it.
pic_parameters.open_resistivity = plasma.cell_resistivity(sp, h, 2.0)
plasma.set_scales(sp)

plasma.write_params("lua_params.txt", {
   {"case", "OPEN_MAGNETOSPHERE"}, {"h/di", h/sp.di},
   {"grid", NX .. "x" .. NY .. "x" .. NZ}, {"tau*Wci", tau*sp.Wci},
   {"steps", steps}, {"t_end*Wci", steps*tau*sp.Wci},
   {"M_A", M_A}, {"R/di", R/sp.di}, {"planet cell", i_p .. "," .. j_p .. "," .. k_p},
   {"B_eq/B0", B_eq/B0}, {"stand-off r_s/R", r_s/R},
   {"max|B|/B0 outside body", B_max/B0}, {"particles", parts},
   {"vacuum null (x - x_c)/R", (B_eq/B0)^(1.0/3.0)},
})

callbacks.install()
callbacks.on_end(function() inj:step() end)
local mon = monitor.install{ sp = sp, every = math.max(1, math.floor(steps/50)) }
callbacks.on_end(function()
   if pic_parameters.current_time_step == steps then
      plasma.log(string.format("injected %d particles, peak |B|/B0 = %.3f, peak NP/n0 = %.3f\n",
                               inj.added, mon.peak.B, mon.peak.n))
   end
end)

-- Dayside null: Bz changes sign on the x axis between the stand-off point
-- and the upstream edge (Bz is on the z-edges, at x = (i + 1/2) h).
local fnull = io.open("null.txt", "w")
fnull:write("# t*Wci   (x_null - x_c)/R   (-1: no null)\n")
local function dayside_null()
   local prev = pic_grid:at(i_p, j_p, k_p).B.z
   for i = i_p - math.floor(R/h), 2, -1 do
      local bz = pic_grid:at(i, j_p, k_p).B.z
      local bz_in = pic_grid:at(i + 1, j_p, k_p).B.z
      if bz_in > 0.0 and bz <= 0.0 then
         local x = (i + 0.5)*h + h*bz/(bz - bz_in)
         return (cx - x)/R
      end
   end
   return -1.0
end
callbacks.on_end(function()
   local step = pic_parameters.current_time_step
   if step % math.max(1, math.floor(steps/50)) == 0 or step == steps then
      fnull:write(string.format("%8.3f %8.3f\n", step*tau*sp.Wci, dayside_null()))
      fnull:flush()
   end
end)
