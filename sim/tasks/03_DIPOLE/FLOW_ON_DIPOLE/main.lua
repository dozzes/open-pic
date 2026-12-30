--[[
   DIPOLE: a super-Alfvenic magnetised flow on a magnetised planet

   A conducting body of radius R with a dipole (axis z, Earth-like
   orientation: the equatorial field is +z) stands in a cold flow U = 2 VA
   along x that carries a northward ambient field B0 = B0 z and the motional
   field E = (0, U B0/c, 0). The flow enters through x = x_min
   (loading.inflow_x) and leaves through x = x_max; ions that reach the body
   are removed (absorptive cells), and the field inside it is held (solid
   cells, E = 0 on their faces).

   The dipole stops the flow where its pressure, doubled by the compression
   at the boundary, balances the ram pressure:

      (2 B_d)^2 / 8 pi = rho U^2   ->   B_d = M_A B0 / sqrt(2),
      r_s = R (B_eq / B_d)^(1/3)   (stand-off distance of the magnetopause)

   Here B_eq is chosen so that r_s = 2 R. With a northward ambient field the
   dipole and the ambient field are parallel on the dayside equator: the
   magnetosphere is closed. A bow shock stands ahead of it (M_A = 2), the
   flow is deflected round the cavity and a wake forms behind it. With
   r_s = 8 di the magnetosphere is a mini-magnetosphere: ion gyroradii are
   comparable to it, and part of the flow reaches the body.

   The magnetosphere starts empty (no plasma within r_s + h): a flow loaded
   across the dipole field is far from equilibrium with it.

   Field: em_field.planet_dipole_imf, B = curl A from a vector potential, so
   div B of the initial field is zero to round-off; inside a core of radius
   R - 1.5 h the field is that of a uniformly magnetised sphere.

   Electrons are cold; an anomalous resistivity with a cell magnetic Reynolds
   number of 4 (plasma.cell_resistivity) damps grid-scale whistlers on the
   magnetopause; a layer two cells thick round the body has Reynolds number
   0.5 (pic_parameters.body_resistivity), since ions reaching the surface
   pile up in the strongest field of the run. GridThreshold.Local_CFL raises
   the density in the strong, nearly empty field next to the body so that the
   resistively damped whistler limit holds there.

   Parameters: h = di, 61 x 41 x 41 cells, R = 4 h at x = 0.4 L, 8 particles
   per cell (quiet lattice, d = h/2); the run lasts the time the flow takes
   to cross the box.

   Output: x, y, z planes through the planet centre 10 times per run,
   monitor.txt (max|B|/B0 outside the body, max/min NP, max|UP| vs t*Wci).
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
local E0y = U*B0/plasma.c

-- Planet in the middle of a cell.
local i_p, j_p, k_p = math.floor(0.4*NX), math.floor(NY/2), math.floor(NZ/2)
local cx, cy, cz = (i_p + 0.5)*h, (j_p + 0.5)*h, (k_p + 0.5)*h
local R    = 4.0*h
local r_s  = 2.0*R                           -- wanted stand-off distance
local B_d  = M_A*B0/math.sqrt(2.0)           -- dipole field at the stand-off
local B_eq = B_d*(r_s/R)^3                   -- equatorial surface field

local B_max = em_field.planet_dipole_imf{
   B_eq = B_eq, R = R, cx = cx, cy = cy, cz = cz,
   B_imf = DblVector(0.0, 0.0, B0), E = DblVector(0.0, E0y, 0.0),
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
plasma.set_scales(sp)

plasma.write_params("lua_params.txt", {
   {"case", "FLOW_ON_DIPOLE"}, {"h/di", h/sp.di},
   {"grid", NX .. "x" .. NY .. "x" .. NZ}, {"tau*Wci", tau*sp.Wci},
   {"steps", steps}, {"t_end*Wci", steps*tau*sp.Wci},
   {"M_A", M_A}, {"R/di", R/sp.di}, {"planet cell", i_p .. "," .. j_p .. "," .. k_p},
   {"B_eq/B0", B_eq/B0}, {"stand-off r_s/R", r_s/R},
   {"max|B|/B0 outside body", B_max/B0}, {"particles", parts},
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
