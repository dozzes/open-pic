--[[
   BACKGROUND FLOW: a fast plasma cloud expanding into a plasma that streams
   along the magnetic field

   The background (n0) flows along x with U = 2 VA, parallel to B0 = B0 x, so
   it carries no motional field: E = -U x B / c = 0. It enters through
   x = x_min (loading.inflow_x keeps the quiet lattice uniform) and leaves
   through x = x_max. A ball of plasma (n_c = 4.7 n0, R = 4 di), at rest in
   the box frame at its centre, expands self-similarly with V = 6 VA.

   The cloud pushes the field lines apart into a cavity stretched along B0.
   The changing Bx induces an electric field that closes on itself around the
   x axis (curl E = -dB/dt / c): the vortex field, absent from the undisturbed
   flow. With the flow across the field see CLOUD_IN_FLOW; with a background
   at rest, 01_BASELINE/CLOUD_EXPANSION.

   Electrons are cold; resistivity as in CLOUD_IN_FLOW; Local_CFL holds the
   density floor in the cavity.

   Parameters: h = di, 76^3 nodes, 8 particles per cell in the background
   (quiet lattice, d = h/2), 1000 per cell in the cloud, whose density falls
   by about three orders of magnitude; the run lasts 5.5/Wci, the time the
   cloud edge needs to reach the ends of the box along the field.

   Output: x, y, z grid planes through the cloud centre 10 times per run,
   monitor.txt (max|B|/B0, max/min NP, max|UP| against t*Wci).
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
local N = 76
pic_grid.step = h
pic_grid:resize(N, N, N)
em_field.uniform_field(pic_grid, 0.0, 0.0, 0.0, B0, 0.0, 0.0)

local x1, x2 = loading.domain(pic_grid)
local c  = 0.5*(x1 + x2)                      -- node N/2, equally far from all the walls
local R  = 4.0*h
local U  = 2.0*sp.VA                         -- background flow
local V  = 6.0*sp.VA                         -- expansion speed at r = R
local nc = 4.7*n0

pic_particle_groups:create_group("backgr", 1.0, 1.0, Diagnostics.save_grid_values)
pic_particle_groups:create_group("cloud",  1.0, 1.0, Diagnostics.save_grid_values)

local d_bg = h/2
local inside = loading.ball(R, c, c, c)
local n_bg = loading.lattice{ group = "backgr", dens = n0, d = d_bg,
                              v = DblVector(U, 0.0, 0.0),
                              keep = function(x, y, z) return not inside(x, y, z) end }
local n_cl = loading.lattice{ group = "cloud", dens = nc, d = h/10,
                              x1 = c - R, x2 = c + R, y1 = c - R, y2 = c + R,
                              z1 = c - R, z2 = c + R, keep = inside,
                              v = loading.radial_velocity(V, R, c, c, c) }
local inj = loading.inflow_x{ group = "backgr", dens = n0, d = d_bg, vx = U,
                              x_front = x1 + 0.5*d_bg }

local tau   = monitor.time_step{ sp = sp, h = h, V = U + V, B_max = 3.0*B0 }
local t_end = (x2 - c - R)/V
local steps = plasma.steps(t_end/tau)

pic_parameters.tau = tau
pic_parameters.time_steps = steps
plasma.save_planes{ every = steps/10 }        -- x, y, z planes through the centre
pic_parameters.push_method    = ParticlePushAlg.Boris
pic_parameters.grid_threshold = GridThreshold.Local_CFL
pic_parameters.cfl_severity   = CFLSeverity.Stop
pic_parameters.dens_cutoff    = 0.05*n0
pic_parameters.outflow_x_high = true          -- the flow leaves through x = x_max
pic_parameters.resistivity    = plasma.cell_resistivity(sp, h, 0.25)   -- see plasma.cell_resistivity
pic_parameters.Spitzer_Te_ref = 0.0
plasma.set_scales(sp)

plasma.write_params("lua_params.txt", {
   {"case", "CLOUD_ALONG_FLOW"}, {"h/di", h/sp.di}, {"grid", N .. "^3"},
   {"tau*Wci", tau*sp.Wci}, {"steps", steps}, {"t_end*Wci", steps*tau*sp.Wci},
   {"U/VA (flow along B0)", U/sp.VA}, {"V/VA (expansion)", V/sp.VA},
   {"R/di", R/sp.di}, {"n_cloud/n0", nc/n0},
   {"background particles", n_bg}, {"cloud particles", n_cl},
})

callbacks.install()
callbacks.on_end(function() inj:step() end)
local mon = monitor.install{ sp = sp, every = math.max(1, math.floor(steps/50)) }
callbacks.on_end(function()
   if pic_parameters.current_time_step == steps then
      plasma.log(string.format("injected %d background particles, peak |B|/B0 = %.3f, peak NP/n0 = %.3f\n",
                               inj.added, mon.peak.B, mon.peak.n))
   end
end)
