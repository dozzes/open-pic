--[[
   BACKGROUND FLOW: a plasma cloud expanding into a moving magnetised plasma

   The background (n0, B0 = B0 z) flows along x with speed U = 2 VA, carrying
   the motional field E = -U x B / c = (0, U B0/c, 0). It enters through
   x = x_min (loading.inflow_x keeps the quiet lattice uniform) and leaves
   through x = x_max. A dense cloud (n_c = 5 n0, radius R = 3 h), at rest in
   the box frame, starts at x = 0.3 L and expands self-similarly with V = 2 VA.

   The flow sees the cloud as an obstacle: it piles the field up on the
   upstream side (a magnetic barrier, with a bow wave ahead of it at
   super-Alfvenic U), drapes the field lines round the diamagnetic cavity
   and drags the cloud ions downstream, stretching the cloud into a tail.
   The same set-up with U = 0 is 01_BASELINE/CLOUD_EXPANSION.

   Electrons are cold; an anomalous resistivity with a cell magnetic
   Reynolds number of 4 (plasma.cell_resistivity) damps the grid-scale
   whistlers on the cavity edge, without it the field runs away there
   (|B| ~ 25 B0 at t ~ 7/Wci in CLOUD_EXPANSION).

   Parameters: h = di, 61 x 42 x 42 nodes, 8 particles per cell in the
   background (quiet lattice, d = h/2), 27 per cell in the cloud;
   the run lasts the time the flow takes to cross the box: the cloud is
   carried out by t ~ 24/Wci and the flow closes behind it.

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
local NX, NY, NZ = 61, 42, 42
pic_grid.step = h
pic_grid:resize(NX, NY, NZ)

local U   = 2.0*sp.VA                        -- background flow
local E0y = U*B0/plasma.c
em_field.uniform_field(pic_grid, 0.0, E0y, 0.0, 0.0, 0.0, B0)

local x1, x2, y1, y2, z1, z2 = loading.domain(pic_grid)
local i_c = math.floor(0.3*NX)
local cx, cy, cz = (i_c + 0.5)*h, 0.5*(y1 + y2), 0.5*(z1 + z2)   -- x: middle of a cell; y, z: node N/2, equally far from the side walls
local R  = 3.0*h
local V  = 2.0*sp.VA                         -- expansion speed at r = R
local nc = 5.0*n0

pic_particle_groups:create_group("backgr", 1.0, 1.0, Diagnostics.save_grid_values)
pic_particle_groups:create_group("cloud",  1.0, 1.0, Diagnostics.save_grid_values)

local d_bg = h/2
local inside = loading.ball(R, cx, cy, cz)
local n_bg = loading.lattice{ group = "backgr", dens = n0, d = d_bg,
                              v = DblVector(U, 0.0, 0.0),
                              keep = function(x, y, z) return not inside(x, y, z) end }
local n_cl = loading.lattice{ group = "cloud", dens = nc, d = h/3,
                              x1 = cx - R, x2 = cx + R, y1 = cy - R, y2 = cy + R,
                              z1 = cz - R, z2 = cz + R, keep = inside,
                              v = loading.radial_velocity(V, R, cx, cy, cz) }
local inj = loading.inflow_x{ group = "backgr", dens = n0, d = d_bg, vx = U,
                              x_front = x1 + 0.5*d_bg }

-- Magnetic stopping radius of the expansion (01_BASELINE/CLOUD_EXPANSION):
-- the cavity must stay well inside the side walls, half a width of 20 h.
local R_B = (3.0*nc*4.0/3.0*math.pi*R^3*sp.mi*V*V/(B0*B0))^(1.0/3.0)

local tau   = monitor.time_step{ sp = sp, h = h, V = U + V, B_max = 2.0*B0 }
local t_end = (x2 - x1)/U
local steps = plasma.steps(t_end/tau)

pic_parameters.tau = tau
pic_parameters.time_steps = steps
plasma.save_planes{ every = steps/10, x = i_c }
pic_parameters.push_method    = ParticlePushAlg.Boris
pic_parameters.grid_threshold = GridThreshold.Local_CFL
pic_parameters.cfl_severity   = CFLSeverity.Stop
pic_parameters.dens_cutoff    = 0.05*n0
pic_parameters.outflow_x_high = true          -- the flow leaves through x = x_max
pic_parameters.resistivity    = plasma.cell_resistivity(sp, h, 0.25)   -- see plasma.cell_resistivity
pic_parameters.Spitzer_Te_ref = 0.0
plasma.set_scales(sp)

plasma.write_params("lua_params.txt", {
   {"case", "CLOUD_IN_FLOW"}, {"h/di", h/sp.di},
   {"grid", NX .. "x" .. NY .. "x" .. NZ}, {"tau*Wci", tau*sp.Wci},
   {"steps", steps}, {"t_end*Wci", steps*tau*sp.Wci},
   {"U/VA (flow)", U/sp.VA}, {"V/VA (expansion)", V/sp.VA},
   {"R/di", R/sp.di}, {"n_cloud/n0", nc/n0}, {"cloud centre i", i_c},
   {"R_B/di (stopping)", R_B/sp.di},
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
