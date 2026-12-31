--[[
   COLLIDING_BEAMS: head-on collision of two plasmoids across a magnetic field

   Two dense plasma balls (radius R = 4 h, density 5 n0) move towards each
   other along x at +-2 VA through a background plasma n0 at rest with the
   field B0 along z, i.e. across the field. A plasmoid this dense (kinetic
   to magnetic pressure ratio 4 pi n m V^2 / B0^2 = 20) is not stopped by the
   field: it polarises and drifts on in E = -V x B/c, pushes the field ahead of
   it and leaves a field-depleted channel behind. The two compressed layers
   meet at the centre after t ~ 6/Wci; the run lasts four times that, so it shows
   the compressions merging, the plasmoids interpenetrating (the ions are
   collisionless) and the field relaxing behind them.

   The two plasmoids are separate groups ("left", "right") and the background
   is a third one ("backgr"), so their densities can be saved separately.

   Parameters: h = di, 58 x 34 x 34 nodes, centres 12 h to either side of
   the middle of the box (a node, equally far from all the walls); quiet
   lattices with d = h/2 (background) and h/3 (plasmoids). Electrons are
   cold; an anomalous resistivity with a cell magnetic Reynolds number of 4
   (plasma.cell_resistivity) damps grid-scale whistlers in the compressed
   layers, and Local_CFL holds the density floor in the depleted channels.

   Output: x, y, z planes through the centre of the box 10 times per run,
   monitor.txt (max|B|/B0, max/min NP, max|UP| vs t*Wci).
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
local NX, NY, NZ = 58, 34, 34
pic_grid.step = h
pic_grid:resize(NX, NY, NZ)
em_field.uniform_field(pic_grid, 0.0, 0.0, 0.0, 0.0, 0.0, B0)

local x1, x2, y1, y2, z1, z2 = loading.domain(pic_grid)
local cx, cy, cz = 0.5*(x1 + x2), 0.5*(y1 + y2), 0.5*(z1 + z2)   -- node N/2, equally far from all the walls
local R   = 4.0*h
local sep = 12.0*h                            -- distance of each centre from the middle of the box
local xl, xr = cx - sep, cx + sep
local V   = 2.0*sp.VA
local nc  = 5.0*n0

pic_particle_groups:create_group("backgr", 1.0, 1.0, Diagnostics.save_grid_values)
pic_particle_groups:create_group("left",   1.0, 1.0, Diagnostics.save_grid_values)
pic_particle_groups:create_group("right",  1.0, 1.0, Diagnostics.save_grid_values)

local in_left  = loading.ball(R, xl, cy, cz)
local in_right = loading.ball(R, xr, cy, cz)
local n_bg = loading.lattice{ group = "backgr", dens = n0, d = h/2,
                              keep = function(x, y, z) return not (in_left(x, y, z) or in_right(x, y, z)) end }
local function plasmoid(group, x0, inside, vx)
   return loading.lattice{ group = group, dens = nc, d = h/3,
                           x1 = x0 - R, x2 = x0 + R, y1 = cy - R, y2 = cy + R, z1 = cz - R, z2 = cz + R,
                           keep = inside, v = DblVector(vx, 0.0, 0.0) }
end
local n_l = plasmoid("left",  xl, in_left,   V)
local n_r = plasmoid("right", xr, in_right, -V)

local beta_kin = 4.0*math.pi*nc*sp.mi*V*V/(B0*B0)

local tau   = monitor.time_step{ sp = sp, h = h, V = V, B_max = 2.0*B0 }
local t_end = 4.0*sep/V                       -- four times the time to reach the centre
local steps = plasma.steps(t_end/tau)

pic_parameters.tau = tau
pic_parameters.time_steps = steps
plasma.save_planes{ every = math.max(1, math.floor(steps/10)) }
pic_parameters.push_method    = ParticlePushAlg.Boris
pic_parameters.grid_threshold = GridThreshold.Local_CFL
pic_parameters.cfl_severity   = CFLSeverity.Stop
pic_parameters.dens_cutoff    = 0.05*n0
pic_parameters.resistivity    = plasma.cell_resistivity(sp, h, 0.25)
pic_parameters.Spitzer_Te_ref = 0.0
plasma.set_scales(sp)

plasma.write_params("lua_params.txt", {
   {"case", "COLLIDING_BEAMS/HEADON"}, {"h/di", h/sp.di},
   {"grid", NX .. "x" .. NY .. "x" .. NZ}, {"tau*Wci", tau*sp.Wci},
   {"steps", steps}, {"t_end*Wci", steps*tau*sp.Wci},
   {"R/di", R/sp.di}, {"V/VA", V/sp.VA}, {"n_plasmoid/n0", nc/n0},
   {"4 pi n m V^2/B0^2", beta_kin}, {"centres x/di", xl/sp.di .. ", " .. xr/sp.di},
   {"background particles", n_bg}, {"plasmoid particles", n_l .. " + " .. n_r},
})

callbacks.install()
local mon = monitor.install{ sp = sp, every = math.max(1, math.floor(steps/50)) }
callbacks.on_end(function()
   if pic_parameters.current_time_step == steps then
      plasma.log(string.format("peak |B|/B0 = %.3f, peak NP/n0 = %.3f, peak |UP|/VA = %.3f\n",
                               mon.peak.B, mon.peak.n, mon.peak.U))
   end
end)
