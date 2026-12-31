--[[
   BASELINE: expansion of a dense plasma cloud into a magnetised background

   A ball of plasma (radius R, density n_c = 10 n0) at the centre of the box
   expands self-similarly, v = V r/R, into a cold background n0 at rest in the
   uniform field B0 = B0 z. The cloud pushes the field out and builds a
   magnetic cavity bounded by a compressed shell; across B the cavity stops
   near the magnetic stopping radius

      R_B = (3 N_c m V^2 / B0^2)^(1/3)    (cloud energy = field energy pushed out)

   while along B the cloud keeps flying. The background is swept up into the
   shell and the shell launches a fast magnetosonic wave.

   Electrons are cold; an anomalous resistivity with a cell magnetic
   Reynolds number of 4 (plasma.cell_resistivity) damps the grid-scale
   whistlers on the cavity edge, without it the field runs away there
   (|B| ~ 25 B0 at t ~ 7/Wci in CLOUD_EXPANSION).

   Parameters: h = di, 42^3 nodes, R = 5 h, V = 2 VA, 8 particles per cell
   in the background (quiet lattice, d = h/2), 27 per cell in the cloud; the
   run lasts 25/Wci: the cavity opens, stops and closes again.

   The default grid is coarse and quick. For pictures refine it with the
   environment variables
      OPIC_CELLS_PER_DI  cells per di (default 1; more switches on
                         field_substeps, so tau does not shrink with h^2)
      OPIC_CLOUD_PPC     cloud particles per cell and axis (default 3)
      OPIC_BOX           inner size of the box in di (default 40)

   Output: the x, y, z grid planes through the centre, 10 times per run
   (<group>_<axis>_<index>_grd_<step>.dat; the index is 21 by default),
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

local function env(name, default) return tonumber(os.getenv(name) or default) end
local cells = env("OPIC_CELLS_PER_DI", 1)
local ppc   = env("OPIC_CLOUD_PPC", 3)

local h = sp.di/cells
local N = math.floor(env("OPIC_BOX", 40)*cells + 0.5) + 2
pic_grid.step = h
pic_grid:resize(N, N, N)
em_field.uniform_field(pic_grid, 0.0, 0.0, 0.0, 0.0, 0.0, B0)

local x1, x2 = loading.domain(pic_grid)
local cx = 0.5*(x1 + x2)                      -- node N/2, equally far from all the walls
local R  = 5.0*sp.di
local V  = 2.0*sp.VA
local nc = 10.0*n0

pic_particle_groups:create_group("backgr", 1.0, 1.0, Diagnostics.save_grid_values)
pic_particle_groups:create_group("cloud",  1.0, 1.0, Diagnostics.save_grid_values)

local inside = loading.ball(R, cx, cx, cx)
local n_bg = loading.lattice{ group = "backgr", dens = n0, d = h/2,
                              keep = function(x, y, z) return not inside(x, y, z) end }
local n_cl = loading.lattice{ group = "cloud", dens = nc, d = h/ppc,
                              x1 = cx - R, x2 = cx + R, y1 = cx - R, y2 = cx + R,
                              z1 = cx - R, z2 = cx + R, keep = inside,
                              v = loading.radial_velocity(V, R, cx, cx, cx) }

-- Number of cloud ions and the magnetic stopping radius.
local N_ions = nc*4.0/3.0*math.pi*R^3
local R_B = (3.0*N_ions*sp.mi*V*V/(B0*B0))^(1.0/3.0)

local tau, limits = monitor.time_step{ sp = sp, h = h, V = V, B_max = 2.0*B0 }
if cells > 1 then                             -- the substeps carry the whistlers
   tau = 0.5*math.min(limits.cfl, limits.gyro)
   pic_parameters.field_substeps = 4
end
local t_end = 25.0/sp.Wci                     -- the cavity opens, stops and closes again
local steps = plasma.steps(t_end/tau)
local save  = math.max(1, math.floor(steps/10))

pic_parameters.tau = tau
pic_parameters.time_steps = steps
plasma.save_planes{ every = save }            -- x, y, z planes through the centre
pic_parameters.push_method    = ParticlePushAlg.Boris
pic_parameters.grid_threshold = GridThreshold.Local_CFL
pic_parameters.cfl_severity   = CFLSeverity.Stop
pic_parameters.dens_cutoff    = 0.05*n0
pic_parameters.resistivity    = plasma.cell_resistivity(sp, h, 0.25)   -- see plasma.cell_resistivity
pic_parameters.Spitzer_Te_ref = 0.0
plasma.set_scales(sp)

plasma.write_params("lua_params.txt", {
   {"case", "CLOUD_EXPANSION"}, {"h/di", h/sp.di}, {"grid", N .. "^3"},
   {"tau*Wci", tau*sp.Wci}, {"steps", steps}, {"t_end*Wci", steps*tau*sp.Wci},
   {"R/di", R/sp.di}, {"V/VA", V/sp.VA}, {"n_cloud/n0", nc/n0},
   {"R_B/di (stopping)", R_B/sp.di}, {"background particles", n_bg},
   {"cloud particles", n_cl},
})

callbacks.install()
monitor.install{ sp = sp, every = math.max(1, math.floor(steps/50)) }
