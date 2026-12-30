--[[
   MAGNETOSPHERE FORMATION: a magnetised wind arrives at a planetary dipole

   FLOW_ON_DIPOLE and OPEN_MAGNETOSPHERE start with the wind already
   everywhere and last one crossing of the box. Here the run starts from an
   undisturbed dipole (axis z, equatorial field +z) in a tenuous plasma at
   rest (0.1 n0) without an ambient field. The wind fills only the upstream
   edge of the box; its front carries the interplanetary field with it. The
   front reaches the dipole, compresses the dayside, a bow shock detaches and
   the night side is drawn out into a tail. The run lasts three crossings.

   The wind field is Bz = IMF*B0 behind the front:
      IMF = -1 (default)  southward: reconnection at the dayside magnetopause
                          and in the tail (the Dungey cycle);
      IMF = +1            northward: a closed magnetosphere.
   It is taken from the environment variable OPIC_IMF.

   The dipole is set by the pressure balance rho U^2 = (2 B_d)^2/(8 pi), the
   dipole field doubled by the magnetopause current: B_d = M_A B0/sqrt(2) at
   the wanted stand-off distance r_s.

   Electrons are cold; resistivity, the resistive layer at the open faces and
   Local_CFL as in OPEN_MAGNETOSPHERE. The layer round the body has alpha = 6
   instead of 2: the Hall term there goes as B/n, and once reconnection has
   brought the magnetopause close to the surface, alpha = 2 lets a grid-scale
   burst of B grow at the nose and stop the run (at 34 to 40/Wci).

   Parameters: h = di, 81 x 57 x 57 cells, M_A = 3, R = 4 h, r_s = 8 h,
   8 particles per cell (quiet lattice, d = h/2). The side faces are
   3.5 r_s from the axis: at 2.5 r_s the bow shock reaches them within a
   crossing and its sheath then fills the whole cross-section of the box.

   Output: the y plane through the planet (contains the wind and the dipole
   axis) 90 times per run, monitor.txt.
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
local NX, NY, NZ = 81, 57, 57
pic_grid.step = h
pic_grid:resize(NX, NY, NZ)

local IMF   = tonumber(os.getenv("OPIC_IMF") or "-1")
local M_A   = 3.0
local U     = M_A*sp.VA
local n_amb = 0.1*n0                         -- plasma the dipole sits in

-- Planet in the middle of a cell.
local i_p, j_p, k_p = 28, math.floor(NY/2), math.floor(NZ/2)
local cx, cy, cz = (i_p + 0.5)*h, (j_p + 0.5)*h, (k_p + 0.5)*h
local R    = 4.0*h
local r_s  = 8.0*h                           -- wanted stand-off distance
local B_d  = M_A*B0/math.sqrt(2.0)           -- dipole field at the stand-off
local B_eq = B_d*(r_s/R)^3                   -- equatorial surface field

local B_max = em_field.planet_dipole_imf{
   B_eq = B_eq, R = R, cx = cx, cy = cy, cz = cz,
}

-- The wind field behind the front: Bz(x) alone keeps div B = 0. Bz is on the
-- nodes x = i h; Ey = U Bz/c, the motional field of the wind, between them.
local x1, x2, y1, y2, z1, z2 = loading.domain(pic_grid)
local x_f = x1 + 6.0*h
local function wind_Bz(x) return IMF*B0/(1.0 + math.exp(2.0*(x - x_f)/h)) end
for i = 0, NX - 1 do
   local bz, ey = wind_Bz(i*h), U*wind_Bz((i + 0.5)*h)/plasma.c
   for j = 0, NY - 1 do
      for k = 0, NZ - 1 do
         local c = pic_grid:at(i, j, k)
         c.B.z = c.B.z + bz
         if not c.solid then c.E.y = ey end
      end
   end
end

pic_particle_groups:create_group("wind",    1.0, 1.0, Diagnostics.save_grid_values)
pic_particle_groups:create_group("ambient", 1.0, 1.0, Diagnostics.save_grid_values)
local d = h/2
local n_wind = loading.lattice{ group = "wind", dens = n0, d = d, x2 = x_f,
                                v = DblVector(U, 0.0, 0.0) }
local body = loading.ball(R + h, cx, cy, cz)
local n_rest = loading.lattice{ group = "ambient", dens = n_amb, d = d, x1 = x_f,
                                keep = function(x, y, z) return not body(x, y, z) end }
local inj = loading.inflow_x{ group = "wind", dens = n0, d = d, vx = U, x_front = x1 + 0.5*d }

-- Limited by the gyration in the compressed field 2 B_d at the magnetopause,
-- Wci tau < 0.1 (already a cautious limit for the Boris push: safety = 1).
local tau   = monitor.time_step{ sp = sp, h = h, V = U, B_max = 2.0*B_d, safety = 1.0 }
local t_end = 3.0*(x2 - x1)/U
local steps = plasma.steps(t_end/tau)

pic_parameters.tau = tau
pic_parameters.time_steps = steps
plasma.save_planes{ every = steps/90, x = false, y = j_p, z = false }
pic_parameters.push_method    = ParticlePushAlg.Boris
pic_parameters.grid_threshold = GridThreshold.Local_CFL
pic_parameters.cfl_severity   = CFLSeverity.Stop
pic_parameters.dens_cutoff    = 0.05*n0
pic_parameters.outflow_x_high = true          -- the flow leaves through x = x_max
pic_parameters.resistivity    = plasma.cell_resistivity(sp, h, 0.25)
pic_parameters.Spitzer_Te_ref = 0.0
pic_parameters.body_resistivity = plasma.cell_resistivity(sp, h, 6.0)
pic_parameters.open_resistivity = plasma.cell_resistivity(sp, h, 2.0)
plasma.set_scales(sp)

plasma.write_params("lua_params.txt", {
   {"case", "MAGNETOSPHERE_FORMATION"}, {"IMF Bz/B0", IMF}, {"h/di", h/sp.di},
   {"grid", NX .. "x" .. NY .. "x" .. NZ}, {"tau*Wci", tau*sp.Wci},
   {"steps", steps}, {"t_end*Wci", steps*tau*sp.Wci},
   {"M_A", M_A}, {"R/di", R/sp.di}, {"planet cell", i_p .. "," .. j_p .. "," .. k_p},
   {"B_eq/B0", B_eq/B0}, {"stand-off r_s/di", r_s/sp.di},
   {"max|B|/B0 outside body", B_max/B0},
   {"wind particles", n_wind}, {"ambient particles", n_rest},
})

callbacks.install()
callbacks.on_end(function() inj:step() end)
monitor.install{ sp = sp, every = math.max(1, math.floor(steps/90)) }
