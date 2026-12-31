--[[
   TWO-SPECIES EXPANSION: a laser-plasma cloud of protons and C4+ ions
   expanding into a magnetised background

   The cloud of CLOUD_EXPANSION, but made of two ion species with the same
   initial velocity profile v = V r/R (V = 2 VA): protons (A = 1, Z = 1)
   and C4+ ions (A = 12, Z = 4), each giving half of the electron density
   n_e = 10 n0 of the cloud. The carbon carries 3/4 of the mass, so most of
   the energy, the protons are light and well magnetised:
      gyroradius at V:  protons V/Wci = 2 di,  C4+  (A/Z) V/Wci = 6 di.

   The cloud pushes the field out to the magnetic stopping radius of the
   whole cloud,
      R_B = (3 sum(N_s m_s) V^2 / B0^2)^(1/3),
   and the species separate: the protons are stopped and turned at the
   cavity edge (their momentum is small, the polarisation field of the edge
   reflects them), the carbon ions run ahead of them, and across B the
   carbon front runs out to about R_B while the protons stay inside;
   along B both keep flying. groups.txt logs the rms size of each species
   across (x, y) and along (z) B against time.

   Electrons are cold; resistivity and Local_CFL as in CLOUD_EXPANSION.

   Parameters: h = di, 42^3 nodes, R = 3 h, 27 particles per cell for each
   cloud species and 8 in the background (quiet lattices, d = h/3, h/2);
   the run lasts one gyration of the carbon ions, 6 pi/Wci.

   The default grid is coarse and quick. For pictures refine it with the
   environment variables
      OPIC_CELLS_PER_DI  cells per di (default 1; more switches on
                         field_substeps, so tau does not shrink with h^2)
      OPIC_CLOUD_PPC     cloud particles per cell and axis (default 3)

   Output: the x, y, z grid planes through the centre 10 times per run,
   monitor.txt, groups.txt (t*Wci; for protons and carbon: rms x, rms z in
   di, mean speed in VA).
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
local N = 40*cells + 2
pic_grid.step = h
pic_grid:resize(N, N, N)
em_field.uniform_field(pic_grid, 0.0, 0.0, 0.0, 0.0, 0.0, B0)

local x1, x2 = loading.domain(pic_grid)
local cx = 0.5*(x1 + x2)                      -- node N/2, equally far from all the walls
local R  = 3.0*sp.di
local V  = 2.0*sp.VA
local ne_c = 10.0*n0                          -- electron density of the cloud
local A_C, Z_C = 12.0, 4.0
local n_H = 0.5*ne_c                          -- proton density
local n_C = 0.5*ne_c/Z_C                      -- carbon ion density

pic_particle_groups:create_group("backgr", 1.0, 1.0, Diagnostics.save_grid_values)
pic_particle_groups:create_group("proton", 1.0, 1.0, Diagnostics.save_grid_values)
pic_particle_groups:create_group("carbon", Z_C, A_C, Diagnostics.save_grid_values)

local inside = loading.ball(R, cx, cx, cx)
local vr = loading.radial_velocity(V, R, cx, cx, cx)
local box = { x1 = cx - R, x2 = cx + R, y1 = cx - R, y2 = cx + R, z1 = cx - R, z2 = cx + R }
local function cloud(group, dens)
   return loading.lattice{ group = group, dens = dens, d = h/ppc, keep = inside, v = vr,
                           x1 = box.x1, x2 = box.x2, y1 = box.y1, y2 = box.y2,
                           z1 = box.z1, z2 = box.z2 }
end
local n_bg = loading.lattice{ group = "backgr", dens = n0, d = h/2,
                              keep = function(x, y, z) return not inside(x, y, z) end }
local n_pr = cloud("proton", n_H)
local n_ca = cloud("carbon", n_C)

local vol  = 4.0/3.0*math.pi*R^3
local M_H  = n_H*vol*sp.mi
local M_C  = n_C*vol*A_C*sp.mi
local R_B  = (3.0*(M_H + M_C)*V*V/(B0*B0))^(1.0/3.0)
local R_BH = (3.0*M_H*V*V/(B0*B0))^(1.0/3.0)

local tau, limits = monitor.time_step{ sp = sp, h = h, V = V, B_max = 2.0*B0 }
if cells > 1 then                             -- the substeps carry the whistlers
   tau = 0.5*math.min(limits.cfl, limits.gyro)
   pic_parameters.field_substeps = 4
end
local t_end = 2.0*math.pi*3.0/sp.Wci           -- one gyration of C4+ (A/Z = 3)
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
   {"case", "TWO_SPECIES_EXPANSION"}, {"h/di", h/sp.di}, {"grid", N .. "^3"},
   {"tau*Wci", tau*sp.Wci}, {"steps", steps}, {"t_end*Wci", steps*tau*sp.Wci},
   {"R/di", R/sp.di}, {"V/VA", V/sp.VA}, {"n_e cloud/n0", ne_c/n0},
   {"carbon A, Z", A_C .. ", " .. Z_C}, {"carbon mass fraction", M_C/(M_H + M_C)},
   {"R_B/di (whole cloud)", R_B/sp.di}, {"R_B/di (protons alone)", R_BH/sp.di},
   {"proton gyroradius at V (di)", V/sp.Wci/sp.di},
   {"carbon gyroradius at V (di)", A_C/Z_C*V/sp.Wci/sp.di},
   {"background particles", n_bg}, {"proton particles", n_pr}, {"carbon particles", n_ca},
})

callbacks.install()
local mon = monitor.install{ sp = sp, every = math.max(1, math.floor(steps/50)) }

local fg = io.open("groups.txt", "w")
fg:write("# t*Wci   proton: rms_x rms_z [di] <|v|> [VA]   carbon: rms_x rms_z [di] <|v|> [VA]\n")
local function rms(m, c)
   -- rms distance from the centre (not from the centroid) along x and z
   return math.sqrt(m.sx*m.sx + (m.x - c)^2)/sp.di, math.sqrt(m.sz*m.sz + (m.z - c)^2)/sp.di
end
callbacks.on_end(function()
   local step = pic_parameters.current_time_step
   if step % math.max(1, math.floor(steps/20)) ~= 0 and step ~= steps then return end
   local p = monitor.group_moments("proton")
   local c = monitor.group_moments("carbon")
   local px, pz = rms(p, cx)
   local qx, qz = rms(c, cx)
   fg:write(string.format("%8.3f   %7.3f %7.3f %7.4f   %7.3f %7.3f %7.4f\n", step*tau*sp.Wci,
            px, pz, math.sqrt(p.v2)/sp.VA, qx, qz, math.sqrt(c.v2)/sp.VA))
   fg:flush()
   if step == steps then
      plasma.log(string.format("rms x across B: protons %.2f di, carbon %.2f di (R_B = %.2f di); " ..
                               "peak |B|/B0 = %.3f\n", px, qx, R_B/sp.di, mon.peak.B))
   end
end)
