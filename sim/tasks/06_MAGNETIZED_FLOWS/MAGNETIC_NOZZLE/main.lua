--[[
   MAGNETIC NOZZLE: a plasma explosion next to a current loop

   The field of one circular coil (radius a, axis z, field B_c at its
   centre) is the nozzle of a pulsed (laser-fusion type) plasma thruster.
   A dense plasma ball explodes on the axis downstream of the coil plane
   (at z_c + a/2). It pushes the field out until its kinetic energy is spent
   (the magnetic stopping radius R_B is about a here); the part moving
   upstream meets the converging, stronger field near the coil and is
   turned back, and the cloud spreads out along +z, where the field opens
   (about a fifth of it still slips out upstream through the coil).
   The reaction of the deflected flow on the coil current is the thrust.
   Its efficiency is the momentum the cloud carries along the axis over the
   momentum it started with,
      eta = sum m v_z / sum m |v_0|,
   which would be 1/2 for a cloud whose upstream half is reflected
   specularly and 1 for a perfect nozzle that turns all of it to +z.

   The coil field comes from its vector potential (em_field.coil_potential,
   Jackson 5.37) through em_field.from_potential, so div B = 0 on the grid;
   it is checked against the exact on-axis field B_c (1 + z^2/a^2)^(-3/2).
   The coil is a ring of solid absorptive cells (superconducting: the field in
   it is held, plasma that hits it is lost) that contains the whole current. A tenuous background
   (n0) fills the box; electrons are cold; resistivity as in CLOUD_EXPANSION;
   Local_CFL holds the density floor in the cavity and near the wire.

   Parameters (scales from n0 and B_c): h = di, 42 x 42 x 57 nodes,
   a = 8 h, coil plane z_c = 12.5 h; cloud radius 3 h, n = 40 n0, protons,
   expanding self-similarly with the outer speed V = 0.6 VA; the run lasts
   the time the cloud edge needs to cover 60 di at V.

   The default grid is coarse and quick. For pictures refine it with the
   environment variables
      OPIC_CELLS_PER_DI  cells per di (default 1; more switches on
                         field_substeps, so tau does not shrink with h^2)
      OPIC_CLOUD_PPC     cloud particles per cell and axis (default 3)

   Output: x and z planes through the axis and the coil plane 10 times per
   run, monitor.txt, nozzle.txt (t*Wci, active cloud fraction, centroid z
   from the explosion point [di], mean v_z [VA], eta).
]]

local here = debug.getinfo(1, "S").source:match("^@(.*[/\\])") or "./"
package.path = here .. "../../../lib/?.lua;" .. package.path

local plasma    = require("plasma")
local loading   = require("loading")
local callbacks = require("callbacks")
local monitor   = require("monitor")
local em_field  = require("em_field")

local n0 = 1.0e14
local Bc = 100.0                              -- field at the coil centre
local sp = plasma.species{ dens = n0, B = Bc }

local function env(name, default) return tonumber(os.getenv(name) or default) end
local cells = env("OPIC_CELLS_PER_DI", 1)
local ppc   = env("OPIC_CLOUD_PPC", 3)

local h = sp.di/cells
local NX, NY, NZ = 40*cells + 2, 40*cells + 2, 56*cells + 1
pic_grid.step = h
pic_grid:resize(NX, NY, NZ)
em_field.uniform_field(pic_grid, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)

-- Coil: centre on node N/2 in x, y, equally far from the side walls (Bz of
-- the axis lies on z-edges through it), and half way between nodes in z.
local a   = 8.0*sp.di
local r_w = 1.0*sp.di                             -- the field is smoothed within r_w of the loop
local r_b = 2.0*sp.di                             -- minor radius of the solid ring
local ic, jc, kc = math.floor(NX/2), math.floor(NY/2), 12*cells
local cx, cy, cz = ic*h, jc*h, (kc + 0.5)*h
local Ax, Ay = em_field.coil_potential{ a = a, B_c = Bc, cx = cx, cy = cy, cz = cz, r_wire = r_w }
local B_max = em_field.from_potential{ Ax = Ax, Ay = Ay }

-- on-axis check: Bz on the z-edge (ic, jc, k + 1/2)
local axis_err = 0.0
for k = kc, NZ - 2 do
   local z = (k + 0.5)*h - cz
   local exact = Bc*(1.0 + (z/a)^2)^(-1.5)
   axis_err = math.max(axis_err, math.abs(pic_grid:at(ic, jc, k).B.z - exact)/Bc)
end

-- Coil body: solid absorptive cells whose centre is within r_b of the loop.
-- The current of the smoothed field flows on the faces up to ~1.5 h from the
-- loop. All of them must be solid: on a face outside the body Ohm's law takes
-- that current for one of the plasma electrons, and the field grows there.
local n_wire = 0
for i = 0, NX - 1 do
for j = 0, NY - 1 do
for k = 0, NZ - 1 do
   local x, y, z = (i + 0.5)*h - cx, (j + 0.5)*h - cy, (k + 0.5)*h - cz
   local rho = math.sqrt(x*x + y*y)
   if (rho - a)^2 + z*z <= r_b*r_b then
      local c = pic_grid:at(i, j, k)
      c.state = CellState.cs_absorptive
      c.solid = true
      n_wire = n_wire + 1
   end
end
end
end

-- Explosion
local R0 = 3.0*sp.di
local nc = 40.0*n0
local V  = 0.6*sp.VA
local ex, ey, ez = cx, cy, cz + 0.5*a
local inside = loading.ball(R0, ex, ey, ez)
local function near_wire(x, y, z)
   local X, Y, Z = x - cx, y - cy, z - cz
   local rho = math.sqrt(X*X + Y*Y)
   return (rho - a)^2 + Z*Z <= (r_b + 0.5*h)^2
end

pic_particle_groups:create_group("backgr", 1.0, 1.0, Diagnostics.save_grid_values)
pic_particle_groups:create_group("cloud",  1.0, 1.0, Diagnostics.save_grid_values)
local n_bg = loading.lattice{ group = "backgr", dens = n0, d = h/2,
   keep = function(x, y, z) return not inside(x, y, z) and not near_wire(x, y, z) end }
local n_cl = loading.lattice{ group = "cloud", dens = nc, d = h/ppc, keep = inside,
   v = loading.radial_velocity(V, R0, ex, ey, ez),
   x1 = ex - R0, x2 = ex + R0, y1 = ey - R0, y2 = ey + R0, z1 = ez - R0, z2 = ez + R0 }

-- Stopping radius in the field at the explosion point
local B_e = Bc*(1.0 + (0.5)^2)^(-1.5)
local M   = nc*4.0/3.0*math.pi*R0^3*sp.mi
local R_B = (3.0*M*V*V/(B_e*B_e))^(1.0/3.0)

local tau, limits = monitor.time_step{ sp = sp, h = h, V = 1.5*V, B_max = B_max }
if cells > 1 then                             -- the substeps carry the whistlers
   tau = 0.8*math.min(limits.cfl, limits.gyro)
   pic_parameters.field_substeps = 8
end
local t_end = 60.0*sp.di/V
local steps = plasma.steps(t_end/tau)

pic_parameters.tau = tau
pic_parameters.time_steps = steps
plasma.save_planes{ every = math.max(1, math.floor(steps/10)), x = ic, z = kc }
pic_parameters.push_method    = ParticlePushAlg.Boris
pic_parameters.grid_threshold = GridThreshold.Local_CFL
pic_parameters.cfl_severity   = CFLSeverity.Stop
pic_parameters.dens_cutoff    = 0.05*n0
pic_parameters.resistivity    = plasma.cell_resistivity(sp, h, 0.25)
pic_parameters.Spitzer_Te_ref = 0.0
-- A resistive layer round the wire, as round the planet in FLOW_ON_DIPOLE:
-- ions pile up there in the strongest field of the run.
pic_parameters.body_resistivity = plasma.cell_resistivity(sp, h, 2.0)
plasma.set_scales(sp)

callbacks.install()
local mon = monitor.install{ sp = sp, every = math.max(1, math.floor(steps/50)) }

local m0 = monitor.group_moments("cloud")
local N0 = m0.N
local P0 = 0.0                                -- sum of ni |v0|
do
   local gid = pic_particle_groups:get_group("cloud").id
   for i = 0, pic_particles.size - 1 do
      local p = pic_particles:at(i)
      if p.group_id == gid then
         local v = p.v
         P0 = P0 + p.ni*math.sqrt(v.x*v.x + v.y*v.y + v.z*v.z)
      end
   end
end

plasma.write_params("lua_params.txt", {
   {"case", "MAGNETIC_NOZZLE"}, {"h/di", h/sp.di},
   {"grid", NX .. "x" .. NY .. "x" .. NZ}, {"tau*Wci", tau*sp.Wci},
   {"steps", steps}, {"t_end*Wci", steps*tau*sp.Wci},
   {"coil radius a/di", a/sp.di}, {"field smoothing radius/di", r_w/sp.di},
   {"coil body radius/di", r_b/sp.di}, {"coil body cells", n_wire},
   {"max |B|/B_c", B_max/Bc}, {"on-axis field: max error / B_c", axis_err},
   {"cloud R0/di", R0/sp.di}, {"n_cloud/n0", nc/n0}, {"V/VA", V/sp.VA},
   {"explosion at (z - z_c)/a", (ez - cz)/a}, {"R_B/di at the explosion field", R_B/sp.di},
   {"background particles", n_bg}, {"cloud particles", n_cl},
   {"<|v0|>/V", P0/N0/V},
})

local fn = io.open("nozzle.txt", "w")
fn:write("# t*Wci  N/N0  (z_centroid - z_explosion)/di  <vz>/VA  eta = sum vz / sum |v0|\n")
callbacks.on_end(function()
   local step = pic_parameters.current_time_step
   if step % math.max(1, math.floor(steps/25)) ~= 0 and step ~= steps then return end
   local m = monitor.group_moments("cloud")
   local eta = m.N*m.vz/P0
   fn:write(string.format("%8.3f %7.4f %8.3f %8.4f %8.4f\n", step*tau*sp.Wci, m.N/N0,
                          (m.z - ez)/sp.di, m.vz/sp.VA, eta))
   fn:flush()
   if step == steps then
      plasma.log(string.format("nozzle: eta = %.3f, cloud left in the box %.3f, centroid moved %.2f di; " ..
                               "peak |B|/B_c = %.3f\n", eta, m.N/N0, (m.z - ez)/sp.di, mon.peak.B))
   end
end)
