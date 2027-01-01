--[[
   VERIFICATION: a magnetised body in a super-Alfvenic flow

   The set-up of the dipole and magnetosphere cases at a smaller size: a
   conducting body (radius R = 3.1 di, dipole along z) in a cold flow U = 2 VA
   along x with a northward field B0 = B0 z and E = (0, U B0/c, 0). The flow
   enters through x = x_min (loading.inflow_x) and leaves through x = x_max
   (outflow_x_high); ions that reach the body are removed, and the field inside
   it is held (solid cells). The pressure balance
      (2 B_d)^2 / 8 pi = rho U^2   ->   B_d = M_A B0 / sqrt(2)
   gives the nominal stand-off distance r_s = R (B_eq/B_d)^(1/3) = 2 R.

   Exact checks of the parts that only these cases use:
     initial field = dipole + B0 away from the body, second order in h / r
     div B = 0 to rounding at the start and during the run, solid cells included
     B on the edges inside the body never changes, E = 0 on its faces
     no ion inside the body
     the injector adds n0 U A t ions, within one layer
     north-south symmetry (n, Bz even, Bx, By odd in z) up to grown rounding

   Checks of the flow (means over the last third of the run):
     undisturbed flow behind the entrance (density, velocity, field)
     the flow is compressed ahead of the magnetopause, more than the sum of the
     dipole field and B0 would give without a flow (that sum alone reaches
     2 B_d at 0.92 r_s, so the distance alone would prove little)
     total momentum flux n m Ux^2 + Bz^2/8 pi along the line to the sub-solar
     point stays that of the flow up to the magnetopause
     distance at which Bz reaches 2 B_d is about r_s. Ions turn in the field
     over a length comparable to r_s = 6.2 di, so only the order is predicted
     no field runaway: max |B| outside the body stays near its initial value

   Parameters: h = di, 37 x 31 x 31 nodes, body centre in the middle of a cell,
   8 particles per cell; the run lasts the time the flow takes to cross the box.
   Resistivities as in FLOW_ON_DIPOLE.
]]

local here = debug.getinfo(1, "S").source:match("^@(.*[/\\])") or "./"
package.path = here .. "../../../lib/?.lua;" .. package.path

local plasma    = require("plasma")
local loading   = require("loading")
local callbacks = require("callbacks")
local monitor   = require("monitor")
local em_field  = require("em_field")
local verify    = require("verify")

verify.start("DIPOLE_IN_FLOW")

local n0 = 1.0e14
local B0 = 100.0
local sp = plasma.species{ dens = n0, B = B0 }

local h = 1.0*sp.di
local NX, NY, NZ = 37, 31, 31
pic_grid.step = h
pic_grid:resize(NX, NY, NZ)

local M_A = 2.0
local U   = M_A*sp.VA
local E0y = U*B0/plasma.c

local i_p, j_p, k_p = 20, 15, 15              -- the body is centred in this cell
local cx, cy, cz = (i_p + 0.5)*h, (j_p + 0.5)*h, (k_p + 0.5)*h
local R    = 3.1*h                            -- no cell centre at r = R, where rounding would decide
local r_s  = 2.0*R
local B_d  = M_A*B0/math.sqrt(2.0)
local B_eq = B_d*(r_s/R)^3

local B_max = em_field.planet_dipole_imf{
   B_eq = B_eq, R = R, cx = cx, cy = cy, cz = cz,
   B_imf = DblVector(0.0, 0.0, B0), E = DblVector(0.0, E0y, 0.0),
}

pic_particle_groups:create_group("wind", 1.0, 1.0, Diagnostics.save_grid_values)
local x1, x2, y1, y2, z1, z2 = loading.domain(pic_grid)
local d = h/2
local empty = loading.ball(r_s + h, cx, cy, cz)
local parts = loading.lattice{ group = "wind", dens = n0, d = d, v = DblVector(U, 0.0, 0.0),
                               keep = function(x, y, z) return not empty(x, y, z) end }
local inj = loading.inflow_x{ group = "wind", dens = n0, d = d, vx = U, x_front = x1 + 0.5*d }

local tau   = monitor.time_step{ sp = sp, h = h, V = U, B_max = 2.0*B_d }
local steps = plasma.steps((x2 - x1)/(U*tau))

pic_parameters.tau = tau
pic_parameters.time_steps = steps
pic_parameters.save_time_steps = steps
pic_parameters.save_grid_x_plains = false
pic_parameters.save_grid_y_plains = false
pic_parameters.save_grid_z_plains = false
pic_parameters.push_method      = ParticlePushAlg.Boris
pic_parameters.grid_threshold   = GridThreshold.Local_CFL
pic_parameters.cfl_severity     = CFLSeverity.Stop
pic_parameters.dens_cutoff      = 0.05*n0
pic_parameters.outflow_x_high   = true
pic_parameters.resistivity      = plasma.cell_resistivity(sp, h, 0.25)
pic_parameters.Spitzer_Te_ref   = 0.0
pic_parameters.body_resistivity = plasma.cell_resistivity(sp, h, 2.0)
plasma.set_scales(sp)

plasma.write_params("lua_params.txt", {
   {"case", "DIPOLE_IN_FLOW"}, {"h/di", h/sp.di},
   {"grid", NX .. "x" .. NY .. "x" .. NZ}, {"tau*Wci", tau*sp.Wci},
   {"steps", steps}, {"t_end*Wci", steps*tau*sp.Wci}, {"M_A", M_A},
   {"R/di", R/sp.di}, {"body cell", i_p .. "," .. j_p .. "," .. k_p},
   {"B_eq/B0", B_eq/B0}, {"stand-off r_s/R", r_s/R},
   {"max|B|/B0 outside body", B_max/B0}, {"particles", parts},
})

-- Initial field against the exact dipole -------------------------------------

-- Dipole with the equatorial field +B_eq at r = R, relative to the centre
local function dipole(x, y, z)
   local r2 = x*x + y*y + z*z
   local m  = -B_eq*R^3/r2^2.5
   return 3.0*m*x*z, 3.0*m*y*z, m*(3.0*z*z - r2)
end

-- Largest error, in units of the dipole field at the same point, times (r/h)^2
local function initial_error()
   local worst = 0.0
   local function compare(x, y, z, got, comp)
      local r2 = x*x + y*y + z*z
      if r2 < (2.0*R)^2 then return end
      local b = { dipole(x, y, z) }
      local size = math.sqrt(b[1]^2 + b[2]^2 + b[3]^2)
      worst = math.max(worst, math.abs(got - b[comp])/size*r2/(h*h))
   end
   for i = 1, NX - 2 do
   for j = 1, NY - 2 do
   for k = 1, NZ - 2 do
      local B = pic_grid:at(i, j, k).B
      local x, y, z = i*h - cx, j*h - cy, k*h - cz
      compare(x + 0.5*h, y, z, B.x, 1)
      compare(x, y + 0.5*h, z, B.y, 2)
      compare(x, y, z + 0.5*h, B.z - B0, 3)
   end
   end
   end
   return worst
end
local err0 = initial_error()

-- The body --------------------------------------------------------------------

local function solid(i, j, k) return pic_grid:at(i, j, k).solid end

local n_solid, n_ball = 0, 0
local held = {}                               -- B on the edges between four solid cells
for i = 1, NX - 2 do
for j = 1, NY - 2 do
for k = 1, NZ - 2 do
   if solid(i, j, k) then n_solid = n_solid + 1 end
   if (i - i_p)^2 + (j - j_p)^2 + (k - k_p)^2 < (R/h)^2 then n_ball = n_ball + 1 end
   local c, x, y, z = solid(i, j, k), solid(i - 1, j, k), solid(i, j - 1, k), solid(i, j, k - 1)
   local B = pic_grid:at(i, j, k).B
   if c and y and z and solid(i, j - 1, k - 1) then table.insert(held, { i, j, k, "x", B.x }) end
   if c and x and z and solid(i - 1, j, k - 1) then table.insert(held, { i, j, k, "y", B.y }) end
   if c and x and y and solid(i - 1, j - 1, k) then table.insert(held, { i, j, k, "z", B.z }) end
end
end
end

local function max_div()
   local i1, i2, j1, j2, k1, k2 = verify.interior(pic_grid, 3)
   return verify.max_abs(pic_grid, i1, i2, j1, j2, k1, k2,
                         function(_, i, j, k) return verify.div_B(pic_grid, i, j, k) end)/B0
end
local div0 = max_div()
local div_max = div0

-- Means over the last third of the run ----------------------------------------

local n_mean, inlet = 0, { n = 0.0, u = 0.0, b = 0.0 }
local line = {}                               -- towards the sub-solar point
for i = 1, i_p do line[i] = { n = 0.0, u = 0.0, b = 0.0 } end

local function accumulate()
   n_mean = n_mean + 1
   for i = 1, i_p do
      local c, q = pic_grid:at(i, j_p, k_p), line[i]
      q.n = q.n + c.NP/n0                     -- at x = (i + 1/2) h
      q.u = q.u + c.UP.x/sp.VA                -- at x = i h, as Bz
      q.b = q.b + 0.5*(c.B.z + pic_grid:at(i, j_p + 1, k_p).B.z)/B0
   end
   local n, u, b, m = 0.0, 0.0, 0.0, 0
   for i = 2, 3 do
   for j = 3, NY - 4 do
   for k = 3, NZ - 4 do
      local c = pic_grid:at(i, j, k)
      n, u, b, m = n + c.NP, u + c.UP.x, b + c.B.z, m + 1
   end
   end
   end
   inlet.n, inlet.u, inlet.b = inlet.n + n/(m*n0), inlet.u + u/(m*U), inlet.b + b/(m*B0)
end

callbacks.install()
callbacks.on_end(function() inj:step() end)
local mon = monitor.install{ sp = sp, every = math.max(1, math.floor(steps/20)) }
callbacks.on_end(function()
   local step = pic_parameters.current_time_step
   if step % math.max(1, math.floor(steps/10)) == 0 then
      local v = max_div()
      if v ~= v or v > div_max then div_max = v end
   end
   if 3*step >= 2*steps and step % 5 == 0 then accumulate() end
end)

callbacks.on_end(verify.at_last_step(function()
   -- start
   verify.check("initial field: max error / dipole field * (r/h)^2", err0, 2.0)
   verify.check("initial max |div B| h / B0", div0, 1e-12)
   verify.check("solid cells - cells with the centre in the body", n_solid - n_ball, 0)

   -- the body and the field
   verify.check("max |div B| h / B0 over the run", div_max, 1e-10)
   local dB = 0.0
   for _, q in ipairs(held) do
      dB = math.max(dB, math.abs(pic_grid:at(q[1], q[2], q[3]).B[q[4]] - q[5])/B0)
   end
   verify.info(#held .. " values of B are held inside the body of " .. n_solid .. " cells")
   verify.check_true("the body holds a field", #held > 0)
   verify.check("held B: max |B - B(t=0)| / B0", dB, 0)
   local Es = 0.0
   for i = i_p - 4, i_p + 5 do
   for j = j_p - 4, j_p + 5 do
   for k = k_p - 4, k_p + 5 do
      local E, c = pic_grid:at(i, j, k).E, solid(i, j, k)
      if c or solid(i - 1, j, k) then Es = math.max(Es, math.abs(E.x)/E0y) end
      if c or solid(i, j - 1, k) then Es = math.max(Es, math.abs(E.y)/E0y) end
      if c or solid(i, j, k - 1) then Es = math.max(Es, math.abs(E.z)/E0y) end
   end
   end
   end
   verify.check("max |E| / E0 on the faces of the body", Es, 0)
   verify.check("peak / initial max |B| outside the body", mon.peak.B*B0/B_max, 1.5)

   -- particles
   local stray = 0
   for q = 0, pic_particles.size - 1 do
      local p = pic_particles:at(q)
      if not p.inactive then
         local r = p.r
         if solid(math.floor(r.x/h), math.floor(r.y/h), math.floor(r.z/h)) then stray = stray + 1 end
      end
   end
   verify.check("ions inside the body", stray, 0)
   local layer = (y2 - y1)*(z2 - z1)/(d*d)
   verify.check("injected layers - U t / d", inj.added/layer - U*steps*tau/d, 1.0)

   -- symmetry north - south
   local asym = 0.0
   for i = 1, NX - 2 do
   for j = 1, NY - 2 do
   for k = 1, NZ - 2 do
      local a, c = pic_grid:at(i, j, k), pic_grid:at(i, j, NZ - 1 - k)
      local e = pic_grid:at(i, j, NZ - k)
      local v = math.max(math.abs(a.NP - c.NP)/n0, math.abs(a.B.z - c.B.z)/B0,
                         math.abs(a.B.x + e.B.x)/B0, math.abs(a.B.y + e.B.y)/B0)
      if v ~= v then v = math.huge end
      asym = math.max(asym, v)
   end
   end
   end
   verify.check("north - south difference / (n0, B0) at the end", asym, 1e-3)

   -- flow
   for _, q in ipairs(line) do q.n, q.u, q.b = q.n/n_mean, q.u/n_mean, q.b/n_mean end
   verify.check_close("entrance: density / n0", inlet.n/n_mean, 1.0, 0.05)
   verify.check_close("entrance: velocity / U", inlet.u/n_mean, 1.0, 0.05)
   verify.check_close("entrance: Bz / B0", inlet.b/n_mean, 1.0, 0.10)

   local function no_flow(i)                  -- B0 + dipole on the line, node i
      local _, _, b = dipole(i*h - cx, 0.0, 0.0)
      return 1.0 + b/B0
   end
   local curve = verify.series("subsolar", { "distance_rs", "n", "Ux_VA", "Bz", "Bz_no_flow", "momentum_flux" })
   local flux0 = M_A*M_A + 0.5                -- in rho0 VA^2
   local target = 2.0*B_d/B0
   local stop, flux_dev = nil, 0.0            -- first node with Bz >= 2 B_d
   for i = 2, i_p - 3 do
      local q = line[i]
      local flux = 0.5*(line[i - 1].n + q.n)*q.u^2 + 0.5*q.b^2
      curve.add((cx - i*h)/r_s, 0.5*(line[i - 1].n + q.n), q.u, q.b, no_flow(i), flux)
      if stop == nil and q.b >= target then stop = i end
      if stop == nil then flux_dev = math.max(flux_dev, math.abs(flux/flux0 - 1.0)) end
   end
   verify.check_true("Bz reaches 2 B_d ahead of the body", stop ~= nil)
   if stop ~= nil then
      local a, b = line[stop - 1].b, line[stop].b
      local x = (stop - (b - target)/(b - a))*h
      verify.check_close("distance of Bz = 2 B_d / r_s", (cx - x)/r_s, 1.0, 0.4)
   end
   verify.check("momentum flux up to there: max |flux / flow - 1|", flux_dev, 0.2)

   -- the cell whose middle is 8 di = 1.29 r_s ahead of the centre
   local i = i_p - 8
   local gain = (line[i].b + line[i + 1].b)/(no_flow(i) + no_flow(i + 1))
   verify.info(string.format("8 di ahead of the centre: n = %.3f n0, Bz = %.3f B0, %.3f of the field without a flow",
                             line[i].n, 0.5*(line[i].b + line[i + 1].b), gain))
   verify.check_true("density 8 di ahead of the centre > 1.5 n0", line[i].n > 1.5)
   verify.check_true("field there > 1.25 of that without a flow", gain > 1.25)
end))
