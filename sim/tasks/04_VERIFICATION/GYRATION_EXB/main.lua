--[[
   VERIFICATION: gyration and E x B drift of test ions

   Two test ions (a proton and an alpha particle, q/m = 1 and 1/2) move in a
   uniform magnetic field B0 along z and a uniform electric field E0 along y,
   imposed in on_set_boundary_EF after the field solver. Their density is far
   below dens_cutoff, so the plasma itself makes no fields (Min_Density
   threshold: NP = dens_cutoff, Ohm's law is switched off).

   For the Boris pusher the velocity relative to the drift vd = c E x B / B^2,
   w = v - vd, turns per step by exactly theta = 2*atan(Wc*tau/2) and keeps its
   length; the parallel velocity stays constant. So after K steps the
   displacement is known exactly: tau*(K*vd + sum_k R^k w0), R the rotation.

   Checks (rounding level), both species: rotation angle per step, |w| and
   v_par conservation, mean velocity and final position vs the exact sums.
]]

local here = debug.getinfo(1, "S").source:match("^@(.*[/\\])") or "./"
package.path = here .. "../../../lib/?.lua;" .. package.path

local plasma    = require("plasma")
local callbacks = require("callbacks")
local verify    = require("verify")
local em_field  = require("em_field")

verify.start("GYRATION_EXB")

local n0 = 1.0e14              -- reference density (only for the scales)
local B0 = 100.0
local sp = plasma.species{ dens = n0, B = B0 }
local c  = plasma.c

local h = sp.di
local N = 21
pic_grid.step = h
pic_grid:resize(N, N, N)

local vd = 0.1*sp.VA           -- drift speed along x: E0 = vd*B0/c along y
local E0 = vd*B0/c
em_field.uniform_field(pic_grid, 0.0, E0, 0.0, 0.0, 0.0, B0)

local tau = 0.1/sp.Wci
local steps = 400              -- ~6.4 proton and ~3.2 alpha gyro periods
pic_parameters.tau = tau
pic_parameters.time_steps = steps
pic_parameters.save_time_steps = steps
pic_parameters.save_grid_x_plains = false
pic_parameters.save_grid_y_plains = false
pic_parameters.save_grid_z_plains = true
pic_parameters.push_method    = ParticlePushAlg.Boris
pic_parameters.grid_threshold = GridThreshold.Min_Density
pic_parameters.cfl_severity   = CFLSeverity.Stop
pic_parameters.dens_cutoff    = 1.0e-3*n0
plasma.set_scales(sp)

-- test ions: Larmor radius 1.5 h (proton), 3 h (alpha), drift 0.64 h per period
local species = {
   { name = "proton", charge = 1.0, mass = 1.0 },
   { name = "alpha",  charge = 2.0, mass = 4.0 },
}
local w0    = 1.5*h*sp.Wci     -- perpendicular speed in the drift frame
local v_par = 0.2*sp.VA
local ni    = 1.0              -- one ion: density ~1e-1 cm^-3 << dens_cutoff
local cx = 0.5*pic_grid:length_x() - 3.0*h
local cy, cz = 0.5*pic_grid:length_y(), 0.5*pic_grid:length_z()

for p, s in ipairs(species) do
   pic_particle_groups:create_group(s.name, s.charge, s.mass, Diagnostics.save_all)
   s.idx = p - 1
   s.Wc  = s.charge/s.mass*sp.Wci
   s.rho = w0/s.Wc
   -- w along +y at x = cx - rho: the gyro centre is (cx, cy)
   s.r0 = { cx - s.rho, cy, cz }
   pic_particles:add(s.name, DblVector(s.r0[1], s.r0[2], s.r0[3]),
                     DblVector(vd, w0, v_par), ni)
   s.angle_err, s.w_err, s.vpar_err = 0.0, 0.0, 0.0
   s.sum_vx, s.sum_vy, s.n = 0.0, 0.0, 0
end

plasma.write_params("lua_params.txt", {
   {"case", "GYRATION_EXB"}, {"tau*Wci", tau*sp.Wci}, {"vd/VA", vd/sp.VA},
   {"steps", steps},
})

-- E is imposed after Ohm's law on every step; B stays uniform (curl E = 0).
callbacks.install{
   EF = function(grid)
      for i = 0, N - 1 do
      for j = 0, N - 1 do
      for k = 0, N - 1 do
         local E = grid:at(i, j, k).E
         E.x, E.y, E.z = 0.0, E0, 0.0
      end
      end
      end
   end,
}

local function wrap(a)
   while a >  math.pi do a = a - 2*math.pi end
   while a < -math.pi do a = a + 2*math.pi end
   return a
end

-- Exact sum over k = 1..K of R^k w0 for w0 = i*w0 (complex wx + i wy), R = exp(-i theta)
local function exact_sum(theta, K)
   -- i*w0 * e^{-i theta} * (1 - e^{-i K theta}) / (1 - e^{-i theta})
   local function mul(a, b) return { a[1]*b[1] - a[2]*b[2], a[1]*b[2] + a[2]*b[1] } end
   local function div(a, b)
      local d = b[1]*b[1] + b[2]*b[2]
      return { (a[1]*b[1] + a[2]*b[2])/d, (a[2]*b[1] - a[1]*b[2])/d }
   end
   local e1 = { math.cos(theta), -math.sin(theta) }
   local eK = { math.cos(K*theta), -math.sin(K*theta) }
   local num = mul(mul({ 0.0, w0 }, e1), { 1.0 - eK[1], -eK[2] })
   return div(num, { 1.0 - e1[1], -e1[2] })
end

-- trajectory in the x-y plane (units h, origin at the initial gyro centre)
-- and the exact Boris position after K steps, r0 + tau (K vd + sum_k R^k w0)
for _, s in ipairs(species) do
   s.theta = 2.0*math.atan(0.5*s.Wc*tau)
   s.traj = verify.series("traj_" .. s.name, { "t_Wci", "x_h", "y_h", "x_exact_h", "y_exact_h", "err_h" })
   s.traj.add(0.0, (s.r0[1] - cx)/h, (s.r0[2] - cy)/h, (s.r0[1] - cx)/h, (s.r0[2] - cy)/h, 0.0)
end

-- v is v(n+1/2) after each step; w = v - vd in the x-y plane
callbacks.on_end(function()
   for _, s in ipairs(species) do
      local v = pic_particles:at(s.idx).v
      local wx, wy = v.x - vd, v.y
      if s.prev ~= nil then
         local turn = wrap(math.atan(wy, wx) - math.atan(s.prev[2], s.prev[1]))
         -- positive ions gyrate clockwise about +z: the angle decreases
         local expected = -2.0*math.atan(0.5*s.Wc*tau)
         s.angle_err = math.max(s.angle_err, math.abs(turn - expected))
      end
      s.prev = { wx, wy }
      s.w_err    = math.max(s.w_err, math.abs(math.sqrt(wx*wx + wy*wy) - w0)/w0)
      s.vpar_err = math.max(s.vpar_err, math.abs(v.z - v_par)/v_par)
      s.sum_vx, s.sum_vy, s.n = s.sum_vx + v.x, s.sum_vy + v.y, s.n + 1
      local r = pic_particles:at(s.idx).r
      local sum = exact_sum(s.theta, s.n)
      local xe = s.r0[1] + tau*(s.n*vd + sum[1])
      local ye = s.r0[2] + tau*sum[2]
      s.traj.add(s.n*tau*sp.Wci, (r.x - cx)/h, (r.y - cy)/h, (xe - cx)/h, (ye - cy)/h,
                 math.max(math.abs(r.x - xe), math.abs(r.y - ye))/h)
   end
end)

callbacks.on_end(verify.at_last_step(function()
   for _, s in ipairs(species) do
      verify.check(s.name .. ": turn per step - 2 atan(Wc tau/2) (rad)", s.angle_err, 1e-10)
      verify.check(s.name .. ": max | |w| - w0 | / w0", s.w_err, 1e-12)
      verify.check(s.name .. ": max |v_par - v_par0| / v_par0", s.vpar_err, 1e-12)
      local theta = 2.0*math.atan(0.5*s.Wc*tau)
      local sum = exact_sum(theta, s.n)
      local mean_vx, mean_vy = vd + sum[1]/s.n, sum[2]/s.n
      verify.check(s.name .. ": |<v_x> - exact| / vd", (s.sum_vx/s.n - mean_vx)/vd, 1e-9)
      verify.check(s.name .. ": |<v_y> - exact| / vd", (s.sum_vy/s.n - mean_vy)/vd, 1e-9)
      verify.info(string.format("%s: <v_x>/vd = %.4f over %d steps (E x B drift + gyration remainder)",
                                s.name, s.sum_vx/s.n/vd, s.n))
      local r = pic_particles:at(s.idx).r
      local x_end = s.r0[1] + tau*s.n*mean_vx
      local y_end = s.r0[2] + tau*s.n*mean_vy
      verify.check(s.name .. ": final position error / h",
                   math.max(math.abs(r.x - x_end), math.abs(r.y - y_end)) / h, 1e-9)
      verify.check_true(s.name .. ": particle kept", not pic_particles:at(s.idx).inactive)
   end
end))
