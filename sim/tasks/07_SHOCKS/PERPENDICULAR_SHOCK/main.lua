--[[
   PERPENDICULAR SHOCK: a flow driven into a wall across B

   A nearly cold plasma flow (n0, U along x) carries the field B0 along z (and
   E = (0, U B0/c, 0)) into a reflecting wall at x_max (reflect_x_high).
   The plasma piled up at the wall comes to rest, and a fast magnetosonic
   shock runs upstream from the wall with the speed V_s. In the wall frame
   the downstream is at rest; mass conservation gives
      V_s = U / (r - 1),     r = n2/n1 = B2/B1,
   and in the shock frame the flow enters at u1 = U r / (r - 1).

   Rankine-Hugoniot for a perpendicular shock (units rho1 = 1, VA = 1,
   M = u1/VA, B2/B1 = r, upstream ion pressure p1 = (vth/VA)^2):
      p2 = p1 + M^2 (1 - 1/r) + (1 - r^2)/2
      M^2/2 + gamma/(gamma - 1) p1 + 1 = M^2/(2 r^2) + gamma/(gamma - 1) p2/r + r
   With u1 = U r/(r - 1) this is solved for r at the given U (bisection).
   The ion gyration behind a perpendicular shock heats two degrees of
   freedom (gamma = 2); full isotropisation would give gamma = 5/3. Both are
   computed, and the cold limit: ions compressed adiabatically, p2 = p1 r^2
   (mass, momentum and flux only: (r - 1)^2 (r + 1) (1 + 2 p1) = 2 U^2 r), because here the shock (M ~ 2,
   subcritical) is dissipated mostly by the cell resistivity, and its Ohmic
   heat goes to the electrons, whose energy equation is off (Te stays 0):
   that energy leaves the model. The ions are heated little, so r and V_s
   should come out close to the cold limit.

   The resistivity (alpha = 0.5) has to keep the ramp wider than a cell.
   With alpha = 0.25 it is not resolved: the energy balance comes out above
   1 early in the run and V_s = 0.80 VA falls below the cold limit. On a
   shorter box (80 di) alpha = 0.5 gives V_s = 0.85 VA, r = 2.21, and the
   same resistivity on a grid of h = di/2 gives 0.86 VA and 2.15 (cold
   limit 0.855 and 2.17).

   The ions have a small thermal spread, vth = 0.1 VA. A cold quiet lattice
   is unstable on the grid (04_VERIFICATION/FLOW_ACROSS_B): with vth = 0 grid
   noise broke out behind the ramp at t ~ 60/Wci and the mass flux through
   the shock no longer closed (7 %).

   Momentum: in 1D Jx = 0, so the plasma as a whole feels no force along y
   and the total ion y-momentum must stay zero. Two engine defects broke
   this and drove the downstream along y at ~1-3 VA: the ions were pushed
   by the resistive part eta J of E (now E - eta J), and the convection
   field -Ui x B/c built from face averages left a residue in the ramp
   (the deposited <v x B(r_p)> removes it: momentum_conserving_E, which is
   off by default and switched on here). The log
   gives Py / (rho1 U * swept volume), and the energy balance.

   Quasi-1D: y and z periodic, 4 x 4 interior cells. The flow enters
   through x = x_min (inflow_x) and fills the box at the start.

   Parameters: h = di, 202 x 6 x 6 cells, U = 1 VA (M_A ~ 2 in the shock
   frame), 27 particles per cell; the run lasts until the shock has run
   ~ 2/3 of the box.

   Output: monitor.txt, profiles.txt (NP/n0, Bz/B0, <Ux>/VA averaged over y
   and z, 10 snapshots), shock.txt (t*Wci, shock position from the wall
   [di], downstream n2/n0, B2/B0), and in the log: measured r and V_s vs
   Rankine-Hugoniot for gamma = 2, 5/3 and the cold limit, downstream
   pressures, the y-momentum and the energy balance.
]]

local here = debug.getinfo(1, "S").source:match("^@(.*[/\\])") or "./"
package.path = here .. "../../../lib/?.lua;" .. package.path

local plasma    = require("plasma")
local loading   = require("loading")
local callbacks = require("callbacks")
local monitor   = require("monitor")
local em_field  = require("em_field")
local verify    = require("verify")

local n0 = 1.0e14
local B0 = 100.0
local sp = plasma.species{ dens = n0, B = B0 }

local h = 1.0*sp.di
local NX, NY, NZ = 202, 6, 6
pic_grid.step = h
pic_grid:resize(NX, NY, NZ)

local U = 1.0*sp.VA
local vth = 0.1*sp.VA                          -- ion thermal speed (per component)
local p1 = (vth/sp.VA)^2                       -- upstream ion pressure, n0 mi VA^2
em_field.uniform_field(pic_grid, 0.0, U*B0/plasma.c, 0.0, 0.0, 0.0, B0)

pic_parameters.periodic_y     = true
pic_parameters.periodic_z     = true
pic_parameters.reflect_x_high = true

local x1, x2 = loading.domain(pic_grid)

-- Rankine-Hugoniot at the given wall-frame speed U (in VA)
local function rh_residual(r, Ua, gamma)
   local M  = Ua*r/(r - 1.0)
   local p2 = p1 + M*M*(1.0 - 1.0/r) + 0.5*(1.0 - r*r)
   return 0.5*M*M + gamma/(gamma - 1.0)*p1 + 1.0 - 0.5*M*M/(r*r) - gamma/(gamma - 1.0)*p2/r - r
end
local function rh(Ua, gamma)
   local r_max = (gamma + 1.0)/(gamma - 1.0)
   -- scan from the strong-shock end down to 1 for a sign change
   local n = 2000
   local prev_r, prev_f = nil, nil
   for m = 1, n - 1 do
      local r = r_max - (r_max - 1.0)*m/n
      local f = rh_residual(r, Ua, gamma)
      if prev_f ~= nil and prev_f*f <= 0.0 then
         local lo, hi, flo = r, prev_r, f
         for _ = 1, 100 do
            local mid = 0.5*(lo + hi)
            local fm = rh_residual(mid, Ua, gamma)
            if fm*flo <= 0.0 then hi = mid else lo, flo = mid, fm end
         end
         return 0.5*(lo + hi)
      end
      prev_r, prev_f = r, f
   end
   return nil
end
local Ua = U/sp.VA
local r2, r53 = rh(Ua, 2.0), rh(Ua, 5.0/3.0)
-- cold limit (p2 = p1 r^2): (r - 1)^2 (r + 1) (1 + 2 p1) = 2 Ua^2 r, r in (1, inf)
local r0
do
   local lo, hi = 1.0 + 1e-9, 10.0
   local g = function(r) return (r - 1.0)^2*(r + 1.0)*(1.0 + 2.0*p1) - 2.0*Ua*Ua*r end
   for _ = 1, 200 do
      local mid = 0.5*(lo + hi)
      if g(mid) < 0.0 then lo = mid else hi = mid end
   end
   r0 = 0.5*(lo + hi)
end

pic_particle_groups:create_group("flow", 1.0, 1.0, Diagnostics.save_grid_values)
local d = h/3
local parts = loading.lattice{ group = "flow", dens = n0, d = d,
   v = loading.maxwellian(vth, 4242, DblVector(U, 0.0, 0.0)) }
local inj = loading.inflow_x{ group = "flow", dens = n0, d = d, vx = U, x_front = x1 + 0.5*d,
   v = loading.maxwellian(vth, 777, DblVector(U, 0.0, 0.0)) }

local tau   = monitor.time_step{ sp = sp, h = h, V = 3.0*U, B_max = 4.0*B0 }
local V_s   = U/(r2 - 1.0)
local t_end = 0.65*(x2 - x1)/V_s
local steps = plasma.steps(t_end/tau)

pic_parameters.tau = tau
pic_parameters.time_steps = steps
pic_parameters.save_time_steps = steps
pic_parameters.save_grid_x_plains = false
pic_parameters.save_grid_y_plains = false
pic_parameters.save_grid_z_plains = true
pic_parameters.save_grid_z_plain_index = math.floor(NZ/2)
pic_parameters.push_method    = ParticlePushAlg.Boris
pic_parameters.grid_threshold = GridThreshold.Local_CFL
pic_parameters.cfl_severity   = CFLSeverity.Stop
pic_parameters.dens_cutoff    = 0.05*n0
pic_parameters.resistivity    = plasma.cell_resistivity(sp, h, 0.5)
pic_parameters.Spitzer_Te_ref = 0.0
pic_parameters.momentum_conserving_E = true
plasma.set_scales(sp)

plasma.write_params("lua_params.txt", {
   {"case", "PERPENDICULAR_SHOCK"}, {"h/di", h/sp.di},
   {"grid", NX .. "x" .. NY .. "x" .. NZ}, {"tau*Wci", tau*sp.Wci},
   {"steps", steps}, {"t_end*Wci", steps*tau*sp.Wci},
   {"U/VA (wall frame)", Ua}, {"vth_i/VA", vth/sp.VA},
   {"RH r (gamma = 2)", r2}, {"RH M_A (gamma = 2)", Ua*r2/(r2 - 1.0)}, {"RH V_s/VA (gamma = 2)", Ua/(r2 - 1.0)},
   {"RH r (gamma = 5/3)", r53}, {"RH M_A (gamma = 5/3)", Ua*r53/(r53 - 1.0)}, {"RH V_s/VA (gamma = 5/3)", Ua/(r53 - 1.0)},
   {"r, cold limit (p2 = p1 r^2)", r0},
   {"particles", parts},
})

callbacks.install()
callbacks.on_end(function() inj:step() end)
local mon = monitor.install{ sp = sp, every = math.max(1, math.floor(steps/50)) }

-- Ion kinetic energy and y-momentum, field energy over the interior cells
local A_yz = (NY - 2)*(NZ - 2)*h*h
local function totals()
   local K, Py = 0.0, 0.0
   for q = 0, pic_particles.size - 1 do
      local p = pic_particles:at(q)
      if not p.inactive then
         local v = p.v
         K  = K + 0.5*sp.rho/n0*p.ni*(v.x*v.x + v.y*v.y + v.z*v.z)
         Py = Py + sp.rho/n0*p.ni*v.y
      end
   end
   local M = 0.0
   for i = 1, NX - 2 do for j = 1, NY - 2 do for k = 1, NZ - 2 do
      local B = pic_grid:at(i, j, k).B
      M = M + (B.x*B.x + B.y*B.y + B.z*B.z)/(8.0*math.pi)*h*h*h
   end end end
   return K, M, Py
end
local K0, M0 = totals()

-- y-z averages over the interior cells
local function profile()
   local n, b, u, te = {}, {}, {}, {}
   local cnt = (NY - 2)*(NZ - 2)
   for i = 1, NX - 2 do
      local sn, sb, su, st = 0.0, 0.0, 0.0, 0.0
      for j = 1, NY - 2 do
         for k = 1, NZ - 2 do
            local c = pic_grid:at(i, j, k)
            sn, sb, su, st = sn + c.NP, sb + c.B.z, su + c.UP.x, st + c.Te
         end
      end
      n[i], b[i], u[i], te[i] = sn/cnt/n0, sb/cnt/B0, su/cnt/sp.VA, st/cnt
   end
   return n, b, u, te
end

-- Pressures behind the shock, in units of n0 mi VA^2 (B0^2/8pi = 1/2):
-- ions from the particles between x_a and x_b (perpendicular, 2 degrees
-- of freedom, and parallel), electrons from the cell Te (p = n kB Te).
local function downstream_pressures(x_a, x_b, n, te, i_a, i_b)
   local mo = monitor.group_moments("flow", function(p) return p.r.x >= x_a and p.r.x < x_b end)
   if mo.N <= 0.0 then return nil end
   local Nn, Mxy, Mz = 0.0, 0.0, 0.0
   local gid = pic_particle_groups:get_group("flow").id
   for q = 0, pic_particles.size - 1 do
      local p = pic_particles:at(q)
      if p.group_id == gid and not p.inactive and p.r.x >= x_a and p.r.x < x_b then
         local dvx, dvy, dvz = p.v.x - mo.vx, p.v.y - mo.vy, p.v.z - mo.vz
         Nn = Nn + p.ni
         Mxy = Mxy + p.ni*(dvx*dvx + dvy*dvy)
         Mz  = Mz + p.ni*dvz*dvz
      end
   end
   local sn, st, m = 0.0, 0.0, 0
   for i = i_a, i_b do sn, st, m = sn + n[i], st + n[i]*te[i], m + 1 end
   local nd = sn/m
   local unit = n0*sp.rho/n0*sp.VA*sp.VA          -- n0 mi VA^2
   local p_perp = nd*n0*sp.rho/n0*(0.5*Mxy/Nn)/unit
   local p_par  = nd*n0*sp.rho/n0*(Mz/Nn)/unit
   local p_e    = n0*plasma.kB*(st/m)/unit
   return p_perp, p_par, p_e
end

-- Shock: the upstream-most cell, scanning from the wall towards x_min,
-- behind which the density stays above (1 + r)/2 for 3 cells; the
-- downstream state is averaged between the shock + 8 di and the wall - 8 di.
local i_wall = NX - 2
local function shock(n, b)
   local thr = 0.5*(1.0 + r2)
   local i_sh = nil
   for i = 4, i_wall - 5 do
      local s = 0.0
      for m = i, i + 4 do s = s + n[m] end
      if s/5 > thr then i_sh = i; break end
   end
   if i_sh == nil then return nil end
   local sn, sb, m = 0.0, 0.0, 0
   for i = i_sh + 8, i_wall - 8 do sn, sb, m = sn + n[i], sb + b[i], m + 1 end
   if m == 0 then return (i_wall + 1 - i_sh)*h/sp.di, nil, nil end
   return (i_wall + 1 - i_sh)*h/sp.di, sn/m, sb/m
end

local fp = io.open("profiles.txt", "w")
fp:write("# x/di  NP/n0  Bz/B0  Ux/VA   (y-z averages; blocks of 10 snapshots)\n")
local fs = io.open("shock.txt", "w")
fs:write("# t*Wci  distance of the shock from the wall [di]  n2/n0  B2/B0\n")
local ts, xs, ns, bs = {}, {}, {}, {}

callbacks.on_end(function()
   local step = pic_parameters.current_time_step
   local t = step*tau
   local snap = (step % math.max(1, math.floor(steps/10)) == 0) or step == steps
   if step % math.max(1, math.floor(steps/100)) == 0 or snap then
      local n, b, u, te = profile()
      local dist, n2, b2 = shock(n, b)
      if dist ~= nil then
         fs:write(string.format("%8.3f %8.3f %7.4f %7.4f\n", t*sp.Wci, dist, n2 or 0.0, b2 or 0.0))
         fs:flush()
         table.insert(ts, t); table.insert(xs, dist*sp.di)
         if n2 ~= nil then table.insert(ns, n2); table.insert(bs, b2) end
      end
      if snap then
         fp:write(string.format("# t*Wci = %.3f\n", t*sp.Wci))
         for i = 1, NX - 2 do
            fp:write(string.format("%7.2f %8.4f %8.4f %8.4f\n", (i + 0.5)*h/sp.di, n[i], b[i], u[i]))
         end
         fp:write("\n")
         fp:flush()
      end
   end
   if step == steps then
      local n, b, u, te = profile()
      local d_sh = shock(n, b)
      local i_a = (d_sh ~= nil) and (i_wall + 1 - math.floor(d_sh*sp.di/h) + 8) or i_wall - 30
      local i_b = i_wall - 8
      local pp, pz, pe = downstream_pressures(i_a*h, (i_b + 1)*h, n, te, i_a, i_b)
      if pp ~= nil then
         plasma.log(string.format(
            "shock: downstream pressures / (n0 mi VA^2): ion perp %.3f, ion par %.3f, electron %.3f; " ..
            "total (perp + e) %.3f, RH p2 %.3f\n", pp, pz, pe, pp + pe,
            p1 + (Ua*r2/(r2 - 1.0))^2*(1.0 - 1.0/r2) + 0.5*(1.0 - r2*r2)))
      end
      -- speed from the second half of the track; jump from the last third
      local th, xh = {}, {}
      for m = 1, #ts do
         if ts[m] >= 0.5*t then table.insert(th, ts[m]); table.insert(xh, xs[m]) end
      end
      local vs = (#th >= 2) and verify.fit_slope(th, xh) or 0.0
      -- energy in (inflow of kinetic energy and Poynting flux U B^2/4pi)
      -- and the y-momentum against rho1 U times the volume the shock swept
      local K, M, Py = totals()
      local inflow = t*A_yz*(0.5*sp.rho*U^3 + 1.5*sp.rho*vth*vth*U + U*B0*B0/(4.0*math.pi))
      local swept = A_yz*((#xs > 0) and xs[#xs] or 0.0)
      plasma.log(string.format(
         "shock: energy (K - K0 + M - M0)/inflow = %.3f (K %.3f, M %.3f; the rest is Ohmic heat, " ..
         "not kept); Py/(rho1 U swept) = %.4f\n", (K - K0 + M - M0)/inflow, (K - K0)/inflow,
         (M - M0)/inflow, (swept > 0.0) and Py/(sp.rho*U*swept) or 0.0))
      local rn, rb, m3 = 0.0, 0.0, 0
      for m = math.floor(2*#ns/3) + 1, #ns do rn, rb, m3 = rn + ns[m], rb + bs[m], m3 + 1 end
      if m3 > 0 then rn, rb = rn/m3, rb/m3 end
      plasma.log(string.format(
         "shock: V_s = %.3f VA (RH %.3f for gamma 2, %.3f for 5/3, %.3f cold), n2/n1 = %.3f, B2/B1 = %.3f " ..
         "(RH %.3f / %.3f / cold %.3f), r from V_s: %.3f; peak |B|/B0 = %.3f\n",
         vs/sp.VA, Ua/(r2 - 1.0), Ua/(r53 - 1.0), Ua/(r0 - 1.0), rn, rb, r2, r53, r0,
         (vs > 0.0) and (1.0 + U/vs) or 0.0, mon.peak.B))
   end
end)
