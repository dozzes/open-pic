--[[
   VERIFICATION: ion Landau damping of an ion-acoustic wave

   Warm Maxwellian ions (Te/Ti = 3), isothermal electrons (Te_isothermal),
   B0 along x and k along B0: a kinetic, electrostatic test of the ion
   pusher and of the moment deposit, the classic hybrid benchmark (e.g.
   Hybrid-VPIC, Le et al. 2023). A density perturbation
   n = n0 (1 + a cos(k (x - x_w))) with the ions at rest on average decays
   as two counter-propagating ion-acoustic waves, damped by the resonant
   ions at the phase speed. The dominant pole is the root of

      1 + a_s (Te/Ti) (1 + zeta Z(zeta)) = 0,   zeta = w / (sqrt(2) k v_ti),

   v_ti = sqrt(Ti/m_i), a_s = S^2 k_d/k the scheme factor of ION_ACOUSTIC
   (k_d = 2 sin(kh/2)/h, S^2 = sinc^4(kh/2)); for Te/Ti = 3 and k h = pi/16
   w = 1.5133 k c_s, gamma = -0.2391 k c_s (c_s = sqrt(Te/m_i)).

   tools/ion_landau_theory.py integrates the linearised Vlasov equation of
   the same initial value problem on a velocity grid: the exact linear
   response A(t)/A(0), with the ballistic transient of the initial
   perturbation, is tabulated below; after t = 4/(k c_s) it follows the
   pole, and a fit on its extrema there recovers w and gamma to 0.02 %.

   Load: a quiet start, the lattice of ION_ACOUSTIC (6^3 sites per cell,
   the perturbation a = 0.04 in the weights; the bounce frequency of the
   ions trapped in each travelling half, k c_s sqrt(a/2) = 0.14 k c_s,
   stays below gamma) with the stratified velocity set of
   loading.quiet_maxwellian in 16 flux tubes (3456 v_x values). Two field
   substeps: the warm ions drive transverse noise, and the explicit
   half-step field update lets the grid whistler grow from it.

   Checks: w from the zero crossings and gamma from the extrema of A(t)
   for t k c_s = 4 .. 11, within 3 % and 8 % of the pole; A(t)/A(0) within
   0.02 of the exact linear response for t k c_s <= 11; no lost particles.
]]

local here = debug.getinfo(1, "S").source:match("^@(.*[/\\])") or "./"
package.path = here .. "../../../lib/?.lua;" .. package.path

local plasma    = require("plasma")
local loading   = require("loading")
local callbacks = require("callbacks")
local verify    = require("verify")
local em_field  = require("em_field")
local linear    = require("linear")

verify.start("ION_LANDAU_DAMPING")

local n0 = 1.0e14
local B0 = 100.0
local sp = plasma.species{ dens = n0, B = B0 }

local h = sp.di
local NX, NY, NZ = 66, 6, 6
pic_grid.step = h
pic_grid:resize(NX, NY, NZ)
em_field.uniform_field(pic_grid, 0.0, 0.0, 0.0, B0, 0.0, 0.0)
pic_parameters.periodic_x = true
pic_parameters.periodic_y = true
pic_parameters.periodic_z = true

-- c_s = V_A / 2, Te/Ti = 3
local Te_Ti = 3.0
local Te1 = 1.0*plasma.eV
local Te  = Te1*0.25*(sp.VA/plasma.sound_speed(sp, Te1))^2
local cs  = plasma.isothermal_electrons(sp, Te)
local vti = cs/math.sqrt(Te_Ti)

local xw = h
local L  = (NX - 2)*h
local mode = 2
local k  = 2*mode*math.pi/L                       -- k h = pi/16
local a  = 0.04

-- the pole with the scheme factor
local q   = k*h/2
local a_s = (math.sin(q)/q)^4*math.sin(q)/q
local zeta = linear.solve(function(z)
   return 1.0 + a_s*Te_Ti*(1.0 + z*linear.Z(z))
end, linear.C(1.85, -0.29), linear.C(1.86, -0.30))
local w_pole = zeta.re*math.sqrt(2.0/Te_Ti)       -- in k c_s
local g_pole = zeta.im*math.sqrt(2.0/Te_Ti)

-- exact linear response A(t)/A(0) at t k c_s = 0, 0.5, .., 14
-- (python tools/ion_landau_theory.py --tau 3 --kh 0.19635 --tend 14)
local exact = {
   1.000000e+00, 8.410767e-01, 4.391901e-01, -2.178838e-02, -3.467064e-01, -4.262277e-01,
   -2.799765e-01, -2.824446e-02, 1.832407e-01, 2.589008e-01, 1.901216e-01, 4.160698e-02,
   -9.601849e-02, -1.567031e-01, -1.266292e-01, -4.002220e-02, 4.806262e-02, 9.353556e-02,
   8.285766e-02, 3.327429e-02, -2.230154e-02, -5.497737e-02, -5.338454e-02, -2.560139e-02,
   8.996425e-03, 3.176677e-02, 3.390909e-02, 1.874505e-02, -2.509733e-03,
}

pic_particle_groups:create_group("ions", 1.0, 1.0, Diagnostics.save_grid_values)
local nq = 6
local d  = h/nq
local vel = loading.quiet_maxwellian(h, nq, { vti, vti, vti }, nil, 2024, { NY - 2, NZ - 2 })
local parts = 0
local mx = math.floor(L/d + 1e-9)
local my = math.floor((NY - 2)*h/d + 1e-9)
local mz = math.floor((NZ - 2)*h/d + 1e-9)
for i = 0, mx - 1 do
   local x = xw + (i + 0.5)*d
   local wgt = n0*(1.0 + a*math.cos(k*(x - xw)))*d*d*d
   for j = 0, my - 1 do
      local y = h + (j + 0.5)*d
      for kk = 0, mz - 1 do
         local z = h + (kk + 0.5)*d
         local vx, vy, vz = vel(x, y, z)
         pic_particles:add("ions", DblVector(x, y, z), DblVector(vx, vy, vz), wgt)
         parts = parts + 1
      end
   end
end

local tn     = 1.0/(k*cs)                          -- time unit 1/(k c_s)
local tau    = 0.05/sp.Wci
local t_end  = 14.0*tn
local steps  = plasma.steps(t_end/tau)
pic_parameters.tau = tau
pic_parameters.time_steps = steps
pic_parameters.save_time_steps = steps
pic_parameters.save_grid_x_plains = false
pic_parameters.save_grid_y_plains = false
pic_parameters.save_grid_z_plains = false
pic_parameters.push_method    = ParticlePushAlg.Boris
pic_parameters.grid_threshold = GridThreshold.Min_Density
pic_parameters.dens_cutoff    = 0.05*n0
-- the warm ions drive transverse noise: the explicit half-step field
-- update lets the grid whistler grow from it
pic_parameters.field_substeps = 2
plasma.set_scales(sp)

plasma.write_params("lua_params.txt", {
   {"case", "ION_LANDAU_DAMPING"}, {"h/di", h/sp.di}, {"tau*Wci", tau*sp.Wci},
   {"grid", NX .. "x" .. NY .. "x" .. NZ}, {"particles", parts},
   {"Te/Ti", Te_Ti}, {"c_s/V_A", cs/sp.VA}, {"k*h", k*h}, {"a", a},
   {"w/(k c_s) pole", w_pole}, {"gamma/(k c_s) pole", g_pole},
   {"1/(k c_s) in 1/Wci", tn*sp.Wci}, {"steps", steps},
})

-- projection on cos(k (x - x_w)) of the transverse average (cell centres)
local function project()
   local s = 0.0
   for i = 1, NX - 2 do
      local x = (i + 0.5)*h
      local sn = 0.0
      for j = 1, NY - 2 do
      for kk = 1, NZ - 2 do
         sn = sn + pic_grid:at(i, j, kk).NP
      end
      end
      s = s + (sn/((NY - 2)*(NZ - 2)) - n0)*math.cos(k*(x - xw))
   end
   return s
end

local T, AA = {}, {}
local A0 = nil
local curve = verify.series("mode", { "t_kcs", "A_over_A0", "exact" })
local dev_exact = 0.0

callbacks.install()
callbacks.on_begin(function()
   if pic_parameters.current_time_step == 1 and A0 == nil then
      A0 = project()
      table.insert(T, 0.0); table.insert(AA, 1.0)
   end
end)
callbacks.on_end(function()
   local t = pic_parameters.current_time_step*tau/tn
   local A = project()/A0
   table.insert(T, t); table.insert(AA, A)
   -- cubic (Catmull-Rom) interpolation of the exact table; A(t) is even
   -- in t, so the point before t = 0 mirrors the one after it
   local u = t/0.5
   local i = math.floor(u)
   local ex = nil
   if i + 3 <= #exact then
      local p0 = (i == 0) and exact[2] or exact[i]
      local p1, p2, p3 = exact[i + 1], exact[i + 2], exact[i + 3]
      local f = u - i
      ex = p1 + 0.5*f*(p2 - p0 + f*(2*p0 - 5*p1 + 4*p2 - p3 + f*(3*(p1 - p2) + p3 - p0)))
      if t <= 11.0 then dev_exact = math.max(dev_exact, math.abs(A - ex)) end
   end
   if pic_parameters.current_time_step % 10 == 0 then curve.add(t, A, ex or 0.0) end
end)
callbacks.on_end(verify.at_last_step(function()
   -- zero crossings in t k c_s = T1 .. T2 give w (a damped cosine crosses
   -- zero every pi/w); the largest |A| between two crossings, refined by a
   -- parabola, gives gamma (noise wiggles do not add extrema so)
   local T1, T2 = 4.0, 11.0
   local tz = {}
   for i = 2, #AA do
      if T[i] >= T1 - 1.0 and T[i - 1] <= T2 and AA[i - 1]*AA[i] < 0 then
         table.insert(tz, T[i - 1] + (T[i] - T[i - 1])*AA[i - 1]/(AA[i - 1] - AA[i]))
      end
   end
   local te, le = {}, {}
   local i = 2
   for c = 1, #tz - 1 do
      local ib, yb = nil, -1.0
      while i < #AA and T[i] < tz[c + 1] do
         if T[i] > tz[c] and math.abs(AA[i]) > yb then ib, yb = i, math.abs(AA[i]) end
         i = i + 1
      end
      if ib and T[ib] >= T1 and T[ib] <= T2 then
         local y0, y1, y2 = math.abs(AA[ib - 1]), yb, math.abs(AA[ib + 1])
         local den = y0 - 2*y1 + y2
         local p = (den ~= 0.0) and 0.5*(y0 - y2)/den or 0.0
         table.insert(te, T[ib] + p*(T[ib + 1] - T[ib]))
         table.insert(le, math.log(y1 - 0.25*(y0 - y2)*p))
      end
   end
   verify.check_true(string.format("extrema of A(t) in t k c_s = %g .. %g (>= 3)", T1, T2), #te >= 3)
   if #te < 3 then return end
   local gamma = -verify.fit_slope(te, le)
   local w = math.pi*(#tz - 1)/(tz[#tz] - tz[1])
   verify.info(string.format("pole: w = %.5f, gamma = %.5f k c_s (Te/Ti = %.1f, a_s = %.6f)",
      w_pole, g_pole, Te_Ti, a_s))
   verify.info(string.format("measured on %d extrema: w = %.5f (%+.2f %%), gamma = %.5f (%+.2f %%)",
      #te, w, 100*(w/w_pole - 1), -gamma, 100*(gamma/(-g_pole) - 1)))
   verify.series("measured", { "w", "w_pole", "gamma", "gamma_pole" }).add(w, w_pole, -gamma, g_pole)
   verify.check_close("w / (k c_s) vs Landau pole", w, w_pole, 0.03)
   verify.check_close("gamma / (k c_s) vs Landau pole", gamma, -g_pole, 0.08)
   verify.check("max |A/A0 - exact linear response|, t k c_s <= 11", dev_exact, 0.02)
   verify.check("lost particles", parts - pic_particles:active_count(), 0)
end))
