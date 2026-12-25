--[[
   KELVIN_HELMHOLTZ_PAIRING: vortex pairing in a Kelvin-Helmholtz shear layer

   One tanh shear layer, Vx(y) = U tanh((y - yc)/lambda), B0 along z, in a
   box two wavelengths of the fastest-growing mode long (Lx = 84 di). The
   seed is the linear eigenmode of m = 2 (k lambda = 0.449, two vortices in
   the box) plus a weaker subharmonic m = 1 (one vortex). The m = 2 mode
   grows first and rolls up into two vortices; once they saturate, the
   subharmonic displaces them in opposite directions across the layer, the
   mean shear carries them towards each other and they merge into one
   vortex (Winant & Browand 1974; Ho & Huang 1982). The mixing layer then
   thickens again: pairing is the step by which a free shear layer grows.

   Theory: linear rates from the compressible eigenproblem (linear.shear_mode,
   walls included, c_f^2 = VA^2 + c_s^2 + 2 vth_i^2): gamma(m = 2) =
   0.0256 Wci, gamma(m = 1) = 0.0189 Wci.

   Measurement: the amplitude of each mode is the projection of its m part of
   (vx, vy) onto its eigenmode (see KELVIN_HELMHOLTZ_HALL; 1 = the seed), the
   rms m part of (vx, vy) over the layer gives the mode energies once the
   modes are nonlinear, and the momentum thickness
       theta = int (1 - (<Vx>/U)^2)/4 dy      (lambda/2 for the tanh profile)
   measures the width of the mixing layer.

   Checks:
     - the m = 2 linear rate (while its |vy| < 0.05 VA) within 10 % of theory;
     - the m = 1 rate before 0.6 of the m = 2 saturation time within 20 % of
       theory;
     - two vortices first: the m = 2 energy exceeds the m = 1 energy when the
       m = 2 mode saturates;
     - pairing: the m = 1 energy exceeds the m = 2 energy by a factor 2 at the
       end (one vortex);
     - the momentum thickness grows by at least 1.5 from the m = 2
       saturation to the end of the run (the layer thickens after pairing).

   Measured (this setup, 316 s): gamma(m = 2) = 0.02572 Wci (+0.5 %),
   gamma(m = 1) = 0.01801 Wci (-4.6 %); m = 2 saturates at t = 170/Wci
   (rms |v_2| = 0.24 VA), m = 1 overtakes it at t = 222/Wci, at the end
   rms |v_1| = 0.27 VA, |v_2| = 0.10 VA; theta = 1.53 -> 2.66 -> 4.50 di.
   Fitting m = 2 until |vy| ~ 0.1 VA instead gives -8.6 %: the Reynolds
   stress of the mode already flattens the mean profile.

   Particles are loaded quietly (the same 64 thermal velocities in every
   cell), see KELVIN_HELMHOLTZ_HALL. Field solver: field_substeps = 2, no
   cell resistivity, resistive wall cells.

   Parameters: h = di, 86 x 35 x 6 nodes (Lx = 84 di, Ly = 33 di, walls
   5.5 lambda from the layer), U = VA/2, lambda = 3 di, beta_e = 1
   (isothermal), ion vth = 0.3 VA, 64 particles per cell, tau = 0.05/Wci,
   t_end = 300/Wci; seeds max |vy| = 0.02 U (m = 2) and 0.005 U (m = 1).

   Output: series_kh_pairing.csv (t*Wci, eigenmode amplitudes of m = 1, 2,
   rms mode velocities, momentum thickness), grid planes z = NZ/2 every
   1/10 of the run (roll-up and merger), verification_result.txt.
]]

local here = debug.getinfo(1, "S").source:match("^@(.*[/\\])") or "./"
package.path = here .. "../../../lib/?.lua;" .. package.path

local plasma    = require("plasma")
local loading   = require("loading")
local callbacks = require("callbacks")
local em_field  = require("em_field")
local linear    = require("linear")
local verify    = require("verify")

verify.start("KELVIN_HELMHOLTZ_PAIRING")

local n0 = 1.0e14
local B0 = 100.0
local sp = plasma.species{ dens = n0, B = B0 }
local di = sp.di

local h = di
local NX, NY, NZ = 86, 35, 6
pic_grid.step = h
pic_grid:resize(NX, NY, NZ)
pic_parameters.periodic_x     = true
pic_parameters.periodic_z     = true
pic_parameters.reflect_y_low  = true
pic_parameters.reflect_y_high = true

local x1, x2, y1, y2 = loading.domain(pic_grid)
local Lx  = x2 - x1
local yc  = 0.5*(y1 + y2)
local U   = 0.5*sp.VA
local lam = 3.0*di
local vth = 0.3*sp.VA
local eps = { 0.005, 0.02 }                     -- seed max |vy| / U of m = 1, 2

local Te = plasma.Te_of_beta(sp, 1.0)
local cs = plasma.isothermal_electrons(sp, Te)
local cf2 = sp.VA^2 + cs^2 + 2.0*vth^2

local function tanh(s) local e = math.exp(-2.0*math.abs(s)); local t = (1.0 - e)/(1.0 + e); return s < 0 and -t or t end
local function Vx(y) return U*tanh((y - yc)/lam) end
local function dVx(y) local t = tanh((y - yc)/lam); return U/lam*(1.0 - t*t) end

-- Linear eigenmodes of m = 1, 2 (units di, VA), normalised to max |vy| = eps U
local modes = {}
for m = 1, 2 do
   local k = 2.0*math.pi*m/Lx
   local c, eig = linear.shear_mode{
      U  = function(y) return Vx(y*di)/sp.VA end,
      dU = function(y) return dVx(y*di)*di/sp.VA end,
      k = k*di, cf2 = cf2/sp.VA^2, y1 = y1/di, y2 = y2/di, n = 4000,
      c0 = linear.C(0.0, m == 2 and 0.17 or 0.25) }
   assert(c, "shear_mode did not converge for m = " .. m)
   local vmax = 0.0
   for j = 0, 2000 do
      local _, _, vy = eig((y1 + j*(y2 - y1)/2000)/di)
      vmax = math.max(vmax, linear.cabs(vy))
   end
   modes[m] = { k = k, g = k*di*c.im, eig = eig, norm = eps[m]*U/vmax }
end
local function dv(x, y)
   local ux, uy = 0.0, 0.0
   for m = 1, 2 do
      local M = modes[m]
      local _, vx, vy = M.eig(y/di)
      local ph = linear.C(math.cos(M.k*(x - x1)), math.sin(M.k*(x - x1)))
      ux = ux + M.norm*(vx*ph).re
      uy = uy + M.norm*(vy*ph).re
   end
   return ux, uy
end

em_field.uniform_field(pic_grid, 0.0, 0.0, 0.0, 0.0, 0.0, B0)
for i = 0, NX - 1 do
   for j = 0, NY - 1 do
      local ey = Vx(j*h)*B0/plasma.c              -- E = -V x B / c; Ey sits at y = j h
      for kk = 0, NZ - 1 do
         pic_grid:at(i, j, kk).E.y = ey
      end
   end
end

pic_particle_groups:create_group("flow", 1.0, 1.0, Diagnostics.save_grid_values)
local quiet = loading.quiet_maxwellian(h, 4, { vth, vth, vth }, nil, 4711)
local parts = loading.lattice{ group = "flow", dens = n0, d = h/4,
   v = function(x, y, z)
      local wx, wy, wz = quiet(x, y, z)
      local ux, uy = dv(x, y)
      return Vx(y) + ux + wx, uy + wy, wz
   end }

local tau   = 0.05/sp.Wci
local steps = plasma.steps(300.0/(tau*sp.Wci))
pic_parameters.tau = tau
pic_parameters.time_steps = steps
plasma.save_planes{ every = math.max(1, math.floor(steps/10)), x = false, y = false, z = math.floor(NZ/2) }
pic_parameters.push_method      = ParticlePushAlg.Boris
pic_parameters.grid_threshold   = GridThreshold.Min_Density
pic_parameters.dens_cutoff      = 0.05*n0
pic_parameters.field_substeps   = 2
pic_parameters.resistivity      = 0.0
pic_parameters.wall_resistivity = plasma.cell_resistivity(sp, h, 0.25)
pic_parameters.Spitzer_Te_ref   = 0.0
plasma.set_scales(sp)

plasma.write_params("lua_params.txt", {
   {"case", "KELVIN_HELMHOLTZ_PAIRING"}, {"h/di", h/di}, {"tau*Wci", tau*sp.Wci},
   {"grid", NX .. "x" .. NY .. "x" .. NZ}, {"steps", steps}, {"t_end*Wci", steps*tau*sp.Wci},
   {"Lx/di", Lx/di}, {"Ly/di", (y2 - y1)/di}, {"U/VA", U/sp.VA}, {"lambda/di", lam/di},
   {"k2*lambda", modes[2].k*lam}, {"c_f^2/VA^2", cf2/sp.VA^2},
   {"gamma m=1 /Wci", modes[1].g}, {"gamma m=2 /Wci", modes[2].g},
   {"seed m=1 vy/U", eps[1]}, {"seed m=2 vy/U", eps[2]}, {"particles", parts},
})

callbacks.install()

-- Per grid row j: the complex m part of vx (UP.x at (i, j + 1/2, k + 1/2))
-- and of vy (UP.y at (i + 1/2, j, k + 1/2)), and the x-z mean of Vx.
local band = 3.0*lam
local function row_modes(j, m)
   local k = modes[m].k
   local mx, my = linear.C(0.0, 0.0), linear.C(0.0, 0.0)
   for i = 1, NX - 2 do
      local px, py = k*(i*h - x1), k*((i + 0.5)*h - x1)
      local cx, sx, cy, sy = math.cos(px), math.sin(px), math.cos(py), math.sin(py)
      for kk = 1, NZ - 2 do
         local up = pic_grid:at(i, j, kk).UP
         mx = mx + linear.C(up.x*cx, -up.x*sx)
         my = my + linear.C(up.y*cy, -up.y*sy)
      end
   end
   local f = 2.0/((NX - 2)*(NZ - 2))
   return mx*f, my*f
end
local function conj(z) return linear.C(z.re, -z.im) end

-- eigenmode weights of each mode within 2 lambda of the layer
for m = 1, 2 do
   local M = modes[m]
   M.rows, M.sum = {}, 0.0
   for j = 1, NY - 2 do
      local yx, yy = (j + 0.5)*h, j*h
      local ex = linear.C(0.0, 0.0); local ey = linear.C(0.0, 0.0)
      if math.abs(yx - yc) < 2.0*lam then local _, vx = M.eig(yx/di); ex = vx*M.norm end
      if math.abs(yy - yc) < 2.0*lam then local _, _, vy = M.eig(yy/di); ey = vy*M.norm end
      M.rows[j] = { ex = ex, ey = ey }
      M.sum = M.sum + linear.cabs(ex)^2 + linear.cabs(ey)^2
   end
end

local function sample()
   local A, E = {}, {}
   for m = 1, 2 do
      local M = modes[m]
      local a = linear.C(0.0, 0.0)
      local e, nr = 0.0, 0
      for j = 1, NY - 2 do
         local mx, my = row_modes(j, m)
         local r = M.rows[j]
         a = a + conj(r.ex)*mx + conj(r.ey)*my
         if math.abs(j*h - yc) < band then
            e = e + linear.cabs(mx)^2 + linear.cabs(my)^2; nr = nr + 1
         end
      end
      A[m] = linear.cabs(a)/M.sum
      E[m] = math.sqrt(e/nr)                    -- rms m-part of (vx, vy) over the band
   end
   local theta = 0.0
   for j = 1, NY - 2 do
      local s, n = 0.0, 0
      for i = 1, NX - 2 do
         for kk = 1, NZ - 2 do s = s + pic_grid:at(i, j, kk).UP.x; n = n + 1 end
      end
      local u = s/n/U
      theta = theta + 0.25*(1.0 - u*u)*h
   end
   return A, E, theta
end

local series = verify.series("kh_pairing", { "t_Wci", "A1", "A2", "rms_v1_VA", "rms_v2_VA", "theta_di" })
local rec = { t = {}, A1 = {}, A2 = {}, E1 = {}, E2 = {}, th = {} }
local every = math.max(1, math.floor(1.0/(tau*sp.Wci) + 0.5))   -- every 1/Wci

callbacks.on_end(function()
   local st = pic_parameters.current_time_step
   if st % every ~= 0 and st < steps then return end
   local t = st*tau*sp.Wci
   local A, E, th = sample()
   table.insert(rec.t, t)
   table.insert(rec.A1, A[1]); table.insert(rec.A2, A[2])
   table.insert(rec.E1, E[1]); table.insert(rec.E2, E[2]); table.insert(rec.th, th)
   series.add(t, A[1], A[2], E[1]/sp.VA, E[2]/sp.VA, th/di)
end)

-- log-linear fit of a over t in [t0, t1)
local function fit(a, t0, t1)
   local tt, yy = {}, {}
   for i = 1, #rec.t do
      if rec.t[i] >= t0 and rec.t[i] < t1 then table.insert(tt, rec.t[i]); table.insert(yy, math.log(a[i])) end
   end
   if #tt < 10 then return nil end
   return verify.fit_slope(tt, yy)
end

callbacks.on_end(verify.at_last_step(function()
   local n = #rec.t
   -- m = 2 saturation: the first maximum of its rms velocity
   local i_sat = n
   for i = 2, n - 1 do
      if rec.E2[i] >= rec.E2[i - 1] and rec.E2[i] > rec.E2[i + 1] and rec.E2[i] > 0.05*sp.VA then i_sat = i; break end
   end
   local t_sat = rec.t[i_sat]
   -- linear window of m = 2: t >= 10 while its |vy| < 0.05 VA (beyond, the
   -- mode flattens the mean profile, see KELVIN_HELMHOLTZ_HALL); of m = 1:
   -- t >= 10 until 0.6 of the m = 2 saturation time
   local t2 = t_sat
   for i = 1, n do if rec.A2[i]*eps[2]*U >= 0.05*sp.VA then t2 = rec.t[i]; break end end
   local g2 = fit(rec.A2, 10.0, t2)
   local g1 = fit(rec.A1, 10.0, 0.6*t_sat)
   verify.info(string.format("theory: gamma(m=2) = %.5f Wci, gamma(m=1) = %.5f Wci", modes[2].g, modes[1].g))
   verify.info(string.format("m = 2 saturates at t*Wci = %.0f with rms |v_2| = %.3f VA (rms |v_1| = %.3f VA); linear fit until t*Wci = %.0f",
                             t_sat, rec.E2[i_sat]/sp.VA, rec.E1[i_sat]/sp.VA, t2))
   verify.check_true("m = 2 linear window found", g2 ~= nil)
   verify.check_true("m = 1 linear window found", g1 ~= nil)
   if g2 == nil or g1 == nil then return end
   verify.check_close("m = 2 linear rate vs theory", g2, modes[2].g, 0.10)
   verify.check_close("m = 1 linear rate vs theory", g1, modes[1].g, 0.20)
   -- pairing time: the m = 1 energy overtakes m = 2 after the m = 2 saturation
   local t_pair = nil
   for i = i_sat, n do if rec.E1[i] > rec.E2[i] then t_pair = rec.t[i]; break end end
   verify.info(string.format("pairing: m = 1 overtakes m = 2 at t*Wci = %s; at the end rms |v_1| = %.3f, |v_2| = %.3f VA",
                             t_pair and string.format("%.0f", t_pair) or "never", rec.E1[n]/sp.VA, rec.E2[n]/sp.VA))
   verify.info(string.format("momentum thickness: %.2f di at t = 0+, %.2f di at the m = 2 saturation, %.2f di at the end",
                             rec.th[1]/di, rec.th[i_sat]/di, rec.th[n]/di))
   verify.check_true("two vortices first: m = 2 energy > m = 1 energy at the m = 2 saturation", rec.E2[i_sat] > rec.E1[i_sat])
   verify.check_true("one vortex at the end: m = 1 energy > 2 x m = 2 energy", rec.E1[n] > 2.0*rec.E2[n])
   verify.check_true("the layer thickens after pairing: theta_end > 1.5 theta(saturation)", rec.th[n] > 1.5*rec.th[i_sat])
end))
