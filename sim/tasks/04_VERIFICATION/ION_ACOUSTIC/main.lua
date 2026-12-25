--[[
   VERIFICATION: ion-acoustic standing wave with isothermal electrons

   Cold ions, isothermal electrons (Te_isothermal), B0 along x. A density
   perturbation n = n0 (1 + a cos(k (x - x_w))) along B starts at rest. Along
   B the velocity is parallel to B, curl B stays zero and E = -(k Te/e) d ln n/dx,
   so the ions obey the sound-wave equation and the mode oscillates as
   cos(w t) with
      w = k c_s,   c_s = sqrt(Z k Te / m_i)
   (quasi-neutral: no Debye-length dispersion). All three axes are periodic
   (pic_parameters.periodic_*), period L = (n - 2) h, k L = 2 pi m: this case
   also checks the periodic boundaries of fields and particles.

   Scheme dispersion: the gradient of cell-centred ln n on faces brings
   k_d = 2 sin(k h/2)/h, CIC scatter and gather sinc^4(k h/2):
      w_d^2 = c_s^2 k k_d sinc^4(k h/2).
   At k h = pi/16 the difference from k c_s is 0.4 %.

   The frequency is measured from the zero crossings of the projection
   A(t) = sum_i (NP_i - n0) cos(k (x_i - x_w)) on the axis.

   Checks: w vs scheme dispersion (2 %), amplitude after two periods within
   15 % (cold ions: no Landau damping), no lost particles, total charge
   conserved to round-off.
]]

local here = debug.getinfo(1, "S").source:match("^@(.*[/\\])") or "./"
package.path = here .. "../../../lib/?.lua;" .. package.path

local plasma    = require("plasma")
local callbacks = require("callbacks")
local verify    = require("verify")
local em_field  = require("em_field")

verify.start("ION_ACOUSTIC")

local n0 = 1.0e14
local B0 = 100.0
local sp = plasma.species{ dens = n0, B = B0 }

local h = sp.di
local NX, NY, NZ = 66, 6, 6
pic_grid.step = h
pic_grid:resize(NX, NY, NZ)
em_field.uniform_field(pic_grid, 0.0, 0.0, 0.0, B0, 0.0, 0.0)

local Te = 10.0*plasma.eV
local cs = plasma.isothermal_electrons(sp, Te)

pic_parameters.periodic_x = true
pic_parameters.periodic_y = true
pic_parameters.periodic_z = true

local xw = h                                  -- start of the period
local L  = (NX - 2)*h
local mode = 2
local k  = 2*mode*math.pi/L                    -- wavelength L/2 = 32 h
-- Small amplitude: a cold-ion sound wave steepens (breaking time
-- ~ 1/(k c_s a)); at a = 5 % the second harmonic spoils the projection
-- within two periods and the zero crossings come 15 % early.
local a  = 0.01

pic_particle_groups:create_group("backgr", 1.0, 1.0, Diagnostics.save_grid_values)
local d = h/2
local parts = 0
local mx = math.floor(L/d + 1e-9)
local my = math.floor((NY - 2)*h/d + 1e-9)
local mz = math.floor((NZ - 2)*h/d + 1e-9)
for i = 0, mx - 1 do
   local x = xw + (i + 0.5)*d
   local w = n0*(1.0 + a*math.cos(k*(x - xw)))*d*d*d
   for j = 0, my - 1 do
      local y = h + (j + 0.5)*d
      for kk = 0, mz - 1 do
         local z = h + (kk + 0.5)*d
         pic_particles:add("backgr", DblVector(x, y, z), DblVector(0.0, 0.0, 0.0), w)
         parts = parts + 1
      end
   end
end

local w_cont = k*cs
local period = 2*math.pi/w_cont
local tau    = 0.05/sp.Wci
local steps  = plasma.steps(2.25*period/tau)
pic_parameters.tau = tau
pic_parameters.time_steps = steps
pic_parameters.save_time_steps = steps
pic_parameters.save_grid_x_plains = false
pic_parameters.save_grid_y_plains = false
pic_parameters.save_grid_z_plains = true
pic_parameters.push_method    = ParticlePushAlg.Boris
pic_parameters.grid_threshold = GridThreshold.Min_Density
pic_parameters.dens_cutoff    = 0.05*n0
plasma.set_scales(sp)

local q  = k*h/2
local kd = math.sin(q)/(h/2)
local S2 = (math.sin(q)/q)^4
local w_scheme = cs*math.sqrt(k*kd*S2)

plasma.write_params("lua_params.txt", {
   {"case", "ION_ACOUSTIC"}, {"h/di", h/sp.di}, {"tau*Wci", tau*sp.Wci},
   {"grid", NX .. "x" .. NY .. "x" .. NZ}, {"particles", parts},
   {"Te_eV", Te/plasma.eV}, {"c_s/V_A", cs/sp.VA}, {"k*h", k*h},
   {"w/Wci continuum", w_cont/sp.Wci}, {"w/Wci scheme", w_scheme/sp.Wci},
   {"steps", steps},
})

-- NP is cell-centred: x_i = (i + 1/2) h
local jc, kc = (NY - 1)//2, (NZ - 1)//2
local function project()
   local s = 0.0
   for i = 1, NX - 2 do
      local x = (i + 0.5)*h
      s = s + (pic_grid:at(i, jc, kc).NP - n0)*math.cos(k*(x - xw))
   end
   return s
end

local A0, A_prev, t_prev = nil, nil, nil
local crossings, A_peak = {}, 0.0
local t0 = nil
local curve = verify.series("mode", { "t_Wci", "A_over_A0", "cos_scheme", "cos_continuum" })

callbacks.install()
callbacks.on_end(function()
   local t = pic_parameters.current_time_step*tau
   local A = project()
   if A0 == nil then A0, t0 = A, t end
   curve.add(t*sp.Wci, A/A0, math.cos(w_scheme*t)/math.cos(w_scheme*t0),
             math.cos(w_cont*t)/math.cos(w_cont*t0))
   if A_prev ~= nil and A_prev*A < 0 then
      table.insert(crossings, t_prev + (t - t_prev)*A_prev/(A_prev - A))
   end
   if #crossings >= 3 then A_peak = math.max(A_peak, math.abs(A)) end
   A_prev, t_prev = A, t
end)
callbacks.on_end(verify.at_last_step(function()
   verify.info(string.format("c_s/V_A = %.4f, w continuum %.5f, scheme %.5f /Wci, %d zero crossings",
                             cs/sp.VA, w_cont/sp.Wci, w_scheme/sp.Wci, #crossings))
   verify.check_true("zero crossings found (>= 4)", #crossings >= 4)
   if #crossings >= 2 then
      local half = (crossings[#crossings] - crossings[1])/(#crossings - 1)
      local w = math.pi/half
      verify.info(string.format("w = %.5f /Wci (%+.2f %% vs continuum)", w/sp.Wci, 100*(w/w_cont - 1)))
      verify.check_close("w vs scheme dispersion", w, w_scheme, 0.02)
   end
   verify.check_close("amplitude after 2 periods / initial", A_peak/math.abs(A0), 1.0, 0.15)
   verify.check("lost particles", parts - pic_particles:active_count(), 0)
   local q = 0.0
   for i = 1, NX - 2 do
   for j = 1, NY - 2 do
   for kk = 1, NZ - 2 do
      q = q + pic_grid:at(i, j, kk).NP
   end
   end
   end
   verify.check("total charge (n0 (n-2)^3 cells) - 1", q/(n0*(NX - 2)*(NY - 2)*(NZ - 2)) - 1.0, 1e-12)
end))
