--[[
   KELVIN-HELMHOLTZ: a velocity shear layer across B

   Ions flow along x with Vx(y) = U tanh((y - yc)/lambda), B0 along z (out
   of the flow plane, so the field does not stabilise the layer; it adds
   magnetic pressure, i.e. compressibility). The ions drift with E x B of
   their own layer (the hybrid Ohm's law gives E = -Ui x B/c). They are
   warm (vth = 0.3 VA): a cold quiet lattice drifting across B is unstable
   on the grid (see 04_VERIFICATION/FLOW_ACROSS_B); the thermal spread
   removes it. A divergence-free perturbation of mode m = 1 along x (stream
   function psi ~ cos(k x) exp(-s^2), vy up to 3 % of U) seeds the
   instability; the layer rolls up into a vortex, which then mixes the two
   flows.

   Reference: the incompressible tanh layer (Michalke 1964) grows fastest at
   k lambda = 0.445 with gamma = 0.190 U/lambda. Compressibility lowers it:
   the relevant speed is the fast speed V_f = sqrt(VA^2 + c_s^2) = 1.26 VA
   (isothermal electrons, beta_e = 1), and for M = U/V_f = 0.4 the compressible
   tanh layer (Blumen 1970) grows at ~0.8 of the incompressible rate. At
   M ~ 0.8 (U = VA) it drops to ~0.25 and the mode hardly rises above the
   particle noise in a run of reasonable length, hence U = VA/2. lambda = 3 di
   keeps the vorticity U/lambda = Wci/6 well below the gyrofrequency, so the
   Hall and finite-Larmor-radius corrections stay small. The log gives the
   measured growth rate and its ratio to the incompressible value.

   Boundaries: periodic in x (one wavelength, k lambda = 0.449) and z (thin,
   invariant direction), reflecting walls at y = y_min and y_max, 5.5 lambda
   from the layer.

   Parameters: h = di, 44 x 35 x 6 cells (Lx = 42 di, Ly = 33 di),
   U = VA/2 (velocity jump VA), lambda = 3 di, beta_e = 1, ion vth = 0.3 VA
   (beta_i = 0.18), 27 particles per cell, cell resistivity, tau = 0.033/Wci
   (damped grid whistler, see below), t_end = 260/Wci (~8000 steps).

   Output: kh_mode.txt (t*Wci, |vy_m|/VA of mode m = 1 in the layer, width
   of the mixing layer), grid planes z = NZ/2 every 1/10 of the run
   (vortex roll-up), monitor.txt; the log gives the measured growth rate,
   the incompressible estimate and the final width of the mixing layer.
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
local di = sp.di

local h = di
local NX, NY, NZ = 44, 35, 6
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
local k   = 2.0*math.pi/Lx                      -- mode m = 1
local eps = 3.0e-2                              -- seed max vy / U
local vth = 0.3*sp.VA                           -- ion thermal speed (per component)

local Te = plasma.Te_of_beta(sp, 1.0)
local cs = plasma.isothermal_electrons(sp, Te)
local Vf = math.sqrt(sp.VA^2 + cs^2)

local function tanh(s) local e = math.exp(-2.0*math.abs(s)); local t = (1.0 - e)/(1.0 + e); return s < 0 and -t or t end
local function Vx(y) return U*tanh((y - yc)/lam) end

em_field.uniform_field(pic_grid, 0.0, 0.0, 0.0, 0.0, 0.0, B0)
-- E = -V x B / c (Ey = Vx B0 / c), consistent with the drifts
for i = 0, NX - 1 do
   for j = 0, NY - 1 do
      local ey = Vx(j*h)*B0/plasma.c              -- Ey sits at y = j h
      for kk = 0, NZ - 1 do
         pic_grid:at(i, j, kk).E.y = ey
      end
   end
end

-- Seed: v = curl(psi z), psi = (eps U / k) cos(k x) exp(-s^2), s = (y - yc)/lambda.
-- Divergence-free, so it does not launch sound/fast waves (a vy-only seed
-- loses most of its amplitude to them).
pic_particle_groups:create_group("flow", 1.0, 1.0, Diagnostics.save_grid_values)
local parts = loading.lattice{ group = "flow", dens = n0, d = h/3,
   v = loading.maxwellian(vth, 4711, function(x, y, z)
      local s  = (y - yc)/lam
      local g  = math.exp(-s*s)
      local kx = k*(x - x1)
      return Vx(y) - 2.0*eps*U*s/(k*lam)*math.cos(kx)*g, eps*U*math.sin(kx)*g, 0.0
   end) }

-- Time step. A warm plasma excites grid-scale whistlers from its noise
-- (w_max = 4 (di/h)^2 Wci on this grid); an explicit Euler step
-- would amplify them by 1 + (w tau)^2 (the engine takes an RK4 step, the
-- bound is kept as a margin), and the cell resistivity damps a mode of
-- Laplacian symbol s^2 by D s^2 tau (D = alpha VA h).
-- Damped when (w tau)^2 < 2 D s^2 tau for every mode; max w^2/s^2 =
-- 4/h^2 (di^2 Wci)^2 gives tau Wci < alpha / (2 (di/h)^3). The tau below
-- keeps the older continuum bound alpha / (6 (di/h)^3) (K^2 = 12/h^2),
-- three times inside that. Above the limit Local_CFL raises the density
-- used by the field solver everywhere and so weakens the Hall term;
-- without a resistivity a warm run blows up.
local alpha = 0.25
local tau_wh = 0.8*alpha/(6.0*(di/h)^3)/sp.Wci
local tau   = math.min(monitor.time_step{ sp = sp, h = h, V = 1.5*U + 3.0*vth, Te = Te, B_max = 1.5*B0 }, tau_wh)
local steps = plasma.steps(260.0/(tau*sp.Wci))
pic_parameters.tau = tau
pic_parameters.time_steps = steps
plasma.save_planes{ every = math.max(1, math.floor(steps/10)), x = false, y = false, z = math.floor(NZ/2) }
pic_parameters.push_method    = ParticlePushAlg.Boris
pic_parameters.grid_threshold = GridThreshold.Local_CFL
pic_parameters.cfl_severity   = CFLSeverity.Stop
pic_parameters.dens_cutoff    = 0.05*n0
pic_parameters.resistivity    = plasma.cell_resistivity(sp, h, alpha)
pic_parameters.Spitzer_Te_ref = 0.0
plasma.set_scales(sp)

local g_inc = 0.190*U/lam/sp.Wci                -- incompressible, in Wci
plasma.write_params("lua_params.txt", {
   {"case", "KELVIN_HELMHOLTZ"}, {"h/di", h/di}, {"tau*Wci", tau*sp.Wci},
   {"grid", NX .. "x" .. NY .. "x" .. NZ}, {"steps", steps}, {"t_end*Wci", steps*tau*sp.Wci},
   {"Lx/di", Lx/di}, {"Ly/di", (y2 - y1)/di}, {"U/VA", U/sp.VA}, {"lambda/di", lam/di},
   {"k*lambda", k*lam}, {"beta_e", 1.0}, {"c_s/VA", cs/sp.VA},
   {"V_f/VA", Vf/sp.VA}, {"M = U/V_f", U/Vf}, {"U/(lambda*Wci)", U/lam/sp.Wci},
   {"gamma incompressible (Michalke)/Wci", g_inc}, {"seed vy/U", eps}, {"vth_i/VA", vth/sp.VA},
   {"particles", parts},
})

callbacks.install()
local mon = monitor.install{ sp = sp, every = math.max(1, math.floor(steps/50)) }

-- |vy| of mode m = 1 in the layer |y - yc| < lambda, from the face velocity
-- UP.y at (i + 1/2, j, k + 1/2); and the mixing-layer width: the y extent
-- where the x-averaged Vx lies within +-0.8 U.
local function sample()
   local re, im, n = 0.0, 0.0, 0
   for j = 1, NY - 2 do
      if math.abs(j*h - yc) < lam then
         for i = 1, NX - 2 do
            local x = (i + 0.5)*h - x1
            local c, s = math.cos(k*x), math.sin(k*x)
            for kk = 1, NZ - 2 do
               local vy = pic_grid:at(i, j, kk).UP.y
               re = re + vy*c; im = im - vy*s
               n = n + 1
            end
         end
      end
   end
   local amp = 2.0*math.sqrt(re*re + im*im)/n
   local width = 0.0
   for j = 1, NY - 2 do
      local s, m = 0.0, 0
      for i = 1, NX - 2 do
         for kk = 1, NZ - 2 do
            local c = pic_grid:at(i, j, kk)
            s = s + 0.5*(c.UP.x + pic_grid:at(i + 1, j, kk).UP.x); m = m + 1
         end
      end
      if math.abs(s/m) < 0.8*U then width = width + h end
   end
   return amp, width
end

local rec = { t = {}, a = {} }
local out = io.open("kh_mode.txt", "w")
out:write("# t*Wci  |vy_m=1|/VA  mixing width/di\n")
local every = math.max(1, math.floor(1.0/(tau*sp.Wci)))   -- every 1/Wci
local width_end = 0.0

callbacks.on_end(function()
   local st = pic_parameters.current_time_step
   if st % every ~= 0 and st < steps then return end
   local t = st*tau*sp.Wci
   local a, w = sample()
   table.insert(rec.t, t); table.insert(rec.a, a)
   width_end = w
   out:write(string.format("%8.3f  %.6e  %8.3f\n", t, a/sp.VA, w/di))
   out:flush()
   if st >= steps then
      out:close()
      -- Linear window: from the first time |vy_m| exceeds 3x its median over
      -- t*Wci < 30 (the seed relaxing onto the eigenmode, plus particle noise)
      -- until it reaches 0.3 of its maximum.
      local amax, early = 0.0, {}
      for i = 1, #rec.a do
         amax = math.max(amax, rec.a[i])
         if rec.t[i] < 30.0 then table.insert(early, rec.a[i]) end
      end
      table.sort(early)
      local a_floor = early[math.max(1, math.floor(#early/2))]
      local tt, yy = {}, {}
      for i = 1, #rec.a do
         if rec.a[i] >= 0.3*amax then break end
         if rec.a[i] > 3.0*a_floor or #tt > 0 then
            table.insert(tt, rec.t[i]); table.insert(yy, math.log(rec.a[i]))
         end
      end
      if #tt >= 5 then
         local g = verify.fit_slope(tt, yy)
         plasma.log(string.format("KH: gamma = %.4f Wci (fit t*Wci %.0f .. %.0f, |vy_m|/VA %.3f .. %.3f), incompressible %.4f, ratio %.2f (M = U/V_f = %.2f)\n",
                                  g, tt[1], tt[#tt], math.exp(yy[1])/sp.VA, math.exp(yy[#yy])/sp.VA, g_inc, g/g_inc, U/Vf))
      else
         plasma.log(string.format("KH: no linear window (%d samples); floor |vy_m|/VA = %.3e, max %.3e\n",
                                  #tt, a_floor/sp.VA, amax/sp.VA))
      end
      plasma.log(string.format("KH: saturated |vy_m|/VA = %.3f; mixing layer width %.1f di (initial %.1f di)\n",
                               amax/sp.VA, width_end/di, 2.0*lam*0.5*math.log((1.0 + 0.8)/(1.0 - 0.8))/di))
   end
end)
