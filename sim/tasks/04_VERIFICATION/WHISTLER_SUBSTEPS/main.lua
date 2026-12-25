--[[
   VERIFICATION: whistler stability limit of the field sub-steps

   With field_substeps = n the engine advances B over each half step tau/2
   by n RK4 steps of Faraday's law, with E from Ohm's law at every stage.
   A grid of cell h carries whistlers up to some w_max; RK4 multiplies a
   mode of frequency w by R(i y), y = w tau/(2 n), per sub-step, with
      |R(i y)|^2 = 1 - y^6/72 + y^8/576,
   below 1 (damping) for y < 2 sqrt(2) = 2.828 and above 1 beyond. Per time
   step (2 n sub-steps) the mode grows at the rate n ln|R|^2.

   The discrete Hall operator. Linearised about a uniform B0 b with frozen
   ions, Ohm's law gives E = J x B0/(e n c) with J = c curl B/(4 pi), and
   dB/dt = -c curl E. In the engine (calc_electrons_velocity,
   calc_electric_field, advance_B_rk4) curl B is a forward difference, curl
   E a backward one, and each component of J reaches a face of E through a
   four-point average over its own axis and the axis of that face. For a
   Fourier mode k of the grid, with s_j = 2 sin(k_j h/2)/h, c_j = cos(k_j
   h/2) and C = diag(c), the operator on the staggered amplitudes is
      dB/dt = (di^2 Wci) s x (C ((C (s x B)) x b)),
   a 3 x 3 matrix with one zero eigenvalue (div B) and a pair +-i w, so w^2
   is the sum of its principal 2 x 2 minors. The averages factor c_j vanish
   for k_j h = pi, so the fastest mode is not the grid corner of the
   continuum estimate w = k_par k = 12/h^2 (in di^2 Wci), but
      B0 along an axis:      w_max = 4/h^2 at k = (pi/h, 0, 0), w = 4 cos(phi)/h^2
                             for B0 tilted by phi < 37 deg in a grid plane
      B0 along (1, 1, 1):    w_max = 3/h^2 at k = (pi/2h)(1, 1, 1)
   (the case computes w_max over all modes of its box).

   Setup: periodic 8^3 cells of h = 0.5 di, uniform plasma of frozen ions
   (mass 1e12 m_p), no resistivity, tau Wci = 1.435. A run of phases; each
   phase sets the direction of B0 and n, puts random noise of 1e-6 B0 on
   every B component and follows one Fourier mode of the box:
      the Nyquist mode along x, (pi/h, 0, 0): amplitude |(A_y, A_z)| with
         A = sum over the cells of (-1)^i dB / N^3 (dB_x is its div-B part),
         for B0 in the x-y plane (w = 4 cos(phi)/h^2, an exact rotation of
         (B_y, B_z), so |A| changes by exactly |R| per sub-step);
      the diagonal mode (pi/2h)(1, 1, 1): amplitude |A|, A = sum of
         e^{-i pi (i + j + k)/2} dB / N^3, for B0 along (1, 1, 1).
   A phase ends after 30 steps, or once the mode has grown 1e5 times or
   fallen 1e5 times (the round-off of B0 = 100 G puts a floor at ~1e-7 of
   the start amplitude); then the next one starts.

      phase              n    y      expected
      axis, n = 4        4  2.870  grows (rate 0.83 per step)
      axis, n = 5        5  2.296  decays fast
      tilt 5 deg, n = 4  4  2.859  grows (slower: w = 4 cos(5 deg)/h^2)
      tilt 20 deg, n = 4 4  2.697  decays
      diagonal, n = 4    4  2.153  stable (no mode grows) although the
                                   same n lets the mode along an axis grow
      diagonal, n = 3    3  2.870  grows (w_max = 3/h^2)

   Checks: the rate of every followed mode (log-slope per step) against n
   ln|R(i y)|^2 within 2 % (not in the stable diagonal phase, where the
   projection keeps a constant div-B part); there the rms of dB over the
   box does not grow; the measured rates make n = 5 the smallest stable n
   along an axis, as ceil(w_max tau/(2 * 2 sqrt(2))) says. Reported: the n that
   GridThreshold.Local_CFL and sim/README.md ask for with w = 4/h^2 and
   the margin 1.5/2.8 (7, against the needed 5), and the 19 of the
   continuum bound 12/h^2 that they used before.
]]

local here = debug.getinfo(1, "S").source:match("^@(.*[/\\])") or "./"
package.path = here .. "../../../lib/?.lua;" .. package.path

local plasma    = require("plasma")
local loading   = require("loading")
local callbacks = require("callbacks")
local verify    = require("verify")

verify.start("WHISTLER_SUBSTEPS")

local n0, B0 = 1.0e14, 100.0
local sp = plasma.species{ dens = n0, B = B0 }

local hd    = 0.5                                  -- h / d_i
local h     = hd*sp.di
local N     = 8
local NX    = N + 2
pic_grid.step = h
pic_grid:resize(NX, NX, NX)
pic_parameters.periodic_x = true
pic_parameters.periodic_y = true
pic_parameters.periodic_z = true

local T   = 0.7175                                 -- Wci tau / 2
local tau = 2.0*T/sp.Wci
local amp = 1.0e-6*B0
local P   = 30                                     -- steps per phase at most

------------------------------------------------------------------------
-- The discrete operator: w_max (in Wci) over the modes of the box
------------------------------------------------------------------------
local function cross(a, b)
   return { a[2]*b[3] - a[3]*b[2], a[3]*b[1] - a[1]*b[3], a[1]*b[2] - a[2]*b[1] }
end

local function omega_mode(m, b)                   -- m: mode numbers, b: unit vector
   local s, c = {}, {}
   for j = 1, 3 do
      local a = math.pi*m[j]/N                   -- k_j h / 2
      s[j], c[j] = 2.0*math.sin(a)/hd, math.cos(a)   -- s in 1/d_i
   end
   local M = {}
   for j = 1, 3 do
      local e = { 0.0, 0.0, 0.0 }; e[j] = 1.0
      local J = cross(s, e)
      local CJ = { c[1]*J[1], c[2]*J[2], c[3]*J[3] }
      local E = cross(CJ, b)
      local CE = { c[1]*E[1], c[2]*E[2], c[3]*E[3] }
      M[j] = cross(s, CE)                         -- column j
   end
   local function a(r, q) return M[q][r] end
   local w2 = a(1,1)*a(2,2) - a(1,2)*a(2,1) + a(1,1)*a(3,3) - a(1,3)*a(3,1)
            + a(2,2)*a(3,3) - a(2,3)*a(3,2)
   return math.sqrt(math.max(w2, 0.0))
end

local function omega_max(b)
   local best, arg = 0.0, nil
   for mx = 0, N - 1 do for my = 0, N - 1 do for mz = 0, N - 1 do
      local w = omega_mode({ mx, my, mz }, b)
      if w > best + 1e-12 then best, arg = w, { mx, my, mz } end
   end end end
   return best, arg
end

local function R2(y) return 1.0 - y^6/72.0 + y^8/576.0 end   -- |R(i y)|^2 of RK4

------------------------------------------------------------------------
-- Phases
------------------------------------------------------------------------
local r3 = 1.0/math.sqrt(3.0)
local function tilt(deg) local p = math.rad(deg); return { math.cos(p), math.sin(p), 0.0 } end

local phases = {
   { name = "axis, n = 4",        b = tilt(0),       n = 4, mode = "nyq" },
   { name = "axis, n = 5",        b = tilt(0),       n = 5, mode = "nyq" },
   { name = "tilt 5 deg, n = 4",  b = tilt(5),       n = 4, mode = "nyq" },
   { name = "tilt 20 deg, n = 4", b = tilt(20),      n = 4, mode = "nyq" },
   { name = "diagonal, n = 4",    b = { r3, r3, r3 }, n = 4, mode = "diag", stable = true },
   { name = "diagonal, n = 3",    b = { r3, r3, r3 }, n = 3, mode = "diag" },
}
for _, ph in ipairs(phases) do
   local m = ph.mode == "nyq" and { N/2, 0, 0 } or { N/4, N/4, N/4 }
   ph.w    = omega_mode(m, ph.b)                  -- frequency of the followed mode
   ph.wmax = omega_max(ph.b)
   ph.y    = ph.w*T/ph.n
   ph.rate = ph.n*math.log(R2(ph.y))              -- per step
end

pic_parameters.tau = tau
pic_parameters.time_steps = P*(#phases + 1)       -- one idle phase at the end
pic_parameters.save_time_steps = pic_parameters.time_steps
pic_parameters.save_grid_x_plains = false
pic_parameters.save_grid_y_plains = false
pic_parameters.save_grid_z_plains = false
pic_parameters.push_method    = ParticlePushAlg.Boris
pic_parameters.grid_threshold = GridThreshold.Min_Density
pic_parameters.cfl_severity   = CFLSeverity.Ignore
pic_parameters.dens_cutoff    = 0.05*n0
pic_parameters.resistivity    = 0.0
pic_parameters.field_substeps = phases[1].n
plasma.set_scales(sp)

pic_particle_groups:create_group("ions", 1.0, 1.0e12, Diagnostics.save_grid_values)
local parts = loading.lattice{ group = "ions", dens = n0, d = h/2 }

plasma.write_params("lua_params.txt", {
   {"case", "WHISTLER_SUBSTEPS"}, {"h/di", hd}, {"tau*Wci", 2*T},
   {"cells", N .. "^3 (periodic)"}, {"particles", parts}, {"ion mass", "1e12 m_p (frozen)"},
   {"noise", "1e-6 B0"}, {"phases", #phases},
})

------------------------------------------------------------------------
-- Field set-up and measurement
------------------------------------------------------------------------
local B_bg = { 0.0, 0.0, 0.0 }
local seed = 11
local function reset(b)
   B_bg = { B0*b[1], B0*b[2], B0*b[3] }
   math.randomseed(seed); seed = seed + 1
   for i = 0, NX - 1 do for j = 0, NX - 1 do for k = 0, NX - 1 do
      local cell = pic_grid:at(i, j, k)
      cell.B.x = B_bg[1] + amp*(2*math.random() - 1)
      cell.B.y = B_bg[2] + amp*(2*math.random() - 1)
      cell.B.z = B_bg[3] + amp*(2*math.random() - 1)
   end end end
end

local function measure(mode)
   local re, im = { 0.0, 0.0, 0.0 }, { 0.0, 0.0, 0.0 }
   local rms = 0.0
   for i = 1, N do for j = 1, N do for k = 1, N do
      local B = pic_grid:at(i, j, k).B
      local d = { B.x - B_bg[1], B.y - B_bg[2], B.z - B_bg[3] }
      rms = rms + d[1]^2 + d[2]^2 + d[3]^2
      local p = (mode == "nyq") and math.pi*i or 0.5*math.pi*(i + j + k)
      local cp, sn = math.cos(p), -math.sin(p)
      for q = 1, 3 do re[q] = re[q] + d[q]*cp; im[q] = im[q] + d[q]*sn end
   end end end
   local a2 = 0.0
   for q = (mode == "nyq") and 2 or 1, 3 do a2 = a2 + re[q]^2 + im[q]^2 end
   return math.sqrt(a2)/N^3, math.sqrt(rms/N^3)
end

local idx, step_in, done = 1, 0, false
local trace = verify.series("mode_amplitude", { "phase", "step", "amplitude_over_start", "rms_over_start" })

local function begin(ph)
   pic_parameters.field_substeps = ph.n
   reset(ph.b)
   ph.t, ph.la = { 0 }, {}
   ph.a0, ph.rms0 = measure(ph.mode)
   ph.la[1] = 0.0
   ph.rms_max = 1.0
   trace.add(idx, 0, 1.0, 1.0)
end

reset(phases[1].b)
callbacks.install()
begin(phases[1])

callbacks.on_end(function()
   if done then return end
   local ph = phases[idx]
   step_in = step_in + 1
   local a, rms = measure(ph.mode)
   local ratio = a/ph.a0
   if ratio >= 1.0e-5 then                        -- above the round-off floor (~1e-7)
      table.insert(ph.t, step_in)
      table.insert(ph.la, math.log(ratio))
   end
   ph.rms_max = math.max(ph.rms_max, rms/ph.rms0)
   trace.add(idx, step_in, ratio, rms/ph.rms0)
   if step_in >= P or ratio > 1.0e5 or ratio < 1.0e-5 then
      idx, step_in = idx + 1, 0
      if idx <= #phases then
         begin(phases[idx])
      else
         done = true                              -- idle: stable sub-steps, quiet field
         pic_parameters.field_substeps = 12
         reset(phases[1].b)
      end
   end
end)

callbacks.on_end(verify.at_last_step(function()
   verify.check_true("all phases completed", done)
   local wax = omega_max(tilt(0))
   local wdg, mdg = omega_max({ r3, r3, r3 })
   verify.info(string.format("discrete w_max h^2/(di^2 Wci): B0 along x %.4f, along (1,1,1) %.4f at mode (%d,%d,%d); " ..
      "continuum estimate of Local_CFL 12", wax*hd*hd, wdg*hd*hd, mdg[1], mdg[2], mdg[3]))

   local fits = verify.series("rates", { "phase", "n", "y", "rate_measured", "rate_rk4" })
   for q, ph in ipairs(phases) do
      verify.info(string.format("%-20s w = %.3f Wci (w_max %.3f), y = %.4f, |R|^2 = %.4f",
         ph.name, ph.w, ph.wmax, ph.y, R2(ph.y)))
      if ph.stable then
         verify.info(string.format("%-20s rms dB max/start = %.4f over %d steps", ph.name, ph.rms_max, #ph.t - 1))
         verify.check_true(ph.name .. ": no mode grows (rms max/start <= 1)", ph.rms_max <= 1.0 + 1e-9)
         goto continue   -- the projection keeps its div-B part: no decay rate
      end
      -- the rate from the samples after the start (growing modes: the second half,
      -- where the followed mode has left the noise of the projection behind)
      local t, la = {}, {}
      local first = (ph.rate > 0.0) and math.max(1, math.floor(#ph.t/2)) or 1
      for i = first, #ph.t do table.insert(t, ph.t[i]); table.insert(la, ph.la[i]) end
      if #t >= 2 then
         local g = verify.fit_slope(t, la)
         ph.g = g
         fits.add(q, ph.n, ph.y, g, ph.rate)
         verify.check_close(ph.name .. ": rate per step vs RK4", g, ph.rate, 0.02)
      else
         verify.check_true(ph.name .. ": enough samples for the rate", false)
      end
      ::continue::
   end

   local n_min = math.ceil(wax*T/(2.0*math.sqrt(2.0)))
   verify.check_true(string.format("smallest stable n along an axis: n = 4 grows, n = 5 decays (theory %d)", n_min),
      n_min == 5 and (phases[1].g or -1) > 0.0 and (phases[2].g or 1) < 0.0)
   local n_bound = math.ceil(1.5*(4.0/(hd*hd))*T/2.8)
   local n_cont  = math.ceil(1.5*(12.0/(hd*hd))*T/2.8)
   verify.info(string.format("Local_CFL / README bound (w = 4/h^2, margin 1.5/2.8) asks for n = %d " ..
      "(continuum 12/h^2: %d); stable from n = %d along an axis and n = %d along the diagonal", n_bound, n_cont, n_min,
      math.ceil(wdg*T/(2.0*math.sqrt(2.0)))))
end))
