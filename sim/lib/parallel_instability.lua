--[[
NAME
   parallel_instability - a kinetic instability of waves along B0 in a
   periodic 1-D box, checked against linear theory (linear.lua)

FUNCTIONS
   run(o)   sets up the case; the checks run at the last step

OPTIONS
   o.name           case name (verify.start)
   o.s              polarisation of the unstable mode: +1 right-hand, -1 left-hand
   o.species        { {group=, n=, v=, a=, A=, ppc_1d=, seed=}, ... }
                    n density / n0, v drift / V_A along B0, a = sqrt(2 T_par/m)/V_A,
                    A = T_perp/T_par, ppc_1d particles per cell along each axis;
                    a quiet start: every cell holds the same set of ppc_1d^3
                    thermal velocities (stratified samples of the Gaussian,
                    loading.quiet_maxwellian), so the plasma is periodic with the
                    period of one cell and has no noise at the wavelengths of the
                    box modes; only the seed breaks the symmetry. The 16 flux
                    tubes across the box get interleaved sets, so the modes
                    along x see 16 ppc_1d^3 values of v_x (the resonant tail);
                    tubes = false gives every tube the same set (strictly 1D)
   o.tubes          false: one velocity set for all 16 flux tubes (default: interleaved)
   o.cells          periodic cells along x (B0 = B0 x); the box is 4 x 4 cells across
                    (the engine needs 6 nodes per axis: 4 periodic cells + 2 ghosts)
   o.h              cell size / d_i
   o.m              mode number checked (k d_i = 2 pi m / (cells h))
   o.guess          complex start (linear.C) for the root of mode m
   o.tau            time step * Wci; o.t_end end time * Wci
   o.substeps       field_substeps (RK4 sub-steps of Faraday's law)
   o.seed_amp       seed amplitude / B0 of the circularly polarised mode m
   o.tol_gamma, o.tol_w   relative tolerances of gamma and w_r
   o.relax          true: check that the end state is near marginal stability (the
                    largest growth rate of the box modes for the measured end
                    moments, relative to the start, <= relax_limit, default 0.25);
                    "firehose": check instead that the excess of beta_par - beta_perp
                    over the fluid threshold 2 fell to relax_limit of its start value
                    or below the threshold;
                    "saturation": check that the fluctuation energy sum dB^2 has
                    stopped growing: its growth rate over the last 20 % of the
                    run <= relax_limit times 2 gamma (theory)
   o.anisotropy_drop  with "saturation": also check that T_perp/T_par - 1 of the
                    first species fell to at most this fraction of its start value
   o.momentum       true: check the conservation of the ion momentum along B0
   o.energy_tol     |dW_total| / |dW_B| allowed at the peak of W_B (default 0.2)
   o.window         {lo, hi}: the fit window from lo times the starting |Z_s| to hi
                    times max |Z_s| (default {10, 0.2})
   o.symmetric      true: the plasma has no drift, so the mode m going the other
                    way (-k) grows alike; the seed is linearly polarised (both
                    modes, A0 each) and the growth rate and frequency of the -k
                    mode are checked too
   o.text           extra parameter lines for lua_params.txt

DIAGNOSTICS
   Z_s(t) = sum_x (By - i s Bz) exp(-i k x) / N_x is the amplitude of the
   circularly polarised mode m (arg Z_s = -w_r t, |Z_s| ~ exp(gamma t)).
   The growth rate is the slope of ln|Z_s| over the window where |Z_s| grows
   from 10 times its starting value (the seed has turned into the growing
   eigenmode) to 1/5 of its maximum (before the saturation), w_r the slope
   of -arg Z_s there. With random thermal velocities the noise of a box
   mode is a few 1e-3 B0 and the window is too short for a 10 % check; the
   quiet start keeps the box modes clean, and the seed grows from 1e-4 B0
   over several e-foldings. The same sum with By + i s Bz
   holds the mode of polarisation s going the other way (-k), whose phase
   turns the other way (arg = +w_r t), and a mode of the other polarisation
   going along +k. Every 25 steps the moments of each species (bulk velocity,
   T_par, T_perp) and the energies W_K (ions) and W_B = sum dB^2/8pi (the
   fluctuations) are written to series_moments.csv.

   The electrons are massless and cold: they carry no energy, so
   W_K + W_B is conserved up to the numerical error. It is checked at the
   peak of W_B (the end of the growth); afterwards the scheme damps the
   saturated waves slowly, and the drift of W_total to the end is reported.

   The end state (measured n, v, T_par, T_perp of each species, taken as
   drifting bi-Maxwellians) is fed back into the dispersion relation: its
   largest growth rate over the box modes measures how close the plasma came
   to marginal stability. Each root is followed from the initial state in 20
   steps of the parameters.
]]

local plasma    = require("plasma")
local loading   = require("loading")
local callbacks = require("callbacks")
local em_field  = require("em_field")
local verify    = require("verify")
local linear    = require("linear")

local P = {}

local function moments(gid)
   local N, vx, vy, vz, xx, yy, zz, ke = 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0
   for i = 0, pic_particles.size - 1 do
      local p = pic_particles:at(i)
      if p.group_id == gid and not p.inactive then
         local w, v = p.ni, p.v
         N  = N + w
         vx = vx + w*v.x;      vy = vy + w*v.y;      vz = vz + w*v.z
         xx = xx + w*v.x*v.x;  yy = yy + w*v.y*v.y;  zz = zz + w*v.z*v.z
      end
   end
   vx, vy, vz = vx/N, vy/N, vz/N
   local m = {
      N = N, ux = vx, uy = vy, uz = vz,
      par  = xx/N - vx*vx,                         -- T_par/m
      perp = (yy/N - vy*vy + zz/N - vz*vz)/2,      -- T_perp/m
      v2   = (xx + yy + zz)/N,
      px   = N*vx,
   }
   return m
end

local function lerp_plasma(p0, p1, f)
   local q = { u_e = (1 - f)*p0.u_e + f*p1.u_e, species = {} }
   for j, s0 in ipairs(p0.species) do
      local s1 = p1.species[j]
      table.insert(q.species, { n = s0.n, v = (1 - f)*s0.v + f*s1.v,
                                a = (1 - f)*s0.a + f*s1.a, A = (1 - f)*s0.A + f*s1.A })
   end
   return q
end

-- root of mode k followed from plasma p0 (root w0) to plasma p1
local function track(k, s, p0, p1, w0)
   local w = w0
   for q = 1, 20 do
      local r = linear.parallel_root(k, s, lerp_plasma(p0, p1, q/20), w)
      if r == nil then return nil end
      w = r
   end
   return w
end

function P.run(o)
   verify.start(o.name)

   local n0, B0 = 1.0e14, 100.0
   local sp = plasma.species{ dens = n0, B = B0 }
   local di, VA, Wci = sp.di, sp.VA, sp.Wci
   local s = o.s

   local h  = o.h*di
   local NX = o.cells + 2
   pic_grid.step = h
   pic_grid:resize(NX, 6, 6)
   pic_parameters.periodic_x = true
   pic_parameters.periodic_y = true
   pic_parameters.periodic_z = true

   local Lx = o.cells*o.h                       -- in d_i
   local k  = 2.0*math.pi*o.m/Lx

   -- linear theory of the initial state
   local lin0 = { u_e = 0.0, species = {} }
   for _, q in ipairs(o.species) do
      lin0.u_e = lin0.u_e + q.n*(q.v or 0.0)
      table.insert(lin0.species, { n = q.n, v = q.v or 0.0, a = q.a, A = q.A or 1.0 })
   end
   local w_th = linear.parallel_root(k, s, lin0, o.guess)
   assert(w_th ~= nil and w_th.im > 0, "no unstable root at mode m")

   -- roots of all box modes up to k d_i = 2, continued from mode m both ways
   local mmax = math.floor(2.0*Lx/(2.0*math.pi))
   local roots0 = { [o.m] = w_th }
   for _, dir in ipairs({ -1, 1 }) do
      local w = w_th
      local mm = o.m + dir
      while mm >= 1 and mm <= mmax do
         local r = linear.parallel_root(2.0*math.pi*mm/Lx, s, lin0, w)
         if r == nil then break end
         roots0[mm], w = r, r
         mm = mm + dir
      end
   end
   local disp = verify.series("dispersion", { "k_di", "w_r", "gamma" })
   local g0max, m0max = -math.huge, o.m
   for mm = 1, mmax do
      local r = roots0[mm]
      if r ~= nil then
         disp.add(2.0*math.pi*mm/Lx, r.re, r.im)
         if r.im > g0max then g0max, m0max = r.im, mm end
      end
   end

   -- field: B0 along x plus the seed of mode m with the polarisation s
   -- (symmetric: a linearly polarised seed, which holds the modes going
   -- along +k and -k with the amplitude A0 each)
   em_field.uniform_field(pic_grid, 0.0, 0.0, 0.0, B0, 0.0, 0.0)
   local A0 = o.seed_amp*B0
   for i = 0, NX - 1 do
      local phi = k*i*o.h                        -- By, Bz sit at x = i h
      for j = 0, 5 do
      for kk = 0, 5 do
         local B = pic_grid:at(i, j, kk).B
         if o.symmetric then
            B.y = 2.0*A0*math.cos(phi)
            B.z = 0.0
         else
            B.y = A0*math.cos(phi)
            B.z = -s*A0*math.sin(phi)
         end
      end
      end
   end

   -- particles: drifting bi-Maxwellians on a lattice
   local parts = 0
   local groups = {}
   for idx, q in ipairs(o.species) do
      pic_particle_groups:create_group(q.group, 1.0, 1.0, Diagnostics.save_grid_values)
      local g = loading.gaussian(q.seed or (1000 + 17*idx))
      local spar  = q.a*VA/math.sqrt(2.0)
      local sperp = spar*math.sqrt(q.A or 1.0)
      local vd = (q.v or 0.0)*VA
      local v
      if q.quiet then
         v = loading.quiet_maxwellian(h, q.ppc_1d, { spar, sperp, sperp }, DblVector(vd, 0.0, 0.0),
                                      q.seed or (1000 + 17*idx), (o.tubes ~= false) and { 4, 4 } or nil)
      else
         v = function() return vd + spar*g(), sperp*g(), sperp*g() end
      end
      parts = parts + loading.lattice{ group = q.group, dens = q.n*n0, d = h/q.ppc_1d, v = v }
      table.insert(groups, { q = q, gid = pic_particle_groups:get_group(q.group).id })
   end

   local tau   = o.tau/Wci
   local steps = plasma.steps(o.t_end/o.tau)
   pic_parameters.tau = tau
   pic_parameters.time_steps = steps
   pic_parameters.save_time_steps = steps
   pic_parameters.save_grid_x_plains = false
   pic_parameters.save_grid_y_plains = false
   pic_parameters.save_grid_z_plains = false
   pic_parameters.push_method    = ParticlePushAlg.Boris
   pic_parameters.grid_threshold = GridThreshold.Min_Density
   pic_parameters.dens_cutoff    = 0.05*n0
   pic_parameters.field_substeps = o.substeps or 0
   plasma.set_scales(sp)

   local params = {
      {"case", o.name}, {"h/di", o.h}, {"tau*Wci", o.tau}, {"cells", o.cells .. " x 4 x 4 (periodic)"},
      {"particles", parts}, {"field_substeps", o.substeps or 0},
      {"mode m", o.m}, {"k*di", k}, {"polarisation", s > 0 and "right-hand" or "left-hand"},
      {"theory: w_r/Wci", w_th.re}, {"theory: gamma/Wci", w_th.im},
      {"fastest box mode", m0max}, {"its gamma/Wci", g0max}, {"seed amp/B0", o.seed_amp},
   }
   for _, q in ipairs(o.species) do
      table.insert(params, { q.group .. ": n/n0, v/VA, a/VA, Tperp/Tpar",
         string.format("%g, %g, %g, %g", q.n, q.v or 0.0, q.a, q.A or 1.0) })
   end
   for _, l in ipairs(o.text or {}) do table.insert(params, l) end
   plasma.write_params("lua_params.txt", params)

   -- diagnostics
   local function project()
      local re, im, ro, io_, b2 = 0.0, 0.0, 0.0, 0.0, 0.0
      for i = 1, NX - 2 do
         local c, sn = math.cos(k*i*o.h), math.sin(k*i*o.h)
         for j = 1, 4 do
         for kk = 1, 4 do
            local B = pic_grid:at(i, j, kk).B
            -- (By - i s Bz)(c - i sn) and the opposite polarisation
            re = re + B.y*c - s*B.z*sn;  im = im - s*B.z*c - B.y*sn
            ro = ro + B.y*c + s*B.z*sn;  io_ = io_ + s*B.z*c - B.y*sn
            b2 = b2 + B.y*B.y + B.z*B.z
         end
         end
      end
      local n = 16*(NX - 2)
      return re/n, im/n, ro/n, io_/n, b2/n
   end

   local rec = { t = {}, a = {}, ph = {}, ao = {}, pho = {}, b2 = {} }
   local last, lasto = nil, nil
   local mode = verify.series("mode", { "t_Wci", "Z_B0", "Zopp_B0", "dB2_B02" })
   local cols = { "t_Wci", "W_K", "W_B", "W_total" }
   for _, g in ipairs(groups) do
      for _, c in ipairs({ "u", "Tpar", "Tperp" }) do table.insert(cols, g.q.group .. "_" .. c) end
   end
   local mom = verify.series("moments", cols)
   local cellV = h*h*h
   local first_W, last_W, peak_W, first_m, last_m = nil, nil, nil, nil, nil

   local function energies()
      local WK, all = 0.0, {}
      for _, g in ipairs(groups) do
         local m = moments(g.gid)
         WK = WK + 0.5*sp.mi*m.N*m.v2
         table.insert(all, m)
      end
      local WB = 0.0
      for i = 1, NX - 2 do
      for j = 1, 4 do
      for kk = 1, 4 do
         local B = pic_grid:at(i, j, kk).B
         WB = WB + ((B.x - B0)^2 + B.y*B.y + B.z*B.z)/(8.0*math.pi)*cellV
      end
      end
      end
      return WK, WB, all
   end

   local function sample()
      local t = pic_parameters.current_time_step*o.tau
      local re, im, ro, io_, b2 = project()
      local a, ao = math.sqrt(re*re + im*im), math.sqrt(ro*ro + io_*io_)
      local function unwrap(prev, ph)
         if prev == nil then return { raw = ph, phase = ph } end
         local d = ph - prev.raw
         while d >  math.pi do d = d - 2*math.pi end
         while d < -math.pi do d = d + 2*math.pi end
         return { raw = ph, phase = prev.phase + d }
      end
      last  = unwrap(last, math.atan(im, re))
      lasto = unwrap(lasto, math.atan(io_, ro))
      table.insert(rec.t, t); table.insert(rec.a, a)
      table.insert(rec.ph, last.phase); table.insert(rec.ao, ao)
      table.insert(rec.pho, lasto.phase); table.insert(rec.b2, b2)
      mode.add(t, a/B0, ao/B0, b2/(B0*B0))
   end

   local W_scale = 0.5*sp.mi*n0*16*(NX - 2)*cellV*VA*VA   -- W of n0 at V_A over the box
   local function sample_moments()
      local t = pic_parameters.current_time_step*o.tau
      local WK, WB, all = energies()
      local row = { t, WK/W_scale, WB/W_scale, (WK + WB)/W_scale }
      for _, m in ipairs(all) do
         table.insert(row, m.ux/VA)
         table.insert(row, m.par/(VA*VA))
         table.insert(row, m.perp/(VA*VA))
      end
      mom.add(table.unpack(row))
      last_W, last_m = { K = WK, B = WB, t = t }, all
      if first_W == nil then first_W, first_m = last_W, all end
      if peak_W == nil or WB > peak_W.B then peak_W = last_W end
   end

   callbacks.install()
   sample()
   sample_moments()
   callbacks.on_end(function()
      local n = pic_parameters.current_time_step
      if n % 5 == 0 then sample() end
      if n % 25 == 0 then sample_moments() end
   end)
   callbacks.on_end(verify.at_last_step(function()
      local win = o.window or { 10.0, 0.2 }
      -- the window of a series a: from the last crossing of lo before the
      -- first crossing of hi
      local function window(a, ph, label)
         local amax, imax = 0.0, 1
         for i = 1, #a do if a[i] > amax then amax, imax = a[i], i end end
         local lo, hi = win[1]*a[1], win[2]*amax
         local i_hi = imax
         for i = 1, imax do if a[i] >= hi then i_hi = i; break end end
         local i_lo = 1
         for i = i_hi, 1, -1 do if a[i] <= lo then i_lo = i; break end end
         local t, y, p = {}, {}, {}
         for i = i_lo + 1, i_hi - 1 do
            table.insert(t, rec.t[i]); table.insert(y, math.log(a[i])); table.insert(p, ph[i])
         end
         verify.info(string.format("%s saturates at |Z|/B0 = %.4f (t*Wci = %.1f); fit window t*Wci = %.1f .. %.1f (%d samples)",
                                   label, amax/B0, rec.t[imax], t[1] or 0.0, t[#t] or 0.0, #t))
         return t, y, p
      end
      local t, y, p = window(rec.a, rec.ph, string.format("mode m = %d", o.m))
      if #t < 10 then
         verify.check("samples missing in the linear window", 10 - #t, 0)
         return
      end
      local g = verify.fit_slope(t, y)
      local w = -verify.fit_slope(t, p)
      local tm, ym = 0.0, 0.0
      for i = 1, #t do tm = tm + t[i]; ym = ym + y[i] end
      tm, ym = tm/#t, ym/#t
      local fit = verify.series("growth", { "t_Wci", "fit_B0", "theory_B0" })
      for i = 1, #t do
         fit.add(t[i], math.exp(ym + g*(t[i] - tm))/B0, math.exp(ym + w_th.im*(t[i] - tm))/B0)
      end
      verify.info(string.format("mode m = %d: gamma = %.4f (theory %.4f), w_r = %.4f (theory %.4f)",
                                o.m, g, w_th.im, w, w_th.re))
      verify.check_close("gamma / Wci vs linear theory", g, w_th.im, o.tol_gamma or 0.1)
      verify.check_close("w_r / Wci vs linear theory", w, w_th.re, o.tol_w or 0.1)
      if o.symmetric then
         -- the same polarisation going along -k: arg grows as +w_r t
         local to, yo, po = window(rec.ao, rec.pho, "mode m going along -k")
         if #to < 10 then
            verify.check("-k mode: samples missing in the linear window", 10 - #to, 0)
            return
         end
         local gb = verify.fit_slope(to, yo)
         local wb = verify.fit_slope(to, po)
         verify.info(string.format("mode m going along -k: gamma = %.4f, w_r = %.4f (from +arg)", gb, wb))
         verify.check_close("-k mode: gamma / Wci vs linear theory", gb, w_th.im, o.tol_gamma or 0.1)
         verify.check_close("-k mode: w_r / Wci (same polarisation)", wb, w_th.re, o.tol_w or 0.1)
      end

      -- energy exchange up to the peak of W_B
      local dK, dB = peak_W.K - first_W.K, peak_W.B - first_W.B
      verify.info(string.format("energy / W(n0, V_A) at the peak of W_B (t*Wci = %.1f): dW_K = %.4g, dW_B = %.4g, dW_total = %.4g",
                                peak_W.t, dK/W_scale, dB/W_scale, (dK + dB)/W_scale))
      verify.info(string.format("W_total / W(n0, V_A): %.5g at the start, %.5g at the peak, %.5g at the end",
                                (first_W.K + first_W.B)/W_scale, (peak_W.K + peak_W.B)/W_scale,
                                (last_W.K + last_W.B)/W_scale))
      verify.check("|dW_K + dW_B| / dW_B (energy conserved)", (dK + dB)/dB, o.energy_tol or 0.2)

      -- the end state
      local lin1 = { u_e = 0.0, species = {} }
      for j, mm in ipairs(last_m) do
         local q, m0 = o.species[j], first_m[j]
         local a1 = math.sqrt(2.0*mm.par)/VA
         local A1 = mm.perp/mm.par
         verify.info(string.format("%s: u/VA %.3f -> %.3f, Tpar/(m VA^2) %.4f -> %.4f, Tperp/Tpar %.3f -> %.3f",
                                   q.group, m0.ux/VA, mm.ux/VA, m0.par/VA^2, mm.par/VA^2,
                                   m0.perp/m0.par, A1))
         table.insert(lin1.species, { n = q.n, v = mm.ux/VA, a = a1, A = A1 })
         lin1.u_e = lin1.u_e + q.n*mm.ux/VA
      end
      if o.relax == "firehose" then
         -- the fluid threshold of the parallel firehose: beta_par - beta_perp = 2
         local function excess(ms)
            local d = 0.0
            for _, mm in ipairs(ms) do d = d + 2.0*mm.N/(n0*16*(NX - 2)*cellV)*(mm.par - mm.perp)/(VA*VA) end
            return d - 2.0
         end
         local e0, e1 = excess(first_m), excess(last_m)
         verify.info(string.format("beta_par - beta_perp - 2: start %.4f, end %.4f", e0, e1))
         -- one-sided: an end state below the threshold (stable) passes
         verify.check("end state: excess over the firehose threshold / its start value", math.max(e1/e0, 0.0), o.relax_limit or 0.25)
      elseif o.relax == "saturation" then
         local ts, ys = {}, {}
         local t_end = rec.t[#rec.t]
         for i = 1, #rec.t do
            if rec.t[i] >= 0.8*t_end then
               table.insert(ts, rec.t[i]); table.insert(ys, math.log(rec.b2[i]))
            end
         end
         local gs = verify.fit_slope(ts, ys)
         verify.info(string.format("growth rate of sum dB^2 over t*Wci = %.1f .. %.1f: %.4f (linear phase 2 gamma = %.4f)",
                                   ts[1], t_end, gs, 2.0*w_th.im))
         -- one-sided: a decay after the saturation passes
         verify.check("end state: growth of dB^2 / 2 gamma (saturated)", math.max(gs, 0.0)/(2.0*w_th.im), o.relax_limit or 0.25)
         if o.anisotropy_drop then
            local A0 = first_m[1].perp/first_m[1].par
            local A1 = last_m[1].perp/last_m[1].par
            verify.check(string.format("end state: (A - 1)/(A0 - 1) of %s (relaxed)", o.species[1].group),
                         (A1 - 1.0)/(A0 - 1.0), o.anisotropy_drop)
         end
      elseif o.relax then
         local g1max, m1max = -math.huge, nil
         for mm, r in pairs(roots0) do
            local r1 = track(2.0*math.pi*mm/Lx, s, lin0, lin1, r)
            if r1 ~= nil and r1.im > g1max then g1max, m1max = r1.im, mm end
         end
         verify.info(string.format("largest growth rate of the box modes: start %.4f (m = %d), end %.4f (m = %s)",
                                   g0max, m0max, g1max, tostring(m1max)))
         verify.check("end state: gamma_max / gamma_max(start) (relaxed)", g1max/g0max, o.relax_limit or 0.25)
      end
      if o.momentum then
         local p0, p1 = 0.0, 0.0
         for j = 1, #last_m do p0 = p0 + first_m[j].px; p1 = p1 + last_m[j].px end
         local pb = math.abs(first_m[#first_m].px)
         verify.check("|d(ion momentum along B0)| / beam momentum", (p1 - p0)/pb, 0.01)
      end
      verify.check("lost particles", parts - pic_particles:active_count(), 0)
   end))
end

return P
