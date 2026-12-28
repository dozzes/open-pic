--[[
NAME
   shock

FUNCTIONS
   rankine_hugoniot(U, theta, beta, gamma) -> r, u1, bt2, w2, p2
                       MHD fast-shock jump of a piston-driven shock (normalised units)
   run(o)              a quasi-1D piston-driven shock that checks itself (see below)

NOTES
   Setup. A uniform flow (n0, U along x, Maxwellian ions of beta_i,
   isothermal electrons of beta_e) carries B0 = B0 (cos theta, 0, sin theta)
   and E = (0, U B0 sin(theta)/c, 0) into a reflecting wall at x_max. The
   plasma piled up at the wall comes to rest along x and a fast shock runs
   upstream with speed V_s. The flow enters through x_min (inflow_x); y and z
   are periodic with 4 x 4 cells. In the shock frame the upstream flows in
   with u1 = U + V_s. theta is the angle between B and the shock normal x.

   Units in this module: n0 = 1, VA = 1, B0 = 1, Wci = 1, lengths in di,
   pressures in n0 mi VA^2 (so B^2/8pi -> b^2/2, B^2/4pi -> b^2).

   Rankine-Hugoniot from the measured fluxes. The run tracks the shock (where
   the density first exceeds (1 + r_RH)/2 over `detect` di), fits V_s over
   the second half of the run, and averages the ion moments (from the
   particles) and B over a downstream window [shock + down_gap, wall -
   wall_gap] at every sample of the second half. In the shock frame these
   fluxes must equal the upstream ones (known exactly from the inflow):

      mass                  n (u_x + V_s)
      normal momentum       sum m (v_x + V_s)^2 / vol + n k Te + (b_y^2 + b_z^2)/2
      tangential momentum   sum m (v_x + V_s) v_t / vol - b_x b_t     (t = y, z)
      tangential E          E_y + V_s B_z/c, E_z - V_s B_y/c (the grid E; the ion-moment
                            form (u_x + V_s) b_t - b_x u_t, without the Hall term, is reported)

   These need no closure: the momentum flux uses the full ion stress P_xx
   from the particles, the electrons are isothermal (p_e = n k Te). The
   energy flux is not checked: the isothermal electrons and the cell
   resistivity do not conserve energy. The MHD jump (gamma = 5/3, from
   rankine_hugoniot) is reported for comparison and sizes the box.

   Shock structure (optional checks, o.expect):
      overshoot        mean peak |B| near the ramp / downstream |B|
      reflected        density of ions moving upstream in the shock frame
                       (v_x + V_s < 0) just in front of the ramp, n0 units
      foot             extent of those ions in front of the ramp, against
                       the specular-reflection turning distance
                       0.68 u1 sin^2(theta)/Wci (Woods 1971; Gosling & Thomsen 1985).
                       Holds only if the ions really reflect specularly
      reference        the shock against an independent code
                       (tools/hybrid_shock_1d.py): V_s, |B| downstream, overshoot,
                       ramp width, mean shock-frame velocity of the ions moving
                       upstream within 1 di in front of the ramp, and how far
                       in front of the ramp they get (> 0.01 n0)
      ramp             ramp width (B2 - B1)/max|dB/dx|, di
      precursor        wavenumber of the standing whistler in front of the
                       ramp (power peak of b_y) against cold Hall-MHD with
                       omega = k u1 (standing in the shock frame):
                         (w^2 - k^2 c^2)(w^2 - k^2) = w^2 k^4 c^2, c = cos(theta)
                         -> k^2 = (u1^2 - c^2)(u1^2 - 1)/(u1^2 c^2)
      backstream       density of upstream-moving ions far in front of the
                       shock (quasi-parallel: diffuse ions), n0 units
      upstream_waves   rms of the transverse dB there, B0 units

   Output: monitor.txt, shock.txt (t, distance of the shock from the wall),
   profiles.txt (y-z averaged n, b, u, reflected density at 6 times), the
   series for the verification page and the report.

   o.name          case name
   o.theta         angle between B and the shock normal x, degrees
   o.U             inflow (piston) speed in the wall frame, VA
   o.beta_i        upstream ion beta (Maxwellian), o.beta_e electron beta (isothermal)
   o.h             cell, di;  o.L  box length along x, di
   o.t_end         run time, 1/Wci
   o.ppc_side      particles per cell side (default 3: 27 per cell)
   o.alpha         cell resistivity (plasma.cell_resistivity), default 0.05
   o.wall_alpha    the same for the three cell layers at the piston wall, default
                   0.25 (the ions piled up at an oblique wall drive a grid Hall mode)
   o.B_max         largest |B| expected, B0 (default 2.5 r_RH): time step
   o.substeps      field_substeps (default from the grid whistler at B_max)
   o.samples       samples over the run (default 80)
   o.avg_from      averaging starts at this fraction of t_end (default 0.5)
   o.detect        width of the shock detection window, di (default 2)
   o.down_gap, o.wall_gap   downstream window, di (default 4 and 3)
   o.down_frac     the window ends at most this fraction of the shock-wall distance
                   behind the shock (default 1): with an oblique field the Hall term
                   turns B out of the coplanarity plane at the piston wall, and the
                   rotation spreads from it at the intermediate speed Bx/sqrt(n2)
   o.one_d         true: a strictly one-dimensional shock, for the comparison with a 1D
                   code. n and U are replaced by their y-z averages after every deposit,
                   B and the E that pushes the ions (the deposit of
                   momentum_conserving_E) at every step. Without it the 4 x 4 row
                   carries waves along B that a 1D code has not: the ripple of B
                   behind the shock is ~0.4 B0 and the ions gain a parallel temperature
   o.tol           relative tolerances { mass, momentum, tangential, efield },
                   inflow (density and E_y just behind the inflow plane, default 0.02)
   o.setup(sp)     optional: called after the parameters are set (overrides)
   o.expect        { overshoot = min, reflected = min, foot = rel. tol, ramp = max di,
                     reference = { V_s, B2, overshoot, ramp, vx, vy = { value, rel. tol },
                                   reach = max di },
                     precursor = { window = di, tol = rel },
                     backstream = min, upstream_waves = min, upstream = {d1, d2} di }
]]

local plasma    = require("plasma")
local loading   = require("loading")
local callbacks = require("callbacks")
local monitor   = require("monitor")
local em_field  = require("em_field")
local verify    = require("verify")

local P = {}

-- Downstream state for the compression r, upstream speed u1 (shock frame),
-- b1 = (cos th, 0, sin th), p1 = beta/2; residual of the energy flux.
local function rh_state(r, u1, th, beta, gamma)
   local bn, bt1 = math.cos(th), math.sin(th)
   local p1 = 0.5*beta
   local u2 = u1/r
   local bt2 = bt1*(u1*u1 - bn*bn)/(u1*u2 - bn*bn)
   local w2 = bn*(bt2 - bt1)/u1
   local p2 = p1 + u1*u1*(1.0 - 1.0/r) + 0.5*(bt1*bt1 - bt2*bt2)
   local g1 = gamma/(gamma - 1.0)
   local e1 = u1*(0.5*u1*u1 + g1*p1) + bt1*bt1*u1
   local e2 = u1*(0.5*(u2*u2 + w2*w2) + g1*p2/r) + bt2*bt2*u2 - w2*bt2*bn
   return e2 - e1, bt2, w2, p2
end

--[[
   Fast shock driven by a piston (wall) at speed U into the upstream: the
   downstream is at rest along x, u1 (1 - 1/r) = U. Returns the compression
   r, the shock-frame upstream speed u1 (= M_A), the downstream tangential
   b (b1 = 1), the downstream tangential velocity and pressure. Scans r from
   the strong-shock limit down to 1 and keeps the fast branch (u1 u2 > b_n^2).
]]
function P.rankine_hugoniot(U, theta_deg, beta, gamma)
   local th = math.rad(theta_deg)
   local bn = math.cos(th)
   local function f(r)
      local u1 = U*r/(r - 1.0)
      if u1*u1/r <= bn*bn then return nil end
      return (rh_state(r, u1, th, beta, gamma))
   end
   local r_max = (gamma + 1.0)/(gamma - 1.0)
   local n = 4000
   local prev_r, prev_f = nil, nil
   for m = 1, n - 1 do
      local r = r_max - (r_max - 1.0)*m/n
      local fr = f(r)
      if fr ~= nil and prev_f ~= nil and prev_f*fr <= 0.0 then
         local lo, hi, flo = r, prev_r, fr
         for _ = 1, 100 do
            local mid = 0.5*(lo + hi)
            local fm = f(mid)
            if fm*flo <= 0.0 then hi = mid else lo, flo = mid, fm end
         end
         local rr = 0.5*(lo + hi)
         local u1 = U*rr/(rr - 1.0)
         local _, bt2, w2, p2 = rh_state(rr, u1, th, beta, gamma)
         return rr, u1, bt2, w2, p2
      end
      prev_r, prev_f = r, fr
   end
   return nil
end

-- Cold Hall-MHD whistler standing in the shock frame (k along the normal).
function P.precursor_k(u1, theta_deg)
   local c = math.cos(math.rad(theta_deg))
   local k2 = (u1*u1 - c*c)*(u1*u1 - 1.0)/(u1*u1*c*c)
   return (k2 > 0.0) and math.sqrt(k2) or nil
end

-- Replaces a vector field (or NP) by its average over the ny x nz inner cells
-- of every y-z layer, ghost cells included.
local function average_yz(grid, field)
   local ny, nz = grid:size_y(), grid:size_z()
   local cnt = (ny - 2)*(nz - 2)
   for i = 0, grid:size_x() - 1 do
      local x, y, z = 0.0, 0.0, 0.0
      for j = 1, ny - 2 do
         for k = 1, nz - 2 do
            local v = grid:at(i, j, k)[field]
            if field == "NP" then x = x + v
            else x, y, z = x + v.x, y + v.y, z + v.z end
         end
      end
      x, y, z = x/cnt, y/cnt, z/cnt
      for j = 0, ny - 1 do
         for k = 0, nz - 1 do
            local c = grid:at(i, j, k)
            if field == "NP" then c.NP = x
            else local v = c[field]; v.x, v.y, v.z = x, y, z end
         end
      end
   end
end

local function mean(t)
   if #t == 0 then return 0.0/0.0 end
   local s = 0.0
   for _, v in ipairs(t) do s = s + v end
   return s/#t
end

function P.run(o)
   verify.start(o.name)
   local n0, B0 = 1.0e14, 100.0
   local sp = plasma.species{ dens = n0, B = B0 }
   local di, VA, Wci = sp.di, sp.VA, sp.Wci

   local th = math.rad(o.theta)
   local cth, sth = math.cos(th), math.sin(th)
   local h = o.h*di
   local NX = math.floor(o.L/o.h + 0.5) + 2
   local NY, NZ = 6, 6
   pic_grid.step = h
   pic_grid:resize(NX, NY, NZ)
   pic_parameters.periodic_y     = true
   pic_parameters.periodic_z     = true
   pic_parameters.reflect_x_high = true

   local U = o.U*VA
   em_field.uniform_field(pic_grid, 0.0, U*B0*sth/plasma.c, 0.0, B0*cth, 0.0, B0*sth)

   local beta_i, beta_e = o.beta_i or 0.0, o.beta_e or 0.0
   local r_rh, u1_rh, bt2_rh, w2_rh = P.rankine_hugoniot(o.U, o.theta, beta_i + beta_e, 5.0/3.0)
   assert(r_rh ~= nil, "shock: no fast-shock Rankine-Hugoniot solution for these parameters")
   local Vs_rh = u1_rh - o.U

   local Te = plasma.Te_of_beta(sp, beta_e)
   if Te > 0.0 then plasma.isothermal_electrons(sp, Te) end
   local vth = VA*math.sqrt(0.5*beta_i)

   local x1, x2 = loading.domain(pic_grid)
   local side = o.ppc_side or 3
   local d = h/side
   pic_particle_groups:create_group("flow", 1.0, 1.0, Diagnostics.save_grid_values)
   local vfun = (vth > 0.0) and loading.maxwellian(vth, 4242, DblVector(U, 0.0, 0.0)) or nil
   local parts = loading.lattice{ group = "flow", dens = n0, d = d, v = vfun or DblVector(U, 0.0, 0.0) }
   local inj = loading.inflow_x{ group = "flow", dens = n0, d = d, vx = U, x_front = x1 + 0.5*d, v = vfun }

   -- Time step: particle CFL with the reflected ions (|v| ~ 2 u1 + 4 vth in
   -- the wall frame) and gyration at B_max; the grid whistler by substeps.
   local B_max = (o.B_max or 2.5*r_rh)
   local V_max = (2.0*u1_rh + 4.0*math.sqrt(0.5*beta_i))*VA
   local tau = 0.5*math.min(0.5*h/V_max, 0.1/(Wci*B_max))
   local w_grid = 3.0*(math.pi/o.h)^2*B_max*Wci          -- grid whistler, n = n0
   local substeps = o.substeps or math.max(1, math.ceil(w_grid*tau/4.5))
   local steps = plasma.steps(o.t_end/(Wci*tau))
   local t_end = steps*tau*Wci                  -- 1/Wci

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
   pic_parameters.resistivity    = plasma.cell_resistivity(sp, h, o.alpha or 0.05)
   pic_parameters.wall_resistivity = plasma.cell_resistivity(sp, h, o.wall_alpha or 0.25)
   pic_parameters.Spitzer_Te_ref = 0.0
   pic_parameters.field_substeps = substeps
   pic_parameters.momentum_conserving_E = true
   plasma.set_scales(sp)
   if o.setup ~= nil then o.setup(sp) end

   plasma.write_params("lua_params.txt", {
      {"case", o.name}, {"theta_Bn (deg)", o.theta}, {"h/di", o.h},
      {"grid", NX .. "x" .. NY .. "x" .. NZ}, {"tau*Wci", tau*Wci}, {"field_substeps", substeps},
      {"steps", steps}, {"t_end*Wci", t_end},
      {"U/VA (wall frame)", o.U}, {"beta_i", beta_i}, {"beta_e (isothermal)", beta_e},
      {"MHD RH r (gamma 5/3)", r_rh}, {"MHD RH M_A", u1_rh}, {"MHD RH V_s/VA", Vs_rh},
      {"MHD RH B2t/B1t", bt2_rh/sth}, {"particles", parts},
   })

   if o.one_d then
      assert(pic_parameters.time_centered_push, "shock: one_d needs time_centered_push")
      local bc = callbacks.nonperturbed
      local push = false      -- the first E of a step pushes the ions, the others advance B
      callbacks.install{
         NP = function(grid) bc.NP(grid); average_yz(grid, "NP") end,
         UP = function(grid) bc.UP(grid); average_yz(grid, "UP") end,
         EF = function(grid)
            bc.EF(grid)
            if push then average_yz(grid, "E") end
            push = false
         end,
      }
      callbacks.on_begin(function() average_yz(pic_grid, "B"); push = true end)
   else
      callbacks.install()
   end
   callbacks.on_end(function() inj:step() end)
   monitor.install{ sp = sp, every = math.max(1, math.floor(steps/50)) }

   -- Sampling ------------------------------------------------------------
   local nb = NX - 2
   local vol = h*(NY - 2)*(NZ - 2)*h*h
   local i_wall = nb
   local every = math.max(1, math.floor(steps/(o.samples or 80)))
   local t_avg = (o.avg_from or 0.5)*t_end
   local detect = math.max(2, math.floor((o.detect or 2.0)/o.h + 0.5))
   local thr = 0.5*(1.0 + r_rh)
   local i_down = math.ceil((o.down_gap or 4.0)/o.h)
   local i_wgap = math.ceil((o.wall_gap or 3.0)/o.h)
   local ex = o.expect or {}
   local up1, up2 = 5.0, 25.0
   if ex.upstream ~= nil then up1, up2 = ex.upstream[1], ex.upstream[2] end
   local prec = ex.precursor
   local NU, ND = math.floor(12.0/o.h), math.floor(8.0/o.h)

   local n_samples = 0
   local track_t, track_x = {}, {}
   local refl_v = { w = 0.0, vx = 0.0, vy = 0.0, vz = 0.0, xmax = {} }
   local D = {}            -- downstream window means, one table per sample
   local In = { n = 0.0, bz = 0.0, ey = 0.0, cnt = 0 }   -- the flow behind the inflow plane
   local i_in = math.max(4, math.ceil(5.0/o.h))
   local peaks, grads, waves, backs = {}, {}, {}, {}
   local rel_nr, rel_b, rel_cnt = {}, {}, 0
   for m = -NU, ND do rel_nr[m], rel_b[m] = 0.0, 0.0 end
   local ks, pk = {}, {}
   if prec ~= nil then
      for m = 0, 400 do
         local k = 0.3 + m*0.02
         if k > 0.8*math.pi/o.h then break end
         table.insert(ks, k); table.insert(pk, 0.0)
      end
   end

   local fs = io.open("shock.txt", "w")
   fs:write("# t*Wci  shock distance from the wall [di]  x_shock [di]\n")
   local fp = io.open("profiles.txt", "w")
   fp:write("# x/di  n/n0  |B|/B0  By/B0  Bz/B0  Ux/VA  n_reflected/n0   (y-z averages; blocks at 6 times)\n")
   local s_track = verify.series("shock_track", { "t_Wci", "distance_di" })
   local s_prof = nil

   local function vs_now(t)
      local tt, xx = {}, {}
      for m = 1, #track_t do
         if track_t[m] >= 0.25*t_end then table.insert(tt, track_t[m]); table.insert(xx, track_x[m]) end
      end
      if #tt >= 4 then
         local v = -verify.fit_slope(tt, xx)
         if v > 0.0 then return v end
      end
      return Vs_rh
   end

   local function sample(step)
      local t = step*tau*Wci                         -- 1/Wci
      local vs = vs_now(t)
      local w, nvx, nvy, nvz, mxx, mxy, mxz, nr = {}, {}, {}, {}, {}, {}, {}, {}
      local rvx, rvy, rvz = {}, {}, {}
      for i = 1, nb do
         w[i], nvx[i], nvy[i], nvz[i], mxx[i], mxy[i], mxz[i], nr[i] = 0, 0, 0, 0, 0, 0, 0, 0
         rvx[i], rvy[i], rvz[i] = 0, 0, 0
      end
      for q = 0, pic_particles.size - 1 do
         local p = pic_particles:at(q)
         if not p.inactive then
            local i = math.floor(p.r.x/h)
            if i >= 1 and i <= nb then
               local v, ni = p.v, p.ni
               local vx, vy, vz = v.x/VA, v.y/VA, v.z/VA
               w[i] = w[i] + ni
               nvx[i], nvy[i], nvz[i] = nvx[i] + ni*vx, nvy[i] + ni*vy, nvz[i] + ni*vz
               mxx[i], mxy[i], mxz[i] = mxx[i] + ni*vx*vx, mxy[i] + ni*vx*vy, mxz[i] + ni*vx*vz
               if vx + vs < 0.0 then
                  nr[i] = nr[i] + ni
                  rvx[i], rvy[i], rvz[i] = rvx[i] + ni*(vx + vs), rvy[i] + ni*vy, rvz[i] + ni*vz
               end
            end
         end
      end
      local s = 1.0/(vol*n0)
      local n, bx, by, bz, bm, ex, ey, ez = {}, {}, {}, {}, {}, {}, {}, {}
      local e_unit = VA*B0/plasma.c
      local cnt = (NY - 2)*(NZ - 2)
      for i = 1, nb do
         n[i] = w[i]*s
         nvx[i], nvy[i], nvz[i] = nvx[i]*s, nvy[i]*s, nvz[i]*s
         mxx[i], mxy[i], mxz[i], nr[i] = mxx[i]*s, mxy[i]*s, mxz[i]*s, nr[i]*s
         local sx, sy, sz, sex, sey, sez = 0.0, 0.0, 0.0, 0.0, 0.0, 0.0
         for j = 1, NY - 2 do
            for k = 1, NZ - 2 do
               local cell = pic_grid:at(i, j, k)
               local c0, c1 = cell.B, pic_grid:at(i + 1, j, k).B
               local E = cell.E
               sx = sx + c0.x
               sy = sy + 0.5*(c0.y + c1.y)
               sz = sz + 0.5*(c0.z + c1.z)
               sex, sey, sez = sex + E.x, sey + E.y, sez + E.z
            end
         end
         bx[i], by[i], bz[i] = sx/cnt/B0, sy/cnt/B0, sz/cnt/B0
         ex[i], ey[i], ez[i] = sex/cnt/e_unit, sey/cnt/e_unit, sez/cnt/e_unit
         bm[i] = math.sqrt(bx[i]^2 + by[i]^2 + bz[i]^2)
      end

      local i_sh = nil
      for i = 3, nb - detect do
         local sn = 0.0
         for m = i, i + detect - 1 do sn = sn + n[m] end
         if sn/detect > thr then i_sh = i; break end
      end

      n_samples = n_samples + 1
      local snap = (n_samples % math.max(1, math.floor((o.samples or 80)/5)) == 0) or step == steps
      if snap then
         fp:write(string.format("# t*Wci = %.3f\n", t))
         for i = 1, nb do
            local u = (n[i] > 0.0) and nvx[i]/n[i] or 0.0
            fp:write(string.format("%7.2f %8.4f %8.4f %8.4f %8.4f %8.4f %8.4f\n",
               (i + 0.5)*o.h, n[i], bm[i], by[i], bz[i], u, nr[i]))
         end
         fp:write("\n")
         fp:flush()
      end
      if step == steps then
         s_prof = verify.series("shock_profile", { "x_di", "n", "B", "By", "n_reflected" })
         for i = 1, nb do s_prof.add((i + 0.5)*o.h, n[i], bm[i], by[i], nr[i]) end
      end

      if i_sh == nil then return end
      local x_sh = i_sh*o.h
      if step == steps then
         -- ion phase space and the cross-shock potential around the ramp
         local fph = io.open("phase_space.txt", "w")
         fph:write("# x - x_shock [di]  shock-frame vx, vy, vz [VA]  (t*Wci = " ..
            string.format("%.3f", t) .. ")\n")
         for q = 0, pic_particles.size - 1 do
            local p = pic_particles:at(q)
            local xr = p.r.x/di - x_sh
            if not p.inactive and xr > -12.0 and xr < 6.0 then
               fph:write(string.format("%8.3f %8.3f %8.3f %8.3f\n", xr, p.v.x/VA + vs, p.v.y/VA, p.v.z/VA))
            end
         end
         fph:close()
         local fr = io.open("ramp_fields.txt", "w")
         fr:write("# x - x_shock [di]  n/n0  |B|/B0  Ex [VA B0/c]  e phi/(m VA^2) from the far upstream\n")
         local phi = 0.0
         for i = 1, nb do
            phi = phi - ex[i]*o.h
            fr:write(string.format("%8.3f %8.4f %8.4f %9.5f %9.4f\n", (i + 0.5)*o.h - x_sh, n[i], bm[i], ex[i], phi))
         end
         fr:close()
      end
      local dist = (i_wall + 1)*o.h - x_sh
      if t >= 1.5 and dist > 3.0 then
         table.insert(track_t, t); table.insert(track_x, x_sh)
         fs:write(string.format("%8.3f %8.3f %8.3f\n", t, dist, x_sh)); fs:flush()
         s_track.add(t, dist)
      end
      if t < t_avg then return end

      for i = 2, i_in do
         In.n, In.bz, In.ey, In.cnt = In.n + n[i], In.bz + bz[i], In.ey + ey[i], In.cnt + 1
      end

      -- downstream window
      local a, b = i_sh + i_down, i_wall - i_wgap
      if o.down_frac ~= nil then b = math.min(b, i_sh + math.floor(o.down_frac*(i_wall - i_sh))) end
      if b - a + 1 >= 3 then
         local S = { n = 0, nvx = 0, nvy = 0, nvz = 0, mxx = 0, mxy = 0, mxz = 0, bt2 = 0,
                     bx = 0, by = 0, bz = 0, bm = 0, bxbz = 0, bxby = 0,
                     uxbz = 0, bxuz = 0, uxby = 0, bxuy = 0, ey = 0, ez = 0 }
         local m = 0
         for i = a, b do
            local ux, uy, uz = nvx[i]/n[i], nvy[i]/n[i], nvz[i]/n[i]
            S.n, S.nvx, S.nvy, S.nvz = S.n + n[i], S.nvx + nvx[i], S.nvy + nvy[i], S.nvz + nvz[i]
            S.mxx, S.mxy, S.mxz = S.mxx + mxx[i], S.mxy + mxy[i], S.mxz + mxz[i]
            S.bt2 = S.bt2 + 0.5*(by[i]^2 + bz[i]^2)
            S.bx, S.by, S.bz, S.bm = S.bx + bx[i], S.by + by[i], S.bz + bz[i], S.bm + bm[i]
            S.bxbz, S.bxby = S.bxbz + bx[i]*bz[i], S.bxby + bx[i]*by[i]
            S.uxbz, S.bxuz = S.uxbz + ux*bz[i], S.bxuz + bx[i]*uz
            S.uxby, S.bxuy = S.uxby + ux*by[i], S.bxuy + bx[i]*uy
            S.ey, S.ez = S.ey + ey[i], S.ez + ez[i]
            m = m + 1
         end
         for key, v in pairs(S) do S[key] = v/m end
         table.insert(D, S)
      end

      -- structure near the ramp (relative to it)
      local pk_b, g = 0.0, 0.0
      for i = math.max(2, i_sh - math.floor(3.0/o.h)), math.min(nb - 1, i_sh + math.floor(6.0/o.h)) do
         if bm[i] > pk_b then pk_b = bm[i] end
         if i <= i_sh + math.floor(3.0/o.h) then
            local gi = (bm[i + 1] - bm[i - 1])/(2.0*o.h)
            if gi > g then g = gi end
         end
      end
      table.insert(peaks, pk_b); table.insert(grads, g)
      -- reflected ions in front of the ramp: mean shock-frame velocity, and
      -- the farthest bin (from the ramp) where they exceed 0.01 n0
      local far = 0
      for i = math.max(1, i_sh - NU), i_sh do
         if nr[i] > 0.01 then far = math.max(far, i_sh - i) end
         if i >= i_sh - math.floor(1.0/o.h) then
            refl_v.w = refl_v.w + nr[i]*vol*n0
            refl_v.vx, refl_v.vy, refl_v.vz = refl_v.vx + rvx[i], refl_v.vy + rvy[i], refl_v.vz + rvz[i]
         end
      end
      table.insert(refl_v.xmax, far*o.h)
      for m = -NU, ND do
         local i = i_sh + m
         if i >= 1 and i <= nb then
            rel_nr[m] = rel_nr[m] + nr[i]
            rel_b[m] = rel_b[m] + bm[i]
         end
      end
      rel_cnt = rel_cnt + 1

      -- far upstream: backstreaming ions and transverse waves
      local ua, ub = i_sh - math.floor(up2/o.h), i_sh - math.floor(up1/o.h)
      ua = math.max(ua, math.ceil(2.0/o.h))
      if ub - ua + 1 >= 3 then
         local sw, sb = 0.0, 0.0
         for i = ua, ub do
            sw = sw + (by[i])^2 + (bz[i] - sth)^2
            sb = sb + nr[i]
         end
         table.insert(waves, math.sqrt(sw/(ub - ua + 1)))
         table.insert(backs, sb/(ub - ua + 1))
      end

      -- whistler precursor: power of b_y in front of the ramp (Hann window)
      if prec ~= nil then
         local pa = math.max(math.ceil(2.0/o.h), i_sh - math.floor(prec.window/o.h))
         local pb = i_sh - 1
         local M = pb - pa + 1
         if M >= 8 then
            local avg = 0.0
            for i = pa, pb do avg = avg + by[i] end
            avg = avg/M
            for q = 1, #ks do
               local re, im = 0.0, 0.0
               for i = pa, pb do
                  local wgt = 0.5 - 0.5*math.cos(2.0*math.pi*(i - pa + 0.5)/M)
                  local x = (i + 0.5)*o.h
                  re = re + wgt*(by[i] - avg)*math.cos(ks[q]*x)
                  im = im + wgt*(by[i] - avg)*math.sin(ks[q]*x)
               end
               pk[q] = pk[q] + re*re + im*im
            end
         end
      end
   end

   callbacks.on_end(function()
      local step = pic_parameters.current_time_step
      if step % every == 0 or step == steps then sample(step) end
   end)

   callbacks.on_end(verify.at_last_step(function()
      local ok_track = #track_t >= 4
      verify.check_true("shock tracked (>= 4 samples)", ok_track)
      if not ok_track then return end
      local tt, xx = {}, {}
      for m = 1, #track_t do
         if track_t[m] >= 0.5*t_end then table.insert(tt, track_t[m]); table.insert(xx, track_x[m]) end
      end
      local vs = (#tt >= 3) and -verify.fit_slope(tt, xx) or vs_now(t_end)
      local u1 = o.U + vs
      verify.check_true("shock stays inside the box", track_x[#track_x] > 3.0)
      verify.check_true("downstream averaged over >= 5 samples", #D >= 5)
      if #D < 5 then return end

      local A = {}
      for key, _ in pairs(D[1]) do
         local t = {}
         for _, S in ipairs(D) do table.insert(t, S[key]) end
         A[key] = mean(t)
      end

      local pe = 0.5*beta_e
      local Fm1  = u1
      local Fxx1 = u1*u1 + 0.5*beta_i + pe + 0.5*sth*sth
      local Fxz1 = -cth*sth
      local G1   = u1*sth
      local Fm2  = A.nvx + vs*A.n
      local Fxx2 = A.mxx + 2.0*vs*A.nvx + vs*vs*A.n + pe*A.n + A.bt2
      local Fxz2 = A.mxz + vs*A.nvz - A.bxbz
      local Fxy2 = A.mxy + vs*A.nvy - A.bxby
      local Gz2  = A.uxbz + vs*A.bz - A.bxuz     -- from the ion moments (no Hall term)
      local Gy2  = A.uxby + vs*A.by - A.bxuy
      local Ey2  = A.ey + vs*A.bz                -- shock-frame E from the grid
      local Ez2  = A.ez - vs*A.by

      verify.info(string.format("V_s = %.3f VA, M_A = u1/VA = %.3f (MHD RH, gamma 5/3: V_s %.3f, M_A %.3f)",
         vs, u1, Vs_rh, u1_rh))
      verify.info(string.format("n2/n1 = %.3f (from V_s: %.3f; MHD RH %.3f), Bt2/Bt1 = %.3f (RH %.3f), " ..
         "downstream u_x = %.3f VA, u_z = %.3f VA (RH %.3f)",
         A.n, 1.0 + o.U/vs, r_rh, A.bz/sth, bt2_rh/sth, A.nvx/A.n, A.nvz/A.n, w2_rh))
      -- A perpendicular shock heats the ions across B only (two degrees of
      -- freedom, gamma = 2): the compression then falls below the 5/3 value.
      local r_g2, u1_g2 = P.rankine_hugoniot(o.U, o.theta, beta_i + beta_e, 2.0)
      if r_g2 ~= nil then
         verify.info(string.format("MHD RH with gamma 2 (ion heating across B only): n2/n1 = %.3f, V_s = %.3f VA",
            r_g2, u1_g2 - o.U))
      end
      local tol = o.tol or {}
      verify.check_close("inflow density n/n0 (first 5 di)", In.n/In.cnt, 1.0, tol.inflow or 0.02)
      verify.check_close("inflow E_y (first 5 di)", In.ey/In.cnt, o.U*sth, tol.inflow or 0.02)
      verify.check_close("RH mass flux n(u_x + V_s)", Fm2, Fm1, tol.mass or 0.05)
      verify.check_close("RH normal momentum flux", Fxx2, Fxx1, tol.momentum or 0.05)
      verify.check("RH tangential momentum flux (z) / normal", (Fxz2 - Fxz1)/Fxx1, tol.tangential or 0.05)
      verify.check("RH tangential momentum flux (y) / normal", Fxy2/Fxx1, tol.tangential or 0.05)
      verify.info(string.format("ion-moment E (no Hall term): (u_x+V_s) b_z - b_x u_z = %.4f, " ..
         "(u_x+V_s) b_y - b_x u_y = %.4f (upstream %.4f, 0)", Gz2, Gy2, G1))
      verify.check_close("RH tangential E_y' = E_y + V_s B_z/c (grid)", Ey2, G1, tol.efield or 0.05)
      verify.check("RH tangential E_z' = E_z - V_s B_y/c (grid) / E_y'", Ez2/G1, tol.efield or 0.05)

      -- structure
      local B2 = A.bm
      local over = mean(peaks)/B2
      local ramp = (B2 - 1.0)/mean(grads)
      local refl_max, foot = 0.0, 0.0
      if rel_cnt > 0 then
         for m = -NU, 1 do refl_max = math.max(refl_max, rel_nr[m]/rel_cnt) end
         for m = -1, -NU, -1 do
            if rel_nr[m]/rel_cnt > 0.1*refl_max then foot = -m*o.h else break end
         end
      end
      local foot_th = 0.68*u1*sth*sth
      if refl_v.w > 0.0 then
         verify.info(string.format("reflected ions within 1 di in front of the ramp: mean shock-frame v = " ..
            "(%.2f, %.2f, %.2f) VA (specular: -u1 = %.2f); farthest > 0.01 n0: %.2f di (mean over samples)",
            refl_v.vx/refl_v.w, refl_v.vy/refl_v.w, refl_v.vz/refl_v.w, -u1, mean(refl_v.xmax)))
      end
      verify.info(string.format("overshoot |B|max/B2 = %.3f, B2 = %.3f B0; ramp width %.2f di; " ..
         "reflected ions in front of the ramp %.3f n0, foot %.2f di (0.68 u1 sin^2/Wci = %.2f di)",
         over, B2, ramp, refl_max, foot, foot_th))
      if #waves > 0 then
         verify.info(string.format("%g..%g di upstream: rms transverse dB = %.3f B0, upstream-moving ions %.4f n0",
            up1, up2, mean(waves), mean(backs)))
      end
      if ex.overshoot then verify.check_true(string.format("overshoot %.2f >= %.2f", over, ex.overshoot), over >= ex.overshoot) end
      if ex.ramp then verify.check_true(string.format("ramp width %.2f di <= %.2f di", ramp, ex.ramp), ramp <= ex.ramp) end
      if ex.reflected then
         verify.check_true(string.format("reflected ions %.3f n0 >= %.3f", refl_max, ex.reflected), refl_max >= ex.reflected)
      end
      if ex.foot then verify.check_close("foot extent vs 0.68 u1 sin^2(theta)/Wci", foot, foot_th, ex.foot) end
      local rf = ex.reference
      if rf then
         local got = { V_s = vs, B2 = B2, overshoot = over, ramp = ramp,
                       vx = refl_v.vx/refl_v.w, vy = refl_v.vy/refl_v.w }
         for _, key in ipairs({ "V_s", "B2", "overshoot", "ramp", "vx", "vy" }) do
            verify.check_close(key .. " vs the independent 1D hybrid code", got[key], rf[key][1], rf[key][2])
         end
         verify.check("reach of the reflected ions, di", mean(refl_v.xmax), rf.reach)
      end
      if ex.backstream then
         local bsm = mean(backs)
         verify.check_true(string.format("upstream-moving ions %.4f n0 >= %.4f", bsm, ex.backstream), bsm >= ex.backstream)
      end
      if ex.upstream_waves then
         local wv = mean(waves)
         verify.check_true(string.format("upstream rms dB %.3f B0 >= %.3f", wv, ex.upstream_waves), wv >= ex.upstream_waves)
      end
      if prec ~= nil then
         local qbest, pbest = 1, -1.0
         local s_spec = verify.series("precursor_spectrum", { "k_di", "power" })
         for q = 1, #ks do
            s_spec.add(ks[q], pk[q])
            if pk[q] > pbest then qbest, pbest = q, pk[q] end
         end
         local k_th = P.precursor_k(u1, o.theta)
         verify.info(string.format("precursor: b_y power peak at k = %.3f /di (lambda %.2f di); " ..
            "cold Hall-MHD standing whistler k = %.3f /di", ks[qbest], 2.0*math.pi/ks[qbest], k_th or 0.0))
         if k_th ~= nil then verify.check_close("precursor wavenumber vs standing whistler", ks[qbest], k_th, prec.tol) end
      end

      local s_flux = verify.series("rh_fluxes", { "flux", "upstream", "downstream" })
      s_flux.add(1, Fm1, Fm2); s_flux.add(2, Fxx1, Fxx2); s_flux.add(3, Fxz1, Fxz2); s_flux.add(4, G1, Ey2)
      if rel_cnt > 0 then
         local s_rel = verify.series("ramp_frame_profile", { "x_minus_ramp_di", "B", "n_reflected" })
         for m = -NU, ND do s_rel.add(m*o.h, rel_b[m]/rel_cnt, rel_nr[m]/rel_cnt) end
      end
      fs:close(); fp:close()
   end))
end

return P
