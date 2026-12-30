--[[
NAME
   reconnection

FUNCTIONS
   box(sp, o)                      -> g: a 2.5D reconnection box (periodic in x and z,
                                      reflecting walls in y); o.h, o.Lx, o.Ly (in di), o.NZ
   set_B(g, Az, bz)                sets B = curl(Az z) + bz(y') z on the staggered grid
   resistivity(g, sp, o)           sets the cell eta: o.alpha (background), o.alpha_x,
                                      o.Lx_eta, o.Ly_eta (gaussian at the X line), o.alpha_wall
                                      (the 4 layers next to each wall), o.alpha_h (the
                                      hyper-resistivity, D = alpha_h VA h^3; 0 = off)
   flux(g, B0)                     -> psi/(B0 di): max - min of Az along the sheet centre
   quadrupole(g, B0, bz, map)      -> <-dBz sign(x') sign(y')>/B0, share of cells with that
                                      sign, max |dBz|/B0 (dBz = Bz - bz(y')); map[i][j]: a
                                      z-averaged Bz to use instead of the present one
   upstream(g, B0, n0, d1, d2)     -> mean |Bx|/B0, n/n0 over |x'| < 1 di, d1 < |y'| < d2
   track(g, sp, o)                 installs the sampling every 1/Wci and returns rec;
                                      rec.report(o) adds the standard checks: o.t1, o.rate,
                                      o.local_rate, o.psi_end = { min, max }, or
                                      o.previous = { t1, rate, local_rate, psi_end, tol }
                                      for a comparison with an earlier run (regression)

NOTES
   g holds NX, NY, NZ, h, di, x1 .. z2, Lx, Ly, xm, ym (X line, a node in x
   and y), iX, jX. Coordinates x' = x - xm, y' = y - ym.

   The resistivity is static: with massless electrons and no electron
   pressure tensor, Ohm's law has no term that breaks the frozen-in
   condition at the X line except eta J, and J is bounded by ~B/h on the
   grid. A small uniform eta reconnects at ~alpha B0 VA, far below the
   Hall rate, and the electron layer collapses to the grid and runs away;
   a resistivity localized at the X line stands in for the electron
   non-ideal terms there (the classic localized-resistivity model,
   Ugai & Tsuda 1977; Sato & Hayashi 1979). The rate is then set by the
   Hall dynamics outside that region. The wall layers damp the grid
   whistler of the rarefied plasma next to the reflecting walls.
]]

local plasma = require("plasma")
local loading = require("loading")

local P = {}

function P.box(sp, o)
   local h = o.h*sp.di
   local NX = math.floor(o.Lx/o.h + 0.5) + 2
   local NY = math.floor(o.Ly/o.h + 0.5) + 2
   local NZ = o.NZ or 6
   pic_grid.step = h
   pic_grid:resize(NX, NY, NZ)
   pic_parameters.periodic_x     = true
   pic_parameters.periodic_z     = true
   pic_parameters.reflect_y_low  = true
   pic_parameters.reflect_y_high = true
   local g = { NX = NX, NY = NY, NZ = NZ, h = h, di = sp.di }
   g.x1, g.x2, g.y1, g.y2, g.z1, g.z2 = loading.domain(pic_grid)
   g.Lx, g.Ly = g.x2 - g.x1, g.y2 - g.y1
   g.xm, g.ym = 0.5*(g.x1 + g.x2), 0.5*(g.y1 + g.y2)
   g.iX, g.jX = math.floor(g.xm/h + 0.5), math.floor(g.ym/h + 0.5)
   return g
end

-- Az(x', y') at the cell corner (i + 1/2, j + 1/2); Bz at (i, j, k + 1/2)
function P.set_B(g, Az, bz)
   local h = g.h
   local function A(i, j) return Az((i + 0.5)*h - g.xm, (j + 0.5)*h - g.ym) end
   for i = 0, g.NX - 1 do
      for j = 0, g.NY - 1 do
         local bx =  (A(i, j) - A(i, j - 1))/h
         local by = -(A(i, j) - A(i - 1, j))/h
         local b3 = bz and bz(j*h - g.ym) or 0.0
         for k = 0, g.NZ - 1 do
            local cell = pic_grid:at(i, j, k)
            cell.B.x, cell.B.y, cell.B.z = bx, by, b3
            cell.E.x, cell.E.y, cell.E.z = 0.0, 0.0, 0.0
         end
      end
   end
end

function P.resistivity(g, sp, o)
   -- the engine overwrites cell.eta only when one of these is set
   pic_parameters.resistivity      = 0.0
   pic_parameters.wall_resistivity = 0.0
   pic_parameters.body_resistivity = 0.0
   local unit = plasma.cell_resistivity(sp, g.h, 1.0)
   local lx, ly = o.Lx_eta*g.di, o.Ly_eta*g.di
   for i = 0, g.NX - 1 do
      local xp = i*g.h - g.xm
      for j = 0, g.NY - 1 do
         local yp = j*g.h - g.ym
         local a = o.alpha + o.alpha_x*math.exp(-(xp/lx)^2 - (yp/ly)^2)
         if (j <= 3 or j >= g.NY - 4) and a < o.alpha_wall then a = o.alpha_wall end
         for k = 0, g.NZ - 1 do pic_grid:at(i, j, k).eta = a*unit end
      end
   end
   -- hyper-resistivity with diffusion D lap^2, D = alpha_h VA h^3
   pic_parameters.hyper_resistivity = (o.alpha_h or 0.0)*unit*g.h*g.h
end

-- z-averaged component of the interior cells
local function zavg(g, i, j, f)
   local s = 0.0
   for k = 1, g.NZ - 2 do s = s + f(pic_grid:at(i, j, k)) end
   return s/(g.NZ - 2)
end
P.zavg = zavg

local function by_of(c) return c.B.y end
local function bx_of(c) return c.B.x end
local function bz_of(c) return c.B.z end
local function np_of(c) return c.NP end

-- Az(x) = -int By dx along y = ym (By at (i, j + 1/2): rows jX - 1 and jX)
function P.flux(g, B0)
   local by = {}
   for i = 1, g.NX - 1 do
      by[i] = 0.5*(zavg(g, i, g.jX - 1, by_of) + zavg(g, i, g.jX, by_of))
   end
   local A, amax, amin = 0.0, 0.0, 0.0
   for i = 1, g.NX - 2 do
      A = A - 0.5*(by[i] + by[i + 1])*g.h
      amax = math.max(amax, A); amin = math.min(amin, A)
   end
   return (amax - amin)/(B0*g.di)
end

-- |x'| < 5 di, 0.5 di < |y'| < 3 di
function P.quadrupole(g, B0, bz, map)
   local s, m, good, bmax = 0.0, 0, 0, 0.0
   for i = 1, g.NX - 2 do
      local xp = i*g.h - g.xm
      for j = 1, g.NY - 2 do
         local yp = j*g.h - g.ym
         local d = (map and map[i][j] or zavg(g, i, j, bz_of)) - (bz and bz(yp) or 0.0)
         bmax = math.max(bmax, math.abs(d))
         if math.abs(xp) < 5.0*g.di and math.abs(yp) > 0.5*g.di and math.abs(yp) < 3.0*g.di then
            local q = -d*(xp > 0 and 1 or -1)*(yp > 0 and 1 or -1)
            s = s + q; m = m + 1
            if q > 0 then good = good + 1 end
         end
      end
   end
   return s/m/B0, good/m, bmax/B0
end

-- mean |Bx| and n over |x'| < 1 di, d1 < |y'| < d2 (the inflow region
-- above and below the X line, outside the ion diffusion region)
function P.upstream(g, B0, n0, d1, d2)
   local b, n, m = 0.0, 0.0, 0
   for i = 1, g.NX - 2 do
      if math.abs(i*g.h - g.xm) < 1.0*g.di then
         for j = 1, g.NY - 2 do
            local ay = math.abs(j*g.h - g.ym)
            if ay > d1 and ay < d2 then
               b = b + math.abs(zavg(g, i, j, bx_of)); n = n + zavg(g, i, j, np_of); m = m + 1
            end
         end
      end
   end
   return b/m/B0, n/m/n0
end

--[[
   track(g, sp, o): o.B0, o.n0, o.tau, o.bz (guide field profile or nil),
   o.callbacks (the callbacks module), o.verify (the verify module),
   o.window (length of the rate window in 1/Wci, even, 2 by default).
   Samples psi every 1/Wci into series_gem_flux.csv (o.series overrides
   the name): t*Wci, psi/(B0 di), dpsi/dt/(B0 VA) (over the
   window that ends at t), quadrupole/B0, max |dBz|/B0. The peak rate is the
   largest one over a window; it keeps the upstream state (2 .. 4 di above
   and below the X line, the mean of the samples of the same window) and the
   quadrupole. A short window catches the particle noise of psi: the maximum
   over 2/Wci is biased upwards when the rate itself is short-lived (GEM).
   The quadrupole at the peak is that of Bz averaged over the 2/Wci around
   the middle of the window (a sample
   every 0.1/Wci): in a single frame the particle noise alone moves the share
   of cells with the right sign by +-8 % from one random seed to another.
]]
function P.track(g, sp, o)
   local B0, n0 = o.B0, o.n0
   local curve = o.verify.series(o.series or "gem_flux",
      { "t_Wci", "psi_B0di", "rate_B0VA", "quad_B0", "max_dBz_B0" })
   local rec = { t = { 0.0 }, psi = { P.flux(g, B0) }, peak = { rate = -1.0 } }
   local every = math.max(1, math.floor(1.0/(o.tau*sp.Wci) + 0.5))
   local W = o.window or 2
   assert(W >= 2 and W % 2 == 0, "track: o.window must be even")
   local up = {}
   -- sums of Bz over each 1/Wci: now is the current one, done the W/2 + 1
   -- latest complete ones, the newest first
   local function empty() return { n = 0 } end
   local now, done = empty(), {}
   local bz_every = math.max(1, math.floor(0.1/(o.tau*sp.Wci) + 0.5))
   local function add_bz()
      for i = 1, g.NX - 2 do
         local row = now[i] or {}
         now[i] = row
         for j = 1, g.NY - 2 do row[j] = (row[j] or 0.0) + zavg(g, i, j, bz_of) end
      end
      now.n = now.n + 1
   end
   local function mean_bz()
      local a, b = done[W/2], done[W/2 + 1] or empty()
      local map, n = {}, a.n + b.n
      for i = 1, g.NX - 2 do
         map[i] = {}
         for j = 1, g.NY - 2 do
            map[i][j] = (a[i][j] + (b[i] and b[i][j] or 0.0))/n
         end
      end
      return map
   end
   o.callbacks.on_end(function()
      local n = pic_parameters.current_time_step
      if n % bz_every == 0 or n % every == 0 then add_bz() end
      if n % every ~= 0 then return end
      table.insert(done, 1, now)
      done[W/2 + 2] = nil
      now = empty()
      local t = n*o.tau*sp.Wci
      local p = P.flux(g, B0)
      table.insert(rec.t, t); table.insert(rec.psi, p)
      local q, _, bmax = P.quadrupole(g, B0, o.bz)
      local m = #rec.t
      up[m] = { P.upstream(g, B0, n0, 2.0*g.di, 4.0*g.di) }
      local rate = 0.0
      if m > W then rate = (rec.psi[m] - rec.psi[m - W])/(rec.t[m] - rec.t[m - W]) end
      curve.add(t, p, rate, q, bmax)
      if p ~= p then rec.nan = true end
      -- no window from t = 0: the density is not deposited yet
      if m > W + 1 and rate > rec.peak.rate then
         local bu, nu = 0.0, 0.0
         for l = m - W, m do bu = bu + up[l][1]/(W + 1); nu = nu + up[l][2]/(W + 1) end
         local qm, good = P.quadrupole(g, B0, o.bz, mean_bz())
         rec.peak = { rate = rate, t = rec.t[m - W/2], q = qm, good = good, bu = bu, nu = nu }
      end
   end)

   -- time at which psi first reaches the level v (linear interpolation)
   function rec.time_of(v)
      for i = 2, #rec.t do
         if rec.psi[i] >= v and rec.psi[i - 1] < v then
            return rec.t[i - 1] + (v - rec.psi[i - 1])/(rec.psi[i] - rec.psi[i - 1])*(rec.t[i] - rec.t[i - 1])
         end
      end
      return nil
   end

   --[[ rec.report(c): c.t1 = {lo, hi} for psi = 1, c.rate = {lo, hi},
        c.local_rate = {lo, hi}, c.psi_end = {lo, hi}, c.quad (minimum
        amplitude/B0, nil: info only), c.quad_share (minimum share),
        c.parts (loaded particle count) ]]
   function rec.report(c)
      local V = o.verify
      local t1 = rec.time_of(1.0)
      local psi_end = rec.psi[#rec.psi]
      local pk = rec.peak
      V.info(string.format("psi(0) = %.3f B0 di; psi = 1 at t*Wci = %s; psi(t_end) = %.3f",
         rec.psi[1], t1 and string.format("%.1f", t1) or "never", psi_end))
      V.check_true("no NaN", not rec.nan)
      V.info(string.format("peak rate %.3f B0 VA at t*Wci = %.1f; upstream B = %.3f B0, n = %.3f n0",
         pk.rate, pk.t or -1, pk.bu or 0, pk.nu or 0))
      V.info(string.format("rate and upstream state over %d/Wci", W))
      local lr = (pk.bu and pk.bu > 0) and pk.rate/(pk.bu*pk.bu/math.sqrt(pk.nu)) or 0.0
      local p = c.previous
      if p then
         V.check_previous("t*Wci at psi = 1 B0 di", t1 or 0.0, p.t1, p.tol)
         V.check_previous("peak dpsi/dt, B0 VA", pk.rate, p.rate, p.tol)
         V.check_previous("rate / (B_up V_A,up)", lr, p.local_rate, p.tol)
         V.check_previous("psi(t_end), B0 di", psi_end, p.psi_end, p.tol)
      else
         local function window(label, v, w)
            V.check_true(string.format("%s = %.3f in %g .. %g", label, v, w[1], w[2]), v >= w[1] and v <= w[2])
         end
         window("t*Wci at psi = 1 B0 di", t1 or math.huge, c.t1)
         window("peak dpsi/dt, B0 VA", pk.rate, c.rate)
         window("rate / (B_up V_A,up)", lr, c.local_rate)
         window("psi(t_end), B0 di", psi_end, c.psi_end)
      end
      local qtext = string.format("Hall quadrupole at the peak (mean over 2/Wci): <-dBz sgn(x') sgn(y')> = %.3f B0, sign right in %.0f %% of the cells",
         pk.q or 0, 100*(pk.good or 0))
      if c.quad then
         V.check_true(qtext .. string.format(" (> %g B0, >= %.0f %%)", c.quad, 100*c.quad_share),
            (pk.q or 0) > c.quad and (pk.good or 0) >= c.quad_share)
      else
         V.info(qtext)
      end
      V.check("lost particles", c.parts - pic_particles:active_count(), 0)
   end
   return rec
end

return P
