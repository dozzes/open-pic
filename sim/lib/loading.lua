--[[
NAME
   loading

FUNCTIONS
   domain(grid)                         -> x1, x2, y1, y2, z1, z2 of the region where particles may live
   lattice{...}                         loads particles on a regular lattice, returns their count
   ball(R, cx, cy, cz)                  -> keep-predicate for a ball
   ellipsoid(a, b, c, cx, cy, cz)       -> keep-predicate for an ellipsoid
   radial_velocity(V, R, cx, cy, cz)    -> velocity function of a self-similar expansion V*r/R
   inflow_x{...}                        -> injector of a flow entering through the x = x_min plane
   uniform(seed)                        -> generator of uniform deviates in (0, 1), own seed
   gaussian(seed)                       -> generator of normal deviates (Box-Muller, own seed)
   quiet_maxwellian(h, n, s, drift, seed, tubes, focus) -> velocity function: the same
                                           stratified set of n^3 velocities in every cell of
                                           size h (one set per flux tube with tubes = {ny, nz};
                                           weighted, denser near v_x = 0, with focus)
   gridded_maxwellian(h, n, s, seed, np, nv, vmax) -> velocity function: the same n^3
                                           velocities in every cell on a quadrature grid in
                                           (v_x, v_perp, gyrophase), weighted by the Maxwellian
   maxwellian(vth, seed, drift)         -> velocity function: drifting Maxwellian, thermal speed
                                           vth = sqrt(k T / m) per component

NOTES
   Particles are placed at x = x1 + (i + 1/2)*d. A lattice with spacing h/N
   gives an exactly uniform charge density with the CIC kernel ("quiet start"),
   so a uniform plasma has no initial noise. A particle carries ni = dens*d^3 ions,
   times the fourth value of the velocity function if it returns one (a weight).

   The engine keeps particles only in cells 1..n-2: [h, (n-1)*h) along each axis.
]]

local P = {}

function P.domain(grid)
   local h = grid.step
   return h, (grid:size_x() - 1)*h,
          h, (grid:size_y() - 1)*h,
          h, (grid:size_z() - 1)*h
end

local function count(a, b, d)
   return math.max(0, math.floor((b - a)/d + 1e-9))
end

--[[
   o.group           particle group name
   o.dens            ion density (cm^-3)
   o.d               lattice spacing (cm)
   o.x1..o.z2        box (default: the whole domain)
   o.keep(x, y, z)   optional: load only where it returns true
   o.v               DblVector, or function(x, y, z) -> vx, vy, vz [, w] (default: at rest;
                     w: optional weight, the particle carries w*dens*d^3 ions)
]]
function P.lattice(o)
   local x1, x2, y1, y2, z1, z2 = P.domain(pic_grid)
   x1 = o.x1 or x1; x2 = o.x2 or x2
   y1 = o.y1 or y1; y2 = o.y2 or y2
   z1 = o.z1 or z1; z2 = o.z2 or z2

   local d  = o.d
   local ni = o.dens*d*d*d
   local nx, ny, nz = count(x1, x2, d), count(y1, y2, d), count(z1, z2, d)

   local v_const = nil
   local v_func  = nil
   if type(o.v) == "function" then
      v_func = o.v
   else
      v_const = o.v or DblVector(0.0, 0.0, 0.0)
   end

   local added = 0
   for i = 0, nx - 1 do
      local x = x1 + (i + 0.5)*d
      for j = 0, ny - 1 do
         local y = y1 + (j + 0.5)*d
         for k = 0, nz - 1 do
            local z = z1 + (k + 0.5)*d
            if o.keep == nil or o.keep(x, y, z) then
               local v, w = v_const, nil
               if v_func ~= nil then
                  local vx, vy, vz
                  vx, vy, vz, w = v_func(x, y, z)
                  v = DblVector(vx, vy, vz)
               end
               pic_particles:add(o.group, DblVector(x, y, z), v, ni*(w or 1.0))
               added = added + 1
            end
         end
      end
   end
   return added
end

function P.ball(R, cx, cy, cz)
   local R2 = R*R
   return function(x, y, z)
      local dx, dy, dz = x - cx, y - cy, z - cz
      return dx*dx + dy*dy + dz*dz <= R2
   end
end

function P.ellipsoid(a, b, c, cx, cy, cz)
   return function(x, y, z)
      local dx, dy, dz = (x - cx)/a, (y - cy)/b, (z - cz)/c
      return dx*dx + dy*dy + dz*dz <= 1.0
   end
end

-- Self-similar expansion: v = V*r/R from the centre, plus an optional drift.
function P.radial_velocity(V, R, cx, cy, cz, drift)
   local ux, uy, uz = 0.0, 0.0, 0.0
   if drift ~= nil then ux, uy, uz = drift.x, drift.y, drift.z end
   return function(x, y, z)
      return ux + V*(x - cx)/R, uy + V*(y - cy)/R, uz + V*(z - cz)/R
   end
end

--[[
   Flow along +x that enters through the plane x = x_min (default h).

   o.group, o.dens, o.d    as in lattice()
   o.vx                    flow speed (> 0)
   o.y1..o.z2              cross-section (default: the whole domain)
   o.keep(y, z)            optional shape of the cross-section (a jet)
   o.x_front               x of the leftmost lattice layer already loaded
   o.v                     optional velocity function(x, y, z) -> vx, vy, vz
                           of the injected particles (a warm flow, e.g.
                           maxwellian(vth, seed, DblVector(vx, 0, 0))); the
                           layers still enter at the mean speed vx. Ions cross
                           the plane at the rate v_x f(v), so the velocities
                           are drawn from v_x f(v) (v_x > 0), not from f(v):
                           with f(v) the flow would enter with the density
                           dens*(1 + vth^2/vx^2) and without its thermal
                           pressure along x

   Call inj:step() once per time step, after the particles have moved
   (on_iteration_end). The leftmost layer moves by vx*tau per step; new
   layers are added behind it with the same spacing d, so the density of
   the incoming flow stays exactly uniform.
]]
function P.inflow_x(o)
   -- Velocities of the ions that cross the plane, ~ v_x f(v): independent
   -- Metropolis steps with proposals from f (no upper bound of v_x needed).
   local accept = P.uniform(9176)
   local function flux_weighted(f, x, y, z)
      local vx, vy, vz = f(x, y, z)
      for _ = 1, 4 do
         local ux, uy, uz = f(x, y, z)
         if vx <= 0.0 or ux > accept()*vx then vx, vy, vz = ux, uy, uz end
      end
      return vx, vy, vz
   end

   local x1, _, y1, y2, z1, z2 = P.domain(pic_grid)
   local inj = {
      group   = o.group,
      d       = o.d,
      ni      = o.dens*o.d*o.d*o.d,
      vx      = o.vx,
      v       = DblVector(o.vx, 0.0, 0.0),
      x_min   = o.x_min or x1,
      x_front = o.x_front,
      y1 = o.y1 or y1, y2 = o.y2 or y2,
      z1 = o.z1 or z1, z2 = o.z2 or z2,
      keep  = o.keep,
      vfun  = (type(o.v) == "function") and o.v or nil,
      added = 0,
   }
   inj.ny = count(inj.y1, inj.y2, inj.d)
   inj.nz = count(inj.z1, inj.z2, inj.d)

   function inj:add_layer(x)
      for j = 0, self.ny - 1 do
         local y = self.y1 + (j + 0.5)*self.d
         for k = 0, self.nz - 1 do
            local z = self.z1 + (k + 0.5)*self.d
            if self.keep == nil or self.keep(y, z) then
               local v = self.v
               if self.vfun ~= nil then v = DblVector(flux_weighted(self.vfun, x, y, z)) end
               pic_particles:add(self.group, DblVector(x, y, z), v, self.ni)
               self.added = self.added + 1
            end
         end
      end
   end

   function inj:step()
      self.x_front = self.x_front + self.vx*pic_parameters.tau
      while self.x_front - self.d >= self.x_min do
         self.x_front = self.x_front - self.d
         self:add_layer(self.x_front)
      end
   end

   return inj
end

-- Uniform deviates in (0, 1) from a private generator (Park-Miller), so a
-- task's loading does not depend on other users of math.random.
function P.uniform(seed)
   local s = math.floor(seed or 12345) % 2147483647
   if s <= 0 then s = s + 2147483646 end
   return function()
      s = (s*16807) % 2147483647
      return s/2147483647
   end
end

-- Normal deviates from the same kind of generator.
function P.gaussian(seed)
   local uniform = P.uniform(seed)
   local spare = nil
   return function()
      if spare ~= nil then
         local g = spare; spare = nil; return g
      end
      local u1, u2 = uniform(), uniform()
      local r = math.sqrt(-2.0*math.log(u1))
      spare = r*math.sin(2.0*math.pi*u2)
      return r*math.cos(2.0*math.pi*u2)
   end
end

-- Inverse of the standard normal distribution (Acklam's rational
-- approximation, relative error < 1.2e-9).
local function inverse_normal(p)
   local a = { -3.969683028665376e+01, 2.209460984245205e+02, -2.759285104469687e+02,
                1.383577518672690e+02, -3.066479806614716e+01, 2.506628277459239e+00 }
   local b = { -5.447609879822406e+01, 1.615858368580409e+02, -1.556989798598866e+02,
                6.680131188771972e+01, -1.328068155288572e+01 }
   local c = { -7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e+00,
               -2.549732539343734e+00, 4.374664141464968e+00, 2.938163982698783e+00 }
   local d = { 7.784695709041462e-03, 3.224671290700398e-01, 2.445134137142996e+00,
               3.754408661907416e+00 }
   local q, r
   if p < 0.02425 then
      q = math.sqrt(-2*math.log(p))
      return (((((c[1]*q + c[2])*q + c[3])*q + c[4])*q + c[5])*q + c[6]) /
             ((((d[1]*q + d[2])*q + d[3])*q + d[4])*q + 1)
   elseif p > 1 - 0.02425 then
      q = math.sqrt(-2*math.log(1 - p))
      return -(((((c[1]*q + c[2])*q + c[3])*q + c[4])*q + c[5])*q + c[6]) /
              ((((d[1]*q + d[2])*q + d[3])*q + d[4])*q + 1)
   end
   q = p - 0.5
   r = q*q
   return (((((a[1]*r + a[2])*r + a[3])*r + a[4])*r + a[5])*r + a[6])*q /
          (((((b[1]*r + b[2])*r + b[3])*r + b[4])*r + b[5])*r + 1)
end

-- Van der Corput radical inverse of i in the given base: a sequence in (0, 1)
-- whose every run of consecutive terms is spread evenly over the interval.
local function radical_inverse(i, base)
   local r, f = 0.0, 1.0/base
   while i > 0 do
      r = r + f*(i % base)
      i = i // base
      f = f/base
   end
   return r
end

-- A fixed random permutation of 1..N (Fisher-Yates, Park-Miller)
local function shuffle(N, seed)
   local slot = {}
   for i = 1, N do slot[i] = i end
   local r = math.floor(seed or 12345) % 2147483647
   if r <= 0 then r = r + 2147483646 end
   for i = N, 2, -1 do
      r = (r*16807) % 2147483647
      local j = 1 + r % i
      slot[i], slot[j] = slot[j], slot[i]
   end
   return slot
end

--[[
   Quiet start for lattice{d = h/n, v = ...}: the n^3 particles of every
   cell get the same n^3 velocities, so the load is periodic with the cell
   and has no noise at longer wavelengths. The set is gyrotropic about x:
   v_x takes the n^3 quantiles (i - 1/2)/n^3 of the normal distribution, and
   the particle with the i-th v_x gets the perpendicular speed and gyrophase
   from the bit-reversed (base 2 and 3) sequences, so that every range of v_x
   (a resonance, for example) holds an even sample of v_perp and phases.
   Each component is then scaled to exactly zero mean and the variance s[c]^2
   (s[c]: the thermal speed of component c), and the drift (DblVector) is
   added. The velocities go to the lattice sites of a cell in a fixed random
   order (seed). The lattice must start at a cell boundary (the default: the
   whole domain).

   tubes = {ny, nz} (optional; for a field along x): the ny*nz flux tubes of
   cells across the box (cell rows y, z counted from the first cell, taken
   modulo ny, nz) get interleaved sets: the n^3 v_x of tube t are the
   quantiles (i - 1)*T + t of the T*n^3 of all tubes (T = ny*nz), so a mode
   along x samples v_x T times finer (a resonance in the tail of the
   distribution). The bit-reversed sequences of v_perp and phases are shifted
   (modulo 1) by (t - 1)/T and by (t - 1) times the golden ratio, so the
   particles of a range of v_x in the T tubes take T different v_perp. Each
   tube still has exact moments. The particle of the mirror quantile (rank
   n^3 + 1 - i in tube T + 1 - t) takes the same v_perp and phase, so the
   whole set is symmetric under v_x -> -v_x (the waves going along +k and
   -k see the same resonant particles).

   focus (optional, 0 <= focus < 1): a weighted set, denser near v_x = 0,
   for a resonance there (the transit resonance of the mirror mode, for
   example): the particle of rank s = (i - 1/2)/n^3 takes the quantile
   p = s - focus/(2 pi) sin(2 pi (s - 1/2)) and the weight dp/ds =
   1 - focus cos(2 pi (s - 1/2)), scaled to the mean 1, which the velocity
   function returns as a fourth value (lattice multiplies the particle's ions
   by it). The core |v_x| < ~0.5 s[1] then holds 1/(1 - focus) times more
   particles. Mean and variance are scaled with the weights; the density is
   still exactly uniform (the weights are periodic with the cell).
]]
function P.quiet_maxwellian(h, n, s, drift, seed, tubes, focus)
   local N = n*n*n
   local ty, tz = 1, 1
   if tubes ~= nil then ty, tz = tubes[1], tubes[2] end
   local T = ty*tz
   local sets, weights = {}, {}
   for t = 1, T do
      local u = { {}, {}, {} }
      local w = {}
      for i = 1, N do
         -- the particle of the mirror quantile (rank N + 1 - i in tube
         -- T + 1 - t) gets the same v_perp and phase: the whole set is
         -- symmetric under v_x -> -v_x
         local ip, tp = i, t
         if 2*((i - 1)*T + t) > N*T + 1 then ip, tp = N + 1 - i, T + 1 - t end
         local q = (radical_inverse(ip, 2) + (tp - 1)/T) % 1.0
         local vperp = math.sqrt(-2.0*math.log(1.0 - q))
         local phi = 2.0*math.pi*((radical_inverse(ip, 3) + (tp - 1)*0.6180339887498949) % 1.0)
         local p = ((i - 1)*T + t - 0.5)/(N*T)
         if focus ~= nil then
            w[i] = 1.0 - focus*math.cos(2.0*math.pi*(p - 0.5))
            p = p - focus/(2.0*math.pi)*math.sin(2.0*math.pi*(p - 0.5))
         end
         u[1][i] = inverse_normal(p)
         u[2][i] = vperp*math.cos(phi)
         u[3][i] = vperp*math.sin(phi)
      end
      if focus == nil then
         for c = 1, 3 do
            local m, v = 0.0, 0.0
            for i = 1, N do m = m + u[c][i] end
            m = m/N
            for i = 1, N do v = v + (u[c][i] - m)^2 end
            v = math.sqrt(v/N)
            for i = 1, N do u[c][i] = (u[c][i] - m)/v*s[c] end
         end
      else
         local W = 0.0
         for i = 1, N do W = W + w[i] end
         for i = 1, N do w[i] = w[i]*N/W end
         for c = 1, 3 do
            local m, v = 0.0, 0.0
            for i = 1, N do m = m + w[i]*u[c][i] end
            m = m/N
            for i = 1, N do v = v + w[i]*(u[c][i] - m)^2 end
            v = math.sqrt(v/N)
            for i = 1, N do u[c][i] = (u[c][i] - m)/v*s[c] end
         end
      end
      sets[t], weights[t] = u, w
   end
   local slot = shuffle(N, seed)                 -- the lattice site -> velocity map
   local d = h/n
   local function local_index(x)
      local i = math.floor((x % h)/d)
      if i < 0 then i = 0 elseif i >= n then i = n - 1 end
      return i
   end
   local dx, dy, dz = 0.0, 0.0, 0.0
   if drift ~= nil then dx, dy, dz = drift.x, drift.y, drift.z end
   local function tube(y, z)
      local cy = (math.floor(y/h + 1e-9) - 1) % ty
      local cz = (math.floor(z/h + 1e-9) - 1) % tz
      return 1 + cy + ty*cz
   end
   if focus ~= nil then
      return function(x, y, z)
         local k = slot[1 + local_index(x) + n*(local_index(y) + n*local_index(z))]
         local t = tube(y, z)
         local u = sets[t]
         return dx + u[1][k], dy + u[2][k], dz + u[3][k], weights[t][k]
      end
   end
   return function(x, y, z)
      local k = slot[1 + local_index(x) + n*(local_index(y) + n*local_index(z))]
      local u = sets[tube(y, z)]
      return dx + u[1][k], dy + u[2][k], dz + u[3][k]
   end
end

-- Nodes and weights of the n-point Gauss-Laguerre rule (weight exp(-t) on t > 0).
local function gauss_laguerre(n)
   local function L(m, t)
      local a, b = 1.0, 1.0 - t
      if m == 0 then return a end
      for k = 1, m - 1 do a, b = b, ((2*k + 1 - t)*b - k*a)/(k + 1) end
      return b
   end
   local t, w = {}, {}
   local dt, lo = 0.01, 0.0
   while #t < n do                               -- all roots are in 0 < t < 4 n
      local a, b = lo, lo + dt
      if L(n, a)*L(n, b) <= 0.0 then
         for _ = 1, 60 do
            local c = 0.5*(a + b)
            if L(n, a)*L(n, c) <= 0.0 then b = c else a = c end
         end
         local r = 0.5*(a + b)
         t[#t + 1] = r
         w[#w + 1] = r/((n + 1)*L(n + 1, r))^2
      end
      lo = lo + dt
   end
   return t, w
end

--[[
   Quiet start on a quadrature grid, for instabilities set by a velocity
   resonance: as quiet_maxwellian, the n^3 particles of every cell get the
   same n^3 velocities (gyrotropic about x), but the velocities form a grid:
   np equidistant v_x over +-vmax thermal speeds (Gaussian weights) times nv
   v_perp (Gauss-Laguerre nodes in v_perp^2/2) times n^3/(np nv) gyrophases,
   turned by a golden-ratio step from one (v_x, v_perp) to the next and equal
   for v_x and -v_x. The function returns the weight as its fourth value.

   A ballistic mode of a grid with the spacing dv in v_x has its first
   recurrence at 2 pi/(k_x dv); until then the grid gives the linear response
   of the continuous Maxwellian far better than the same number of quantiles
   (quiet_maxwellian), where every v_x has a single v_perp and phase.

   s = {sx, sperp, sperp}: thermal speeds (exact weighted variances).
]]
function P.gridded_maxwellian(h, n, s, seed, np, nv, vmax)
   local N = n*n*n
   local nf = N//(np*nv)
   assert(np*nv*nf == N, "gridded_maxwellian: n^3 must be a multiple of np*nv")
   local t, wt = gauss_laguerre(nv)
   local u, w = { {}, {}, {} }, {}
   for i = 0, np - 1 do
      local x  = (i - 0.5*(np - 1))*2.0*vmax/(np - 1)
      local ip = math.min(i, np - 1 - i)
      for j = 0, nv - 1 do
         local vperp = math.sqrt(2.0*t[j + 1])
         for l = 0, nf - 1 do
            local phi = 2.0*math.pi*(l + ((ip*nv + j)*0.6180339887498949) % 1.0)/nf
            local m = #w + 1
            w[m] = math.exp(-0.5*x*x)*wt[j + 1]
            u[1][m], u[2][m], u[3][m] = x, vperp*math.cos(phi), vperp*math.sin(phi)
         end
      end
   end
   local W = 0.0
   for m = 1, N do W = W + w[m] end
   for m = 1, N do w[m] = w[m]*N/W end
   for c = 1, 3 do
      local a, v = 0.0, 0.0
      for m = 1, N do a = a + w[m]*u[c][m] end
      a = a/N
      for m = 1, N do v = v + w[m]*(u[c][m] - a)^2 end
      v = math.sqrt(v/N)
      for m = 1, N do u[c][m] = (u[c][m] - a)/v*s[c] end
   end
   local slot = shuffle(N, seed)
   local d = h/n
   local function local_index(x)
      return math.max(0, math.min(n - 1, math.floor((x % h)/d)))
   end
   return function(x, y, z)
      local m = slot[1 + local_index(x) + n*(local_index(y) + n*local_index(z))]
      return u[1][m], u[2][m], u[3][m], w[m]
   end
end

-- Velocity function for lattice{v = ...}: a Maxwellian with thermal speed vth
-- (per component) plus a drift (DblVector or function(x, y, z) -> ux, uy, uz).
function P.maxwellian(vth, seed, drift)
   local g = P.gaussian(seed)
   return function(x, y, z)
      local ux, uy, uz = 0.0, 0.0, 0.0
      if type(drift) == "function" then
         ux, uy, uz = drift(x, y, z)
      elseif drift ~= nil then
         ux, uy, uz = drift.x, drift.y, drift.z
      end
      return ux + vth*g(), uy + vth*g(), uz + vth*g()
   end
end

return P
