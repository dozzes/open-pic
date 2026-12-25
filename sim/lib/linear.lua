--[[
NAME
   linear - linear theory of parallel electromagnetic waves for the checks

FUNCTIONS
   C(re, im)                         complex number (fields re, im; + - * / work)
   cexp(z), csqrt(z), cabs(z)        complex helpers
   faddeeva(z)                       w(z) = exp(-z^2) erfc(-i z), all z
   Z(zeta)                           plasma dispersion function i sqrt(pi) w(zeta)
   parallel_D(w, k, s, plasma)       hybrid dispersion function of parallel waves
   solve(f, w0, w1)                  complex root of f near w0 (secant method)
   parallel_root(k, s, plasma, w0)   root of parallel_D near w0
   fastest(ks, s, plasma, w0)        root with the largest growth rate over ks
   shear_mode(o)                     compressible shear-flow (Kelvin-Helmholtz)
                                     eigenmode between two walls

UNITS
   Frequencies in Wci, wavenumbers in 1/d_i, speeds in V_A (of the total
   density n0 and B0), densities in n0. Protons only.

DISPERSION
   Transverse waves with k parallel to B0 and exp i(k x - w t); s = +1 is
   the right-hand and s = -1 the left-hand polarisation. Massless electrons
   drifting with u_e (no current at the start) and ion species j with
   density n_j, drift v_j along B0, parallel thermal speed
   a_j = sqrt(2 T_par/m) and anisotropy A_j = T_perp/T_par give

      D = k^2 - s (w - k u_e)
          - sum_j n_j [ (w - k v_j)/(k a_j) Z(zeta_j) + (A_j - 1)(1 + zeta_j Z(zeta_j)) ],
      zeta_j = (w - k v_j + s)/(k a_j).

   A cold species (a_j = 0) gives the fluid term n_j (w - k v_j)/(w - k v_j + s),
   so for one cold species at rest D = 0 is w^2 = k^2 (1 + s w) (s = -1:
   ion-cyclotron, s = +1: whistler). The electron temperature does not enter.
   plasma = { u_e = .., species = { {n=, v=, a=, A=}, ... } }.

SHEAR FLOW
   A flow U(y) along x, uniform density and pressure, B0 along z (out of
   the flow plane: the field adds magnetic pressure and no tension), walls
   (v_y = 0) at y1 and y2. With exp i k (x - c t) the total-pressure
   perturbation p obeys (Blumen 1970)
      p'' - 2 U'/(U - c) p' - k^2 (1 - (U - c)^2/cf^2) p = 0,  p'(y1) = p'(y2) = 0,
   cf^2 = V_A^2 + c_s^2 (the field compresses with the density: B/n is
   frozen). shear_mode{ U = f(y), dU = f(y), k =, cf2 =, y1 =, y2 =, c0 =
   complex guess, n = RK4 steps } returns c (growth rate k Im c) and a
   function eig(y) -> p, v_x, v_y (complex, for rho = 1) of the mode, or nil
   if the secant on c fails. p is integrated from both walls to the middle
   and c is a zero of their Wronskian there. For a profile symmetric about
   the middle (two mirror-image layers) the two modes are nearly degenerate:
   solve the even mode on one half, with the wall p' = 0 at the centre.

   faddeeva() is Weideman's rational approximation (SIAM J. Numer. Anal. 31,
   1497, 1994) with N = 32 terms, relative error ~1e-13 in the upper half
   plane; the lower half plane uses w(z) = 2 exp(-z^2) - conj(w(conj z)).
]]

local P = {}

local mt = {}
local function C(re, im) return setmetatable({ re = re, im = im or 0.0 }, mt) end
local function lift(a) if type(a) == "number" then return C(a, 0.0) end return a end
mt.__add = function(a, b) a, b = lift(a), lift(b); return C(a.re + b.re, a.im + b.im) end
mt.__sub = function(a, b) a, b = lift(a), lift(b); return C(a.re - b.re, a.im - b.im) end
mt.__mul = function(a, b)
   a, b = lift(a), lift(b)
   return C(a.re*b.re - a.im*b.im, a.re*b.im + a.im*b.re)
end
mt.__div = function(a, b)
   a, b = lift(a), lift(b)
   local d = b.re*b.re + b.im*b.im
   return C((a.re*b.re + a.im*b.im)/d, (a.im*b.re - a.re*b.im)/d)
end
mt.__unm = function(a) return C(-a.re, -a.im) end
mt.__tostring = function(a) return string.format("%.6g%+.6gi", a.re, a.im) end
P.C = C

function P.cabs(z) z = lift(z); return math.sqrt(z.re*z.re + z.im*z.im) end
function P.cexp(z)
   z = lift(z)
   local e = math.exp(z.re)
   return C(e*math.cos(z.im), e*math.sin(z.im))
end
function P.csqrt(z)
   z = lift(z)
   local r = P.cabs(z)
   local re = math.sqrt(math.max(0.0, (r + z.re)/2))
   local im = math.sqrt(math.max(0.0, (r - z.re)/2))
   if z.im < 0 then im = -im end
   return C(re, im)
end
local function conj(z) return C(z.re, -z.im) end

-- Weideman coefficients, computed once
local N = 32
local L = math.sqrt(N/math.sqrt(2.0))
local coef = nil
local function weideman_coefficients()
   local M = 2*N
   local M2 = 2*M
   -- f on the M2 points k = -M+1 .. M-1 plus a leading 0, then fftshift
   local f = { 0.0 }
   for k = -M + 1, M - 1 do
      local t = L*math.tan(k*math.pi/M/2)
      table.insert(f, math.exp(-t*t)*(L*L + t*t))
   end
   -- fftshift of length M2: element j (0-based) goes to (j + M) mod M2
   local g = {}
   for j = 0, M2 - 1 do g[(j + M) % M2] = f[j + 1] end
   -- real part of the DFT / M2
   local a = {}
   for n = 0, N do
      local s = 0.0
      for j = 0, M2 - 1 do s = s + g[j]*math.cos(2*math.pi*n*j/M2) end
      a[n] = s/M2
   end
   -- polynomial coefficients highest first: a(N), ..., a(1)
   local c = {}
   for n = N, 1, -1 do table.insert(c, a[n]) end
   return c
end

function P.faddeeva(z)
   z = lift(z)
   if z.im < 0 then
      local w = P.faddeeva(conj(z))
      return 2*P.cexp(-(z*z)) - conj(w)
   end
   coef = coef or weideman_coefficients()
   local iz = C(-z.im, z.re)                       -- i z
   local Zt = (L + iz)/(L - iz)
   local p = C(0.0, 0.0)
   for _, a in ipairs(coef) do p = p*Zt + a end
   local d = L - iz
   return 2*p/(d*d) + (1/math.sqrt(math.pi))/d
end

local SQRT_PI = math.sqrt(math.pi)
function P.Z(zeta)
   local w = P.faddeeva(zeta)
   return C(-SQRT_PI*w.im, SQRT_PI*w.re)           -- i sqrt(pi) w
end

function P.parallel_D(w, k, s, plasma)
   w = lift(w)
   local D = k*k - s*(w - k*(plasma.u_e or 0.0))
   for _, sp in ipairs(plasma.species) do
      local wd = w - k*(sp.v or 0.0)
      if (sp.a or 0.0) == 0.0 then
         D = D + sp.n*wd/(wd + s)
      else
         local zeta = (wd + s)/(k*sp.a)
         local Zz = P.Z(zeta)
         D = D - sp.n*(wd/(k*sp.a)*Zz + ((sp.A or 1.0) - 1.0)*(1 + zeta*Zz))
      end
   end
   return D
end

-- Secant method in the complex plane; returns the root or nil.
function P.solve(f, w0, w1)
   w0, w1 = lift(w0), lift(w1)
   local f0, f1 = f(w0), f(w1)
   for _ = 1, 200 do
      local d = f1 - f0
      if P.cabs(d) == 0 then break end
      local w2 = w1 - f1*(w1 - w0)/d
      if P.cabs(w2 - w1) < 1e-12*(1 + P.cabs(w2)) then return w2 end
      w0, f0 = w1, f1
      w1, f1 = w2, f(w2)
   end
   if P.cabs(f1) < 1e-9 then return w1 end
   return nil
end

function P.parallel_root(k, s, plasma, w0)
   w0 = lift(w0)
   return P.solve(function(w) return P.parallel_D(w, k, s, plasma) end,
                  w0, w0*1.01 + C(1e-3, 1e-3))
end

-- Largest growth rate over the wavenumbers ks; each root is continued from
-- the one of the previous k (start w0 at ks[1]).
function P.fastest(ks, s, plasma, w0)
   local best, best_k = nil, nil
   local guess = lift(w0)
   for _, k in ipairs(ks) do
      local r = P.parallel_root(k, s, plasma, guess)
      if r ~= nil then
         guess = r
         if best == nil or r.im > best.im then best, best_k = r, k end
      end
   end
   return best, best_k
end

-- Compressible shear-flow eigenmode between two walls (see SHEAR FLOW).
-- p is integrated from each wall (p = 1, p' = 0) to the middle; the
-- Wronskian of the two solutions there vanishes on an eigenmode (an entire
-- function of c, unlike the wall residual p'/p, which has poles).
function P.shear_mode(o)
   local n = 2*math.floor((o.n or 4000)/2)
   local dy = (o.y2 - o.y1)/n
   local m = n/2
   local k2 = o.k*o.k
   local function rhs(y, p, q, c)
      local w = o.U(y) - c
      return q, 2.0*o.dU(y)/w*q + k2*(1.0 - w*w/o.cf2)*p
   end
   -- from node i0 to node i1 (step +-1); ps[i], qs[i] at the nodes
   local function run(c, i0, i1, ps, qs)
      local s = (i1 > i0) and 1 or -1
      local h = s*dy
      local p, q = C(1.0, 0.0), C(0.0, 0.0)
      if ps then ps[i0], qs[i0] = p, q end
      for i = i0, i1 - s, s do
         local y = o.y1 + i*dy
         local a1, b1 = rhs(y, p, q, c)
         local a2, b2 = rhs(y + 0.5*h, p + 0.5*h*a1, q + 0.5*h*b1, c)
         local a3, b3 = rhs(y + 0.5*h, p + 0.5*h*a2, q + 0.5*h*b2, c)
         local a4, b4 = rhs(y + h, p + h*a3, q + h*b3, c)
         p = p + (h/6.0)*(a1 + 2.0*a2 + 2.0*a3 + a4)
         q = q + (h/6.0)*(b1 + 2.0*b2 + 2.0*b3 + b4)
         if ps then ps[i + s], qs[i + s] = p, q end
      end
      return p, q
   end
   local function wronskian(c)
      local pl, ql = run(c, 0, m)
      local pr, qr = run(c, n, m)
      return (pl*qr - pr*ql)/(P.cabs(pl)*P.cabs(qr) + P.cabs(pr)*P.cabs(ql))
   end
   -- secant on c; stop on the change of c
   local c1, c2 = lift(o.c0), lift(o.c0)*1.02 + C(0.0, 1e-4)
   local f1, f2 = wronskian(c1), wronskian(c2)
   local c = nil
   for _ = 1, 100 do
      local d = f2 - f1
      if P.cabs(d) == 0 then break end
      local c3 = c2 - f2*(c2 - c1)/d
      c1, f1 = c2, f2
      c2, f2 = c3, wronskian(c3)
      if P.cabs(c2 - c1) < 1e-10*(1.0 + P.cabs(c2)) then c = c2; break end
   end
   if c == nil then return nil end
   local ps, qs = {}, {}
   local pl = run(c, 0, m, ps, qs)
   local tp, tq = {}, {}
   local pr = run(c, n, m, tp, tq)
   local r = pl/pr                                       -- join the halves at the middle
   for i = m + 1, n do ps[i], qs[i] = tp[i]*r, tq[i]*r end
   local function eig(y)
      local s = math.max(0.0, math.min(n - 1e-9, (y - o.y1)/dy))
      local i = math.floor(s); local f = s - i
      local p = ps[i]*(1.0 - f) + ps[i + 1]*f
      local q = qs[i]*(1.0 - f) + qs[i + 1]*f
      local w = o.U(y) - c
      local vy = C(0.0, 1.0)*q/(o.k*w)                     -- rho i k (U - c) v_y = -p'
      local vx = (C(0.0, -o.k)*p - o.dU(y)*vy)/(C(0.0, o.k)*w)
      return p, vx, vy
   end
   return c, eig
end

return P
