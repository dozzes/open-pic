--[[
   DECAYING_TURBULENCE: decaying 2.5D Alfvenic turbulence against a Hall-MHD
   reference

   A doubly periodic box of side L = 64 di with a guide field B0 along z.
   The initial flow and in-plane field are sums of the 14 large-scale
   Fourier modes k = k0 (m, n), m^2 + n^2 <= 9, k0 = 2 pi / L, each with the
   same amplitude and a deterministic pseudo-random phase:
      u = (dPhi/dy, -dPhi/dx),   Phi = sum (a_u/|k|) cos(k.x + phi_u(k)),
      B_perp = curl(Az z),       Az  = sum (a_b/|k|) cos(k.x + phi_b(k)),
      phi(m, n) = 2 pi frac(sin(12.9898 m + 78.233 n + s) 43758.5453),
   s = 0.37 (flow) and 1.91 (field); rms u = 0.3 VA, rms B_perp = 0.3 B0
   (equal kinetic and magnetic energies, no cross helicity), uniform
   density. The eddies interact (nonlinear time 1/(k u) ~ 11/Wci at
   k = 3 k0), the energy cascades to small scales and is dissipated by the
   resistivity, the ion kinetics and the grid.

   Reference: tools/hall_mhd_reference.py --problem turb (the same initial
   state: turb_modes() there is the definition), compressible 2.5D Hall-MHD
   with an isothermal closure c^2 = 0.58 VA^2 (as ORSZAG_TANG) and the
   magnetic diffusivity of the hybrid run (eta c^2/(4 pi) = 0.02 VA h),
   pseudo-spectral 256^2.

   Energies, in units of E0 = K(0) + W(0):
      K = sum n mi |U|^2 / 2 dV   (bulk ion flow, from the grid moments;
                                   K(0) from the loaded flow)
      W = sum (|B|^2 - B0^2)/(8 pi) dV
   The cascade: the share of the magnetic fluctuation power (2D DFT of
   Bx, By, Bz - <Bz> on the plane z = NZ/2) at |k| > 3.5 k0, zero at t = 0.
   The hybrid model conserves E_tot = ion energy + W + electron free energy
   + Ohmic heat (see ORSZAG_TANG).

   Checks:
     - K/E0 within 0.025 and W/E0 within 0.02 of the reference at every 4/Wci
       over the run (t_end = 64/Wci, about six nonlinear times);
     - the cascade: the high-k share of the magnetic power follows the
       reference within 0.02 at every 8/Wci (it rises from 0 to ~0.3);
     - the decay: (K + W)/E0 at t_end within 0.025 of the reference;
     - E_tot is conserved within 1.5 % of E0. It grows steadily by the
       particle noise: the electron pressure work does not match the change
       of the electron free energy exactly. The growth from t = 4 to 12/Wci
       is 0.0036 and 0.0014 E0 with 27 and 64 particles per cell. The Ue x B
       term of Ohm's law does no work, as its products are taken on the cell
       edges (calc_electric_field); the product of separate face averages of
       Ue and B added 0.0011 E0 to that growth for any number of particles;
     - no NaN, no lost particles.
   Info: the shell spectrum of the magnetic power at t_end (series file)
   against the reference.

   Parameters: h = di, 66 x 66 x 6 nodes (64 x 64 x 4 cells, periodic in
   all directions), 125 particles per cell with a quiet start, vth_i =
   0.2 VA, beta_e = 1 (isothermal), tau = 0.05/Wci, field_substeps = 2, cell
   resistivity alpha = 0.02.

   Output: series_turb_energy.csv (t*Wci, K/E0, W/E0, high-k share, the
   reference values, E_tot/E0), series_turb_spectrum.csv (k/k0, shell share
   of the magnetic power at t_end, reference), grid planes z = NZ/2 every
   1/8 of the run, verification_result.txt.

   Measured (150 s on 13 threads): max |K/E0 - ref| = 0.016,
   max |W/E0 - ref| = 0.004, max |share - ref| = 0.007; at t_end
   (K + W)/E0 = 0.755 (ref 0.770), high-k share 0.314 (ref 0.314);
   E_tot drift 0.010 E0; spectrum share in k/k0 = 4..7: 0.253 (ref 0.254),
   8..15: 0.048 (ref 0.049).
]]

local here = debug.getinfo(1, "S").source:match("^@(.*[/\\])") or "./"
package.path = here .. "../../../lib/?.lua;" .. package.path

local plasma    = require("plasma")
local loading   = require("loading")
local callbacks = require("callbacks")
local verify    = require("verify")

verify.start("DECAYING_TURBULENCE")

local n0 = 1.0e14
local B0 = 100.0
local sp = plasma.species{ dens = n0, B = B0 }
local di = sp.di

local h = di
local NX, NY, NZ = 66, 66, 6
pic_grid.step = h
pic_grid:resize(NX, NY, NZ)
pic_parameters.periodic_x = true
pic_parameters.periodic_y = true
pic_parameters.periodic_z = true

local x1, x2, y1, y2 = loading.domain(pic_grid)
local L   = x2 - x1
local k0  = 2.0*math.pi/L
local v0  = 0.3*sp.VA                  -- rms flow
local b0  = 0.3*B0                     -- rms in-plane field
local vth = 0.2*sp.VA
local Te  = plasma.Te_of_beta(sp, 1.0)
local cs  = plasma.isothermal_electrons(sp, Te)
local c   = plasma.c
local KMAX = 3

-- reference: t*Wci, K/E0, W/E0, high-k share
-- (tools/hall_mhd_reference.py --problem turb --n 256 --dt 0.01 --v0 0.3 --b0 0.3 --eta 0.02)
local REF = {
   {   0.0, 0.50000, 0.50000, 0.00000 },
   {   4.0, 0.49237, 0.49842, 0.04477 },
   {   8.0, 0.45540, 0.52411, 0.10783 },
   {  12.0, 0.42298, 0.55063, 0.16838 },
   {  16.0, 0.39726, 0.56808, 0.22653 },
   {  20.0, 0.37251, 0.58105, 0.26634 },
   {  24.0, 0.35103, 0.58893, 0.30094 },
   {  28.0, 0.34054, 0.58793, 0.32372 },
   {  32.0, 0.32739, 0.58584, 0.34015 },
   {  36.0, 0.31711, 0.57932, 0.35218 },
   {  40.0, 0.30591, 0.57260, 0.35368 },
   {  44.0, 0.29097, 0.56713, 0.35059 },
   {  48.0, 0.28144, 0.55875, 0.34297 },
   {  52.0, 0.27150, 0.54786, 0.33175 },
   {  56.0, 0.26511, 0.53377, 0.32560 },
   {  60.0, 0.26144, 0.52202, 0.32303 },
   {  64.0, 0.25229, 0.51755, 0.31379 },
}
-- reference shell spectrum at t_end: k/k0, share of the magnetic power
local REF_SPEC = {
   3.1654e-01, 1.8134e-01, 1.8833e-01, 1.3526e-01, 5.8480e-02, 3.5442e-02,
   2.4875e-02, 1.3980e-02, 1.1682e-02, 6.5998e-03, 5.5578e-03, 2.8423e-03,
   3.7562e-03, 2.1260e-03, 2.2034e-03, 2.1172e-03, 1.6555e-03, 1.3855e-03,
   1.1362e-03, 7.9189e-04, 7.6990e-04, 6.1326e-04, 4.3984e-04, 3.8954e-04,
}

-- the modes (tools/hall_mhd_reference.py: turb_modes)
local function hash_phase(m, n, s)
   local v = math.sin(12.9898*m + 78.233*n + s)*43758.5453
   return 2.0*math.pi*(v - math.floor(v))
end
local modes = {}
for n = 0, KMAX do
   for m = -KMAX, KMAX do
      if not ((n == 0 and m <= 0) or m*m + n*n > KMAX*KMAX) then
         table.insert(modes, { m = m, n = n, kk = k0*math.sqrt(m*m + n*n),
                               pu = hash_phase(m, n, 0.37), pb = hash_phase(m, n, 1.91) })
      end
   end
end
local cu = v0*math.sqrt(2.0/#modes)
local cb = b0*math.sqrt(2.0/#modes)

-- x', y' from the box corner
local function flow(xp, yp)
   local ux, uy = 0.0, 0.0
   for _, q in ipairs(modes) do
      local s = math.sin(k0*(q.m*xp + q.n*yp) + q.pu)
      ux = ux - cu*k0*q.n/q.kk*s
      uy = uy + cu*k0*q.m/q.kk*s
   end
   return ux, uy
end
local function field(xp, yp)                     -- in-plane B
   local bx, by = 0.0, 0.0
   for _, q in ipairs(modes) do
      local s = math.sin(k0*(q.m*xp + q.n*yp) + q.pb)
      bx = bx - cb*k0*q.n/q.kk*s
      by = by + cb*k0*q.m/q.kk*s
   end
   return bx, by
end
-- Az at the Ez points (i + 1/2, j + 1/2): x' = (i - 1/2) h; the discrete
-- div B is zero
local function Az(i, j)
   local xp, yp = (i - 0.5)*h, (j - 0.5)*h
   local a = 0.0
   for _, q in ipairs(modes) do
      a = a + cb/q.kk*math.cos(k0*(q.m*xp + q.n*yp) + q.pb)
   end
   return a
end
local AZ = {}
for i = -1, NX - 1 do
   AZ[i] = {}
   for j = -1, NY - 1 do AZ[i][j] = Az(i, j) end
end
for i = 0, NX - 1 do
   for j = 0, NY - 1 do
      local bx =  (AZ[i][j] - AZ[i][j - 1])/h                -- (i + 1/2, j)
      local by = -(AZ[i][j] - AZ[i - 1][j])/h                -- (i, j + 1/2)
      -- E = -u x B / c at the face points
      local _, uy1 = flow((i - 1)*h, (j - 0.5)*h)             -- (i, j + 1/2)
      local ux2 = flow((i - 0.5)*h, (j - 1)*h)                -- (i + 1/2, j)
      local xc, yc = (i - 0.5)*h, (j - 0.5)*h                 -- (i + 1/2, j + 1/2)
      local ux, uy = flow(xc, yc)
      local bxc, byc = field(xc, yc)
      for k = 0, NZ - 1 do
         local cell = pic_grid:at(i, j, k)
         cell.B.x, cell.B.y, cell.B.z = bx, by, B0
         cell.E.x, cell.E.y, cell.E.z = -uy1*B0/c, ux2*B0/c, -(ux*byc - uy*bxc)/c
      end
   end
end

pic_particle_groups:create_group("ions", 1.0, 1.0, Diagnostics.save_grid_values)
local quiet = loading.quiet_maxwellian(h, 5, { vth, vth, vth }, nil, 4711)
local parts = loading.lattice{ group = "ions", dens = n0, d = h/5,
   v = function(x, y, z)
      local wx, wy, wz = quiet(x, y, z)
      local ux, uy = flow(x - x1, y - y1)
      return ux + wx, uy + wy, wz
   end }

local tau   = 0.05/sp.Wci
local steps = plasma.steps(64.0/(tau*sp.Wci))
pic_parameters.tau = tau
pic_parameters.time_steps = steps
plasma.save_planes{ every = math.max(1, math.floor(steps/8)), x = false, y = false, z = math.floor(NZ/2) }
pic_parameters.push_method    = ParticlePushAlg.Boris
pic_parameters.grid_threshold = GridThreshold.Min_Density
pic_parameters.dens_cutoff    = 0.05*n0
pic_parameters.field_substeps = 2
local ALPHA = 0.02                     -- the reference has the same eta
local eta = plasma.cell_resistivity(sp, h, ALPHA)
pic_parameters.resistivity    = eta
pic_parameters.Spitzer_Te_ref = 0.0
plasma.set_scales(sp)

plasma.write_params("lua_params.txt", {
   {"case", "DECAYING_TURBULENCE"}, {"h/di", h/di}, {"tau*Wci", tau*sp.Wci},
   {"grid", NX .. "x" .. NY .. "x" .. NZ}, {"steps", steps}, {"t_end*Wci", steps*tau*sp.Wci},
   {"L/di", L/di}, {"modes", #modes}, {"u_rms/VA", v0/sp.VA}, {"b_rms/B0", b0/B0},
   {"beta_e", 1.0}, {"c_s/VA", cs/sp.VA}, {"vth_i/VA", vth/sp.VA}, {"particles", parts},
})

-- Energies (erg) of the interior cells 1..n-2 (each periodic cell once)
local dV = h*h*h
local function grid_energies()
   local K, W, F = 0.0, 0.0, 0.0
   for i = 1, NX - 2 do
      for j = 1, NY - 2 do
         for k = 1, NZ - 2 do
            local cell = pic_grid:at(i, j, k)
            local ux = 0.5*(cell.UP.x + pic_grid:at(i + 1, j, k).UP.x)
            local uy = 0.5*(cell.UP.y + pic_grid:at(i, j + 1, k).UP.y)
            local uz = 0.5*(cell.UP.z + pic_grid:at(i, j, k + 1).UP.z)
            local n  = cell.NP
            K = K + 0.5*sp.mi*n*(ux*ux + uy*uy + uz*uz)
            local b = cell.B
            W = W + (b.x*b.x + b.y*b.y + b.z*b.z - B0*B0)/(8.0*math.pi)
            if n > 0.0 then F = F + plasma.kB*Te*n*math.log(n/n0) end
         end
      end
   end
   return K*dV, W*dV, F*dV
end

local function ion_energy()
   local s = 0.0
   for p = 0, pic_particles.size - 1 do
      local q = pic_particles:at(p)
      if not q.inactive then
         local v = q.v
         s = s + q.ni*(v.x*v.x + v.y*v.y + v.z*v.z)
      end
   end
   return 0.5*sp.mi*s
end

-- Ohmic power sum eta J^2 dV (erg/s), J = c curl B / (4 pi) at the E points
local function joule_power()
   local s = 0.0
   local k = math.floor(NZ/2)
   for i = 1, NX - 2 do
      for j = 1, NY - 2 do
         local c00 = pic_grid:at(i, j, k)
         local c10 = pic_grid:at(i + 1, j, k)
         local c01 = pic_grid:at(i, j + 1, k)
         local jz = (c10.B.y - c00.B.y - c01.B.x + c00.B.x)/h
         local jx = (c01.B.z - c00.B.z)/h
         local jy = -(c10.B.z - c00.B.z)/h
         s = s + jx*jx + jy*jy + jz*jz
      end
   end
   return eta*(plasma.c/(4.0*math.pi))^2*s*dV*(NZ - 2)
end

-- Power spectrum of the magnetic fluctuations on the plane z = NZ/2:
-- P(m, n) = sum over Bx, By, Bz - <Bz> of |DFT|^2 (a separable DFT over the
-- N x N interior cells); returns P[m][n] with m, n in 0..N-1
local N = NX - 2
local COS, SIN = {}, {}
for q = 0, N - 1 do COS[q] = math.cos(2.0*math.pi*q/N); SIN[q] = math.sin(2.0*math.pi*q/N) end
local function power_spectrum()
   local kz = math.floor(NZ/2)
   local P = {}
   for m = 0, N - 1 do P[m] = {}; for n = 0, N - 1 do P[m][n] = 0.0 end end
   local comps = {
      function(cl) return cl.B.x end,
      function(cl) return cl.B.y end,
      function(cl) return cl.B.z - B0 end,
   }
   for _, get in ipairs(comps) do
      local f = {}
      for i = 0, N - 1 do
         f[i] = {}
         for j = 0, N - 1 do f[i][j] = get(pic_grid:at(i + 1, j + 1, kz)) end
      end
      -- along x: R + i I (m, j)
      local R, I = {}, {}
      for m = 0, N - 1 do
         local r, im = {}, {}
         for j = 0, N - 1 do r[j] = 0.0; im[j] = 0.0 end
         for i = 0, N - 1 do
            local q = (m*i) % N
            local cq, sq = COS[q], SIN[q]
            local fi = f[i]
            for j = 0, N - 1 do
               r[j] = r[j] + fi[j]*cq
               im[j] = im[j] - fi[j]*sq
            end
         end
         R[m], I[m] = r, im
      end
      -- along y
      for m = 0, N - 1 do
         local r, im, Pm = R[m], I[m], P[m]
         for n = 0, N - 1 do
            local sr, si = 0.0, 0.0
            for j = 0, N - 1 do
               local q = (n*j) % N
               local cq, sq = COS[q], SIN[q]
               sr = sr + r[j]*cq + im[j]*sq
               si = si + im[j]*cq - r[j]*sq
            end
            Pm[n] = Pm[n] + sr*sr + si*si
         end
      end
   end
   P[0][0] = 0.0
   return P
end
local function kabs(m, n)
   local a = m < N/2 and m or m - N
   local b = n < N/2 and n or n - N
   return math.sqrt(a*a + b*b)
end
local function high_share(P)
   local tot, hi = 0.0, 0.0
   for m = 0, N - 1 do
      for n = 0, N - 1 do
         tot = tot + P[m][n]
         if kabs(m, n) > KMAX + 0.5 then hi = hi + P[m][n] end
      end
   end
   return tot > 0.0 and hi/tot or 0.0
end
local function shells(P)
   local s, tot = {}, 0.0
   for q = 1, N/2 do s[q] = 0.0 end
   for m = 0, N - 1 do
      for n = 0, N - 1 do
         tot = tot + P[m][n]
         local q = math.floor(kabs(m, n) + 0.5)
         if q >= 1 and q <= N/2 then s[q] = s[q] + P[m][n] end
      end
   end
   for q = 1, N/2 do s[q] = s[q]/tot end
   return s
end

local _, W0, F0 = grid_energies()
-- the grid moments are computed in the first step: K(0) of the loaded flow
local K0 = 0.5*sp.mi*n0*v0*v0*L*L*(NZ - 2)*h
local Ei0 = ion_energy()
local E0 = K0 + W0
local Etot0 = Ei0 + W0 + F0
local joule, joule_P, joule_t = 0.0, joule_power(), 0.0
local share0 = high_share(power_spectrum())

-- reference at a sample time (nil between the samples)
local function ref_at(t)
   for _, r in ipairs(REF) do
      if math.abs(r[1] - t) < 1e-6 then return r end
   end
   return nil
end

local curve = verify.series("turb_energy", { "t_Wci", "K_E0", "W_E0", "high_share",
                                             "K_ref", "W_ref", "share_ref", "Etot_E0" })
local rec = { Et = {}, dK = 0.0, dW = 0.0, dS = 0.0, last = nil }
local function sample(t, with_spectrum)
   local K, W, F = grid_energies()
   local Ei = ion_energy()
   local Et = (Ei + W + F + joule)/E0
   local r = ref_at(t)
   local sh = -1.0
   if with_spectrum then sh = high_share(power_spectrum()) end
   curve.add(t, K/E0, W/E0, sh, r and r[2] or -1, r and r[3] or -1, r and r[4] or -1, Et)
   table.insert(rec.Et, Et)
   if r then
      rec.dK = math.max(rec.dK, math.abs(K/E0 - r[2]))
      rec.dW = math.max(rec.dW, math.abs(W/E0 - r[3]))
      if with_spectrum then rec.dS = math.max(rec.dS, math.abs(sh - r[4])) end
      rec.last = { t = t, KW = (K + W)/E0, KWref = r[2] + r[3], share = sh, share_ref = r[4] }
   end
   if K ~= K or W ~= W then rec.nan = true end
end

callbacks.install()
local every = math.max(1, math.floor(4.0/(tau*sp.Wci) + 0.5))   -- every 4/Wci
local every_j = 5
callbacks.on_end(function()
   local n = pic_parameters.current_time_step
   if n % every_j == 0 then                     -- trapezoid in time
      local t, P = n*tau, joule_power()
      joule = joule + 0.5*(P + joule_P)*(t - joule_t)
      joule_P, joule_t = P, t
   end
   if n % every == 0 then
      local t = n*tau*sp.Wci
      sample(t, (n/every) % 2 == 0)             -- the spectrum every 8/Wci
   end
end)
callbacks.on_end(verify.at_last_step(function()
   local spec = shells(power_spectrum())
   local sc = verify.series("turb_spectrum", { "k_k0", "share", "share_ref" })
   for q = 1, N/2 do sc.add(q, spec[q], REF_SPEC[q] or -1) end
   verify.info(string.format("initial energies: K = %.4e erg, W = %.4e erg (K/W = %.4f), high-k share %.2e",
      K0, W0, K0/W0, share0))
   verify.check_true("no NaN in the energies", not rec.nan)
   verify.check("max |K/E0 - reference| over the run", rec.dK, 0.025)
   verify.check("max |W/E0 - reference| over the run", rec.dW, 0.02)
   verify.check("cascade: max |high-k share - reference| over the run", rec.dS, 0.02)
   local l = rec.last
   verify.info(string.format("t*Wci = %.0f: (K + W)/E0 = %.4f (reference %.4f), high-k share %.3f (reference %.3f)",
      l.t, l.KW, l.KWref, l.share, l.share_ref))
   verify.check("decay: |(K + W)/E0 - reference| at t_end", math.abs(l.KW - l.KWref), 0.025)
   local dE = 0.0
   for i = 1, #rec.Et do dE = math.max(dE, math.abs(rec.Et[i] - Etot0/E0)) end
   verify.check("energy budget: max |E_tot + Joule - E_tot(0)| / E0", dE, 0.015)
   local s4, s8 = 0.0, 0.0
   for q = 4, 7 do s4 = s4 + spec[q] end
   for q = 8, 15 do s8 = s8 + spec[q] end
   local r4, r8 = 0.0, 0.0
   for q = 4, 7 do r4 = r4 + (REF_SPEC[q] or 0) end
   for q = 8, 15 do r8 = r8 + (REF_SPEC[q] or 0) end
   verify.info(string.format("spectrum at t_end: share in k/k0 = 4..7: %.3f (reference %.3f), 8..15: %.4f (reference %.4f)",
      s4, r4, s8, r8))
   verify.check("lost particles", parts - pic_particles:active_count(), 0)
end))
