--[[
   DIAMAGNETIC_CAVITY_3D: a dense plasma cloud expanding into a magnetised
   background in 3D

   A ball of cold plasma (radius R0, density n_c = 40 n0) at the centre of
   the box expands self-similarly, v = V r/R0, into a cold background n0 at
   rest in the uniform field B0 z. The diamagnetic current at the cloud edge
   expels the field: a magnetic cavity grows across B behind a compressed
   shell. The cloud loses its kinetic energy to the field pushed out, so the
   cavity stops near the magnetic stopping radius

      R_B = (6 E_k / B0^2)^(1/3),   E_k = (3/10) N_c m V^2

   (E_k = the field energy B0^2/(8 pi) (4 pi/3) R_B^3 swept out), and then
   collapses. The background inside R_B has the mass 0.6 M_A^2 N_c m
   (M_A = V/VA): for a super-Alfvenic cloud it exceeds the cloud mass and
   the swept-up background, not the field, stops the expansion (at
   M_A = 2, n_c = 10 n0 the cavity stops at 0.49 R_B). The cloud here
   expands at M_A = 0.8, where that mass is 0.38 N_c m, so the field
   energy limits the cavity. Along B nothing stops the ions and the cavity
   stretches along z. Only the share 2/3 of E_k moves across B, so the
   cavity cannot pass R_perp,max = (2/3)^(1/3) R_B = 0.87 R_B. Reference: Bashurin et al. 1983; Winske & Gary 2007 (JGR 112,
   A10303); Clark et al. 2013, Bondarenko et al. 2017 (LAPD experiments
   and hybrid runs): the hybrid cavities reach a maximum radius somewhat
   below R_B, since part of the energy goes into the swept-up background
   ions, the fast wave and the motion along B.

   Measured in the z = 0 plane through the centre: the radius at which Bz
   recovers to B0/2 along +-x and +-y (R_perp, the mean of the four), and
   along +-z on the axis (R_par); Bz at the centre; the peak |B| of the
   shell.

   Checks:
     - the field is expelled: min Bz(centre) < 0.1 B0;
     - the maximum R_perp is 0.45 .. 0.87 R_B and is reached before t_end
       (the cavity collapses: R_perp(t_end) < 0.9 max R_perp);
     - the cavity is longer along B: R_par > 1.2 R_perp at the time of the
       maximum;
     - the shell is compressed: max |B| > 1.3 B0;
     - no NaN.
   Reported: R_x and R_y, the mean radii along +-x and +-y (the quiet
   start keeps them equal).

   Measured (193 s on 6 threads): max R_perp = 0.584 R_B = 5.8 di at
   t = 11/Wci, R_par/R_perp = 1.72 there (R_par reaches 1.14 R_B), min
   Bz(centre) = 0.069 B0, max |B| = 1.86 B0 (at t ~ 4/Wci); the cavity
   closes at t ~ 23/Wci and Bz(centre) overshoots to 1.85 B0.

   Parameters: h = di, 42^3 nodes, R0 = 4 di, V = 0.8 VA (R_B = 9.9 di),
   8 particles per cell in the background (quiet lattice, d = h/2), 27 per
   cell in the cloud, cell resistivity alpha = 0.25, field_substeps = 4.

   The default grid is coarse and quick. For pictures refine it with the
   environment variables
      OPIC_CELLS_PER_DI  cells per di (default 1)
      OPIC_CLOUD_PPC     cloud particles per cell and axis (default 3)

   Output: series_cavity.csv (t*Wci, R_perp/R_B, R_x/R_B, R_y/R_B,
   R_par/R_B, Bz(centre)/B0, max|B|/B0), the x, y, z grid planes through
   the centre every 2/Wci, verification_result.txt.
]]

local here = debug.getinfo(1, "S").source:match("^@(.*[/\\])") or "./"
package.path = here .. "../../../lib/?.lua;" .. package.path

local plasma    = require("plasma")
local loading   = require("loading")
local callbacks = require("callbacks")
local verify    = require("verify")
local em_field  = require("em_field")

verify.start("DIAMAGNETIC_CAVITY_3D")

local n0 = 1.0e14
local B0 = 100.0
local sp = plasma.species{ dens = n0, B = B0 }
local di = sp.di

local function env(name, default) return tonumber(os.getenv(name) or default) end
local cells = env("OPIC_CELLS_PER_DI", 1)
local ppc   = env("OPIC_CLOUD_PPC", 3)

local h = di/cells
local N = 42*cells
pic_grid.step = h
pic_grid:resize(N, N, N)
em_field.uniform_field(pic_grid, 0.0, 0.0, 0.0, 0.0, 0.0, B0)

local x1, x2 = loading.domain(pic_grid)
local cx = 0.5*(x1 + x2)                   -- node ic in every direction
local ic = math.floor(cx/h + 0.5)
local R0 = 4.0*di
local V  = 0.8*sp.VA
local nc = 40.0*n0

pic_particle_groups:create_group("backgr", 1.0, 1.0, Diagnostics.save_grid_values)
pic_particle_groups:create_group("cloud",  1.0, 1.0, Diagnostics.save_grid_values)

local inside = loading.ball(R0, cx, cx, cx)
local n_bg = loading.lattice{ group = "backgr", dens = n0, d = h/2,
                              keep = function(x, y, z) return not inside(x, y, z) end }
local n_cl = loading.lattice{ group = "cloud", dens = nc, d = h/ppc,
                              x1 = cx - R0, x2 = cx + R0, y1 = cx - R0, y2 = cx + R0,
                              z1 = cx - R0, z2 = cx + R0, keep = inside,
                              v = loading.radial_velocity(V, R0, cx, cx, cx) }

-- kinetic energy of the cloud as loaded and the stopping radius
local Ek = 0.0
for i = 0, pic_particles.size - 1 do
   local p = pic_particles:at(i)
   local dx, dy, dz = p.r.x - cx, p.r.y - cx, p.r.z - cx
   if dx*dx + dy*dy + dz*dz <= R0*R0 then
      Ek = Ek + 0.5*sp.mi*p.ni*(p.v.x*p.v.x + p.v.y*p.v.y + p.v.z*p.v.z)
   end
end
local R_B = (6.0*Ek/(B0*B0))^(1.0/3.0)

local tau   = 0.025/sp.Wci
local t_end = 30.0/sp.Wci
local steps = plasma.steps(t_end/tau)
pic_parameters.tau = tau
pic_parameters.time_steps = steps
plasma.save_planes{ every = math.max(1, math.floor(2.0/(tau*sp.Wci) + 0.5)) }
pic_parameters.push_method      = ParticlePushAlg.Boris
pic_parameters.grid_threshold   = GridThreshold.Min_Density
pic_parameters.dens_cutoff      = 0.05*n0
pic_parameters.field_substeps   = 4
pic_parameters.resistivity      = plasma.cell_resistivity(sp, h, 0.25)
pic_parameters.Spitzer_Te_ref   = 0.0
plasma.set_scales(sp)

plasma.write_params("lua_params.txt", {
   {"case", "DIAMAGNETIC_CAVITY_3D"}, {"h/di", h/di}, {"grid", N .. "^3"},
   {"tau*Wci", tau*sp.Wci}, {"steps", steps}, {"t_end*Wci", steps*tau*sp.Wci},
   {"R0/di", R0/di}, {"V/VA", V/sp.VA}, {"n_cloud/n0", nc/n0},
   {"R_B/di (stopping)", R_B/di}, {"background particles", n_bg},
   {"cloud particles", n_cl},
})

-- Bz sits at (i, j, k + 1/2): the value at the node (i, j, ic) is the mean
-- of k = ic - 1 and ic; along z the samples are at (k + 1/2) h.
local function bz_xy(i, j)
   return 0.5*(pic_grid:at(i, j, ic - 1).B.z + pic_grid:at(i, j, ic).B.z)/B0
end

-- distance from the centre at which f(s) (s = 1, 2, ...) first reaches 1/2;
-- f(0) is the value at the centre, `off` the offset of the samples
local function radius(f, smax, off)
   local prev, sprev = f(0), off and -off or 0.0
   if prev >= 0.5 then return 0.0 end
   for s = 1, smax do
      local v = f(s)
      local pos = s + (off or 0.0)
      if v >= 0.5 then
         return (sprev + (0.5 - prev)/(v - prev)*(pos - sprev))*h
      end
      prev, sprev = v, pos
   end
   return smax*h
end

local smax = ic - 2
local function cavity()
   local rxp = radius(function(s) return bz_xy(ic + s, ic) end, smax)
   local rxm = radius(function(s) return bz_xy(ic - s, ic) end, smax)
   local ryp = radius(function(s) return bz_xy(ic, ic + s) end, smax)
   local rym = radius(function(s) return bz_xy(ic, ic - s) end, smax)
   -- along z: samples at (ic + s + 1/2) h and (ic - 1 - s + 1/2) h
   local function bz_z(k) return pic_grid:at(ic, ic, k).B.z/B0 end
   local rzp = radius(function(s) return s == 0 and bz_xy(ic, ic) or bz_z(ic + s - 1) end, smax, -0.5)
   local rzm = radius(function(s) return s == 0 and bz_xy(ic, ic) or bz_z(ic - s) end, smax, -0.5)
   local bmax = 0.0
   for i = 1, N - 2 do
      for j = 1, N - 2 do
         for k = 1, N - 2 do
            local b = pic_grid:at(i, j, k).B
            local m = math.sqrt(b.x*b.x + b.y*b.y + b.z*b.z)
            if m > bmax then bmax = m end
         end
      end
   end
   return {
      perp = 0.25*(rxp + rxm + ryp + rym), x = 0.5*(rxp + rxm), y = 0.5*(ryp + rym),
      par = 0.5*(rzp + rzm), bc = bz_xy(ic, ic), bmax = bmax/B0,
   }
end

local curve = verify.series("cavity", { "t_Wci", "R_perp_RB", "R_x_RB", "R_y_RB", "R_par_RB", "Bz_centre_B0", "max_B_B0" })
local every = math.max(1, math.floor(0.5/(tau*sp.Wci) + 0.5))
local st = { bc_min = 1.0, bmax = 0.0, best = { perp = -1.0 }, nan = false }

callbacks.install()
callbacks.on_end(function()
   local n = pic_parameters.current_time_step
   if n % every ~= 0 and n < steps then return end
   local t = n*tau*sp.Wci
   local c = cavity()
   if c.bc ~= c.bc or c.bmax ~= c.bmax then st.nan = true end
   curve.add(t, c.perp/R_B, c.x/R_B, c.y/R_B, c.par/R_B, c.bc, c.bmax)
   st.bc_min = math.min(st.bc_min, c.bc)
   st.bmax = math.max(st.bmax, c.bmax)
   if c.perp > st.best.perp then c.t = t; st.best = c end
   st.last = c
end)
callbacks.on_end(verify.at_last_step(function()
   local b, l = st.best, st.last
   verify.info(string.format("R_B = %.2f di; max R_perp = %.2f di = %.3f R_B at t*Wci = %.1f; R_perp(t_end) = %.3f R_B",
      R_B/di, b.perp/di, b.perp/R_B, b.t, l.perp/R_B))
   verify.check_true("no NaN", not st.nan)
   verify.check_true(string.format("field expelled: min Bz(centre) = %.3f B0 < 0.1", st.bc_min), st.bc_min < 0.1)
   local r_max = (2.0/3.0)^(1.0/3.0)
   verify.check_true(string.format("max R_perp / R_B = %.3f in 0.45 .. %.3f", b.perp/R_B, r_max),
      b.perp/R_B >= 0.45 and b.perp/R_B <= r_max)
   verify.check_true(string.format("collapse: R_perp(t_end) / max R_perp = %.3f < 0.9", l.perp/b.perp),
      l.perp < 0.9*b.perp)
   verify.check_true(string.format("elongated along B: R_par / R_perp = %.2f > 1.2 at the maximum", b.par/b.perp),
      b.par > 1.2*b.perp)
   verify.check_true(string.format("compressed shell: max |B| = %.2f B0 > 1.3", st.bmax), st.bmax > 1.3)
   verify.info(string.format("at the maximum R_x = %.3f R_B, R_y = %.3f R_B", b.x/R_B, b.y/R_B))
end))
