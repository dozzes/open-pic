--[[
   VERIFICATION: symmetry of an exploding cloud

   A ball of plasma (radius R = 3 di, density 10 n0) at the centre of a cubic
   box expands with v = V r/R, V = 2 VA, into a cold background at rest in
   B0 = B0 z. The start has every symmetry a ball in a uniform field can have,
   and the equations keep three of them:
      mirror     z -> -z            n, Bz even;  Bx, By odd
      inversion  r -> -r            n, B even (B is a pseudovector)
      turn       (x, y) -> (-y, x)  n, Bz unchanged;  (Bx, By) turn too
   The numerical solution must keep them to rounding: the grid, the particle
   lattices, the scatter and the gather, the Yee update, the order of the loops
   and the walls may not prefer a side. A half-cell offset of the cloud, a wall
   that copies another layer on one side, or an index that is off by one in one
   component breaks at least one of them at the level of the truncation error.

   The mirror x -> -x alone is not a symmetry: it turns B over, and the Hall
   term follows the sign of B. Its difference must be large, which shows that
   the run is three-dimensional and that the comparison can see a difference.

   Positions (h = 1, N nodes per axis, box from node 1 to node N - 1): a value
   on node q has its image on node N - q, a value half-way between the nodes q
   and q + 1 (index q) at index N - 1 - q. NP sits half-way along all axes,
   each component of B half-way along its own axis and on nodes along the
   others. The comparison covers the whole box, the walls included.

   Parameters: h = di, 26^3 nodes (24^3 cells, centre on a node), 8 particles
   per cell in the background, 27 in the cloud, resistivity as in
   CLOUD_EXPANSION. The run lasts 9/Wci: the cavity opens and the first cloud
   ions leave through the walls, so absorption at the walls is tested as well.

   Checks: density and field of the three symmetries, largest difference over
   the box and over all samples; x -> -x differs; the cavity opened; ions left.
]]

local here = debug.getinfo(1, "S").source:match("^@(.*[/\\])") or "./"
package.path = here .. "../../../lib/?.lua;" .. package.path

local plasma    = require("plasma")
local loading   = require("loading")
local callbacks = require("callbacks")
local monitor   = require("monitor")
local em_field  = require("em_field")
local verify    = require("verify")

verify.start("MIRROR_SYMMETRY")

local n0 = 1.0e14
local B0 = 100.0
local sp = plasma.species{ dens = n0, B = B0 }

local h = sp.di
local N = 26
pic_grid.step = h
pic_grid:resize(N, N, N)
em_field.uniform_field(pic_grid, 0.0, 0.0, 0.0, 0.0, 0.0, B0)

local x1, x2 = loading.domain(pic_grid)
local cx = 0.5*(x1 + x2)                      -- node N/2
local R  = 3.0*sp.di
local V  = 2.0*sp.VA
local nc = 10.0*n0

pic_particle_groups:create_group("backgr", 1.0, 1.0, Diagnostics.save_grid_values)
pic_particle_groups:create_group("cloud",  1.0, 1.0, Diagnostics.save_grid_values)

local inside = loading.ball(R, cx, cx, cx)
local parts = loading.lattice{ group = "backgr", dens = n0, d = h/2,
                               keep = function(x, y, z) return not inside(x, y, z) end }
parts = parts + loading.lattice{ group = "cloud", dens = nc, d = h/3,
                                 x1 = cx - R, x2 = cx + R, y1 = cx - R, y2 = cx + R,
                                 z1 = cx - R, z2 = cx + R, keep = inside,
                                 v = loading.radial_velocity(V, R, cx, cx, cx) }

local tau   = monitor.time_step{ sp = sp, h = h, V = V, B_max = 2.0*B0 }
local steps = plasma.steps(9.0/(sp.Wci*tau))

pic_parameters.tau = tau
pic_parameters.time_steps = steps
pic_parameters.save_time_steps = steps
pic_parameters.save_grid_x_plains = false
pic_parameters.save_grid_y_plains = false
pic_parameters.save_grid_z_plains = false
pic_parameters.push_method    = ParticlePushAlg.Boris
pic_parameters.grid_threshold = GridThreshold.Local_CFL
pic_parameters.cfl_severity   = CFLSeverity.Stop
pic_parameters.dens_cutoff    = 0.05*n0
pic_parameters.resistivity    = plasma.cell_resistivity(sp, h, 0.25)
pic_parameters.Spitzer_Te_ref = 0.0
plasma.set_scales(sp)

plasma.write_params("lua_params.txt", {
   {"case", "MIRROR_SYMMETRY"}, {"h/di", h/sp.di}, {"grid", N .. "^3"},
   {"tau*Wci", tau*sp.Wci}, {"steps", steps}, {"R/di", R/sp.di}, {"V/VA", V/sp.VA},
   {"n_cloud/n0", nc/n0}, {"particles", parts},
})

-- half[a]: the value sits half-way between two nodes along axis a
local fields = {
   n  = { half = { true,  true,  true  }, get = function(c) return c.NP/n0 end },
   Bx = { half = { true,  false, false }, get = function(c) return c.B.x/B0 end },
   By = { half = { false, true,  false }, get = function(c) return c.B.y/B0 end },
   Bz = { half = { false, false, true  }, get = function(c) return c.B.z/B0 end },
}

local function image(q, half) return half and N - 1 - q or N - q end

-- { a, b, sign }: the value of b at the image point is sign times that of a
local symmetries = {
   { name = "mirror z -> -z", col = "mirror_z",
     n = { { "n", "n", 1 } }, B = { { "Bx", "Bx", -1 }, { "By", "By", -1 }, { "Bz", "Bz", 1 } },
     map = function(i, j, k, s) return i, j, image(k, s[3]) end },
   { name = "inversion r -> -r", col = "inversion",
     n = { { "n", "n", 1 } }, B = { { "Bx", "Bx", 1 }, { "By", "By", 1 }, { "Bz", "Bz", 1 } },
     map = function(i, j, k, s) return image(i, s[1]), image(j, s[2]), image(k, s[3]) end },
   { name = "turn by 90 degrees", col = "turn",
     n = { { "n", "n", 1 } }, B = { { "Bx", "By", 1 }, { "By", "Bx", -1 }, { "Bz", "Bz", 1 } },
     map = function(i, j, k, s) return image(j, s[2]), i, k end },
}
local mirror_x = function(i, j, k, s) return image(i, s[1]), j, k end

local function index(i, j, k) return (i*N + j)*N + k end

local function last(half) return half and N - 2 or N - 1 end

local function read_fields()
   local val = {}
   for name in pairs(fields) do val[name] = {} end
   for i = 1, N - 1 do
   for j = 1, N - 1 do
   for k = 1, N - 1 do
      local c, q = pic_grid:at(i, j, k), index(i, j, k)
      for name, f in pairs(fields) do val[name][q] = f.get(c) end
   end
   end
   end
   return val
end

local function difference(val, pair, map)
   local a, b, sign = val[pair[1]], val[pair[2]], pair[3]
   local s = fields[pair[1]].half
   local m = 0.0
   for i = 1, last(s[1]) do
   for j = 1, last(s[2]) do
   for k = 1, last(s[3]) do
      local d = math.abs(b[index(map(i, j, k, s))] - sign*a[index(i, j, k)])
      if d ~= d then return math.huge end         -- NaN
      if d > m then m = d end
   end
   end
   end
   return m
end

local cols = { "t_Wci" }
for _, q in ipairs(symmetries) do
   q.worst = { n = 0.0, B = 0.0 }
   table.insert(cols, q.col .. "_n")
   table.insert(cols, q.col .. "_B")
end
table.insert(cols, "mirror_x_n")
table.insert(cols, "min_Bz")
local curve = verify.series("symmetry", cols)

local asym_x, Bz_min = 0.0, math.huge

local function sample()
   local val = read_fields()
   local row = { pic_parameters.current_time_step*tau*sp.Wci }
   for _, q in ipairs(symmetries) do
      for _, what in ipairs({ "n", "B" }) do
         local m = 0.0
         for _, pair in ipairs(q[what]) do m = math.max(m, difference(val, pair, q.map)) end
         q.worst[what] = math.max(q.worst[what], m)
         table.insert(row, m)
      end
   end
   local ax = difference(val, { "n", "n", 1 }, mirror_x)
   asym_x = math.max(asym_x, ax)
   local bz = math.huge
   for i = 1, N - 1 do
   for j = 1, N - 1 do
   for k = 1, N - 2 do bz = math.min(bz, val.Bz[index(i, j, k)]) end
   end
   end
   Bz_min = math.min(Bz_min, bz)
   table.insert(row, ax)
   table.insert(row, bz)
   curve.add(table.unpack(row))
end

callbacks.install()
local every = math.max(1, math.floor(steps/9))
callbacks.on_end(function()
   local step = pic_parameters.current_time_step
   if step % every == 0 or step >= steps then sample() end
end)
callbacks.on_end(verify.at_last_step(function()
   for _, q in ipairs(symmetries) do
      verify.check(q.name .. ": density, max difference / n0", q.worst.n, 1e-9)
      verify.check(q.name .. ": field, max difference / B0", q.worst.B, 1e-9)
   end
   local left = parts - pic_particles:active_count()
   verify.info(string.format("x -> -x alone: density differs by up to %.3f n0", asym_x))
   verify.info(string.format("smallest Bz = %.3f B0, %d of %d particles left the box", Bz_min, left, parts))
   verify.check_true("x -> -x alone is broken (Hall term), > 0.01 n0", asym_x > 0.01)
   verify.check_true("the cavity opened: min Bz < 0.5 B0", Bz_min < 0.5)
   verify.check_true("ions left through the walls", left > 0)
end))
