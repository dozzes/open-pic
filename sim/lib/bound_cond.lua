--[[
NAME
   bound_cond

FUNCTIONS
   nonperturbed_NP(grid)
   nonperturbed_UP(grid)
   nonperturbed_UE(grid)
   nonperturbed_MF(grid)
   nonperturbed_EF(grid)
   nonperturbed_grp_NP(grid)
   nonperturbed_grp_UP(grid)

NOTES
   Zero-gradient boundary conditions for a box open on all six faces, the
   reference for grid:zero_gradient (src/grid/boundary.h). Along z, then y,
   then x the outermost layer inside the box and the ghost layers beyond it
   take the value of the next layer. The box spans nodes 1..n-1, so the two
   sides are mirror images only if the high one depends on the staggering:
      values on nodes      0, 1 <- 2   and   n-1 <- n-2
      values between them  0, 1 <- 2   and   n-2, n-1 <- n-3
   With pic_parameters.outflow_x_high (a flow leaves the box through the high
   x side) the values on nodes follow the second rule there too: B frozen on
   node n-2 would feed what the flow carries out back into the box.
]]

local P = {}

if _REQUIREDNAME == nil then
   bound_cond = P
else
   _G[_REQUIREDNAME] = P
end

-- One axis (1 = x, 2 = y, 3 = z) of one scalar: get(cell), set(cell, value).
local function copy_axis(grid, ax, on_node, get, set)
   local n = { grid:size_x(), grid:size_y(), grid:size_z() }
   local a, b = ax == 1 and 2 or 1, ax == 3 and 2 or 3
   local outflow = ax == 1 and pic_parameters.outflow_x_high
   local hi = (on_node and not outflow) and n[ax] - 2 or n[ax] - 3
   local c = {}
   local function at(m)
      c[ax] = m
      return grid:at(c[1], c[2], c[3])
   end
   for i = 0, n[a] - 1 do
   for j = 0, n[b] - 1 do
      c[a], c[b] = i, j
      local low, high = get(at(2)), get(at(hi))
      set(at(0), low)
      set(at(1), low)
      for m = hi + 1, n[ax] - 1 do set(at(m), high) end
   end
   end
end

local function center(field)
   local function get(c) return c[field] end
   local function set(c, v) c[field] = v end
   return function(grid)
      for ax = 3, 1, -1 do copy_axis(grid, ax, false, get, set) end
   end
end

-- Faces (UP, UE, E): component c is on the nodes along c only; edges (B):
-- on the nodes along the two other axes.
local function vector(field, on_edges)
   return function(grid)
      for ax = 3, 1, -1 do
         for i, comp in ipairs{ "x", "y", "z" } do
            copy_axis(grid, ax, (i == ax) ~= on_edges,
                      function(c) return c[field][comp] end,
                      function(c, v) c[field][comp] = v end)
         end
      end
   end
end

P.nonperturbed_NP     = center("NP")
P.nonperturbed_UP     = vector("UP", false)
P.nonperturbed_UE     = vector("UE", false)
P.nonperturbed_MF     = vector("B", true)
P.nonperturbed_EF     = vector("E", false)
P.nonperturbed_grp_NP = P.nonperturbed_NP
P.nonperturbed_grp_UP = P.nonperturbed_UP

return P
