--[[
NAME
   callbacks

FUNCTIONS
   install(overrides)   defines the global functions the engine calls
   on_begin(f)          adds f() to on_iteration_begin
   on_end(f)            adds f() to on_iteration_end
   on_moved(f)          adds f() to on_particles_moved_full_time
   no_op()              boundary function that leaves the field as computed

NOTES
   The engine calls these Lua globals during a time step:
      on_iteration_begin, on_set_boundary_MF, on_set_boundary_UE,
      on_set_boundary_EF, on_set_boundary_UP, on_set_boundary_NP,
      on_set_boundary_group_UP(dg), on_set_boundary_group_NP(dg),
      on_particles_moved_full_time, on_iteration_end.
   A missing boundary function stops the run, so install() defines all of
   them. By default every boundary is "nonperturbed" (zero gradient, see
   bound_cond and grid:zero_gradient); a task replaces any of them:
      callbacks.install{ EF = function(grid) ... end }
   Grid boundary overrides get pic_grid, group overrides get the group grid.
]]

local bound_cond = require("bound_cond")

local P = {}

local hooks = { begin = {}, finish = {}, moved = {} }

local function run(list)
   for _, f in ipairs(list) do f() end
end

function P.no_op() end

-- Zero-gradient boundaries computed by the engine (grid:zero_gradient), the
-- same layers as the Lua reference bound_cond.nonperturbed_* but much faster.
local function zg(field)
   return function(grid) grid:zero_gradient(field) end
end

P.nonperturbed = {
   NP = zg("NP"), UP = zg("UP"), UE = zg("UE"), EF = zg("E"), MF = zg("B"),
   group_NP = zg("NP"), group_UP = zg("UP"),
}

-- The Lua reference implementation (slow; kept for checks and for edits).
P.nonperturbed_lua = {
   NP       = bound_cond.nonperturbed_NP,
   UP       = bound_cond.nonperturbed_UP,
   UE       = bound_cond.nonperturbed_UE,
   EF       = bound_cond.nonperturbed_EF,
   MF       = bound_cond.nonperturbed_MF,
   group_NP = bound_cond.nonperturbed_grp_NP,
   group_UP = bound_cond.nonperturbed_grp_UP,
}

local defaults = P.nonperturbed

function P.install(overrides)
   overrides = overrides or {}
   local bc = {}
   for name, f in pairs(defaults) do
      bc[name] = overrides[name] or f
   end

   on_set_boundary_NP       = function() bc.NP(pic_grid) end
   on_set_boundary_UP       = function() bc.UP(pic_grid) end
   on_set_boundary_UE       = function() bc.UE(pic_grid) end
   on_set_boundary_EF       = function() bc.EF(pic_grid) end
   on_set_boundary_MF       = function() bc.MF(pic_grid) end
   on_set_boundary_group_NP = function(dg) bc.group_NP(dg) end
   on_set_boundary_group_UP = function(dg) bc.group_UP(dg) end

   on_iteration_begin           = function() run(hooks.begin) end
   on_iteration_end             = function() run(hooks.finish) end
   on_particles_moved_half_time = function() end
   on_particles_moved_full_time = function() run(hooks.moved) end
end

function P.on_begin(f) table.insert(hooks.begin, f) end
function P.on_end(f)   table.insert(hooks.finish, f) end
function P.on_moved(f) table.insert(hooks.moved, f) end

return P
