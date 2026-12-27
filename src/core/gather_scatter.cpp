#include "core/gather_scatter.h"
#include "config/config.h"
#include "lua/use_lua.h"
#include "io/io_utilities.h"
#include "particles/particle_groups.h"
#include "particles/particles.h"
#include "core/check_particle.h"
#include "lua/call_lua_function.h"
#include "grid/boundary.h"
#include "util/stage_timer.h"

#include <fmt/core.h>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace PIC {

/*****************************************************************************
* Gather edge-centered values: Bx, By, Bz.                                   *
*    at_point - specified position                                           *
*    val_x, val_y, val_z - Cell required values                              *
*    ret_vec - result gathered value                                         *
* Used to interpolate Bx, By, Bz for specified position                      *
*****************************************************************************/
void gather_edge(const Grid& grid, const DblVector& at_point,
                 CellVectorValue val, DblVector& ret_vec)
{
    gather_edge(grid, CicPoint(at_point, 1.0 / grid.step()), val, ret_vec);
}

/*****************************************************************************
* Gather face-centered values: Ex, Ey, Ez, UPx, UPy, UPz, UEx, UEy, UEz.     *
*    at_point - specified position                                           *
*    val_x, val_y, val_z - Pointers to cell members required                 *
*    ret_vec - result gathered value                                         *
* Used to interpolate Ex, Ey, Ez, UPx, UPy, UPz, UEx, UEy, UEz values        *
* for specified position.                                                    *
*****************************************************************************/
void gather_face(const Grid& grid, const DblVector& at_point,
                 CellVectorValue val, DblVector& ret_vec)
{
    gather_face(grid, CicPoint(at_point, 1.0 / grid.step()), val, ret_vec);
}

/*****************************************************************************
* Gather cell-centered value.                                                *
*   x, y, z - specified position                                             *
*   val - Pointer to cell member required                                    *
*   ret_val - result gathered value                                          *
* Used to interpolate density NP values for specified position.              *
*                                                                            *
*****************************************************************************/
double gather_center(const Grid& grid, const DblVector& at_point, CellScalarValue val)
{
    return gather_scalar<CellCentering>(grid, at_point, val);
}

/******************************************************
* interpolates grid values to specified point (x,y,z) *
******************************************************/
void from_grid_to_point(const Grid& grid, const DblVector& vec_to_point, Grid::NodeType& val_at_point)
{
    // interpolate NP
    val_at_point.NP = gather_center(grid, vec_to_point, &Cell::NP);
    val_at_point.Te = gather_center(grid, vec_to_point, &Cell::Te);

    // interpolate B
    gather_edge(grid, vec_to_point, &Cell::B, val_at_point.B);

    //interpolate E
    gather_face(grid, vec_to_point, &Cell::E, val_at_point.E);

    // interpolate UP
    gather_face(grid, vec_to_point, &Cell::UP, val_at_point.UP);

    // interpolate UE
    gather_face(grid, vec_to_point, &Cell::UE, val_at_point.UE);
}

namespace {
Grid* sBoundaryGrid = nullptr;
}

void set_boundary_grid(Grid* grid)
{
    sBoundaryGrid = grid;
}

// The Lua callback first (zero_gradient skips periodic axes), then the
// periodic ghost layers.
void set_boundary_conditions(const std::string& lua_func_name)
{
    StageTimer timer("boundary");
    if (!call_lua_function(lua_func_name.c_str()))
    {
        std::string msg = fmt::format("Please check function \"{}\" in \"{}\" and restart.", lua_func_name, PIC::Config::cfg_script_name());
        throw std::domain_error(msg);
    }
    if (sBoundaryGrid != nullptr && any_periodic())
        periodic_fill(*sBoundaryGrid);
    if (sBoundaryGrid != nullptr && any_reflect_low())
        pin_low_walls(*sBoundaryGrid);
}

void set_boundary_conditions(const std::string& lua_func_name, DensityGrid& dg)
{
    auto& lua = get_lua_state();
;
    try {
        // Pass dg directly, sol2 handles the reference
        ScriptBridge::Call<void>(lua, lua_func_name.c_str(), dg);
    }
    catch (const sol::error& e) {
        // This will tell you if it's a syntax error, path error, or type mismatch
        fmt::print("LUA ERROR: {}\n", e.what());
        throw;
    }
    catch (const std::exception& e) {
        fmt::print("C++ EXCEPTION: {}\n", e.what());
        throw;
    }
    if (any_periodic())
        periodic_fill(dg);
}

} // end of namespace PIC
