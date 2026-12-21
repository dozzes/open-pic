#include "core/gather_scatter.h"
#include "config/config.h"
#include "lua/use_lua.h"
#include "io/io_utilities.h"
#include "particles/particle_groups.h"
#include "particles/particles.h"
#include "core/check_particle.h"
#include "lua/call_lua_function.h"

#include <fmt/core.h>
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
    ret_vec.x = gather_vector<EdgeXCentering>(grid, at_point, val, &DblVector::x);
    ret_vec.y = gather_vector<EdgeYCentering>(grid, at_point, val, &DblVector::y);
    ret_vec.z = gather_vector<EdgeZCentering>(grid, at_point, val, &DblVector::z);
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
    ret_vec.x = gather_vector<FaceXCentering>(grid, at_point, val, &DblVector::x);
    ret_vec.y = gather_vector<FaceYCentering>(grid, at_point, val, &DblVector::y);
    ret_vec.z = gather_vector<FaceZCentering>(grid, at_point, val, &DblVector::z);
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

void set_boundary_conditions(const std::string& lua_func_name)
{
    if (!call_lua_function(lua_func_name.c_str()))
    {
        std::string msg_fmt = "Please check function \"%s\" in \"%s\" and restart.";
        std::string msg = fmt::format(msg_fmt, lua_func_name, PIC::Config::cfg_script_name());
        throw std::domain_error(msg);
    }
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
}

/**
 * @brief Standard particle-to-grid deposition (Scatter).
 * Matches OpenPIC Staggered C-Grid Topology:
 * - NP (Density)      -> Cell Center (i+0.5, j+0.5, k+0.5)
 * - UP.x (Velocity X) -> Face X      (i,     j+0.5, k+0.5)
 * - UP.y (Velocity Y) -> Face Y      (i+0.5, j,     k+0.5)
 * - UP.z (Velocity Z) -> Face Z      (i+0.5, j+0.5, k)
 */
void scatter_particle_std(const Particle& particle, DensityGrid& grid, const DblVector& dr)
{
    const double h = Config::h();

    // Pre-calculate total charge and current components
    const double q = particle.ni * ParticleGroups::get_group(particle.group_id).charge;
    const DblVector qv = { q * particle.v.x, q * particle.v.y, q * particle.v.z };

    // Use new position
    const double px = particle.r.x + dr.x;
    const double py = particle.r.y + dr.y;
    const double pz = particle.r.z + dr.z;

    // Determine the base cell index (left-bottom-near node)
    const index_t pi = to_idx(px, h);
    const index_t pj = to_idx(py, h);
    const index_t pk = to_idx(pz, h);

    typedef DensityGrid::NodeType DensityNode;

    // 3x3x3 Cloud-in-Cell (CIC) deposition stencil
    for (index_t i = pi - 1; i <= pi + 1; ++i)
        for (index_t j = pj - 1; j <= pj + 1; ++j)
            for (index_t k = pk - 1; k <= pk + 1; ++k)
            {
                DensityNode& cell = grid(i, j, k);

                // 1. Deposit Charge Density (NP) to Cell Centers
                cell.NP += q * R((i + 0.5) * h - px,
                    (j + 0.5) * h - py,
                    (k + 0.5) * h - pz, h);

                // 2. Deposit Ion Momentum (UP) to Face Centers
                // UP.x is located on the X-interface (integer i)
                cell.UP.x += qv.x * R((i)*h - px,
                    (j + 0.5) * h - py,
                    (k + 0.5) * h - pz, h);

                // UP.y is located on the Y-interface (integer j)
                cell.UP.y += qv.y * R((i + 0.5) * h - px,
                    (j)*h - py,
                    (k + 0.5) * h - pz, h);

                // UP.z is located on the Z-interface (integer k)
                cell.UP.z += qv.z * R((i + 0.5) * h - px,
                    (j + 0.5) * h - py,
                    (k)*h - pz, h);
            }
}

 /**
  * Scatters particle charge and current using the Zigzag (Charge-Conserving) scheme.
  * This method ensures the continuity equation is satisfied on the grid.
  */
void scatter_particle_zigzag(const Particle& particle, DensityGrid& grid, const DblVector& dr)
{
    const double h = Config::h();
    const double inv_h = 1.0 / h;
    const double tau2 = Config::tau_2(); // Half-step time

    // Position at time N
    const double x1 = particle.r.x;
    const double y1 = particle.r.y;
    const double z1 = particle.r.z;

    // Position at time N+1
    const double x2 = x1 + dr.x;
    const double y2 = y1 + dr.y;
    const double z2 = z1 + dr.z;

    // Cell indices (start and end)
    const index_t i[2] = { static_cast<index_t>(x1 * inv_h), static_cast<index_t>(x2 * inv_h) };
    const index_t j[2] = { static_cast<index_t>(y1 * inv_h), static_cast<index_t>(y2 * inv_h) };
    const index_t k[2] = { static_cast<index_t>(z1 * inv_h), static_cast<index_t>(z2 * inv_h) };

    // Boundary check: Zigzag accesses index and index + 1
    if (i[0] < 1 || i[1] < 1 || i[0] >= grid.size_x() - 1 || i[1] >= grid.size_x() - 1 ||
        j[0] < 1 || j[1] < 1 || j[0] >= grid.size_y() - 1 || j[1] >= grid.size_y() - 1 ||
        k[0] < 1 || k[1] < 1 || k[0] >= grid.size_z() - 1 || k[1] >= grid.size_z() - 1)
    {
        return;
    }

    const double q = particle.ni * ParticleGroups::get_group(particle.group_id).charge;

    // 1. Charge deposition (NP) at time N+1
    {
        const double wi[2] = { (i[1] + 1 - x2 * inv_h), (x2 * inv_h - i[1]) };
        const double wj[2] = { (j[1] + 1 - y2 * inv_h), (y2 * inv_h - j[1]) };
        const double wk[2] = { (k[1] + 1 - z2 * inv_h), (z2 * inv_h - k[1]) };

        for (int l = 0; l < 2; ++l)
        for (int m = 0; m < 2; ++m)
        for (int n = 0; n < 2; ++n)
        grid(i[1] + l, j[1] + m, k[1] + n).NP += q * wi[l] * wj[m] * wk[n];
    }

    // 2. Current deposition (UP) using Villasenor-Buneman method
    // Relay point 'r' where the particle path might bend at cell boundaries
    DblVector r(
        std::min(std::min(i[0] * h, i[1] * h) + h, std::max(std::max(i[0] * h, i[1] * h), 0.5 * (x1 + x2))),
        std::min(std::min(j[0] * h, j[1] * h) + h, std::max(std::max(j[0] * h, j[1] * h), 0.5 * (y1 + y2))),
        std::min(std::min(k[0] * h, k[1] * h) + h, std::max(std::max(k[0] * h, k[1] * h), 0.5 * (z1 + z2)))
    );

    // Current components for the two segments of the zigzag
    DblVector F[2] = {
        {(q * (r.x - x1)) / tau2, (q * (r.y - y1)) / tau2, (q * (r.z - z1)) / tau2},
        {(q * (x2 - r.x)) / tau2, (q * (y2 - r.y)) / tau2, (q * (z2 - r.z)) / tau2}
    };

    // Normalized weights for the two segments
    DblVector W[2] = {
        {0.5 * (x1 + r.x) * inv_h - i[0], 0.5 * (y1 + r.y) * inv_h - j[0], 0.5 * (z1 + r.z) * inv_h - k[0]},
        {0.5 * (r.x + x2) * inv_h - i[1], 0.5 * (r.y + y2) * inv_h - j[1], 0.5 * (r.z + z2) * inv_h - k[1]}
    };

    // Scatter currents to the staggered grid edges
    for (int m = 0; m < 2; ++m)
    {
        index_t ci = i[m], cj = j[m], ck = k[m];

        // Jx deposition
        grid(ci, cj, ck).UP.x += F[m].x * (1.0 - W[m].y) * (1.0 - W[m].z);
        grid(ci, cj + 1, ck).UP.x += F[m].x * W[m].y * (1.0 - W[m].z);
        grid(ci, cj, ck + 1).UP.x += F[m].x * (1.0 - W[m].y) * W[m].z;
        grid(ci, cj + 1, ck + 1).UP.x += F[m].x * W[m].y * W[m].z;

        // Jy deposition
        grid(ci, cj, ck).UP.y += F[m].y * (1.0 - W[m].x) * (1.0 - W[m].z);
        grid(ci + 1, cj, ck).UP.y += F[m].y * W[m].x * (1.0 - W[m].z);
        grid(ci, cj, ck + 1).UP.y += F[m].y * (1.0 - W[m].x) * W[m].z;
        grid(ci + 1, cj, ck + 1).UP.y += F[m].y * W[m].x * W[m].z;

        // Jz deposition
        grid(ci, cj, ck).UP.z += F[m].z * (1.0 - W[m].x) * (1.0 - W[m].y);
        grid(ci + 1, cj, ck).UP.z += F[m].z * W[m].x * (1.0 - W[m].y);
        grid(ci, cj + 1, ck).UP.z += F[m].z * (1.0 - W[m].x) * W[m].y;
        grid(ci + 1, cj + 1, ck).UP.z += F[m].z * W[m].x * W[m].y;
    }
}

} // end of namespace PIC
