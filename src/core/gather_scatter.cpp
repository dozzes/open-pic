#include "core/gather_scatter.h"
#include "config/config.h"
#include "lua/use_lua.h"
#include "io/io_utilities.h"
#include "particles/particle_groups.h"
#include "particles/particles.h"
#include "core/check_particle.h"
#include "lua/call_lua_function.h"
#include "grid/boundary.h"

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
    // The two lattices of each axis are shared by the three components.
    const double inv_h = 1.0 / grid.step();
    const CicAxisPair wx = cic_axis_pair(at_point.x, inv_h);
    const CicAxisPair wy = cic_axis_pair(at_point.y, inv_h);
    const CicAxisPair wz = cic_axis_pair(at_point.z, inv_h);

    // Bx (i+1/2, j, k), By (i, j+1/2, k), Bz (i, j, k+1/2)
    ret_vec.x = cic_sum(grid, wx.f, wy.e, wz.e, [val](const Cell& c) { return (c.*val).x; });
    ret_vec.y = cic_sum(grid, wx.e, wy.f, wz.e, [val](const Cell& c) { return (c.*val).y; });
    ret_vec.z = cic_sum(grid, wx.e, wy.e, wz.f, [val](const Cell& c) { return (c.*val).z; });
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
    const double inv_h = 1.0 / grid.step();
    const CicAxisPair wx = cic_axis_pair(at_point.x, inv_h);
    const CicAxisPair wy = cic_axis_pair(at_point.y, inv_h);
    const CicAxisPair wz = cic_axis_pair(at_point.z, inv_h);

    // Ex (i, j+1/2, k+1/2), Ey (i+1/2, j, k+1/2), Ez (i+1/2, j+1/2, k)
    ret_vec.x = cic_sum(grid, wx.e, wy.f, wz.f, [val](const Cell& c) { return (c.*val).x; });
    ret_vec.y = cic_sum(grid, wx.f, wy.e, wz.f, [val](const Cell& c) { return (c.*val).y; });
    ret_vec.z = cic_sum(grid, wx.f, wy.f, wz.e, [val](const Cell& c) { return (c.*val).z; });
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

namespace {

// A 2x2x2 stencil fits the grid when its lower node is inside and its upper
// node is not past the last one. index_t is unsigned, so a negative index
// (a point below the first node of the lattice) wraps and fails as well.
// Along a periodic axis the stencil may reach one node past the grid: the
// deposit goes to the periodic image in [1, n-2] instead.
inline bool fits_axis(const CicAxis& a, index_t n, bool periodic)
{
    return periodic ? a.lo < n : a.lo + 1 < n;
}

inline bool fits(const DensityGrid& grid, const CicAxis& ax, const CicAxis& ay, const CicAxis& az)
{
    const auto& p = Config::parameters();
    return fits_axis(ax, grid.size_x(), p.periodic_x)
        && fits_axis(ay, grid.size_y(), p.periodic_y)
        && fits_axis(az, grid.size_z(), p.periodic_z);
}

// Node index i in [0, n] -> its periodic image in [1, n-2].
inline index_t image(index_t i, index_t n, bool periodic)
{
    if (!periodic) return i;
    const index_t L = n - 2;
    return i == 0 ? L : (i >= n - 1 ? i - L : i);
}

template<class Add>
void deposit(DensityGrid& grid, const CicAxis& ax, const CicAxis& ay, const CicAxis& az,
             double amount, Add add)
{
    const auto& p = Config::parameters();
    const index_t ix[2] = { image(ax.lo, grid.size_x(), p.periodic_x), image(ax.lo + 1, grid.size_x(), p.periodic_x) };
    const index_t iy[2] = { image(ay.lo, grid.size_y(), p.periodic_y), image(ay.lo + 1, grid.size_y(), p.periodic_y) };
    const index_t iz[2] = { image(az.lo, grid.size_z(), p.periodic_z), image(az.lo + 1, grid.size_z(), p.periodic_z) };
    for (int di = 0; di < 2; ++di)
    for (int dj = 0; dj < 2; ++dj)
    {
        const double axy = amount * ax.w[di] * ay.w[dj];
        for (int dk = 0; dk < 2; ++dk)
            add(grid(ix[di], iy[dj], iz[dk]), axy * az.w[dk]);
    }
}

// NP to the cell centres around r.
bool deposit_NP(DensityGrid& grid, const DblVector& r, double q)
{
    const double inv_h = 1.0 / grid.step();
    const CicAxis ax = cic_axis(r.x, inv_h, 0.5);
    const CicAxis ay = cic_axis(r.y, inv_h, 0.5);
    const CicAxis az = cic_axis(r.z, inv_h, 0.5);
    if (!fits(grid, ax, ay, az)) return false;

    deposit(grid, ax, ay, az, q, [](Density& d, double w) { d.NP += w; });
    return true;
}

// Each UP component to its own faces around r, with the face charge weight q
// in UP_NP and q v x B in VB on the same stencil (q = 0 deposits momentum
// only).
bool deposit_UP(DensityGrid& grid, const DblVector& r, const DblVector& qv, double q,
                const DblVector& qvB = DblVector(0.0, 0.0, 0.0))
{
    const double inv_h = 1.0 / grid.step();
    const CicAxisPair wx = cic_axis_pair(r.x, inv_h);
    const CicAxisPair wy = cic_axis_pair(r.y, inv_h);
    const CicAxisPair wz = cic_axis_pair(r.z, inv_h);
    if (!fits(grid, wx.e, wy.e, wz.e) || !fits(grid, wx.f, wy.f, wz.f)) return false;

    // UPx (i, j+1/2, k+1/2), UPy (i+1/2, j, k+1/2), UPz (i+1/2, j+1/2, k)
    deposit(grid, wx.e, wy.f, wz.f, 1.0, [&](Density& d, double w) { d.UP.x += qv.x * w; d.UP_NP.x += q * w; d.VB.x += qvB.x * w; });
    deposit(grid, wx.f, wy.e, wz.f, 1.0, [&](Density& d, double w) { d.UP.y += qv.y * w; d.UP_NP.y += q * w; d.VB.y += qvB.y * w; });
    deposit(grid, wx.f, wy.f, wz.e, 1.0, [&](Density& d, double w) { d.UP.z += qv.z * w; d.UP_NP.z += q * w; d.VB.z += qvB.z * w; });
    return true;
}

} // namespace

/**
 * Standard particle-to-grid deposition (cloud in cell) on the staggered grid:
 * - NP   -> cell centre (i+1/2, j+1/2, k+1/2)
 * - UP.x -> x face      (i,     j+1/2, k+1/2)
 * - UP.y -> y face      (i+1/2, j,     k+1/2)
 * - UP.z -> z face      (i+1/2, j+1/2, k)
 * Each quantity has its own exact 2x2x2 stencil.
 */
void scatter_particle_std(const Particle& particle, DensityGrid& grid, const DblVector& dr,
                          const DblVector& vB)
{
    const double q = particle.ni * ParticleGroups::group_by_id(particle.group_id).charge;
    const DblVector r = particle.r + dr;

    if (deposit_NP(grid, r, q))
        deposit_UP(grid, r, q * particle.v, q, q * vB);
}

/**
 * Zigzag (Umeda et al. 2003) current deposition, charge-conserving.
 * The path from r to r + dr is split at the relay point into two segments,
 * each lying within one cell; each segment deposits its flux at its midpoint
 * on the same face-centred lattices as scatter_particle_std. NP is deposited
 * at the cell centres around the end point r + dr, the face weights UP_NP
 * on the face lattices around it.
 */
void scatter_particle_zigzag(const Particle& particle, DensityGrid& grid, const DblVector& dr,
                             const DblVector& vB)
{
    const double h = grid.step();
    const double tau2 = Config::tau_2(); // dr = tau2 * v
    const double q = particle.ni * ParticleGroups::group_by_id(particle.group_id).charge;

    const DblVector r1 = particle.r;
    const DblVector r2 = particle.r + dr;

    if (!deposit_NP(grid, r2, q))
        return;

    // Relay point: the midpoint of the path, clamped to the cell boundary
    // the path crosses.
    const auto relay = [h](double a, double b) {
        const double ia = std::floor(a / h) * h;
        const double ib = std::floor(b / h) * h;
        return std::min(std::min(ia, ib) + h, std::max(std::max(ia, ib), 0.5 * (a + b)));
    };
    const DblVector rr(relay(r1.x, r2.x), relay(r1.y, r2.y), relay(r1.z, r2.z));

    deposit_UP(grid, 0.5 * (r1 + rr), (q / tau2) * (rr - r1), 0.0);
    deposit_UP(grid, 0.5 * (rr + r2), (q / tau2) * (r2 - rr), 0.0);
    // Face weights (and v x B) at the end point, where NP is deposited.
    deposit_UP(grid, r2, DblVector(0.0, 0.0, 0.0), q, q * vB);
}

} // end of namespace PIC
