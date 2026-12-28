#pragma once

// Zero-gradient ("nonperturbed") boundary conditions, the C++ counterpart of
// sim/lib/bound_cond.lua: same layers, same order of axes, but fast enough to
// be called several times per time step on large grids.
//
// Along z, then y, then x (later axes overwrite edges and corners):
//   low side:  layers 0, 1 take the value of layer 2;
//   high side: layers above `to - hi` take the value of layer `to - hi`,
//              where to = n - 1. hi = 3 except along x for vector fields (2).
// A periodic axis (Config) is skipped: periodic_fill sets its ghost layers.
// A reflecting side (reflect_*) is a wall: the particle deposit there is
// folded back (reflect_fold), so the cells next to it are as good as any;
// only its ghost layer is set, to the image of the first interior layer.

#include "grid/grid.h"
#include "config/config.h"

#include <stdexcept>
#include <string>

namespace PIC {

template <class GridT, class FieldT, class NodeT>
void zero_gradient(GridT& g, FieldT NodeT::* field, index_t hi_x)
{
    const index_t nx = g.size_x(), ny = g.size_y(), nz = g.size_z();
    const index_t to_x = nx - 1, to_y = ny - 1, to_z = nz - 1;
    const index_t lo = 2;
    const index_t hi_yz = 3;

    if (nx < 6 || ny < 6 || nz < 6)
        throw std::domain_error("zero_gradient: the grid must have at least 6 nodes along each axis");

    const auto& p = Config::parameters();

    // Source layer and first overwritten layer of each side: a wall copies
    // layer 1 (n-2) into the ghost layer 0 (n-1) only.
    const index_t lo_src_z = p.reflect_z_low ? 1 : lo, lo_end_z = p.reflect_z_low ? 1 : lo;
    const index_t lo_src_y = p.reflect_y_low ? 1 : lo, lo_end_y = p.reflect_y_low ? 1 : lo;
    const index_t lo_src_x = p.reflect_x_low ? 1 : lo, lo_end_x = p.reflect_x_low ? 1 : lo;
    const index_t hi_src_z = p.reflect_z_high ? to_z - 1 : to_z - hi_yz;
    const index_t hi_src_y = p.reflect_y_high ? to_y - 1 : to_y - hi_yz;
    const index_t hi_src_x = p.reflect_x_high ? to_x - 1 : to_x - hi_x;

    // Z
    if (!p.periodic_z)
    {
#pragma omp parallel for
    for (index_t i = 0; i < nx; ++i)
    for (index_t j = 0; j < ny; ++j)
    {
        const FieldT low = g(i, j, lo_src_z).*field;
        for (index_t k = 0; k < lo_end_z; ++k) g(i, j, k).*field = low;
        const FieldT high = g(i, j, hi_src_z).*field;
        for (index_t k = hi_src_z + 1; k <= to_z; ++k) g(i, j, k).*field = high;
    }
    }

    // Y
    if (!p.periodic_y)
    {
#pragma omp parallel for
    for (index_t i = 0; i < nx; ++i)
    for (index_t k = 0; k < nz; ++k)
    {
        const FieldT low = g(i, lo_src_y, k).*field;
        for (index_t j = 0; j < lo_end_y; ++j) g(i, j, k).*field = low;
        const FieldT high = g(i, hi_src_y, k).*field;
        for (index_t j = hi_src_y + 1; j <= to_y; ++j) g(i, j, k).*field = high;
    }
    }

    // X
    if (!p.periodic_x)
    {
#pragma omp parallel for
    for (index_t j = 0; j < ny; ++j)
    for (index_t k = 0; k < nz; ++k)
    {
        const FieldT low = g(lo_src_x, j, k).*field;
        for (index_t i = 0; i < lo_end_x; ++i) g(i, j, k).*field = low;
        const FieldT high = g(hi_src_x, j, k).*field;
        for (index_t i = hi_src_x + 1; i <= to_x; ++i) g(i, j, k).*field = high;
    }
    }
}

// Periodic axes: ghost layer 0 is a copy of layer n-2 and ghost layer n-1
// of layer 1 (whole nodes), along z, then y, then x so that edges and
// corners are the images of interior nodes too.
inline bool any_periodic()
{
    const auto& p = Config::parameters();
    return p.periodic_x || p.periodic_y || p.periodic_z;
}

template <class GridT>
void periodic_fill(GridT& g)
{
    const auto& p = Config::parameters();
    const index_t nx = g.size_x(), ny = g.size_y(), nz = g.size_z();

#pragma omp parallel
    {
        if (p.periodic_z)
        {
#pragma omp for
            for (index_t i = 0; i < nx; ++i)
            for (index_t j = 0; j < ny; ++j)
            {
                g(i, j, 0)      = g(i, j, nz - 2);
                g(i, j, nz - 1) = g(i, j, 1);
            }
        }
        if (p.periodic_y)
        {
#pragma omp for
            for (index_t i = 0; i < nx; ++i)
            for (index_t k = 0; k < nz; ++k)
            {
                g(i, 0, k)      = g(i, ny - 2, k);
                g(i, ny - 1, k) = g(i, 1, k);
            }
        }
        if (p.periodic_x)
        {
#pragma omp for
            for (index_t j = 0; j < ny; ++j)
            for (index_t k = 0; k < nz; ++k)
            {
                g(0, j, k)      = g(nx - 2, j, k);
                g(nx - 1, j, k) = g(1, j, k);
            }
        }
    }
}

inline bool any_reflect()
{
    const auto& p = Config::parameters();
    return p.reflect_x_low || p.reflect_x_high || p.reflect_y_low
        || p.reflect_y_high || p.reflect_z_low || p.reflect_z_high;
}

namespace detail {
inline double& comp(DblVector& v, int c) { return c == 0 ? v.x : (c == 1 ? v.y : v.z); }

// Node (a, b, c) of a grid with axis `ax` as the first index.
template <class GridT>
auto& at_axis(GridT& g, int ax, index_t m, index_t a, index_t b)
{
    return ax == 0 ? g(m, a, b) : (ax == 1 ? g(a, m, b) : g(a, b, m));
}

// One wall of a raw deposit (NP at cell centres, UP and its weight UP_NP on
// faces), wall plane at node `w` (1 or n-1), `in` the first cell inside
// (1 or n-2), `gh` the ghost cell (0 or n-1). The deposit beyond the wall is
// that of the image particles, folded back: centre-type quantities (NP and
// the tangential UP) of the ghost cell go to `in`; the normal momentum of
// the image cancels the real one on the wall face, whose weight doubles;
// a low-side ghost face (node 0) is the image of face 2. VB (the deposited
// (v - U) x B) is folded like the weight UP_NP, so that VB / UP_NP stays the mean
// over the real particles. JC lives in the cell centres like NP; its normal
// component changes sign in the image.
template <class DensityGridT>
void fold_wall(DensityGridT& g, int ax, index_t w, index_t in, index_t gh, bool low)
{
    const index_t n1 = ax == 0 ? g.size_y() : g.size_x();
    const index_t n2 = ax == 2 ? g.size_y() : g.size_z();
#pragma omp parallel for
    for (index_t a = 0; a < n1; ++a)
    for (index_t b = 0; b < n2; ++b)
    {
        auto& G = at_axis(g, ax, gh, a, b);
        auto& I = at_axis(g, ax, in, a, b);
        I.NP += G.NP;
        for (int c = 0; c < 3; ++c)
        {
            comp(I.JC, c) += c == ax ? -comp(G.JC, c) : comp(G.JC, c);
            if (c == ax) continue;
            comp(I.UP, c) += comp(G.UP, c);
            comp(I.UP_NP, c) += comp(G.UP_NP, c);
            comp(I.VB, c) += comp(G.VB, c);
        }
        if (low)
        {
            auto& F2 = at_axis(g, ax, 2, a, b);
            comp(F2.UP, ax) -= comp(G.UP, ax);
            comp(F2.UP_NP, ax) += comp(G.UP_NP, ax);
            comp(F2.VB, ax) += comp(G.VB, ax);
        }
        auto& W = at_axis(g, ax, w, a, b);
        comp(W.UP, ax) = 0.0;
        comp(W.UP_NP, ax) *= 2.0;
        comp(W.VB, ax) *= 2.0;
        // the ghost cell: the image of the first cell inside
        G.NP = I.NP;
        for (int c = 0; c < 3; ++c)
        {
            comp(G.JC, c) = c == ax ? -comp(I.JC, c) : comp(I.JC, c);
            if (c == ax) continue;
            comp(G.UP, c) = comp(I.UP, c);
            comp(G.UP_NP, c) = comp(I.UP_NP, c);
            comp(G.VB, c) = comp(I.VB, c);
        }
        if (low)
        {
            auto& F2 = at_axis(g, ax, 2, a, b);
            comp(G.UP, ax) = -comp(F2.UP, ax);
            comp(G.UP_NP, ax) = comp(F2.UP_NP, ax);
            comp(G.VB, ax) = comp(F2.VB, ax);
        }
    }
}
} // namespace detail

// Low reflecting walls: the field nodes on the wall plane (node 1 along the
// axis: the components of B across the axis and the component of E and UE
// along it) and the ghost node 0 of those take the value of node 2, the
// first one inside. That is what a high wall gets from zero_gradient (its
// wall-plane node n-1 is a ghost copy of n-2). Left to Faraday's law, the
// tangential B on a low wall grew into a runaway pile-up along the wall in
// a warm plasma at rest (B0 parallel to the wall), whichever its sign. A
// slower grid mode then remains at both walls when there is little eta;
// wall_resistivity damps it.
inline bool any_reflect_low()
{
    const auto& p = Config::parameters();
    return p.reflect_x_low || p.reflect_y_low || p.reflect_z_low;
}

inline void pin_low_walls(Grid& g)
{
    const auto& p = Config::parameters();
    const bool lo[3] = { p.reflect_x_low, p.reflect_y_low, p.reflect_z_low };
    for (int ax = 0; ax < 3; ++ax)
    {
        if (!lo[ax]) continue;
        const index_t n1 = ax == 0 ? g.size_y() : g.size_x();
        const index_t n2 = ax == 2 ? g.size_y() : g.size_z();
#pragma omp parallel for
        for (index_t a = 0; a < n1; ++a)
        for (index_t b = 0; b < n2; ++b)
        {
            Cell& G = detail::at_axis(g, ax, 0, a, b);
            Cell& W = detail::at_axis(g, ax, 1, a, b);
            Cell& I = detail::at_axis(g, ax, 2, a, b);
            for (int c = 0; c < 3; ++c)
            {
                if (c == ax) continue;
                detail::comp(W.B, c) = detail::comp(G.B, c) = detail::comp(I.B, c);
            }
            detail::comp(W.E, ax)  = detail::comp(G.E, ax)  = detail::comp(I.E, ax);
            detail::comp(W.UE, ax) = detail::comp(G.UE, ax) = detail::comp(I.UE, ax);
        }
    }
}

// Reflecting walls (reflect_*): fold the particle deposit beyond each wall
// back into the box (see detail::fold_wall). Call on the raw deposit, after
// the threads are summed and before velocities are formed.
template <class DensityGridT>
void reflect_fold(DensityGridT& g)
{
    const auto& p = Config::parameters();
    const index_t n[3] = { g.size_x(), g.size_y(), g.size_z() };
    const bool lo[3] = { p.reflect_x_low, p.reflect_y_low, p.reflect_z_low };
    const bool hi[3] = { p.reflect_x_high, p.reflect_y_high, p.reflect_z_high };
    for (int ax = 0; ax < 3; ++ax)
    {
        if (lo[ax]) detail::fold_wall(g, ax, 1, 1, 0, true);
        if (hi[ax]) detail::fold_wall(g, ax, n[ax] - 1, n[ax] - 2, n[ax] - 1, false);
    }
}

// Field by name, as used from Lua: "NP", "UP", "UE", "E", "B", "Te", "eta".
inline void zero_gradient(Grid& g, const std::string& name)
{
    if      (name == "NP")  zero_gradient(g, &Cell::NP, 3);
    else if (name == "UP")  zero_gradient(g, &Cell::UP, 2);
    else if (name == "UE")  zero_gradient(g, &Cell::UE, 2);
    else if (name == "E")   zero_gradient(g, &Cell::E, 2);
    else if (name == "B")   zero_gradient(g, &Cell::B, 2);
    else if (name == "Te")  zero_gradient(g, &Cell::Te, 3);
    else if (name == "eta") zero_gradient(g, &Cell::eta, 3);
    else throw std::invalid_argument("zero_gradient: unknown grid field '" + name + "'");
}

template <class DensityGridT>
void zero_gradient_density(DensityGridT& g, const std::string& name)
{
    if      (name == "NP") zero_gradient(g, &Density::NP, 3);
    else if (name == "UP") zero_gradient(g, &Density::UP, 2);
    else throw std::invalid_argument("zero_gradient: unknown density field '" + name + "'");
}

} // namespace PIC
