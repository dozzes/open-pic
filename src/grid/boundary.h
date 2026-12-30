#pragma once

// Zero-gradient ("nonperturbed") boundary conditions, the C++ counterpart of
// sim/lib/bound_cond.lua: same layers, same order of axes, but fast enough to
// be called several times per time step on large grids.
//
// Along z, then y, then x (later axes overwrite edges and corners) the
// outermost layer inside the box and the ghost layers beyond it take the
// value of the next layer. The box spans nodes 1..n-1, so with n nodes:
//   low side:  layers 0, 1 take the value of layer 2;
//   high side: on the nodes, layer n-1 takes that of n-2 (the mirror image of
//              1 and 2); between them, n-2 and n-1 take that of n-3.
// The two sides have to be mirror images. The high side used to overwrite one
// or two layers more: Ohm's law then took curl B across the copied layers,
// a false current that grew a layer of B along the high face only
// (OPEN_MAGNETOSPHERE lost its up-down symmetry).
// The exception is a high x side through which a flow leaves the box
// (outflow_x_high, set by the case): with the mirrored rule the tangential B
// of node n-2 sees equal E on both sides, so it never changes, and what the
// flow carries out feeds back into the box (FLOW_ACROSS_B: round-off grows at
// ~0.15 Wci). There the values on the nodes take n-3 too, which is stable.
// A periodic axis (Config) is skipped: periodic_fill sets its ghost layers.
// A reflecting side (reflect_*) is a wall: the particle deposit there is
// folded back (reflect_fold), so the cells next to it are as good as any;
// only its ghost layer is set, to the image of the first interior layer.

#include "grid/grid.h"
#include "config/config.h"

#include <stdexcept>
#include <string>

namespace PIC {

// Where a value sits along an axis: in the middle between nodes k and k + 1
// (Half) or on node k (Node).
enum class Stagger { Half, Node };

// One axis of one scalar (a field or a component of a vector field).
// `value(cell)` returns a reference to it.
template <class GridT, class ValueT>
void zero_gradient_axis(GridT& g, int ax, Stagger st, bool wall_low, bool wall_high, ValueT value)
{
    const index_t size[3] = { g.size_x(), g.size_y(), g.size_z() };
    const index_t n  = size[ax];
    const index_t n1 = ax == 0 ? size[1] : size[0];
    const index_t n2 = ax == 2 ? size[1] : size[2];

    // First layer kept on each side. The box is n - 2 cells between nodes 1
    // and n - 1: node k mirrors into n - k, cell k into n - 1 - k. A wall
    // changes its ghost layer only.
    const index_t lo = wall_low ? 1 : 2;
    const bool outflow = ax == 0 && Config::parameters().outflow_x_high;
    const bool mirrored = st == Stagger::Node && !outflow;
    const index_t hi = wall_high || mirrored ? n - 2 : n - 3;

#pragma omp parallel for
    for (index_t a = 0; a < n1; ++a)
    for (index_t b = 0; b < n2; ++b)
    {
        const auto at = [&](index_t m) -> auto& {
            return value(ax == 0 ? g(m, a, b) : (ax == 1 ? g(a, m, b) : g(a, b, m)));
        };
        const double low = at(lo), high = at(hi);
        for (index_t m = 0; m < lo; ++m) at(m) = low;
        for (index_t m = hi + 1; m < n; ++m) at(m) = high;
    }
}

template <class GridT, class ApplyT>
void zero_gradient_axes(GridT& g, ApplyT apply)
{
    if (g.size_x() < 6 || g.size_y() < 6 || g.size_z() < 6)
        throw std::domain_error("zero_gradient: the grid must have at least 6 nodes along each axis");
    const auto& p = Config::parameters();
    if (!p.periodic_z) apply(2, p.reflect_z_low, p.reflect_z_high);
    if (!p.periodic_y) apply(1, p.reflect_y_low, p.reflect_y_high);
    if (!p.periodic_x) apply(0, p.reflect_x_low, p.reflect_x_high);
}

// A value in the cell centres (NP, Te, eta).
template <class GridT, class NodeT>
void zero_gradient(GridT& g, double NodeT::* field)
{
    zero_gradient_axes(g, [&](int ax, bool lo, bool hi) {
        zero_gradient_axis(g, ax, Stagger::Half, lo, hi, [field](NodeT& c) -> double& { return c.*field; });
    });
}

// A vector on the faces (UP, UE, E: component c on nodes along c, between
// them along the others) or on the edges (B: the other way round).
template <class GridT, class NodeT>
void zero_gradient(GridT& g, DblVector NodeT::* field, bool on_edges)
{
    static double DblVector::* const comp[3] = { &DblVector::x, &DblVector::y, &DblVector::z };
    zero_gradient_axes(g, [&](int ax, bool lo, bool hi) {
        for (int c = 0; c < 3; ++c)
        {
            double DblVector::* const m = comp[c];
            zero_gradient_axis(g, ax, (c == ax) != on_edges ? Stagger::Node : Stagger::Half, lo, hi,
                               [field, m](NodeT& cell) -> double& { return (cell.*field).*m; });
        }
    });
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
    if      (name == "NP")  zero_gradient(g, &Cell::NP);
    else if (name == "UP")  zero_gradient(g, &Cell::UP, false);
    else if (name == "UE")  zero_gradient(g, &Cell::UE, false);
    else if (name == "E")   zero_gradient(g, &Cell::E, false);
    else if (name == "B")   zero_gradient(g, &Cell::B, true);
    else if (name == "Te")  zero_gradient(g, &Cell::Te);
    else if (name == "eta") zero_gradient(g, &Cell::eta);
    else throw std::invalid_argument("zero_gradient: unknown grid field '" + name + "'");
}

template <class DensityGridT>
void zero_gradient_density(DensityGridT& g, const std::string& name)
{
    if      (name == "NP") zero_gradient(g, &Density::NP);
    else if (name == "UP") zero_gradient(g, &Density::UP, false);
    else throw std::invalid_argument("zero_gradient: unknown density field '" + name + "'");
}

} // namespace PIC
