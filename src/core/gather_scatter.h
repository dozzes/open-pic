/*
Full-integer grids [F] at i*h, j*h, k*h (i = 1..Nx, j = 1..Ny, k = 1..Nz)
and half-integer grids [H] at (i + 1/2)*h, (j + 1/2)*h, (k + 1/2)*h.
(i,j,k) is labeled [FFF].
(i+1/2,j+1/2,k+1/2) is labeled [HHH].

Charge density NP defined at [HHH]. Cell centered
Ex, Ey, Ez are defined at [FHH], [HFH], [HHF]. Face centered
Jx, Jy, Jz are defined at [FHH], [HFH], [HHF]. Face centered
Bx, By, Bz are defined at [HFF], [FHF], [FFH]. Edge centered
(see grid/grid.h)
*/

#pragma once

#include "grid/grid.h"
#include "particles/particles.h"

#include <cmath>
#include <vector>
#include <string>

namespace PIC {

/***************************************************************************
* 1D particle form-factor                                                  *
***************************************************************************/
inline double R(double x, double h)
{
    return((fabs(x) < h) ? (1.0 - fabs(x) / h) : 0.0);
}

/***************************************************************************
* 3D particle form-factor                                                  *
***************************************************************************/
 inline double R(double x, double y, double z, double h)
 {
     return R(x, h) * R(y, h) * R(z, h);
 }

/***************************************************************************
* Pointer to Cell value                                                    *
***************************************************************************/
typedef DblVector (Cell::*CellVectorValue);
typedef double (Cell::*CellScalarValue);
typedef double (DblVector::*VectorComp);

/*****************************************************************************
* Gather edge-centered values.                                               *
*    at_point - specified position                                           *
*    val_x, val_y, val_z - Cell required values                              *
*    ret_vec - result gathered value                                         *
* Used to interpolate Bx, By, Bz for specified position                      *
*****************************************************************************/
void gather_edge(const Grid& grid, const DblVector& at_point,
                 CellVectorValue val, DblVector& ret_vec);

/*****************************************************************************
* Gather face-centered values: Ex, Ey, Ez, UPx, UPy, UPz, UEx, UEy, UEz      *
*    at_point - specified position                                           *
*    val_x, val_y, val_z - Pointers to cell members required                 *
*    ret_vec - result gathered value                                         *
* Used to interpolate Ex, Ey, Ez, UPx, UPy, UPz, UEx, UEy, UEz values        *
* for specified position.                                                    *
*****************************************************************************/
void gather_face(const Grid& grid, const DblVector& at_point,
                 CellVectorValue val, DblVector& ret_vec);

/*****************************************************************************
* Gather cell-centered value.                                                *
*   at_point - specified position                                            *
*   val - Pointer to cell member required                                    *
*   ret_val - result gathered value                                          *
* Used to interpolate density NP values for specified position.              *
*                                                                            *
*****************************************************************************/
double gather_center(const Grid& grid, const DblVector& at_point,
                     CellScalarValue val);

/***************************************************************************
* interpolates grid values to specified point <vec_to_point>               *
***************************************************************************/
void from_grid_to_point(const Grid& grid, const DblVector& vec_to_point,
                        Grid::NodeType& val_at_point);

struct FaceXCentering
{
    static constexpr double x() { return 0.0; }
    static constexpr double y() { return 0.5; }
    static constexpr double z() { return 0.5; }
};

struct FaceYCentering
{
    static constexpr double x() { return 0.5; }
    static constexpr double y() { return 0.0; }
    static constexpr double z() { return 0.5; }
};

struct FaceZCentering
{
    static constexpr double x() { return 0.5; }
    static constexpr double y() { return 0.5; }
    static constexpr double z() { return 0.0; }
};

struct EdgeXCentering
{
    static constexpr double x() { return 0.5; }
    static constexpr double y() { return 0.0; }
    static constexpr double z() { return 0.0; }
};

struct EdgeYCentering
{
    static constexpr double x() { return 0.0; }
    static constexpr double y() { return 0.5; }
    static constexpr double z() { return 0.0; }
};

struct EdgeZCentering
{
    static constexpr double x() { return 0.0; }
    static constexpr double y() { return 0.0; }
    static constexpr double z() { return 0.5; }
};

struct CellCentering
{
    static constexpr double x() { return 0.5; }
    static constexpr double y() { return 0.5; }
    static constexpr double z() { return 0.5; }
};

struct NodeCentering
{
    static constexpr double x() { return 0.0; }
    static constexpr double y() { return 0.0; }
    static constexpr double z() { return 0.0; }
};

/***************************************************************************
* Cloud-in-cell weights along one axis.                                    *
* A point at x has two neighbours on each of the two lattices of an axis:  *
* the integer lattice (nodes at i*h: E/UP face normal, B edge transverse)  *
* and the half-integer lattice (nodes at (i+1/2)*h: cell centres).         *
* lo is the lower neighbour, w[0] and w[1] its weight and that of lo + 1.  *
* The weights equal R(node - x, h); computing them once per axis replaces  *
* the 3-D R() call per stencil node.                                       *
***************************************************************************/
struct CicAxis
{
    index_t lo;
    double  w[2];
};

inline CicAxis cic_axis(double x, double inv_h, double offset)
{
    const double s    = x * inv_h - offset;
    const double base = std::floor(s);
    const double frac = s - base;
    return { static_cast<index_t>(base), { 1.0 - frac, frac } };
}

// Both lattices of one axis.
struct CicAxisPair
{
    CicAxis e; // integer lattice      (offset 0)
    CicAxis f; // half-integer lattice (offset 1/2)
};

inline CicAxisPair cic_axis_pair(double x, double inv_h)
{
    return { cic_axis(x, inv_h, 0.0), cic_axis(x, inv_h, 0.5) };
}

// Sum of the 2x2x2 stencil of one staggered component.
template<class GridT, class Get>
double cic_sum(const GridT& grid, const CicAxis& ax, const CicAxis& ay, const CicAxis& az, Get get)
{
    double sum = 0.0;
    for (int di = 0; di < 2; ++di)
    for (int dj = 0; dj < 2; ++dj)
    {
        const double wxy = ax.w[di] * ay.w[dj];
        for (int dk = 0; dk < 2; ++dk)
            sum += get(grid(ax.lo + di, ay.lo + dj, az.lo + dk)) * wxy * az.w[dk];
    }
    return sum;
}

template<class Centering, class GridT>
double gather_vector(const GridT& grid, const DblVector& at_point,
                     DblVector GridT::NodeType::* vec, double DblVector::* comp)
{
    const double inv_h = 1.0 / grid.step();
    const CicAxis ax = cic_axis(at_point.x, inv_h, Centering::x());
    const CicAxis ay = cic_axis(at_point.y, inv_h, Centering::y());
    const CicAxis az = cic_axis(at_point.z, inv_h, Centering::z());

    return cic_sum(grid, ax, ay, az,
                   [vec, comp](const typename GridT::NodeType& n) { return n.*vec.*comp; });
}

template<class Centering, class GridT>
double gather_vector(const GridT& grid, double x, double y, double z,
                     DblVector GridT::NodeType::* vec, double DblVector::* comp)
{
    return gather_vector<Centering>(grid, DblVector(x, y, z), vec, comp);
}

template<class GridT>
void gather_face(const GridT& grid, const DblVector& at_point,
                 DblVector GridT::NodeType::* val, DblVector& ret_vec)
{
    ret_vec.x = gather_vector<PIC::FaceXCentering>(grid, at_point, val, &DblVector::x);
    ret_vec.y = gather_vector<PIC::FaceYCentering>(grid, at_point, val, &DblVector::y);
    ret_vec.z = gather_vector<PIC::FaceZCentering>(grid, at_point, val, &DblVector::z);
}

template<class Centering, class GridT>
double gather_scalar(const GridT& grid, const DblVector& at_point,
                     double GridT::NodeType::* val)
{
    const double inv_h = 1.0 / grid.step();
    const CicAxis ax = cic_axis(at_point.x, inv_h, Centering::x());
    const CicAxis ay = cic_axis(at_point.y, inv_h, Centering::y());
    const CicAxis az = cic_axis(at_point.z, inv_h, Centering::z());

    return cic_sum(grid, ax, ay, az,
                   [val](const typename GridT::NodeType& n) { return n.*val; });
}

typedef GridContainer<Density> DensityGrid;

// vB: v x B at the deposit point r + dr, deposited to Density::VB with the
// face weights (zero when the caller does not need it).
void scatter_particle_std(const Particle& particlep, DensityGrid& grid, const DblVector& dr,
                          const DblVector& vB = DblVector(0.0, 0.0, 0.0));
void scatter_particle_zigzag(const Particle& particle, DensityGrid& grid, const DblVector& dr,
                             const DblVector& vB = DblVector(0.0, 0.0, 0.0));

/***************************************************************************
* Set boundary conditions                                                  *
***************************************************************************/
void set_boundary_conditions(const std::string& lua_func_name);
// The grid whose periodic ghost layers set_boundary_conditions refreshes.
void set_boundary_grid(Grid* grid);
void set_boundary_conditions(const std::string& lua_func_name, DensityGrid& dg);

} // namespace PIC
