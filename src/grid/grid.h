#pragma once

/**
 * OpenPIC Grid Topology (Staggered C-Grid / Face-Edge centered)
 * -----------------------------------------------------------
 * Coordinate system for a single cell (i, j, k):
 * - NP, Te, eta        --- [Cell Center] (i + 1/2, j + 1/2, k + 1/2)
 * 
 * - Ex, UEx, UPx  --- [Face X] (i, j + 1/2, k + 1/2)  <-- Interface between (i) and (i-1)
 *
 * - Ey, UEy, UPy  --- [Face Y] (i + 1/2, j, k + 1/2)  <-- Interface between (j) and (j-1)
 *
 * - Ez, UEz, UPz  --- [Face Z] (i + 1/2, j + 1/2, k)  <-- Interface between (k) and (k-1)
 *
 * - Bx            --- [Edge X] (i + 1/2, j, k)        <-- Center of the edge along X
 *
 * - By            --- [Edge Y] (i, j + 1/2, k)        <-- Center of the edge along Y
 *
 * - Bz            --- [Edge Z] (i, j, k + 1/2)        <-- Center of the edge along Z
 */

#include "config/config.h"
#include "grid/vector_3d.h"
#include "util/aligned_alloc.h"

#include <vector>

#include <stdexcept>
#include <iosfwd>

namespace PIC {

enum CellState { cs_active = 0, cs_absorptive = 1, cs_custom = 2 };

} // namespace PIC

// Particle deposit: NP at cell centres, UP (momentum, later velocity) and
// UP_NP (the charge weight deposited with UP's own stencil) on the faces.
// UP / UP_NP is the weighted mean velocity at a face. Dividing by the average
// of the two neighbouring NP instead is wrong wherever the plasma ends inside
// one of those cells (an open boundary, a cloud edge).
struct Density
{
    static constexpr bool has_face_density = true;

    Density() : UP(0.0, 0.0, 0.0), UP_NP(0.0, 0.0, 0.0), VB(0.0, 0.0, 0.0), NP(0.0) {}
    DblVector UP;    // ion momentum -> ion velocity
    DblVector UP_NP; // face charge weight of UP
    DblVector VB;    // q v x B(r) on the faces, UP's stencil (see calc_electric_field)
    double NP;       // ion charge density

    bool operator==(const Density& other) const {
        return NP == other.NP && UP == other.UP && UP_NP == other.UP_NP && VB == other.VB;
    }
};

/************************************************************************/
/* Grid class                                                           */
/************************************************************************/

typedef Vector3D<double> DblVector;

struct alignas(64)  Cell
{
    static constexpr bool has_face_density = false;

    Cell()
    : NP(0.0),
      B(0.0, 0.0, 0.0), E(0.0, 0.0, 0.0),
      UE(0.0, 0.0, 0.0), UP(0.0, 0.0, 0.0),
      Te(0.0), eta(0.0),
      state_(PIC::cs_active), solid_(false) {}

    Cell(double NP_,
         const DblVector& vec_B, const DblVector& vec_E,
         const DblVector& vec_UE, const DblVector& vec_UP,
         double Te_, double eta_)
    : NP(NP_),
      B(vec_B), E(vec_E),
      UE(vec_UE),UP(vec_UP),
      Te(Te_), eta(eta_),
      state_(PIC::cs_active), solid_(false) { }

    Cell(double NP_,
         double Bx,  double By,  double Bz,
         double Ex,  double Ey,  double Ez,
         double UEx, double UEy, double UEz,
         double UPx, double UPy, double UPz,
         double Te_, double eta_)
    : NP(NP_),
      B(Bx,By, Bz),
      E(Ex, Ey, Ez),
      UE(UEx, UEy, UEz),
      UP(UPx, UPy, UPz),
      Te(Te_), eta(eta_),
      state_(PIC::cs_active), solid_(false) { }

    Cell(const Cell& other)
    : NP(other.NP),
      B(other.B), E(other.E),
      UE(other.UE), UP(other.UP),
      Te(other.Te), eta(other.eta),
      state_(other.state()), solid_(other.solid_)
    {
    }

    Cell& operator=(const Cell& rhs)
    {
       if ((void*)this == (void*)&rhs)
          return *this;

       NP = rhs.NP;
       B = rhs.B;
       E = rhs.E;
       UE = rhs.UE;
       UP = rhs.UP;
       Te = rhs.Te;
       eta = rhs.eta;
       state_ = rhs.state();
       solid_ = rhs.solid_;

       return *this;
    }

    void set_state(PIC::CellState new_state) { state_ = new_state; }
    PIC::CellState state() const { return state_; }

    // A solid cell is a body (a planet), not plasma: the electric field is
    // zero on its faces (a perfect conductor), so the magnetic field inside
    // the body, e.g. its own dipole, stays as the task set it. Independent of
    // state(), which decides only whether particles entering it are removed.
    void set_solid(bool solid) { solid_ = solid; }
    bool solid() const { return solid_; }

    bool operator==(const Cell& other) const {
        return (this->NP == other.NP &&
                this->B == other.B &&
                this->E == other.E &&
                this->UE == other.UE &&
                this->UP == other.UP &&
                this->Te == other.Te &&
                this->eta == other.eta &&
                this->state_ == other.state_ &&
                this->solid_ == other.solid_);
    }

    double NP;    // ions density (cm^-3)
    DblVector B;  // magnetic field
    DblVector E;  // electric field
    DblVector UE; // electron velocity
    DblVector UP; // ion velocity

    double Te;  // Electron temperature (dynamic field)
    double eta; // Spitzer resistivity

private:
    PIC::CellState state_;
    bool solid_;
};

std::ostream& operator<<(std::ostream& out, const Cell& cell);

// 1. Forward declarations for the template friend system
template<class NodeT> class GridContainer;
template<class NodeT>
bool operator==(const GridContainer<NodeT>& g1, const GridContainer<NodeT>& g2);

template<class NodeT>
class GridContainer
{
    // Grant friendship to other template instances and the specific equality operator
    template <class U> friend class GridContainer;
    friend bool operator== <NodeT> (const GridContainer<NodeT>& g1, const GridContainer<NodeT>& g2);

public:
    typedef NodeT NodeType;

    GridContainer() : size_x_(0), size_y_(0), size_z_(0), h_(0.0) {}

    GridContainer(index_t sx, index_t sy, index_t sz, double h)
    : size_x_(sx), size_y_(sy), size_z_(sz), h_(h)
    {
        resize(size_x_, size_y_, size_z_);
    }

    GridContainer(const GridContainer<NodeT>& other)
    : size_x_(other.size_x_), size_y_(other.size_y_), size_z_(other.size_z_),
      h_(other.h_), data_(other.data_) {
    }

    GridContainer<NodeT>& operator=(const GridContainer<NodeT>& rhs)
    {
        if ((void*)this == (void*)&rhs)
            return *this;

        size_x_ = rhs.size_x_;
        size_y_ = rhs.size_y_;
        size_z_ = rhs.size_z_;
        h_ = rhs.h_;
        data_ = rhs.data_;

        return *this;
    }

    void reset_current()
    {
        #pragma omp parallel for
        for (index_t i = 0; i < data_.size(); ++i)
        {
            NodeT& node = data_[i];
            node.NP = 0.0;
            node.UP.x = 0.0;
            node.UP.y = 0.0;
            node.UP.z = 0.0;
            if constexpr (NodeT::has_face_density)
            {
                node.UP_NP = DblVector(0.0, 0.0, 0.0);
                node.VB = DblVector(0.0, 0.0, 0.0);
            }
        }
    }

    template<class DenstyGridType>
    void add_current(const DenstyGridType& dg)
    {
        typedef typename DenstyGridType::NodeType DensityNode;

        const index_t n = data_.size();
        #pragma omp parallel for
        for (index_t i = 0; i < n; ++i)
        {
            const DensityNode& dg_node = dg.data_[i];
            NodeT& node = this->data_[i];

            node.NP += dg_node.NP;
            node.UP += dg_node.UP;
            if constexpr (NodeT::has_face_density && DensityNode::has_face_density)
            {
                node.UP_NP += dg_node.UP_NP;
                node.VB += dg_node.VB;
            }
        }
    }

    template<class DenstyGridType>
    void add_current(const std::vector<DenstyGridType>& local_grids)
    {
        typedef typename DenstyGridType::NodeType DensityNode;

        const size_t num_threads = local_grids.size();
        const index_t num_cells = data_.size();

        #pragma omp parallel for schedule(static)
        for (index_t i = 0; i < num_cells; ++i)
        {
            // Temporary accumulator for thread results
            DensityNode thread_sum;

            for (size_t t = 0; t < num_threads; ++t)
            {
                // All grids have the same size: no bounds check per cell.
                const auto& cell = local_grids[t].raw_get_unchecked(i);
                thread_sum.NP += cell.NP;
                thread_sum.UP += cell.UP;
                if constexpr (DensityNode::has_face_density)
                {
                    thread_sum.UP_NP += cell.UP_NP;
                    thread_sum.VB += cell.VB;
                }
            }

            // accumulate thread results
            data_[i].NP += thread_sum.NP;
            data_[i].UP += thread_sum.UP;
            if constexpr (NodeT::has_face_density && DensityNode::has_face_density)
            {
                data_[i].UP_NP += thread_sum.UP_NP;
                data_[i].VB += thread_sum.VB;
            }
        }
    }

    // --- Accessors ---
    NodeT& operator()(index_t x, index_t y, index_t z)
    {
        return data_[(x * size_y_ + y) * size_z_ + z];
    }

    const NodeT& operator()(index_t x, index_t y, index_t z) const
    {
        return data_[(x * size_y_ + y) * size_z_ + z];
    }

    NodeT& at(index_t x, index_t y, index_t z)
    {
        return data_.at((x * size_y_ + y) * size_z_ + z);
    }

    size_t raw_size() const
    {
        return data_.size();
    }

    const NodeT& raw_get(size_t i) const
    {
        return data_.at(i);
    }

    NodeT& raw_get(size_t i)
    {
        return data_.at(i);
    }

    // For hot loops that have already validated the index.
    const NodeT& raw_get_unchecked(size_t i) const { return data_[i]; }
    NodeT& raw_get_unchecked(size_t i) { return data_[i]; }

    const NodeT& at(index_t x, index_t y, index_t z) const
    {
        return data_.at((x * size_y_ + y) * size_z_ + z);
    }

    void set(index_t x, index_t y, index_t z, const NodeT& cell)
    {
        at(x, y, z) = cell;
    }

    void resize(index_t new_size_x, index_t new_size_y, index_t new_size_z)
    {
        size_x_ = new_size_x;
        size_y_ = new_size_y;
        size_z_ = new_size_z;
        data_.resize(size_x_ * size_y_ * size_z_);
    }

    void set_boundary_state(PIC::CellState new_state)
    {
        const index_t nx = size_x();
        const index_t ny = size_y();
        const index_t nz = size_z();

        // Fill planes using a lambda to keep it clean and avoid N^3 traversal
        auto fill_plane = [&](index_t x0, index_t x1, index_t y0, index_t y1, index_t z0, index_t z1) {
            // Explicitly use local copies to satisfy MSVC OpenMP parser
            const index_t end_i = x1;
            const index_t end_j = y1;
            const index_t end_k = z1;

#pragma omp parallel for
            for (index_t i = x0; i <= end_i; ++i)
            {
                for (index_t j = y0; j <= end_j; ++j)
                {
                    for (index_t k = z0; k <= end_k; ++k)
                    {
                        (*this)(i, j, k).set_state(new_state);
                    }
                }
            }
            };

        // 1. X-axis boundaries (Left & Right)
        fill_plane(0, 0, 0, ny - 1, 0, nz - 1);
        fill_plane(nx - 1, nx - 1, 0, ny - 1, 0, nz - 1);

        // 2. Y-axis boundaries (Front & Back, avoiding X-corners)
        fill_plane(1, nx - 2, 0, 0, 0, nz - 1);
        fill_plane(1, nx - 2, ny - 1, ny - 1, 0, nz - 1);

        // 3. Z-axis boundaries (Top & Bottom, avoiding X and Y corners)
        fill_plane(1, nx - 2, 1, ny - 2, 0, 0);
        fill_plane(1, nx - 2, 1, ny - 2, nz - 1, nz - 1);
    }

    void set_step(double h) { h_ = h; }
    double step() const     { return h_; }

    double cell_volume() const { return (h_*h_*h_);}

    index_t size_x() const { return size_x_; }
    index_t size_y() const { return size_y_; }
    index_t size_z() const { return size_z_; }

    double length_x() const { return ((size_x_ - 1)*h_); }
    double length_y() const { return ((size_y_ - 1)*h_); }
    double length_z() const { return ((size_z_ - 1)*h_); }

private:
    index_t size_x_;
    index_t size_y_;
    index_t size_z_;
    double h_;
    std::vector<NodeT, AlignedAllocator<NodeT, 64>> data_;
};

// --- External Operator Implementations ---

template<class NodeT>
bool operator==(const GridContainer<NodeT>& g1, const GridContainer<NodeT>& g2)
{
    return (g1.size_x_ == g2.size_x_ &&
            g1.size_y_ == g2.size_y_ &&
            g1.size_z_ == g2.size_z_ &&
            g1.h_ == g2.h_ &&
            g1.data_ == g2.data_);
}

template<class NodeT>
bool operator!=(const GridContainer<NodeT>& g1, const GridContainer<NodeT>& g2)
{
    return !(g1 == g2);
}

typedef GridContainer<Cell> Grid;
