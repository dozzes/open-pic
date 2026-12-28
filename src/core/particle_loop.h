#pragma once

// The per-particle work of the particle loops, inlined into them: domain
// checks, walls, push, deposit. A ParticleLoop is built before a loop and
// read by all its threads; it holds what does not change within the loop.
//
// The order of the floating-point operations is part of the contract: a run
// with a given number of threads repeats bit for bit.

#include "config/config.h"
#include "core/check_particle.h"
#include "core/gather_scatter.h"
#include "grid/grid.h"
#include "particles/particle_groups.h"
#include "particles/particles.h"

#include <algorithm>
#include <cmath>
#include <vector>

namespace PIC {

// The deposit of one thread, and the x planes of it that are not zero: a
// thread reaches only a part of the grid when the particles are stored in
// the order of the cells, and only that part is reset and summed.
struct ThreadDeposit
{
    explicit ThreadDeposit(const DensityGrid& zero) : grid(zero), touched(zero.size_x(), 0) {}

    // Written once per plane, so the threads do not fight for a cache line.
    void touch(index_t x) { if (!touched[x]) touched[x] = 1; }

    DensityGrid grid;
    std::vector<unsigned char> touched;
};

// Zeroes the deposits, each by one thread.
inline void reset_deposits(std::vector<ThreadDeposit>& deposits)
{
    const int n = static_cast<int>(deposits.size());
    #pragma omp parallel for schedule(static, 1)
    for (int t = 0; t < n; ++t)
    {
        ThreadDeposit& d = deposits[t];
        const index_t plane = d.grid.size_y() * d.grid.size_z();
        for (index_t x = 0; x < d.touched.size(); ++x)
        {
            if (!d.touched[x]) continue;
            Density* node = &d.grid(x, 0, 0);
            for (index_t i = 0; i < plane; ++i) node[i] = Density();
            d.touched[x] = 0;
        }
    }
}

// target = the sum of the deposits, in the order of the threads.
inline void sum_deposits(DensityGrid& target, const std::vector<ThreadDeposit>& deposits)
{
    const index_t ny = target.size_y();
    const index_t nz = target.size_z();
    const index_t rows = target.size_x() * ny;
    #pragma omp parallel for schedule(static)
    for (index_t row = 0; row < rows; ++row)
    {
        const index_t x = row / ny;
        Density* sum = &target.raw_get_unchecked(row * nz);
        for (index_t i = 0; i < nz; ++i) sum[i] = Density();
        for (const ThreadDeposit& d : deposits)
        {
            if (!d.touched[x]) continue;
            const Density* part = &d.grid.raw_get_unchecked(row * nz);
            for (index_t i = 0; i < nz; ++i)
            {
                sum[i].UP    += part[i].UP;
                sum[i].UP_NP += part[i].UP_NP;
                sum[i].VB    += part[i].VB;
                sum[i].JC    += part[i].JC;
                sum[i].NP    += part[i].NP;
            }
        }
    }
}

// What the ion push needs besides E (see sPushField in simulate.cpp). On the
// faces: the ions feel E - off - split (UxB)(r)/c, component by component;
// split is 1 where off contains the grid's convection field. In the cell
// centres: B of the v x B force and U x B, gathered with the same weights.
struct PushField
{
    DblVector off, split, B, UxB;
};

class ParticleLoop
{
public:
    // push_field: for the loops that push the particles, else nullptr.
    ParticleLoop(const Grid& grid, const GridContainer<PushField>* push_field)
    : grid_(grid), push_field_(push_field),
      h_(Config::h()), h_2_(Config::h_2()), inv_h_(1.0 / grid.step()), tau_2_(Config::tau_2()),
      nx_(grid.size_x()), ny_(grid.size_y()), nz_(grid.size_z()),
      boris_(Config::particle_push_alg() == Boris),
      zigzag_(Config::scatter_alg() == Zigzag),
      deposit_vB_(Config::parameters().momentum_conserving_E),
      check_move_(Config::CFL_severity() != Ignore)
    {
        const auto& p = Config::parameters();
        x_ = { p.periodic_x, p.reflect_x_low, p.reflect_x_high, h_, (nx_ - 1) * h_ };
        y_ = { p.periodic_y, p.reflect_y_low, p.reflect_y_high, h_, (ny_ - 1) * h_ };
        z_ = { p.periodic_z, p.reflect_z_low, p.reflect_z_high, h_, (nz_ - 1) * h_ };
        walls_ = x_.any() || y_.any() || z_.any();

        // Group ids are 0 .. count - 1.
        const int count = static_cast<int>(ParticleGroups::get_groups_count());
        for (int id = 0; id < count; ++id)
        {
            const ParticleGroups::ParticleGroup& g = ParticleGroups::group_by_id(id);
            const double qm = g.charge/g.mass*Constants::e_mp();
            Species s;
            s.charge   = g.charge;
            s.tau_qm   = Config::tau()*qm;
            s.tau_2qm  = 0.5*Config::tau()*qm;
            s.tau_2qmc = boris_ ? s.tau_2qm/Constants::c() : 0.5*s.tau_qm/Constants::c();
            species_.push_back(s);
        }
    }

    // Half a time step: v over tau, r over tau/2, the deposit at the new r.
    // False if the shift breaks the limit h/2 (logged); the particle then
    // stays where it was, with the new v.
    bool half_step(Particles& particles, index_t p, ThreadDeposit& deposit) const
    {
        if (!can_move(particles, p)) return true;

        Particle& particle = particles[p];
        push(particle);
        DblVector dr = tau_2_ * particle.v;
        if (!shift_allowed(particle, dr)) return false;
        if (walls_) apply_walls(particle, dr);
        if (can_scatter(particles, p, dr))
        {
            scatter(particle, deposit, dr, deposit_vB_);
            particle.r += dr;
        }
        return true;
    }

    // r over the second half of the time step.
    void drift(Particles& particles, index_t p) const
    {
        if (!can_move(particles, p)) return;

        Particle& particle = particles[p];
        particle.r += tau_2_*particle.v;
        if (walls_)
        {
            DblVector no_shift(0.0, 0.0, 0.0);
            apply_walls(particle, no_shift);
        }
    }

    // Whether the particle displaced by dr is inside the domain, in a cell
    // that does not absorb it. If not, it is retired.
    bool can_scatter(Particles& particles, index_t p, const DblVector& dr) const
    {
        const Particle& particle = particles[p];
        if (particle.inactive) return false;

        const Cell* cell = home_cell(particle.r.x + dr.x, particle.r.y + dr.y, particle.r.z + dr.z);
        if (cell == nullptr || cell->state() == cs_absorptive)
        {
            particles.remove_later(p);
            return false;
        }
        return true;
    }

    // The initial deposit, of a particle at rest at its position. Without
    // Density::VB: the grid has no U yet.
    void scatter_initial(const Particle& particle, ThreadDeposit& deposit) const
    {
        scatter(particle, deposit, DblVector(0.0, 0.0, 0.0), false);
    }

    // The diagnostic deposit of a group: without Density::VB.
    void scatter_snapshot(const Particle& particle, ThreadDeposit& deposit) const
    {
        scatter(particle, deposit, DblVector(0.0, 0.0, 0.0), false);
    }

private:
    struct Species { double charge, tau_qm, tau_2qm, tau_2qmc; };

    // An axis of the domain [lo, hi).
    struct Axis
    {
        bool periodic, reflect_lo, reflect_hi;
        double lo, hi;
        bool any() const { return periodic || reflect_lo || reflect_hi; }
    };

    // --- Domain ---

    // The cell of a point, nullptr outside the domain. A negative index
    // wraps to a huge index_t and fails the upper bound.
    const Cell* home_cell(double x, double y, double z) const
    {
        const index_t i = to_idx(x, h_), j = to_idx(y, h_), k = to_idx(z, h_);
        if (i < 1 || i >= nx_ - 1 || j < 1 || j >= ny_ - 1 || k < 1 || k >= nz_ - 1)
            return nullptr;
        return &grid_(i, j, k);
    }

    // Whether the equation of motion is solved for the particle. One outside
    // the domain or in an absorbing cell is retired.
    bool can_move(Particles& particles, index_t p) const
    {
        Particle& particle = particles[p];
        if (particle.inactive) return false;

        const Cell* cell = home_cell(particle.r.x, particle.r.y, particle.r.z);
        if (cell != nullptr && cell->state() == cs_active) return true;
        if (cell == nullptr || cell->state() == cs_absorptive)
        {
            particles.remove_later(p);
            return false;
        }
        return validate_in_custom_cell(particle);
    }

    // Periodic axes and reflecting sides. Before a move by dr: along a
    // periodic axis r is shifted by the period when r + dr leaves the domain
    // [h, (n-1) h), so that r + dr is inside; at a reflecting side r, dr and
    // v are mirrored. After a move (dr = 0) the same brings r back inside.
    void apply_walls(Particle& particle, DblVector& dr) const
    {
        axis_walls(x_, particle.r.x, dr.x, particle.v.x);
        axis_walls(y_, particle.r.y, dr.y, particle.v.y);
        axis_walls(z_, particle.r.z, dr.z, particle.v.z);
    }

    static void axis_walls(const Axis& a, double& r, double& dr, double& v)
    {
        const double x2 = r + dr;
        if (a.periodic)
        {
            if (x2 < a.lo)        r += a.hi - a.lo;
            else if (x2 >= a.hi)  r -= a.hi - a.lo;
        }
        else if (a.reflect_lo && x2 < a.lo)
        {
            r = 2.0 * a.lo - r; dr = -dr; v = -v;
        }
        else if (a.reflect_hi && x2 >= a.hi)
        {
            r = 2.0 * a.hi - r; dr = -dr; v = -v;
        }
    }

    // A NaN fails the comparisons and goes to the full check, which logs it.
    bool shift_allowed(const Particle& particle, const DblVector& dr) const
    {
        if (!check_move_
            || (std::abs(dr.x) <= h_2_ && std::abs(dr.y) <= h_2_ && std::abs(dr.z) <= h_2_))
            return true;
        return check_particle_move(particle, grid_, dr);
    }

    // --- Push ---

    void push(Particle& particle) const
    {
        const CicPoint at(particle.r, inv_h_);
        DblVector B, E;
        gather_face(grid_, at, &Cell::E, E);
        const auto& F = *push_field_;
        {
            DblVector UxB_c;
            gather_centre(F, at, B, UxB_c);
            UxB_c *= inv_c_;
            E.x -= cic_sum(F, at.x.e, at.y.f, at.z.f, [&](const PushField& f) { return f.off.x + f.split.x * UxB_c.x; });
            E.y -= cic_sum(F, at.x.f, at.y.e, at.z.f, [&](const PushField& f) { return f.off.y + f.split.y * UxB_c.y; });
            E.z -= cic_sum(F, at.x.f, at.y.f, at.z.e, [&](const PushField& f) { return f.off.z + f.split.z * UxB_c.z; });
        }
        const Species& s = species_[particle.group_id];
        if (boris_) push_boris(s, B, E, particle);
        else        push_direct(s, B, E, particle);
    }

    static void gather_centre(const GridContainer<PushField>& F, const CicPoint& at, DblVector& B, DblVector& UxB)
    {
        B = UxB = DblVector(0.0, 0.0, 0.0);
        for (int a = 0; a < 2; ++a)
            for (int b = 0; b < 2; ++b)
                for (int c = 0; c < 2; ++c)
                {
                    const PushField& f = F(at.x.f.lo + a, at.y.f.lo + b, at.z.f.lo + c);
                    const double w = at.x.f.w[a] * at.y.f.w[b] * at.z.f.w[c];
                    B += w * f.B;
                    UxB += w * f.UxB;
                }
    }

    static void push_direct(const Species& s, const DblVector& Bp, const DblVector& Ep, Particle& rp)
    {
        const double a = s.tau_2qmc*Bp.x;
        const double b = s.tau_2qmc*Bp.y;
        const double c = s.tau_2qmc*Bp.z;

        const double A = rp.v.x + s.tau_qm*Ep.x + c*rp.v.y - b*rp.v.z;
        const double B = rp.v.y + s.tau_qm*Ep.y + a*rp.v.z - c*rp.v.x;
        const double C = rp.v.z + s.tau_qm*Ep.z + b*rp.v.x - a*rp.v.y;

        const double a2 = a*a;
        const double b2 = b*b;
        const double c2 = c*c;

        const double D = 1.0/(a2 + b2 + c2 + 1.0);

        const double ab = a*b;
        const double ac = a*c;
        const double bc = b*c;

        /*
        Mathematica solution:
        x -> (A + a^2 A + a b B + B c - b C + a c C)/(1 + a^2 + b^2 + c^2),
        y -> (a A b + B + b^2 B - A c + a C + b c C)/(1 + a^2 + b^2 + c^2),
        z -> (A b - a B + a A c + b B c + C + c^2 C)/(1 + a^2 + b^2 + c^2).
        */

        rp.v.x = D*(A + a2*A + ab*B + B*c - b*C + ac*C);
        rp.v.y = D*(ab*A + B + b2*B - A*c + a*C + bc*C);
        rp.v.z = D*(A*b - a*B + ac*A + bc*B + C + c2*C);
    }

    static void push_boris(const Species& s, const DblVector& B, const DblVector& E, Particle& particle)
    {
        const DblVector Vm = particle.v + s.tau_2qm*E;
        const DblVector V0 = Vm + s.tau_2qmc*(Vm % B);
        const double d = 2.0*s.tau_2qmc/(1.0 + s.tau_2qmc*s.tau_2qmc*B.get_sqr_len());
        const DblVector Vp = Vm + d*(V0 % B);

        particle.v = Vp + s.tau_2qm*E;
    }

    // --- Deposit ---

    // Two neighbouring nodes of an axis with their weights. A node past a
    // periodic face is replaced by its image in [1, n-2].
    struct Pair { index_t i[2]; double w[2]; };
    struct AxisPairs { Pair e, f; };          // integer and half-integer lattice

    // False when the pair does not fit the grid. index_t is unsigned, so a
    // negative index (a point below the first node) wraps and fails as well.
    static bool pair(const CicAxis& a, index_t n, bool periodic, Pair& out)
    {
        if (!(periodic ? a.lo < n : a.lo + 1 < n)) return false;
        out.w[0] = a.w[0];
        out.w[1] = a.w[1];
        out.i[0] = a.lo;
        out.i[1] = a.lo + 1;
        if (periodic)
            for (index_t& i : out.i)
                i = i == 0 ? n - 2 : (i >= n - 1 ? i - (n - 2) : i);
        return true;
    }

    struct Stencil
    {
        AxisPairs x, y, z;
        bool centres; // the cell centres round the point fit the grid
        bool faces;   // the faces round it as well
    };

    Stencil stencil(const DblVector& r) const
    {
        const CicPoint at(r, inv_h_);
        Stencil s;
        s.centres = pair(at.x.f, nx_, x_.periodic, s.x.f) && pair(at.y.f, ny_, y_.periodic, s.y.f)
                 && pair(at.z.f, nz_, z_.periodic, s.z.f);
        s.faces = s.centres
                 && pair(at.x.e, nx_, x_.periodic, s.x.e) && pair(at.y.e, ny_, y_.periodic, s.y.e)
                 && pair(at.z.e, nz_, z_.periodic, s.z.e);
        return s;
    }

    // add(node, w) on the 2x2x2 nodes, w = amount times the node's weight.
    template<class Add>
    static void deposit(ThreadDeposit& d, const Pair& x, const Pair& y, const Pair& z,
                        double amount, Add add)
    {
        for (int di = 0; di < 2; ++di)
        {
            d.touch(x.i[di]);
            const double ax = amount * x.w[di];
            for (int dj = 0; dj < 2; ++dj)
            {
                Density* row = &d.grid(x.i[di], y.i[dj], 0);
                const double axy = ax * y.w[dj];
                add(row[z.i[0]], axy * z.w[0]);
                add(row[z.i[1]], axy * z.w[1]);
            }
        }
    }

    // NP and the momentum JC to the cell centres.
    static void deposit_centres(ThreadDeposit& d, const Stencil& s, double q, const DblVector& v)
    {
        deposit(d, s.x.f, s.y.f, s.z.f, q, [&](Density& n, double w) { n.NP += w; n.JC += w * v; });
    }

    // add(node, component, w) on the faces of each component:
    // UPx (i, j+1/2, k+1/2), UPy (i+1/2, j, k+1/2), UPz (i+1/2, j+1/2, k).
    template<class Add>
    static void deposit_faces(ThreadDeposit& d, const Stencil& s, Add add)
    {
        deposit(d, s.x.e, s.y.f, s.z.f, 1.0, [&](Density& n, double w) { add(n, &DblVector::x, w); });
        deposit(d, s.x.f, s.y.e, s.z.f, 1.0, [&](Density& n, double w) { add(n, &DblVector::y, w); });
        deposit(d, s.x.f, s.y.f, s.z.e, 1.0, [&](Density& n, double w) { add(n, &DblVector::z, w); });
    }

    // (v x B - U x B)(r) of a particle at its deposit point r, for Density::VB,
    // both from the cell centres as in the push just done; zero
    // when r is outside the field lattice. A point past a periodic face is
    // taken at its image.
    DblVector relative_vxB(const Particle& particle, DblVector r) const
    {
        const double h = grid_.step();
        const auto wrap = [h](double& x, index_t n, bool periodic) {
            const double L = (n - 2) * h;
            if (periodic) { if (x < h) x += L; else if (x >= (n - 1) * h) x -= L; }
            return x >= 0.5 * h && x < (n - 1) * h;
        };
        if (!wrap(r.x, nx_, x_.periodic) || !wrap(r.y, ny_, y_.periodic) || !wrap(r.z, nz_, z_.periodic))
            return DblVector(0.0, 0.0, 0.0);
        const CicPoint at(r, inv_h_);
        DblVector B, UxB;
        gather_centre(*push_field_, at, B, UxB);
        return particle.v % B - UxB;
    }

    void scatter(const Particle& particle, ThreadDeposit& d, const DblVector& dr, bool with_vB) const
    {
        const double q = particle.ni * species_[particle.group_id].charge;
        const DblVector r = particle.r + dr;
        const Stencil s = stencil(r);
        if (!s.centres) return;

        deposit_centres(d, s, q, particle.v);
        if (zigzag_) deposit_path(particle, d, dr, q);
        if (!s.faces) return;

        // UP with the face charge weight in UP_NP and q (v - U) x B in VB, on the
        // same stencil. The zigzag flux is deposited along the path instead.
        const DblVector qv = q * particle.v;
        if (with_vB)
        {
            const DblVector qvB = q * relative_vxB(particle, r);
            if (zigzag_)
                deposit_faces(d, s, [&](Density& n, double DblVector::* c, double w)
                    { n.UP_NP.*c += q * w; n.VB.*c += qvB.*c * w; });
            else
                deposit_faces(d, s, [&](Density& n, double DblVector::* c, double w)
                    { n.UP.*c += qv.*c * w; n.UP_NP.*c += q * w; n.VB.*c += qvB.*c * w; });
        }
        else if (zigzag_)
            deposit_faces(d, s, [&](Density& n, double DblVector::* c, double w)
                { n.UP_NP.*c += q * w; });
        else
            deposit_faces(d, s, [&](Density& n, double DblVector::* c, double w)
                { n.UP.*c += qv.*c * w; n.UP_NP.*c += q * w; });
    }

    // Zigzag (Umeda et al. 2003) current deposition, charge-conserving. The
    // path from r to r + dr is split at the relay point into two segments,
    // each lying within one cell; each segment deposits its flux at its
    // midpoint on the face lattices.
    void deposit_path(const Particle& particle, ThreadDeposit& d, const DblVector& dr, double q) const
    {
        const double h = grid_.step();
        const DblVector r1 = particle.r;
        const DblVector r2 = particle.r + dr;

        // Relay point: the midpoint of the path, clamped to the cell boundary
        // the path crosses.
        const auto relay = [h](double a, double b) {
            const double ia = std::floor(a / h) * h;
            const double ib = std::floor(b / h) * h;
            return std::min(std::min(ia, ib) + h, std::max(std::max(ia, ib), 0.5 * (a + b)));
        };
        const DblVector rr(relay(r1.x, r2.x), relay(r1.y, r2.y), relay(r1.z, r2.z));

        deposit_flux(d, 0.5 * (r1 + rr), (q / tau_2_) * (rr - r1)); // dr = tau_2 * v
        deposit_flux(d, 0.5 * (rr + r2), (q / tau_2_) * (r2 - rr));
    }

    void deposit_flux(ThreadDeposit& d, const DblVector& r, const DblVector& qv) const
    {
        const Stencil s = stencil(r);
        if (s.faces)
            deposit_faces(d, s, [&](Density& n, double DblVector::* c, double w) { n.UP.*c += qv.*c * w; });
    }

    const Grid& grid_;
    const GridContainer<PushField>* push_field_;
    const double inv_c_ = 1.0 / Constants::c();
    double h_, h_2_, inv_h_, tau_2_;
    index_t nx_, ny_, nz_;
    bool boris_, zigzag_, deposit_vB_, check_move_, walls_;
    Axis x_, y_, z_;
    std::vector<Species> species_;
};

} // namespace PIC
