#include "core/simulate.h"
#include "config/config.h"
#include "lua/call_lua_function.h"
#include "particles/particles.h"
#include "core/heat_solver.h"
#include "core/check_particle.h"
#include "particles/particle_groups.h"
#include "core/gather_scatter.h"
#include "io/save_grid.h"
#include "io/save_particles.h"
#include "grid/boundary.h"

#include "lua/use_lua.h"

#include <fmt/core.h>
#include <omp.h>
#include <cstdlib>
#include <cmath>
#include <algorithm>
#include <stdexcept>

namespace PIC {

// Faraday's Law predictor step: B(n) -> B(n+1/2)
//   dB/dt = -c * curl(E),  discretised as  B -= c*tau/2/h * curl(E)
//
// B components live on grid edges (Yee stencil); E components on faces.
// ctau_2h = c * tau/2 / h absorbs all scalar prefactors.
void calc_magnetic_field_half_time(Grid& grid)
{
    print_tm("calc_magnetic_field_half_time");

    const double  ctau_2h = Config::ctau_2h();
    const index_t kd      = 1;
    const index_t to_kx   = grid.size_x() - kd;
    const index_t to_ky   = grid.size_y() - kd;
    const index_t to_kz   = grid.size_z() - kd;

#pragma omp parallel for collapse(3)
    for (index_t kx = kd; kx < to_kx; ++kx)
    for (index_t ky = kd; ky < to_ky; ++ky)
    for (index_t kz = kd; kz < to_kz; ++kz)
    {
        Cell& cell = grid(kx, ky, kz);

        // Bx at Edge X (i+1/2, j, k)
        cell.B.x -= ctau_2h * ((cell.E.z - grid(kx, ky - 1, kz).E.z)
                              - (cell.E.y - grid(kx, ky, kz - 1).E.y));

        // By at Edge Y (i, j+1/2, k)
        cell.B.y -= ctau_2h * ((cell.E.x - grid(kx, ky, kz - 1).E.x)
                              - (cell.E.z - grid(kx - 1, ky, kz).E.z));

        // Bz at Edge Z (i, j, k+1/2)
        cell.B.z -= ctau_2h * ((cell.E.y - grid(kx - 1, ky, kz).E.y)
                              - (cell.E.x - grid(kx, ky - 1, kz).E.x));
    }
}

// The resistive part eta*J of E on the faces, from calc_electric_field.
// Faraday's law takes the whole E (magnetic diffusion); the ions are pushed
// by E - eta*J. The friction eta*n*e*J is an exchange between the ions and
// the electrons and cancels in their sum; pushing the ions by the whole E
// gave the plasma a net force n e eta J (in a perpendicular shock ramp it
// drove the downstream along y without bound, the energy growing as t^2).
static GridContainer<DblVector> sResistiveE;
static bool sResistiveOn = false;

// The raw particle deposit of the last step (collect_to_main_grid). Its VB /
// UP_NP is the ion part of Ohm's law with momentum_conserving_E.
static DensityGrid sMainDeposit;

// E acting on an ion at r.
inline void gather_ion_E(const Grid& grid, const DblVector& r, DblVector& E)
{
    gather_face(grid, r, &Cell::E, E);
    if (!sResistiveOn) return;
    const double inv_h = 1.0 / grid.step();
    const CicAxisPair wx = cic_axis_pair(r.x, inv_h);
    const CicAxisPair wy = cic_axis_pair(r.y, inv_h);
    const CicAxisPair wz = cic_axis_pair(r.z, inv_h);
    E.x -= cic_sum(sResistiveE, wx.e, wy.f, wz.f, [](const DblVector& v) { return v.x; });
    E.y -= cic_sum(sResistiveE, wx.f, wy.e, wz.f, [](const DblVector& v) { return v.y; });
    E.z -= cic_sum(sResistiveE, wx.f, wy.f, wz.e, [](const DblVector& v) { return v.z; });
}

void push_particle_std(const Grid& grid, Particle& rp)
{
    DblVector Bp;
    gather_edge(grid, rp.r, &Cell::B, Bp);

    DblVector Ep;
    gather_ion_E(grid, rp.r, Ep);

    const ParticleGroups::ParticleGroup& part_group = ParticleGroups::group_by_id(rp.group_id);

    const double qm = part_group.charge/part_group.mass*Constants::e_mp();

    const double tau_qm = Config::tau()*qm;
    const double tau_2qmc = 0.5*tau_qm/Constants::c();

    const double a = tau_2qmc*Bp.x;
    const double b = tau_2qmc*Bp.y;
    const double c = tau_2qmc*Bp.z;

    const double A = rp.v.x + tau_qm*Ep.x + c*rp.v.y - b*rp.v.z;
    const double B = rp.v.y + tau_qm*Ep.y + a*rp.v.z - c*rp.v.x;
    const double C = rp.v.z + tau_qm*Ep.z + b*rp.v.x - a*rp.v.y;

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

void push_particle_boris(const Grid& grid, Particle& particle)
{
    DblVector B;
    gather_edge(grid, particle.r, &Cell::B, B);

    DblVector E;
    gather_ion_E(grid, particle.r, E);

    const ParticleGroups::ParticleGroup& part_group = ParticleGroups::group_by_id(particle.group_id);

    const double qm = part_group.charge/part_group.mass*Constants::e_mp();
    const double tau_2qm = 0.5*Config::tau()*qm;
    const double tau_2qmc = tau_2qm/Constants::c();

    const DblVector Vm = particle.v + tau_2qm*E;
    const DblVector V0 = Vm + tau_2qmc*(Vm % B);
    const double d = 2.0*tau_2qmc/(1.0 + tau_2qmc*tau_2qmc*B.get_sqr_len());
    const DblVector Vp = Vm + d*(V0 % B);

    particle.v = Vp + tau_2qm*E;
}

void push_particle(const Grid& grid, Particle& particle)
{
    if (Config::particle_push_alg() == Boris)
        push_particle_boris(grid, particle);
    else
        push_particle_std(grid, particle);
}

// v x B(r) of a particle at its deposit point r, for Density::VB; zero
// when r is outside the field lattice. A point past a periodic face is
// taken at its image.
DblVector particle_vB(const Grid& field, const Particle& particle, DblVector r)
{
    const auto& p = Config::parameters();
    const double h = field.step();
    const auto wrap = [h](double& x, index_t n, bool periodic) {
        const double L = (n - 2) * h;
        if (periodic) { if (x < h) x += L; else if (x >= (n - 1) * h) x -= L; }
        return x >= 0.5 * h && x < (n - 1) * h;
    };
    if (!wrap(r.x, field.size_x(), p.periodic_x) || !wrap(r.y, field.size_y(), p.periodic_y)
        || !wrap(r.z, field.size_z(), p.periodic_z))
        return DblVector(0.0, 0.0, 0.0);
    DblVector B;
    gather_edge(field, r, &Cell::B, B);
    return particle.v % B;
}

// field: the grid whose B goes into Density::VB (momentum_conserving_E);
// nullptr for the diagnostic deposits of the groups.
void scatter_particle(const Particle& particle, DensityGrid& grid, const DblVector& dr,
                      const Grid* field = nullptr)
{
    const DblVector vB = (field && Config::parameters().momentum_conserving_E)
        ? particle_vB(*field, particle, particle.r + dr) : DblVector(0.0, 0.0, 0.0);
    if (Config::scatter_alg() == PIC::Standard)
	{
        scatter_particle_std(particle, grid, dr, vB);
    }
    else if (Config::scatter_alg() == PIC::Zigzag)
	{
        scatter_particle_zigzag(particle, grid, dr, vB);
	}
}

namespace
{

void log_error(const char* msg)
{
    const int tid = omp_get_thread_num();
    const std::string log_file_name = fmt::format("opic_thread_{}_move_particles_half_time_err.log", tid);
    std::ofstream ofs_log(log_file_name.c_str(), std::ios_base::app);
    ofs_log << msg << '\n';
};

} // namespace

void move_particles_half_time(vector<DensityGrid>& density_grids, const Grid& grid,
                              Particles& particles, const std::string& group_name)
{
    print_tm("move_particles_half_time: ", group_name);
    particles.remove_inactives();

    const size_t         particles_num = particles.size();
    const int            group_id      = ParticleGroups::get_id_by_name(group_name);
    const bool           move_all      = (group_name == ParticleGroups::all_particles_name);
    const PIC::CFLSeverity cfl_severity = Config::CFL_severity();
    const bool walls = particle_walls_on();

    long err_count = 0;

#pragma omp parallel for reduction(+: err_count)
    for (index_t p = 0; p < particles_num; ++p)
    {
        try
        {
            Particle& particle = particles[p];

            if (move_all || group_id == particle.group_id)
            {
                if (is_particle_can_move(particles, p, grid))
                {
                    push_particle(grid, particle);

                    DblVector dr = Config::tau_2() * particle.v;

                    if (!check_particle_move(particle, grid, dr))
                    {
                        if (cfl_severity == PIC::Absorb)
                            particles.remove_later(p);  // absorb and continue
                        else
                            ++err_count;                // Stop: throw after the loop
                        continue;
                    }
                    if (walls)
                        apply_particle_walls(particle, dr, grid);
                    if (is_particle_can_scatter(particles, p, grid, dr))
                    {
                        scatter_particle(particle, density_grids[omp_get_thread_num()], dr, &grid);
                        particle.r += dr;
                    }
                }
            }
        }
        catch (std::exception& e)  { log_error(e.what()); ++err_count; }
        catch (...)                { log_error("Unknown exception in move_particles_half_time"); ++err_count; }
    }

    if (err_count != 0)
        throw std::domain_error("Error occurred during the simulation!\nSee opic_thread_*_err.log files for details.");
}

void move_particles_full_time(const Grid& grid, Particles& particles, const std::string& group_name) // step m+1
{
    print_tm("move_particles_full_time: ", group_name);

    const double tau_2 = Config::tau_2();
    const size_t particles_num = particles.size();
    const int group_id = ParticleGroups::get_id_by_name(group_name);
    const bool move_all = (group_name == ParticleGroups::all_particles_name);
    const bool walls = particle_walls_on();

    #pragma omp parallel for
    for (index_t p = 0; p < particles_num; ++p)
    {
        Particle& particle = particles[p];
        if ((move_all || group_id == particle.group_id ) &&
             is_particle_can_move(particles, p, grid))
        {
            particle.r += tau_2*particle.v;
            if (walls)
            {
                DblVector no_shift(0.0, 0.0, 0.0);
                apply_particle_walls(particle, no_shift, grid);
            }
        }
    }
}

// Electron velocity from Ampere's law: Ue = Ui - curl(B) / (4π·e·n)
//
// Each component lives on the corresponding face of the Yee (C-grid) stencil.
// The face-averaged density ne_f matches that staggered position.
// Cells filled artificially by set_threshold carry no real plasma;
// the diamagnetic drift is zero there (hybrid approximation breaks down).
void calc_electrons_velocity(Grid& grid)
{
	print_tm("calc_electrons_velocity");

	const double c_4pi_e_h  = Config::c_4pi_e_h();
	const double dens_cutoff = Config::dens_cutoff();

	const index_t kd = 1;
	const index_t to_kx = (grid.size_x() - kd);
	const index_t to_ky = (grid.size_y() - kd);
	const index_t to_kz = (grid.size_z() - kd);

#pragma omp parallel for collapse(3)
    for (index_t kx = kd; kx < to_kx; ++kx)
    for (index_t ky = kd; ky < to_ky; ++ky)
    for (index_t kz = kd; kz < to_kz; ++kz)
    {
        Cell& cell = grid(kx, ky, kz);

        // --- FACE X: UEx at (i, j+1/2, k+1/2) ---
        {
            const double ne_f    = 0.5 * (cell.NP + grid(kx - 1, ky, kz).NP);
            const double curl_Bx = (grid(kx, ky + 1, kz).B.z - cell.B.z)
                                 - (grid(kx, ky, kz + 1).B.y - cell.B.y);
            cell.UE.x = (ne_f > dens_cutoff)
                ? cell.UP.x - (c_4pi_e_h / ne_f) * curl_Bx
                : 0.0;
        }

        // --- FACE Y: UEy at (i+1/2, j, k+1/2) ---
        {
            const double ne_f    = 0.5 * (cell.NP + grid(kx, ky - 1, kz).NP);
            const double curl_By = (grid(kx, ky, kz + 1).B.x - cell.B.x)
                                 - (grid(kx + 1, ky, kz).B.z - cell.B.z);
            cell.UE.y = (ne_f > dens_cutoff)
                ? cell.UP.y - (c_4pi_e_h / ne_f) * curl_By
                : 0.0;
        }

        // --- FACE Z: UEz at (i+1/2, j+1/2, k) ---
        {
            const double ne_f    = 0.5 * (cell.NP + grid(kx, ky, kz - 1).NP);
            const double curl_Bz = (grid(kx + 1, ky, kz).B.y - cell.B.y)
                                 - (grid(kx, ky + 1, kz).B.x - cell.B.x);
            cell.UE.z = (ne_f > dens_cutoff)
                ? cell.UP.z - (c_4pi_e_h / ne_f) * curl_Bz
                : 0.0;
        }
    }
}

// True if the cell or one of its face neighbours is at the density floor.
// The runaway dTe ~ eta*j^2/NP can start one cell outside the floored region:
// a cell just above dens_cutoff next to a floored one sees that neighbour's
// artificial Te/UE jump through curl(B) and grad(Pe) without being skipped
// itself. Such cells are treated as floored too.
bool near_floor(const Grid& grid, index_t x, index_t y, index_t z, double dens_cutoff)
{
    const auto low = [&](index_t i, index_t j, index_t k) { return grid(i, j, k).NP <= dens_cutoff; };

    return low(x, y, z)
        || (x > 0 && low(x - 1, y, z)) || (x + 1 < grid.size_x() && low(x + 1, y, z))
        || (y > 0 && low(x, y - 1, z)) || (y + 1 < grid.size_y() && low(x, y + 1, z))
        || (z > 0 && low(x, y, z - 1)) || (z + 1 < grid.size_z() && low(x, y, z + 1));
}

// Spitzer resistivity: eta(Te) = eta_ref * (Te_ref / Te)^1.5
//
// eta_ref (= Config::resistivity) is the physical Spitzer value at Te_ref [s].
// The ratio form is dimensionally consistent: eta [s], Te_ref/Te [dimensionless].
// When Te_ref == 0 the scaling is disabled and eta = eta_ref everywhere.
//
// Cells below dens_cutoff have been filled artificially by set_threshold.
// Te is unphysical there and must be pinned to Te_ref to prevent runaway
// via dTe ~ eta * j^2 / NP with NP at its artificial minimum.
// Whether a solid cell lies within `reach` cells (along each axis) of (x, y, z).
static bool near_solid(const Grid& grid, index_t x, index_t y, index_t z, index_t reach)
{
    const index_t nx = grid.size_x(), ny = grid.size_y(), nz = grid.size_z();
    const index_t x0 = x > reach ? x - reach : 0, x1 = std::min<index_t>(x + reach, nx - 1);
    const index_t y0 = y > reach ? y - reach : 0, y1 = std::min<index_t>(y + reach, ny - 1);
    const index_t z0 = z > reach ? z - reach : 0, z1 = std::min<index_t>(z + reach, nz - 1);
    for (index_t i = x0; i <= x1; ++i)
    for (index_t j = y0; j <= y1; ++j)
    for (index_t k = z0; k <= z1; ++k)
        if (grid(i, j, k).solid()) return true;
    return false;
}

// Cell (x, y, z) lies within `layers` cells of a reflecting wall.
static bool near_reflect_wall(index_t x, index_t y, index_t z, index_t nx, index_t ny, index_t nz, index_t layers)
{
    const auto& p = Config::parameters();
    const index_t c[3] = { x, y, z }, n[3] = { nx, ny, nz };
    const bool lo[3] = { p.reflect_x_low, p.reflect_y_low, p.reflect_z_low };
    const bool hi[3] = { p.reflect_x_high, p.reflect_y_high, p.reflect_z_high };
    for (int a = 0; a < 3; ++a)
    {
        if (lo[a] && c[a] <= layers) return true;              // cells 1..layers (and ghost 0)
        if (hi[a] && c[a] + layers + 1 >= n[a]) return true;   // cells n-1-layers..n-2 (and ghost)
    }
    return false;
}

// Cell (x, y, z) lies within `layers` cells of an open face: one that is
// neither periodic nor reflecting.
static bool near_open_face(index_t x, index_t y, index_t z, index_t nx, index_t ny, index_t nz, index_t layers)
{
    const auto& p = Config::parameters();
    const index_t c[3] = { x, y, z }, n[3] = { nx, ny, nz };
    const bool per[3] = { p.periodic_x, p.periodic_y, p.periodic_z };
    const bool lo[3] = { p.reflect_x_low, p.reflect_y_low, p.reflect_z_low };
    const bool hi[3] = { p.reflect_x_high, p.reflect_y_high, p.reflect_z_high };
    for (int a = 0; a < 3; ++a)
    {
        if (per[a]) continue;
        if (!lo[a] && c[a] <= layers) return true;
        if (!hi[a] && c[a] + layers + 1 >= n[a]) return true;
    }
    return false;
}

void update_spitzer_coefficients(Grid& grid)
{
    print_tm("update_spitzer_coefficients");

    const double base_eta  = Config::parameters().resistivity;
    const double Te_ref    = Config::parameters().Spitzer_Te_ref;
    // Relative floor: a fixed 1e-10 s is meaningless for an arbitrary base_eta
    // and lets eta collapse to zero in hot cells.
    const double eta_floor = base_eta * 1e-3;
    const double eta_ceil  = base_eta * 100.0;
    const double body_eta  = Config::parameters().body_resistivity;
    const double wall_eta  = Config::parameters().wall_resistivity;
    const double open_eta  = Config::parameters().open_resistivity;

    const index_t nx = grid.size_x();
    const index_t ny = grid.size_y();
    const index_t nz = grid.size_z();

#pragma omp parallel for collapse(3)
    for (index_t x = 0; x < nx; ++x)
    for (index_t y = 0; y < ny; ++y)
    for (index_t z = 0; z < nz; ++z)
    {
        Cell& cell = grid(x, y, z);

        if (Te_ref > 0.0 && cell.Te > 1e-2)
            cell.eta = base_eta * std::pow(Te_ref / cell.Te, 1.5);
        else
            cell.eta = base_eta;

        // Pin vacuum cells, and cells next to them, to the reference state.
        if (Te_ref > 0.0 && near_floor(grid, x, y, z, Config::dens_cutoff()))
        {
            cell.Te  = Te_ref;
            cell.eta = base_eta;
        }

        if (cell.eta < eta_floor) cell.eta = eta_floor;
        if (cell.eta > eta_ceil)  cell.eta = eta_ceil;

        // A resistive layer round a body (solid cells): ions that reach its
        // surface pile up in the strongest field of the run, and the Hall
        // term there is not damped by the bulk resistivity.
        if (body_eta > cell.eta && near_solid(grid, x, y, z, 2))
            cell.eta = body_eta;

        // A resistive layer at reflecting walls: the zero-gradient field
        // there lets a grid-scale Hall mode grow from the wall (a warm plasma
        // at rest with B along the wall runs away in ~20/Wci without eta,
        // faster where n is low; it is stable with periodic boundaries).
        if (wall_eta > cell.eta && near_reflect_wall(x, y, z, nx, ny, nz, 3))
            cell.eta = wall_eta;

        // The same at open faces: the zero-gradient copy there feeds a
        // grid-scale Hall mode as well; it grows fastest where the density
        // sits on the Local_CFL floor (thin downstream plasma).
        if (open_eta > cell.eta && near_open_face(x, y, z, nx, ny, nz, 3))
            cell.eta = open_eta;
    }
}

/**
 * Updates electron temperature by combining Joule heating and adiabatic
 * heating/cooling, both evaluated exactly at the cell centre (i+½,j+½,k+½).
 *
 * Physics:
 *   dTe_joule    =  eta * |j|² * tau / (1.5 * n * k_B)
 *   dTe_adiabatic= -(2/3) * Te * div(Ve) * tau
 *
 * Grid topology (Yee / C-grid):
 *   NP, Te, eta  at Cell Centre (i+½, j+½, k+½)
 *   UEx          at Face X      (i,   j+½, k+½)   integer x
 *   UEy          at Face Y      (i+½, j,   k+½)   integer y
 *   UEz          at Face Z      (i+½, j+½, k  )   integer z
 *   Bx           at Edge X      (i+½, j,   k  )
 *   By           at Edge Y      (i,   j+½, k  )
 *   Bz           at Edge Z      (i,   j,   k+½)
 *
 * Joule current j = (c/4π) curl(B) at cell centre:
 *   curl(B)_x lives natively on Face X at (i, j+½, k+½).
 *   To reach the cell centre (i+½, j+½, k+½), average the Face-X curl
 *   at x=i and x=i+1.  Likewise for jy (average Face Y at j, j+1) and
 *   jz (average Face Z at k, k+1).
 *
 * div(Ve) at cell centre:
 *   UEx(i+1,j+½,k+½) − UEx(i,j+½,k+½)  spans exactly one cell in x,
 *   centred at (i+½,j+½,k+½).  The forward difference is the topologically
 *   exact C-grid divergence — no wider stencil is needed or correct.
 */
void apply_electron_thermodynamics(Grid& grid)
{
    constexpr double c_4pi       = Constants::c_4pi();
    constexpr double k_B         = Constants::k_B();
    const double inv_h           = 1.0 / grid.step();
    const double joule_coeff     = Config::tau() / (1.5 * k_B);
    const double adiabatic_coeff = (2.0 / 3.0) * Config::tau();

    const index_t to_kx = grid.size_x() - 1;
    const index_t to_ky = grid.size_y() - 1;
    const index_t to_kz = grid.size_z() - 1;

#pragma omp parallel for collapse(3)
    for (index_t kx = 1; kx < to_kx; ++kx)
    for (index_t ky = 1; ky < to_ky; ++ky)
    for (index_t kz = 1; kz < to_kz; ++kz)
    {
        Cell& cell = grid(kx, ky, kz);

        // Cells below dens_cutoff were filled artificially by set_threshold;
        // skip them and their neighbours to avoid runaway Joule heating
        // dTe ~ eta*j^2/NP (see near_floor).
        if (near_floor(grid, kx, ky, kz, Config::dens_cutoff())) continue;

        // ── 1. Joule heating: dTe = eta * |j|^2 * tau / (1.5 * n * k_B) ──────
        //
        // j = (c/4π) * curl(B) at cell centre (i+½, j+½, k+½).
        // curl(B)_x lives on Face X; average the two bracketing faces to
        // reach the cell centre.  Same logic applies to jy and jz.
        const double half_c4pi_invh = 0.5 * c_4pi * inv_h;

        const double jx = half_c4pi_invh * (
            + (grid(kx,     ky + 1, kz    ).B.z - grid(kx,     ky, kz).B.z)
            + (grid(kx + 1, ky + 1, kz    ).B.z - grid(kx + 1, ky, kz).B.z)
            - (grid(kx,     ky,     kz + 1).B.y - grid(kx,     ky, kz).B.y)
            - (grid(kx + 1, ky,     kz + 1).B.y - grid(kx + 1, ky, kz).B.y));

        const double jy = half_c4pi_invh * (
            + (grid(kx,     ky,     kz + 1).B.x - grid(kx, ky,     kz).B.x)
            + (grid(kx,     ky + 1, kz + 1).B.x - grid(kx, ky + 1, kz).B.x)
            - (grid(kx + 1, ky,     kz    ).B.z - grid(kx, ky,     kz).B.z)
            - (grid(kx + 1, ky + 1, kz    ).B.z - grid(kx, ky + 1, kz).B.z));

        const double jz = half_c4pi_invh * (
            + (grid(kx + 1, ky,     kz    ).B.y - grid(kx, ky,     kz    ).B.y)
            + (grid(kx + 1, ky,     kz + 1).B.y - grid(kx, ky,     kz + 1).B.y)
            - (grid(kx,     ky + 1, kz    ).B.x - grid(kx, ky,     kz    ).B.x)
            - (grid(kx,     ky + 1, kz + 1).B.x - grid(kx, ky,     kz + 1).B.x));

        const double dTe_joule = cell.eta * (jx*jx + jy*jy + jz*jz) * joule_coeff / cell.NP;

        // ── 2. Adiabatic cooling/heating: dTe = -(2/3) * Te * div(Ue) * tau ──
        //
        // UEx lives on Face X at integer x; forward difference over one cell
        // is the exact C-grid divergence centred at (i+½, j+½, k+½).
        const double div_Ue = inv_h * (
            (grid(kx + 1, ky, kz).UE.x - cell.UE.x) +
            (grid(kx, ky + 1, kz).UE.y - cell.UE.y) +
            (grid(kx, ky, kz + 1).UE.z - cell.UE.z));

        const double dTe_adiabatic = -cell.Te * div_Ue * adiabatic_coeff;

        // ── 3. Update ────────────────────────────────────────────────────────
        cell.Te = std::max(cell.Te + dTe_joule + dTe_adiabatic, 1e-4);
    }
}

// Generalised Ohm's law on the Yee (C-grid) stencil:
// real plasma; E is set to zero there (hybrid approximation breaks down).
void calc_electric_field(Grid& grid)
{
    print_tm("calc_electric_field");

    const double c_4pi    = Constants::c_4pi();
    const double e_charge = Constants::e();
    const double k_B      = Constants::k_B();
    const double inv_c    = 1.0 / Constants::c();
    const double inv_h    = 1.0 / grid.step();

    // Electron pressure force per unit charge on a face, from the two cells
    // a (high side) and b (low side) that share it.
    // Isothermal electrons: k_B Te grad(ln n)/e. This is the discrete
    // gradient of a cell-centred potential, so its Yee curl vanishes to
    // round-off and it cannot create B; the general form
    // grad(n Te)/(e n_face) below does unless n Te is uniform.
    const double Te_iso   = Config::parameters().Te_isothermal;
    const double kTe_e    = k_B * Te_iso / e_charge;
    const double n_floor  = std::max(Config::dens_cutoff(), 1e-300);
    const auto pressure_term = [&](const Cell& a, const Cell& b, double n_face)
    {
        if (Te_iso > 0.0)
            return kTe_e * (std::log(std::max(a.NP, n_floor)) - std::log(std::max(b.NP, n_floor))) * inv_h;
        return k_B * (a.NP * a.Te - b.NP * b.Te) * inv_h / (e_charge * n_face);
    };

    const index_t kd = 1;
    const index_t to_kx = (grid.size_x() - kd);
    const index_t to_ky = (grid.size_y() - kd);
    const index_t to_kz = (grid.size_z() - kd);

    // eta*J kept apart for the ion push (gather_ion_E); the ion push skips
    // it when no cell has resistivity.
    if (sResistiveE.size_x() != grid.size_x() || sResistiveE.size_y() != grid.size_y()
        || sResistiveE.size_z() != grid.size_z() || sResistiveE.step() != grid.step())
        sResistiveE = GridContainer<DblVector>(grid.size_x(), grid.size_y(), grid.size_z(), grid.step());
    int any_eta = 0;

    // hyper_resistivity: -eta_h lap(J) on each face, from the face currents
    // c/(4 pi) curl B of the same component at the six neighbouring faces.
    // The ghost faces copy the edge (a periodic axis wraps), so the term
    // vanishes across a 2D run's z layers.
    const double eta_h = Config::parameters().hyper_resistivity;
    static GridContainer<DblVector> sFaceJ;
    if (eta_h > 0.0)
    {
        const index_t nx = grid.size_x(), ny = grid.size_y(), nz = grid.size_z();
        if (sFaceJ.size_x() != nx || sFaceJ.size_y() != ny || sFaceJ.size_z() != nz
            || sFaceJ.step() != grid.step())
            sFaceJ = GridContainer<DblVector>(nx, ny, nz, grid.step());
#pragma omp parallel for collapse(3)
        for (index_t kx = kd; kx < to_kx; ++kx)
        for (index_t ky = kd; ky < to_ky; ++ky)
        for (index_t kz = kd; kz < to_kz; ++kz)
        {
            const Cell& cell = grid(kx, ky, kz);
            sFaceJ(kx, ky, kz) = DblVector(
                ((grid(kx, ky + 1, kz).B.z - cell.B.z) - (grid(kx, ky, kz + 1).B.y - cell.B.y)) * inv_h * c_4pi,
                ((grid(kx, ky, kz + 1).B.x - cell.B.x) - (grid(kx + 1, ky, kz).B.z - cell.B.z)) * inv_h * c_4pi,
                ((grid(kx + 1, ky, kz).B.y - cell.B.y) - (grid(kx, ky + 1, kz).B.x - cell.B.x)) * inv_h * c_4pi);
        }
        for (index_t ky = 0; ky < ny; ++ky)
        for (index_t kz = 0; kz < nz; ++kz)
        {
            sFaceJ(0, ky, kz) = sFaceJ(kd, ky, kz);
            sFaceJ(nx - 1, ky, kz) = sFaceJ(nx - 2, ky, kz);
        }
        for (index_t kx = 0; kx < nx; ++kx)
        for (index_t kz = 0; kz < nz; ++kz)
        {
            sFaceJ(kx, 0, kz) = sFaceJ(kx, kd, kz);
            sFaceJ(kx, ny - 1, kz) = sFaceJ(kx, ny - 2, kz);
        }
        for (index_t kx = 0; kx < nx; ++kx)
        for (index_t ky = 0; ky < ny; ++ky)
        {
            sFaceJ(kx, ky, 0) = sFaceJ(kx, ky, kd);
            sFaceJ(kx, ky, nz - 1) = sFaceJ(kx, ky, nz - 2);
        }
        if (any_periodic())
            periodic_fill(sFaceJ);
        any_eta = 1;
    }
    const double hyper_k = eta_h * inv_h * inv_h;
    const auto hyper = [&](index_t x, index_t y, index_t z, double DblVector::* c)
    {
        if (eta_h <= 0.0) return 0.0;
        const double J0 = sFaceJ(x, y, z).*c;
        return -hyper_k * (sFaceJ(x + 1, y, z).*c + sFaceJ(x - 1, y, z).*c
                         + sFaceJ(x, y + 1, z).*c + sFaceJ(x, y - 1, z).*c
                         + sFaceJ(x, y, z + 1).*c + sFaceJ(x, y, z - 1).*c - 6.0 * J0);
    };

    // momentum_conserving_E: the ion part -(Ui x B)/c of -(Ue x B)/c, with
    // Ue = Ui - J/(e n), is taken from the deposit: VB / UP_NP on a face is
    // the mean of v x B(r_p) over the ions round it, with the very weights
    // with which E on that face is gathered back to them. The ions then feel
    // no net Lorentz force from their own convection field (in a 1D
    // perpendicular shock, sum q (E_y - v_x B_z / c) = 0 as Jx = 0 demands);
    // the products of face averages UP_f * B_f leave a residue wherever u and
    // B both change over a cell, and the ramp of a shock drove the downstream
    // along y. The Hall part J x B/(e n c) keeps the face averages.
    const DensityGrid& dep = sMainDeposit;
    const bool vb_on = Config::parameters().momentum_conserving_E
        && dep.size_x() == grid.size_x() && dep.size_y() == grid.size_y() && dep.size_z() == grid.size_z();
    constexpr double W_min = 1.0e-6;   // as in set_grid_UP

#pragma omp parallel for collapse(3) reduction(|: any_eta)
    for (index_t kx = kd; kx < to_kx; ++kx)
    for (index_t ky = kd; ky < to_ky; ++ky)
    for (index_t kz = kd; kz < to_kz; ++kz)
    {
        Cell& cell = grid(kx, ky, kz);
        DblVector etaJ(0.0, 0.0, 0.0);

        // --- FACE X: Ex at (i, j+1/2, k+1/2) ---
        {
            const double ne_x      = 0.5 * (cell.NP + grid(kx - 1, ky, kz).NP);
            const double pe_x      = pressure_term(cell, grid(kx - 1, ky, kz), ne_x);

            const double By_f = 0.5 * (cell.B.y + grid(kx, ky, kz + 1).B.y);
            const double Bz_f = 0.5 * (cell.B.z + grid(kx, ky + 1, kz).B.z);

            const double UEy_f = 0.25 * (cell.UE.y + grid(kx, ky + 1, kz).UE.y
                               + grid(kx - 1, ky, kz).UE.y + grid(kx - 1, ky + 1, kz).UE.y);
            const double UEz_f = 0.25 * (cell.UE.z + grid(kx, ky, kz + 1).UE.z
                               + grid(kx - 1, ky, kz).UE.z + grid(kx - 1, ky, kz + 1).UE.z);

            const double curl_Bx = ((grid(kx, ky + 1, kz).B.z - cell.B.z)
                                  - (grid(kx, ky, kz + 1).B.y - cell.B.y)) * inv_h;
            const double eta_f   = 0.5 * (cell.eta + grid(kx - 1, ky, kz).eta);

            if (ne_x > Config::dens_cutoff())
                etaJ.x = eta_f * c_4pi * curl_Bx + hyper(kx, ky, kz, &DblVector::x);
            cell.E.x = (ne_x > Config::dens_cutoff())
                ? (UEz_f * By_f - UEy_f * Bz_f) * inv_c
                  - pe_x
                  + etaJ.x
                : 0.0;
            if (vb_on && ne_x > Config::dens_cutoff() && dep(kx, ky, kz).UP_NP.x > W_min)
            {
                const double UPy_f = 0.25 * (cell.UP.y + grid(kx, ky + 1, kz).UP.y
                                   + grid(kx - 1, ky, kz).UP.y + grid(kx - 1, ky + 1, kz).UP.y);
                const double UPz_f = 0.25 * (cell.UP.z + grid(kx, ky, kz + 1).UP.z
                                   + grid(kx - 1, ky, kz).UP.z + grid(kx - 1, ky, kz + 1).UP.z);
                cell.E.x += ((UPy_f * Bz_f - UPz_f * By_f)
                             - dep(kx, ky, kz).VB.x / dep(kx, ky, kz).UP_NP.x) * inv_c;
            }
        }

        // --- FACE Y: Ey at (i+1/2, j, k+1/2) ---
        {
            const double ne_y      = 0.5 * (cell.NP + grid(kx, ky - 1, kz).NP);
            const double pe_y      = pressure_term(cell, grid(kx, ky - 1, kz), ne_y);

            const double Bz_f = 0.5 * (cell.B.z + grid(kx + 1, ky, kz).B.z);
            const double Bx_f = 0.5 * (cell.B.x + grid(kx, ky, kz + 1).B.x);

            const double UEx_f = 0.25 * (cell.UE.x + grid(kx + 1, ky, kz).UE.x
                               + grid(kx, ky - 1, kz).UE.x + grid(kx + 1, ky - 1, kz).UE.x);
            const double UEz_f = 0.25 * (cell.UE.z + grid(kx, ky, kz + 1).UE.z
                               + grid(kx, ky - 1, kz).UE.z + grid(kx, ky - 1, kz + 1).UE.z);

            const double curl_By = ((grid(kx, ky, kz + 1).B.x - cell.B.x)
                                  - (grid(kx + 1, ky, kz).B.z - cell.B.z)) * inv_h;
            const double eta_f   = 0.5 * (cell.eta + grid(kx, ky - 1, kz).eta);

            if (ne_y > Config::dens_cutoff())
                etaJ.y = eta_f * c_4pi * curl_By + hyper(kx, ky, kz, &DblVector::y);
            cell.E.y = (ne_y > Config::dens_cutoff())
                ? (UEx_f * Bz_f - UEz_f * Bx_f) * inv_c
                  - pe_y
                  + etaJ.y
                : 0.0;
            if (vb_on && ne_y > Config::dens_cutoff() && dep(kx, ky, kz).UP_NP.y > W_min)
            {
                const double UPx_f = 0.25 * (cell.UP.x + grid(kx + 1, ky, kz).UP.x
                                   + grid(kx, ky - 1, kz).UP.x + grid(kx + 1, ky - 1, kz).UP.x);
                const double UPz_f = 0.25 * (cell.UP.z + grid(kx, ky, kz + 1).UP.z
                                   + grid(kx, ky - 1, kz).UP.z + grid(kx, ky - 1, kz + 1).UP.z);
                cell.E.y += ((UPz_f * Bx_f - UPx_f * Bz_f)
                             - dep(kx, ky, kz).VB.y / dep(kx, ky, kz).UP_NP.y) * inv_c;
            }
        }

        // --- FACE Z: Ez at (i+1/2, j+1/2, k) ---
        {
            const double ne_z      = 0.5 * (cell.NP + grid(kx, ky, kz - 1).NP);
            const double pe_z      = pressure_term(cell, grid(kx, ky, kz - 1), ne_z);

            const double Bx_f = 0.5 * (cell.B.x + grid(kx, ky + 1, kz).B.x);
            const double By_f = 0.5 * (cell.B.y + grid(kx + 1, ky, kz).B.y);

            const double UEx_f = 0.25 * (cell.UE.x + grid(kx + 1, ky, kz).UE.x
                               + grid(kx, ky, kz - 1).UE.x + grid(kx + 1, ky, kz - 1).UE.x);
            const double UEy_f = 0.25 * (cell.UE.y + grid(kx, ky + 1, kz).UE.y
                               + grid(kx, ky, kz - 1).UE.y + grid(kx, ky + 1, kz - 1).UE.y);

            const double curl_Bz = ((grid(kx + 1, ky, kz).B.y - cell.B.y)
                                  - (grid(kx, ky + 1, kz).B.x - cell.B.x)) * inv_h;
            const double eta_f   = 0.5 * (cell.eta + grid(kx, ky, kz - 1).eta);

            if (ne_z > Config::dens_cutoff())
                etaJ.z = eta_f * c_4pi * curl_Bz + hyper(kx, ky, kz, &DblVector::z);
            cell.E.z = (ne_z > Config::dens_cutoff())
                ? (UEy_f * Bx_f - UEx_f * By_f) * inv_c
                  - pe_z
                  + etaJ.z
                : 0.0;
            if (vb_on && ne_z > Config::dens_cutoff() && dep(kx, ky, kz).UP_NP.z > W_min)
            {
                const double UPx_f = 0.25 * (cell.UP.x + grid(kx + 1, ky, kz).UP.x
                                   + grid(kx, ky, kz - 1).UP.x + grid(kx + 1, ky, kz - 1).UP.x);
                const double UPy_f = 0.25 * (cell.UP.y + grid(kx, ky + 1, kz).UP.y
                                   + grid(kx, ky, kz - 1).UP.y + grid(kx, ky + 1, kz - 1).UP.y);
                cell.E.z += ((UPx_f * By_f - UPy_f * Bx_f)
                             - dep(kx, ky, kz).VB.z / dep(kx, ky, kz).UP_NP.z) * inv_c;
            }
        }

        // A face of a solid cell (a body, see Cell::solid) is a conductor
        // surface: E = 0 on it, whichever of the two cells it separates is
        // the solid one. The cell writes only its own (low-side) faces.
        if (cell.solid())
        {
            cell.E = DblVector(0.0, 0.0, 0.0);
            etaJ = DblVector(0.0, 0.0, 0.0);
        }
        else
        {
            if (grid(kx - 1, ky, kz).solid()) cell.E.x = etaJ.x = 0.0;
            if (grid(kx, ky - 1, kz).solid()) cell.E.y = etaJ.y = 0.0;
            if (grid(kx, ky, kz - 1).solid()) cell.E.z = etaJ.z = 0.0;
        }
        sResistiveE(kx, ky, kz) = etaJ;
        if (cell.eta > 0.0) any_eta = 1;
    }
    sResistiveOn = any_eta != 0;
    if (sResistiveOn && any_periodic())
        periodic_fill(sResistiveE);
}


template <class DensityGridType>
void set_grid_UP(const Grid& grid, DensityGridType& dg_group)
{
    print_tm("set_grid_UP");

    const index_t m = 1;
    const index_t to_i = grid.size_x() - m;
    const index_t to_j = grid.size_y() - m;
    const index_t to_k = grid.size_z() - m;

    // Each cell writes only its own UP and reads only NP: no write conflicts.
#pragma omp parallel for collapse(3)
    for (index_t i = m; i < to_i; ++i)
    for (index_t j = m; j < to_j; ++j)
    for (index_t k = m; k < to_k; ++k)
    {
        auto& dn = dg_group(i, j, k);

        // Face weights: the charge deposited with UP's own stencil when the
        // deposit has them, else the mean of the two neighbouring centres.
        DblVector NPf(0.5 * (dn.NP + dg_group(i - 1, j, k).NP),
                      0.5 * (dn.NP + dg_group(i, j - 1, k).NP),
                      0.5 * (dn.NP + dg_group(i, j, k - 1).NP));
        if constexpr (DensityGridType::NodeType::has_face_density)
            NPf = dn.UP_NP;

        dn.UP.x = (NPf.x > 1.0e-6) ? (dn.UP.x / NPf.x) : 0.0;
        dn.UP.y = (NPf.y > 1.0e-6) ? (dn.UP.y / NPf.y) : 0.0;
        dn.UP.z = (NPf.z > 1.0e-6) ? (dn.UP.z / NPf.z) : 0.0;
    }
}

// E from the current B (Ohm's law with the ion moments held), as in the
// main loop: electron velocity, then E, with their boundary conditions.
static void electric_field_of_B(Grid& grid)
{
    calc_electrons_velocity(grid);
    set_boundary_conditions("on_set_boundary_UE");
    calc_electric_field(grid);
    set_boundary_conditions("on_set_boundary_EF");
}

// One RK4 step of Faraday's law dB/dt = -c curl E(B) over dt, E recomputed
// from B at each stage (field_substeps > 0). The ion moments are held, so
// it integrates the field modes the moments do not carry: whistlers, the
// magnetic diffusion. RK4 damps an oscillation slightly for omega dt < 2.8
// (|R|^2 = 1 - x^6/72 + x^8/576), where explicit Euler amplifies it by
// 1 + (omega dt)^2, so grid whistlers need no resistivity to stay bounded.
static void advance_B_rk4(Grid& grid, double dt)
{
    print_tm("advance_B_rk4");

    static GridContainer<DblVector> B0, acc, k;
    const index_t nx = grid.size_x(), ny = grid.size_y(), nz = grid.size_z();
    if (B0.size_x() != nx || B0.size_y() != ny || B0.size_z() != nz)
    {
        B0  = GridContainer<DblVector>(nx, ny, nz, grid.step());
        acc = GridContainer<DblVector>(nx, ny, nz, grid.step());
        k   = GridContainer<DblVector>(nx, ny, nz, grid.step());
    }
    const index_t kd = 1;
    const double c_h = Constants::c() / grid.step();

#pragma omp parallel for collapse(3)
    for (index_t x = 0; x < nx; ++x)
    for (index_t y = 0; y < ny; ++y)
    for (index_t z = 0; z < nz; ++z)
    {
        B0(x, y, z) = grid(x, y, z).B;
        acc(x, y, z) = DblVector(0.0, 0.0, 0.0);
    }

    static const double stage_dt[4] = { 0.5, 0.5, 1.0, 0.0 };
    static const double weight[4]   = { 1.0, 2.0, 2.0, 1.0 };
    for (int s = 0; s < 4; ++s)
    {
        electric_field_of_B(grid);
        const bool last = (s == 3);
        const double a = stage_dt[s]*dt, w = weight[s];
#pragma omp parallel for collapse(3)
        for (index_t x = kd; x < nx - kd; ++x)
        for (index_t y = kd; y < ny - kd; ++y)
        for (index_t z = kd; z < nz - kd; ++z)
        {
            const Cell& cell = grid(x, y, z);
            // -c curl E on the edges, the stencil of calc_magnetic_field_half_time
            const DblVector dB(
                -c_h * ((cell.E.z - grid(x, y - 1, z).E.z) - (cell.E.y - grid(x, y, z - 1).E.y)),
                -c_h * ((cell.E.x - grid(x, y, z - 1).E.x) - (cell.E.z - grid(x - 1, y, z).E.z)),
                -c_h * ((cell.E.y - grid(x - 1, y, z).E.y) - (cell.E.x - grid(x, y - 1, z).E.x)));
            k(x, y, z) = dB;
            acc(x, y, z) += w*dB;
        }
#pragma omp parallel for collapse(3)
        for (index_t x = kd; x < nx - kd; ++x)
        for (index_t y = kd; y < ny - kd; ++y)
        for (index_t z = kd; z < nz - kd; ++z)
        {
            grid(x, y, z).B = last ? B0(x, y, z) + (dt/6.0)*acc(x, y, z)
                                   : B0(x, y, z) + a*k(x, y, z);
        }
        set_boundary_conditions("on_set_boundary_MF");
    }
}

// Faraday's law over half a time step (tau/2): the legacy explicit step with
// the E in the grid, or field_substeps RK4 steps.
static void advance_B_half_step(Grid& grid)
{
    const int n = Config::parameters().field_substeps;
    if (n <= 0)
    {
        calc_magnetic_field_half_time(grid);
        set_boundary_conditions("on_set_boundary_MF");
        return;
    }
    for (int s = 0; s < n; ++s)
        advance_B_rk4(grid, Config::tau_2()/n);
}

template <class DensityGridType>
void normalize_NP(const Grid& grid, DensityGridType& dg_group)
{
    print_tm("normalize_NP");

    const double inv_volume = 1.0 / grid.cell_volume();
    const index_t nx = grid.size_x();
    const index_t ny = grid.size_y();
    const index_t nz = grid.size_z();

#pragma omp parallel for collapse(3)
    for (index_t i = 0; i < nx; ++i)
    for (index_t j = 0; j < ny; ++j)
    for (index_t k = 0; k < nz; ++k)
    {
        dg_group(i,j,k).NP *= inv_volume;
    }
}

// Called for every cell. Returns true if the cell was raised to the floor;
// set_threshold logs one summary line per step instead of a line per cell
// (a line per vacuum cell per step made the log the bottleneck).
bool local_Alfven_CFL(Grid& grid, index_t i, index_t j, index_t k)
{
    Cell& cell = grid(i,j,k);

    const double h = grid.step();
    DblVector vec_to_point((i + 0.5) * h, (j + 0.5) * h, (k + 0.5) * h);
    DblVector vec_B;
    gather_edge(grid, vec_to_point, &Cell::B, vec_B);
    // Next to a magnetic null the gathered B can cancel to ~0 while the
    // edges of the cell carry a finite field, and the floor would fall to
    // dens_cutoff exactly where the field turns fastest (the null ring of a
    // dipole in southward IMF blew up so). Take also the largest raw edge
    // field of the cell and its six neighbours.
    double B = vec_B.abs();
    {
        const index_t nx = grid.size_x(), ny = grid.size_y(), nz = grid.size_z();
        const index_t m1 = static_cast<index_t>(-1); // index_t is unsigned
        const index_t di[7][3] = {{0,0,0},{1,0,0},{0,1,0},{0,0,1},{m1,0,0},{0,m1,0},{0,0,m1}};
        for (const auto& d : di)
        {
            const index_t ii = i + d[0], jj = j + d[1], kk = k + d[2];
            if (ii >= nx || jj >= ny || kk >= nz) continue; // wrap covers -1
            B = std::max(B, grid(ii,jj,kk).B.abs());
        }
    }

    const double mp = ParticleGroups::max_mp()*PIC::Constants::mp();
    const double pi = Constants::pi();
    const double tau_2 = Config::tau_2();

    // The field advances in half steps tau/2. Two limits bound that step
    // where the plasma is thin and the field strong, and each one is a
    // density below which it fails:
    //   Alfven:   V_A tau/2 < h/sqrt(1.5)
    //   whistler: omega_max tau/2 < 2/1.5, omega_max = K^2 c B/(4 pi e n),
    //             K^2 = 4/h^2: the fastest whistler of the discrete Hall
    //             operator, B along a grid axis at k = (pi/h, 0, 0); the
    //             face averages of J vanish at k h = pi, so the grid corner
    //             of the continuum estimate k_par k <= 12/h^2 carries none
    //             (04_VERIFICATION/WHISTLER_SUBSTEPS)
    // With h ~ di the whistler limit is the stricter one; the Alfven one
    // alone let the strong field next to a planet dipole blow up in the
    // first steps. Never below dens_cutoff, as for Min_Density.
    //
    // Both half steps of a time step use the one E computed from B at the
    // half step, so on the half-step sequence B is advanced by explicit
    // Euler over tau. For an undamped wave that grows by 1 + (omega tau)^2
    // per step at any tau; the cell resistivity damps it by D K^2 tau,
    // D = c^2 eta/(4 pi), by D s^2 tau for a mode of Laplacian symbol s^2.
    // Every grid whistler is damped when omega^2 tau < 2 D s^2; over all
    // modes and directions of B, max omega^2/s^2 = K^2 (c B/(4 pi e n))^2
    // with the same K^2 = 4/h^2 (B along an axis), i.e. above the density
    //   n = K c B sqrt(tau) / (4 pi e sqrt(2 D)).
    // Only when the run sets a resistivity: an eta set by hand far below it
    // (a test holding the field) would demand an unbounded density.
    //
    // With field_substeps = n > 0 the field takes n RK4 steps of tau/(2n) per
    // half step: stable and slightly damped for omega tau/(2n) < 2.8, so the
    // whistler limit is that one (with the same margin 1.5) and needs no
    // resistivity.
    const double c = Constants::c();
    const int n_sub = Config::parameters().field_substeps;
    const double alfven_dens   = 1.5*B*B*tau_2*tau_2/(4*pi*h*h*mp);
    double whistler_dens = (n_sub > 0)
        ? 1.5*4.0*c*B*(tau_2/n_sub)/(2.8*4*pi*Constants::e()*h*h)
        : 1.5*4.0*c*B*tau_2/(8*pi*Constants::e()*h*h);
    if (n_sub <= 0 && Config::parameters().resistivity > 0.0 && cell.eta > 0.0)
    {
        const double D = c*c*cell.eta/(4*pi);
        const double K = 2.0/h;
        const double damped_dens = K*c*B*std::sqrt(2.0*tau_2)/(4*pi*Constants::e()*std::sqrt(2.0*D));
        whistler_dens = std::max(whistler_dens, damped_dens);
    }
    const double min_dens = std::max({ alfven_dens, whistler_dens, Config::dens_cutoff() });
    const double cell_volume = grid.cell_volume();

    // At this stage grid stores NP*cell_volume
    if (cell.NP < min_dens*cell_volume)
    {
        cell.NP = min_dens*cell_volume;
        return true;
    }
    return false;
}

bool backgr_fracture(Grid& grid, index_t i, index_t j, index_t k)
{
    Cell& cell = grid(i,j,k);
    const double dens_cutoff = Config::dens_cutoff();
    const double cell_volume = grid.cell_volume();

    // At this stage grid stores NP*cell_volume
    if (cell.NP < dens_cutoff * cell_volume)
    {
        cell.NP = dens_cutoff * cell_volume;
        return true;
    }
    return false;
}

void set_threshold(Grid& grid)
{
    print_tm("set_threshold");

    const bool local_cfl = (Config::grid_threshold() == Local_CFL);
    const index_t to_i = grid.size_x() - 1;
    const index_t to_j = grid.size_y() - 1;
    const index_t to_k = grid.size_z() - 1;

    // At this stage grid stores NP*grid.cell_volume().
    // Each cell writes only its own NP; local_Alfven_CFL reads only B.
    index_t floored = 0;
#pragma omp parallel for collapse(3) reduction(+: floored)
    for (index_t i = 1; i < to_i; ++i)
    for (index_t j = 1; j < to_j; ++j)
    for (index_t k = 1; k < to_k; ++k)
    {
        const bool raised = local_cfl ? local_Alfven_CFL(grid, i, j, k)
                                      : backgr_fracture(grid, i, j, k);
        floored += raised ? 1 : 0;
    }

    if (floored > 0)
    {
        Config::logger() << "time step = " << Config::current_time_step()
                         << (local_cfl ? ": local_Alfven_CFL: " : ": backgr_fracture: ")
                         << floored << " cells raised to the density floor\n";
    }
}

/**
*Applies a 3D Binomial Filter(1 - 2 - 1) to the current density(UP).
* *PHYSICS RATIONALE :
*At high magnetolaminar parameters(delta > 10), numerical dispersion
* on a rectangular grid causes artificial anisotropy(e.g., a spherical
    * cloud expanding as a rhombus).This filter suppresses high - frequency
    * spectral noise and restores isotropy in the equatorial plane.
    *
    *IMPLEMENTATION:
*Separable in - place 3D filter with O(1) additional memory per thread.
*/
template<class GridT>
void filter_sources(GridT& grid) {
    print_tm("filter_sources (NP and UP)");

    const index_t nx = grid.size_x();
    const index_t ny = grid.size_y();
    const index_t nz = grid.size_z();

#pragma omp parallel
    {
        // Buffers for both vector (UP) and scalar (NP)
        // UP_NP is smoothed with the same kernel as UP, so that UP / UP_NP
        // stays a weighted mean velocity.
        constexpr bool faces = GridT::NodeType::has_face_density;
        std::vector<DblVector> buffer_UP(std::max({ nx, ny, nz }));
        std::vector<DblVector> buffer_W(faces ? std::max({ nx, ny, nz }) : 0);
        std::vector<DblVector> buffer_V(faces ? std::max({ nx, ny, nz }) : 0);
        std::vector<double>    buffer_NP(std::max({ nx, ny, nz }));

        // --- PHASE 1: Smoothing along X-axis ---
#pragma omp for
        for (index_t j = 0; j < ny; ++j) {
            for (index_t k = 0; k < nz; ++k) {
                for (index_t i = 1; i < nx - 1; ++i) {
                    buffer_UP[i] = (grid(i - 1, j, k).UP + grid(i, j, k).UP * 2.0 + grid(i + 1, j, k).UP) * 0.25;
                    buffer_NP[i] = (grid(i - 1, j, k).NP + grid(i, j, k).NP * 2.0 + grid(i + 1, j, k).NP) * 0.25;
                    if constexpr (faces)
                    {
                        buffer_W[i] = (grid(i - 1, j, k).UP_NP + grid(i, j, k).UP_NP * 2.0 + grid(i + 1, j, k).UP_NP) * 0.25;
                        buffer_V[i] = (grid(i - 1, j, k).VB + grid(i, j, k).VB * 2.0 + grid(i + 1, j, k).VB) * 0.25;
                    }
                }
                for (index_t i = 1; i < nx - 1; ++i) {
                    grid(i, j, k).UP = buffer_UP[i];
                    grid(i, j, k).NP = buffer_NP[i];
                    if constexpr (faces)
                    {
                        grid(i, j, k).UP_NP = buffer_W[i];
                        grid(i, j, k).VB = buffer_V[i];
                    }
                }
            }
        }

        // --- PHASE 2: Smoothing along Y-axis ---
#pragma omp for
        for (index_t i = 0; i < nx; ++i) {
            for (index_t k = 0; k < nz; ++k) {
                for (index_t j = 1; j < ny - 1; ++j) {
                    buffer_UP[j] = (grid(i, j - 1, k).UP + grid(i, j, k).UP * 2.0 + grid(i, j + 1, k).UP) * 0.25;
                    buffer_NP[j] = (grid(i, j - 1, k).NP + grid(i, j, k).NP * 2.0 + grid(i, j + 1, k).NP) * 0.25;
                    if constexpr (faces)
                    {
                        buffer_W[j] = (grid(i, j - 1, k).UP_NP + grid(i, j, k).UP_NP * 2.0 + grid(i, j + 1, k).UP_NP) * 0.25;
                        buffer_V[j] = (grid(i, j - 1, k).VB + grid(i, j, k).VB * 2.0 + grid(i, j + 1, k).VB) * 0.25;
                    }
                }
                for (index_t j = 1; j < ny - 1; ++j) {
                    grid(i, j, k).UP = buffer_UP[j];
                    grid(i, j, k).NP = buffer_NP[j];
                    if constexpr (faces)
                    {
                        grid(i, j, k).UP_NP = buffer_W[j];
                        grid(i, j, k).VB = buffer_V[j];
                    }
                }
            }
        }

        // --- PHASE 3: Smoothing along Z-axis ---
#pragma omp for
        for (index_t i = 0; i < nx; ++i) {
            for (index_t j = 0; j < ny; ++j) {
                for (index_t k = 1; k < nz - 1; ++k) {
                    buffer_UP[k] = (grid(i, j, k - 1).UP + grid(i, j, k).UP * 2.0 + grid(i, j, k + 1).UP) * 0.25;
                    buffer_NP[k] = (grid(i, j, k - 1).NP + grid(i, j, k).NP * 2.0 + grid(i, j, k + 1).NP) * 0.25;
                    if constexpr (faces)
                    {
                        buffer_W[k] = (grid(i, j, k - 1).UP_NP + grid(i, j, k).UP_NP * 2.0 + grid(i, j, k + 1).UP_NP) * 0.25;
                        buffer_V[k] = (grid(i, j, k - 1).VB + grid(i, j, k).VB * 2.0 + grid(i, j, k + 1).VB) * 0.25;
                    }
                }
                for (index_t k = 1; k < nz - 1; ++k) {
                    grid(i, j, k).UP = buffer_UP[k];
                    grid(i, j, k).NP = buffer_NP[k];
                    if constexpr (faces)
                    {
                        grid(i, j, k).UP_NP = buffer_W[k];
                        grid(i, j, k).VB = buffer_V[k];
                    }
                }
            }
        }
    }
}

/*template<class GridT>
void filter_currents(GridT & grid) {
    print_tm("filter_currents");

    const index_t nx = grid.size_x();
    const index_t ny = grid.size_y();
    const index_t nz = grid.size_z();

    // Parallel execution across grid planes to handle large 3D domains efficiently
#pragma omp parallel
    {
        // Thread-local buffer to avoid global grid allocation/copying
        std::vector<DblVector> buffer(std::max({ nx, ny, nz }));

        // --- PHASE 1: Smoothing along X-axis ---
        // Distributed across J-planes (compatible with MSVC OpenMP 2.0)
#pragma omp for
        for (index_t j = 0; j < ny; ++j) {
            for (index_t k = 0; k < nz; ++k) {
                // Apply 1-2-1 stencil to current vectors
                for (index_t i = 1; i < nx - 1; ++i)
                    buffer[i] = (grid(i - 1, j, k).UP + grid(i, j, k).UP * 2.0 + grid(i + 1, j, k).UP) * 0.25;

                // Write back filtered values to the grid line
                for (index_t i = 1; i < nx - 1; ++i)
                    grid(i, j, k).UP = buffer[i];
            }
        }

        // --- PHASE 2: Smoothing along Y-axis ---
#pragma omp for
        for (index_t i = 0; i < nx; ++i) {
            for (index_t k = 0; k < nz; ++k) {
                for (index_t j = 1; j < ny - 1; ++j)
                    buffer[j] = (grid(i, j - 1, k).UP + grid(i, j, k).UP * 2.0 + grid(i, j + 1, k).UP) * 0.25;

                for (index_t j = 1; j < ny - 1; ++j)
                    grid(i, j, k).UP = buffer[j];
            }
        }

        // --- PHASE 3: Smoothing along Z-axis ---
#pragma omp for
        for (index_t i = 0; i < nx; ++i) {
            for (index_t j = 0; j < ny; ++j) {
                for (index_t k = 1; k < nz - 1; ++k)
                    buffer[k] = (grid(i, j, k - 1).UP + grid(i, j, k).UP * 2.0 + grid(i, j, k + 1).UP) * 0.25;

                for (index_t k = 1; k < nz - 1; ++k)
                    grid(i, j, k).UP = buffer[k];
            }
        }
    }
}*/


// --- Helper functions for the simulation loop ---

/**
 * Helper to collect densities from threads into a DensityGrid (for groups)
 */
void collect_to_density_grid(DensityGrid& target, const std::vector<DensityGrid>& densityGrids)
{
    print_tm("collect_to_density_grid");
    target.reset_current();
    target.add_current(densityGrids);
    if (any_reflect())
        reflect_fold(target);
    if (any_periodic())
        periodic_fill(target);
}

// The particle deposit of the whole population, with the face weights the
// main Grid does not store (Cell stays at 128 bytes). Filtered and turned
// into velocities here, then copied to the Grid by finalize_main_grid.

/**
 * Helper to collect densities from threads into the main deposit
 */
void collect_to_main_grid(Grid& target, const std::vector<DensityGrid>& densityGrids)
{
    print_tm("collect_to_main_grid");
    if (sMainDeposit.size_x() != target.size_x() || sMainDeposit.size_y() != target.size_y()
        || sMainDeposit.size_z() != target.size_z() || sMainDeposit.step() != target.step())
        sMainDeposit = DensityGrid(target.size_x(), target.size_y(), target.size_z(), target.step());
    sMainDeposit.reset_current();
    sMainDeposit.add_current(densityGrids);
    if (any_reflect())
        reflect_fold(sMainDeposit);
    if (any_periodic())
        periodic_fill(sMainDeposit);
}

/**
 * Normalizes ion fluid properties for the main grid
 */
void finalize_main_grid(Grid& grid)
{
    print_tm("finalize_main_grid");

    // 1. Calculate ion velocities (UP) using raw weights: face momentum over
    // face weight, then copy the raw NP and UP to the grid.
    set_grid_UP(grid, sMainDeposit);
    {
        const index_t n = grid.raw_size();
#pragma omp parallel for
        for (index_t c = 0; c < n; ++c)
        {
            const Density& d = sMainDeposit.raw_get_unchecked(c);
            Cell& cell = grid.raw_get_unchecked(c);
            cell.NP = d.NP;
            cell.UP = d.UP;
        }
    }
    set_boundary_conditions("on_set_boundary_UP");

    // 2. Apply density threshold (floor) using raw weights.
    // Compares grid.NP with (dens_cutoff * cell_volume).
    // This ensures we don't have zero density for the upcoming Ohm's law calculations.
    set_threshold(grid);

    // 3. Normalize NP: convert accumulated weights into physical density.
    // This divides grid.NP by cell_volume, turning 2.98 into 1.0 (or 0.44 into 0.15).
    // After this call, grid.NP is ready for Ohm's law and saving to disk.
    normalize_NP(grid, grid);

    // 4. Set final boundary conditions for normalized density.
    set_boundary_conditions("on_set_boundary_NP");
}

/**
 * Normalizes ion fluid properties for a specific particle group grid
 */
void finalize_group_grid(Grid& grid, DensityGrid& dg_group, const std::string& group_name)
{
    print_tm("finalize_group_grid: " + group_name);

    // 1. Calculate ion velocities (UP) for the group using raw weights.
    set_grid_UP(grid, dg_group);
    set_boundary_conditions("on_set_boundary_group_UP", dg_group);

    // Note: Group grids do not need thresholding as they are for diagnostics only.

    // 2. Normalize NP: convert accumulated group weights into physical density.
    normalize_NP(grid, dg_group);

    // 3. Set boundary conditions for normalized group density via Lua.
    set_boundary_conditions("on_set_boundary_group_NP", dg_group);
}


/*
Simulation cycle

// 1. Magnetic field predictor (B: n -> n+1/2)
calc_magnetic_field_half_time(grid);
set_boundary_conditions("on_set_boundary_MF");

// 2. Initial resistivity update (eta: n)
update_spitzer_coefficients(grid); 

// 3. Electron Temperature update (Te: n -> n+1)
PIC::HeatSolver::solve(grid);
set_boundary_conditions("on_set_boundary_Te");

// 4. Final resistivity update (eta: n+1)
update_spitzer_coefficients(grid); 

// 5. Electron velocity (Ue: n+1/2)
calc_electrons_velocity(grid);
set_boundary_conditions("on_set_boundary_UE");

// 6. Electric field (Ohm's Law: E n+1/2)
// Now uses updated Te and eta!
calc_electric_field(grid);
set_boundary_conditions("on_set_boundary_EF");

// 7. Particle push (V: n-1/2 -> n+1/2, R: n -> n+1/2)
for (auto& dg : sDensity_grids) dg.reset_current();
move_particles_half_time(sDensity_grids, grid, particles, ParticleGroups::all_particles_name);

// 8. Accumulate data to the main grid: set grid NP and UP arrays.
collect_to_main_grid(grid, sDensity_grids);

// 9: Diagnostic output for specific groups

// 10: Magnetic field corrector (B: n+1/2 -> n+1)
   calc_magnetic_field_half_time(grid);

// 11: Final position update (R: n+1/2 -> n+1): move particles to the final position for the current time step
move_particles_full_time(grid, particles, ParticleGroups::all_particles_name);
*/
// Stops the run on the first non-finite B or E anywhere in the grid, before
// it reaches the particles. (Checking one cell missed blow-ups elsewhere.)
void check_finite_fields(const Grid& grid, const char* stage)
{
    const index_t n = grid.raw_size();
    index_t bad = 0;
#pragma omp parallel for reduction(+: bad)
    for (index_t c = 0; c < n; ++c)
    {
        const Cell& cell = grid.raw_get_unchecked(c);
        const bool finite = std::isfinite(cell.E.x) && std::isfinite(cell.E.y) && std::isfinite(cell.E.z)
                         && std::isfinite(cell.B.x) && std::isfinite(cell.B.y) && std::isfinite(cell.B.z);
        bad += finite ? 0 : 1;
    }

    if (bad != 0)
    {
        throw std::domain_error(fmt::format("Step {}: {} cells with non-finite E or B after {}.",
                                            Config::current_time_step(), bad, stage));
    }
}

namespace
{

// The ion moments (NP, UP) of the last two deposits, for the time-centred
// push: Ohm's law at time n needs them at n, the deposits are at half steps.
class IonMomentHistory
{
public:
    // Called at the start of step n, the grid holding the deposit of n-1/2:
    // keeps it and, once the deposit of n-3/2 is known, puts the moments at
    // n in the grid, 3/2 of n-1/2 less 1/2 of n-3/2. Step 1 (the initial
    // deposit, at time 0) and step 2 (deposits at 0 and 1/2) keep the
    // grid's moments. NP stays no lower than the smaller of the two
    // deposits, so the density floor and vacuum cells stay as they were.
    void extrapolate(Grid& grid)
    {
        const index_t n = grid.raw_size();
        std::swap(np_[0], np_[1]);
        std::swap(up_[0], up_[1]);
        np_[1].resize(n);
        up_[1].resize(n);
        const bool ready = (++stored_ >= 3);
        std::vector<double>& np_old = np_[0];
        std::vector<double>& np_new = np_[1];
        std::vector<DblVector>& up_old = up_[0];
        std::vector<DblVector>& up_new = up_[1];
#pragma omp parallel for
        for (index_t c = 0; c < n; ++c)
        {
            Cell& cell = grid.raw_get_unchecked(c);
            np_new[c] = cell.NP;
            up_new[c] = cell.UP;
            if (ready)
            {
                cell.NP = std::max(1.5*np_new[c] - 0.5*np_old[c], std::min(np_new[c], np_old[c]));
                cell.UP = 1.5*up_new[c] - 0.5*up_old[c];
            }
        }
    }

private:
    std::vector<double> np_[2];       // [0] = n-3/2, [1] = n-1/2
    std::vector<DblVector> up_[2];
    int stored_ = 0;
};

// The grids and the particles of the save steps; dg_group is the scratch
// grid of the group deposits.
void save_step_diagnostics(Grid& grid, const Particles& particles,
                           vector<DensityGrid>& perThreadDensityGrid, DensityGrid& dg_group)
{
    if (!Config::is_on_save_step()) return;

    ParticleGroups part_groups;
    for (const std::string& group_name : part_groups.group_names())
    {
        // The whole population is saved from the main grid below.
        if (group_name == ParticleGroups::all_particles_name) continue;

        // Reset the thread-local buffers for this group
        for (auto& dg : perThreadDensityGrid) dg.reset_current();

        const int group_id = ParticleGroups::get_id_by_name(group_name);

        const index_t num = particles.size();
        #pragma omp parallel for
        for (index_t p = 0; p < num; ++p)
        {
            const Particle& particle = particles[p];
            // dr = 0: a snapshot of the group at the particles' positions.
            if (particle.group_id == group_id && !particle.inactive)
                scatter_particle(particle, perThreadDensityGrid[omp_get_thread_num()], DblVector(0, 0, 0));
        }

        // Collect the group deposit and finalize its fluid moments
        collect_to_density_grid(dg_group, perThreadDensityGrid);
        finalize_group_grid(grid, dg_group, group_name);
        save_grid(grid, dg_group, group_name);
    }

    save_particles(grid, particles);
    save_grid(grid, grid, ParticleGroups::all_particles_name);
}

} // namespace

void simulate(Grid& grid, Particles& particles)
{
    std::cout << "\n\nOpenPIC: Simulation started ...\n\n";

    const int max_threads = omp_get_max_threads();
    index_t steps_num = Config::time_steps();

    // Smoke runs: OPIC_MAX_STEPS caps the run whatever the script set
    // (sim/lib/plasma.steps applies the same cap on the Lua side).
    if (const char* s = std::getenv("OPIC_MAX_STEPS"))
    {
        const long long cap = std::atoll(s);
        if (cap > 0 && index_t(cap) < steps_num)
        {
            std::cout << "OPIC_MAX_STEPS = " << cap << ": run shortened from " << steps_num << " steps\n";
            steps_num = index_t(cap);
        }
    }

    omp_set_dynamic(0);
    omp_set_num_threads(max_threads);

    // Isothermal electrons: every cell carries Te, for the output and for
    // the Spitzer resistivity.
    if (Config::parameters().Te_isothermal > 0.0)
    {
        const double Te_iso = Config::parameters().Te_isothermal;
        for (index_t i = 0; i < grid.size_x(); ++i)
        for (index_t j = 0; j < grid.size_y(); ++j)
        for (index_t k = 0; k < grid.size_z(); ++k)
            grid(i, j, k).Te = Te_iso;
    }

    // Periodic axes: the ghost layers of the initial fields are images too.
    set_boundary_grid(&grid);
    if (any_periodic())
        periodic_fill(grid);

    // 0. Scatter NP and UP at t=0
    print_tm("scatter NP and UP at t=0");

    vector<DensityGrid> perThreadDensityGrid(max_threads, DensityGrid(grid.size_x(), grid.size_y(), grid.size_z(), grid.step()));
    const index_t initial_num = particles.size();
    #pragma omp parallel for
    for (index_t p = 0; p < initial_num; ++p)
    {
        // Scatter initial particle positions without displacement.
        // Particles outside the domain or in absorbing cells are retired here.
        if (is_particle_can_scatter(particles, p, grid, DblVector(0, 0, 0)))
            scatter_particle(particles[p], perThreadDensityGrid[omp_get_thread_num()], DblVector(0, 0, 0), &grid);
    }

    // Save Step 0 global state
    print_tm("Step 0: Save initial state");
    collect_to_main_grid(grid, perThreadDensityGrid);
    finalize_main_grid(grid);
    save_particles(grid, particles);
    save_grid(grid, grid, ParticleGroups::all_particles_name);
     
    // Grid for the particle group (NP an UP)
    DensityGrid dg_group(grid.size_x(), grid.size_y(), grid.size_z(), grid.step());

    ParticleGroups part_groups;
    for (const std::string& group_name : part_groups.group_names())
    {
        if (group_name == ParticleGroups::all_particles_name) continue;

        // Clear thread-local buffers
        for (auto& dg : perThreadDensityGrid) dg.reset_current();

        const int group_id = ParticleGroups::get_id_by_name(group_name);

        const index_t num = particles.size();
        #pragma omp parallel for
        for (index_t p = 0; p < num; ++p)
        {
            const Particle& particle = particles[p];
            if (particle.group_id == group_id && !particle.inactive)
                scatter_particle(particle, perThreadDensityGrid[omp_get_thread_num()], DblVector(0, 0, 0));
        }

        // Collect and finalize group grid
        collect_to_density_grid(dg_group, perThreadDensityGrid);
        finalize_group_grid(grid, dg_group, group_name);

        // Save Step 0 group state
        save_grid(grid, dg_group, group_name);
    }

    // Save Step 0 global state
    //save_particles(grid, particles);
    //save_grid(grid, grid, ParticleGroups::all_particles_name);

    const bool centered = Config::parameters().time_centered_push;
    IonMomentHistory history;

    // Main time-stepping loop 
    for (index_t step = 1; step <= steps_num; ++step)
    {
        Config::set_current_time_step(step);
        std::cout << "\nStep " << step << " of " << steps_num << std::endl;

        call_lua_function("on_iteration_begin");

        if (centered)
        {
            // Time-centred push (pic_parameters.time_centered_push): the ions
            // are pushed from v^{n-1/2} to v^{n+1/2} with B^n and the E^n of
            // Ohm's law, its ion moments extrapolated from n-3/2 and n-1/2 to
            // n; Faraday's law then takes B from n to n+1 with the moments of
            // n+1/2 just deposited. The legacy loop below pushes with B^{n+1/2}
            // and the moments of n-1/2, a first-order error that damps the
            // L-polarized waves and drives the R-polarized ones at a rate
            // proportional to tau (WAVE_DISPERSION).

            // --- Ion moments at n: NP, UP of n-1/2 extrapolated ---
            history.extrapolate(grid);

            // --- E^n from B^n (Ue, resistivity, Ohm's law) ---
            calc_electrons_velocity(grid);
            set_boundary_conditions("on_set_boundary_UE");
            if (Config::parameters().resistivity > 0.0 || Config::parameters().body_resistivity > 0.0
                || Config::parameters().wall_resistivity > 0.0
                || Config::parameters().open_resistivity > 0.0)
            {
                update_spitzer_coefficients(grid);
            }
            calc_electric_field(grid);
            check_finite_fields(grid, "calc_electric_field");
            set_boundary_conditions("on_set_boundary_EF");

            // --- Push (V: n-1/2 -> n+1/2, R: n -> n+1/2) and deposit (moments n+1/2) ---
            for (auto& dg : perThreadDensityGrid) dg.reset_current();
            move_particles_half_time(perThreadDensityGrid, grid, particles, ParticleGroups::all_particles_name);
            collect_to_main_grid(grid, perThreadDensityGrid);
            if (step % 10 == 0 && Config::use_filtering())
            {
                filter_sources(sMainDeposit);
            }
            finalize_main_grid(grid);

            save_step_diagnostics(grid, particles, perThreadDensityGrid, dg_group);

            // --- B: n -> n+1 with the moments of n+1/2 ---
            for (int half = 0; half < 2; ++half)
            {
                // The explicit step uses the E in the grid: recompute it
                // from the current B and the new moments.
                if (Config::parameters().field_substeps <= 0)
                    electric_field_of_B(grid);
                advance_B_half_step(grid);
            }
        }
        else
        {
            // --- STEP 1: Magnetic field predictor (B: n -> n+1/2) ---
            // Faraday's Law update for the first half-step.
            advance_B_half_step(grid);

            // --- STEP 2: Electron moments and velocity (Ue: n, Pe: n) ---
            // Calculate Ue: n based on CURRENT ion moments and B-field.
            // This ensures that adiabatic terms in thermodynamics use fresh velocity data.
            calc_electrons_velocity(grid);
            set_boundary_conditions("on_set_boundary_UE");

            // --- STEP 3: Initial resistivity and Joule heating sources ---
            // Uses Ue: n calculated above.
            // The resistivity enters Ohm's law through cell.eta, so it is set
            // from pic_parameters.resistivity (and Te when Spitzer_Te_ref > 0)
            // whenever a task gives one; with resistivity = 0 the cells keep the
            // eta the task script may have set itself.
            if (Config::parameters().resistivity > 0.0 || Config::parameters().body_resistivity > 0.0
                || Config::parameters().wall_resistivity > 0.0
                || Config::parameters().open_resistivity > 0.0)
            {
                update_spitzer_coefficients(grid);
            }
            // NEW apply_electron_thermodynamics(grid);

            // --- STEP 4: Electron Temperature Diffusion (Te: n -> n+1) ---
            // Solve the heat equation using the updated source terms.
            // NEW PIC::HeatSolver::solve(grid);
            // NEW set_boundary_conditions("on_set_boundary_Te");

            // Update Spitzer coefficients with the new temperature for the field solver.
            // NEW update_spitzer_coefficients(grid);

            /*????????????????????????????????????????????????????????????????????????????*/
            // --- STEP 2: Initial resistivity update (eta: n) and Calculates Joule heating
            //update_spitzer_coefficients(grid);
            //apply_electron_thermodynamics(grid);

            // --- STEP 3: Electron Temperature (Te: n -> n+1) ---
            // Solve the heat equation for electrons.
            //PIC::HeatSolver::solve(grid);
            //set_boundary_conditions("on_set_boundary_Te");

            // --- STEP 4: Final resistivity update (eta: n+1)
            //update_spitzer_coefficients(grid);

            // --- STEP 5: Electron moments and velocity (Ue: n, Pe: n) ---
            // Calculate Ue: n based on ion moments and B: n (before predictor).
            // Uses Ampere's Law: Ue = Ui - curl(B)/(4*pi*e*ne)
            //calc_electrons_velocity(grid);
            //set_boundary_conditions("on_set_boundary_UE");
            /*????????????????????????????????????????????????????????????????????????????*/

            // --- STEP 6: Electric field calculation (E: n+1/2)
            // Solve generalized Ohm's law using current magnetic field and electron dynamics
            calc_electric_field(grid);
            check_finite_fields(grid, "calc_electric_field");
            set_boundary_conditions("on_set_boundary_EF");

            // --- STEP 7: Particle push and scatter (V: n-1/2 -> n+1/2, R: n -> n+1/2) ---
            // Move particles using E: n+1/2 and B: n+1/2.
            // This fills thread-local buffers (density_grids) with data from all particles.
            for (auto& dg : perThreadDensityGrid) dg.reset_current();
            move_particles_half_time(perThreadDensityGrid, grid, particles, ParticleGroups::all_particles_name);

            // --- STEP 8: Accumulate data to the main grid ---
            // Move data from thread-local buffers to the global grid NP and UP arrays.
            collect_to_main_grid(grid, perThreadDensityGrid);

            // Post-process grid after all accumulations and filtering
            if (step % 10 == 0 && Config::use_filtering())
            {
                filter_sources(sMainDeposit);
            }
            finalize_main_grid(grid);

            // --- STEP 9: Diagnostic output ---
            save_step_diagnostics(grid, particles, perThreadDensityGrid, dg_group);

            // --- STEP 10: Magnetic field corrector (B: n+1/2 -> n+1) ---
            // Update magnetic field to the full time step
            advance_B_half_step(grid);

        }

        // --- STEP 11: Final position update (R: n+1/2 -> n+1) ---
        // Move particles to the final position for the current time step
        move_particles_full_time(grid, particles, ParticleGroups::all_particles_name);
        call_lua_function("on_particles_moved_full_time");

        // Debug dump of every z-layer (gridz_<k>_<step>.dat) for the first
        // OPIC_RAW_GRID_STEPS steps; off unless the variable is set.
        static const long raw_grid_steps = [] {
            const char* s = std::getenv("OPIC_RAW_GRID_STEPS");
            return s ? std::strtol(s, nullptr, 10) : 0L;
        }();
        if (static_cast<long>(PIC::Config::current_time_step()) < raw_grid_steps)
        {
            save_raw_grid(grid);
        }

        call_lua_function("on_iteration_end");
    }
}

} // namespace PIC
