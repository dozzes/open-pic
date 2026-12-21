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

#include "lua/use_lua.h"

#include <fmt/core.h>
#include <omp.h>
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

void push_particle_std(const Grid& grid, Particle& rp)
{
    DblVector Bp;
    gather_edge(grid, rp.r, &Cell::B, Bp);

    DblVector Ep;
    gather_face(grid, rp.r, &Cell::E, Ep);

    const ParticleGroups::ParticleGroup& part_group = ParticleGroups::get_group(rp.group_id);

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
    gather_face(grid, particle.r, &Cell::E, E);

    const ParticleGroups::ParticleGroup& part_group = ParticleGroups::get_group(particle.group_id);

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

void scatter_particle(const Particle& particle, DensityGrid& grid, const DblVector& dr)
{
    if (Config::scatter_alg() == PIC::Standard)
	{
        scatter_particle_std(particle, grid, dr);
    }
    else if (Config::scatter_alg() == PIC::Zigzag)
	{
        scatter_particle_zigzag(particle, grid, dr);
	}
}

namespace
{

void log_error(const char* msg)
{
    const int tid = omp_get_thread_num();
    const std::string log_file_name = fmt::format("opic_thread_{}_move_particles_half_time_err.log", tid);
    std::ofstream ofs_log(log_file_name.c_str(), std::ios_base::app);
    ofs_log << msg << std::endl;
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

                    const DblVector dr = Config::tau_2() * particle.v;

                    if (!check_particle_move(particle, grid, dr))
                    {
                        if (cfl_severity == PIC::Absorb)
                            particles.remove_later(p);  // absorb and continue
                        else
                            ++err_count;                // Stop: throw after the loop
                    }
                    else if (is_particle_can_scatter(particles, p, grid, dr))
                    {
                        scatter_particle(particle, density_grids[omp_get_thread_num()], dr);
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

    #pragma omp parallel for
    for (long p = 0; p < particles_num; ++p)
    {
        Particle& particle = particles[p];
        if ((move_all || group_id == particle.group_id ) &&
             is_particle_can_move(particles, p, grid))
        {
            particle.r += tau_2*particle.v;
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

// Spitzer resistivity: eta(Te) = eta_ref * (Te_ref / Te)^1.5
//
// eta_ref (= Config::resistivity) is the physical Spitzer value at Te_ref [s].
// The ratio form is dimensionally consistent: eta [s], Te_ref/Te [dimensionless].
// When Te_ref == 0 the scaling is disabled and eta = eta_ref everywhere.
//
// Cells below dens_cutoff have been filled artificially by set_threshold.
// Te is unphysical there and must be pinned to Te_ref to prevent runaway
// via dTe ~ eta * j^2 / NP with NP at its artificial minimum.
void update_spitzer_coefficients(Grid& grid)
{
    print_tm("update_spitzer_coefficients");

    const double base_eta  = Config::parameters().resistivity;
    const double Te_ref    = Config::parameters().Spitzer_Te_ref;
    const double eta_floor = 1e-10;
    const double eta_ceil  = base_eta * 100.0;

    const size_t total_cells = grid.raw_size();

#pragma omp parallel for
    for (long i = 0; i < (long)total_cells; ++i)
    {
        auto& cell = grid.raw_get(i);

        if (Te_ref > 0.0 && cell.Te > 1e-2)
            cell.eta = base_eta * std::pow(Te_ref / cell.Te, 1.5);
        else
            cell.eta = base_eta;

        // Pin vacuum cells to reference state.
        if (Te_ref > 0.0 && cell.NP < Config::dens_cutoff())
        {
            cell.Te  = Te_ref;
            cell.eta = base_eta;
        }

        if (cell.eta < eta_floor) cell.eta = eta_floor;
        if (cell.eta > eta_ceil)  cell.eta = eta_ceil;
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
        // skip them to avoid runaway Joule heating dTe ~ eta*j^2/NP.
        if (cell.NP < Config::dens_cutoff()) continue;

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

        // --- FACE X: Ex at (i, j+1/2, k+1/2) ---
        {
            const double ne_x      = 0.5 * (cell.NP + grid(kx - 1, ky, kz).NP);
            const double grad_Pe_x = k_B * (cell.NP * cell.Te
                                   - grid(kx - 1, ky, kz).NP * grid(kx - 1, ky, kz).Te) * inv_h;

            const double By_f = 0.5 * (cell.B.y + grid(kx, ky, kz + 1).B.y);
            const double Bz_f = 0.5 * (cell.B.z + grid(kx, ky + 1, kz).B.z);

            const double UEy_f = 0.25 * (cell.UE.y + grid(kx, ky + 1, kz).UE.y
                               + grid(kx - 1, ky, kz).UE.y + grid(kx - 1, ky + 1, kz).UE.y);
            const double UEz_f = 0.25 * (cell.UE.z + grid(kx, ky, kz + 1).UE.z
                               + grid(kx - 1, ky, kz).UE.z + grid(kx - 1, ky, kz + 1).UE.z);

            const double curl_Bx = ((grid(kx, ky + 1, kz).B.z - cell.B.z)
                                  - (grid(kx, ky, kz + 1).B.y - cell.B.y)) * inv_h;
            const double eta_f   = 0.5 * (cell.eta + grid(kx - 1, ky, kz).eta);

            cell.E.x = (ne_x > Config::dens_cutoff())
                ? (UEz_f * By_f - UEy_f * Bz_f) * inv_c
                  - grad_Pe_x / (e_charge * ne_x)
                  + eta_f * c_4pi * curl_Bx
                : 0.0;
        }

        // --- FACE Y: Ey at (i+1/2, j, k+1/2) ---
        {
            const double ne_y      = 0.5 * (cell.NP + grid(kx, ky - 1, kz).NP);
            const double grad_Pe_y = k_B * (cell.NP * cell.Te
                                   - grid(kx, ky - 1, kz).NP * grid(kx, ky - 1, kz).Te) * inv_h;

            const double Bz_f = 0.5 * (cell.B.z + grid(kx + 1, ky, kz).B.z);
            const double Bx_f = 0.5 * (cell.B.x + grid(kx, ky, kz + 1).B.x);

            const double UEx_f = 0.25 * (cell.UE.x + grid(kx + 1, ky, kz).UE.x
                               + grid(kx, ky - 1, kz).UE.x + grid(kx + 1, ky - 1, kz).UE.x);
            const double UEz_f = 0.25 * (cell.UE.z + grid(kx, ky, kz + 1).UE.z
                               + grid(kx, ky - 1, kz).UE.z + grid(kx, ky - 1, kz + 1).UE.z);

            const double curl_By = ((grid(kx, ky, kz + 1).B.x - cell.B.x)
                                  - (grid(kx + 1, ky, kz).B.z - cell.B.z)) * inv_h;
            const double eta_f   = 0.5 * (cell.eta + grid(kx, ky - 1, kz).eta);

            cell.E.y = (ne_y > Config::dens_cutoff())
                ? (UEx_f * Bz_f - UEz_f * Bx_f) * inv_c
                  - grad_Pe_y / (e_charge * ne_y)
                  + eta_f * c_4pi * curl_By
                : 0.0;
        }

        // --- FACE Z: Ez at (i+1/2, j+1/2, k) ---
        {
            const double ne_z      = 0.5 * (cell.NP + grid(kx, ky, kz - 1).NP);
            const double grad_Pe_z = k_B * (cell.NP * cell.Te
                                   - grid(kx, ky, kz - 1).NP * grid(kx, ky, kz - 1).Te) * inv_h;

            const double Bx_f = 0.5 * (cell.B.x + grid(kx, ky + 1, kz).B.x);
            const double By_f = 0.5 * (cell.B.y + grid(kx + 1, ky, kz).B.y);

            const double UEx_f = 0.25 * (cell.UE.x + grid(kx + 1, ky, kz).UE.x
                               + grid(kx, ky, kz - 1).UE.x + grid(kx + 1, ky, kz - 1).UE.x);
            const double UEy_f = 0.25 * (cell.UE.y + grid(kx, ky + 1, kz).UE.y
                               + grid(kx, ky, kz - 1).UE.y + grid(kx, ky + 1, kz - 1).UE.y);

            const double curl_Bz = ((grid(kx + 1, ky, kz).B.y - cell.B.y)
                                  - (grid(kx, ky + 1, kz).B.x - cell.B.x)) * inv_h;
            const double eta_f   = 0.5 * (cell.eta + grid(kx, ky, kz - 1).eta);

            cell.E.z = (ne_z > Config::dens_cutoff())
                ? (UEy_f * Bx_f - UEx_f * By_f) * inv_c
                  - grad_Pe_z / (e_charge * ne_z)
                  + eta_f * c_4pi * curl_Bz
                : 0.0;
        }
    }
}


template <class DensityGridType>
void set_grid_UP(const Grid& grid, DensityGridType& dg_group)
{
    print_tm("set_grid_UP");

    double NP = 0.0;
    const index_t m = 1;

    for (index_t i = m; i != (grid.size_x() - m); ++i)
    for (index_t j = m; j != (grid.size_y() - m); ++j)
    for (index_t k = m; k != (grid.size_z() - m); ++k)
    {
        auto& dn = dg_group(i, j, k);

        // NP for UPx (interpolated between centers to the X-edge)
        NP = 0.5 * (dn.NP + dg_group(i - 1, j, k).NP);
        dn.UP.x = (NP > 1.0e-6) ? (dn.UP.x / NP) : 0.0;

        // NP for UPy (interpolated between centers to the Y-edge)
        NP = 0.5 * (dn.NP + dg_group(i, j - 1, k).NP);
        dn.UP.y = (NP > 1.0e-6) ? (dn.UP.y / NP) : 0.0;

        // NP for UPz (interpolated between centers to the Z-edge)
        NP = 0.5 * (dn.NP + dg_group(i, j, k - 1).NP);
        dn.UP.z = (NP > 1.0e-6) ? (dn.UP.z / NP) : 0.0;
    }
}

template <class DensityGridType>
void normalize_NP(const Grid& grid, DensityGridType& dg_group)
{
    print_tm("normalize_NP");

    const double cell_volume = grid.cell_volume();

    for (index_t i = 0; i != grid.size_x(); ++i)
    for (index_t j = 0; j != grid.size_y(); ++j)
    for (index_t k = 0; k != grid.size_z(); ++k)
    {
        dg_group(i,j,k).NP /= cell_volume;
    }
}

void local_Alfven_CFL(Grid& grid, index_t i, index_t j, index_t k)
{
    print_tm("local_Alfven_CFL");

    Cell& cell = grid(i,j,k);

    const double h = grid.step();
    DblVector vec_to_point((i + 0.5) * h, (j + 0.5) * h, (k + 0.5) * h);
    DblVector vec_B;
    gather_edge(grid, vec_to_point, &Cell::B, vec_B);
    const double B = vec_B.abs();

    const double mp = ParticleGroups::max_mp()*PIC::Constants::mp();
    const double pi = Constants::pi();
    const double tau_2 = Config::tau_2();

    const double min_dens = 1.5*B*B*tau_2*tau_2/(4*pi*h*h*mp);
    const double cell_volume = grid.cell_volume();

    // At this stage grid stores NP*cell_volume
    if (cell.NP < min_dens*cell_volume)
    {
        PIC::Config::logger() << "\nlocal_Alfven_CFL:"
                              << "(i,j,k) = (" << i << "," << j << "," << k << ")"
                              << " cell.NP = " << cell.NP
                              << " min_dens = " << min_dens
                              << std::endl;

        cell.NP = min_dens*cell_volume;
    }
}

void backgr_fracture(Grid& grid, index_t i, index_t j, index_t k)
{
    Cell& cell = grid(i,j,k);
    const double dens_cutoff = Config::dens_cutoff();
    const double cell_volume = grid.cell_volume();

    // At this stage grid stores NP*cell_volume
    // Comparing Weight vs (Density * Volume) - this is correct!
    if (cell.NP < dens_cutoff * cell_volume)
    {
        Config::logger() << "time step = " << Config::current_time_step()
                         << ": backgr_fracture: "
                         << "(i,j,k) = (" << i << "," << j << "," << k << ")"
                         << " cell.NP = " << cell.NP / grid.cell_volume()
                         << " dens_cutoff = " << dens_cutoff
                         << std::endl;

        cell.NP = dens_cutoff * cell_volume;
    }
}

void grid_threshold(Grid& grid, index_t i, index_t j, index_t k)
{
    if (Config::grid_threshold() == Local_CFL)
    {
        local_Alfven_CFL(grid, i, j, k);
    }
    else
    {
        backgr_fracture(grid, i, j, k);
    }
}

void set_threshold(Grid& grid)
{
    print_tm("set_threshold");

    // At this stage grid stores NP*grid.cell_volume()
    for (index_t i = 1; i != grid.size_x()-1; ++i)
    for (index_t j = 1; j != grid.size_y()-1; ++j)
    for (index_t k = 1; k != grid.size_z()-1; ++k)
    {
        grid_threshold(grid, i, j, k);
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
        std::vector<DblVector> buffer_UP(std::max({ nx, ny, nz }));
        std::vector<double>    buffer_NP(std::max({ nx, ny, nz }));

        // --- PHASE 1: Smoothing along X-axis ---
#pragma omp for
        for (index_t j = 0; j < ny; ++j) {
            for (index_t k = 0; k < nz; ++k) {
                for (index_t i = 1; i < nx - 1; ++i) {
                    buffer_UP[i] = (grid(i - 1, j, k).UP + grid(i, j, k).UP * 2.0 + grid(i + 1, j, k).UP) * 0.25;
                    buffer_NP[i] = (grid(i - 1, j, k).NP + grid(i, j, k).NP * 2.0 + grid(i + 1, j, k).NP) * 0.25;
                }
                for (index_t i = 1; i < nx - 1; ++i) {
                    grid(i, j, k).UP = buffer_UP[i];
                    grid(i, j, k).NP = buffer_NP[i];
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
                }
                for (index_t j = 1; j < ny - 1; ++j) {
                    grid(i, j, k).UP = buffer_UP[j];
                    grid(i, j, k).NP = buffer_NP[j];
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
                }
                for (index_t k = 1; k < nz - 1; ++k) {
                    grid(i, j, k).UP = buffer_UP[k];
                    grid(i, j, k).NP = buffer_NP[k];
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
}

/**
 * Helper to collect densities from threads directly into the main Grid
 */
void collect_to_main_grid(Grid& target, const std::vector<DensityGrid>& densityGrids)
{
    print_tm("collect_to_main_grid");
    target.reset_current();
    target.add_current(densityGrids);
}

/**
 * Normalizes ion fluid properties for the main grid
 */
void finalize_main_grid(Grid& grid)
{
    print_tm("finalize_main_grid");

    // 1. Calculate ion velocities (UP) using raw weights.
    // At this stage, grid.NP contains the sum of particle weights (~2.98 for background).
    // Momentum divided by weight gives the correct physical velocity.
    set_grid_UP(grid, grid);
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
void simulate(Grid& grid, Particles& particles)
{
    std::cout << "\n\nOpenPIC: Simulation started ...\n\n";

    const int max_threads = omp_get_max_threads();
    const index_t steps_num = Config::time_steps();

    omp_set_dynamic(0);
    omp_set_num_threads(max_threads);

    // 0. Scatter NP and UP at t=0
    print_tm("scatter NP and UP at t=0");

    vector<DensityGrid> perThreadDensityGrid(max_threads, DensityGrid(grid.size_x(), grid.size_y(), grid.size_z(), grid.step()));
    #pragma omp parallel for
    for (index_t p = 0; p < particles.size(); ++p)
    {
        const int thread_num = omp_get_thread_num();
        // Scatter initial particle positions without displacement
		Particle& particle = particles[p];
        scatter_particle(particle, perThreadDensityGrid[thread_num], DblVector(0, 0, 0));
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

        #pragma omp parallel for
        for (index_t p = 0; p < (index_t)particles.size(); ++p) {
			Particle& particle = particles[p];
            if (particle.group_id == group_id)
			{
                const int tid = omp_get_thread_num();
                scatter_particle(particles[p], perThreadDensityGrid[tid], DblVector(0, 0, 0));
            }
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

    // Main time-stepping loop 
    for (index_t step = 1; step <= steps_num; ++step)
    {
        Config::set_current_time_step(step);
        std::cout << "\nStep " << step << " of " << steps_num << std::endl;

        // --- STEP 1: Magnetic field predictor (B: n -> n+1/2) ---
        // Faraday's Law update for the first half-step.
        call_lua_function("on_iteration_begin");
        calc_magnetic_field_half_time(grid);
        set_boundary_conditions("on_set_boundary_MF");

        // --- STEP 2: Electron moments and velocity (Ue: n, Pe: n) ---
        // Calculate Ue: n based on CURRENT ion moments and B-field.
        // This ensures that adiabatic terms in thermodynamics use fresh velocity data.
        calc_electrons_velocity(grid);
        set_boundary_conditions("on_set_boundary_UE");

        // --- STEP 3: Initial resistivity and Joule heating sources ---
        // Uses Ue: n calculated above.
        // NEW update_spitzer_coefficients(grid);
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
        if (std::isnan(grid(10, 10, 10).E.x))
        {
            std::cout << "CRITICAL: Electric field is NAN before particle push!" << std::endl;
        }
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
            filter_sources(grid);
        }
        finalize_main_grid(grid);

        // --- STEP 9: Diagnostic output for specific groups ---
        if (Config::is_on_save_step())
        {
            ParticleGroups part_groups;
            for (const std::string& group_name : part_groups.group_names())
            {
                // Reset temporary grid and thread-local buffers for this group
                for (auto& dg : perThreadDensityGrid) dg.reset_current();

                const int group_id = ParticleGroups::get_id_by_name(group_name);

                #pragma omp parallel for
                for (index_t p = 0; p < (index_t)particles.size(); ++p)
                {
                    Particle& particle = particles[p];
                    if (particle.group_id == group_id)
                    {
                        const int tid = omp_get_thread_num();
                        // dr = 0 because particles are already at their new positions.
                        // We just perform a snapshot scatter for this specific group.
                        scatter_particle(particles[p], perThreadDensityGrid[tid], DblVector(0, 0, 0));
                    }
                }

                // Collect group-specific data and finalize its fluid moments
                collect_to_density_grid(dg_group, perThreadDensityGrid);
                finalize_group_grid(grid, dg_group, group_name);

                // Save individual group diagnostics to disk
                save_grid(grid, dg_group, group_name);
            }
        }

        if (Config::is_on_save_step())
        {
            save_particles(grid, particles);
            save_grid(grid, grid, ParticleGroups::all_particles_name);
        }

        // --- STEP 10: Magnetic field corrector (B: n+1/2 -> n+1) ---
        // Update magnetic field to the full time step
        calc_magnetic_field_half_time(grid);
        set_boundary_conditions("on_set_boundary_MF");

        // --- STEP 11: Final position update (R: n+1/2 -> n+1) ---
        // Move particles to the final position for the current time step
        move_particles_full_time(grid, particles, ParticleGroups::all_particles_name);
        call_lua_function("on_particles_moved_full_time");

        if (PIC::Config::current_time_step() < 10)
        {
            save_raw_grid(grid);
        }

        call_lua_function("on_iteration_end");
    }
}

} // namespace PIC
