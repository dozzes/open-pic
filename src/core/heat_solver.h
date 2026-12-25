#pragma once

#include "io/io_utilities.h"
#include "grid/grid.h"
#include "config/config.h"
#include <vector>
#include <algorithm>

namespace PIC {

    class HeatSolver {
    public:
        static void solve(Grid& grid) {
            print_tm("HeatSolver::solve");

            double chi_base = Config::electron_thermal_conductivity();
            if (chi_base <= 0.0) return;

            const double dt = Config::tau() / 3.0;
            const double h = grid.step();
            const double coeff = (chi_base * dt) / (h * h);

            const int nx = (int)grid.size_x();
            const int ny = (int)grid.size_y();
            const int nz = (int)grid.size_z();

            // 1. Snapshot of thermal conductivity with vacuum-cell protection.
            std::vector<double> chi_snap((size_t)nx * ny * nz);
            const double dens_cutoff = Config::dens_cutoff();
#pragma omp parallel for collapse(3) schedule(static)
            for (int ix = 0; ix < nx; ++ix) {
                for (int iy = 0; iy < ny; ++iy) {
                    for (int iz = 0; iz < nz; ++iz) {
                        const Cell& c = grid(ix, iy, iz);
                        // No plasma → no thermal conductivity.
                        // Using dens_cutoff (same floor as set_threshold) prevents
                        // heat diffusion into vacuum cells and Te runaway there.
                        if (c.NP < dens_cutoff) {
                            chi_snap[(ix * ny + iy) * nz + iz] = 0.0;
                        } else {
                            double local_chi = c.Te / (c.eta + 1e-12);
                            chi_snap[(ix * ny + iy) * nz + iz] = std::clamp(local_chi, 1e-6, 100.0);
                        }
                    }
                }
            }

            static long global_step = 0;
            global_step++;

            // Sweep direction alternates each step to suppress directional bias.
            bool flip = (global_step % 2 != 0);

            // Axis order also alternates each step.
            if (global_step % 2 == 0) {
                solve_sweep(grid, chi_snap, coeff, 0, flip);
                solve_sweep(grid, chi_snap, coeff, 1, flip);
                solve_sweep(grid, chi_snap, coeff, 2, flip);
            }
            else {
                solve_sweep(grid, chi_snap, coeff, 2, flip);
                solve_sweep(grid, chi_snap, coeff, 1, flip);
                solve_sweep(grid, chi_snap, coeff, 0, flip);
            }
        }

    private:
        // Implicit 1-D diffusion step on cells first..last of a line. The cells
        // just outside the range (first-1, last+1) keep their values and act
        // as Dirichlet neighbours, so the interior exchanges heat with the
        // boundary layer instead of treating the line ends as insulated.
        static void run_thomas(const std::vector<double>& chi, const std::vector<double>& T_old,
            std::vector<double>& T_new, int first, int last, double coeff) {
            if (last < first) return;

            const int K = last - first + 1;
            std::vector<double> p(K), q(K);

            // HARMONIC MEAN for chi at cell faces (ensures flux symmetry).
            auto get_chi_face = [&](int k1, int k2) {
                return 2.0 * (chi[k1] * chi[k2]) / (chi[k1] + chi[k2] + 1e-20);
                };

            if (K == 1) {
                const int k = first;
                const double ak = -coeff * get_chi_face(k - 1, k);
                const double ck = -coeff * get_chi_face(k, k + 1);
                const double bk = 1.0 - ak - ck;
                T_new[k] = (T_old[k] - ak * T_old[k - 1] - ck * T_old[k + 1]) / bk;
                return;
            }

            {
                const int k = first;
                const double ak = -coeff * get_chi_face(k - 1, k);
                const double ck = -coeff * get_chi_face(k, k + 1);
                const double bk = 1.0 - ak - ck;
                p[0] = -ck / bk;
                q[0] = (T_old[k] - ak * T_old[k - 1]) / bk;
            }

            for (int k = first + 1; k < last; ++k) {
                const int n = k - first;
                const double ak = -coeff * get_chi_face(k - 1, k);
                const double ck = -coeff * get_chi_face(k, k + 1);
                const double bk = 1.0 - ak - ck;
                const double m = bk + ak * p[n - 1];
                p[n] = -ck / m;
                q[n] = (T_old[k] - ak * q[n - 1]) / m;
            }

            {
                const int k = last;
                const int n = K - 1;
                const double ak = -coeff * get_chi_face(k - 1, k);
                const double ck = -coeff * get_chi_face(k, k + 1);
                const double bk = 1.0 - ak - ck;
                const double rhs = T_old[k] - ck * T_old[k + 1];
                T_new[k] = (rhs - ak * q[n - 1]) / (bk + ak * p[n - 1]);
            }

            for (int k = last - 1; k >= first; --k) {
                const int n = k - first;
                T_new[k] = p[n] * T_new[k + 1] + q[n];
            }
        }

        static void solve_sweep(Grid& grid, const std::vector<double>& chi_snap,
            double coeff, int dir, bool flip) {
            const int nx = (int)grid.size_x();
            const int ny = (int)grid.size_y();
            const int nz = (int)grid.size_z();

            int K_max, I_max, J_max;
            if (dir == 0) { K_max = nx; I_max = ny; J_max = nz; }
            else if (dir == 1) { K_max = ny; I_max = nx; J_max = nz; }
            else { K_max = nz; I_max = nx; J_max = ny; }

#pragma omp parallel
            {
                std::vector<double> chi_l(K_max), T_old(K_max), T_new(K_max);
#pragma omp for collapse(2) schedule(static)
                // Lines through the interior only: the two outer layers on each
                // side are boundary cells set by on_set_boundary_* callbacks.
                for (int i = 2; i < I_max - 2; ++i) {
                    for (int j = 2; j < J_max - 2; ++j) {
                        for (int k = 0; k < K_max; ++k) {
                            int ix, iy, iz;
                            if (dir == 0) { ix = k; iy = i; iz = j; }
                            else if (dir == 1) { ix = i; iy = k; iz = j; }
                            else { ix = i; iy = j; iz = k; }

                            T_old[k] = grid(ix, iy, iz).Te;
                            chi_l[k] = chi_snap[(ix * ny + iy) * nz + iz];
                        }

                        if (flip) {
                            std::reverse(chi_l.begin(), chi_l.end());
                            std::reverse(T_old.begin(), T_old.end());
                        }

                        T_new = T_old;
                        run_thomas(chi_l, T_old, T_new, 2, K_max - 3, coeff);

                        if (flip) {
                            std::reverse(T_new.begin(), T_new.end());
                        }

                        for (int k = 2; k < K_max - 2; ++k) {
                            int ix, iy, iz;
                            if (dir == 0) { ix = k; iy = i; iz = j; }
                            else if (dir == 1) { ix = i; iy = k; iz = j; }
                            else { ix = i; iy = j; iz = k; }
                            grid(ix, iy, iz).Te = std::max(T_new[k], 1e-4);
                        }
                    }
                }
            }
        }
    };
}