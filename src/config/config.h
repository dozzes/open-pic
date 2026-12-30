#pragma once

#include "util/opic_fwd.h"
#include "config/constants.h"

#include <string>
#include <iosfwd>

namespace PIC {

using namespace std;

enum ParticlePushAlg { Direct = 0, Boris};
enum ScatterAlg { Standard = 0, Zigzag };
enum GridThreshold { Min_Density = 0, Local_CFL};
enum CFLSeverity { Ignore, Absorb, Stop};

class Config
{
public:
    struct Parameters
    {
        Parameters();

        Parameters(const string& cfg_script_name_,
                   double h_,
                   double tau_,
                   double dens_cutoff_,
                   bool    use_filtering_,
                   index_t time_steps_,
                   index_t save_time_steps_,
                   index_t grid_size_x_,
                   index_t grid_size_y_,
                   index_t grid_size_z_,
                   index_t total_particles_num_,
                   bool   save_all_particles_,
                   bool   save_whole_grid_,
                   bool   save_grid_x_plains,
                   bool   save_grid_y_plains,
                   bool   save_grid_z_plains,
                   const string& os_name_,
                   index_t process_num_,
                   index_t process_rank_,
                   index_t current_time_step_,
                   double length_scale_,
                   double time_scale_,
                   double U_scale_,
                   double N_scale_,
                   double E_scale_,
                   double B_scale_,
                   ParticlePushAlg particl_push_alg_,
                   ScatterAlg scatter_alg_,
                   GridThreshold grid_threshold_,
                   double electron_thermal_conductivity,
                   CFLSeverity CFL_severity_);

        bool is_valid() const;

        string cfg_script_name;
        double h;               // spatial step
        double tau;             // time step
        double dens_cutoff;     // minimum possible value of grid NP (density cutoff value)
        bool use_filtering;
        index_t time_steps ;     // time steps number
        index_t save_time_steps; // save time steps number

        index_t grid_size_x;
        index_t grid_size_y;
        index_t grid_size_z;

        index_t total_particles_num;

        bool save_all_particles;
        bool save_whole_grid;
        bool save_grid_x_plains;
        bool save_grid_y_plains;
        bool save_grid_z_plains;
        // -1: save every level of the direction; >= 0: only this level.
        int save_grid_x_plain_index = -1;
        int save_grid_y_plain_index = -1;
        int save_grid_z_plain_index = -1;

        string os_name;
        index_t process_num;
        index_t process_rank;

        index_t current_time_step;

        double L_scale;
        double T_scale;
        double U_scale;
        double N_scale;
        double E_scale;
        double B_scale;

        ParticlePushAlg particle_push_alg;
        ScatterAlg scatter_alg;
        GridThreshold grid_threshold;
        double electron_thermal_conductivity;
        double resistivity;
        double Spitzer_Te_ref; // Reference temperature (K) at which resistivity is defined.
                               // eta(Te) = resistivity * (Spitzer_Te_ref / Te)^1.5
                               // Set to 0 to disable Spitzer scaling (constant resistivity).
        double Te_isothermal = 0.0;    // Isothermal electrons at this temperature (K):
                                       // grad(Pe)/(e n) = k_B Te grad(ln n)/e.
                                       // 0 = the per-cell Te map (cold unless set).
        double body_resistivity = 0.0; // Lower bound of eta in solid cells and in the
                                       // two layers of cells around them (0 = off).
        double wall_resistivity = 0.0; // Lower bound of eta in the three layers of cells
                                       // next to a reflecting wall (0 = off).
        double open_resistivity = 0.0; // Lower bound of eta in the three layers of cells
                                       // next to an open face (not periodic, not
                                       // reflecting; the zero-gradient copy of the
                                       // boundary callbacks) (0 = off).
        double hyper_resistivity = 0.0; // eta_h (s cm^2): E += -eta_h lap(J) on the faces
                                        // where n > dens_cutoff, i.e.
                                        // dB/dt = -(c^2 eta_h/4 pi) lap^2 B. It damps the
                                        // grid-scale modes as k^4 (the 2h modes along B
                                        // that the face-averaged Hall term leaves
                                        // undamped) and keeps div B. Explicit: with
                                        // D = c^2 eta_h/(4 pi), D (12/h^2)^2 dt < ~2.8 per
                                        // substep. 0 = off.
        bool momentum_conserving_E = false; // The ion push also takes off the mean convection
                                            // force <(v - U) x B> of the ions round each face
                                            // (see calc_electric_field), so these forces sum to
                                            // zero: exact transverse momentum in a 1D shock ramp.
                                            // Opt-in: the deposited mean is noisier.
        int field_substeps = 0;  // Faraday's law per half step: n > 0 = n RK4 substeps, E
                                 // recomputed from B at each stage with the ion moments held
                                 // (stable for omega tau/(2n) < 2.8); 0 = one RK4 step, with
                                 // the higher density floor of Local_CFL (local_Alfven_CFL):
                                 // use it near a body with a strong field.
        bool time_centered_push = true;  // Ions pushed with B^n and E^n (ion moments
                                         // extrapolated to n), then B from n to n+1
                                         // with the moments of n+1/2; false = the
                                         // legacy loop (push with B^{n+1/2} and the
                                         // moments of n-1/2: first order in tau, it
                                         // damps L waves and drives R waves).
        // Boundaries other than the Lua callbacks (see grid/boundary.h).
        // Periodic axis: the particle domain [h, (n-1) h) has period (n-2) h,
        // ghost layers 0 and n-1 copy layers n-2 and 1, particles wrap round
        // and deposit onto the periodic image. Reflecting side: a particle
        // crossing the domain face there is mirrored (specular reflection).
        bool periodic_x = false, periodic_y = false, periodic_z = false;
        bool reflect_x_low = false, reflect_x_high = false;
        bool reflect_y_low = false, reflect_y_high = false;
        bool reflect_z_low = false, reflect_z_high = false;
        // A flow leaves the box through the open high x side: the zero-gradient
        // copy there takes one layer more on the nodes (see grid/boundary.h).
        bool outflow_x_high = false;
        CFLSeverity CFL_severity;
    }; 

    static const string& cfg_script_name() { return params.cfg_script_name; }

    static void set_tau(double tau);
    static double tau() noexcept { return params.tau; }
    static double h() noexcept { return params.h; }
    static double inv_h() noexcept { return 1.0/params.h; }
    static double h_2() noexcept { return 0.5*h(); }
    static void set_dens_cutoff(double dens_cutoff); // min density (NP)
    static double dens_cutoff() { return params.dens_cutoff; }
    static void set_use_filtering(bool use_filtering) { params.use_filtering = use_filtering; }
    static bool use_filtering() { return params.use_filtering; }

    static double tau_2() noexcept { return (0.5*tau()); }
    static double tau_2h() noexcept { return (tau_2()/h()); }
    static double ctau_2() noexcept { return (0.5*Constants::c()*tau()); }
    static double ctau_h() noexcept { return (Constants::c()*tau()/h()); }
    static double ctau_2h() noexcept { return (0.5*ctau_h());}
    static double c_4pi_e_h() noexcept { return (Constants::c_4pi_e()/h()); }

    static index_t grid_size_x() noexcept { return params.grid_size_x; }
    static index_t grid_size_y() noexcept { return params.grid_size_y; }
    static index_t grid_size_z() noexcept { return params.grid_size_z; }

    static index_t total_particles_num() { return params.total_particles_num; }

    static bool save_all_particles() { return params.save_all_particles; }
    static bool save_whole_grid()    { return params.save_whole_grid; }
    static bool save_grid_x_plains() { return params.save_grid_x_plains; }
    static bool save_grid_y_plains() { return params.save_grid_y_plains; }
    static bool save_grid_z_plains() { return params.save_grid_z_plains; }
    static int save_grid_x_plain_index() { return params.save_grid_x_plain_index; }
    static int save_grid_y_plain_index() { return params.save_grid_y_plain_index; }
    static int save_grid_z_plain_index() { return params.save_grid_z_plain_index; }

    static string os_name()       { return params.os_name; }
    static index_t process_num()  { return params.process_num; }
    static index_t process_rank() { return params.process_rank; }

    static index_t time_steps()                          { return params.time_steps; } // time steps number
    static index_t save_time_steps()                     { return params.save_time_steps; } // save time steps number
    static index_t current_time_step()                   { return params.current_time_step; }
    static void   set_current_time_step(index_t time_step) { params.current_time_step = time_step; }
    static bool   is_on_save_step();
    static void   set_os_name();

    static double L_scale() { return params.L_scale; }
    static double T_scale() { return params.T_scale; }
    static double U_scale() { return params.U_scale; }
    static double N_scale() { return params.N_scale; }
    static double E_scale() { return params.E_scale; }
    static double B_scale() { return params.B_scale; }

    static void set_L_scale(double L_scale);
    static void set_T_scale(double T_scale);
    static void set_U_scale(double U_scale);
    static void set_N_scale(double N_scale);
    static void set_E_scale(double E_scale);
    static void set_B_scale(double B_scale);

    static void set_particle_push_alg(ParticlePushAlg alg) { params.particle_push_alg = alg; }
    static ParticlePushAlg particle_push_alg() { return params.particle_push_alg; }

    static void set_scatter_alg(ScatterAlg alg) { params.scatter_alg = alg; }
    static ScatterAlg scatter_alg() { return params.scatter_alg; }

    static void set_grid_threshold(GridThreshold gt) { params.grid_threshold = gt; }
    static GridThreshold grid_threshold() { return params.grid_threshold; }

    static void set_CFL_severity (CFLSeverity CFL_severity) { params.CFL_severity = CFL_severity; }
    static CFLSeverity CFL_severity() { return params.CFL_severity; }

    static void set_electron_thermal_conductivity(double electron_thermal_conductivity);
    static double electron_thermal_conductivity() noexcept { return params.electron_thermal_conductivity; }

    static Parameters& parameters() { return params; }

    static void to_stream(ostream& os);

    static ofstream& logger() { return ofs_log; }

private:
    static Parameters params;
    static ofstream& ofs_log;
};

ostream& operator<<(ostream& out, const Config::Parameters& params);

} // namespace PIC
