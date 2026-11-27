#ifndef FINITE_TEMP_RELAXER_SOLVER_H_
#define FINITE_TEMP_RELAXER_SOLVER_H_

#include <cstddef>
#include <memory>
#include <set>
#include <string>
#include <vector>
#include "compactification.h"

struct RelaxerParams
{
    int n_gridpoints = 257;
    double rbar_min = 0.0;
    double rbar_max = 1.0;

    double G = 1.0;
    double mu = 1.0;
    double lambda = 0.0;
    bool solitonic = false;
    double sigma_scale = 1.0;

    double sigma_central = 0.08;
    double alpha_central = 1.0;
    double mu_chem_infty = 0.85;

    bool use_shooting_seed = true;
    double seed_R = 40.0;
    int seed_n_gridpoints = 2001;
    int seed_eigen = 0;
    double seed_frequency_guess = 0.85;
    double seed_freq_epsilon = 1e-10;
    double seed_r_match_fac = 0.75;

    double temperature_target = 0.0;
    double temperature_step = 0.0;
    bool force_continue = false;
    bool first_thermalized_only = false;
    bool use_suppression_factor = true;
    double cutoff_percent = 99.0;
    int decay_exponent = 10;
    double cph_epsilon = 1e-8;
    double pressure_interp_power = 1.0;

    double omega_target = 0.885;
    double omega_step = 0.001;
    double charge_step = 1e-4;
    double sigma_jump_on_fail = 5.0;
    bool increment_omega = false;
    int num_models = 100;

    std::vector<double> hi_sigma_vals;
    std::vector<double> lo_sigma_vals;
    double resolution_factor = 1.0;

    int max_newton_iterations = 16;
    double newton_tolerance = 1e-10;
    double jacobian_fd_step = 1e-6;
    double line_search_shrink = 0.5;
    double line_search_min_step = 1e-4;
    int solver_mode = 0;
    bool qball_mode = false;

    std::string output_profile = "profile.dat";
};

struct RelaxerState
{
    std::vector<double> rbar;
    std::vector<double> sigma;
    std::vector<double> eta;
    std::vector<double> alpha;
    std::vector<double> Xs;
    std::vector<double> omega;
    std::vector<double> rho;
};

class FiniteTempRelaxer
{
public:
    FiniteTempRelaxer(std::shared_ptr<Compactification> comp = nullptr)
        : compactification_(comp ? comp : std::make_shared<StandardCompactification>()) {}

    struct ThermoConjugates
    {
        double s = 0.0;
        double n = 0.0;
        double F = 0.0;
        double Upsilon = 0.0;
    };

    void read_parameters(bool quiet = false);
    bool run(bool quiet = false);
    void write_profile(const std::string& filename = "finite_temp_profile.dat") const;
    void refine_grid(double res_factor);

private:
    std::shared_ptr<Compactification> compactification_;
    enum class SolverMode
    {
        DenseLegacy = 0,
        BlockBanded = 1,
    };

    struct Residuals
    {
        std::vector<double> sigma;
        std::vector<double> eta;
        std::vector<double> alpha;
        std::vector<double> Xs;
        std::vector<double> omega;
        std::vector<double> rho;
    };

    RelaxerParams p_{};
    RelaxerState state_{};
    double current_temperature_ = 0.0;
    double r_cutoff_ = 0.0;
    int last_newton_iterations_ = 0;
    double last_residual_norm_ = 0.0;
    double target_particle_number_ = 0.0;
    double last_saved_sigma0_ = 0.0;
    double last_sigma_step_ = 0.0;
    std::set<double> crossed_hi_sigma_thresholds_;
    std::set<double> crossed_lo_sigma_thresholds_;

    void build_grid();
    void initialize_seed();
    void enforce_boundary_values();
    void append_model_summary(const std::string& filename) const;

    double metric_mass(double r, double Xs) const;
    double asymptotic_mass() const;
    double radius_at_mass_fraction(double mass_fraction) const;
    double qball_total_energy() const;
    double particle_number() const;
    double particle_number_from_rho() const;
    size_t active_field_count() const;

    double areal_radius(double rbar) const;
    double potential(double sigma) const;
    double potential_of_sigma_sq(double sigma_sq) const;
    double d_potential_d_sigma2(double sigma) const;
    double ddV(double sigma_sq) const;
    double cph_sq(double sigma_sq, double Xi) const;
    double scalar_pressure_term(double sigma_sq, double X, double Xi) const;
    double thermal_pressure_term(double T, double mu_chem, double sigma_sq, double X, double Xi) const;
    double pressure_Pthermal(double T, double mu_chem, double sigma_sq, double X, double Xi, double r) const;
    double compute_suppression_factor(double r) const;
    ThermoConjugates conjugates_from_pressure(double T, double mu_chem, double sigma_sq, double X, double Xi, double r) const;
    ThermoConjugates conjugates_analytic(double T, double mu_chem, double sigma_sq, double X, double Xi, double r) const;

    double d1_rbar(const std::vector<double>& u, int i, double h) const;
    double d2_rbar(const std::vector<double>& u, int i, double h) const;
    double d1_r_from_rbar(double u_b, double rbar) const;
    double d2_r_from_rbar(double u_b, double u_bb, double rbar) const;

    double local_temperature(double alpha) const;

    std::vector<double> pack_state() const;
    void unpack_state(const std::vector<double>& x);
    std::vector<double> pack_state_interleaved() const;
    void unpack_state_interleaved(const std::vector<double>& x);

    Residuals compute_residuals() const;
    std::vector<double> pack_residual_vector(const Residuals& R) const;
    std::vector<double> pack_residual_vector_interleaved(const Residuals& R) const;

    double residual_norm(const Residuals& R) const;
    double vector_norm_inf(const std::vector<double>& v) const;

    void build_jacobian_fd(const std::vector<double>& x_base,
                           const std::vector<double>& r_base,
                           std::vector<double>& J) const;
    bool solve_linear_system(std::vector<double> A,
                             std::vector<double> b,
                             std::vector<double>& x) const;
    bool solve_banded_system(std::vector<double> A,
                             std::vector<double> b,
                             std::vector<double>& x,
                             size_t half_bandwidth) const;
    bool solve_compact_banded_system(std::vector<double> A,
                                     std::vector<double> b,
                                     std::vector<double>& x,
                                     size_t half_bandwidth) const;
    bool solve_bordered_banded_system(const std::vector<double>& J,
                                      const std::vector<double>& rhs,
                                      std::vector<double>& x) const;
    bool newton_solve_stage();

    std::vector<double> stage_targets(bool charge_mode, double start_value) const;
    bool shoot_for_sigma(double sigma0);

    // Diagnostic methods
    void print_field_diagnostics(const std::string& label) const;
    void print_residual_components(int index) const;
};

#endif // FINITE_TEMP_RELAXER_SOLVER_H_