// This file is part of monofonIC (MUSIC2)
// Self-consistent finite-temperature & relative-velocity baryon-CDM LPT module
#pragma once

#include <array>
#include <cmath>
#include <complex>
#include <string>
#include <utility>
#include <vector>

#include <config_file.hh>
#include <general.hh>

namespace cosmology
{

/// Thread-safe, lock-free 1D natural cubic spline over strictly increasing x (with O(1) uniform-grid fast path, E5)
class ThreadSafeCubicSpline
{
private:
    std::vector<double> x_, y_, y2_, u_scratch_;
    bool uniform_ = false;
    double x0_ = 0.0;
    double inv_dx_ = 0.0;

public:
    ThreadSafeCubicSpline() = default;

    void set_data(const std::vector<double> &x, const std::vector<double> &y);
    void reset_y(const std::vector<double> &y);

    bool empty() const noexcept { return x_.empty(); }
    double xmin() const noexcept { return x_.front(); }
    double xmax() const noexcept { return x_.back(); }

    double eval(double xv) const noexcept;
    double deriv(double xv) const noexcept;
};

/// Input tables extracted from CLASS before free_class()
struct ClassThermoPerturbData
{
    double z_dec = 1060.0;
    double a_dec = 1.0 / 1061.0;
    double a_start = 0.01;
    double h = 0.6766;
    double Omega_b = 0.04897;
    double Omega_c = 0.26067;
    double T_cmb0 = 2.7255;
    double YHe = 0.2454;
    double A_s = 2.105e-9;
    double n_s = 0.9665;
    double k_pivot_Mpc = 0.05;
    double gamma_gas = 5.0 / 3.0;

    // Background & thermodynamics arrays sorted in strictly increasing ln(a)
    std::vector<double> lna_bg;
    std::vector<double> H_Mpc;       // H(a)/c in 1/Mpc
    std::vector<double> Tb_K;        // baryon temperature in K
    std::vector<double> xe;          // free electron fraction n_e / n_H
    std::vector<double> wb;          // k_B Tb / (mu m_H c^2) = c_iso^2 / c^2
    std::vector<double> cb2;         // adiabatic baryon sound speed^2 / c^2
    std::vector<double> dkappa_Mpc;  // a n_e sigma_T in 1/Mpc
    std::vector<double> R_gb;        // 4 rho_g / (3 rho_b)

    // Wavenumber grid from CLASS in 1/Mpc (strictly increasing)
    std::vector<double> k_Mpc;

    // Transfer functions (per unit primordial curvature, CLASS sign convention) at a_dec
    std::vector<double> dc_dec, tc_newt_dec;
    std::vector<double> db_dec, tb_newt_dec;
    std::vector<double> dg_dec, tg_newt_dec;

    // Reference CLASS transfer functions at a_start (perturbed_recombination = no)
    std::vector<double> dc_start_class, tc_newt_start_class;
    std::vector<double> db_start_class, tb_newt_start_class;
    std::vector<double> dg_start_class;

    // Time-sampled photon perturbations on lna_pt in [ln(a_dec), ln(a_start)] (size na x nk)
    std::vector<double> lna_pt;
    std::vector<std::vector<double>> dg_grid;      // [ia][ik]
    std::vector<std::vector<double>> tg_newt_grid; // [ia][ik]
    std::vector<std::vector<double>> tbc_newt_grid; // [ia][ik] theta_b - theta_c (gauge independent)
};

struct Mode1LPTStart
{
    std::complex<double> delta_c{0.0, 0.0};
    std::complex<double> delta_b{0.0, 0.0};
    std::complex<double> phi_c{0.0, 0.0};
    std::complex<double> phi_b{0.0, 0.0};
    std::complex<double> psi_vc{0.0, 0.0};
    std::complex<double> psi_vb{0.0, 0.0};
    std::complex<double> delta_T{0.0, 0.0};
    std::complex<double> delta_xe{0.0, 0.0};
    std::complex<double> delta_cs2{0.0, 0.0};
};

struct Mode1LPTQuad
{
    std::complex<double> phi_c{0.0, 0.0};
    std::complex<double> phi_b{0.0, 0.0};
    std::complex<double> pi_vb{0.0, 0.0}; // (D_tau phi_b^(1)) / calH in (Mpc/h)^2
    std::complex<double> delta_b{0.0, 0.0};
    std::complex<double> Dtau_db_over_H{0.0, 0.0};
    std::complex<double> delta_T{0.0, 0.0};
    std::complex<double> delta_mu_inv{0.0, 0.0};
    std::complex<double> delta_xe_eff{0.0, 0.0}; // perturbation of x_e / (1 + f_He + x_e)
    std::complex<double> delta_cs2{0.0, 0.0};
    std::complex<double> delta_g{0.0, 0.0};
};

struct QuadEpochCoeffs
{
    double a = 0.01;
    double lna = -4.6;
    double w_lna = 0.0;
    double H_Mpc = 0.0;
    double calH_Mpc = 0.0;
    double calH_hMpc = 0.0;
    double om_fac = 1.5;                 // 1.5 Omega_cb H0^2 / (a^3 H^2)
    double press_fac_hMpc2 = 0.0;        // wb(a) / calH_hMpc^2 in (Mpc/h)^2
    double gC_Tg_over_HTb = 0.0;         // (Gamma_C / H) * (T_gamma / T_b)
    double gC_over_H = 0.0;              // Gamma_C / H
    double Tg_over_Tb = 1.0;             // T_gamma / T_b
    double xe_mu_weight = 0.0;           // x_e / (1 + f_He + x_e)
};

class BaryonThermoLPTSolver
{
public:
    using Mat5c = std::array<std::array<std::complex<double>, 5>, 5>;
    using Mat53c = std::array<std::array<std::complex<double>, 3>, 5>;
    using Mat5r = std::array<std::array<double, 5>, 5>;
    using Mat53r = std::array<std::array<double, 3>, 5>;

    /// Real-valued counterpart of StepProp5 used when !use_streaming_ (2x smaller tables & blends, E4)
    struct StepProp5Real
    {
        Mat5r G{};
        std::array<Mat53r, 3> W{};
    };

    /// Exact step propagator for the 5-state 2LPT ODE across [x_{q-1}, x_q] (with x_{-1} = x_dec)
    /// using 3-point quadratic Lagrange interpolation in scale factor a on (a_{q-2}, a_{q-1}, a_q)
    /// (linear in a on the first sub-interval [a_dec, a_0], where W[0] = 0).
    /// Source columns s = 0, 1, 2 correspond to state rows (1, 3, 4) = (S_1, S_3, S_4).
    struct StepProp5
    {
        Mat5c G{};
        std::array<Mat53c, 3> W{};
    };

    /// Transverse 2-state [A, (D_tau A)/calH] step propagator across [x_{q-1}, x_q]
    struct TransStepProp
    {
        std::complex<double> G_AA{1.0, 0.0};
        std::complex<double> G_AB{0.0, 0.0};
        std::complex<double> G_BB{1.0, 0.0};
        std::array<std::complex<double>, 3> W_A{};
        std::array<std::complex<double>, 3> W_B{};
    };

    /// Homogeneous transverse propagator for [A, (D_tau A)/calH] from x_dec to x_start
    struct TransDecProp
    {
        std::complex<double> G_AA{1.0, 0.0};
        std::complex<double> G_AB{0.0, 0.0};
        std::complex<double> G_BB{1.0, 0.0};
    };

    /// Precomputed per-cell (k, mu) interpolation indices and weights (E3)
    struct KMuLookup
    {
        size_t ik0 = 0;
        size_t imu0 = 0;
        double k_hMpc = 0.0;
        double mu = 0.0;
        double tk = 0.0;
        double tmu = 0.0;
        bool conj_sign = false;
        bool valid = false;
    };

private:
    bool initialized_ = false;
    bool include_perturbed_recomb_ = true;
    bool include_2lpt_sound_speed_ = true;
    bool include_2lpt_drag_ = false;
    bool include_3lpt_ = false;
    bool use_streaming_ = false;
    bool use_mass_perturbations_ = true;
    bool dec_2lpt_baryon_growing_ = false; // legacy: start baryon 2LPT/3LPT at z_drag on the growing mode
    int n_quad_ = 8;
    int n_mu_ = 1; // 1 when isotropic, e.g. 17 on mu in [0, 1] when streaming

    double z_dec_ = 1060.0;
    double a_dec_ = 1.0 / 1061.0;
    double a_start_ = 0.01;
    double h_ = 0.6766;
    double Omega_b_ = 0.04897;
    double Omega_c_ = 0.26067;
    double Omega_cb_ = 0.30964;
    double f_b_ = 0.158;
    double f_c_ = 0.842;
    double T_cmb0_ = 2.7255;
    double YHe_ = 0.2454;
    double f_He_ = 0.0813;
    double A_s_ = 2.105e-9;
    double n_s_ = 0.9665;
    double tnorm_ = 1.0;
    double gamma_gas_ = 5.0 / 3.0;
    double H0_Mpc_ = 0.0;
    double n_H0_m3_ = 0.0;

    // Background values at a_start
    double Tb_start_K_ = 0.0;
    double xe_start_ = 0.0;
    double mu_start_ = 1.22;
    double wb_start_ = 0.0;
    double cb2_start_ = 0.0;
    double H_start_Mpc_ = 0.0;
    double H_start_kms_Mpc_ = 0.0;
    double u_start_kms2_ = 0.0;
    double cs_ad_start_kms_ = 0.0;
    double cs_iso_start_kms_ = 0.0;
    double k_jeans_start_Mpc_ = 0.0;
    double k_jeans_start_hMpc_ = 0.0;
    double k_filter_start_Mpc_ = 0.0;
    double k_filter_start_hMpc_ = 0.0;
    double k_mass_filter_Mpc_ = 0.0;
    double k_mass_filter_hMpc_ = 0.0;

    // Bulk streaming parameters
    double sigma_vbc_dec_kms_ = 0.0;
    double sigma_vbc_start_kms_ = 0.0;
    double vbc_dec_kms_ = 0.0;
    double vbc_start_kms_ = 0.0;
    std::array<double, 3> vbc_dir_{1.0, 0.0, 0.0};

    // Background splines in x = ln(a)
    ThreadSafeCubicSpline H_sp_, Tb_sp_, xe_sp_, wb_sp_, cb2_sp_, dkappa_sp_, Rgb_sp_;
    // sigma_vbc(a) / sigma_vbc(a_start) from CLASS: time dependence of the coherent streaming velocity
    ThreadSafeCubicSpline vshape_sp_;

    // Wavenumber & angle grids for precomputed LPT tables
    std::vector<double> lnk_grid_; // ln(k_Mpc)
    std::vector<double> mu_grid_;  // [0, ..., 1] of size n_mu_
    double kmin_Mpc_ = 1e-5;
    double kmax_Mpc_ = 1e3;
    double lnk_min_ = -11.5;
    double inv_dlnk_bucket_ = 0.0;
    static constexpr size_t N_LNK_BUCKETS = 256;
    std::array<size_t, N_LNK_BUCKETS> lnk_bucket_lo_{};
    std::array<size_t, N_LNK_BUCKETS> lnk_bucket_hi_{};

    // Isotropic k-only tables (size nk):
    std::vector<double> dbc_mass_amp_tab_;
    std::vector<double> phi_c_dec_amp_tab_;
    std::vector<double> phi_b_dec_amp_tab_;

    // (ik, imu) flattened tables of size nk * n_mu_:
    std::vector<Mode1LPTStart> start_tab_;
    std::vector<std::vector<Mode1LPTQuad>> quad_tab_; // [iq][ik * n_mu_ + imu]
    std::vector<Mat5c> G_dec_tab_;                    // homogeneous propagator from x_dec to x_start (streaming)
    std::vector<std::vector<Mat5c>> G_quad_tab_;      // [iq][ik * n_mu_ + imu], weighted by w_lna[iq] (streaming)
    std::vector<Mat5r> G_dec_real_tab_;               // real-only tables when !use_streaming_ (E4)
    std::vector<std::vector<Mat5r>> G_quad_real_tab_; // [iq][ik] real-only when !use_streaming_ (E4)

    std::vector<QuadEpochCoeffs> quad_epochs_;
    std::vector<double> G_perp_A_iso_; // [iq], weighted by w_lna[iq] (k-independent factor)
    std::vector<double> G_perp_B_iso_; // [iq], weighted by w_lna[iq]
    std::vector<double> drift_int_from_q_Mpc_; // [iq], int_{tau_q}^{tau_start} V_bc(tau') / V_bc(tau_start) dtau'

    // 3LPT-only tables (populated only when include_3lpt_ == true)
    QuadEpochCoeffs dec_epoch_;
    std::vector<Mode1LPTQuad> dec_1lpt_tab_;                 // [ik], isotropic 1LPT fields at x_dec
    std::vector<std::vector<StepProp5>> step_prop_tab_;      // [iq][ik * n_mu_ + imu] (streaming)
    std::vector<std::vector<StepProp5Real>> step_prop_real_tab_; // [iq][ik] (!use_streaming_, E4)
    double G_perp_dec_AB_iso_ = 0.0;
    double G_perp_dec_BB_iso_ = 0.0;
    double drift_int_dec_to_start_Mpc_ = 0.0;
    std::vector<double> G_perp_step_AB_iso_; // [iq]
    std::vector<double> G_perp_step_BB_iso_; // [iq]
    std::vector<double> drift_int_step_Mpc_; // [iq], int_{tau_{q-1}}^{tau_q} V_bc / V_bc_start dtau'
    std::vector<std::array<double, 3>> W_perp_step_A_iso_; // [iq][m]
    std::vector<std::array<double, 3>> W_perp_step_B_iso_; // [iq][m]
    // Streaming-only transverse step forcing weights [iq][ik * n_mu_ + imu], packed as {W_A[0..2], W_B[0..2]}
    std::vector<std::vector<std::array<std::complex<double>, 6>>> W_perp_step_c_tab_;
    std::vector<std::vector<std::array<std::complex<double>, 6>>> W_perp_step_b_tab_;

    double gamma_compton_over_H(double lna) const noexcept;
    void lookup_k_mu(double k_hMpc, double mu, size_t &ik0, double &tk,
                     size_t &imu0, double &tmu, bool &conj_sign) const noexcept;

public:
    BaryonThermoLPTSolver() = default;

    void initialise(const ClassThermoPerturbData &data, config_file &cf, bool is_glass_load);

    bool is_initialized() const noexcept { return initialized_; }
    bool has_perturbed_recomb() const noexcept { return include_perturbed_recomb_; }
    bool has_2lpt_sound_speed() const noexcept { return include_2lpt_sound_speed_; }
    bool has_2lpt_drag() const noexcept { return include_2lpt_drag_; }
    bool has_3lpt() const noexcept { return include_3lpt_; }
    bool has_streaming() const noexcept { return use_streaming_; }
    bool has_mass_perturbations() const noexcept { return use_mass_perturbations_; }
    bool dec_2lpt_baryon_growing() const noexcept { return dec_2lpt_baryon_growing_; }
    double gamma_minus_one() const noexcept { return gamma_gas_ - 1.0; }
    //! baryon fraction of the two-fluid system, Omega_b / (Omega_b + Omega_c)
    double baryon_fraction() const noexcept { return f_b_; }
    int num_mu_points() const noexcept { return n_mu_; }
    int num_quad_points() const noexcept { return n_quad_; }

    double a_dec() const noexcept { return a_dec_; }
    double z_dec() const noexcept { return z_dec_; }
    double a_start() const noexcept { return a_start_; }
    double Tb_start_K() const noexcept { return Tb_start_K_; }
    double xe_start() const noexcept { return xe_start_; }
    double mu_start() const noexcept { return mu_start_; }
    double u_start_kms2() const noexcept { return u_start_kms2_; }
    double cs_ad_start_kms() const noexcept { return cs_ad_start_kms_; }
    double cs_iso_start_kms() const noexcept { return cs_iso_start_kms_; }
    double k_jeans_start_hMpc() const noexcept { return k_jeans_start_hMpc_; }
    double k_filter_start_hMpc() const noexcept { return k_filter_start_hMpc_; }
    double k_mass_filter_hMpc() const noexcept { return k_mass_filter_hMpc_; }
    double H_start_kms_Mpc() const noexcept { return H_start_kms_Mpc_; }
    double vfac_from_P_start() const noexcept { return (a_start_ * H_start_kms_Mpc_) / h_; }
    double xe_mu_weight_start() const noexcept { return xe_start_ / (1.0 + f_He_ + xe_start_); }
    double sigma_vbc_dec_kms() const noexcept { return sigma_vbc_dec_kms_; }
    double sigma_vbc_start_kms() const noexcept { return sigma_vbc_start_kms_; }
    double vbc_start_kms() const noexcept { return vbc_start_kms_; }
    std::array<double, 3> vbc_direction() const noexcept { return vbc_dir_; }
    std::array<double, 3> species_bulk_vel_start_kms(cosmo_species sp) const noexcept;

    double direction_cosine(double kx, double ky, double kz) const noexcept;

    const QuadEpochCoeffs &dec_epoch() const noexcept { return dec_epoch_; }
    const QuadEpochCoeffs &quad_epoch(int iq) const noexcept { return quad_epochs_[iq]; }

    KMuLookup make_lookup(double k_hMpc, double mu) const noexcept;

    double eval_delta_bc_mass_amp(const KMuLookup &lk) const noexcept;
    std::pair<double, double> eval_phi1_dec_amp(const KMuLookup &lk) const noexcept;
    Mode1LPTStart eval_1lpt_start(const KMuLookup &lk) const noexcept;
    Mode1LPTQuad eval_1lpt_dec(const KMuLookup &lk) const noexcept;
    Mode1LPTQuad eval_1lpt_quad(int iq, const KMuLookup &lk) const noexcept;
    Mat5c eval_greens_dec(const KMuLookup &lk) const noexcept;
    Mat5c eval_greens_quad(int iq, const KMuLookup &lk) const noexcept;
    StepProp5 eval_step_prop(int iq, const KMuLookup &lk) const noexcept;
    std::pair<std::complex<double>, std::complex<double>>
    eval_greens_trans(int iq, const KMuLookup &lk, cosmo_species sp) const noexcept;
    TransDecProp eval_greens_trans_dec(const KMuLookup &lk, cosmo_species sp) const noexcept;
    TransStepProp eval_greens_trans_step(int iq, const KMuLookup &lk, cosmo_species sp) const noexcept;

    double eval_delta_bc_mass_amp(double k_hMpc) const noexcept;
    std::pair<double, double> eval_phi1_dec_amp(double k_hMpc) const noexcept;
    Mode1LPTStart eval_1lpt_start(double k_hMpc, double mu) const noexcept;
    Mode1LPTQuad eval_1lpt_dec(double k_hMpc) const noexcept;
    Mode1LPTQuad eval_1lpt_quad(int iq, double k_hMpc, double mu) const noexcept;
    Mat5c eval_greens_dec(double k_hMpc, double mu) const noexcept;
    Mat5c eval_greens_quad(int iq, double k_hMpc, double mu) const noexcept;
    StepProp5 eval_step_prop(int iq, double k_hMpc, double mu) const noexcept;
    std::pair<std::complex<double>, std::complex<double>>
    eval_greens_trans(int iq, double k_hMpc, double mu, cosmo_species sp) const noexcept;
    TransDecProp eval_greens_trans_dec(double k_hMpc, double mu, cosmo_species sp) const noexcept;
    TransStepProp eval_greens_trans_step(int iq, double k_hMpc, double mu, cosmo_species sp) const noexcept;

    void write_thermo_transfer_table(const std::string &fname) const;
};

} // namespace cosmology
