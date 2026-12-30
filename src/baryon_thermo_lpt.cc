// This file is part of monofonIC (MUSIC2)
// Self-consistent finite-temperature & relative-velocity baryon-CDM LPT module

#include <baryon_thermo_lpt.hh>

#include <algorithm>
#include <cassert>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <stdexcept>

#if defined(_OPENMP)
#include <omp.h>
#endif

namespace cosmology
{

namespace
{
constexpr double C_LIGHT_MS = 299792458.0;
constexpr double C_LIGHT_KMS = 299792.458;
constexpr double MPC_IN_M = 3.085677581282e22;
constexpr double KB_SI = 1.380649e-23;
constexpr double SIGMA_T_SI = 6.6524587321e-29;
constexpr double ARAD_SI = 4.0 * 5.670374419e-8 / C_LIGHT_MS;
constexpr double ME_SI = 9.1093837015e-31;
constexpr double MH_SI = 1.6735575e-27;
constexpr double MP_CGS = 1.67262192369e-24;
constexpr double KB_CGS = 1.380649e-16;
constexpr double G_SI = 6.67430e-11;

/// Compute N-point Gauss-Legendre nodes and weights on [-1, 1]
void gauss_legendre(int n, std::vector<double> &nodes, std::vector<double> &weights)
{
    nodes.resize(n);
    weights.resize(n);
    const int m = (n + 1) / 2;
    for (int i = 0; i < m; ++i)
    {
        double z = std::cos(M_PI * (i + 0.75) / (n + 0.5));
        double pp = 0.0;
        for (int iter = 0; iter < 64; ++iter)
        {
            double p1 = 1.0, p2 = 0.0;
            for (int j = 1; j <= n; ++j)
            {
                const double p3 = p2;
                p2 = p1;
                p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / double(j);
            }
            pp = n * (z * p1 - p2) / (z * z - 1.0);
            const double z1 = z;
            z = z1 - p1 / pp;
            if (std::abs(z - z1) < 1e-15)
                break;
        }
        nodes[i] = -z;
        nodes[n - 1 - i] = z;
        weights[i] = 2.0 / ((1.0 - z * z) * pp * pp);
        weights[n - 1 - i] = weights[i];
    }
}

/// Small dense partial-pivoting LU solver for N x N matrix with M right-hand-side columns
template <typename Scalar, size_t N, size_t M>
void solve_linear_system(std::array<std::array<Scalar, N>, N> A,
                         std::array<std::array<Scalar, M>, N> &B)
{
    for (size_t k = 0; k < N; ++k)
    {
        size_t piv = k;
        double max_abs = std::abs(A[k][k]);
        for (size_t i = k + 1; i < N; ++i)
        {
            const double v = std::abs(A[i][k]);
            if (v > max_abs)
            {
                max_abs = v;
                piv = i;
            }
        }
        if (piv != k)
        {
            std::swap(A[k], A[piv]);
            std::swap(B[k], B[piv]);
        }
        const Scalar inv_diag = Scalar(1.0) / A[k][k];
        for (size_t i = k + 1; i < N; ++i)
        {
            const Scalar fac = A[i][k] * inv_diag;
            if (fac == Scalar(0.0))
                continue;
            for (size_t j = k + 1; j < N; ++j)
                A[i][j] -= fac * A[k][j];
            for (size_t c = 0; c < M; ++c)
                B[i][c] -= fac * B[k][c];
        }
    }
    for (size_t ii = 0; ii < N; ++ii)
    {
        const size_t i = N - 1 - ii;
        const Scalar inv_diag = Scalar(1.0) / A[i][i];
        std::array<Scalar, M> row_sol = B[i];
        for (size_t j = i + 1; j < N; ++j)
        {
            const Scalar aij = A[i][j];
            if (aij == Scalar(0.0))
                continue;
            for (size_t c = 0; c < M; ++c)
                row_sol[c] -= aij * B[j][c];
        }
        for (size_t c = 0; c < M; ++c)
            B[i][c] = row_sol[c] * inv_diag;
    }
}

/// Hairer & Wanner Vol. II Eq. (6.18) stiffly-accurate L-stable 5-stage SDIRK4(3) integrator
/// for linear non-autonomous systems dY/dx = A(x) Y + F(x), where Y is N x M.
template <typename Scalar, size_t N, size_t M, typename MatrixFunc, typename ForcingFunc>
void integrate_sdirk43_linear(double x0, double x1,
                              std::array<std::array<Scalar, M>, N> &Y,
                              MatrixFunc &&eval_A,
                              ForcingFunc &&eval_F,
                              double rtol = 1e-8,
                              double atol = 1e-11,
                              double *h_io = nullptr)
{
    if (x1 <= x0)
        return;

    static constexpr double gamma = 0.25;
    static constexpr double c[5] = {0.25, 0.75, 11.0 / 20.0, 0.5, 1.0};
    static constexpr double a_tab[5][5] = {
        {0.25, 0.0, 0.0, 0.0, 0.0},
        {0.5, 0.25, 0.0, 0.0, 0.0},
        {17.0 / 50.0, -1.0 / 25.0, 0.25, 0.0, 0.0},
        {371.0 / 1360.0, -137.0 / 2720.0, 15.0 / 544.0, 0.25, 0.0},
        {25.0 / 24.0, -49.0 / 48.0, 125.0 / 16.0, -85.0 / 12.0, 0.25}};
    // Embedded 3rd-order error weights (b4 - b3):
    static constexpr double b_err[5] = {
        25.0 / 24.0 - 59.0 / 48.0,
        -49.0 / 48.0 - (-17.0 / 96.0),
        125.0 / 16.0 - 225.0 / 32.0,
        0.0,
        0.25};

    double x = x0;
    double h = (h_io != nullptr && *h_io > 0.0)
                   ? std::min(*h_io, x1 - x0)
                   : std::min(5e-4, 0.05 * (x1 - x0));
    double h_carry = (h_io != nullptr && *h_io > 0.0) ? *h_io : h;
    const double h_min = 1e-12 * (x1 - x0);

    std::array<std::array<std::array<Scalar, M>, N>, 5> K;
    std::array<std::array<Scalar, M>, N> Y_stage;

    while (x < x1 - 1e-15)
    {
        const bool clamped_end = (x + h >= x1 - 1e-15);
        if (x + h > x1)
            h = x1 - x;

        for (int s = 0; s < 5; ++s)
        {
            const double xs = x + c[s] * h;
            const auto As = eval_A(xs);
            const auto Fs = eval_F(xs);

            // RHS_Y = Y + h * sum_{j < s} a_{sj} K_j
            std::array<std::array<Scalar, M>, N> rhs_Y = Y;
            for (int j = 0; j < s; ++j)
            {
                const double asj = a_tab[s][j];
                if (asj == 0.0)
                    continue;
                for (size_t r = 0; r < N; ++r)
                    for (size_t col = 0; col < M; ++col)
                        rhs_Y[r][col] += (h * asj) * K[j][r][col];
            }

            // Stage derivative K_s satisfies (I - h gamma A_s) K_s = A_s * rhs_Y + F_s
            std::array<std::array<Scalar, M>, N> B = Fs;
            for (size_t r = 0; r < N; ++r)
            {
                for (size_t k = 0; k < N; ++k)
                {
                    const Scalar ark = As[r][k];
                    if (ark == Scalar(0.0))
                        continue;
                    for (size_t col = 0; col < M; ++col)
                        B[r][col] += ark * rhs_Y[k][col];
                }
            }

            std::array<std::array<Scalar, N>, N> M_lhs{};
            for (size_t r = 0; r < N; ++r)
            {
                for (size_t k = 0; k < N; ++k)
                    M_lhs[r][k] = -(h * gamma) * As[r][k];
                M_lhs[r][r] += Scalar(1.0);
            }

            solve_linear_system<Scalar, N, M>(M_lhs, B);
            K[s] = B;

            if (s == 4)
            {
                // Stiffly accurate: Y_{n+1} = rhs_Y + h * gamma * K_4
                for (size_t r = 0; r < N; ++r)
                    for (size_t col = 0; col < M; ++col)
                        Y_stage[r][col] = rhs_Y[r][col] + (h * gamma) * K[4][r][col];
            }
        }

        // Error norm
        double err_sq = 0.0;
        for (size_t r = 0; r < N; ++r)
        {
            for (size_t col = 0; col < M; ++col)
            {
                Scalar e_val(0.0);
                for (int s = 0; s < 5; ++s)
                    e_val += (h * b_err[s]) * K[s][r][col];
                const double sc = atol + rtol * std::max(std::abs(Y[r][col]), std::abs(Y_stage[r][col]));
                const double ratio = std::abs(e_val) / sc;
                err_sq += ratio * ratio;
            }
        }
        const double err = std::sqrt(err_sq / double(N * M));

        if (err <= 1.0 || h <= h_min)
        {
            x += h;
            Y = Y_stage;
            const double fac = (err > 1e-16) ? std::min(4.0, std::max(0.2, 0.9 * std::pow(err, -0.25))) : 4.0;
            h *= fac;
            if (!clamped_end)
                h_carry = h;
        }
        else
        {
            const double fac = std::max(0.1, 0.85 * std::pow(err, -0.25));
            h = std::max(h_min, h * fac);
            h_carry = h;
        }
    }
    if (h_io != nullptr)
        *h_io = h_carry;
}

} // namespace

// ============================================================================
// ThreadSafeCubicSpline
// ============================================================================

void ThreadSafeCubicSpline::set_data(const std::vector<double> &x, const std::vector<double> &y)
{
    const size_t n = x.size();
    assert(n == y.size() && n >= 3);
    x_ = x;
    x0_ = x_.front();
    const double span = x_.back() - x0_;
    if (span > 0.0)
    {
        const double dx = span / double(n - 1);
        inv_dx_ = double(n - 1) / span;
        uniform_ = true;
        const double tol = 1e-11 * span;
        for (size_t i = 1; i + 1 < n; ++i)
        {
            if (std::abs((x_[i] - x0_) - double(i) * dx) > tol)
            {
                uniform_ = false;
                break;
            }
        }
    }
    else
    {
        uniform_ = false;
        inv_dx_ = 0.0;
    }
    reset_y(y);
}

void ThreadSafeCubicSpline::reset_y(const std::vector<double> &y)
{
    const size_t n = x_.size();
    assert(n == y.size() && n >= 3);
    y_ = y;
    y2_.assign(n, 0.0);
    u_scratch_.assign(n - 1, 0.0);

    for (size_t i = 1; i + 1 < n; ++i)
    {
        const double sig = (x_[i] - x_[i - 1]) / (x_[i + 1] - x_[i - 1]);
        const double p = sig * y2_[i - 1] + 2.0;
        y2_[i] = (sig - 1.0) / p;
        const double dd = (y_[i + 1] - y_[i]) / (x_[i + 1] - x_[i]) -
                          (y_[i] - y_[i - 1]) / (x_[i] - x_[i - 1]);
        u_scratch_[i] = (6.0 * dd / (x_[i + 1] - x_[i - 1]) - sig * u_scratch_[i - 1]) / p;
    }
    for (size_t ii = 1; ii < n; ++ii)
    {
        const size_t k = n - 1 - ii;
        y2_[k] = y2_[k] * y2_[k + 1] + u_scratch_[k];
    }
}

double ThreadSafeCubicSpline::eval(double xv) const noexcept
{
    const size_t n = x_.size();
    if (xv <= x_.front())
        return y_.front();
    if (xv >= x_.back())
        return y_.back();
    size_t hi;
    if (uniform_)
    {
        const double f = (xv - x0_) * inv_dx_;
        const size_t lo_est = (f <= 0.0) ? 0 : std::min(n - 2, size_t(f));
        hi = lo_est + 1;
        if (xv >= x_[hi] && hi + 1 < n)
            ++hi;
        else if (xv < x_[hi - 1] && hi > 1)
            --hi;
    }
    else
    {
        auto it = std::upper_bound(x_.begin(), x_.end(), xv);
        hi = std::min(n - 1, size_t(it - x_.begin()));
    }
    const size_t lo = hi - 1;
    const double h = x_[hi] - x_[lo];
    const double a = (x_[hi] - xv) / h;
    const double b = (xv - x_[lo]) / h;
    return a * y_[lo] + b * y_[hi] + ((a * a * a - a) * y2_[lo] + (b * b * b - b) * y2_[hi]) * (h * h) / 6.0;
}

double ThreadSafeCubicSpline::deriv(double xv) const noexcept
{
    const size_t n = x_.size();
    const double xc = std::clamp(xv, x_.front(), x_.back());
    size_t hi;
    if (uniform_)
    {
        const double f = (xc - x0_) * inv_dx_;
        const size_t lo_est = (f <= 0.0) ? 0 : std::min(n - 2, size_t(f));
        hi = lo_est + 1;
        if (xc >= x_[hi] && hi + 1 < n)
            ++hi;
        else if (xc < x_[hi - 1] && hi > 1)
            --hi;
    }
    else
    {
        auto it = std::upper_bound(x_.begin(), x_.end(), xc);
        hi = std::min(n - 1, std::max<size_t>(1, size_t(it - x_.begin())));
    }
    size_t lo = hi - 1;
    const double h = x_[hi] - x_[lo];
    const double a = (x_[hi] - xc) / h;
    const double b = (xc - x_[lo]) / h;
    return (y_[hi] - y_[lo]) / h - (3.0 * a * a - 1.0) / 6.0 * h * y2_[lo] + (3.0 * b * b - 1.0) / 6.0 * h * y2_[hi];
}

// ============================================================================
// BaryonThermoLPTSolver
// ============================================================================

double BaryonThermoLPTSolver::gamma_compton_over_H(double lna) const noexcept
{
    const double a = std::exp(lna);
    const double xe = xe_sp_.eval(lna);
    const double Tg = T_cmb0_ / a;
    const double H_Mpc = H_sp_.eval(lna);
    const double gamma_s = (8.0 * SIGMA_T_SI * ARAD_SI * std::pow(Tg, 4) * xe) /
                           (3.0 * (1.0 + f_He_ + xe) * ME_SI * C_LIGHT_MS);
    const double gamma_Mpc = (gamma_s / C_LIGHT_MS) * MPC_IN_M;
    return gamma_Mpc / H_Mpc;
}

void BaryonThermoLPTSolver::initialise(const ClassThermoPerturbData &data, config_file &cf, bool is_glass_load)
{
    z_dec_ = data.z_dec;
    a_dec_ = data.a_dec;
    a_start_ = data.a_start;
    h_ = data.h;
    Omega_b_ = data.Omega_b;
    Omega_c_ = data.Omega_c;
    Omega_cb_ = Omega_b_ + Omega_c_;
    f_b_ = Omega_b_ / Omega_cb_;
    f_c_ = Omega_c_ / Omega_cb_;
    T_cmb0_ = data.T_cmb0;
    YHe_ = data.YHe;
    f_He_ = YHe_ / (4.0 * (1.0 - YHe_));
    A_s_ = data.A_s;
    n_s_ = data.n_s;
    gamma_gas_ = data.gamma_gas;

    const double k_p_hMpc = data.k_pivot_Mpc / h_;
    tnorm_ = std::sqrt(2.0 * M_PI * M_PI * A_s_ * std::pow(1.0 / k_p_hMpc, n_s_ - 1.0) / std::pow(2.0 * M_PI, 3.0));

    const double H0_s = 100.0e3 * h_ / MPC_IN_M;
    H0_Mpc_ = (100.0 * h_) / C_LIGHT_KMS;
    const double rho_crit0 = 3.0 * H0_s * H0_s / (8.0 * M_PI * G_SI);
    n_H0_m3_ = (1.0 - YHe_) * Omega_b_ * rho_crit0 / MH_SI;

    if (a_start_ <= a_dec_)
    {
        throw std::runtime_error("DoBaryonFiniteTemp requires zstart < z_drag (" + std::to_string(z_dec_) + ").");
    }

    // Build background splines
    H_sp_.set_data(data.lna_bg, data.H_Mpc);
    Tb_sp_.set_data(data.lna_bg, data.Tb_K);
    xe_sp_.set_data(data.lna_bg, data.xe);
    wb_sp_.set_data(data.lna_bg, data.wb);
    cb2_sp_.set_data(data.lna_bg, data.cb2);
    dkappa_sp_.set_data(data.lna_bg, data.dkappa_Mpc);
    Rgb_sp_.set_data(data.lna_bg, data.R_gb);

    // Background thermodynamic state at a_start
    const double lna_start = std::log(a_start_);
    const double lna_dec = std::log(a_dec_);
    Tb_start_K_ = Tb_sp_.eval(lna_start);
    xe_start_ = xe_sp_.eval(lna_start);
    mu_start_ = (1.0 + 4.0 * f_He_) / (1.0 + f_He_ + xe_start_);
    wb_start_ = wb_sp_.eval(lna_start);
    cb2_start_ = cb2_sp_.eval(lna_start);
    H_start_Mpc_ = H_sp_.eval(lna_start);
    H_start_kms_Mpc_ = H_start_Mpc_ * C_LIGHT_KMS;

    // Specific internal energy in (km/s)^2 matching SWIFT/Gadget convention: u = c_iso^2 / (gamma - 1)
    cs_iso_start_kms_ = std::sqrt(std::max(0.0, wb_start_)) * C_LIGHT_KMS;
    const double npol = (std::abs(gamma_gas_ - 1.0) > 1e-7) ? 1.0 / (gamma_gas_ - 1.0) : 1.0;
    u_start_kms2_ = cs_iso_start_kms_ * cs_iso_start_kms_ * npol;
    cs_ad_start_kms_ = std::sqrt(gamma_gas_) * cs_iso_start_kms_;

    // Adiabatic Jeans wavenumber at a_start: k_J = sqrt(1.5 Omega_cb H0^2 / (a_start * c_s,ad^2 / c^2))
    const double cs2_ad_over_c2 = gamma_gas_ * wb_start_;
    k_jeans_start_Mpc_ = std::sqrt(1.5 * Omega_cb_ * H0_Mpc_ * H0_Mpc_ / (a_start_ * std::max(1e-30, cs2_ad_over_c2)));
    k_jeans_start_hMpc_ = k_jeans_start_Mpc_ / h_;

    // Read setup flags
    include_perturbed_recomb_ = cf.get_value_safe<bool>("setup", "DoBaryonPerturbedRecomb", true);
    include_2lpt_sound_speed_ = cf.get_value_safe<bool>("setup", "DoBaryon2LPTSoundSpeed", true);
    include_2lpt_drag_ = cf.get_value_safe<bool>("setup", "DoBaryon2LPTDrag", false);
    const int lpt_order = cf.get_value_safe<int>("setup", "LPTorder", 100);
    include_3lpt_ = (lpt_order > 2) && cf.get_value_safe<bool>("setup", "DoBaryon3LPT", true) &&
                    !cf.get_value_safe<bool>("setup", "BaryonFiniteTempHybrid", false) &&
                    !cf.get_value_safe<bool>("setup", "BaryonFiniteTempCoMDisplacement", false);
    n_quad_ = std::max(2, cf.get_value_safe<int>("setup", "BaryonTimeQuadPoints", 8));

    // Compute variance of linear relative velocity sigma_vbc at z_dec and z_start from CLASS transfer table
    const size_t nk = data.k_Mpc.size();
    kmin_Mpc_ = data.k_Mpc.front();
    kmax_Mpc_ = data.k_Mpc.back();
    lnk_grid_.resize(nk);
    for (size_t ik = 0; ik < nk; ++ik)
        lnk_grid_[ik] = std::log(data.k_Mpc[ik]);
    lnk_min_ = lnk_grid_.front();
    const double lnk_span = std::max(1e-12, lnk_grid_.back() - lnk_min_);
    inv_dlnk_bucket_ = double(N_LNK_BUCKETS) / lnk_span;
    for (size_t b = 0; b < N_LNK_BUCKETS; ++b)
    {
        const double b_lo = lnk_min_ + double(b) / inv_dlnk_bucket_;
        const double b_hi = lnk_min_ + double(b + 1) / inv_dlnk_bucket_;
        auto it_lo = std::upper_bound(lnk_grid_.begin(), lnk_grid_.end(), b_lo);
        auto it_hi = std::upper_bound(lnk_grid_.begin(), lnk_grid_.end(), b_hi);
        lnk_bucket_lo_[b] = std::min(nk - 1, std::max<size_t>(1, size_t(it_lo - lnk_grid_.begin())));
        lnk_bucket_hi_[b] = std::min(nk, std::max<size_t>(lnk_bucket_lo_[b] + 1, size_t(it_hi - lnk_grid_.begin()) + 1));
    }

    double var_vbc_dec = 0.0, var_vbc_start = 0.0;
    for (size_t ik = 1; ik < nk; ++ik)
    {
        const double dlnk = lnk_grid_[ik] - lnk_grid_[ik - 1];
        const double km = 0.5 * (data.k_Mpc[ik] + data.k_Mpc[ik - 1]);
        const double P_R = A_s_ * std::pow(km / data.k_pivot_Mpc, n_s_ - 1.0);
        const double tbc_dec = 0.5 * ((data.tb_newt_dec[ik] - data.tc_newt_dec[ik]) +
                                      (data.tb_newt_dec[ik - 1] - data.tc_newt_dec[ik - 1]));
        const double tbc_st = 0.5 * ((data.tb_newt_start_class[ik] - data.tc_newt_start_class[ik]) +
                                     (data.tb_newt_start_class[ik - 1] - data.tc_newt_start_class[ik - 1]));
        // v_bc(k) = (theta_bc / k_Mpc) * c_kms => <v_bc^2> = int dln k * P_R(k) * [c_kms * theta_bc(k) / k]^2
        var_vbc_dec += dlnk * P_R * std::pow(C_LIGHT_KMS * tbc_dec / km, 2);
        var_vbc_start += dlnk * P_R * std::pow(C_LIGHT_KMS * tbc_st / km, 2);
    }
    sigma_vbc_dec_kms_ = std::sqrt(var_vbc_dec);
    sigma_vbc_start_kms_ = std::sqrt(var_vbc_start);

    // Time dependence of the relative velocity between z_drag and z_start, taken from CLASS.
    // Residual photon drag and gravity make sigma_vbc deviate from a^-1 by ~12% just after z_drag,
    // so the coherent velocity is anchored at a_start and follows V_bc(a) = V_bc(a_start) * shape(a).
    {
        const size_t na = data.lna_pt.size();
        std::vector<double> shape(na, 1.0);
        if (data.tbc_newt_grid.size() == na && sigma_vbc_start_kms_ > 0.0)
        {
            for (size_t ia = 0; ia < na; ++ia)
            {
                double var = 0.0;
                for (size_t ik = 1; ik < nk; ++ik)
                {
                    const double dlnk = lnk_grid_[ik] - lnk_grid_[ik - 1];
                    const double km = 0.5 * (data.k_Mpc[ik] + data.k_Mpc[ik - 1]);
                    const double P_R = A_s_ * std::pow(km / data.k_pivot_Mpc, n_s_ - 1.0);
                    const double tbc = 0.5 * (data.tbc_newt_grid[ia][ik] + data.tbc_newt_grid[ia][ik - 1]);
                    var += dlnk * P_R * std::pow(C_LIGHT_KMS * tbc / km, 2);
                }
                shape[ia] = std::sqrt(var) / sigma_vbc_start_kms_;
            }
        }
        else
        {
            for (size_t ia = 0; ia < na; ++ia)
                shape[ia] = a_start_ / std::exp(data.lna_pt[ia]);
        }
        vshape_sp_.set_data(data.lna_pt, shape);
    }
    const double vshape_dec = vshape_sp_.eval(lna_dec);

    // Coherent sub-box streaming velocity setup
    use_streaming_ = cf.get_value_safe<bool>("setup", "DoStreamingVelocity", false);
    if (use_streaming_)
    {
        const double v_sigma = cf.get_value_safe<double>("setup", "StreamingVelocitySigma", -1.0);
        if (v_sigma >= 0.0)
        {
            vbc_start_kms_ = v_sigma * sigma_vbc_start_kms_;
            vbc_dec_kms_ = vbc_start_kms_ * vshape_dec;
        }
        else
        {
            // StreamingVelocity_kms specified at z_start (or at z_dec if StreamingVelocityAtDec = yes)
            const bool at_dec = cf.get_value_safe<bool>("setup", "StreamingVelocityAtDec", false);
            const double v_in = cf.get_value_safe<double>("setup", "StreamingVelocity_kms", 0.0);
            if (at_dec)
            {
                vbc_dec_kms_ = v_in;
                vbc_start_kms_ = v_in / vshape_dec;
            }
            else
            {
                vbc_start_kms_ = v_in;
                vbc_dec_kms_ = v_in * vshape_dec;
            }
        }

        const double vx = cf.get_value_safe<double>("setup", "StreamingVelocityX_kms", 1.0);
        const double vy = cf.get_value_safe<double>("setup", "StreamingVelocityY_kms", 0.0);
        const double vz = cf.get_value_safe<double>("setup", "StreamingVelocityZ_kms", 0.0);
        const double vnorm = std::sqrt(vx * vx + vy * vy + vz * vz);
        if (vnorm > 1e-12)
            vbc_dir_ = {vx / vnorm, vy / vnorm, vz / vnorm};
        else
            vbc_dir_ = {1.0, 0.0, 0.0};

        if (std::abs(vbc_start_kms_) < 1e-12)
            use_streaming_ = false;
    }

    std::string mass_mode = cf.get_value_safe<std::string>("setup", "BaryonMassPerturbations", "auto");
    if (is_glass_load || mass_mode == "no" || mass_mode == "false")
        use_mass_perturbations_ = false;
    else if (mass_mode == "yes" || mass_mode == "true")
        use_mass_perturbations_ = true;
    else
        // With streaming, masses are normally kept equal; the centre-of-mass displacement scheme instead
        // carries the full (k, mu)-dependent delta_bc(z_start) in the masses, which ride with the particles.
        use_mass_perturbations_ = !use_streaming_ ||
                                  cf.get_value_safe<bool>("setup", "BaryonFiniteTempCoMDisplacement", false);

    dec_2lpt_baryon_growing_ = cf.get_value_safe<bool>("setup", "Baryon2LPTDecGrowingMode", false);

    // Angular grid mu in [0, 1] when streaming is active
    if (use_streaming_)
    {
        // Comoving baryon-CDM drift between z_drag and z_start and the largest streaming phase k.dx on the grid
        const double boxlen = cf.get_value<double>("setup", "BoxLength");
        const double ngrid = cf.get_value<double>("setup", "GridRes");
        const double k_nyq_Mpc = (M_PI * ngrid / boxlen) * h_;
        double dx_stream_Mpc = 0.0;
        {
            const int nsub = 512;
            const double dxs = (lna_start - lna_dec) / double(nsub);
            for (int i = 0; i <= nsub; ++i)
            {
                const double x = lna_dec + i * dxs;
                const double wgt = (i == 0 || i == nsub) ? 0.5 : 1.0;
                dx_stream_Mpc += wgt * vshape_sp_.eval(x) / (std::exp(x) * H_sp_.eval(x)) * dxs;
            }
            dx_stream_Mpc *= std::abs(vbc_start_kms_) / C_LIGHT_KMS;
        }
        const double kpar_max_Mpc = k_nyq_Mpc * (std::abs(vbc_dir_[0]) + std::abs(vbc_dir_[1]) + std::abs(vbc_dir_[2]));
        const double phase_max = kpar_max_Mpc * dx_stream_Mpc;

        // The (k, mu) tables are interpolated linearly, so the phase step between mu nodes must stay small:
        // a step of d_phi costs a fraction ~ d_phi^2 / 8 of the amplitude (configurable via BaryonStreamingPhaseStep, A8).
        const int n_mu_user = cf.get_value_safe<int>("setup", "BaryonStreamingMuPoints", -1);
        const double mu_phase_step = std::max(0.02, cf.get_value_safe<double>("setup", "BaryonStreamingPhaseStep", 0.15));
        const int n_mu_cap = 513;
        if (n_mu_user > 0)
            n_mu_ = std::max(5, n_mu_user);
        else
            n_mu_ = std::max(17, int(std::ceil(phase_max / mu_phase_step)) + 1);
        if (n_mu_ > n_mu_cap)
        {
            music::wlog << "Streaming phase k.dx = " << phase_max << " rad at the Nyquist frequency needs "
                        << n_mu_ << " mu nodes; capping at " << n_mu_cap
                        << ". Small-scale streaming modes will be damped by table interpolation." << std::endl;
            n_mu_ = n_mu_cap;
        }
        if ((n_mu_ - 1) * 0.5 < phase_max)
        {
            music::wlog << "BaryonStreamingMuPoints = " << n_mu_ << " gives a phase step of "
                        << phase_max / double(n_mu_ - 1) << " rad between mu nodes at the Nyquist frequency." << std::endl;
        }
        mu_grid_.resize(n_mu_);
        for (int imu = 0; imu < n_mu_; ++imu)
            mu_grid_[imu] = double(imu) / double(n_mu_ - 1);

        // Ensure the time quadrature resolves the streaming oscillations; when 3LPT is active, double the phase
        // sampling so quadratic-in-a Lagrange interpolation of oscillating 2nd-order sources has <=0.33 rad/step (T4)
        const int n_quad_cap = 128;
        const int want_nq = include_3lpt_
                                ? (int(std::ceil(3.0 * phase_max)) + 8)
                                : (int(std::ceil(1.5 * phase_max)) + 6);
        if (want_nq > n_quad_cap)
        {
            music::wlog << "Streaming phase k.dx = " << phase_max << " rad needs " << want_nq
                        << " time quadrature nodes; capping at " << n_quad_cap << "." << std::endl;
        }
        const int min_nq = std::min(n_quad_cap, want_nq);
        if (min_nq > n_quad_)
            n_quad_ = min_nq;
    }
    else
    {
        n_mu_ = 1;
        mu_grid_ = {0.0};
    }

    // Construct Gauss-Legendre quadrature nodes in s = sqrt(a) on [sqrt(a_dec), sqrt(a_start)]
    std::vector<double> gl_x, gl_w;
    gauss_legendre(n_quad_, gl_x, gl_w);
    const double s0 = std::sqrt(a_dec_);
    const double s1 = std::sqrt(a_start_);
    quad_epochs_.resize(n_quad_);
    for (int iq = 0; iq < n_quad_; ++iq)
    {
        const double sq = 0.5 * (s1 - s0) * gl_x[iq] + 0.5 * (s1 + s0);
        const double ws = 0.5 * (s1 - s0) * gl_w[iq];
        const double aq = sq * sq;
        const double xq = 2.0 * std::log(sq);
        const double wx = ws * (2.0 / sq);
        const double Hq = H_sp_.eval(xq);
        const double calHq = aq * Hq;
        const double calH_h = calHq / h_;
        const double wbq = wb_sp_.eval(xq);
        const double Tbq = Tb_sp_.eval(xq);
        const double xeq = xe_sp_.eval(xq);

        QuadEpochCoeffs ec;
        ec.a = aq;
        ec.lna = xq;
        ec.w_lna = wx;
        ec.H_Mpc = Hq;
        ec.calH_Mpc = calHq;
        ec.calH_hMpc = calH_h;
        ec.om_fac = 1.5 * Omega_cb_ * H0_Mpc_ * H0_Mpc_ / (aq * aq * aq * Hq * Hq);
        ec.press_fac_hMpc2 = wbq / (calH_h * calH_h);
        ec.gC_over_H = gamma_compton_over_H(xq);
        ec.Tg_over_Tb = (T_cmb0_ / aq) / Tbq;
        ec.gC_Tg_over_HTb = ec.gC_over_H * ec.Tg_over_Tb;
        ec.xe_mu_weight = include_perturbed_recomb_ ? (xeq / (1.0 + f_He_ + xeq)) : 0.0;
        quad_epochs_[iq] = ec;
    }

    // Decoupling-epoch coefficients (used as anchor node a_{-1} = a_dec for 3LPT 2nd-order history)
    {
        const double H_dec = H_sp_.eval(lna_dec);
        const double calH_dec_loc = a_dec_ * H_dec;
        const double calH_dec_h = calH_dec_loc / h_;
        const double wb_dec = wb_sp_.eval(lna_dec);
        const double Tb_dec_loc = Tb_sp_.eval(lna_dec);
        const double xe_dec = xe_sp_.eval(lna_dec);
        dec_epoch_.a = a_dec_;
        dec_epoch_.lna = lna_dec;
        dec_epoch_.w_lna = 0.0;
        dec_epoch_.H_Mpc = H_dec;
        dec_epoch_.calH_Mpc = calH_dec_loc;
        dec_epoch_.calH_hMpc = calH_dec_h;
        dec_epoch_.om_fac = 1.5 * Omega_cb_ * H0_Mpc_ * H0_Mpc_ / (a_dec_ * a_dec_ * a_dec_ * H_dec * H_dec);
        dec_epoch_.press_fac_hMpc2 = wb_dec / (calH_dec_h * calH_dec_h);
        dec_epoch_.gC_over_H = gamma_compton_over_H(lna_dec);
        dec_epoch_.Tg_over_Tb = (T_cmb0_ / a_dec_) / Tb_dec_loc;
        dec_epoch_.gC_Tg_over_HTb = dec_epoch_.gC_over_H * dec_epoch_.Tg_over_Tb;
        dec_epoch_.xe_mu_weight = include_perturbed_recomb_ ? (xe_dec / (1.0 + f_He_ + xe_dec)) : 0.0;
    }

    // Precompute exact drift integral int_{x}^{x1} (a_dec / (a^2 H(a))) dx and transverse Green's factors
    auto integrate_1d_trap = [&](double xa, double xb, auto &&fn) -> double {
        const int nsub = 256;
        const double dx = (xb - xa) / double(nsub);
        double acc = 0.5 * (fn(xa) + fn(xb));
        for (int i = 1; i < nsub; ++i)
            acc += fn(xa + i * dx);
        return acc * dx;
    };

    // int_{tau_start}^{tau_0} (a_start / a) dtau: drift of the free-streaming relative velocity after a_start.
    // The projection is done at a_start, not at z_drag: theta_bc only follows a^-1 once photon drag has
    // died away, and projecting at z_drag misses the constant mode by 7-35% on BAO scales.
    const double drift_to_today_Mpc = integrate_1d_trap(lna_start, 0.0, [&](double x) {
        const double a = std::exp(x);
        return a_start_ / (a * a * H_sp_.eval(x));
    });

    G_perp_A_iso_.resize(n_quad_);
    G_perp_B_iso_.resize(n_quad_);
    drift_int_from_q_Mpc_.resize(n_quad_);
    const double a2H_start = a_start_ * a_start_ * H_start_Mpc_;
    for (int iq = 0; iq < n_quad_; ++iq)
    {
        const double xq = quad_epochs_[iq].lna;
        const double aq = quad_epochs_[iq].a;
        const double a2H_q = aq * aq * quad_epochs_[iq].H_Mpc;
        const double wx = quad_epochs_[iq].w_lna;
        G_perp_B_iso_[iq] = wx * (a2H_q / a2H_start);
        G_perp_A_iso_[iq] = wx * integrate_1d_trap(xq, lna_start, [&](double xp) {
            const double ap = std::exp(xp);
            return a2H_q / (ap * ap * H_sp_.eval(xp));
        });
        drift_int_from_q_Mpc_[iq] = integrate_1d_trap(xq, lna_start, [&](double xp) {
            return vshape_sp_.eval(xp) / (std::exp(xp) * H_sp_.eval(xp));
        });
    }

    // 3LPT-only transverse decoupling & step propagator precomputation
    struct TransSubNode
    {
        double w_KA[3];
        double w_KB[3];
        double drift_to_b;
    };
    std::vector<std::vector<TransSubNode>> trans_sub_nodes;
    if (include_3lpt_)
    {
        const double a2H_dec = a_dec_ * a_dec_ * dec_epoch_.H_Mpc;
        G_perp_dec_BB_iso_ = a2H_dec / a2H_start;
        G_perp_dec_AB_iso_ = integrate_1d_trap(lna_dec, lna_start, [&](double xp) {
            const double ap = std::exp(xp);
            return a2H_dec / (ap * ap * H_sp_.eval(xp));
        });
        drift_int_dec_to_start_Mpc_ = integrate_1d_trap(lna_dec, lna_start, [&](double xp) {
            return vshape_sp_.eval(xp) / (std::exp(xp) * H_sp_.eval(xp));
        });

        G_perp_step_AB_iso_.resize(n_quad_);
        G_perp_step_BB_iso_.resize(n_quad_);
        drift_int_step_Mpc_.resize(n_quad_);
        W_perp_step_A_iso_.assign(n_quad_, {0.0, 0.0, 0.0});
        W_perp_step_B_iso_.assign(n_quad_, {0.0, 0.0, 0.0});

        constexpr int n_sub_gl = 16;
        std::vector<double> gl16_x, gl16_w;
        gauss_legendre(n_sub_gl, gl16_x, gl16_w);
        trans_sub_nodes.assign(n_quad_, std::vector<TransSubNode>(n_sub_gl));

        for (int iq = 0; iq < n_quad_; ++iq)
        {
            const double xa = (iq == 0) ? lna_dec : quad_epochs_[iq - 1].lna;
            const double xb = quad_epochs_[iq].lna;
            const double aa = (iq == 0) ? a_dec_ : quad_epochs_[iq - 1].a;
            const double ab = quad_epochs_[iq].a;
            const double a0_node = (iq <= 1) ? a_dec_ : quad_epochs_[iq - 2].a;
            const double Ha = (iq == 0) ? dec_epoch_.H_Mpc : quad_epochs_[iq - 1].H_Mpc;
            const double Hb = quad_epochs_[iq].H_Mpc;
            const double a2H_a = aa * aa * Ha;
            const double a2H_b = ab * ab * Hb;

            G_perp_step_BB_iso_[iq] = a2H_a / a2H_b;
            G_perp_step_AB_iso_[iq] = integrate_1d_trap(xa, xb, [&](double xp) {
                const double ap = std::exp(xp);
                return a2H_a / (ap * ap * H_sp_.eval(xp));
            });
            drift_int_step_Mpc_[iq] = integrate_1d_trap(xa, xb, [&](double xp) {
                return vshape_sp_.eval(xp) / (std::exp(xp) * H_sp_.eval(xp));
            });

            for (int p = 0; p < n_sub_gl; ++p)
            {
                const double xp = 0.5 * (xb - xa) * gl16_x[p] + 0.5 * (xb + xa);
                const double wp = 0.5 * (xb - xa) * gl16_w[p];
                const double ap = std::exp(xp);
                const double a2H_p = ap * ap * H_sp_.eval(xp);
                const double KB = a2H_p / a2H_b;
                const double KA = integrate_1d_trap(xp, xb, [&](double xpp) {
                    const double app = std::exp(xpp);
                    return a2H_p / (app * app * H_sp_.eval(xpp));
                });
                const double dp = integrate_1d_trap(xp, xb, [&](double xpp) {
                    return vshape_sp_.eval(xpp) / (std::exp(xpp) * H_sp_.eval(xpp));
                });

                double L[3] = {0.0, 0.0, 0.0};
                if (iq == 0)
                {
                    L[0] = 0.0;
                    L[1] = (ab - ap) / (ab - aa);
                    L[2] = (ap - aa) / (ab - aa);
                }
                else
                {
                    L[0] = ((ap - aa) * (ap - ab)) / ((a0_node - aa) * (a0_node - ab));
                    L[1] = ((ap - a0_node) * (ap - ab)) / ((aa - a0_node) * (aa - ab));
                    L[2] = ((ap - a0_node) * (ap - aa)) / ((ab - a0_node) * (ab - aa));
                }

                TransSubNode sn{};
                sn.drift_to_b = dp;
                for (int m = 0; m < 3; ++m)
                {
                    sn.w_KA[m] = wp * KA * L[m];
                    sn.w_KB[m] = wp * KB * L[m];
                    W_perp_step_A_iso_[iq][m] += sn.w_KA[m];
                    W_perp_step_B_iso_[iq][m] += sn.w_KB[m];
                }
                trans_sub_nodes[iq][p] = sn;
            }
        }
    }

    // Wronskian mass-mode filter scale k_mass(a_start):
    // Projecting the constant compensated mode at a_start via (dbc - tbc * drift_to_today) is accurate to 0.05%
    // on BAO scales, but on smaller scales linear baryon pressure suppresses delta_b by -(k / k_F)^2 * delta_c
    // (a growing mode), which the Wronskian amplifies to -(k / k_W)^2 * delta_c. A Lorentzian at k_J(a_start)
    // neither cuts early enough nor decays faster than k^-2 (leaving a constant fraction of delta_c as k -> inf).
    // Equating the growing pressure leak (k / k_W)^2 * delta_c(a_start) to the post-decoupling constant mode
    // ~(D_+(a_dec) / D_+(a_start)) * delta_c(a_start) defines k_mass = sqrt(D_dec / D_start) * k_W, and a
    // Gaussian filter exp(-(k / k_mass)^2) removes the k^2 pressure tail while changing BAO modes by < 10^-4.
    {
        const double x_bg_min = data.lna_bg.front();
        const double a_bg_min = std::exp(x_bg_min);
        const double H_bg_min = H_sp_.eval(x_bg_min);
        const double om_r_eff = std::max(
            0.0, std::pow(a_bg_min, 4) * ((H_bg_min * H_bg_min) / (H0_Mpc_ * H0_Mpc_) - Omega_cb_ / std::pow(a_bg_min, 3)));
        const double a_eq = om_r_eff / std::max(1e-30, Omega_cb_);

        std::array<std::array<double, 1>, 2> Y_grow{{{2.0 / 3.0 * a_eq + a_bg_min}, {a_bg_min}}};
        auto eval_A_grow = [&](double x) {
            const double a = std::exp(x);
            const double H = H_sp_.eval(x);
            const double dlnH = H_sp_.deriv(x) / H;
            const double om = 1.5 * Omega_cb_ * H0_Mpc_ * H0_Mpc_ / (a * a * a * H * H);
            return std::array<std::array<double, 2>, 2>{{{0.0, 1.0}, {om, -(2.0 + dlnH)}}};
        };
        auto eval_F_grow = [](double) { return std::array<std::array<double, 1>, 2>{}; };
        integrate_sdirk43_linear<double, 2, 1>(x_bg_min, lna_dec, Y_grow, eval_A_grow, eval_F_grow);
        const double D_dec_lin = Y_grow[0][0];

        constexpr int n_f = 512;
        const double dx_f = (lna_start - lna_dec) / double(n_f);
        std::vector<double> D_nodes(n_f + 1), inv_a2H(n_f + 1), cb2_over_H(n_f + 1);
        D_nodes[0] = D_dec_lin;
        for (int i = 0; i <= n_f; ++i)
        {
            const double xi = lna_dec + i * dx_f;
            if (i > 0)
            {
                integrate_sdirk43_linear<double, 2, 1>(xi - dx_f, xi, Y_grow, eval_A_grow, eval_F_grow);
                D_nodes[i] = Y_grow[0][0];
            }
            const double ai = std::exp(xi);
            const double Hi = H_sp_.eval(xi);
            inv_a2H[i] = 1.0 / (ai * ai * Hi);
            cb2_over_H[i] = std::max(0.0, cb2_sp_.eval(xi)) / Hi;
        }
        const double D_start_lin = D_nodes[n_f];

        std::vector<double> drift_to_start(n_f + 1, 0.0);
        for (int i = n_f - 1; i >= 0; --i)
            drift_to_start[i] = drift_to_start[i + 1] + 0.5 * (inv_a2H[i] + inv_a2H[i + 1]) * dx_f;

        double inv_kF2_Mpc2 = 0.0;
        double inv_ktheta2_Mpc2 = 0.0;
        for (int i = 0; i <= n_f; ++i)
        {
            const double w_trap = (i == 0 || i == n_f) ? (0.5 * dx_f) : dx_f;
            const double d_rat = D_nodes[i] / std::max(1e-30, D_start_lin);
            inv_kF2_Mpc2 += w_trap * cb2_over_H[i] * drift_to_start[i] * d_rat;
            inv_ktheta2_Mpc2 += w_trap * cb2_over_H[i] * (drift_to_today_Mpc / a_start_) * d_rat;
        }
        const double inv_kW2_Mpc2 = inv_kF2_Mpc2 + inv_ktheta2_Mpc2;
        if (inv_kF2_Mpc2 > 1e-30 && inv_kW2_Mpc2 > 1e-30)
        {
            k_filter_start_Mpc_ = 1.0 / std::sqrt(inv_kF2_Mpc2);
            const double k_W_Mpc = 1.0 / std::sqrt(inv_kW2_Mpc2);
            k_mass_filter_Mpc_ = std::sqrt(D_dec_lin / std::max(1e-30, D_start_lin)) * k_W_Mpc;
        }
        else
        {
            k_filter_start_Mpc_ = 1e30;
            k_mass_filter_Mpc_ = 1e30;
        }
        const double user_kmass_hMpc = cf.get_value_safe<double>("setup", "BaryonMassFilterScale_hMpc", -1.0);
        if (user_kmass_hMpc > 0.0)
            k_mass_filter_Mpc_ = user_kmass_hMpc * h_;

        k_filter_start_hMpc_ = k_filter_start_Mpc_ / h_;
        k_mass_filter_hMpc_ = k_mass_filter_Mpc_ / h_;
    }

    // Wronskian mass-mode amplitude table & a_dec 1LPT potentials
    dbc_mass_amp_tab_.assign(nk, 0.0);
    phi_c_dec_amp_tab_.assign(nk, 0.0);
    phi_b_dec_amp_tab_.assign(nk, 0.0);

    for (size_t ik = 0; ik < nk; ++ik)
    {
        const double k_Mpc = data.k_Mpc[ik];
        const double k_hMpc = k_Mpc / h_;
        const double A_prim = tnorm_ * std::pow(k_hMpc, 0.5 * n_s_ - 2.0);
        // Positive-overdensity convention: d_hat = -d_CLASS, theta_hat = -theta_CLASS
        const double dc_d = -data.dc_dec[ik];
        const double db_d = -data.db_dec[ik];
        const double dbc_s = -(data.db_start_class[ik] - data.dc_start_class[ik]);
        const double tbc_s = -(data.tb_newt_start_class[ik] - data.tc_newt_start_class[ik]);

        double dbc_mass_hat = 0.0;
        if (use_mass_perturbations_)
        {
            const double q_m = k_Mpc / k_mass_filter_Mpc_;
            const double g_filt = (q_m < 30.0) ? std::exp(-q_m * q_m) : 0.0;
            dbc_mass_hat = g_filt * (dbc_s - tbc_s * drift_to_today_Mpc);
        }
        dbc_mass_amp_tab_[ik] = A_prim * dbc_mass_hat;
        phi_c_dec_amp_tab_[ik] = A_prim * (dc_d - (-f_b_) * dbc_mass_hat) / (k_hMpc * k_hMpc);
        phi_b_dec_amp_tab_[ik] = A_prim * (db_d - (+f_c_) * dbc_mass_hat) / (k_hMpc * k_hMpc);
    }

    // Allocate 1LPT & 2LPT (and optional 3LPT) Green's tables (real-only when !use_streaming_, E4)
    const size_t n_kmu = nk * size_t(n_mu_);
    start_tab_.resize(n_kmu);
    quad_tab_.assign(n_quad_, std::vector<Mode1LPTQuad>(n_kmu));
    if (use_streaming_)
    {
        G_dec_tab_.resize(n_kmu);
        G_quad_tab_.assign(n_quad_, std::vector<Mat5c>(n_kmu));
        G_dec_real_tab_.clear();
        G_quad_real_tab_.clear();
    }
    else
    {
        G_dec_real_tab_.resize(nk);
        G_quad_real_tab_.assign(n_quad_, std::vector<Mat5r>(nk));
        G_dec_tab_.clear();
        G_quad_tab_.clear();
    }
    if (include_3lpt_)
    {
        dec_1lpt_tab_.resize(nk);
        if (use_streaming_)
        {
            step_prop_tab_.assign(n_quad_, std::vector<StepProp5>(n_kmu));
            step_prop_real_tab_.clear();
            W_perp_step_c_tab_.assign(n_quad_, std::vector<std::array<std::complex<double>, 6>>(n_kmu));
            W_perp_step_b_tab_.assign(n_quad_, std::vector<std::array<std::complex<double>, 6>>(n_kmu));
        }
        else
        {
            step_prop_real_tab_.assign(n_quad_, std::vector<StepProp5Real>(nk));
            step_prop_tab_.clear();
            W_perp_step_c_tab_.clear();
            W_perp_step_b_tab_.clear();
        }
    }

    const double vbc_start_over_c = vbc_start_kms_ / C_LIGHT_KMS;
    const double gm1 = gamma_gas_ - 1.0;
    const double calH_dec = a_dec_ * H_sp_.eval(lna_dec);
    const double Tb_dec = Tb_sp_.eval(lna_dec);
    const double Tg_dec = T_cmb0_ / a_dec_;
    const double gC_H_dec = gamma_compton_over_H(lna_dec);

    // Precompute C^2 cubic-spline background pack on [lna_dec, lna_start] so ODE stages avoid spline searches & pow/exp (E5)
    struct BgSample
    {
        double inv_calH = 0.0;
        double om = 0.0;
        double damp = 0.0;
        double drag = 0.0;
        double wb = 0.0;
        double cb2 = 0.0;
        double gC_Tg_Tb = 0.0;
        double f_dT_dg = 0.0;
        double m45_recomb = 0.0;
        double rec_H = 0.0;
        double rec_H_dln_alpha = 0.0;
        double w_chi_mu = 0.0;
        double vbc_over_calH = 0.0;
    };
    static constexpr size_t N_BG_Q = 13;
    static constexpr size_t N_BG_INNER = 2049;
    static constexpr size_t N_BG_PAD = 24;
    static constexpr size_t N_BG_TAB = N_BG_INNER + 2 * N_BG_PAD;
    struct BgSplineNode
    {
        std::array<double, N_BG_Q> val{};
        std::array<double, N_BG_Q> y2h2_6{};
    };
    std::vector<BgSplineNode> bg_pack(N_BG_TAB);
    const double lna_span_bg = lna_start - lna_dec;
    const double dx_bg = lna_span_bg / double(N_BG_INNER - 1);
    const double x_bg0 = lna_dec - double(N_BG_PAD) * dx_bg;
    const double x_bg1 = lna_start + double(N_BG_PAD) * dx_bg;
    const double inv_dlna_bg = 1.0 / dx_bg;
    {
        const double vsh_dec = vshape_sp_.eval(lna_dec);
        const double dvsh_dec = vshape_sp_.deriv(lna_dec);
        const double vsh_st = vshape_sp_.eval(lna_start);
        const double dvsh_st = vshape_sp_.deriv(lna_start);
        std::array<std::vector<double>, N_BG_Q> cols;
        for (size_t q = 0; q < N_BG_Q; ++q)
            cols[q].resize(N_BG_TAB, 0.0);
        for (size_t ib = 0; ib < N_BG_TAB; ++ib)
        {
            const double x = x_bg0 + dx_bg * double(ib);
            const double a = std::exp(x);
            const double H = H_sp_.eval(x);
            const double dlnH = H_sp_.deriv(x) / H;
            const double calH = a * H;
            const double wb = wb_sp_.eval(x);
            const double cb2 = cb2_sp_.eval(x);
            const double xe = xe_sp_.eval(x);
            const double Tb = Tb_sp_.eval(x);
            const double Tg = T_cmb0_ / a;
            const double gC_H = gamma_compton_over_H(x);
            const double drag = (Rgb_sp_.eval(x) * dkappa_sp_.eval(x)) / calH;
            double vsh = 0.0;
            if (use_streaming_)
            {
                if (x < lna_dec)
                    vsh = vsh_dec + (x - lna_dec) * dvsh_dec;
                else if (x > lna_start)
                    vsh = vsh_st + (x - lna_start) * dvsh_st;
                else
                    vsh = vshape_sp_.eval(x);
            }

            cols[0][ib] = 1.0 / calH;
            cols[1][ib] = 1.5 * Omega_cb_ * H0_Mpc_ * H0_Mpc_ / (a * a * a * H * H);
            cols[2][ib] = 2.0 + dlnH;
            cols[3][ib] = drag;
            cols[4][ib] = wb;
            cols[5][ib] = cb2;
            cols[6][ib] = gC_H * (Tg / Tb);
            cols[7][ib] = -gC_H * ((1.0 - Tg / Tb) - 0.25 * (Tg / Tb));
            cols[12][ib] = use_streaming_ ? ((vbc_start_over_c * vsh) / calH) : 0.0;
            if (include_perturbed_recomb_)
            {
                const double t4 = Tb * 1e-4;
                const double t4_053 = std::pow(t4, 0.53);
                const double alpha_B = 1.14 * 4.309e-19 * std::pow(t4, -0.6166) / (1.0 + 0.6703 * t4_053);
                const double dln_alpha = (-0.6166 + 0.6703 * t4_053 * (-0.6166 - 0.53)) / (1.0 + 0.6703 * t4_053);
                const double rec_H = (alpha_B * xe * (n_H0_m3_ / (a * a * a)) / C_LIGHT_MS * MPC_IN_M) / H;
                cols[8][ib] = -gC_H * (1.0 - Tg / Tb) * ((1.0 + f_He_) / (1.0 + f_He_ + xe));
                cols[9][ib] = rec_H;
                cols[10][ib] = rec_H * dln_alpha;
                cols[11][ib] = xe / (1.0 + f_He_ + xe);
            }
        }
        const double h2_6 = (dx_bg * dx_bg) / 6.0;
        std::vector<double> y2(N_BG_TAB, 0.0), u(N_BG_TAB - 1, 0.0);
        for (size_t q = 0; q < N_BG_Q; ++q)
        {
            const auto &yv = cols[q];
            std::fill(y2.begin(), y2.end(), 0.0);
            std::fill(u.begin(), u.end(), 0.0);
            for (size_t i = 1; i + 1 < N_BG_TAB; ++i)
            {
                const double p = 0.5 * y2[i - 1] + 2.0;
                y2[i] = -0.5 / p;
                const double dd = (yv[i + 1] - 2.0 * yv[i] + yv[i - 1]) / (dx_bg * dx_bg);
                u[i] = (3.0 * dd - 0.5 * u[i - 1]) / p;
            }
            for (size_t ii = 1; ii < N_BG_TAB; ++ii)
            {
                const size_t k = N_BG_TAB - 1 - ii;
                y2[k] = y2[k] * y2[k + 1] + u[k];
            }
            for (size_t ib = 0; ib < N_BG_TAB; ++ib)
            {
                bg_pack[ib].val[q] = yv[ib];
                bg_pack[ib].y2h2_6[q] = y2[ib] * h2_6;
            }
        }
    }
    auto eval_bg = [&](double x) noexcept -> BgSample {
        const double xc = std::clamp(x, x_bg0, x_bg1);
        const double f = (xc - x_bg0) * inv_dlna_bg;
        const size_t i = std::min(N_BG_TAB - 2, size_t(f));
        const double b = std::clamp(f - double(i), 0.0, 1.0);
        const double a = 1.0 - b;
        const double ca = a * a * a - a;
        const double cb = b * b * b - b;
        const auto &n0 = bg_pack[i];
        const auto &n1 = bg_pack[i + 1];
        auto sp = [&](size_t q) noexcept {
            return a * n0.val[q] + b * n1.val[q] + ca * n0.y2h2_6[q] + cb * n1.y2h2_6[q];
        };
        BgSample out;
        out.inv_calH = sp(0);
        out.om = sp(1);
        out.damp = sp(2);
        out.drag = sp(3);
        out.wb = sp(4);
        out.cb2 = sp(5);
        out.gC_Tg_Tb = sp(6);
        out.f_dT_dg = sp(7);
        out.m45_recomb = sp(8);
        out.rec_H = sp(9);
        out.rec_H_dln_alpha = sp(10);
        out.w_chi_mu = sp(11);
        out.vbc_over_calH = sp(12);
        return out;
    };

    double wtime = get_wtime();
    music::ilog << "Precomputing finite-temperature baryon-CDM "
                << (include_3lpt_ ? "1LPT + 2LPT + 3LPT" : "1LPT + 2LPT")
                << " Green's tables ("
                << nk << " k-modes x " << n_mu_ << " mu-angles x " << n_quad_ << " time nodes)..." << std::endl;

    #pragma omp parallel
    {
        std::vector<double> dg_col(data.lna_pt.size(), 0.0), tg_col(data.lna_pt.size(), 0.0);
        ThreadSafeCubicSpline dg_k_sp, tg_k_sp;
        dg_k_sp.set_data(data.lna_pt, dg_col);
        tg_k_sp.set_data(data.lna_pt, tg_col);

        #pragma omp for schedule(dynamic, 4)
        for (size_t ik = 0; ik < nk; ++ik)
        {
            const double k_Mpc = data.k_Mpc[ik];
            const double k_Mpc2 = k_Mpc * k_Mpc;
            const double k_hMpc = k_Mpc / h_;
            const double k_hMpc2 = k_hMpc * k_hMpc;
            const double A_prim = tnorm_ * std::pow(k_hMpc, 0.5 * n_s_ - 2.0);
            const double dbc_mass_hat = dbc_mass_amp_tab_[ik] / A_prim;

            // Reuse per-thread photon splines dg(lna) and tg_newt(lna) in positive convention (-CLASS)
            for (size_t ia = 0; ia < data.lna_pt.size(); ++ia)
            {
                dg_col[ia] = -data.dg_grid[ia][ik];
                tg_col[ia] = -data.tg_newt_grid[ia][ik];
            }
            dg_k_sp.reset_y(dg_col);
            tg_k_sp.reset_y(tg_col);

            const double dc0 = -data.dc_dec[ik];
            const double tc0 = -data.tc_newt_dec[ik];
            const double db0 = -data.db_dec[ik];
            const double tb0 = -data.tb_newt_dec[ik];
            const double dg0 = -data.dg_dec[ik];
            // Quasi-steady Compton attractor of the linear temperature equation at z_drag
            const double dT0 = 0.25 * dg0 + (1.0 - Tb_dec / Tg_dec) * dg0 -
                               gm1 * (tb0 / calH_dec) / (gC_H_dec * (Tg_dec / Tb_dec));

            if (include_3lpt_)
            {
                const double ub0 = tb0 / calH_dec;
                Mode1LPTQuad md;
                md.phi_c = std::complex<double>(A_prim * (dc0 - (-f_b_) * dbc_mass_hat) / k_hMpc2, 0.0);
                md.phi_b = std::complex<double>(A_prim * (db0 - (+f_c_) * dbc_mass_hat) / k_hMpc2, 0.0);
                md.pi_vb = std::complex<double>(A_prim * (-ub0) / k_hMpc2, 0.0);
                md.delta_b = std::complex<double>(A_prim * db0, 0.0);
                md.Dtau_db_over_H = std::complex<double>(A_prim * (-ub0), 0.0);
                md.delta_T = std::complex<double>(A_prim * dT0, 0.0);
                md.delta_mu_inv = std::complex<double>(0.0, 0.0);
                md.delta_xe_eff = std::complex<double>(0.0, 0.0);
                md.delta_cs2 = md.delta_T;
                md.delta_g = std::complex<double>(A_prim * dg0, 0.0);
                dec_1lpt_tab_[ik] = md;
            }

            // Reference barotropic (V_bc = 0) 4-state evolution from x_dec to x_start to match CLASS super-horizon gauge
            std::array<std::array<double, 1>, 4> Y_baro{{{dc0}, {tc0 / calH_dec}, {db0}, {tb0 / calH_dec}}};
            auto eval_A_baro = [&](double x) {
                const auto bg = eval_bg(x);
                const double k2_cH2 = k_Mpc2 * (bg.inv_calH * bg.inv_calH);
                std::array<std::array<double, 4>, 4> M{};
                M[0][1] = -1.0;
                M[1][0] = -bg.om * f_c_;
                M[1][1] = -bg.damp;
                M[1][2] = -bg.om * f_b_;
                M[2][3] = -1.0;
                M[3][0] = -bg.om * f_c_;
                M[3][2] = -bg.om * f_b_ + k2_cH2 * bg.cb2;
                M[3][3] = -(bg.damp + bg.drag);
                return M;
            };
            auto eval_F_baro = [&](double x) {
                const auto bg = eval_bg(x);
                const double ug = tg_k_sp.eval(x) * bg.inv_calH;
                std::array<std::array<double, 1>, 4> F{};
                F[3][0] = bg.drag * ug;
                return F;
            };
            integrate_sdirk43_linear<double, 4, 1>(lna_dec, lna_start, Y_baro, eval_A_baro, eval_F_baro);

            const double dc_class_st = -data.dc_start_class[ik];
            const double uc_class_st = -data.tc_newt_start_class[ik] / (a_start_ * H_start_Mpc_);
            const double db_class_st = -data.db_start_class[ik];
            const double ub_class_st = -data.tb_newt_start_class[ik] / (a_start_ * H_start_Mpc_);

            // Gauge/relativistic residual at a_start (vanishes on sub-horizon scales, preserves exact GR on super-horizon scales!)
            const double gauge_dc = dc_class_st - Y_baro[0][0];
            const double gauge_uc = uc_class_st - Y_baro[1][0];
            const double gauge_db = db_class_st - Y_baro[2][0];
            const double gauge_ub = ub_class_st - Y_baro[3][0];

            for (int imu = 0; imu < n_mu_; ++imu)
            {
                const double mu = mu_grid_[imu];
                const size_t idx = ik * size_t(n_mu_) + size_t(imu);

                // Execute ODE integrations in pure real double when !use_streaming_ (E4) and std::complex<double> when streaming
                auto run_k_mu_point = [&](auto scalar_tag) {
                    using Scalar = decltype(scalar_tag);
                    using Cplx = std::complex<double>;
                    using Mat5s = std::array<std::array<Scalar, 5>, 5>;
                    auto make_imag = [](double im_val) -> Scalar {
                        if constexpr (std::is_same_v<Scalar, double>)
                        {
                            (void)im_val;
                            return 0.0;
                        }
                        else
                        {
                            return Scalar(0.0, im_val);
                        }
                    };

                    // 1. Evolve 6-state linear moving-background + Compton + perturbed-recomb ODE through all quad epochs to x_start
                    std::array<std::array<Scalar, 1>, 6> Y1{{{Scalar(dc0)},
                                                             {Scalar(tc0 / calH_dec)},
                                                             {Scalar(db0)},
                                                             {Scalar(tb0 / calH_dec)},
                                                             {Scalar(dT0)},
                                                             {Scalar(0.0)}}};

                    auto eval_A1 = [&](double x) {
                        const auto bg = eval_bg(x);
                        const double k2_cH2 = k_Mpc2 * (bg.inv_calH * bg.inv_calH);
                        const Scalar ik_uc = make_imag(k_Mpc * mu * (-f_b_ * bg.vbc_over_calH));
                        const Scalar ik_ub = make_imag(k_Mpc * mu * (+f_c_ * bg.vbc_over_calH));

                        std::array<std::array<Scalar, 6>, 6> M{};
                        M[0][0] = -ik_uc;
                        M[0][1] = Scalar(-1.0);

                        M[1][0] = Scalar(-bg.om * f_c_);
                        M[1][1] = -(Scalar(bg.damp) + ik_uc);
                        M[1][2] = Scalar(-bg.om * f_b_);

                        M[2][2] = -ik_ub;
                        M[2][3] = Scalar(-1.0);

                        M[3][0] = Scalar(-bg.om * f_c_);
                        M[3][2] = Scalar(-bg.om * f_b_ + k2_cH2 * bg.wb);
                        M[3][3] = -(Scalar(bg.damp + bg.drag) + ik_ub);
                        M[3][4] = Scalar(k2_cH2 * bg.wb);
                        M[3][5] = Scalar(k2_cH2 * bg.wb * bg.w_chi_mu);

                        M[4][3] = Scalar(-gm1);
                        M[4][4] = -(ik_ub + Scalar(bg.gC_Tg_Tb));
                        if (include_perturbed_recomb_)
                        {
                            M[4][5] = Scalar(bg.m45_recomb);
                            M[5][2] = Scalar(-bg.rec_H);
                            M[5][4] = Scalar(-bg.rec_H_dln_alpha);
                            M[5][5] = -(ik_ub + Scalar(bg.rec_H));
                        }
                        return M;
                    };

                    auto eval_F1 = [&](double x) {
                        std::array<std::array<Scalar, 1>, 6> F{};
                        const auto bg = eval_bg(x);
                        const double dg = dg_k_sp.eval(x);
                        const double ug = tg_k_sp.eval(x) * bg.inv_calH;
                        F[3][0] = Scalar(bg.drag * ug);
                        F[4][0] = Scalar(bg.f_dT_dg * dg);
                        return F;
                    };

                    double x_curr = lna_dec;
                    for (int iq = 0; iq < n_quad_; ++iq)
                    {
                        const double x_target = quad_epochs_[iq].lna;
                        integrate_sdirk43_linear<Scalar, 6, 1>(x_curr, x_target, Y1, eval_A1, eval_F1, 1e-8, 1e-11);
                        x_curr = x_target;

                        const Cplx dc_q(Y1[0][0]);
                        const Cplx db_q(Y1[2][0]);
                        const Cplx ub_q(Y1[3][0]);
                        const Cplx dT_q(Y1[4][0]);
                        const Cplx dchi_q(Y1[5][0]);
                        const double w_mu_q = quad_epochs_[iq].xe_mu_weight;

                        Mode1LPTQuad mq;
                        mq.phi_c = A_prim * (dc_q - (-f_b_) * dbc_mass_hat) / k_hMpc2;
                        mq.phi_b = A_prim * (db_q - (+f_c_) * dbc_mass_hat) / k_hMpc2;
                        mq.pi_vb = A_prim * (-ub_q) / k_hMpc2;
                        mq.delta_b = A_prim * db_q;
                        mq.Dtau_db_over_H = A_prim * (-ub_q);
                        mq.delta_T = A_prim * dT_q;
                        mq.delta_mu_inv = A_prim * (w_mu_q * dchi_q);
                        mq.delta_xe_eff = include_perturbed_recomb_ ? (A_prim * ((1.0 - w_mu_q) * dchi_q)) : Cplx(0.0, 0.0);
                        mq.delta_cs2 = mq.delta_T + mq.delta_mu_inv;
                        mq.delta_g = Cplx(A_prim * dg_k_sp.eval(x_target), 0.0);
                        quad_tab_[iq][idx] = mq;
                    }

                    integrate_sdirk43_linear<Scalar, 6, 1>(x_curr, lna_start, Y1, eval_A1, eval_F1, 1e-8, 1e-11);

                    const Cplx dc_st = Cplx(Y1[0][0]) + gauge_dc;
                    const Cplx uc_st = Cplx(Y1[1][0]) + gauge_uc;
                    const Cplx db_st = Cplx(Y1[2][0]) + gauge_db;
                    const Cplx ub_st = Cplx(Y1[3][0]) + gauge_ub;
                    const Cplx dT_st(Y1[4][0]);
                    const Cplx dchi_st(Y1[5][0]);
                    const double w_mu_st = include_perturbed_recomb_ ? (xe_start_ / (1.0 + f_He_ + xe_start_)) : 0.0;
                    const double vfac_P = (a_start_ * H_start_kms_Mpc_) / h_;

                    Mode1LPTStart ms;
                    ms.delta_c = A_prim * dc_st;
                    ms.delta_b = A_prim * db_st;
                    ms.phi_c = A_prim * (dc_st - (-f_b_) * dbc_mass_hat) / k_hMpc2;
                    ms.phi_b = A_prim * (db_st - (+f_c_) * dbc_mass_hat) / k_hMpc2;
                    ms.psi_vc = A_prim * vfac_P * (-uc_st) / k_hMpc2;
                    ms.psi_vb = A_prim * vfac_P * (-ub_st) / k_hMpc2;
                    ms.delta_T = A_prim * dT_st;
                    ms.delta_xe = A_prim * dchi_st;
                    ms.delta_cs2 = A_prim * (dT_st + w_mu_st * dchi_st);
                    start_tab_[idx] = ms;

                    // 2. Precompute 5x5 forward Green's matrices for 2LPT Y^(2) = [D_c, P_c, D_b, P_b, delta_T^(2,L)]
                    // Note (A7): delta_xe^(2) is omitted (x_e / (1 + f_He + x_e) ~ 2e-4), DoBaryon2LPTSoundSpeed = no sets wb = 0,
                    // and homogeneous post-drag Thomson damping is off by default (DoBaryon2LPTDrag = no) since u_gamma^(2) is unmodelled.
                    auto eval_A2 = [&](double x) {
                        const auto bg = eval_bg(x);
                        const double wb = include_2lpt_sound_speed_ ? bg.wb : 0.0;
                        const double drag2 = include_2lpt_drag_ ? bg.drag : 0.0;
                        const double k2_cH2 = k_Mpc2 * (bg.inv_calH * bg.inv_calH);
                        const Scalar ik_uc = make_imag(k_Mpc * mu * (-f_b_ * bg.vbc_over_calH));
                        const Scalar ik_ub = make_imag(k_Mpc * mu * (+f_c_ * bg.vbc_over_calH));

                        Mat5s M{};
                        M[0][0] = -ik_uc;
                        M[0][1] = Scalar(1.0);

                        M[1][0] = Scalar(bg.om * f_c_);
                        M[1][1] = -(Scalar(bg.damp) + ik_uc);
                        M[1][2] = Scalar(bg.om * f_b_);

                        M[2][2] = -ik_ub;
                        M[2][3] = Scalar(1.0);

                        M[3][0] = Scalar(bg.om * f_c_);
                        M[3][2] = Scalar(bg.om * f_b_ - k2_cH2 * wb);
                        M[3][3] = -(Scalar(bg.damp + drag2) + ik_ub);
                        M[3][4] = Scalar(k2_cH2 * wb);

                        M[4][3] = Scalar(-gm1);
                        M[4][4] = -(ik_ub + Scalar(bg.gC_Tg_Tb));
                        return M;
                    };
                    auto eval_F_zero5 = [&](double) {
                        return Mat5s{};
                    };
                    auto make_identity5 = []() {
                        Mat5s I{};
                        for (size_t d = 0; d < 5; ++d)
                            I[d][d] = Scalar(1.0);
                        return I;
                    };
                    auto matmul5 = [](const Mat5s &A, const Mat5s &B) {
                        Mat5s C{};
                        for (size_t r = 0; r < 5; ++r)
                            for (size_t k = 0; k < 5; ++k)
                            {
                                const Scalar aik = A[r][k];
                                for (size_t c = 0; c < 5; ++c)
                                    C[r][c] += aik * B[k][c];
                            }
                        return C;
                    };

                    std::vector<Mat5s> G_step_list(n_quad_);
                    if (include_3lpt_)
                    {
                        static constexpr size_t src_rows[3] = {1, 3, 4};
                        for (int iq = 0; iq < n_quad_; ++iq)
                        {
                            const double xa = (iq == 0) ? lna_dec : quad_epochs_[iq - 1].lna;
                            const double xb = quad_epochs_[iq].lna;
                            const double a2_node = quad_epochs_[iq].a;
                            const double a1_node = (iq == 0) ? a_dec_ : quad_epochs_[iq - 1].a;
                            const double a0_node = (iq <= 1) ? a_dec_ : quad_epochs_[iq - 2].a;

                            std::array<std::array<Scalar, 14>, 5> Y_step{};
                            for (size_t d = 0; d < 5; ++d)
                                Y_step[d][d] = Scalar(1.0);

                            auto eval_F_step = [&](double x) {
                                std::array<std::array<Scalar, 14>, 5> F{};
                                const double a = std::exp(x);
                                double L[3] = {0.0, 0.0, 0.0};
                                if (iq == 0)
                                {
                                    L[0] = 0.0;
                                    L[1] = (a2_node - a) / (a2_node - a1_node);
                                    L[2] = (a - a1_node) / (a2_node - a1_node);
                                }
                                else
                                {
                                    L[0] = ((a - a1_node) * (a - a2_node)) / ((a0_node - a1_node) * (a0_node - a2_node));
                                    L[1] = ((a - a0_node) * (a - a2_node)) / ((a1_node - a0_node) * (a1_node - a2_node));
                                    L[2] = ((a - a0_node) * (a - a1_node)) / ((a2_node - a0_node) * (a2_node - a1_node));
                                }
                                for (int m = 0; m < 3; ++m)
                                    for (int s = 0; s < 3; ++s)
                                        F[src_rows[s]][5 + 3 * m + s] = Scalar(L[m]);
                                return F;
                            };

                            integrate_sdirk43_linear<Scalar, 5, 14>(xa, xb, Y_step, eval_A2, eval_F_step, 1e-8, 1e-11);

                            for (size_t r = 0; r < 5; ++r)
                                for (size_t c = 0; c < 5; ++c)
                                    G_step_list[iq][r][c] = Y_step[r][c];

                            if constexpr (std::is_same_v<Scalar, double>)
                            {
                                StepProp5Real sp5r;
                                sp5r.G = G_step_list[iq];
                                for (size_t r = 0; r < 5; ++r)
                                    for (int m = 0; m < 3; ++m)
                                        for (int s = 0; s < 3; ++s)
                                            sp5r.W[m][r][s] = Y_step[r][5 + 3 * m + s];
                                step_prop_real_tab_[iq][ik] = sp5r;
                            }
                            else
                            {
                                StepProp5 sp5;
                                sp5.G = G_step_list[iq];
                                for (size_t r = 0; r < 5; ++r)
                                    for (int m = 0; m < 3; ++m)
                                        for (int s = 0; s < 3; ++s)
                                            sp5.W[m][r][s] = Y_step[r][5 + 3 * m + s];
                                step_prop_tab_[iq][idx] = sp5;

                                std::array<Cplx, 6> wc{}, wb{};
                                const double fac_c = -k_Mpc * mu * (-f_b_) * vbc_start_over_c;
                                const double fac_b = -k_Mpc * mu * (+f_c_) * vbc_start_over_c;
                                for (const auto &sn : trans_sub_nodes[iq])
                                {
                                    const double ph_c = fac_c * sn.drift_to_b;
                                    const double ph_b = fac_b * sn.drift_to_b;
                                    const Cplx ec(std::cos(ph_c), std::sin(ph_c));
                                    const Cplx eb(std::cos(ph_b), std::sin(ph_b));
                                    for (int m = 0; m < 3; ++m)
                                    {
                                        wc[m] += ec * sn.w_KA[m];
                                        wc[3 + m] += ec * sn.w_KB[m];
                                        wb[m] += eb * sn.w_KA[m];
                                        wb[3 + m] += eb * sn.w_KB[m];
                                    }
                                }
                                W_perp_step_c_tab_[iq][idx] = wc;
                                W_perp_step_b_tab_[iq][idx] = wb;
                            }
                        }
                    }
                    else
                    {
                        for (int iq = 0; iq < n_quad_; ++iq)
                        {
                            const double xa = (iq == 0) ? lna_dec : quad_epochs_[iq - 1].lna;
                            const double xb = quad_epochs_[iq].lna;
                            Mat5s G_sub = make_identity5();
                            integrate_sdirk43_linear<Scalar, 5, 5>(xa, xb, G_sub, eval_A2, eval_F_zero5, 1e-8, 1e-11);
                            G_step_list[iq] = G_sub;
                        }
                    }

                    Mat5s M_to_start = make_identity5();
                    integrate_sdirk43_linear<Scalar, 5, 5>(
                        quad_epochs_[n_quad_ - 1].lna, lna_start, M_to_start, eval_A2, eval_F_zero5, 1e-8, 1e-11);

                    for (int iq = n_quad_ - 1; iq >= 0; --iq)
                    {
                        const double wx = quad_epochs_[iq].w_lna;
                        if constexpr (std::is_same_v<Scalar, double>)
                        {
                            Mat5r Gqr{};
                            for (size_t r = 0; r < 5; ++r)
                                for (size_t c = 0; c < 5; ++c)
                                    Gqr[r][c] = wx * M_to_start[r][c];
                            G_quad_real_tab_[iq][ik] = Gqr;
                        }
                        else
                        {
                            Mat5c Gq{};
                            for (size_t r = 0; r < 5; ++r)
                                for (size_t c = 0; c < 5; ++c)
                                    Gq[r][c] = wx * M_to_start[r][c];
                            G_quad_tab_[iq][idx] = Gq;
                        }
                        M_to_start = matmul5(M_to_start, G_step_list[iq]);
                    }
                    if constexpr (std::is_same_v<Scalar, double>)
                        G_dec_real_tab_[ik] = M_to_start;
                    else
                        G_dec_tab_[idx] = M_to_start;
                };

                if (use_streaming_)
                    run_k_mu_point(std::complex<double>(0.0, 0.0));
                else
                    run_k_mu_point(double(0.0));
            }
        }
    }

    music::ilog << "Finite-temperature baryon-CDM LPT precomputation took " << (get_wtime() - wtime) << " s." << std::endl;
    music::ilog << "  z_drag = " << z_dec_ << ", T_b(z_start) = " << Tb_start_K_ << " K, x_e(z_start) = " << xe_start_
                << ", mu(z_start) = " << mu_start_ << std::endl;
    music::ilog << "  c_s,ad(z_start) = " << cs_ad_start_kms_ << " km/s, k_J(z_start) = " << k_jeans_start_hMpc_
                << " h/Mpc, k_F(z_start) = " << k_filter_start_hMpc_
                << " h/Mpc, k_mass(z_start) = " << k_mass_filter_hMpc_
                << " h/Mpc, sigma_vbc(z_drag) = " << sigma_vbc_dec_kms_ << " km/s" << std::endl;
    if (use_streaming_)
    {
        music::ilog << "  Coherent streaming V_bc(z_start) = " << vbc_start_kms_ << " km/s (V_bc(z_drag) = "
                    << vbc_dec_kms_ << " km/s = " << (vbc_start_kms_ / sigma_vbc_start_kms_) << " sigma)" << std::endl;
        music::ilog << "  sigma_vbc(z_start) = " << sigma_vbc_start_kms_ << " km/s (a^-1 scaling from z_drag would give "
                    << sigma_vbc_dec_kms_ * a_dec_ / a_start_ << " km/s)" << std::endl;
    }

    initialized_ = true;
}

std::array<double, 3> BaryonThermoLPTSolver::species_bulk_vel_start_kms(cosmo_species sp) const noexcept
{
    if (!use_streaming_)
        return {0.0, 0.0, 0.0};
    const double fac = (sp == cosmo_species::baryon) ? (+f_c_) : ((sp == cosmo_species::dm) ? (-f_b_) : 0.0);
    return {fac * vbc_start_kms_ * vbc_dir_[0],
            fac * vbc_start_kms_ * vbc_dir_[1],
            fac * vbc_start_kms_ * vbc_dir_[2]};
}

double BaryonThermoLPTSolver::direction_cosine(double kx, double ky, double kz) const noexcept
{
    if (!use_streaming_)
        return 0.0;
    const double kn = std::sqrt(kx * kx + ky * ky + kz * kz);
    if (kn <= 0.0)
        return 0.0;
    return std::clamp((kx * vbc_dir_[0] + ky * vbc_dir_[1] + kz * vbc_dir_[2]) / kn, -1.0, 1.0);
}

void BaryonThermoLPTSolver::lookup_k_mu(double k_hMpc, double mu, size_t &ik0, double &tk,
                                        size_t &imu0, double &tmu, bool &conj_sign) const noexcept
{
    const double k_Mpc = std::clamp(k_hMpc * h_, kmin_Mpc_, kmax_Mpc_);
    const double lnk = std::log(k_Mpc);
    const size_t nk = lnk_grid_.size();

    size_t b = 0;
    if (lnk > lnk_min_)
    {
        const double fb = (lnk - lnk_min_) * inv_dlnk_bucket_;
        b = (fb >= double(N_LNK_BUCKETS - 1)) ? (N_LNK_BUCKETS - 1) : size_t(fb);
    }
    size_t hi = lnk_bucket_lo_[b];
    const size_t hi_end = lnk_bucket_hi_[b];
    while (hi + 1 < hi_end && lnk_grid_[hi] <= lnk)
        ++hi;
    hi = std::min(nk - 1, std::max<size_t>(1, hi));
    ik0 = hi - 1;
    tk = std::clamp((lnk - lnk_grid_[ik0]) / (lnk_grid_[hi] - lnk_grid_[ik0]), 0.0, 1.0);

    if (!use_streaming_ || n_mu_ == 1)
    {
        imu0 = 0;
        tmu = 0.0;
        conj_sign = false;
    }
    else
    {
        conj_sign = (mu < 0.0);
        const double amu = std::clamp(std::abs(mu), 0.0, 1.0);
        const double fidx = amu * double(n_mu_ - 1);
        imu0 = std::min(size_t(n_mu_ - 2), size_t(std::floor(fidx)));
        tmu = std::clamp(fidx - double(imu0), 0.0, 1.0);
    }
}

BaryonThermoLPTSolver::KMuLookup BaryonThermoLPTSolver::make_lookup(double k_hMpc, double mu) const noexcept
{
    KMuLookup lk;
    lk.k_hMpc = k_hMpc;
    lk.mu = mu;
    if (k_hMpc <= 0.0)
        return lk;
    const double k_Mpc = k_hMpc * h_;
    if (k_Mpc < kmin_Mpc_ * (1.0 - 1e-12) || k_Mpc > kmax_Mpc_ * (1.0 + 1e-12))
        return lk;
    lookup_k_mu(k_hMpc, mu, lk.ik0, lk.tk, lk.imu0, lk.tmu, lk.conj_sign);
    lk.valid = true;
    return lk;
}

double BaryonThermoLPTSolver::eval_delta_bc_mass_amp(const KMuLookup &lk) const noexcept
{
    if (!lk.valid || !use_mass_perturbations_)
        return 0.0;
    return (1.0 - lk.tk) * dbc_mass_amp_tab_[lk.ik0] + lk.tk * dbc_mass_amp_tab_[lk.ik0 + 1];
}

double BaryonThermoLPTSolver::eval_delta_bc_mass_amp(double k_hMpc) const noexcept
{
    return eval_delta_bc_mass_amp(make_lookup(k_hMpc, 0.0));
}

std::pair<double, double> BaryonThermoLPTSolver::eval_phi1_dec_amp(const KMuLookup &lk) const noexcept
{
    if (!lk.valid)
        return {0.0, 0.0};
    const double pc = (1.0 - lk.tk) * phi_c_dec_amp_tab_[lk.ik0] + lk.tk * phi_c_dec_amp_tab_[lk.ik0 + 1];
    const double pb = (1.0 - lk.tk) * phi_b_dec_amp_tab_[lk.ik0] + lk.tk * phi_b_dec_amp_tab_[lk.ik0 + 1];
    return {pc, pb};
}

std::pair<double, double> BaryonThermoLPTSolver::eval_phi1_dec_amp(double k_hMpc) const noexcept
{
    return eval_phi1_dec_amp(make_lookup(k_hMpc, 0.0));
}

Mode1LPTStart BaryonThermoLPTSolver::eval_1lpt_start(const KMuLookup &lk) const noexcept
{
    Mode1LPTStart out;
    if (!lk.valid)
        return out;

    if (!use_streaming_ || n_mu_ == 1)
    {
        const double w0 = 1.0 - lk.tk;
        const double w1 = lk.tk;
        const auto &a = start_tab_[lk.ik0];
        const auto &b = start_tab_[lk.ik0 + 1];
        out.delta_c = w0 * a.delta_c + w1 * b.delta_c;
        out.delta_b = w0 * a.delta_b + w1 * b.delta_b;
        out.phi_c = w0 * a.phi_c + w1 * b.phi_c;
        out.phi_b = w0 * a.phi_b + w1 * b.phi_b;
        out.psi_vc = w0 * a.psi_vc + w1 * b.psi_vc;
        out.psi_vb = w0 * a.psi_vb + w1 * b.psi_vb;
        out.delta_T = w0 * a.delta_T + w1 * b.delta_T;
        out.delta_xe = w0 * a.delta_xe + w1 * b.delta_xe;
        out.delta_cs2 = w0 * a.delta_cs2 + w1 * b.delta_cs2;
        return out;
    }

    const size_t stride = size_t(n_mu_);
    const size_t i00 = lk.ik0 * stride + lk.imu0;
    const size_t i10 = (lk.ik0 + 1) * stride + lk.imu0;
    const size_t i01 = i00 + 1;
    const size_t i11 = i10 + 1;

    const double w00 = (1.0 - lk.tk) * (1.0 - lk.tmu);
    const double w10 = lk.tk * (1.0 - lk.tmu);
    const double w01 = (1.0 - lk.tk) * lk.tmu;
    const double w11 = lk.tk * lk.tmu;

    auto bilerp = [&](auto member) {
        std::complex<double> v = w00 * (start_tab_[i00].*member) + w10 * (start_tab_[i10].*member) +
                                 w01 * (start_tab_[i01].*member) + w11 * (start_tab_[i11].*member);
        return lk.conj_sign ? std::conj(v) : v;
    };

    out.delta_c = bilerp(&Mode1LPTStart::delta_c);
    out.delta_b = bilerp(&Mode1LPTStart::delta_b);
    out.phi_c = bilerp(&Mode1LPTStart::phi_c);
    out.phi_b = bilerp(&Mode1LPTStart::phi_b);
    out.psi_vc = bilerp(&Mode1LPTStart::psi_vc);
    out.psi_vb = bilerp(&Mode1LPTStart::psi_vb);
    out.delta_T = bilerp(&Mode1LPTStart::delta_T);
    out.delta_xe = bilerp(&Mode1LPTStart::delta_xe);
    out.delta_cs2 = bilerp(&Mode1LPTStart::delta_cs2);
    return out;
}

Mode1LPTStart BaryonThermoLPTSolver::eval_1lpt_start(double k_hMpc, double mu) const noexcept
{
    return eval_1lpt_start(make_lookup(k_hMpc, mu));
}

Mode1LPTQuad BaryonThermoLPTSolver::eval_1lpt_dec(const KMuLookup &lk) const noexcept
{
    Mode1LPTQuad out;
    if (!lk.valid || dec_1lpt_tab_.empty())
        return out;

    const double w0 = 1.0 - lk.tk;
    const double w1 = lk.tk;
    const auto &a = dec_1lpt_tab_[lk.ik0];
    const auto &b = dec_1lpt_tab_[lk.ik0 + 1];

    out.phi_c = w0 * a.phi_c + w1 * b.phi_c;
    out.phi_b = w0 * a.phi_b + w1 * b.phi_b;
    out.pi_vb = w0 * a.pi_vb + w1 * b.pi_vb;
    out.delta_b = w0 * a.delta_b + w1 * b.delta_b;
    out.Dtau_db_over_H = w0 * a.Dtau_db_over_H + w1 * b.Dtau_db_over_H;
    out.delta_T = w0 * a.delta_T + w1 * b.delta_T;
    out.delta_mu_inv = w0 * a.delta_mu_inv + w1 * b.delta_mu_inv;
    out.delta_xe_eff = w0 * a.delta_xe_eff + w1 * b.delta_xe_eff;
    out.delta_cs2 = w0 * a.delta_cs2 + w1 * b.delta_cs2;
    out.delta_g = w0 * a.delta_g + w1 * b.delta_g;
    return out;
}

Mode1LPTQuad BaryonThermoLPTSolver::eval_1lpt_dec(double k_hMpc) const noexcept
{
    return eval_1lpt_dec(make_lookup(k_hMpc, 0.0));
}

Mode1LPTQuad BaryonThermoLPTSolver::eval_1lpt_quad(int iq, const KMuLookup &lk) const noexcept
{
    Mode1LPTQuad out;
    if (!lk.valid)
        return out;

    const auto &tab = quad_tab_[iq];
    if (!use_streaming_ || n_mu_ == 1)
    {
        const double w0 = 1.0 - lk.tk;
        const double w1 = lk.tk;
        const auto &a = tab[lk.ik0];
        const auto &b = tab[lk.ik0 + 1];
        out.phi_c = w0 * a.phi_c + w1 * b.phi_c;
        out.phi_b = w0 * a.phi_b + w1 * b.phi_b;
        out.pi_vb = w0 * a.pi_vb + w1 * b.pi_vb;
        out.delta_b = w0 * a.delta_b + w1 * b.delta_b;
        out.Dtau_db_over_H = w0 * a.Dtau_db_over_H + w1 * b.Dtau_db_over_H;
        out.delta_T = w0 * a.delta_T + w1 * b.delta_T;
        out.delta_mu_inv = w0 * a.delta_mu_inv + w1 * b.delta_mu_inv;
        out.delta_xe_eff = w0 * a.delta_xe_eff + w1 * b.delta_xe_eff;
        out.delta_cs2 = w0 * a.delta_cs2 + w1 * b.delta_cs2;
        out.delta_g = w0 * a.delta_g + w1 * b.delta_g;
        return out;
    }

    const size_t stride = size_t(n_mu_);
    const size_t i00 = lk.ik0 * stride + lk.imu0;
    const size_t i10 = (lk.ik0 + 1) * stride + lk.imu0;
    const size_t i01 = i00 + 1;
    const size_t i11 = i10 + 1;

    const double w00 = (1.0 - lk.tk) * (1.0 - lk.tmu);
    const double w10 = lk.tk * (1.0 - lk.tmu);
    const double w01 = (1.0 - lk.tk) * lk.tmu;
    const double w11 = lk.tk * lk.tmu;

    auto bilerp = [&](auto member) {
        std::complex<double> v = w00 * (tab[i00].*member) + w10 * (tab[i10].*member) +
                                 w01 * (tab[i01].*member) + w11 * (tab[i11].*member);
        return lk.conj_sign ? std::conj(v) : v;
    };

    out.phi_c = bilerp(&Mode1LPTQuad::phi_c);
    out.phi_b = bilerp(&Mode1LPTQuad::phi_b);
    out.pi_vb = bilerp(&Mode1LPTQuad::pi_vb);
    out.delta_b = bilerp(&Mode1LPTQuad::delta_b);
    out.Dtau_db_over_H = bilerp(&Mode1LPTQuad::Dtau_db_over_H);
    out.delta_T = bilerp(&Mode1LPTQuad::delta_T);
    out.delta_mu_inv = bilerp(&Mode1LPTQuad::delta_mu_inv);
    out.delta_xe_eff = bilerp(&Mode1LPTQuad::delta_xe_eff);
    out.delta_cs2 = bilerp(&Mode1LPTQuad::delta_cs2);
    out.delta_g = bilerp(&Mode1LPTQuad::delta_g);
    return out;
}

Mode1LPTQuad BaryonThermoLPTSolver::eval_1lpt_quad(int iq, double k_hMpc, double mu) const noexcept
{
    return eval_1lpt_quad(iq, make_lookup(k_hMpc, mu));
}

BaryonThermoLPTSolver::Mat5c BaryonThermoLPTSolver::eval_greens_dec(const KMuLookup &lk) const noexcept
{
    Mat5c out{};
    if (!lk.valid)
        return out;

    if (!use_streaming_ || n_mu_ == 1)
    {
        const double w0 = 1.0 - lk.tk;
        const double w1 = lk.tk;
        const auto &a = G_dec_real_tab_[lk.ik0];
        const auto &b = G_dec_real_tab_[lk.ik0 + 1];
        for (size_t r = 0; r < 5; ++r)
            for (size_t c = 0; c < 5; ++c)
                out[r][c] = {w0 * a[r][c] + w1 * b[r][c], 0.0};
        return out;
    }

    const size_t stride = size_t(n_mu_);
    const size_t i00 = lk.ik0 * stride + lk.imu0;
    const size_t i10 = (lk.ik0 + 1) * stride + lk.imu0;
    const size_t i01 = i00 + 1;
    const size_t i11 = i10 + 1;

    const double w00 = (1.0 - lk.tk) * (1.0 - lk.tmu);
    const double w10 = lk.tk * (1.0 - lk.tmu);
    const double w01 = (1.0 - lk.tk) * lk.tmu;
    const double w11 = lk.tk * lk.tmu;

    for (size_t r = 0; r < 5; ++r)
    {
        for (size_t c = 0; c < 5; ++c)
        {
            std::complex<double> v = w00 * G_dec_tab_[i00][r][c] + w10 * G_dec_tab_[i10][r][c] +
                                     w01 * G_dec_tab_[i01][r][c] + w11 * G_dec_tab_[i11][r][c];
            out[r][c] = lk.conj_sign ? std::conj(v) : v;
        }
    }
    return out;
}

BaryonThermoLPTSolver::Mat5c BaryonThermoLPTSolver::eval_greens_dec(double k_hMpc, double mu) const noexcept
{
    return eval_greens_dec(make_lookup(k_hMpc, mu));
}

BaryonThermoLPTSolver::Mat5c BaryonThermoLPTSolver::eval_greens_quad(int iq, const KMuLookup &lk) const noexcept
{
    Mat5c out{};
    if (!lk.valid)
        return out;

    if (!use_streaming_ || n_mu_ == 1)
    {
        const auto &rtab = G_quad_real_tab_[iq];
        const double w0 = 1.0 - lk.tk;
        const double w1 = lk.tk;
        const auto &a = rtab[lk.ik0];
        const auto &b = rtab[lk.ik0 + 1];
        for (size_t r = 0; r < 5; ++r)
            for (size_t c = 0; c < 5; ++c)
                out[r][c] = {w0 * a[r][c] + w1 * b[r][c], 0.0};
        return out;
    }

    const auto &tab = G_quad_tab_[iq];

    const size_t stride = size_t(n_mu_);
    const size_t i00 = lk.ik0 * stride + lk.imu0;
    const size_t i10 = (lk.ik0 + 1) * stride + lk.imu0;
    const size_t i01 = i00 + 1;
    const size_t i11 = i10 + 1;

    const double w00 = (1.0 - lk.tk) * (1.0 - lk.tmu);
    const double w10 = lk.tk * (1.0 - lk.tmu);
    const double w01 = (1.0 - lk.tk) * lk.tmu;
    const double w11 = lk.tk * lk.tmu;

    for (size_t r = 0; r < 5; ++r)
    {
        for (size_t c = 0; c < 5; ++c)
        {
            std::complex<double> v = w00 * tab[i00][r][c] + w10 * tab[i10][r][c] +
                                     w01 * tab[i01][r][c] + w11 * tab[i11][r][c];
            out[r][c] = lk.conj_sign ? std::conj(v) : v;
        }
    }
    return out;
}

BaryonThermoLPTSolver::Mat5c BaryonThermoLPTSolver::eval_greens_quad(int iq, double k_hMpc, double mu) const noexcept
{
    return eval_greens_quad(iq, make_lookup(k_hMpc, mu));
}

std::pair<std::complex<double>, std::complex<double>>
BaryonThermoLPTSolver::eval_greens_trans(int iq, const KMuLookup &lk, cosmo_species sp) const noexcept
{
    if (lk.k_hMpc <= 0.0)
        return {{0.0, 0.0}, {0.0, 0.0}};
    if (!use_streaming_)
        return {{G_perp_A_iso_[iq], 0.0}, {G_perp_B_iso_[iq], 0.0}};

    const double k_Mpc = lk.k_hMpc * h_;
    const double c_sp = (sp == cosmo_species::baryon) ? (+f_c_) : (-f_b_);
    const double phase = -k_Mpc * lk.mu * c_sp * (vbc_start_kms_ / C_LIGHT_KMS) * drift_int_from_q_Mpc_[iq];
    const std::complex<double> e_ph(std::cos(phase), std::sin(phase));
    return {G_perp_A_iso_[iq] * e_ph, G_perp_B_iso_[iq] * e_ph};
}

std::pair<std::complex<double>, std::complex<double>>
BaryonThermoLPTSolver::eval_greens_trans(int iq, double k_hMpc, double mu, cosmo_species sp) const noexcept
{
    KMuLookup lk;
    lk.k_hMpc = k_hMpc;
    lk.mu = mu;
    lk.valid = (k_hMpc > 0.0);
    return eval_greens_trans(iq, lk, sp);
}

BaryonThermoLPTSolver::StepProp5
BaryonThermoLPTSolver::eval_step_prop(int iq, const KMuLookup &lk) const noexcept
{
    StepProp5 out;
    if (!lk.valid)
        return out;

    if (!use_streaming_ || n_mu_ == 1)
    {
        if (step_prop_real_tab_.empty())
            return out;
        const auto &rtab = step_prop_real_tab_[iq];
        const double w0 = 1.0 - lk.tk;
        const double w1 = lk.tk;
        const auto &a = rtab[lk.ik0];
        const auto &b = rtab[lk.ik0 + 1];
        for (size_t r = 0; r < 5; ++r)
        {
            for (size_t c = 0; c < 5; ++c)
                out.G[r][c] = {w0 * a.G[r][c] + w1 * b.G[r][c], 0.0};
            for (int m = 0; m < 3; ++m)
                for (int s = 0; s < 3; ++s)
                    out.W[m][r][s] = {w0 * a.W[m][r][s] + w1 * b.W[m][r][s], 0.0};
        }
        return out;
    }

    if (step_prop_tab_.empty())
        return out;
    const auto &tab = step_prop_tab_[iq];

    const size_t stride = size_t(n_mu_);
    const size_t i00 = lk.ik0 * stride + lk.imu0;
    const size_t i10 = (lk.ik0 + 1) * stride + lk.imu0;
    const size_t i01 = i00 + 1;
    const size_t i11 = i10 + 1;

    const double w00 = (1.0 - lk.tk) * (1.0 - lk.tmu);
    const double w10 = lk.tk * (1.0 - lk.tmu);
    const double w01 = (1.0 - lk.tk) * lk.tmu;
    const double w11 = lk.tk * lk.tmu;

    for (size_t r = 0; r < 5; ++r)
    {
        for (size_t c = 0; c < 5; ++c)
        {
            std::complex<double> v = w00 * tab[i00].G[r][c] + w10 * tab[i10].G[r][c] +
                                     w01 * tab[i01].G[r][c] + w11 * tab[i11].G[r][c];
            out.G[r][c] = lk.conj_sign ? std::conj(v) : v;
        }
        for (int m = 0; m < 3; ++m)
        {
            for (int s = 0; s < 3; ++s)
            {
                std::complex<double> v = w00 * tab[i00].W[m][r][s] + w10 * tab[i10].W[m][r][s] +
                                         w01 * tab[i01].W[m][r][s] + w11 * tab[i11].W[m][r][s];
                out.W[m][r][s] = lk.conj_sign ? std::conj(v) : v;
            }
        }
    }
    return out;
}

BaryonThermoLPTSolver::StepProp5
BaryonThermoLPTSolver::eval_step_prop(int iq, double k_hMpc, double mu) const noexcept
{
    return eval_step_prop(iq, make_lookup(k_hMpc, mu));
}

BaryonThermoLPTSolver::TransDecProp
BaryonThermoLPTSolver::eval_greens_trans_dec(const KMuLookup &lk, cosmo_species sp) const noexcept
{
    TransDecProp out;
    if (lk.k_hMpc <= 0.0)
    {
        out.G_AA = {0.0, 0.0};
        out.G_AB = {0.0, 0.0};
        out.G_BB = {0.0, 0.0};
        return out;
    }
    if (!use_streaming_)
    {
        out.G_AA = {1.0, 0.0};
        out.G_AB = {G_perp_dec_AB_iso_, 0.0};
        out.G_BB = {G_perp_dec_BB_iso_, 0.0};
        return out;
    }
    const double k_Mpc = lk.k_hMpc * h_;
    const double c_sp = (sp == cosmo_species::baryon) ? (+f_c_) : (-f_b_);
    const double phase = -k_Mpc * lk.mu * c_sp * (vbc_start_kms_ / C_LIGHT_KMS) * drift_int_dec_to_start_Mpc_;
    const std::complex<double> e_ph(std::cos(phase), std::sin(phase));
    out.G_AA = e_ph;
    out.G_AB = G_perp_dec_AB_iso_ * e_ph;
    out.G_BB = G_perp_dec_BB_iso_ * e_ph;
    return out;
}

BaryonThermoLPTSolver::TransDecProp
BaryonThermoLPTSolver::eval_greens_trans_dec(double k_hMpc, double mu, cosmo_species sp) const noexcept
{
    KMuLookup lk;
    lk.k_hMpc = k_hMpc;
    lk.mu = mu;
    lk.valid = (k_hMpc > 0.0);
    return eval_greens_trans_dec(lk, sp);
}

BaryonThermoLPTSolver::TransStepProp
BaryonThermoLPTSolver::eval_greens_trans_step(int iq, const KMuLookup &lk, cosmo_species sp) const noexcept
{
    TransStepProp out;
    if (lk.k_hMpc <= 0.0 || G_perp_step_AB_iso_.empty())
    {
        out.G_AA = {0.0, 0.0};
        out.G_AB = {0.0, 0.0};
        out.G_BB = {0.0, 0.0};
        return out;
    }
    if (!use_streaming_)
    {
        out.G_AA = {1.0, 0.0};
        out.G_AB = {G_perp_step_AB_iso_[iq], 0.0};
        out.G_BB = {G_perp_step_BB_iso_[iq], 0.0};
        for (int m = 0; m < 3; ++m)
        {
            out.W_A[m] = {W_perp_step_A_iso_[iq][m], 0.0};
            out.W_B[m] = {W_perp_step_B_iso_[iq][m], 0.0};
        }
        return out;
    }
    if (!lk.valid)
    {
        out.G_AA = {0.0, 0.0};
        out.G_AB = {0.0, 0.0};
        out.G_BB = {0.0, 0.0};
        return out;
    }

    const double k_Mpc = lk.k_hMpc * h_;
    const double c_sp = (sp == cosmo_species::baryon) ? (+f_c_) : (-f_b_);
    const double phase = -k_Mpc * lk.mu * c_sp * (vbc_start_kms_ / C_LIGHT_KMS) * drift_int_step_Mpc_[iq];
    const std::complex<double> e_ph(std::cos(phase), std::sin(phase));
    out.G_AA = e_ph;
    out.G_AB = G_perp_step_AB_iso_[iq] * e_ph;
    out.G_BB = G_perp_step_BB_iso_[iq] * e_ph;

    const auto &tab = (sp == cosmo_species::baryon) ? W_perp_step_b_tab_[iq] : W_perp_step_c_tab_[iq];
    const size_t stride = size_t(n_mu_);
    const size_t i00 = lk.ik0 * stride + lk.imu0;
    const size_t i10 = (lk.ik0 + 1) * stride + lk.imu0;
    const size_t i01 = i00 + 1;
    const size_t i11 = i10 + 1;

    const double w00 = (1.0 - lk.tk) * (1.0 - lk.tmu);
    const double w10 = lk.tk * (1.0 - lk.tmu);
    const double w01 = (1.0 - lk.tk) * lk.tmu;
    const double w11 = lk.tk * lk.tmu;

    for (int m = 0; m < 3; ++m)
    {
        std::complex<double> va = w00 * tab[i00][m] + w10 * tab[i10][m] +
                                  w01 * tab[i01][m] + w11 * tab[i11][m];
        std::complex<double> vb = w00 * tab[i00][3 + m] + w10 * tab[i10][3 + m] +
                                  w01 * tab[i01][3 + m] + w11 * tab[i11][3 + m];
        out.W_A[m] = lk.conj_sign ? std::conj(va) : va;
        out.W_B[m] = lk.conj_sign ? std::conj(vb) : vb;
    }
    return out;
}

BaryonThermoLPTSolver::TransStepProp
BaryonThermoLPTSolver::eval_greens_trans_step(int iq, double k_hMpc, double mu, cosmo_species sp) const noexcept
{
    return eval_greens_trans_step(iq, make_lookup(k_hMpc, mu), sp);
}

void BaryonThermoLPTSolver::write_thermo_transfer_table(const std::string &fname) const
{
    if (CONFIG::MPI_task_rank != 0 || !initialized_)
        return;

    std::ofstream ofs(fname.c_str());
    if (!ofs)
        return;

    ofs << "# Self-consistent finite-temperature baryon-CDM linear transfer functions at a_start = " << a_start_ << "\n";
    ofs << "# z_drag = " << z_dec_ << ", T_b(z_start) [K] = " << Tb_start_K_
        << ", x_e(z_start) = " << xe_start_ << ", mu(z_start) = " << mu_start_ << "\n";
    ofs << "# c_s,ad(z_start) [km/s] = " << cs_ad_start_kms_
        << ", c_s,iso(z_start) [km/s] = " << cs_iso_start_kms_
        << ", k_J(z_start) [h/Mpc] = " << k_jeans_start_hMpc_
        << ", V_bc(z_start) [km/s] = " << vbc_start_kms_ << "\n";
    ofs << "# " << std::setw(18) << "k [h/Mpc]"
        << std::setw(20) << "Re[delta_c]"
        << std::setw(20) << "Im[delta_c]"
        << std::setw(20) << "Re[delta_b]"
        << std::setw(20) << "Im[delta_b]"
        << std::setw(20) << "delta_bc_mass"
        << std::setw(20) << "Re[v_c_div_k]"
        << std::setw(20) << "Re[v_b_div_k]"
        << std::setw(20) << "Re[delta_T]"
        << std::setw(20) << "Im[delta_T]"
        << std::setw(20) << "Re[delta_xe]"
        << std::setw(20) << "Re[delta_cs2]"
        << "\n";

    const double mu_ref = use_streaming_ ? 1.0 : 0.0;
    const size_t nk = lnk_grid_.size();
    for (size_t ik = 0; ik < nk; ++ik)
    {
        const double k_hMpc = std::exp(lnk_grid_[ik]) / h_;
        const auto ms = eval_1lpt_start(k_hMpc, mu_ref);
        const double dm = eval_delta_bc_mass_amp(k_hMpc);
        ofs << std::setw(20) << std::setprecision(10) << k_hMpc
            << std::setw(20) << std::setprecision(10) << ms.delta_c.real()
            << std::setw(20) << std::setprecision(10) << ms.delta_c.imag()
            << std::setw(20) << std::setprecision(10) << ms.delta_b.real()
            << std::setw(20) << std::setprecision(10) << ms.delta_b.imag()
            << std::setw(20) << std::setprecision(10) << dm
            << std::setw(20) << std::setprecision(10) << (k_hMpc * ms.psi_vc.real())
            << std::setw(20) << std::setprecision(10) << (k_hMpc * ms.psi_vb.real())
            << std::setw(20) << std::setprecision(10) << ms.delta_T.real()
            << std::setw(20) << std::setprecision(10) << ms.delta_T.imag()
            << std::setw(20) << std::setprecision(10) << ms.delta_xe.real()
            << std::setw(20) << std::setprecision(10) << ms.delta_cs2.real()
            << "\n";
    }
}

} // namespace cosmology
