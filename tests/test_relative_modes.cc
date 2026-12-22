// This file is part of monofonIC (MUSIC2)
// A software package to generate ICs for cosmological simulations
// Copyright (C) 2020 by Oliver Hahn
//
// monofonIC is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.
//
// monofonIC is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with this program.  If not, see <http://www.gnu.org/licenses/>.

// Unit test for the higher-order baryon-CDM relative modes in relative_modes.hh.
//
// On the growing-mode flow x = q + Psi, F = dx/dq, G = (F^T F)^-1, J = det F, the mass M_a and the relative velocity
// potential U_a (velocity per unit ln D = dPsi/dlnD + F^-T grad U_a) of two cold fluids obey, with ' = d/dlnD (EdS),
//
//     M' + div(M G grad U) = 0,     U' + U/2 + (grad U . G grad U)/2 + 3/2 chi = 0,     div(J G grad chi) = f_b M_b + f_c M_c - 1.
//
// Masses and velocities that are complete to order n in the linear fields leave residuals ~ eps^(n+1), and so does
// curl(grad U). The exponents are measured with two amplitudes. No reference data are needed.

#include <array>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <memory>
#include <random>
#include <vector>
#include <omp.h>

#include <general.hh>
#include <grid_fft.hh>
#include <convolution.hh>
#include <operators.hh>
#include <relative_modes.hh>

namespace CONFIG
{
    int MPI_thread_support = -1;
    int MPI_task_rank = 0;
    int MPI_task_size = 1;
    bool MPI_ok = false;
    bool MPI_threads_ok = false;
    bool FFTW_threads_ok = false;
    int num_threads = 1;
}

size_t global_mem_high_mark = 0, local_mem_high_mark = 0;

namespace
{
    constexpr size_t N = 16;
    constexpr double fb = 0.157, fc = 1.0 - fb, lnD0 = -1.3; // ln(D/Dref) at the time of the test
    using grid_t = Grid_FFT<real_t>;
    using field = std::vector<double>; // local real-space values
    using vec = std::array<field, 3>;

    std::unique_ptr<grid_t> new_grid(space_t s = rspace_id)
    {
        return std::make_unique<grid_t>(std::array<size_t, 3>{N, N, N}, std::array<real_t, 3>{1.0, 1.0, 1.0}, true, s);
    }

    template <typename F>
    void for_cells(const grid_t &g, F f)
    {
        size_t c = 0;
        for (size_t i = 0; i < g.rsize(0); ++i)
            for (size_t j = 0; j < g.rsize(1); ++j)
                for (size_t k = 0; k < g.rsize(2); ++k)
                    f(i, j, k, c++);
    }

    field get(grid_t &g)
    {
        g.FourierTransformBackward();
        field f(g.rsize(0) * g.rsize(1) * g.rsize(2));
        for_cells(g, [&](size_t i, size_t j, size_t k, size_t c) { f[c] = g.relem(i, j, k); });
        return f;
    }

    std::unique_ptr<grid_t> put(const field &f)
    {
        auto g = new_grid();
        for_cells(*g, [&](size_t i, size_t j, size_t k, size_t c) { g->relem(i, j, k) = f[c]; });
        g->FourierTransformForward();
        return g;
    }

    field deriv(grid_t &g, int a)
    {
        g.FourierTransformForward();
        auto d = new_grid(kspace_id);
        d->assign_function_of_grids_ijk([&](std::array<size_t, 3> ijk, auto v) { return g.gradient(a, ijk) * v; }, g);
        return get(*d);
    }

    vec grad(const field &f)
    {
        auto g = put(f);
        return {deriv(*g, 0), deriv(*g, 1), deriv(*g, 2)};
    }

    field div(const vec &v)
    {
        field d(v[0].size(), 0.0);
        for (int a = 0; a < 3; ++a)
        {
            const field da = deriv(*put(v[a]), a);
            for (size_t c = 0; c < d.size(); ++c) d[c] += da[c];
        }
        return d;
    }

    double rms(const field &f)
    {
        double s[2] = {0.0, double(f.size())};
        for (double x : f) s[0] += x * x;
#if defined(USE_MPI)
        MPI_Allreduce(MPI_IN_PLACE, s, 2, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
#endif
        return std::sqrt(s[0] / s[1]);
    }

    // random field with |n_i| <= 1 and wave numbers in units of the box; the same for all MPI decompositions
    std::unique_ptr<grid_t> random_field(int seed, double amp)
    {
        std::mt19937 rng(seed);
        std::normal_distribution<double> gauss;
        auto g = new_grid();
        field f(g->rsize(0) * g->rsize(1) * g->rsize(2), 0.0);
        for (int nx = -1; nx <= 1; ++nx)
            for (int ny = -1; ny <= 1; ++ny)
                for (int nz = 0; nz <= 1; ++nz)
                {
                    if (nz == 0 && (ny < 0 || (ny == 0 && nx <= 0))) continue;
                    const double a = gauss(rng), b = gauss(rng);
                    for_cells(*g, [&](size_t i, size_t j, size_t k, size_t c) {
                        const double ph = 2 * M_PI * (nx * double(i + g->local_0_start_) + ny * double(j) + nz * double(k)) / N;
                        f[c] += amp * (a * std::cos(ph) + b * std::sin(ph));
                    });
                }
        return put(f);
    }

    struct state
    {
        std::array<field, 2> M;                  // masses (baryons, CDM)
        std::array<vec, 2> gradU;                // F^T (velocity relative to the growing flow)
        std::array<std::array<field, 3>, 3> G;
        field J;
    };

    // masses and velocities at ln(D/Dref) = lnD0 + dl; the linear fields have amplitude eps at dl = 0
    template <typename convolver_t>
    state evaluate(convolver_t &Conv, int order, double eps, double dl)
    {
        const double k0 = 2 * M_PI, D = std::exp(dl);
        auto phi1 = random_field(1, eps / k0 / k0);
        auto dconst = random_field(2, eps);
        auto omega = random_field(3, eps / k0 / k0 / std::sqrt(D));
        auto phi2 = new_grid(kspace_id);
        phi2->zero();
        for (int a = 0; a < 3; ++a)
        {
            const int b = (a + 1) % 3;
            Conv.convolve_Hessians(*phi1, {a, a}, *phi1, {b, b}, op::add_to(*phi2));
            Conv.convolve_Hessians(*phi1, {a, b}, *phi1, {a, b}, op::subtract_from(*phi2));
        }
        phi2->apply_InverseLaplacian();
        const double g1 = D, g2 = -3.0 / 7.0 * D * D;

        relative_modes bc;
        if (order > 1)
            bc.compute(order, Conv, *phi1, g1, *phi2, g2, *omega, *dconst, lnD0 + dl, fb);

        state s;
        vec d1, d2, dw;
        for (int a = 0; a < 3; ++a) { d1[a] = deriv(*phi1, a); d2[a] = deriv(*phi2, a); dw[a] = deriv(*omega, a); }
        const size_t n = d1[0].size();
        vec psi;
        std::array<vec, 3> F;
        for (int a = 0; a < 3; ++a)
        {
            psi[a].resize(n);
            for (size_t c = 0; c < n; ++c) psi[a][c] = g1 * d1[a][c] + g2 * d2[a][c];
            F[a] = grad(psi[a]);
            for (size_t c = 0; c < n; ++c) F[a][a][c] += 1.0;
        }
        s.J.resize(n);
        for (auto &r : s.G) for (auto &x : r) x.resize(n);
        for (size_t c = 0; c < n; ++c)
        {
            double cof[3][3];
            for (int a = 0; a < 3; ++a)
                for (int b = 0; b < 3; ++b)
                {
                    const int a1 = (a + 1) % 3, a2 = (a + 2) % 3, b1 = (b + 1) % 3, b2 = (b + 2) % 3;
                    cof[a][b] = F[a1][b1][c] * F[a2][b2][c] - F[a1][b2][c] * F[a2][b1][c];
                }
            s.J[c] = F[0][0][c] * cof[0][0] + F[0][1][c] * cof[0][1] + F[0][2][c] * cof[0][2];
            for (int a = 0; a < 3; ++a)
                for (int b = 0; b < 3; ++b)
                    s.G[a][b][c] = (cof[0][a] * cof[0][b] + cof[1][a] * cof[1][b] + cof[2][a] * cof[2][b]) / (s.J[c] * s.J[c]);
        }
        const field lapw = div(dw), dc = get(*dconst);
        field mr(n, 0.0), mm(n, 0.0);
        std::array<vec, 2> v; // relative and matter part
        for (int a = 0; a < 3; ++a) { v[0][a] = dw[a]; v[1][a].assign(n, 0.0); }
        if (order > 1)
        {
            mr = get(*bc.mass_r); mm = get(*bc.mass_m);
            for (int a = 0; a < 3; ++a)
            {
                const field pr = deriv(*bc.phi_r, a), pm = deriv(*bc.phi_m, a), xr = get(*bc.vec_r[a]);
                const field xm = (order > 2) ? get(*bc.vec_m[a]) : field(n, 0.0);
                for (size_t c = 0; c < n; ++c) { v[0][a][c] += pr[c] + xr[c]; v[1][a][c] += pm[c] + xm[c]; }
            }
        }
        for (int is = 0; is < 2; ++is)
        {
            const double C = is == 0 ? fc : -fb;
            s.M[is].resize(n);
            for (size_t c = 0; c < n; ++c) s.M[is][c] = 1.0 + mm[c] + C * (dc[c] + 2 * lapw[c] + mr[c]);
            for (int a = 0; a < 3; ++a)
            {
                s.gradU[is][a].assign(n, 0.0);
                for (int b = 0; b < 3; ++b)
                    for (size_t c = 0; c < n; ++c) s.gradU[is][a][c] += F[b][a][c] * (v[1][b][c] + C * v[0][b][c]);
            }
        }
        return s;
    }

    vec contract(const std::array<std::array<field, 3>, 3> &G, const vec &v)
    {
        vec r;
        for (int a = 0; a < 3; ++a)
        {
            r[a].assign(v[0].size(), 0.0);
            for (int b = 0; b < 3; ++b)
                for (size_t c = 0; c < r[a].size(); ++c) r[a][c] += G[a][b][c] * v[b][c];
        }
        return r;
    }

    // rms residuals of continuity, Bernoulli + Poisson, and curl; the larger of the two species
    template <typename convolver_t>
    std::array<double, 3> residuals(convolver_t &Conv, int order, double eps)
    {
        const double h = 0.01;
        const state s = evaluate(Conv, order, eps, 0.0);
        const std::array<state, 4> t{evaluate(Conv, order, eps, -2 * h), evaluate(Conv, order, eps, -h),
                                     evaluate(Conv, order, eps, h), evaluate(Conv, order, eps, 2 * h)};
        const double w[4] = {1 / (12 * h), -8 / (12 * h), 8 / (12 * h), -1 / (12 * h)};
        const size_t n = s.J.size();
        std::array<double, 3> res{0.0, 0.0, 0.0};
        for (int is = 0; is < 2; ++is)
        {
            const vec u = contract(s.G, s.gradU[is]);
            vec flux = u;
            field cont(n, 0.0), kin(n, 0.0);
            for (int a = 0; a < 3; ++a)
                for (size_t c = 0; c < n; ++c) { flux[a][c] *= s.M[is][c]; kin[c] += 0.5 * u[a][c] * s.gradU[is][a][c]; }
            const field dflux = div(flux);
            const vec dkin = grad(kin);
            vec dchi;
            for (size_t c = 0; c < n; ++c)
            {
                cont[c] = dflux[c];
                for (int m = 0; m < 4; ++m) cont[c] += w[m] * t[m].M[is][c];
            }
            for (int a = 0; a < 3; ++a)
            {
                dchi[a].resize(n);
                for (size_t c = 0; c < n; ++c)
                {
                    double x = 0.5 * s.gradU[is][a][c] + dkin[a][c];
                    for (int m = 0; m < 4; ++m) x += w[m] * t[m].gradU[is][a][c];
                    dchi[a][c] = -2.0 / 3.0 * s.J[c] * x;
                }
            }
            field pois = div(contract(s.G, dchi));
            for (size_t c = 0; c < n; ++c) pois[c] -= fb * s.M[0][c] + fc * s.M[1][c] - 1.0;
            res[0] = std::max(res[0], rms(cont));
            res[1] = std::max(res[1], rms(pois));
            for (int a = 0; a < 3; ++a)
            {
                const int b = (a + 1) % 3, d = (a + 2) % 3;
                field curl = deriv(*put(s.gradU[is][d]), b);
                const field x = deriv(*put(s.gradU[is][b]), d);
                for (size_t c = 0; c < n; ++c) curl[c] -= x[c];
                res[2] = std::max(res[2], rms(curl));
            }
        }
        return res;
    }
}

int main(int argc, char *argv[])
{
#if defined(USE_MPI)
    int thread_support;
    MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &thread_support);
    if (thread_support < MPI_THREAD_FUNNELED)
        omp_set_num_threads(1);
    MPI_Comm_rank(MPI_COMM_WORLD, &CONFIG::MPI_task_rank);
    MPI_Comm_size(MPI_COMM_WORLD, &CONFIG::MPI_task_size);
    CONFIG::MPI_ok = true;
#endif
#if defined(USE_FFTW_THREADS)
    CONFIG::FFTW_threads_ok = FFTW_API(init_threads)();
    CONFIG::num_threads = omp_get_max_threads();
    if (CONFIG::FFTW_threads_ok)
        FFTW_API(plan_with_nthreads)(CONFIG::num_threads);
#endif
#if defined(USE_MPI)
    FFTW_API(mpi_init)();
#endif
    music::logger::set_level(music::log_level::warning);

    bool ok = true;
    {
#if defined(USE_CONVOLVER_ORSZAG)
        OrszagConvolver<real_t> Conv({N, N, N}, {1.0, 1.0, 1.0});
#else
        NaiveConvolver<real_t> Conv({N, N, N}, {1.0, 1.0, 1.0});
#endif
        const char *name[3] = {"continuity", "momentum", "curl"};
        const double eps = 2e-3;
        for (int order = 1; order <= 3; ++order)
        {
            const auto r1 = residuals(Conv, order, eps), r2 = residuals(Conv, order, 2 * eps);
            for (int m = 0; m < 3; ++m)
            {
                // the curl vanishes identically or to higher order in some cases
                const double slope = std::log2(r2[m] / r1[m]);
                const bool pass = slope > order + 0.95 || r1[m] < 1e-13;
                ok &= pass;
                if (CONFIG::MPI_task_rank == 0)
                    std::cout << (pass ? "PASS" : "FAIL") << "  order " << order << "  " << name[m] << ": residual " << r1[m]
                              << ", exponent " << slope << " (expected " << order + 1 << ")" << std::endl;
            }
        }
    }
    if (CONFIG::MPI_task_rank == 0)
        std::cout << (ok ? "ALL TESTS PASSED" : "SOME TESTS FAILED") << std::endl;

#if defined(USE_MPI)
    MPI_Finalize();
#endif
    return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
