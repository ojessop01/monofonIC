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

#pragma once

#include <array>
#include <cmath>
#include <memory>

#include <general.hh>
#include <grid_fft.hh>

/// @brief baryon-CDM relative modes at second and third order, for particles displaced by single-fluid nLPT
///
/// Holds the terms to be added to the first-order relative modes of species a (C_b = f_c, C_c = -f_b):
///     mass:      m_a / mean(m_a)  += mass_m + C_a mass_r
///     velocity:  v_a / (dlnD/dt)  += grad(phi_m + C_a phi_r) + vec_m + C_a vec_r
/// All fields are in Fourier space. Time dependence is that of an Einstein-de Sitter universe with a -> D+, as for the
/// first-order decaying mode. The decaying mode is assumed to have a potential velocity and gas pressure is neglected.
/// Third-order terms use products of two fields that are truncated to the grid modes (5-20% of these terms at realistic spectra).
struct relative_modes
{
    using grid_t = Grid_FFT<real_t>;
    using grid_ptr = std::unique_ptr<grid_t>;

    grid_ptr mass_r, mass_m, phi_r, phi_m;
    std::array<grid_ptr, 3> vec_r, vec_m; //!< vec_m is only allocated at third order

    /// @brief compute all terms of order 2 to 'order' at the starting time
    /// @param order 2 or 3
    /// @param Conv convolver
    /// @param phi1 first-order displacement potential, displacement = g1 grad(phi1)
    /// @param phi2 second-order displacement potential, displacement = g2 grad(phi2) (not used at second order)
    /// @param omega potential of the decaying mode at the starting time: first-order v_bc / (dlnD/dt) = grad(omega)
    /// @param dconst constant mode of delta_bc (without the decaying part)
    /// @param lnD ln[D+(start) / D+(target)]; at third order the logarithmic terms vanish at the target redshift
    /// @param fb baryon fraction Omega_b / Omega_m
    template <typename convolver_t>
    void compute(int order, convolver_t &Conv, grid_t &phi1, real_t g1, grid_t &phi2, real_t g2,
                 grid_t &omega, grid_t &dconst, real_t lnD, real_t fb)
    {
        const real_t kap = fb * (1.0 - fb), eta = 1.0 - 2.0 * fb;
        const std::array<size_t, 3> n{omega.global_size(0), omega.global_size(1), omega.global_size(2)};
        const std::array<real_t, 3> L{omega.length_[0], omega.length_[1], omega.length_[2]};
        auto new_grid = [&]() {
            auto g = std::make_unique<grid_t>(n, L, true, kspace_id);
            g->zero();
            return g;
        };

        phi1.FourierTransformForward();
        omega.FourierTransformForward();
        dconst.FourierTransformForward();
        if (order > 2)
            phi2.FourierTransformForward();

        // grad(f)_a, lap(f) and lap^-1(f) as functions of (i, j, k); f is a function of (i, j, k)
        auto grad = [&omega](auto f, int a) {
            return [&omega, f, a](size_t i, size_t j, size_t k) -> ccomplex_t { return omega.gradient(a, {i, j, k}) * f(i, j, k); };
        };
        auto k2 = [&omega](size_t i, size_t j, size_t k) -> real_t {
            return std::norm(omega.gradient(0, {i, j, k})) + std::norm(omega.gradient(1, {i, j, k})) + std::norm(omega.gradient(2, {i, j, k}));
        };
        auto lap = [k2](auto f) {
            return [k2, f](size_t i, size_t j, size_t k) -> ccomplex_t { return -k2(i, j, k) * f(i, j, k); };
        };
        auto ilap = [k2](auto f) {
            return [k2, f](size_t i, size_t j, size_t k) -> ccomplex_t {
                const real_t kk = k2(i, j, k);
                return (kk > 0) ? ccomplex_t(-f(i, j, k) / kk) : ccomplex_t(0.0);
            };
        };
        auto field = [](const grid_t &g) {
            return [&g](size_t i, size_t j, size_t k) -> ccomplex_t { return g.kelem(i, j, k); };
        };
        // out += s f  (Fourier space)
        auto add = [](grid_t &out, real_t s, auto f) {
            #pragma omp parallel for
            for (size_t i = 0; i < out.size(0); ++i)
                for (size_t j = 0; j < out.size(1); ++j)
                    for (size_t k = 0; k < out.size(2); ++k)
                        out.kelem(i, j, k) += s * f(i, j, k);
        };
        auto to = [](grid_t &g, real_t s) { return [&g, s](auto i, auto v) { g[i] += s * v; }; };
        auto to2 = [](grid_t &g, real_t s, grid_t &h, real_t t) { return [&g, s, &h, t](auto i, auto v) { g[i] += s * v; h[i] += t * v; }; };

        const auto w = field(omega);
        const auto theta = lap(w);
        const auto dc = field(dconst);

        //======================================================================
        // second order. V_i = (w.grad) Psi1_i, P = w.w, K = div(dconst w), R = div(theta w)
        //======================================================================
        auto P = new_grid(), K = new_grid(), R = new_grid(), flux = new_grid();
        std::array<grid_ptr, 3> V;
        for (int i = 0; i < 3; ++i)
        {
            V[i] = new_grid();
            for (int j = 0; j < 3; ++j)
                Conv.convolve2(grad(w, j), grad(grad(field(phi1), i), j), to(*V[i], g1));
            Conv.convolve2(grad(w, i), grad(w, i), to(*P, 1.0));
            flux->zero();
            Conv.convolve2(dc, grad(w, i), to(*flux, 1.0));
            add(*K, 1.0, grad(field(*flux), i));
            flux->zero();
            Conv.convolve2(theta, grad(w, i), to(*flux, 1.0));
            add(*R, 1.0, grad(field(*flux), i));
        }
        const auto p = field(*P);
        const auto q = [k2, &P, &R](size_t i, size_t j, size_t k) -> ccomplex_t { return R->kelem(i, j, k) - real_t(0.5) * k2(i, j, k) * P->kelem(i, j, k); };
        const auto t = [&omega, &V](size_t i, size_t j, size_t k) -> ccomplex_t { // div V
            return omega.gradient(0, {i, j, k}) * V[0]->kelem(i, j, k) + omega.gradient(1, {i, j, k}) * V[1]->kelem(i, j, k) + omega.gradient(2, {i, j, k}) * V[2]->kelem(i, j, k);
        };
        // matter velocity potentials (constant x decaying, decaying x decaying)
        const auto ma = [kap, iK = ilap(field(*K))](size_t i, size_t j, size_t k) -> ccomplex_t { return -kap * iK(i, j, k); };
        const auto mb = [kap, p, iR = ilap(field(*R))](size_t i, size_t j, size_t k) -> ccomplex_t { return -kap * (real_t(0.5) * p(i, j, k) + real_t(3.0) * iR(i, j, k)); };

        mass_r = new_grid(); mass_m = new_grid(); phi_r = new_grid(); phi_m = new_grid();
        add(*mass_r, 4.0, t);
        add(*mass_r, 2.0 * eta, field(*K));
        add(*mass_r, 2.0 * eta, q);
        add(*mass_m, -kap, q);
        add(*phi_r, eta, p);
        add(*phi_m, 1.0, ma);
        add(*phi_m, 1.0, mb);
        for (int i = 0; i < 3; ++i)
        {
            vec_r[i] = new_grid();
            add(*vec_r[i], -1.0, field(*V[i]));
        }
        if (order < 3)
            return;

        //======================================================================
        // third order
        //======================================================================
        // linear combination a f + b g of two functions of (i, j, k)
        auto lin = [](real_t a, auto f, real_t b, auto g) {
            return [a, f, b, g](size_t i, size_t j, size_t k) -> ccomplex_t { return a * f(i, j, k) + b * g(i, j, k); };
        };
        const auto mbP = lin(1.0, mb, eta * eta, p);

        // W = w.V, S1 = w.grad(ma), S2 = w.grad(mb + eta^2 P), S3 = w.grad(P)
        auto W = new_grid(), S1 = new_grid(), S2 = new_grid(), S3 = new_grid();
        for (int i = 0; i < 3; ++i)
        {
            Conv.convolve2(grad(w, i), field(*V[i]), to(*W, 1.0));
            Conv.convolve2(grad(w, i), grad(ma, i), to(*S1, 1.0));
            Conv.convolve2(grad(w, i), grad(mbP, i), to(*S2, 1.0));
            Conv.convolve2(grad(w, i), grad(p, i), to(*S3, 1.0));
        }
        add(*phi_r, 2.0 * eta, field(*W));
        add(*phi_r, 2.0, field(*S1));
        add(*phi_r, 1.0, field(*S2));
        add(*phi_m, -kap * eta * (0.6 * lnD - 0.4), field(*S3));
        add(*mass_r, -2.0 * eta * lnD, lap(field(*W)));
        add(*mass_r, 2.0, lap(field(*S1)));
        add(*mass_r, 2.0 / 3.0, lap(field(*S2)));
        add(*mass_m, 2.0 / 3.0 * kap, lap(field(*W)));
        add(*mass_m, -0.4 * kap * eta * lnD, lap(field(*S3)));
        W.reset(); S1.reset(); S2.reset(); S3.reset();

        // mass_r += div(flux), mass_m += div(flux_m), phi_m += lap^-1 div(flux_p)
        auto flux_m = new_grid(), flux_p = new_grid();
        const auto iq = ilap(q);
        const auto trA = lap(field(phi1));
        for (int i = 0; i < 3; ++i)
        {
            vec_m[i] = new_grid();
            flux->zero(); flux_m->zero(); flux_p->zero();
            const auto v = field(*V[i]);
            const auto wi = grad(w, i), Pi = grad(p, i);
            for (int j = 0; j < 3; ++j)
            {
                const auto A1 = grad(grad(field(phi1), i), j), A2 = grad(grad(field(phi2), i), j);
                Conv.convolve2(A2, grad(w, j), to2(*flux, 4.0 / 3.0 * g2, *vec_r[i], -g2));
                Conv.convolve2(A1, field(*V[j]), to2(*flux, -2.0 * g1, *vec_r[i], g1));
                Conv.convolve2(A1, grad(p, j), to2(*flux, 2.0 * eta * lnD * g1, *vec_r[i], -eta * g1));
                Conv.convolve2(A1, grad(lin(1.0, ma, 1.0, mb), j), to(*vec_m[i], -g1));
                Conv.convolve2(A1, grad(lin(1.0, lin(-2.0, ma, -2.0 / 3.0, mb), 2.0 * kap, iq), j), to(*flux_m, g1));
                Conv.convolve2(A1, grad(lin(3.0, ma, 2.0, mb), j), to(*flux_p, g1));
            }
            // relative mass
            Conv.convolve2(dc, lin(1.0, grad(lin(2.0, ma, 1.0, mbP), i), 4.0 * eta, v), to(*flux, 1.0));
            Conv.convolve2(theta, lin(1.0, grad(lin(2.0, ma, 4.0 / 3.0, mbP), i), 4.0 * eta * lnD, v), to(*flux, 1.0));
            Conv.convolve2(wi, lin(1.0, lin(2.0 * eta * eta, field(*K), 4.0 / 3.0 * eta * eta - 2.0 / 3.0 * kap, q), -4.0 * eta * lnD, t), to(*flux, 1.0));
            // total matter mass
            Conv.convolve2(dc, lin(-2.0 * kap, v, -0.5 * kap * eta, Pi), to(*flux_m, 1.0));
            Conv.convolve2(theta, lin(-4.0 / 3.0 * kap, v, -0.8 * kap * eta * lnD, Pi), to(*flux_m, 1.0));
            Conv.convolve2(wi, lin(1.0, lin(-kap * eta, field(*K), -0.8 * kap * eta * lnD, q), 4.0 / 3.0 * kap, t), to(*flux_m, 1.0));
            Conv.convolve2(trA, grad(iq, i), to(*flux_m, -kap * g1));
            // total matter velocity potential
            Conv.convolve2(dc, lin(3.0 * kap, v, -1.5 * kap * eta, Pi), to(*flux_p, 1.0));
            Conv.convolve2(theta, lin(4.0 * kap, v, -1.2 * kap * eta * (lnD + 1.0), Pi), to(*flux_p, 1.0));
            Conv.convolve2(wi, lin(1.0, lin(-3.0 * kap * eta, field(*K), -1.2 * kap * eta * (lnD + 1.0), q), -4.0 * kap, t), to(*flux_p, 1.0));

            add(*mass_r, 1.0, grad(field(*flux), i));
            add(*mass_m, 1.0, grad(field(*flux_m), i));
            add(*phi_m, 1.0, ilap(grad(field(*flux_p), i)));
        }
    }
};
