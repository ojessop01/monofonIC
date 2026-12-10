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
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
// GNU General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with this program.  If not, see <http://www.gnu.org/licenses/>.

#pragma once

#include <cmath>
#include <memory>
#include <vector>

#include <general.hh>
#include <grid_fft.hh>

/// @brief real-space buffer of a padded field, without FFTW plans of its own
template <typename data_t>
struct PaddedRealBuffer
{
    size_t ntot_{0};
    std::vector<data_t> buf_;

    explicit PaddedRealBuffer(size_t n = 0) : ntot_(n), buf_(n, data_t(0)) {}
    void zero() noexcept
    {
#pragma omp parallel for
        for (size_t i = 0; i < ntot_; ++i)
            buf_[i] = data_t(0);
    }
    data_t &relem(size_t idx) noexcept { return buf_[idx]; }
    const data_t &relem(size_t idx) const noexcept { return buf_[idx]; }
};

/// @brief Workspace for products of many fields in real space on a grid padded by the 3/2 rule.
///
/// The finite-temperature baryon LPT forms its quadratic and cubic source terms by multiplying
/// padded real-space fields that are kept across many products (e.g. the six Hessian components of
/// a potential), which the slice-by-slice OrszagConvolver does not keep. Fields are zero-padded from
/// N^3 to (3N/2)^3 modes (pad = true) or used on N^3 (pad = false, for the naive convolver build).
/// Input Nyquist modes are dropped and output Nyquist modes are zero, as in OrszagConvolver.
template <typename data_t>
class PaddedWorkspace
{
private:
    bool pad_;
    std::unique_ptr<Grid_FFT<data_t>> fp_;   //!< padded grid
    std::unique_ptr<Grid_FFT<data_t>> fbuf_; //!< unpadded grid

    /// @brief zero-pad the N^3 modes given by kfunc into fp_ (k-space), dropping input Nyquist modes
    template <typename kfunc>
    void pad_insert(kfunc kf)
    {
        fp_->FourierTransformForward(false);
        if (!pad_)
        {
#pragma omp parallel for
            for (size_t i = 0; i < fp_->size(0); ++i)
                for (size_t j = 0; j < fp_->size(1); ++j)
                    for (size_t k = 0; k < fp_->size(2); ++k)
                        fp_->kelem(i, j, k) = kf(i, j, k);
            return;
        }
        const real_t rfac = std::pow(1.5, 1.5);
#if !defined(USE_MPI)
        const size_t nhalf[3] = {fp_->n_[0] / 3, fp_->n_[1] / 3, fp_->n_[2] / 3};
        fp_->zero();
#pragma omp parallel for
        for (size_t i = 0; i < 2 * fp_->size(0) / 3; ++i)
        {
            if (i == nhalf[0])
                continue;
            const size_t ip = (i > nhalf[0]) ? i + nhalf[0] : i;
            for (size_t j = 0; j < 2 * fp_->size(1) / 3; ++j)
            {
                if (j == nhalf[1])
                    continue;
                const size_t jp = (j > nhalf[1]) ? j + nhalf[1] : j;
                for (size_t k = 0; k < nhalf[2]; ++k) // k = nhalf[2] is the Nyquist plane
                    fp_->kelem(ip, jp, k) = kf(i, j, k) * rfac;
            }
        }
#else
        fbuf_->FourierTransformForward(false);
#pragma omp parallel for
        for (size_t i = 0; i < fbuf_->size(0); ++i)
            for (size_t j = 0; j < fbuf_->size(1); ++j)
                for (size_t k = 0; k < fbuf_->size(2); ++k)
                    fbuf_->kelem(i, j, k) = kf(i, j, k) * rfac;
        fbuf_->FourierInterpolateCopyTo(*fp_); // drops the Nyquist modes
#endif
    }

    /// @brief write the N^3 modes of fp_ (k-space) through output_op(index, value), Nyquist modes zero
    template <typename opp>
    void unpad(opp output_op)
    {
        if (!pad_)
        {
#pragma omp parallel for
            for (size_t i = 0; i < fp_->ntot_; ++i)
                output_op(i, (*fp_)[i]);
            return;
        }
        const real_t rfac = std::sqrt(real_t(fp_->n_[0] * fp_->n_[1] * fp_->n_[2])) /
                            std::sqrt(real_t(fbuf_->n_[0] * fbuf_->n_[1] * fbuf_->n_[2]));
#if !defined(USE_MPI)
        fbuf_->FourierTransformForward(false);
        const size_t nhalf[3] = {fbuf_->n_[0] / 2, fbuf_->n_[1] / 2, fbuf_->n_[2] / 2};
#pragma omp parallel for
        for (size_t i = 0; i < fbuf_->size(0); ++i)
        {
            const size_t ip = (i > nhalf[0]) ? i + nhalf[0] : i;
            for (size_t j = 0; j < fbuf_->size(1); ++j)
            {
                const size_t jp = (j > nhalf[1]) ? j + nhalf[1] : j;
                for (size_t k = 0; k < fbuf_->size(2); ++k)
                {
                    const size_t kp = (k > nhalf[2]) ? k + nhalf[2] : k;
                    fbuf_->kelem(i, j, k) = (i == nhalf[0] || j == nhalf[1] || k == nhalf[2])
                                                ? ccomplex_t(0.0)
                                                : ccomplex_t(fp_->kelem(ip, jp, kp) / rfac);
                }
            }
        }
#pragma omp parallel for
        for (size_t i = 0; i < fbuf_->ntot_; ++i)
            output_op(i, (*fbuf_)[i]);
#else
        fp_->FourierInterpolateCopyTo(*fbuf_);
#pragma omp parallel for
        for (size_t i = 0; i < fbuf_->ntot_; ++i)
            output_op(i, (*fbuf_)[i] / rfac);
#endif
    }

    void real_to_fp(const PaddedRealBuffer<data_t> &rgrid)
    {
        fp_->FourierTransformBackward(false);
#pragma omp parallel for
        for (size_t i = 0; i < fp_->ntot_; ++i)
            fp_->relem(i) = rgrid.buf_[i];
        fp_->FourierTransformForward();
    }

    void fp_to_real(PaddedRealBuffer<data_t> &rgrid)
    {
        fp_->FourierTransformBackward();
#pragma omp parallel for
        for (size_t i = 0; i < fp_->ntot_; ++i)
            rgrid.buf_[i] = fp_->relem(i);
    }

public:
    /// @param N unpadded grid size, L box length, pad apply the 3/2 rule (false for the naive convolver build)
    PaddedWorkspace(const std::array<size_t, 3> &N, const std::array<real_t, 3> &L, bool pad)
        : pad_(pad)
    {
        const std::array<size_t, 3> Np = pad ? std::array<size_t, 3>{3 * N[0] / 2, 3 * N[1] / 2, 3 * N[2] / 2} : N;
        fp_ = std::make_unique<Grid_FFT<data_t>>(Np, L, true, kspace_id);
        if (pad)
            fbuf_ = std::make_unique<Grid_FFT<data_t>>(N, L, true, kspace_id);
    }

    /// @brief allocate a reusable real-space buffer of the padded size
    std::unique_ptr<PaddedRealBuffer<data_t>> make_padded_grid() const
    {
        return std::make_unique<PaddedRealBuffer<data_t>>(fp_->ntot_);
    }

    /// @brief zero-pad the k-space functor kf(i,j,k) and transform it into the real-space buffer rgrid
    template <typename kfunc>
    void pad_to_real(kfunc kf, PaddedRealBuffer<data_t> &rgrid)
    {
        this->pad_insert(kf);
        this->fp_to_real(rgrid);
    }

    /// @brief transform rgrid to k-space and write its N^3 modes through output_op(index, value)
    template <typename opp>
    void real_to_unpad_k(const PaddedRealBuffer<data_t> &rgrid, opp output_op)
    {
        this->real_to_fp(rgrid);
        this->unpad(output_op);
    }

    /// @brief truncate a quadratic product in rgrid to N^3 modes and pad it again, before it is
    /// multiplied with a third field (no-op without padding)
    void dealias_padded_real(PaddedRealBuffer<data_t> &rgrid)
    {
        if (!pad_)
            return;
        this->unpad_and_repad_real(rgrid, [](size_t, auto) {});
    }

    /// @brief as dealias_padded_real, and also write the truncated N^3 modes through output_op(index, value)
    template <typename opp>
    void unpad_and_repad_real(PaddedRealBuffer<data_t> &rgrid, opp output_op)
    {
        this->real_to_fp(rgrid);
        if (!pad_)
        {
            this->unpad(output_op);
            this->fp_to_real(rgrid);
            return;
        }
        // keep the truncated modes in fbuf_ (element by element, so reading and writing it in place is safe)
        this->unpad([&](size_t i, auto v) {
            (*fbuf_)[i] = v;
            output_op(i, v);
        });
        this->pad_insert([&](size_t i, size_t j, size_t k) -> ccomplex_t {
            return fbuf_->kelem(i, j, k);
        });
        this->fp_to_real(rgrid);
    }
};
