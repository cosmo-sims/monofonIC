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
#include <omp.h>

#include <general.hh>
#include <grid_fft.hh>

/// @brief base class for convolutions of two or three fields
/// @tparam data_t 
/// @tparam derived_t 
template <typename data_t, typename derived_t>
class BaseConvolver
{
protected:
    std::array<size_t, 3> np_;
    std::array<real_t, 3> length_;

public:

    /// @brief Construct a new Base Convolver object
    /// @param N linear grid size
    /// @param L physical box size
    BaseConvolver(const std::array<size_t, 3> &N, const std::array<real_t, 3> &L)
        : np_(N), length_(L) {}


    /// @brief Construct a new Base Convolver object [deleted copy constructor]  
    BaseConvolver( const BaseConvolver& ) = delete;
    
    /// @brief destructor (virtual)
    virtual ~BaseConvolver() {}

    /// @brief implements convolution of two Fourier-space fields
    /// @tparam kfunc1 field 1
    /// @tparam kfunc2 field 2
    /// @tparam opp output operator
    template <typename kfunc1, typename kfunc2, typename opp>
    void convolve2(kfunc1 kf1, kfunc2 kf2, opp op) {}

    /// @brief implements convolution of three Fourier-space fields
    /// @tparam kfunc1 field 1
    /// @tparam kfunc2 field 2
    /// @tparam kfunc3 field 3
    /// @tparam opp output operator
    template <typename kfunc1, typename kfunc2, typename kfunc3, typename opp>
    void convolve3(kfunc1 kf1, kfunc2 kf2, kfunc3 kf3, opp op) {}

public:

    /// @brief convolve two gradient fields in Fourier space a_{,i} * b_{,j}
    /// @tparam opp output operator type
    /// @param inl left input field a
    /// @param d1l direction of first gradient (,i)
    /// @param inr right input field b
    /// @param d1r direction of second gradient (,j)
    /// @param output_op output operator
    template <typename opp>
    void convolve_Gradients(Grid_FFT<data_t> &inl, const std::array<int, 1> &d1l,
                            Grid_FFT<data_t> &inr, const std::array<int, 1> &d1r,
                            opp output_op)
    {
        // transform to FS in case fields are not
        inl.FourierTransformForward();
        inr.FourierTransformForward();
        // perform convolution of two gradients
        static_cast<derived_t &>(*this).convolve2(
            // first gradient
            [&inl,&d1l](size_t i, size_t j, size_t k) -> ccomplex_t {
                auto grad1 = inl.gradient(d1l[0],{i,j,k});
                return grad1*inl.kelem(i, j, k);
            },
            // second gradient
            [&inr,&d1r](size_t i, size_t j, size_t k) -> ccomplex_t {
                auto grad1 = inr.gradient(d1r[0],{i,j,k});
                return grad1*inr.kelem(i, j, k);
            },
            // -> output operator
            output_op);
    }

    /// @brief convolve a gradient and a Hessian field in Fourier space a_{,i} * b_{,jk}
    /// @tparam opp output operator type
    /// @param inl left input field a
    /// @param d1l direction of gradient (,i)
    /// @param inr right input field b
    /// @param d2r directions of Hessian (,jk)
    /// @param output_op output operator
    template <typename opp>
    void convolve_Gradient_and_Hessian(Grid_FFT<data_t> &inl, const std::array<int, 1> &d1l,
                                       Grid_FFT<data_t> &inr, const std::array<int, 2> &d2r,
                                       opp output_op)
    {
        // transform to FS in case fields are not
        inl.FourierTransformForward();
        inr.FourierTransformForward();
        // perform convolution of gradient and Hessian
        static_cast<derived_t &>(*this).convolve2(
            // gradient
            [&](size_t i, size_t j, size_t k) -> ccomplex_t {
                auto kk = inl.template get_k<real_t>(i, j, k);
                return ccomplex_t(0.0, -kk[d1l[0]]) * inl.kelem(i, j, k);
            },
            // Hessian
            [&](size_t i, size_t j, size_t k) -> ccomplex_t {
                auto kk = inr.template get_k<real_t>(i, j, k);
                return -kk[d2r[0]] * kk[d2r[1]] * inr.kelem(i, j, k);
            },
            // -> output operator
            output_op);
    }

    /// @brief convolve two Hessian fields in Fourier space a_{,ij} * b_{,kl}
    /// @tparam opp output operator type
    /// @param inl left input field a
    /// @param d2l directions of first Hessian (,ij)
    /// @param inr right input field b
    /// @param d2r directions of second Hessian (,kl)
    /// @param output_op output operator
    template <typename opp>
    void convolve_Hessians(Grid_FFT<data_t> &inl, const std::array<int, 2> &d2l,
                           Grid_FFT<data_t> &inr, const std::array<int, 2> &d2r,
                           opp output_op)
    {
        // transform to FS in case fields are not
        inl.FourierTransformForward();
        inr.FourierTransformForward();
        // perform convolution of Hessians
        static_cast<derived_t &>(*this).convolve2(
            // first Hessian
            [&inl,&d2l](size_t i, size_t j, size_t k) -> ccomplex_t {
                auto grad1 = inl.gradient(d2l[0],{i,j,k});
                auto grad2 = inl.gradient(d2l[1],{i,j,k});
                return grad1*grad2*inl.kelem(i, j, k);
            },
            // second Hessian
            [&inr,&d2r](size_t i, size_t j, size_t k) -> ccomplex_t {
                auto grad1 = inr.gradient(d2r[0],{i,j,k});
                auto grad2 = inr.gradient(d2r[1],{i,j,k});
                return grad1*grad2*inr.kelem(i, j, k);
            },
            // -> output operator
            output_op);
    }

    /// @brief convolve three Hessian fields in Fourier space a_{,ij} * b_{,kl} * c_{,mn}
    /// @tparam opp output operator
    /// @param inl first input field a
    /// @param d2l directions of first Hessian (,ij)
    /// @param inm second input field b
    /// @param d2m directions of second Hessian (,kl)
    /// @param inr third input field c
    /// @param d2r directions of third Hessian (,mn)
    /// @param output_op output operator
    template <typename opp>
    void convolve_Hessians(Grid_FFT<data_t> &inl, const std::array<int, 2> &d2l,
                           Grid_FFT<data_t> &inm, const std::array<int, 2> &d2m,
                           Grid_FFT<data_t> &inr, const std::array<int, 2> &d2r,
                           opp output_op)
    {
        // transform to FS in case fields are not
        inl.FourierTransformForward();
        inm.FourierTransformForward();
        inr.FourierTransformForward();
        // perform convolution of Hessians
        static_cast<derived_t &>(*this).convolve3(
            // first Hessian
            [&inl, &d2l](size_t i, size_t j, size_t k) -> ccomplex_t {
                auto grad1 = inl.gradient(d2l[0],{i,j,k});
                auto grad2 = inl.gradient(d2l[1],{i,j,k});
                return grad1*grad2*inl.kelem(i, j, k);
            },
            // second Hessian
            [&inm, &d2m](size_t i, size_t j, size_t k) -> ccomplex_t {
                auto grad1 = inm.gradient(d2m[0],{i,j,k});
                auto grad2 = inm.gradient(d2m[1],{i,j,k});
                return grad1*grad2*inm.kelem(i, j, k);
            },
            // third Hessian
            [&inr, &d2r](size_t i, size_t j, size_t k) -> ccomplex_t {
                auto grad1 = inr.gradient(d2r[0],{i,j,k});
                auto grad2 = inr.gradient(d2r[1],{i,j,k});
                return grad1*grad2*inr.kelem(i, j, k);
            },
            // -> output operator
            output_op);
    }

    /// @brief convolve Hessian field with sum of two Hessian fields in Fourier space a_{,ij} * (b_{,kl} + c_{,mn})
    /// @tparam opp output operator type
    /// @param inl left input field a
    /// @param d2l directions of first Hessian (,ij)
    /// @param inr right input field b
    /// @param d2r1 directions of second Hessian (,kl)
    /// @param d2r2 directions of third Hessian (,mn)
    /// @param output_op output operator
    template <typename opp>
    void convolve_SumOfHessians(Grid_FFT<data_t> &inl, const std::array<int, 2> &d2l,
                                Grid_FFT<data_t> &inr, const std::array<int, 2> &d2r1, const std::array<int, 2> &d2r2,
                                opp output_op)
    {
        // transform to FS in case fields are not
        inl.FourierTransformForward();
        inr.FourierTransformForward();
        // perform convolution of Hessians
        static_cast<derived_t &>(*this).convolve2(
            // first Hessian
            [&inl, &d2l](size_t i, size_t j, size_t k) -> ccomplex_t {
                auto grad1 = inl.gradient(d2l[0],{i,j,k});
                auto grad2 = inl.gradient(d2l[1],{i,j,k});
                return grad1*grad2*inl.kelem(i, j, k);
            },
            // second two Hessian and sum
            [&inr, &d2r1, &d2r2](size_t i, size_t j, size_t k) -> ccomplex_t {
                auto grad11 = inr.gradient(d2r1[0],{i,j,k});
                auto grad12 = inr.gradient(d2r1[1],{i,j,k});
                auto grad21 = inr.gradient(d2r2[0],{i,j,k});
                auto grad22 = inr.gradient(d2r2[1],{i,j,k});
                return (grad11*grad12+grad21*grad22)*inr.kelem(i, j, k);
            },
            // -> output operator
            output_op);
    }

    /// @brief convolve Hessian field with difference of two Hessian fields in Fourier space a_{,ij} * (b_{,kl} - c_{,mn})
    /// @tparam opp output operator type
    /// @param inl left input field a
    /// @param d2l directions of first Hessian (,ij)
    /// @param inr right input field b
    /// @param d2r1 directions of second Hessian (,kl)
    /// @param d2r2 directions of third Hessian (,mn)
    /// @param output_op output operator
    template <typename opp>
    void convolve_DifferenceOfHessians(Grid_FFT<data_t> &inl, const std::array<int, 2> &d2l,
                                       Grid_FFT<data_t> &inr, const std::array<int, 2> &d2r1, const std::array<int, 2> &d2r2,
                                       opp output_op)
    {
        // transform to FS in case fields are not
        inl.FourierTransformForward();
        inr.FourierTransformForward();
        // perform convolution of Hessians
        static_cast<derived_t &>(*this).convolve2(
            // first Hessian
            [&inl, &d2l](size_t i, size_t j, size_t k) -> ccomplex_t {
                auto grad1 = inl.gradient(d2l[0],{i,j,k});
                auto grad2 = inl.gradient(d2l[1],{i,j,k});
                return grad1*grad2*inl.kelem(i, j, k);
            },
            // second two Hessian and difference
            [&inr, &d2r1, &d2r2](size_t i, size_t j, size_t k) -> ccomplex_t {
                auto grad11 = inr.gradient(d2r1[0],{i,j,k});
                auto grad12 = inr.gradient(d2r1[1],{i,j,k});
                auto grad21 = inr.gradient(d2r2[0],{i,j,k});
                auto grad22 = inr.gradient(d2r2[1],{i,j,k});
                return (grad11*grad12-grad21*grad22)*inr.kelem(i, j, k);
            },
            output_op);
    }
    
    /// @brief performs the multiplication of two fields by convolving them in Fourier space
    /// @tparam opp output operator type
    /// @param inl left input field a)
    /// @param inr right input field b
    /// @param output_op output operator
    template <typename opp> // TOMA
    void multiply_field(Grid_FFT<data_t> &inl, Grid_FFT<data_t> &inr, opp output_op)
    {
        // transform to FS in case fields are not
        inl.FourierTransformForward();
        inr.FourierTransformForward();
        // perform convolution of Hessians
        static_cast<derived_t &>(*this).convolve2(
            [&inl](size_t i, size_t j, size_t k) -> ccomplex_t {return  inl.kelem(i, j, k); },
            [&inr](size_t i, size_t j, size_t k) -> ccomplex_t {return  inr.kelem(i, j, k); },
            output_op);
    }
};

//! low-level implementation of convolutions -- naive convolution class, ignoring aliasing (no padding)
template <typename data_t>
class NaiveConvolver : public BaseConvolver<data_t, NaiveConvolver<data_t>>
{
protected:
    /// @brief buffer for Fourier transformed fields
    Grid_FFT<data_t> *fbuf1_, *fbuf2_;

    /// @brief number of points in each direction
    using BaseConvolver<data_t, NaiveConvolver<data_t>>::np_;

    /// @brief length of each direction
    using BaseConvolver<data_t, NaiveConvolver<data_t>>::length_;

public:
    /// @brief constructor
    /// @param N number of points in each direction
    /// @param L length of each direction
    NaiveConvolver(const std::array<size_t, 3> &N, const std::array<real_t, 3> &L)
        : BaseConvolver<data_t, NaiveConvolver<data_t>>(N, L)
    {
        fbuf1_ = new Grid_FFT<data_t>(N, length_, true, kspace_id);
        fbuf2_ = new Grid_FFT<data_t>(N, length_, true, kspace_id);
    }

    /// @brief destructor
    ~NaiveConvolver()
    {
        delete fbuf1_;
        delete fbuf2_;
    }

    /// @brief convolution of two fields
    template <typename kfunc1, typename kfunc2, typename opp>
    void convolve2(kfunc1 kf1, kfunc2 kf2, opp output_op)
    {
        //... prepare data 1
        fbuf1_->FourierTransformForward(false);
        this->copy_in(kf1, *fbuf1_);

        //... prepare data 2
        fbuf2_->FourierTransformForward(false);
        this->copy_in(kf2, *fbuf2_);

        //... convolve
        fbuf1_->FourierTransformBackward();
        fbuf2_->FourierTransformBackward();

#pragma omp parallel for
        for (size_t i = 0; i < fbuf1_->ntot_; ++i)
        {
            (*fbuf2_).relem(i) *= (*fbuf1_).relem(i);
        }
        fbuf2_->FourierTransformForward();
        // fbuf2_->dealias();
//... copy data back
#pragma omp parallel for
        for (size_t i = 0; i < fbuf2_->ntot_; ++i)
        {
            output_op(i, (*fbuf2_)[i]);
        }


    }

    /// @brief convolution of three fields
    template <typename kfunc1, typename kfunc2, typename kfunc3, typename opp>
    void convolve3(kfunc1 kf1, kfunc2 kf2, kfunc3 kf3, opp output_op)
    {
        //... prepare data 1
        fbuf1_->FourierTransformForward(false);
        this->copy_in(kf1, *fbuf1_);

        //... prepare data 2
        fbuf2_->FourierTransformForward(false);
        this->copy_in(kf2, *fbuf2_);

        //... convolve
        fbuf1_->FourierTransformBackward();
        fbuf2_->FourierTransformBackward();

#pragma omp parallel for
        for (size_t i = 0; i < fbuf1_->ntot_; ++i)
        {
            (*fbuf2_).relem(i) *= (*fbuf1_).relem(i);
        }

        //... prepare data 2
        fbuf1_->FourierTransformForward(false);
        this->copy_in(kf3, *fbuf1_);

        //... convolve
        fbuf1_->FourierTransformBackward();

#pragma omp parallel for
        for (size_t i = 0; i < fbuf1_->ntot_; ++i)
        {
            (*fbuf2_).relem(i) *= (*fbuf1_).relem(i);
        }

        fbuf2_->FourierTransformForward();
//... copy data back
#pragma omp parallel for
        for (size_t i = 0; i < fbuf2_->ntot_; ++i)
        {
            output_op(i, (*fbuf2_)[i]);
        }
    }

//--------------------------------------------------------------------------------------------------------
private:

    /// @brief copy data into a grid
    /// @tparam kfunc abstract function type generating data
    /// @param kf abstract function generating data
    /// @param g grid to copy data into
    template <typename kfunc>
    void copy_in(kfunc kf, Grid_FFT<data_t> &g)
    {
#pragma omp parallel for
        for (size_t i = 0; i < g.size(0); ++i)
        {
            for (size_t j = 0; j < g.size(1); ++j)
            {
                for (size_t k = 0; k < g.size(2); ++k)
                {
                    g.kelem(i, j, k) = kf(i, j, k);
                }
            }
        }
    }
};

//! convolution class, respecting Orszag's 3/2 rule (padding in Fourier space to avoid aliasing)
//!
//! Memory-lean variant: only the outer axis x is padded for the whole field. The fields are
//! transformed to real space along x. Each padded x-slice is then padded and transformed in y,
//! and each of its rows is padded in z, transformed, multiplied and transformed back, one slice
//! at a time. This gives the same retained modes as padding all axes at once, but needs only
//! two x-padded fields (~3 N^3 reals) plus two y-padded slices, instead of two fully padded
//! (3N/2)^3 fields. All threads work on the same slice, each with its own serial FFTs.
//! Input Nyquist modes are dropped and output Nyquist modes are zero.
template <typename data_t>
class OrszagConvolver : public BaseConvolver<data_t, OrszagConvolver<data_t>>
{
private:
    using BaseConvolver<data_t, OrszagConvolver<data_t>>::np_;
    using BaseConvolver<data_t, OrszagConvolver<data_t>>::length_;

    std::array<size_t, 3> mp_; //!< padded grid size (3N/2)
    size_t nzh_, mzh_;         //!< number of complex z-modes of the compact and padded grid

    //! the x-padded fields have the k-space layout of the grid with x padded to mp_[0], i.e.
    //! [nout_][mp_[0]][nin_]: serial [1][M0][N1*nzh], MPI (transposed) [local_ny][M0][nzh]
    size_t nout_, nin_;
    size_t gsize0_, gsize1_; //!< local k-space grid size along the two outer dimensions
    ptrdiff_t ny_start_;     //!< first local y-plane in k-space
    ptrdiff_t nx_local_;     //!< number of local padded x-slices [N1][nzh] after the transpose

    //! x-slices are padded in y into [M1][nzhb_] (one per field), then each row is padded in z
    //! to [mzh] (one per field and thread). All threads work on the same slice with serial FFTs.
    static constexpr size_t colblock_ = 8; //!< number of y-columns transformed together
    size_t nzhb_;                          //!< row length of the y-padded slices (multiple of colblock_)
    size_t rowsz_;                         //!< length of a padded row (aligned)

    ccomplex_t *f1p_, *f2p_;   //!< x-padded fields
    ccomplex_t *slicebuf_;     //!< two y-padded slices [M1][nzhb_]
    ccomplex_t *rowbuf_;       //!< per thread: two padded rows [mzh]
    fftw_plan_t plan_x_bwd_, plan_x_fwd_, plan_y_bwd_, plan_y_fwd_, plan_z_c2r_, plan_z_r2c_;
#if defined(USE_MPI)
    fftw_plan_t plan_transpose_, plan_transpose_back_;
#endif

public:

    /// @brief constructor
    /// @param N grid size
    /// @param L grid length
    OrszagConvolver(const std::array<size_t, 3> &N, const std::array<real_t, 3> &L)
        : BaseConvolver<data_t, OrszagConvolver<data_t>>(N, L),
          mp_({3 * N[0] / 2, 3 * N[1] / 2, 3 * N[2] / 2}), nzh_(N[2] / 2 + 1), mzh_(mp_[2] / 2 + 1),
          plan_x_bwd_(nullptr), plan_x_fwd_(nullptr)
    {
        size_t fsize = mp_[0] * np_[1] * nzh_; // size of one x-padded field (complex)
#if !defined(USE_MPI)
        nout_ = 1;
        nin_ = np_[1] * nzh_;
        gsize0_ = np_[0];
        gsize1_ = np_[1];
        ny_start_ = 0;
        nx_local_ = mp_[0];
#else
        // k-space distribution of the grids (y-planes), cf. Grid_FFT::allocate
        ptrdiff_t l0, s0, ny_local, ny_start;
        FFTW_API(mpi_local_size_3d_transposed)(np_[0], np_[1], np_[2], MPI_COMM_WORLD, &l0, &s0, &ny_local, &ny_start);

        // transposes [N1][M0] <-> [M0][N1] of tuples of nzh complex numbers
        const ptrdiff_t nt[2] = {ptrdiff_t(np_[1]), ptrdiff_t(mp_[0])}, ntb[2] = {nt[1], nt[0]};
        ptrdiff_t ly, sy, lx, sx, lxb, sxb, lyb, syb;
        size_t alloc = FFTW_API(mpi_local_size_many_transposed)(2, nt, 2 * nzh_, FFTW_MPI_DEFAULT_BLOCK, FFTW_MPI_DEFAULT_BLOCK,
                                                                MPI_COMM_WORLD, &ly, &sy, &lx, &sx);
        size_t allocb = FFTW_API(mpi_local_size_many_transposed)(2, ntb, 2 * nzh_, FFTW_MPI_DEFAULT_BLOCK, FFTW_MPI_DEFAULT_BLOCK,
                                                                 MPI_COMM_WORLD, &lxb, &sxb, &lyb, &syb);
        if (ly != ny_local || sy != ny_start || lyb != ny_local || syb != ny_start || lxb != lx || sxb != sx)
        {
            music::elog << "OrszagConvolver: inconsistent MPI domain decomposition" << std::endl;
            throw std::runtime_error("OrszagConvolver: inconsistent MPI domain decomposition");
        }
        nout_ = ny_local;
        nin_ = nzh_;
        gsize0_ = ny_local;
        gsize1_ = np_[0];
        ny_start_ = ny_start;
        nx_local_ = lx;
        fsize = std::max({(alloc + 1) / 2, (allocb + 1) / 2, size_t(ny_local) * mp_[0] * nzh_, size_t(lx) * np_[1] * nzh_});
#endif
        f1p_ = reinterpret_cast<ccomplex_t *>(FFTW_API(malloc)(fsize * sizeof(ccomplex_t)));
        f2p_ = reinterpret_cast<ccomplex_t *>(FFTW_API(malloc)(fsize * sizeof(ccomplex_t)));

        nzhb_ = (nzh_ + colblock_ - 1) / colblock_ * colblock_;
        rowsz_ = (mzh_ + 3) / 4 * 4; // keep every row SIMD-aligned
        slicebuf_ = reinterpret_cast<ccomplex_t *>(FFTW_API(malloc)(2 * mp_[1] * nzhb_ * sizeof(ccomplex_t)));
        rowbuf_ = reinterpret_cast<ccomplex_t *>(FFTW_API(malloc)(2 * omp_get_max_threads() * rowsz_ * sizeof(ccomplex_t)));

        // FFTs along x of all local lines (threaded)
        if (nout_ > 0)
        {
            FFTW_API(iodim64) dim = {ptrdiff_t(mp_[0]), ptrdiff_t(nin_), ptrdiff_t(nin_)};
            FFTW_API(iodim64) hdims[2] = {{ptrdiff_t(nout_), ptrdiff_t(mp_[0] * nin_), ptrdiff_t(mp_[0] * nin_)},
                                          {ptrdiff_t(nin_), 1, 1}};
            auto p = reinterpret_cast<complex_t *>(f1p_);
            plan_x_bwd_ = FFTW_API(plan_guru64_dft)(1, &dim, 2, hdims, p, p, FFTW_BACKWARD, FFTW_RUNMODE);
            plan_x_fwd_ = FFTW_API(plan_guru64_dft)(1, &dim, 2, hdims, p, p, FFTW_FORWARD, FFTW_RUNMODE);
        }

        // FFTs of a block of y-columns and of a single z-row, executed concurrently by the threads, hence single-threaded
#if defined(USE_FFTW_THREADS)
        if (CONFIG::FFTW_threads_ok)
            FFTW_API(plan_with_nthreads)(1);
#endif
        const int ny = int(mp_[1]);
        auto c = reinterpret_cast<complex_t *>(slicebuf_);
        plan_y_bwd_ = FFTW_API(plan_many_dft)(1, &ny, colblock_, c, nullptr, nzhb_, 1, c, nullptr, nzhb_, 1, FFTW_BACKWARD, FFTW_RUNMODE);
        plan_y_fwd_ = FFTW_API(plan_many_dft)(1, &ny, colblock_, c, nullptr, nzhb_, 1, c, nullptr, nzhb_, 1, FFTW_FORWARD, FFTW_RUNMODE);
        plan_z_c2r_ = FFTW_API(plan_dft_c2r_1d)(mp_[2], reinterpret_cast<complex_t *>(rowbuf_), reinterpret_cast<real_t *>(rowbuf_), FFTW_RUNMODE);
        plan_z_r2c_ = FFTW_API(plan_dft_r2c_1d)(mp_[2], reinterpret_cast<real_t *>(rowbuf_), reinterpret_cast<complex_t *>(rowbuf_), FFTW_RUNMODE);
#if defined(USE_FFTW_THREADS)
        if (CONFIG::FFTW_threads_ok)
            FFTW_API(plan_with_nthreads)(CONFIG::num_threads);
#endif

#if defined(USE_MPI)
        auto r = reinterpret_cast<real_t *>(f1p_);
        plan_transpose_ = FFTW_API(mpi_plan_many_transpose)(nt[0], nt[1], 2 * nzh_, FFTW_MPI_DEFAULT_BLOCK, FFTW_MPI_DEFAULT_BLOCK,
                                                            r, r, MPI_COMM_WORLD, FFTW_RUNMODE);
        plan_transpose_back_ = FFTW_API(mpi_plan_many_transpose)(ntb[0], ntb[1], 2 * nzh_, FFTW_MPI_DEFAULT_BLOCK, FFTW_MPI_DEFAULT_BLOCK,
                                                                 r, r, MPI_COMM_WORLD, FFTW_RUNMODE);
#endif
        music::dlog.Print("[Conv] Orszag convolver allocated %.1f MB per task", double(2 * fsize + 2 * mp_[1] * nzhb_ + 2 * omp_get_max_threads() * rowsz_) * sizeof(ccomplex_t) / (1 << 20));
    }

    /// @brief destructor
    ~OrszagConvolver()
    {
        for (auto p : {plan_x_bwd_, plan_x_fwd_, plan_y_bwd_, plan_y_fwd_, plan_z_c2r_, plan_z_r2c_})
            if (p != nullptr)
                FFTW_API(destroy_plan)(p);
#if defined(USE_MPI)
        FFTW_API(destroy_plan)(plan_transpose_);
        FFTW_API(destroy_plan)(plan_transpose_back_);
#endif
        FFTW_API(free)(f1p_);
        FFTW_API(free)(f2p_);
        FFTW_API(free)(slicebuf_);
        FFTW_API(free)(rowbuf_);
    }

    /// @brief convolve two fields
    /// @tparam kfunc1 abstract function type generating data for the first field
    /// @tparam kfunc2 abstract function type generating data for the second field
    /// @tparam opp abstract function type for the output operation
    template <typename kfunc1, typename kfunc2, typename opp>
    void convolve2(kfunc1 kf1, kfunc2 kf2, opp output_op)
    {
        this->pad_insert(kf1, f1p_);
        this->pad_insert(kf2, f2p_);
        this->multiply();
        this->unpad(output_op);
    }

    /// @brief convolve three fields
    /// @tparam kfunc1 abstract function type generating data for the first field
    /// @tparam kfunc2 abstract function type generating data for the second field
    /// @tparam kfunc3 abstract function type generating data for the third field
    /// @tparam opp abstract function type for the output operation
    template <typename kfunc1, typename kfunc2, typename kfunc3, typename opp>
    void convolve3(kfunc1 kf1, kfunc2 kf2, kfunc3 kf3, opp output_op)
    {
        this->pad_insert(kf1, f1p_);
        this->pad_insert(kf2, f2p_);
        this->multiply();
        this->zero_xgap(f1p_); // truncate the product to the compact grid, keep it x-padded
        this->pad_insert(kf3, f2p_);
        this->multiply();
        this->unpad(output_op);
    }

private:

    //! padded index along x for compact index x (x != N0/2)
    size_t xpad(size_t x) const { return (x > np_[0] / 2) ? x + mp_[0] - np_[0] : x; }

    //! index in the x-padded field for the k-space grid index (i,j,k)
    size_t xpadded_index(size_t i, size_t j, size_t k) const
    {
#if !defined(USE_MPI)
        return xpad(i) * nin_ + j * nzh_ + k;
#else
        return (i * mp_[0] + xpad(j)) * nin_ + k;
#endif
    }

    //! compact x-index of k-space grid index (i,j)
    size_t xindex(size_t i, size_t j) const { return bool(GRID_FFT_DISTRIBUTED) ? j : i; }

    //! compact global y-index of k-space grid index (i,j)
    size_t yindex(size_t i, size_t j) const { return bool(GRID_FFT_DISTRIBUTED) ? i + ny_start_ : j; }

    //! zero the x-modes |kx| >= N0/2 (incl. Nyquist) of an x-padded field
    void zero_xgap(ccomplex_t *fp)
    {
        const size_t gapsz = (mp_[0] - np_[0] + 1) * nin_;
        #pragma omp parallel for
        for (size_t l = 0; l < nout_; ++l)
            std::fill_n(fp + (l * mp_[0] + np_[0] / 2) * nin_, gapsz, ccomplex_t(0.0));
    }

    /// @brief insert a field into an x-padded array, dropping Nyquist modes
    /// @tparam kdep_functor abstract function type generating data for the field
    /// @param kfunc abstract function generating data for the field
    /// @param fp x-padded field to insert into
    template <typename kdep_functor>
    void pad_insert(kdep_functor kfunc, ccomplex_t *fp)
    {
        this->zero_xgap(fp);

        #pragma omp parallel for
        for (size_t i = 0; i < gsize0_; ++i)
        {
            for (size_t j = 0; j < gsize1_; ++j)
            {
                if (xindex(i, j) == np_[0] / 2)
                    continue;
                const bool ynyq = (yindex(i, j) == np_[1] / 2);
                const size_t ip = xpadded_index(i, j, 0);
                for (size_t k = 0; k < nzh_; ++k)
                {
                    fp[ip + k] = (ynyq || k == np_[2] / 2) ? ccomplex_t(0.0) : ccomplex_t(kfunc(i, j, k));
                }
            }
        }
    }

    /// @brief dealiased product f1p_ * f2p_ of two x-padded fields, result is stored x-padded in f1p_
    void multiply()
    {
        // normalisation of the unnormalised FFTs, the input fields are normalised by 1/sqrt(N^3)
        const real_t norm = real_t(1.0) / (std::sqrt(real_t(np_[0]) * real_t(np_[1]) * real_t(np_[2])) * real_t(mp_[0]) * real_t(mp_[1]) * real_t(mp_[2]));

        // transform along x, then redistribute into x-slices [nx_local][N1][nzh]
        for (auto fp : {f1p_, f2p_})
        {
            if (plan_x_bwd_ != nullptr)
                FFTW_API(execute_dft)(plan_x_bwd_, reinterpret_cast<complex_t *>(fp), reinterpret_cast<complex_t *>(fp));
#if defined(USE_MPI)
            FFTW_API(mpi_execute_r2r)(plan_transpose_, reinterpret_cast<real_t *>(fp), reinterpret_cast<real_t *>(fp));
#endif
        }

        // pad, transform, multiply and truncate one slice after the other, all threads work on the same slice
        const size_t slicesz = np_[1] * nzh_, nblocks = nzhb_ / colblock_;
        ccomplex_t *ys[2] = {slicebuf_, slicebuf_ + mp_[1] * nzhb_};

        #pragma omp parallel
        {
            ccomplex_t *r1 = rowbuf_ + 2 * omp_get_thread_num() * rowsz_, *r2 = r1 + rowsz_;

            for (ptrdiff_t ix = 0; ix < nx_local_; ++ix)
            {
                ccomplex_t *fs[2] = {f1p_ + ix * slicesz, f2p_ + ix * slicesz};

                // pad in y and transform, by blocks of columns: padded row jp holds compact row j, or zeros
                #pragma omp for schedule(dynamic)
                for (size_t l = 0; l < 2 * nblocks; ++l)
                {
                    const ccomplex_t *f = fs[l / nblocks];
                    ccomplex_t *y = ys[l / nblocks] + (l % nblocks) * colblock_;
                    const size_t k0 = (l % nblocks) * colblock_;
                    for (size_t jp = 0; jp < mp_[1]; ++jp)
                    {
                        const size_t j = (jp <= np_[1] / 2) ? jp : jp + np_[1] - mp_[1];
                        const bool zero = (jp > np_[1] / 2 && jp + np_[1] <= mp_[1] + np_[1] / 2);
                        for (size_t k = 0; k < colblock_; ++k)
                            y[jp * nzhb_ + k] = (zero || k0 + k >= nzh_) ? ccomplex_t(0.0) : f[j * nzh_ + k0 + k];
                    }
                    FFTW_API(execute_dft)(plan_y_bwd_, reinterpret_cast<complex_t *>(y), reinterpret_cast<complex_t *>(y));
                }

                // pad each row in z, transform, multiply, transform back and truncate
                #pragma omp for schedule(dynamic, 4)
                for (size_t jp = 0; jp < mp_[1]; ++jp)
                {
                    ccomplex_t *y1 = ys[0] + jp * nzhb_, *y2 = ys[1] + jp * nzhb_;
                    for (size_t k = 0; k < mzh_; ++k)
                    {
                        r1[k] = (k < nzh_) ? y1[k] : ccomplex_t(0.0);
                        r2[k] = (k < nzh_) ? y2[k] : ccomplex_t(0.0);
                    }
                    FFTW_API(execute_dft_c2r)(plan_z_c2r_, reinterpret_cast<complex_t *>(r1), reinterpret_cast<real_t *>(r1));
                    FFTW_API(execute_dft_c2r)(plan_z_c2r_, reinterpret_cast<complex_t *>(r2), reinterpret_cast<real_t *>(r2));

                    real_t *x1 = reinterpret_cast<real_t *>(r1), *x2 = reinterpret_cast<real_t *>(r2);
                    for (size_t l = 0; l < mp_[2]; ++l)
                        x1[l] *= x2[l];

                    FFTW_API(execute_dft_r2c)(plan_z_r2c_, x1, reinterpret_cast<complex_t *>(r1));

                    // zero the z-Nyquist mode since it is not unique after convolution
                    for (size_t k = 0; k < nzh_; ++k)
                        y1[k] = (k == np_[2] / 2) ? ccomplex_t(0.0) : r1[k];
                }

                // transform back in y and truncate, by blocks of columns, zero the y-Nyquist mode
                #pragma omp for schedule(dynamic)
                for (size_t l = 0; l < nblocks; ++l)
                {
                    ccomplex_t *y = ys[0] + l * colblock_;
                    const size_t k0 = l * colblock_, nk = std::min(colblock_, nzh_ - std::min(nzh_, k0));
                    FFTW_API(execute_dft)(plan_y_fwd_, reinterpret_cast<complex_t *>(y), reinterpret_cast<complex_t *>(y));
                    for (size_t j = 0; j < np_[1]; ++j)
                    {
                        const size_t jp = (j > np_[1] / 2) ? j + mp_[1] - np_[1] : j;
                        for (size_t k = 0; k < nk; ++k)
                            fs[0][j * nzh_ + k0 + k] = (j == np_[1] / 2) ? ccomplex_t(0.0) : y[jp * nzhb_ + k] * norm;
                    }
                }
            }
        }

        // back to the k-space distribution, transform along x
#if defined(USE_MPI)
        FFTW_API(mpi_execute_r2r)(plan_transpose_back_, reinterpret_cast<real_t *>(f1p_), reinterpret_cast<real_t *>(f1p_));
#endif
        if (plan_x_fwd_ != nullptr)
            FFTW_API(execute_dft)(plan_x_fwd_, reinterpret_cast<complex_t *>(f1p_), reinterpret_cast<complex_t *>(f1p_));
    }

    /// @brief unpad the result of a convolution and write it to an output operator
    /// @tparam operator_t abstract function type for the output operation
    /// @param output_op abstract function to write the result to
    template <typename operator_t>
    void unpad(operator_t output_op)
    {
        #pragma omp parallel for
        for (size_t i = 0; i < gsize0_; ++i)
        {
            for (size_t j = 0; j < gsize1_; ++j)
            {
                const bool xnyq = (xindex(i, j) == np_[0] / 2);
                const size_t ip = xpadded_index(i, j, 0);
                const size_t idx = (i * gsize1_ + j) * nzh_;
                for (size_t k = 0; k < nzh_; ++k)
                {
                    // output operators act on the real and imaginary parts of the k-space data
                    const ccomplex_t v = xnyq ? ccomplex_t(0.0) : f1p_[ip + k];
                    output_op(2 * (idx + k), std::real(v));
                    output_op(2 * (idx + k) + 1, std::imag(v));
                }
            }
        }
    }
};
