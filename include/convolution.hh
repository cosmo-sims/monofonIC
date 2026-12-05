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

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <vector>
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

    /// @brief implements the square of one Fourier-space field (needs one field buffer less than convolve2)
    /// @tparam kfunc field
    /// @tparam opp output operator
    template <typename kfunc, typename opp>
    void convolve_square(kfunc kf, opp op) {}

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

    /// @brief free buffers that are only needed for convolutions of three fields (if any)
    void release_triple() {}

    /// @brief select the legacy evaluation of products of three fields (if the convolver has one)
    void set_legacy_triple(bool) {}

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
        // the square of one Hessian needs only one field buffer
        if (&inl == &inr && ((d2l[0] == d2r[0] && d2l[1] == d2r[1]) || (d2l[0] == d2r[1] && d2l[1] == d2r[0])))
        {
            static_cast<derived_t &>(*this).convolve_square(
                [&inl,&d2l](size_t i, size_t j, size_t k) -> ccomplex_t {
                    auto grad1 = inl.gradient(d2l[0],{i,j,k});
                    auto grad2 = inl.gradient(d2l[1],{i,j,k});
                    return grad1*grad2*inl.kelem(i, j, k);
                },
                output_op);
            return;
        }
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

    /// @brief square of the sum of three Hessians of one field in Fourier space (a_{,ij} + a_{,kl} + a_{,mn})^2
    /// @tparam opp output operator type
    /// @param in input field a
    /// @param d2a directions of first Hessian (,ij)
    /// @param d2b directions of second Hessian (,kl)
    /// @param d2c directions of third Hessian (,mn)
    /// @param output_op output operator
    template <typename opp>
    void convolve_SumOfHessiansSquare(Grid_FFT<data_t> &in, const std::array<int, 2> &d2a,
                                      const std::array<int, 2> &d2b, const std::array<int, 2> &d2c,
                                      opp output_op)
    {
        // transform to FS in case field is not
        in.FourierTransformForward();
        static_cast<derived_t &>(*this).convolve_square(
            [&in, &d2a, &d2b, &d2c](size_t i, size_t j, size_t k) -> ccomplex_t {
                auto grad11 = in.gradient(d2a[0],{i,j,k});
                auto grad12 = in.gradient(d2a[1],{i,j,k});
                auto grad21 = in.gradient(d2b[0],{i,j,k});
                auto grad22 = in.gradient(d2b[1],{i,j,k});
                auto grad31 = in.gradient(d2c[0],{i,j,k});
                auto grad32 = in.gradient(d2c[1],{i,j,k});
                return (grad11*grad12+grad21*grad22+grad31*grad32)*in.kelem(i, j, k);
            },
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

    /// @brief performs the multiplication of three fields by convolving them in Fourier space
    /// @tparam opp output operator type
    /// @param inl first input field a
    /// @param inm second input field b
    /// @param inr third input field c
    /// @param output_op output operator
    template <typename opp>
    void multiply_field(Grid_FFT<data_t> &inl, Grid_FFT<data_t> &inm, Grid_FFT<data_t> &inr, opp output_op)
    {
        // transform to FS in case fields are not
        inl.FourierTransformForward();
        inm.FourierTransformForward();
        inr.FourierTransformForward();
        // perform convolution of the three fields
        static_cast<derived_t &>(*this).convolve3(
            [&inl](size_t i, size_t j, size_t k) -> ccomplex_t {return  inl.kelem(i, j, k); },
            [&inm](size_t i, size_t j, size_t k) -> ccomplex_t {return  inm.kelem(i, j, k); },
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

    /// @brief square of one field
    template <typename kfunc, typename opp>
    void convolve_square(kfunc kf, opp output_op)
    {
        fbuf1_->FourierTransformForward(false);
        this->copy_in(kf, *fbuf1_);
        fbuf1_->FourierTransformBackward();

#pragma omp parallel for
        for (size_t i = 0; i < fbuf1_->ntot_; ++i)
        {
            (*fbuf1_).relem(i) *= (*fbuf1_).relem(i);
        }
        fbuf1_->FourierTransformForward();
#pragma omp parallel for
        for (size_t i = 0; i < fbuf1_->ntot_; ++i)
        {
            output_op(i, (*fbuf1_)[i]);
        }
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
//! Products of three fields need 2N points per dimension: y and z are padded as above, x is
//! covered by two unpadded passes, the second shifted by half a cell. This takes four compact
//! fields, two of them allocated only until release_triple().
//! Input Nyquist modes are dropped and output Nyquist modes are zero.
template <typename data_t>
class OrszagConvolver : public BaseConvolver<data_t, OrszagConvolver<data_t>>
{
private:
    using BaseConvolver<data_t, OrszagConvolver<data_t>>::np_;
    using BaseConvolver<data_t, OrszagConvolver<data_t>>::length_;

    //! the grid on which a product of nf fields is evaluated, with the plans and scratch space to get there.
    //! The fields have the k-space layout of the grid with x of length m[0], i.e. [nout_][m[0]][nin_]
    struct level_t
    {
        int nf = 0;                     //!< number of fields that are multiplied
        std::array<size_t, 3> m{};      //!< grid size along x, y and z
        size_t mzh = 0;                 //!< number of complex z-modes of the padded grid
        size_t rowsz = 0;               //!< length of a padded row (aligned)
        size_t fsize = 0;               //!< required size of a field buffer (complex numbers)
        ptrdiff_t nx_local = 0;         //!< number of local x-slices [N1][nzh] after the transpose
        ccomplex_t *slicebuf = nullptr; //!< nf y-padded slices [m[1]][nzhb_]
        ccomplex_t *rowbuf = nullptr;   //!< per thread: nf padded rows [mzh]
        fftw_plan_t x_bwd = nullptr, x_fwd = nullptr, y_bwd = nullptr, y_fwd = nullptr, z_c2r = nullptr, z_r2c = nullptr;
        fftw_plan_t transpose = nullptr, transpose_back = nullptr;
    };

    size_t nzh_; //!< number of complex z-modes of the compact grid

    //! k-space layout of the fields: serial [1][m0][N1*nzh], MPI (transposed) [local_ny][m0][nzh]
    size_t nout_, nin_;
    size_t gsize0_, gsize1_; //!< local k-space grid size along the two outer dimensions
    ptrdiff_t ny_start_;     //!< first local y-plane in k-space

    //! x-slices are padded in y into [m1][nzhb_] (one per field), then each row is padded in z
    //! to [mzh] (one per field and thread). All threads work on the same slice with serial FFTs.
    static constexpr size_t colblock_ = 8; //!< number of y-columns transformed together
    size_t nzhb_;                          //!< row length of the y-padded slices (multiple of colblock_)

    level_t pair_;   //!< products of two fields: 3N/2 points along x, y and z
    level_t triple_; //!< products of three fields: 2N points along y and z, two shifted passes of N points along x

    size_t fsize_;                   //!< size of a field buffer (complex numbers)
    ccomplex_t *f1p_, *f2p_;         //!< field buffers, the second one is allocated when two fields are multiplied
    ccomplex_t *f3p_, *f4p_;         //!< additional field buffers for triple products, allocated on demand
    std::vector<ccomplex_t> xphase_; //!< phase factors that shift a field by half a cell along x
    bool legacy_triple_ = false;     //!< products of three fields as two successive products of two fields

public:

    /// @brief constructor
    /// @param N grid size
    /// @param L grid length
    OrszagConvolver(const std::array<size_t, 3> &N, const std::array<real_t, 3> &L)
        : BaseConvolver<data_t, OrszagConvolver<data_t>>(N, L), nzh_(N[2] / 2 + 1), f2p_(nullptr), f3p_(nullptr), f4p_(nullptr)
    {
#if !defined(USE_MPI)
        nout_ = 1;
        nin_ = np_[1] * nzh_;
        gsize0_ = np_[0];
        gsize1_ = np_[1];
        ny_start_ = 0;
#else
        // k-space distribution of the grids (y-planes), cf. Grid_FFT::allocate
        ptrdiff_t l0, s0, ny_local, ny_start;
        FFTW_API(mpi_local_size_3d_transposed)(np_[0], np_[1], np_[2], MPI_COMM_WORLD, &l0, &s0, &ny_local, &ny_start);
        nout_ = ny_local;
        nin_ = nzh_;
        gsize0_ = ny_local;
        gsize1_ = np_[0];
        ny_start_ = ny_start;
#endif
        nzhb_ = (nzh_ + colblock_ - 1) / colblock_ * colblock_;

        xphase_.resize(np_[0]);
        for (size_t x = 0; x < np_[0]; ++x)
        {
            const double kx = (x > np_[0] / 2) ? double(x) - double(np_[0]) : double(x);
            xphase_[x] = ccomplex_t(std::polar(1.0, M_PI * kx / double(np_[0])));
        }

        this->set_layout(pair_, 2, {3 * N[0] / 2, 3 * N[1] / 2, 3 * N[2] / 2});
        this->set_layout(triple_, 3, {N[0], 2 * N[1], 2 * N[2]});

        // all field buffers have the same size, so that they can be used for both kinds of products
        fsize_ = std::max(pair_.fsize, triple_.fsize);
        f1p_ = reinterpret_cast<ccomplex_t *>(FFTW_API(malloc)(fsize_ * sizeof(ccomplex_t)));

        this->prepare(pair_);

        music::dlog.Print("[Conv] Orszag convolver allocated %.1f MB per task", double(fsize_ + 2 * pair_.m[1] * nzhb_ + 2 * omp_get_max_threads() * pair_.rowsz) * sizeof(ccomplex_t) / (1 << 20));
    }

    /// @brief destructor
    ~OrszagConvolver()
    {
        this->release(pair_);
        this->release_triple();
        FFTW_API(free)(f1p_);
        if (f2p_ != nullptr)
            FFTW_API(free)(f2p_);
    }

    /// @brief free the additional buffers and plans that products of three fields need.
    /// They are set up again by the next call of convolve3.
    void release_triple()
    {
        this->release(triple_);
        if (f3p_ != nullptr)
            FFTW_API(free)(f3p_);
        if (f4p_ != nullptr)
            FFTW_API(free)(f4p_);
        f3p_ = f4p_ = nullptr;
    }

    /// @brief evaluate products of three fields as in versions up to v1.1b: two successive 3/2-rule
    /// products, (f1 * f2) * f3, where f1 * f2 is truncated to the modes of the grid before it is
    /// multiplied with f3. This is free of aliasing, but it is not the truncated product of the
    /// three fields and it depends on their order. Only meant to reproduce ICs of earlier versions.
    void set_legacy_triple(bool legacy) { legacy_triple_ = legacy; }

    /// @brief square of one field, uses only the first field buffer
    /// @tparam kfunc abstract function type generating data for the field
    /// @tparam opp abstract function type for the output operation
    template <typename kfunc, typename opp>
    void convolve_square(kfunc kf, opp output_op)
    {
        ccomplex_t *f[1] = {f1p_};
        this->insert(kf, f[0], pair_, false);
        this->multiply(f, pair_, true);
        this->unpad(output_op, pair_, f[0], nullptr);
    }

    /// @brief convolve two fields
    /// @tparam kfunc1 abstract function type generating data for the first field
    /// @tparam kfunc2 abstract function type generating data for the second field
    /// @tparam opp abstract function type for the output operation
    template <typename kfunc1, typename kfunc2, typename opp>
    void convolve2(kfunc1 kf1, kfunc2 kf2, opp output_op)
    {
        this->allocate_second_buffer();
        ccomplex_t *f[2] = {f1p_, f2p_};
        this->insert(kf1, f[0], pair_, false);
        this->insert(kf2, f[1], pair_, false);
        this->multiply(f, pair_);
        this->unpad(output_op, pair_, f[0], nullptr);
    }

    /// @brief convolve three fields
    /// @tparam kfunc1 abstract function type generating data for the first field
    /// @tparam kfunc2 abstract function type generating data for the second field
    /// @tparam kfunc3 abstract function type generating data for the third field
    /// @tparam opp abstract function type for the output operation
    template <typename kfunc1, typename kfunc2, typename kfunc3, typename opp>
    void convolve3(kfunc1 kf1, kfunc2 kf2, kfunc3 kf3, opp output_op)
    {
        this->allocate_second_buffer();
        if (legacy_triple_)
        {
            ccomplex_t *f[2] = {f1p_, f2p_};
            this->insert(kf1, f[0], pair_, false);
            this->insert(kf2, f[1], pair_, false);
            this->multiply(f, pair_);
            this->zero_xgap(f[0], pair_); // truncate the product to the compact grid, keep it x-padded
            this->insert(kf3, f[1], pair_, false);
            this->multiply(f, pair_);
            this->unpad(output_op, pair_, f[0], nullptr);
            return;
        }

        if (triple_.slicebuf == nullptr) // set up on first use and after release_triple()
        {
            f3p_ = reinterpret_cast<ccomplex_t *>(FFTW_API(malloc)(fsize_ * sizeof(ccomplex_t)));
            f4p_ = reinterpret_cast<ccomplex_t *>(FFTW_API(malloc)(fsize_ * sizeof(ccomplex_t)));
            this->prepare(triple_);
        }

        // the product on the x-grid (shift 0) and on the x-grid shifted by half a cell (shift 1).
        // The result of the first pass is kept in f[0] while the second pass uses f[1..3].
        ccomplex_t *f[4] = {f1p_, f2p_, f3p_, f4p_};
        for (int shift = 0; shift < 2; ++shift)
        {
            this->insert(kf1, f[shift], triple_, shift == 1);
            this->insert(kf2, f[shift + 1], triple_, shift == 1);
            this->insert(kf3, f[shift + 2], triple_, shift == 1);
            this->multiply(f + shift, triple_);
        }
        this->unpad(output_op, triple_, f[0], f[1]);
    }

private:

    //! allocate the second field buffer on first use
    void allocate_second_buffer()
    {
        if (f2p_ == nullptr)
            f2p_ = reinterpret_cast<ccomplex_t *>(FFTW_API(malloc)(fsize_ * sizeof(ccomplex_t)));
    }

    //! set the grid sizes of a level and determine how its x-slices are distributed
    void set_layout(level_t &lv, int nf, const std::array<size_t, 3> &m)
    {
        lv.nf = nf;
        lv.m = m;
        lv.mzh = m[2] / 2 + 1;
        lv.rowsz = (lv.mzh + 3) / 4 * 4; // keep every row SIMD-aligned
#if !defined(USE_MPI)
        lv.nx_local = m[0];
        lv.fsize = m[0] * np_[1] * nzh_;
#else
        // transposes [N1][m0] <-> [m0][N1] of tuples of nzh complex numbers
        const ptrdiff_t nt[2] = {ptrdiff_t(np_[1]), ptrdiff_t(m[0])}, ntb[2] = {nt[1], nt[0]};
        ptrdiff_t ly, sy, lx, sx, lxb, sxb, lyb, syb;
        size_t alloc = FFTW_API(mpi_local_size_many_transposed)(2, nt, 2 * nzh_, FFTW_MPI_DEFAULT_BLOCK, FFTW_MPI_DEFAULT_BLOCK,
                                                                MPI_COMM_WORLD, &ly, &sy, &lx, &sx);
        size_t allocb = FFTW_API(mpi_local_size_many_transposed)(2, ntb, 2 * nzh_, FFTW_MPI_DEFAULT_BLOCK, FFTW_MPI_DEFAULT_BLOCK,
                                                                 MPI_COMM_WORLD, &lxb, &sxb, &lyb, &syb);
        if (ly != ptrdiff_t(nout_) || sy != ny_start_ || lyb != ptrdiff_t(nout_) || syb != ny_start_ || lxb != lx || sxb != sx)
        {
            music::elog << "OrszagConvolver: inconsistent MPI domain decomposition" << std::endl;
            throw std::runtime_error("OrszagConvolver: inconsistent MPI domain decomposition");
        }
        lv.nx_local = lx;
        lv.fsize = std::max({(alloc + 1) / 2, (allocb + 1) / 2, nout_ * m[0] * nzh_, size_t(lx) * np_[1] * nzh_});
#endif
    }

    //! allocate the scratch space of a level and create its plans. This overwrites the field buffer f1p_.
    void prepare(level_t &lv)
    {
        lv.slicebuf = reinterpret_cast<ccomplex_t *>(FFTW_API(malloc)(lv.nf * lv.m[1] * nzhb_ * sizeof(ccomplex_t)));
        lv.rowbuf = reinterpret_cast<ccomplex_t *>(FFTW_API(malloc)(lv.nf * omp_get_max_threads() * lv.rowsz * sizeof(ccomplex_t)));

        // FFTs along x of all local lines (threaded)
        if (nout_ > 0)
        {
            FFTW_API(iodim64) dim = {ptrdiff_t(lv.m[0]), ptrdiff_t(nin_), ptrdiff_t(nin_)};
            FFTW_API(iodim64) hdims[2] = {{ptrdiff_t(nout_), ptrdiff_t(lv.m[0] * nin_), ptrdiff_t(lv.m[0] * nin_)},
                                          {ptrdiff_t(nin_), 1, 1}};
            auto p = reinterpret_cast<complex_t *>(f1p_);
            lv.x_bwd = FFTW_API(plan_guru64_dft)(1, &dim, 2, hdims, p, p, FFTW_BACKWARD, FFTW_RUNMODE);
            lv.x_fwd = FFTW_API(plan_guru64_dft)(1, &dim, 2, hdims, p, p, FFTW_FORWARD, FFTW_RUNMODE);
        }

        // FFTs of a block of y-columns and of a single z-row, executed concurrently by the threads, hence single-threaded
#if defined(USE_FFTW_THREADS)
        if (CONFIG::FFTW_threads_ok)
            FFTW_API(plan_with_nthreads)(1);
#endif
        const int ny = int(lv.m[1]);
        auto c = reinterpret_cast<complex_t *>(lv.slicebuf);
        lv.y_bwd = FFTW_API(plan_many_dft)(1, &ny, colblock_, c, nullptr, nzhb_, 1, c, nullptr, nzhb_, 1, FFTW_BACKWARD, FFTW_RUNMODE);
        lv.y_fwd = FFTW_API(plan_many_dft)(1, &ny, colblock_, c, nullptr, nzhb_, 1, c, nullptr, nzhb_, 1, FFTW_FORWARD, FFTW_RUNMODE);
        lv.z_c2r = FFTW_API(plan_dft_c2r_1d)(lv.m[2], reinterpret_cast<complex_t *>(lv.rowbuf), reinterpret_cast<real_t *>(lv.rowbuf), FFTW_RUNMODE);
        lv.z_r2c = FFTW_API(plan_dft_r2c_1d)(lv.m[2], reinterpret_cast<real_t *>(lv.rowbuf), reinterpret_cast<complex_t *>(lv.rowbuf), FFTW_RUNMODE);
#if defined(USE_FFTW_THREADS)
        if (CONFIG::FFTW_threads_ok)
            FFTW_API(plan_with_nthreads)(CONFIG::num_threads);
#endif

#if defined(USE_MPI)
        auto r = reinterpret_cast<real_t *>(f1p_);
        lv.transpose = FFTW_API(mpi_plan_many_transpose)(np_[1], lv.m[0], 2 * nzh_, FFTW_MPI_DEFAULT_BLOCK, FFTW_MPI_DEFAULT_BLOCK,
                                                         r, r, MPI_COMM_WORLD, FFTW_RUNMODE);
        lv.transpose_back = FFTW_API(mpi_plan_many_transpose)(lv.m[0], np_[1], 2 * nzh_, FFTW_MPI_DEFAULT_BLOCK, FFTW_MPI_DEFAULT_BLOCK,
                                                              r, r, MPI_COMM_WORLD, FFTW_RUNMODE);
#endif
    }

    //! destroy the plans of a level and free its scratch space
    void release(level_t &lv)
    {
        for (auto p : {&lv.x_bwd, &lv.x_fwd, &lv.y_bwd, &lv.y_fwd, &lv.z_c2r, &lv.z_r2c, &lv.transpose, &lv.transpose_back})
        {
            if (*p != nullptr)
                FFTW_API(destroy_plan)(*p);
            *p = nullptr;
        }
        if (lv.slicebuf != nullptr)
            FFTW_API(free)(lv.slicebuf);
        if (lv.rowbuf != nullptr)
            FFTW_API(free)(lv.rowbuf);
        lv.slicebuf = lv.rowbuf = nullptr;
    }

    //! index along x of compact index x (x != N0/2) in a field with m0 points along x
    size_t xpad(size_t x, size_t m0) const { return (x > np_[0] / 2) ? x + m0 - np_[0] : x; }

    //! index in a field with m0 points along x for the k-space grid index (i,j,k)
    size_t field_index(size_t i, size_t j, size_t k, size_t m0) const
    {
#if !defined(USE_MPI)
        return xpad(i, m0) * nin_ + j * nzh_ + k;
#else
        return (i * m0 + xpad(j, m0)) * nin_ + k;
#endif
    }

    //! compact x-index of k-space grid index (i,j)
    size_t xindex(size_t i, size_t j) const { return bool(GRID_FFT_DISTRIBUTED) ? j : i; }

    //! compact global y-index of k-space grid index (i,j)
    size_t yindex(size_t i, size_t j) const { return bool(GRID_FFT_DISTRIBUTED) ? i + ny_start_ : j; }

    //! zero the x-modes |kx| >= N0/2 (incl. Nyquist) of a field
    void zero_xgap(ccomplex_t *fp, const level_t &lv)
    {
        const size_t m0 = lv.m[0], gapsz = (m0 - np_[0] + 1) * nin_;
        #pragma omp parallel for
        for (size_t l = 0; l < nout_; ++l)
            std::fill_n(fp + (l * m0 + np_[0] / 2) * nin_, gapsz, ccomplex_t(0.0));
    }

    /// @brief insert a field into a field buffer, dropping Nyquist modes
    /// @tparam kdep_functor abstract function type generating data for the field
    /// @param kfunc abstract function generating data for the field
    /// @param fp field buffer to insert into
    /// @param lv level that the buffer is used for
    /// @param shifted shift the field by half a cell along x
    template <typename kdep_functor>
    void insert(kdep_functor kfunc, ccomplex_t *fp, const level_t &lv, bool shifted)
    {
        this->zero_xgap(fp, lv);

        #pragma omp parallel for
        for (size_t i = 0; i < gsize0_; ++i)
        {
            for (size_t j = 0; j < gsize1_; ++j)
            {
                if (xindex(i, j) == np_[0] / 2)
                    continue;
                const bool ynyq = (yindex(i, j) == np_[1] / 2);
                const size_t ip = field_index(i, j, 0, lv.m[0]);
                const ccomplex_t phase = shifted ? xphase_[xindex(i, j)] : ccomplex_t(1.0);
                for (size_t k = 0; k < nzh_; ++k)
                    fp[ip + k] = (ynyq || k == np_[2] / 2) ? ccomplex_t(0.0) : phase * ccomplex_t(kfunc(i, j, k));
            }
        }
    }

    /// @brief product of the lv.nf fields f[0..nf-1] on the grid of the level, truncated to the compact modes in y and z.
    /// The result is stored in f[0] with the layout of the input, the other fields are overwritten.
    /// With square = true only f[0] is used and the result is its square.
    void multiply(ccomplex_t *const *f, const level_t &lv, bool square = false)
    {
        const size_t nf = square ? 1 : size_t(lv.nf), m0 = lv.m[0], m1 = lv.m[1], m2 = lv.m[2], mzh = lv.mzh;
        const size_t nfac = square ? 2 : nf; // number of factors of the product

        // normalisation of the unnormalised FFTs, the input fields are normalised by 1/sqrt(N^3) each
        const real_t norm = std::pow(real_t(np_[0]) * real_t(np_[1]) * real_t(np_[2]), -real_t(0.5) * real_t(nfac - 1)) / (real_t(m0) * real_t(m1) * real_t(m2));

        // transform along x, then redistribute into x-slices [nx_local][N1][nzh]
        for (size_t a = 0; a < nf; ++a)
        {
            if (lv.x_bwd != nullptr)
                FFTW_API(execute_dft)(lv.x_bwd, reinterpret_cast<complex_t *>(f[a]), reinterpret_cast<complex_t *>(f[a]));
#if defined(USE_MPI)
            FFTW_API(mpi_execute_r2r)(lv.transpose, reinterpret_cast<real_t *>(f[a]), reinterpret_cast<real_t *>(f[a]));
#endif
        }

        // pad, transform, multiply and truncate one slice after the other, all threads work on the same slice
        const size_t slicesz = np_[1] * nzh_, nblocks = nzhb_ / colblock_;

        #pragma omp parallel
        {
            ccomplex_t *const r = lv.rowbuf + nf * omp_get_thread_num() * lv.rowsz; // rows r + a * rowsz
            real_t *const x0 = reinterpret_cast<real_t *>(r);

            for (ptrdiff_t ix = 0; ix < lv.nx_local; ++ix)
            {
                // pad in y and transform, by blocks of columns: padded row jp holds compact row j, or zeros
                #pragma omp for schedule(dynamic)
                for (size_t l = 0; l < nf * nblocks; ++l)
                {
                    const ccomplex_t *fs = f[l / nblocks] + ix * slicesz;
                    ccomplex_t *y = lv.slicebuf + (l / nblocks) * m1 * nzhb_ + (l % nblocks) * colblock_;
                    const size_t k0 = (l % nblocks) * colblock_;
                    for (size_t jp = 0; jp < m1; ++jp)
                    {
                        const size_t j = (jp <= np_[1] / 2) ? jp : jp + np_[1] - m1;
                        const bool zero = (jp > np_[1] / 2 && jp + np_[1] <= m1 + np_[1] / 2);
                        for (size_t k = 0; k < colblock_; ++k)
                            y[jp * nzhb_ + k] = (zero || k0 + k >= nzh_) ? ccomplex_t(0.0) : fs[j * nzh_ + k0 + k];
                    }
                    FFTW_API(execute_dft)(lv.y_bwd, reinterpret_cast<complex_t *>(y), reinterpret_cast<complex_t *>(y));
                }

                // pad each row in z, transform, multiply, transform back and truncate
                #pragma omp for schedule(dynamic, 4)
                for (size_t jp = 0; jp < m1; ++jp)
                {
                    for (size_t a = 0; a < nf; ++a)
                    {
                        const ccomplex_t *ya = lv.slicebuf + (a * m1 + jp) * nzhb_;
                        ccomplex_t *ra = r + a * lv.rowsz;
                        for (size_t k = 0; k < mzh; ++k)
                            ra[k] = (k < nzh_) ? ya[k] : ccomplex_t(0.0);
                        FFTW_API(execute_dft_c2r)(lv.z_c2r, reinterpret_cast<complex_t *>(ra), reinterpret_cast<real_t *>(ra));
                    }

                    for (size_t a = 1; a < nf; ++a)
                    {
                        const real_t *xa = reinterpret_cast<const real_t *>(r + a * lv.rowsz);
                        for (size_t l = 0; l < m2; ++l)
                            x0[l] *= xa[l];
                    }
                    if (square)
                        for (size_t l = 0; l < m2; ++l)
                            x0[l] *= x0[l];

                    FFTW_API(execute_dft_r2c)(lv.z_r2c, x0, reinterpret_cast<complex_t *>(r));

                    // zero the z-Nyquist mode since it is not unique after convolution
                    ccomplex_t *y0 = lv.slicebuf + jp * nzhb_;
                    for (size_t k = 0; k < nzh_; ++k)
                        y0[k] = (k == np_[2] / 2) ? ccomplex_t(0.0) : r[k];
                }

                // transform back in y and truncate, by blocks of columns, zero the y-Nyquist mode
                #pragma omp for schedule(dynamic)
                for (size_t l = 0; l < nblocks; ++l)
                {
                    ccomplex_t *fs = f[0] + ix * slicesz;
                    ccomplex_t *y = lv.slicebuf + l * colblock_;
                    const size_t k0 = l * colblock_, nk = std::min(colblock_, nzh_ - std::min(nzh_, k0));
                    FFTW_API(execute_dft)(lv.y_fwd, reinterpret_cast<complex_t *>(y), reinterpret_cast<complex_t *>(y));
                    for (size_t j = 0; j < np_[1]; ++j)
                    {
                        const size_t jp = (j > np_[1] / 2) ? j + m1 - np_[1] : j;
                        for (size_t k = 0; k < nk; ++k)
                            fs[j * nzh_ + k0 + k] = (j == np_[1] / 2) ? ccomplex_t(0.0) : y[jp * nzhb_ + k] * norm;
                    }
                }
            }
        }

        // back to the k-space distribution, transform along x
#if defined(USE_MPI)
        FFTW_API(mpi_execute_r2r)(lv.transpose_back, reinterpret_cast<real_t *>(f[0]), reinterpret_cast<real_t *>(f[0]));
#endif
        if (lv.x_fwd != nullptr)
            FFTW_API(execute_dft)(lv.x_fwd, reinterpret_cast<complex_t *>(f[0]), reinterpret_cast<complex_t *>(f[0]));
    }

    /// @brief truncate the result of a convolution to the compact modes along x and write it to an output operator
    /// @tparam operator_t abstract function type for the output operation
    /// @param output_op abstract function to write the result to
    /// @param lv level that the product was computed on
    /// @param fa result of the product
    /// @param fb result of the product on the x-grid shifted by half a cell (or nullptr): the mean of the
    ///           two, after shifting fb back, is the product on the grid with twice the number of points along x
    template <typename operator_t>
    void unpad(operator_t output_op, const level_t &lv, const ccomplex_t *fa, const ccomplex_t *fb)
    {
        #pragma omp parallel for
        for (size_t i = 0; i < gsize0_; ++i)
        {
            for (size_t j = 0; j < gsize1_; ++j)
            {
                const bool xnyq = (xindex(i, j) == np_[0] / 2);
                const size_t ip = field_index(i, j, 0, lv.m[0]);
                const size_t idx = (i * gsize1_ + j) * nzh_;
                const ccomplex_t phase = real_t(0.5) * std::conj(xphase_[xindex(i, j)]);
                for (size_t k = 0; k < nzh_; ++k)
                {
                    // output operators act on the real and imaginary parts of the k-space data
                    ccomplex_t v(0.0);
                    if (!xnyq)
                        v = (fb == nullptr) ? fa[ip + k] : real_t(0.5) * fa[ip + k] + phase * fb[ip + k];
                    output_op(2 * (idx + k), std::real(v));
                    output_op(2 * (idx + k) + 1, std::imag(v));
                }
            }
        }
    }
};
