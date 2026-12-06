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

#include <general.hh>
#include <random_plugin.hh>
#include <config_file.hh>
#include <grid_fft.hh>

#include <hdf5.h>
#include <vector>
#include <limits>
#include <cmath>

//! Reads a real-space white noise field of GridRes^3 cells from an HDF5 file, e.g. one written
//! with [setup] WhiteNoiseOnly = yes. Each task reads only its own slab.
class RNG_file : public RNG_plugin
{
private:
    std::string fname_, dset_;

public:
    explicit RNG_file(config_file &cf) : RNG_plugin(cf)
    {
        fname_ = cf.get_value<std::string>("random", "WhiteNoiseFile");
        dset_ = cf.get_value_safe<std::string>("random", "WhiteNoiseDataset", "white_noise");
    }

    bool isMultiscale() const { return false; }

    void Fill_Grid(Grid_FFT<real_t> &g)
    {
        music::ilog << "Reading white noise field \'" << dset_ << "\' from " << fname_ << std::endl;

        hid_t file = H5Fopen(fname_.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
        hid_t dset = (file < 0) ? -1 : H5Dopen2(file, dset_.c_str(), H5P_DEFAULT);
        if (dset < 0)
        {
            music::elog << "Cannot open dataset \'" << dset_ << "\' in white noise file " << fname_ << std::endl;
            throw std::runtime_error("RNG_file: cannot open white noise file");
        }

        hid_t fspace = H5Dget_space(dset);
        hsize_t dims[3] = {0, 0, 0};
        if (H5Sget_simple_extent_ndims(fspace) != 3)
        {
            music::elog << "White noise dataset must be three-dimensional" << std::endl;
            throw std::runtime_error("RNG_file: white noise dataset is not 3D");
        }
        H5Sget_simple_extent_dims(fspace, dims, nullptr);
        if (dims[0] != g.n_[0] || dims[1] != g.n_[1] || dims[2] != g.n_[2])
        {
            music::elog << "White noise file has " << dims[0] << "x" << dims[1] << "x" << dims[2]
                        << " cells, but GridRes = " << g.n_[0] << std::endl;
            throw std::runtime_error("RNG_file: white noise file does not match GridRes");
        }

        // HDF5 converts from the precision stored in the file
        const hid_t mtype = (sizeof(real_t) == sizeof(float))    ? H5T_NATIVE_FLOAT
                            : (sizeof(real_t) == sizeof(double)) ? H5T_NATIVE_DOUBLE
                                                                 : H5T_NATIVE_LDOUBLE;

        // read the local real-space slab plane by plane into the padded grid
        g.FourierTransformBackward(false);
        std::vector<real_t> buf(g.n_[1] * g.n_[2]);
        hsize_t count[3] = {1, dims[1], dims[2]}, offset[3] = {0, 0, 0};
        hid_t mspace = H5Screate_simple(3, count, nullptr);
        for (size_t i = 0; i < g.rsize(0); ++i)
        {
            offset[0] = g.local_0_start_ + i;
            H5Sselect_hyperslab(fspace, H5S_SELECT_SET, offset, nullptr, count, nullptr);
            if (H5Dread(dset, mtype, mspace, fspace, H5P_DEFAULT, buf.data()) < 0)
            {
                music::elog << "Error reading white noise plane " << offset[0] << " from " << fname_ << std::endl;
                throw std::runtime_error("RNG_file: read error");
            }
            #pragma omp parallel for
            for (size_t j = 0; j < g.n_[1]; ++j)
                for (size_t k = 0; k < g.n_[2]; ++k)
                    g.relem(i, j, k) = buf[j * g.n_[2] + k];
        }

        // round-off level of the precision stored in the file
        hid_t ftype = H5Dget_type(dset);
        const double eps = (H5Tget_size(ftype) <= sizeof(float)) ? std::numeric_limits<float>::epsilon()
                                                                  : std::numeric_limits<double>::epsilon();
        H5Tclose(ftype);
        H5Sclose(mspace);
        H5Sclose(fspace);
        H5Dclose(dset);
        H5Fclose(file);

        // Modes that the generator set to zero (e.g. Nyquist planes of NGENIC) are only zero up to round-off after
        // the transform to real space and back. Set them to zero again, so that DoFixing leaves them at zero.
        g.FourierTransformForward();
        double sum2 = 0.0;
        size_t nmodes = g.size(0) * g.size(1) * g.size(2);
        #pragma omp parallel for reduction(+ : sum2)
        for (size_t i = 0; i < g.size(0); ++i)
            for (size_t j = 0; j < g.size(1); ++j)
                for (size_t k = 0; k < g.size(2); ++k)
                    sum2 += std::norm(g.kelem(i, j, k));
#if defined(USE_MPI)
        MPI_Allreduce(MPI_IN_PLACE, &sum2, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
        MPI_Allreduce(MPI_IN_PLACE, &nmodes, 1, MPI_UNSIGNED_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
#endif
        const double tol2 = std::pow(100.0 * eps, 2) * sum2 / double(nmodes);
        size_t nzero = 0;
        #pragma omp parallel for reduction(+ : nzero)
        for (size_t i = 0; i < g.size(0); ++i)
            for (size_t j = 0; j < g.size(1); ++j)
                for (size_t k = 0; k < g.size(2); ++k)
                    if (std::norm(g.kelem(i, j, k)) < tol2)
                    {
                        g.kelem(i, j, k) = 0.0;
                        ++nzero;
                    }
#if defined(USE_MPI)
        MPI_Allreduce(MPI_IN_PLACE, &nzero, 1, MPI_UNSIGNED_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
#endif
        music::ilog << "White noise: " << nzero << " modes at round-off level set to zero" << std::endl;
    }
};

namespace
{
RNG_plugin_creator_concrete<RNG_file> creator("FILE");
}
