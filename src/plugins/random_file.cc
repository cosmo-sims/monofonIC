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

#include <cmath>
#include <limits>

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
        g.Read_from_HDF5(fname_, dset_);

        // Modes that the generator set to zero (e.g. the Nyquist planes of NGenIC) are only zero up to
        // round-off after the transform to real space and back. DoFixing would raise them to unit
        // amplitude, so they are set to zero again: all modes below 100 times the single precision
        // round-off of the rms mode amplitude.
        g.FourierTransformForward();
        const real_t tol = 100.0 * std::numeric_limits<float>::epsilon() * g.std();
        g.apply_function_k([&](ccomplex_t &w) { return (std::abs(w) < tol) ? ccomplex_t(0.0) : w; });
    }
};

namespace
{
RNG_plugin_creator_concrete<RNG_file> creator("FILE");
}
