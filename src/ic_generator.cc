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
#include <grid_fft.hh>
#include <operators.hh>
#include <convolution.hh>
#include <testing.hh>

#include <ic_analytical.hh>
#include <ic_generator.hh>
#include <particle_generator.hh>
#include <particle_plt.hh>

#include <algorithm>
#include <cmath>
#include <limits>

#include <unistd.h> // for unlink



/**
 * @brief the possible species of fluids
 *  
 */
std::map<cosmo_species,std::string> cosmo_species_name = 
{
  {cosmo_species::dm,"Dark matter"},
  {cosmo_species::baryon,"Baryons"},
  {cosmo_species::neutrino,"Neutrinos"} // not implemented yet
};

/**
 * @brief the namespace encapsulating the main IC generation routines
 * 
 */
namespace ic_generator{

//! global RNG object
std::unique_ptr<RNG_plugin> the_random_number_generator;

//! global output object
std::unique_ptr<output_plugin> the_output_plugin;

//! global cosmology object (calculates all things cosmological)
std::unique_ptr<cosmology::calculator>  the_cosmo_calc;

/**
 * @brief Initialises all global objects
 * 
 * @param the_config reference to config_file object
 * @return int 0 if successful
 */
int initialise( config_file& the_config )
{
    the_random_number_generator = std::move(select_RNG_plugin(the_config));

    // in white-noise-only mode the cosmology (incl. transfer function) and output plugins are not needed
    if( the_config.get_value_safe<bool>("setup", "WhiteNoiseOnly", false) ){
        music::ilog << "White-noise-only mode: cosmology, transfer function and output plugins are " << colors::CONFIG_VALUE << "not initialised" << colors::RESET << std::endl;
        return 0;
    }

    the_cosmo_calc              = std::make_unique<cosmology::calculator>(the_config);
    the_output_plugin           = std::move(select_output_plugin(the_config, the_cosmo_calc));
    
    return 0;
}

/**
 * @brief Reset all global objects
 * 
 */
void reset () {
    the_random_number_generator.reset();
    the_output_plugin.reset();
    the_cosmo_calc.reset();
}


/**
 * @brief Generate only the white noise field and write it to an HDF5 file, skipping cosmology, LPT and IC output
 * 
 * @param the_config reference to the config_file object
 * @return int 0 if successful
 */
int run_white_noise_only( config_file& the_config )
{
    const size_t ngrid = the_config.get_value<size_t>("setup", "GridRes");
    const real_t boxlen = the_config.get_value<double>("setup", "BoxLength");
    const bool bDoFixing    = the_config.get_value_safe<bool>("setup", "DoFixing", false);
    const bool bDoInversion = the_config.get_value_safe<bool>("setup", "DoInversion", false);
    const std::string fname_wn = the_config.get_value_safe<std::string>("output", "WhiteNoiseFile", "white_noise.hdf5");

    music::ilog << music::HRULE << std::endl;
    music::ilog << colors::BOLD << colors::HEADER << colors::SYM_DIAMOND << " White-noise-only mode" << colors::RESET << std::endl;
    music::ilog << "Only the white noise field is generated; no LPT fields or ICs are computed." << std::endl;
    music::ilog << std::setw(32) << std::left << "Grid resolution" << " : " << colors::CONFIG_VALUE << ngrid << "^3" << colors::RESET << std::endl;
    music::ilog << std::setw(32) << std::left << "Box length" << " : " << colors::CONFIG_VALUE << boxlen << colors::RESET << std::endl;
    music::ilog << std::setw(32) << std::left << "Fixing of mode amplitudes" << " : " << colors::CONFIG_VALUE << (bDoFixing?"enabled":"disabled") << colors::RESET << std::endl;
    music::ilog << std::setw(32) << std::left << "Inversion of phases" << " : " << colors::CONFIG_VALUE << (bDoInversion?"enabled":"disabled") << colors::RESET << std::endl;
    music::ilog << std::setw(32) << std::left << "Output file" << " : " << colors::CONFIG_VALUE << fname_wn << colors::RESET << std::endl;

    Grid_FFT<real_t> wnoise({ngrid, ngrid, ngrid}, {boxlen, boxlen, boxlen});

    music::ilog << music::HRULE << std::endl;
    music::ilog << colors::BOLD << colors::HEADER << colors::SYM_DIAMOND << " Generating white noise field" << colors::RESET << std::endl;
    double wtime = get_wtime();
    the_random_number_generator->Fill_Grid(wnoise);
    music::ilog << std::setw(70) << std::setfill(' ') << std::right << "took : " << std::setw(8) << get_wtime() - wtime << "s" << std::endl;

    if( bDoFixing || bDoInversion ){
        wnoise.FourierTransformForward();
        wnoise.apply_function_k( [&](auto wn){
            if (bDoFixing){
                wn = (std::fabs(wn) != 0.0) ? wn / std::fabs(wn) : wn;
            }
            return ((bDoInversion)? real_t{-1.0} : real_t{1.0}) * wn;
        });
    }
    wnoise.FourierTransformBackward();

    //... report the mean and variance of the real-space field
    double sum = 0.0, sum2 = 0.0;
    #pragma omp parallel for reduction(+:sum,sum2)
    for (size_t i = 0; i < wnoise.size(0); ++i) {
        for (size_t j = 0; j < wnoise.size(1); ++j) {
            for (size_t k = 0; k < wnoise.size(2); ++k) {
                const double w = wnoise.relem(i, j, k);
                sum += w;
                sum2 += w * w;
            }
        }
    }
#if defined(USE_MPI)
    double glob[2] = {0.0, 0.0}, loc[2] = {sum, sum2};
    MPI_Allreduce(loc, glob, 2, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    sum = glob[0]; sum2 = glob[1];
#endif
    const double ncells = double(ngrid) * double(ngrid) * double(ngrid);
    const double mean = sum / ncells;
    music::ilog << std::setw(32) << std::left << "White noise mean" << " : " << mean << std::endl;
    music::ilog << std::setw(32) << std::left << "White noise variance" << " : " << sum2 / ncells - mean * mean << std::endl;

    music::ilog << music::HRULE << std::endl;
    music::ilog << colors::BOLD << colors::HEADER << colors::SYM_DIAMOND << " Writing white noise field" << colors::RESET << std::endl;
    wtime = get_wtime();
#if defined(USE_MPI)
    if (CONFIG::MPI_task_rank == 0)
        unlink(fname_wn.c_str());
    MPI_Barrier(MPI_COMM_WORLD);
#else
    unlink(fname_wn.c_str());
#endif
    wnoise.Write_to_HDF5(fname_wn, "white_noise");
    music::ilog << "Wrote dataset 'white_noise' (" << ngrid << "^3, real space) to " << fname_wn << std::endl;
    music::ilog << std::setw(70) << std::setfill(' ') << std::right << "took : " << std::setw(8) << get_wtime() - wtime << "s" << std::endl;

    return 0;
}


/**
 * @brief Main driver routine for IC generation, everything interesting happens here
 * 
 * @param the_config reference to the config_file object
 * @return int 0 if successful
 */
int run( config_file& the_config )
{
    //--------------------------------------------------------------------------------------------------------
    //! only generate and write the white noise field if requested
    if( the_config.get_value_safe<bool>("setup", "WhiteNoiseOnly", false) ){
        return run_white_noise_only( the_config );
    }

    //--------------------------------------------------------------------------------------------------------
    // Read run parameters
    //--------------------------------------------------------------------------------------------------------

    //--------------------------------------------------------------------------------------------------------
    //! number of resolution elements per dimension
    const size_t ngrid = the_config.get_value<size_t>("setup", "GridRes");

    //--------------------------------------------------------------------------------------------------------
    //! box side length in h-1 Mpc
    const real_t boxlen = the_config.get_value<double>("setup", "BoxLength");

    //--------------------------------------------------------------------------------------------------------
    //! starting redshift
    const real_t zstart = the_config.get_value<double>("setup", "zstart");

    //--------------------------------------------------------------------------------------------------------
    //! order of the LPT approximation 
    const int LPTorder = the_config.get_value_safe<double>("setup","LPTorder",100);
    const double fnl   = the_config.get_value_safe<double>("cosmology","fnl",0); 
    const double nf    = the_config.get_value_safe<double>("cosmology","nf",0);
    const double k0    = the_config.get_value_safe<double>("cosmology","k0",0);
    const double gnl   = the_config.get_value_safe<double>("cosmology","gnl",0);
    const double norm  = the_config.get_value_safe<double>("cosmology","norm",1);
    #if defined(USE_CONVOLVER_ORSZAG)
        //! check if grid size is even for Orszag convolver
        if( (ngrid%2 != 0) && (LPTorder>1) ){
            music::elog << "ERROR: Orszag convolver for LPTorder>1 requires even grid size!" << std::endl;
            throw std::runtime_error("Orszag convolver for LPTorder>1 requires even grid size!");
            return 0;
        }
    #else
        //! warn if Orszag convolver is not used
        if( LPTorder>1 ){
            music::wlog << "WARNING: LPTorder>1 requires USE_CONVOLVER_ORSZAG to be enabled to avoid aliased results!" << std::endl;
        }
    #endif

    //--------------------------------------------------------------------------------------------------------
    //! initialice particles on a bcc or fcc lattice instead of a standard sc lattice (doubles and quadruples the number of particles) 
    std::string lattice_str = the_config.get_value_safe<std::string>("setup","ParticleLoad","sc");
    const particle::lattice lattice_type = 
          ((lattice_str=="bcc")? particle::lattice_bcc 
        : ((lattice_str=="fcc")? particle::lattice_fcc 
        : ((lattice_str=="rsc")? particle::lattice_rsc 
        : ((lattice_str=="glass")? particle::lattice_glass
        : ((lattice_str=="masked")? particle::lattice_masked
        : particle::lattice_sc)))));

    music::ilog << "Using " << colors::CONFIG_VALUE << lattice_str << colors::RESET << " lattice for particle load." << std::endl;

    //--------------------------------------------------------------------------------------------------------
    //! apply fixing of the complex mode amplitude following Angulo & Pontzen (2016) [https://arxiv.org/abs/1603.05253]
    const bool bDoFixing    = the_config.get_value_safe<bool>("setup", "DoFixing", false);
    music::ilog << "Fixing of complex mode amplitudes is " << colors::CONFIG_VALUE << (bDoFixing?"enabled":"disabled") << colors::RESET << std::endl;

    const bool bDoInversion = the_config.get_value_safe<bool>("setup", "DoInversion", false);
    music::ilog << "Inversion of the phase field is " << colors::CONFIG_VALUE << (bDoInversion?"enabled":"disabled") << colors::RESET << std::endl;

    //--------------------------------------------------------------------------------------------------------
    //! do baryon ICs?
    const bool bDoBaryons = the_config.get_value_safe<bool>("setup", "DoBaryons", false );
    music::ilog << "Baryon ICs are " << colors::CONFIG_VALUE << (bDoBaryons?"enabled":"disabled") << colors::RESET << std::endl;
    //! include the baryon-CDM relative mode? (no: uniform particle masses and no relative velocity, both species follow total matter)
    const bool bDoBaryonCDMRelativeMode = the_config.get_value_safe<bool>("setup", "DoBaryonCDMRelativeMode", true);
    //! enable also back-scaled decaying relative velocity mode? only first order! (part of the relative mode)
    const bool bDoBaryonVrelInput = the_config.get_value_safe<bool>("setup", "DoBaryonVrel", false);
    const bool bDoLinearBCcorr = bDoBaryonVrelInput && bDoBaryonCDMRelativeMode;
    if( bDoBaryons ){
        music::ilog << "Baryon-CDM relative mode is " << colors::CONFIG_VALUE << (bDoBaryonCDMRelativeMode?"enabled":"disabled") << colors::RESET << std::endl;
        if( bDoBaryonVrelInput && !bDoBaryonCDMRelativeMode ){
            music::wlog << "DoBaryonVrel = yes is ignored with DoBaryonCDMRelativeMode = no: the relative velocity is part of the relative mode." << std::endl;
        }
    }
    music::ilog << "Baryon linear relative velocity mode is " << colors::CONFIG_VALUE << (bDoLinearBCcorr?"enabled":"disabled") << colors::RESET << std::endl;
    // compute mass fractions
    std::map< cosmo_species, double > Omega;
    if( bDoBaryons ){
        double Om = the_cosmo_calc->cosmo_param_["Omega_m"];
        double Ob = the_cosmo_calc->cosmo_param_["Omega_b"];
        Omega[cosmo_species::dm] = Om-Ob;
        Omega[cosmo_species::baryon] = Ob;
    }else{
        double Om = the_cosmo_calc->cosmo_param_["Omega_m"];
        Omega[cosmo_species::dm] = Om;
        Omega[cosmo_species::baryon] = 0.0;
    }

    //--------------------------------------------------------------------------------------------------------
    //! do constrained ICs?
    const bool bAddConstrainedModes =  the_config.contains_key("random", "ConstraintFieldFile" );

    //--------------------------------------------------------------------------------------------------------
    //! add beyond box tidal field modes following Schmidt et al. (2018) [https://arxiv.org/abs/1803.03274]
    bool bAddExternalTides = the_config.contains_key("cosmology", "LSS_aniso_lx") 
                           && the_config.contains_key("cosmology", "LSS_aniso_ly") 
                           && the_config.contains_key("cosmology", "LSS_aniso_lz");

    if( bAddExternalTides && !(  the_config.contains_key("cosmology", "LSS_aniso_lx") 
                               || the_config.contains_key("cosmology", "LSS_aniso_ly") 
                               || the_config.contains_key("cosmology", "LSS_aniso_lz") ))
    {
        music::elog << "Not all dimensions of LSS_aniso_l{x,y,z} specified! Will ignore external tidal field!" << std::endl;
        bAddExternalTides = false;
    }

    if( bAddExternalTides && LPTorder == 1 ){
        music::elog << "External tidal field requires 2LPT! Will ignore external tidal field!" << std::endl;
        bAddExternalTides = false;
    }

    if( bAddExternalTides && LPTorder > 2 ){
        music::elog << "External tidal field requires 2LPT! Use >2LPT at your own risk (not proven to be correct)." << std::endl;
    }

    // Anisotropy parameters for beyond box tidal field 
    const std::array<real_t,3> lss_aniso_lambda = {
        real_t(the_config.get_value_safe<double>("cosmology", "LSS_aniso_lx", 0.0)),
        real_t(the_config.get_value_safe<double>("cosmology", "LSS_aniso_ly", 0.0)),
        real_t(the_config.get_value_safe<double>("cosmology", "LSS_aniso_lz", 0.0)),
    };  
    
    const real_t lss_aniso_sum_lambda = lss_aniso_lambda[0]+lss_aniso_lambda[1]+lss_aniso_lambda[2];

    //--------------------------------------------------------------------------------------------------------

    const real_t astart = 1.0/(1.0+zstart);
    const real_t volfac(std::pow(boxlen / ngrid / 2.0 / M_PI, 1.5));

    the_cosmo_calc->write_powerspectrum(astart, the_config.get_path_relative_to_config("input_powerspec.txt"));
    the_cosmo_calc->write_transfer(the_config.get_path_relative_to_config("input_transfer.txt"));

    // Print primordial non-Gaussianity parameters if set
    if (fnl != 0.0 || gnl != 0.0) {
        music::ilog << "Primordial non-Gaussianity (local-type):" << std::endl;
        if (fnl != 0.0) {
            music::ilog << " f_NL     = " << colors::CONFIG_VALUE << std::setw(16) << fnl << colors::RESET << std::endl;
            if (nf != 0.0) {
                music::ilog << " n_f      = " << colors::CONFIG_VALUE << std::setw(16) << nf << colors::RESET;
                music::ilog << "k_0      = " << colors::CONFIG_VALUE << std::setw(16) << k0 << colors::RESET << " h/Mpc" << std::endl;
            }
        }
        if (gnl != 0.0) {
            music::ilog << " g_NL     = " << colors::CONFIG_VALUE << std::setw(16) << gnl << colors::RESET << std::endl;
            if (nf != 0.0) {
                music::ilog << " n_f      = " << colors::CONFIG_VALUE << std::setw(16) << nf << colors::RESET;
                music::ilog << "k_0      = " << colors::CONFIG_VALUE << std::setw(16) << k0 << colors::RESET << " h/Mpc" << std::endl;
            }
        }
    }
    if (fnl != 0.0 || gnl != 0.0) {
        music::ilog << " norm     = " << colors::CONFIG_VALUE << std::setw(16) << norm << colors::RESET << std::endl;
    } else if (norm != 1.0) {
        // norm rescales non-Gaussian runs (e.g. to the sigma_8 of their Gaussian counterpart); Gaussian runs use A_s or sigma_8
        music::wlog << "cosmology/norm = " << norm << " has no effect without fnl or gnl; it is ignored." << std::endl;
    }

    // the_cosmo_calc->compute_sigma_bc();
    // abort();

    //--------------------------------------------------------------------
    // Compute LPT time coefficients
    //--------------------------------------------------------------------
    const real_t Dplus0 = the_cosmo_calc->get_growth_factor(astart);
    const real_t E0     = the_cosmo_calc->get_2growth_factor(astart);
    const real_t Fa0    = the_cosmo_calc->get_3growthA_factor(astart);
    const real_t Fb0    = the_cosmo_calc->get_3growthB_factor(astart);
    const real_t Fc0    = the_cosmo_calc->get_3growthC_factor(astart);

    // set growth factors for all LPT terms that will be used
    const real_t g1  = Dplus0;
    const real_t g2  = ((LPTorder>1)? E0 : 0.0);
    const real_t g3a = ((LPTorder>2)? Fa0 : 0.0);
    const real_t g3b = ((LPTorder>2)? Fb0 : 0.0);
    const real_t g3c = ((LPTorder>2)? Fc0: 0.0);

    // displacement to velocity conversion factors vfac = d log D+ / dt / h
    const real_t vfac1  = the_cosmo_calc->get_vfacD(astart);
    const real_t vfac2  = the_cosmo_calc->get_vfacE(astart);
    const real_t vfac3a = the_cosmo_calc->get_vfacFa(astart);
    const real_t vfac3b = the_cosmo_calc->get_vfacFb(astart);
    const real_t vfac3c = the_cosmo_calc->get_vfacFc(astart);
   
    // anisotropic velocity growth factor for external tides
    // cf. eq. (5) of Stuecker et al. 2020 (https://arxiv.org/abs/2003.06427)
    const std::array<real_t,3> lss_aniso_alpha = {
        real_t(1.0) - Dplus0 * lss_aniso_lambda[0],
        real_t(1.0) - Dplus0 * lss_aniso_lambda[1],
        real_t(1.0) - Dplus0 * lss_aniso_lambda[2],
    };

    //--------------------------------------------------------------------
    // Create arrays
    //--------------------------------------------------------------------

    // white noise field 
    Grid_FFT<real_t> wnoise({ngrid, ngrid, ngrid}, {boxlen, boxlen, boxlen});

    //... Fill the wnoise grid with a Gaussian white noise field, we do this first since the RNG might need extra memory
    music::ilog << music::HRULE << std::endl;
    music::ilog << colors::BOLD << colors::HEADER << colors::SYM_DIAMOND << " Generating white noise field" << colors::RESET << std::endl;

    the_random_number_generator->Fill_Grid(wnoise);
    
    wnoise.FourierTransformForward();

    //... Next, declare LPT related arrays, allocated only as needed by order
    Grid_FFT<real_t> phi({ngrid, ngrid, ngrid}, {boxlen, boxlen, boxlen});
    Grid_FFT<real_t> phi2({ngrid, ngrid, ngrid}, {boxlen, boxlen, boxlen}, false); // do not allocate these unless needed
    Grid_FFT<real_t> phi3a({ngrid, ngrid, ngrid}, {boxlen, boxlen, boxlen}, false); //   ..
    Grid_FFT<real_t> phi3b({ngrid, ngrid, ngrid}, {boxlen, boxlen, boxlen}, false); //   ..
    Grid_FFT<real_t> A3x({ngrid, ngrid, ngrid}, {boxlen, boxlen, boxlen}, false);  //   ..
    Grid_FFT<real_t> A3y({ngrid, ngrid, ngrid}, {boxlen, boxlen, boxlen}, false);  //   ..
    Grid_FFT<real_t> A3z({ngrid, ngrid, ngrid}, {boxlen, boxlen, boxlen}, false);  //   ..
    Grid_FFT<real_t> delta_power({ngrid, ngrid, ngrid}, {boxlen, boxlen, boxlen}, false); // TOMA


    //... array [.] access to components of A3:
    std::array<Grid_FFT<real_t> *, 3> A3({&A3x, &A3y, &A3z});

    // temporary storage of additional data
    Grid_FFT<real_t> tmp({ngrid, ngrid, ngrid}, {boxlen, boxlen, boxlen}, false); // do not allocate until needed at output

    analytical::PlaneWaveState plane_wave_state;

    //--------------------------------------------------------------------
    // Use externally specified large scale modes from constraints in case
    // TODO: move to separate routine
    //--------------------------------------------------------------------
    if( bAddConstrainedModes ){
        Grid_FFT<real_t,false> cwnoise({8,8,8}, {boxlen,boxlen,boxlen});
        cwnoise.Read_from_HDF5( the_config.get_value<std::string>("random", "ConstraintFieldFile"), 
                the_config.get_value<std::string>("random", "ConstraintFieldName") );
        cwnoise.FourierTransformForward();

        size_t ngrid_c = cwnoise.size(0), ngrid_c_2 = ngrid_c/2;

        // TODO: copy over modes
        double rs1{0.0},rs2{0.0},is1{0.0},is2{0.0};
        double nrs1{0.0},nrs2{0.0},nis1{0.0},nis2{0.0};
        size_t count{0};

        #pragma omp parallel for reduction(+:rs1,rs2,is1,is2,nrs1,nrs2,nis1,nis2,count)
        for( size_t i=0; i<ngrid_c; ++i ){
            size_t il = size_t(-1);
            if( i<ngrid_c_2 && i<ngrid/2 ) il = i;
            if( i>ngrid_c_2 && i+ngrid-ngrid_c>ngrid/2) il = ngrid-ngrid_c+i;
            if( il == size_t(-1) ) continue;
            if( il<size_t(wnoise.local_1_start_) || il>=size_t(wnoise.local_1_start_+wnoise.local_1_size_)) continue;
            il -= wnoise.local_1_start_;
            for( size_t j=0; j<ngrid_c; ++j ){
                size_t jl = size_t(-1);
                if( j<ngrid_c_2 && j<ngrid/2 ) jl = j;
                if( j>ngrid_c_2 && j+ngrid-ngrid_c>ngrid/2 ) jl = ngrid-ngrid_c+j;
                if( jl == size_t(-1) ) continue;
                for( size_t k=0; k<ngrid_c/2+1; ++k ){
                    if( k>ngrid/2 ) continue;
                    size_t kl = k;
                    
                    ++count;

                    nrs1 += std::real(cwnoise.kelem(i,j,k));
                    nrs2 += std::real(cwnoise.kelem(i,j,k))*std::real(cwnoise.kelem(i,j,k));
                    nis1 += std::imag(cwnoise.kelem(i,j,k));
                    nis2 += std::imag(cwnoise.kelem(i,j,k))*std::imag(cwnoise.kelem(i,j,k));

                    rs1 += std::real(wnoise.kelem(il,jl,kl));
                    rs2 += std::real(wnoise.kelem(il,jl,kl))*std::real(wnoise.kelem(il,jl,kl));
                    is1 += std::imag(wnoise.kelem(il,jl,kl));
                    is2 += std::imag(wnoise.kelem(il,jl,kl))*std::imag(wnoise.kelem(il,jl,kl));
                    
                #if defined(USE_MPI)
                    wnoise.kelem(il,jl,kl) = cwnoise.kelem(j,i,k);
                #else
                    wnoise.kelem(il,jl,kl) = cwnoise.kelem(i,j,k);
                #endif
                }
            }
        }

        // music::ilog << "  ... old field: re <w>=" << rs1/count << " <w^2>-<w>^2=" << rs2/count-rs1*rs1/count/count << std::endl;
        // music::ilog << "  ... old field: im <w>=" << is1/count << " <w^2>-<w>^2=" << is2/count-is1*is1/count/count << std::endl;
        // music::ilog << "  ... new field: re <w>=" << nrs1/count << " <w^2>-<w>^2=" << nrs2/count-nrs1*nrs1/count/count << std::endl;
        // music::ilog << "  ... new field: im <w>=" << nis1/count << " <w^2>-<w>^2=" << nis2/count-nis1*nis1/count/count << std::endl;
        music::ilog << "White noise field large-scale modes overwritten with external field." << std::endl;
    }

    //--------------------------------------------------------------------
    // Apply Normalisation factor and Angulo&Pontzen fixing or not
    //--------------------------------------------------------------------

    wnoise.apply_function_k( [&](auto wn){
        if (bDoFixing){
            wn = (std::fabs(wn) != 0.0) ? wn / std::fabs(wn) : wn;
        }
        return ((bDoInversion)? real_t{-1.0} : real_t{1.0}) * wn / volfac;
    });

    //--------------------------------------------------------------------
    // Remove Corner modes or not by zeroing them
    //--------------------------------------------------------------------

    if( the_config.get_value_safe<bool>("setup", "DoRemoveCornerModes", false) ){
        // remove corner modes
        wnoise.apply_function_k_dep( [&](auto wn, auto k){
            if( k.norm() > wnoise.kny_[0] ) return ccomplex_t(0.0,0.0);
            return wn;
        });
    }

    //--------------------------------------------------------------------
    // Compute the LPT terms....
    //--------------------------------------------------------------------

    //--------------------------------------------------------------------
    // Create convolution class instance for non-linear terms
    //--------------------------------------------------------------------
#if defined(USE_CONVOLVER_ORSZAG)
    auto Conv = std::make_unique<OrszagConvolver<real_t>>(std::array<size_t, 3>{ngrid, ngrid, ngrid}, std::array<real_t, 3>{boxlen, boxlen, boxlen});
#elif defined(USE_CONVOLVER_NAIVE)
    auto Conv = std::make_unique<NaiveConvolver<real_t>>(std::array<size_t, 3>{ngrid, ngrid, ngrid}, std::array<real_t, 3>{boxlen, boxlen, boxlen});
#endif
    //--------------------------------------------------------------------

    //--------------------------------------------------------------------
    // Create PLT gradient operator
    //--------------------------------------------------------------------
#if defined(ENABLE_PLT)
    particle::lattice_gradient lg( the_config );
#else
    op::fourier_gradient lg( the_config );
#endif

    //--------------------------------------------------------------------
    std::vector<cosmo_species> species_list;
    species_list.push_back(cosmo_species::dm);
    if (bDoBaryons)
        species_list.push_back(cosmo_species::baryon);

    bool bAnyEulerian = false;
    bool bAnyLagrangianField = false;
    bool bAnyParticlesOrLagrangian = false;
    for (const auto &sp : species_list)
    {
        const auto otype = the_output_plugin->write_species_as(sp);
        if (otype == output_type::field_eulerian)
            bAnyEulerian = true;
        if (otype == output_type::field_lagrangian)
            bAnyLagrangianField = true;
        if (otype == output_type::particles || otype == output_type::field_lagrangian)
            bAnyParticlesOrLagrangian = true;
    }

    //======================================================================
    //... compute 1LPT displacement potential ....
    //======================================================================
    // phi = - delta / k^2

    music::ilog << music::HRULE << std::endl;
    music::ilog << colors::BOLD << colors::HEADER << "\n" << colors::SYM_DIAMOND << " Generating LPT fields\n" << colors::RESET << std::endl;

    double wtime = get_wtime();
    music::ilog << colors::SYM_CHECK << " " << colors::TASK_NAME << "Computing phi(1) term" << colors::RESET << std::setw(56) << std::setfill('.') << std::left << "" << std::endl;

    phi.FourierTransformForward(false);

    if (fnl != 0 || gnl != 0) {

        phi.assign_function_of_grids_kdep([&](auto k, auto wn) {
            real_t kmod = k.norm();
            ccomplex_t zeta = wn * the_cosmo_calc->get_amplitude(kmod, delta_matter) / the_cosmo_calc->get_transfer(kmod, delta_matter);
            return zeta; // zeta is temporarely stored in phi
        }, wnoise);

        phi.zero_DC_mode();
        delta_power.allocate(); 
        delta_power.FourierTransformForward(false);

        Conv->multiply_field(phi, phi , op::assign_to(delta_power)); // phi2 = zeta^2

        // <zeta^2> for the g_NL term. It has to be taken before the scale dependence is applied,
        // since that removes the mean of zeta^2
        real_t var_zeta = 0.0;
        if (nf != 0 && gnl != 0)
        {
            delta_power.FourierTransformBackward();
            var_zeta = delta_power.mean();
            delta_power.FourierTransformForward();
        }

        if (nf != 0)
        {
            delta_power.assign_function_of_grids_kdep([&](auto k, auto delta_power) {
                real_t kmod = k.norm();
                // k = 0 is zeroed, as pow(0, nf) does for nf > 0, instead of inf for nf < 0
                const real_t fac = (kmod > 0)? std::pow(kmod/k0, nf) : 0.0;
                return fac*delta_power;
            }, delta_power);
        }
 
        delta_power.FourierTransformBackward();
        phi.FourierTransformBackward();
        real_t var_phi = delta_power.mean();  // = <phi^2>, or zero if the scale dependence is applied (nf != 0)
        if (nf == 0)
            var_zeta = var_phi;

        music::ilog << "\n" << colors::BOLD << colors::HEADER << colors::SYM_DIAMOND << " Applying PNG modifications (local-type)" << colors::RESET << std::endl;
        if (fnl != 0)
            music::ilog << colors::SYM_CHECK << " " << colors::TASK_NAME << "Computing f_NL term" << colors::RESET << std::endl;

        // f_NL and g_NL are defined for Phi = -3/5 zeta, Phi > 0 in overdensities (Komatsu & Spergel 2001):
        // Phi = phi + f_NL (phi^2 - <phi^2>) + g_NL (phi^3 - 3 <phi^2> phi), which gives
        // zeta = zeta_G - 3/5 f_NL (zeta_G^2 - <zeta_G^2>) + 9/25 g_NL (zeta_G^3 - 3 <zeta_G^2> zeta_G)
        if (gnl != 0)
        {
            music::ilog << colors::SYM_CHECK << " " << colors::TASK_NAME << "Computing g_NL term" << colors::RESET << std::endl;

            // delta^3 of the Gaussian field, in its own grid so that delta^2 is kept for the f_NL term
            Grid_FFT<real_t> delta_cube({ngrid, ngrid, ngrid}, {boxlen, boxlen, boxlen});
            delta_cube.FourierTransformForward(false);
            if (nf != 0)
            {
                // scale-dependent case: the factor (k/k0)^nf acts on zeta^2, which is then multiplied with zeta
                Conv->multiply_field(delta_power, phi, op::assign_to(delta_cube));
            }
            else
            {
                // one product of three fields: (zeta^2) * zeta with zeta^2 truncated to the grid modes is not zeta^3
                Conv->multiply_field(phi, phi, phi, op::assign_to(delta_cube)); // delta3 = zeta^3
                Conv->release_triple();
            }

            delta_cube.FourierTransformBackward();
            delta_power.FourierTransformBackward();
            phi.FourierTransformBackward();

            phi.assign_function_of_grids_r([&](auto delta1, auto delta_power, auto delta_cube ){
                     return norm*(delta1 - fnl*(delta_power - var_phi)*3.0/5.0
                                         + gnl*(delta_cube - 3*var_zeta*delta1)*9.0/25.0) ;}, phi, delta_power, delta_cube);
        }
        else
        {
            phi.assign_function_of_grids_r([&](auto delta1, auto delta_power ){
                     return norm*(delta1 - fnl*(delta_power - var_phi)*3.0/5.0) ;}, phi, delta_power);
        }
        delta_power.reset();
        phi.FourierTransformForward();

        phi.assign_function_of_grids_kdep([&](auto k, auto delta) {
            real_t kmod = k.norm();
            return delta * the_cosmo_calc->get_transfer(kmod, delta_matter) / kmod /kmod ;
        }, phi);

    } else {
         phi.assign_function_of_grids_kdep([&](auto k, auto wn) {
            real_t kmod = k.norm();
            ccomplex_t delta = wn * the_cosmo_calc->get_amplitude(kmod, delta_matter);

            return delta / (kmod * kmod);
        }, wnoise);
    }
    phi.zero_DC_mode();
    if (!bDoBaryons && !bAnyEulerian)
    {
        wnoise.reset();
    }

    analytical::configure_plane_wave(the_config, boxlen, g1, phi, plane_wave_state);

    music::ilog << std::setw(70) << std::setfill(' ') << std::right << "took : " << std::setw(8) << get_wtime() - wtime << "s" << std::endl;

    //======================================================================
    //... compute 2LPT displacement potential ....
    //======================================================================
    if (LPTorder > 1)
    {
        phi2.allocate();
        phi2.FourierTransformForward(false);

        wtime = get_wtime();
        music::ilog << colors::SYM_CHECK << " " << colors::TASK_NAME << "Computing phi(2) term" << colors::RESET << std::setw(56) << std::setfill('.') << std::left << "" << std::endl;
        // sum of the principal 2x2 minors of the Hessian H as (tr H)^2/2 - sum_i H_ii^2/2 - sum_{i<j} H_ij^2:
        // squares only, which need one convolution buffer less than products of two fields
        Conv->convolve_SumOfHessiansSquare(phi, {0, 0}, {1, 1}, {2, 2}, op::multiply_assign_to(phi2, real_t(0.5)));
        Conv->convolve_Hessians(phi, {0, 0}, phi, {0, 0}, op::multiply_add_to(phi2, real_t(-0.5)));
        Conv->convolve_Hessians(phi, {1, 1}, phi, {1, 1}, op::multiply_add_to(phi2, real_t(-0.5)));
        Conv->convolve_Hessians(phi, {2, 2}, phi, {2, 2}, op::multiply_add_to(phi2, real_t(-0.5)));
        Conv->convolve_Hessians(phi, {0, 1}, phi, {0, 1}, op::subtract_from(phi2));
        Conv->convolve_Hessians(phi, {0, 2}, phi, {0, 2}, op::subtract_from(phi2));
        Conv->convolve_Hessians(phi, {1, 2}, phi, {1, 2}, op::subtract_from(phi2));

        if (bAddExternalTides)
        {
            // anisotropic contribution to Phi^{(2)} for external tides, note that phi2 = nabla^2 phi^(2) at this point.
            // cf. eq. (19) of Stuecker et al. 2020 (https://arxiv.org/abs/2003.06427)
            phi2.assign_function_of_grids_kdep([&](vec3_t<real_t> kvec, ccomplex_t pphi, ccomplex_t pphi2) {
                real_t k2 = kvec.norm_squared();
                real_t fac_aniso = (kvec[0] * kvec[0] * lss_aniso_lambda[0] + kvec[1] * kvec[1] * lss_aniso_lambda[1] + kvec[2] * kvec[2] * lss_aniso_lambda[2]);
                return pphi2 - (lss_aniso_sum_lambda * k2 + real_t(4.0/3.0) * fac_aniso ) * pphi;
            }, phi, phi2);
        }

        phi2.apply_InverseLaplacian();
        music::ilog << std::setw(70) << std::setfill(' ') << std::right << "took : " << std::setw(8) << get_wtime() - wtime << "s" << std::endl;

        if (bAddExternalTides)
        {
            music::wlog << "Added external tide contribution to phi(2)... Make sure your N-body code supports this!" << std::endl;
            music::wlog << " lss_aniso = (" << lss_aniso_lambda[0] << ", " << lss_aniso_lambda[1] << ", " << lss_aniso_lambda[2] << ")" << std::endl;
        }
    }

    //======================================================================
    //... compute 3LPT displacement potential
    //======================================================================
    if (LPTorder > 2)
    {
        


        //... phi3 = phi3a - 10/7 phi3b
        //... 3a term ...
        wtime = get_wtime();
        music::ilog << colors::SYM_CHECK << " " << colors::TASK_NAME << "Computing phi(3a) term" << colors::RESET << std::setw(55) << std::setfill('.') << std::left << "" << std::endl;
        phi3a.allocate();
        phi3a.FourierTransformForward(false);
        if (the_config.get_value_safe<bool>("setup", "LegacyTripleProduct", false))
        {
            music::wlog << "LegacyTripleProduct: phi(3a) is computed with two successive 3/2-rule products as in versions" << std::endl;
            music::wlog << "  up to v1.1b. This is less accurate, use it only to reproduce ICs of earlier versions." << std::endl;
            Conv->set_legacy_triple(true);
        }
        Conv->convolve_Hessians(phi, {0, 0}, phi, {1, 1}, phi, {2, 2}, op::assign_to(phi3a));
        Conv->convolve_Hessians(phi, {0, 1}, phi, {0, 2}, phi, {1, 2}, op::multiply_add_to(phi3a,2.0));
        Conv->convolve_Hessians(phi, {1, 2}, phi, {1, 2}, phi, {0, 0}, op::subtract_from(phi3a));
        Conv->convolve_Hessians(phi, {0, 2}, phi, {0, 2}, phi, {1, 1}, op::subtract_from(phi3a));
        Conv->convolve_Hessians(phi, {0, 1}, phi, {0, 1}, phi, {2, 2}, op::subtract_from(phi3a));
        Conv->release_triple(); // no further triple products, free their extra buffers
        phi3a.apply_InverseLaplacian();
        music::ilog << std::setw(70) << std::setfill(' ') << std::right << "took : " << std::setw(8) << get_wtime() - wtime << "s" << std::endl;

        //... 3b term ...
        wtime = get_wtime();
        music::ilog << colors::SYM_CHECK << " " << colors::TASK_NAME << "Computing phi(3b) term" << colors::RESET << std::setw(55) << std::setfill('.') << std::left << "" << std::endl;
        phi3b.allocate();
        phi3b.zero();
        phi3b.FourierTransformForward(false);
        Conv->convolve_SumOfHessians(phi, {0, 0}, phi2, {1, 1}, {2, 2}, op::multiply_add_to(phi3b,0.5));
        Conv->convolve_SumOfHessians(phi, {1, 1}, phi2, {2, 2}, {0, 0}, op::multiply_add_to(phi3b,0.5));
        Conv->convolve_SumOfHessians(phi, {2, 2}, phi2, {0, 0}, {1, 1}, op::multiply_add_to(phi3b,0.5));
        Conv->convolve_Hessians(phi, {0, 1}, phi2, {0, 1}, op::multiply_add_to(phi3b, -1.0));
        Conv->convolve_Hessians(phi, {0, 2}, phi2, {0, 2}, op::multiply_add_to(phi3b, -1.0));
        Conv->convolve_Hessians(phi, {1, 2}, phi2, {1, 2}, op::multiply_add_to(phi3b, -1.0));
        phi3b.apply_InverseLaplacian();
        music::ilog << std::setw(70) << std::setfill(' ') << std::right << "took : " << std::setw(8) << get_wtime() - wtime << "s" << std::endl;

        //... transversal term 3c...
        wtime = get_wtime();
        music::ilog << colors::SYM_CHECK << " " << colors::TASK_NAME << "Computing A(3) term" << colors::RESET << std::setw(58) << std::setfill('.') << std::left << "" << std::endl;
        for (int idim = 0; idim < 3; ++idim)
        {
            // cyclic rotations of indices
            int idimp = (idim + 1) % 3, idimpp = (idim + 2) % 3;
            A3[idim]->allocate();
            A3[idim]->FourierTransformForward(false);
            Conv->convolve_Hessians(phi2, {idim, idimp}, phi, {idim, idimpp}, op::assign_to(*A3[idim]));
            Conv->convolve_Hessians(phi2, {idim, idimpp}, phi, {idim, idimp}, op::subtract_from(*A3[idim]));
            Conv->convolve_DifferenceOfHessians(phi, {idimp, idimpp}, phi2, {idimp, idimp}, {idimpp, idimpp}, op::add_to(*A3[idim]));
            Conv->convolve_DifferenceOfHessians(phi2, {idimp, idimpp}, phi, {idimp, idimp}, {idimpp, idimpp}, op::subtract_from(*A3[idim]));
            A3[idim]->apply_InverseLaplacian();
        }
        music::ilog << std::setw(70) << std::setfill(' ') << std::right << "took : " << std::setw(8) << get_wtime() - wtime << "s" << std::endl;
    }

    ///... all non-linear terms are computed, free the convolution buffers
    Conv.reset();

    ///... scale all potentials with respective growth factors
    phi *= g1;

    if (LPTorder > 1)
    {
        phi2 *= g2;
    
        if (LPTorder > 2)
        {
            phi3a *= g3a;
            phi3b *= g3b;
            (*A3[0]) *= g3c;
            (*A3[1]) *= g3c;
            (*A3[2]) *= g3c;
        }
    }

    if (plane_wave_state.context.enabled && CONFIG::MPI_task_rank == 0)
    {
        music::ilog << "Plane-wave growth factors: "
                    << "g1=" << g1
                    << ", g2=" << g2
                    << ", g3a=" << g3a
                    << ", g3b=" << g3b
                    << ", g3c=" << g3c << std::endl;
    }

    //======================================================================

    // Testing
    const std::string testing = the_config.get_value_safe<std::string>("testing", "test", "none");

    if (testing == "potentials_and_densities")
    {
        music::wlog << "you are running in testing mode. No ICs, only diagnostic output will be written out!" << std::endl;
        if (LPTorder < 3)
        {
            music::elog << "testing mode 'potentials_and_densities' requires LPTorder = 3" << std::endl;
            throw std::runtime_error("testing mode 'potentials_and_densities' requires LPTorder = 3");
        }
        testing::output_potentials_and_densities(the_config, ngrid, boxlen, phi, phi2, phi3a, phi3b, A3);
        return 0;
    }

    // Combine 3LPT scalar potentials when downstream uses do not need all 4 fields separately
    bool bCombinedPotentialsParticles = false;
    bool bCombinedPotentialsLagrangian = false;
    if (LPTorder > 2)
    {
        if (!bAnyParticlesOrLagrangian)
        {
            phi3a.reset();
            phi3b.reset();
            A3[0]->reset();
            A3[1]->reset();
            A3[2]->reset();
        }
        else if (!bAnyEulerian && !plane_wave_state.context.enabled)
        {
            phi.FourierTransformForward();
            phi2.FourierTransformForward();
            phi3a.FourierTransformForward();
            phi3b.FourierTransformForward();
            if (!bAnyLagrangianField)
            {
                // Particle output needs only position sum (stored in phi2) and velocity sum (stored in phi)
                #pragma omp parallel for
                for (size_t i = 0; i < phi.size(0); ++i) {
                    for (size_t j = 0; j < phi.size(1); ++j) {
                        for (size_t k = 0; k < phi.size(2); ++k) {
                            const size_t idx = phi.get_idx(i, j, k);
                            const auto p1  = phi.kelem(idx);
                            const auto p2  = phi2.kelem(idx);
                            const auto p3a = phi3a.kelem(idx);
                            const auto p3b = phi3b.kelem(idx);
                            phi2.kelem(idx) = ((p1 + p2) + p3a) + p3b;
                            phi.kelem(idx)  = (vfac1 * p1 + vfac2 * p2) + (vfac3a * p3a + vfac3b * p3b);
                        }
                    }
                }
                phi3a.reset();
                phi3b.reset();
                bCombinedPotentialsParticles = true;
            }
            else
            {
                // Lagrangian field output also needs 1st-order phi for SPT density: keep phi, combine into phi2 and phi3a
                #pragma omp parallel for
                for (size_t i = 0; i < phi.size(0); ++i) {
                    for (size_t j = 0; j < phi.size(1); ++j) {
                        for (size_t k = 0; k < phi.size(2); ++k) {
                            const size_t idx = phi.get_idx(i, j, k);
                            const auto p1  = phi.kelem(idx);
                            const auto p2  = phi2.kelem(idx);
                            const auto p3a = phi3a.kelem(idx);
                            const auto p3b = phi3b.kelem(idx);
                            phi2.kelem(idx)  = ((p1 + p2) + p3a) + p3b;
                            phi3a.kelem(idx) = (vfac1 * p1 + vfac2 * p2) + (vfac3a * p3a + vfac3b * p3b);
                        }
                    }
                }
                phi3b.reset();
                bCombinedPotentialsLagrangian = true;
            }
        }
    }

    music::ilog << music::HRULE << std::endl;

    ///////////////////////////////////////////////////////////////////////
    // we store the densities here if we compute them
    //==============================================================//
    // main output loop, loop over all species that are enabled
    //==============================================================//
    for( size_t isp = 0; isp < species_list.size(); ++isp )
    {
        const auto& this_species = species_list[isp];
        const bool bLastSpecies = (isp + 1 == species_list.size());
        music::ilog << std::endl
                    << colors::BOLD << colors::HEADER << colors::SYM_DIAMOND << " Computing ICs for species " << colors::SYM_ATOM << " " << colors::SPECIES << cosmo_species_name[this_species] << colors::RESET << std::endl << std::endl;

        // const real_t C_species = (this_species == cosmo_species::baryon)? (1.0-the_cosmo_calc->cosmo_param_["f_b"]) : -the_cosmo_calc->cosmo_param_["f_b"];

        real_t C_species = (this_species == cosmo_species::baryon)? (1.0-the_cosmo_calc->cosmo_param_["f_b"]) : -the_cosmo_calc->cosmo_param_["f_b"];

        if( species_list.size() == 1 ){
            C_species = 0.0;
        }
        //! coefficient of the baryon-CDM density difference in the species density (masses, Eulerian amplitude)
        const real_t C_mass = bDoBaryonCDMRelativeMode ? C_species : real_t(0.0);

        // main loop block
        {
            std::unique_ptr<particle::lattice_generator<Grid_FFT<real_t>>> particle_lattice_generator_ptr;

            // if output plugin wants particles, then we need to store them, along with their IDs
            if( the_output_plugin->write_species_as( this_species ) == output_type::particles )
            {
                // somewhat arbitrarily, start baryon particle IDs from 2**31 if we have 32bit and from 2**56 if we have 64 bits
                size_t IDoffset = (this_species == cosmo_species::baryon)? ((the_output_plugin->has_64bit_ids())? 1 : 1): 0 ;

                // allocate particle structure and generate particle IDs
                bool secondary_lattice = (this_species == cosmo_species::baryon &&
                                        the_output_plugin->write_species_as(this_species) == output_type::particles) ? true : false;

                if( !tmp.is_allocated() ) tmp.allocate();

                particle_lattice_generator_ptr = 
                std::make_unique<particle::lattice_generator<Grid_FFT<real_t>>>( lattice_type, secondary_lattice, the_output_plugin->has_64bit_reals(), the_output_plugin->has_64bit_ids(), 
                    bDoBaryons, IDoffset, tmp, the_config );
            }

            // set the perturbed particle masses if we have baryons
            if( bDoBaryons && (the_output_plugin->write_species_as( this_species ) == output_type::particles
                || the_output_plugin->write_species_as( this_species ) == output_type::field_lagrangian) ) 
            {
                bool secondary_lattice = (this_species == cosmo_species::baryon &&
                                        the_output_plugin->write_species_as(this_species) == output_type::particles) ? true : false;

                const real_t munit = the_output_plugin->mass_unit();

                //======================================================================
                // initialise rho
                //======================================================================
                Grid_FFT<real_t> rho({ngrid, ngrid, ngrid}, {boxlen, boxlen, boxlen});

                wnoise.FourierTransformForward();
                rho.FourierTransformForward(false);
                rho.assign_function_of_grids_kdep( [&]( auto k, auto wn ){
                    return wn * the_cosmo_calc->get_amplitude_delta_bc(k.norm(),bDoLinearBCcorr);
                }, wnoise );
                if( bLastSpecies && !bDoLinearBCcorr ){
                    wnoise.reset();
                }
                rho.zero_DC_mode();
                rho.FourierTransformBackward();

                rho.apply_function_r( [&]( auto prho ){
                    return (1.0 + C_mass * prho) * Omega[this_species] * munit;
                });
                
                if( the_output_plugin->write_species_as( this_species ) == output_type::particles ){
                    particle_lattice_generator_ptr->set_masses( lattice_type, secondary_lattice, 1.0, the_output_plugin->has_64bit_reals(), rho, the_config );
                }else if( the_output_plugin->write_species_as( this_species ) == output_type::field_lagrangian ){
                    the_output_plugin->write_grid_data( rho, this_species, fluid_component::mass );
                }
            }

            //if( the_output_plugin->write_species_as( cosmo_species::dm ) == output_type::field_eulerian ){
            if( the_output_plugin->write_species_as(this_species) == output_type::field_eulerian )
            {
                //======================================================================
                // use QPT to get density and velocity fields
                //======================================================================
                Grid_FFT<ccomplex_t> psi({ngrid, ngrid, ngrid}, {boxlen, boxlen, boxlen});
                Grid_FFT<real_t> rho({ngrid, ngrid, ngrid}, {boxlen, boxlen, boxlen});

                //======================================================================
                // initialise rho
                //======================================================================
                wnoise.FourierTransformForward();
                rho.FourierTransformForward(false);
                rho.assign_function_of_grids_kdep( [&]( auto k, auto wn ){
                    return wn * the_cosmo_calc->get_amplitude_delta_bc(k.norm(), false);
                }, wnoise );
                if( bLastSpecies ){
                    wnoise.reset();
                }
                rho.zero_DC_mode();
                rho.FourierTransformBackward();
                
                rho.apply_function_r( [&]( auto prho ){
                    return std::sqrt( 1.0 + C_mass * prho );
                });

                //======================================================================
                // initialise psi = exp(i Phi(1)/hbar)
                //======================================================================
                phi.FourierTransformBackward();

                real_t maxdphi = -1.0;

                #pragma omp parallel for reduction(max:maxdphi)
                for( size_t i=0; i<phi.size(0)-1; ++i ){
                    size_t ir = (i+1)%phi.size(0);
                    for( size_t j=0; j<phi.size(1); ++j ){
                        size_t jr = (j+1)%phi.size(1);    
                        for( size_t k=0; k<phi.size(2); ++k ){
                            size_t kr = (k+1)%phi.size(2);
                            auto phic = phi.relem(i,j,k);

                            auto dphixr = std::fabs(phi.relem(ir,j,k) - phic);
                            auto dphiyr = std::fabs(phi.relem(i,jr,k) - phic);
                            auto dphizr = std::fabs(phi.relem(i,j,kr) - phic);
                            
                            maxdphi = std::max(maxdphi,std::max(dphixr,std::max(dphiyr,dphizr)));
                        }
                    }
                }
                #if defined(USE_MPI)
                    real_t local_maxdphi = maxdphi;
                    MPI_Allreduce( &local_maxdphi, &maxdphi, 1, MPI::get_datatype<real_t>(), MPI_MAX, MPI_COMM_WORLD );
                #endif
                const real_t hbar_safefac = 1.01;
                const real_t hbar = maxdphi / M_PI / Dplus0 * hbar_safefac;
                music::ilog << "Semiclassical PT : hbar = " << hbar << " (limited by initial potential, safety=" << hbar_safefac << ")." << std::endl;
                
                if( LPTorder == 1 ){
                    psi.assign_function_of_grids_r([hbar,Dplus0]( real_t pphi, real_t prho ){
                        return prho * std::exp(ccomplex_t(0.0,1.0/hbar) * (pphi / Dplus0)); // divide by Dplus since phi already contains it
                    }, phi, rho );
                }else if( LPTorder >= 2 ){
                    phi2.FourierTransformBackward();
                    // we don't have a 1/2 in the Veff term because pre-factor is already 3/7
                    psi.assign_function_of_grids_r([hbar,Dplus0]( real_t pphi, real_t pphi2, real_t prho ){
                        return prho * std::exp(ccomplex_t(0.0,1.0/hbar) * (pphi + pphi2) / Dplus0);
                    }, phi, phi2, rho );
                }
                if( bLastSpecies ){
                    phi.reset();
                }

                //======================================================================
                // evolve wave-function (one drift step) psi = psi *exp(-i hbar *k^2 dt / 2)
                //======================================================================
                psi.FourierTransformForward();
                psi.apply_function_k_dep([hbar,Dplus0]( auto epsi, auto k ){
                    auto k2 = k.norm_squared();
                    return epsi * std::exp( - ccomplex_t(0.0,0.5)*hbar* k2 * Dplus0);
                });
                psi.FourierTransformBackward();

                if( LPTorder >= 2 ){
                    psi.assign_function_of_grids_r([&](auto ppsi, auto pphi2) {
                        return ppsi * std::exp(ccomplex_t(0.0,1.0/hbar) * (pphi2) / Dplus0);
                    }, psi, phi2);
                    if( bLastSpecies ){
                        phi2.reset();
                    }
                }

                //======================================================================
                // compute rho
                //======================================================================
                rho.assign_function_of_grids_r([&]( auto p ){
                    auto pp = std::real(p)*std::real(p) + std::imag(p)*std::imag(p) - 1.0;
                    return pp;
                }, psi);

                the_output_plugin->write_grid_data( rho, this_species, fluid_component::density );
                rho.Write_PowerSpectrum(the_config.get_path_relative_to_config("input_powerspec_sampled_evolved_semiclassical.txt"));
                rho.FourierTransformBackward();
                
                //======================================================================
                // compute  v
                //======================================================================
                Grid_FFT<ccomplex_t> grad_psi({ngrid, ngrid, ngrid}, {boxlen, boxlen, boxlen});
                const real_t vunit = Dplus0 * vfac1 / boxlen * the_output_plugin->velocity_unit();
                if( !tmp.is_allocated() ) tmp.allocate();
                for( int idim=0; idim<3; ++idim )
                {
                    grad_psi.FourierTransformBackward(false);
                    grad_psi.copy_from(psi);
                    grad_psi.FourierTransformForward();
                    grad_psi.apply_function_k_dep([&](auto x, auto k) {
                        return x * ccomplex_t(0.0,k[idim]);
                    });
                    grad_psi.FourierTransformBackward();
                    
                    tmp.FourierTransformBackward(false);
                    tmp.assign_function_of_grids_r([&](auto ppsi, auto pgrad_psi, auto prho) {
                            return vunit * std::real((std::conj(ppsi) * pgrad_psi - ppsi * std::conj(pgrad_psi)) / ccomplex_t(0.0, 2.0 / hbar)/real_t(1.0+prho));
                        }, psi, grad_psi, rho);

                    fluid_component fc = (idim==0)? fluid_component::vx : ((idim==1)? fluid_component::vy : fluid_component::vz );
                    the_output_plugin->write_grid_data( tmp, this_species, fc );
                }
                if( bLastSpecies ){
                    tmp.reset();
                }
            }

            if( the_output_plugin->write_species_as( this_species ) == output_type::particles 
             || the_output_plugin->write_species_as( this_species ) == output_type::field_lagrangian )
            {
                //===================================================================================
                // we store displacements and velocities here if we compute them
                //===================================================================================
                

                bool shifted_lattice = (this_species == cosmo_species::baryon &&
                                        the_output_plugin->write_species_as(this_species) == output_type::particles) ? true : false;

                if( !tmp.is_allocated() ) tmp.allocate();
                
                // The interpolator is only needed for the glass compensation kernel.
                // Building it allocates and exchanges ghost slabs, so skip it for
                // all other particle loads
                std::unique_ptr<grid_interpolate<1,Grid_FFT<real_t>>> interp;
                if( lattice_type == particle::lattice_glass ){
                    interp = std::make_unique<grid_interpolate<1,Grid_FFT<real_t>>>( tmp );
                }

                if( phi.is_allocated() ) phi.FourierTransformForward();
                if( LPTorder > 1 && phi2.is_allocated() ){
                    phi2.FourierTransformForward();
                }
                if( LPTorder > 2 ){
                    if( phi3a.is_allocated() ) phi3a.FourierTransformForward();
                    if( phi3b.is_allocated() ) phi3b.FourierTransformForward();
                    if( A3[0]->is_allocated() ) A3[0]->FourierTransformForward();
                    if( A3[1]->is_allocated() ) A3[1]->FourierTransformForward();
                    if( A3[2]->is_allocated() ) A3[2]->FourierTransformForward();
                }
                if( wnoise.is_allocated() ) wnoise.FourierTransformForward();
                analytical::dump_plane_wave_gradients(
                    the_config,
                    plane_wave_state,
                    LPTorder,
                    phi,
                    phi2,
                    phi3a,
                    phi3b,
                    A3,
                    tmp,
                    [&](int grad_dim, const std::array<size_t,3>& ijk) {
                        return lg.gradient(grad_dim, ijk);
                    });
            
                // write out positions
                for( int idim=0; idim<3; ++idim ){
                    // cyclic rotations of indices
                    const int idimp = (idim+1)%3, idimpp = (idim+2)%3;
                    const real_t lunit = the_output_plugin->position_unit();
                    
                    tmp.FourierTransformForward(false);

                    // combine the various LPT potentials into one and take gradient
                    #pragma omp parallel for 
                    for (size_t i = 0; i < phi.size(0); ++i) {
                        for (size_t j = 0; j < phi.size(1); ++j) {
                            for (size_t k = 0; k < phi.size(2); ++k) {
                                size_t idx = phi.get_idx(i,j,k);
                                ccomplex_t phitot;
                                if( bCombinedPotentialsParticles || bCombinedPotentialsLagrangian ){
                                    phitot = phi2.kelem(idx);
                                }else{
                                    phitot = phi.kelem(idx);

                                    if( LPTorder > 1 ){
                                        phitot += phi2.kelem(idx);
                                    }

                                    if( LPTorder > 2 ){
                                        phitot += phi3a.kelem(idx);
                                        phitot += phi3b.kelem(idx);
                                    }
                                }

                                tmp.kelem(idx) = lg.gradient(idim,tmp.get_k3(i,j,k)) * phitot;

                                if( LPTorder > 2 ){
                                    tmp.kelem(idx) += lg.gradient(idimp,tmp.get_k3(i,j,k)) * A3[idimpp]->kelem(idx) - lg.gradient(idimpp,tmp.get_k3(i,j,k)) * A3[idimp]->kelem(idx);
                                }

                                if( the_output_plugin->write_species_as( this_species ) == output_type::particles && lattice_type == particle::lattice_glass){
                                    tmp.kelem(idx) *= interp->compensation_kernel( tmp.get_k<real_t>(i,j,k) ) ;
                                }

                                // divide by Lbox, because displacement is in box units for output plugin
                                tmp.kelem(idx) *=  lunit / boxlen;
                            }
                        }
                    }
                    tmp.zero_DC_mode();
                    tmp.FourierTransformBackward();

                    // if we write particle data, store particle data in particle structure
                    if( the_output_plugin->write_species_as( this_species ) == output_type::particles )
                    {
                        particle_lattice_generator_ptr->set_positions( lattice_type, shifted_lattice, idim, lunit, the_output_plugin->has_64bit_reals(), tmp, the_config );
                    } 
                    // otherwise write out the grid data directly to the output plugin
                    // else if( the_output_plugin->write_species_as( cosmo_species::dm ) == output_type::field_lagrangian )
                    else if( the_output_plugin->write_species_as( this_species ) == output_type::field_lagrangian )
                    {
                        fluid_component fc = (idim==0)? fluid_component::dx : ((idim==1)? fluid_component::dy : fluid_component::dz );
                        the_output_plugin->write_grid_data( tmp, this_species, fc );
                    }
                }
                if( bLastSpecies && (bCombinedPotentialsParticles || bCombinedPotentialsLagrangian) ){
                    phi2.reset();
                }

                // write out velocities
                for( int idim=0; idim<3; ++idim ){
                    // cyclic rotations of indices
                    int idimp = (idim+1)%3, idimpp = (idim+2)%3;
                    const real_t vunit = the_output_plugin->velocity_unit();
                    
                    tmp.FourierTransformForward(false);

                    #pragma omp parallel for
                    for (size_t i = 0; i < phi.size(0); ++i) {
                        for (size_t j = 0; j < phi.size(1); ++j) {
                            for (size_t k = 0; k < phi.size(2); ++k) {
                                size_t idx = phi.get_idx(i,j,k);
                                
                                ccomplex_t phitot_v;
                                if( bCombinedPotentialsParticles ){
                                    phitot_v = phi.kelem(idx);
                                }else if( bCombinedPotentialsLagrangian ){
                                    phitot_v = phi3a.kelem(idx);
                                }else{
                                    phitot_v = vfac1 * phi.kelem(idx);
                                    
                                    if( LPTorder > 1 ){
                                        phitot_v += vfac2 * phi2.kelem(idx);
                                    }

                                    if( LPTorder > 2 ){
                                        phitot_v += vfac3a * phi3a.kelem(idx) + vfac3b * phi3b.kelem(idx);
                                    }
                                }
                                
                                tmp.kelem(idx) = lg.gradient(idim,tmp.get_k3(i,j,k)) * phitot_v;
                                
                                if( LPTorder > 2 ){
                                    tmp.kelem(idx) += vfac3c * (lg.gradient(idimp,tmp.get_k3(i,j,k)) * A3[idimpp]->kelem(idx) - lg.gradient(idimpp,tmp.get_k3(i,j,k)) * A3[idimp]->kelem(idx));
                                }

                                // if multi-species, then add vbc component backwards
                                if( bDoBaryons & bDoLinearBCcorr ){
                                    real_t knorm = wnoise.get_k<real_t>(i,j,k).norm();
                                    tmp.kelem(idx) -= vfac1 * C_species * the_cosmo_calc->get_amplitude_theta_bc(knorm, bDoLinearBCcorr) * wnoise.kelem(i,j,k) * lg.gradient(idim,tmp.get_k3(i,j,k)) / (knorm*knorm);
                                }

                                // correct with interpolation kernel if we used interpolation to read out the positions (for glasses)
                                if( the_output_plugin->write_species_as( this_species ) == output_type::particles && lattice_type == particle::lattice_glass){
                                    tmp.kelem(idx) *= interp->compensation_kernel( tmp.get_k<real_t>(i,j,k) );
                                }

                                // correct velocity with PLT mode growth rate
                                tmp.kelem(idx) *= lg.vfac_corr(tmp.get_k3(i,j,k));

                                if( bAddExternalTides ){
                                    // modify velocities with anisotropic expansion factor**2
                                    tmp.kelem(idx) *= std::pow(lss_aniso_alpha[idim],2.0);
                                }

                                // divide by Lbox, because displacement is in box units for output plugin
                                tmp.kelem(idx) *= vunit / boxlen;
                            }
                        }
                    }
                    tmp.zero_DC_mode();
                    tmp.FourierTransformBackward();

                    // if we write particle data, store particle data in particle structure
                    if( the_output_plugin->write_species_as( this_species ) == output_type::particles )
                    {
                        particle_lattice_generator_ptr->set_velocities( lattice_type, shifted_lattice, idim, the_output_plugin->has_64bit_reals(), tmp, the_config );
                    }
                    // otherwise write out the grid data directly to the output plugin
                    else if( the_output_plugin->write_species_as( this_species ) == output_type::field_lagrangian )
                    {
                        fluid_component fc = (idim==0)? fluid_component::vx : ((idim==1)? fluid_component::vy : fluid_component::vz );
                        the_output_plugin->write_grid_data( tmp, this_species, fc );
                    }
                }
                if( bLastSpecies ){
                    phi2.reset();
                    phi3a.reset();
                    phi3b.reset();
                    A3[0]->reset();
                    A3[1]->reset();
                    A3[2]->reset();
                    wnoise.reset();
                }

                if( the_output_plugin->write_species_as( this_species ) == output_type::particles )
                {
                    if( bLastSpecies ){
                        phi.reset();
                        tmp.reset();
                    }
                    the_output_plugin->write_particle_data( particle_lattice_generator_ptr->get_particles(), this_species, Omega[this_species] );
                }
                
                if( the_output_plugin->write_species_as( this_species ) == output_type::field_lagrangian )
                {
                    // use density simply from 1st order SPT
                    phi.FourierTransformForward();
                    tmp.FourierTransformForward(false);
                    tmp.assign_function_of_grids_kdep( []( auto kvec, auto pphi ){
                        return kvec.norm_squared() *  pphi;
                    }, phi);
                    if( bLastSpecies ){
                        phi.reset();
                    }
                    tmp.Write_PowerSpectrum("input_powerspec_sampled_SPT.txt");
                    tmp.FourierTransformBackward();
                    the_output_plugin->write_grid_data( tmp, this_species, fluid_component::density );
                    if( bLastSpecies ){
                        tmp.reset();
                    }
                }
            }

        }
        
        music::ilog << music::HRULE << std::endl;
        
    }
    return 0;
}


} // end namespace ic_generator
