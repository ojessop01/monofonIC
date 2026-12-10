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
#include <padded_workspace.hh>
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
    //! enable also back-scaled decaying relative velocity mode? only first order!
    const bool bDoLinearBCcorr = the_config.get_value_safe<bool>("setup", "DoBaryonVrel", false);
    music::ilog << "Baryon linear relative velocity mode is " << colors::CONFIG_VALUE << (bDoLinearBCcorr?"enabled":"disabled") << colors::RESET << std::endl;
    //! enable self-consistent finite-temperature + relative-velocity + spatially varying sound-speed LPT?
    const bool bDoBaryonFiniteTemp = bDoBaryons && the_cosmo_calc->baryon_thermo_lpt_.is_initialized();
    const int ft_isolate_order = bDoBaryonFiniteTemp
        ? the_config.get_value_safe<int>("setup", "BaryonLPTIsolateOrder", 0)
        : 0;
    if (ft_isolate_order < 0 || ft_isolate_order > 3) {
        throw std::runtime_error("setup/BaryonLPTIsolateOrder must be 0 (full sum), 1, 2, or 3.");
    }
    if (ft_isolate_order > LPTorder) {
        throw std::runtime_error("setup/BaryonLPTIsolateOrder cannot exceed setup/LPTorder.");
    }
    const bool ft_accum_1 = (ft_isolate_order == 0 || ft_isolate_order == 1);
    const bool ft_accum_2 = (ft_isolate_order == 0 || ft_isolate_order == 2);
    const bool ft_accum_3 = (ft_isolate_order == 0 || ft_isolate_order == 3);
    //! hybrid scheme: species-specific finite-T physics at first order only; standard cold total-matter
    //! 2LPT/3LPT (phi2, phi3a, phi3b, A3) applied identically to both species at higher order
    //! centre-of-mass displacement scheme (Hahn et al. 2021 structure with finite-T transfer functions):
    //! both species get the total-matter displacement; the full finite-T delta_bc(z_start) goes into particle masses;
    //! velocities and gas temperature stay species-specific at first order. Implies the hybrid scheme.
    const bool bFTCoM = bDoBaryonFiniteTemp && the_config.get_value_safe<bool>("setup", "BaryonFiniteTempCoMDisplacement", false);
    const bool bFTHybrid = bDoBaryonFiniteTemp &&
        (bFTCoM || the_config.get_value_safe<bool>("setup", "BaryonFiniteTempHybrid", false));
    if (bFTCoM) {
        if (!the_cosmo_calc->baryon_thermo_lpt_.has_mass_perturbations()) {
            throw std::runtime_error("setup/BaryonFiniteTempCoMDisplacement = yes needs particle mass perturbations "
                                     "(BaryonMassPerturbations = auto or yes, and a lattice particle load, not glass).");
        }
    }
    if (bFTHybrid && ft_isolate_order != 0) {
        throw std::runtime_error("setup/BaryonFiniteTempHybrid = yes cannot be combined with BaryonLPTIsolateOrder != 0.");
    }
    const bool bDoBaryon3LPT = bDoBaryonFiniteTemp && !bFTHybrid && (LPTorder > 2) && the_cosmo_calc->baryon_thermo_lpt_.has_3lpt();
    const bool bUseLegacyCold3LPT = (LPTorder > 2) && !bDoBaryon3LPT && (!bDoBaryonFiniteTemp || ft_accum_3);
    if (bDoBaryonFiniteTemp && (fnl != 0.0 || gnl != 0.0)) {
        // the finite-T species fields are built from the Gaussian white noise, not from the modified phi
        throw std::runtime_error("cosmology/fnl and cosmology/gnl are not supported with setup/DoBaryonFiniteTemp = yes.");
    }
    if (bDoBaryonFiniteTemp) {
        music::ilog << "Baryon finite-temperature & sound-speed LPT is " << colors::CONFIG_VALUE << "enabled" << colors::RESET << std::endl;
        if (bFTCoM) {
            music::ilog << "BaryonFiniteTempCoMDisplacement = yes: total-matter displacement for both species, "
                        << "full finite-T delta_bc(z_start) in particle masses, species-specific velocities and temperature." << std::endl;
        }
        if (bFTHybrid) {
            music::ilog << "BaryonFiniteTempHybrid = yes: finite-T species fields at 1st order only; cold total-matter "
                        << "LPT at orders 2.." << LPTorder << " for both species." << std::endl;
        }
        if (ft_isolate_order != 0) {
            music::wlog << "BaryonLPTIsolateOrder = " << ft_isolate_order
                        << ": outputting ONLY isolated order-" << ft_isolate_order
                        << " finite-T LPT contribution." << std::endl;
        }
        if (LPTorder > 2) {
            if (bDoBaryon3LPT) {
                music::ilog << "Self-consistent finite-temperature baryon-CDM 3LPT is " << colors::CONFIG_VALUE << "enabled" << colors::RESET << std::endl;
            } else {
                music::wlog << "DoBaryon3LPT = no: adding legacy cold CoM 3LPT potentials on top of finite-T 1LPT/2LPT." << std::endl;
            }
        }
        music::wlog << "DoBaryonFiniteTemp: baryon and CDM fields are taken from CLASS at zstart and evolved forward from z_drag; "
                    << "they are not back-scaled from ztarget." << std::endl;
        if (bDoLinearBCcorr) {
            music::wlog << "DoBaryonVrel has no effect with DoBaryonFiniteTemp: relative velocities are always included." << std::endl;
        }
        if (the_config.get_value_safe<bool>("cosmology", "ZeroRadiation", false)) {
            music::wlog << "ZeroRadiation = yes is inconsistent with DoBaryonFiniteTemp: the CLASS fields at zstart include radiation, "
                        << "so a radiation-free simulation will not reproduce the linear amplitude at ztarget." << std::endl;
        }
    }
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
    if (bDoBaryonFiniteTemp) {
        the_cosmo_calc->baryon_thermo_lpt_.write_thermo_transfer_table(
            the_config.get_path_relative_to_config("input_thermo_transfer.txt"));
    }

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
        music::ilog << " norm     = " << colors::CONFIG_VALUE << std::setw(16) << norm << colors::RESET << std::endl;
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

    // Species-distinct finite-temperature + relative-velocity LPT grids (allocated only when bDoBaryonFiniteTemp)
    Grid_FFT<real_t> ft_phi_c({ngrid, ngrid, ngrid}, {boxlen, boxlen, boxlen}, false);
    Grid_FFT<real_t> ft_phi_b({ngrid, ngrid, ngrid}, {boxlen, boxlen, boxlen}, false);
    Grid_FFT<real_t> ft_psi_vc({ngrid, ngrid, ngrid}, {boxlen, boxlen, boxlen}, false);
    Grid_FFT<real_t> ft_psi_vb({ngrid, ngrid, ngrid}, {boxlen, boxlen, boxlen}, false);
    Grid_FFT<real_t> ft_A2c_x({ngrid, ngrid, ngrid}, {boxlen, boxlen, boxlen}, false);
    Grid_FFT<real_t> ft_A2c_y({ngrid, ngrid, ngrid}, {boxlen, boxlen, boxlen}, false);
    Grid_FFT<real_t> ft_A2c_z({ngrid, ngrid, ngrid}, {boxlen, boxlen, boxlen}, false);
    Grid_FFT<real_t> ft_A2b_x({ngrid, ngrid, ngrid}, {boxlen, boxlen, boxlen}, false);
    Grid_FFT<real_t> ft_A2b_y({ngrid, ngrid, ngrid}, {boxlen, boxlen, boxlen}, false);
    Grid_FFT<real_t> ft_A2b_z({ngrid, ngrid, ngrid}, {boxlen, boxlen, boxlen}, false);
    Grid_FFT<real_t> ft_A2vc_x({ngrid, ngrid, ngrid}, {boxlen, boxlen, boxlen}, false);
    Grid_FFT<real_t> ft_A2vc_y({ngrid, ngrid, ngrid}, {boxlen, boxlen, boxlen}, false);
    Grid_FFT<real_t> ft_A2vc_z({ngrid, ngrid, ngrid}, {boxlen, boxlen, boxlen}, false);
    Grid_FFT<real_t> ft_A2vb_x({ngrid, ngrid, ngrid}, {boxlen, boxlen, boxlen}, false);
    Grid_FFT<real_t> ft_A2vb_y({ngrid, ngrid, ngrid}, {boxlen, boxlen, boxlen}, false);
    Grid_FFT<real_t> ft_A2vb_z({ngrid, ngrid, ngrid}, {boxlen, boxlen, boxlen}, false);
    Grid_FFT<real_t> ft_delta_T({ngrid, ngrid, ngrid}, {boxlen, boxlen, boxlen}, false);
    Grid_FFT<real_t> ft_delta_cs2({ngrid, ngrid, ngrid}, {boxlen, boxlen, boxlen}, false);

    std::array<Grid_FFT<real_t> *, 3> ft_A2c({&ft_A2c_x, &ft_A2c_y, &ft_A2c_z});
    std::array<Grid_FFT<real_t> *, 3> ft_A2b({&ft_A2b_x, &ft_A2b_y, &ft_A2b_z});
    std::array<Grid_FFT<real_t> *, 3> ft_A2vc({&ft_A2vc_x, &ft_A2vc_y, &ft_A2vc_z});
    std::array<Grid_FFT<real_t> *, 3> ft_A2vb({&ft_A2vb_x, &ft_A2vb_y, &ft_A2vb_z});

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

        // the -3/5 factor is to match the usual fnl  in terms of phi
        // 3/5 fnl_zeta = fnl_phi
        // the -9/25 factor is to match the usual gnl  in terms of phi
        // 9/25 gnl_zeta = gnl_phi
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
                                         - gnl*(delta_cube - 3*var_zeta*delta1)*9.0/25.0) ;}, phi, delta_power, delta_cube);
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
    if (bUseLegacyCold3LPT)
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
    
        if (bUseLegacyCold3LPT)
        {
            phi3a *= g3a;
            phi3b *= g3b;
            (*A3[0]) *= g3c;
            (*A3[1]) *= g3c;
            (*A3[2]) *= g3c;
        }
    }

    if (plane_wave_state.context.enabled && bDoBaryonFiniteTemp)
    {
        // the plane wave only modifies phi; the finite-T species fields would ignore it
        throw std::runtime_error("The plane-wave test mode is not supported with setup/DoBaryonFiniteTemp = yes.");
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
    // Self-consistent finite-temperature & relative-velocity baryon-CDM LPT
    //======================================================================
    if (bDoBaryonFiniteTemp)
    {
        // products of padded real-space fields, kept across many products (the convolver above is freed by now)
#if defined(USE_CONVOLVER_ORSZAG)
        PaddedWorkspace<real_t> PW({ngrid, ngrid, ngrid}, {boxlen, boxlen, boxlen}, true);
#else
        PaddedWorkspace<real_t> PW({ngrid, ngrid, ngrid}, {boxlen, boxlen, boxlen}, false);
#endif
        const auto &ft = the_cosmo_calc->baryon_thermo_lpt_;
        // the solver's two-fluid fraction Omega_b / Omega_cb; cosmo_param_["f_b"] = Omega_b / Omega_m differs with massive neutrinos
        const real_t fb = real_t(ft.baryon_fraction());
        const real_t fc = real_t(1.0) - fb;

        wtime = get_wtime();
        music::ilog << colors::SYM_CHECK << " " << colors::TASK_NAME
                    << "Computing finite-T baryon-CDM 1LPT fields" << colors::RESET
                    << std::setw(42) << std::setfill('.') << std::left << "" << std::endl;

        wnoise.FourierTransformForward();
        ft_phi_c.allocate();    ft_phi_c.FourierTransformForward(false);
        ft_phi_b.allocate();    ft_phi_b.FourierTransformForward(false);
        ft_psi_vc.allocate();   ft_psi_vc.FourierTransformForward(false);
        ft_psi_vb.allocate();   ft_psi_vb.FourierTransformForward(false);
        ft_delta_T.allocate();  ft_delta_T.FourierTransformForward(false);
        ft_delta_cs2.allocate(); ft_delta_cs2.FourierTransformForward(false);

        const bool run_3lpt = bDoBaryon3LPT && ft_accum_3;
        const bool keep_dmu_for_3lpt = run_3lpt && ft.has_perturbed_recomb() && ft.has_2lpt_sound_speed();
        const bool do_cross_T_mu_o2 =
            (LPTorder > 1) && ft_accum_2 && ft.has_perturbed_recomb() && ft.has_2lpt_sound_speed();

        #pragma omp parallel for
        for (size_t i = 0; i < wnoise.size(0); ++i)
        {
            for (size_t j = 0; j < wnoise.size(1); ++j)
            {
                for (size_t k = 0; k < wnoise.size(2); ++k)
                {
                    const size_t idx = wnoise.get_idx(i, j, k);
                    const auto kvec = wnoise.get_k<real_t>(i, j, k);
                    const double kmod = kvec.norm();
                    const ccomplex_t wn = wnoise.kelem(idx);
                    if (kmod <= 0.0)
                    {
                        ft_phi_c.kelem(idx) = 0.0;
                        ft_phi_b.kelem(idx) = 0.0;
                        ft_psi_vc.kelem(idx) = 0.0;
                        ft_psi_vb.kelem(idx) = 0.0;
                        ft_delta_T.kelem(idx) = 0.0;
                        ft_delta_cs2.kelem(idx) = 0.0;
                        continue;
                    }
                    const double mu = ft.direction_cosine(kvec[0], kvec[1], kvec[2]);
                    const auto lk = ft.make_lookup(kmod, mu);
                    const auto ms = ft.eval_1lpt_start(lk);
                    if (bFTCoM) {
                        // total-matter potential; independent of the mass encoding since f_c c_c + f_b c_b = 0
                        const std::complex<double> phi_m = double(fc) * ms.phi_c + double(fb) * ms.phi_b;
                        ft_phi_c.kelem(idx) = wn * ccomplex_t(phi_m);
                        ft_phi_b.kelem(idx) = wn * ccomplex_t(phi_m);
                    } else {
                        ft_phi_c.kelem(idx) = wn * ccomplex_t(ms.phi_c);
                        ft_phi_b.kelem(idx) = wn * ccomplex_t(ms.phi_b);
                    }
                    ft_psi_vc.kelem(idx) = wn * ccomplex_t(ms.psi_vc);
                    ft_psi_vb.kelem(idx) = wn * ccomplex_t(ms.psi_vb);
                    ft_delta_T.kelem(idx) = wn * ccomplex_t(ms.delta_T);
                    ft_delta_cs2.kelem(idx) = wn * ccomplex_t(ms.delta_cs2);
                }
            }
        }
        ft_phi_c.zero_DC_mode();
        ft_phi_b.zero_DC_mode();
        ft_psi_vc.zero_DC_mode();
        ft_psi_vb.zero_DC_mode();
        ft_delta_T.zero_DC_mode();
        ft_delta_cs2.zero_DC_mode();

        // Non-linear molecular-weight x temperature cross term in delta_cs2 at a_start: delta_T^(1) * delta_mu_inv^(1) (order 2)
        // Computed via pad_to_real / real_to_unpad_k without keeping an extra permanent N^3 ft_dmu_st grid alive across the run.
        std::unique_ptr<Grid_FFT<real_t>> cross_T_mu_o2;
        if (do_cross_T_mu_o2)
        {
            cross_T_mu_o2 = std::make_unique<Grid_FFT<real_t>>(
                std::array<size_t, 3>{ngrid, ngrid, ngrid},
                std::array<real_t, 3>{boxlen, boxlen, boxlen});
            cross_T_mu_o2->FourierTransformForward(false);
            auto r_dT1 = PW.make_padded_grid();
            auto r_dmu1 = PW.make_padded_grid();
            PW.pad_to_real([&](size_t i, size_t j, size_t k) -> ccomplex_t {
                return ft_delta_T.kelem(i, j, k);
            }, *r_dT1);
            PW.pad_to_real([&](size_t i, size_t j, size_t k) -> ccomplex_t {
                return ft_delta_cs2.kelem(i, j, k) - ft_delta_T.kelem(i, j, k);
            }, *r_dmu1);
            #pragma omp parallel for
            for (size_t idx = 0; idx < r_dT1->ntot_; ++idx)
                r_dT1->relem(idx) *= r_dmu1->relem(idx);
            r_dmu1.reset();
            PW.real_to_unpad_k(*r_dT1, op::assign_to(*cross_T_mu_o2));
            cross_T_mu_o2->zero_DC_mode();
        }
        if (!ft_accum_1)
        {
            ft_phi_c.FourierTransformForward(false);    ft_phi_c.zero();
            ft_phi_b.FourierTransformForward(false);    ft_phi_b.zero();
            ft_psi_vc.FourierTransformForward(false);   ft_psi_vc.zero();
            ft_psi_vb.FourierTransformForward(false);   ft_psi_vb.zero();
            ft_delta_T.FourierTransformForward(false);  ft_delta_T.zero();
            ft_delta_cs2.FourierTransformForward(false);
            if (cross_T_mu_o2)
                ft_delta_cs2.copy_from(*cross_T_mu_o2);
            else
                ft_delta_cs2.zero();
        }
        else if (cross_T_mu_o2)
        {
            ft_delta_cs2.FourierTransformForward();
            ft_delta_T.FourierTransformForward();
            #pragma omp parallel for
            for (size_t idx = 0; idx < ft_delta_cs2.ntot_; ++idx)
                ft_delta_cs2[idx] += (*cross_T_mu_o2)[idx];
        }
        cross_T_mu_o2.reset();
        music::ilog << std::setw(70) << std::setfill(' ') << std::right << "took : " << std::setw(8) << get_wtime() - wtime << "s" << std::endl;

        if (LPTorder > 1 && (ft_accum_2 || run_3lpt) && !bFTHybrid)
        {
            wtime = get_wtime();
            music::ilog << colors::SYM_CHECK << " " << colors::TASK_NAME
                        << (run_3lpt ? "Computing finite-T & sound-speed 2LPT + 3LPT fields"
                                     : "Computing finite-T & sound-speed 2LPT fields")
                        << colors::RESET
                        << std::setw(run_3lpt ? 27 : 34) << std::setfill('.') << std::left << "" << std::endl;

            auto make_kgrid = [&]() {
                auto g = std::make_unique<Grid_FFT<real_t>>(
                    std::array<size_t, 3>{ngrid, ngrid, ngrid},
                    std::array<real_t, 3>{boxlen, boxlen, boxlen});
                g->FourierTransformForward(false);
                g->zero();
                return g;
            };

            // RAII pools of reusable N^3 and (3N/2)^3 Grid_FFT buffers so every temporary field has
            // one clear mathematical name and lifetime while reusing workspace across nodes (E1, T1).
            struct GridScratchPool
            {
                std::array<size_t, 3> dims;
                std::array<real_t, 3> box;
                std::vector<std::unique_ptr<Grid_FFT<real_t>>> free_list;

                struct Lease
                {
                    GridScratchPool *pool = nullptr;
                    std::unique_ptr<Grid_FFT<real_t>> grid;
                    Lease() = default;
                    Lease(GridScratchPool *p, std::unique_ptr<Grid_FFT<real_t>> g)
                        : pool(p), grid(std::move(g)) {}
                    Lease(const Lease &) = delete;
                    Lease &operator=(const Lease &) = delete;
                    Lease(Lease &&o) noexcept : pool(o.pool), grid(std::move(o.grid)) { o.pool = nullptr; }
                    Lease &operator=(Lease &&o) noexcept
                    {
                        if (this != &o)
                        {
                            release();
                            pool = o.pool;
                            grid = std::move(o.grid);
                            o.pool = nullptr;
                        }
                        return *this;
                    }
                    ~Lease() { release(); }
                    void release()
                    {
                        if (pool && grid)
                            pool->free_list.push_back(std::move(grid));
                        pool = nullptr;
                    }
                    explicit operator bool() const { return static_cast<bool>(grid); }
                    Grid_FFT<real_t> &operator*() { return *grid; }
                    const Grid_FFT<real_t> &operator*() const { return *grid; }
                    Grid_FFT<real_t> *operator->() { return grid.get(); }
                    const Grid_FFT<real_t> *operator->() const { return grid.get(); }
                };

                Lease checkout_k(bool zero_init = false)
                {
                    std::unique_ptr<Grid_FFT<real_t>> g;
                    if (!free_list.empty())
                    {
                        g = std::move(free_list.back());
                        free_list.pop_back();
                    }
                    else
                    {
                        g = std::make_unique<Grid_FFT<real_t>>(dims, box);
                    }
                    g->FourierTransformForward(false);
                    if (zero_init)
                        g->zero();
                    return Lease(this, std::move(g));
                }

                std::array<Lease, 3> checkout_vec3_k(bool zero_init = false)
                {
                    return {checkout_k(zero_init), checkout_k(zero_init), checkout_k(zero_init)};
                }
            };
            using GridLease = GridScratchPool::Lease;
            GridScratchPool scratch{{ngrid, ngrid, ngrid}, {boxlen, boxlen, boxlen}, {}};

            struct PaddedScratchPool
            {
                PaddedWorkspace<real_t> *conv = nullptr;
                std::vector<std::unique_ptr<PaddedRealBuffer<real_t>>> free_list;

                struct Lease
                {
                    PaddedScratchPool *pool = nullptr;
                    std::unique_ptr<PaddedRealBuffer<real_t>> grid;
                    Lease() = default;
                    Lease(PaddedScratchPool *p, std::unique_ptr<PaddedRealBuffer<real_t>> g)
                        : pool(p), grid(std::move(g)) {}
                    Lease(const Lease &) = delete;
                    Lease &operator=(const Lease &) = delete;
                    Lease(Lease &&o) noexcept : pool(o.pool), grid(std::move(o.grid)) { o.pool = nullptr; }
                    Lease &operator=(Lease &&o) noexcept
                    {
                        if (this != &o)
                        {
                            release();
                            pool = o.pool;
                            grid = std::move(o.grid);
                            o.pool = nullptr;
                        }
                        return *this;
                    }
                    ~Lease() { release(); }
                    void release()
                    {
                        if (pool && grid)
                            pool->free_list.push_back(std::move(grid));
                        pool = nullptr;
                    }
                    explicit operator bool() const { return static_cast<bool>(grid); }
                    PaddedRealBuffer<real_t> &operator*() { return *grid; }
                    const PaddedRealBuffer<real_t> &operator*() const { return *grid; }
                    PaddedRealBuffer<real_t> *operator->() { return grid.get(); }
                    const PaddedRealBuffer<real_t> *operator->() const { return grid.get(); }
                };

                Lease checkout()
                {
                    if (!free_list.empty())
                    {
                        auto g = std::move(free_list.back());
                        free_list.pop_back();
                        return Lease(this, std::move(g));
                    }
                    return Lease(this, conv->make_padded_grid());
                }
            };
            using PaddedLease = PaddedScratchPool::Lease;
            PaddedScratchPool pscratch{&PW, {}};

            // Symmetric 3x3 index helper: (0,0)->0, (0,1)->1, (0,2)->2, (1,1)->3, (1,2)->4, (2,2)->5
            constexpr std::array<std::pair<int, int>, 6> sym3_pairs = {
                {{0, 0}, {0, 1}, {0, 2}, {1, 1}, {1, 2}, {2, 2}}};
            auto sym3_idx = [](int a, int b) constexpr noexcept -> int {
                const int lo = (a < b) ? a : b;
                const int hi = (a < b) ? b : a;
                return (lo == 0) ? hi : ((lo == 1) ? (2 + hi) : 5);
            };

            auto pad_kfunc = [&](auto &&kf) -> PaddedLease {
                auto rg = pscratch.checkout();
                PW.pad_to_real(std::forward<decltype(kf)>(kf), *rg);
                return rg;
            };
            auto pad_grid = [&](Grid_FFT<real_t> &g) -> PaddedLease {
                g.FourierTransformForward();
                return pad_kfunc([&g](size_t i, size_t j, size_t k) -> ccomplex_t {
                    return g.kelem(i, j, k);
                });
            };
            auto pad_grad3 = [&](Grid_FFT<real_t> &g) -> std::array<PaddedLease, 3> {
                g.FourierTransformForward();
                std::array<PaddedLease, 3> out_g;
                for (int d = 0; d < 3; ++d)
                {
                    out_g[d] = pad_kfunc([&g, d](size_t i, size_t j, size_t k) -> ccomplex_t {
                        return g.gradient(d, {i, j, k}) * g.kelem(i, j, k);
                    });
                }
                return out_g;
            };
            auto pad_hess6 = [&](Grid_FFT<real_t> &g) -> std::array<PaddedLease, 6> {
                g.FourierTransformForward();
                std::array<PaddedLease, 6> out_h;
                for (int s = 0; s < 6; ++s)
                {
                    const int a = sym3_pairs[s].first;
                    const int b = sym3_pairs[s].second;
                    out_h[s] = pad_kfunc([&g, a, b](size_t i, size_t j, size_t k) -> ccomplex_t {
                        return g.gradient(a, {i, j, k}) * g.gradient(b, {i, j, k}) * g.kelem(i, j, k);
                    });
                }
                return out_h;
            };
            auto compute_mu2_from_hess = [&](const std::array<PaddedLease, 6> &H, Grid_FFT<real_t> &out_k) {
                auto r_acc = pscratch.checkout();
                const size_t nr = r_acc->ntot_;
                #pragma omp parallel for
                for (size_t idx = 0; idx < nr; ++idx)
                {
                    const real_t h00 = H[0]->relem(idx), h01 = H[1]->relem(idx), h02 = H[2]->relem(idx);
                    const real_t h11 = H[3]->relem(idx), h12 = H[4]->relem(idx), h22 = H[5]->relem(idx);
                    r_acc->relem(idx) = h00 * (h11 + h22) + h11 * h22 - h01 * h01 - h02 * h02 - h12 * h12;
                }
                out_k.FourierTransformForward(false);
                PW.real_to_unpad_k(*r_acc, op::assign_to(out_k));
            };
            // Exact Orszag-dealiased scale * mu_3(H) accumulated into r_acc (matching convolve3 pairings)
            auto accum_dealiased_mu3 = [&](const std::array<PaddedLease, 6> &H, real_t scale,
                                           PaddedRealBuffer<real_t> &r_acc, bool init_acc) {
                auto r_work = pscratch.checkout();
                const size_t nr = r_acc.ntot_;

                // (H00*H11 - H01^2) * H22
                #pragma omp parallel for
                for (size_t idx = 0; idx < nr; ++idx)
                    r_work->relem(idx) = H[0]->relem(idx) * H[3]->relem(idx) - H[1]->relem(idx) * H[1]->relem(idx);
                PW.dealias_padded_real(*r_work);
                if (init_acc)
                {
                    #pragma omp parallel for
                    for (size_t idx = 0; idx < nr; ++idx)
                        r_acc.relem(idx) = scale * r_work->relem(idx) * H[5]->relem(idx);
                }
                else
                {
                    #pragma omp parallel for
                    for (size_t idx = 0; idx < nr; ++idx)
                        r_acc.relem(idx) += scale * r_work->relem(idx) * H[5]->relem(idx);
                }

                // +2 * (H01*H02) * H12
                #pragma omp parallel for
                for (size_t idx = 0; idx < nr; ++idx)
                    r_work->relem(idx) = H[1]->relem(idx) * H[2]->relem(idx);
                PW.dealias_padded_real(*r_work);
                const real_t sc2 = real_t(2.0) * scale;
                #pragma omp parallel for
                for (size_t idx = 0; idx < nr; ++idx)
                    r_acc.relem(idx) += sc2 * r_work->relem(idx) * H[4]->relem(idx);

                // -(H12^2) * H00
                #pragma omp parallel for
                for (size_t idx = 0; idx < nr; ++idx)
                    r_work->relem(idx) = H[4]->relem(idx) * H[4]->relem(idx);
                PW.dealias_padded_real(*r_work);
                #pragma omp parallel for
                for (size_t idx = 0; idx < nr; ++idx)
                    r_acc.relem(idx) -= scale * r_work->relem(idx) * H[0]->relem(idx);

                // -(H02^2) * H11
                #pragma omp parallel for
                for (size_t idx = 0; idx < nr; ++idx)
                    r_work->relem(idx) = H[2]->relem(idx) * H[2]->relem(idx);
                PW.dealias_padded_real(*r_work);
                #pragma omp parallel for
                for (size_t idx = 0; idx < nr; ++idx)
                    r_acc.relem(idx) -= scale * r_work->relem(idx) * H[3]->relem(idx);
            };
            // C_sf,l = eps_{ljk} HB_{,jm} HA_{,km} from cached padded Hessians HA, HB
            auto compute_curl_hess_commutator = [&](const std::array<PaddedLease, 6> &HA,
                                                    const std::array<PaddedLease, 6> &HB,
                                                    std::array<GridLease, 3> &C_out) {
                auto r_acc = pscratch.checkout();
                const size_t nr = r_acc->ntot_;
                for (int idim = 0; idim < 3; ++idim)
                {
                    const int ip = (idim + 1) % 3, ipp = (idim + 2) % 3;
                    const int s_i_ip = sym3_idx(idim, ip);
                    const int s_i_ipp = sym3_idx(idim, ipp);
                    const int s_ip_ipp = sym3_idx(ip, ipp);
                    const int s_ip_ip = sym3_idx(ip, ip);
                    const int s_ipp_ipp = sym3_idx(ipp, ipp);
                    #pragma omp parallel for
                    for (size_t idx = 0; idx < nr; ++idx)
                    {
                        r_acc->relem(idx) =
                            HB[s_i_ip]->relem(idx) * HA[s_i_ipp]->relem(idx) -
                            HB[s_i_ipp]->relem(idx) * HA[s_i_ip]->relem(idx) +
                            HA[s_ip_ipp]->relem(idx) * (HB[s_ip_ip]->relem(idx) - HB[s_ipp_ipp]->relem(idx)) -
                            HB[s_ip_ipp]->relem(idx) * (HA[s_ip_ip]->relem(idx) - HA[s_ipp_ipp]->relem(idx));
                    }
                    C_out[idim]->FourierTransformForward(false);
                    PW.real_to_unpad_k(*r_acc, op::assign_to(*C_out[idim]));
                }
            };

            for (int idim = 0; idim < 3; ++idim)
            {
                ft_A2c[idim]->allocate();  ft_A2c[idim]->FourierTransformForward(false);  ft_A2c[idim]->zero();
                ft_A2b[idim]->allocate();  ft_A2b[idim]->FourierTransformForward(false);  ft_A2b[idim]->zero();
                ft_A2vc[idim]->allocate(); ft_A2vc[idim]->FourierTransformForward(false); ft_A2vc[idim]->zero();
                ft_A2vb[idim]->allocate(); ft_A2vb[idim]->FourierTransformForward(false); ft_A2vb[idim]->zero();
            }

            // Accumulators for Y^(2) / Y^(3) at a_start:
            //   [D_c, P_c, D_b, P_b, delta_T^(L)]
            std::array<std::unique_ptr<Grid_FFT<real_t>>, 5> Y_acc;
            for (int r = 0; r < 5; ++r)
                Y_acc[r] = make_kgrid();

            // 3LPT-only persistent 2nd-order state trackers & ETD3-a source history
            std::array<std::unique_ptr<Grid_FFT<real_t>>, 5> Y2_curr;
            std::array<std::unique_ptr<Grid_FFT<real_t>>, 3> A2_curr_c, Av2_curr_c, A2_curr_b, Av2_curr_b;
            std::array<std::unique_ptr<Grid_FFT<real_t>>, 9> S2_prev2, S2_prev1;
            std::unique_ptr<Grid_FFT<real_t>> dT2_start;
            if (run_3lpt)
            {
                for (int r = 0; r < 5; ++r)
                    Y2_curr[r] = make_kgrid();
                for (int idim = 0; idim < 3; ++idim)
                {
                    A2_curr_c[idim] = make_kgrid();
                    Av2_curr_c[idim] = make_kgrid();
                    A2_curr_b[idim] = make_kgrid();
                    Av2_curr_b[idim] = make_kgrid();
                }
                for (int s = 0; s < 9; ++s)
                {
                    S2_prev2[s] = make_kgrid();
                    S2_prev1[s] = make_kgrid();
                }
                if (keep_dmu_for_3lpt)
                    dT2_start = make_kgrid();
            }

            // 1. Pre-decoupling (a <= a_dec) homogeneous 2LPT (and 3LPT) growing-mode contribution propagated from a_dec to a_start
            {
                auto phic_dec = scratch.checkout_k();
                auto phib_dec = scratch.checkout_k();
                auto mu2_c_dec = scratch.checkout_k();
                auto mu2_b_dec = scratch.checkout_k();

                wnoise.FourierTransformForward();
                #pragma omp parallel for
                for (size_t i = 0; i < wnoise.size(0); ++i)
                {
                    for (size_t j = 0; j < wnoise.size(1); ++j)
                    {
                        for (size_t k = 0; k < wnoise.size(2); ++k)
                        {
                            const size_t idx = wnoise.get_idx(i, j, k);
                            const double kmod = wnoise.get_k<real_t>(i, j, k).norm();
                            const auto pd = ft.eval_phi1_dec_amp(kmod);
                            phic_dec->kelem(idx) = wnoise.kelem(idx) * real_t(pd.first);
                            phib_dec->kelem(idx) = wnoise.kelem(idx) * real_t(pd.second);
                        }
                    }
                }
                phic_dec->zero_DC_mode();
                phib_dec->zero_DC_mode();

                auto r_Hc_dec = pad_hess6(*phic_dec);
                phic_dec.release();
                compute_mu2_from_hess(r_Hc_dec, *mu2_c_dec);
                if (!run_3lpt)
                    for (auto &l : r_Hc_dec)
                        l.release();

                const bool need_b_dec = ft.dec_2lpt_baryon_growing();
                if (need_b_dec)
                {
                    auto r_Hb_dec = pad_hess6(*phib_dec);
                    phib_dec.release();
                    compute_mu2_from_hess(r_Hb_dec, *mu2_b_dec);
                    for (auto &l : r_Hb_dec)
                        l.release();
                }
                else
                {
                    phib_dec.release();
                    mu2_b_dec->zero();
                }

                const double adec = ft.a_dec();
                const double D_dec = the_cosmo_calc->get_growth_factor(adec);
                const double E_dec = the_cosmo_calc->get_2growth_factor(adec);
                const double aH_dec_calc = adec * the_cosmo_calc->H_of_a(adec);
                const double dE_dlna_dec = the_cosmo_calc->get_dotE(adec) / aH_dec_calc;
                const double fac_D2 = E_dec / (D_dec * D_dec);
                const double fac_P2 = dE_dlna_dec / (D_dec * D_dec);
                const double bgrow = need_b_dec ? 1.0 : 0.0;

                #pragma omp parallel for
                for (size_t i = 0; i < wnoise.size(0); ++i)
                {
                    for (size_t j = 0; j < wnoise.size(1); ++j)
                    {
                        for (size_t k = 0; k < wnoise.size(2); ++k)
                        {
                            const size_t idx = wnoise.get_idx(i, j, k);
                            const auto kvec = wnoise.get_k<real_t>(i, j, k);
                            const double kmod = kvec.norm();
                            if (kmod <= 0.0)
                                continue;
                            const double mu = ft.direction_cosine(kvec[0], kvec[1], kvec[2]);
                            const auto lk = ft.make_lookup(kmod, mu);
                            const auto G0 = ft.eval_greens_dec(lk);
                            const std::complex<double> mc = mu2_c_dec->kelem(idx);
                            const std::complex<double> mb = mu2_b_dec->kelem(idx);
                            // Baryons were tightly coupled to the photons before z_drag and carry no second-order
                            // growing mode there, so by default only CDM starts on it.
                            const std::array<std::complex<double>, 5> Y0 = {
                                fac_D2 * mc, fac_P2 * mc, bgrow * fac_D2 * mb, bgrow * fac_P2 * mb, {0.0, 0.0}};
                            for (int r = 0; r < 5; ++r)
                            {
                                std::complex<double> acc(0.0, 0.0);
                                for (int c = 0; c < 5; ++c)
                                    acc += G0[r][c] * Y0[c];
                                if (ft_accum_2)
                                    Y_acc[r]->kelem(idx) += ccomplex_t(acc);
                                if (run_3lpt)
                                {
                                    Y2_curr[r]->kelem(idx) = ccomplex_t(Y0[r]);
                                    if (r == 4 && dT2_start)
                                        dT2_start->kelem(idx) += ccomplex_t(acc);
                                }
                            }
                        }
                    }
                }

                // Pre-decoupling 3LPT growing-mode initial state at a_dec propagated homogeneously to a_start
                if (run_3lpt)
                {
                    auto compute_dec_3lpt_from_hess = [&](const std::array<PaddedLease, 6> &r_Hd,
                                                          Grid_FFT<real_t> &mu2_d,
                                                          Grid_FFT<real_t> &mu3_out,
                                                          Grid_FFT<real_t> &mu2x_out,
                                                          std::array<GridLease, 3> &C3_out) {
                        {
                            auto r_acc = pscratch.checkout();
                            accum_dealiased_mu3(r_Hd, real_t(1.0), *r_acc, true);
                            mu3_out.FourierTransformForward(false);
                            PW.real_to_unpad_k(*r_acc, op::assign_to(mu3_out));
                        }

                        auto chi_d = scratch.checkout_k();
                        chi_d->copy_from(mu2_d);
                        chi_d->apply_InverseLaplacian();
                        auto r_Hchi = pad_hess6(*chi_d);
                        chi_d.release();

                        {
                            auto r_acc = pscratch.checkout();
                            const size_t nr = r_acc->ntot_;
                            #pragma omp parallel for
                            for (size_t idx = 0; idx < nr; ++idx)
                            {
                                const real_t a00 = r_Hd[0]->relem(idx), a01 = r_Hd[1]->relem(idx), a02 = r_Hd[2]->relem(idx);
                                const real_t a11 = r_Hd[3]->relem(idx), a12 = r_Hd[4]->relem(idx), a22 = r_Hd[5]->relem(idx);
                                const real_t b00 = r_Hchi[0]->relem(idx), b01 = r_Hchi[1]->relem(idx), b02 = r_Hchi[2]->relem(idx);
                                const real_t b11 = r_Hchi[3]->relem(idx), b12 = r_Hchi[4]->relem(idx), b22 = r_Hchi[5]->relem(idx);
                                r_acc->relem(idx) =
                                    real_t(0.5) * (a00 * (b11 + b22) + a11 * (b22 + b00) + a22 * (b00 + b11)) -
                                    (a01 * b01 + a02 * b02 + a12 * b12);
                            }
                            mu2x_out.FourierTransformForward(false);
                            PW.real_to_unpad_k(*r_acc, op::assign_to(mu2x_out));
                        }

                        for (int idim = 0; idim < 3; ++idim)
                            C3_out[idim] = scratch.checkout_k();
                        compute_curl_hess_commutator(r_Hd, r_Hchi, C3_out);
                    };

                    auto mu3_c_dec = scratch.checkout_k();
                    auto mu2x_c_dec = scratch.checkout_k();
                    std::array<GridLease, 3> C3_c_dec;
                    compute_dec_3lpt_from_hess(r_Hc_dec, *mu2_c_dec, *mu3_c_dec, *mu2x_c_dec, C3_c_dec);
                    for (auto &l : r_Hc_dec)
                        l.release();
                    mu2_c_dec.release();

                    GridLease mu3_b_dec, mu2x_b_dec;
                    std::array<GridLease, 3> C3_b_dec;
                    if (need_b_dec)
                    {
                        auto phib_d2 = scratch.checkout_k();
                        wnoise.FourierTransformForward();
                        #pragma omp parallel for
                        for (size_t i = 0; i < wnoise.size(0); ++i)
                            for (size_t j = 0; j < wnoise.size(1); ++j)
                                for (size_t k = 0; k < wnoise.size(2); ++k)
                                {
                                    const size_t idx = wnoise.get_idx(i, j, k);
                                    const double kmod = wnoise.get_k<real_t>(i, j, k).norm();
                                    phib_d2->kelem(idx) = wnoise.kelem(idx) * real_t(ft.eval_phi1_dec_amp(kmod).second);
                                }
                        phib_d2->zero_DC_mode();
                        auto r_Hb_dec = pad_hess6(*phib_d2);
                        phib_d2.release();
                        mu3_b_dec = scratch.checkout_k(true);
                        mu2x_b_dec = scratch.checkout_k(true);
                        compute_dec_3lpt_from_hess(r_Hb_dec, *mu2_b_dec, *mu3_b_dec, *mu2x_b_dec, C3_b_dec);
                    }
                    mu2_b_dec.release();

                    const double D3_dec = D_dec * D_dec * D_dec;
                    const double fac_D3a = the_cosmo_calc->get_3growthA_factor(adec) / D3_dec;
                    const double fac_P3a = (the_cosmo_calc->get_dotFa(adec) / aH_dec_calc) / D3_dec;
                    const double fac_D3b = the_cosmo_calc->get_3growthB_factor(adec) / D3_dec;
                    const double fac_P3b = (the_cosmo_calc->get_dotFb(adec) / aH_dec_calc) / D3_dec;
                    const double fac_A3c = the_cosmo_calc->get_3growthC_factor(adec) / D3_dec;
                    const double fac_Av3c = (the_cosmo_calc->get_dotFc(adec) / aH_dec_calc) / D3_dec;
                    const double vfac_P_st_dec = ft.vfac_from_P_start();

                    #pragma omp parallel for
                    for (size_t i = 0; i < wnoise.size(0); ++i)
                    {
                        for (size_t j = 0; j < wnoise.size(1); ++j)
                        {
                            for (size_t k = 0; k < wnoise.size(2); ++k)
                            {
                                const size_t idx = wnoise.get_idx(i, j, k);
                                const auto kvec = wnoise.get_k<real_t>(i, j, k);
                                const double k2 = kvec.norm_squared();
                                if (k2 <= 0.0)
                                    continue;
                                const double kmod = std::sqrt(k2);
                                const double mu = ft.direction_cosine(kvec[0], kvec[1], kvec[2]);
                                const auto lk = ft.make_lookup(kmod, mu);
                                const auto G0 = ft.eval_greens_dec(lk);

                                const std::complex<double> m3c = mu3_c_dec->kelem(idx);
                                const std::complex<double> m2xc = mu2x_c_dec->kelem(idx);
                                const std::complex<double> m3b = mu3_b_dec ? std::complex<double>(mu3_b_dec->kelem(idx)) : std::complex<double>(0.0, 0.0);
                                const std::complex<double> m2xb = mu2x_b_dec ? std::complex<double>(mu2x_b_dec->kelem(idx)) : std::complex<double>(0.0, 0.0);

                                const std::array<std::complex<double>, 5> Y3_0 = {
                                    fac_D3a * m3c + fac_D3b * m2xc,
                                    fac_P3a * m3c + fac_P3b * m2xc,
                                    bgrow * (fac_D3a * m3b + fac_D3b * m2xb),
                                    bgrow * (fac_P3a * m3b + fac_P3b * m2xb),
                                    {0.0, 0.0}};
                                for (int r = 0; r < 5; ++r)
                                {
                                    std::complex<double> acc(0.0, 0.0);
                                    for (int c = 0; c < 5; ++c)
                                        acc += G0[r][c] * Y3_0[c];
                                    Y_acc[r]->kelem(idx) += ccomplex_t(acc);
                                }

                                const auto gtd_c = ft.eval_greens_trans_dec(lk, cosmo_species::dm);
                                const auto gtd_b = ft.eval_greens_trans_dec(lk, cosmo_species::baryon);
                                for (int idim = 0; idim < 3; ++idim)
                                {
                                    const std::complex<double> inv_c = -std::complex<double>(C3_c_dec[idim]->kelem(idx)) / k2;
                                    const std::complex<double> A0c = fac_A3c * inv_c;
                                    const std::complex<double> Av0c = fac_Av3c * inv_c;
                                    ft_A2c[idim]->kelem(idx) += ccomplex_t(gtd_c.G_AA * A0c + gtd_c.G_AB * Av0c);
                                    ft_A2vc[idim]->kelem(idx) += ccomplex_t(vfac_P_st_dec * gtd_c.G_BB * Av0c);
                                    if (C3_b_dec[idim])
                                    {
                                        const std::complex<double> inv_b = -std::complex<double>(C3_b_dec[idim]->kelem(idx)) / k2;
                                        const std::complex<double> A0b = bgrow * fac_A3c * inv_b;
                                        const std::complex<double> Av0b = bgrow * fac_Av3c * inv_b;
                                        ft_A2b[idim]->kelem(idx) += ccomplex_t(gtd_b.G_AA * A0b + gtd_b.G_AB * Av0b);
                                        ft_A2vb[idim]->kelem(idx) += ccomplex_t(vfac_P_st_dec * gtd_b.G_BB * Av0b);
                                    }
                                }
                            }
                        }
                    }
                }
            }

            // Time-independent mass-perturbation field (dbmass = fc * dbcmass derived on the fly) + pre-padded copy
            const bool has_mp_global = ft.has_mass_perturbations();
            const bool has_cs2_global = ft.has_2lpt_sound_speed();
            const bool has_pr_global = has_cs2_global && ft.has_perturbed_recomb();

            Grid_FFT<real_t> q_dbcmass({ngrid, ngrid, ngrid}, {boxlen, boxlen, boxlen}, false);
            PaddedLease r_dbcmass;
            if (has_mp_global)
            {
                q_dbcmass.allocate();
                q_dbcmass.FourierTransformForward(false);
                wnoise.FourierTransformForward();
                #pragma omp parallel for
                for (size_t i = 0; i < wnoise.size(0); ++i)
                {
                    for (size_t j = 0; j < wnoise.size(1); ++j)
                    {
                        for (size_t k = 0; k < wnoise.size(2); ++k)
                        {
                            const size_t idx = wnoise.get_idx(i, j, k);
                            const double kmod = wnoise.get_k<real_t>(i, j, k).norm();
                            q_dbcmass.kelem(idx) = wnoise.kelem(idx) * real_t(ft.eval_delta_bc_mass_amp(kmod));
                        }
                    }
                }
                q_dbcmass.zero_DC_mode();
                r_dbcmass = pad_grid(q_dbcmass);
            }

            // Minimal per-epoch 1LPT k-space grids (E1):
            //   q_phib = q_phim + fc * q_phibc, q_dcs2 = q_dT + q_dmu, q_xeeff = c_xe_mu * q_dmu,
            //   q_dbmass = fc * q_dbcmass are all exact constant-coefficient combinations and derived on the fly.
            Grid_FFT<real_t> q_phim({ngrid, ngrid, ngrid}, {boxlen, boxlen, boxlen});
            Grid_FFT<real_t> q_phibc({ngrid, ngrid, ngrid}, {boxlen, boxlen, boxlen});
            Grid_FFT<real_t> q_pivb({ngrid, ngrid, ngrid}, {boxlen, boxlen, boxlen}, has_cs2_global);
            Grid_FFT<real_t> q_db({ngrid, ngrid, ngrid}, {boxlen, boxlen, boxlen}, has_cs2_global);
            Grid_FFT<real_t> q_Ddb({ngrid, ngrid, ngrid}, {boxlen, boxlen, boxlen}, has_cs2_global);
            Grid_FFT<real_t> q_dT({ngrid, ngrid, ngrid}, {boxlen, boxlen, boxlen}, has_cs2_global);
            Grid_FFT<real_t> q_dg({ngrid, ngrid, ngrid}, {boxlen, boxlen, boxlen}, has_cs2_global);
            Grid_FFT<real_t> q_dmu({ngrid, ngrid, ngrid}, {boxlen, boxlen, boxlen}, has_pr_global);

            auto phib_kelem = [&](size_t i, size_t j, size_t k) -> ccomplex_t {
                return q_phim.kelem(i, j, k) + fc * q_phibc.kelem(i, j, k);
            };
            auto dcs2_kelem = [&](size_t i, size_t j, size_t k) -> ccomplex_t {
                return has_pr_global ? (q_dT.kelem(i, j, k) + q_dmu.kelem(i, j, k)) : q_dT.kelem(i, j, k);
            };
            auto pad_phib_hess6 = [&]() -> std::array<PaddedLease, 6> {
                q_phim.FourierTransformForward();
                q_phibc.FourierTransformForward();
                std::array<PaddedLease, 6> out_h;
                for (int s = 0; s < 6; ++s)
                {
                    const int a = sym3_pairs[s].first;
                    const int b = sym3_pairs[s].second;
                    out_h[s] = pad_kfunc([&, a, b](size_t i, size_t j, size_t k) -> ccomplex_t {
                        return q_phim.gradient(a, {i, j, k}) * q_phim.gradient(b, {i, j, k}) * phib_kelem(i, j, k);
                    });
                }
                return out_h;
            };
            auto pad_phib_lap = [&]() -> PaddedLease {
                q_phim.FourierTransformForward();
                q_phibc.FourierTransformForward();
                // sum of gradient^2 rather than laplacian(): equals the trace of pad_phib_hess6 also on the Nyquist planes,
                // where gradient() is zero but laplacian() is not (the Cayley-Hamilton terms in the 3LPT pressure need this)
                return pad_kfunc([&](size_t i, size_t j, size_t k) -> ccomplex_t {
                    const ccomplex_t gx = q_phim.gradient(0, {i, j, k});
                    const ccomplex_t gy = q_phim.gradient(1, {i, j, k});
                    const ccomplex_t gz = q_phim.gradient(2, {i, j, k});
                    return (gx * gx + gy * gy + gz * gz) * phib_kelem(i, j, k);
                });
            };

            struct Epoch2LPTSources
            {
                GridLease s2_mu2m;
                GridLease s2_bc2;
                GridLease s2_massbc;
                std::array<GridLease, 3> s2_vrel;
                std::array<GridLease, 3> s2_press;
                GridLease s2_temp;
                // Shared intermediates & padded 1LPT tensors cached only when save_3lpt is true:
                std::array<PaddedLease, 6> r_Hm;
                std::array<PaddedLease, 3> r_grad_bc;
                GridLease s3_grav_base;
                std::array<GridLease, 3> s3_Vbc2;
                std::array<GridLease, 3> q_Mbc;
                std::array<GridLease, 3> q_Wpress;
                GridLease q_trH2_b;
                GridLease q_Hpi_b;
                GridLease q_dTdmu;
            };

            // Helper: evaluate 1LPT fields and assemble all 2LPT sources at epoch (is_dec ? x_dec : x_q[iq])
            // using cached 3/2-padded real-space tensors and fused real-space contractions (E1).
            auto assemble_2lpt_sources = [&](bool is_dec, int iq) -> Epoch2LPTSources {
                const auto &ec = is_dec ? ft.dec_epoch() : ft.quad_epoch(iq);
                const bool save_3lpt = run_3lpt && !is_dec;
                const real_t c_xe_from_mu =
                    (has_pr_global && ec.xe_mu_weight > 0.0) ? real_t((1.0 - ec.xe_mu_weight) / ec.xe_mu_weight) : real_t(0.0);

                Epoch2LPTSources out;
                out.s2_mu2m = scratch.checkout_k();
                out.s2_bc2 = scratch.checkout_k(true);
                out.s2_massbc = scratch.checkout_k(true);
                out.s2_vrel = scratch.checkout_vec3_k(true);
                out.s2_press = scratch.checkout_vec3_k(true);
                out.s2_temp = scratch.checkout_k(true);

                wnoise.FourierTransformForward();
                q_phim.FourierTransformForward(false);
                q_phibc.FourierTransformForward(false);
                if (has_cs2_global)
                {
                    q_pivb.FourierTransformForward(false);
                    q_db.FourierTransformForward(false);
                    q_Ddb.FourierTransformForward(false);
                    q_dT.FourierTransformForward(false);
                    q_dg.FourierTransformForward(false);
                    if (has_pr_global)
                        q_dmu.FourierTransformForward(false);
                }

                #pragma omp parallel for
                for (size_t i = 0; i < wnoise.size(0); ++i)
                {
                    for (size_t j = 0; j < wnoise.size(1); ++j)
                    {
                        for (size_t k = 0; k < wnoise.size(2); ++k)
                        {
                            const size_t idx = wnoise.get_idx(i, j, k);
                            const auto kvec = wnoise.get_k<real_t>(i, j, k);
                            const double kmod = kvec.norm();
                            const ccomplex_t wn = wnoise.kelem(idx);
                            if (kmod <= 0.0)
                            {
                                q_phim.kelem(idx) = 0.0;
                                q_phibc.kelem(idx) = 0.0;
                                if (has_cs2_global)
                                {
                                    q_pivb.kelem(idx) = 0.0;
                                    q_db.kelem(idx) = 0.0;
                                    q_Ddb.kelem(idx) = 0.0;
                                    q_dT.kelem(idx) = 0.0;
                                    q_dg.kelem(idx) = 0.0;
                                    if (has_pr_global)
                                        q_dmu.kelem(idx) = 0.0;
                                }
                                continue;
                            }
                            const double mu = is_dec ? 0.0 : ft.direction_cosine(kvec[0], kvec[1], kvec[2]);
                            const auto lk = ft.make_lookup(kmod, mu);
                            const auto mq = is_dec ? ft.eval_1lpt_dec(lk) : ft.eval_1lpt_quad(iq, lk);
                            const ccomplex_t pc = wn * ccomplex_t(mq.phi_c);
                            const ccomplex_t pb = wn * ccomplex_t(mq.phi_b);
                            q_phim.kelem(idx) = fc * pc + fb * pb;
                            q_phibc.kelem(idx) = pb - pc;
                            if (has_cs2_global)
                            {
                                q_pivb.kelem(idx) = wn * ccomplex_t(mq.pi_vb);
                                q_db.kelem(idx) = wn * ccomplex_t(mq.delta_b);
                                q_Ddb.kelem(idx) = wn * ccomplex_t(mq.Dtau_db_over_H);
                                q_dT.kelem(idx) = wn * ccomplex_t(mq.delta_T);
                                q_dg.kelem(idx) = wn * ccomplex_t(mq.delta_g);
                                if (has_pr_global)
                                    q_dmu.kelem(idx) = wn * ccomplex_t(mq.delta_mu_inv);
                            }
                        }
                    }
                }

                // Pad grad(q_phibc) first and run (d) + (c) before padding Hess(q_phim), keeping peak padded memory minimal.
                auto r_grad_bc = pad_grad3(q_phibc);

                // (d) Mass-perturbation x relative-displacement term d_i (delta_bc^mass * phi_bc,i)
                if (has_mp_global)
                {
                    auto r_prod = pscratch.checkout();
                    const size_t nr = r_prod->ntot_;
                    for (int idim = 0; idim < 3; ++idim)
                    {
                        auto M_bc_i = scratch.checkout_k();
                        #pragma omp parallel for
                        for (size_t idx = 0; idx < nr; ++idx)
                            r_prod->relem(idx) = r_dbcmass->relem(idx) * r_grad_bc[idim]->relem(idx);
                        PW.real_to_unpad_k(*r_prod, op::assign_to(*M_bc_i));
                        #pragma omp parallel for
                        for (size_t i = 0; i < out.s2_massbc->size(0); ++i)
                            for (size_t j = 0; j < out.s2_massbc->size(1); ++j)
                                for (size_t k = 0; k < out.s2_massbc->size(2); ++k)
                                {
                                    const size_t idx = out.s2_massbc->get_idx(i, j, k);
                                    out.s2_massbc->kelem(idx) += out.s2_massbc->gradient(idim, {i, j, k}) * M_bc_i->kelem(idx);
                                }
                        if (save_3lpt)
                            out.q_Mbc[idim] = std::move(M_bc_i);
                    }
                }

                // (c) Quadratic relative-displacement divergence d_i d_j (phi_bc,i * phi_bc,j)
                //     When save_3lpt, cache dealiased r_Bab[6] and contract all 10 symmetric cubic monomials for
                //     out.s3_grav_base and out.s3_Vbc2[0..2] in real space (~25 FFTs vs 126).
                if (!save_3lpt)
                {
                    auto r_Bab = pscratch.checkout();
                    auto B_ab = scratch.checkout_k();
                    const size_t nr = r_Bab->ntot_;
                    for (int s = 0; s < 6; ++s)
                    {
                        const int a_dim = sym3_pairs[s].first;
                        const int b_dim = sym3_pairs[s].second;
                        const real_t sym_fac = (a_dim == b_dim) ? real_t(1.0) : real_t(2.0);
                        #pragma omp parallel for
                        for (size_t idx = 0; idx < nr; ++idx)
                            r_Bab->relem(idx) = r_grad_bc[a_dim]->relem(idx) * r_grad_bc[b_dim]->relem(idx);
                        B_ab->FourierTransformForward(false);
                        PW.real_to_unpad_k(*r_Bab, op::assign_to(*B_ab));
                        #pragma omp parallel for
                        for (size_t i = 0; i < out.s2_bc2->size(0); ++i)
                            for (size_t j = 0; j < out.s2_bc2->size(1); ++j)
                                for (size_t k = 0; k < out.s2_bc2->size(2); ++k)
                                {
                                    const size_t idx = out.s2_bc2->get_idx(i, j, k);
                                    const auto ijk = std::array<size_t, 3>{i, j, k};
                                    out.s2_bc2->kelem(idx) += sym_fac * out.s2_bc2->gradient(a_dim, ijk) *
                                                              out.s2_bc2->gradient(b_dim, ijk) * B_ab->kelem(idx);
                                }
                    }
                }
                else
                {
                    out.s3_grav_base = scratch.checkout_k(true);
                    out.s3_Vbc2 = scratch.checkout_vec3_k(true);

                    std::array<PaddedLease, 6> r_Bab;
                    auto B_ab = scratch.checkout_k();
                    for (int s = 0; s < 6; ++s)
                    {
                        const int a_dim = sym3_pairs[s].first;
                        const int b_dim = sym3_pairs[s].second;
                        const real_t sym_fac = (a_dim == b_dim) ? real_t(1.0) : real_t(2.0);
                        r_Bab[s] = pscratch.checkout();
                        const size_t nr = r_Bab[s]->ntot_;
                        #pragma omp parallel for
                        for (size_t idx = 0; idx < nr; ++idx)
                            r_Bab[s]->relem(idx) = r_grad_bc[a_dim]->relem(idx) * r_grad_bc[b_dim]->relem(idx);

                        B_ab->FourierTransformForward(false);
                        #if defined(USE_CONVOLVER_ORSZAG)
                        PW.unpad_and_repad_real(*r_Bab[s], op::assign_to(*B_ab));
                        #else
                        PW.real_to_unpad_k(*r_Bab[s], op::assign_to(*B_ab));
                        PW.pad_to_real([&](size_t i, size_t j, size_t k) -> ccomplex_t { return B_ab->kelem(i, j, k); }, *r_Bab[s]);
                        #endif

                        #pragma omp parallel for
                        for (size_t i = 0; i < out.s2_bc2->size(0); ++i)
                            for (size_t j = 0; j < out.s2_bc2->size(1); ++j)
                                for (size_t k = 0; k < out.s2_bc2->size(2); ++k)
                                {
                                    const size_t idx = out.s2_bc2->get_idx(i, j, k);
                                    const auto ijk = std::array<size_t, 3>{i, j, k};
                                    out.s2_bc2->kelem(idx) += sym_fac * out.s2_bc2->gradient(a_dim, ijk) *
                                                              out.s2_bc2->gradient(b_dim, ijk) * B_ab->kelem(idx);
                                }
                    }

                    // 10 symmetric cubic monomials d_d0 d_d1 d_d2 (B_{ab} * phi_mix3,i) for s3_grav_base
                    {
                        const real_t c_mix3 = (fc - fb) / real_t(3.0);
                        std::array<PaddedLease, 3> r_grad_mix3;
                        for (int d = 0; d < 3; ++d)
                        {
                            r_grad_mix3[d] = pad_kfunc([&, d, c_mix3](size_t i, size_t j, size_t k) -> ccomplex_t {
                                return q_phim.gradient(d, {i, j, k}) * (q_phim.kelem(i, j, k) + c_mix3 * q_phibc.kelem(i, j, k));
                            });
                        }
                        auto r_work = pscratch.checkout();
                        const size_t nr = r_work->ntot_;
                        const real_t half_fbfc = real_t(0.5) * fb * fc;
                        for (int d0 = 0; d0 < 3; ++d0)
                        {
                            for (int d1 = d0; d1 < 3; ++d1)
                            {
                                for (int d2 = d1; d2 < 3; ++d2)
                                {
                                    if (d0 == d2)
                                    {
                                        const int s00 = sym3_idx(d0, d0);
                                        #pragma omp parallel for
                                        for (size_t idx = 0; idx < nr; ++idx)
                                            r_work->relem(idx) = r_Bab[s00]->relem(idx) * r_grad_mix3[d0]->relem(idx);
                                    }
                                    else if (d0 == d1)
                                    {
                                        const int s00 = sym3_idx(d0, d0), s02 = sym3_idx(d0, d2);
                                        #pragma omp parallel for
                                        for (size_t idx = 0; idx < nr; ++idx)
                                            r_work->relem(idx) = r_Bab[s00]->relem(idx) * r_grad_mix3[d2]->relem(idx) +
                                                                 real_t(2.0) * r_Bab[s02]->relem(idx) * r_grad_mix3[d0]->relem(idx);
                                    }
                                    else if (d1 == d2)
                                    {
                                        const int s22 = sym3_idx(d2, d2), s02 = sym3_idx(d0, d2);
                                        #pragma omp parallel for
                                        for (size_t idx = 0; idx < nr; ++idx)
                                            r_work->relem(idx) = r_Bab[s22]->relem(idx) * r_grad_mix3[d0]->relem(idx) +
                                                                 real_t(2.0) * r_Bab[s02]->relem(idx) * r_grad_mix3[d2]->relem(idx);
                                    }
                                    else
                                    {
                                        const int s12 = sym3_idx(d1, d2), s02 = sym3_idx(d0, d2), s01 = sym3_idx(d0, d1);
                                        #pragma omp parallel for
                                        for (size_t idx = 0; idx < nr; ++idx)
                                            r_work->relem(idx) = real_t(2.0) * (r_Bab[s12]->relem(idx) * r_grad_mix3[d0]->relem(idx) +
                                                                                r_Bab[s02]->relem(idx) * r_grad_mix3[d1]->relem(idx) +
                                                                                r_Bab[s01]->relem(idx) * r_grad_mix3[d2]->relem(idx));
                                    }
                                    B_ab->FourierTransformForward(false);
                                    PW.real_to_unpad_k(*r_work, op::assign_to(*B_ab));
                                    #pragma omp parallel for
                                    for (size_t i = 0; i < out.s3_grav_base->size(0); ++i)
                                        for (size_t j = 0; j < out.s3_grav_base->size(1); ++j)
                                            for (size_t k = 0; k < out.s3_grav_base->size(2); ++k)
                                            {
                                                const size_t idx = out.s3_grav_base->get_idx(i, j, k);
                                                const auto ijk = std::array<size_t, 3>{i, j, k};
                                                out.s3_grav_base->kelem(idx) += half_fbfc *
                                                    out.s3_grav_base->gradient(d0, ijk) *
                                                    out.s3_grav_base->gradient(d1, ijk) *
                                                    out.s3_grav_base->gradient(d2, ijk) * B_ab->kelem(idx);
                                            }
                                }
                            }
                        }
                    }

                    // 10 symmetric third derivatives phi_m,d0 d1 d2 contracted with 0.5*B_{ab} into s3_Vbc2[0..2]
                    {
                        std::array<PaddedLease, 3> r_Vbc2 = {pscratch.checkout(), pscratch.checkout(), pscratch.checkout()};
                        for (int idim = 0; idim < 3; ++idim)
                            r_Vbc2[idim]->zero();
                        auto r_T = pscratch.checkout();
                        const size_t nr = r_T->ntot_;
                        for (int d0 = 0; d0 < 3; ++d0)
                        {
                            for (int d1 = d0; d1 < 3; ++d1)
                            {
                                for (int d2 = d1; d2 < 3; ++d2)
                                {
                                    PW.pad_to_real([&, d0, d1, d2](size_t i, size_t j, size_t k) -> ccomplex_t {
                                        const auto ijk = std::array<size_t, 3>{i, j, k};
                                        return q_phim.gradient(d0, ijk) * q_phim.gradient(d1, ijk) *
                                               q_phim.gradient(d2, ijk) * q_phim.kelem(i, j, k);
                                    }, *r_T);
                                    if (d0 == d2)
                                    {
                                        const int s00 = sym3_idx(d0, d0);
                                        #pragma omp parallel for
                                        for (size_t idx = 0; idx < nr; ++idx)
                                            r_Vbc2[d0]->relem(idx) += real_t(0.5) * r_Bab[s00]->relem(idx) * r_T->relem(idx);
                                    }
                                    else if (d0 == d1)
                                    {
                                        const int s00 = sym3_idx(d0, d0), s02 = sym3_idx(d0, d2);
                                        #pragma omp parallel for
                                        for (size_t idx = 0; idx < nr; ++idx)
                                        {
                                            const real_t tv = r_T->relem(idx);
                                            r_Vbc2[d2]->relem(idx) += real_t(0.5) * r_Bab[s00]->relem(idx) * tv;
                                            r_Vbc2[d0]->relem(idx) += r_Bab[s02]->relem(idx) * tv;
                                        }
                                    }
                                    else if (d1 == d2)
                                    {
                                        const int s22 = sym3_idx(d2, d2), s02 = sym3_idx(d0, d2);
                                        #pragma omp parallel for
                                        for (size_t idx = 0; idx < nr; ++idx)
                                        {
                                            const real_t tv = r_T->relem(idx);
                                            r_Vbc2[d0]->relem(idx) += real_t(0.5) * r_Bab[s22]->relem(idx) * tv;
                                            r_Vbc2[d2]->relem(idx) += r_Bab[s02]->relem(idx) * tv;
                                        }
                                    }
                                    else
                                    {
                                        const int s12 = sym3_idx(d1, d2), s02 = sym3_idx(d0, d2), s01 = sym3_idx(d0, d1);
                                        #pragma omp parallel for
                                        for (size_t idx = 0; idx < nr; ++idx)
                                        {
                                            const real_t tv = r_T->relem(idx);
                                            r_Vbc2[d0]->relem(idx) += r_Bab[s12]->relem(idx) * tv;
                                            r_Vbc2[d1]->relem(idx) += r_Bab[s02]->relem(idx) * tv;
                                            r_Vbc2[d2]->relem(idx) += r_Bab[s01]->relem(idx) * tv;
                                        }
                                    }
                                }
                            }
                        }
                        r_T.release();
                        for (int idim = 0; idim < 3; ++idim)
                            PW.real_to_unpad_k(*r_Vbc2[idim], op::assign_to(*out.s3_Vbc2[idim]));
                    }
                }

                // Pad Hess(q_phim) once for (a), (b), and (when save_3lpt) 3LPT gravity
                auto r_Hm = pad_hess6(q_phim);

                // (a) Single-fluid total-matter 2LPT kernel mu_2(phi_m^(1))
                compute_mu2_from_hess(r_Hm, *out.s2_mu2m);

                // (b) Relative-displacement x tidal acceleration V_rel,i = phi_bc,j * phi_m,ji
                {
                    auto r_acc = pscratch.checkout();
                    const size_t nr = r_acc->ntot_;
                    for (int idim = 0; idim < 3; ++idim)
                    {
                        const int s0 = sym3_idx(0, idim), s1 = sym3_idx(1, idim), s2 = sym3_idx(2, idim);
                        #pragma omp parallel for
                        for (size_t idx = 0; idx < nr; ++idx)
                        {
                            r_acc->relem(idx) =
                                r_grad_bc[0]->relem(idx) * r_Hm[s0]->relem(idx) +
                                r_grad_bc[1]->relem(idx) * r_Hm[s1]->relem(idx) +
                                r_grad_bc[2]->relem(idx) * r_Hm[s2]->relem(idx);
                        }
                        PW.real_to_unpad_k(*r_acc, op::assign_to(*out.s2_vrel[idim]));
                    }
                }

                for (auto &l : r_Hm)
                    l.release();
                for (auto &l : r_grad_bc)
                    l.release();

                // (e) Nonlinear pressure & spatially varying sound-speed vector acceleration + 2nd-order temperature source
                if (has_cs2_global)
                {
                    auto r_Hb = pad_phib_hess6();
                    auto r_lap_phib = pad_phib_lap();
                    auto r_dT = pad_grid(q_dT);
                    PaddedLease r_dmu;
                    if (has_pr_global)
                        r_dmu = pad_grid(q_dmu);

                    // Potential part of Q_press^(2):
                    //   0.5*(lap phi_b)^2 + 0.5*(phi_b,kl)^2 - delta_b^mass*(lap phi_b) + delta_T * delta_mu_inv
                    auto pot_press2 = scratch.checkout_k();
                    {
                        auto r_pot = pscratch.checkout();
                        const size_t nr = r_pot->ntot_;
                        if (save_3lpt)
                        {
                            out.q_trH2_b = scratch.checkout_k();
                            #pragma omp parallel for
                            for (size_t idx = 0; idx < nr; ++idx)
                            {
                                const real_t h00 = r_Hb[0]->relem(idx), h01 = r_Hb[1]->relem(idx), h02 = r_Hb[2]->relem(idx);
                                const real_t h11 = r_Hb[3]->relem(idx), h12 = r_Hb[4]->relem(idx), h22 = r_Hb[5]->relem(idx);
                                r_pot->relem(idx) = real_t(0.5) * (h00 * h00 + h11 * h11 + h22 * h22) +
                                                    (h01 * h01 + h02 * h02 + h12 * h12);
                            }
                            PW.real_to_unpad_k(*r_pot, op::assign_to(*out.q_trH2_b));

                            if (has_pr_global)
                            {
                                out.q_dTdmu = scratch.checkout_k();
                                #pragma omp parallel for
                                for (size_t idx = 0; idx < nr; ++idx)
                                    r_pot->relem(idx) = r_dT->relem(idx) * r_dmu->relem(idx);
                                PW.real_to_unpad_k(*r_pot, op::assign_to(*out.q_dTdmu));
                            }
                        }

                        #pragma omp parallel for
                        for (size_t idx = 0; idx < nr; ++idx)
                        {
                            const real_t lp = r_lap_phib->relem(idx);
                            const real_t h00 = r_Hb[0]->relem(idx), h01 = r_Hb[1]->relem(idx), h02 = r_Hb[2]->relem(idx);
                            const real_t h11 = r_Hb[3]->relem(idx), h12 = r_Hb[4]->relem(idx), h22 = r_Hb[5]->relem(idx);
                            real_t val = real_t(0.5) * lp * lp +
                                         real_t(0.5) * (h00 * h00 + h11 * h11 + h22 * h22) +
                                         (h01 * h01 + h02 * h02 + h12 * h12);
                            if (has_mp_global)
                                val -= (fc * r_dbcmass->relem(idx)) * lp;
                            if (has_pr_global)
                                val += r_dT->relem(idx) * r_dmu->relem(idx);
                            r_pot->relem(idx) = val;
                        }
                        PW.real_to_unpad_k(*r_pot, op::assign_to(*pot_press2));
                    }
                    r_lap_phib.release();

                    // Vector part of Q_press^(2)
                    {
                        auto r_db = pad_grid(q_db);
                        auto r_grad_db = pad_grad3(q_db);
                        std::array<PaddedLease, 3> r_grad_U1;
                        for (int d = 0; d < 3; ++d)
                        {
                            r_grad_U1[d] = pad_kfunc([&, d](size_t i, size_t j, size_t k) -> ccomplex_t {
                                return q_db.gradient(d, {i, j, k}) * (q_db.kelem(i, j, k) + dcs2_kelem(i, j, k));
                            });
                        }

                        auto r_work = pscratch.checkout();
                        const size_t nr = r_work->ntot_;
                        const real_t pfac = -real_t(ec.press_fac_hMpc2);
                        for (int idim = 0; idim < 3; ++idim)
                        {
                            const int s0 = sym3_idx(0, idim), s1 = sym3_idx(1, idim), s2 = sym3_idx(2, idim);
                            if (save_3lpt)
                            {
                                out.q_Wpress[idim] = scratch.checkout_k();
                                #pragma omp parallel for
                                for (size_t idx = 0; idx < nr; ++idx)
                                {
                                    r_work->relem(idx) =
                                        r_grad_U1[0]->relem(idx) * r_Hb[s0]->relem(idx) +
                                        r_grad_U1[1]->relem(idx) * r_Hb[s1]->relem(idx) +
                                        r_grad_U1[2]->relem(idx) * r_Hb[s2]->relem(idx);
                                }
                                PW.real_to_unpad_k(*r_work, op::assign_to(*out.q_Wpress[idim]));

                                #pragma omp parallel for
                                for (size_t idx = 0; idx < nr; ++idx)
                                {
                                    const real_t dcs2_v = r_dT->relem(idx) + (has_pr_global ? r_dmu->relem(idx) : real_t(0.0));
                                    r_work->relem(idx) = (dcs2_v - r_db->relem(idx)) * r_grad_db[idim]->relem(idx);
                                }
                                PW.real_to_unpad_k(*r_work, op::assign_to(*out.s2_press[idim]));

                                #pragma omp parallel for
                                for (size_t i = 0; i < out.s2_press[idim]->size(0); ++i)
                                    for (size_t j = 0; j < out.s2_press[idim]->size(1); ++j)
                                        for (size_t k = 0; k < out.s2_press[idim]->size(2); ++k)
                                        {
                                            const size_t idx = out.s2_press[idim]->get_idx(i, j, k);
                                            const auto gi = out.s2_press[idim]->gradient(idim, {i, j, k});
                                            out.s2_press[idim]->kelem(idx) = pfac * (out.s2_press[idim]->kelem(idx) -
                                                                                     out.q_Wpress[idim]->kelem(idx) +
                                                                                     gi * pot_press2->kelem(idx));
                                        }
                            }
                            else
                            {
                                #pragma omp parallel for
                                for (size_t idx = 0; idx < nr; ++idx)
                                {
                                    const real_t dcs2_v = r_dT->relem(idx) + (has_pr_global ? r_dmu->relem(idx) : real_t(0.0));
                                    const real_t w_v =
                                        r_grad_U1[0]->relem(idx) * r_Hb[s0]->relem(idx) +
                                        r_grad_U1[1]->relem(idx) * r_Hb[s1]->relem(idx) +
                                        r_grad_U1[2]->relem(idx) * r_Hb[s2]->relem(idx);
                                    r_work->relem(idx) = (dcs2_v - r_db->relem(idx)) * r_grad_db[idim]->relem(idx) - w_v;
                                }
                                PW.real_to_unpad_k(*r_work, op::assign_to(*out.s2_press[idim]));

                                #pragma omp parallel for
                                for (size_t i = 0; i < out.s2_press[idim]->size(0); ++i)
                                    for (size_t j = 0; j < out.s2_press[idim]->size(1); ++j)
                                        for (size_t k = 0; k < out.s2_press[idim]->size(2); ++k)
                                        {
                                            const size_t idx = out.s2_press[idim]->get_idx(i, j, k);
                                            const auto gi = out.s2_press[idim]->gradient(idim, {i, j, k});
                                            out.s2_press[idim]->kelem(idx) = pfac * (out.s2_press[idim]->kelem(idx) +
                                                                                     gi * pot_press2->kelem(idx));
                                        }
                            }
                        }
                    }
                    pot_press2.release();

                    // 2nd-order temperature source S_T^(2)/calH (accumulating H_b : H_pivb one component at a time to cap memory)
                    {
                        auto r_hpi = pscratch.checkout();
                        auto r_work = pscratch.checkout();
                        const size_t nr = r_hpi->ntot_;
                        r_hpi->zero();
                        q_pivb.FourierTransformForward();
                        for (int s = 0; s < 6; ++s)
                        {
                            const int a_dim = sym3_pairs[s].first;
                            const int b_dim = sym3_pairs[s].second;
                            const real_t w_plain = (a_dim == b_dim) ? real_t(1.0) : real_t(2.0);
                            PW.pad_to_real([&, a_dim, b_dim](size_t i, size_t j, size_t k) -> ccomplex_t {
                                return q_pivb.gradient(a_dim, {i, j, k}) * q_pivb.gradient(b_dim, {i, j, k}) * q_pivb.kelem(i, j, k);
                            }, *r_work);
                            #pragma omp parallel for
                            for (size_t idx = 0; idx < nr; ++idx)
                                r_hpi->relem(idx) += w_plain * r_Hb[s]->relem(idx) * r_work->relem(idx);
                        }
                        for (auto &l : r_Hb)
                            l.release();

                        if (save_3lpt)
                        {
                            out.q_Hpi_b = scratch.checkout_k();
                            #pragma omp parallel for
                            for (size_t idx = 0; idx < nr; ++idx)
                                r_work->relem(idx) = r_hpi->relem(idx);
                            PW.real_to_unpad_k(*r_work, op::assign_to(*out.q_Hpi_b));
                        }

                        auto r_Ddb = pad_grid(q_Ddb);
                        auto r_dg = pad_grid(q_dg);
                        const real_t gm1_r = real_t(ft.gamma_minus_one());
                        const real_t gC_H_r = real_t(ec.gC_over_H);
                        const real_t gC_Hm1_r = real_t(ec.gC_over_H * (ec.Tg_over_Tb - 1.0));
                        const real_t RTg = real_t(ec.Tg_over_Tb);

                        #pragma omp parallel for
                        for (size_t idx = 0; idx < nr; ++idx)
                        {
                            const real_t dt = r_dT->relem(idx);
                            const real_t dg = r_dg->relem(idx);
                            const real_t xee = has_pr_global ? (c_xe_from_mu * r_dmu->relem(idx)) : real_t(0.0);
                            const real_t dGamma1 = dg + xee;
                            // Compton: Gamma ~ (1+dg)(1+xee), T_gamma ~ (1+dg)^(1/4); the exact quadratic terms are
                            // dGamma1 (R dg/4 - dT) + (R-1) dg xee - (3R/32) dg^2
                            r_hpi->relem(idx) = gm1_r * (r_hpi->relem(idx) + dt * r_Ddb->relem(idx)) +
                                                gC_H_r * dGamma1 * (real_t(0.25) * RTg * dg - dt) +
                                                gC_Hm1_r * dg * xee -
                                                gC_H_r * RTg * real_t(3.0 / 32.0) * dg * dg;
                        }
                        PW.real_to_unpad_k(*r_hpi, op::assign_to(*out.s2_temp));
                    }
                }

                // Ensure all source grids are in Fourier space
                out.s2_mu2m->FourierTransformForward();
                out.s2_bc2->FourierTransformForward();
                out.s2_massbc->FourierTransformForward();
                out.s2_temp->FourierTransformForward();
                for (int idim = 0; idim < 3; ++idim)
                {
                    out.s2_vrel[idim]->FourierTransformForward();
                    out.s2_press[idim]->FourierTransformForward();
                }
                return out;
            };

            // For 3LPT: evaluate 2LPT sources at the anchor epoch a_dec to seed the ETD3-a step history S2_prev1
            if (run_3lpt)
            {
                auto dec_src = assemble_2lpt_sources(true, -1);
                const double om_dec = ft.dec_epoch().om_fac;
                #pragma omp parallel for
                for (size_t i = 0; i < wnoise.size(0); ++i)
                {
                    for (size_t j = 0; j < wnoise.size(1); ++j)
                    {
                        for (size_t k = 0; k < wnoise.size(2); ++k)
                        {
                            const size_t idx = wnoise.get_idx(i, j, k);
                            const auto kvec = wnoise.get_k<real_t>(i, j, k);
                            const double k2 = kvec.norm_squared();
                            if (k2 <= 0.0)
                                continue;
                            const auto gx = wnoise.gradient(0, {i, j, k});
                            const auto gy = wnoise.gradient(1, {i, j, k});
                            const auto gz = wnoise.gradient(2, {i, j, k});
                            const std::array<std::complex<double>, 3> gvec = {gx, gy, gz};

                            const std::complex<double> div_vrel =
                                gx * dec_src.s2_vrel[0]->kelem(idx) +
                                gy * dec_src.s2_vrel[1]->kelem(idx) +
                                gz * dec_src.s2_vrel[2]->kelem(idx);
                            const std::complex<double> div_press =
                                gx * dec_src.s2_press[0]->kelem(idx) +
                                gy * dec_src.s2_press[1]->kelem(idx) +
                                gz * dec_src.s2_press[2]->kelem(idx);
                            const std::complex<double> base_grav =
                                -std::complex<double>(dec_src.s2_mu2m->kelem(idx)) -
                                0.5 * double(fb * fc) * std::complex<double>(dec_src.s2_bc2->kelem(idx)) +
                                double(fb * fc) * std::complex<double>(dec_src.s2_massbc->kelem(idx));

                            S2_prev1[0]->kelem(idx) = ccomplex_t(om_dec * (base_grav - double(fb) * div_vrel));
                            S2_prev1[1]->kelem(idx) = ccomplex_t(om_dec * (base_grav + double(fc) * div_vrel) + div_press);
                            S2_prev1[2]->kelem(idx) = dec_src.s2_temp->kelem(idx);

                            for (int idim = 0; idim < 3; ++idim)
                            {
                                const int ip = (idim + 1) % 3, ipp = (idim + 2) % 3;
                                const std::complex<double> curl_vrel =
                                    gvec[ip] * std::complex<double>(dec_src.s2_vrel[ipp]->kelem(idx)) -
                                    gvec[ipp] * std::complex<double>(dec_src.s2_vrel[ip]->kelem(idx));
                                const std::complex<double> curl_press =
                                    gvec[ip] * std::complex<double>(dec_src.s2_press[ipp]->kelem(idx)) -
                                    gvec[ipp] * std::complex<double>(dec_src.s2_press[ip]->kelem(idx));
                                S2_prev1[3 + idim]->kelem(idx) = ccomplex_t((om_dec * (-double(fb)) * curl_vrel) / k2);
                                S2_prev1[6 + idim]->kelem(idx) = ccomplex_t((om_dec * (+double(fc)) * curl_vrel + curl_press) / k2);
                            }
                        }
                    }
                }
            }

            const int nq = ft.num_quad_points();
            const double vfac_P_st = ft.vfac_from_P_start();
            for (int iq = 0; iq < nq; ++iq)
            {
                const auto &ec = ft.quad_epoch(iq);
                auto src2 = assemble_2lpt_sources(false, iq);

                const double om_fac = ec.om_fac;

                #pragma omp parallel for
                for (size_t i = 0; i < wnoise.size(0); ++i)
                {
                    for (size_t j = 0; j < wnoise.size(1); ++j)
                    {
                        for (size_t k = 0; k < wnoise.size(2); ++k)
                        {
                            const size_t idx = wnoise.get_idx(i, j, k);
                            const auto kvec = wnoise.get_k<real_t>(i, j, k);
                            const double k2 = kvec.norm_squared();
                            if (k2 <= 0.0)
                                continue;
                            const double kmod = std::sqrt(k2);
                            const double mu = ft.direction_cosine(kvec[0], kvec[1], kvec[2]);
                            const auto lk = ft.make_lookup(kmod, mu);

                            const auto gx = wnoise.gradient(0, {i, j, k});
                            const auto gy = wnoise.gradient(1, {i, j, k});
                            const auto gz = wnoise.gradient(2, {i, j, k});
                            const std::array<std::complex<double>, 3> gvec = {gx, gy, gz};

                            const std::complex<double> div_vrel =
                                gx * src2.s2_vrel[0]->kelem(idx) +
                                gy * src2.s2_vrel[1]->kelem(idx) +
                                gz * src2.s2_vrel[2]->kelem(idx);
                            const std::complex<double> div_press =
                                gx * src2.s2_press[0]->kelem(idx) +
                                gy * src2.s2_press[1]->kelem(idx) +
                                gz * src2.s2_press[2]->kelem(idx);

                            const std::complex<double> base_grav =
                                -std::complex<double>(src2.s2_mu2m->kelem(idx)) -
                                0.5 * double(fb * fc) * std::complex<double>(src2.s2_bc2->kelem(idx)) +
                                double(fb * fc) * std::complex<double>(src2.s2_massbc->kelem(idx));

                            const std::complex<double> S1 = om_fac * (base_grav - double(fb) * div_vrel);
                            const std::complex<double> S3 = om_fac * (base_grav + double(fc) * div_vrel) + div_press;
                            const std::complex<double> S4 = src2.s2_temp->kelem(idx);

                            if (ft_accum_2 || dT2_start)
                            {
                                const auto Gq = ft.eval_greens_quad(iq, lk);
                                for (int r = 0; r < 5; ++r)
                                {
                                    const std::complex<double> dY = Gq[r][1] * S1 + Gq[r][3] * S3 + Gq[r][4] * S4;
                                    if (ft_accum_2)
                                        Y_acc[r]->kelem(idx) += ccomplex_t(dY);
                                    if (r == 4 && dT2_start)
                                        dT2_start->kelem(idx) += ccomplex_t(dY);
                                }
                            }

                            // Transverse 2LPT vorticity potentials A^(2) = (i k x A_vec^(2)) / k^2 integrated forward
                            std::array<std::complex<double>, 3> Sc_perp_arr, Sb_perp_arr;
                            for (int idim = 0; idim < 3; ++idim)
                            {
                                const int ip = (idim + 1) % 3, ipp = (idim + 2) % 3;
                                const std::complex<double> curl_vrel =
                                    gvec[ip] * std::complex<double>(src2.s2_vrel[ipp]->kelem(idx)) -
                                    gvec[ipp] * std::complex<double>(src2.s2_vrel[ip]->kelem(idx));
                                const std::complex<double> curl_press =
                                    gvec[ip] * std::complex<double>(src2.s2_press[ipp]->kelem(idx)) -
                                    gvec[ipp] * std::complex<double>(src2.s2_press[ip]->kelem(idx));

                                Sc_perp_arr[idim] = (om_fac * (-double(fb)) * curl_vrel) / k2;
                                Sb_perp_arr[idim] = (om_fac * (+double(fc)) * curl_vrel + curl_press) / k2;
                            }
                            if (ft_accum_2)
                            {
                                const auto gt_c = ft.eval_greens_trans(iq, lk, cosmo_species::dm);
                                const auto gt_b = ft.eval_greens_trans(iq, lk, cosmo_species::baryon);
                                for (int idim = 0; idim < 3; ++idim)
                                {
                                    ft_A2c[idim]->kelem(idx) += ccomplex_t(gt_c.first * Sc_perp_arr[idim]);
                                    ft_A2vc[idim]->kelem(idx) += ccomplex_t(vfac_P_st * gt_c.second * Sc_perp_arr[idim]);
                                    ft_A2b[idim]->kelem(idx) += ccomplex_t(gt_b.first * Sb_perp_arr[idim]);
                                    ft_A2vb[idim]->kelem(idx) += ccomplex_t(vfac_P_st * gt_b.second * Sb_perp_arr[idim]);
                                }
                            }

                            // Advance 2nd-order state from x_{iq-1} to x_{iq} via ETD3-a step propagator
                            if (run_3lpt)
                            {
                                const auto sp5 = ft.eval_step_prop(iq, lk);
                                std::array<std::complex<double>, 5> y_old;
                                for (int r = 0; r < 5; ++r)
                                    y_old[r] = Y2_curr[r]->kelem(idx);

                                const std::array<std::complex<double>, 3> s_m0 = {
                                    S2_prev2[0]->kelem(idx), S2_prev2[1]->kelem(idx), S2_prev2[2]->kelem(idx)};
                                const std::array<std::complex<double>, 3> s_m1 = {
                                    S2_prev1[0]->kelem(idx), S2_prev1[1]->kelem(idx), S2_prev1[2]->kelem(idx)};
                                const std::array<std::complex<double>, 3> s_m2 = {S1, S3, S4};

                                for (int r = 0; r < 5; ++r)
                                {
                                    std::complex<double> yn(0.0, 0.0);
                                    for (int c = 0; c < 5; ++c)
                                        yn += sp5.G[r][c] * y_old[c];
                                    for (int s = 0; s < 3; ++s)
                                        yn += sp5.W[0][r][s] * s_m0[s] + sp5.W[1][r][s] * s_m1[s] + sp5.W[2][r][s] * s_m2[s];
                                    Y2_curr[r]->kelem(idx) = ccomplex_t(yn);
                                }
                                // Overwrite S2_prev2 with current source; rotated into S2_prev1 after the loop
                                S2_prev2[0]->kelem(idx) = ccomplex_t(S1);
                                S2_prev2[1]->kelem(idx) = ccomplex_t(S3);
                                S2_prev2[2]->kelem(idx) = ccomplex_t(S4);

                                const auto tsp_c = ft.eval_greens_trans_step(iq, lk, cosmo_species::dm);
                                const auto tsp_b = ft.eval_greens_trans_step(iq, lk, cosmo_species::baryon);
                                for (int idim = 0; idim < 3; ++idim)
                                {
                                    const std::complex<double> ac_old = A2_curr_c[idim]->kelem(idx);
                                    const std::complex<double> avc_old = Av2_curr_c[idim]->kelem(idx);
                                    const std::complex<double> sc0 = S2_prev2[3 + idim]->kelem(idx);
                                    const std::complex<double> sc1 = S2_prev1[3 + idim]->kelem(idx);
                                    const std::complex<double> sc2 = Sc_perp_arr[idim];
                                    A2_curr_c[idim]->kelem(idx) = ccomplex_t(
                                        tsp_c.G_AA * ac_old + tsp_c.G_AB * avc_old +
                                        tsp_c.W_A[0] * sc0 + tsp_c.W_A[1] * sc1 + tsp_c.W_A[2] * sc2);
                                    Av2_curr_c[idim]->kelem(idx) = ccomplex_t(
                                        tsp_c.G_BB * avc_old +
                                        tsp_c.W_B[0] * sc0 + tsp_c.W_B[1] * sc1 + tsp_c.W_B[2] * sc2);
                                    S2_prev2[3 + idim]->kelem(idx) = ccomplex_t(sc2);

                                    const std::complex<double> ab_old = A2_curr_b[idim]->kelem(idx);
                                    const std::complex<double> avb_old = Av2_curr_b[idim]->kelem(idx);
                                    const std::complex<double> sb0 = S2_prev2[6 + idim]->kelem(idx);
                                    const std::complex<double> sb1 = S2_prev1[6 + idim]->kelem(idx);
                                    const std::complex<double> sb2 = Sb_perp_arr[idim];
                                    A2_curr_b[idim]->kelem(idx) = ccomplex_t(
                                        tsp_b.G_AA * ab_old + tsp_b.G_AB * avb_old +
                                        tsp_b.W_A[0] * sb0 + tsp_b.W_A[1] * sb1 + tsp_b.W_A[2] * sb2);
                                    Av2_curr_b[idim]->kelem(idx) = ccomplex_t(
                                        tsp_b.G_BB * avb_old +
                                        tsp_b.W_B[0] * sb0 + tsp_b.W_B[1] * sb1 + tsp_b.W_B[2] * sb2);
                                    S2_prev2[6 + idim]->kelem(idx) = ccomplex_t(sb2);
                                }
                            }
                        }
                    }
                }

                // Done with 2LPT pressure and temperature source grids at epoch iq
                for (int idim = 0; idim < 3; ++idim)
                    src2.s2_press[idim].release();
                src2.s2_temp.release();

                // ============================================================
                // Self-consistent 3LPT source assembly and Green's propagation
                // ============================================================
                if (run_3lpt)
                {
                    std::swap(S2_prev2, S2_prev1);

                    // Derived 2nd-order potentials & displacements at epoch iq (each in its own named lease)
                    auto dphi_bc2 = scratch.checkout_k();
                    auto chi_tot = scratch.checkout_k();
                    auto phim2_minus_chim = scratch.checkout_k();
                    auto phim2_minus_chitot = scratch.checkout_k();
                    auto Psi_bc2 = scratch.checkout_vec3_k();
                    auto Psi_bc2_minus_Vrel = scratch.checkout_vec3_k();
                    auto Psi_m2_perp = scratch.checkout_vec3_k();

                    #pragma omp parallel for
                    for (size_t i = 0; i < wnoise.size(0); ++i)
                    {
                        for (size_t j = 0; j < wnoise.size(1); ++j)
                        {
                            for (size_t k = 0; k < wnoise.size(2); ++k)
                            {
                                const size_t idx = wnoise.get_idx(i, j, k);
                                const double k2 = wnoise.get_k<real_t>(i, j, k).norm_squared();
                                if (k2 <= 0.0)
                                {
                                    dphi_bc2->kelem(idx) = 0.0;
                                    chi_tot->kelem(idx) = 0.0;
                                    phim2_minus_chim->kelem(idx) = 0.0;
                                    phim2_minus_chitot->kelem(idx) = 0.0;
                                    for (int idim = 0; idim < 3; ++idim)
                                    {
                                        Psi_bc2[idim]->kelem(idx) = 0.0;
                                        Psi_bc2_minus_Vrel[idim]->kelem(idx) = 0.0;
                                        Psi_m2_perp[idim]->kelem(idx) = 0.0;
                                    }
                                    continue;
                                }
                                const real_t inv_k2 = real_t(1.0) / real_t(k2);
                                const ccomplex_t m2 = src2.s2_mu2m->kelem(idx);
                                const ccomplex_t bc2 = src2.s2_bc2->kelem(idx);
                                const ccomplex_t mbc = src2.s2_massbc->kelem(idx);

                                const ccomplex_t chi_m_val = -m2 * inv_k2;
                                const ccomplex_t dphi_bc2_val = -(-real_t(0.5) * fb * fc * bc2 + fb * fc * mbc) * inv_k2;
                                const ccomplex_t chi_tot_val = chi_m_val - dphi_bc2_val;

                                const ccomplex_t phi_c2 = -Y2_curr[0]->kelem(idx) * inv_k2;
                                const ccomplex_t phi_b2 = -Y2_curr[2]->kelem(idx) * inv_k2;
                                const ccomplex_t phi_m2 = fc * phi_c2 + fb * phi_b2;
                                const ccomplex_t phi_bc2 = phi_b2 - phi_c2;

                                dphi_bc2->kelem(idx) = dphi_bc2_val;
                                chi_tot->kelem(idx) = chi_tot_val;
                                phim2_minus_chim->kelem(idx) = phi_m2 - chi_m_val;
                                phim2_minus_chitot->kelem(idx) = phi_m2 - chi_tot_val;

                                const auto gx = wnoise.gradient(0, {i, j, k});
                                const auto gy = wnoise.gradient(1, {i, j, k});
                                const auto gz = wnoise.gradient(2, {i, j, k});
                                const std::array<ccomplex_t, 3> gv = {gx, gy, gz};
                                std::array<ccomplex_t, 3> Ac, Ab, Am, Abc;
                                for (int idim = 0; idim < 3; ++idim)
                                {
                                    Ac[idim] = A2_curr_c[idim]->kelem(idx);
                                    Ab[idim] = A2_curr_b[idim]->kelem(idx);
                                    Am[idim] = fc * Ac[idim] + fb * Ab[idim];
                                    Abc[idim] = Ab[idim] - Ac[idim];
                                }
                                for (int idim = 0; idim < 3; ++idim)
                                {
                                    const int ip = (idim + 1) % 3, ipp = (idim + 2) % 3;
                                    const ccomplex_t psi_bc_i = gv[idim] * phi_bc2 + (gv[ip] * Abc[ipp] - gv[ipp] * Abc[ip]);
                                    const ccomplex_t psi_mp_i = gv[ip] * Am[ipp] - gv[ipp] * Am[ip];
                                    Psi_bc2[idim]->kelem(idx) = psi_bc_i;
                                    Psi_bc2_minus_Vrel[idim]->kelem(idx) = psi_bc_i - src2.s2_vrel[idim]->kelem(idx);
                                    Psi_m2_perp[idim]->kelem(idx) = psi_mp_i;
                                }
                            }
                        }
                    }

                    // Done with raw 2LPT gravity sources at epoch iq
                    src2.s2_mu2m.release();
                    src2.s2_bc2.release();
                    src2.s2_massbc.release();
                    for (int idim = 0; idim < 3; ++idim)
                        src2.s2_vrel[idim].release();

                    // --- 3LPT Gravity (pad r_Hm and r_grad_bc here so 2LPT (e) doesn't coexist with them) ---
                    src2.r_Hm = pad_hess6(q_phim);
                    src2.r_grad_bc = pad_grad3(q_phibc);
                    // (1a) Single-fluid cubic & quadratic-linear invariants in src2.s3_grav_base:
                    //      -2*mu_3(phi_m^(1)) - 2*mu_2(phi_m^(1), phi_m^(2) - chi_m)
                    //      (src2.s3_grav_base already holds +0.5*fb*fc*d_i d_j d_k (B_{jk} * phi_mix3,i))
                    {
                        auto r_acc = pscratch.checkout();
                        accum_dealiased_mu3(src2.r_Hm, real_t(-2.0), *r_acc, true);
                        auto r_HX = pad_hess6(*phim2_minus_chim);
                        phim2_minus_chim.release();
                        const size_t nr = r_acc->ntot_;
                        #pragma omp parallel for
                        for (size_t idx = 0; idx < nr; ++idx)
                        {
                            const real_t a00 = src2.r_Hm[0]->relem(idx), a01 = src2.r_Hm[1]->relem(idx), a02 = src2.r_Hm[2]->relem(idx);
                            const real_t a11 = src2.r_Hm[3]->relem(idx), a12 = src2.r_Hm[4]->relem(idx), a22 = src2.r_Hm[5]->relem(idx);
                            const real_t b00 = r_HX[0]->relem(idx), b01 = r_HX[1]->relem(idx), b02 = r_HX[2]->relem(idx);
                            const real_t b11 = r_HX[3]->relem(idx), b12 = r_HX[4]->relem(idx), b22 = r_HX[5]->relem(idx);
                            r_acc->relem(idx) +=
                                -(a00 * (b11 + b22) + a11 * (b22 + b00) + a22 * (b00 + b11)) +
                                real_t(2.0) * (a01 * b01 + a02 * b02 + a12 * b12);
                        }
                        src2.s3_grav_base->FourierTransformForward();
                        PW.real_to_unpad_k(*r_acc, op::add_to(*src2.s3_grav_base));
                    }

                    // (1b) +d_i (phi_m,j^(1) * dphi_bc2,ji)
                    {
                        auto r_grad_m = pad_grad3(q_phim);
                        auto r_H_dbc2 = pad_hess6(*dphi_bc2);
                        dphi_bc2.release();
                        auto r_work = pscratch.checkout();
                        auto grad_m_hess_bc2 = scratch.checkout_k();
                        const size_t nr = r_work->ntot_;
                        for (int idim = 0; idim < 3; ++idim)
                        {
                            const int s0 = sym3_idx(0, idim), s1 = sym3_idx(1, idim), s2 = sym3_idx(2, idim);
                            #pragma omp parallel for
                            for (size_t idx = 0; idx < nr; ++idx)
                            {
                                r_work->relem(idx) =
                                    r_grad_m[0]->relem(idx) * r_H_dbc2[s0]->relem(idx) +
                                    r_grad_m[1]->relem(idx) * r_H_dbc2[s1]->relem(idx) +
                                    r_grad_m[2]->relem(idx) * r_H_dbc2[s2]->relem(idx);
                            }
                            grad_m_hess_bc2->FourierTransformForward(false);
                            PW.real_to_unpad_k(*r_work, op::assign_to(*grad_m_hess_bc2));
                            #pragma omp parallel for
                            for (size_t i = 0; i < src2.s3_grav_base->size(0); ++i)
                                for (size_t j = 0; j < src2.s3_grav_base->size(1); ++j)
                                    for (size_t k = 0; k < src2.s3_grav_base->size(2); ++k)
                                    {
                                        const size_t idx = src2.s3_grav_base->get_idx(i, j, k);
                                        src2.s3_grav_base->kelem(idx) += src2.s3_grav_base->gradient(idim, {i, j, k}) * grad_m_hess_bc2->kelem(idx);
                                    }
                        }
                    }

                    // (1c) + (1d) Symmetrized (idim <= jdim) relative-displacement & mass-perturbation terms in s3_grav_base:
                    //      -fb*fc * d_i d_j (phi_bc,i^(1) * Psi_bc,j^(2))
                    //      +fb*fc * d_i (dbc_mass * Psi_bc,i^(2))
                    //      -fb*fc * d_i d_j (M_bc,j * (phi_m + 0.5*(fc-fb)*phi_bc),i)
                    {
                        std::array<PaddedLease, 3> r_Psibc2;
                        for (int d = 0; d < 3; ++d)
                        {
                            r_Psibc2[d] = pad_grid(*Psi_bc2[d]);
                            Psi_bc2[d].release();
                        }

                        std::array<PaddedLease, 3> r_Mbc, r_grad_mix2;
                        auto r_work = pscratch.checkout();
                        auto prod_k = scratch.checkout_k();
                        const size_t nr = r_work->ntot_;

                        if (has_mp_global)
                        {
                            const real_t w_m1 = fb * fc;
                            for (int idim = 0; idim < 3; ++idim)
                            {
                                #pragma omp parallel for
                                for (size_t idx = 0; idx < nr; ++idx)
                                    r_work->relem(idx) = r_dbcmass->relem(idx) * r_Psibc2[idim]->relem(idx);
                                prod_k->FourierTransformForward(false);
                                PW.real_to_unpad_k(*r_work, op::assign_to(*prod_k));
                                #pragma omp parallel for
                                for (size_t i = 0; i < src2.s3_grav_base->size(0); ++i)
                                    for (size_t j = 0; j < src2.s3_grav_base->size(1); ++j)
                                        for (size_t k = 0; k < src2.s3_grav_base->size(2); ++k)
                                        {
                                            const size_t idx = src2.s3_grav_base->get_idx(i, j, k);
                                            src2.s3_grav_base->kelem(idx) += w_m1 * src2.s3_grav_base->gradient(idim, {i, j, k}) * prod_k->kelem(idx);
                                        }
                            }

                            const real_t c_mix = real_t(0.5) * (fc - fb);
                            q_phim.FourierTransformForward();
                            q_phibc.FourierTransformForward();
                            for (int d = 0; d < 3; ++d)
                            {
                                r_Mbc[d] = pad_grid(*src2.q_Mbc[d]);
                                src2.q_Mbc[d].release();
                                r_grad_mix2[d] = pad_kfunc([&, d, c_mix](size_t i, size_t j, size_t k) -> ccomplex_t {
                                    return q_phim.gradient(d, {i, j, k}) * (q_phim.kelem(i, j, k) + c_mix * q_phibc.kelem(i, j, k));
                                });
                            }
                        }

                        const real_t w_bc2 = -fb * fc;
                        for (int s = 0; s < 6; ++s)
                        {
                            const int idim = sym3_pairs[s].first;
                            const int jdim = sym3_pairs[s].second;
                            if (idim == jdim)
                            {
                                #pragma omp parallel for
                                for (size_t idx = 0; idx < nr; ++idx)
                                {
                                    real_t val = r_Psibc2[idim]->relem(idx) * src2.r_grad_bc[idim]->relem(idx);
                                    if (has_mp_global)
                                        val += r_Mbc[idim]->relem(idx) * r_grad_mix2[idim]->relem(idx);
                                    r_work->relem(idx) = val;
                                }
                            }
                            else
                            {
                                #pragma omp parallel for
                                for (size_t idx = 0; idx < nr; ++idx)
                                {
                                    real_t val = r_Psibc2[jdim]->relem(idx) * src2.r_grad_bc[idim]->relem(idx) +
                                                 r_Psibc2[idim]->relem(idx) * src2.r_grad_bc[jdim]->relem(idx);
                                    if (has_mp_global)
                                        val += r_Mbc[jdim]->relem(idx) * r_grad_mix2[idim]->relem(idx) +
                                               r_Mbc[idim]->relem(idx) * r_grad_mix2[jdim]->relem(idx);
                                    r_work->relem(idx) = val;
                                }
                            }
                            prod_k->FourierTransformForward(false);
                            PW.real_to_unpad_k(*r_work, op::assign_to(*prod_k));
                            #pragma omp parallel for
                            for (size_t i = 0; i < src2.s3_grav_base->size(0); ++i)
                                for (size_t j = 0; j < src2.s3_grav_base->size(1); ++j)
                                    for (size_t k = 0; k < src2.s3_grav_base->size(2); ++k)
                                    {
                                        const size_t idx = src2.s3_grav_base->get_idx(i, j, k);
                                        const auto ijk = std::array<size_t, 3>{i, j, k};
                                        src2.s3_grav_base->kelem(idx) += w_bc2 * src2.s3_grav_base->gradient(idim, ijk) *
                                                                         src2.s3_grav_base->gradient(jdim, ijk) *
                                                                         prod_k->kelem(idx);
                                    }
                        }
                    }

                    // (2a) Single-fluid + dphi_bc2 curl vector C_sf,l = eps_{ljk} chi_tot,jm phi_m,km^(1)
                    auto s3_Csf = scratch.checkout_vec3_k();
                    {
                        auto r_H_chitot = pad_hess6(*chi_tot);
                        chi_tot.release();
                        compute_curl_hess_commutator(src2.r_Hm, r_H_chitot, s3_Csf);
                    }

                    // (2b) Curl of V_mperp,i = Psi_m,j^(2,perp) * phi_m,ij^(1) added into s3_Csf
                    {
                        std::array<PaddedLease, 3> r_Psim2p;
                        for (int d = 0; d < 3; ++d)
                        {
                            r_Psim2p[d] = pad_grid(*Psi_m2_perp[d]);
                            Psi_m2_perp[d].release();
                        }
                        auto r_work = pscratch.checkout();
                        auto V_mperp_i = scratch.checkout_k();
                        const size_t nr = r_work->ntot_;
                        for (int idim = 0; idim < 3; ++idim)
                        {
                            const int s0 = sym3_idx(0, idim), s1 = sym3_idx(1, idim), s2 = sym3_idx(2, idim);
                            #pragma omp parallel for
                            for (size_t idx = 0; idx < nr; ++idx)
                            {
                                r_work->relem(idx) =
                                    r_Psim2p[0]->relem(idx) * src2.r_Hm[s0]->relem(idx) +
                                    r_Psim2p[1]->relem(idx) * src2.r_Hm[s1]->relem(idx) +
                                    r_Psim2p[2]->relem(idx) * src2.r_Hm[s2]->relem(idx);
                            }
                            V_mperp_i->FourierTransformForward(false);
                            PW.real_to_unpad_k(*r_work, op::assign_to(*V_mperp_i));
                            const int ip = (idim + 1) % 3, ipp = (idim + 2) % 3;
                            s3_Csf[ip]->FourierTransformForward();
                            s3_Csf[ipp]->FourierTransformForward();
                            #pragma omp parallel for
                            for (size_t i = 0; i < V_mperp_i->size(0); ++i)
                                for (size_t j = 0; j < V_mperp_i->size(1); ++j)
                                    for (size_t k = 0; k < V_mperp_i->size(2); ++k)
                                    {
                                        const size_t idx = V_mperp_i->get_idx(i, j, k);
                                        const auto ijk = std::array<size_t, 3>{i, j, k};
                                        const ccomplex_t vval = V_mperp_i->kelem(idx);
                                        s3_Csf[ip]->kelem(idx) += V_mperp_i->gradient(ipp, ijk) * vval;
                                        s3_Csf[ipp]->kelem(idx) -= V_mperp_i->gradient(ip, ijk) * vval;
                                    }
                        }
                    }

                    // (2c) c_alpha^1 vector shift V_bc1,i = (Psi_bc,j^(2) - V_rel,j)*phi_m,ij^(1)
                    //                                      + phi_bc,j^(1)*(phi_m^(2) - chi_tot),ij
                    auto s3_Vbc1 = scratch.checkout_vec3_k();
                    {
                        std::array<PaddedLease, 3> r_dPsibc;
                        for (int d = 0; d < 3; ++d)
                        {
                            r_dPsibc[d] = pad_grid(*Psi_bc2_minus_Vrel[d]);
                            Psi_bc2_minus_Vrel[d].release();
                        }
                        auto r_H_diff = pad_hess6(*phim2_minus_chitot);
                        phim2_minus_chitot.release();
                        auto r_work = pscratch.checkout();
                        const size_t nr = r_work->ntot_;
                        for (int idim = 0; idim < 3; ++idim)
                        {
                            const int s0 = sym3_idx(0, idim), s1 = sym3_idx(1, idim), s2 = sym3_idx(2, idim);
                            #pragma omp parallel for
                            for (size_t idx = 0; idx < nr; ++idx)
                            {
                                r_work->relem(idx) =
                                    r_dPsibc[0]->relem(idx) * src2.r_Hm[s0]->relem(idx) +
                                    r_dPsibc[1]->relem(idx) * src2.r_Hm[s1]->relem(idx) +
                                    r_dPsibc[2]->relem(idx) * src2.r_Hm[s2]->relem(idx) +
                                    src2.r_grad_bc[0]->relem(idx) * r_H_diff[s0]->relem(idx) +
                                    src2.r_grad_bc[1]->relem(idx) * r_H_diff[s1]->relem(idx) +
                                    src2.r_grad_bc[2]->relem(idx) * r_H_diff[s2]->relem(idx);
                            }
                            s3_Vbc1[idim]->FourierTransformForward(false);
                            PW.real_to_unpad_k(*r_work, op::assign_to(*s3_Vbc1[idim]));
                        }
                    }
                    // Release cached 1LPT gravity tensors before 3LPT pressure/temperature
                    for (auto &l : src2.r_Hm)
                        l.release();
                    for (auto &l : src2.r_grad_bc)
                        l.release();

                    // --- 3LPT Pressure & Temperature (fused real-space contractions, E1) ---
                    auto s3_press = scratch.checkout_vec3_k(true);
                    auto s3_temp = scratch.checkout_k(true);

                    if (has_cs2_global)
                    {
                        const real_t c_xe_from_mu =
                            (has_pr_global && ec.xe_mu_weight > 0.0) ? real_t((1.0 - ec.xe_mu_weight) / ec.xe_mu_weight) : real_t(0.0);

                        auto Psi_b2 = scratch.checkout_vec3_k();
                        auto Dtau_Psi_b2 = scratch.checkout_vec3_k();
                        #pragma omp parallel for
                        for (size_t i = 0; i < wnoise.size(0); ++i)
                        {
                            for (size_t j = 0; j < wnoise.size(1); ++j)
                            {
                                for (size_t k = 0; k < wnoise.size(2); ++k)
                                {
                                    const size_t idx = wnoise.get_idx(i, j, k);
                                    const double k2 = wnoise.get_k<real_t>(i, j, k).norm_squared();
                                    if (k2 <= 0.0)
                                    {
                                        for (int idim = 0; idim < 3; ++idim)
                                        {
                                            Psi_b2[idim]->kelem(idx) = 0.0;
                                            Dtau_Psi_b2[idim]->kelem(idx) = 0.0;
                                        }
                                        continue;
                                    }
                                    const real_t inv_k2 = real_t(1.0) / real_t(k2);
                                    const ccomplex_t phi_b2 = -Y2_curr[2]->kelem(idx) * inv_k2;
                                    const ccomplex_t phi_vb2 = -Y2_curr[3]->kelem(idx) * inv_k2;
                                    const std::array<ccomplex_t, 3> gv = {
                                        wnoise.gradient(0, {i, j, k}),
                                        wnoise.gradient(1, {i, j, k}),
                                        wnoise.gradient(2, {i, j, k})};
                                    for (int idim = 0; idim < 3; ++idim)
                                    {
                                        const int ip = (idim + 1) % 3, ipp = (idim + 2) % 3;
                                        Psi_b2[idim]->kelem(idx) =
                                            gv[idim] * phi_b2 +
                                            (gv[ip] * A2_curr_b[ipp]->kelem(idx) - gv[ipp] * A2_curr_b[ip]->kelem(idx));
                                        Dtau_Psi_b2[idim]->kelem(idx) =
                                            gv[idim] * phi_vb2 +
                                            (gv[ip] * Av2_curr_b[ipp]->kelem(idx) - gv[ipp] * Av2_curr_b[ip]->kelem(idx));
                                    }
                                }
                            }
                        }

                        auto r_Hb = pad_phib_hess6();
                        auto r_dT = pad_grid(q_dT);
                        PaddedLease r_dmu;
                        if (has_pr_global)
                            r_dmu = pad_grid(q_dmu);
                        auto r_Y2_4 = pad_grid(*Y2_curr[4]);

                        // S_pot^(3): phi_b,kl^(1)*Psi_b,k,l^(2) - (1/3)tr(H_b^3) + (1/3)(db_mass)^3 + delta_T^(2,L)*delta_mu_inv^(1)
                        auto Spot3 = scratch.checkout_k();
                        GridLease dbmass_sq;
                        {
                            auto r_Spot3 = pscratch.checkout();
                            accum_dealiased_mu3(r_Hb, real_t(-1.0), *r_Spot3, true);

                            auto r_work = pscratch.checkout();
                            const size_t nr = r_Spot3->ntot_;
                            for (int s = 0; s < 6; ++s)
                            {
                                const int a_dim = sym3_pairs[s].first;
                                const int b_dim = sym3_pairs[s].second;
                                if (a_dim == b_dim)
                                {
                                    PW.pad_to_real([&, a_dim](size_t i, size_t j, size_t k) -> ccomplex_t {
                                        return Psi_b2[a_dim]->gradient(a_dim, {i, j, k}) * Psi_b2[a_dim]->kelem(i, j, k);
                                    }, *r_work);
                                }
                                else
                                {
                                    PW.pad_to_real([&, a_dim, b_dim](size_t i, size_t j, size_t k) -> ccomplex_t {
                                        const auto ijk = std::array<size_t, 3>{i, j, k};
                                        return Psi_b2[a_dim]->gradient(b_dim, ijk) * Psi_b2[a_dim]->kelem(i, j, k) +
                                               Psi_b2[b_dim]->gradient(a_dim, ijk) * Psi_b2[b_dim]->kelem(i, j, k);
                                    }, *r_work);
                                }
                                #pragma omp parallel for
                                for (size_t idx = 0; idx < nr; ++idx)
                                    r_Spot3->relem(idx) += r_work->relem(idx) * r_Hb[s]->relem(idx);
                            }

                            {
                                auto r_lap_phib = pad_phib_lap();
                                auto r_trH2_b = pad_grid(*src2.q_trH2_b);
                                #pragma omp parallel for
                                for (size_t idx = 0; idx < nr; ++idx)
                                {
                                    const real_t lp = r_lap_phib->relem(idx);
                                    r_Spot3->relem(idx) -= lp * r_trH2_b->relem(idx);
                                    r_work->relem(idx) = lp * lp;
                                }
                                r_trH2_b.release();
                                PW.dealias_padded_real(*r_work);
                                #pragma omp parallel for
                                for (size_t idx = 0; idx < nr; ++idx)
                                    r_Spot3->relem(idx) += real_t(1.0 / 6.0) * r_work->relem(idx) * r_lap_phib->relem(idx);
                            }

                            if (has_mp_global)
                            {
                                dbmass_sq = scratch.checkout_k();
                                #pragma omp parallel for
                                for (size_t idx = 0; idx < nr; ++idx)
                                {
                                    const real_t dbm = fc * r_dbcmass->relem(idx);
                                    r_work->relem(idx) = dbm * dbm;
                                }
                                #if defined(USE_CONVOLVER_ORSZAG)
                                PW.unpad_and_repad_real(*r_work, op::assign_to(*dbmass_sq));
                                #else
                                PW.real_to_unpad_k(*r_work, op::assign_to(*dbmass_sq));
                                PW.pad_to_real([&](size_t i, size_t j, size_t k) -> ccomplex_t { return dbmass_sq->kelem(i, j, k); }, *r_work);
                                #endif
                                #pragma omp parallel for
                                for (size_t idx = 0; idx < nr; ++idx)
                                    r_Spot3->relem(idx) += real_t(1.0 / 3.0) * r_work->relem(idx) * (fc * r_dbcmass->relem(idx));
                            }

                            if (has_pr_global)
                            {
                                #pragma omp parallel for
                                for (size_t idx = 0; idx < nr; ++idx)
                                    r_Spot3->relem(idx) += r_Y2_4->relem(idx) * r_dmu->relem(idx);
                            }
                            PW.real_to_unpad_k(*r_Spot3, op::assign_to(*Spot3));
                        }

                        // L_b^(2), delta_cs2^(2), L_b^(2)+delta_cs2^(2)
                        auto Lb2 = scratch.checkout_k();
                        auto dcs2_2 = scratch.checkout_k();
                        auto Lb2_plus_dcs2_2 = scratch.checkout_k();

                        Y2_curr[2]->FourierTransformForward();
                        Y2_curr[4]->FourierTransformForward();
                        src2.q_trH2_b->FourierTransformForward();
                        if (dbmass_sq)
                            dbmass_sq->FourierTransformForward();
                        if (src2.q_dTdmu)
                            src2.q_dTdmu->FourierTransformForward();

                        const bool has_mp = static_cast<bool>(dbmass_sq);
                        const bool has_pr = static_cast<bool>(src2.q_dTdmu);
                        #pragma omp parallel for
                        for (size_t idx = 0; idx < Lb2->ntot_; ++idx)
                        {
                            real_t lb2_val = -(*Y2_curr[2])[idx] + (*src2.q_trH2_b)[idx];
                            if (has_mp)
                                lb2_val -= real_t(0.5) * (*dbmass_sq)[idx];
                            real_t dcs2_2_val = (*Y2_curr[4])[idx];
                            if (has_pr)
                                dcs2_2_val += (*src2.q_dTdmu)[idx];
                            (*Lb2)[idx] = lb2_val;
                            (*dcs2_2)[idx] = dcs2_2_val;
                            (*Lb2_plus_dcs2_2)[idx] = lb2_val + dcs2_2_val;
                        }
                        src2.q_trH2_b.release();
                        src2.q_dTdmu.release();
                        dbmass_sq.release();

                        // U_j^(2) = d_j(L_b^(2) + delta_cs2^(2)) + delta_cs2^(1)*d_j delta_b^(1), then pad (q_Wpress - U_2)
                        auto r_grad_db = pad_grad3(q_db);
                        std::array<PaddedLease, 3> r_W_minus_U2;
                        {
                            auto U2_j = scratch.checkout_k();
                            auto r_work = pscratch.checkout();
                            const size_t nr = r_work->ntot_;
                            for (int jdim = 0; jdim < 3; ++jdim)
                            {
                                #pragma omp parallel for
                                for (size_t idx = 0; idx < nr; ++idx)
                                {
                                    const real_t dcs2_v = r_dT->relem(idx) + (has_pr_global ? r_dmu->relem(idx) : real_t(0.0));
                                    r_work->relem(idx) = dcs2_v * r_grad_db[jdim]->relem(idx);
                                }
                                U2_j->FourierTransformForward(false);
                                PW.real_to_unpad_k(*r_work, op::assign_to(*U2_j));
                                src2.q_Wpress[jdim]->FourierTransformForward();
                                #pragma omp parallel for
                                for (size_t i = 0; i < U2_j->size(0); ++i)
                                    for (size_t j = 0; j < U2_j->size(1); ++j)
                                        for (size_t k = 0; k < U2_j->size(2); ++k)
                                        {
                                            const size_t idx = U2_j->get_idx(i, j, k);
                                            const ccomplex_t u2_val = U2_j->kelem(idx) + U2_j->gradient(jdim, {i, j, k}) * Lb2_plus_dcs2_2->kelem(idx);
                                            U2_j->kelem(idx) = src2.q_Wpress[jdim]->kelem(idx) - u2_val;
                                        }
                                src2.q_Wpress[jdim].release();
                                r_W_minus_U2[jdim] = pad_grid(*U2_j);
                            }
                        }
                        Lb2_plus_dcs2_2.release();

                        // Assemble 3rd-order pressure vector -wb/calH_h^2 * Q_press^(3,NL) in s3_press[0..2]
                        {
                            auto r_dcs2_2 = pad_grid(*dcs2_2);
                            dcs2_2.release();
                            q_db.FourierTransformForward();
                            q_dT.FourierTransformForward();
                            if (has_pr_global)
                                q_dmu.FourierTransformForward();
                            std::array<PaddedLease, 3> r_grad_U1;
                            for (int d = 0; d < 3; ++d)
                            {
                                r_grad_U1[d] = pad_kfunc([&, d](size_t i, size_t j, size_t k) -> ccomplex_t {
                                    return q_db.gradient(d, {i, j, k}) * (q_db.kelem(i, j, k) + dcs2_kelem(i, j, k));
                                });
                            }

                            Lb2->FourierTransformForward();
                            auto r_acc = pscratch.checkout();
                            auto r_di_Psib = pscratch.checkout();
                            const size_t nr = r_acc->ntot_;
                            const real_t pfac3 = -real_t(ec.press_fac_hMpc2);
                            for (int idim = 0; idim < 3; ++idim)
                            {
                                PW.pad_to_real([&, idim](size_t i, size_t j, size_t k) -> ccomplex_t {
                                    return Lb2->gradient(idim, {i, j, k}) * Lb2->kelem(i, j, k);
                                }, *r_di_Psib);
                                const int s0 = sym3_idx(0, idim), s1 = sym3_idx(1, idim), s2 = sym3_idx(2, idim);
                                #pragma omp parallel for
                                for (size_t idx = 0; idx < nr; ++idx)
                                {
                                    const real_t dcs2_v = r_dT->relem(idx) + (has_pr_global ? r_dmu->relem(idx) : real_t(0.0));
                                    r_acc->relem(idx) =
                                        dcs2_v * r_di_Psib->relem(idx) +
                                        r_dcs2_2->relem(idx) * r_grad_db[idim]->relem(idx) +
                                        r_W_minus_U2[0]->relem(idx) * r_Hb[s0]->relem(idx) +
                                        r_W_minus_U2[1]->relem(idx) * r_Hb[s1]->relem(idx) +
                                        r_W_minus_U2[2]->relem(idx) * r_Hb[s2]->relem(idx);
                                }
                                for (int jdim = 0; jdim < 3; ++jdim)
                                {
                                    PW.pad_to_real([&, idim, jdim](size_t i, size_t j, size_t k) -> ccomplex_t {
                                        return Psi_b2[jdim]->gradient(idim, {i, j, k}) * Psi_b2[jdim]->kelem(i, j, k);
                                    }, *r_di_Psib);
                                    #pragma omp parallel for
                                    for (size_t idx = 0; idx < nr; ++idx)
                                        r_acc->relem(idx) -= r_di_Psib->relem(idx) * r_grad_U1[jdim]->relem(idx);
                                }
                                s3_press[idim]->FourierTransformForward(false);
                                PW.real_to_unpad_k(*r_acc, op::assign_to(*s3_press[idim]));
                                #pragma omp parallel for
                                for (size_t i = 0; i < s3_press[idim]->size(0); ++i)
                                    for (size_t j = 0; j < s3_press[idim]->size(1); ++j)
                                        for (size_t k = 0; k < s3_press[idim]->size(2); ++k)
                                        {
                                            const size_t idx = s3_press[idim]->get_idx(i, j, k);
                                            const auto gi = s3_press[idim]->gradient(idim, {i, j, k});
                                            s3_press[idim]->kelem(idx) = pfac3 * (s3_press[idim]->kelem(idx) + gi * Spot3->kelem(idx));
                                        }
                            }
                            Lb2.release();
                        }
                        for (auto &l : r_grad_db)
                            l.release();
                        for (auto &l : r_W_minus_U2)
                            l.release();
                        Spot3.release();

                        // 3rd-order temperature source S_T^(3)/calH accumulated in a single padded grid r_stemp
                        {
                            auto r_stemp = pscratch.checkout();
                            auto r_work = pscratch.checkout();
                            const size_t nr = r_stemp->ntot_;
                            r_stemp->zero();
                            const real_t gm1_r = real_t(ft.gamma_minus_one());

                            // +gm1 * sum_{i,j} (d_i Dtau_Psi_b2[j]) * H_b(i, j)
                            for (int s = 0; s < 6; ++s)
                            {
                                const int a_dim = sym3_pairs[s].first;
                                const int b_dim = sym3_pairs[s].second;
                                if (a_dim == b_dim)
                                {
                                    PW.pad_to_real([&, a_dim](size_t i, size_t j, size_t k) -> ccomplex_t {
                                        return Dtau_Psi_b2[a_dim]->gradient(a_dim, {i, j, k}) * Dtau_Psi_b2[a_dim]->kelem(i, j, k);
                                    }, *r_work);
                                }
                                else
                                {
                                    PW.pad_to_real([&, a_dim, b_dim](size_t i, size_t j, size_t k) -> ccomplex_t {
                                        const auto ijk = std::array<size_t, 3>{i, j, k};
                                        return Dtau_Psi_b2[b_dim]->gradient(a_dim, ijk) * Dtau_Psi_b2[b_dim]->kelem(i, j, k) +
                                               Dtau_Psi_b2[a_dim]->gradient(b_dim, ijk) * Dtau_Psi_b2[a_dim]->kelem(i, j, k);
                                    }, *r_work);
                                }
                                #pragma omp parallel for
                                for (size_t idx = 0; idx < nr; ++idx)
                                    r_stemp->relem(idx) += gm1_r * r_work->relem(idx) * r_Hb[s]->relem(idx);
                            }
                            for (int d = 0; d < 3; ++d)
                                Dtau_Psi_b2[d].release();

                            auto r_Hpivb = pad_hess6(q_pivb);

                            // +gm1 * sum_{i,j} (d_j Psi_b2[i]) * H_pivb(j, i)
                            for (int s = 0; s < 6; ++s)
                            {
                                const int a_dim = sym3_pairs[s].first;
                                const int b_dim = sym3_pairs[s].second;
                                if (a_dim == b_dim)
                                {
                                    PW.pad_to_real([&, a_dim](size_t i, size_t j, size_t k) -> ccomplex_t {
                                        return Psi_b2[a_dim]->gradient(a_dim, {i, j, k}) * Psi_b2[a_dim]->kelem(i, j, k);
                                    }, *r_work);
                                }
                                else
                                {
                                    PW.pad_to_real([&, a_dim, b_dim](size_t i, size_t j, size_t k) -> ccomplex_t {
                                        const auto ijk = std::array<size_t, 3>{i, j, k};
                                        return Psi_b2[a_dim]->gradient(b_dim, ijk) * Psi_b2[a_dim]->kelem(i, j, k) +
                                               Psi_b2[b_dim]->gradient(a_dim, ijk) * Psi_b2[b_dim]->kelem(i, j, k);
                                    }, *r_work);
                                }
                                #pragma omp parallel for
                                for (size_t idx = 0; idx < nr; ++idx)
                                    r_stemp->relem(idx) += gm1_r * r_work->relem(idx) * r_Hpivb[s]->relem(idx);
                            }
                            for (int d = 0; d < 3; ++d)
                                Psi_b2[d].release();

                            // -gm1 * tr(H_b^2 * H_pivb) with exact intermediate quadratic dealiasing
                            for (int s = 0; s < 6; ++s)
                            {
                                const int idim = sym3_pairs[s].first;
                                const int kdim = sym3_pairs[s].second;
                                const int si0 = sym3_idx(idim, 0), si1 = sym3_idx(idim, 1), si2 = sym3_idx(idim, 2);
                                const int sk0 = sym3_idx(0, kdim), sk1 = sym3_idx(1, kdim), sk2 = sym3_idx(2, kdim);
                                #pragma omp parallel for
                                for (size_t idx = 0; idx < nr; ++idx)
                                {
                                    r_work->relem(idx) =
                                        r_Hb[si0]->relem(idx) * r_Hb[sk0]->relem(idx) +
                                        r_Hb[si1]->relem(idx) * r_Hb[sk1]->relem(idx) +
                                        r_Hb[si2]->relem(idx) * r_Hb[sk2]->relem(idx);
                                }
                                PW.dealias_padded_real(*r_work);
                                const real_t w_sym = -gm1_r * ((idim == kdim) ? real_t(1.0) : real_t(2.0));
                                #pragma omp parallel for
                                for (size_t idx = 0; idx < nr; ++idx)
                                    r_stemp->relem(idx) += w_sym * r_work->relem(idx) * r_Hpivb[s]->relem(idx);
                            }
                            for (auto &l : r_Hb)
                                l.release();
                            for (auto &l : r_Hpivb)
                                l.release();

                            // +gm1 * dT^(1) * (-Y2_curr[3] + q_Hpi_b) + gm1 * Y2_curr[4] * Ddb^(1) - (Gamma_C/H) * (dg + xeeff) * Y2_curr[4]
                            Y2_curr[3]->FourierTransformForward();
                            src2.q_Hpi_b->FourierTransformForward();
                            PW.pad_to_real([&](size_t i, size_t j, size_t k) -> ccomplex_t {
                                return -Y2_curr[3]->kelem(i, j, k) + src2.q_Hpi_b->kelem(i, j, k);
                            }, *r_work);
                            src2.q_Hpi_b.release();
                            #pragma omp parallel for
                            for (size_t idx = 0; idx < nr; ++idx)
                                r_stemp->relem(idx) += gm1_r * r_dT->relem(idx) * r_work->relem(idx);
                            r_dT.release();

                            auto r_Ddb = pad_grid(q_Ddb);
                            q_dg.FourierTransformForward();
                            if (has_pr_global)
                                q_dmu.FourierTransformForward();
                            PW.pad_to_real([&](size_t i, size_t j, size_t k) -> ccomplex_t {
                                return q_dg.kelem(i, j, k) + (has_pr_global ? (c_xe_from_mu * q_dmu.kelem(i, j, k)) : ccomplex_t(0.0, 0.0));
                            }, *r_work);
                            const real_t gC_H_r = real_t(ec.gC_over_H);
                            #pragma omp parallel for
                            for (size_t idx = 0; idx < nr; ++idx)
                            {
                                const real_t dT2_v = r_Y2_4->relem(idx);
                                r_stemp->relem(idx) += gm1_r * dT2_v * r_Ddb->relem(idx) - gC_H_r * r_work->relem(idx) * dT2_v;
                            }
                            s3_temp->FourierTransformForward(false);
                            PW.real_to_unpad_k(*r_stemp, op::assign_to(*s3_temp));
                        }
                    }

                    // Ensure all 3LPT source grids are in Fourier space for Green's accumulation
                    src2.s3_grav_base->FourierTransformForward();
                    s3_temp->FourierTransformForward();
                    for (int idim = 0; idim < 3; ++idim)
                    {
                        s3_Vbc1[idim]->FourierTransformForward();
                        src2.s3_Vbc2[idim]->FourierTransformForward();
                        s3_Csf[idim]->FourierTransformForward();
                        s3_press[idim]->FourierTransformForward();
                    }

                    const double cc = -double(fb);
                    const double cb = +double(fc);

                    #pragma omp parallel for
                    for (size_t i = 0; i < wnoise.size(0); ++i)
                    {
                        for (size_t j = 0; j < wnoise.size(1); ++j)
                        {
                            for (size_t k = 0; k < wnoise.size(2); ++k)
                            {
                                const size_t idx = wnoise.get_idx(i, j, k);
                                const auto kvec = wnoise.get_k<real_t>(i, j, k);
                                const double k2 = kvec.norm_squared();
                                if (k2 <= 0.0)
                                    continue;
                                const double kmod = std::sqrt(k2);
                                const double mu = ft.direction_cosine(kvec[0], kvec[1], kvec[2]);
                                const auto lk = ft.make_lookup(kmod, mu);

                                const auto gx = wnoise.gradient(0, {i, j, k});
                                const auto gy = wnoise.gradient(1, {i, j, k});
                                const auto gz = wnoise.gradient(2, {i, j, k});
                                const std::array<std::complex<double>, 3> gvec = {gx, gy, gz};

                                const std::complex<double> div_vbc1 =
                                    gx * s3_Vbc1[0]->kelem(idx) + gy * s3_Vbc1[1]->kelem(idx) + gz * s3_Vbc1[2]->kelem(idx);
                                const std::complex<double> div_vbc2 =
                                    gx * src2.s3_Vbc2[0]->kelem(idx) + gy * src2.s3_Vbc2[1]->kelem(idx) + gz * src2.s3_Vbc2[2]->kelem(idx);
                                const std::complex<double> div_press3 =
                                    gx * s3_press[0]->kelem(idx) + gy * s3_press[1]->kelem(idx) + gz * s3_press[2]->kelem(idx);

                                const std::complex<double> base3 = std::complex<double>(src2.s3_grav_base->kelem(idx));
                                const std::complex<double> S1_3 = om_fac * (base3 + cc * div_vbc1 + cc * cc * div_vbc2);
                                const std::complex<double> S3_3 = om_fac * (base3 + cb * div_vbc1 + cb * cb * div_vbc2) + div_press3;
                                const std::complex<double> S4_3 = std::complex<double>(s3_temp->kelem(idx));

                                const auto Gq = ft.eval_greens_quad(iq, lk);
                                for (int r = 0; r < 5; ++r)
                                {
                                    const std::complex<double> dY = Gq[r][1] * S1_3 + Gq[r][3] * S3_3 + Gq[r][4] * S4_3;
                                    Y_acc[r]->kelem(idx) += ccomplex_t(dY);
                                }

                                const auto gt_c = ft.eval_greens_trans(iq, lk, cosmo_species::dm);
                                const auto gt_b = ft.eval_greens_trans(iq, lk, cosmo_species::baryon);
                                for (int idim = 0; idim < 3; ++idim)
                                {
                                    const int ip = (idim + 1) % 3, ipp = (idim + 2) % 3;
                                    const std::complex<double> curl_vbc1 =
                                        gvec[ip] * std::complex<double>(s3_Vbc1[ipp]->kelem(idx)) -
                                        gvec[ipp] * std::complex<double>(s3_Vbc1[ip]->kelem(idx));
                                    const std::complex<double> curl_vbc2 =
                                        gvec[ip] * std::complex<double>(src2.s3_Vbc2[ipp]->kelem(idx)) -
                                        gvec[ipp] * std::complex<double>(src2.s3_Vbc2[ip]->kelem(idx));
                                    const std::complex<double> curl_press3 =
                                        gvec[ip] * std::complex<double>(s3_press[ipp]->kelem(idx)) -
                                        gvec[ipp] * std::complex<double>(s3_press[ip]->kelem(idx));
                                    const std::complex<double> csf = std::complex<double>(s3_Csf[idim]->kelem(idx));

                                    const std::complex<double> Sc_perp3 = (om_fac * (csf + cc * curl_vbc1 + cc * cc * curl_vbc2)) / k2;
                                    const std::complex<double> Sb_perp3 = (om_fac * (csf + cb * curl_vbc1 + cb * cb * curl_vbc2) + curl_press3) / k2;

                                    ft_A2c[idim]->kelem(idx) += ccomplex_t(gt_c.first * Sc_perp3);
                                    ft_A2vc[idim]->kelem(idx) += ccomplex_t(vfac_P_st * gt_c.second * Sc_perp3);
                                    ft_A2b[idim]->kelem(idx) += ccomplex_t(gt_b.first * Sb_perp3);
                                    ft_A2vb[idim]->kelem(idx) += ccomplex_t(vfac_P_st * gt_b.second * Sb_perp3);
                                }
                            }
                        }
                    }
                }
            }

            // 3rd-order molecular-weight x temperature cross term in delta_cs2 at a_start: delta_T^(2,L) * delta_mu_inv^(1)
            // Re-evaluated from wnoise on the fly without keeping ft_dmu_st alive across the quadrature loop (T7).
            if (keep_dmu_for_3lpt && dT2_start)
            {
                wnoise.FourierTransformForward();
                auto r_dT2 = pad_grid(*dT2_start);
                dT2_start.reset();
                auto r_dmu1 = pad_kfunc([&](size_t i, size_t j, size_t k) -> ccomplex_t {
                    const auto kvec = wnoise.get_k<real_t>(i, j, k);
                    const double kmod = kvec.norm();
                    if (kmod <= 0.0)
                        return ccomplex_t(0.0, 0.0);
                    const double mu = ft.direction_cosine(kvec[0], kvec[1], kvec[2]);
                    const auto ms = ft.eval_1lpt_start(ft.make_lookup(kmod, mu));
                    return wnoise.kelem(i, j, k) * ccomplex_t(ms.delta_cs2 - ms.delta_T);
                });
                const size_t nr = r_dT2->ntot_;
                #pragma omp parallel for
                for (size_t idx = 0; idx < nr; ++idx)
                    r_dT2->relem(idx) *= r_dmu1->relem(idx);
                r_dmu1.release();
                auto cross_T2_mu = scratch.checkout_k();
                PW.real_to_unpad_k(*r_dT2, op::assign_to(*cross_T2_mu));
                r_dT2.release();
                cross_T2_mu->zero_DC_mode();
                ft_delta_cs2.FourierTransformForward();
                cross_T2_mu->FourierTransformForward();
                #pragma omp parallel for
                for (size_t idx = 0; idx < ft_delta_cs2.ntot_; ++idx)
                    ft_delta_cs2[idx] += (*cross_T2_mu)[idx];
            }

            // Fold accumulated 2LPT / 3LPT potentials into ft_phi_*, ft_psi_v*, ft_delta_T, ft_delta_cs2
            ft_phi_c.FourierTransformForward();
            ft_phi_b.FourierTransformForward();
            ft_psi_vc.FourierTransformForward();
            ft_psi_vb.FourierTransformForward();
            ft_delta_T.FourierTransformForward();
            ft_delta_cs2.FourierTransformForward();

            #pragma omp parallel for
            for (size_t i = 0; i < wnoise.size(0); ++i)
            {
                for (size_t j = 0; j < wnoise.size(1); ++j)
                {
                    for (size_t k = 0; k < wnoise.size(2); ++k)
                    {
                        const size_t idx = wnoise.get_idx(i, j, k);
                        const double k2 = wnoise.get_k<real_t>(i, j, k).norm_squared();
                        if (k2 <= 0.0)
                            continue;
                        ft_phi_c.kelem(idx) += -Y_acc[0]->kelem(idx) / real_t(k2);
                        ft_psi_vc.kelem(idx) += real_t(vfac_P_st) * (-Y_acc[1]->kelem(idx)) / real_t(k2);
                        ft_phi_b.kelem(idx) += -Y_acc[2]->kelem(idx) / real_t(k2);
                        ft_psi_vb.kelem(idx) += real_t(vfac_P_st) * (-Y_acc[3]->kelem(idx)) / real_t(k2);
                        ft_delta_T.kelem(idx) += Y_acc[4]->kelem(idx);
                        ft_delta_cs2.kelem(idx) += Y_acc[4]->kelem(idx);
                    }
                }
            }
            for (int idim = 0; idim < 3; ++idim)
            {
                ft_A2c[idim]->zero_DC_mode();
                ft_A2b[idim]->zero_DC_mode();
                ft_A2vc[idim]->zero_DC_mode();
                ft_A2vb[idim]->zero_DC_mode();
            }
            ft_phi_c.zero_DC_mode();
            ft_phi_b.zero_DC_mode();
            ft_psi_vc.zero_DC_mode();
            ft_psi_vb.zero_DC_mode();
            ft_delta_T.zero_DC_mode();
            ft_delta_cs2.zero_DC_mode();

            music::ilog << std::setw(70) << std::setfill(' ') << std::right << "took : " << std::setw(8) << get_wtime() - wtime << "s" << std::endl;
        }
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
    if (LPTorder > 2 && !bDoBaryonFiniteTemp)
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
                const bool bSpeciesIndMass = bDoBaryons && (lattice_type != particle::lattice_glass) &&
                    (!bDoBaryonFiniteTemp || (the_cosmo_calc->baryon_thermo_lpt_.has_mass_perturbations() && ft_accum_1));

                if( !tmp.is_allocated() ) tmp.allocate();

                particle_lattice_generator_ptr = 
                std::make_unique<particle::lattice_generator<Grid_FFT<real_t>>>( lattice_type, secondary_lattice, the_output_plugin->has_64bit_reals(), the_output_plugin->has_64bit_ids(), 
                    bSpeciesIndMass, IDoffset, tmp, the_config );
            }

            // set the perturbed particle masses if we have baryons
            const bool bUsePerturbedMasses = bDoBaryons &&
                (!bDoBaryonFiniteTemp || (the_cosmo_calc->baryon_thermo_lpt_.has_mass_perturbations() && ft_accum_1)) &&
                (lattice_type != particle::lattice_glass || the_output_plugin->write_species_as(this_species) != output_type::particles);
            if( bUsePerturbedMasses && (the_output_plugin->write_species_as( this_species ) == output_type::particles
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
                if (bFTCoM) {
                    // full finite-T baryon-CDM density difference at z_start, no filter or projection.
                    // With streaming the amplitude is complex and depends on mu = k.V_bc / |k||V_bc|; the field is
                    // real because the solution at -mu is the complex conjugate of the one at +mu.
                    rho.assign_function_of_grids_kdep([&](auto k, auto wn) {
                        const auto &ftl = the_cosmo_calc->baryon_thermo_lpt_;
                        const double kmod = k.norm();
                        if (kmod <= 0.0) return ccomplex_t(0.0);
                        const auto ms = ftl.eval_1lpt_start(kmod, ftl.direction_cosine(k[0], k[1], k[2]));
                        return wn * ccomplex_t(ms.delta_b - ms.delta_c);
                    }, wnoise);
                } else if (bDoBaryonFiniteTemp) {
                    rho.assign_function_of_grids_kdep([&](auto k, auto wn) {
                        return wn * real_t(the_cosmo_calc->baryon_thermo_lpt_.eval_delta_bc_mass_amp(k.norm()));
                    }, wnoise);
                } else {
                    rho.assign_function_of_grids_kdep( [&]( auto k, auto wn ){
                        return wn * the_cosmo_calc->get_amplitude_delta_bc(k.norm(),bDoLinearBCcorr);
                    }, wnoise );
                }
                if( bLastSpecies && !bDoLinearBCcorr && !bDoBaryonFiniteTemp ){
                    wnoise.reset();
                }
                rho.zero_DC_mode();
                rho.FourierTransformBackward();

                if (bFTCoM) {
                    // the mass encoding is only valid while every particle mass stays positive
                    size_t n_nonpos = 0;
                    #pragma omp parallel for reduction(+ : n_nonpos)
                    for (size_t i = 0; i < rho.size(0); ++i)
                        for (size_t j = 0; j < rho.size(1); ++j)
                            for (size_t k = 0; k < rho.size(2); ++k)
                                n_nonpos += (1.0 + C_species * rho.relem(i, j, k) <= 0.0) ? 1 : 0;
                    #if defined(USE_MPI)
                    // every rank must take the same branch: the ones without bad cells would otherwise hang in set_masses
                    unsigned long long local_nonpos = static_cast<unsigned long long>(n_nonpos);
                    unsigned long long global_nonpos = 0;
                    MPI_Allreduce(&local_nonpos, &global_nonpos, 1, MPI_UNSIGNED_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
                    n_nonpos = static_cast<size_t>(global_nonpos);
                    #endif
                    if (n_nonpos > 0) {
                        throw std::runtime_error("BaryonFiniteTempCoMDisplacement: " + std::to_string(n_nonpos) +
                                                 " particles would get non-positive masses (delta_bc too large at this "
                                                 "resolution and starting redshift).");
                    }
                }
                rho.apply_function_r( [&]( auto prho ){
                    return (1.0 + C_species * prho) * Omega[this_species] * munit;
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
                    return std::sqrt( 1.0 + C_species * prho );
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
                if( bUseLegacyCold3LPT ){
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
                    bUseLegacyCold3LPT ? LPTorder : std::min(LPTorder, 2),
                    phi,
                    phi2,
                    phi3a,
                    phi3b,
                    A3,
                    tmp,
                    [&](int grad_dim, const std::array<size_t,3>& ijk) {
                        return lg.gradient(grad_dim, ijk);
                    });
            
                const bool has_ft_A2 = bDoBaryonFiniteTemp && !bFTHybrid && (LPTorder > 1) && (ft_accum_2 || ft_accum_3);

                // write out positions
                for( int idim=0; idim<3; ++idim ){
                    // cyclic rotations of indices
                    const int idimp = (idim+1)%3, idimpp = (idim+2)%3;
                    const real_t lunit = the_output_plugin->position_unit();
                    
                    tmp.FourierTransformForward(false);

                    // combine the various LPT potentials into one and take gradient
                    const auto *sp_phi = (this_species == cosmo_species::baryon) ? &ft_phi_b : &ft_phi_c;
                    const auto &sp_A2 = (this_species == cosmo_species::baryon) ? ft_A2b : ft_A2c;
                    if (bDoBaryonFiniteTemp) {
                        const_cast<Grid_FFT<real_t> *>(sp_phi)->FourierTransformForward();
                        if (has_ft_A2) {
                            sp_A2[0]->FourierTransformForward();
                            sp_A2[1]->FourierTransformForward();
                            sp_A2[2]->FourierTransformForward();
                        }
                    }

                    #pragma omp parallel for 
                    for (size_t i = 0; i < phi.size(0); ++i) {
                        for (size_t j = 0; j < phi.size(1); ++j) {
                            for (size_t k = 0; k < phi.size(2); ++k) {
                                size_t idx = phi.get_idx(i,j,k);
                                ccomplex_t phitot;
                                if( bCombinedPotentialsParticles || bCombinedPotentialsLagrangian ){
                                    phitot = phi2.kelem(idx);
                                }else{
                                    phitot = bDoBaryonFiniteTemp ? sp_phi->kelem(idx) : phi.kelem(idx);

                                    if( (!bDoBaryonFiniteTemp || bFTHybrid) && LPTorder > 1 ){
                                        phitot += phi2.kelem(idx);
                                    }

                                    if( bUseLegacyCold3LPT ){
                                        phitot += phi3a.kelem(idx);
                                        phitot += phi3b.kelem(idx);
                                    }
                                }

                                tmp.kelem(idx) = lg.gradient(idim,tmp.get_k3(i,j,k)) * phitot;

                                if (has_ft_A2) {
                                    tmp.kelem(idx) += lg.gradient(idimp, tmp.get_k3(i, j, k)) * sp_A2[idimpp]->kelem(idx)
                                                    - lg.gradient(idimpp, tmp.get_k3(i, j, k)) * sp_A2[idimp]->kelem(idx);
                                }

                                if( bUseLegacyCold3LPT ){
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

                    const auto *sp_psiv = (this_species == cosmo_species::baryon) ? &ft_psi_vb : &ft_psi_vc;
                    const auto &sp_A2v = (this_species == cosmo_species::baryon) ? ft_A2vb : ft_A2vc;
                    if (bDoBaryonFiniteTemp) {
                        const_cast<Grid_FFT<real_t> *>(sp_psiv)->FourierTransformForward();
                        if (has_ft_A2) {
                            sp_A2v[0]->FourierTransformForward();
                            sp_A2v[1]->FourierTransformForward();
                            sp_A2v[2]->FourierTransformForward();
                        }
                    }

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
                                    phitot_v = bDoBaryonFiniteTemp ? sp_psiv->kelem(idx) : (vfac1 * phi.kelem(idx));

                                    if( (!bDoBaryonFiniteTemp || bFTHybrid) && LPTorder > 1 ){
                                        phitot_v += vfac2 * phi2.kelem(idx);
                                    }

                                    if( bUseLegacyCold3LPT ){
                                        phitot_v += vfac3a * phi3a.kelem(idx) + vfac3b * phi3b.kelem(idx);
                                    }
                                }
                                
                                tmp.kelem(idx) = lg.gradient(idim,tmp.get_k3(i,j,k)) * phitot_v;

                                if (has_ft_A2) {
                                    tmp.kelem(idx) += lg.gradient(idimp, tmp.get_k3(i, j, k)) * sp_A2v[idimpp]->kelem(idx)
                                                    - lg.gradient(idimpp, tmp.get_k3(i, j, k)) * sp_A2v[idimp]->kelem(idx);
                                }
                                
                                if( bUseLegacyCold3LPT ){
                                    tmp.kelem(idx) += vfac3c * (lg.gradient(idimp,tmp.get_k3(i,j,k)) * A3[idimpp]->kelem(idx) - lg.gradient(idimpp,tmp.get_k3(i,j,k)) * A3[idimp]->kelem(idx));
                                }

                                // if multi-species (legacy cold mode), add vbc component backwards
                                if( !bDoBaryonFiniteTemp && (bDoBaryons & bDoLinearBCcorr) ){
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

                    // Add homogeneous CoM-conserving bulk streaming velocity in real space when active
                    // (omitted when outputting an isolated perturbation order via BaryonLPTIsolateOrder != 0)
                    if (bDoBaryonFiniteTemp && (ft_isolate_order == 0) &&
                        the_cosmo_calc->baryon_thermo_lpt_.has_streaming()) {
                        const auto vbulk = the_cosmo_calc->baryon_thermo_lpt_.species_bulk_vel_start_kms(this_species);
                        const real_t vshift = real_t(vbulk[idim]) * (vunit / boxlen);
                        tmp.apply_function_r([vshift](auto v) { return v + vshift; });
                    }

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
                    if (!bDoBaryonFiniteTemp) // the finite-T density field output below still reads it
                        wnoise.reset();
                }

                // Set spatially varying baryon internal energy & sound speed when finite-temperature LPT is active
                if (bDoBaryonFiniteTemp && this_species == cosmo_species::baryon)
                {
                    const auto &ft = the_cosmo_calc->baryon_thermo_lpt_;
                    Grid_FFT<real_t> u_grid({ngrid, ngrid, ngrid}, {boxlen, boxlen, boxlen});
                    Grid_FFT<real_t> cs_grid({ngrid, ngrid, ngrid}, {boxlen, boxlen, boxlen});
                    Grid_FFT<real_t> T_grid({ngrid, ngrid, ngrid}, {boxlen, boxlen, boxlen});

                    ft_delta_T.FourierTransformBackward();
                    ft_delta_cs2.FourierTransformBackward();

                    const real_t T0 = real_t(ft.Tb_start_K());
                    const real_t u0 = real_t(ft.u_start_kms2());
                    const real_t cs0 = real_t(ft.cs_ad_start_kms());

                    T_grid.FourierTransformBackward(false);
                    u_grid.FourierTransformBackward(false);
                    cs_grid.FourierTransformBackward(false);

                    const bool clamp_thermo = (ft_isolate_order == 0);
                    T_grid.assign_function_of_grids_r([T0, clamp_thermo](real_t dT) {
                        const real_t fac = real_t(1.0) + dT;
                        return T0 * (clamp_thermo ? std::max(real_t(0.05), fac) : fac);
                    }, ft_delta_T);
                    u_grid.assign_function_of_grids_r([u0, clamp_thermo](real_t dcs2) {
                        const real_t fac = real_t(1.0) + dcs2;
                        return u0 * (clamp_thermo ? std::max(real_t(0.05), fac) : fac);
                    }, ft_delta_cs2);
                    cs_grid.assign_function_of_grids_r([cs0, clamp_thermo](real_t dcs2) {
                        const real_t fac = real_t(1.0) + dcs2;
                        return cs0 * std::sqrt(std::max(clamp_thermo ? real_t(0.05) : real_t(0.0), fac));
                    }, ft_delta_cs2);

                    // The outputs clamp 1 + delta_cs2 at 0.05; report global clamped count across all MPI ranks (A9)
                    if (clamp_thermo) {
                        size_t n_clamped = 0;
                        #pragma omp parallel for reduction(+ : n_clamped)
                        for (size_t i = 0; i < ft_delta_cs2.size(0); ++i)
                            for (size_t j = 0; j < ft_delta_cs2.size(1); ++j)
                                for (size_t k = 0; k < ft_delta_cs2.size(2); ++k)
                                    n_clamped += (real_t(1.0) + ft_delta_cs2.relem(i, j, k) < real_t(0.05)) ? 1 : 0;
                        #if defined(USE_MPI)
                        unsigned long long local_clamped = static_cast<unsigned long long>(n_clamped);
                        unsigned long long global_clamped = 0;
                        MPI_Allreduce(&local_clamped, &global_clamped, 1, MPI_UNSIGNED_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
                        n_clamped = static_cast<size_t>(global_clamped);
                        #endif
                        if (n_clamped > 0) {
                            music::wlog << n_clamped << " cells globally have 1 + delta_cs2 < 0.05; "
                                        << "their internal energy was clamped to 5% of the mean." << std::endl;
                        }
                    }

                    const auto mean_T = T_grid.mean();
                    const auto std_T = T_grid.std();
                    const auto mean_cs = cs_grid.mean();
                    const auto std_cs = cs_grid.std();
                    music::ilog << "Baryon Temperature : mean = " << mean_T << " K ; fractional RMS = "
                                << (std_T / mean_T * 100.0) << "%" << std::endl;
                    music::ilog << "Baryon Sound Speed : mean = " << mean_cs << " km/s ; fractional RMS = "
                                << (std_cs / mean_cs * 100.0) << "%" << std::endl;

                    if (the_output_plugin->write_species_as(this_species) == output_type::particles)
                    {
                        if (lattice_type == particle::lattice_glass)
                        {
                            ft_delta_cs2.FourierTransformForward();
                            ft_delta_cs2.apply_function_k_dep([&](auto x, auto k) { return x * interp->compensation_kernel(k); });
                            ft_delta_cs2.FourierTransformBackward();
                        }
                        particle_lattice_generator_ptr->set_thermo(
                            lattice_type, shifted_lattice, the_output_plugin->has_64bit_reals(), ft_delta_cs2, u0, cs0);
                    }
                    else if (the_output_plugin->write_species_as(this_species) == output_type::field_lagrangian)
                    {
                        the_output_plugin->write_grid_data(T_grid, this_species, fluid_component::temperature);
                        the_output_plugin->write_grid_data(u_grid, this_species, fluid_component::internal_energy);
                        the_output_plugin->write_grid_data(cs_grid, this_species, fluid_component::sound_speed);
                    }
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
                    if (bDoBaryonFiniteTemp)
                    {
                        wnoise.FourierTransformForward();
                        tmp.FourierTransformForward(false);
                        #pragma omp parallel for
                        for (size_t i = 0; i < wnoise.size(0); ++i)
                        {
                            for (size_t j = 0; j < wnoise.size(1); ++j)
                            {
                                for (size_t k = 0; k < wnoise.size(2); ++k)
                                {
                                    const size_t idx = wnoise.get_idx(i, j, k);
                                    const auto kvec = wnoise.get_k<real_t>(i, j, k);
                                    const double kmod = kvec.norm();
                                    const double mu = the_cosmo_calc->baryon_thermo_lpt_.direction_cosine(kvec[0], kvec[1], kvec[2]);
                                    const auto ms = the_cosmo_calc->baryon_thermo_lpt_.eval_1lpt_start(kmod, mu);
                                    const auto d_amp = (this_species == cosmo_species::baryon) ? ms.delta_b : ms.delta_c;
                                    tmp.kelem(idx) = wnoise.kelem(idx) * ccomplex_t(d_amp);
                                }
                            }
                        }
                        tmp.zero_DC_mode();
                        tmp.Write_PowerSpectrum(this_species == cosmo_species::baryon
                                                    ? "input_powerspec_sampled_SPT_baryon.txt"
                                                    : "input_powerspec_sampled_SPT.txt");
                        tmp.FourierTransformBackward();
                        the_output_plugin->write_grid_data(tmp, this_species, fluid_component::density);
                    }
                    else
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

        }
        
        music::ilog << music::HRULE << std::endl;
        
    }
    return 0;
}


} // end namespace ic_generator
