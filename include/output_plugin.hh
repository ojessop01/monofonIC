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

#include <string>
#include <cstring>
#include <cstdlib>
#include <cmath>
#include <stdexcept>
#include <map>

#include <particle_container.hh>
#include <general.hh>
#include <grid_fft.hh>
#include <config_file.hh>
#include <cosmology_calculator.hh>

enum class output_type {particles,field_lagrangian,field_eulerian};

/*!
 * @brief Log a fatal output error and stop all MPI tasks.
 *
 * For errors that only some tasks see, or that occur in a destructor (which must not throw):
 * an exception there would leave the other tasks waiting in a collective call or terminate the run
 * without a message.
 */
[[noreturn]] inline void output_fatal_error( const std::string &msg )
{
	music::elog << "Output failed: " << msg << std::endl;
#if defined(USE_MPI)
	MPI_Abort( MPI_COMM_WORLD, 1 );
#endif
	std::exit(1);
}

/*!
 * @brief Periodically wrap a coordinate into [0, L) at the precision T stored in the file.
 *
 * The wrapped value is rounded to T before the upper edge is checked, so a value that rounds
 * to L is mapped to 0. Throws for non-finite coordinates.
 */
template <typename T>
inline T wrap_periodic( double x, double L )
{
	if( !std::isfinite(x) )
		throw std::runtime_error("non-finite particle position in output");
	double y = std::fmod(x, L);
	if( y < 0.0 )
		y += L;
	const T yt = static_cast<T>(y);
	return (yt < static_cast<T>(L)) ? yt : T(0);
}

//! Copy of the positions wrapped into [0, L) with wrap_periodic.
template <typename T>
inline std::vector<T> wrap_periodic_positions( const std::vector<T> &pos, double L )
{
	std::vector<T> wrapped( pos.size() );
	for( size_t i = 0; i < pos.size(); ++i )
		wrapped[i] = wrap_periodic<T>( pos[i], L );
	return wrapped;
}

/*!
 * @brief Name of the file written by this task when every MPI task writes its own file.
 *
 * Returns "<base>.<ext>" for one task and "<base>.<rank>.<ext>" for several, where <ext> is the
 * extension of fname ("hdf5" if the file name has none; dots in directory names are ignored).
 */
inline std::string per_task_file_name( const std::string &fname, int rank, int ntasks )
{
	const std::string::size_type slash = fname.find_last_of('/');
	const std::string::size_type dot = fname.find_last_of('.');
	const bool has_ext = (dot != std::string::npos) && (slash == std::string::npos || dot > slash);
	std::string name = has_ext ? fname.substr(0, dot) : fname;
	if( ntasks > 1 )
		name += "." + std::to_string(rank);
	return name + "." + (has_ext ? fname.substr(dot + 1) : std::string("hdf5"));
}


class output_plugin
{
protected:
	//! reference to the config_file object that holds all configuration options
	config_file &cf_;

	//! reference to the cosmology calculator object that does all things cosmological
	std::unique_ptr<cosmology::calculator> &pcc_;

	//! output file or directory name
	std::string fname_;

	//! name of the output interface
	std::string interface_name_;
public:
	//! constructor
	output_plugin(config_file &cf, std::unique_ptr<cosmology::calculator>& pcc, std::string interface_name )
		: cf_(cf), pcc_(pcc), interface_name_(interface_name)
	{
		fname_ = cf_.get_value<std::string>("output", "filename");
	}

	//! virtual destructor
	virtual ~output_plugin(){}

	//! routine to write particle data for a species
	virtual void write_particle_data(const particle::container &pc, const cosmo_species &s, double Omega_species ) {};

	//! routine to write gridded fluid component data for a species
	virtual void write_grid_data(const Grid_FFT<real_t> &g, const cosmo_species &s, const fluid_component &c ) {};

	//! routine to query whether species is written as grid data
	virtual output_type write_species_as ( const cosmo_species &s ) const = 0;

	//! routine to query whether species is written as grid data
	// virtual bool write_species_as_grid( const cosmo_species &s ) = 0;

	//! routine to query whether species is written as particle data
	// virtual bool write_species_as_particles( const cosmo_species &s ){ return !write_species_as_grid(s); }

	//! query if output wants 64bit precision for real values
	virtual bool has_64bit_reals() const = 0;

	//! query if output wants 64bit precision for integer values
	virtual bool has_64bit_ids() const = 0;
	
	//! routine to return a multiplicative factor that contains the desired position units for the output
	virtual real_t position_unit() const = 0;

	//! routine to return a multiplicative factor that contains the desired velocity units for the output
	virtual real_t velocity_unit() const = 0;

	//! routine to return a multiplicative factor that contains critical density * box volume in desired mass units for output
	virtual real_t mass_unit() const = 0;
};

/*!
 * @brief implements abstract factory design pattern for output plug-ins
 */
struct output_plugin_creator
{
	//! create an instance of a plug-in
	virtual std::unique_ptr<output_plugin> create(config_file &cf, std::unique_ptr<cosmology::calculator>& pcc) const = 0;

	//! destroy an instance of a plug-in
	virtual ~output_plugin_creator() {}
};

//! maps the name of a plug-in to a pointer of the factory pattern
std::map<std::string, output_plugin_creator *> &get_output_plugin_map();

//! print a list of all registered output plug-ins
void print_output_plugins();

/*!
 * @brief concrete factory pattern for output plug-ins
 */
template <class Derived>
struct output_plugin_creator_concrete : public output_plugin_creator
{
	//! register the plug-in by its name
	output_plugin_creator_concrete(const std::string &plugin_name)
	{
		get_output_plugin_map()[plugin_name] = this;
	}

	//! create an instance of the plug-in
	std::unique_ptr<output_plugin> create(config_file &cf, std::unique_ptr<cosmology::calculator>& pcc) const
	{
		return std::make_unique<Derived>(cf,pcc); // Derived( cf );
	}
};

//! failsafe version to select the output plug-in
std::unique_ptr<output_plugin> select_output_plugin(config_file &cf, std::unique_ptr<cosmology::calculator>& pcc);

