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

// Code shared by the Gadget-like HDF5 output plugins (gadget_hdf5, AREPO,
// pkdgrav3_hdf5, SWIFT).
#pragma once
#ifdef USE_HDF5
#include <algorithm>
#include <string>
#include <vector>

#include <general.hh>
#include <config_file.hh>
#include <output_plugin.hh>
#include <particle_container.hh>
#include "HDF_IO.hh"

template <typename T>
std::vector<T> from_6array(const T *a)
{
  return std::vector<T>{{a[0], a[1], a[2], a[3], a[4], a[5]}};
}

template <typename T>
std::vector<T> from_value(const T a)
{
  return std::vector<T>{{a}};
}

//! Gadget particle type of a species: 0 baryons, 1 dark matter, 3 neutrinos
inline int gadget_species_idx(const cosmo_species &s)
{
  switch (s)
  {
  case cosmo_species::dm:
    return 1;
  case cosmo_species::baryon:
    return 0;
  case cosmo_species::neutrino:
    return 3;
  }
  return -1;
}

//! Write group PartType<sid> with Coordinates, Velocities, ParticleIDs and, if the particles have
//! individual masses, Masses. The positions are wrapped into [0, boxlength).
inline void write_gadget_particles(const std::string &fname, int sid, const particle::container &pc,
                                   double boxlength, bool b64reals, bool b64ids)
{
  const std::string grp = std::string("PartType") + std::to_string(sid);
  HDFCreateGroup(fname, grp);

  if (b64reals)
  {
    HDFWriteDatasetVector(fname, grp + "/Coordinates", wrap_periodic_positions(pc.positions64_, boxlength));
    HDFWriteDatasetVector(fname, grp + "/Velocities", pc.velocities64_);
  }
  else
  {
    HDFWriteDatasetVector(fname, grp + "/Coordinates", wrap_periodic_positions(pc.positions32_, boxlength));
    HDFWriteDatasetVector(fname, grp + "/Velocities", pc.velocities32_);
  }

  if (b64ids)
    HDFWriteDataset(fname, grp + "/ParticleIDs", pc.ids64_);
  else
    HDFWriteDataset(fname, grp + "/ParticleIDs", pc.ids32_);

  if (pc.bhas_individual_masses_)
  {
    if (b64reals)
      HDFWriteDataset(fname, grp + "/Masses", pc.mass64_);
    else
      HDFWriteDataset(fname, grp + "/Masses", pc.mass32_);
  }
}

//! Write group ICs_parameters to file fname: code version, build options and the main config choices
inline void write_ics_parameters(const config_file &cf, const std::string &fname)
{
  // LPTorder defaults to 100 (all orders), the highest order implemented is 3
  int order = std::min(cf.get_value_safe<int>("setup", "LPTorder", 100), 3);
  std::string load = cf.get_value_safe<std::string>("setup", "ParticleLoad", "sc");
  std::string tf = cf.get_value<std::string>("cosmology", "transfer");
  std::string cosmo_set = cf.get_value_safe<std::string>("cosmology", "ParameterSet", "none");
  std::string rng = cf.get_value<std::string>("random", "generator");
  int do_fixing = cf.get_value_safe<bool>("setup", "DoFixing", false);
  int do_invert = cf.get_value_safe<bool>("setup", "DoInversion", false);
  int do_baryons = cf.get_value_safe<bool>("setup", "DoBaryons", false);
  int do_baryonsVrel = cf.get_value_safe<bool>("setup", "DoBaryonVrel", false);
  int L = cf.get_value<int>("setup", "GridRes");

  HDFCreateGroup(fname, "ICs_parameters");
  HDFWriteGroupAttribute(fname, "ICs_parameters", "Code", std::string("MUSIC2 - monofonIC"));
  HDFWriteGroupAttribute(fname, "ICs_parameters", "Git Revision", std::string(GIT_REV));
  HDFWriteGroupAttribute(fname, "ICs_parameters", "Git Tag", std::string(GIT_TAG));
  HDFWriteGroupAttribute(fname, "ICs_parameters", "Git Branch", std::string(GIT_BRANCH));
  HDFWriteGroupAttribute(fname, "ICs_parameters", "Precision", std::string(CMAKE_PRECISION_STR));
  HDFWriteGroupAttribute(fname, "ICs_parameters", "Convolutions", std::string(CMAKE_CONVOLVER_STR));
  HDFWriteGroupAttribute(fname, "ICs_parameters", "PLT", std::string(CMAKE_PLT_STR));
  HDFWriteGroupAttribute(fname, "ICs_parameters", "LPT Order", order);
  HDFWriteGroupAttribute(fname, "ICs_parameters", "Particle Load", load);
  HDFWriteGroupAttribute(fname, "ICs_parameters", "Transfer Function", tf);
  HDFWriteGroupAttribute(fname, "ICs_parameters", "Cosmology Parameter Set", cosmo_set);
  HDFWriteGroupAttribute(fname, "ICs_parameters", "Random Generator", rng);
  HDFWriteGroupAttribute(fname, "ICs_parameters", "Mode Fixing", do_fixing);
  HDFWriteGroupAttribute(fname, "ICs_parameters", "Mode inversion", do_invert);
  HDFWriteGroupAttribute(fname, "ICs_parameters", "Baryons", do_baryons);
  HDFWriteGroupAttribute(fname, "ICs_parameters", "Baryons Relative Velocity", do_baryonsVrel);
  HDFWriteGroupAttribute(fname, "ICs_parameters", "Grid Resolution", L);

  // only CLASS back-scales from a target redshift
  if (tf == "CLASS")
  {
    double ztarget = cf.get_value_safe<double>("cosmology", "ztarget", 0.0);
    HDFWriteGroupAttribute(fname, "ICs_parameters", "Target Redshift", ztarget);
  }
  // PANPHASIA's phases are set by its descriptor
  if (rng == "PANPHASIA")
  {
    std::string desc = cf.get_value_safe<std::string>("random", "descriptor", "");
    if (!desc.empty())
      HDFWriteGroupAttribute(fname, "ICs_parameters", "Descriptor", desc);
  }
}

#endif // USE_HDF5
