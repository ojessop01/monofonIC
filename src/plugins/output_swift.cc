// This file is part of monofonIC (MUSIC2)
// A software package to generate ICs for cosmological simulations
// Copyright (C) 2020 by Oliver Hahn & Michael Buehlmann (this file)
//		 2026 by Matthieu Schaller (this file)
//		 2026 by Will Roper (this file)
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
#ifdef USE_HDF5
#include "HDF_IO.hh"
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <output_plugin.hh>
#include <output_hdf5_common.hh>
#include <set>
#include <sstream>
#include <utility>
#include <vector>

#if defined(USE_CLASS)
// CLASS version information, recorded in the ICs metadata
extern "C" {
extern const char *CLASS_GIT_REV;
extern const char *CLASS_GIT_TAG;
}
#endif

/**
 * @brief Signed 64-bit type used for cell counts and particle offsets.
 *
 * This is deliberately long long, rather than int64_t: HDF_IO's GetDataType<>
 * dispatches on typeid and recognises long long, while int64_t is a different
 * type on some supported platforms.
 */
using swift_count_t = long long;

/** @brief Struct to track a contiguous section of a particle dataset written by
 * one MPI rank. */
struct swift_write_range {
  //! First particle index in the global dataset.
  hsize_t file_start;

  //! Number of particles in the section.
  hsize_t length;
};

//! Convert a seven-element particle-type array to an HDF5 attribute.
template <typename T> std::vector<T> from_7array(const std::array<T, 7> &a) {
  return std::vector<T>{{a[0], a[1], a[2], a[3], a[4], a[5], a[6]}};
}

/**
 * @brief Write one SWIFT-compatible HDF5 initial-conditions file.
 *
 * Particles are stored in SWIFT top-level-cell order to both reduce the
 * movement of data during the initial redistribute of particles but also enable
 * the use of SWIFT tools such as swiftsimio on IC files generated with
 * Monofonic.
 *
 * With parallel HDF5, every rank opens the shared file collectively and writes
 * a union of hyperslabs. With serial HDF5, ranks use the same layout but take
 * turns opening and writing the file. Rank zero creates datasets and metadata
 * in both modes.
 */
class swift_output_plugin : public output_plugin {

protected:
  //! Number of MPI ranks, or one without MPI.
  int num_ranks_;

  //! Rank in MPI_COMM_WORLD, or zero without MPI.
  int this_rank_;

  //! Position conversion factor to Mpc; also the box side length in Mpc.
  real_t lunit_;

  //! Velocity conversion factor to km/s.
  real_t vunit_;

  //! Mass conversion factor to 1e10 solar masses.
  real_t munit_;

  //! Initial scale factor.
  real_t astart_;

  //! Initial redshift.
  real_t zstart_;

  //! Whether particle IDs are stored as 64-bit integers.
  bool blongids_;

  //! Whether gas particle fields are required.
  bool bdobaryons_;

  //! Number of top-level cells along each dimension.
  size_t cdim_;

  //! Total number of top-level cells (cdim_^3).
  size_t ncells_;

  //! Top-level cell side length in Mpc.
  double cell_width_;

  //! Inverse top-level cell width, matching SWIFT iwidth.
  double iwidth_;

  //! Particle counts in this output file.
  std::array<uint64_t, 7> npart_;

  //! Low words of global particle counts.
  std::array<uint32_t, 7> npartTotal_;

  //! High words of global counts.
  std::array<uint32_t, 7> npartTotalHighWord_;

  //! Initial gas internal energy per unit mass in (km/s)^2 (physical).
  double internal_energy_;

  //! Initial gas smoothing length in Mpc (comoving).
  double smoothing_length_;

  //! Initial gas temperature over the mean molecular weight, in K.
  double gas_temperature_over_mu_;

  //! Mean particle mass of each particle type, for the ICs metadata.
  std::array<double, 7> mean_particle_mass_;

public:
  /**
   * @brief Initialise units, cell geometry, and rank-independent metadata.
   *
   * Rank zero creates the file and writes /Units, /Code and the
   * species-independent part of /Cells. [output] top_level_cells (default 32)
   * must be in [1, 1290], so that cdim^3 fits the int32 'nr_cells' attribute
   * and the int MPI counts of the cell count reductions.
   */
  explicit swift_output_plugin(config_file &cf,
                               std::unique_ptr<cosmology::calculator> &pcc)
      : output_plugin(cf, pcc, "SWIFT") {

    // Rank info is filled in below under MPI
    this_rank_ = 0;
    num_ranks_ = 1;

    // Critical density in h^2 1e10 M_sol / Mpc^3, using SWIFT's internal
    // physical constants
    const double rhoc = 27.7536609198;

    // Cosmology and box size from the configuration
    const real_t hubble_param = pcc->cosmo_param_["h"];
    zstart_ = cf_.get_value<double>("setup", "zstart");
    astart_ = 1.0 / (1.0 + zstart_);
    const real_t boxsize = cf_.get_value<double>("setup", "BoxLength");

    // Conversion factors to the output units: Mpc (no h), km/s and
    // 1e10 M_sol
    lunit_ = boxsize / hubble_param;
    vunit_ = boxsize;
    munit_ = rhoc * std::pow(boxsize, 3) / hubble_param;

    // Output options
    blongids_ = cf_.get_value_safe<bool>("output", "UseLongids", true);
    bdobaryons_ = cf_.get_value_safe<bool>("setup", "DoBaryons", false);

    // SWIFT top-level cell grid
    cdim_ = cf_.get_value_safe<size_t>("output", "top_level_cells", 32);

    // Validate the grid. cdim^3 has to fit both the int32 'nr_cells'
    // attribute and the int MPI counts used for the per-cell count reductions,
    // and 1290^3 is the largest cube below INT_MAX
    if (cdim_ == 0) {
      throw std::runtime_error(
          "SWIFT output: 'top_level_cells' must be larger than zero.");
    }
    if (cdim_ > 1290) {
      throw std::runtime_error("SWIFT output: 'top_level_cells' must not "
                               "exceed 1290 (cell count overflow).");
    }

    // Derived cell geometry
    ncells_ = cdim_ * cdim_ * cdim_;
    cell_width_ = lunit_ / double(cdim_);
    iwidth_ = double(cdim_) / lunit_;

    // Particle counts and masses are filled in per species as they are
    // written
    for (int i = 0; i < 7; ++i) {
      npart_[i] = 0;
      npartTotal_[i] = 0;
      npartTotalHighWord_[i] = 0;
      mean_particle_mass_[i] = 0.0;
    }

#ifdef USE_MPI
    MPI_Comm_rank(MPI_COMM_WORLD, &this_rank_);
    MPI_Comm_size(MPI_COMM_WORLD, &num_ranks_);
#endif

    // Gas needs an initial internal energy and smoothing length
    if (bdobaryons_) {

      const double gamma =
          cf_.get_value_safe<double>("cosmology", "gamma", 5.0 / 3.0);
      const double YHe = pcc_->cosmo_param_["YHe"];
      const double omegab = pcc_->cosmo_param_["Omega_b"];
      const double Tcmb0 = pcc_->cosmo_param_["Tcmb"];

      // Gas temperature follows the CMB until thermal decoupling at adec and
      // then cools adiabatically as a^-2. The internal energy is
      // k_B T / (mu m_p (gamma - 1)), using SWIFT's cgs values of k_B and m_p
      // (physical_constants_cgs.h), converted from (cm/s)^2 to (km/s)^2. SWIFT
      // reads IC internal energies as physical
      if (pcc_->baryon_thermo_lpt_.is_initialized()) {
        internal_energy_ = pcc_->baryon_thermo_lpt_.u_start_kms2();
        gas_temperature_over_mu_ =
            pcc_->baryon_thermo_lpt_.Tb_start_K() / pcc_->baryon_thermo_lpt_.mu_start();
      } else {
        const double npol = (fabs(1.0 - gamma) > 1e-7) ? 1.0 / (gamma - 1.) : 1.0;
        const double unitv = 1e5;
        const double adec =
            1.0 / (160. * std::pow(omegab * hubble_param * hubble_param / 0.022,
                                   2.0 / 5.0));
        const double Tini =
            astart_ < adec ? Tcmb0 / astart_ : Tcmb0 / astart_ / astart_ * adec;
        const double mu =
            (Tini > 1.e4) ? 4.0 / (8. - 5. * YHe) : 4.0 / (1. + 3. * (1. - YHe));
        const double k_B = 1.380649e-16;
        const double m_p = 1.67262192369e-24;
        internal_energy_ = k_B / m_p * Tini * npol / mu / unitv / unitv;
        gas_temperature_over_mu_ = Tini / mu;
      }

      // SWIFT requires a SmoothingLength field in gas ICs but recomputes h in
      // its first density loop, so the grid spacing is only an initial guess.
      // bcc and fcc loads have a smaller mean particle separation
      smoothing_length_ = lunit_ / cf_.get_value<double>("setup", "GridRes");
    }

    music::ilog.Print("SWIFT : sorting particles into %zu^3 top-level cells of "
                      "width %.4g Mpc",
                      cdim_, cell_width_);

    // Only rank 0 creates the file and writes the run metadata
    if (this_rank_ != 0) {
      return;
    }

    // Create the output file, replacing any existing one
    HDFCreateFile(fname_);

    // Units group, using the physical constants assumed internally by SWIFT:
    // 1e10 Msun in g, 1 Mpc in cm, a time unit giving 1 km/s velocities,
    // 1 Ampere and 1 Kelvin. Values are written as 1-element arrays, the
    // shape SWIFT uses and swiftsimio expects
    HDFCreateGroup(fname_, "Units");
    HDFWriteGroupAttribute(fname_, "Units", "Unit mass in cgs (U_M)",
                           from_value<double>(1.98841e43));
    HDFWriteGroupAttribute(fname_, "Units", "Unit length in cgs (U_L)",
                           from_value<double>(3.08567758149e24));
    HDFWriteGroupAttribute(fname_, "Units", "Unit time in cgs (U_t)",
                           from_value<double>(3.08567758149e19));
    HDFWriteGroupAttribute(fname_, "Units", "Unit current in cgs (U_I)",
                           from_value<double>(1.0));
    HDFWriteGroupAttribute(fname_, "Units", "Unit temperature in cgs (U_T)",
                           from_value<double>(1.0));

    // swiftsimio identifies SWIFT files through this group
    HDFCreateGroup(fname_, "Code");
    HDFWriteGroupAttribute(fname_, "Code", "Code", std::string("SWIFT"));

    this->write_common_cell_metadata();
  }

  /**
   * @brief Finalise the IC file: rank zero writes /ICs_parameters and /Header,
   * which need the particle counts of every species.
   *
   * Skipped during exception unwinding, so that a partially written file is
   * not presented as complete.
   */
  ~swift_output_plugin() {
    if (!std::uncaught_exceptions()) {
      if (this_rank_ == 0) {

        // Record everything needed to reproduce these ICs; SWIFT copies this
        // group into every snapshot
        this->write_ics_metadata();

        // Write Standard Gadget / SWIFT hdf5 header
        HDFCreateGroup(fname_, "Header");

        // BoxSize is in Mpc, not Mpc/h for SWIFT
        HDFWriteGroupAttribute(fname_, "Header", "BoxSize",
                               std::vector<double>(3, lunit_));

        // Now we can write the particle counts and masses, because we have them
        HDFWriteGroupAttribute(fname_, "Header", "NumPart_Total",
                               from_7array<unsigned>(npartTotal_));
        HDFWriteGroupAttribute(fname_, "Header", "NumPart_Total_HighWord",
                               from_7array<unsigned>(npartTotalHighWord_));
        HDFWriteGroupAttribute(fname_, "Header", "NumPart_ThisFile",
                               from_7array<uint64_t>(npart_));
        // Masses are always written per particle, so the mass table is zero
        HDFWriteGroupAttribute(fname_, "Header", "MassTable",
                               std::vector<double>(7, 0.0));

        // Cosmological parameters and initial time
        HDFWriteGroupAttribute(fname_, "Header", "Scale-factor",
                               from_value<double>(astart_));
        HDFWriteGroupAttribute(fname_, "Header", "Time",
                               from_value<double>(astart_));
        HDFWriteGroupAttribute(fname_, "Header", "Redshift",
                               from_value<double>(zstart_));

        HDFWriteGroupAttribute(fname_, "Header", "Flag_Entropy_ICs",
                               from_value<int>(0));
        HDFWriteGroupAttribute(fname_, "Header", "Dimension",
                               from_value<int>(3));

        // SWIFT output is always a single file
        HDFWriteGroupAttribute(fname_, "Header", "NumFilesPerSnapshot",
                               from_value<int>(1));

        // Report the finished file and how SWIFT should read it
        music::ilog << "Done writing SWIFT IC file to " << fname_ << std::endl;
        music::ilog << "Note that the IC file does not contain any h-factors "
                       "nor any extra sqrt(a)-factors for the velocities"
                    << std::endl;
        music::ilog
            << "The SWIFT parameters 'InitialConditions:cleanup_h_factors' and "
               "'InitialConditions:cleanup_velocity_factors' should hence "
               "*NOT* be set!"
            << std::endl;
      }
    }
  }

  output_type write_species_as(const cosmo_species &) const {
    return output_type::particles;
  }

  real_t position_unit() const { return lunit_; }

  real_t velocity_unit() const { return vunit_; }

  real_t mass_unit() const { return munit_; }

  // SWIFT expects double-precision IC data, so particle data are always
  // written as doubles, whatever precision monofonIC was built with
  bool has_64bit_reals() const { return true; }

  bool has_64bit_ids() const { return blongids_; }

  //! Gadget/SWIFT particle-type index of a species, or -1 if unsupported.
  int get_species_idx(const cosmo_species &s) const {
    switch (s) {
    case cosmo_species::dm:
      return 1;
    case cosmo_species::baryon:
      return 0;
    case cosmo_species::neutrino:
      return 6;
    }
    return -1;
  }

protected:
  //! Synchronise all ranks; a no-op in non-MPI builds.
  inline void barrier() const {
#ifdef USE_MPI
    MPI_Barrier(MPI_COMM_WORLD);
#endif
  }

  //! Periodically wrap a coordinate into [0, lunit_). Roundoff onto the upper
  //! edge maps to zero, so every particle lies in the cell it is sorted into.
  inline double wrap_coord(double x) const {
    double y = std::fmod(x, lunit_);
    if (y < 0.0) {
      y += lunit_;
    }
    if (!(y < lunit_)) {
      return 0.0;
    }
    return y;
  }

  //! SWIFT's flattened top-level-cell index (z fastest, as cell_getid in
  //! SWIFT) of a wrapped position; the clamp guards against roundoff.
  inline size_t cell_getid(const double x[3]) const {
    size_t ijk[3];
    for (int d = 0; d < 3; ++d) {
      const size_t i = (size_t)(x[d] * iwidth_);
      ijk[d] = (i >= cdim_) ? cdim_ - 1 : i;
    }
    return ijk[2] + cdim_ * (ijk[1] + cdim_ * ijk[0]);
  }

  //! Copy a field with @p width values per particle into cell order,
  //! out[i] = src[perm[i]].
  template <typename T>
  static std::vector<T> apply_cell_order(const std::vector<T> &src,
                                         const std::vector<size_t> &perm,
                                         size_t width) {
    std::vector<T> out(perm.size() * width);
    for (size_t i = 0; i < perm.size(); ++i) {
      for (size_t d = 0; d < width; ++d) {
        out[i * width + d] = src[perm[i] * width + d];
      }
    }
    return out;
  }

  //! Stable counting sort of this rank's particles into top-level cells:
  //! returns the cell-ordered permutation and the local count of each cell.
  void sort_particles_into_cells(const std::vector<double> &pos,
                                 size_t n_local, std::vector<size_t> &perm,
                                 std::vector<swift_count_t> &counts) const {

    // Find the cell of every local particle from its wrapped position
    counts.assign(ncells_, 0);
    std::vector<uint32_t> cellid(n_local);
    for (size_t i = 0; i < n_local; ++i) {
      double x[3];
      for (int d = 0; d < 3; ++d) {
        x[d] = this->wrap_coord(pos[3 * i + d]);
      }
      const size_t c = this->cell_getid(x);
      cellid[i] = (uint32_t)c;
      ++counts[c];
    }

    // Build the stable counting-sort permutation. next[c] is the next free slot
    // for cell c in the output array, and is incremented as each particle is
    // placed.
    std::vector<size_t> next(ncells_);
    size_t acc = 0;
    for (size_t c = 0; c < ncells_; ++c) {
      next[c] = acc;
      acc += (size_t)counts[c];
    }
    perm.resize(n_local);
    for (size_t i = 0; i < n_local; ++i) {
      perm[next[cellid[i]]++] = i;
    }
  }

  //! Global per-cell counts and offsets (file ordered by cell, then rank), and this rank's
  //! file ranges in cell order with adjacent cells merged into one hyperslab.
  std::vector<swift_write_range>
  build_cell_lookup_table(const std::vector<swift_count_t> &local_counts,
                          std::vector<swift_count_t> &global_counts,
                          std::vector<swift_count_t> &cell_offset) const {

    // Compute the global counts and the prefix sum of local counts across ranks
    global_counts = local_counts;
    std::vector<swift_count_t> preceding(ncells_, 0);

#ifdef USE_MPI
    // Collect the counts from all ranks
    MPI_Allreduce(MPI_IN_PLACE, global_counts.data(), (int)ncells_,
                  MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
    MPI_Exscan(local_counts.data(), preceding.data(), (int)ncells_,
               MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
    // MPI_Exscan leaves rank 0 undefined
    if (this_rank_ == 0) {
      std::fill(preceding.begin(), preceding.end(), 0);
    }
#endif

    // Build the cell offsets and this rank's ranges, skipping empty cells and
    // extending the last range if this cell's share starts where it ends
    cell_offset.resize(ncells_);
    std::vector<swift_write_range> ranges;
    swift_count_t off = 0;
    for (size_t c = 0; c < ncells_; ++c) {
      cell_offset[c] = off;
      if (local_counts[c] > 0) {
        const hsize_t fs = (hsize_t)(off + preceding[c]);
        if (!ranges.empty() &&
            ranges.back().file_start + ranges.back().length == fs) {
          ranges.back().length += (hsize_t)local_counts[c];
        } else {
          ranges.push_back({fs, (hsize_t)local_counts[c]});
        }
      }
      off += global_counts[c];
    }

    return ranges;
  }

  //! Attach SWIFT's unit exponents to a dataset; the current, temperature and
  //! h exponents are zero for every field.
  void write_unit_attributes(const std::string &dset, double uM, double uL,
                             double ut, double a_exp) const {
    HDFWriteDatasetAttribute(fname_, dset, "U_M exponent",
                             std::vector<double>{uM});
    HDFWriteDatasetAttribute(fname_, dset, "U_L exponent",
                             std::vector<double>{uL});
    HDFWriteDatasetAttribute(fname_, dset, "U_t exponent",
                             std::vector<double>{ut});
    HDFWriteDatasetAttribute(fname_, dset, "U_I exponent",
                             std::vector<double>{0.0});
    HDFWriteDatasetAttribute(fname_, dset, "U_T exponent",
                             std::vector<double>{0.0});
    HDFWriteDatasetAttribute(fname_, dset, "a-scale exponent",
                             std::vector<double>{a_exp});
    HDFWriteDatasetAttribute(fname_, dset, "h-scale exponent",
                             std::vector<double>{0.0});
  }

  //! Create the empty datasets of one species, with their unit exponents.
  //! Rank zero only. Parallel HDF5 cannot write collectively to filtered
  //! datasets, so checksums and compression are used with serial HDF5 only.
  void create_species_datasets(const std::string &grp,
                               size_t global_num_particles,
                               const cosmo_species &s,
                               bool has_sound_speed = false) const {
#ifdef USE_PARALLEL_HDF5
    const bool filter = false;
#else
    const bool filter = true;
#endif

    HDFCreateGroup(fname_, grp);

    HDFCreateEmptyDatasetVector<double>(fname_, grp + "/Coordinates",
                                        global_num_particles, filter);
    HDFCreateEmptyDatasetVector<double>(fname_, grp + "/Velocities",
                                        global_num_particles, filter);
    HDFCreateEmptyDataset<double>(fname_, grp + "/Masses",
                                  global_num_particles, filter);

    // Create the ParticleIDs dataset with the appropriate integer type
    if (this->has_64bit_ids()) {
      HDFCreateEmptyDataset<uint64_t>(fname_, grp + "/ParticleIDs",
                                      global_num_particles, filter);
    } else {
      HDFCreateEmptyDataset<uint32_t>(fname_, grp + "/ParticleIDs",
                                      global_num_particles, filter);
    }

    // Exponents of mass, length, time and scale factor of each dataset
    this->write_unit_attributes(grp + "/Coordinates", 0.0, 1.0, 0.0, 1.0);
    this->write_unit_attributes(grp + "/Velocities", 0.0, 1.0, -1.0, 0.0);
    this->write_unit_attributes(grp + "/Masses", 1.0, 0.0, 0.0, 0.0);
    this->write_unit_attributes(grp + "/ParticleIDs", 0.0, 0.0, 0.0, 0.0);

    // Handle baryons if appropriate. SWIFT expects an InternalEnergy and
    // SmoothingLength dataset for baryons
    if (bdobaryons_ && s == cosmo_species::baryon) {
      HDFCreateEmptyDataset<double>(fname_, grp + "/InternalEnergy",
                                    global_num_particles, filter);
      HDFCreateEmptyDataset<double>(fname_, grp + "/SmoothingLength",
                                    global_num_particles, filter);
      this->write_unit_attributes(grp + "/InternalEnergy", 0.0, 2.0, -2.0, 0.0);
      this->write_unit_attributes(grp + "/SmoothingLength", 0.0, 1.0, 0.0, 1.0);
      if (has_sound_speed) {
        HDFCreateEmptyDataset<double>(fname_, grp + "/SoundSpeed",
                                      global_num_particles, filter);
        this->write_unit_attributes(grp + "/SoundSpeed", 0.0, 1.0, -1.0, 0.0);
      }
    }
  }

  //! Write one cell-ordered field into this rank's ranges (ORed into one selection); ranks
  //! without particles still take part in collective writes. Throws if the write fails.
  template <typename T>
  static void write_ranges(hid_t fid, const std::string &name,
                           const std::vector<swift_write_range> &ranges,
                           const std::vector<T> &data, size_t width,
                           hid_t dxpl) {

    // Open the dataset created by rank 0
    hid_t dset = H5Dopen(fid, name.c_str());

    // Get the file space to select this rank's ranges in
    hid_t fspace = H5Dget_space(dset);
    hid_t mspace;

    // Ranks without local particles still take part in the (collective) write,
    // with empty memory and file selections
    if (ranges.empty()) {
      mspace = H5Screate(H5S_NULL);
      H5Sselect_none(fspace);
    }

    // Otherwise, select the union of this rank's ranges in the file
    else {

      // Memory space covering the packed, cell-ordered buffer
      hsize_t mdims[2] = {(hsize_t)(data.size() / width), (hsize_t)width};
      mspace = H5Screate_simple(width > 1 ? 2 : 1, mdims, NULL);

      // OR each range into the file selection, the first one replacing it
      bool first = true;
      for (const auto &r : ranges) {
        hsize_t start[2] = {r.file_start, 0};
        hsize_t count[2] = {r.length, (hsize_t)width};
        H5Sselect_hyperslab(fspace, first ? H5S_SELECT_SET : H5S_SELECT_OR,
                            start, NULL, count, NULL);
        first = false;
      }
    }

    // Write the buffer into the selected ranges
    if (H5Dwrite(dset, GetDataType<T>(), mspace, fspace, dxpl,
                 data.empty() ? NULL : &data[0]) < 0) {
      throw std::runtime_error("SWIFT output: failed to write dataset " + name);
    }

    // Clean up
    H5Sclose(mspace);
    H5Sclose(fspace);
    H5Dclose(dset);
  }

  //! Write every field of one species in cell order, with coordinates wrapped
  //! as when sorting. particle_mass is used if pc has no individual masses.
  void write_all_fields(hid_t fid, hid_t dxpl, const std::string &grp,
                        const particle::container &pc, const cosmo_species &s,
                        const std::vector<size_t> &perm,
                        const std::vector<swift_write_range> &ranges,
                        double particle_mass) const {

    const size_t n_local = perm.size();

    auto pos = apply_cell_order(pc.positions64_, perm, 3);
    for (auto &x : pos) {
      x = this->wrap_coord(x);
    }
    write_ranges(fid, grp + "/Coordinates", ranges, pos, 3, dxpl);

    write_ranges(fid, grp + "/Velocities", ranges,
                 apply_cell_order(pc.velocities64_, perm, 3), 3, dxpl);

    if (this->has_64bit_ids()) {
      write_ranges(fid, grp + "/ParticleIDs", ranges,
                   apply_cell_order(pc.ids64_, perm, 1), 1, dxpl);
    } else {
      write_ranges(fid, grp + "/ParticleIDs", ranges,
                   apply_cell_order(pc.ids32_, perm, 1), 1, dxpl);
    }

    if (pc.bhas_individual_masses_) {
      write_ranges(fid, grp + "/Masses", ranges,
                   apply_cell_order(pc.mass64_, perm, 1), 1, dxpl);
    } else {
      write_ranges(fid, grp + "/Masses", ranges,
                   std::vector<double>(n_local, particle_mass), 1, dxpl);
    }

    // Write the gas internal energy (and spatially varying sound speed when
    // finite-temperature baryon LPT is enabled) and smoothing length
    if (bdobaryons_ && s == cosmo_species::baryon) {
      if (pc.bhas_individual_thermo_) {
        write_ranges(fid, grp + "/InternalEnergy", ranges,
                     apply_cell_order(pc.u64_, perm, 1), 1, dxpl);
        write_ranges(fid, grp + "/SoundSpeed", ranges,
                     apply_cell_order(pc.cs64_, perm, 1), 1, dxpl);
      } else {
        write_ranges(fid, grp + "/InternalEnergy", ranges,
                     std::vector<double>(n_local, internal_energy_), 1, dxpl);
      }
      write_ranges(fid, grp + "/SmoothingLength", ranges,
                   std::vector<double>(n_local, smoothing_length_), 1, dxpl);
    }
  }

  //! Open the shared file and write every field of one species: collectively
  //! with parallel HDF5, otherwise one rank after the other.
  void write_species_fields(const std::string &grp,
                            const particle::container &pc,
                            const cosmo_species &s,
                            const std::vector<size_t> &perm,
                            const std::vector<swift_write_range> &ranges,
                            double particle_mass) const {
#ifdef USE_PARALLEL_HDF5
    // Open the shared file collectively on every rank
    hid_t fapl = H5Pcreate(H5P_FILE_ACCESS);
    H5Pset_fapl_mpio(fapl, MPI_COMM_WORLD, MPI_INFO_NULL);
    hid_t fid = H5Fopen(fname_.c_str(), H5F_ACC_RDWR, fapl);
    if (fid < 0) {
      throw std::runtime_error("SWIFT output: cannot open " + fname_ +
                               " for collective writing.");
    }

    // Use collective transfers for every dataset write
    hid_t dxpl = H5Pcreate(H5P_DATASET_XFER);
    H5Pset_dxpl_mpio(dxpl, H5FD_MPIO_COLLECTIVE);

    // Write every field
    this->write_all_fields(fid, dxpl, grp, pc, s, perm, ranges, particle_mass);

    // Clean up
    H5Pclose(dxpl);
    H5Fclose(fid);
    H5Pclose(fapl);
#else
    // Without parallel HDF5 the ranks take turns on the shared file, each one
    // opening it once
    for (int rank = 0; rank < num_ranks_; ++rank) {

      // Wait for the previous rank to close the file
      this->barrier();
      if (rank != this_rank_) {
        continue;
      }

      // Open the file, write every field and close it again
      hid_t fid = H5Fopen(fname_.c_str(), H5F_ACC_RDWR, H5P_DEFAULT);
      if (fid < 0) {
        throw std::runtime_error("SWIFT output: cannot open " + fname_ +
                                 " for writing.");
      }
      this->write_all_fields(fid, H5P_DEFAULT, grp, pc, s, perm, ranges,
                             particle_mass);
      H5Fclose(fid);
    }
#endif
  }

  //! Position at fraction @p frac of the cell width along each axis (0: lower
  //! corner, 0.5: centre) of every top-level cell, in Mpc and cell_getid order.
  std::vector<double> cell_positions(double frac) const {
    std::vector<double> pos(3 * ncells_);
    for (size_t ix = 0; ix < cdim_; ++ix) {
      for (size_t iy = 0; iy < cdim_; ++iy) {
        for (size_t iz = 0; iz < cdim_; ++iz) {
          const size_t c = (ix * cdim_ + iy) * cdim_ + iz;
          pos[3 * c + 0] = (double(ix) + frac) * cell_width_;
          pos[3 * c + 1] = (double(iy) + frac) * cell_width_;
          pos[3 * c + 2] = (double(iz) + frac) * cell_width_;
        }
      }
    }
    return pos;
  }

  //! Write the species-independent /Cells groups, attributes and centres.
  //! Rank zero only.
  void write_common_cell_metadata() const {

    // Write the cell look up table metadata
    HDFCreateGroup(fname_, "Cells");
    HDFCreateGroup(fname_, "Cells/Meta-data");
    HDFWriteGroupAttribute(fname_, "Cells/Meta-data", "nr_cells",
                           from_value<int>((int)ncells_));
    HDFWriteGroupAttribute(fname_, "Cells/Meta-data", "size",
                           std::vector<double>(3, cell_width_));
    HDFWriteGroupAttribute(fname_, "Cells/Meta-data", "dimension",
                           std::vector<int>(3, (int)cdim_));
    HDFWriteGroupAttribute(fname_, "Cells/Meta-data", "Origin",
                           std::vector<double>(3, 0.0));

    // Write the cell centres in cell_getid() order
    HDFWriteDatasetVector(fname_, "Cells/Centres", this->cell_positions(0.5));

    // Create the groups the per-species cell datasets are written into
    HDFCreateGroup(fname_, "Cells/Files");
    HDFCreateGroup(fname_, "Cells/OffsetsInFile");
    HDFCreateGroup(fname_, "Cells/Counts");
    HDFCreateGroup(fname_, "Cells/MinPositions");
    HDFCreateGroup(fname_, "Cells/MaxPositions");
  }

  //! Write the /Cells counts, offsets, file indices and bounds of one species.
  //! Rank zero only. The bounds are the cell edges, since positions are
  //! wrapped into the cell they are sorted into.
  void write_species_cell_metadata(
      const std::string &grp, const std::vector<swift_count_t> &global_counts,
      const std::vector<swift_count_t> &cell_offset) const {

    // A single shared file, so every cell lives in file 0
    HDFWriteDataset(fname_, "Cells/Files/" + grp, std::vector<int>(ncells_, 0));

    // Where each cell starts in the species datasets, and how many particles
    // it holds
    HDFWriteDataset(fname_, "Cells/OffsetsInFile/" + grp, cell_offset);
    HDFWriteDataset(fname_, "Cells/Counts/" + grp, global_counts);

    // The geometric bounds of each cell
    HDFWriteDatasetVector(fname_, "Cells/MinPositions/" + grp,
                          this->cell_positions(0.0));
    HDFWriteDatasetVector(fname_, "Cells/MaxPositions/" + grp,
                          this->cell_positions(1.0));
  }

  //! Split "key = value" lines at their first '=' into trimmed pairs, in
  //! order; blank lines, '#' comments and lines without '=' are skipped.
  static std::vector<std::pair<std::string, std::string>>
  parse_key_values(std::istream &in) {

    // Strip surrounding whitespace
    auto trim = [](const std::string &str) {
      const size_t first = str.find_first_not_of(" \t\r");
      const size_t last = str.find_last_not_of(" \t\r");
      return (first == std::string::npos) ? std::string()
                                          : str.substr(first, last - first + 1);
    };

    // Keep each "key = value" line, split at its first '='
    std::vector<std::pair<std::string, std::string>> pairs;
    std::string line;
    while (std::getline(in, line)) {

      // Skip blank lines, comments and lines that are not key-value pairs
      const size_t eq = line.find('=');
      if (line.empty() || line[0] == '#' || eq == std::string::npos) {
        continue;
      }

      pairs.emplace_back(trim(line.substr(0, eq)), trim(line.substr(eq + 1)));
    }

    return pairs;
  }

  //! Copy an input table that monofonIC writes next to the configuration into
  //! group @p grp, one dataset per column named after its header.
  void write_input_table(const std::string &grp,
                         const std::string &filename) const {

    // The table is written by the IC generator, so it should always exist
    std::ifstream in(cf_.get_path_relative_to_config(filename));
    if (!in) {
      music::wlog << "SWIFT : could not read " << filename
                  << " to store in the ICs metadata" << std::endl;
      return;
    }

    // The column header is written with a field width of 20 characters per
    // column, the first starting after "# "; data lines are whitespace
    // separated numbers
    std::vector<std::string> names;
    std::vector<std::vector<double>> columns;
    std::string line;
    while (std::getline(in, line)) {

      // The header line naming the columns starts with the k column
      if (line.rfind("#", 0) == 0) {
        if (line.find("k [h/Mpc]") != std::string::npos) {
          names = {"k"};
          for (size_t pos = 20; pos < line.size(); pos += 20) {
            std::istringstream field(line.substr(pos, 20));
            std::string name;
            field >> name;
            names.push_back(name);
          }
        }
        continue;
      }

      // Append each number to its column
      std::istringstream values(line);
      double value;
      size_t column = 0;
      while (values >> value) {
        if (columns.size() <= column) {
          columns.emplace_back();
        }
        columns[column++].push_back(value);
      }
    }

    // Write one dataset per column. The header can name more columns than
    // are written, so the first names are used; generic names are the
    // fallback if it names too few
    HDFCreateGroup(fname_, grp);
    HDFWriteGroupAttribute(fname_, grp, "k units", std::string("h/Mpc"));
    HDFWriteGroupAttribute(fname_, grp, "Scale-factor", (double)astart_);
    for (size_t c = 0; c < columns.size(); ++c) {
      const std::string name = (names.size() >= columns.size())
                                   ? names[c]
                                   : "column_" + std::to_string(c);
      HDFWriteDataset(fname_, grp + "/" + name, columns[c]);
    }
  }

  //! Write everything needed to reproduce these ICs to /ICs_parameters, which
  //! SWIFT copies into every snapshot. Rank zero only, once all species are
  //! written.
  void write_ics_metadata() const {

    // Summary attributes of the group itself
    write_ics_parameters(cf_, fname_);

    // Dump every configuration option exactly as read, as
    // "section/key = value" lines
    std::ostringstream dump;
    cf_.dump(dump);
    std::istringstream config_lines(dump.str());

    // Write each option into its section's sub-group, creating the sub-group
    // the first time the section appears
    HDFCreateGroup(fname_, "ICs_parameters/Config");
    std::set<std::string> sections;
    for (const auto &kv : parse_key_values(config_lines)) {

      // Split "section/key"; options without a section go into "general"
      const size_t slash = kv.first.find('/');
      const std::string section =
          (slash == std::string::npos) ? "general" : kv.first.substr(0, slash);
      const std::string key =
          (slash == std::string::npos) ? kv.first : kv.first.substr(slash + 1);
      const std::string section_grp = "ICs_parameters/Config/" + section;

      // Create the section's sub-group on first use
      if (sections.insert(section).second) {
        HDFCreateGroup(fname_, section_grp);
      }

      HDFWriteGroupAttribute(fname_, section_grp, key, kv.second);
    }

    // The cosmological parameters actually used, including defaults and
    // derived values
    HDFCreateGroup(fname_, "ICs_parameters/Cosmology");
    for (const auto &param : pcc_->cosmo_param_.get_all()) {
      HDFWriteGroupAttribute(fname_, "ICs_parameters/Cosmology", param.first,
                             param.second);
    }

    // How the code was built and run
    const std::string build = "ICs_parameters/Build";
    HDFCreateGroup(fname_, build);
    HDFWriteGroupAttribute(fname_, build, "Build Type",
                           std::string(CMAKE_BUILDTYPE_STR));
    HDFWriteGroupAttribute(fname_, build, "Compiler", std::string(__VERSION__));
    HDFWriteGroupAttribute(fname_, build, "FFTW Version",
                           std::string(FFTW_API(version)));

    // HDF5 reports its version as three numbers
    unsigned hdf5_major, hdf5_minor, hdf5_release;
    H5get_libversion(&hdf5_major, &hdf5_minor, &hdf5_release);
    HDFWriteGroupAttribute(fname_, build, "HDF5 Version",
                           std::to_string(hdf5_major) + "." +
                               std::to_string(hdf5_minor) + "." +
                               std::to_string(hdf5_release));
#if defined(USE_CLASS)
    // Only builds with CLASS know its version
    HDFWriteGroupAttribute(fname_, build, "CLASS Revision",
                           std::string(CLASS_GIT_REV));
    HDFWriteGroupAttribute(fname_, build, "CLASS Tag",
                           std::string(CLASS_GIT_TAG));
#endif

    // The parallel layout the ICs were generated with
    HDFWriteGroupAttribute(fname_, build, "MPI Ranks", num_ranks_);
    HDFWriteGroupAttribute(fname_, build, "Threads", CONFIG::num_threads);

    // Derived quantities, to check a reproduction against
    const std::string derived = "ICs_parameters/Derived";
    HDFCreateGroup(fname_, derived);
    HDFWriteGroupAttribute(fname_, derived, "D+ start", pcc_->Dplus_start_);
    HDFWriteGroupAttribute(fname_, derived, "D+ target", pcc_->Dplus_target_);
    HDFWriteGroupAttribute(fname_, derived, "sigma_8",
                           (double)pcc_->compute_sigma8_z0());

    // Only species that were written have a particle mass
    for (int i = 0; i < 7; ++i) {
      if (npart_[i] > 0) {
        HDFWriteGroupAttribute(fname_, derived,
                               "Mean particle mass PartType" +
                                   std::to_string(i) + " [1e10 Msun]",
                               mean_particle_mass_[i]);
      }
    }

    // The initial gas state, when baryons are enabled
    if (bdobaryons_) {
      HDFWriteGroupAttribute(fname_, derived, "Gas temperature over mu [K]",
                             gas_temperature_over_mu_);
      HDFWriteGroupAttribute(fname_, derived, "Gas internal energy [(km/s)^2]",
                             internal_energy_);
      HDFWriteGroupAttribute(fname_, derived, "Gas smoothing length [Mpc]",
                             smoothing_length_);
    }

    // The CLASS input parameters, as written by the CLASS plugin
    if (cf_.get_value<std::string>("cosmology", "transfer") == "CLASS") {
      std::ifstream ini(
          cf_.get_path_relative_to_config("input_class_parameters.ini"));
      HDFCreateGroup(fname_, "ICs_parameters/CLASS");
      for (const auto &kv : parse_key_values(ini)) {
        HDFWriteGroupAttribute(fname_, "ICs_parameters/CLASS", kv.first,
                               kv.second);
      }
    }

    // The input power spectra and transfer functions at the starting time
    this->write_input_table("ICs_parameters/InputPowerSpectrum",
                            "input_powerspec.txt");
    this->write_input_table("ICs_parameters/InputTransferFunctions",
                            "input_transfer.txt");
  }

public:
  //! Sort one species into top-level cells, write it and its /Cells metadata.
  void write_particle_data(const particle::container &pc,
                           const cosmo_species &s, double Omega_species) {

    // Get the SWIFT particle type and its group name
    const int sid = get_species_idx(s);
    assert(sid != -1);
    const std::string grp = std::string("PartType") + std::to_string(sid);

    music::ilog << colors::SYM_CHECK << " " << colors::TASK_NAME << "Writing "
                << grp << " particle data" << colors::RESET << std::setw(46)
                << std::setfill('.') << std::left << "" << std::endl;
    const double wtime = get_wtime();

    // Get the local and global particle counts
    const size_t n_local = pc.get_local_num_particles();
    const size_t global_num_particles = pc.get_global_num_particles();

    // Record the global count for the header, split into the 32-bit words the
    // Gadget-style header expects
    npart_[sid] = global_num_particles;
    npartTotal_[sid] = (uint32_t)(global_num_particles);
    npartTotalHighWord_[sid] = (uint32_t)((global_num_particles) >> 32);
    mean_particle_mass_[sid] =
        Omega_species * munit_ / double(global_num_particles);

    // Sort the local particles into cells and get this rank's file ranges
    std::vector<size_t> perm;
    std::vector<swift_count_t> local_counts, global_counts, cell_offset;
    this->sort_particles_into_cells(pc.positions64_, n_local, perm,
                                    local_counts);
    const std::vector<swift_write_range> ranges =
        this->build_cell_lookup_table(local_counts, global_counts, cell_offset);

    // Rank 0 creates the full, empty datasets in the file, then every rank
    // writes its own particles into their cells' slots. The second barrier
    // keeps rank 0 from reopening the file before the last rank has closed it
    if (this_rank_ == 0) {
      this->create_species_datasets(grp, global_num_particles, s,
                                    pc.bhas_individual_thermo_);
    }
    this->barrier();
    this->write_species_fields(grp, pc, s, perm, ranges,
                               mean_particle_mass_[sid]);
    this->barrier();

    if (this_rank_ == 0) {
      this->write_species_cell_metadata(grp, global_counts, cell_offset);
    }
    music::ilog << std::setw(70) << std::setfill(' ') << std::right
                << "took : " << std::setw(8) << get_wtime() - wtime << "s"
                << std::endl;
  }
};

namespace {
output_plugin_creator_concrete<swift_output_plugin> creator301("SWIFT");
} // namespace

#endif
