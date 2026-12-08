# monofonIC release notes

## Unreleased

### Changes that alter the generated ICs

- **`CLASS` with `sigma_8` and `k_p` other than 0.05**: CLASS now uses `k_p` as its pivot scale;
  sigma_8 was off by (k_p/0.05)^((1-n_s)/2), e.g. 0.760 instead of 0.8 for `k_p = 0.002`.
- **Gadget-HDF5 and AREPO output**: positions are wrapped periodically into [0, BoxSize) as in the
  SWIFT output (1448 of 98304 coordinates were outside in the 32³ test). No legacy option.

### Other changes

- **Fix:** PANPHASIA with old descriptors (`[Panph1,...]`) stopped with a floating point exception
  since the growth-factor update of 25 October 2025.
- **Addition:** test `test_mpi_consistency_panphasia`.
- **Fix:** `CLASS` stopped with an input error when `m_nu1 = 0` and `m_nu2` or `m_nu3` is set.
- **Change:** warning when a given `Omega_L` is replaced by 1 - Omega_m - Omega_r (flatness).
- **Fix:** overriding parameters of a `ParameterSet` no longer modifies the stored set.
- **Fix:** `eisenstein` with `Omega_b = 0` stops with an error message instead of `exit(1)`.
- **Fix:** `CAMB_file` ignored the last row of a table without a final newline.
- **Change:** warning when `ztarget` is set with `eisenstein`; log notes on how massive neutrinos
  are treated by the growth factors, `eisenstein` and `CAMB_file`.
- **Fix:** `ZeroRadiation = true`: initial slopes of the third-order growth factors; these change by
  about 1e-8 at z = 99 (particle data of a 3LPT run unchanged).
- **Fix:** `input_transfer.txt` and SWIFT `ICs_parameters/InputTransferFunctions` show the amplitudes
  used for the ICs (delta was divided by D+(ztarget) twice, the theta columns held delta).
- **Fix:** column header of `input_powerspec.txt`; `GrowthFactors.txt` labels its third column dotD
  (not f) and is written as `<config>_GrowthFactors.txt` like the other tables.
- **Fix:** example.conf: `transfer = CAMB_file`, `TransferComponent` defaults to `matter`; documents
  the unit of `k_p`, the flatness condition and the treatment of massive neutrinos.
- **Fix:** HDF5 write errors (e.g. a missing output directory or a full disk) stop the run with an
  error; Gadget-HDF5, AREPO and pkdgrav3 output reported success with exit code 0.
- **Fix:** an error while writing the file header stops all MPI tasks with a message; AREPO and
  GenericIO no longer write their header while an error is being handled. Empty strings are
  written as HDF5 attributes instead of being dropped.
- **Fix:** Gadget-HDF5 output file names without an extension or with a dot in a directory name
  (`ics` became `ics.ics`, `out/ics` was not written); `.hdf5` is appended as for pkdgrav3.
- **Fix:** grafic2: `ramses.nml` says `hydro=.true.` with `DoBaryons = yes` (it read MUSIC 1's
  `[setup] baryons`); files of an earlier run are removed and write errors stop the run.
- **Fix:** SWIFT and Gadget-HDF5 metadata no longer require `cosmology/ztarget` (CLASS) or
  `random/descriptor`; with SWIFT a missing key stopped the run after the particle data were written.
- **Change:** SWIFT `ICs_parameters/Cosmology` omits the unset placeholders `dplus`, `vfact` and
  `sigma_8 = -1` (or `A_s = -1`); the sigma_8 of the ICs is in `ICs_parameters/Derived`.
- **Fix:** non-finite particle positions stop the run (SWIFT wrote them as 0). pkdgrav3 single
  precision wrote positions just below 0 as +0.5 instead of -0.5; GenericIO could write x = L.
- **Fix:** Gadget-HDF5 header: `Flag_DoublePrecision` is written, and with `Gadget2Compatibility = no`
  also `NumPart_Total_HighWord` (zeros); the AREPO and SWIFT readers require them.
- **Change:** generic output: the mass grids are named `DM_mass`/`BA_mass` (were `DM_`/`BA_`); the
  header states the units (displacements in Boxsize, velocities in km/s per Boxsize in Mpc/h).

## v1.2b (4 December 2026)

Changes since v1.1b (28 May 2026).

### Changes that alter the generated ICs

- **3LPT** (`LPTorder = 3`): phi(3a) is one dealiased triple product instead of two successive
  3/2-rule products. About 3e-7 of the grid spacing rms in positions (32³ test).
  `[setup] LegacyTripleProduct = yes` restores the old behaviour.
- **g_NL, `nf = 0`**: cubic term as one dealiased triple product. About 1.5e-5 relative (64³,
  `gnl = 1e5`). No legacy option.
- **g_NL, `nf != 0`**: the variance in 3⟨ζ²⟩ζ is taken before the scale-dependent factor; it was
  effectively zero. About 8.5e-4 relative (64³, `gnl = 1e5`, `nf = 0.5`). No legacy option.
- **g_NL with f_NL**: g_NL is now also applied when f_NL is non-zero.
- **`eisenstein` with `A_s`**: general normalisation instead of a constant tuned for one Omega_m.
  Amplitudes change by a factor 1.024 for the Planck 2018 parameter sets.
- **`CAMB_file` with `A_s`**: now requires `cosmology/sigma_8`; it was silently normalised to
  `sigma_8 = 1`.
- **Growth factors with radiation**: start on the radiation-era growing mode.
- **2LPT and 3LPT with power in the Nyquist planes** (e.g. the MUSIC1 generator; not NGenIC): the
  convolutions now drop the Nyquist planes of their input. Size not measured. No legacy option.

### Other changes

- **Change:** peak memory of 2LPT and 3LPT drops to 0.5–0.65 of v1.1b; with several MPI tasks the
  LPT terms run 1.6–1.9 times faster.
- **Change:** the glass interpolator is only built for glass particle loads.
- **Addition:** SWIFT output with parallel HDF5, a cell tree (`Cells/`), a configurable number of
  top-level cells and full provenance in `ICs_parameters`; always written in double precision.
- **Addition:** tests `test_convolver`, `test_lpt_terms` and `test_plane_wave_model3_highk`.
- **Fix:** MPI ghost exchange for uneven slab decompositions, which could give non-finite
  particles for glass ICs.
- **Fix:** MPI: growth rate columns of the cosmology tables were not updated on all tasks.
- **Fix:** particle IDs that do not fit into 32 bits stop the code and ask for `UseLongids = true`
  instead of wrapping.
- **Fix:** scale-dependent non-Gaussianity requires `k0 > 0`; no inf or NaN at k = 0 for `nf < 0`.
- **Fix:** CLASS plugin stops with the CLASS error message when CLASS fails to initialise, and no
  longer reads through an uninitialised index for theta_matter.
- **Fix:** `CAMB_file` returns zero beyond the tabulated range in k instead of aborting.
- **Fix:** builds without MPI.
- **Fix:** testing mode `potentials_and_densities` stops with an error unless `LPTorder = 3`.
