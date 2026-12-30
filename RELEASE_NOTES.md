# monofonIC release notes

## Unreleased

### Changes that alter the generated ICs

- **2LPT** (`LPTorder >= 2`): the source is computed from squares only,
  (tr H)²/2 − Σ H_ii²/2 − Σ_{i<j} H_ij². Round-off only: about 6e-16 relative in displacements
  and velocities (256³ and 384³ tests). No legacy option.
- **PANPHASIA, old descriptors (`[Panph1,...]`)**: the PANPHASIA grid is now at least `GridRes`.
  It was `GridRes` rounded down to base·2ⁿ (base 9, `GridRes = 1728` gave 1152³) unless
  `PanphasiaMinRootResolution` was larger, leaving the modes above its Nyquist frequency empty
  (white-noise variance 0.27 instead of 1 at `GridRes = 54` with a 36³ grid). Configurations whose
  grid was already ≥ `GridRes` are unchanged. Legacy option: `[random] PanphasiaLegacyGridSize = yes`.
- **g_NL** had the opposite sign to the convention of f_NL; both now expand the same Phi. All runs
  with `gnl != 0`: 4.7e-4 relative rms in phi(1) (64³, 200 Mpc/h, `gnl = 1e5`; linear in gnl).
- **Gadget-HDF5 and AREPO output**: positions are wrapped periodically into [0, BoxSize) as in the
  SWIFT output (1448 of 98304 coordinates were outside in the 32³ test). No legacy option.

### Other changes

- **Change:** 2LPT needs one convolution buffer less: peak memory with field output is 0.61 of
  v1.2b (384³).
- **Change:** the 3LPT potentials are combined for particle output and grids are allocated later
  and released earlier during output. Peak memory relative to v1.2b (384³): 0.84 (2LPT) and 0.91
  (3LPT) with field output, 0.74 and 0.66 with SWIFT output.
- **Fix:** PANPHASIA with old descriptors (`[Panph1,...]`) stopped with a floating point exception
  since the growth-factor update of 25 October 2025.
- **Addition:** test `test_mpi_consistency_panphasia`.
- **Fix:** the SWIFT, Gadget-HDF5 and AREPO output plugins no longer stop when `DoBaryons`,
  `DoFixing`, `DoInversion`, `DoBaryonVrel`, `LPTorder`, `ParticleLoad` or `ParameterSet` are not set;
  the header records `LPT Order = 3` if `LPTorder` is not set.
- **Fix:** the regression tests pass in single precision builds. They compared to the double precision
  references at 1e-9; the ICs agree to 5e-6.
- **Fix:** PANPHASIA with old descriptors no longer hangs when `GridRes` is below half the descriptor base.
- **Fix:** PANPHASIA-HO errors while computing the field now stop the run instead of only being logged.
- **Change:** PANPHASIA with old descriptors stops if `[setup] shift_x/y/z` are non-zero (they were ignored).
- **Fix:** PANPHASIA descriptors longer than 100 characters are rejected instead of overflowing a buffer.
- **Change:** `cosmology/norm` set without fnl or gnl gives a warning that it has no effect; it only
  applies to non-Gaussian runs.
- **Fix:** Gadget-HDF5 and SWIFT output no longer stop with `transfer = CLASS` when
  `cosmology/ztarget` is not set (it defaults to 0, as in the CLASS plugin).
- **Fix:** grafic2 output sets `hydro=.true.` in `ramses.nml` when `DoBaryons = yes` (the old key
  `baryons` still works).
- **Fix:** masked particle loads report the RMS of the particle masses (it was the variance); single
  precision MPI builds no longer overwrite memory there.
- **Fix:** the theta columns of `input_transfer.txt` (also stored in SWIFT ICs) were copies of the
  delta columns for `CLASS` and `CAMB_file`.
- **Change:** PANPHASIA-HO no longer prints timing and cell-count messages on every MPI task; SWIFT
  output logs one line per particle type.
- **Fix:** `test_transfer_functions` fails when a transfer plugin throws (it passed with NaN);
  `test_mpi_consistency_panphasia` is registered only with `ENABLE_PANPHASIA`.
- **Fix:** HDF5 write errors (e.g. a missing output directory or a full disk) stop the run with an
  error; Gadget-HDF5, AREPO and pkdgrav3 output reported success with exit code 0.
- **Fix:** an error while writing the file header stops all MPI tasks with a message; AREPO and
  GenericIO no longer write their header while an error is being handled. Empty strings are
  written as HDF5 attributes instead of being dropped.
- **Fix:** Gadget-HDF5 output file names without an extension or with a dot in a directory name
  (`ics` became `ics.ics`, `out/ics` was not written); `.hdf5` is appended as for pkdgrav3.
- **Fix:** grafic2: files of an earlier run are removed and write errors stop the run.
- **Fix:** SWIFT and Gadget-HDF5 metadata no longer require `random/descriptor`; with SWIFT a missing key
  stopped the run after the particle data were written.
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
