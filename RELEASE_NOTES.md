# monofonIC release notes

## Unreleased

### Changes that alter the generated ICs

- **g_NL** had the opposite sign to the convention of f_NL; both now expand the same Phi. All runs
  with `gnl != 0`: 4.7e-4 relative rms in phi(1) (64³, 200 Mpc/h, `gnl = 1e5`; linear in gnl).
- **`cosmology/norm`** now also applies without f_NL and g_NL; it was ignored there. Configs with
  `norm != 1` and `fnl = gnl = 0`: phi(1) is multiplied by norm.
- **`ParticleLoad` in upper or mixed case** (e.g. `FCC`): now gives the named lattice; it silently
  fell back to sc. No legacy option.
- **Glass particle load with MPI**: particle IDs no longer depend on the number of MPI tasks; they
  are now the same as in a serial run. Positions and masses are unchanged.
- **Eulerian field output** (`generic` with `generic_out_eulerian`, `grafic2` baryons): hbar now uses
  the largest potential difference of the whole grid; it missed the last slab of every MPI task and
  depended on the task count. 16³ test: hbar 28.57 -> 30.93, fields change by 5–7% rms.
- **PLT builds** (`-DENABLE_PLT=ON`): the PLT velocity correction is the mode growth rate alpha
  instead of 1/alpha. Per mode the velocity changes by alpha², e.g. 1.13 at the sc Nyquist wave
  number along an axis and 0.25 at the corner (32³ PLT mesh). Builds without PLT are unaffected.

### Other changes

- **Fix:** glass loads with MPI handle up to 2^31-1 particles per task (was about 7e8, beyond which
  the exchange overflowed silently) and stop with an error above.
- **Fix:** Fourier interpolation between grids of different size no longer deadlocks or reads out of
  bounds when upsampling by more than 2x, and sends all data of complex grids under MPI.
- **Fix:** `Grid_FFT::zero_DC_mode()` in real space under MPI subtracts the global mean (it divided
  the global sum by the local size); `Grid_FFT::dealias()` uses the grid's own Nyquist wave number.
- **Fix:** the error column of the sampled power spectrum files (`*_powerspec_sampled_*.txt`,
  testing outputs) was mis-scaled and mostly NaN.
- **Fix:** grid HDF5 output (testing modes, plane-wave diagnostics) stops with an error when the
  file or dataset cannot be created, instead of printing HDF5 errors and continuing.
- **Fix:** the particle mass diagnostic ("fractional RMS") of masked particle loads printed the
  variance instead of the RMS; for uniform masses it printed NaN.
- **Fix:** `particle_container::get_local_offset()` returned the local particle count instead of the
  offset of the task's first particle (no caller in monofonIC).
- **Change:** a warning is printed when a constraint field is combined with `DoFixing` or
  `DoInversion`, which also act on the constrained modes; the constraint file format is documented
  in `example.conf`.
- **Change:** Eulerian field output warns that it ignores 3LPT, `DoBaryonVrel` and the anisotropic
  velocity factors of external tides.
- **Change:** the sampled power spectra of field outputs are written per species
  (`*_input_powerspec_sampled_SPT_{dm,baryon}.txt`, `..._evolved_semiclassical_{dm,baryon}.txt`);
  the SPT one is now named like the other outputs (it went to the working directory) and the baryon
  file no longer overwrites the dark matter one.
- **Fix:** the densities of the testing mode `potentials_and_densities` (`delta`, `delta2`, `delta3`)
  and the plane-wave `delta_amplitude` now use delta = -nabla^2 phi as the ICs; they had the opposite
  sign. Reference of `test_lpt_terms` updated (only these three datasets change sign).
- **Fix:** PANPHASIA with old descriptors (`[Panph1,...]`) stopped with a floating point exception
  since the growth-factor update of 25 October 2025.
- **Addition:** test `test_mpi_consistency_panphasia`.
- **Change:** switches (e.g. `DoFixing`) accept yes/no, true/false, on/off or 1/0 in any case;
  other values are an error instead of silently giving the default.
- **Change:** `#`, `;` and `%` start a comment only at the start of a line or after white space
  (`filename = ics#1.hdf5` is kept); indented `[section]` lines are recognised.
- **Change:** an unknown `ParticleLoad`, `LPTorder` other than 1, 2 or 3 (unset still means 3), an odd
  `GridRes` and an incomplete `LSS_aniso_l{x,y,z}` are errors; they were replaced or ignored.
- **Change:** without `[execution] NumThreads` the number of threads is taken from `OMP_NUM_THREADS`,
  else all hardware threads (with a warning when several MPI tasks share a node).
- **Fix:** errors during IC generation exit with code 1 (MPI_Abort with MPI) instead of crashing;
  running without a config file exits with code 1; only MPI rank 0 writes the log file.
- **Fix:** long log messages via `Print` no longer overflow a buffer; the memory report uses
  `MemAvailable` (used memory was the committed memory, and the available memory could underflow).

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
