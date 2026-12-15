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
- **MUSIC1 generator with more than one MPI task**: every task now fills its slab; before, only
  task 0 did and the other slabs were zero (noise variance about 1/N on N tasks). No legacy option.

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
- **Addition:** test `test_mpi_consistency_music1`.
- **Fix:** MUSIC1 `[random] cubesize` must be a power of 2; other values repeated rows of the noise.
- **Fix:** MUSIC1 `[random] restart = yes` stops with an error; it crashed with a segmentation fault.
- **Change:** MUSIC1 `[random] music2_rng` never had an effect; it now gives a warning and is no longer in
  `example.conf`.
- **Change:** MUSIC1: removed a mean subtraction in the noise generator that had no effect.
- **Addition:** MUSIC1 `[random] seed_hash = yes` makes nearby seeds give independent noise (by default
  seeds 100 and 101 share 7 of 8 noise cubes at 64³); a warning when two levels share cubes.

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
