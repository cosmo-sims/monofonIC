# monofonIC Regression Tests

This directory contains regression tests for monofonIC to catch commits that break compatibility or change numerical results.

## Overview

The test suite consists of:
- **6 regression test configurations** covering different LPT orders, particle loads, and output formats
- **1 MPI consistency test** that verifies identical results across different MPI task counts
- **Reference HDF5 files** containing expected outputs
- **Comparison script** that performs hybrid tolerance checking (exact for integers, 1e-9 relative tolerance for floats)
  - single precision builds (`CODE_PRECISION=FLOAT`) are compared to the double precision references with
    `compare_hdf5.py --single-precision`: floats must agree to 1e-5 of the largest value of each dataset,
    particles are matched by `ParticleIDs`, and of the SWIFT cell tree only the total counts are compared
- **CMake/CTest integration** for easy test execution
- **GitHub Actions CI** support for automated testing

## Test Cases

| Test Name | LPT Order | Particles | Baryons | Vrel | Output Format |
|-----------|-----------|-----------|---------|------|---------------|
| `test_1lpt_sc_generic` | 1LPT | sc (32³) | No | - | Generic HDF5 |
| `test_2lpt_sc_gadget` | 2LPT | sc (32³) | No | - | Gadget HDF5 |
| `test_3lpt_bcc_swift` | 3LPT | bcc (2×32³) | No | - | SWIFT HDF5 |
| `test_2lpt_baryons_generic` | 2LPT | sc (32³) | Yes | No | Generic HDF5 |
| `test_2lpt_baryons_vrel_gadget` | 2LPT | sc (32³) | Yes | Yes | Gadget HDF5 |
| `test_2lpt_baryons_swift` | 2LPT | sc (32³) | Yes | No | SWIFT HDF5 |

All tests use:
- Grid resolution: 32³ (fast execution)
- Box size: 100 Mpc/h
- Starting redshift: z = 50
- Transfer function: Eisenstein & Hu fitting formulae
- RNG: NGENIC with fixed seed (12345)
- Cosmology: Planck2018EE+BAO+SN

### MPI Consistency Test

| Test Name | Description |
|-----------|-------------|
| `test_mpi_consistency` | Runs the same 2LPT configuration with 1, 2, and 4 MPI tasks and verifies outputs are identical |
| `test_mpi_consistency_panphasia` | The same for the white noise of PANPHASIA with an old descriptor (`Panph1`, `WhiteNoiseOnly = yes`, 36³) |

**Purpose**: Ensures that MPI parallelization is deterministic and doesn't introduce non-determinism or bugs. This test catches:
- MPI-related race conditions
- Domain decomposition errors
- Non-deterministic RNG behavior across MPI tasks
- Communication errors between MPI processes

**Requirements**:
- MPI must be enabled in the build (`ENABLE_MPI=ON`)
- `mpirun` or equivalent MPI launcher must be available

**Note**: This test is automatically skipped if MPI is not available.

### LPT Analytical Tests

Three additional tests (`test_plane_wave_model1`, `test_plane_wave_model2`, `test_plane_wave_model3`) exercise the built-in plane-wave diagnostics to confirm that the LPT implementation reproduces simple, fully-analytic solutions:

| Model | Analytical displacement potential (x component only) |
|-------|-------------------------------------------------------|
| 1 | `sin(qx) + sin(qy) + sin(qz)` |
| 2 | `sin(qx) + sin(qy) * sin(qz)` |
| 3 | `sin(qx) * (sin(qy) + sin(qz))` |

Each test:

- runs a dedicated configuration with the corresponding plane-wave model enabled,
- captures the gradient/curl fields written to the diagnostic HDF5 file (for `grad_phi{1,2,3[a,b]}` and `curl_A3c`), and
- compares every LPT contribution that feeds the displacement field against the analytical expressions implemented in `tests/scripts/test_plane_wave_model*.py`.

`test_plane_wave_model3_highk` repeats model 3 with mode number 8 on the 32³ grid. The waves are resolved, but products of two of them are not, so the grid can only hold the analytical solution truncated to the wave numbers below Nyquist. The test checks that `phi1`, `phi2` and `phi3a` are exactly this truncation. For `phi3a` this requires that the product of three fields is truncated only once, at the end (two successive 3/2-rule products fail this test).

Because monofonIC outputs `phi(n) * g_n`, these comparisons also validate the growth factors implicitly. The scripts recompute `g1`, `g2`, `g3a`, `g3b`, `g3c` directly from the cosmology parameters in the config using the approximations documented in [arXiv:2205.11347](https://arxiv.org/abs/2205.11347), ensuring that both the spatial dependence and the amplitude evolution agree with the theory.

The symbolic derivations for the plane-wave solutions are preserved in the Mathematica notebook `tests/validation/analytical_lpt_model1.nb`.

> **Note:** Evaluating the growth factors requires either `scipy` or `mpmath` (the tests will use whichever is available).

### Convolution Tests

| Test Name | Description |
|-----------|-------------|
| `test_convolver_N{8,12}` | Unit test (`test_convolver.cc`) of the dealiased convolutions in `convolution.hh`. Every `BaseConvolver` entry point (including the squares, which use one field buffer) and output operator is compared against a brute-force truncated convolution sum evaluated directly in Fourier space, for random fields with power at all wave numbers (so any aliasing shows up). Required accuracy is 1e-12 relative (1e-5 in single precision). |
| `test_convolver_N8_np{2,6}`, `test_convolver_N12_np5` | The same under MPI with uneven slab decompositions, including tasks without local k-space planes (MPI builds only). |
| `test_lpt_terms` | All 2LPT/3LPT potentials (`phi2`, `phi3a`, `phi3b`, `A3x/y/z`) and their densities at 32³. It runs the testing mode `[testing] test = potentials_and_densities`, which writes these fields to `[output] fname_hdf5` and stops before particle output. |

Convention: the convolutions drop the Nyquist modes of the input fields and set the Nyquist modes of the result to zero. Products of three fields (`convolve3`, used for the determinant term of `phi3a`) are the truncated product of all three fields, evaluated on a grid with 2N points per dimension. They are not two successive 3/2-rule products, and they do not depend on the order of the fields. The reference in `test_convolver.cc` is the full double sum over wave numbers.

### White Noise File Test

| Test Name | Description |
|-----------|-------------|
| `test_white_noise_file` | Writes the white noise of `test_1lpt_sc_generic.conf` with `[setup] WhiteNoiseOnly = yes`, reads it back with `[random] generator = FILE` and compares the ICs to the reference of `test_1lpt_sc_generic`. Then the same with `DoFixing` and `DoInversion`, compared to generating the noise directly. With MPI the file is read on 2 tasks (slab-wise reading). Script: `tests/scripts/test_white_noise_file.sh`. |

## Running Tests

### Prerequisites

```bash
# Python 3 with h5py, numpy, and mpmath (or scipy)
pip3 install h5py numpy mpmath
```

### Building with Tests

```bash
# From repository root
mkdir build && cd build
cmake ..
make

# Generate reference files (only needed once, or after intentional changes)
bash ../tests/scripts/generate_references.sh

# Run all tests
ctest --output-on-failure

# Run specific test
ctest -R test_1lpt_sc_generic --verbose

# Run only MPI consistency test
ctest -R test_mpi_consistency --verbose

# Run only regression tests (exclude MPI test)
ctest -L regression -LE mpi --output-on-failure

# Run with parallel execution (note: doesn't speed up MPI test)
ctest -j4 --output-on-failure
```

### Manual Test Execution

You can also run tests manually:

```bash
cd build

# Run monofonIC with a test config
./monofonIC ../tests/configs/test_1lpt_sc_generic.conf

# Compare output to reference
python3 ../tests/scripts/compare_hdf5.py \
    ../tests/references/test_1lpt_sc_generic.hdf5 \
    test_1lpt_sc_generic.hdf5 \
    --verbose
```

## Comparison Logic

The `compare_hdf5.py` script uses **hybrid tolerance** for robust regression testing:

- **Integer datasets** (IDs, particle counts): Exact bit-for-bit comparison
- **Float datasets** (positions, velocities, masses): Relative tolerance (default: 1e-9)
- **Attributes**: Exact comparison (except build metadata like Git Tag)

This approach ensures:
- Strict correctness for discrete quantities
- Robustness against minor floating-point variations across platforms/compilers
- Sensitive detection of actual physics/algorithm changes

### Tolerance Customization

```bash
# Use stricter tolerance
python3 scripts/compare_hdf5.py ref.hdf5 test.hdf5 --rtol 1e-12

# Use looser tolerance (not recommended)
python3 scripts/compare_hdf5.py ref.hdf5 test.hdf5 --rtol 1e-8
```

## Regenerating References

You may need to regenerate reference files when:
- Intentional algorithm improvements are made
- Physics corrections are implemented
- Output format changes are introduced

**Important**: Only regenerate references after carefully verifying that the changes are correct!

### Regeneration Process

```bash
cd build

# Option 1: Use the script (recommended)
bash ../tests/scripts/generate_references.sh

# Option 2: Manual regeneration
./monofonIC ../tests/configs/test_1lpt_sc_generic.conf
mv test_1lpt_sc_generic.hdf5 ../tests/references/

# Verify tests pass with new references
ctest --output-on-failure
```

### Committing New References

After regenerating references, commit them to the repository:

```bash
git add tests/references/*.hdf5
git commit -m "Update test references after [brief description of changes]"
```

Include in your commit message:
- Why references were updated
- What physical/numerical changes occurred
- Verification that results are correct

## Adding New Tests

To add a new regression test:

### 1. Create Configuration File

Create `tests/configs/test_mytest.conf`:

```ini
[setup]
GridRes         = 32
BoxLength       = 100
zstart          = 50.0
LPTorder        = 2
DoBaryons       = no
ParticleLoad    = sc

[cosmology]
ParameterSet    = Planck2018EE+BAO+SN
transfer        = eisenstein

[random]
generator       = NGENIC
seed            = 12345

[execution]
NumThreads      = 1

[output]
format          = generic
filename        = test_mytest.hdf5
generic_out_eulerian = no
```

### 2. Register Test in CMake

Edit `tests/CMakeLists.txt` and add:

```cmake
add_regression_test(
    test_mytest
    test_mytest.conf
    test_mytest.hdf5
)
```

### 3. Generate Reference

```bash
cd build
./monofonIC ../tests/configs/test_mytest.conf
mv test_mytest.hdf5 ../tests/references/
```

### 4. Verify Test

```bash
ctest -R test_mytest --verbose
```

### 5. Update Documentation

Update this README.md to document the new test case.

## Continuous Integration

Tests run automatically on GitHub Actions for every push and pull request to the `master` branch.

The CI workflow:
1. Installs dependencies (FFTW3, GSL, HDF5, Python3, h5py)
2. Builds monofonIC
3. Generates reference files
4. Runs all regression tests
5. Reports failures with detailed output

See `.github/workflows/cmake-multi-platform.yml` for details.

### CI Test Failure

If tests fail in CI:

1. Check the GitHub Actions logs for detailed error messages
2. The comparison script will show which datasets differ and by how much
3. Verify locally:
   ```bash
   git checkout <failing-commit>
   mkdir build && cd build
   cmake .. && make
   bash ../tests/scripts/generate_references.sh
   ctest --output-on-failure
   ```

## Test Design Philosophy

### Why Small Tests?

- **Fast execution**: 32³ grid completes in seconds
- **Frequent CI runs**: Fast detection of regressions
- **Low storage**: Reference files are small (~few MB total)

### What Tests Catch

**Regression Tests:**
✓ Changes to particle positions/velocities
✓ Changes to LPT algorithm implementation
✓ Output format modifications
✓ RNG differences
✓ Cosmology calculation errors

**MPI Consistency Test:**
✓ MPI-related race conditions or non-determinism
✓ Domain decomposition errors
✓ MPI communication bugs
✓ Non-deterministic RNG across different MPI task counts


## Transfer Function Regression Tests

In addition to the full IC generation regression tests above, monofonIC includes a dedicated test suite for transfer function plugins.

### Overview

Transfer function tests validate that the transfer function plugins (CLASS, eisenstein, eisenstein_wdm) produce consistent outputs across code changes (also of the CLASS codebase).

### Test Design

**Test Program**: `test_transfer_functions`
- Standalone C++ program that directly tests transfer function plugins
- Evaluates transfer functions at 100 logarithmically-spaced k values (10⁻⁴ to 10 h/Mpc)
- Outputs 6 transfer function types: δ_matter, δ_CDM, δ_baryon, θ_matter, θ_CDM, θ_baryon
- Supports `--generate` (create references) and `--test` (compare) modes

**Reference Format**: Text files (`tests/references/transfer/`)
- Human-readable space-separated columns: k, δ_m, δ_c, δ_b, θ_m, θ_c, θ_b
- Organized by plugin: `CLASS/`, `eisenstein/`

**Comparison**: Python script (`compare_transfer_functions.py`)
- Relative tolerance: 1e-6 (relaxed, suitable for physics validation)
- Reports max relative difference and k values where failures occur

### Test Configurations

Five parameter combinations test different physics:

| Config | Description | Parameters |
|--------|-------------|------------|
| `fiducial` | Planck2018 ΛCDM baseline | ztarget=2.5 |
| `dark_energy` | w0-waCDM model | w0=-0.9, wa=0.1 |
| `massive_nu` | Massive neutrinos | m_nu1=0.06 eV |
| `low_omega_m` | Low matter density | Omega_m=0.25 |
| `high_z` | High redshift | ztarget=10 |

### Plugin Coverage

| Plugin | Configs Tested | Notes |
|--------|----------------|-------|
| `CLASS` | All 5 | Full Einstein-Boltzmann solver (requires ENABLE_CLASS=ON) |
| `eisenstein` | All 5 | Eisenstein & Hu 1999 fitting formulae |

**Total**: 10 test cases

### Running Transfer Function Tests

```bash
# Build (if not already built)
cd build
make test_transfer_functions

# Generate reference files (only needed once)
bash ../tests/scripts/generate_transfer_references.sh

# Run all transfer function tests
ctest -R test_transfer --output-on-failure

# Run specific plugin tests
ctest -R test_transfer_CLASS --verbose
ctest -R test_transfer_eisenstein --verbose

# Run specific configuration
ctest -R test_transfer_CLASS_fiducial --verbose
```

### Manual Testing

You can also run the test program directly:

```bash
cd build

# Generate reference for CLASS plugin with fiducial config
./test_transfer_functions --generate CLASS \
    ../tests/configs/transfer/fiducial.conf \
    fiducial_ref.txt

# Test against reference
./test_transfer_functions --test CLASS \
    ../tests/configs/transfer/fiducial.conf \
    ../tests/references/transfer/CLASS/fiducial.txt \
    1e-6  # optional: custom tolerance
```

### Regenerating Transfer Function References

When intentional changes are made to transfer function calculations:

```bash
cd build

# Regenerate all references
bash ../tests/scripts/generate_transfer_references.sh

# Verify tests pass
ctest -R test_transfer --output-on-failure

# Commit updated references
git add ../tests/references/transfer/
git commit -m "Update transfer function references after [description]"
```

### What These Tests Catch

✓ Transfer function calculation changes (physics or numerical)
✓ Cosmological parameter handling bugs (w0, wa, m_nu, Omega_m, ztarget)
✓ Plugin compatibility and consistency
✓ Regressions from CLASS library updates
✓ k-range and edge case handling

### Integration with CI

Transfer function tests run automatically in GitHub Actions CI:
- Executed on every push/PR to `master`
- Separate from IC generation tests 
