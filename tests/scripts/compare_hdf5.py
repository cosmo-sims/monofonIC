#!/usr/bin/env python3
"""
HDF5 comparison script for monofonIC regression tests.

Compares two HDF5 files with hybrid tolerance:
- Integer datasets: exact bit-for-bit comparison
- Float datasets: relative tolerance comparison (default 1e-10)

With --single-precision (output of a single precision build against a double precision reference),
float datasets may differ in dtype and must agree to SINGLE_RTOL times their largest absolute value,
float attributes to SINGLE_ATTR_RTOL, and particles are matched by ParticleIDs if only their order
differs. Particles on a face of a SWIFT top-level cell can change cell with the last bit of their
position, so of the SWIFT cell tree only the total particle counts are compared. The 'Precision'
attribute is not compared.

Exit codes:
  0 - Files match within tolerance
  1 - Files differ
  2 - Error (file not found, cannot read, etc.)
"""

import sys
import argparse
import numpy as np
import h5py

SINGLE_RTOL = 1e-5       # datasets, relative to the largest absolute value of the dataset
SINGLE_ATTR_RTOL = 1e-6  # attributes


def is_integer_dtype(dtype):
    """Check if numpy dtype is an integer type."""
    return np.issubdtype(dtype, np.integer)


def is_float_dtype(dtype):
    """Check if numpy dtype is a floating point type."""
    return np.issubdtype(dtype, np.floating)


def compare_datasets(dataset1, dataset2, name, rtol=1e-10, atol=1e-14, single=False, order=None):
    """
    Compare two HDF5 datasets with appropriate tolerance.

    Args:
        dataset1: First HDF5 dataset
        dataset2: Second HDF5 dataset
        name: Name of the dataset (for error reporting)
        rtol: Relative tolerance for float comparison
        atol: Absolute tolerance for float comparison
        single: single precision comparison (see module docstring)
        order: (index1, index2) that bring the particles of both datasets into the same order, or None

    Returns:
        (bool, str): (True if match, error message if no match)
    """
    # Check shapes match
    if dataset1.shape != dataset2.shape:
        return False, f"Shape mismatch: {dataset1.shape} vs {dataset2.shape}"

    # Check dtypes match
    floats = is_float_dtype(dataset1.dtype) and is_float_dtype(dataset2.dtype)
    if dataset1.dtype != dataset2.dtype and not (single and floats):
        return False, f"Dtype mismatch: {dataset1.dtype} vs {dataset2.dtype}"

    # Read data
    data1 = dataset1[...]
    data2 = dataset2[...]

    # SWIFT cell tree: cell membership of particles on cell faces depends on the last bit
    if single and name.replace("//", "/").startswith("/Cells/OffsetsInFile/"):
        return True, ""
    if single and name.replace("//", "/").startswith("/Cells/Counts/"):
        if np.sum(data1) != np.sum(data2):
            return False, f"Total particle count mismatch: {np.sum(data1)} vs {np.sum(data2)}"
        return True, ""

    if order is not None and data1.ndim > 0 and len(data1) == len(order[0]):
        data1 = data1[order[0]]
        data2 = data2[order[1]]

    if single and floats:
        d1 = data1.astype(np.float64)
        d2 = np.asarray(data2, dtype=np.float64)
        # as np.allclose in double precision: NaN never matches, infinities must agree exactly
        n_nan = int(np.count_nonzero(np.isnan(d1)) + np.count_nonzero(np.isnan(d2)))
        if n_nan:
            return False, f"Float data mismatch: {n_nan} NaN values"
        finite = np.isfinite(d1)
        if not np.array_equal(finite, np.isfinite(d2)) or not np.array_equal(d1[~finite], d2[~finite]):
            return False, "Float data mismatch: infinite values differ"
        d1, d2 = d1[finite], d2[finite]
        scale = np.max(np.abs(d1)) if d1.size else 0.0
        max_abs_diff = np.max(np.abs(d1 - d2)) if d1.size else 0.0
        if max_abs_diff > SINGLE_RTOL * scale:
            return False, (f"Float data mismatch: max_abs_diff={max_abs_diff:.3e}, "
                           f"relative to max |value| {max_abs_diff / scale:.3e} (tolerance {SINGLE_RTOL:.0e})")
        return True, ""

    # Integer comparison: exact match
    if is_integer_dtype(dataset1.dtype):
        if not np.array_equal(data1, data2):
            diff_mask = data1 != data2
            num_diff = np.sum(diff_mask)
            return False, f"Integer data mismatch: {num_diff}/{data1.size} elements differ"
        return True, ""

    # Float comparison: relative tolerance
    elif is_float_dtype(dataset1.dtype):
        if not np.allclose(data1, data2, rtol=rtol, atol=atol):
            # Compute relative and absolute differences
            abs_diff = np.abs(data1 - data2)
            rel_diff = abs_diff / (np.abs(data1) + atol)
            max_abs_diff = np.max(abs_diff)
            max_rel_diff = np.max(rel_diff)
            return False, (f"Float data mismatch: max_abs_diff={max_abs_diff:.3e}, "
                          f"max_rel_diff={max_rel_diff:.3e} (rtol={rtol:.3e})")
        return True, ""

    # String or other types: exact comparison
    else:
        if not np.array_equal(data1, data2):
            return False, "Data mismatch (non-numeric)"
        return True, ""


def compare_attributes(attrs1, attrs2, name, rtol=1e-9, atol=1e-14, single=False):
    """
    Compare attributes of two HDF5 objects.

    Args:
        attrs1: First attribute dict
        attrs2: Second attribute dict
        name: Name of the object (for error reporting)
        rtol: Relative tolerance for floating-point attributes
        atol: Absolute tolerance for floating-point attributes

    Returns:
        (bool, str): (True if match, error message if no match)
    """
    # Attributes to skip (metadata that changes between builds)
    SKIP_ATTRIBUTES = {
        'Git Tag',           # Version tag, different between builds
        'Git Revision',      # Git commit hash, different between builds
        'Git Branch',        # Git branch name, may differ
        'Build Time',        # Compilation timestamp
        'Build Date',        # Compilation date
        'Build Type',        # CMake build type
        'Compiler',          # Compiler version
        'FFTW Version',      # Library versions, different between machines
        'HDF5 Version',
        'CLASS Revision',    # CLASS version, may differ
        'CLASS Tag',
        'config_basepath',   # Absolute path of the config file
        'MPI Ranks',         # Parallel layout, differs in MPI consistency tests
        'Threads',
    }

    # Check all keys present in both
    keys1 = set(attrs1.keys())
    keys2 = set(attrs2.keys())

    if keys1 != keys2:
        missing_in_2 = keys1 - keys2
        missing_in_1 = keys2 - keys1
        msg = ""
        if missing_in_2:
            msg += f"Missing in file2: {missing_in_2}. "
        if missing_in_1:
            msg += f"Missing in file1: {missing_in_1}."
        return False, msg

    # Compare each attribute
    for key in keys1:
        # Skip metadata attributes
        if key in SKIP_ATTRIBUTES or (single and key == 'Precision'):
            continue

        val1 = attrs1[key]
        val2 = attrs2[key]

        # Handle scalar vs array
        if np.isscalar(val1):
            val1 = np.array([val1])
        if np.isscalar(val2):
            val2 = np.array([val2])

        # Convert to arrays for comparison
        val1 = np.asarray(val1)
        val2 = np.asarray(val2)

        if val1.dtype != val2.dtype:
            return False, f"Attribute '{key}' dtype mismatch: {val1.dtype} vs {val2.dtype}"

        # Floating-point attributes are computed values (e.g. sigma_8), which
        # differ in the last bits between platforms: use the dataset tolerance
        if np.issubdtype(val1.dtype, np.floating):
            if val1.shape != val2.shape or not np.allclose(val1, val2, rtol=rtol, atol=atol):
                return False, f"Attribute '{key}' value mismatch: {val1} vs {val2}"
        elif not np.array_equal(val1, val2):
            return False, f"Attribute '{key}' value mismatch: {val1} vs {val2}"

    return True, ""


def particle_order(group1, group2):
    """Indices that sort both groups by ParticleIDs, if they hold the same IDs in a different order."""
    if "ParticleIDs" not in group1 or "ParticleIDs" not in group2:
        return None
    ids1 = group1["ParticleIDs"][...]
    ids2 = group2["ParticleIDs"][...]
    if ids1.shape != ids2.shape or np.array_equal(ids1, ids2):
        return None
    index1 = np.argsort(ids1, kind="stable")
    index2 = np.argsort(ids2, kind="stable")
    if not np.array_equal(ids1[index1], ids2[index2]):
        return None
    return index1, index2


def compare_groups_recursive(group1, group2, path="/", rtol=1e-9, atol=1e-14, verbose=False, single=False):
    """
    Recursively compare two HDF5 groups.

    Args:
        group1: First HDF5 group
        group2: Second HDF5 group
        path: Current path in HDF5 hierarchy
        rtol: Relative tolerance for float comparison
        atol: Absolute tolerance for float comparison
        verbose: Print detailed comparison info
        single: single precision comparison (see module docstring)

    Returns:
        (bool, list): (True if match, list of error messages)
    """
    errors = []
    attr_rtol = SINGLE_ATTR_RTOL if single else rtol
    order = particle_order(group1, group2) if single else None

    # Compare attributes
    match, msg = compare_attributes(group1.attrs, group2.attrs, path, attr_rtol, atol, single)
    if not match:
        errors.append(f"{path} [attributes]: {msg}")

    # Check all keys present in both groups
    keys1 = set(group1.keys())
    keys2 = set(group2.keys())

    if keys1 != keys2:
        missing_in_2 = keys1 - keys2
        missing_in_1 = keys2 - keys1
        if missing_in_2:
            errors.append(f"{path}: Missing in file2: {missing_in_2}")
        if missing_in_1:
            errors.append(f"{path}: Missing in file1: {missing_in_1}")
        # Continue with common keys
        keys_common = keys1 & keys2
    else:
        keys_common = keys1

    # Compare each item
    for key in sorted(keys_common):
        item1 = group1[key]
        item2 = group2[key]
        item_path = f"{path}{key}" if path == "/" else f"{path}/{key}"

        # Check if both are the same type (group or dataset)
        if isinstance(item1, h5py.Group) and isinstance(item2, h5py.Group):
            if verbose:
                print(f"Comparing group: {item_path}")
            _, sub_errors = compare_groups_recursive(item1, item2, item_path + "/",
                                                     rtol, atol, verbose, single)
            errors.extend(sub_errors)

        elif isinstance(item1, h5py.Dataset) and isinstance(item2, h5py.Dataset):
            if verbose:
                print(f"Comparing dataset: {item_path}")
            match, msg = compare_datasets(item1, item2, item_path, rtol, atol, single, order)
            if not match:
                errors.append(f"{item_path}: {msg}")

            # Also compare dataset attributes
            match, msg = compare_attributes(item1.attrs, item2.attrs, item_path, attr_rtol, atol, single)
            if not match:
                errors.append(f"{item_path} [attributes]: {msg}")

        else:
            errors.append(f"{item_path}: Type mismatch (group vs dataset)")

    return len(errors) == 0, errors


def compare_hdf5_files(file1_path, file2_path, rtol=1e-10, atol=1e-14, verbose=False, single=False):
    """
    Compare two HDF5 files.

    Args:
        file1_path: Path to first HDF5 file
        file2_path: Path to second HDF5 file
        rtol: Relative tolerance for float comparison
        atol: Absolute tolerance for float comparison
        verbose: Print detailed comparison info

    Returns:
        (bool, list): (True if files match, list of error messages)
    """
    try:
        with h5py.File(file1_path, 'r') as f1, h5py.File(file2_path, 'r') as f2:
            return compare_groups_recursive(f1, f2, rtol=rtol, atol=atol, verbose=verbose, single=single)
    except FileNotFoundError as e:
        return False, [f"File not found: {e}"]
    except Exception as e:
        return False, [f"Error reading HDF5 files: {e}"]


def main():
    parser = argparse.ArgumentParser(
        description="Compare two HDF5 files for monofonIC regression testing",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Comparison strategy:
  - Integer datasets: exact bit-for-bit comparison
  - Float datasets: relative tolerance comparison (default rtol=1e-9)
  - Attributes: exact comparison (except build metadata)

Exit codes:
  0 - Files match within tolerance
  1 - Files differ
  2 - Error (file not found, cannot read, etc.)
        """
    )

    parser.add_argument("file1", help="First HDF5 file (reference)")
    parser.add_argument("file2", help="Second HDF5 file (test output)")
    parser.add_argument("--rtol", type=float, default=1e-9,
                       help="Relative tolerance for float comparison (default: 1e-9)")
    parser.add_argument("--atol", type=float, default=1e-14,
                       help="Absolute tolerance for float comparison (default: 1e-14)")
    parser.add_argument("--single-precision", action="store_true",
                       help=f"Output of a single precision build: float datasets may differ in dtype and must agree "
                            f"to {SINGLE_RTOL:.0e} of their largest value, attributes to {SINGLE_ATTR_RTOL:.0e}; "
                            f"particles are matched by ParticleIDs")
    parser.add_argument("-v", "--verbose", action="store_true",
                       help="Print detailed comparison information")

    args = parser.parse_args()

    if args.verbose:
        print(f"Comparing HDF5 files:")
        print(f"  Reference: {args.file1}")
        print(f"  Test:      {args.file2}")
        print(f"  Tolerances: rtol={args.rtol:.3e}, atol={args.atol:.3e}")
        print()

    match, errors = compare_hdf5_files(args.file1, args.file2,
                                       rtol=args.rtol, atol=args.atol,
                                       verbose=args.verbose, single=args.single_precision)

    if match:
        if args.single_precision:
            print(f"✓ Files match within single precision tolerance ({SINGLE_RTOL:.0e} of the largest value)")
        else:
            print(f"✓ Files match within tolerance (rtol={args.rtol:.3e})")
        return 0
    else:
        print(f"✗ Files differ! Found {len(errors)} difference(s):")
        for i, error in enumerate(errors, 1):
            print(f"  {i}. {error}")

        # Check if it's a real error (file not found, etc.)
        if any("not found" in err.lower() or "error reading" in err.lower()
               for err in errors):
            return 2
        return 1


if __name__ == "__main__":
    sys.exit(main())
