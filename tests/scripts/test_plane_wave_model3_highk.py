#!/usr/bin/env python3
"""
Analytical regression test for plane-wave model 3 at a high wave number.

The mode number m of the plane waves is chosen such that N/4 <= m < N/2: the waves are
resolved by the grid, but products of two of them (wave number 2m) are not. The grid can
then only hold the analytical solution truncated to the wave numbers |k_i| < N/2, and
the test checks that the code returns exactly this truncation.

For phi(3a) this is sensitive to how the product of three fields is evaluated: it has
to be truncated only once, at the end. Truncating the product of the first two fields
before multiplying with the third one loses modes that the third factor maps back to
resolved wave numbers.

phi(3b) and A(3) are not checked: they are built from phi(2), which the grid only
holds in truncated form, so that they do not follow from the analytical expressions.
"""
from __future__ import annotations

import argparse
import configparser
import pathlib

import h5py
import numpy as np

from plane_wave_test_utils import compute_growth_factors, read_simulation_parameters
from test_plane_wave_model3 import build_expectations

DATASETS = ("grad_phi1_x", "grad_phi2_x", "grad_phi3a_x")
REFINE = 4  # the analytical solution has wave numbers up to 3m < REFINE * N / 2


def read_mode(config_path: pathlib.Path) -> int:
    parser = configparser.ConfigParser(inline_comment_prefixes=("#", ";"))
    with config_path.open("r", encoding="utf-8") as handle:
        parser.read_file(handle)
    return parser.getint("testing_plane_wave", "mode_x")


def truncate(fine: np.ndarray, resolution: int) -> np.ndarray:
    """
    Truncate a field given on the fine grid to the wave numbers |k_i| < resolution/2
    and return it at the points of the grid with the given resolution.
    """
    spectrum = np.fft.fftn(fine)
    keep = np.abs(np.fft.fftfreq(fine.shape[0], 1.0 / fine.shape[0])) < resolution / 2
    spectrum *= keep[:, None, None] * keep[None, :, None] * keep[None, None, :]
    return np.fft.ifftn(spectrum).real[::REFINE, ::REFINE, ::REFINE]


def main() -> None:
    parser = argparse.ArgumentParser(description="Validate plane-wave model 3 output at a high wave number.")
    parser.add_argument("--diag", type=pathlib.Path, required=True, help="diagnostic HDF5 file")
    parser.add_argument("--config", type=pathlib.Path, required=True, help="config file path")
    parser.add_argument("--rtol", type=float, default=1.0e-4, help="tolerance relative to the maximum of the analytical solution")
    args = parser.parse_args()

    params = read_simulation_parameters(args.config)
    mode = read_mode(args.config)
    growth = compute_growth_factors(params["zstart"], params["omega_m"], params["omega_de"])

    with h5py.File(args.diag, "r") as handle:
        resolution = handle["grad_phi1_x"].shape[0]
        fine = REFINE * resolution
        if not resolution / 4 <= mode < resolution / 2 or fine % mode != 0:
            raise RuntimeError(f"mode_x = {mode} is not suited for this test at resolution {resolution}")

        # the solution has the period L/m: evaluate one period on the fine grid and repeat it
        period = build_expectations(params["box_length"] / mode, fine // mode, *growth)
        failed = []
        for dataset in DATASETS:
            full = np.tile(period[dataset], (mode, mode, mode))
            expected = truncate(full, resolution)
            # relative to the full solution, since its truncation can vanish (grad_phi2_x if 2m = N/2)
            error = float(np.max(np.abs(handle[dataset][...] - expected)) / np.max(np.abs(full)))
            print(f"{dataset:>16s} : max_abs_error / max_abs = {error:.3e}")
            if not error < args.rtol:
                failed.append(dataset)

    if failed:
        raise AssertionError(f"{', '.join(failed)} failed tolerance check (rtol={args.rtol:.1e})")
    print("Plane-wave model 3 diagnostics at high wave number match the truncated analytical expectations.")


if __name__ == "__main__":
    main()
