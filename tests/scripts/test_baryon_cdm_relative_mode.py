#!/usr/bin/env python3
"""Check DoBaryonCDMRelativeMode = no against the default, without a stored reference.

Usage: test_baryon_cdm_relative_mode.py <monofonIC> <config> <work_dir>

The config has DoBaryonCDMRelativeMode = no and DoBaryonVrel = yes. It is run as is and with
the default (DoBaryonCDMRelativeMode = yes, DoBaryonVrel = no). The two runs must have identical
positions and velocities (the relative velocity is ignored without the relative mode), uniform
masses for both species without the relative mode, perturbed masses with it, and the SWIFT header
must record that no relative velocity was applied. Comparing two runs of the same build keeps the
test independent of small differences between CLASS builds.
"""
import os
import re
import subprocess
import sys

import h5py
import numpy as np


def run(exe, config_text, name, work_dir):
    run_dir = os.path.join(work_dir, name)
    os.makedirs(run_dir, exist_ok=True)
    config = os.path.join(run_dir, name + ".conf")
    output = name + ".hdf5"
    config_text = re.sub(r"(?m)^filename\s*=.*$", "filename        = " + output, config_text)
    with open(config, "w") as f:
        f.write(config_text)
    with open(os.path.join(run_dir, "run.log"), "w") as log:
        rc = subprocess.run([exe, config], cwd=run_dir, stdout=log, stderr=subprocess.STDOUT).returncode
    if rc != 0:
        sys.exit(f"FAIL: monofonIC exited with {rc} for {name} (see {run_dir}/run.log)")
    with open(os.path.join(run_dir, "run.log")) as log:
        text = log.read()
    return os.path.join(run_dir, output), text


def sorted_by_id(f, group, name):
    order = np.argsort(f[group + "/ParticleIDs"][...])
    return f[group + "/" + name][...][order]


def main():
    exe, config_path, work_dir = sys.argv[1:4]
    with open(config_path) as f:
        no_mode = f.read()
    default = re.sub(r"(?m)^DoBaryonCDMRelativeMode\s*=.*$", "DoBaryonCDMRelativeMode = yes", no_mode)
    default = re.sub(r"(?m)^DoBaryonVrel\s*=.*$", "DoBaryonVrel    = no", default)

    out_no, log_no = run(exe, no_mode, "no_relative_mode", work_dir)
    out_default, _ = run(exe, default, "default", work_dir)

    failures = []
    if "is ignored with DoBaryonCDMRelativeMode = no" not in log_no:
        failures.append("no warning that DoBaryonVrel is ignored")
    with h5py.File(out_no, "r") as a, h5py.File(out_default, "r") as b:
        if int(a["ICs_parameters"].attrs["Baryons Relative Velocity"]) != 0:
            failures.append("header records a relative velocity")
        for group, species in (("PartType0", "baryons"), ("PartType1", "CDM")):
            for name in ("Coordinates", "Velocities"):
                if not np.array_equal(sorted_by_id(a, group, name), sorted_by_id(b, group, name)):
                    failures.append(f"{species}: {name} differ from the default run")
            m_no, m_def = a[group + "/Masses"][...], b[group + "/Masses"][...]
            spread_no = (m_no.max() - m_no.min()) / m_no.mean()
            spread_def = np.std(m_def) / np.mean(m_def)
            print(f"{species}: mass spread without the mode {spread_no:.2e}, rms/mean with it {spread_def:.2e}")
            if spread_no > 1e-12:
                failures.append(f"{species}: masses not uniform without the relative mode")
            if spread_def < 1e-4:
                failures.append(f"{species}: default masses are not perturbed, so the test checks nothing")
            if abs(m_no.sum() / m_def.sum() - 1.0) > 1e-12:
                failures.append(f"{species}: total mass differs from the default run")

    if failures:
        sys.exit("FAIL: " + "; ".join(failures))
    print("PASS")


if __name__ == "__main__":
    main()
