#!/usr/bin/env python3
"""
Analytical regression test for a plane wave in an external tidal field.

A single plane wave has no 2LPT term of its own, so phi2 is the tidal term only:
phi2 = -g2 (sum_i lambda_i + 4/3 sum_i lambda_i k_i^2 / k^2) phi
"""
from __future__ import annotations

import argparse
import configparser
import pathlib

import h5py
import numpy as np

from plane_wave_test_utils import (
    compute_growth_factors,
    coordinate_grid,
    read_simulation_parameters,
    summarize_field,
)


def main() -> None:
    parser = argparse.ArgumentParser(description="Validate the external tidal term of phi2.")
    parser.add_argument("--diag", type=pathlib.Path, required=True, help="diagnostic HDF5 file")
    parser.add_argument("--config", type=pathlib.Path, required=True, help="config file path")
    args = parser.parse_args()

    params = read_simulation_parameters(args.config)
    g1, g2, *_ = compute_growth_factors(params["zstart"], params["omega_m"], params["omega_de"])

    cfg = configparser.ConfigParser()
    cfg.read(args.config)
    lam = np.array([cfg.getfloat("cosmology", f"LSS_aniso_l{x}") for x in "xyz"])
    mode = np.array([cfg.getint("testing_plane_wave", f"mode_{x}") for x in "xyz"])
    amplitude = cfg.getfloat("testing_plane_wave", "phi_amplitude")

    kvec = 2.0 * np.pi / params["box_length"] * mode
    tide = lam.sum() + 4.0 / 3.0 * (lam * kvec**2).sum() / (kvec**2).sum()

    with h5py.File(args.diag, "r") as handle:
        q = coordinate_grid(params["box_length"], handle["grad_phi1_x"].shape[0])
        wave = -amplitude * np.sin(sum(k * x for k, x in zip(kvec, q)))
        for k, x in zip(kvec, "xyz"):
            summarize_field(f"grad_phi1_{x}", handle[f"grad_phi1_{x}"][...], g1 * k * wave)
            summarize_field(f"grad_phi2_{x}", handle[f"grad_phi2_{x}"][...], -g2 * tide * k * wave)

    print("Plane wave in an external tidal field matches the analytical expectation.")


if __name__ == "__main__":
    main()
