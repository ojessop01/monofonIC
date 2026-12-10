#!/usr/bin/env python3
"""
Automated CTest verification for finite-temperature + relative-velocity + spatially
varying sound-speed 2LPT SWIFT initial conditions in monofonIC.
"""
import sys
from pathlib import Path
import h5py
import numpy as np


def _deposit_tsc_single(pos, weights, ngrid, boxsize):
    """Single-grid 3D Triangular-Shaped-Cloud (TSC) deposition."""
    u = (pos / boxsize) * ngrid
    i0 = np.floor(u + 0.5).astype(np.int64)
    dx = u - i0
    im1 = (i0 - 1) % ngrid
    ip0 = i0 % ngrid
    ip1 = (i0 + 1) % ngrid
    wm1 = 0.5 * (0.5 - dx) ** 2
    wp0 = 0.75 - dx ** 2
    wp1 = 0.5 * (0.5 + dx) ** 2
    ix = (im1[:, 0], ip0[:, 0], ip1[:, 0])
    iy = (im1[:, 1], ip0[:, 1], ip1[:, 1])
    iz = (im1[:, 2], ip0[:, 2], ip1[:, 2])
    wx = (wm1[:, 0], wp0[:, 0], wp1[:, 0])
    wy = (wm1[:, 1], wp0[:, 1], wp1[:, 1])
    wz = (wm1[:, 2], wp0[:, 2], wp1[:, 2])
    grid = np.zeros((ngrid, ngrid, ngrid), dtype=np.float64)
    for a in range(3):
        for b in range(3):
            w_ab = weights * wx[a] * wy[b]
            for c in range(3):
                np.add.at(grid, (ix[a], iy[b], iz[c]), w_ab * wz[c])
    return grid


def _interlaced_tsc_delta_k(pos, masses, ngrid, boxsize):
    """Interlaced TSC Fourier overdensity with exact sinc^3 window deconvolution."""
    shift = 0.5 * (boxsize / ngrid)
    g1 = _deposit_tsc_single(pos % boxsize, masses, ngrid, boxsize)
    g2 = _deposit_tsc_single((pos + shift) % boxsize, masses, ngrid, boxsize)
    mean_m = np.mean(g1)
    d1k = np.fft.rfftn(g1 / mean_m - 1.0)
    d2k = np.fft.rfftn(g2 / mean_m - 1.0)
    kx_i = np.fft.fftfreq(ngrid) * (2.0 * np.pi)
    ky_i = np.fft.fftfreq(ngrid) * (2.0 * np.pi)
    kz_i = np.fft.rfftfreq(ngrid) * (2.0 * np.pi)
    phase = np.exp(0.5j * (kx_i[:, None, None] + ky_i[None, :, None] + kz_i[None, None, :]))
    dk = 0.5 * (d1k + d2k * phase)
    wx = np.sinc(np.fft.fftfreq(ngrid)) ** 3
    wy = np.sinc(np.fft.fftfreq(ngrid)) ** 3
    wz = np.sinc(np.fft.rfftfreq(ngrid)) ** 3
    return dk / (wx[:, None, None] * wy[None, :, None] * wz[None, None, :])


def main():
    if len(sys.argv) < 3:
        print("Usage: test_finite_temp_baryon_lpt.py <swift_hdf5> <thermo_transfer_txt>")
        return 1

    h5_path = Path(sys.argv[1])
    tf_path = Path(sys.argv[2])

    if not h5_path.exists():
        print(f"ERROR: Missing output file {h5_path}")
        return 1
    if not tf_path.exists():
        print(f"ERROR: Missing thermo transfer table {tf_path}")
        return 1

    with h5py.File(h5_path, "r") as f:
        assert "PartType0" in f and "PartType1" in f, "Missing PartType0 or PartType1"
        g0 = f["PartType0"]
        g1 = f["PartType1"]
        for ds in ("Coordinates", "Velocities", "Masses", "InternalEnergy", "SoundSpeed", "SmoothingLength"):
            assert ds in g0, f"Missing PartType0/{ds}"

        box_Mpc = float(f["Header"].attrs["BoxSize"][0])
        xb = g0["Coordinates"][:]
        xc = g1["Coordinates"][:]
        u = g0["InternalEnergy"][:]
        cs = g0["SoundSpeed"][:]
        mb = g0["Masses"][:]
        mc = g1["Masses"][:]
        vb = g0["Velocities"][:]
        vc = g1["Velocities"][:]

        # Verify finite, strictly positive thermodynamic fields with physical spatial variations
        assert np.all(np.isfinite(u)) and np.all(u > 0.0), "Invalid InternalEnergy values"
        assert np.all(np.isfinite(cs)) and np.all(cs > 0.0), "Invalid SoundSpeed values"
        assert np.all(np.isfinite(mb)) and np.all(mb > 0.0), "Non-positive baryon particle mass"

        # Adiabatic ideal-gas consistency: c_s = sqrt(gamma * (gamma - 1) * u) for gamma = 5/3
        cs_expected = np.sqrt((5.0 / 3.0) * (2.0 / 3.0) * u)
        rel_cs_u = np.max(np.abs(cs - cs_expected) / cs_expected)
        assert rel_cs_u < 1e-12, f"SoundSpeed inconsistent with InternalEnergy: max rel diff = {rel_cs_u}"

        # Deterministic Planck 2018 z=99 thermodynamic & streaming reference checks (A9)
        mean_cs = float(np.mean(cs))
        frac_std_cs = float(np.std(cs) / mean_cs)
        assert abs(mean_cs - 1.3609) < 0.004, f"Unexpected mean adiabatic sound speed at z=99: {mean_cs}"
        assert 0.0065 < frac_std_cs < 0.0115, f"Unexpected SoundSpeed fractional RMS: {frac_std_cs}"

        # Coherent streaming velocity conservation in CoM frame
        # Omega_b / Omega_m * <v_b> + Omega_c / Omega_m * <v_c> == 0
        cosmo = f["ICs_parameters/Cosmology"]
        ob = float(cosmo.attrs["Omega_b"])
        oc = float(cosmo.attrs["Omega_c"])
        h_par = float(cosmo.attrs["H0"]) / 100.0
        fb = ob / (ob + oc)
        fc = oc / (ob + oc)
        v_com = fb * vb.mean(axis=0) + fc * vc.mean(axis=0)
        assert np.linalg.norm(v_com) < 1e-3, f"CoM velocity drift nonzero: {v_com}"

        v_rel = vb.mean(axis=0) - vc.mean(axis=0)
        assert abs(v_rel[1]) < 1e-3 and abs(v_rel[2]) < 1e-3, (
            f"Unexpected transverse coherent streaming velocity vector: {v_rel}"
        )
        # StreamingVelocitySigma = 1.5 is anchored on CLASS sigma_vbc(z_start = 99) = 3.101 km/s -> 4.652 km/s.
        # Scaling sigma_vbc(z_drag) by a^-1 would give 1.5 * 2.76 = 4.14 km/s instead.
        assert abs(v_rel[0] - 4.652) < 0.025, f"Streaming velocity off Planck-2018 z=99 reference: {v_rel[0]} km/s"

    tf_data = np.loadtxt(tf_path)
    assert tf_data.shape[1] == 12 and tf_data.shape[0] > 50, "Malformed input_thermo_transfer.txt"
    k_col = tf_data[:, 0]
    dc_lin = tf_data[:, 1] + 1j * tf_data[:, 2]
    db_lin = tf_data[:, 3] + 1j * tf_data[:, 4]
    rc_col = np.abs(dc_lin)
    rb_col = np.abs(db_lin)
    # High-k Jeans + streaming suppression: |delta_b| / |delta_c| must drop strongly above k ~ 100 h/Mpc
    low_k = k_col < 0.05
    high_k = (k_col > 150.0) & (k_col < 400.0)
    if np.any(low_k) and np.any(high_k):
        ratio_low = np.mean(rb_col[low_k] / rc_col[low_k])
        ratio_high = np.mean(rb_col[high_k] / rc_col[high_k])
        assert ratio_high < 0.35 * ratio_low, (
            f"Expected strong Jeans+streaming suppression at high k: low={ratio_low}, high={ratio_high}"
        )

    # Particle P_b(k) / P_c(k) check against input_thermo_transfer.txt (evaluated at mu = 1 along +x streaming, A9)
    n_cbrt = int(round(xb.shape[0] ** (1.0 / 3.0)))
    ng_dep = 2 * n_cbrt
    dk_b = _interlaced_tsc_delta_k(xb, mb, ng_dep, box_Mpc)
    dk_c = _interlaced_tsc_delta_k(xc, mc, ng_dep, box_Mpc)
    box_hMpc = box_Mpc * h_par
    kx = np.fft.fftfreq(ng_dep, d=box_hMpc / ng_dep) * (2.0 * np.pi)
    ky = np.fft.fftfreq(ng_dep, d=box_hMpc / ng_dep) * (2.0 * np.pi)
    kz = np.fft.rfftfreq(ng_dep, d=box_hMpc / ng_dep) * (2.0 * np.pi)
    kmag = np.sqrt(kx[:, None, None] ** 2 + ky[None, :, None] ** 2 + kz[None, None, :] ** 2)
    with np.errstate(divide="ignore", invalid="ignore"):
        mu_abs = np.where(kmag > 0.0, np.abs(kx[:, None, None]) / kmag, 0.0)

    k_nyq = np.pi * n_cbrt / box_hMpc
    par_mask = (kmag >= 5.0) & (kmag <= 0.72 * k_nyq) & (mu_abs >= 0.85)
    assert np.count_nonzero(par_mask) >= 15, "Too few parallel Fourier modes for P_b/P_c check"
    # Compare mode-weighted <P_b>/<P_c> in parallel cone (mu >= 0.85) against linear transfer table (mu = 1)
    k_modes = kmag[par_mask]
    pb_modes = np.abs(dk_b[par_mask]) ** 2
    pc_modes = np.abs(dk_c[par_mask]) ** 2
    lin_ratio_sq = np.interp(np.log(k_modes), np.log(k_col), (rb_col / np.maximum(1e-30, rc_col)) ** 2)
    meas_ratio = float(np.sum(pb_modes) / np.sum(pc_modes))
    pred_ratio = float(np.sum(lin_ratio_sq * pc_modes) / np.sum(pc_modes))
    assert abs(meas_ratio - pred_ratio) < 0.06, (
        f"Parallel-cone particle P_b/P_c={meas_ratio:.4f} disagrees with linear transfer={pred_ratio:.4f}"
    )

    # Mass mode: on BAO scales (k << k_J) delta_bc_mass must be finite
    dm_col = tf_data[:, 5]
    assert np.all(np.isfinite(dm_col)), "Non-finite delta_bc_mass"

    print(
        f"PASS: <c_s>={mean_cs:.4f} km/s (RMS={frac_std_cs*100:.2f}%), "
        f"<v_bc>_x={v_rel[0]:.4f} km/s, P_b/P_c(par)={meas_ratio:.4f} (lin={pred_ratio:.4f}), "
        f"|<v_CoM>|={np.linalg.norm(v_com):.2e} km/s"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
