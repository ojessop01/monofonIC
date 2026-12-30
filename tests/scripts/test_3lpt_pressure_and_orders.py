#!/usr/bin/env python3
"""CTest for 3LPT order separation (T5) and third-order baryon pressure, temperature,
and streaming physics (T1) in monofonIC.

Checks:
1. Exact order-by-order additivity: full 3LPT == (isolate=1) + (isolate=2) + (isolate=3)
   for positions, velocities, temperatures, and internal energies with streaming + pressure + perturbed recomb ON.
2. Third-order pressure & temperature isolation (DoBaryon2LPTSoundSpeed=yes vs no at isolate=3)
   and exact 2^3 = 8 amplitude scaling under A_s -> 4 A_s (both longitudinal and vortical curl).
3. Physical 3rd-order Eulerian Kelvin circulation cancellation and 3rd-order adiabatic compression
   correlation in the low-z post-Compton regime (zstart = 19, DoRemoveCornerModes = yes).
"""
from concurrent.futures import ThreadPoolExecutor
import os
import subprocess
import sys
from pathlib import Path
import h5py
import numpy as np


def write_conf(path: Path, overrides: dict):
    cfg = dict(
        GridRes=16,
        BoxLength=2.0,
        zstart=99.0,
        LPTorder=3,
        DoBaryons="yes",
        DoBaryonFiniteTemp="yes",
        DoBaryonPerturbedRecomb="yes",
        DoBaryon2LPTSoundSpeed="yes",
        DoBaryon3LPT="yes",
        BaryonTimeQuadPoints=8,
        BaryonMassPerturbations="auto",
        BaryonLPTIsolateOrder=0,
        DoStreamingVelocity="no",
        StreamingVelocity_kms=3.7,
        BaryonStreamingMuPoints=-1,
        StreamingVelocityX_kms=1.0,
        StreamingVelocityY_kms=0.0,
        StreamingVelocityZ_kms=0.0,
        DoFixing="yes",
        DoInversion="no",
        DoRemoveCornerModes="no",
        ParticleLoad="sc",
        A_s=2.105e-9,
        NumThreads=8,
    )
    cfg.update(overrides)
    lines = [
        "[setup]",
        f"GridRes = {cfg['GridRes']}",
        f"BoxLength = {cfg['BoxLength']}",
        f"zstart = {cfg['zstart']}",
        f"LPTorder = {cfg['LPTorder']}",
        f"DoBaryons = {cfg['DoBaryons']}",
        f"DoBaryonFiniteTemp = {cfg['DoBaryonFiniteTemp']}",
        f"DoBaryonPerturbedRecomb = {cfg['DoBaryonPerturbedRecomb']}",
        f"DoBaryon2LPTSoundSpeed = {cfg['DoBaryon2LPTSoundSpeed']}",
        f"DoBaryon3LPT = {cfg['DoBaryon3LPT']}",
        f"BaryonTimeQuadPoints = {cfg['BaryonTimeQuadPoints']}",
        f"BaryonMassPerturbations = {cfg['BaryonMassPerturbations']}",
        f"BaryonLPTIsolateOrder = {cfg['BaryonLPTIsolateOrder']}",
        f"DoStreamingVelocity = {cfg['DoStreamingVelocity']}",
        f"StreamingVelocity_kms = {cfg['StreamingVelocity_kms']}",
        f"BaryonStreamingMuPoints = {cfg['BaryonStreamingMuPoints']}",
        f"StreamingVelocityX_kms = {cfg['StreamingVelocityX_kms']}",
        f"StreamingVelocityY_kms = {cfg['StreamingVelocityY_kms']}",
        f"StreamingVelocityZ_kms = {cfg['StreamingVelocityZ_kms']}",
        f"DoFixing = {cfg['DoFixing']}",
        f"DoInversion = {cfg['DoInversion']}",
        f"DoRemoveCornerModes = {cfg['DoRemoveCornerModes']}",
        f"ParticleLoad = {cfg['ParticleLoad']}",
        "",
        "[cosmology]",
        "ParameterSet = none",
        "Omega_m = 0.30964",
        "Omega_b = 0.04897",
        "Omega_L = 0.69036",
        "H0 = 67.66",
        "n_s = 0.9665",
        f"A_s = {cfg['A_s']}",
        "k_p = 0.05",
        "Tcmb = 2.7255",
        "YHe = 0.2454",
        "N_ur = 3.046",
        "m_nu1 = 0.0",
        "m_nu2 = 0.0",
        "m_nu3 = 0.0",
        "w_0 = -1.0",
        "w_a = 0.0",
        "ZeroRadiation = false",
        "transfer = CLASS",
        "ztarget = 0.0",
        "",
        "[random]",
        "generator = NGENIC",
        "seed = 12345",
        "",
        "[execution]",
        f"NumThreads = {cfg['NumThreads']}",
        "",
        "[output]",
        "relative_to_config = yes",
        "format = generic",
        "filename = ics.hdf5",
    ]
    path.write_text("\n".join(lines) + "\n")


def run_case(exe: str, work_dir: Path, tag: str, overrides: dict):
    rdir = work_dir / tag
    rdir.mkdir(parents=True, exist_ok=True)
    conf = rdir / "run.conf"
    h5 = rdir / "ics.hdf5"
    if h5.exists():
        h5.unlink()
    write_conf(conf, overrides)
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(overrides.get("NumThreads", 8))
    env["HDF5_USE_FILE_LOCKING"] = "FALSE"
    res = subprocess.run([exe, str(conf)], cwd=str(rdir), env=env,
                         stdin=subprocess.DEVNULL, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"monofonIC failed on {tag}:\n{res.stdout[-2000:]}")
    out = {}
    with h5py.File(h5, "r") as f:
        for k in f.keys():
            if isinstance(f[k], h5py.Dataset):
                out[k] = f[k][:].astype(np.float64)
    # Read background T_b(z_start) and c_s,ad(z_start) from header of thermo transfer table (6-sig-fig check)
    tf_lines = (rdir / "run_input_thermo_transfer.txt").read_text().splitlines()
    T0_hdr = float(tf_lines[1].split("T_b(z_start) [K] =")[1].split(",")[0])
    cs0_hdr = float(tf_lines[2].split("c_s,ad(z_start) [km/s] =")[1].split(",")[0])
    u0_hdr = cs0_hdr ** 2 / ((5.0 / 3.0) * (2.0 / 3.0))
    # Exact unrounded background mean (since delta_T and delta_cs2 have zero DC mode)
    T0 = float(np.mean(out["BA_temperature"]))
    u0 = float(np.mean(out["BA_internal_energy"]))
    assert abs(T0 - T0_hdr) < 1e-2 and abs(u0 - u0_hdr) < 1e-3, f"Header T0/u0 mismatch: {T0} vs {T0_hdr}"
    out["_T0"] = T0
    out["_u0"] = u0
    return out


def curl_norm(vx, vy, vz, L):
    N = vx.shape[0]
    kfac = 2.0 * np.pi / L
    nh = N // 2
    kx = np.where(np.abs(np.fft.fftfreq(N) * N) == nh, 0.0, np.fft.fftfreq(N) * N * kfac)
    kz = np.where(np.arange(nh + 1) == nh, 0.0, np.fft.rfftfreq(N) * N * kfac)
    KX, KY, KZ = np.meshgrid(kx, kx, kz, indexing="ij")
    vk = [np.fft.rfftn(v, axes=(0, 1, 2)) for v in (vx, vy, vz)]
    ox = np.fft.irfftn(1j * (KY * vk[2] - KZ * vk[1]), s=(N, N, N), axes=(0, 1, 2))
    oy = np.fft.irfftn(1j * (KZ * vk[0] - KX * vk[2]), s=(N, N, N), axes=(0, 1, 2))
    oz = np.fft.irfftn(1j * (KX * vk[1] - KY * vk[0]), s=(N, N, N), axes=(0, 1, 2))
    return ox, oy, oz


def main():
    if len(sys.argv) < 3:
        print("Usage: test_3lpt_pressure_and_orders.py <monofonic_exe> <work_dir>")
        return 1

    exe = sys.argv[1]
    work = Path(sys.argv[2])
    work.mkdir(parents=True, exist_ok=True)

    # =========================================================================
    # 1. Order separation & exact additivity (T5) with streaming + pressure + perturbed recomb
    # =========================================================================
    L_st = 2.0
    base_stream = dict(GridRes=16, BoxLength=L_st, zstart=99.0, LPTorder=3,
                       DoStreamingVelocity="yes", StreamingVelocity_kms=3.7,
                       BaryonStreamingMuPoints=9, BaryonTimeQuadPoints=6,
                       DoBaryon2LPTSoundSpeed="yes", DoBaryonPerturbedRecomb="yes", DoBaryon3LPT="yes")

    # =========================================================================
    # 3. Physical check: 3rd-order Eulerian Kelvin circulation & adiabatic compression at z = 19
    # =========================================================================
    L_ad = 2.0
    N_ad = 16
    ad_cfg = dict(GridRes=N_ad, BoxLength=L_ad, zstart=19.0, LPTorder=3, A_s=2.105e-13,
                  DoStreamingVelocity="no", BaryonMassPerturbations="no", BaryonTimeQuadPoints=6,
                  DoBaryonPerturbedRecomb="no", DoRemoveCornerModes="yes")

    jobs = [
        ("stream_full", {**base_stream, "BaryonLPTIsolateOrder": 0}),
        ("stream_o1", {**base_stream, "BaryonLPTIsolateOrder": 1}),
        ("stream_o2", {**base_stream, "BaryonLPTIsolateOrder": 2}),
        ("stream_o3", {**base_stream, "BaryonLPTIsolateOrder": 3}),
        ("stream_o3_nocs2", {**base_stream, "DoBaryon2LPTSoundSpeed": "no", "BaryonLPTIsolateOrder": 3}),
        ("stream_o3_4As", {**base_stream, "A_s": 4.0 * 2.105e-9, "BaryonLPTIsolateOrder": 3}),
        ("ad_o1", {**ad_cfg, "BaryonLPTIsolateOrder": 1}),
        ("ad_o2_full", {**ad_cfg, "DoBaryon2LPTSoundSpeed": "yes", "BaryonLPTIsolateOrder": 2}),
        ("ad_o2_nocs2", {**ad_cfg, "DoBaryon2LPTSoundSpeed": "no", "BaryonLPTIsolateOrder": 2}),
        ("ad_o3_full", {**ad_cfg, "DoBaryon2LPTSoundSpeed": "yes", "BaryonLPTIsolateOrder": 3}),
        ("ad_o3_nocs2", {**ad_cfg, "DoBaryon2LPTSoundSpeed": "no", "BaryonLPTIsolateOrder": 3}),
    ]
    results = {}
    with ThreadPoolExecutor(max_workers=4) as pool:
        futs = {tag: pool.submit(run_case, exe, work, tag, cfg) for tag, cfg in jobs}
        for tag, fut in futs.items():
            results[tag] = fut.result()

    d_full = results["stream_full"]
    d_1 = results["stream_o1"]
    d_2 = results["stream_o2"]
    d_3 = results["stream_o3"]
    d_3_nocs2 = results["stream_o3_nocs2"]
    d_3_4As = results["stream_o3_4As"]
    a1 = results["ad_o1"]
    a2 = results["ad_o2_full"]
    a2_nocs2 = results["ad_o2_nocs2"]
    a3_full = results["ad_o3_full"]
    a3_nocs2 = results["ad_o3_nocs2"]

    for ds in ("DM_dx", "DM_dy", "DM_dz", "BA_dx", "BA_dy", "BA_dz"):
        s123 = d_1[ds] + d_2[ds] + d_3[ds]
        rel = np.linalg.norm(d_full[ds] - s123) / np.linalg.norm(d_full[ds])
        assert rel < 1e-11, f"Additivity failed for {ds}: rel={rel}"

    for ds in ("DM_vx", "DM_vy", "DM_vz", "BA_vx", "BA_vy", "BA_vz"):
        # Full run carries homogeneous bulk streaming velocity mean; isolated orders 1,2,3 have zero mean
        fluct_full = d_full[ds] - np.mean(d_full[ds])
        s123 = d_1[ds] + d_2[ds] + d_3[ds]
        rel = np.linalg.norm(fluct_full - s123) / np.linalg.norm(fluct_full)
        assert rel < 1e-11, f"Velocity additivity failed for {ds}: rel={rel}"

    T0, u0 = d_full["_T0"], d_full["_u0"]
    dT_sum = (d_1["BA_temperature"] - T0) + (d_2["BA_temperature"] - T0) + (d_3["BA_temperature"] - T0)
    rel_T = np.linalg.norm((d_full["BA_temperature"] - T0) - dT_sum) / np.linalg.norm(d_full["BA_temperature"] - T0)
    assert rel_T < 1e-11, f"Temperature additivity failed: rel={rel_T}"

    du_sum = (d_1["BA_internal_energy"] - u0) + (d_2["BA_internal_energy"] - u0) + (d_3["BA_internal_energy"] - u0)
    rel_u = np.linalg.norm((d_full["BA_internal_energy"] - u0) - du_sum) / np.linalg.norm(d_full["BA_internal_energy"] - u0)
    assert rel_u < 1e-11, f"InternalEnergy additivity failed: rel={rel_u}"

    # =========================================================================
    # 2. Third-order pressure + temperature isolation & exact 2^3 = 8 scaling (T1)
    # =========================================================================
    dp3_press = np.stack([d_3[f"BA_d{c}"] - d_3_nocs2[f"BA_d{c}"] for c in ("x", "y", "z")], axis=-1)
    dv3_press = np.stack([d_3[f"BA_v{c}"] - d_3_nocs2[f"BA_v{c}"] for c in ("x", "y", "z")], axis=-1)
    dT3 = d_3["BA_temperature"] - T0
    dT3_nocs2 = d_3_nocs2["BA_temperature"] - T0
    assert np.linalg.norm(dp3_press) > 2e-4 * np.linalg.norm(d_3["BA_dx"]), "3rd-order pressure displacement unexpectedly tiny"
    assert np.linalg.norm(dv3_press) > 2e-4 * np.linalg.norm(d_3["BA_vx"]), "3rd-order pressure velocity unexpectedly tiny"
    assert np.linalg.norm(dT3 - dT3_nocs2) > 0.5 * np.linalg.norm(dT3), "Nonlinear S_T^(3) source had negligible effect on dT^(3)"

    # Transverse 3rd-order pressure curl (baroclinic + pullback curl) must also be non-zero
    cx_on, cy_on, cz_on = curl_norm(d_3["BA_vx"], d_3["BA_vy"], d_3["BA_vz"], L_st)
    cx_off, cy_off, cz_off = curl_norm(d_3_nocs2["BA_vx"], d_3_nocs2["BA_vy"], d_3_nocs2["BA_vz"], L_st)
    curl_press3_norm = np.sqrt(np.mean((cx_on - cx_off) ** 2 + (cy_on - cy_off) ** 2 + (cz_on - cz_off) ** 2))
    assert curl_press3_norm > 0.0, "3rd-order pressure curl is zero"

    # Exact cubic homogeneity (with fixed physical V_bc in km/s): doubling linear amplitude (4 * A_s) multiplies ALL 3rd-order outputs by 8!
    for ds in ("DM_dx", "BA_dx", "DM_vx", "BA_vx"):
        rel_8 = np.linalg.norm(d_3_4As[ds] - 8.0 * d_3[ds]) / np.linalg.norm(8.0 * d_3[ds])
        assert rel_8 < 1e-11, f"Cubic scaling failed for {ds}: rel_8={rel_8}"
    rel_8_T = np.linalg.norm((d_3_4As["BA_temperature"] - T0) - 8.0 * dT3) / np.linalg.norm(8.0 * dT3)
    assert rel_8_T < 1e-11, f"Cubic scaling failed for dT^(3): rel_8_T={rel_8_T}"

    kfac = 2.0 * np.pi / L_ad
    nh = N_ad // 2
    kx = np.where(np.abs(np.fft.fftfreq(N_ad) * N_ad) == nh, 0.0, np.fft.fftfreq(N_ad) * N_ad * kfac)
    kz = np.where(np.arange(nh + 1) == nh, 0.0, np.fft.rfftfreq(N_ad) * N_ad * kfac)
    KX, KY, KZ = np.meshgrid(kx, kx, kz, indexing="ij")
    G = [1j * KX, 1j * KY, 1j * KZ]

    def grad_tensor(d_dict, prefix):
        arr = [d_dict[f"{prefix}{c}"] * L_ad for c in ("x", "y", "z")]
        ak = [np.fft.rfftn(a, axes=(0, 1, 2)) for a in arr]
        T = np.empty((N_ad, N_ad, N_ad, 3, 3))
        for i in range(3):
            for j in range(3):
                T[..., i, j] = np.fft.irfftn(G[j] * ak[i], s=(N_ad, N_ad, N_ad), axes=(0, 1, 2))
        return T

    F1 = grad_tensor(a1, "BA_d")
    F2 = grad_tensor(a2, "BA_d")
    F3 = grad_tensor(a3_full, "BA_d")

    # Exact O(3) Eulerian Kelvin circulation checks on 2x-padded grid (exact dealiasing for cubic products):
    #   omega_E^(3) = curl_q v^(3) - eps_{mki}(v^(2)_{i,l} Psi^(1)_{l,k} + v^(1)_{i,l} Psi^(2)_{l,k} - v^(1)_{i,l} Psi^(1)_{l,r} Psi^(1)_{r,k})
    M_pad = 2 * N_ad
    def pad2_irfft(arr_k):
        pk = np.zeros((M_pad, M_pad, M_pad // 2 + 1), dtype=np.complex128)
        pk[:nh, :nh, :nh] = arr_k[:nh, :nh, :nh]
        pk[:nh, -nh + 1:, :nh] = arr_k[:nh, -nh + 1:, :nh]
        pk[-nh + 1:, :nh, :nh] = arr_k[-nh + 1:, :nh, :nh]
        pk[-nh + 1:, -nh + 1:, :nh] = arr_k[-nh + 1:, -nh + 1:, :nh]
        return np.fft.irfftn(pk, s=(M_pad, M_pad, M_pad), axes=(0, 1, 2)) * ((M_pad / N_ad) ** 3)

    def unpad2_irfft(arr_r):
        pk = np.fft.rfftn(arr_r, axes=(0, 1, 2)) / ((M_pad / N_ad) ** 3)
        ak = np.zeros((N_ad, N_ad, nh + 1), dtype=np.complex128)
        ak[:nh, :nh, :nh] = pk[:nh, :nh, :nh]
        ak[:nh, -nh + 1:, :nh] = pk[:nh, -nh + 1:, :nh]
        ak[-nh + 1:, :nh, :nh] = pk[-nh + 1:, :nh, :nh]
        ak[-nh + 1:, -nh + 1:, :nh] = pk[-nh + 1:, -nh + 1:, :nh]
        return np.fft.irfftn(ak, s=(N_ad, N_ad, N_ad), axes=(0, 1, 2))

    def o3_curl_and_pullback(d_2, d_3, sp):
        p1 = [np.fft.rfftn(a1[f"{sp}_d{c}"] * L_ad, axes=(0, 1, 2)) for c in ("x", "y", "z")]
        p2 = [np.fft.rfftn(d_2[f"{sp}_d{c}"] * L_ad, axes=(0, 1, 2)) for c in ("x", "y", "z")]
        v1 = [np.fft.rfftn(a1[f"{sp}_v{c}"], axes=(0, 1, 2)) for c in ("x", "y", "z")]
        v2 = [np.fft.rfftn(d_2[f"{sp}_v{c}"], axes=(0, 1, 2)) for c in ("x", "y", "z")]
        v3 = [np.fft.rfftn(d_3[f"{sp}_v{c}"], axes=(0, 1, 2)) for c in ("x", "y", "z")]
        c3 = [
            np.fft.irfftn(G[(m + 1) % 3] * v3[(m + 2) % 3] - G[(m + 2) % 3] * v3[(m + 1) % 3],
                          s=(N_ad, N_ad, N_ad), axes=(0, 1, 2))
            for m in range(3)
        ]
        Fp1 = [[pad2_irfft(G[j] * p1[i]) for j in range(3)] for i in range(3)]
        Fp2 = [[pad2_irfft(G[j] * p2[i]) for j in range(3)] for i in range(3)]
        Vp1 = [[pad2_irfft(G[j] * v1[i]) for j in range(3)] for i in range(3)]
        Vp2 = [[pad2_irfft(G[j] * v2[i]) for j in range(3)] for i in range(3)]
        pb = [np.zeros((M_pad, M_pad, M_pad)) for _ in range(3)]
        for m, k, i, sgn in [(0, 1, 2, 1), (0, 2, 1, -1), (1, 2, 0, 1), (1, 0, 2, -1), (2, 0, 1, 1), (2, 1, 0, -1)]:
            for l in range(3):
                pb[m] += sgn * (Vp2[i][l] * Fp1[l][k] + Vp1[i][l] * Fp2[l][k])
                for r in range(3):
                    pb[m] -= sgn * Vp1[i][l] * Fp1[l][r] * Fp1[r][k]
        pbu = [unpad2_irfft(pb[m]) for m in range(3)]
        return np.stack(c3), np.stack(pbu)

    c3_dm_f, pb_dm_f = o3_curl_and_pullback(a2, a3_full, "DM")
    c3_dm_n, pb_dm_n = o3_curl_and_pullback(a2_nocs2, a3_nocs2, "DM")
    c3_ba_f, pb_ba_f = o3_curl_and_pullback(a2, a3_full, "BA")

    # (a) Full O(3) Eulerian vorticity cancels Lagrangian curl by >1000x for CDM and >100x for baryons
    sup_dm = np.linalg.norm(c3_dm_f) / np.linalg.norm(c3_dm_f - pb_dm_f)
    sup_ba = np.linalg.norm(c3_ba_f) / np.linalg.norm(c3_ba_f - pb_ba_f)
    assert sup_dm > 1000.0, f"CDM O(3) Eulerian Kelvin cancellation too weak: {sup_dm:.1f}x"
    assert sup_ba > 100.0, f"Baryon O(3) Eulerian Kelvin cancellation too weak: {sup_ba:.1f}x"

    # (b) Two-fluid 3LPT cross-coupling of 2nd-order baryon pressure into 3rd-order CDM transverse curl
    #     must cancel the Eulerian pullback difference by >50x (~130x)!
    dc3_dm = c3_dm_f - c3_dm_n
    dpb_dm = pb_dm_f - pb_dm_n
    om3_E_nocs2 = float(np.linalg.norm(dpb_dm))
    om3_E_full = float(np.linalg.norm(dc3_dm - dpb_dm))
    assert om3_E_full < 0.02 * om3_E_nocs2, (
        f"3LPT two-fluid pressure-to-CDM Kelvin cancellation failed: residual={om3_E_full:.3e}, pullback={om3_E_nocs2:.3e}"
    )

    # Adiabatic 3rd-order temperature invariant: [det(I + e F1 + e^2 F2 + e^3 F3)^(-2/3)]_(3)
    # Use 16-point Cauchy contour integral around |e| = 0.2
    M_pts = 16
    r0 = 0.2
    dT3_ad_exact = np.zeros((N_ad, N_ad, N_ad), dtype=np.complex128)
    I3 = np.eye(3)[None, None, None, :, :]
    for m in range(M_pts):
        ez = r0 * np.exp(2j * np.pi * m / M_pts)
        J = np.linalg.det(I3 + ez * F1 + (ez ** 2) * F2 + (ez ** 3) * F3)
        dT3_ad_exact += (J ** (-2.0 / 3.0)) * (ez ** (-3)) / M_pts
    dT3_ad_exact = dT3_ad_exact.real
    dT3_code = (a3_full["BA_temperature"] - a3_full["_T0"]) / a3_full["_T0"]
    corr_T3 = float(np.sum(dT3_code * dT3_ad_exact) / (np.linalg.norm(dT3_code) * np.linalg.norm(dT3_ad_exact)))
    assert corr_T3 > 0.85, f"Low correlation between dT^(3) and adiabatic compression invariant: r={corr_T3:.4f}"

    print(
        f"PASS: 3LPT additivity rel_T={rel_T:.2e}, cubic_scaling={rel_8_T:.2e}, "
        f"3LPT_Eulerian_vort_suppression={om3_E_nocs2/max(1e-30, om3_E_full):.2f}x, adiabatic_dT3_corr={corr_T3:.4f}"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
