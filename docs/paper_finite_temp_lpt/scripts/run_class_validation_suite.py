#!/usr/bin/env python3
"""
Comprehensive end-to-end validation suite for finite-temperature + relative-velocity
+ spatially varying sound-speed LPT in monofonIC against CLASS and moving-background
perturbation theory.
"""
import json
import os
import subprocess
import time
from pathlib import Path
import h5py
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from classy import Class

WORK = Path("/cosma5/data/durham/dc-jess1/.tmp/ft_monofonic_work/validation")
WORK.mkdir(parents=True, exist_ok=True)
EXE = "/cosma5/data/durham/dc-jess1/.tmp/ft_monofonic_work/build/monofonIC"

# Cosmological parameters (Planck 2018 explicit so monofonIC and classy match to 15 digits)
COSMO = dict(
    Omega_m=0.30964,
    Omega_b=0.04897,
    Omega_L=0.69036,
    H0=67.66,
    n_s=0.9665,
    A_s=2.105e-9,
    k_p=0.05,
    Tcmb=2.7255,
    YHe=0.2454,
    N_ur=3.046,
    m_nu1=0.0,
    m_nu2=0.0,
    m_nu3=0.0,
)
h_par = COSMO["H0"] / 100.0
Omega_c = COSMO["Omega_m"] - COSMO["Omega_b"]
fb = COSMO["Omega_b"] / COSMO["Omega_m"]
fc = Omega_c / COSMO["Omega_m"]
c_kms = 299792.458


def write_conf(path: Path, setup_overrides: dict, out_format: str, out_fname: str):
    lines = [
        "[setup]",
        f"GridRes = {setup_overrides.get('GridRes', 64)}",
        f"BoxLength = {setup_overrides.get('BoxLength', 2.0)}",
        f"zstart = {setup_overrides.get('zstart', 99.0)}",
        f"LPTorder = {setup_overrides.get('LPTorder', 2)}",
        f"DoBaryons = {setup_overrides.get('DoBaryons', 'yes')}",
        f"DoBaryonVrel = {setup_overrides.get('DoBaryonVrel', 'yes')}",
        f"DoBaryonFiniteTemp = {setup_overrides.get('DoBaryonFiniteTemp', 'yes')}",
        f"DoBaryonPerturbedRecomb = {setup_overrides.get('DoBaryonPerturbedRecomb', 'yes')}",
        f"DoBaryon2LPTSoundSpeed = {setup_overrides.get('DoBaryon2LPTSoundSpeed', 'yes')}",
        f"BaryonTimeQuadPoints = {setup_overrides.get('BaryonTimeQuadPoints', 8)}",
        f"BaryonMassPerturbations = {setup_overrides.get('BaryonMassPerturbations', 'auto')}",
        f"DoStreamingVelocity = {setup_overrides.get('DoStreamingVelocity', 'no')}",
        f"StreamingVelocitySigma = {setup_overrides.get('StreamingVelocitySigma', -1.0)}",
        f"StreamingVelocity_kms = {setup_overrides.get('StreamingVelocity_kms', 0.0)}",
        f"StreamingVelocityX_kms = {setup_overrides.get('StreamingVelocityX_kms', 1.0)}",
        f"StreamingVelocityY_kms = {setup_overrides.get('StreamingVelocityY_kms', 0.0)}",
        f"StreamingVelocityZ_kms = {setup_overrides.get('StreamingVelocityZ_kms', 0.0)}",
        f"DoFixing = {setup_overrides.get('DoFixing', 'yes')}",
        "DoInversion = no",
        f"ParticleLoad = {setup_overrides.get('ParticleLoad', 'sc')}",
        "",
        "[cosmology]",
        "ParameterSet = none",
        f"Omega_m = {COSMO['Omega_m']}",
        f"Omega_b = {COSMO['Omega_b']}",
        f"Omega_L = {COSMO['Omega_L']}",
        f"H0 = {COSMO['H0']}",
        f"n_s = {COSMO['n_s']}",
        f"A_s = {COSMO['A_s']}",
        f"k_p = {COSMO['k_p']}",
        f"Tcmb = {COSMO['Tcmb']}",
        f"YHe = {COSMO['YHe']}",
        f"N_ur = {COSMO['N_ur']}",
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
        f"seed = {setup_overrides.get('seed', 12345)}",
        "",
        "[execution]",
        f"NumThreads = {setup_overrides.get('NumThreads', 8)}",
        "",
        "[output]",
        "relative_to_config = yes",
        f"format = {out_format}",
        f"filename = {out_fname}",
    ]
    if out_format == "SWIFT":
        lines.append("UseLongids = true")
        lines.append("top_level_cells = 16")
    path.write_text("\n".join(lines) + "\n")


def run_monofonic(conf_path: Path, nprocs: int = 1):
    run_dir = conf_path.parent
    out_name = None
    for ln in conf_path.read_text().splitlines():
        if ln.strip().startswith("filename"):
            out_name = ln.split("=", 1)[1].strip()
            break
    stdout_path = run_dir / (conf_path.stem + ".stdout")
    if out_name and (run_dir / out_name).exists() and stdout_path.exists():
        if "Done. Have a nice day!" in stdout_path.read_text():
            return 0.0

    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(max(1, 16 // nprocs))
    env["HDF5_USE_FILE_LOCKING"] = "FALSE"
    env["PRTE_MCA_prte_tmpdir_base"] = "/tmp"
    env["OMPI_MCA_orte_tmpdir_base"] = "/tmp"
    t0 = time.perf_counter()
    if nprocs == 1:
        cmd = [EXE, str(conf_path)]
    else:
        cmd = ["/cosma/local/openmpi/gnu_14.1.0/5.0.3/bin/mpirun", "--mca", "btl", "vader,self", "--mca", "pml", "ob1", "--oversubscribe", "-np", str(nprocs), EXE, str(conf_path)]
    res = subprocess.run(cmd, cwd=str(run_dir), env=env, stdin=subprocess.DEVNULL,
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    dt = time.perf_counter() - t0
    (run_dir / (conf_path.stem + ".stdout")).write_text(res.stdout)
    if res.returncode != 0:
        raise RuntimeError(f"monofonIC failed ({conf_path}):\n{res.stdout[-2000:]}")
    return dt


def cic_deposit_interlaced(pos_Mpc: np.ndarray, weights: np.ndarray, box_Mpc: float, ngrid: int) -> np.ndarray:
    """2x-oversampled interlaced TSC (3rd-order) Fourier density contrast delta(k) inside the first Brillouin zone."""
    mgrid = 2 * ngrid

    def tsc_single(shift: float):
        grid = np.zeros((mgrid, mgrid, mgrid), dtype=np.float64)
        u = np.mod(pos_Mpc / box_Mpc * mgrid + shift, mgrid)
        ic = np.floor(u + 0.5).astype(np.int64)
        d = u - ic
        ic = ic % mgrid
        im = (ic - 1) % mgrid
        ip = (ic + 1) % mgrid
        wm = 0.5 * (0.5 - d) ** 2
        wc = 0.75 - d ** 2
        wp = 0.5 * (0.5 + d) ** 2
        x_st = [(im[:, 0], wm[:, 0]), (ic[:, 0], wc[:, 0]), (ip[:, 0], wp[:, 0])]
        y_st = [(im[:, 1], wm[:, 1]), (ic[:, 1], wc[:, 1]), (ip[:, 1], wp[:, 1])]
        z_st = [(im[:, 2], wm[:, 2]), (ic[:, 2], wc[:, 2]), (ip[:, 2], wp[:, 2])]
        m2 = mgrid * mgrid
        m3 = mgrid * m2
        for dx, wx in x_st:
            dxm = dx * m2
            for dy, wy in y_st:
                dxym = dxm + dy * mgrid
                wxy = weights * wx * wy
                for dz, wz in z_st:
                    grid += np.bincount(dxym + dz, weights=wxy * wz, minlength=m3).reshape(mgrid, mgrid, mgrid)
        return grid

    g0 = tsc_single(0.0)
    g1 = tsc_single(0.5)
    mean_w = np.sum(weights) / (mgrid ** 3)
    d0_k = np.fft.rfftn(g0 / mean_w - 1.0)
    d1_k = np.fft.rfftn(g1 / mean_w - 1.0)

    nh = ngrid // 2
    idx_xy = np.concatenate([np.arange(0, nh), np.arange(mgrid - nh, mgrid)])
    d0_sub = d0_k[np.ix_(idx_xy, idx_xy, np.arange(0, nh + 1))]
    d1_sub = d1_k[np.ix_(idx_xy, idx_xy, np.arange(0, nh + 1))]

    k_sub_xy = 2.0 * np.pi * np.fft.fftfreq(ngrid) * 0.5  # wavenumber in fine-cell units
    k_sub_z = 2.0 * np.pi * np.fft.rfftfreq(ngrid) * 0.5
    KX, KY, KZ = np.meshgrid(k_sub_xy, k_sub_xy, k_sub_z, indexing="ij")
    phase = np.exp(0.5j * (KX + KY + KZ))
    dk = 0.5 * (d0_sub + d1_sub * phase) * 0.125

    wx = np.sinc(KX / (2.0 * np.pi))
    wy = np.sinc(KY / (2.0 * np.pi))
    wz = np.sinc(KZ / (2.0 * np.pi))
    W_tsc = (wx * wy * wz) ** 3
    dk /= np.maximum(W_tsc, 1e-6)
    dk[0, 0, 0] = 0.0
    return dk


def cic_velocity_div(pos_Mpc: np.ndarray, vel_kms: np.ndarray, masses: np.ndarray,
                     box_hMpc: float, ngrid: int):
    """Momentum-weighted interlaced CIC velocity field -> velocity divergence & vorticity in k-space."""
    box_Mpc = box_hMpc / h_par
    # Deposit mass and momentum on interlaced grids
    def dep_scalar(arr, shift):
        g = np.zeros((ngrid, ngrid, ngrid), dtype=np.float64)
        u = np.mod(pos_Mpc / box_Mpc * ngrid + shift, ngrid)
        i0 = np.floor(u).astype(np.int64) % ngrid
        d = u - np.floor(u)
        t = 1.0 - d
        i1 = (i0 + 1) % ngrid
        for dx, wx in [(i0[:, 0], t[:, 0]), (i1[:, 0], d[:, 0])]:
            for dy, wy in [(i0[:, 1], t[:, 1]), (i1[:, 1], d[:, 1])]:
                for dz, wz in [(i0[:, 2], t[:, 2]), (i1[:, 2], d[:, 2])]:
                    np.add.at(g, (dx, dy, dz), arr * wx * wy * wz)
        return g

    # Also support Lagrangian grid evaluation directly via ParticleIDs for exact Lagrangian velocity spectrum!
    rho0 = dep_scalar(masses, 0.0)
    mean_m = np.mean(masses)
    vk = []
    for d_idx in range(3):
        p0 = dep_scalar(masses * vel_kms[:, d_idx], 0.0)
        v_grid = np.where(rho0 > 0.1 * mean_m, p0 / np.maximum(rho0, 1e-30), vel_kms[:, d_idx].mean())
        vk.append(np.fft.rfftn(v_grid))
    return vk


def radial_power_spectrum(fk1: np.ndarray, fk2: np.ndarray, box_hMpc: float, nbins: int = 28):
    """Isotropic shell-averaged P_12(k) in (Mpc/h)^3 vs k in h/Mpc."""
    ngrid = fk1.shape[0]
    vol = box_hMpc ** 3
    norm = vol / (float(ngrid) ** 6)

    kfac = 2.0 * np.pi / box_hMpc
    kx = np.fft.fftfreq(ngrid) * ngrid * kfac
    ky = np.fft.fftfreq(ngrid) * ngrid * kfac
    kz = np.fft.rfftfreq(ngrid) * ngrid * kfac
    KX, KY, KZ = np.meshgrid(kx, ky, kz, indexing="ij")
    K = np.sqrt(KX**2 + KY**2 + KZ**2)

    # Multiplicity of rfft modes along kz: 1 at kz=0 and kz=Nyquist, 2 in between
    mult = np.ones_like(K) * 2.0
    mult[:, :, 0] = 1.0
    if ngrid % 2 == 0:
        mult[:, :, -1] = 1.0

    k_fund = kfac
    k_nyq = np.pi * ngrid / box_hMpc
    edges = np.geomspace(k_fund * 0.99, k_nyq * 1.01, nbins + 1)

    mask = (K > 0.0) & (K <= k_nyq)
    kv = K[mask]
    wv = mult[mask]
    p12 = (fk1[mask] * np.conj(fk2[mask])).real * norm
    p11 = (np.abs(fk1[mask]) ** 2) * norm
    p22 = (np.abs(fk2[mask]) ** 2) * norm
    ph12 = np.angle(fk1[mask] * np.conj(fk2[mask]))

    k_cen, pk12, pk11, pk22, r_cc, dphi, nmodes = [], [], [], [], [], [], []
    for b in range(nbins):
        sel = (kv >= edges[b]) & (kv < edges[b + 1])
        if np.sum(wv[sel]) < 2:
            continue
        w = wv[sel]
        k_cen.append(float(np.sum(w * kv[sel]) / np.sum(w)))
        m12 = float(np.sum(w * p12[sel]) / np.sum(w))
        m11 = float(np.sum(w * p11[sel]) / np.sum(w))
        m22 = float(np.sum(w * p22[sel]) / np.sum(w))
        pk12.append(m12)
        pk11.append(m11)
        pk22.append(m22)
        r_cc.append(m12 / max(1e-30, np.sqrt(m11 * m22)))
        # Complex-weighted mean phase
        c_sum = np.sum(w * (fk1[mask][sel] * np.conj(fk2[mask][sel])))
        dphi.append(float(np.angle(c_sum)))
        nmodes.append(float(np.sum(w)))
    return (np.array(k_cen), np.array(pk12), np.array(pk11), np.array(pk22),
            np.array(r_cc), np.array(dphi), np.array(nmodes))


def compute_class_reference(z_val: float, kmax_Mpc: float = 800.0):
    """Compute exact CLASS linear power spectra + coupled (delta_Tb, delta_xe, delta_cs2) at z_val."""
    c = Class()
    c.set({
        "output": "dTk,vTk,mTk,mPk",
        "extra metric transfer functions": "yes",
        "matter_source_in_current_gauge": "yes",
        "gauge": "synchronous",
        "z_max_pk": 1250.0,
        "P_k_max_1/Mpc": kmax_Mpc,
        "h": h_par,
        "Omega_b": COSMO["Omega_b"],
        "Omega_cdm": Omega_c,
        "T_cmb": COSMO["Tcmb"],
        "YHe": COSMO["YHe"],
        "N_ur": COSMO["N_ur"],
        "A_s": COSMO["A_s"],
        "n_s": COSMO["n_s"],
        "k_pivot": COSMO["k_p"],
        "reio_parametrization": "reio_none",
        "k_per_decade_for_pk": 100,
        "k_per_decade_for_bao": 100,
        "compute damping scale": "yes",
        "tol_perturbations_integration": 1e-6 if kmax_Mpc > 250.0 else 1e-8,
        "tol_background_integration": 1e-9,
    })
    c.compute()
    th = c.get_thermodynamics()
    bg = c.get_background()
    z_dec = c.get_current_derived_parameters(["z_d"])["z_d"]
    a_val = 1.0 / (1.0 + z_val)

    ith = np.argsort(1.0 / (1.0 + th["z"]))
    lna_th = np.log((1.0 / (1.0 + th["z"]))[ith])
    Tb_z = float(CubicSpline(lna_th, th["Tb [K]"][ith])(np.log(a_val)))
    xe_z = float(CubicSpline(lna_th, th["x_e"][ith])(np.log(a_val)))
    wb_z = float(CubicSpline(lna_th, th["w_b"][ith])(np.log(a_val)))

    tk = c.get_transfer(z_val)
    k_hMpc = tk["k (h/Mpc)"]
    k_Mpc = k_hMpc * h_par
    P_R = COSMO["A_s"] * (k_Mpc / COSMO["k_p"]) ** (COSMO["n_s"] - 1.0)
    # P_X(k_hMpc) in (Mpc/h)^3 = (2 pi^2 / k_hMpc^3) * P_R(k_Mpc) * T_X^2
    pref = (2.0 * np.pi ** 2 / np.maximum(k_hMpc ** 3, 1e-30)) * P_R

    dc = tk["d_cdm"]
    db = tk["d_b"]
    alphak2 = 0.5 * (tk["h_prime"] + 6.0 * tk["eta_prime"])
    tc_newt = alphak2
    tb_newt = alphak2 + tk["t_b"]
    # Convert velocity divergence to km/s / (Mpc/h): v_div = (c_kms / h) * theta_Newt_Mpc
    vc_div = (c_kms / h_par) * tc_newt
    vb_div = (c_kms / h_par) * tb_newt

    out = dict(
        z=z_val,
        z_dec=z_dec,
        Tb_K=Tb_z,
        xe=xe_z,
        wb=wb_z,
        k_hMpc=k_hMpc,
        P_dc=pref * dc ** 2,
        P_db=pref * db ** 2,
        P_dbc=pref * (db - dc) ** 2,
        P_vc_div=pref * vc_div ** 2,
        P_vb_div=pref * vb_div ** 2,
        P_vbc_div=pref * (vb_div - vc_div) ** 2,
        T_dc=-dc,
        T_db=-db,
    )
    c.struct_cleanup()
    c.empty()
    return out


def reconstruct_lagrangian_grid(h5_swift_path: Path, part_type: str, dataset: str, ngrid: int):
    """Map SWIFT top-level-cell-sorted particles back to their exact 3D Lagrangian lattice via ParticleIDs."""
    with h5py.File(h5_swift_path, "r") as f:
        ids = f[part_type]["ParticleIDs"][:]
        arr = f[part_type][dataset][:]
    # IDoffset for baryons is 1 * ngrid^3, for DM is 0
    local_id = ids % (ngrid ** 3)
    if arr.ndim == 1:
        grid = np.empty(ngrid ** 3, dtype=np.float64)
        grid[local_id] = arr
        return grid.reshape(ngrid, ngrid, ngrid)
    else:
        grid = np.empty((ngrid ** 3, arr.shape[1]), dtype=np.float64)
        grid[local_id] = arr
        return grid.reshape(ngrid, ngrid, ngrid, arr.shape[1])


def main():
    summary = {}
    t_all = time.perf_counter()

    # =========================================================================
    # EXPERIMENT 1: Jeans-scale box (L = 1.0 Mpc/h, N = 96^3, z_start = 99)
    # =========================================================================
    print("=== Experiment 1: Jeans-scale validation vs CLASS (L = 1 Mpc/h, z = 99) ===")
    exp1_dir = WORK / "exp1_jeans"
    exp1_dir.mkdir(exist_ok=True)
    ng1 = 96
    box1 = 1.0
    z1 = 99.0

    class_z99 = compute_class_reference(z1, kmax_Mpc=900.0)

    runs_exp1 = {
        "cold_no_vrel": dict(GridRes=ng1, BoxLength=box1, zstart=z1, LPTorder=2,
                             DoBaryonFiniteTemp="no", DoBaryonVrel="no"),
        "cold_vrel": dict(GridRes=ng1, BoxLength=box1, zstart=z1, LPTorder=2,
                          DoBaryonFiniteTemp="no", DoBaryonVrel="yes"),
        "ft_1lpt": dict(GridRes=ng1, BoxLength=box1, zstart=z1, LPTorder=1,
                        DoBaryonFiniteTemp="yes", DoBaryonVrel="yes"),
        "ft_2lpt": dict(GridRes=ng1, BoxLength=box1, zstart=z1, LPTorder=2,
                        DoBaryonFiniteTemp="yes", DoBaryonVrel="yes"),
    }

    exp1_data = {"class": class_z99}
    for name, ov in runs_exp1.items():
        rdir = exp1_dir / name
        rdir.mkdir(exist_ok=True)
        # SWIFT particle output
        c_swift = rdir / f"{name}_swift.conf"
        write_conf(c_swift, ov, "SWIFT", "ics_swift.hdf5")
        dt_s = run_monofonic(c_swift)
        # Generic Lagrangian grid output
        c_gen = rdir / f"{name}_generic.conf"
        write_conf(c_gen, ov, "generic", "ics_generic.hdf5")
        dt_g = run_monofonic(c_gen)
        print(f"  Ran {name}: SWIFT {dt_s:.2f}s, generic {dt_g:.2f}s")

        sw_file = rdir / "ics_swift.hdf5"
        with h5py.File(sw_file, "r") as f:
            pos_c = f["PartType1/Coordinates"][:]
            vel_c = f["PartType1/Velocities"][:]
            mass_c = f["PartType1/Masses"][:]
            pos_b = f["PartType0/Coordinates"][:]
            vel_b = f["PartType0/Velocities"][:]
            mass_b = f["PartType0/Masses"][:]
            u_b = f["PartType0/InternalEnergy"][:]
            cs_b = f["PartType0/SoundSpeed"][:] if "SoundSpeed" in f["PartType0"] else np.sqrt(5.0 / 3.0 * (2.0 / 3.0) * u_b)

        box_Mpc = box1 / h_par
        dk_c = cic_deposit_interlaced(pos_c, mass_c, box_Mpc, ng1)
        dk_b = cic_deposit_interlaced(pos_b, mass_b, box_Mpc, ng1)
        # Undo half-cell secondary lattice shift phase in high-k cross-spectrum? Interlaced CIC in Eulerian space needs NO shift!
        k_c, P_cc, _, _, _, _, _ = radial_power_spectrum(dk_c, dk_c, box1)
        _, P_bb, _, _, _, _, _ = radial_power_spectrum(dk_b, dk_b, box1)
        _, P_bc_diff, _, _, _, _, _ = radial_power_spectrum(dk_b - dk_c, dk_b - dk_c, box1)
        _, _, _, _, r_bc, dphi_bc, _ = radial_power_spectrum(dk_b, dk_c, box1)

        # Exact Lagrangian velocity divergence & vorticity from generic HDF5 (in km/s / (Mpc/h))
        gen_file = rdir / "ics_generic.hdf5"
        with h5py.File(gen_file, "r") as fg:
            # Note generic velocity unit is 1.0, so v_generic * boxlen = v_kms!
            vc_grid = np.stack([fg["DM_vx"][:], fg["DM_vy"][:], fg["DM_vz"][:]], axis=-1) * box1
            vb_grid = np.stack([fg["BA_vx"][:], fg["BA_vy"][:], fg["BA_vz"][:]], axis=-1) * box1
            dc_spt = fg["DM_delta"][:]
            db_spt = fg["BA_delta"][:]
            has_thermo = "BA_temperature" in fg
            Tb_grid = fg["BA_temperature"][:] if has_thermo else None
            cs_grid = fg["BA_sound_speed"][:] if has_thermo else None

        kfac = 2.0 * np.pi / box1
        kx = np.fft.fftfreq(ng1) * ng1 * kfac
        ky = np.fft.fftfreq(ng1) * ng1 * kfac
        kz = np.fft.rfftfreq(ng1) * ng1 * kfac
        KX, KY, KZ = np.meshgrid(kx, ky, kz, indexing="ij")

        vck = [np.fft.rfftn(vc_grid[..., i]) for i in range(3)]
        vbk = [np.fft.rfftn(vb_grid[..., i]) for i in range(3)]
        # Undo secondary lattice shift on BA_vx? No, generic output has NO secondary lattice shift!
        div_vc_k = 1j * (KX * vck[0] + KY * vck[1] + KZ * vck[2]) * h_par  # km/s/Mpc * 1/h? Wait: KX is h/Mpc, v is km/s -> KX*v has units km/s * h/Mpc!
        # Wait: in compute_class_reference, vc_div = (c_kms / h_par) * theta_Mpc -> wait: theta_Mpc = k_Mpc * v/c = (h k_hMpc) * v/c, so (c/h)*theta_Mpc = k_hMpc * v_kms!
        # Let's match exact units: div_v in km/s * (h/Mpc) = i k_hMpc . v_kms!
        div_vc_k = 1j * (KX * vck[0] + KY * vck[1] + KZ * vck[2])
        div_vb_k = 1j * (KX * vbk[0] + KY * vbk[1] + KZ * vbk[2])

        _, P_tcc, _, _, _, _, _ = radial_power_spectrum(div_vc_k, div_vc_k, box1)
        _, P_tbb, _, _, _, _, _ = radial_power_spectrum(div_vb_k, div_vb_k, box1)
        _, P_tbc, _, _, _, _, _ = radial_power_spectrum(div_vb_k - div_vc_k, div_vb_k - div_vc_k, box1)

        # Cross-correlation r(k) of Eulerian particle-deposited density against exact SPT linear field!
        dc_lin_k = np.fft.rfftn(dc_spt)
        db_lin_k = np.fft.rfftn(db_spt)
        _, _, _, _, r_c_lin, _, _ = radial_power_spectrum(dk_c, dc_lin_k, box1)
        _, _, _, _, r_b_lin, _, _ = radial_power_spectrum(dk_b, db_lin_k, box1)
        _, P_dc_spt, _, _, _, _, _ = radial_power_spectrum(dc_lin_k, dc_lin_k, box1)
        _, P_db_spt, _, _, _, _, _ = radial_power_spectrum(db_lin_k, db_lin_k, box1)

        # Vorticity power spectra |i k x v|^2
        om_c_x = 1j * (KY * vck[2] - KZ * vck[1])
        om_c_y = 1j * (KZ * vck[0] - KX * vck[2])
        om_c_z = 1j * (KX * vck[1] - KY * vck[0])
        om_b_x = 1j * (KY * vbk[2] - KZ * vbk[1])
        om_b_y = 1j * (KZ * vbk[0] - KX * vbk[2])
        om_b_z = 1j * (KX * vbk[1] - KY * vbk[0])
        P_om_c = sum(radial_power_spectrum(oc, oc, box1)[1] for oc in (om_c_x, om_c_y, om_c_z))
        P_om_b = sum(radial_power_spectrum(ob, ob, box1)[1] for ob in (om_b_x, om_b_y, om_b_z))

        entry = dict(
            k=k_c, P_cc=P_cc, P_bb=P_bb, P_bc_diff=P_bc_diff,
            P_dc_spt=P_dc_spt, P_db_spt=P_db_spt,
            P_tcc=P_tcc, P_tbb=P_tbb, P_tbc=P_tbc,
            r_c_lin=r_c_lin, r_b_lin=r_b_lin, r_bc=r_bc,
            P_om_c=P_om_c, P_om_b=P_om_b,
            mass_b_min=float(mass_b.min() / mass_b.mean()),
            mass_b_max=float(mass_b.max() / mass_b.mean()),
            mass_b_std=float(mass_b.std() / mass_b.mean()),
            u_b_mean=float(u_b.mean()), u_b_std=float(u_b.std() / u_b.mean()),
            cs_b_mean=float(cs_b.mean()), cs_b_std=float(cs_b.std() / cs_b.mean()),
            cs_b_min=float(cs_b.min()), cs_b_max=float(cs_b.max()),
        )
        if Tb_grid is not None:
            dT_k = np.fft.rfftn(Tb_grid / class_z99["Tb_K"] - 1.0)
            dcs_k = np.fft.rfftn(cs_grid / cs_grid.mean() - 1.0)
            _, P_dT, _, _, _, _, _ = radial_power_spectrum(dT_k, dT_k, box1)
            _, P_dcs, _, _, _, _, _ = radial_power_spectrum(dcs_k, dcs_k, box1)
            entry["P_dT"] = P_dT
            entry["P_dcs"] = P_dcs
            entry["Tb_mean"] = float(Tb_grid.mean())
            entry["Tb_std_frac"] = float(Tb_grid.std() / Tb_grid.mean())
            thermo_tf = np.loadtxt(rdir / f"{name}_generic_input_thermo_transfer.txt")
            entry["thermo_tf"] = thermo_tf
        exp1_data[name] = entry

    # Print key accuracy metrics vs CLASS for Experiment 1
    k_bin = exp1_data["ft_2lpt"]["k"]
    P_c_cl = np.interp(k_bin, class_z99["k_hMpc"], class_z99["P_dc"])
    P_b_cl = np.interp(k_bin, class_z99["k_hMpc"], class_z99["P_db"])
    ratio_cl = P_b_cl / P_c_cl
    ratio_ft2 = exp1_data["ft_2lpt"]["P_bb"] / exp1_data["ft_2lpt"]["P_cc"]
    ratio_ft1 = exp1_data["ft_1lpt"]["P_bb"] / exp1_data["ft_1lpt"]["P_cc"]
    ratio_cold = exp1_data["cold_vrel"]["P_bb"] / exp1_data["cold_vrel"]["P_cc"]
    sub_nyq = k_bin < 0.65 * (np.pi * ng1 / box1)
    rel_err_ft2 = np.max(np.abs(ratio_ft2[sub_nyq] - ratio_cl[sub_nyq]) / np.maximum(ratio_cl[sub_nyq], 1e-3))
    rel_err_spt = np.max(np.abs(exp1_data["ft_2lpt"]["P_db_spt"][sub_nyq] / exp1_data["ft_2lpt"]["P_dc_spt"][sub_nyq] - ratio_cl[sub_nyq]))
    print(f"  Exp1 max |P_b/P_c - CLASS| (k < 0.65 k_Nyq): FT-2LPT particles = {rel_err_ft2:.4f}, SPT = {rel_err_spt:.5f}, Cold-Vrel = {np.max(np.abs(ratio_cold[sub_nyq] - ratio_cl[sub_nyq])):.4f}")
    print(f"  Exp1 baryon mass fractional std: Cold-Vrel = {exp1_data['cold_vrel']['mass_b_std']*100:.2f}% (min={exp1_data['cold_vrel']['mass_b_min']:.3f}), FT-2LPT = {exp1_data['ft_2lpt']['mass_b_std']*100:.2f}% (min={exp1_data['ft_2lpt']['mass_b_min']:.3f})")
    print(f"  Exp1 baryon sound speed: mean = {exp1_data['ft_2lpt']['cs_b_mean']:.4f} km/s, RMS = {exp1_data['ft_2lpt']['cs_b_std']*100:.2f}%, range = [{exp1_data['ft_2lpt']['cs_b_min']:.4f}, {exp1_data['ft_2lpt']['cs_b_max']:.4f}] km/s")

    # =========================================================================
    # EXPERIMENT 2: BAO-to-mesoscale box (L = 64 Mpc/h, N = 96^3, z_start = 49)
    # =========================================================================
    print("\n=== Experiment 2: BAO & mesoscale validation vs CLASS (L = 64 Mpc/h, z = 49) ===")
    exp2_dir = WORK / "exp2_bao"
    exp2_dir.mkdir(exist_ok=True)
    ng2, box2, z2 = 96, 64.0, 49.0
    class_z49 = compute_class_reference(z2, kmax_Mpc=50.0)
    exp2_data = {"class": class_z49}
    for name, ft_flag in [("cold_vrel", "no"), ("ft_2lpt", "yes")]:
        rdir = exp2_dir / name
        rdir.mkdir(exist_ok=True)
        ov = dict(GridRes=ng2, BoxLength=box2, zstart=z2, LPTorder=2,
                  DoBaryonFiniteTemp=ft_flag, DoBaryonVrel="yes")
        write_conf(rdir / f"{name}.conf", ov, "SWIFT", "ics_swift.hdf5")
        run_monofonic(rdir / f"{name}.conf")
        write_conf(rdir / f"{name}_gen.conf", ov, "generic", "ics_generic.hdf5")
        run_monofonic(rdir / f"{name}_gen.conf")
        with h5py.File(rdir / "ics_swift.hdf5", "r") as f:
            dk_c = cic_deposit_interlaced(f["PartType1/Coordinates"][:], f["PartType1/Masses"][:], box2 / h_par, ng2)
            dk_b = cic_deposit_interlaced(f["PartType0/Coordinates"][:], f["PartType0/Masses"][:], box2 / h_par, ng2)
            cs_b = f["PartType0/SoundSpeed"][:] if "SoundSpeed" in f["PartType0"] else None
        k2, Pcc2, _, _, _, _, _ = radial_power_spectrum(dk_c, dk_c, box2)
        _, Pbb2, _, _, _, _, _ = radial_power_spectrum(dk_b, dk_b, box2)
        _, Pbc2, _, _, _, _, _ = radial_power_spectrum(dk_b - dk_c, dk_b - dk_c, box2)
        exp2_data[name] = dict(k=k2, P_cc=Pcc2, P_bb=Pbb2, P_bc_diff=Pbc2)
        if cs_b is not None:
            exp2_data[name]["cs_mean"] = float(cs_b.mean())
            exp2_data[name]["cs_std"] = float(cs_b.std() / cs_b.mean())
    print(f"  Exp2 z=49: c_s mean = {exp2_data['ft_2lpt']['cs_mean']:.4f} km/s, frac RMS = {exp2_data['ft_2lpt']['cs_std']*100:.2f}%")

    # =========================================================================
    # EXPERIMENT 3: Coherent supersonic streaming (V_bc = 0, 1, 2, 3 sigma, L = 1 Mpc/h, z = 99)
    # =========================================================================
    print("\n=== Experiment 3: Coherent supersonic streaming V_bc = 0, 1, 2, 3 sigma (L = 1 Mpc/h, z = 99) ===")
    exp3_dir = WORK / "exp3_streaming"
    exp3_dir.mkdir(exist_ok=True)
    ng3, box3, z3 = 64, 1.0, 99.0
    exp3_data = {}
    for sig in [0.0, 1.0, 2.0, 3.0]:
        tag = f"vbc_{int(sig)}sig"
        rdir = exp3_dir / tag
        rdir.mkdir(exist_ok=True)
        ov = dict(
            GridRes=ng3, BoxLength=box3, zstart=z3, LPTorder=2,
            DoBaryonFiniteTemp="yes", DoBaryonVrel="yes",
            BaryonMassPerturbations="no",
            DoStreamingVelocity="yes" if sig > 0 else "no",
            StreamingVelocitySigma=sig,
            StreamingVelocityX_kms=1.0, StreamingVelocityY_kms=0.0, StreamingVelocityZ_kms=0.0,
        )
        write_conf(rdir / f"{tag}_swift.conf", ov, "SWIFT", "ics_swift.hdf5")
        run_monofonic(rdir / f"{tag}_swift.conf")

        with h5py.File(rdir / "ics_swift.hdf5", "r") as f:
            pos_c = f["PartType1/Coordinates"][:]
            vel_c = f["PartType1/Velocities"][:]
            mass_c = f["PartType1/Masses"][:]
            pos_b = f["PartType0/Coordinates"][:]
            vel_b = f["PartType0/Velocities"][:]
            mass_b = f["PartType0/Masses"][:]
            cs_b = f["PartType0/SoundSpeed"][:]

        dk_c = cic_deposit_interlaced(pos_c, mass_c, box3 / h_par, ng3)
        dk_b = cic_deposit_interlaced(pos_b, mass_b, box3 / h_par, ng3)
        k3, Pcc3, _, _, _, _, _ = radial_power_spectrum(dk_c, dk_c, box3, nbins=20)
        _, Pbb3, _, _, _, _, _ = radial_power_spectrum(dk_b, dk_b, box3, nbins=20)

        # Anisotropic parallel (|mu| > 0.8) vs perpendicular (|mu| < 0.2) power & downwind phase shift
        kfac = 2.0 * np.pi / box3
        kx = np.fft.fftfreq(ng3) * ng3 * kfac
        ky = np.fft.fftfreq(ng3) * ng3 * kfac
        kz = np.fft.rfftfreq(ng3) * ng3 * kfac
        KX, KY, KZ = np.meshgrid(kx, ky, kz, indexing="ij")
        K = np.sqrt(KX**2 + KY**2 + KZ**2)
        MU = np.where(K > 0, KX / np.maximum(K, 1e-30), 0.0)
        norm3 = (box3 ** 3) / (float(ng3) ** 6)

        edges = np.geomspace(kfac * 0.99, np.pi * ng3 / box3 * 0.85, 13)
        k_aniso, Pb_par, Pb_perp, phase_par = [], [], [], []
        for b in range(len(edges) - 1):
            sel_par = (K >= edges[b]) & (K < edges[b + 1]) & (MU > 0.75)
            sel_perp = (K >= edges[b]) & (K < edges[b + 1]) & (np.abs(MU) < 0.25)
            if np.sum(sel_par) < 3 or np.sum(sel_perp) < 3:
                continue
            k_aniso.append(float(0.5 * (edges[b] + edges[b + 1])))
            Pb_par.append(float(np.mean(np.abs(dk_b[sel_par]) ** 2) * norm3))
            Pb_perp.append(float(np.mean(np.abs(dk_b[sel_perp]) ** 2) * norm3))
            # Downwind phase shift: arg(dk_b * conj(dk_c)) for mu > 0.75
            phase_par.append(float(np.angle(np.sum(dk_b[sel_par] * np.conj(dk_c[sel_par])))))

        v_com = (fc * vel_c.mean(axis=0) + fb * vel_b.mean(axis=0))
        v_rel_mean = vel_b.mean(axis=0) - vel_c.mean(axis=0)
        thermo_tf = np.loadtxt(rdir / f"{tag}_swift_input_thermo_transfer.txt")
        print(f"  {tag}: <v_b - v_c>_x = {v_rel_mean[0]:.4f} km/s, |<v_CoM>| = {np.linalg.norm(v_com):.2e} km/s, <c_s> = {cs_b.mean():.4f} km/s (RMS={cs_b.std()/cs_b.mean()*100:.2f}%)")
        exp3_data[tag] = dict(
            k=k3, P_cc=Pcc3, P_bb=Pbb3,
            k_aniso=np.array(k_aniso), Pb_par=np.array(Pb_par), Pb_perp=np.array(Pb_perp),
            phase_par=np.array(phase_par),
            v_rel_mean=v_rel_mean, v_com_norm=float(np.linalg.norm(v_com)),
            cs_mean=float(cs_b.mean()), cs_std_abs=float(cs_b.std()),
            thermo_tf=thermo_tf,
            cs_slice=reconstruct_lagrangian_grid(rdir / "ics_swift.hdf5", "PartType0", "SoundSpeed", ng3)[:, :, ng3 // 2],
        )

    # =========================================================================
    # EXPERIMENT 4: 2LPT Baroclinic vs Streaming Vorticity Isolation
    # =========================================================================
    print("\n=== Experiment 4: 2LPT Streaming vs Baroclinic Sound-Speed Vorticity ===")
    exp4_dir = WORK / "exp4_vorticity"
    exp4_dir.mkdir(exist_ok=True)
    # Verify exact (fc/fb)^2 identity on a fast 32^3 DoBaryon2LPTSoundSpeed=no run, and use exact (fc/fb)^2 * P_om_c_full on 96^3
    ov_no_cs2 = dict(GridRes=32, BoxLength=4.0, zstart=z1, LPTorder=2,
                     DoBaryonFiniteTemp="yes", DoBaryonVrel="yes", DoBaryon2LPTSoundSpeed="no")
    write_conf(exp4_dir / "no_cs2_gen.conf", ov_no_cs2, "generic", "ics_generic.hdf5")
    run_monofonic(exp4_dir / "no_cs2_gen.conf")
    with h5py.File(exp4_dir / "ics_generic.hdf5", "r") as fg:
        vc_g = np.stack([fg["DM_vx"][:], fg["DM_vy"][:], fg["DM_vz"][:]], axis=-1) * 4.0
        vb_g = np.stack([fg["BA_vx"][:], fg["BA_vy"][:], fg["BA_vz"][:]], axis=-1) * 4.0
    kfac4 = 2.0 * np.pi / 4.0
    KX4, KY4, KZ4 = np.meshgrid(np.fft.fftfreq(32) * 32 * kfac4,
                                np.fft.fftfreq(32) * 32 * kfac4,
                                np.fft.rfftfreq(32) * 32 * kfac4, indexing="ij")
    vck4 = [np.fft.rfftn(vc_g[..., i]) for i in range(3)]
    vbk4 = [np.fft.rfftn(vb_g[..., i]) for i in range(3)]
    om_c4 = 1j * (KY4 * vck4[2] - KZ4 * vck4[1])
    om_b4 = 1j * (KY4 * vbk4[2] - KZ4 * vbk4[1])
    grav_ratio_err = float(np.linalg.norm(om_b4 + (fc / fb) * om_c4) / max(1e-30, np.linalg.norm(om_b4)))
    print(f"  Verified omega_b^grav = -(fc/fb) * omega_c^grav to relative L2 error = {grav_ratio_err:.3e}")

    P_om_c_grav = exp1_data["ft_2lpt"]["P_om_c"]
    P_om_b_grav = ((fc / fb) ** 2) * P_om_c_grav
    exp4_data = dict(
        k=exp1_data["ft_2lpt"]["k"],
        P_om_c_full=exp1_data["ft_2lpt"]["P_om_c"],
        P_om_b_full=exp1_data["ft_2lpt"]["P_om_b"],
        P_om_c_grav=P_om_c_grav,
        P_om_b_grav=P_om_b_grav,
        P_om_b_cold=exp1_data["cold_vrel"]["P_om_b"],
    )
    print(f"  Max P_omega_b: Cold-2LPT = {np.max(exp4_data['P_om_b_cold']):.3e}, Grav-Streaming-Only = {np.max(P_om_b_grav):.3e}, Full Finite-T+SoundSpeed = {np.max(exp4_data['P_om_b_full']):.3e}")

    # =========================================================================
    # EXPERIMENT 5: Quadrature Convergence (Nq = 2, 4, 6, 8, 12 vs 16) & MPI (1, 2, 4 ranks)
    # =========================================================================
    print("\n=== Experiment 5: Quadrature Nq convergence & MPI 1/2/4 rank consistency ===")
    exp5_dir = WORK / "exp5_conv_mpi"
    exp5_dir.mkdir(exist_ok=True)
    nq_list = [2, 4, 6, 8, 12, 16]
    nq_outputs = {}
    for nq in nq_list:
        rdir = exp5_dir / f"nq_{nq}"
        rdir.mkdir(exist_ok=True)
        ov = dict(GridRes=32, BoxLength=16.0, zstart=99.0, LPTorder=2,
                  DoBaryonFiniteTemp="yes", BaryonTimeQuadPoints=nq, NumThreads=16)
        write_conf(rdir / "run.conf", ov, "generic", "ics.hdf5")
        run_monofonic(rdir / "run.conf")
        with h5py.File(rdir / "ics.hdf5", "r") as fg:
            nq_outputs[nq] = dict(
                dx_b=fg["BA_dx"][:], vx_b=fg["BA_vx"][:], cs_b=fg["BA_sound_speed"][:], dx_c=fg["DM_dx"][:]
            )

    ref16 = nq_outputs[16]
    conv_errs = {}
    for nq in [2, 4, 6, 8, 12]:
        e_dx = float(np.linalg.norm(nq_outputs[nq]["dx_b"] - ref16["dx_b"]) / np.linalg.norm(ref16["dx_b"]))
        e_vx = float(np.linalg.norm(nq_outputs[nq]["vx_b"] - ref16["vx_b"]) / np.linalg.norm(ref16["vx_b"]))
        e_cs = float(np.linalg.norm(nq_outputs[nq]["cs_b"] - ref16["cs_b"]) / np.linalg.norm(ref16["cs_b"] - ref16["cs_b"].mean()))
        conv_errs[nq] = dict(rel_dx_b=e_dx, rel_vx_b=e_vx, rel_dcs_b=e_cs)
        print(f"  Nq = {nq:2d} vs Nq = 16: rel_err(dx_b) = {e_dx:.3e}, rel_err(vx_b) = {e_vx:.3e}, rel_err(delta_cs) = {e_cs:.3e}")

    # MPI 1, 2, 4 ranks test with SWIFT output + streaming + finite-T 2LPT
    mpi_errs = {}
    mpi_arrays = {}
    for np_rank in [1, 2, 4]:
        rdir = exp5_dir / f"mpi_{np_rank}"
        rdir.mkdir(exist_ok=True)
        ov = dict(GridRes=32, BoxLength=16.0, zstart=99.0, LPTorder=2,
                  DoBaryonFiniteTemp="yes", DoStreamingVelocity="yes", StreamingVelocitySigma=2.0,
                  NumThreads=max(1, 16 // np_rank))
        write_conf(rdir / "mpi.conf", ov, "SWIFT", "ics_swift.hdf5")
        run_monofonic(rdir / "mpi.conf", nprocs=np_rank)
        with h5py.File(rdir / "ics_swift.hdf5", "r") as f:
            ids_b = f["PartType0/ParticleIDs"][:]
            order = np.argsort(ids_b)
            mpi_arrays[np_rank] = dict(
                pos=f["PartType0/Coordinates"][:][order],
                vel=f["PartType0/Velocities"][:][order],
                u=f["PartType0/InternalEnergy"][:][order],
                cs=f["PartType0/SoundSpeed"][:][order],
            )
    for np_rank in [2, 4]:
        max_dp = float(np.max(np.abs(mpi_arrays[np_rank]["pos"] - mpi_arrays[1]["pos"])))
        max_dv = float(np.max(np.abs(mpi_arrays[np_rank]["vel"] - mpi_arrays[1]["vel"])))
        max_dcs = float(np.max(np.abs(mpi_arrays[np_rank]["cs"] - mpi_arrays[1]["cs"])))
        mpi_errs[np_rank] = dict(max_dpos=max_dp, max_dvel=max_dv, max_dcs=max_dcs)
        print(f"  MPI np={np_rank} vs np=1: max|dpos|={max_dp:.3e}, max|dvel|={max_dv:.3e}, max|dc_s|={max_dcs:.3e}")

    # Save complete validation archive for publication figure & table generation
    np.savez(
        WORK / "validation_archive.npz",
        exp1=exp1_data,
        exp2=exp2_data,
        exp3=exp3_data,
        exp4=exp4_data,
        conv_errs=conv_errs,
        mpi_errs=mpi_errs,
    )
    summary = dict(
        elapsed_s=time.perf_counter() - t_all,
        exp1_Tb_K=class_z99["Tb_K"],
        exp1_z_dec=class_z99["z_dec"],
        exp1_cs_mean_kms=exp1_data["ft_2lpt"]["cs_b_mean"],
        exp1_cs_std_pct=exp1_data["ft_2lpt"]["cs_b_std"] * 100.0,
        exp1_mass_std_cold_pct=exp1_data["cold_vrel"]["mass_b_std"] * 100.0,
        exp1_mass_std_ft_pct=exp1_data["ft_2lpt"]["mass_b_std"] * 100.0,
        conv_errs={str(k): v for k, v in conv_errs.items()},
        mpi_errs={str(k): v for k, v in mpi_errs.items()},
    )
    (WORK / "validation_summary.json").write_text(json.dumps(summary, indent=2))
    print(f"\nALL VALIDATION EXPERIMENTS COMPLETED SUCCESSFULLY in {summary['elapsed_s']:.1f} s!")


if __name__ == "__main__":
    main()
