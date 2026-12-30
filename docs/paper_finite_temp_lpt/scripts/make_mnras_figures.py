#!/usr/bin/env python3
"""
Generate publication-quality MNRAS figures (PDF) from validation_archive.npz
and CLASS perturbed-recombination cross-checks.
"""
from pathlib import Path
import h5py
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from classy import Class

plt.rcParams.update({
    "font.family": "serif",
    "mathtext.fontset": "cm",
    "font.size": 8.5,
    "axes.labelsize": 9.0,
    "axes.titlesize": 9.0,
    "legend.fontsize": 7.4,
    "xtick.labelsize": 8.0,
    "ytick.labelsize": 8.0,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.top": True,
    "ytick.right": True,
    "lines.linewidth": 1.35,
    "axes.linewidth": 0.8,
    "pdf.fonttype": 42,
})

WORK = Path("/cosma5/data/durham/dc-jess1/.tmp/ft_monofonic_work/validation")
FIGDIR = Path("/cosma5/data/durham/dc-jess1/.tmp/monofonic-finite-temp-baryons/docs/paper_finite_temp_lpt/figures")
FIGDIR.mkdir(parents=True, exist_ok=True)

# Okabe-Ito colorblind-safe palette
C_BLACK = "#111111"
C_BLUE = "#0072B2"
C_ORANGE = "#E69F00"
C_RED = "#D55E00"
C_GREEN = "#009E73"
C_PURPLE = "#CC79A7"
C_CYAN = "#56B4E9"

arc = np.load(WORK / "validation_archive.npz", allow_pickle=True)
exp1 = arc["exp1"].item()
exp2 = arc["exp2"].item()
exp3 = arc["exp3"].item()
exp4 = arc["exp4"].item()
conv_errs = arc["conv_errs"].item()

cl1 = exp1["class"]
k_nyq1 = np.pi * 96 / 1.0  # 301.6 h/Mpc


# =============================================================================
# FIGURE 1: Jeans-Scale Power Spectra, Suppression Ratio, Velocity, Residuals
# =============================================================================
fig, axes = plt.subplots(2, 2, figsize=(6.97, 5.4))

# (a) P_c(k) and P_b(k)
ax = axes[0, 0]
k_cl = cl1["k_hMpc"]
sel_cl = (k_cl >= 4.0) & (k_cl <= 420.0)
ax.loglog(k_cl[sel_cl], cl1["P_dc"][sel_cl], color=C_BLACK, lw=1.5, label=r"CLASS $\delta_{\mathrm{c}}$ ($z=99$)")
ax.loglog(k_cl[sel_cl], cl1["P_db"][sel_cl], color=C_BLUE, lw=1.5, label=r"CLASS $\delta_{\mathrm{b}}$ ($z=99$)")

ft2 = exp1["ft_2lpt"]
cold_v = exp1["cold_vrel"]
mask_k = ft2["k"] <= 0.85 * k_nyq1
ax.loglog(ft2["k"][mask_k], ft2["P_cc"][mask_k], "o", ms=3.2, color=C_BLACK, mfc="none", mew=0.9, label=r"FT-2LPT particles $\delta_{\mathrm{c}}$")
ax.loglog(ft2["k"][mask_k], ft2["P_bb"][mask_k], "s", ms=3.2, color=C_BLUE, mfc="none", mew=0.9, label=r"FT-2LPT particles $\delta_{\mathrm{b}}$")
ax.loglog(cold_v["k"][mask_k], cold_v["P_bb"][mask_k], "^", ms=3.0, color=C_RED, alpha=0.85, label=r"Cold legacy $\delta_{\mathrm{b}}$ ($v_{\mathrm{bc}}$)")
ax.axvline(k_nyq1, color="0.65", ls=":", lw=0.9)
ax.set_xlim(5.0, 350.0)
ax.set_xlabel(r"$k\;[h\,\mathrm{Mpc}^{-1}]$")
ax.set_ylabel(r"$P_\delta(k)\;[h^{-3}\,\mathrm{Mpc}^3]$")
ax.set_title(r"(a) Density power spectra ($L=1\,h^{-1}\mathrm{Mpc},\; z=99$)")
ax.legend(loc="lower left", frameon=False, ncol=1)

# (b) Baryon-to-CDM ratio P_b(k) / P_c(k)
ax = axes[0, 1]
ax.semilogx(k_cl[sel_cl], cl1["P_db"][sel_cl] / cl1["P_dc"][sel_cl], color=C_BLACK, lw=1.7, label="CLASS linear theory")
ax.semilogx(ft2["k"][mask_k], ft2["P_bb"][mask_k] / ft2["P_cc"][mask_k], "o", ms=3.5, color=C_BLUE, label="Finite-$T$ 2LPT (particles)")
ax.semilogx(exp1["ft_1lpt"]["k"][mask_k], exp1["ft_1lpt"]["P_bb"][mask_k] / exp1["ft_1lpt"]["P_cc"][mask_k],
            "x", ms=3.5, color=C_CYAN, label="Finite-$T$ 1LPT (particles)")
ax.semilogx(cold_v["k"][mask_k], cold_v["P_bb"][mask_k] / cold_v["P_cc"][mask_k],
            "^--", ms=3.2, lw=1.0, color=C_RED, label=r"Cold legacy ($z_{\mathrm{target}}=0$, $v_{\mathrm{bc}}$)")
cold_nv = exp1["cold_no_vrel"]
ax.semilogx(cold_nv["k"][mask_k], cold_nv["P_bb"][mask_k] / cold_nv["P_cc"][mask_k],
            "v:", ms=3.0, lw=1.0, color=C_ORANGE, label=r"Cold legacy ($z_{\mathrm{target}}=0$, no $v_{\mathrm{bc}}$)")
ax.set_xlim(5.0, 350.0)
ax.set_ylim(-0.05, 1.45)
ax.set_xlabel(r"$k\;[h\,\mathrm{Mpc}^{-1}]$")
ax.set_ylabel(r"$P_{\mathrm{b}}(k)\,/\,P_{\mathrm{c}}(k)$")
ax.set_title("(b) Jeans-scale baryon suppression ratio")
ax.legend(loc="upper right", frameon=False)

# (c) Velocity divergence power spectra P_{nabla.v}(k)
ax = axes[1, 0]
ax.loglog(k_cl[sel_cl], cl1["P_vc_div"][sel_cl], color=C_BLACK, lw=1.5, label=r"CLASS $\theta_{\mathrm{c}}$")
ax.loglog(k_cl[sel_cl], cl1["P_vb_div"][sel_cl], color=C_BLUE, lw=1.5, label=r"CLASS $\theta_{\mathrm{b}}$")
ax.loglog(k_cl[sel_cl], cl1["P_vbc_div"][sel_cl], color=C_GREEN, lw=1.4, ls="--", label=r"CLASS $\theta_{\mathrm{bc}}$")
ax.loglog(ft2["k"][mask_k], ft2["P_tcc"][mask_k], "o", ms=3.2, color=C_BLACK, mfc="none", label=r"FT-2LPT $\theta_{\mathrm{c}}$")
ax.loglog(ft2["k"][mask_k], ft2["P_tbb"][mask_k], "s", ms=3.2, color=C_BLUE, mfc="none", label=r"FT-2LPT $\theta_{\mathrm{b}}$")
ax.loglog(ft2["k"][mask_k], ft2["P_tbc"][mask_k], "d", ms=3.2, color=C_GREEN, mfc="none", label=r"FT-2LPT $\theta_{\mathrm{bc}}$")
ax.loglog(cold_v["k"][mask_k], cold_v["P_tbc"][mask_k], "^", ms=3.0, color=C_RED, alpha=0.8, label=r"Cold legacy $\theta_{\mathrm{bc}}$")
ax.set_xlim(5.0, 350.0)
ax.set_xlabel(r"$k\;[h\,\mathrm{Mpc}^{-1}]$")
ax.set_ylabel(r"$P_{\nabla\cdot\mathbf{v}}(k)\;[(\mathrm{km\,s^{-1}})^2\,h^{-1}\,\mathrm{Mpc}]$")
ax.set_title("(c) Velocity-divergence & relative-velocity spectra")
ax.legend(loc="lower left", frameon=False, ncol=2)

# (d) Cross-correlation r(k) & SPT/Particle ratio residual vs CLASS
ax = axes[1, 1]
rat_cl_interp = np.interp(ft2["k"][mask_k], k_cl, cl1["P_db"] / cl1["P_dc"])
rat_spt = ft2["P_db_spt"][mask_k] / ft2["P_dc_spt"][mask_k]
rat_part = ft2["P_bb"][mask_k] / ft2["P_cc"][mask_k]
ax.semilogx(ft2["k"][mask_k], ft2["r_c_lin"][mask_k], "-", color=C_BLACK, lw=1.4, label=r"$r(\delta_{\mathrm{c}}^{\mathrm{IC}}, \delta_{\mathrm{c}}^{\mathrm{lin}})$")
ax.semilogx(ft2["k"][mask_k], ft2["r_b_lin"][mask_k], "--", color=C_BLUE, lw=1.4, label=r"$r(\delta_{\mathrm{b}}^{\mathrm{IC}}, \delta_{\mathrm{b}}^{\mathrm{lin}})$")
ax.semilogx(ft2["k"][mask_k], rat_spt / rat_cl_interp, "s-", ms=2.8, lw=1.1, color=C_GREEN,
            label=r"$(P_{\mathrm{b}}/P_{\mathrm{c}})_{\mathrm{FT-lin}} / \mathrm{CLASS}$")
ax.semilogx(ft2["k"][mask_k], rat_part / rat_cl_interp, "o-", ms=2.8, lw=1.1, color=C_PURPLE,
            label=r"$(P_{\mathrm{b}}/P_{\mathrm{c}})_{\mathrm{FT-2LPT}} / \mathrm{CLASS}$")
ax.axhline(1.0, color="0.6", ls=":", lw=0.9)
ax.set_xlim(5.0, 350.0)
ymin_1d = min(0.92, float(np.nanmin(rat_part / rat_cl_interp)) - 0.03)
ymax_1d = max(1.05, float(np.nanmax(rat_part / rat_cl_interp)) + 0.03)
ax.set_ylim(max(0.5, ymin_1d), min(1.3, ymax_1d))
ax.set_xlabel(r"$k\;[h\,\mathrm{Mpc}^{-1}]$")
ax.set_ylabel("Correlation $r(k)$ / Ratio")
ax.set_title("(d) Phase correlation & ratio to CLASS")
ax.legend(loc="lower left", frameon=False)

fig.tight_layout(pad=0.6, w_pad=1.2)
fig.savefig(FIGDIR / "fig1_jeans_power_ratios.pdf", bbox_inches="tight", pad_inches=0.03)
plt.close(fig)


# =============================================================================
# FIGURE 2: Linear Thermo Cross-Check vs CLASS, P_{delta_T}, and Mass PDF
# =============================================================================
# Query CLASS with perturbed_recombination='yes' at k_output_values <= 5 1/Mpc for direct points!
k_pr_Mpc = [0.02, 0.05, 0.15, 0.5, 1.5, 4.5]
c_pr = Class()
c_pr.set({
    "output": "dTk,vTk", "gauge": "synchronous", "P_k_max_1/Mpc": 6.0, "z_max_pk": 1080.0,
    "perturbed_recombination": "yes", "k_output_values": ",".join(str(x) for x in k_pr_Mpc),
    "h": 0.6766, "Omega_b": 0.04897, "Omega_cdm": 0.30964 - 0.04897,
    "T_cmb": 2.7255, "YHe": 0.2454, "N_ur": 3.046, "A_s": 2.105e-9, "n_s": 0.9665,
})
c_pr.compute()
pts_pr = c_pr.get_perturbations()["scalar"]
k_pr_hMpc, ratio_dT_db_cl, ratio_dxe_db_cl = [], [], []
for ik, kv in enumerate(k_pr_Mpc):
    pt_i = pts_pr[ik]
    a_arr = pt_i["a"]
    dTb_v = np.interp(0.01, a_arr, pt_i["delta_Tb"])
    dchi_v = np.interp(0.01, a_arr, pt_i["delta_chi"])
    db_v = np.interp(0.01, a_arr, pt_i["delta_b"])
    k_pr_hMpc.append(kv / 0.6766)
    ratio_dT_db_cl.append(dTb_v / db_v)
    ratio_dxe_db_cl.append(dchi_v / db_v)
c_pr.struct_cleanup()
c_pr.empty()

fig, axes = plt.subplots(1, 3, figsize=(6.97, 2.55))

# (a) Scale-dependent thermodynamic transfer functions vs CLASS perturbed_recombination
ax = axes[0]
tf = ft2["thermo_tf"]
k_tf = tf[:, 0]
sel_tf = (k_tf >= 1e-2) & (k_tf <= 500.0)
db_tf = tf[sel_tf, 3]
dT_tf = tf[sel_tf, 8]
dxe_tf = tf[sel_tf, 10]
dcs2_tf = tf[sel_tf, 11]

ax.semilogx(k_tf[sel_tf], dT_tf / db_tf, color=C_BLUE, lw=1.5, label=r"Ours: $\delta_T / \delta_{\mathrm{b}}$")
ax.semilogx(k_tf[sel_tf], dcs2_tf / db_tf, color=C_GREEN, lw=1.3, ls="--", label=r"Ours: $\delta_{c^2} / \delta_{\mathrm{b}}$")
ax.semilogx(k_tf[sel_tf], np.abs(dxe_tf / db_tf), color=C_PURPLE, lw=1.2, ls="-.", label=r"Ours: $|\delta_{x_e} / \delta_{\mathrm{b}}|$")
ax.semilogx(k_pr_hMpc, ratio_dT_db_cl, "o", ms=4.2, color=C_BLACK, label=r"CLASS $\delta_T/\delta_{\mathrm{b}}$")
ax.semilogx(k_pr_hMpc, np.abs(ratio_dxe_db_cl), "s", ms=3.8, color=C_RED, mfc="none", label=r"CLASS $|\delta_{x_e}/\delta_{\mathrm{b}}|$")
ax.axvspan(22.0, 500.0, color="0.92", zorder=0, label=r"CLASS ndf15 fails")
ax.axhline(2.0 / 3.0, color="0.55", ls=":", lw=0.8)
ax.set_xlim(1e-2, 500.0)
ax.set_ylim(-0.05, 0.95)
ax.set_xlabel(r"$k\;[h\,\mathrm{Mpc}^{-1}]$")
ax.set_ylabel("Transfer ratio ($z=99$)")
ax.set_title(r"(a) $\delta_T, \delta_{x_e}$ vs CLASS")
ax.legend(loc="upper left", frameon=False, fontsize=6.6)

# (b) Temperature & Sound-Speed Power Spectra (1LPT vs 2LPT)
ax = axes[1]
ft1 = exp1["ft_1lpt"]
ax.loglog(ft2["k"][mask_k], ft2["P_dT"][mask_k], "o-", ms=3.0, color=C_BLUE, label=r"2LPT $P_{\delta_T}(k)$")
ax.loglog(ft1["k"][mask_k], ft1["P_dT"][mask_k], "--", color=C_CYAN, lw=1.3, label=r"1LPT $P_{\delta_T}(k)$")
ax.loglog(ft2["k"][mask_k], ft2["P_dcs"][mask_k], "s-", ms=2.8, color=C_GREEN, label=r"2LPT $P_{\delta_{c_s}}(k)$")
ax.set_xlim(5.0, 320.0)
ax.set_xlabel(r"$k\;[h\,\mathrm{Mpc}^{-1}]$")
ax.set_ylabel(r"$P(k)\;[h^{-3}\,\mathrm{Mpc}^3]$")
ax.set_title(r"(b) $T_{\mathrm{b}}$ & $c_s$ power spectra")
ax.legend(loc="lower left", frameon=False)

# (c) Particle Mass PDF m_b / <m_b> in SWIFT output
ax = axes[2]
with h5py.File(WORK / "exp1_jeans/cold_vrel/ics_swift.hdf5", "r") as f:
    mb_cold = f["PartType0/Masses"][:]
    mb_cold /= mb_cold.mean()
with h5py.File(WORK / "exp1_jeans/ft_2lpt/ics_swift.hdf5", "r") as f:
    mb_ft = f["PartType0/Masses"][:]
    mb_ft /= mb_ft.mean()

bins = np.linspace(0.65, 1.35, 75)
ax.hist(mb_cold, bins=bins, density=True, histtype="step", lw=1.4, color=C_RED,
        label=f"Cold legacy ($\\sigma={mb_cold.std()*100:.1f}\\%$)")
ax.hist(mb_ft, bins=bins, density=True, histtype="stepfilled", alpha=0.35, color=C_BLUE)
ax.hist(mb_ft, bins=bins, density=True, histtype="step", lw=1.4, color=C_BLUE,
        label=f"FT-2LPT ($\\sigma={mb_ft.std()*100:.2f}\\%$)")
ax.set_yscale("log")
ax.set_ylim(1e-2, 80.0)
ax.set_xlabel(r"$m_{\mathrm{b}}\,/\,\bar{m}_{\mathrm{b}}$")
ax.set_ylabel("Probability density")
ax.set_title("(c) Gas particle mass PDF")
ax.legend(loc="upper right", frameon=False, fontsize=6.8)

fig.tight_layout(pad=0.5, w_pad=1.0)
fig.savefig(FIGDIR / "fig2_sound_speed_and_masses.pdf", bbox_inches="tight", pad_inches=0.03)
plt.close(fig)


# =============================================================================
# FIGURE 3: BAO & Large-Scale Box Validation (L = 64 Mpc/h, z = 49)
# =============================================================================
cl2 = exp2["class"]
ft2_bao = exp2["ft_2lpt"]
k_nyq2 = np.pi * 96 / 64.0
mk2 = ft2_bao["k"] <= 0.8 * k_nyq2

fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(3.32, 4.1), gridspec_kw={"height_ratios": [1.5, 1.0]}, sharex=True)
sel2 = (cl2["k_hMpc"] >= 0.08) & (cl2["k_hMpc"] <= 5.0)
ax1.semilogx(cl2["k_hMpc"][sel2], (cl2["k_hMpc"][sel2] ** 1.5) * cl2["P_dbc"][sel2],
             color=C_BLACK, lw=1.5, label=r"CLASS $P_{\mathrm{bc}}(k)$ ($z=49$)")
ax1.semilogx(ft2_bao["k"][mk2], (ft2_bao["k"][mk2] ** 1.5) * ft2_bao["P_bc_diff"][mk2],
             "o", ms=3.4, color=C_BLUE, label="FT-2LPT SWIFT particles")
ax1.semilogx(exp2["cold_vrel"]["k"][mk2], (exp2["cold_vrel"]["k"][mk2] ** 1.5) * exp2["cold_vrel"]["P_bc_diff"][mk2],
             "^", ms=3.0, color=C_ORANGE, mfc="none", label="Cold legacy ($v_{\\mathrm{bc}}$)")
ax1.set_ylabel(r"$k^{3/2}\,P_{\mathrm{bc}}(k)\;[\mathrm{Mpc}^{3/2}\,h^{-3/2}]$")
ax1.set_title(r"BAO relative density ($L=64\,h^{-1}\mathrm{Mpc},\;z=49$)", fontsize=8.3)
ax1.legend(loc="upper right", frameon=False)

Pc_cl2 = np.interp(ft2_bao["k"][mk2], cl2["k_hMpc"], cl2["P_dc"])
Pb_cl2 = np.interp(ft2_bao["k"][mk2], cl2["k_hMpc"], cl2["P_db"])
ax2.semilogx(ft2_bao["k"][mk2], ft2_bao["P_cc"][mk2] / Pc_cl2 - 1.0, "o-", ms=3.0, color=C_BLACK, label=r"$P_{\mathrm{c}}/P_{\mathrm{c}}^{\mathrm{CLASS}} - 1$")
ax2.semilogx(ft2_bao["k"][mk2], ft2_bao["P_bb"][mk2] / Pb_cl2 - 1.0, "s--", ms=3.0, color=C_BLUE, label=r"$P_{\mathrm{b}}/P_{\mathrm{b}}^{\mathrm{CLASS}} - 1$")
ax2.axhline(0.0, color="0.6", ls=":", lw=0.9)
ax2.set_xlim(0.085, 4.2)
ax2.set_ylim(-0.04, 0.04)
ax2.set_xlabel(r"$k\;[h\,\mathrm{Mpc}^{-1}]$")
ax2.set_ylabel("Fractional residual")
ax2.legend(loc="lower left", frameon=False)

fig.tight_layout(pad=0.5)
fig.savefig(FIGDIR / "fig3_bao_large_scale.pdf", bbox_inches="tight", pad_inches=0.03)
plt.close(fig)


# =============================================================================
# FIGURE 4: Coherent Supersonic Streaming Anisotropy & Downwind Phase Shift
# =============================================================================
fig, axes = plt.subplots(1, 3, figsize=(6.97, 2.55))

# (a) Monopole suppression P_b(k, V_bc) / P_b(k, 0)
ax = axes[0]
e0 = exp3["vbc_0sig"]
k_nyq3 = np.pi * 64 / 1.0
mk3 = e0["k"] <= 0.78 * k_nyq3
for sig, col, mk_sym in [(1, C_CYAN, "o"), (2, C_ORANGE, "s"), (3, C_RED, "^")]:
    ei = exp3[f"vbc_{sig}sig"]
    ax.semilogx(e0["k"][mk3], ei["P_bb"][mk3] / e0["P_bb"][mk3],
                f"{mk_sym}-", ms=3.2, color=col, label=rf"$V_{{\mathrm{{bc}}}} = {sig}\,\sigma_{{v_{{\mathrm{{bc}}}}}}$")
ax.axhline(1.0, color="0.6", ls=":", lw=0.9)
ax.set_xlim(6.0, 170.0)
ax.set_ylim(0.0, 1.08)
ax.set_xlabel(r"$k\;[h\,\mathrm{Mpc}^{-1}]$")
ax.set_ylabel(r"$P_{\mathrm{b}}(k; V_{\mathrm{bc}})\,/\,P_{\mathrm{b}}(k; 0)$")
ax.set_title("(a) Monopole streaming suppression")
ax.legend(loc="lower left", frameon=False)

# (b) Parallel (mu > 0.75) vs Perpendicular (|mu| < 0.25) anisotropy
ax = axes[1]
for sig, col in [(2, C_BLUE), (3, C_RED)]:
    ei = exp3[f"vbc_{sig}sig"]
    ax.loglog(ei["k_aniso"], ei["Pb_perp"], "o-", ms=3.0, color=col, label=rf"${sig}\sigma$, $|\mu|<0.25$ ($\perp$)")
    ax.loglog(ei["k_aniso"], ei["Pb_par"], "s--", ms=3.0, color=col, mfc="none", label=rf"${sig}\sigma$, $\mu>0.75$ ($\parallel$)")
ax.set_xlim(6.0, 175.0)
ax.set_xlabel(r"$k\;[h\,\mathrm{Mpc}^{-1}]$")
ax.set_ylabel(r"$P_{\mathrm{b}}(k,\mu)\;[h^{-3}\,\mathrm{Mpc}^3]$")
ax.set_title(r"(b) Anisotropic $P_{\mathrm{b}}(k,\mu)$")
ax.legend(loc="lower left", frameon=False, fontsize=6.8)

# (c) Downwind baryon-CDM spatial phase shift arg(delta_b * conj(delta_c))
ax = axes[2]
for sig, col, sym in [(0, C_BLACK, "d"), (1, C_CYAN, "o"), (2, C_BLUE, "s"), (3, C_RED, "^")]:
    ei = exp3[f"vbc_{sig}sig"]
    # Compare measured SWIFT particle phase shift with exact moving-background linear theory along mu=1!
    tf_s = ei["thermo_tf"]
    k_s = tf_s[:, 0]
    dc_s = tf_s[:, 1] + 1j * tf_s[:, 2]
    db_s = tf_s[:, 3] + 1j * tf_s[:, 4]
    # Scale mu=1 theory phase by mean <mu> ~ 0.875 of the mu > 0.75 cone
    ph_th = np.angle(db_s * np.conj(dc_s))
    sel_s = (k_s >= 5.0) & (k_s <= 180.0)
    if sig > 0:
        ax.semilogx(k_s[sel_s], ph_th[sel_s] * 0.875, "-", lw=1.0, color=col, alpha=0.65)
    ax.semilogx(ei["k_aniso"], ei["phase_par"], sym, ms=3.8, color=col, label=rf"$V_{{\mathrm{{bc}}}}={sig}\sigma$ (SWIFT)")
ax.axhline(0.0, color="0.6", ls=":", lw=0.8)
ax.set_xlim(6.0, 175.0)
ax.set_xlabel(r"$k\;[h\,\mathrm{Mpc}^{-1}]$")
ax.set_ylabel(r"Phase shift $\Delta\varphi_{\mathrm{bc}}(k, \mu>0.75)\;[\mathrm{rad}]$")
ax.set_title("(c) Downwind baryon\u2013CDM phase shift", fontsize=8.5)
ax.legend(loc="lower left", frameon=False, fontsize=6.8)

fig.tight_layout(pad=0.5, w_pad=1.0)
fig.savefig(FIGDIR / "fig4_streaming_anisotropy_phase.pdf", bbox_inches="tight", pad_inches=0.03)
plt.close(fig)


# =============================================================================
# FIGURE 5: 2D Spatial Slices of Local Adiabatic Sound Speed c_s(x, y)
# =============================================================================
fig, axes = plt.subplots(1, 2, figsize=(6.97, 2.95), sharex=True, sharey=True)
fig.subplots_adjust(wspace=0.14)
cs0 = exp3["vbc_0sig"]["cs_slice"]
cs3 = exp3["vbc_3sig"]["cs_slice"]
vmin = min(np.percentile(cs0, 1.0), np.percentile(cs3, 1.0))
vmax = max(np.percentile(cs0, 99.0), np.percentile(cs3, 99.0))

im0 = axes[0].imshow(cs0.T, origin="lower", extent=[0, 1.0, 0, 1.0], cmap="inferno", vmin=vmin, vmax=vmax)
axes[0].set_title(r"(a) Sound speed $c_s(\mathbf{x})$ ($V_{\mathrm{bc}} = 0$, $z=99$)", fontsize=8.6)
axes[0].set_xlabel(r"$x\;[h^{-1}\,\mathrm{Mpc}]$")
axes[0].set_ylabel(r"$y\;[h^{-1}\,\mathrm{Mpc}]$")

im1 = axes[1].imshow(cs3.T, origin="lower", extent=[0, 1.0, 0, 1.0], cmap="inferno", vmin=vmin, vmax=vmax)
axes[1].set_title(r"(b) Sound speed $c_s(\mathbf{x})$ ($V_{\mathrm{bc}} = 3\sigma\,\hat{\mathbf{x}}$, $z=99$)", fontsize=8.6)
axes[1].set_xlabel(r"$x\;[h^{-1}\,\mathrm{Mpc}]$")
axes[1].annotate("", xy=(0.86, 0.90), xytext=(0.62, 0.90),
                 arrowprops=dict(arrowstyle="->", color="white", lw=1.6))
axes[1].text(0.74, 0.93, r"$\mathbf{V}_{\mathrm{bc}}$", color="white", ha="center", fontsize=8.5)

cbar = fig.colorbar(im1, ax=axes.ravel().tolist(), shrink=0.92, pad=0.025)
cbar.set_label(r"Adiabatic sound speed $c_s(\mathbf{x})\;[\mathrm{km\,s^{-1}}]$")
fig.savefig(FIGDIR / "fig5_spatial_sound_speed_slices.pdf", bbox_inches="tight")
plt.close(fig)


# =============================================================================
# FIGURE 6: 2LPT Vorticity Generation & Quadrature Convergence
# =============================================================================
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(6.97, 2.7))

k4 = exp4["k"]
mk4 = k4 <= 0.85 * k_nyq1
ax1.loglog(k4[mk4], exp4["P_om_b_full"][mk4], "o-", ms=3.2, color=C_BLUE,
           label=r"Baryon $\boldsymbol{\omega}_{\mathrm{b}}$ (full finite-$T$ + $\delta_{c_s^2}$)")
ax1.loglog(k4[mk4], exp4["P_om_b_grav"][mk4], "s--", ms=3.0, color=C_CYAN,
           label=r"Baryon $\boldsymbol{\omega}_{\mathrm{b}}$ (grav. streaming only)")
ax1.loglog(k4[mk4], exp4["P_om_c_full"][mk4], "^-", ms=3.0, color=C_BLACK,
           label=r"CDM $\boldsymbol{\omega}_{\mathrm{c}}$ (two-fluid 2LPT)")
ax1.loglog(k4[mk4], np.maximum(exp4["P_om_b_cold"][mk4], 1e-32), ":", color=C_RED, lw=1.2,
           label=r"Cold single-potential 2LPT ($\equiv 0$)")
ax1.set_xlim(5.0, 320.0)
p_om_min = max(1e-34, float(np.min(exp4["P_om_c_full"][mk4])) * 0.15)
p_om_max = float(np.max(exp4["P_om_b_grav"][mk4])) * 25.0
ax1.set_ylim(p_om_min, p_om_max)
ax1.set_xlabel(r"$k\;[h\,\mathrm{Mpc}^{-1}]$")
ax1.set_ylabel(r"$P_{\boldsymbol{\omega}}(k)\;[(\mathrm{km\,s^{-1}})^2\,h^{-1}\,\mathrm{Mpc}]$")
ax1.set_title("(a) 2LPT streaming & baroclinic vorticity", fontsize=8.6)
ax1.legend(loc="lower right", frameon=False, fontsize=6.7)

nqs = sorted(int(k) for k in conv_errs.keys())
err_dx = [conv_errs[n]["rel_dx_b"] for n in nqs]
err_vx = [conv_errs[n]["rel_vx_b"] for n in nqs]
err_cs = [conv_errs[n]["rel_dcs_b"] for n in nqs]

ax2.semilogy(nqs, err_dx, "o-", ms=4.2, color=C_BLUE, label=r"Displacement $\|\Delta\boldsymbol{\Psi}_{\mathrm{b}}\| / \|\boldsymbol{\Psi}_{\mathrm{b}}\|$")
ax2.semilogy(nqs, err_vx, "s--", ms=4.0, color=C_GREEN, label=r"Velocity $\|\Delta\mathbf{v}_{\mathrm{b}}\| / \|\mathbf{v}_{\mathrm{b}}\|$")
ax2.semilogy(nqs, err_cs, "^-.", ms=4.0, color=C_RED, label=r"Sound speed $\|\Delta c_s\| / \|\delta c_s\|$")
ax2.axvline(8, color="0.55", ls=":", lw=1.0, label=r"Default $N_q = 8$")
ax2.set_xlabel("Gauss\u2013Legendre quadrature order $N_q$ in $s = \\sqrt{a}$")
ax2.set_ylabel(r"Relative $L_2$ error vs $N_q = 16$")
ax2.set_title("(b) Forward Green's-matrix convergence", fontsize=8.6)
ax2.legend(loc="upper right", frameon=False, fontsize=7.0)

fig.tight_layout(pad=0.55, w_pad=1.2)
fig.savefig(FIGDIR / "fig6_vorticity_and_convergence.pdf", bbox_inches="tight", pad_inches=0.03)
plt.close(fig)

print("Generated all 6 MNRAS PDF figures in:", FIGDIR)
