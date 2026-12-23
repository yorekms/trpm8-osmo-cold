#!/usr/bin/env python3
"""
Render FINALIZED 350-DPI Publication Figure 14 (PNG + Vector PDF) for Manuscript v2.12:
100% Exact Physical Electrostatics Suite M8D Closure (29 Jobs = 970.0 ns, Zero Pre-Fix k_dh Dependence):
  - Panel A: Suite M8D-2b (7 x 50 ns = 350 ns, lambda_D = 0.7885 / 0.7785 nm): 3D Cav1.3/Cav1.2 + Nav1.8
             z-profiles (Bidirectional de novo Cav1.2+Nav1.8 vs 37 C PKA expulsion) + all-7 f_core40 / r_misc bars
  - Panel B: Suite M8D-1b (Sim_P11_v2, 6 x 50 ns = 300 ns, lambda_D = 0.720 / 0.778 nm): Dilute 50x50 nm 2D-PM
             lateral profiles (WT slab, WT dispersed de novo Kp=441.2, PKA reset, 5R->5Q+3AroA surgical ejection)
  - Panel C: Suite M8D-1b Bounded f_core40 (+/- 10-Blk SEM) & Geometric Kp showing TRPM8 capture, PKA total
             dissolution (p=4.9e-7), & surgical 5R->5Q+3AroA TRPM8 ejection (p=1.6e-7) with intact Cav1.3 + Nav1.8
  - Panel D: Suite M8D-3 + M8D-3b (16 x 20 ns = 320 ns Explicit Water PME, AmberTools 24.8 phosaa14SB -2e SEP/TPO):
             174.6x 5R->5Q collapse (p=4.8e-4), 8.0x -2e Nav1.8 collapse (p=3.9e-4), & Arg<->SEP/TPO self-chelation cage
  - Panel E: Finalized 4 / 4 ALL-CONFIRMED Popperian H1-H4 Scorecard (Exact Electrostatics)

100% CPU-only Matplotlib rendering. 0% GPU load.
"""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import numpy as np

SCRATCH = Path(r"C:\Users\patel\.gemini\antigravity\brain\b01dc75c-51b2-4020-82a0-aab82693f3e0\scratch")
ART_DIR = Path(r"C:\Users\patel\.gemini\antigravity\brain\b01dc75c-51b2-4020-82a0-aab82693f3e0")
OUT_M8D = Path(r"Z:\Matt\TRPM8_Osmo_Cold\06_LLPS_Scaffold_Client_Association_and_SimPlan\Suite_M8D_Completed_Results")
Z_REPO_OUT = Path(r"Z:\Matt\TRPM8_Osmo_Cold\repo_v2_7\analysis\outputs")
DEPLOY_OUT = SCRATCH / "trpm8_pages_deploy" / "analysis" / "outputs"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.4,
    "axes.titlesize": 9.4,
    "axes.labelsize": 8.5,
    "xtick.labelsize": 7.7,
    "ytick.labelsize": 7.8,
    "legend.fontsize": 7.2,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.facecolor": "white",
    "savefig.dpi": 350,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

COL_CAV = "#1F5AA6"    # Deep cobalt (Cav1.3 / Cav1.2)
COL_NAV = "#D96B27"    # Burnt orange (Nav1.8)
COL_TRP = "#00897B"    # Rich teal (TRPM8_Star4)
COL_AKP = "#8E6C8A"    # Muted plum (AKAP5)
COL_RED = "#C62828"    # Crimson (PKA / Kill-switch)
COL_GRN = "#1B7A3E"    # Forest green (Confirmed)
COL_MAG = "#B8336A"    # Magenta (Intramolecular SEP/TPO)


def sig_bracket(ax, x1, x2, y, h, txt, col="#111111", fs=6.8):
    ax.plot([x1, x1, x2, x2], [y, y + h, y + h, y], lw=0.95, color=col)
    ax.text((x1 + x2) / 2.0, y + h + 0.012 * abs(ax.get_ylim()[1] - ax.get_ylim()[0]),
            txt, ha="center", va="bottom", fontsize=fs, fontweight="bold", color=col)


def main():
    m2b = json.loads((SCRATCH / "sim_m8d2b_kdh_results.json").read_text(encoding="utf-8"))
    ba = json.loads((SCRATCH / "sim_p11_v2_blocka_results.json").read_text(encoding="utf-8"))
    bc = json.loads((SCRATCH / "sim_p11_blockc_m8d3b_results.json").read_text(encoding="utf-8"))

    j2 = {j["short_id"]: j for j in m2b["jobs"]}
    ja = {j["job_id"]: j for j in ba["jobs"]}

    fig = plt.figure(figsize=(15.4, 12.6), dpi=350)
    gs = gridspec.GridSpec(
        3, 2, figure=fig,
        top=0.892, bottom=0.045, left=0.060, right=0.980,
        height_ratios=[1.05, 1.00, 0.42],
        width_ratios=[1.12, 1.00],
        hspace=0.34, wspace=0.22,
    )

    # =========================================================================
    # PANEL A (Top-Left): M8D-2b (7 x 50 ns, Exact lambda_D = 0.7885/0.7785 nm)
    # Left: Cav1.2+Nav1.8 WT Dispersed vs 37 C PKA z-profile | Right: All 7 f_core40 + r_misc
    # =========================================================================
    gs_a = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[0, 0], width_ratios=[1.00, 1.08], wspace=0.58)

    # A1: Normalized 3D z-profiles comparing Cav1.2+Nav1.8 WT Dispersed vs 37 C PKA Reset
    ax_a1 = fig.add_subplot(gs_a[0, 0])
    for sid, col_c, col_n, ls, lbl_tag in [
        ("Cav12_WT_pH688_disp", COL_CAV, COL_NAV, "-", "WT 18 °C Disp (Kp=37.0)"),
        ("Cav12_PKA_37C_pH730", "#64748B", COL_RED, "--", "PKA 37 °C (Kp=2.01)"),
    ]:
        jb = j2[sid]
        z = np.asarray(jb["z_centers_nm"])
        c_p = np.asarray(jb["cav"]["mean_z_profile"])
        n_p = np.asarray(jb["nav"]["mean_z_profile"])
        if sid == "Cav12_WT_pH688_disp":
            ax_a1.axvspan(-jb["lz_nm"] * 0.20, jb["lz_nm"] * 0.20, color="#EEF3FA", alpha=0.85, zorder=0)
            ax_a1.plot(z, c_p, color=col_c, lw=1.7, ls=ls, alpha=0.75, label="Cav1.2 WT (Disp)")
            ax_a1.plot(z, n_p, color=col_n, lw=2.3, ls=ls, label="Nav1.8 WT (Disp, r=+0.84)")
        else:
            ax_a1.plot(z, n_p, color=col_n, lw=2.1, ls=ls, label="Nav1.8_6pS PKA 37 °C (r=+0.46)")
            ax_a1.fill_between(z, n_p, 0, where=(np.abs(z) > jb["lz_nm"] * 0.20), color=COL_RED, alpha=0.14)
    ax_a1.annotate("3.4× Nav1.8\ndilute expulsion\n(24.5 mg/mL)", xy=(38, 26), xytext=(12, 128),
                   arrowprops=dict(arrowstyle="->", color=COL_RED, lw=1.0),
                   fontsize=6.4, fontweight="bold", color=COL_RED,
                   bbox=dict(boxstyle="round,pad=0.2", fc="#FFF5F5", ec=COL_RED, lw=0.7))
    ax_a1.set_xlim(-58, 58)
    ax_a1.set_ylim(0, 222)
    ax_a1.set_xlabel("z centered on Slab COM (nm)", fontsize=7.9, fontweight="bold")
    ax_a1.set_ylabel("Concentration (mg/mL)", fontsize=8.0, fontweight="bold")
    ax_a1.set_title("3D Cav1.2+Nav1.8: De Novo vs. PKA", fontsize=8.3, fontweight="bold", pad=5)
    ax_a1.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=6.4, handlelength=1.5)

    # A2: All 7 M8D-2b Jobs — Nav1.8 Bounded f_core40 (+/- 5-blk SEM) + r_misc_z labels
    ax_a2 = fig.add_subplot(gs_a[0, 1])
    m2_order = [
        ("Cav13_WT_pH688_slab", "Cav1.3 pH6.88 Slab", COL_CAV),
        ("Cav13_WT_pH688_disp", "Cav1.3 pH6.88 Disp", "#4C86C6"),
        ("Cav13_WT_pH730_slab", "Cav1.3 pH7.30 Slab", "#153E75"),
        ("Cav12_WT_pH688_slab", "Cav1.2 pH6.88 Slab", COL_NAV),
        ("Cav12_WT_pH688_disp", "Cav1.2 pH6.88 Disp", "#F28E2B"),
        ("Cav12_WT_pH730_slab", "Cav1.2 pH7.30 Slab", "#A84A12"),
        ("Cav12_PKA_37C_pH730", "Cav1.2+Nav PKA 37°C", COL_RED),
    ]
    y2 = np.arange(len(m2_order))[::-1]
    f40_2 = [j2[s]["nav"]["runner_f_core40"] for s, _, _ in m2_order]
    se_2 = [j2[s]["nav"]["recomp_f_core40_bsem"] for s, _, _ in m2_order]
    r_2 = [j2[s]["runner_r_misc_z"] for s, _, _ in m2_order]
    kp_2 = [j2[s]["nav"]["runner_Kp_core"] for s, _, _ in m2_order]
    c_2 = [c for _, _, c in m2_order]
    ax_a2.barh(y2, f40_2, xerr=se_2, height=0.66, color=c_2, edgecolor="#1A2433", lw=0.7, capsize=2.5, alpha=0.90)
    ax_a2.axvline(0.40, color="#555555", lw=1.0, ls="--")
    for idx, (s, _, col) in enumerate(m2_order):
        if idx < 6:
            ax_a2.text(f40_2[idx] + se_2[idx] + 0.02, y2[idx],
                       f"Kp={kp_2[idx]:.1f} | r={r_2[idx]:+.2f}",
                       va="center", fontsize=6.5, fontweight="bold", color="#111111")
        else:
            ax_a2.text(f40_2[idx] + se_2[idx] + 0.025, y2[idx],
                       f"Kp={kp_2[idx]:.1f} | r={r_2[idx]:+.2f}\nPKA p=9.5×10⁻⁴",
                       va="center", fontsize=6.2, fontweight="bold", color=COL_RED,
                       bbox=dict(boxstyle="round,pad=0.16", fc="#FFF5F5", ec=COL_RED, lw=0.7))
    ax_a2.set_yticks(y2)
    ax_a2.set_yticklabels([l for _, l, _ in m2_order], fontsize=6.7, fontweight="bold")
    ax_a2.set_xlim(0, 1.56)
    ax_a2.set_xlabel("Nav1.8 Core Fraction f_core40 (±5-Blk SEM)", fontsize=7.6, fontweight="bold")
    ax_a2.set_title("All 7 Exact-λ_D 3D Slabs (r_misc & Kp)", fontsize=8.2, fontweight="bold", pad=5)

    fig.text(0.055, 0.938, "A   Suite M8D-2b (7×50 ns, Exact λ_D=0.788/0.778 nm): 3D Cav1.3/1.2 + Nav1.8",
             fontsize=9.1, fontweight="bold", color="#0F172A")

    # =========================================================================
    # PANEL B (Top-Right): Sim_P11_v2 Block A 50-nm 2D-PM Lateral Profiles (2x2)
    # =========================================================================
    gs_b = gridspec.GridSpecFromSubplotSpec(2, 2, subplot_spec=gs[0, 1], hspace=0.52, wspace=0.22)
    x_a = np.asarray(ba["jobs"][0]["x_centers_nm"])
    panel_b_jobs = [
        ("M8D1b_01_Dilute50nm_18C_Hyperosm_pH688_WT_s1", "WT 18 °C pH 6.88 (Slab)\nKp=7.30 | f40=0.734 | r=+0.95"),
        ("M8D1b_02_Dilute50nm_18C_Hyperosm_pH688_WT_s2", "WT 18 °C pH 6.88 (Dispersed!)\nKp=441.2 | f40=0.912 | r=+0.97"),
        ("M8D1b_03_Dilute50nm_37C_PKA_Reset_pH730_s1", "PKA/PKC Reset 37 °C pH 7.30\nKp=1.02 | f40=0.410 | Dissolved"),
        ("M8D1b_05_Dilute50nm_18C_pH688_5R5Q_3AroA_s1", "5R→5Q + 3AroA Kill-Switch\nTRPM8 Kp=0.67 (Out) | Cav+Nav In"),
    ]
    for idx, (jid, ttl) in enumerate(panel_b_jobs):
        ax = fig.add_subplot(gs_b[idx // 2, idx % 2])
        jb = ja[jid]
        ax.axvspan(-10, 10, color="#EEF3FA", alpha=0.85, zorder=0)
        for sp, col, lw, lbl in [
            ("Cav13_CIDR", COL_CAV, 1.9, "Cav1.3"),
            ("TRPM8_Star4", COL_TRP, 2.1, "TRPM8"),
            ("Nav18_Loop12", COL_NAV, 1.6, "Nav1.8"),
            ("AKAP5_Bridge", COL_AKP, 1.0, "AKAP5"),
        ]:
            prof = np.asarray(jb["mean_profiles_50bins"][sp], dtype=float)
            norm_p = prof / max(np.mean(prof), 1e-9)
            ax.plot(x_a, norm_p, color=col, lw=lw, ls=("--" if sp == "AKAP5_Bridge" else "-"), label=lbl)
        ax.axhline(1.0, color="#777777", lw=0.75, ls=":")
        ax.set_xlim(-25, 25)
        ax.set_ylim(0, 4.35)
        ax.set_title(ttl, fontsize=7.3, fontweight="bold", pad=3)
        if idx >= 2:
            ax.set_xlabel("x centered on Cav1.3 COM (nm)", fontsize=7.4)
        if idx % 2 == 0:
            ax.set_ylabel("Fold (c / c̄)", fontsize=7.4)
        if idx == 0:
            ax.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=6.1, ncol=2, handlelength=1.2, columnspacing=0.5)
        if idx == 1:
            ax.text(0.03, 0.90, "De novo\nnucleation!", transform=ax.transAxes, fontsize=6.3, fontweight="bold",
                    color=COL_TRP, va="top", bbox=dict(boxstyle="round,pad=0.18", fc="white", ec=COL_TRP, alpha=0.9))
        if idx == 3:
            ax.text(0.03, 0.90, "TRPM8 out,\nCav+Nav in", transform=ax.transAxes, fontsize=6.3, fontweight="bold",
                    color=COL_RED, va="top", bbox=dict(boxstyle="round,pad=0.18", fc="white", ec=COL_RED, alpha=0.9))

    fig.text(0.558, 0.938, "B   Suite M8D-1b (6×50 ns, 50×50 nm 2D-PM, λ_D=0.720/0.778 nm): Profiles",
             fontsize=9.1, fontweight="bold", color="#0F172A")

    # =========================================================================
    # PANEL C (Mid-Left): Sim_P11_v2 Bounded f_core40 (+/- 10-Blk SEM) & Kp_geo
    # =========================================================================
    ax_c = fig.add_subplot(gs[1, 0])
    g_order = ["WT_18C_pH688", "PKA_37C_pH730", "Kill_5R5Q_3AroA"]
    g_labels = ["WT Cold+Acid\n(18 °C, pH 6.88)\n[Slab + Disp]", "PKA/PKC Reset\n(37 °C, pH 7.30)\n[n = 2 seeds]", "5R→5Q + 3AroA\n(18 °C, pH 6.88)\n[Client Kill-Switch]"]
    sp_plot = [("TRPM8_Star4", "TRPM8 (Client)", COL_TRP), ("Cav13_CIDR", "Cav1.3 (Scaffold)", COL_CAV), ("Nav18_Loop12", "Nav1.8 (Co-Scaffold)", COL_NAV)]
    xp = np.arange(len(g_order))
    w = 0.25
    for i_s, (sp, lbl, col) in enumerate(sp_plot):
        means = [np.mean(ba["groups"][g]["species"][sp]["f_core40_blocks"]) for g in g_order]
        sems = [ba["groups"][g]["species"][sp]["f_core40_blk_sem"] for g in g_order]
        kps = [ba["groups"][g]["species"][sp]["Kp_core_geomean"] for g in g_order]
        offs = xp + (i_s - 1) * w
        ax_c.bar(offs, means, width=w * 0.92, yerr=sems, capsize=3, color=col, alpha=0.88, edgecolor="#1A2433", lw=0.7, label=lbl, zorder=3)
        for j_g, g in enumerate(g_order):
            rep_f40 = [jb["species"][sp]["runner_f_core40"] for jb in ba["jobs"] if jb["group"] == g]
            ax_c.scatter([offs[j_g]] * len(rep_f40), rep_f40, s=20, marker="D", fc="white", ec="#111111", lw=0.8, zorder=5)
            kp_str = f"Kp\n{kps[j_g]:.1f}" if kps[j_g] < 100 else f"Kp\n{kps[j_g]:.0f}"
            ax_c.text(offs[j_g], max(means[j_g] + sems[j_g], max(rep_f40)) + 0.025, kp_str,
                      ha="center", va="bottom", fontsize=6.4, color=col, fontweight="bold")
    ax_c.axhline(0.40, color="#444444", lw=1.05, ls="--", zorder=2)
    ax_c.text(2.44, 0.412, "Uniform = 0.40", ha="right", va="bottom", fontsize=6.7, style="italic", color="#333333",
              bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="none", alpha=0.88), zorder=6)
    ax_c.set_ylim(0, 1.32)
    sig_bracket(ax_c, -w, 1 - w, 1.05, 0.025, "TRPM8 PKA Dissolution: p = 4.9×10⁻⁷", COL_RED, fs=7.0)
    sig_bracket(ax_c, -w, 2 - w, 1.16, 0.025, "TRPM8 Kill-Switch Ejection: p = 1.6×10⁻⁷ (Cav1.3 intact p = 0.23!)", COL_TRP, fs=7.0)
    ax_c.set_xticks(xp)
    ax_c.set_xticklabels(g_labels, fontsize=7.8, fontweight="bold")
    ax_c.set_ylabel("Core Mass Fraction f_core40 (|x| ≤ 10 nm)", fontsize=8.4, fontweight="bold")
    ax_c.set_title("C   Suite M8D-1b Core Enrichment (f_core40 ± 10-Blk SEM) & Geometric Kp", fontsize=9.3, fontweight="bold", loc="left", pad=7)
    ax_c.legend(loc="lower left", frameon=True, framealpha=0.92, fontsize=7.2, ncol=3)

    # =========================================================================
    # PANEL D (Mid-Right): Block C (M8D-3 + M8D-3b, 320 ns Explicit Water, -2e SEP/TPO)
    # =========================================================================
    ax_d = fig.add_subplot(gs[1, 1])
    c_groups = [
        ("WT_Cav13", "WT\n×Cav1.3\n(n=3)"),
        ("4E_Cav13", "4E (-1e)\n×Cav1.3\n(n=1)"),
        ("TrueSEP_Cav13", "4×SEP (-2e)\n×Cav1.3\n(n=3)"),
        ("5R5Q_Cav13", "5R→5Q\n×Cav1.3\n(Kill, n=3)"),
        ("4E_Nav18", "4E (-1e)\n×Nav1.8\n(n=1)"),
        ("TrueSEP_Nav18", "4×SEP (-2e)\n×Nav1.8\n(n=3)"),
    ]
    xc = np.arange(len(c_groups))
    wc = 0.36
    inter_m = [bc["groups"][g]["sb_total_atom"]["mean"] for g, _ in c_groups]
    inter_se = [bc["groups"][g]["sb_total_atom"]["sem"] for g, _ in c_groups]
    intra_m = [bc["groups"][g]["sb_intraA_sep_res"]["mean"] for g, _ in c_groups]
    intra_se = [bc["groups"][g]["sb_intraA_sep_res"]["sem"] for g, _ in c_groups]

    ax_d.bar(xc - wc / 2, inter_m, width=wc, yerr=inter_se, capsize=3, color=COL_CAV, alpha=0.88, edgecolor="#1A2433", lw=0.7,
             label="Intermolecular Salt Bridges (atom pairs ≤ 4.0 Å)", zorder=3)
    ax_d.bar(xc + wc / 2, intra_m, width=wc, yerr=intra_se, capsize=3, color=COL_MAG, alpha=0.88, edgecolor="#1A2433", lw=0.7,
             label="Intramolecular TRPM8 Arg ↔ SEP/TPO Cage (res pairs)", zorder=3)
    for idx_g, (g, _) in enumerate(c_groups):
        reps_i = bc["groups"][g]["sb_total_atom"]["reps"]
        reps_s = bc["groups"][g]["sb_intraA_sep_res"]["reps"]
        ax_d.scatter([xc[idx_g] - wc / 2] * len(reps_i), reps_i, s=19, fc="white", ec="#111111", lw=0.8, zorder=5)
        ax_d.scatter([xc[idx_g] + wc / 2] * len(reps_s), reps_s, s=19, fc="white", ec="#111111", lw=0.8, zorder=5)
    ax_d.axvline(3.5, color="#888888", lw=1.0, ls=":")
    ax_d.text(1.5, 10.35, "TRPM8(1–22) × Cav1.3(1668–1695)", ha="center", fontsize=7.6, fontweight="bold", color=COL_CAV)
    ax_d.text(4.5, 10.35, "TRPM8 × Nav1.8(595–630)", ha="center", fontsize=7.6, fontweight="bold", color=COL_NAV)
    ax_d.set_ylim(0, 11.05)
    sig_bracket(ax_d, 0 - wc / 2, 3 - wc / 2, 6.75, 0.25, "174.6× collapse (p = 4.8×10⁻⁴; 0.000 A+B− in 3/3)", COL_CAV, fs=6.8)
    ax_d.plot([4 - wc / 2, 4 - wc / 2, 5 - wc / 2, 5 - wc / 2], [9.05, 9.30, 9.30, 9.05], lw=0.95, color=COL_MAG)
    ax_d.text(4.30, 9.42, "8.0× collapse (-2e SEP,\np = 3.9×10⁻⁴)", ha="center", va="bottom", fontsize=6.7, fontweight="bold", color=COL_MAG)
    ax_d.annotate("Auto-inhibitory cage:\nArg13–TPO17 (81–99.5%)\nArg7–SEP9 (58–99.4%)",
                  xy=(2 + wc / 2, 3.15), xytext=(1.75, 5.05),
                  arrowprops=dict(arrowstyle="->", color=COL_MAG, lw=1.05),
                  fontsize=6.7, fontweight="bold", color="#7A1842",
                  bbox=dict(boxstyle="round,pad=0.22", fc="#FFF0F5", ec=COL_MAG, lw=0.8))
    ax_d.set_xticks(xc)
    ax_d.set_xticklabels([lbl for _, lbl in c_groups], fontsize=7.2, fontweight="bold")
    ax_d.set_ylabel("Equilibrated Salt Bridges (4–20 ns, Mean ± SEM)", fontsize=8.4, fontweight="bold")
    ax_d.set_title("D   Suite M8D-3 + M8D-3b (320 ns Explicit Water PME): True -2e phosaa14SB", fontsize=9.3, fontweight="bold", loc="left", pad=7)
    ax_d.legend(loc="upper left", bbox_to_anchor=(0.0, 0.92), frameon=True, framealpha=0.92, fontsize=6.9)

    # =========================================================================
    # PANEL E (Full-Width Bottom Strip): Finalized 4 / 4 CONFIRMED Scorecard
    # =========================================================================
    ax_e = fig.add_subplot(gs[2, :])
    ax_e.axis("off")
    ax_e.set_title("E   Finalized Popperian H1–H4 Scorecard — All 4 Hypotheses Verified at 100% Exact Physical Electrostatics (29 Jobs = 970.0 ns; Zero Pre-Fix k_dh Dependence)",
                   fontsize=9.3, fontweight="bold", loc="left", pad=5, color="#0B3350")

    cards = [
        ("H1  Scaffold Co-Miscibility",
         "CONFIRMED (3D + 2D-PM)",
         "M8D-2b (λ_D=0.788 nm): Cav1.3+Nav1.8\n"
         "r=+0.69–0.76 (Kp 9.2–110) & Cav1.2+Nav1.8\n"
         "r=+0.77–0.84 (Disp Kp=37.0, f40=0.920).\n"
         "2D-PM r_prof=+0.87–0.97 across pH 7.3–6.9."),
        ("H2  2D-PM TRPM8 Client Capture",
         "CONFIRMED (Bidirectional)",
         "Sim_P11_v2 (50×50 nm, λ_D=0.720 nm):\n"
         "Removing 49% rigid-ring jamming yields\n"
         "WT capture in Slab (Kp=7.30, f40=0.734)\n"
         "& Dispersed (Kp=441.2, f40=0.912, r=+0.97)."),
        ("H3  37 °C PKA/PKC & -2e Reset",
         "CONFIRMED (CG + PME)",
         "3D Cav1.2_pS+Nav1.8_6pS expels Nav1.8\n"
         "(Kp 10.6→2.01, p=9.5×10⁻⁴); 2D-PM melts\n"
         "(p=4.9×10⁻⁷); -2e SEP/TPO cage collapses\n"
         "Nav1.8 PME SB 8.0× (7.92→0.99, p=3.9×10⁻⁴)."),
        ("H4  MRNRR Sticker Causality",
         "CONFIRMED (CG + PME)",
         "5R→5Q+3AroA selectively ejects TRPM8\n"
         "from 2D-PM (f40 0.832→0.354, p=1.6×10⁻⁷)\n"
         "while Cav1.3+Nav1.8 stays intact (p=0.23);\n"
         "PME SB collapses 174.6× (0.000 A+B−, 3/3)."),
    ]
    cw = 0.241
    gap = 0.012
    for idx, (title, badge, body) in enumerate(cards):
        x0 = idx * (cw + gap)
        rect = plt.Rectangle((x0, 0.02), cw, 0.92, transform=ax_e.transAxes,
                             facecolor="#EDF7F0", edgecolor=COL_GRN, lw=1.45, clip_on=False)
        ax_e.add_patch(rect)
        ax_e.text(x0 + 0.008, 0.87, title, transform=ax_e.transAxes, fontsize=7.9, fontweight="bold", color="#0F172A", va="top")
        ax_e.text(x0 + 0.008, 0.67, badge, transform=ax_e.transAxes, fontsize=6.5, fontweight="bold", color="white",
                  va="top", bbox=dict(boxstyle="round,pad=0.18", fc=COL_GRN, ec="none"))
        ax_e.text(x0 + 0.008, 0.48, body, transform=ax_e.transAxes, fontsize=6.7, color="#1E293B", va="top", linespacing=1.30)

    fig.suptitle(
        "Figure 14. Completed Suite M8D Physical-Electrostatics Validation (29 Jobs, 970 ns): Exact-λ_D 3D/2D Coacervates & True -2e phosaa14SB Causality",
        fontsize=11.4, fontweight="bold", y=0.978, color="#0B3350"
    )

    save_targets = [
        OUT_M8D / "Fig14_Suite_M8D_Final_kdhExact_and_TrueSEP",
        OUT_M8D / "Fig14_Suite_M8D_Empirical_26Job_Coacervate_and_EpitopeMD",
        Z_REPO_OUT / "fig14_suite_m8d_empirical_26job_coacervate_and_epitope_md",
        DEPLOY_OUT / "fig14_suite_m8d_empirical_26job_coacervate_and_epitope_md",
        ART_DIR / "Fig14_Suite_M8D_Final_v212_kdhExact_and_TrueSEP",
    ]
    for base in save_targets:
        fig.savefig(base.with_suffix(".png"), dpi=350, bbox_inches="tight", facecolor="white")
        if base.parent in (OUT_M8D, Z_REPO_OUT):
            fig.savefig(base.with_suffix(".pdf"), bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("[OK] Rendered FINALIZED 100% k_dh-Exact Figure 14 (29 jobs = 970 ns).")


if __name__ == "__main__":
    main()
