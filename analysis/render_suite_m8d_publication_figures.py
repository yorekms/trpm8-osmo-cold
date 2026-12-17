# /// script
# dependencies = ["numpy", "matplotlib", "scipy"]
# ///
"""Render TWO publication-grade 350-DPI figures (PNG + editable vector PDF) for the
100% Completed Suite M8D (Sim_P7: 26 / 26 GPU Jobs, 1,120 ns cumulative):

  1. Manuscript Figure 14 (`Fig14_Suite_M8D_Empirical_26Job_Coacervate_and_EpitopeMD.{png,pdf}`
     mirrored to `repo_v2_7/analysis/outputs/fig14_suite_m8d_empirical_26job_coacervate_and_epitope_md.{png,pdf}`):
       - Panel a: Sub-Suite M8D-2 (6 x 50 ns) Bidirectional 3D Binary Scaffold Miscibility Slabs
                  (Z-density profiles + 5-block r_z miscibility & 8,414x PKA dissolution).
       - Panel b: Sub-Suite M8D-1 (14 x 50 ns) 2D-PM Quadruple Coacervate Crowded-Box Analysis
                  (Replicate Kp(TRPM8_Star4) vs 1.5x threshold + Lateral X Steric Rim-Wetting Proof).
       - Panel c: Sub-Suite M8D-3 (6 x 20 ns) Explicit-Water Amber14 + TIP3P-FB Epitope Encounter MD
                  (Real-time 0-20 ns salt-bridge trajectories + 6-job directional SB & H-bond bars).
       - Panel d: Residue-Level Salt-Bridge & Contact Attribution + Popperian H1-H4 Falsification Scorecard.

  2. Companion Deep-Dive Plate (`FigS_M8D_All14_2DPM_Profiles_and_All6_AllAtom_ContactMaps.{png,pdf}`):
       - Top: Equilibrated 1D lateral X profiles across all 14 M8D-1 jobs (Cav1.3 vs Nav1.8 vs TRPM8_Star4)
              + M8D_14 2-droplet coarsening Z-profile proof.
       - Bottom: Exact residue-by-residue heavy-atom contact occupancy heatmaps (<4.5 A) across all 6
                 explicit-water M8D-3 trajectories (M8D_19 through M8D_24).

Strictly CPU-only (0% GPU load on RIG3).
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from scipy.spatial.distance import cdist
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.patches import FancyBboxPatch

SIM_ROOT = Path(r"Z:\Matt\Sim_P7_TRPM8_SuiteM8D_LLPS")
RES_DIR = SIM_ROOT / "results"
OUT_DIR = Path(r"Z:\Matt\TRPM8_Osmo_Cold\06_LLPS_Scaffold_Client_Association_and_SimPlan\Suite_M8D_Completed_Results")
ART_DIR = Path(r"C:\Users\patel\.gemini\antigravity\brain\b01dc75c-51b2-4020-82a0-aab82693f3e0")
REPO_OUT = Path(r"Z:\Matt\TRPM8_Osmo_Cold\repo_v2_7\analysis\outputs")
ROOT_OUT = Path(r"Z:\Matt\TRPM8_Osmo_Cold\analysis\outputs")
OUT_DIR.mkdir(parents=True, exist_ok=True)
REPO_OUT.mkdir(parents=True, exist_ok=True)
ROOT_OUT.mkdir(parents=True, exist_ok=True)

STATS = json.loads((OUT_DIR / "Suite_M8D_Complete_Statistical_Analysis.json").read_text(encoding="utf-8"))


def rolling_mean(arr: np.ndarray, win: int = 15) -> np.ndarray:
    k = np.ones(win, dtype=float) / win
    return np.convolve(arr, k, mode="same")


def compute_m8d3_sb_timeseries(jid: str) -> tuple[np.ndarray, np.ndarray]:
    jdir = RES_DIR / jid
    meta = json.loads((jdir / "atom_indices.json").read_text(encoding="utf-8"))
    npz = np.load(jdir / "protein_frames_nm.npz")
    xyz_all = np.asarray(npz["xyz_nm"], dtype=np.float64)
    box_all = np.asarray(npz["box_vecs_nm"], dtype=np.float64)
    chA_h = np.asarray(meta["chA_heavy"], dtype=int)
    chB_h = np.asarray(meta["chB_heavy"], dtype=int)
    pos_A, neg_A = np.asarray(meta["pos_A"], dtype=int), np.asarray(meta["neg_A"], dtype=int)
    pos_B, neg_B = np.asarray(meta["pos_B"], dtype=int), np.asarray(meta["neg_B"], dtype=int)
    sbs = np.zeros(len(xyz_all), dtype=float)
    for f in range(len(xyz_all)):
        xyz, bm = xyz_all[f], box_all[f]
        b_inv = np.linalg.inv(bm)
        shift = np.round((np.mean(xyz[chB_h], axis=0) - np.mean(xyz[chA_h], axis=0)) @ b_inv) @ bm
        c = 0
        if pos_A.size > 0 and neg_B.size > 0:
            c += int(np.sum(cdist(xyz[pos_A] * 10.0, (xyz[neg_B] - shift) * 10.0) <= 4.0))
        if neg_A.size > 0 and pos_B.size > 0:
            c += int(np.sum(cdist(xyz[neg_A] * 10.0, (xyz[pos_B] - shift) * 10.0) <= 4.0))
        sbs[f] = c
    t_ns = (np.arange(len(sbs)) + 1) * 0.025
    return t_ns, sbs


def build_figure_14() -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial"],
        "font.size": 8.4,
        "axes.titlesize": 9.4,
        "axes.titleweight": "bold",
        "axes.labelsize": 8.4,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })

    fig = plt.figure(figsize=(18.2, 12.6), dpi=350, facecolor="white")
    fig.suptitle(
        "Suite M8D Completed GPU Validation (26 / 26 Jobs, 1,120 ns): Co-Miscible 3D Scaffolds, 2D-PM Rim Wetting & All-Atom Epitope Causality",
        fontsize=13.5, fontweight="bold", color="#0f172a", y=0.978,
    )
    fig.text(
        0.5, 0.950,
        "Sub-Suite M8D-2 (6×50 ns 3D Slabs) • Sub-Suite M8D-1 (14×50 ns 2D-PM Quadruple Coacervate) • Sub-Suite M8D-3 (6×20 ns Amber14 + TIP3P-FB Explicit Water, 645k Solvated Atoms) • Popperian H1–H4 Scorecard",
        ha="center", fontsize=8.8, color="#475569",
    )

    gs = gridspec.GridSpec(
        2, 2, width_ratios=[1.02, 1.08], height_ratios=[1.04, 1.02],
        left=0.052, right=0.978, top=0.912, bottom=0.055, wspace=0.34, hspace=0.30
    )

    # =========================================================================
    # PANEL A: Sub-Suite M8D-2 (3D Binary Miscibility & 8,414x PKA Dissolution)
    # =========================================================================
    gs_a = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=gs[0, 0], height_ratios=[1.08, 0.92], hspace=0.40)
    ax_a1 = fig.add_subplot(gs_a[0])
    ax_a2 = fig.add_subplot(gs_a[1])

    def load_z_eq(jid: str):
        z = np.load(RES_DIR / jid / "species_z_profiles.npz")
        lz = float(z["lz_nm"])
        ks = [k for k in z.files if k != "lz_nm"]
        c_k = next(k for k in ks if "Cav" in k)
        n_k = next(k for k in ks if "Nav" in k)
        pc = np.mean(z[c_k][50:], axis=0)
        pn = np.mean(z[n_k][50:], axis=0)
        zc = (np.arange(len(pc)) + 0.5) * (lz / len(pc)) - 0.5 * lz
        return zc, pc, pn

    z13, c13, n13 = load_z_eq("M8D_13_Cav13_Nav18_pH688_18C_slab")
    z16, c16, n16 = load_z_eq("M8D_16_Cav12_Nav18_pH688_18C_slab")
    z17, c17, n17 = load_z_eq("M8D_17_Cav12_Nav18_pH688_18C_dispersed")
    z18, c18, n18 = load_z_eq("M8D_18_Cav12_Nav18_PKA_Phospho_37C_pH730_slab")

    ax_a1.fill_between(z13, 0, c13, color="#0d9488", alpha=0.20)
    ax_a1.plot(z13, c13, "-", lw=1.9, color="#0f766e", label="M8D_13: Cav1.3 WT (18 °C, pH 6.88; 232 mg/mL)")
    ax_a1.plot(z13, n13, "-", lw=1.8, color="#d97706", label="M8D_13: Nav1.8 WT (r_z=+0.942, Kp=8,766)")
    ax_a1.plot(z17, c17, "--", lw=1.5, color="#0284c7", label="M8D_17: Cav1.2 Dispersed Init (r_z=+0.912, 4% hyst.)")
    ax_a1.plot(z18, c18, ":", lw=1.8, color="#be123c", label="M8D_18: Cav1.2_pS1928 (37 °C PKA Reset)")
    ax_a1.plot(z18, n18, "-.", lw=1.8, color="#e11d48", label="M8D_18: Nav1.8_6pS Expelled (r_z=−0.241, Kp=0.84!)")

    ax_a1.set_xlim(-40, 40)
    ax_a1.set_ylim(-5, 365)
    ax_a1.set_xlabel("Slab Coordinate z − z_COM (nm; 16 × 16 × 80 nm Box)")
    ax_a1.set_ylabel("Equil. Density\n(mg/mL)")
    ax_a1.set_title("a  Sub-Suite M8D-2 (6×50 ns): 3D Binary Scaffold Co-Miscibility & 8,414× PKA Dissolution", loc="left")
    ax_a1.legend(loc="upper right", fontsize=6.1, frameon=True, framealpha=0.94, ncol=1)
    ax_a1.grid(True, alpha=0.22, lw=0.5)

    m2_rows = STATS["m8d2"]["rows"]
    m2_lbls = [
        "M8D_13\nCav1.3+N18\npH 6.88 Slab",
        "M8D_14\nCav1.3+N18\npH 6.88 Disp",
        "M8D_15\nCav1.3+N18\npH 7.30 Rest",
        "M8D_16\nCav1.2+N18\npH 6.88 Slab",
        "M8D_17\nCav1.2+N18\npH 6.88 Disp",
        "M8D_18\nCav1.2pS+N18\n37 °C PKA",
    ]
    r_vals = [r["r_z_block_mean"] for r in m2_rows]
    r_sems = [r["r_z_block_SEM"] for r in m2_rows]
    cols_m2 = ["#0f766e", "#14b8a6", "#0d9488", "#0284c7", "#38bdf8", "#dc2626"]
    x2 = np.arange(len(m2_lbls))
    ax_a2.bar(x2, r_vals, yerr=r_sems, capsize=3, color=cols_m2, edgecolor="#0f172a", lw=0.6, width=0.58, zorder=3)
    ax_a2.axhline(0.0, color="#334155", lw=0.9, zorder=2)
    for xi, rv, sv in zip(x2, r_vals, r_sems):
        yt = rv + sv + 0.04 if rv >= 0 else rv - sv - 0.05
        va = "bottom" if rv >= 0 else "top"
        ax_a2.text(xi, yt, f"{rv:+.2f}", ha="center", va=va, fontsize=7.0, fontweight="bold", color="#0f172a" if rv >= 0 else "#b91c1c")

    # Significance brackets
    ax_a2.plot([0, 0, 2, 2], [1.05, 1.11, 1.11, 1.05], color="#0f766e", lw=1.0)
    ax_a2.text(1.0, 1.13, "pH 7.30→6.88: p = 0.0011", ha="center", va="bottom", fontsize=6.5, fontweight="bold", color="#0f766e")
    ax_a2.plot([3, 3, 5, 5], [1.02, 1.08, 1.08, 0.06], color="#b91c1c", lw=1.0)
    ax_a2.text(4.0, 1.10, "PKA: −8,414× Kp (p = 1.0×10⁻⁶)", ha="center", va="bottom", fontsize=6.5, fontweight="bold", color="#b91c1c")

    ax_a2.set_xticks(x2)
    ax_a2.set_xticklabels(m2_lbls, fontsize=6.8)
    ax_a2.set_ylim(-0.48, 1.32)
    ax_a2.set_ylabel("5-Block Miscibility\nPearson $r_z$")
    ax_a2.grid(True, axis="y", alpha=0.22, lw=0.5)

    # =========================================================================
    # PANEL B: Sub-Suite M8D-1 (14 x 50 ns 2D-PM Quadruple Coacervate)
    # =========================================================================
    gs_b = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=gs[0, 1], height_ratios=[0.98, 1.02], hspace=0.42)
    ax_b1 = fig.add_subplot(gs_b[0])
    ax_b2 = fig.add_subplot(gs_b[1])

    m1_rows = STATS["m8d1"]["rows"]
    arm_order = [
        ("1_Isotonic_18C_pH730_WT", "18 °C Iso\npH 7.30 WT\n(n=3)", "#0284c7"),
        ("2_Hyperosm_18C_pH730_WT", "18 °C Osm\npH 7.30 WT\n(n=1)", "#0f766e"),
        ("3_Hyperosm_18C_pH688_WT", "18 °C Osm\npH 6.88 WT\n(n=3)", "#0d9488"),
        ("4_Hyperosm_18C_pH650_Ext", "18 °C Osm\npH 6.50 Ext\n(n=1)", "#7c3aed"),
        ("5_Phospho_37C_pH730_Reset", "37 °C +PKA\npH 7.30\n(n=3)", "#dc2626"),
        ("6_Hyperosm_18C_pH688_5R5Q3AroA", "18 °C Osm\n5R5Q+3AroA\n(n=3)", "#d97706"),
    ]
    xb = np.arange(len(arm_order))
    for i, (akey, albl, acol) in enumerate(arm_order):
        vals = [r["Kp_TRPM8"] for r in m1_rows if r["arm"] == akey]
        m = float(np.mean(vals))
        sem = float(np.std(vals, ddof=1) / np.sqrt(len(vals))) if len(vals) > 1 else 0.0
        ax_b1.bar(i, m, yerr=sem if sem > 0 else None, capsize=3, color=acol, alpha=0.68, edgecolor="#0f172a", lw=0.65, width=0.56, zorder=3)
        offs = np.linspace(-0.14, 0.14, len(vals)) if len(vals) > 1 else [0.0]
        for xo, vv in zip(offs, vals):
            ax_b1.scatter(i + xo, vv, s=30, color="white", edgecolor="#0f172a", lw=0.9, zorder=5)
        ax_b1.text(i, max(vals) + 0.08, f"{m:.2f}×", ha="center", va="bottom", fontsize=6.9, fontweight="bold", color="#0f172a")

    ax_b1.axhline(1.5, color="#dc2626", ls="--", lw=1.1, zorder=2)
    ax_b1.text(5.42, 1.54, "Preregistered H2 Threshold (1.5×) — Not Met in Crowded 25×25 nm Box", ha="right", va="bottom", fontsize=6.3, fontweight="bold", color="#b91c1c")
    ax_b1.axhline(1.0, color="#64748b", ls=":", lw=0.85, zorder=2)
    ax_b1.set_xticks(xb)
    ax_b1.set_xticklabels([x[1] for x in arm_order], fontsize=6.7)
    ax_b1.set_ylim(0, 1.92)
    ax_b1.set_ylabel("2D-PM Client\n$K_p(\\mathrm{TRPM8}_{\\mathrm{Star4}})$")
    ax_b1.set_title("b  Sub-Suite M8D-1 (14×50 ns): Crowded 25×25 nm 2D-PM Box & Rigid-Ring Rim Wetting", loc="left")
    ax_b1.grid(True, axis="y", alpha=0.22, lw=0.5)

    # Panel b2: Overlaid lateral X profiles showing Core Penetration (M8D_01) vs Rim Wetting (M8D_06c & M8D_11)!
    def load_x_norm(jid: str):
        z = np.load(RES_DIR / jid / "lateral_x_profiles.npz")
        lx = float(z["lx_nm"])
        pc = np.mean(z["Cav13_CIDR"][50:], axis=0)
        pm = np.mean(z["TRPM8_Star4"][50:], axis=0)
        xc = (np.arange(len(pc)) + 0.5) * (lx / len(pc)) - 0.5 * lx
        return xc, pc / np.mean(pc), pm / np.mean(pm)

    x01, c01, m01 = load_x_norm("M8D_01_Quad_18C_Isotonic_pH730_slab_s1")
    x6c, c6c, m6c = load_x_norm("M8D_06c_Sensitivity_IschemicExtreme_pH650_slab_s1")
    x11, c11, m11 = load_x_norm("M8D_11_Quad_18C_Hyperosm_pH688_TRPM8_5R5Q_3AroA_slab_s2")

    ax_b2.axvspan(-3.75, 3.75, color="#e2e8f0", alpha=0.45, zorder=0)
    ax_b2.plot(x01, c01, "--", lw=1.4, color="#0f766e", alpha=0.85, label="Cav1.3 Core (M8D_01, Kp=2.72×)")
    ax_b2.plot(x01, m01, "-", lw=2.1, color="#0284c7", label="TRPM8 WT Rest pH 7.30 (r=+0.92, rim/core=0.75)")
    ax_b2.plot(x6c, m6c, "-", lw=1.9, color="#7c3aed", label="TRPM8 WT Compact pH 6.50 (r=−0.93, rim/core=1.71)")
    ax_b2.plot(x11, m11, "-.", lw=1.9, color="#d97706", label="TRPM8 5R5Q+3AroA (M8D_11: r=−0.89, rim/core=2.33)")
    ax_b2.axhline(1.0, color="#64748b", ls=":", lw=0.8)
    ax_b2.text(0.0, 2.74, "Dense Cav1.3 Core", ha="center", va="top", fontsize=6.5, fontweight="bold", color="#334155")
    ax_b2.set_xlim(-12.5, 12.5)
    ax_b2.set_ylim(0.15, 2.86)
    ax_b2.set_xlabel("Lateral Position x − x_COM (nm; 8 Rigid 7.0 nm TRPM8 Rings = 49% Area)")
    ax_b2.set_ylabel("Normalized 2D\nDensity $\\rho(x)/\\bar{\\rho}$")
    ax_b2.legend(loc="upper right", fontsize=6.05, frameon=True, framealpha=0.94)
    ax_b2.grid(True, alpha=0.22, lw=0.5)

    # =========================================================================
    # PANEL C: Sub-Suite M8D-3 (6 x 20 ns Explicit-Water Epitope Encounter MD)
    # =========================================================================
    gs_c = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=gs[1, 0], height_ratios=[1.02, 0.98], hspace=0.44)
    ax_c1 = fig.add_subplot(gs_c[0])
    ax_c2 = fig.add_subplot(gs_c[1])

    t19, sb19 = compute_m8d3_sb_timeseries("M8D_19_AllAtom_TRPM8_1_22_x_Cav13_1668_1695_WT_18C_pH688")
    t20, sb20 = compute_m8d3_sb_timeseries("M8D_20_AllAtom_TRPM8_1_22_x_Cav13_1668_1695_4pST_37C_pH730")
    t24, sb24 = compute_m8d3_sb_timeseries("M8D_24_AllAtom_TRPM8_1_22_5R5Q_x_Cav13_1668_1695_KillCtrl")

    ax_c1.axvspan(0, 4.0, color="#f1f5f9", alpha=0.85, zorder=0)
    ax_c1.axvline(4.0, color="#94a3b8", ls="--", lw=0.9)
    ax_c1.plot(t19, sb19, color="#0f766e", alpha=0.20, lw=0.8)
    ax_c1.plot(t19, rolling_mean(sb19, 17), "-", lw=2.1, color="#0f766e", label="M8D_19 WT (2.73 ± 0.46; R7–D1677 82.5%)")
    ax_c1.plot(t20, sb20, color="#dc2626", alpha=0.20, lw=0.8)
    ax_c1.plot(t20, rolling_mean(sb20, 17), "-", lw=1.9, color="#dc2626", label="M8D_20 4×E (0.40 ± 0.19; −6.92×, p=0.0046)")
    ax_c1.plot(t24, sb24, color="#d97706", alpha=0.25, lw=0.8)
    ax_c1.plot(t24, rolling_mean(sb24, 17), "--", lw=2.0, color="#d97706", label="M8D_24 5R→5Q (0.03 ± 0.02; −83.3×, p=0.0042)")
    ax_c1.text(2.0, 5.8, "Equil.\n(0–4 ns)", ha="center", va="top", fontsize=6.3, color="#64748b", style="italic")
    ax_c1.set_xlim(0, 20.0)
    ax_c1.set_ylim(-0.2, 6.4)
    ax_c1.set_xlabel("Explicit-Water Production Time (ns; Amber14 ff14SB + TIP3P-FB + 150 mM KCl)")
    ax_c1.set_ylabel("Salt Bridges\n(≤ 4.0 Å)")
    ax_c1.set_title("c  Sub-Suite M8D-3 (6×20 ns Explicit Water): 83.3× 5R→5Q & 6.9× 4×E Salt-Bridge Collapse", loc="left")
    ax_c1.legend(loc="upper right", fontsize=6.15, frameon=True, framealpha=0.94)
    ax_c1.grid(True, alpha=0.22, lw=0.5)

    m3_rows = STATS["m8d3"]["rows"]
    m3_lbls = [
        "M8D_19\nM8×Cav1.3\nWT pH 6.88",
        "M8D_20\nM8×Cav1.3\n4×E 37 °C",
        "M8D_24\nM8×Cav1.3\n5R→5Q Kill",
        "M8D_21\nM8×Nav1.8\nWT pH 6.88",
        "M8D_22\nM8(4E)×N18\nS612/615E",
        "M8D_23\nM8(22-41)×\nN18 RRHRI",
    ]
    order_idx = [0, 1, 5, 2, 3, 4]
    ordered_m3 = [m3_rows[k] for k in order_idx]
    x3 = np.arange(len(ordered_m3))
    sb_ab = [r["salt_bridges_Apos_Bneg"] for r in ordered_m3]
    sb_ba = [r["salt_bridges_Aneg_Bpos"] for r in ordered_m3]
    sb_sem = [r["salt_bridges_total_SEM"] for r in ordered_m3]
    hb_m = [r["polar_hbonds_mean"] for r in ordered_m3]
    hb_sem = [r["polar_hbonds_SEM"] for r in ordered_m3]

    w3 = 0.36
    ax_c2.bar(x3 - w3 / 2, sb_ab, width=w3, color="#0f766e", edgecolor="#0f172a", lw=0.6, label="Salt Bridges: TRPM8(+) ↔ Target(−)")
    ax_c2.bar(x3 - w3 / 2, sb_ba, bottom=sb_ab, yerr=sb_sem, capsize=2.5, width=w3, color="#06b6d4", edgecolor="#0f172a", lw=0.6, label="Salt Bridges: TRPM8(−) ↔ Target(+)")
    ax_c2.bar(x3 + w3 / 2, hb_m, yerr=hb_sem, capsize=2.5, width=w3, color="#cbd5e1", edgecolor="#475569", lw=0.6, label="Total Polar H-Bonds (N/O ≤ 3.5 Å)")
    for xi, r in zip(x3, ordered_m3):
        sv = r["salt_bridges_total_mean"]
        ax_c2.text(xi - w3 / 2, sv + r["salt_bridges_total_SEM"] + 0.35, f"{sv:.2f}", ha="center", va="bottom", fontsize=6.6, fontweight="bold", color="#0f766e")

    ax_c2.annotate("Nav1.8 S612E/S615E\nprimes intact Arg11/13!", xy=(4 - w3 / 2, 8.9), xytext=(3.10, 11.6),
                   fontsize=6.15, fontweight="bold", color="#7c3aed", ha="center",
                   bbox=dict(boxstyle="round,pad=0.18", fc="#f5f3ff", ec="#7c3aed", lw=0.7),
                   arrowprops=dict(arrowstyle="->", lw=1.0, color="#7c3aed"))
    ax_c2.set_xticks(x3)
    ax_c2.set_xticklabels(m3_lbls, fontsize=6.7)
    ax_c2.set_ylim(0, 17.5)
    ax_c2.set_ylabel("Mean Equil. Count\n(4–20 ns, 5-Block SEM)")
    ax_c2.legend(loc="upper left", fontsize=6.2, frameon=True, framealpha=0.93, ncol=2)
    ax_c2.grid(True, axis="y", alpha=0.22, lw=0.5)

    # =========================================================================
    # PANEL D: Top Residue-Pair Attribution + Popperian H1-H4 Verdict Scorecard
    # =========================================================================
    gs_d = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=gs[1, 1], height_ratios=[0.90, 1.10], hspace=0.32)
    ax_d1 = fig.add_subplot(gs_d[0])
    ax_d2 = fig.add_subplot(gs_d[1])

    # D1: Top explicit-water salt-bridge residue pairs (% equilibrated frames <= 4.0 A)
    pair_bars = [
        ("M8D_22: R13 ↔ N18 pS615E", 93.8, "#7c3aed"),
        ("M8D_19 WT: R7 ↔ C13 D1677", 82.5, "#0f766e"),
        ("M8D_22: R7 ↔ N18 E599", 68.3, "#9333ea"),
        ("M8D_22: R11 ↔ N18 pS612E", 65.6, "#a855f7"),
        ("M8D_20 4×E: E17 ↔ C13 H1689", 12.7, "#dc2626"),
        ("M8D_23 WT: D33 ↔ N18 R465", 6.9, "#d97706"),
        ("M8D_20 4×E: R4 ↔ C13 E1675", 4.2, "#ef4444"),
        ("M8D_24 5R5Q: R ↔ C13 EEEDD", 0.0, "#64748b"),
    ]
    yb = np.arange(len(pair_bars))[::-1]
    ax_d1.barh(yb, [p[1] for p in pair_bars], color=[p[2] for p in pair_bars], edgecolor="#0f172a", lw=0.55, height=0.68)
    for yv, (plbl, occ, pcol) in zip(yb, pair_bars):
        ax_d1.text(occ + 1.5, yv, f"{occ:.1f}%", va="center", ha="left", fontsize=6.7, fontweight="bold", color="#0f172a")
    ax_d1.set_yticks(yb)
    ax_d1.set_yticklabels([p[0] for p in pair_bars], fontsize=6.9, fontweight="bold")
    ax_d1.set_xlim(0, 109)
    ax_d1.set_xlabel("Equilibrated Salt-Bridge Occupancy (% Frames ≤ 4.0 Å, 4–20 ns)")
    ax_d1.set_title("d  All-Atom Residue-Pair Salt-Bridge Attribution & Popperian H1–H4 Scorecard", loc="left")
    ax_d1.grid(True, axis="x", alpha=0.22, lw=0.5)

    # D2: Crisp Color-Coded Popperian H1-H4 Verdict Cards
    ax_d2.set_xlim(0, 100)
    ax_d2.set_ylim(0, 100)
    ax_d2.axis("off")

    cards = [
        (76, 21.5, "#ecfdf5", "#059669", "H1  CONFIRMED",
         "3D Binary Scaffold Co-Miscibility (M8D-2): Cav1.3+Nav1.8 r_z=+0.942 (pH 6.88) & +0.776 (pH 7.30, p=0.0011);\nCav1.2+Nav1.8 slab vs dispersed r_z=+0.849/+0.912 (4.1–7.2% hysteresis < 10%, p=0.197)."),
        (51, 21.5, "#fffbeb", "#d97706", "H2  REFINED",
         "2D-PM Crowded-Box Threshold Not Met (M8D-1): 8 rigid 7 nm TRPM8 rings occupy 49% of 25×25 nm box (no dilute phase);\nWT Rest pH 7.30 enriches 1.25× (1.64× on Cav1.3), shifting to interfacial rim wetting (rim/core 1.71×) on compaction."),
        (26, 21.5, "#eff6ff", "#2563eb", "H3  SPLIT / CONF.",
         "PKA/PKC Ejection & Dissolution: Not met in crowded M8D-1 (p=0.38), but DECISIVELY CONFIRMED in 3D M8D-2\n(M8D_18: 8,414× Kp drop, p=1.0×10⁻⁶; r_z→−0.241) & M8D-3 Cav1.3 (−6.92× SBs, p=0.0046); M8D_22 reveals Nav1.8 priming."),
        (1,  21.5, "#ecfdf5", "#059669", "H4  CONFIRMED",
         "5R→5Q Sticker Causality (M8D-3 & M8D-1): 5R→5Q abolishes TRPM8 Arg–Cav1.3 EEEDD salt bridges 83.3-fold\n(2.73→0.033, p=0.0042; A+B− = 0.000) & cuts M8D-1 2D-PM Kp −43.6% vs WT Rest blocks (p=0.00026; M8D_11 Kp=0.32)."),
    ]
    for y0, h, fc, ec, badge, body in cards:
        ax_d2.add_patch(FancyBboxPatch((0.5, y0), 99.0, h, boxstyle="round,pad=0.6,rounding_size=2.0", fc=fc, ec=ec, lw=1.15))
        ax_d2.add_patch(FancyBboxPatch((1.8, y0 + 4.2), 18.2, h - 8.4, boxstyle="round,pad=0.4,rounding_size=1.4", fc=ec, ec="none"))
        ax_d2.text(10.9, y0 + h / 2, badge, ha="center", va="center", fontsize=6.7, fontweight="bold", color="white")
        ax_d2.text(21.8, y0 + h / 2, body, ha="left", va="center", fontsize=6.55, color="#0f172a", linespacing=1.35)

    for dst in [
        OUT_DIR / "Fig14_Suite_M8D_Empirical_26Job_Coacervate_and_EpitopeMD.png",
        ART_DIR / "Fig14_Suite_M8D_Empirical_26Job_Coacervate_and_EpitopeMD.png",
        REPO_OUT / "fig14_suite_m8d_empirical_26job_coacervate_and_epitope_md.png",
        ROOT_OUT / "fig14_suite_m8d_empirical_26job_coacervate_and_epitope_md.png",
    ]:
        fig.savefig(dst, dpi=350, bbox_inches="tight", facecolor="white")
    for dst_pdf in [
        OUT_DIR / "Fig14_Suite_M8D_Empirical_26Job_Coacervate_and_EpitopeMD.pdf",
        REPO_OUT / "fig14_suite_m8d_empirical_26job_coacervate_and_epitope_md.pdf",
        ROOT_OUT / "fig14_suite_m8d_empirical_26job_coacervate_and_epitope_md.pdf",
    ]:
        fig.savefig(dst_pdf, dpi=350, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("SUCCESS: Rendered 350-DPI Manuscript Figure 14 (Suite M8D Completed 26-Job Validation)!")


def build_supplemental_plate() -> None:
    """Supplemental 350-DPI Atlas: M8D_14 2-Droplet Coarsening Proof + All 6 M8D-3
    All-Atom Residue-by-Residue Contact Occupancy Heatmaps (<4.5 A, 4-20 ns).
    """
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial"],
        "font.size": 8.0,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })

    fig = plt.figure(figsize=(18.0, 11.4), dpi=350, facecolor="white")
    fig.suptitle(
        "Suite M8D Supplemental Atlas: M8D_14 Two-Droplet Ostwald Coarsening & All 6 Explicit-Water Residue-Pair Contact Maps (< 4.5 Å)",
        fontsize=13.2, fontweight="bold", color="#0f172a", y=0.975,
    )
    gs = gridspec.GridSpec(3, 3, height_ratios=[0.78, 1.0, 1.0], left=0.05, right=0.955, top=0.92, bottom=0.06, wspace=0.28, hspace=0.42)

    # Top row spans 3 columns: M8D_14 vs M8D_13 vs M8D_15 Z-profiles + M8D-1 all-14 rim/core vs Kp_Cav13 scatter!
    ax_t1 = fig.add_subplot(gs[0, 0:2])
    for jid, lbl, col, ls in [
        ("M8D_13_Cav13_Nav18_pH688_18C_slab", "M8D_13: Cav1.3+Nav1.8 pH 6.88 Slab (1 droplet, 440 mg/mL)", "#0f766e", "-"),
        ("M8D_14_Cav13_Nav18_pH688_18C_dispersed", "M8D_14: Cav1.3+Nav1.8 pH 6.88 Dispersed (2 co-miscible droplets: z=13.5 & 40.5 nm, r=+0.859)", "#0284c7", "--"),
        ("M8D_15_Cav13_Nav18_pH730_18C_RestPhysiolCtrl_slab", "M8D_15: Cav1.3+Nav1.8 pH 7.30 Rest Slab (390 mg/mL, r=+0.776)", "#d97706", "-."),
    ]:
        z = np.load(RES_DIR / jid / "species_z_profiles.npz")
        lz = float(z["lz_nm"])
        tot = np.mean(z["Cav13_CIDR"][50:], axis=0) + np.mean(z["Nav18_Loop12"][50:], axis=0)
        zc = (np.arange(len(tot)) + 0.5) * (lz / len(tot))
        ax_t1.plot(zc, tot, ls=ls, lw=1.9, color=col, label=lbl)
    ax_t1.axvspan(0, 14.4, color="#fee2e2", alpha=0.35, label="Fixed dil_idx window (catches M8D_14 2nd droplet at z=13.5 nm!)")
    ax_t1.axvspan(65.6, 80.0, color="#fee2e2", alpha=0.35)
    ax_t1.set_xlim(0, 80)
    ax_t1.set_ylim(-10, 560)
    ax_t1.set_xlabel("Box Coordinate z (nm)")
    ax_t1.set_ylabel("Total Density (mg/mL)")
    ax_t1.set_title("A  M8D-2 Bidirectional Equilibrium Proof: Why M8D_14 Dispersed Init Shows Two Co-Miscible Droplets at 50 ns", loc="left", fontsize=9.0, fontweight="bold")
    ax_t1.legend(loc="upper right", fontsize=6.6, frameon=True, framealpha=0.92)
    ax_t1.grid(True, alpha=0.22, lw=0.5)

    ax_t2 = fig.add_subplot(gs[0, 2])
    m1_rows = STATS["m8d1"]["rows"]
    arm_cols = {
        "1_Isotonic_18C_pH730_WT": ("#0284c7", "o", "18 °C Iso pH 7.30"),
        "2_Hyperosm_18C_pH730_WT": ("#0f766e", "s", "18 °C Osm pH 7.30"),
        "3_Hyperosm_18C_pH688_WT": ("#14b8a6", "D", "18 °C Osm pH 6.88"),
        "4_Hyperosm_18C_pH650_Ext": ("#7c3aed", "^", "18 °C Osm pH 6.50"),
        "5_Phospho_37C_pH730_Reset": ("#dc2626", "v", "37 °C +PKA"),
        "6_Hyperosm_18C_pH688_5R5Q3AroA": ("#d97706", "X", "5R5Q+3AroA Kill"),
    }
    seen = set()
    for r in m1_rows:
        c, mk, lb = arm_cols[r["arm"]]
        ax_t2.scatter(r["TRPM8_Rim_Over_Core_Ratio"], r["Kp_TRPM8"], s=58, color=c, marker=mk, edgecolor="#0f172a", lw=0.7,
                      label=lb if r["arm"] not in seen else None)
        seen.add(r["arm"])
    ax_t2.axvline(1.0, color="#64748b", ls=":", lw=0.9)
    ax_t2.axhline(1.0, color="#64748b", ls=":", lw=0.9)
    ax_t2.set_xlabel("TRPM8 Rim / Core Density Ratio")
    ax_t2.set_ylabel("Kp(TRPM8_Star4)")
    ax_t2.set_title("B  M8D-1 Steric Rim-Wetting Anticorrelation (14 Jobs)", loc="left", fontsize=9.0, fontweight="bold")
    ax_t2.legend(loc="upper right", fontsize=6.2, frameon=True, ncol=2)
    ax_t2.grid(True, alpha=0.22, lw=0.5)

    # Bottom 2 rows (6 panels): Exact residue-by-residue heavy-atom contact occupancy heatmaps (<4.5 A)
    m3_specs = [
        ("M8D_19_AllAtom_TRPM8_1_22_x_Cav13_1668_1695_WT_18C_pH688", "C1  M8D_19: TRPM8(1–22) × Cav1.3 WT (2.73 SBs)"),
        ("M8D_20_AllAtom_TRPM8_1_22_x_Cav13_1668_1695_4pST_37C_pH730", "C2  M8D_20: TRPM8(4×E) × Cav1.3 (0.40 SBs, −6.9×)"),
        ("M8D_24_AllAtom_TRPM8_1_22_5R5Q_x_Cav13_1668_1695_KillCtrl", "C3  M8D_24: TRPM8(5R→5Q) × Cav1.3 (0.03 SBs, −83×)"),
        ("M8D_21_AllAtom_TRPM8_1_22_x_Nav18_595_630_WT_18C_pH688", "C4  M8D_21: TRPM8(1–22) × Nav1.8 WT (Hydrophobic)"),
        ("M8D_22_AllAtom_TRPM8_1_22_x_Nav18_595_630_Phospho_37C_pH730", "C5  M8D_22: TRPM8(4×E) × Nav1.8 S612/615E (7.92 SBs)"),
        ("M8D_23_AllAtom_TRPM8_22_41_x_Nav18_452_475_WT_18C_pH688", "C6  M8D_23: TRPM8(22–41) × Nav1.8 RRHRI (209 HCs)"),
    ]
    aa1 = {"ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q","GLU":"E","GLY":"G","HIS":"H","HIE":"H","HID":"H","HIP":"H",
           "ILE":"I","LEU":"L","LYS":"K","MET":"M","PHE":"F","PRO":"P","SER":"S","THR":"T","TRP":"W","TYR":"Y","VAL":"V"}

    last_im = None
    for idx_m, (jid, ttl) in enumerate(m3_specs):
        ax = fig.add_subplot(gs[1 + idx_m // 3, idx_m % 3])
        jdir = RES_DIR / jid
        meta = json.loads((jdir / "atom_indices.json").read_text(encoding="utf-8"))
        npz = np.load(jdir / "protein_frames_nm.npz")
        xyz_all = np.asarray(npz["xyz_nm"], dtype=np.float64)
        box_all = np.asarray(npz["box_vecs_nm"], dtype=np.float64)
        chA_h = np.asarray(meta["chA_heavy"], dtype=int)
        chB_h = np.asarray(meta["chB_heavy"], dtype=int)

        resA, resB = {}, {}
        ai = 0
        for ln in (jdir / "protein_init.pdb").read_text(encoding="utf-8").splitlines():
            if ln.startswith(("ATOM  ", "HETATM")):
                an = ln[12:16].strip()
                rn = ln[17:20].strip().upper()
                ch = ln[21:22].strip() or "A"
                rs = int(ln[22:26].strip())
                el = ln[76:78].strip().upper() if len(ln) >= 78 else an[0]
                if el != "H" and not an.startswith("H"):
                    if ch == "A":
                        resA.setdefault((rs, rn), []).append(ai)
                    elif ch == "B":
                        resB.setdefault((rs, rn), []).append(ai)
                ai += 1
        kA, kB = sorted(resA.keys()), sorted(resB.keys())
        a_loc = {int(g): li for li, g in enumerate(chA_h)}
        b_loc = {int(g): li for li, g in enumerate(chB_h)}
        occ = np.zeros((len(kA), len(kB)), dtype=float)
        eq0 = len(xyz_all) // 5
        frames = range(eq0, len(xyz_all), 4)
        for f in frames:
            xyz, bm = xyz_all[f], box_all[f]
            shift = np.round((np.mean(xyz[chB_h], axis=0) - np.mean(xyz[chA_h], axis=0)) @ np.linalg.inv(bm)) @ bm
            dm = cdist(xyz[chA_h] * 10.0, (xyz[chB_h] - shift) * 10.0)
            for ia, ka in enumerate(kA):
                sub = dm[[a_loc[x] for x in resA[ka]], :]
                if np.min(sub) > 4.5:
                    continue
                for ib, kb in enumerate(kB):
                    if np.min(sub[:, [b_loc[x] for x in resB[kb]]]) <= 4.5:
                        occ[ia, ib] += 1.0
        occ = 100.0 * occ / max(1, len(frames))
        last_im = ax.imshow(occ, cmap="magma_r", vmin=0, vmax=100, aspect="auto", origin="upper")
        step_x = max(1, len(kB) // 10)
        step_y = max(1, len(kA) // 8)
        ax.set_xticks(np.arange(0, len(kB), step_x))
        ax.set_xticklabels([f"{aa1.get(kB[i][1],'X')}{kB[i][0]}" for i in range(0, len(kB), step_x)], rotation=65, fontsize=6.2)
        ax.set_yticks(np.arange(0, len(kA), step_y))
        ax.set_yticklabels([f"{aa1.get(kA[i][1],'X')}{kA[i][0]}" for i in range(0, len(kA), step_y)], fontsize=6.4)
        ax.set_title(ttl, loc="left", fontsize=8.1, fontweight="bold", pad=5)
        ax.set_ylabel("TRPM8 Chain A", fontsize=7.2)
        ax.set_xlabel("Partner Chain B", fontsize=7.2)

    cax = fig.add_axes([0.963, 0.08, 0.012, 0.56])
    cb = fig.colorbar(last_im, cax=cax)
    cb.set_label("Heavy-Atom Contact Occupancy (% Equil. Frames ≤ 4.5 Å)", fontsize=8.0, fontweight="bold")

    for dst in [
        OUT_DIR / "FigS_M8D_All14_2DPM_Profiles_and_All6_AllAtom_ContactMaps.png",
        ART_DIR / "FigS_M8D_All14_2DPM_Profiles_and_All6_AllAtom_ContactMaps.png",
        REPO_OUT / "figs_m8d_2dpm_and_allatom_contact_atlas.png",
        ROOT_OUT / "figs_m8d_2dpm_and_allatom_contact_atlas.png",
    ]:
        fig.savefig(dst, dpi=350, bbox_inches="tight", facecolor="white")
    for dst_pdf in [
        OUT_DIR / "FigS_M8D_All14_2DPM_Profiles_and_All6_AllAtom_ContactMaps.pdf",
        REPO_OUT / "figs_m8d_2dpm_and_allatom_contact_atlas.pdf",
        ROOT_OUT / "figs_m8d_2dpm_and_allatom_contact_atlas.pdf",
    ]:
        fig.savefig(dst_pdf, dpi=350, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("SUCCESS: Rendered 350-DPI Supplemental Suite M8D Contact & Coarsening Atlas!")


def main() -> None:
    build_figure_14()
    build_supplemental_plate()


if __name__ == "__main__":
    main()
