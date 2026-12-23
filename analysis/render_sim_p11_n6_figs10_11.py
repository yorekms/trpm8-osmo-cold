#!/usr/bin/env python3
"""
Render 350-DPI Publication Figures 10 & 11 (PNG + Vector PDF) for Pooled Wave 2C
n = 6 / 69-Trajectory (689.5 ns, 7.09M Solvated Atoms) TRPM8 + TMBIM5 Explicit-Water Atlas.
100% CPU-only Matplotlib rendering from local caches `sim_p11_pooled_n6_results.json` & `.npz`.
"""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

SCRATCH = Path(r"C:\Users\patel\.gemini\antigravity\brain\b01dc75c-51b2-4020-82a0-aab82693f3e0\scratch")
ARTIFACT_DIR = Path(r"C:\Users\patel\.gemini\antigravity\brain\b01dc75c-51b2-4020-82a0-aab82693f3e0")
Z_FIGS = Path(r"Z:\Matt\TRPM8_Osmo_Cold\03_Publication_Figures_350DPI")
Z_REPO_OUT = Path(r"Z:\Matt\TRPM8_Osmo_Cold\repo_v2_7\analysis\outputs")
DEPLOY_OUT = SCRATCH / "trpm8_pages_deploy" / "analysis" / "outputs"

DATA = json.loads((SCRATCH / "sim_p11_pooled_n6_results.json").read_text(encoding="utf-8"))
TS = np.load(SCRATCH / "sim_p11_pooled_n6_timeseries.npz")
CONDS = DATA["conditions"]

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.0,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.2,
    "axes.labelweight": "bold",
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 1.0,
    "xtick.labelsize": 8.2,
    "ytick.labelsize": 8.3,
    "legend.fontsize": 7.7,
    "savefig.dpi": 350,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

C_BLUE = "#1B75BC"
C_TEAL = "#1B9E77"
C_AMBER = "#E69F00"
C_VERM = "#D55E00"
C_PURPLE = "#7B3294"
C_SKY = "#0284C7"
C_GREEN = "#0F766E"


def smooth_ma(arr: np.ndarray, w: int = 13) -> np.ndarray:
    k = np.ones(w, dtype=float) / w
    pad = w // 2
    p = np.pad(arr, (pad, pad), mode="edge")
    return np.convolve(p, k, mode="valid")


def mean_sem_ribbon_n(base_id: str, key: str, n_reps: int):
    arrs = []
    for r in range(1, n_reps + 1):
        # Wave1/P8 keys use `{base_id}__rep{r}__{key}`, Block B rep4-6 use `{base_id}_rep{r}__{key}`
        k1 = f"{base_id}__rep{r}__{key}"
        k2 = f"{base_id}_rep{r}__{key}"
        if k1 in TS:
            arrs.append(TS[k1].astype(float))
        elif k2 in TS:
            arrs.append(TS[k2].astype(float))
        else:
            raise KeyError(f"Missing timeseries key for {base_id} rep{r} {key}")
    n_min = min(len(a) for a in arrs)
    t_ns = np.arange(n_min) * 0.02
    mat = np.vstack([smooth_ma(a[:n_min], 15) for a in arrs])
    m = np.mean(mat, axis=0)
    s = np.std(mat, axis=0, ddof=1) / np.sqrt(len(arrs))
    return t_ns, m, s, [a[:n_min] for a in arrs]


def add_bracket(ax, x1: float, x2: float, y: float, h: float, text: str, color: str = "#111827", fs: float = 7.7) -> None:
    ax.plot([x1, x1, x2, x2], [y, y + h, y + h, y], lw=1.05, color=color, clip_on=False)
    ax.text((x1 + x2) / 2.0, y + h + 0.015 * abs(ax.get_ylim()[1] - ax.get_ylim()[0]),
            text, ha="center", va="bottom", fontsize=fs, fontweight="bold", color=color)


def overlay_dots_n(ax, x: float, vals: list[float], spread: float = 0.14, size: float = 26) -> None:
    n = len(vals)
    xs = np.linspace(x - spread, x + spread, n) if n > 1 else [x]
    # Distinguishable wave markers: Wave1/P8 (rep1-3) circles, Wave2C (rep4-6) diamonds
    for idx, (xi, vi) in enumerate(zip(xs, vals)):
        mk = "o" if idx < 3 else "D"
        fc = "white" if idx < 3 else "#FEF3C7"
        ax.scatter([xi], [vi], s=size, facecolor=fc, edgecolor="#111827", linewidth=0.9, marker=mk, zorder=6)


def panel_label(ax, ch: str) -> None:
    ax.text(-0.11, 1.07, ch, transform=ax.transAxes, fontsize=13.5, fontweight="bold", color="#0F172A", va="top")


# =============================================================================
# FIGURE 10 (Z:\ Fig2): Suite M8A Dual-Histidine Proton Gate & Menthol (n = 6)
# =============================================================================
def build_fig10() -> None:
    fig, axes = plt.subplots(2, 2, figsize=(14.0, 10.1))
    fig.subplots_adjust(left=0.070, right=0.980, top=0.885, bottom=0.080, wspace=0.25, hspace=0.38)
    fig.suptitle(
        "Suite M8A (300 ns Explicit Water at 15 °C, Pooled n = 6): VSLD His845–Asp796 Contraction, Menthol S6 Preservation & Bimodal His667 Audit",
        fontsize=12.0, fontweight="bold", y=0.962, color="#0B3350"
    )
    fig.text(
        0.5, 0.926,
        "30 Independent 15 °C Trajectories (n = 6 on 9ZF0 WT pH 7.4/6.8, 9PB5 Menthol, H667Q; n = 3 on H845Q, Dual) • ○ Wave 1/2B (rep1–3), ◇ Wave 2C (rep4–6)",
        ha="center", fontsize=8.6, color="#475569"
    )

    m8a_6 = [
        ("M8A_05_9ZF0_ColdAct_WT_pH74_15C", "9ZF0 WT\npH 7.4\n(n=6)", C_BLUE),
        ("M8A_06_9ZF0_ColdAct_WT_pH68_AcidBrake_15C", "9ZF0 WT\npH 6.8 Acid\n(n=6)", C_VERM),
        ("M8A_09_9PB5_Menthol_WT_pH68_H845Spared_15C", "9PB5 Menthol\npH 6.8\n(n=6)", C_PURPLE),
        ("M8A_10_9ZF0_KillSwitch_H667Q_pH68_15C", "H667Q Kill\npH 6.8\n(n=6)", C_TEAL),
        ("M8A_11_9ZF0_KillSwitch_H845Q_pH68_15C", "H845Q Kill\npH 6.8\n(n=3)", C_AMBER),
        ("M8A_12_9ZF0_DualKill_H667Q_H845Q_pH68_15C", "Dual Kill\npH 6.8\n(n=3)", C_GREEN),
    ]
    xs = np.arange(len(m8a_6))
    cols = [c for _, _, c in m8a_6]

    # Panel a: Sensor 2 His845-Asp796 (REBOUNDED & TIER-1 CONFIRMED AT n = 6!)
    ax = axes[0, 0]
    panel_label(ax, "a")
    m2 = [CONDS[b]["pairs"]["845_D796"]["mean_A"] for b, _, _ in m8a_6]
    s2 = [CONDS[b]["pairs"]["845_D796"]["sem_A"] for b, _, _ in m8a_6]
    o2 = [CONDS[b]["pairs"]["845_D796"]["occ_pct"] for b, _, _ in m8a_6]
    ax.bar(xs, m2, yerr=s2, width=0.58, color=cols, edgecolor="#1E293B", lw=0.9, capsize=4, alpha=0.90)
    for i, (bid, _, _) in enumerate(m8a_6):
        rv = CONDS[bid]["pairs"]["845_D796"]["reps_A"]
        overlay_dots_n(ax, xs[i], rv, spread=0.14, size=24)
        ax.text(xs[i], max(rv) + 0.30, f"{m2[i]:.2f} Å\n({o2[i]:.0f}%)", ha="center", va="bottom", fontsize=7.3, fontweight="bold", color="#0F172A")
    ax.axhline(3.8, ls="--", lw=1.0, color="#64748B")
    ax.set_ylim(0, 14.5)
    ax.plot([0, 0, 1, 1], [11.3, 11.65, 11.65, 11.3], lw=1.05, color=C_VERM)
    ax.text(-0.18, 11.88, "−2.98 Å VSLD Contraction (d = −1.73)\nn=6 Welch p = 0.0133 | MWU p = 0.026 | 30-blk p = 3.0×10⁻⁹",
            ha="left", va="bottom", fontsize=7.3, fontweight="bold", color=C_VERM)
    ax.set_xticks(xs)
    ax.set_xticklabels([l for _, l, _ in m8a_6], fontsize=7.4, fontweight="bold")
    ax.set_ylabel("Residue 845–Asp796 VSLD Distance (Å ± SEM)")
    ax.set_title("Sensor 2 (His845–Asp796): Tier-1 Confirmed n = 6 Acid Pull")

    # Panel b: Sensor 1 His667-Gln992 (Transparent n = 6 Bimodal Audit!)
    ax = axes[0, 1]
    panel_label(ax, "b")
    m1 = [CONDS[b]["pairs"]["667_Q992"]["mean_A"] for b, _, _ in m8a_6]
    s1 = [CONDS[b]["pairs"]["667_Q992"]["sem_A"] for b, _, _ in m8a_6]
    o1 = [CONDS[b]["pairs"]["667_Q992"]["occ_pct"] for b, _, _ in m8a_6]
    ax.bar(xs, m1, yerr=s1, width=0.58, color=cols, edgecolor="#1E293B", lw=0.9, capsize=4, alpha=0.86)
    for i, (bid, _, _) in enumerate(m8a_6):
        rv = CONDS[bid]["pairs"]["667_Q992"]["reps_A"]
        overlay_dots_n(ax, xs[i], rv, spread=0.14, size=24)
        ax.text(xs[i], max(rv) + 0.22, f"{m1[i]:.2f} Å\n({o1[i]:.0f}%)", ha="center", va="bottom", fontsize=7.3, fontweight="bold", color="#0F172A")
    ax.axhline(3.8, ls="--", lw=1.0, color="#64748B")
    ax.set_ylim(0, 9.6)
    ax.text(
        0.02, 0.97,
        "Transparent n = 6 Popperian Audit (Identical 3.652 Å Start):\n"
        "M8A_06 rep1–3 clamped (2.87–3.39 Å), whereas rep4–6 sampled an open\n"
        "rotamer (3.86–6.02 Å) → pooled 667–Q992 bimodal (4.16→3.98 Å, p=0.78).\n"
        "Robust 10-ns pH 6.8 signature = His845–D796 pull + S4–S5/TRP dynamics.",
        transform=ax.transAxes, va="top", fontsize=7.2, color="#334155",
        bbox=dict(boxstyle="round,pad=0.32", facecolor="#F8FAFC", edgecolor="#94A3B8", lw=0.9)
    )
    ax.set_xticks(xs)
    ax.set_xticklabels([l for _, l, _ in m8a_6], fontsize=7.4, fontweight="bold")
    ax.set_ylabel("Residue 667–Gln992 TRP-Box Distance (Å ± SEM)")
    ax.set_title("Sensor 1 (His667–Gln992): Transparent n = 6 Bimodal Rotamer Audit")

    # Panel c: Pooled n = 6 Mean ± SEM time series of His845-Asp796 VSLD contraction
    ax = axes[1, 0]
    panel_label(ax, "c")
    ts_list = [
        ("M8A_05_9ZF0_ColdAct_WT_pH74_15C", 6, "9ZF0 WT pH 7.4 (7.80 ± 0.68 Å, 0% <3.8 Å)", C_BLUE),
        ("M8A_06_9ZF0_ColdAct_WT_pH68_AcidBrake_15C", 6, "9ZF0 WT pH 6.8 Acid (4.82 ± 0.73 Å, 39% <3.8 Å)", C_VERM),
        ("M8A_12_9ZF0_DualKill_H667Q_H845Q_pH68_15C", 3, "Dual H667Q+H845Q pH 6.8 (5.46 ± 0.98 Å)", C_GREEN),
    ]
    for bid, nr, lbl, col in ts_list:
        t_ns, m, s, raws = mean_sem_ribbon_n(bid, "d_845_D796", nr)
        for r_arr in raws:
            ax.plot(t_ns, smooth_ma(r_arr, 17), color=col, alpha=0.16, lw=0.75)
        ax.fill_between(t_ns, m - s, m + s, color=col, alpha=0.18)
        ax.plot(t_ns, m, color=col, lw=2.2, label=lbl)
    ax.axhline(3.8, ls="--", lw=1.0, color="#64748B")
    ax.text(0.18, 3.95, "3.8 Å VSLD Salt-Bridge Lock Cutoff", fontsize=7.5, color="#475569", fontweight="bold")
    ax.set_xlim(0, 10.0)
    ax.set_ylim(2.2, 11.4)
    ax.set_xlabel("Explicit-Solvent Production Time at 15 °C (ns)")
    ax.set_ylabel("His845–Asp796 Minimum Distance (Å)")
    ax.set_title("Pooled n = 6 Trajectory Separation: Acidic VSLD Contraction")
    ax.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.94, fontsize=7.3)

    # Panel d: Domain-Resolved n = 6 Cα RMSF across pH 7.4, Acid Brake, Menthol, H667Q
    ax = axes[1, 1]
    panel_label(ax, "d")
    doms = [("preS1", "pre-S1\n(615–695)"), ("S4S5", "S4–S5\n(850–866)"), ("S6", "S6 Gate\n(965–988)"), ("TRP", "TRP Helix\n(990–1012)")]
    grp = [
        ("M8A_05_9ZF0_ColdAct_WT_pH74_15C", "9ZF0 WT pH 7.4 (n=6)", C_BLUE),
        ("M8A_06_9ZF0_ColdAct_WT_pH68_AcidBrake_15C", "9ZF0 pH 6.8 Acid (n=6)", C_VERM),
        ("M8A_09_9PB5_Menthol_WT_pH68_H845Spared_15C", "9PB5 Menthol pH 6.8 (n=6)", C_PURPLE),
        ("M8A_10_9ZF0_KillSwitch_H667Q_pH68_15C", "H667Q Kill pH 6.8 (n=6)", C_TEAL),
    ]
    dx = np.arange(len(doms))
    bw = 0.19
    for gi, (bid, glbl, gcol) in enumerate(grp):
        offs = (gi - 1.5) * bw
        means_d = [CONDS[bid]["dom_rmsf"][dk]["mean"] for dk, _ in doms]
        sems_d = [CONDS[bid]["dom_rmsf"][dk]["sem"] for dk, _ in doms]
        ax.bar(dx + offs, means_d, yerr=sems_d, width=bw, color=gcol, edgecolor="#1E293B", lw=0.75, capsize=2.5, label=glbl)
        for di, (dk, _) in enumerate(doms):
            overlay_dots_n(ax, dx[di] + offs, CONDS[bid]["dom_rmsf"][dk]["reps"], spread=0.055, size=14)

    ax.set_ylim(0, 2.08)
    add_bracket(ax, 1 - 1.5*bw, 1 - 0.5*bw, 1.24, 0.05, "+17.1%\np=0.0236", color=C_VERM, fs=7.0)
    add_bracket(ax, 2 - 0.5*bw, 2 + 0.5*bw, 1.38, 0.05, "Menthol S6 +13.9%\nd=+1.68, p=0.0202", color=C_PURPLE, fs=7.1)
    ax.annotate(
        "Acid damps TRP −12.7%\n(p=0.064); H667Q +13.3%",
        xy=(3.0 - 0.5*bw, 0.85), xytext=(2.82, 1.15),
        fontsize=7.0, fontweight="bold", color="#0F766E", ha="center",
        arrowprops=dict(arrowstyle="->", color="#0F766E", lw=1.0),
        bbox=dict(boxstyle="round,pad=0.22", facecolor="#F0FDFA", edgecolor="#14B8A6", lw=0.8)
    )
    ax.set_xticks(dx)
    ax.set_xticklabels([dl for _, dl in doms], fontsize=8.2, fontweight="bold")
    ax.set_ylabel("Equilibrated Domain Cα RMSF (Å ± n=6 SEM)")
    ax.set_title("Domain-Resolved Gate & Linker Mobility (n = 6 Tier-1 Proofs)")
    ax.legend(loc="upper right", ncol=2, frameon=True, facecolor="white", framealpha=0.94, fontsize=6.9)

    save_targets = [
        Z_FIGS / "Fig2_TRPM8_M8A_DualHistidine_ProtonGate_Menthol_and_KillSwitches_300ns_n6",
        Z_FIGS / "Fig2_TRPM8_M8A_DualHistidine_ProtonGate_Menthol_and_KillSwitches_240ns_n3",
        Z_REPO_OUT / "fig10_explicit_md_m8a_trpm8_dual_histidine_menthol_80ns",
        DEPLOY_OUT / "fig10_explicit_md_m8a_trpm8_dual_histidine_menthol_80ns",
        ARTIFACT_DIR / "Fig10_TRPM8_M8A_DualHistidine_Menthol_n6_v212",
    ]
    for base in save_targets:
        fig.savefig(base.with_suffix(".png"), dpi=350)
        if base.parent in (Z_FIGS, Z_REPO_OUT):
            fig.savefig(base.with_suffix(".pdf"))
    plt.close(fig)
    print("[OK] Rendered upgraded n=6 Figure 10 (Z:\\ Fig2).")


# =============================================================================
# FIGURE 11 (Z:\ Fig3): Post-LASIK p.D665N, n = 6 Thermal Arrest & 69/69 Audit
# =============================================================================
def build_fig11() -> None:
    fig, axes = plt.subplots(2, 2, figsize=(14.0, 10.4))
    fig.subplots_adjust(left=0.072, right=0.980, top=0.892, bottom=0.072, wspace=0.28, hspace=0.37)
    fig.suptitle(
        "Suites M8A & M8B (689.5 ns Explicit Water, 69 / 69 Jobs): Post-LASIK p.D665N, Crushing n = 6 Thermal Mobilization & Convergence",
        fontsize=11.9, fontweight="bold", y=0.966, color="#0B3350"
    )
    fig.text(
        0.5, 0.930,
        "Full Wave 1 + Wave 2B + Wave 2C Hardening (n = 6 on 7 Key TRPM8 States, n = 3 on 9 Settled States • 7,085,336 Cumulative Atoms • 0 Failures)",
        ha="center", fontsize=8.6, color="#475569"
    )

    # Panel a: 8BDC Closed WT vs Post-LASIK GoF p.D665N Direct Pre-S1 Latch (n = 3)
    ax = axes[0, 0]
    panel_label(ax, "a")
    b_wt = "M8A_13_8BDC_Closed_WT_pH74_37C"
    b_dn = "M8A_14_8BDC_PostLASIK_GoF_D665N_pH74_37C"
    for bid, lbl, col in [(b_wt, "8BDC Closed WT (37 °C): 3.327 ± 0.020 Å", C_BLUE),
                          (b_dn, "8BDC Post-LASIK p.D665N (37 °C): 3.428 ± 0.003 Å", C_VERM)]:
        t_ns, m, s, raws = mean_sem_ribbon_n(bid, "d_667_665", 3)
        for r_arr in raws:
            ax.plot(t_ns, smooth_ma(r_arr, 15), color=col, alpha=0.22, lw=0.8)
        ax.fill_between(t_ns, m - s, m + s, color=col, alpha=0.20)
        ax.plot(t_ns, m, color=col, lw=2.2, label=lbl)
    ax.text(
        0.02, 0.96,
        "3/3-Replicated Direct Pre-S1 Latch Expansion (His667–665):\n"
        "WT [3.29, 3.35, 3.35 Å] → p.D665N [3.43, 3.42, 3.43 Å]\n"
        "Δd = +0.101 Å (d = +4.17, n = 3 Welch p = 0.0322; 15-blk p = 1.8×10⁻⁶)\n"
        "Distal 845–796 shows bimodal seed spread (n=3 p = 0.81).",
        transform=ax.transAxes, va="top", fontsize=7.4, fontweight="bold", color="#9A3412",
        bbox=dict(boxstyle="round,pad=0.33", facecolor="#FFF7ED", edgecolor="#FB923C", lw=0.95)
    )
    ax.set_xlim(0, 10.0)
    ax.set_ylim(3.05, 3.92)
    ax.set_xlabel("Explicit-Solvent Production Time at 37 °C (ns, n = 3 Reps)")
    ax.set_ylabel("Direct Pre-S1 His667–665 Distance (Å)")
    ax.set_title("8BDC (2.65 Å) Closed State: p.D665N Expands Direct Latch 3/3")
    ax.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.92, fontsize=7.5)

    # Panel b: Crushing n = 6 Thermal Mobilization (15 °C -> 37 °C) in BOTH 9ZF0 & 9VJR!
    ax = axes[0, 1]
    panel_label(ax, "b")
    dom_specs = [("global", "Global\nAll-Cα"), ("preS1", "pre-S1\n(615–695)"), ("S4S5", "S4–S5\n(850–866)"), ("S6", "S6 Gate\n(965–988)"), ("TRP", "TRP Helix\n(990–1012)")]
    dx = np.arange(len(dom_specs))
    bw = 0.19
    rmsf_grp = [
        ("M8A_05_9ZF0_ColdAct_WT_pH74_15C", "9ZF0 15 °C (n=6)", C_SKY),
        ("M8A_07_9ZF0_ColdAct_WT_pH74_37C_WarmRelax", "9ZF0 37 °C (n=6)", C_AMBER),
        ("M8B_15_9VJR_IcilinOpen_15C_pH74", "9VJR 15 °C (n=6)", C_TEAL),
        ("M8B_16_9VJR_IcilinOpen_37C_WarmArrest", "9VJR 37 °C (n=6)", C_VERM),
    ]
    for gi, (bid, glbl, gcol) in enumerate(rmsf_grp):
        offs = (gi - 1.5) * bw
        ms = [CONDS[bid]["dom_rmsf"][dk]["mean"] for dk, _ in dom_specs]
        ss = [CONDS[bid]["dom_rmsf"][dk]["sem"] for dk, _ in dom_specs]
        ax.bar(dx + offs, ms, yerr=ss, width=bw, color=gcol, edgecolor="#1E293B", lw=0.75, capsize=2.2, label=glbl)
        for di, (dk, _) in enumerate(dom_specs):
            overlay_dots_n(ax, dx[di] + offs, CONDS[bid]["dom_rmsf"][dk]["reps"], spread=0.055, size=12)

    ax.set_ylim(0, 2.28)
    add_bracket(ax, 0 - 1.5*bw, 0 - 0.5*bw, 1.28, 0.05, "+16%\np=.0042", color="#B45309", fs=6.5)
    add_bracket(ax, 0 + 0.5*bw, 0 + 1.5*bw, 1.54, 0.05, "+15%\np=.0010", color=C_VERM, fs=6.5)
    add_bracket(ax, 1 + 0.5*bw, 1 + 1.5*bw, 1.76, 0.05, "+21%\np=.010", color=C_VERM, fs=6.5)
    add_bracket(ax, 2 - 1.5*bw, 2 - 0.5*bw, 1.15, 0.05, "+20%\np=.0016", color="#B45309", fs=6.5)
    add_bracket(ax, 4 + 0.5*bw, 4 + 1.5*bw, 0.92, 0.05, "+18%\np=.0026", color=C_VERM, fs=6.5)
    ax.set_xticks(dx)
    ax.set_xticklabels([dl for _, dl in dom_specs], fontsize=7.8, fontweight="bold")
    ax.set_ylabel("Equilibrated Domain Cα RMSF (Å ± n=6 SEM)")
    ax.set_title("Crushing n = 6 Thermal Mobilization (15 → 37 °C, 9ZF0 & 9VJR)")
    ax.legend(loc="upper right", ncol=2, frameon=True, facecolor="white", framealpha=0.94, fontsize=6.8)

    # Panel c: 15 C -> 37 C Pre-S1 / TRP Clamping & Uncoupling at n = 6
    ax = axes[1, 0]
    panel_label(ax, "c")
    th_conds = [
        ("M8A_05_9ZF0_ColdAct_WT_pH74_15C", "9ZF0 Cold\n15 °C (n=6)"),
        ("M8A_07_9ZF0_ColdAct_WT_pH74_37C_WarmRelax", "9ZF0 Warm\n37 °C (n=6)"),
        ("M8B_15_9VJR_IcilinOpen_15C_pH74", "9VJR Open\n15 °C (n=6)"),
        ("M8B_16_9VJR_IcilinOpen_37C_WarmArrest", "9VJR Arrest\n37 °C (n=6)"),
    ]
    tx = np.arange(4)
    w = 0.35
    q_m = [CONDS[b]["pairs"]["667_Q992"]["mean_A"] for b, _ in th_conds]
    q_s = [CONDS[b]["pairs"]["667_Q992"]["sem_A"] for b, _ in th_conds]
    q_o = [CONDS[b]["pairs"]["667_Q992"]["occ_pct"] for b, _ in th_conds]
    e_m = [CONDS[b]["pairs"]["667_E622"]["mean_A"] for b, _ in th_conds]
    e_s = [CONDS[b]["pairs"]["667_E622"]["sem_A"] for b, _ in th_conds]
    ax.bar(tx - w/2, q_m, yerr=q_s, width=w, color="#0369A1", edgecolor="#1E293B", lw=0.8, capsize=3, label="His667–Gln992 Clamp (Å)")
    ax.bar(tx + w/2, e_m, yerr=e_s, width=w, color="#D97706", edgecolor="#1E293B", lw=0.8, capsize=3, label="His667–Glu622 Pre-S1 (Å)")
    for i, (bid, _) in enumerate(th_conds):
        qr = CONDS[bid]["pairs"]["667_Q992"]["reps_A"]
        er = CONDS[bid]["pairs"]["667_E622"]["reps_A"]
        overlay_dots_n(ax, tx[i] - w/2, qr, spread=0.09, size=18)
        overlay_dots_n(ax, tx[i] + w/2, er, spread=0.09, size=18)
        ax.text(tx[i] - w/2, max(qr) + 0.18, f"{q_m[i]:.2f}\n({q_o[i]:.0f}%)", ha="center", va="bottom", fontsize=6.9, fontweight="bold", color="#075985")
        ax.text(tx[i] + w/2, max(er) + 0.18, f"{e_m[i]:.2f}", ha="center", va="bottom", fontsize=6.9, fontweight="bold", color="#92400E")
    ax.set_ylim(0, 11.4)
    add_bracket(ax, 0 - w/2, 1 - w/2, 6.85, 0.25, "Q992 −0.50 Å (30-blk p=0.017;\nn=6 p=0.20) | E622 +0.76 Å (p=0.018)", color="#0369A1", fs=6.9)
    add_bracket(ax, 2 + w/2, 3 + w/2, 9.75, 0.25, "9VJR Pre-S1 Uncoupling:\nE622 +1.16 Å (30-blk p = 0.0235)", color="#9A3412", fs=7.0)
    ax.set_xticks(tx)
    ax.set_xticklabels([l for _, l in th_conds], fontsize=8.0, fontweight="bold")
    ax.set_ylabel("Equilibrated Pre-S1 / TRP Distance (Å ± n=6 SEM)")
    ax.set_title("15 °C → 37 °C Pre-S1 / TRP Clamping & Uncoupling (n = 6)")
    ax.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.92, fontsize=7.4)

    # Panel d: Complete 69 / 69 Replicate Convergence Audit (All 69 Dots!)
    ax = axes[1, 1]
    panel_label(ax, "d")
    short_names = [
        ("M8C_01_TMBIM5_WT_Armed_ASH325_pH72", "M8C_01 Armed ASH325⁰ (n=3)", C_TEAL),
        ("M8C_02_TMBIM5_WT_Ca2_Discharged_Asp325minus", "M8C_02 Ca²⁺ Discharged (n=3)", C_TEAL),
        ("M8C_03_TMBIM5_WT_Deprot_NoCa2_RepulsionCtrl", "M8C_03 Deprot Ctrl (n=3)", C_TEAL),
        ("M8C_04_TMBIM5_KillSwitch_D294R_D325R", "M8C_04 D294R/D325R (n=3)", C_TEAL),
        ("M8A_05_9ZF0_ColdAct_WT_pH74_15C", "M8A_05 9ZF0 pH 7.4 (n=6) ★", C_BLUE),
        ("M8A_06_9ZF0_ColdAct_WT_pH68_AcidBrake_15C", "M8A_06 9ZF0 pH 6.8 (n=6) ★", C_BLUE),
        ("M8A_07_9ZF0_ColdAct_WT_pH74_37C_WarmRelax", "M8A_07 9ZF0 37 °C (n=6) ★", C_BLUE),
        ("M8A_08_9ZCV_Desens_WT_pH68_AcidLock_15C", "M8A_08 9ZCV Desens (n=3)", C_BLUE),
        ("M8A_09_9PB5_Menthol_WT_pH68_H845Spared_15C", "M8A_09 9PB5 Menthol (n=6) ★", C_BLUE),
        ("M8A_10_9ZF0_KillSwitch_H667Q_pH68_15C", "M8A_10 H667Q Kill (n=6) ★", C_BLUE),
        ("M8A_11_9ZF0_KillSwitch_H845Q_pH68_15C", "M8A_11 H845Q Kill (n=3)", C_BLUE),
        ("M8A_12_9ZF0_DualKill_H667Q_H845Q_pH68_15C", "M8A_12 Dual Kill (n=3)", C_BLUE),
        ("M8A_13_8BDC_Closed_WT_pH74_37C", "M8A_13 8BDC WT 37 °C (n=3)", C_BLUE),
        ("M8A_14_8BDC_PostLASIK_GoF_D665N_pH74_37C", "M8A_14 8BDC p.D665N (n=3)", C_BLUE),
        ("M8B_15_9VJR_IcilinOpen_15C_pH74", "M8B_15 9VJR 15 °C (n=6) ★", C_PURPLE),
        ("M8B_16_9VJR_IcilinOpen_37C_WarmArrest", "M8B_16 9VJR 37 °C (n=6) ★", C_PURPLE),
    ]
    ys = np.arange(len(short_names))[::-1]
    by_base_jobs = {}
    for j in DATA["all_69_jobs"]:
        by_base_jobs.setdefault(j["base_id"], []).append(j)

    rmsd_ms = [CONDS[b]["rmsd_mean"] for b, _, _ in short_names]
    rmsd_ss = [CONDS[b]["rmsd_sem"] for b, _, _ in short_names]
    bar_cols = [c for _, _, c in short_names]
    ax.barh(ys, rmsd_ms, xerr=rmsd_ss, height=0.68, color=bar_cols, edgecolor="#1E293B", lw=0.65, capsize=2.2, alpha=0.88)
    for idx, (bid, _, _) in enumerate(short_names):
        y = ys[idx]
        jlist = sorted(by_base_jobs[bid], key=lambda x: x["replicate"])
        rv = [x["rmsd_mean_A"] for x in jlist]
        for r_i, val in enumerate(rv):
            mk = "o" if r_i < 3 else "D"
            fc = "white" if r_i < 3 else "#FEF3C7"
            ax.scatter([val], [y + ((r_i % 3) - 1) * 0.14], s=14, facecolor=fc, edgecolor="#0F172A", lw=0.75, marker=mk, zorder=6,
                       label=("rep1–3 (W1/2B)" if (idx == 4 and r_i == 0) else ("rep4–6 (W2C)" if (idx == 4 and r_i == 3) else None)))
        dlt = CONDS[bid]["drift_mean"]
        ax.text(max(max(rv), rmsd_ms[idx] + rmsd_ss[idx]) + 0.08, y,
                f"{rmsd_ms[idx]:.2f}±{rmsd_ss[idx]:.2f} Å (ΔQ={dlt:+.2f})", va="center", fontsize=6.6, fontweight="bold", color="#1E293B")
    ax.set_yticks(ys)
    ax.set_yticklabels([lbl for _, lbl, _ in short_names], fontsize=6.9, fontweight="bold")
    ax.set_xlim(0, 4.45)
    ax.set_xlabel("Unwrapped Equilibrated Cα RMSD (Å ± Replicate SEM)")
    ax.set_title("69 / 69 Campaign Convergence Audit (689.5 ns, 7.09M Atoms)")
    ax.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.94, fontsize=6.9)

    save_targets = [
        Z_FIGS / "Fig3_TRPM8_PostLASIK_D665N_GoF_ThermalArrest_and_69Job_n6_Convergence",
        Z_FIGS / "Fig3_TRPM8_PostLASIK_D665N_GoF_ThermalArrest_and_48Job_n3_Convergence",
        Z_REPO_OUT / "fig11_explicit_md_postlasik_d665n_thermal_arrest_160ns",
        DEPLOY_OUT / "fig11_explicit_md_postlasik_d665n_thermal_arrest_160ns",
        ARTIFACT_DIR / "Fig11_TRPM8_PostLASIK_ThermalArrest_69Job_n6_v212",
    ]
    for base in save_targets:
        fig.savefig(base.with_suffix(".png"), dpi=350)
        if base.parent in (Z_FIGS, Z_REPO_OUT):
            fig.savefig(base.with_suffix(".pdf"))
    plt.close(fig)
    print("[OK] Rendered upgraded n=6 Figure 11 (Z:\\ Fig3).")


if __name__ == "__main__":
    build_fig10()
    build_fig11()
