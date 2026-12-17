# /// script
# dependencies = ["numpy", "matplotlib", "scipy"]
# ///
"""Render a PKA-PDE4D5 Slide 2 / Slide 7 / Slide 8 / Fig 8D-style 350-DPI
Publication Plate for the TRPM8–Cav1.3–Nav1.8 Submembrane Interlock:
  - Panel A: Angstrom-scale styled Ribbon Interlock Cutaway (TRPM8 1-41 violet
    ribbon flanked by Cav1.3 1668-1705/1886-1900 teal ribbon + 11.6% His sensor
    and Nav1.8 452-474/596-630 gold ribbon + AKAP5 PIP2 anchor) with ball-and-stick
    sidechain contacts and 10 A scale bar!
  - Panel B: 20x20 Residue-by-Residue Chemical Contact Matrix: TRPM8(1-20) x
    Cav1.3(1669-1688, EEEDD + His-sensor onset) at physiological pH 6.88.
  - Panel C: 20x20 Residue-by-Residue Chemical Contact Matrix: TRPM8(1-20) x
    Nav1.8(609-628, EELEE) + reciprocal 36-YSESD x 458-RRHRI highlight.
  - Panel D: 20x20 Repulsive Control Matrix: PKA/PKC 9x pSer/pThr TRPM8(9-28) x
    Cav1.3(1669-1688) at 37 C, pH 7.30 showing the solid crimson repulsion wall!
  - Panel E: Continuous pH-Titration Energy Curves (pH 5.5 -> 7.8) with shaded
    normal C-fiber window (pH 6.88 burst peak to pH 7.30 rest) proving pH-invariant
    Arg-Asp locks (-1.41 kJ/mol), bipolar His-Asp/His-Arg tuning, pSer pKa2=6.1
    switch, and sustained 4.5-7.1x TRPM8 enrichment at normal C-fiber pH!

Strictly CPU-only (0% GPU load on RIG3).
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.patches import FancyBboxPatch, Circle, RegularPolygon

ART_DIR = Path(r"C:\Users\patel\.gemini\antigravity\brain\b01dc75c-51b2-4020-82a0-aab82693f3e0")
OUT_DIR = Path(r"Z:\Matt\TRPM8_Osmo_Cold\06_LLPS_Scaffold_Client_Association_and_SimPlan")
REPO_OUT = Path(r"Z:\Matt\TRPM8_Osmo_Cold\repo_v2_7\analysis\outputs")
ROOT_OUT = Path(r"Z:\Matt\TRPM8_Osmo_Cold\analysis\outputs")
CS_ROOT = Path(r"C:\Users\patel\.gemini\antigravity\scratch\contact-site-idr-llps")
CHAN_DIR = CS_ROOT / "data" / "channelome_idr"


def aa_tick_color(aa: str, is_phos: bool = False) -> str:
    if is_phos:
        return "#be123c"
    if aa in ("R", "K"):
        return "#1d4ed8"
    if aa in ("D", "E"):
        return "#dc2626"
    if aa in ("F", "Y", "W"):
        return "#7c3aed"
    if aa == "H":
        return "#0891b2"
    return "#334155"


def draw_ribbon_coil(ax, pts: np.ndarray, color: str, glow_col: str, lw: float = 3.2, amp: float = 1.6, waves: float = 4.5, z_order: int = 3):
    """Draw a smooth glowing Slide-8A style ribbon/helical coil along control points."""
    t_raw = np.linspace(0.0, 1.0, len(pts))
    t_fine = np.linspace(0.0, 1.0, 320)
    xs = np.interp(t_fine, t_raw, pts[:, 0])
    ys = np.interp(t_fine, t_raw, pts[:, 1])
    # Smooth tangent & normal for ribbon wave
    dx = np.gradient(xs)
    dy = np.gradient(ys)
    nrm = np.hypot(dx, dy) + 1e-8
    nx, ny = -dy / nrm, dx / nrm
    env = np.sin(math.pi * t_fine) ** 0.5
    osc = amp * env * np.sin(2.0 * math.pi * waves * t_fine)
    rx = xs + osc * nx
    ry = ys + osc * ny
    ax.plot(rx, ry, color=glow_col, lw=lw * 3.8, alpha=0.22, solid_capstyle="round", zorder=z_order - 1)
    ax.plot(rx, ry, color="#0f172a", lw=lw + 1.4, alpha=0.85, solid_capstyle="round", zorder=z_order)
    ax.plot(rx, ry, color=color, lw=lw, solid_capstyle="round", zorder=z_order + 1)
    return rx, ry


def plot_20x20_matrix(ax, sub_U: np.ndarray, seq_y: str, start_y: int, phos_y: set[int],
                      seq_x: str, start_x: int, phos_x: set[int],
                      title: str, ylabel: str, xlabel: str,
                      contact_dots: list[tuple[int, int, str]] | None = None,
                      vmin: float = -2.2, vmax: float = 2.2):
    im = ax.imshow(sub_U, cmap="RdBu_r", vmin=vmin, vmax=vmax, aspect="equal", origin="upper")
    # Crisp cell gridlines (Slide 2 C-D aesthetic)
    ny, nx = sub_U.shape
    ax.set_xticks(np.arange(-0.5, nx, 1), minor=True)
    ax.set_yticks(np.arange(-0.5, ny, 1), minor=True)
    ax.grid(which="minor", color="#e2e8f0", linestyle="-", linewidth=0.45)
    ax.tick_params(which="minor", length=0)

    ax.set_xticks(np.arange(nx))
    ax.set_yticks(np.arange(ny))

    x_labels = [f"{'p' if (start_x + j) in phos_x else ''}{seq_x[j]}{start_x + j}" for j in range(nx)]
    y_labels = [f"{'p' if (start_y + i) in phos_y else ''}{seq_y[i]}{start_y + i}" for i in range(ny)]
    ax.set_xticklabels(x_labels, rotation=90, fontsize=6.4, fontweight="bold")
    ax.set_yticklabels(y_labels, fontsize=6.4, fontweight="bold")

    for j, lbl in enumerate(ax.get_xticklabels()):
        lbl.set_color(aa_tick_color(seq_x[j], (start_x + j) in phos_x))
    for i, lbl in enumerate(ax.get_yticklabels()):
        lbl.set_color(aa_tick_color(seq_y[i], (start_y + i) in phos_y))

    if contact_dots:
        for yi, xi, col in contact_dots:
            ax.scatter(xi, yi, s=26, facecolor=col, edgecolor="#0f172a", linewidths=0.75, zorder=5)

    ax.set_title(title, fontsize=9.0, fontweight="bold", color="#0f172a", pad=7)
    ax.set_ylabel(ylabel, fontsize=8.0, fontweight="bold", color="#1e293b")
    ax.set_xlabel(xlabel, fontsize=8.0, fontweight="bold", color="#1e293b")
    return im


def main() -> None:
    chan_62 = {r["Gene"]: r for r in json.loads((CHAN_DIR / "channelome_62_full.json").read_text(encoding="utf-8"))}
    trpm8_seq = json.loads((CHAN_DIR / "Q7Z2W7_uniprot.json").read_text(encoding="utf-8"))["sequence"]["value"]
    m8_41 = trpm8_seq[:41]
    cav13_seq = chan_62["CACNA1D"]["IDR_Seq"]  # starts at 1637
    nav18_seq = chan_62["SCN10A"]["IDR_Seq"]   # starts at 410
    m8_phos = {9, 17, 20, 21, 26, 27, 29, 31, 32}

    npz = np.load(OUT_DIR / "CALVADOS2_Pairwise_Interaction_Matrices.npz")
    U_c13_688 = npz["Cav1.3_1637_2035_U_burst688"]
    U_c13_off = npz["Cav1.3_1637_2035_U_off"]
    U_n18_688 = npz["Nav1.8_410_643_U_burst688"]

    ph_grid = npz["ph_grid"]
    pair_arg_asp = npz["pair_Arg_Asp"]
    pair_arg_tyr = npz["pair_Arg_Tyr"]
    pair_his_asp = npz["pair_His_Asp"]
    pair_his_arg = npz["pair_His_Arg"]
    pair_ps_asp  = npz["pair_pSer_Asp"]
    kp_osmo_c13  = npz["kp4_osmo18_cav13"]
    kp_osmo_c12  = npz["kp4_osmo18_cav12"]
    kp_osmo_n18  = npz["kp4_osmo18_nav18"]
    kp_warm_c13  = npz["kp4_warm33_cav13"]

    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial"],
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })

    fig = plt.figure(figsize=(19.2, 11.8), dpi=350, facecolor="white")
    fig.suptitle(
        "Ångström-Scale Bilateral TRPM8 Ribbon Interlock, 20×20 CALVADOS-2 Contact Matrices & C-Fiber pH vs. Kinase Control",
        fontsize=13.8, fontweight="bold", color="#0f172a", y=0.975,
    )
    fig.text(
        0.5, 0.946,
        "TRPM8(1–41) Tetrameric Client Hubs × Nav1.8(410–643) & Cav1.3(1637–2035) Scaffolds • Constitutive Arg–Asp Locks at Resting pH 7.30, His Fine-Tuning at pH 6.88 & PKA/PKC Kinase Ejection",
        ha="center", fontsize=9.1, color="#475569",
    )

    gs = gridspec.GridSpec(
        2, 3, width_ratios=[1.28, 1.00, 1.08], height_ratios=[1.04, 1.02],
        left=0.042, right=0.965, top=0.905, bottom=0.065, wspace=0.27, hspace=0.34
    )

    # =========================================================================
    # PANEL A: Anatomical Bilateral Interlock — Left Nav1.8 <-> Center TRPM8 <-> Right Cav1.3
    # Clearly distinguishes: (1) pH-Invariant Arg-Asp/Arg-Tyr Anchors (ON at pH 7.30),
    # (2) Bipolar His Fine-Tuner (pH 7.30 -> 6.88), and (3) PKA/PKC Kinase OFF-Switch!
    # =========================================================================
    ax_a = fig.add_subplot(gs[:, 0])
    ax_a.set_xlim(-61, 61)
    ax_a.set_ylim(-148, 22)

    # Architectural zones: Top = Plasma Membrane (z=0); Middle = ON-State Bilateral Interlock; Bottom = Kinase OFF-Switch
    ax_a.axhspan(-26, 22, color="#f8fafc", alpha=0.95, zorder=0)
    ax_a.axhspan(-16, 12, color="#e2e8f0", alpha=0.65, zorder=0)   # PM Hydrophobic Bilayer Slab (z = 0 A)
    ax_a.axhspan(-108, -26, color="#f0fdfa", alpha=0.38, zorder=0) # Active Submembrane Coacervate Zone
    ax_a.axhspan(-148, -108, color="#fff1f2", alpha=0.78, zorder=0) # Separate Kinase OFF-Switch Box

    ax_a.axhline(-26, color="#94a3b8", ls=":", lw=0.9, zorder=1)
    ax_a.axhline(-108, color="#e11d48", ls="--", lw=1.2, zorder=2)

    # Outer Lo Chol/GM1 leaflet spheres (z = +11) & Inner -4e PI(4,5)P2 leaflet spheres (z = -15)
    for xp in np.linspace(-57, 57, 29):
        if not (-19 <= xp <= 19) and not (-53 <= xp <= -33) and not (33 <= xp <= 53):
            ax_a.add_patch(Circle((xp, 11.2), 1.35, fc="#facc15" if xp < 0 else "#94a3b8", ec="#475569", lw=0.5, zorder=3))
            ax_a.add_patch(Circle((xp, -15.2), 1.45, fc="#f472b6", ec="#9d174d", lw=0.55, zorder=3))
    ax_a.text(0, 17.8, "Plasma Membrane (z = 0 Å): Outer Lo Chol/GM1 Raft  •  Inner −4e PI(4,5)P2 + AKAP5 Prewetting",
              ha="center", va="center", fontsize=6.7, fontweight="bold", color="#334155",
              bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#94a3b8", lw=0.7), zorder=10)

    # Three Transmembrane Channels Embedded in the Plasma Membrane!
    def tm_channel_box(x0, y0, w, h, fc, ec, title_txt, txt_col="white", fs=7.2):
        ax_a.add_patch(FancyBboxPatch((x0, y0), w, h, boxstyle="round,pad=0.9,rounding_size=2.4",
                                      fc=fc, ec=ec, lw=1.35, zorder=6))
        ax_a.text(x0 + w / 2, y0 + h / 2, title_txt, ha="center", va="center",
                  fontsize=fs, fontweight="bold", color=txt_col, zorder=7)

    tm_channel_box(-53, -15, 20, 27, "#ea580c", "#7c2d12", "Nav1.8\n(7WE4)\n−x Scaffold", fs=7.0)
    tm_channel_box(-18.5, -23, 37, 36, "#1d4ed8", "#1e3a8a", "TRPM8 Homotetramer\n(9ZF0; MHR1–4 Rim)\nProjects 4× N-Tails (1–41)", fs=7.0)
    tm_channel_box(33, -15, 20, 27, "#0f766e", "#134e4a", "Cav1.3\n(7UHG)\n+x Scaffold", fs=7.0)

    # Emerald AKAP5(1-250) wavy ribbon right beneath inner PIP2 leaflet
    draw_ribbon_coil(ax_a, np.array([[-35, -21], [-20, -22.5], [20, -22.5], [35, -21]]), "#059669", "#34d399", lw=2.3, amp=1.3, waves=6.0, z_order=4)
    ax_a.text(-26.0, -18.3, "PI(4,5)P2", ha="center", va="center", fontsize=5.8, fontweight="bold", color="#9d174d", zorder=8)
    ax_a.text(26.0, -18.3, "AKAP5", ha="center", va="center", fontsize=6.0, fontweight="bold", color="#065f46", zorder=8)

    # ON-STATE Banner
    ax_a.text(0, -30.0, "ON-STATE: Bilateral TRPM8(1–41) Docking — Constitutive at pH 7.30 • His-Tuned at Burst pH 6.88",
              ha="center", va="center", fontsize=6.7, fontweight="bold", color="#0f172a",
              bbox=dict(boxstyle="round,pad=0.22", fc="#eff6ff", ec="#2563eb", lw=0.85), zorder=10)

    # ---- BILATERAL RIBBONS IN SUBMEMBRANE COACERVATE (z = -35 to -92 A) ----
    # Center-Left: TRPM8 Subunits B/C N-Tail (1-41) descending from TRPM8 rim toward Nav1.8
    m8_left = np.array([[-14.5, -24], [-17.5, -44], [-17.5, -62], [-18.0, -78], [-19.5, -88]])
    draw_ribbon_coil(ax_a, m8_left, "#7c3aed", "#c084fc", lw=3.1, amp=1.1, waves=4.2, z_order=4)
    ax_a.text(-14.2, -37.2, "TRPM8 B/C\nN-Tail (1–41)", ha="left", va="center", fontsize=5.9, fontweight="bold", color="#6d28d9", zorder=8)

    # Center-Right: TRPM8 Subunits A/D N-Tail (1-41) descending from TRPM8 rim toward Cav1.3
    m8_right = np.array([[14.5, -24], [17.5, -44], [17.5, -62], [18.0, -78], [19.5, -88]])
    draw_ribbon_coil(ax_a, m8_right, "#7c3aed", "#c084fc", lw=3.1, amp=1.1, waves=4.2, z_order=4)
    ax_a.text(14.2, -37.2, "TRPM8 A/D\nN-Tail (1–41)", ha="right", va="center", fontsize=5.9, fontweight="bold", color="#6d28d9", zorder=8)

    # Far-Left: Nav1.8 I-II Loop (410-643) amber ribbon
    nav_rib = np.array([[-43.5, -16], [-43.0, -45], [-42.5, -64], [-43.0, -82], [-39.0, -90]])
    draw_ribbon_coil(ax_a, nav_rib, "#d97706", "#fbbf24", lw=3.2, amp=1.2, waves=4.5, z_order=4)
    ax_a.text(-52.0, -38.0, "Nav1.8\nI–II Loop\n(410–643)", ha="center", va="center", fontsize=5.9, fontweight="bold", color="#b45309", zorder=8)

    # Far-Right: Cav1.3 C-IDR (1637-2035) teal ribbon
    cav_rib = np.array([[43.5, -16], [43.0, -45], [42.5, -64], [43.0, -82], [39.0, -90]])
    draw_ribbon_coil(ax_a, cav_rib, "#0d9488", "#2dd4bf", lw=3.2, amp=1.2, waves=4.5, z_order=4)
    ax_a.text(52.2, -38.0, "Cav1.3\nC-IDR\n(1637–2035)", ha="center", va="center", fontsize=5.9, fontweight="bold", color="#0f766e", zorder=8)

    # ---- LEFT CONTACTS: Nav1.8 I-II Loop <-> TRPM8 B/C (1-41) ----
    left_contacts = [
        (-48.5, "E622/E625", "R11/R14", "#ef4444", "#2563eb", "#1d4ed8", "sb", "−4.05 (pH-Inv.)"),
        (-63.5, "E599/D602", "R4/R7",   "#ef4444", "#2563eb", "#1d4ed8", "sb", "−3.89 (pH-Inv.)"),
        (-79.0, "R458/H460+", "E38/D40", "#06b6d4", "#ef4444", "#0891b2", "his", "−3.47→−3.54"),
    ]
    for zc, l_out, l_in, c_out, c_in, lcol, kind, elbl in left_contacts:
        x_out, x_in = -39.2, -20.8
        ax_a.plot([x_out, x_in], [zc, zc], ls=":", lw=1.5, color=lcol, zorder=5)
        if kind == "his":
            ax_a.add_patch(RegularPolygon((x_out, zc), 5, radius=2.1, fc="#06b6d4", ec="#164e63", lw=0.95, zorder=6))
        else:
            ax_a.add_patch(Circle((x_out, zc), 1.85, fc=c_out, ec="#0f172a", lw=0.8, zorder=6))
        ax_a.add_patch(Circle((x_in, zc), 1.85, fc=c_in, ec="#0f172a", lw=0.8, zorder=6))
        ax_a.text(-45.8, zc, l_out, ha="right", va="center", fontsize=5.75, fontweight="bold", color="#0e7490" if kind == "his" else "#991b1b")
        ax_a.text(-14.6, zc, l_in, ha="left", va="center", fontsize=5.75, fontweight="bold", color="#991b1b" if kind == "his" else "#1e3a8a")
        ax_a.text(-30.0, zc + 3.0, elbl, ha="center", va="bottom", fontsize=5.4, fontweight="bold", color=lcol)

    # ---- RIGHT CONTACTS: TRPM8 A/D (1-41) <-> Cav1.3 C-IDR ----
    right_contacts = [
        (-47.0, "F3",      "Y1852",       "#c084fc", "#c084fc", "#7c3aed", "pi", "−0.71 (π)"),
        (-59.5, "R11/R13", "E1673/E1675", "#2563eb", "#ef4444", "#1d4ed8", "sb", "−4.50 (pH-Inv.)"),
        (-72.0, "R14",     "D1676/D1677", "#2563eb", "#ef4444", "#1d4ed8", "sb", "ΔU = 0.00"),
    ]
    for zc, l_in, l_out, c_in, c_out, lcol, kind, elbl in right_contacts:
        x_in, x_out = 20.8, 39.2
        ax_a.plot([x_in, x_out], [zc, zc], ls=":", lw=1.5, color=lcol, zorder=5)
        if kind == "pi":
            ax_a.add_patch(RegularPolygon((x_in, zc), 6, radius=2.1, fc=c_in, ec="#581c87", lw=0.9, zorder=6))
            ax_a.add_patch(RegularPolygon((x_out, zc), 6, radius=2.1, fc=c_out, ec="#581c87", lw=0.9, zorder=6))
        else:
            ax_a.add_patch(Circle((x_in, zc), 1.85, fc=c_in, ec="#0f172a", lw=0.8, zorder=6))
            ax_a.add_patch(Circle((x_out, zc), 1.85, fc=c_out, ec="#0f172a", lw=0.8, zorder=6))
        ax_a.text(14.6, zc, l_in, ha="right", va="center", fontsize=5.75, fontweight="bold", color="#581c87" if kind == "pi" else "#1e3a8a")
        ax_a.text(45.5, zc, l_out, ha="left", va="center", fontsize=5.75, fontweight="bold", color="#581c87" if kind == "pi" else "#991b1b")
        ax_a.text(30.0, zc + 3.0, elbl, ha="center", va="bottom", fontsize=5.4, fontweight="bold", color=lcol)

    # Cav1.3 1684-1804 (11.6% His) Proton Rheostat Pentagon right beneath 1673-EEEDD!
    ax_a.add_patch(RegularPolygon((41.5, -83.0), 5, radius=2.1, fc="#06b6d4", ec="#164e63", lw=0.95, zorder=6))
    ax_a.text(45.5, -83.0, "H1684/88+\n(11.6% His)", ha="left", va="center", fontsize=5.65, fontweight="bold", color="#0e7490")

    # Crisp Vector Center-Column Mechanism Key (zero overlap with inner residue labels!)
    ax_a.add_patch(FancyBboxPatch((-5.5, -75.8), 11.0, 24.2, boxstyle="round,pad=0.35,rounding_size=1.4",
                                  fc="white", ec="#94a3b8", lw=0.75, alpha=0.96, zorder=8))
    ax_a.text(0, -53.8, "pH KEY", ha="center", va="center", fontsize=5.3, fontweight="bold", color="#334155", zorder=9)
    ax_a.plot([-4.0, 4.0], [-57.2, -57.2], ls=":", lw=1.7, color="#1d4ed8", zorder=9)
    ax_a.text(0, -61.8, "pH-Inv.\n(pH 7.3)", ha="center", va="center", fontsize=5.0, fontweight="bold", color="#1e3a8a", zorder=9)
    ax_a.add_patch(RegularPolygon((0, -67.8), 5, radius=1.65, fc="#06b6d4", ec="#164e63", lw=0.8, zorder=9))
    ax_a.text(0, -72.6, "His Tuner\n(7.3→6.9)", ha="center", va="center", fontsize=5.0, fontweight="bold", color="#0e7490", zorder=9)

    # Hub Kp summary pills & bottom curved Scaffold-Scaffold His-Tuned Lock connecting Nav1.8 <-> Cav1.3!
    ax_a.text(-40.5, -95.5, "−x Nav1.8 Hub: Kp = 4.50→4.59×", ha="center", va="center", fontsize=5.7, fontweight="bold", color="#92400e",
              bbox=dict(boxstyle="round,pad=0.18", fc="#fef3c7", ec="#f59e0b", lw=0.75), zorder=9)
    ax_a.text(40.5, -95.5, "+x Cav1.3 Hub: Kp = 6.89→7.09×", ha="center", va="center", fontsize=5.7, fontweight="bold", color="#115e59",
              bbox=dict(boxstyle="round,pad=0.18", fc="#ccfbf1", ec="#0d9488", lw=0.75), zorder=9)

    ax_a.annotate("", xy=(35.0, -86.5), xytext=(-35.0, -86.5),
                  arrowprops=dict(arrowstyle="<->", lw=1.25, ls="--", color="#0891b2", connectionstyle="arc3,rad=0.20"), zorder=5)
    ax_a.text(0, -103.3, "Cav1.3(EEEDD) ↔ Nav1.8(RRHRI) His-Tuned Scaffold Lock: −4.68 → −4.85 kJ/mol (+46% His×Asp at pH 6.88)",
              ha="center", va="center", fontsize=5.55, fontweight="bold", color="#0e7490",
              bbox=dict(boxstyle="round,pad=0.18", fc="#ecfeff", ec="#06b6d4", lw=0.75), zorder=9)

    # ---- SEPARATE BOTTOM BOX: PKA/PKC KINASE OFF-SWITCH (NOT A pH MECHANISM!) ----
    ax_a.text(0, -112.5, "OFF-STATE: PKA/PKC Kinase Ejection Switch (37 °C, Resting pH 7.30 — NOT pH-Driven!)",
              ha="center", va="center", fontsize=6.7, fontweight="bold", color="#9f1239",
              bbox=dict(boxstyle="round,pad=0.20", fc="white", ec="#e11d48", lw=0.85), zorder=10)

    # Mini cartoon showing phospho-TRPM8 (-72e) repelling both phosphorylated scaffolds!
    tm_channel_box(-55, -135, 23, 15, "#fef3c7", "#d97706", "Nav1.8 (6× pS)\nQ: −5 → −17", txt_col="#92400e", fs=6.0)
    tm_channel_box(-17, -136, 34, 17, "#be123c", "#fde047", "Phospho-TRPM8 (9× pS/pT)\nS9, T17–T32 (−72e/Tetramer)", txt_col="white", fs=6.0)
    tm_channel_box(32, -135, 23, 15, "#ccfbf1", "#0d9488", "Cav1.2/1.3 (pS)\n1673-EEEDD", txt_col="#115e59", fs=6.0)

    ax_a.annotate("", xy=(-31.0, -127.5), xytext=(-17.8, -127.5), arrowprops=dict(arrowstyle="<->", lw=1.6, color="#be123c"), zorder=8)
    ax_a.annotate("", xy=(31.0, -127.5), xytext=(17.8, -127.5), arrowprops=dict(arrowstyle="<->", lw=1.6, color="#be123c"), zorder=8)
    ax_a.text(-24.4, -122.5, "+2.19\nRepel!", ha="center", va="center", fontsize=5.6, fontweight="bold", color="#be123c")
    ax_a.text(24.4, -122.5, "+2.19\nRepel!", ha="center", va="center", fontsize=5.6, fontweight="bold", color="#be123c")

    ax_a.text(-7.5, -142.5, "Dianionic pS/pT repulsion (pKa2 = 6.1) peaks at resting pH 7.30 → Ejects TRPM8 3.4–4.2× (Kp → 1.55–1.73×)",
              ha="center", va="center", fontsize=5.55, fontweight="bold", color="#9f1239")

    # 10 A (1.0 nm) scale bar cleanly on bottom-right
    ax_a.plot([46, 56], [-143.5, -143.5], color="#0f172a", lw=2.4)
    ax_a.text(51, -141.2, "10 Å (1 nm)", ha="center", va="bottom", fontsize=6.0, fontweight="bold", color="#0f172a")

    ax_a.set_xlabel("Lateral Interface Coordinate x (Å; −x = Nav1.8 Side, 0 = TRPM8, +x = Cav1.3 Side)", fontsize=8.0, fontweight="bold")
    ax_a.set_ylabel("Submembrane Depth z (Å; PM = 0 Å)", fontsize=8.0, fontweight="bold")
    ax_a.set_title("A  Anatomical Bilateral TRPM8 Interlock (pH-Invariant Anchors vs. His Tuner vs. Kinase OFF)", loc="left", fontsize=8.9, fontweight="bold", pad=8)

    # =========================================================================
    # PANEL B: 20x20 Chemical Contact Matrix #1 — TRPM8(1-20) x Cav1.3(1669-1688)
    # =========================================================================
    ax_b = fig.add_subplot(gs[0, 1])
    c_off = 1669 - 1637  # index 32 in cav13_seq (1669..1688 = 20 aa, covers 1673-EEEDD + 1684-His onset!)
    sub_b = U_c13_688[0:20, c_off:c_off+20]
    dots_b = [(i, j, "#22c55e") for i in (3, 6, 10, 12, 13) for j in (4, 5, 6, 7, 8)]  # R4/R7/R11/R13/R14 x 1673-EEEDD
    im_b = plot_20x20_matrix(
        ax_b, sub_b, m8_41[0:20], 1, set(), cav13_seq[c_off:c_off+20], 1669, set(),
        title="B  Hub 1: TRPM8(1–20) × Cav1.3(1669–1688) [pH 6.88]",
        ylabel="TRPM8 N-Tail Client (aa 1–20)",
        xlabel="Cav1.3 C-IDR: 1673-EEEDD + His-Sensor Onset",
        contact_dots=dots_b,
    )

    # =========================================================================
    # PANEL C: 20x20 Chemical Contact Matrix #2 — TRPM8(1-20) x Nav1.8(609-628)
    # =========================================================================
    ax_c = fig.add_subplot(gs[0, 2])
    n_off = 609 - 410  # 609..628 = 20 aa covering 622-EELEE-626!
    sub_c = U_n18_688[0:20, n_off:n_off+20]
    dots_c = [(i, j, "#22c55e") for i in (3, 6, 10, 12, 13) for j in (13, 14, 16, 17)]  # Arg x E622/E623/E625/E626
    plot_20x20_matrix(
        ax_c, sub_c, m8_41[0:20], 1, set(), nav18_seq[n_off:n_off+20], 609, set(),
        title="C  Hub 2: TRPM8(1–20) × Nav1.8(609–628) [pH 6.88]",
        ylabel="TRPM8 N-Tail Client (aa 1–20)",
        xlabel="Nav1.8 I–II Loop Acidic Pocket (622-EELEE)",
        contact_dots=dots_c,
    )
    cbar = fig.colorbar(im_b, ax=[ax_b, ax_c], fraction=0.022, pad=0.02)
    cbar.set_label("CALVADOS-2 Pairwise Potential $U_{ij}$ (kJ/mol; Blue=Attract, Red=Repel)", fontsize=7.6, fontweight="bold")

    # =========================================================================
    # PANEL D: 20x20 REPULSIVE CONTROL — PKA/PKC 9x pS/pT TRPM8(9-28) x Cav1.3(1669-1688)
    # =========================================================================
    ax_d = fig.add_subplot(gs[1, 1])
    sub_d = U_c13_off[8:28, c_off:c_off+20]  # residues 9..28 containing 6 pSer/pThr sites!
    plot_20x20_matrix(
        ax_d, sub_d, m8_41[8:28], 9, m8_phos, cav13_seq[c_off:c_off+20], 1669, set(),
        title="D  Repulsive Switch: PKA/PKC pS/pT TRPM8(9–28) × Cav1.3 [pH 7.30]",
        ylabel="Phospho-TRPM8 Belt (9–28; −2e pS/pT)",
        xlabel="Cav1.3 1673-EEEDD Wall → Crimson Repulsion (+2.19 kJ/mol)",
        contact_dots=None,
    )

    # =========================================================================
    # PANEL E: Fig 8D-Style Continuous pH Energy Titration + Client Kp(v=4) vs pH
    # =========================================================================
    gs_e = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=gs[1, 2], height_ratios=[1.05, 0.95], hspace=0.40)
    ax_e1 = fig.add_subplot(gs_e[0])
    ax_e2 = fig.add_subplot(gs_e[1])

    # E1: Residue-pair energy vs pH (5.5 -> 7.8)
    ax_e1.axvspan(6.88, 7.30, color="#dcfce7", alpha=0.80, zorder=0, label="Physiological C-Fiber (pH 6.88–7.30)")
    ax_e1.axvline(7.30, color="#15803d", ls="--", lw=1.0)
    ax_e1.axvline(6.88, color="#0284c7", ls="--", lw=1.0)
    ax_e1.axvline(6.50, color="#dc2626", ls=":", lw=0.95)
    ax_e1.axhline(0.0, color="#64748b", lw=0.8)

    ax_e1.plot(ph_grid, pair_arg_asp, "-", lw=2.0, color="#1d4ed8", label="Arg × Asp (−1.41 kJ/mol; pH-Invariant)")
    ax_e1.plot(ph_grid, pair_arg_tyr, "-", lw=1.7, color="#7c3aed", label="Arg × Tyr Cation–π (−0.71; pH-Invariant)")
    ax_e1.plot(ph_grid, pair_his_asp, "-", lw=2.2, color="#0891b2", label="His × Asp (pH 7.3→6.88: −0.37→−0.54)")
    ax_e1.plot(ph_grid, pair_his_arg, "--", lw=1.6, color="#d97706", label="His × Arg (Weakens +0.14 on Acidosis)")
    ax_e1.plot(ph_grid, pair_ps_asp,  "-", lw=2.0, color="#be123c", label="pSer × Asp Repulsion (pKa2=6.1 → +2.19)")

    ax_e1.text(7.09, 1.56, "Normal C-Fiber\n6.88–7.30", ha="center", va="center", fontsize=6.4, fontweight="bold", color="#166534")
    ax_e1.text(6.46, 2.18, "pH 6.50\nExtreme", ha="right", va="center", fontsize=6.0, color="#b91c1c")
    ax_e1.set_xlim(5.6, 7.75)
    ax_e1.set_ylim(-1.68, 2.65)
    ax_e1.set_ylabel("Pair $U_{ij}$ (kJ/mol)", fontsize=7.8, fontweight="bold")
    ax_e1.set_title("E  Amino-Acid Pair Energy & Client $K_p^{(v=4)}$ Across C-Fiber pH", loc="left", fontsize=9.0, fontweight="bold", pad=6)
    ax_e1.legend(loc="center left", bbox_to_anchor=(0.01, 0.56), fontsize=5.75, frameon=True, framealpha=0.94, ncol=2, handlelength=1.4, columnspacing=0.9)
    ax_e1.grid(True, alpha=0.22, lw=0.5)

    # E2: Tetrameric TRPM8 Client Kp(v=4) vs pH
    ax_e2.axvspan(6.88, 7.30, color="#dcfce7", alpha=0.80, zorder=0)
    ax_e2.axvline(7.30, color="#15803d", ls="--", lw=1.0)
    ax_e2.axvline(6.88, color="#0284c7", ls="--", lw=1.0)
    ax_e2.axvline(6.50, color="#dc2626", ls=":", lw=0.95)
    ax_e2.axhline(1.0, color="#64748b", ls=":", lw=0.8)

    ax_e2.plot(ph_grid, kp_osmo_c13, "-", lw=2.1, color="#0f766e", label="18 °C Osmo (0.51 µM Ca²⁺): Cav1.3 (7.05→7.09×)")
    ax_e2.plot(ph_grid, kp_osmo_c12, "-", lw=1.9, color="#0284c7", label="18 °C Osmo (0.51 µM Ca²⁺): Cav1.2 (5.17→5.29×)")
    ax_e2.plot(ph_grid, kp_osmo_n18, "-", lw=1.9, color="#d97706", label="18 °C Osmo (0.51 µM Ca²⁺): Nav1.8 (4.50→4.59×)")
    ax_e2.plot(ph_grid, kp_warm_c13, "--", lw=1.7, color="#7c3aed", label="33 °C Warm Rest→Burst: Cav1.3 (4.4→5.6×)")

    ax_e2.set_xlim(5.6, 7.75)
    ax_e2.set_ylim(0.5, 9.6)
    ax_e2.set_xlabel("Cytosolic pH$_i$ (Resting C-Fiber 7.30 → Burst Peak 6.88)", fontsize=8.0, fontweight="bold")
    ax_e2.set_ylabel("Tetrameric Client $K_p^{(v=4)}$", fontsize=7.8, fontweight="bold")
    ax_e2.legend(loc="lower left", fontsize=5.8, frameon=True, framealpha=0.94, ncol=1)
    ax_e2.grid(True, alpha=0.22, lw=0.5)

    for dst in [
        OUT_DIR / "Fig_TRPM8_Cav13_Nav18_Ribbon_AA_Interaction_and_pH_Switch.png",
        ART_DIR / "Fig_TRPM8_Cav13_Nav18_Ribbon_AA_Interaction_and_pH_Switch.png",
        REPO_OUT / "fig_trpm8_cav13_nav18_ribbon_aa_interaction_and_ph_switch.png",
        ROOT_OUT / "fig_trpm8_cav13_nav18_ribbon_aa_interaction_and_ph_switch.png",
    ]:
        fig.savefig(dst, dpi=350, bbox_inches="tight", facecolor="white")
    for dst_pdf in [
        OUT_DIR / "Fig_TRPM8_Cav13_Nav18_Ribbon_AA_Interaction_and_pH_Switch.pdf",
        REPO_OUT / "fig_trpm8_cav13_nav18_ribbon_aa_interaction_and_ph_switch.pdf",
        ROOT_OUT / "fig_trpm8_cav13_nav18_ribbon_aa_interaction_and_ph_switch.pdf",
    ]:
        fig.savefig(dst_pdf, dpi=350, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("SUCCESS: Rendered 350-DPI PKA-PDE style Ribbon AA Interaction & pH-Switch Plate!")


if __name__ == "__main__":
    main()
