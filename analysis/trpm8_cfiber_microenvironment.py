#!/usr/bin/env -S uv run
# /// script
# requires-python = ">=3.11"
# dependencies = [
#   "numpy>=1.26",
#   "scipy>=1.12",
#   "matplotlib>=3.8",
#   "pandas>=2.2",
# ]
# ///
"""
Biophysical & Compartmental Microenvironment Model of Peripheral Unmyelinated C-Fibers:
Healthy Neuro-Cutaneous / Corneal Unit vs. Neuropathic Breakdown (Figure 9).

Models:
  1. Cylindrical C-fiber scaling laws: surface-to-volume ratio S/V = 4/d, attoliter cytosolic
     shell volume around terminal mitochondria, and semi-infinite cable input resistance R_in ~ d^(-3/2)
     showing single-channel TRPM8 voltage leverage (3-10 channels -> 15-25 mV depolarization).
  2. Extended 7-state C-fiber microenvironment ODE coupling Equations 5-7 to:
       - Restricted 20 nm keratinocyte/Remak periaxonal cleft [K+]_sp accumulation & clearance
       - Intra-axonal [Na+]_i accumulation, electrogenic Na+/K+-ATPase (ouabain/lactate-sensitive;
         Pierau et al., 1974; Tigerholm et al., 2014; Beirowski et al., 2014; Babetto et al., 2020),
         Na+-gradient-dependent NHE1 H+ extrusion, and reverse-mode NCX Ca2+ import.
  3. Progressive 4-stage C-fiber pathology trajectory (Healthy -> Barrier/De-Ensheathment ->
     Early Remak/Pump Irritable Dysesthesia -> Pre-Degenerative Mitochondrial Axonal Swellings;
     Lauria et al., 2003; Ebenezer et al., 2007) and subtype-selective vulnerability of tonically
     active TRPM8+ complex endings vs. quiescent TRPV1+ C-fibers (Alamri, Brock, et al., 2019).
"""
from __future__ import annotations

import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from scipy.signal import find_peaks
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import gridspec
from matplotlib.patches import FancyBboxPatch, Ellipse, Rectangle


OUT_DIR = Path(__file__).resolve().parent / "outputs"


def sigmoid(x: float) -> float:
    return float(1.0 / (1.0 + np.exp(-np.clip(x, -40.0, 40.0))))


def simulate_cfiber_microenv(
    temp_c: float = 29.0,
    d_osm_surf: float = 55.8,      # Baseline 50% RH equivalent at S_SC = 0.998
    s_sc: float = 0.998,           # Effective SC + SG2 + keratinocyte sleeve shielding
    psi_m: float = 1.0,            # Mitochondrial inner membrane potential (Remak lactate-supported)
    h_coupling: float = 1.0,       # TMBIM5-MICU1 H+ coupling (0.45 in diabetic stress, Table 4)
    pump_scale: float = 1.0,       # Na+/K+-ATPase & Remak/keratinocyte K+ clearance (1.0 = healthy)
    cleft_nm: float = 22.0,        # Width of keratinocyte/Remak periaxonal cleft (nm)
    is_trpv1_silent: bool = False, # Quiescent TRPV1+ polymodal C-fiber comparator
    mcu_scale: float = 1.0,        # 0.03 = nociceptor MCU KO (George et al., 2022)
    fast_grid: bool = False,
    t_end: float = 420.0,
) -> dict:
    """
    Integrate 7-state C-fiber varicosity + periaxonal cleft ODE anchored 1:1 to Equations 5-7 & Table 4:
      y = [V (mV), ca (uM), cm (a.u.), dh (nM), s_pH, K_sp (mM), Na_i (mM)]
    Stimulus window t in [60, 360] s.
    """
    leak_mult = (1.0 - s_sc) / 0.002
    d_osm_eff = d_osm_surf * leak_mult
    v_cleft_rel = max(0.35, cleft_nm / 22.0)
    H0_nM = 50.12

    def rhs(t: float, y: np.ndarray) -> np.ndarray:
        V, ca, cm, dh, s, K_sp, Na_i = y
        ca = max(0.04, ca)
        cm = max(0.0, cm)
        dh = max(0.0, dh)
        s = np.clip(s, 0.01, 1.0)
        K_pos = float(np.clip(K_sp, 4.2, 14.0))
        Na_pos = float(np.clip(Na_i, 10.0, 38.0))

        on = 60.0 <= t <= 360.0
        T_now = temp_c if on else 33.0
        Osm_now = d_osm_eff if on else 0.0

        # Nernst shift of leak/K+ equilibrium from 20 nm periaxonal cleft [K+]_sp (baseline 4.5 mM -> -52 mV)
        # Healthy glial/keratinocyte clearance holds K_sp <= 5.2 mM; Remak/pump failure lets K_sp climb to 8-11 mM
        dE_K = 26.4 * np.log(K_pos / 4.5)
        E_L_base = -61.0 if is_trpv1_silent else -52.0
        E_L_eff = E_L_base + 0.65 * max(0.0, dE_K - 3.6)

        # Electrogenic Na+/K+-ATPase (Pierau et al., 1974; Tigerholm et al., 2014)
        act_Na = (Na_pos ** 1.5) / (Na_pos ** 1.5 + 11.0 ** 1.5)
        act_K = K_pos / (K_pos + 1.5)
        J_pump = pump_scale * 0.48 * act_Na * act_K
        J_pump_rest = 0.48 * 0.5 * (4.5 / 6.0)
        I_pump = 0.90 * (1.0 - pump_scale) * (-1.0) + 0.25 * (J_pump - pump_scale * J_pump_rest)

        # TRPM8 conductance (absent in TRPV1-only polymodal C-fiber)
        if is_trpv1_silent:
            I_M8 = 0.0
        else:
            vh = 2.0 + 5.0 * (T_now - 25.0) - 0.72 * Osm_now
            ps = sigmoid((V - vh) / 13.0)
            I_M8 = 1.85 * (ps * s) * (V - 0.0)

        E_Na_eff = 55.0 - 14.0 * np.log(Na_pos / 11.0)
        m_nav = sigmoid((V + 34.0) / 3.2) * (1.0 - 0.76 * sigmoid((V + 16.0) / 3.5))
        I_Nav = 0.27 * m_nav * (V - E_Na_eff)

        m_cal = sigmoid((V + 27.0) / 3.2) / (1.0 + (ca / 0.65) ** 2)
        I_CaL = 0.20 * m_cal * (V - 60.0)

        k_rate = 1.35
        I_L = (0.95 + 0.16 * (ca**2 / (ca**2 + 0.45**2))) * (V - E_L_eff)
        dV = -k_rate * (I_M8 + I_Nav + I_CaL + I_L + I_pump) / 1.4

        # Exact Ca2+ fluxes + reverse-mode axonal NCX when intra-axonal [Na+]_i > 16.5 mM
        Jin_m8 = 0.0040 * max(0.0, -I_M8)
        Jin_cal = 0.0260 * max(0.0, -I_CaL)
        J_ncx_rev = 0.026 * max(0.0, (Na_pos - 16.5) / 8.0) * sigmoid((V + 42.0) / 6.0)
        J_pmca = 0.34 * (0.65 + 0.35 * pump_scale) * (ca - 0.095)
        J_mcu = mcu_scale * psi_m * 0.50 * (ca**5 / (ca**5 + 0.30**5))
        J_mout = 0.075 * cm

        dca = k_rate * (Jin_m8 + Jin_cal + J_ncx_rev - J_pmca - J_mcu + J_mout)
        dcm = k_rate * (J_mcu - J_mout)

        na_grad = np.clip((145.0 - Na_pos) / (145.0 - 11.0), 0.50, 1.0) * (0.55 + 0.45 * pump_scale)
        tau_H_eff = 11.0 / na_grad
        ddh = k_rate * (16.5 * h_coupling * J_mcu - dh / tau_H_eff)
        s_inf = 1.0 / (1.0 + ((H0_nM + dh) / 74.0) ** 8)
        ds = k_rate * (s_inf - s) / 9.0

        # 20 nm periaxonal cleft [K+]_sp (mM): strong glial+axonal pump clearance when pump_scale=1.0
        J_K_out = 0.018 * max(0.0, I_L - 8.5) / v_cleft_rel
        J_K_clear = (0.08 + 0.62 * (pump_scale ** 2.2)) * (K_pos - 4.5) / v_cleft_rel
        dK_sp = J_K_out - J_K_clear

        # Intra-axonal [Na+]_i (mM): ~11-12.5 mM healthy, rising to ~19-24 mM when pump_scale drops
        J_Na_in = 0.180 + 0.0085 * (max(0.0, -I_Nav) + 0.25 * max(0.0, -I_M8))
        dNa_i = J_Na_in - 1.00 * J_pump - 0.022 * (Na_pos - 11.0)

        return np.array([dV, dca, dcm, ddh, ds, dK_sp, dNa_i])

    y0 = np.array([-58.0 if is_trpv1_silent else -48.0, 0.10, 0.0, 0.1, 0.98, 4.5, 11.0])
    sol = solve_ivp(
        rhs,
        (0.0, t_end),
        y0,
        method="BDF" if fast_grid else "Radau",
        t_eval=np.linspace(0.0, t_end, 420 if fast_grid else 2400),
        rtol=1e-4 if fast_grid else 1e-6,
        atol=1e-6 if fast_grid else 1e-8,
    )

    t = sol.t
    V, c_uM, cm, dH, _, K_sp, Na_i = sol.y
    c_nM = c_uM * 1000.0
    pH = -np.log10((H0_nM + np.maximum(0.0, dH)) * 1e-9)

    mask_stim = (t >= 60.0) & (t <= 360.0)
    ca_win = c_nM[mask_stim]
    peaks, _ = find_peaks(ca_win, prominence=60.0, distance=50 if not fast_grid else 10)
    tail_amp = float(np.max(ca_win[len(ca_win) // 3 :]) - np.min(ca_win[len(ca_win) // 3 :])) if len(peaks) >= 2 else 0.0

    mean_cm = float(np.mean(cm[mask_stim]))
    max_Na = float(np.max(Na_i[mask_stim]))
    swelling_um = 1.0 + 0.165 * max(0.0, mean_cm - 3.65) + 0.038 * max(0.0, max_Na - 13.5)

    return {
        "t": t,
        "V": V,
        "c_nM": c_nM,
        "cm": cm,
        "pH": pH,
        "K_sp": K_sp,
        "Na_i": Na_i,
        "n_bursts": int(len(peaks)),
        "peak_ca_nM": round(float(np.max(ca_win)), 1),
        "tail_amp_nM": round(tail_amp, 1),
        "min_pH": round(float(np.min(pH[mask_stim])), 2),
        "mean_cm": round(mean_cm, 2),
        "peak_K_sp_mM": round(float(np.max(K_sp[mask_stim])), 2),
        "peak_Na_i_mM": round(max_Na, 1),
        "pred_varicosity_um": round(swelling_um, 2),
    }


def style_axis(ax):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color("#334155")
    ax.spines["bottom"].set_color("#334155")
    ax.tick_params(colors="#1e293b", labelsize=8.0)
    ax.grid(True, linestyle="--", linewidth=0.5, alpha=0.28, color="#94a3b8")


def draw_panel_a_schematic(ax):
    """Original side-by-side vector ultrastructure of Healthy vs. Diseased C-Fiber Microenvironment."""
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 100)
    ax.axis("off")

    # Left card: Healthy C-Fiber Neuro-Cutaneous Unit
    ax.add_patch(FancyBboxPatch((0.8, 2.0), 47.4, 91.0, boxstyle="round,pad=0.5,rounding_size=2.2",
                                facecolor="#f0fdf4", edgecolor="#16a34a", lw=1.6))
    ax.text(24.5, 89.2, "Healthy C-Fiber Unit", ha="center", va="center", fontsize=8.5, fontweight="bold",
            color="white", bbox=dict(boxstyle="round,pad=0.28", facecolor="#15803d", edgecolor="none"))

    # SG2 tight junction bar
    ax.plot([3.0, 46.0], [79.5, 79.5], color="#0284c7", lw=2.2, ls="-")
    ax.text(24.5, 82.2, "SG2 Claudin-1/4 Seal (99.8% Shield)", ha="center", va="center", fontsize=6.7, fontweight="bold", color="#0369a1")

    # Keratinocyte tunnel sleeve (65% ensheathed; Erbacher 2024)
    ax.add_patch(FancyBboxPatch((4.5, 43.0), 40.0, 33.0, boxstyle="round,pad=0.3,rounding_size=2.0",
                                facecolor="#dcfce7", edgecolor="#15803d", lw=1.1))
    ax.text(24.5, 71.8, "Keratinocyte Tunnel (~65%)", ha="center", va="center", fontsize=6.2, fontweight="bold", color="#14532d")
    ax.text(24.5, 66.8, "20 nm Cleft • AQP3/TAUT • Cx43", ha="center", va="center", fontsize=5.9, color="#166534")

    # Healthy C-fiber 0.25 um shaft + 1.0 um varicosity with healthy mitochondrion
    ax.add_patch(Rectangle((21.8, 12.0), 5.4, 34.0, facecolor="#fef9c3", edgecolor="#ca8a04", lw=1.2))
    ax.add_patch(Ellipse((24.5, 53.2), 18.0, 16.5, facecolor="#fef9c3", edgecolor="#ca8a04", lw=1.5))
    ax.add_patch(Ellipse((24.5, 53.2), 12.6, 10.8, facecolor="#bbf7d0", edgecolor="#15803d", lw=1.2))
    ax.text(24.5, 53.2, "Mito ΔΨm=1.0\n<0.1 fL Shell\nH⁺ Reset OK", ha="center", va="center", fontsize=5.6, fontweight="bold", color="#14532d")

    # Dermal Remak Schwann sheath at bottom
    ax.add_patch(FancyBboxPatch((5.5, 7.0), 38.0, 27.0, boxstyle="round,pad=0.3,rounding_size=1.8",
                                facecolor="#e0f2fe", edgecolor="#0284c7", lw=1.1))
    ax.text(24.5, 29.0, "Remak Schwann Bundle (Dermis)", ha="center", va="center", fontsize=6.3, fontweight="bold", color="#075985")
    ax.text(24.5, 19.5, "LKB1 Lactate Shuttle → ATP\nNa⁺/K⁺ Pump Clears Cleft K⁺", ha="center", va="center", fontsize=5.9, color="#0c4a6e")

    # Right card: Diseased C-Fiber (DPN / SFN / CIPN / Dry Eye)
    ax.add_patch(FancyBboxPatch((51.8, 2.0), 47.4, 91.0, boxstyle="round,pad=0.5,rounding_size=2.2",
                                facecolor="#fef2f2", edgecolor="#dc2626", lw=1.6))
    ax.text(75.5, 89.2, "Diseased C-Fiber (SFN / DPN)", ha="center", va="center", fontsize=8.3, fontweight="bold",
            color="white", bbox=dict(boxstyle="round,pad=0.28", facecolor="#b91c1c", edgecolor="none"))

    # Broken SG2 seal
    ax.plot([54.0, 70.0], [79.5, 79.5], color="#dc2626", lw=2.0, ls="--")
    ax.plot([81.0, 97.0], [79.5, 79.5], color="#dc2626", lw=2.0, ls="--")
    ax.text(75.5, 82.2, "Pruning Loss & +280 mOsm Breach", ha="center", va="center", fontsize=6.4, fontweight="bold", color="#991b1b")

    # Disrupted keratinocyte cleft + ectopic tip
    ax.add_patch(FancyBboxPatch((55.5, 43.0), 40.0, 33.0, boxstyle="round,pad=0.3,rounding_size=2.0",
                                facecolor="#fee2e2", edgecolor="#dc2626", lw=1.1, ls="--"))
    ax.text(75.5, 71.8, "De-Ensheathed Cleft & ATP/IL-6", ha="center", va="center", fontsize=6.1, fontweight="bold", color="#7f1d1d")

    # Swollen >1.5 um dystrophic axonal swelling (Lauria 2003; Ebenezer 2007)
    ax.add_patch(Rectangle((72.8, 12.0), 5.4, 31.0, facecolor="#fed7aa", edgecolor="#c2410c", lw=1.2))
    ax.add_patch(Ellipse((75.5, 55.2), 27.5, 22.0, facecolor="#fecaca", edgecolor="#b91c1c", lw=1.8))
    ax.add_patch(Ellipse((70.5, 57.5), 7.4, 6.6, facecolor="#fca5a5", edgecolor="#991b1b", lw=1.1))
    ax.add_patch(Ellipse((80.5, 57.5), 7.4, 6.6, facecolor="#fca5a5", edgecolor="#991b1b", lw=1.1))
    ax.text(75.5, 51.2, "Axonal Swelling (>1.5 µm)\nH⁺ Brake Lost • Matrix Ca²⁺↑", ha="center", va="center",
            fontsize=5.6, fontweight="bold", color="#7f1d1d",
            bbox=dict(boxstyle="round,pad=0.14", facecolor="#fff1f2", edgecolor="none", alpha=0.88))

    # Diseased Remak Schwannopathy
    ax.add_patch(FancyBboxPatch((57.0, 7.0), 37.0, 27.0, boxstyle="round,pad=0.3,rounding_size=1.8",
                                facecolor="#ffedd5", edgecolor="#ea580c", lw=1.1, ls="--"))
    ax.text(75.5, 29.0, "Remak Schwannopathy", ha="center", va="center", fontsize=6.6, fontweight="bold", color="#9a3412")
    ax.text(75.5, 19.5, "Lactate Deficit • [K⁺]sp↑\n[Na⁺]i↑ → NCX Rev & NHE1 Slow", ha="center", va="center", fontsize=6.0, color="#7c2d12")

    ax.set_title("A   Neuro-Cutaneous C-Fiber Unit: Healthy vs. Neuropathic", loc="left", fontsize=8.9, fontweight="bold", color="#0f172a", pad=4)


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    # 1. Run canonical C-fiber microenvironment regimes (29 °C mild cool-dry, +55.8 mOsm baseline)
    regimes = {
        "Healthy_Ensheathed": simulate_cfiber_microenv(temp_c=29.0, d_osm_surf=55.8, s_sc=0.998, psi_m=1.0, h_coupling=1.0, pump_scale=1.0),
        "Barrier_Breach_Only": simulate_cfiber_microenv(temp_c=29.0, d_osm_surf=55.8, s_sc=0.9968, psi_m=1.0, h_coupling=1.0, pump_scale=1.0),
        "Early_Remak_Irritable": simulate_cfiber_microenv(temp_c=29.0, d_osm_surf=55.8, s_sc=0.9974, psi_m=0.85, h_coupling=0.45, pump_scale=0.58),
        "Severe_Swelling_DPN": simulate_cfiber_microenv(temp_c=29.0, d_osm_surf=55.8, s_sc=0.9965, psi_m=0.82, h_coupling=0.32, pump_scale=0.40),
        "Ouabain_Pump_Block": simulate_cfiber_microenv(temp_c=29.0, d_osm_surf=55.8, s_sc=0.998, psi_m=0.92, h_coupling=0.75, pump_scale=0.35),
        # Subtype vulnerability at resting corneal/skin 32 °C under diabetic Remak/barrier stress (Table 4 anchor)
        "Diabetic_TRPM8_CFiber": simulate_cfiber_microenv(temp_c=32.0, d_osm_surf=65.0, s_sc=0.9968, psi_m=0.85, h_coupling=0.42, pump_scale=0.55, is_trpv1_silent=False),
        "Diabetic_TRPV1_CFiber": simulate_cfiber_microenv(temp_c=32.0, d_osm_surf=65.0, s_sc=0.9968, psi_m=0.85, h_coupling=0.42, pump_scale=0.55, is_trpv1_silent=True),
        "Diabetic_TRPM8_MCUKO": simulate_cfiber_microenv(temp_c=32.0, d_osm_surf=65.0, s_sc=0.9968, psi_m=0.85, h_coupling=0.42, pump_scale=0.55, mcu_scale=0.03),
        "Diabetic_TRPM8_LactateRescue": simulate_cfiber_microenv(temp_c=32.0, d_osm_surf=65.0, s_sc=0.9978, psi_m=1.0, h_coupling=0.95, pump_scale=0.95),
    }

    summary_rows = []
    for name, r in regimes.items():
        summary_rows.append({
            "regime": name,
            "n_bursts": r["n_bursts"],
            "peak_ca_nM": r["peak_ca_nM"],
            "tail_amp_nM": r["tail_amp_nM"],
            "min_pH": r["min_pH"],
            "mean_cm": r["mean_cm"],
            "peak_K_sp_mM": r["peak_K_sp_mM"],
            "peak_Na_i_mM": r["peak_Na_i_mM"],
            "pred_varicosity_um": r["pred_varicosity_um"],
        })
        print(f"{name:<28} | bursts={r['n_bursts']} | Ca_pk={r['peak_ca_nM']:>5.1f} nM | pH_min={r['min_pH']:.2f} | "
              f"cm={r['mean_cm']:.2f} | K_sp={r['peak_K_sp_mM']:.2f} mM | Na_i={r['peak_Na_i_mM']:.1f} mM | d_var={r['pred_varicosity_um']:.2f} um")

    df = pd.DataFrame(summary_rows)
    df.to_csv(OUT_DIR / "cfiber_microenvironment_metrics.csv", index=False)
    (OUT_DIR / "cfiber_microenvironment_metrics.json").write_text(json.dumps(summary_rows, indent=2))

    # ==================== BUILD FIGURE 9 ====================
    plt.rcParams["font.family"] = "DejaVu Sans"
    fig = plt.figure(figsize=(15.4, 10.9), dpi=220, facecolor="white")
    gs = gridspec.GridSpec(
        2, 3, hspace=0.42, wspace=0.36,
        left=0.06, right=0.965, top=0.905, bottom=0.08,
    )

    # Panel A: Schematic
    axA = fig.add_subplot(gs[0, 0])
    draw_panel_a_schematic(axA)

    # Panel B: Cylindrical C-Fiber Scaling Laws (R_in & S/V vs Axon Diameter)
    axB = fig.add_subplot(gs[0, 1])
    style_axis(axB)
    d_um = np.geomspace(0.15, 25.0, 240)
    # Semi-infinite cable input resistance: R_in = (1/pi) * sqrt(R_m * R_i) * d^(-3/2)
    # Using mammalian C-fiber R_m = 12,000 Ohm*cm^2, R_i = 150 Ohm*cm -> R_in(Gohm) = 0.428 * (d_um)^(-1.5)
    R_in_gohm = 0.428 * (d_um ** -1.5)
    # Voltage deflection (mV) from opening just 8 TRPM8 channels (65 pS, Po=0.18 -> 93.6 pS, driving force 45 mV -> 4.21 pA)
    dV_5ch_mV = np.minimum(42.0, 4.21 * R_in_gohm)
    sv_ratio = 4.0 / d_um

    axB.axvspan(0.18, 0.55, color="#dcfce7", alpha=0.55, zorder=0)
    axB.plot(d_um, R_in_gohm, color="#0284c7", lw=2.3, label="Cable Input Resistance Rᵢₙ (GΩ)")
    axB.set_xscale("log")
    axB.set_yscale("log")
    axB.set_xlim(0.15, 25.0)
    axB.set_ylim(0.002, 12.0)
    axB.set_xlabel("Axon / Compartment Diameter d (µm)", fontsize=8.5, fontweight="bold", color="#1e293b")
    axB.set_ylabel("Input Resistance Rᵢₙ (GΩ)", fontsize=8.5, fontweight="bold", color="#0369a1")

    axB2 = axB.twinx()
    axB2.spines["top"].set_visible(False)
    axB2.spines["right"].set_color("#7c3aed")
    axB2.tick_params(axis="y", colors="#6d28d9", labelsize=8.0)
    axB2.plot(d_um, dV_5ch_mV, color="#7c3aed", lw=2.1, ls="--", label="ΔVₘ from 8 Open TRPM8 Channels (mV)")
    axB2.set_ylabel("8-Channel TRPM8 ΔVₘ (mV)", fontsize=8.3, fontweight="bold", color="#6d28d9")
    axB2.set_ylim(0, 46)

    axB.text(0.32, 6.2, "C-Fiber Shaft\n(0.2–0.5 µm)\nRᵢₙ = 1.2–4.8 GΩ", ha="center", va="center",
             fontsize=6.5, fontweight="bold", color="#14532d",
             bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor="#86efac", alpha=0.94))
    axB.annotate("DRG Soma\n(25 µm, 3.4 MΩ)", xy=(22.0, 0.0036), xytext=(4.2, 0.007),
                 ha="center", fontsize=6.5, fontweight="bold", color="#334155",
                 bbox=dict(boxstyle="round,pad=0.14", facecolor="white", edgecolor="#cbd5e1", alpha=0.92),
                 arrowprops=dict(arrowstyle="->", color="#475569", lw=1.0))
    axB.set_title("B   Attoliter C-Fiber Geometry Amplifies Rᵢₙ & ΔVₘ", loc="left", fontsize=8.9, fontweight="bold", color="#0f172a", pad=7)

    # Panel C: Periaxonal 20 nm Cleft [K+]_sp & Intra-Axonal [Na+]_i Dynamics (Healthy vs. Pump/Remak Deficit)
    axC = fig.add_subplot(gs[0, 2])
    style_axis(axC)
    r_ok = regimes["Healthy_Ensheathed"]
    r_pump = regimes["Ouabain_Pump_Block"]
    r_dpn = regimes["Early_Remak_Irritable"]
    t_min = r_ok["t"] / 60.0

    axC.axvspan(1.0, 6.0, color="#f1f5f9", alpha=0.75, zorder=0)
    axC.plot(t_min, r_ok["K_sp"], color="#16a34a", lw=2.0, label="Healthy Cleft [K⁺]sp (Pump & Remak 1.0×)")
    axC.plot(t_min, r_dpn["K_sp"], color="#ea580c", lw=2.0, label="Remak / Pump Deficit [K⁺]sp (0.58×)")
    axC.plot(t_min, r_pump["K_sp"], color="#dc2626", lw=1.9, ls="--", label="Ouabain / Pump Block [K⁺]sp (0.35×)")

    axC2 = axC.twinx()
    axC2.spines["top"].set_visible(False)
    axC2.spines["right"].set_color("#0369a1")
    axC2.tick_params(axis="y", colors="#0369a1", labelsize=7.9)
    axC2.plot(t_min, r_ok["Na_i"], color="#0284c7", lw=1.4, ls=":", label="Healthy [Na⁺]ᵢ")
    axC2.plot(t_min, r_pump["Na_i"], color="#0369a1", lw=1.7, ls="-.", label="Pump-Blocked [Na⁺]ᵢ")
    axC2.set_ylabel("Intra-Axonal [Na⁺]ᵢ (mM)", fontsize=8.2, fontweight="bold", color="#0369a1")
    axC2.set_ylim(10.0, 25.5)
    axC2.legend(loc="upper right", fontsize=6.1, frameon=True, facecolor="white", edgecolor="#bae6fd")

    axC.set_xlim(0, 7.0)
    axC.set_ylim(4.3, 8.8)
    axC.set_xlabel("Time (min; Stimulus 1–6 min)", fontsize=8.4, fontweight="bold", color="#1e293b")
    axC.set_ylabel("20 nm Periaxonal Cleft [K⁺]sp (mM)", fontsize=8.4, fontweight="bold", color="#0f172a")
    axC.set_title("C   20 nm Cleft [K⁺]sp & [Na⁺]ᵢ Under Pump/Glial Stress", loc="left", fontsize=8.9, fontweight="bold", color="#0f172a", pad=7)
    axC.legend(loc="upper left", fontsize=6.35, frameon=True, facecolor="white", edgecolor="#cbd5e1")

    # Panel D: Progressive 4-Stage C-Fiber Pathology Trajectory ([Ca2+]_i & pH_i)
    axD = fig.add_subplot(gs[1, 0])
    style_axis(axD)
    r_breach = regimes["Barrier_Breach_Only"]
    r_sev = regimes["Severe_Swelling_DPN"]
    axD.axvspan(1.0, 6.0, color="#f8fafc", alpha=0.8, zorder=0)
    axD.plot(t_min, r_ok["c_nM"], color="#16a34a", lw=2.0, label=f"Stage 0: Healthy Ensheathed ({r_ok['n_bursts']} bursts, pH {r_ok['min_pH']:.2f})")
    axD.plot(t_min, r_breach["c_nM"], color="#0284c7", lw=1.7, alpha=0.88, label=f"Stage 1: Barrier/Pruning Loss ({r_breach['n_bursts']} bursts, H⁺ OK)")
    axD.plot(t_min, r_dpn["c_nM"], color="#ea580c", lw=2.1, label=f"Stage 2: Irritable Remak/Pump Loss (Plateau, {r_dpn['peak_ca_nM']:.0f} nM)")
    axD.plot(t_min, r_sev["c_nM"], color="#dc2626", lw=2.0, ls="--", label=f"Stage 3: Axonal Swelling (>1.5 µm, {r_sev['peak_ca_nM']:.0f} nM)")
    axD.set_xlim(0, 7.0)
    axD.set_ylim(70, 930)
    axD.set_xlabel("Time (min; 29 °C + 50% RH Drying)", fontsize=8.4, fontweight="bold", color="#1e293b")
    axD.set_ylabel("Varicosity [Ca²⁺]ᵢ (nM)", fontsize=8.5, fontweight="bold", color="#0f172a")
    axD.set_title("D   Four-Stage C-Fiber Transition: Burst → Plateau → Swelling", loc="left", fontsize=8.9, fontweight="bold", color="#0f172a", pad=7)
    axD.legend(loc="upper left", fontsize=6.3, frameon=True, facecolor="white", edgecolor="#cbd5e1")

    # Panel E: Why TRPM8+ C-Fibers Swell & Degenerate Before Co-Bundled TRPV1+ C-Fibers (Alamri, Brock et al. 2019; Lauria 2003)
    axE = fig.add_subplot(gs[1, 1])
    style_axis(axE)
    sub_specs = [
        ("Healthy\nTRPM8+\nC-Fiber", regimes["Healthy_Ensheathed"]["mean_cm"], regimes["Healthy_Ensheathed"]["pred_varicosity_um"], "#16a34a"),
        ("Diabetic\nTRPV1+\n(Silent)", regimes["Diabetic_TRPV1_CFiber"]["mean_cm"], regimes["Diabetic_TRPV1_CFiber"]["pred_varicosity_um"], "#64748b"),
        ("Diabetic\nTRPM8+\n(Active!)", regimes["Diabetic_TRPM8_CFiber"]["mean_cm"], regimes["Diabetic_TRPM8_CFiber"]["pred_varicosity_um"], "#dc2626"),
        ("Diabetic\nTRPM8+\n+ Lactate", regimes["Diabetic_TRPM8_LactateRescue"]["mean_cm"], regimes["Diabetic_TRPM8_LactateRescue"]["pred_varicosity_um"], "#0284c7"),
        ("Diabetic\nTRPM8+\n+ MCU KO", regimes["Diabetic_TRPM8_MCUKO"]["mean_cm"], regimes["Diabetic_TRPM8_MCUKO"]["pred_varicosity_um"], "#7c3aed"),
    ]
    x_e = np.arange(len(sub_specs))
    cm_vals = [s[1] for s in sub_specs]
    sw_vals = [s[2] for s in sub_specs]
    cols_e = [s[3] for s in sub_specs]

    bars_e = axE.bar(x_e, cm_vals, width=0.52, color=cols_e, edgecolor="#0f172a", lw=0.65, alpha=0.92)
    axE.axhline(4.2, color="#b91c1c", lw=1.3, ls="--")
    axE.text(0.05, 4.36, "Fission & Axonal Swelling (>1.5 µm) Threshold", fontsize=6.4, fontweight="bold", color="#b91c1c")
    for bar, cm_v, sw_v in zip(bars_e, cm_vals, sw_vals):
        axE.text(bar.get_x() + bar.get_width()/2, cm_v + 0.14, f"{cm_v:.2f}\n({sw_v:.2f} µm)",
                 ha="center", va="bottom", fontsize=6.4, fontweight="bold", color="#0f172a")
    axE.set_xticks(x_e)
    axE.set_xticklabels([s[0] for s in sub_specs], fontsize=6.6, fontweight="bold")
    axE.set_ylim(0, 6.6)
    axE.set_ylabel("Mean Matrix Ca²⁺ Load cₘ (a.u.) & Varicosity Ø", fontsize=8.2, fontweight="bold", color="#0f172a")
    axE.set_title("E   Selective Diabetic TRPM8+ vs. TRPV1+ Vulnerability", loc="left", fontsize=8.9, fontweight="bold", color="#0f172a", pad=7)

    # Panel F: 2D Microenvironmental Phase Map (Barrier Shielding S_SC vs. Glial/Axonal Bioenergetic Health)
    axF = fig.add_subplot(gs[1, 2])
    style_axis(axF)
    bio_grid = np.linspace(0.30, 1.05, 17)     # Combined Remak lactate Psi_m & Na+/K+ pump health
    leak_grid = np.linspace(0.7, 3.2, 17)      # Osmotic breach multiplier (1.0 = intact 99.8% S_SC; 3.0 = 99.4% breach)
    state_map = np.zeros((len(leak_grid), len(bio_grid)))

    for i_l, lk in enumerate(leak_grid):
        s_val = 1.0 - 0.002 * lk
        for j_b, bh in enumerate(bio_grid):
            res = simulate_cfiber_microenv(
                temp_c=31.0, d_osm_surf=55.8, s_sc=s_val,
                psi_m=0.80 + 0.20 * bh, h_coupling=0.25 + 0.75 * bh, pump_scale=0.32 + 0.68 * bh, fast_grid=True
            )
            if res["pred_varicosity_um"] >= 1.50:
                state_map[i_l, j_b] = 3.0   # Pre-degenerative axonal swelling & dying-back
            elif res["n_bursts"] == 0 and res["peak_ca_nM"] > 420.0:
                state_map[i_l, j_b] = 2.0   # Irritable non-adapting plateau dysesthesia
            elif res["n_bursts"] >= 1:
                state_map[i_l, j_b] = 1.0   # Rhythmic homeostatic / hyper-bursting
            else:
                state_map[i_l, j_b] = 0.0   # Quiet subthreshold

    cmap_f = matplotlib.colors.ListedColormap(["#e2e8f0", "#86efac", "#fdba74", "#fca5a5"])
    axF.pcolormesh(bio_grid, leak_grid * 55.8, state_map, cmap=cmap_f, shading="nearest", vmin=-0.5, vmax=3.5)
    axF.contour(bio_grid, leak_grid * 55.8, state_map, levels=[0.5, 1.5, 2.5], colors="#1e293b", linewidths=1.0)

    axF.text(0.88, 48.0, "Quiet\nHomeostasis", ha="center", va="center", fontsize=7.1, fontweight="bold", color="#334155")
    axF.text(0.88, 128.0, "Rhythmic Bursting\n(Dry Eye / Xerosis\nH⁺ Reset Intact)", ha="center", va="center", fontsize=6.8, fontweight="bold", color="#14532d")
    axF.text(0.55, 82.0, "Irritable\nPlateau", ha="center", va="center", fontsize=6.7, fontweight="bold", color="#9a3412")
    axF.text(0.45, 148.0, "Axonal Swellings\n(>1.5 µm) & TRPM8+\nDying-Back", ha="center", va="center", fontsize=6.9, fontweight="bold", color="#7f1d1d")

    axF.set_xlabel("Glial–Axonal Bioenergetic Health (ΔΨₘ & Na⁺/K⁺ Pump)", fontsize=8.2, fontweight="bold", color="#1e293b")
    axF.set_ylabel("Transmitted Periaxonal ΔOsm (mOsm/kg)", fontsize=8.3, fontweight="bold", color="#0f172a")
    axF.set_title("F   C-Fiber Microenvironment Vulnerability Phase Map", loc="left", fontsize=8.9, fontweight="bold", color="#0f172a", pad=7)

    fig.suptitle(
        "Figure 9. Peripheral Unmyelinated C-Fiber Microenvironment: Healthy Glial–Epithelial Coupling vs. Neuropathic Breakdown",
        fontsize=11.9,
        fontweight="bold",
        color="#0f172a",
        y=0.968,
    )
    out_png = OUT_DIR / "fig9_cfiber_microenvironment.png"
    fig.savefig(out_png, dpi=220, facecolor="white")
    plt.close(fig)
    print(f"Saved Figure 9 -> {out_png}")


if __name__ == "__main__":
    main()
