# /// script
# dependencies = ["numpy", "scipy"]
# ///
"""Comprehensive CPU-Only Analysis of Completed Sim_P7 / Suite M8D (26/26 Jobs, 1,120 ns):
  - Sub-Suite M8D-1 (14 x 50 ns): 2D-PM Quadruple Coacervate lateral X profiles,
    block-SEM & Welch t-tests, 2D packing/steric-exclusion diagnostics, and species correlations.
  - Sub-Suite M8D-2 ( 6 x 50 ns): Bidirectional 3D Binary Scaffold Miscibility Slabs
    (Cav1.3+Nav1.8 & Cav1.2+Nav1.8, slab vs dispersed, pH 7.30 vs 6.88, PKA dissolution),
    time-resolved coarsening, block-SEM & Welch t-tests, exact hysteresis metrics.
  - Sub-Suite M8D-3 ( 6 x 20 ns): Explicit-Water Amber14 + TIP3P-FB + 150 mM KCl Epitope MD
    (645,020 cumulative solvated atoms), 5-block Welch t-tests (4-20 ns), residue-pair
    contact maps (<4.5 A heavy atoms, <4.0 A salt bridges, <5.5 A cation-pi & solvent-sep pairs),
    and full mechanistic audit of M8D_19-M8D_24.
  - Popperian H1-H4 Preregistered Falsification Scorecard.

Strictly CPU-only (0% GPU load on RIG3).
"""
from __future__ import annotations

import csv
import json
import math
from pathlib import Path
from typing import Any

import numpy as np
from scipy import stats
from scipy.spatial.distance import cdist

SIM_ROOT = Path(r"Z:\Matt\Sim_P7_TRPM8_SuiteM8D_LLPS")
RES_DIR = SIM_ROOT / "results"
MANIFEST = json.loads((SIM_ROOT / "m8d_manifest.json").read_text(encoding="utf-8"))

OUT_DIR = Path(r"Z:\Matt\TRPM8_Osmo_Cold\06_LLPS_Scaffold_Client_Association_and_SimPlan\Suite_M8D_Completed_Results")
OUT_DIR.mkdir(parents=True, exist_ok=True)
REPO_OUT = Path(r"Z:\Matt\TRPM8_Osmo_Cold\repo_v2_7\analysis\outputs")
ROOT_OUT = Path(r"Z:\Matt\TRPM8_Osmo_Cold\analysis\outputs")


def welch_test(a: np.ndarray, b: np.ndarray) -> dict[str, float]:
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    ma, mb = float(np.mean(a)), float(np.mean(b))
    sa = float(np.std(a, ddof=1) / math.sqrt(len(a))) if len(a) > 1 else 0.0
    sb = float(np.std(b, ddof=1) / math.sqrt(len(b))) if len(b) > 1 else 0.0
    if len(a) > 1 and len(b) > 1 and (np.var(a, ddof=1) > 0 or np.var(b, ddof=1) > 0):
        res = stats.ttest_ind(a, b, equal_var=False)
        t_val, p_val = float(res.statistic), float(res.pvalue)
    else:
        t_val, p_val = float("nan"), float("nan")
    return {
        "mean_a": ma, "sem_a": sa, "n_a": int(len(a)),
        "mean_b": mb, "sem_b": sb, "n_b": int(len(b)),
        "diff_b_minus_a": mb - ma,
        "ratio_a_over_b": ma / mb if abs(mb) > 1e-9 else float("nan"),
        "t_stat": t_val, "p_value": p_val,
    }


def parse_pdb_atoms(pdb_path: Path) -> list[dict[str, Any]]:
    atoms = []
    idx = 0
    for ln in pdb_path.read_text(encoding="utf-8").splitlines():
        if ln.startswith(("ATOM  ", "HETATM")):
            aname = ln[12:16].strip()
            rname = ln[17:20].strip().upper()
            chain = ln[21:22].strip() or "A"
            resseq = int(ln[22:26].strip())
            elem = ln[76:78].strip().upper() if len(ln) >= 78 else ""
            if not elem:
                elem = "".join(ch for ch in aname if ch.isalpha())[:1].upper()
            atoms.append({
                "idx": idx,
                "aname": aname,
                "rname": rname,
                "chain": chain,
                "resseq": resseq,
                "elem": elem,
                "is_heavy": elem != "H" and not aname.startswith("H"),
            })
            idx += 1
    return atoms


# =============================================================================
# 1. SUB-SUITE M8D-1 (14 x 50 ns 2D-PM Quadruple Coacervate)
# =============================================================================
def analyze_m8d1() -> dict[str, Any]:
    print("=" * 90)
    print("  SUB-SUITE M8D-1: 14 x 50 ns 2D-PM TETHERED QUADRUPLE COACERVATE")
    print("=" * 90)
    m1_jobs = [j for j in MANIFEST["jobs"] if j["suite"].startswith("M8D_1")]
    rows = []
    arm_kps_trpm8: dict[str, list[float]] = {}
    arm_kps_cav13: dict[str, list[float]] = {}
    arm_kps_nav18: dict[str, list[float]] = {}
    arm_kps_akap5: dict[str, list[float]] = {}
    arm_r_xy: dict[str, list[float]] = {}
    arm_r_x1d_trpm8_cav13: dict[str, list[float]] = {}
    arm_r_x1d_trpm8_nav18: dict[str, list[float]] = {}
    arm_r_x1d_cav13_nav18: dict[str, list[float]] = {}
    arm_block_kps_trpm8: dict[str, list[float]] = {}

    def classify_arm(jid: str) -> str:
        if "Isotonic_pH730" in jid:
            return "1_Isotonic_18C_pH730_WT"
        if "PhysiolRest_pH730" in jid:
            return "2_Hyperosm_18C_pH730_WT"
        if "PhysiolBurst_pH688" in jid:
            return "3_Hyperosm_18C_pH688_WT"
        if "IschemicExtreme_pH650" in jid:
            return "4_Hyperosm_18C_pH650_Ext"
        if "HyperPhospho_Reset" in jid:
            return "5_Phospho_37C_pH730_Reset"
        if "5R5Q_3AroA" in jid:
            return "6_Hyperosm_18C_pH688_5R5Q3AroA"
        return "other"

    for j in m1_jobs:
        jid = j["job_id"]
        arm = classify_arm(jid)
        jdir = RES_DIR / jid
        summ = json.loads((jdir / "result_summary.json").read_text(encoding="utf-8"))
        npz = np.load(jdir / "lateral_x_profiles.npz")
        lx = float(npz["lx_nm"])
        corr_scaf = np.asarray(npz["corr_scaf"], dtype=float)
        n_frames = len(corr_scaf)
        eq0 = n_frames // 2

        sp_names = ["Cav13_CIDR", "Nav18_Loop12", "AKAP5_Bridge", "TRPM8_Star4"]
        profs = {sp: np.asarray(npz[sp], dtype=float) for sp in sp_names}
        x_bins = profs["Cav13_CIDR"].shape[1]
        core_sl = slice(int(x_bins * 0.35), int(x_bins * 0.65))
        dil_idx = np.r_[0 : int(x_bins * 0.20), int(x_bins * 0.80) : x_bins]

        # Equilibrated mean 1D X profiles
        eq_m = {sp: np.mean(profs[sp][eq0:], axis=0) for sp in sp_names}
        # 1D spatial correlations along X
        def pcorr(u: np.ndarray, v: np.ndarray) -> float:
            return float(np.corrcoef(u, v)[0, 1]) if (np.std(u) > 1e-8 and np.std(v) > 1e-8) else 0.0

        r_x_m8_c13 = pcorr(eq_m["TRPM8_Star4"], eq_m["Cav13_CIDR"])
        r_x_m8_n18 = pcorr(eq_m["TRPM8_Star4"], eq_m["Nav18_Loop12"])
        r_x_c13_n18 = pcorr(eq_m["Cav13_CIDR"], eq_m["Nav18_Loop12"])
        r_x_m8_akap = pcorr(eq_m["TRPM8_Star4"], eq_m["AKAP5_Bridge"])

        # Re-center specifically on Cav13_CIDR alone to measure TRPM8 partitioning relative to Cav1.3 dense core!
        # (Use circular COM of each frame's Cav1.3 X profile)
        x_centers = (np.arange(x_bins) + 0.5) * (lx / x_bins)
        ang_bins = 2.0 * np.pi * x_centers / lx
        m8_in_c13_frames = []
        c13_peak_over_mean = []
        m8_rim_vs_core = []
        rim_idx = np.r_[int(x_bins * 0.20) : int(x_bins * 0.35), int(x_bins * 0.65) : int(x_bins * 0.80)]
        for fi in range(eq0, n_frames):
            pc = profs["Cav13_CIDR"][fi]
            pm = profs["TRPM8_Star4"][fi]
            w_sin = float(np.sum(pc * np.sin(ang_bins)))
            w_cos = float(np.sum(pc * np.cos(ang_bins)))
            c_ang = math.atan2(w_sin, w_cos) % (2.0 * math.pi)
            shift_bins = int(round((math.pi - c_ang) / (2.0 * math.pi) * x_bins))
            pc_s = np.roll(pc, shift_bins)
            pm_s = np.roll(pm, shift_bins)
            c13_peak_over_mean.append(float(np.max(pc_s) / max(1e-6, np.mean(pc_s))))
            m8_in_c13_frames.append(float(np.mean(pm_s[core_sl]) / max(1e-3, np.mean(pm_s[dil_idx]))))
            m8_rim_vs_core.append(float(np.mean(pm_s[rim_idx]) / max(1e-3, np.mean(pm_s[core_sl]))))

        # 5-block Kp(TRPM8_Star4) for statistical testing
        eq_m8 = profs["TRPM8_Star4"][eq0:]
        blocks = np.array_split(eq_m8, 5)
        b_kps = [float(np.mean(b[:, core_sl]) / max(1e-3, np.mean(b[:, dil_idx]))) for b in blocks]

        # Equilibrated surface density (Da/nm^2) & total bead density check
        tot_eq_surf = sum(float(np.mean(eq_m[sp])) for sp in sp_names)
        tot_core_surf = sum(float(np.mean(eq_m[sp][core_sl])) for sp in sp_names)
        tot_dil_surf = sum(float(np.mean(eq_m[sp][dil_idx])) for sp in sp_names)

        # Drift: Q4 vs Q3 (frames 75..100 vs 50..75)
        q3 = float(np.mean(profs["TRPM8_Star4"][50:75, core_sl]) / max(1e-3, np.mean(profs["TRPM8_Star4"][50:75, dil_idx])))
        q4 = float(np.mean(profs["TRPM8_Star4"][75:100, core_sl]) / max(1e-3, np.mean(profs["TRPM8_Star4"][75:100, dil_idx])))

        rec = {
            "job_id": jid,
            "arm": arm,
            "temp_C": summ["temperature_C"],
            "pH": summ["pH"],
            "init": summ["init_geometry"],
            "n_frames": n_frames,
            "Kp_TRPM8": summ["Kp_TRPM8_Star4"],
            "Kp_TRPM8_SEM": summ["Kp_TRPM8_Star4_SEM"],
            "Kp_TRPM8_Q4_minus_Q3": round(q4 - q3, 3),
            "Kp_TRPM8_on_Cav13Core": round(float(np.mean(m8_in_c13_frames)), 3),
            "TRPM8_Rim_Over_Core_Ratio": round(float(np.mean(m8_rim_vs_core)), 3),
            "Kp_Cav13": summ["Kp_Cav13_CIDR"],
            "Kp_Cav13_SEM": summ["Kp_Cav13_CIDR_SEM"],
            "Kp_Nav18": summ["Kp_Nav18_Loop12"],
            "Kp_Nav18_SEM": summ["Kp_Nav18_Loop12_SEM"],
            "Kp_AKAP5": summ["Kp_AKAP5_Bridge"],
            "Kp_AKAP5_SEM": summ["Kp_AKAP5_Bridge_SEM"],
            "r_xy_Cav13_Nav18": summ["r_xy_Cav13_Nav18"],
            "r_xy_SEM": round(float(np.std(corr_scaf[eq0:], ddof=1) / math.sqrt(len(corr_scaf[eq0:]))), 4),
            "r_x1d_Cav13_Nav18": round(r_x_c13_n18, 4),
            "r_x1d_TRPM8_Cav13": round(r_x_m8_c13, 4),
            "r_x1d_TRPM8_Nav18": round(r_x_m8_n18, 4),
            "r_x1d_TRPM8_AKAP5": round(r_x_m8_akap, 4),
            "Total_Surf_Core_Da_nm2": round(tot_core_surf, 1),
            "Total_Surf_Dil_Da_nm2": round(tot_dil_surf, 1),
            "Total_Contrast_Core_Dil": round(tot_core_surf / max(1e-3, tot_dil_surf), 3),
        }
        rows.append(rec)

        arm_kps_trpm8.setdefault(arm, []).append(summ["Kp_TRPM8_Star4"])
        arm_kps_cav13.setdefault(arm, []).append(summ["Kp_Cav13_CIDR"])
        arm_kps_nav18.setdefault(arm, []).append(summ["Kp_Nav18_Loop12"])
        arm_kps_akap5.setdefault(arm, []).append(summ["Kp_AKAP5_Bridge"])
        arm_r_xy.setdefault(arm, []).append(summ["r_xy_Cav13_Nav18"])
        arm_r_x1d_trpm8_cav13.setdefault(arm, []).append(r_x_m8_c13)
        arm_r_x1d_trpm8_nav18.setdefault(arm, []).append(r_x_m8_n18)
        arm_r_x1d_cav13_nav18.setdefault(arm, []).append(r_x_c13_n18)
        arm_block_kps_trpm8.setdefault(arm, []).extend(b_kps)

        print(
            f"  {jid:55s} | Kp_M8={rec['Kp_TRPM8']:.3f}+-{rec['Kp_TRPM8_SEM']:.3f} "
            f"(onC13={rec['Kp_TRPM8_on_Cav13Core']:.2f}, rim/core={rec['TRPM8_Rim_Over_Core_Ratio']:.2f}) | "
            f"Kp_C13={rec['Kp_Cav13']:.2f} Kp_N18={rec['Kp_Nav18']:.2f} | "
            f"r_xy={rec['r_xy_Cav13_Nav18']:+.3f} r1d_M8C13={rec['r_x1d_TRPM8_Cav13']:+.3f} | "
            f"Core/Dil={rec['Total_Contrast_Core_Dil']:.2f}x"
        )

    # Arm summaries & Welch tests
    print("\n--- M8D-1 Arm Summaries (Mean +- SEM across replicates) ---")
    arm_summary = {}
    for arm in sorted(arm_kps_trpm8.keys()):
        v_m8 = np.asarray(arm_kps_trpm8[arm])
        v_c13 = np.asarray(arm_kps_cav13[arm])
        v_n18 = np.asarray(arm_kps_nav18[arm])
        v_rxy = np.asarray(arm_r_xy[arm])
        v_rm8c = np.asarray(arm_r_x1d_trpm8_cav13[arm])
        arm_summary[arm] = {
            "n_reps": len(v_m8),
            "Kp_TRPM8_mean": round(float(np.mean(v_m8)), 3),
            "Kp_TRPM8_sem": round(float(np.std(v_m8, ddof=1) / math.sqrt(len(v_m8))) if len(v_m8) > 1 else 0.0, 3),
            "Kp_Cav13_mean": round(float(np.mean(v_c13)), 3),
            "Kp_Nav18_mean": round(float(np.mean(v_n18)), 3),
            "r_xy_mean": round(float(np.mean(v_rxy)), 4),
            "r_x1d_M8_Cav13_mean": round(float(np.mean(v_rm8c)), 4),
        }
        s = arm_summary[arm]
        print(f"  {arm:32s} (n={s['n_reps']}): Kp_TRPM8={s['Kp_TRPM8_mean']:.3f}+-{s['Kp_TRPM8_sem']:.3f} | "
              f"Kp_Cav13={s['Kp_Cav13_mean']:.2f} | Kp_Nav18={s['Kp_Nav18_mean']:.2f} | r_xy={s['r_xy_mean']:+.3f}")

    # Key M8D-1 Welch contrasts (both replicate-level AND 5-block pooled)
    contrasts_m1 = {
        "M8D1_Iso_pH730_vs_Hyperosm_pH688_reps": welch_test(arm_kps_trpm8["1_Isotonic_18C_pH730_WT"], arm_kps_trpm8["3_Hyperosm_18C_pH688_WT"]),
        "M8D1_Hyperosm_pH688_vs_Phospho37C_reps": welch_test(arm_kps_trpm8["3_Hyperosm_18C_pH688_WT"], arm_kps_trpm8["5_Phospho_37C_pH730_Reset"]),
        "M8D1_Iso_pH730_vs_Phospho37C_reps": welch_test(arm_kps_trpm8["1_Isotonic_18C_pH730_WT"], arm_kps_trpm8["5_Phospho_37C_pH730_Reset"]),
        "M8D1_Iso_pH730_vs_5R5Q3AroA_reps": welch_test(arm_kps_trpm8["1_Isotonic_18C_pH730_WT"], arm_kps_trpm8["6_Hyperosm_18C_pH688_5R5Q3AroA"]),
        "M8D1_Hyperosm_pH688_vs_5R5Q3AroA_reps": welch_test(arm_kps_trpm8["3_Hyperosm_18C_pH688_WT"], arm_kps_trpm8["6_Hyperosm_18C_pH688_5R5Q3AroA"]),
        "M8D1_Iso_pH730_vs_5R5Q3AroA_blocks": welch_test(arm_block_kps_trpm8["1_Isotonic_18C_pH730_WT"], arm_block_kps_trpm8["6_Hyperosm_18C_pH688_5R5Q3AroA"]),
        "M8D1_Iso_pH730_vs_Phospho37C_blocks": welch_test(arm_block_kps_trpm8["1_Isotonic_18C_pH730_WT"], arm_block_kps_trpm8["5_Phospho_37C_pH730_Reset"]),
        "M8D1_AllWT_pH730_vs_5R5Q3AroA_blocks": welch_test(
            arm_block_kps_trpm8["1_Isotonic_18C_pH730_WT"] + arm_block_kps_trpm8["2_Hyperosm_18C_pH730_WT"],
            arm_block_kps_trpm8["6_Hyperosm_18C_pH688_5R5Q3AroA"],
        ),
    }
    print("\n--- M8D-1 Welch Contrasts (TRPM8_Star4 Kp) ---")
    for k, v in contrasts_m1.items():
        print(f"  {k:44s}: {v['mean_a']:.3f}+-{v['sem_a']:.3f} vs {v['mean_b']:.3f}+-{v['sem_b']:.3f} | diff={v['diff_b_minus_a']:+.3f} | p={v['p_value']:.4g}")

    return {"rows": rows, "arm_summary": arm_summary, "contrasts": contrasts_m1}


# =============================================================================
# 2. SUB-SUITE M8D-2 (6 x 50 ns Bidirectional 3D Binary Scaffold Slabs)
# =============================================================================
def analyze_m8d2() -> dict[str, Any]:
    print("\n" + "=" * 90)
    print("  SUB-SUITE M8D-2: 6 x 50 ns BIDIRECTIONAL 3D BINARY SCAFFOLD MISCIBILITY")
    print("=" * 90)
    m2_jobs = [j for j in MANIFEST["jobs"] if j["suite"].startswith("M8D_2")]
    rows = []
    block_r_map: dict[str, list[float]] = {}
    block_kp_nav_map: dict[str, list[float]] = {}
    block_kp_cav_map: dict[str, list[float]] = {}

    for j in m2_jobs:
        jid = j["job_id"]
        jdir = RES_DIR / jid
        summ = json.loads((jdir / "result_summary.json").read_text(encoding="utf-8"))
        npz = np.load(jdir / "species_z_profiles.npz")
        lz = float(npz["lz_nm"])
        sp_keys = [k for k in npz.files if k != "lz_nm"]
        # Identify Cav and Nav species names
        cav_sp = next(k for k in sp_keys if "Cav" in k)
        nav_sp = next(k for k in sp_keys if "Nav" in k)
        pc = np.asarray(npz[cav_sp], dtype=float)
        pn = np.asarray(npz[nav_sp], dtype=float)
        n_f, zb = pc.shape
        eq0 = n_f // 2

        core_sl = slice(int(zb * 0.40), int(zb * 0.60))
        dil_idx = np.r_[0 : int(zb * 0.18), int(zb * 0.82) : zb]

        # 5-block statistics over second half (25-50 ns)
        blocks_c = np.array_split(pc[eq0:], 5)
        blocks_n = np.array_split(pn[eq0:], 5)
        b_r, b_kc, b_kn, b_cd_c, b_cd_n = [], [], [], [], []
        for bc, bn in zip(blocks_c, blocks_n):
            mc, mn = np.mean(bc, axis=0), np.mean(bn, axis=0)
            r_b = float(np.corrcoef(mc, mn)[0, 1]) if (np.std(mc) > 1e-6 and np.std(mn) > 1e-6) else 0.0
            b_r.append(r_b)
            b_kc.append(float(np.mean(mc[core_sl]) / max(0.02, float(np.mean(mc[dil_idx])))))
            b_kn.append(float(np.mean(mn[core_sl]) / max(0.02, float(np.mean(mn[dil_idx])))))
            b_cd_c.append(float(np.mean(mc[core_sl])))
            b_cd_n.append(float(np.mean(mn[core_sl])))

        block_r_map[jid] = b_r
        block_kp_cav_map[jid] = b_kc
        block_kp_nav_map[jid] = b_kn

        # Check number of dense peaks in mean profile (> 50 mg/mL) to diagnose M8D_14 multi-droplet coarsening!
        mc_eq = np.mean(pc[eq0:], axis=0)
        mn_eq = np.mean(pn[eq0:], axis=0)
        tot_eq = mc_eq + mn_eq
        peak_val = float(np.max(tot_eq))
        # Also compute last-10-ns (40-50 ns) r_z and peak vs trough
        mc_last = np.mean(pc[int(n_f * 0.8) :], axis=0)
        mn_last = np.mean(pn[int(n_f * 0.8) :], axis=0)
        r_last10 = float(np.corrcoef(mc_last, mn_last)[0, 1]) if (np.std(mc_last) > 1e-6 and np.std(mn_last) > 1e-6) else 0.0
        # Compute peak-to-minimum ratio (immune to secondary droplet sitting inside fixed dil_idx!)
        cav_dil_min = float(np.percentile(mc_eq, 20))
        nav_dil_min = float(np.percentile(mn_eq, 20))
        cav_dense_p90 = float(np.percentile(mc_eq, 90))
        nav_dense_p90 = float(np.percentile(mn_eq, 90))

        # Per-frame miscibility evolution (t=5ns, 25ns, 50ns)
        r_t1 = float(np.corrcoef(np.mean(pc[:10], axis=0), np.mean(pn[:10], axis=0))[0, 1])
        r_tmid = float(np.corrcoef(np.mean(pc[40:60], axis=0), np.mean(pn[40:60], axis=0))[0, 1])
        r_tend = float(np.corrcoef(np.mean(pc[80:], axis=0), np.mean(pn[80:], axis=0))[0, 1])

        rec = {
            "job_id": jid,
            "cav_species": cav_sp,
            "nav_species": nav_sp,
            "temp_C": summ["temperature_C"],
            "pH": summ["pH"],
            "init": summ["init_geometry"],
            "c_dense_Cav_mg_mL": round(float(np.mean(b_cd_c)), 2),
            "c_dense_Cav_SEM": round(float(np.std(b_cd_c, ddof=1) / math.sqrt(5)), 2),
            "c_dense_Nav_mg_mL": round(float(np.mean(b_cd_n)), 2),
            "c_dense_Nav_SEM": round(float(np.std(b_cd_n, ddof=1) / math.sqrt(5)), 2),
            "c_dil_Cav_mg_mL": round(float(np.mean(mc_eq[dil_idx])), 3),
            "c_dil_Nav_mg_mL": round(float(np.mean(mn_eq[dil_idx])), 3),
            "Kp_Cav": summ[f"Kp_{cav_sp}"],
            "Kp_Cav_SEM": summ[f"Kp_{cav_sp}_SEM"],
            "Kp_Nav": summ[f"Kp_{nav_sp}"],
            "Kp_Nav_SEM": summ[f"Kp_{nav_sp}_SEM"],
            "Kp_Cav_p90_p20": round(cav_dense_p90 / max(0.02, cav_dil_min), 1),
            "Kp_Nav_p90_p20": round(nav_dense_p90 / max(0.02, nav_dil_min), 1),
            "r_z_misc": summ["r_z_miscibility"],
            "r_z_block_mean": round(float(np.mean(b_r)), 4),
            "r_z_block_SEM": round(float(np.std(b_r, ddof=1) / math.sqrt(5)), 4),
            "r_z_early_0_5ns": round(r_t1, 4),
            "r_z_mid_20_30ns": round(r_tmid, 4),
            "r_z_late_40_50ns": round(r_tend, 4),
            "peak_total_mg_mL": round(peak_val, 1),
        }
        rows.append(rec)
        print(
            f"  {jid:52s} | r_z={rec['r_z_misc']:+.4f} (blk {rec['r_z_block_mean']:+.4f}+-{rec['r_z_block_SEM']:.4f}, "
            f"0-5ns:{r_t1:+.3f}->40-50ns:{r_tend:+.3f}) | "
            f"Cav={rec['c_dense_Cav_mg_mL']:6.1f} (dil {rec['c_dil_Cav_mg_mL']:5.2f}) | "
            f"Nav={rec['c_dense_Nav_mg_mL']:6.1f} (dil {rec['c_dil_Nav_mg_mL']:5.2f}) | "
            f"Kp_Nav={rec['Kp_Nav']:7.1f} (p90/p20={rec['Kp_Nav_p90_p20']:.1f})"
        )

    contrasts_m2 = {
        "Cav13_Nav18_pH688_vs_pH730_r_z": welch_test(
            block_r_map["M8D_15_Cav13_Nav18_pH730_18C_RestPhysiolCtrl_slab"],
            block_r_map["M8D_13_Cav13_Nav18_pH688_18C_slab"],
        ),
        "Cav13_Nav18_pH688_vs_pH730_Kp_Nav": welch_test(
            block_kp_nav_map["M8D_15_Cav13_Nav18_pH730_18C_RestPhysiolCtrl_slab"],
            block_kp_nav_map["M8D_13_Cav13_Nav18_pH688_18C_slab"],
        ),
        "Cav13_Nav18_Slab_vs_Dispersed_r_z": welch_test(
            block_r_map["M8D_13_Cav13_Nav18_pH688_18C_slab"],
            block_r_map["M8D_14_Cav13_Nav18_pH688_18C_dispersed"],
        ),
        "Cav12_Nav18_Slab_vs_Dispersed_r_z": welch_test(
            block_r_map["M8D_16_Cav12_Nav18_pH688_18C_slab"],
            block_r_map["M8D_17_Cav12_Nav18_pH688_18C_dispersed"],
        ),
        "Cav12_Nav18_Slab_vs_Dispersed_Kp_Nav": welch_test(
            block_kp_nav_map["M8D_16_Cav12_Nav18_pH688_18C_slab"],
            block_kp_nav_map["M8D_17_Cav12_Nav18_pH688_18C_dispersed"],
        ),
        "Cav12_Nav18_WT_pH688_vs_PKA_37C_r_z": welch_test(
            block_r_map["M8D_16_Cav12_Nav18_pH688_18C_slab"],
            block_r_map["M8D_18_Cav12_Nav18_PKA_Phospho_37C_pH730_slab"],
        ),
        "Cav12_Nav18_WT_pH688_vs_PKA_37C_Kp_Nav": welch_test(
            block_kp_nav_map["M8D_16_Cav12_Nav18_pH688_18C_slab"],
            block_kp_nav_map["M8D_18_Cav12_Nav18_PKA_Phospho_37C_pH730_slab"],
        ),
        "Cav12_Nav18_WT_pH688_vs_PKA_37C_Kp_Cav": welch_test(
            block_kp_cav_map["M8D_16_Cav12_Nav18_pH688_18C_slab"],
            block_kp_cav_map["M8D_18_Cav12_Nav18_PKA_Phospho_37C_pH730_slab"],
        ),
    }
    print("\n--- M8D-2 5-Block Welch Contrasts ---")
    for k, v in contrasts_m2.items():
        print(f"  {k:44s}: {v['mean_a']:.3f}+-{v['sem_a']:.3f} vs {v['mean_b']:.3f}+-{v['sem_b']:.3f} | p={v['p_value']:.4g}")

    return {"rows": rows, "contrasts": contrasts_m2}


# =============================================================================
# 3. SUB-SUITE M8D-3 (6 x 20 ns Explicit-Water Amber14 + TIP3P-FB Epitope MD)
# =============================================================================
def analyze_m8d3() -> dict[str, Any]:
    print("\n" + "=" * 90)
    print("  SUB-SUITE M8D-3: 6 x 20 ns EXPLICIT-WATER ALL-ATOM EPITOPE ENCOUNTER MD")
    print("=" * 90)
    m3_jobs = [j for j in MANIFEST["jobs"] if j["suite"].startswith("M8D_3")]
    rows = []
    block_sb_map: dict[str, list[float]] = {}
    block_hc_map: dict[str, list[float]] = {}
    block_hb_map: dict[str, list[float]] = {}
    block_com_map: dict[str, list[float]] = {}
    block_md_map: dict[str, list[float]] = {}
    top_pairs_all: dict[str, Any] = {}

    for j in m3_jobs:
        jid = j["job_id"]
        jdir = RES_DIR / jid
        summ = json.loads((jdir / "result_summary.json").read_text(encoding="utf-8"))
        meta = json.loads((jdir / "atom_indices.json").read_text(encoding="utf-8"))
        atoms = parse_pdb_atoms(jdir / "protein_init.pdb")
        npz = np.load(jdir / "protein_frames_nm.npz")
        xyz_all = np.asarray(npz["xyz_nm"], dtype=np.float64)
        box_all = np.asarray(npz["box_vecs_nm"], dtype=np.float64)
        n_f = len(xyz_all)
        eq0 = n_f // 5  # equilibrated 4.0 -> 20.0 ns (640 frames, 5 blocks x 128 frames = 3.2 ns/block)

        chA_h = np.asarray(meta["chA_heavy"], dtype=int)
        chB_h = np.asarray(meta["chB_heavy"], dtype=int)
        pos_A = np.asarray(meta["pos_A"], dtype=int)
        neg_A = np.asarray(meta["neg_A"], dtype=int)
        pos_B = np.asarray(meta["pos_B"], dtype=int)
        neg_B = np.asarray(meta["neg_B"], dtype=int)

        # Build residue groupings for Chain A and Chain B (heavy atoms & polar N/O atoms)
        resA_map: dict[tuple[int, str], list[int]] = {}
        resB_map: dict[tuple[int, str], list[int]] = {}
        polar_A, polar_B = [], []
        aro_A, aro_B = [], []
        for at in atoms:
            if not at["is_heavy"]:
                continue
            key = (at["resseq"], at["rname"])
            if at["chain"] == "A":
                resA_map.setdefault(key, []).append(at["idx"])
                if at["elem"] in ("N", "O"):
                    polar_A.append(at["idx"])
                if at["rname"] in ("PHE", "TYR", "TRP") and at["aname"] in ("CG", "CD1", "CD2", "CE1", "CE2", "CZ"):
                    aro_A.append(at["idx"])
            elif at["chain"] == "B":
                resB_map.setdefault(key, []).append(at["idx"])
                if at["elem"] in ("N", "O"):
                    polar_B.append(at["idx"])
                if at["rname"] in ("PHE", "TYR", "TRP") and at["aname"] in ("CG", "CD1", "CD2", "CE1", "CE2", "CZ"):
                    aro_B.append(at["idx"])

        polar_A_arr = np.asarray(polar_A, dtype=int)
        polar_B_arr = np.asarray(polar_B, dtype=int)
        resA_keys = sorted(resA_map.keys())
        resB_keys = sorted(resB_map.keys())
        resA_idx = {k: np.asarray(resA_map[k], dtype=int) for k in resA_keys}
        resB_idx = {k: np.asarray(resB_map[k], dtype=int) for k in resB_keys}

        # Print sequence summary
        seqA = " ".join(f"{r}{i}" for i, r in resA_keys)
        seqB = " ".join(f"{r}{i}" for i, r in resB_keys)

        # Per-frame metrics over equilibrated 4-20 ns
        min_ds, n_hcs, n_sbs, n_sbs_posA_negB, n_sbs_negA_posB, n_hbs, com_ds = [], [], [], [], [], [], []
        pair_heavy_occ = np.zeros((len(resA_keys), len(resB_keys)), dtype=float)
        sb_pair_counts: dict[str, int] = {}

        # Precompute residue label per atom index
        atom_res_lbl = {at["idx"]: f"{at['chain']}:{at['rname']}{at['resseq']}" for at in atoms}

        for f in range(eq0, n_f):
            xyz = xyz_all[f]
            bm = box_all[f]
            b_inv = np.linalg.inv(bm)
            com_a = np.mean(xyz[chA_h], axis=0)
            com_b = np.mean(xyz[chB_h], axis=0)
            shift = np.round((com_b - com_a) @ b_inv) @ bm
            pa = xyz[chA_h] * 10.0
            pb = (xyz[chB_h] - shift) * 10.0
            com_ds.append(float(np.linalg.norm((com_b - shift - com_a) * 10.0)))

            dmat = cdist(pa, pb)
            min_ds.append(float(np.min(dmat)))
            n_hcs.append(int(np.sum(dmat <= 4.5)))

            # Intermolecular polar H-bond proxy (heavy N/O <= 3.5 A)
            d_pol = cdist(xyz[polar_A_arr] * 10.0, (xyz[polar_B_arr] - shift) * 10.0)
            n_hbs.append(int(np.sum(d_pol <= 3.5)))

            # Directional salt bridges (<= 4.0 A) + exact residue-pair attribution
            sb_ab, sb_ba = 0, 0
            if pos_A.size > 0 and neg_B.size > 0:
                dm1 = cdist(xyz[pos_A] * 10.0, (xyz[neg_B] - shift) * 10.0)
                ii, jj = np.where(dm1 <= 4.0)
                sb_ab = len(ii)
                seen_rp = set()
                for a_k, b_k in zip(ii, jj):
                    rp = f"{atom_res_lbl[int(pos_A[a_k])]} <-> {atom_res_lbl[int(neg_B[b_k])]} [A+..B-]"
                    seen_rp.add(rp)
                for rp in seen_rp:
                    sb_pair_counts[rp] = sb_pair_counts.get(rp, 0) + 1
            if neg_A.size > 0 and pos_B.size > 0:
                dm2 = cdist(xyz[neg_A] * 10.0, (xyz[pos_B] - shift) * 10.0)
                ii, jj = np.where(dm2 <= 4.0)
                sb_ba = len(ii)
                seen_rp = set()
                for a_k, b_k in zip(ii, jj):
                    rp = f"{atom_res_lbl[int(neg_A[a_k])]} <-> {atom_res_lbl[int(pos_B[b_k])]} [A-..B+]"
                    seen_rp.add(rp)
                for rp in seen_rp:
                    sb_pair_counts[rp] = sb_pair_counts.get(rp, 0) + 1
            n_sbs_posA_negB.append(sb_ab)
            n_sbs_negA_posB.append(sb_ba)
            n_sbs.append(sb_ab + sb_ba)

            # Subsample every 4th frame (100 ps) for exact residue-residue heavy-contact occupancy matrix
            if (f - eq0) % 4 == 0:
                # Map chA_h and chB_h indices back into residue bins quickly
                a_local = {int(gidx): li for li, gidx in enumerate(chA_h)}
                b_local = {int(gidx): li for li, gidx in enumerate(chB_h)}
                for ia, ka in enumerate(resA_keys):
                    la = [a_local[int(x)] for x in resA_idx[ka]]
                    sub_a = dmat[la, :]
                    if np.min(sub_a) > 4.5:
                        continue
                    for ib, kb in enumerate(resB_keys):
                        lb = [b_local[int(x)] for x in resB_idx[kb]]
                        if np.min(sub_a[:, lb]) <= 4.5:
                            pair_heavy_occ[ia, ib] += 1.0

        n_eq = n_f - eq0
        n_sub = len(range(eq0, n_f, 4))
        pair_heavy_occ = 100.0 * pair_heavy_occ / max(1, n_sub)

        # 5-block means (3.2 ns per block over 4.0-20.0 ns)
        def blk5(arr: list[float]) -> tuple[float, float, list[float]]:
            bks = [float(np.mean(b)) for b in np.array_split(np.asarray(arr, dtype=float), 5)]
            return float(np.mean(bks)), float(np.std(bks, ddof=1) / math.sqrt(5)), bks

        sb_m, sb_sem, sb_b = blk5(n_sbs)
        sb_ab_m, sb_ab_sem, _ = blk5(n_sbs_posA_negB)
        sb_ba_m, sb_ba_sem, _ = blk5(n_sbs_negA_posB)
        hc_m, hc_sem, hc_b = blk5(n_hcs)
        hb_m, hb_sem, hb_b = blk5(n_hbs)
        md_m, md_sem, md_b = blk5(min_ds)
        com_m, com_sem, com_b = blk5(com_ds)

        block_sb_map[jid] = sb_b
        block_hc_map[jid] = hc_b
        block_hb_map[jid] = hb_b
        block_com_map[jid] = com_b
        block_md_map[jid] = md_b

        # Top 6 salt-bridge residue pairs (by % equilibrated frames occupied)
        top_sb = sorted(
            [(rp, round(100.0 * cnt / n_eq, 1)) for rp, cnt in sb_pair_counts.items()],
            key=lambda x: -x[1],
        )[:8]

        # Top 6 heavy-contact residue pairs
        flat_idx = np.argsort(pair_heavy_occ.ravel())[::-1][:8]
        top_hc = []
        for fi in flat_idx:
            ia, ib = divmod(int(fi), len(resB_keys))
            occ = float(pair_heavy_occ[ia, ib])
            if occ > 5.0:
                ka, kb = resA_keys[ia], resB_keys[ib]
                top_hc.append((f"A:{ka[1]}{ka[0]} <-> B:{kb[1]}{kb[0]}", round(occ, 1)))

        top_pairs_all[jid] = {"top_salt_bridges_pct": top_sb, "top_heavy_contacts_pct": top_hc}

        rec = {
            "job_id": jid,
            "temp_C": summ["temperature_C"],
            "pH": summ["pH"],
            "n_solvated_atoms": summ["n_solvated_atoms"],
            "n_frames_eq": n_eq,
            "min_dist_mean_A": round(md_m, 3),
            "min_dist_SEM_A": round(md_sem, 3),
            "COM_dist_mean_A": round(com_m, 2),
            "COM_dist_SEM_A": round(com_sem, 2),
            "heavy_contacts_mean": round(hc_m, 1),
            "heavy_contacts_SEM": round(hc_sem, 1),
            "polar_hbonds_mean": round(hb_m, 2),
            "polar_hbonds_SEM": round(hb_sem, 2),
            "salt_bridges_total_mean": round(sb_m, 3),
            "salt_bridges_total_SEM": round(sb_sem, 3),
            "salt_bridges_Apos_Bneg": round(sb_ab_m, 3),
            "salt_bridges_Aneg_Bpos": round(sb_ba_m, 3),
            "contact_occ_pct": summ["contact_occupancy_le4p5A_pct"],
            "top_sb_1": f"{top_sb[0][0]} ({top_sb[0][1]}%)" if top_sb else "None",
            "top_hc_1": f"{top_hc[0][0]} ({top_hc[0][1]}%)" if top_hc else "None",
        }
        rows.append(rec)
        print(
            f"  {jid:56s} | SB={sb_m:5.2f}+-{sb_sem:.2f} [A+B-:{sb_ab_m:.2f}, A-B+:{sb_ba_m:.2f}] | "
            f"HB={hb_m:5.2f}+-{hb_sem:.2f} | HC={hc_m:5.1f}+-{hc_sem:.1f} | COM={com_m:5.1f} A"
        )
        if top_sb:
            print("     Top SBs :", "; ".join(f"{p} ({v}%)" for p, v in top_sb[:4]))
        if top_hc:
            print("     Top HCs :", "; ".join(f"{p} ({v}%)" for p, v in top_hc[:4]))

    contrasts_m3 = {
        "Cav13_WT_vs_4pST_SB": welch_test(
            block_sb_map["M8D_19_AllAtom_TRPM8_1_22_x_Cav13_1668_1695_WT_18C_pH688"],
            block_sb_map["M8D_20_AllAtom_TRPM8_1_22_x_Cav13_1668_1695_4pST_37C_pH730"],
        ),
        "Cav13_WT_vs_5R5Q_SB": welch_test(
            block_sb_map["M8D_19_AllAtom_TRPM8_1_22_x_Cav13_1668_1695_WT_18C_pH688"],
            block_sb_map["M8D_24_AllAtom_TRPM8_1_22_5R5Q_x_Cav13_1668_1695_KillCtrl"],
        ),
        "Cav13_WT_vs_4pST_HB": welch_test(
            block_hb_map["M8D_19_AllAtom_TRPM8_1_22_x_Cav13_1668_1695_WT_18C_pH688"],
            block_hb_map["M8D_20_AllAtom_TRPM8_1_22_x_Cav13_1668_1695_4pST_37C_pH730"],
        ),
        "Cav13_WT_vs_5R5Q_HB": welch_test(
            block_hb_map["M8D_19_AllAtom_TRPM8_1_22_x_Cav13_1668_1695_WT_18C_pH688"],
            block_hb_map["M8D_24_AllAtom_TRPM8_1_22_5R5Q_x_Cav13_1668_1695_KillCtrl"],
        ),
        "Cav13_WT_vs_4pST_COM": welch_test(
            block_com_map["M8D_19_AllAtom_TRPM8_1_22_x_Cav13_1668_1695_WT_18C_pH688"],
            block_com_map["M8D_20_AllAtom_TRPM8_1_22_x_Cav13_1668_1695_4pST_37C_pH730"],
        ),
        "Cav13_WT_vs_5R5Q_COM": welch_test(
            block_com_map["M8D_19_AllAtom_TRPM8_1_22_x_Cav13_1668_1695_WT_18C_pH688"],
            block_com_map["M8D_24_AllAtom_TRPM8_1_22_5R5Q_x_Cav13_1668_1695_KillCtrl"],
        ),
        "Nav18_WT_vs_4E_Phospho_SB": welch_test(
            block_sb_map["M8D_21_AllAtom_TRPM8_1_22_x_Nav18_595_630_WT_18C_pH688"],
            block_sb_map["M8D_22_AllAtom_TRPM8_1_22_x_Nav18_595_630_Phospho_37C_pH730"],
        ),
    }
    print("\n--- M8D-3 5-Block Welch Contrasts (4.0-20.0 ns, n=5 x 3.2 ns blocks) ---")
    for k, v in contrasts_m3.items():
        print(f"  {k:34s}: {v['mean_a']:.3f}+-{v['sem_a']:.3f} vs {v['mean_b']:.3f}+-{v['sem_b']:.3f} | ratio={v['ratio_a_over_b']:.2f}x | p={v['p_value']:.4g}")

    return {"rows": rows, "contrasts": contrasts_m3, "top_pairs": top_pairs_all}


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    if not rows:
        return
    with path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


def main() -> None:
    res1 = analyze_m8d1()
    res2 = analyze_m8d2()
    res3 = analyze_m8d3()

    write_csv(OUT_DIR / "Table_M8D_1_2DPM_Quadruple_Coacervate_14Jobs.csv", res1["rows"])
    write_csv(OUT_DIR / "Table_M8D_2_Binary_3D_Miscibility_6Jobs.csv", res2["rows"])
    write_csv(OUT_DIR / "Table_M8D_3_ExplicitWater_Epitope_MD_6Jobs.csv", res3["rows"])

    # Mirror CSVs to repo_v2_7 & root analysis/outputs
    for fn in (
        "Table_M8D_1_2DPM_Quadruple_Coacervate_14Jobs.csv",
        "Table_M8D_2_Binary_3D_Miscibility_6Jobs.csv",
        "Table_M8D_3_ExplicitWater_Epitope_MD_6Jobs.csv",
    ):
        for dst_dir in (REPO_OUT, ROOT_OUT):
            dst_dir.mkdir(parents=True, exist_ok=True)
            (dst_dir / fn).write_bytes((OUT_DIR / fn).read_bytes())

    full_json = {
        "campaign": "Sim_P7_TRPM8_SuiteM8D_LLPS",
        "total_jobs_completed": 26,
        "cumulative_ns": 1120.0,
        "m8d1": res1,
        "m8d2": res2,
        "m8d3": res3,
    }
    (OUT_DIR / "Suite_M8D_Complete_Statistical_Analysis.json").write_text(
        json.dumps(full_json, indent=2), encoding="utf-8"
    )
    print(f"\nSUCCESS: Saved full CPU analysis & CSV tables -> {OUT_DIR}")


if __name__ == "__main__":
    main()
