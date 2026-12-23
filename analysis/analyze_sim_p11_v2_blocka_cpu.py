"""
CPU-only full statistical & spatial-profile analysis of Sim_P11_v2 Block A
(Dilute 50 x 50 x 45 nm 2D-PM Quadruple Coacervate, k_dh-corrected physical lambda_D = 0.720 / 0.779 nm).
0% GPU load. Does NOT touch legacy pre-fix M8D1b_* trajectories inside Sim_P11_TRPM8_Wave2C_Polish.
"""
from __future__ import annotations

import csv
import json
import math
from pathlib import Path
from typing import Any

import numpy as np
from scipy import stats

P11V2 = Path(r"Z:\Matt\Sim_P11_v2_TRPM8_BlockA_kdh_Corrected")
P11V2_RES = P11V2 / "results"
OUT_M8D = Path(r"Z:\Matt\TRPM8_Osmo_Cold\06_LLPS_Scaffold_Client_Association_and_SimPlan\Suite_M8D_Completed_Results")
SCRATCH = Path(r"C:\Users\patel\.gemini\antigravity\brain\b01dc75c-51b2-4020-82a0-aab82693f3e0\scratch")

SPECIES = ["Cav13_CIDR", "Nav18_Loop12", "AKAP5_Bridge", "TRPM8_Star4"]

JOB_SPECS = [
    ("M8D1b_01_Dilute50nm_18C_Hyperosm_pH688_WT_s1", "WT_18C_pH688", "slab", 18.0, 6.88, 0.18),
    ("M8D1b_02_Dilute50nm_18C_Hyperosm_pH688_WT_s2", "WT_18C_pH688", "dispersed", 18.0, 6.88, 0.18),
    ("M8D1b_03_Dilute50nm_37C_PKA_Reset_pH730_s1", "PKA_37C_pH730", "slab", 37.0, 7.30, 0.15),
    ("M8D1b_04_Dilute50nm_37C_PKA_Reset_pH730_s2", "PKA_37C_pH730", "slab_s2", 37.0, 7.30, 0.15),
    ("M8D1b_05_Dilute50nm_18C_pH688_5R5Q_3AroA_s1", "Kill_5R5Q_3AroA", "slab", 18.0, 6.88, 0.18),
    ("M8D1b_06_Dilute50nm_18C_pH688_5R5Q_3AroA_s2", "Kill_5R5Q_3AroA", "slab_s2", 18.0, 6.88, 0.18),
]


def five_block_stats(arr: np.ndarray, n_blocks: int = 5):
    arr = np.asarray(arr, dtype=np.float64)
    chunks = np.array_split(arr, n_blocks)
    bmeans = np.array([float(np.mean(c)) for c in chunks], dtype=np.float64)
    return float(np.mean(arr)), float(np.std(bmeans, ddof=1) / math.sqrt(n_blocks)), bmeans.tolist()


def welch_p(a, b) -> float:
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    if len(a) < 2 or len(b) < 2:
        return float("nan")
    if np.std(a, ddof=1) < 1e-12 and np.std(b, ddof=1) < 1e-12:
        return 0.0 if abs(np.mean(a) - np.mean(b)) > 1e-9 else 1.0
    return float(stats.ttest_ind(a, b, equal_var=False).pvalue)


def center_profile_on_cav(cav_prof: np.ndarray, target_prof: np.ndarray) -> np.ndarray:
    """Circularly shift 50-bin (1 nm) x-profile so Cav1.3 circular COM is at bin 25 (x = 0 nm)."""
    n_f, n_b = cav_prof.shape
    angles = 2.0 * math.pi * (np.arange(n_b) + 0.5) / n_b
    cos_a, sin_a = np.cos(angles), np.sin(angles)
    out = np.zeros_like(target_prof, dtype=np.float64)
    for f in range(n_f):
        w = cav_prof[f]
        if np.sum(w) <= 0:
            out[f] = target_prof[f]
            continue
        ang = math.atan2(float(np.sum(w * sin_a)), float(np.sum(w * cos_a)))
        if ang < 0:
            ang += 2.0 * math.pi
        com_bin = int(round(ang / (2.0 * math.pi) * n_b)) % n_b
        shift = (n_b // 2) - com_bin
        out[f] = np.roll(target_prof[f], shift)
    return out


def safe_pearson(a: np.ndarray, b: np.ndarray) -> float:
    if np.std(a) < 1e-12 or np.std(b) < 1e-12:
        return 0.0
    return float(np.corrcoef(a, b)[0, 1])


def analyze_job(job_id: str, group: str, geom: str, temp_C: float, pH: float, ionic_M: float) -> dict[str, Any]:
    jdir = P11V2_RES / job_id
    js = json.loads((jdir / "result_summary.json").read_text(encoding="utf-8"))
    npz = np.load(jdir / "lateral_x_profiles.npz")

    # Runner uses second half (frames 50..100 = 25..50 ns) for equilibrated slab stats;
    # verify exact agreement with runner f_core40 and also inspect frames 20..100 (10..50 ns).
    n_f, n_b = npz["Cav13_CIDR"].shape
    eq50 = n_f // 2  # frames 50..100 (25-50 ns)
    eq20 = n_f // 5  # frames 20..100 (10-50 ns)

    cav_raw = npz["Cav13_CIDR"].astype(np.float64)
    centered = {sp: center_profile_on_cav(cav_raw, npz[sp].astype(np.float64)) for sp in SPECIES}

    # Core40 = center 20 bins (bins 15..35, |x| <= 10 nm -> 40% of 50 nm box)
    # Rim = interface flanking bins (bins 10..15 and 35..40, 10 <= |x| <= 15 nm -> 20% of box)
    # Dilute = outer 20 bins (bins 0..10 and 40..50, |x| > 15 nm -> 40% of box)
    core_idx = np.arange(15, 35)
    rim_idx = np.concatenate([np.arange(10, 15), np.arange(35, 40)])
    dil_idx = np.concatenate([np.arange(0, 10), np.arange(40, 50)])

    sp_stats = {}
    mean_profiles = {}
    for sp in SPECIES:
        prof = centered[sp]
        prof_eq = prof[eq50:]
        tot = np.sum(prof_eq, axis=1)
        f_core_t = np.sum(prof_eq[:, core_idx], axis=1) / np.maximum(tot, 1e-12)
        f_rim_t = np.sum(prof_eq[:, rim_idx], axis=1) / np.maximum(tot, 1e-12)
        f_dil_t = np.sum(prof_eq[:, dil_idx], axis=1) / np.maximum(tot, 1e-12)

        # Also check 10-50 ns window
        prof_eq20 = prof[eq20:]
        f_core20_t = np.sum(prof_eq20[:, core_idx], axis=1) / np.maximum(np.sum(prof_eq20, axis=1), 1e-12)

        fc_m, fc_sem, fc_blks = five_block_stats(f_core_t, 5)
        fr_m, fr_sem, fr_blks = five_block_stats(f_rim_t, 5)
        fd_m, fd_sem, fd_blks = five_block_stats(f_dil_t, 5)

        # Ratio-of-means Kp (zero divide-by-zero block blowup!)
        # Note: core_idx (20 bins) and dil_idx (20 bins) have equal width; rim_idx has 10 bins (2x per-bin factor)
        c_core_bins = np.mean(prof_eq[:, core_idx], axis=1)
        c_rim_bins = np.mean(prof_eq[:, rim_idx], axis=1)
        c_dil_bins = np.mean(prof_eq[:, dil_idx], axis=1)
        kp_core_rom = float(np.mean(c_core_bins) / max(np.mean(c_dil_bins), 1e-9))
        kp_rim_rom = float(np.mean(c_rim_bins) / max(np.mean(c_dil_bins), 1e-9))

        # Per-block ratio-of-means Kp (stable even if single frame has c_dil=0)
        blk_kp_core = []
        blk_kp_rim = []
        for cc, cr, cd in zip(np.array_split(c_core_bins, 5), np.array_split(c_rim_bins, 5), np.array_split(c_dil_bins, 5)):
            denom = float(np.mean(cd))
            blk_kp_core.append(float(np.mean(cc) / max(denom, 1e-6)))
            blk_kp_rim.append(float(np.mean(cr) / max(denom, 1e-6)))

        # Enrichment factor relative to uniform (f_core40 / 0.40) -> bounded [0, 2.5], clean!
        enrich_core = fc_m / 0.40

        sp_stats[sp] = {
            "runner_Kp_core": float(js[f"Kp_{sp}"]),
            "runner_Kp_rim": float(js[f"Kp_rim_{sp}"]),
            "runner_c_dense": float(js[f"c_dense_{sp}"]),
            "runner_c_dil_raw": float(js[f"c_dil_raw_{sp}"]),
            "runner_f_core40": float(js[f"f_core40_{sp}"]),
            "recomp_f_core40_mean": round(fc_m, 4),
            "recomp_f_core40_bsem": round(fc_sem, 4),
            "recomp_f_core40_blocks": [round(x, 4) for x in fc_blks],
            "recomp_f_core40_10to50ns": round(float(np.mean(f_core20_t)), 4),
            "f_rim20_mean": round(fr_m, 4),
            "f_rim20_bsem": round(fr_sem, 4),
            "f_dil40_mean": round(fd_m, 4),
            "f_dil40_bsem": round(fd_sem, 4),
            "enrich_core_vs_uniform": round(enrich_core, 3),
            "Kp_core_ratio_of_means": round(kp_core_rom, 3),
            "Kp_rim_ratio_of_means": round(kp_rim_rom, 3),
            "Kp_core_blocks_rom": [round(x, 3) for x in blk_kp_core],
            "Kp_rim_blocks_rom": [round(x, 3) for x in blk_kp_rim],
        }
        mean_profiles[sp] = np.mean(prof_eq, axis=0).tolist()

    # Cross-species 1D lateral profile correlations (frame-by-frame across equilibrated 25-50 ns)
    pair_corrs = {}
    for s1, s2 in [("Cav13_CIDR", "TRPM8_Star4"), ("Cav13_CIDR", "Nav18_Loop12"), ("Cav13_CIDR", "AKAP5_Bridge"), ("TRPM8_Star4", "Nav18_Loop12")]:
        rs = np.array([safe_pearson(centered[s1][f], centered[s2][f]) for f in range(eq50, n_f)])
        rm, rsem, rblks = five_block_stats(rs, 5)
        # Also correlation of time-averaged centered profiles
        r_mean_prof = safe_pearson(np.mean(centered[s1][eq50:], axis=0), np.mean(centered[s2][eq50:], axis=0))
        pair_corrs[f"{s1}__x__{s2}"] = {
            "mean_frame_r": round(rm, 4),
            "bsem": round(rsem, 4),
            "blocks": [round(x, 4) for x in rblks],
            "mean_profile_r": round(r_mean_prof, 4),
        }

    # Check convergence: first half of eq (25-37.5 ns) vs second half (37.5-50 ns)
    f_trp_eq = np.sum(centered["TRPM8_Star4"][eq50:, core_idx], axis=1) / np.maximum(np.sum(centered["TRPM8_Star4"][eq50:], axis=1), 1e-12)
    q3_f = float(np.mean(f_trp_eq[: len(f_trp_eq) // 2]))
    q4_f = float(np.mean(f_trp_eq[len(f_trp_eq) // 2 :]))

    return {
        "job_id": job_id,
        "group": group,
        "init_geometry": geom,
        "temperature_C": temp_C,
        "pH": pH,
        "ionic_M": ionic_M,
        "debye_length_nm": float(js["debye_length_nm"]),
        "particle_count": int(js["particle_count"]),
        "elapsed_min": float(js["elapsed_min"]),
        "runner_r_xy_Cav13_Nav18": float(js["r_xy_Cav13_Nav18"]),
        "TRPM8_f_core40_Q3_vs_Q4": [round(q3_f, 4), round(q4_f, 4)],
        "species": sp_stats,
        "pair_corrs": pair_corrs,
        "mean_profiles_50bins": mean_profiles,
        "x_centers_nm": (np.arange(n_b) - n_b / 2.0 + 0.5).tolist(),
    }


def main():
    jobs = [analyze_job(*sp) for sp in JOB_SPECS]

    print("=== SIM_P11_V2 BLOCK A (k_dh-CORRECTED PHYSICAL lambda_D = 0.720 / 0.779 nm) ===")
    for j in jobs:
        t = j["species"]["TRPM8_Star4"]
        c = j["species"]["Cav13_CIDR"]
        n = j["species"]["Nav18_Loop12"]
        a = j["species"]["AKAP5_Bridge"]
        r_ct = j["pair_corrs"]["Cav13_CIDR__x__TRPM8_Star4"]["mean_profile_r"]
        r_cn = j["pair_corrs"]["Cav13_CIDR__x__Nav18_Loop12"]["mean_profile_r"]
        print(
            f"  {j['job_id']:44s} | lD={j['debye_length_nm']:.3f} nm | "
            f"TRPM8: Kp_core={t['runner_Kp_core']:6.2f} (rim={t['runner_Kp_rim']:6.2f}) f40={t['runner_f_core40']:.3f}±{t['recomp_f_core40_bsem']:.3f} (Q3->Q4: {j['TRPM8_f_core40_Q3_vs_Q4'][0]:.2f}->{j['TRPM8_f_core40_Q3_vs_Q4'][1]:.2f}) | "
            f"Cav13: Kp={c['runner_Kp_core']:6.2f} f40={c['runner_f_core40']:.3f} | "
            f"Nav18: Kp={n['runner_Kp_core']:5.2f} f40={n['runner_f_core40']:.3f} | "
            f"AKAP5: Kp={a['runner_Kp_core']:5.2f} f40={a['runner_f_core40']:.3f} | "
            f"r_prof(C,T)={r_ct:+.3f} r_xy(C,N)={j['runner_r_xy_Cav13_Nav18']:+.3f} (r_prof={r_cn:+.3f})"
        )

    # Group pooled summaries (n=2 seeds per condition, 10 equilibrated blocks per condition)
    groups = {}
    for gname in ["WT_18C_pH688", "PKA_37C_pH730", "Kill_5R5Q_3AroA"]:
        gjobs = [j for j in jobs if j["group"] == gname]
        gd = {"group": gname, "n_jobs": len(gjobs), "species": {}}
        for sp in SPECIES:
            f40_reps = [j["species"][sp]["recomp_f_core40_mean"] for j in gjobs]
            f40_blks = [b for j in gjobs for b in j["species"][sp]["recomp_f_core40_blocks"]]
            kp_reps = [j["species"][sp]["runner_Kp_core"] for j in gjobs]
            kpr_reps = [j["species"][sp]["runner_Kp_rim"] for j in gjobs]
            gd["species"][sp] = {
                "f_core40_mean": round(float(np.mean(f40_reps)), 4),
                "f_core40_rep_sem": round(float(np.std(f40_reps, ddof=1) / math.sqrt(len(f40_reps))), 4),
                "f_core40_blk_sem": round(float(np.std(f40_blks, ddof=1) / math.sqrt(len(f40_blks))), 4),
                "f_core40_blocks": f40_blks,
                "Kp_core_geomean": round(float(np.exp(np.mean(np.log(np.maximum(kp_reps, 1e-6))))), 3),
                "Kp_core_reps": kp_reps,
                "Kp_rim_geomean": round(float(np.exp(np.mean(np.log(np.maximum(kpr_reps, 1e-6))))), 3),
                "Kp_rim_reps": kpr_reps,
            }
        r_ct_blks = [b for j in gjobs for b in j["pair_corrs"]["Cav13_CIDR__x__TRPM8_Star4"]["blocks"]]
        r_cn_blks = [b for j in gjobs for b in j["pair_corrs"]["Cav13_CIDR__x__Nav18_Loop12"]["blocks"]]
        gd["r_frame_Cav13_TRPM8"] = {"mean": round(float(np.mean(r_ct_blks)), 4), "bsem": round(float(np.std(r_ct_blks, ddof=1) / math.sqrt(len(r_ct_blks))), 4), "blocks": r_ct_blks}
        gd["r_frame_Cav13_Nav18"] = {"mean": round(float(np.mean(r_cn_blks)), 4), "bsem": round(float(np.std(r_cn_blks, ddof=1) / math.sqrt(len(r_cn_blks))), 4), "blocks": r_cn_blks}
        gd["r_xy_Cav13_Nav18_reps"] = [j["runner_r_xy_Cav13_Nav18"] for j in gjobs]
        groups[gname] = gd

    # Statistical contrasts across the 10 equilibrated blocks (n=2 jobs x 5 blocks)
    contrasts = []
    specs_c = [
        ("WT (18 C pH 6.88) vs. PKA/PKC Reset (37 C pH 7.30) — TRPM8 f_core40", "WT_18C_pH688", "PKA_37C_pH730", "TRPM8_Star4"),
        ("WT (18 C pH 6.88) vs. 5R->5Q+3AroA Kill-Switch — TRPM8 f_core40", "WT_18C_pH688", "Kill_5R5Q_3AroA", "TRPM8_Star4"),
        ("WT (18 C pH 6.88) vs. PKA/PKC Reset (37 C pH 7.30) — Cav1.3 f_core40", "WT_18C_pH688", "PKA_37C_pH730", "Cav13_CIDR"),
        ("WT (18 C pH 6.88) vs. 5R->5Q+3AroA Kill-Switch — Cav1.3 f_core40 (Scaffold Preserved)", "WT_18C_pH688", "Kill_5R5Q_3AroA", "Cav13_CIDR"),
        ("5R->5Q+3AroA Kill-Switch vs. PKA/PKC Reset — Cav1.3 f_core40", "Kill_5R5Q_3AroA", "PKA_37C_pH730", "Cav13_CIDR"),
        ("WT (18 C pH 6.88) vs. PKA/PKC Reset — Nav1.8 f_core40", "WT_18C_pH688", "PKA_37C_pH730", "Nav18_Loop12"),
        ("5R->5Q+3AroA Kill-Switch vs. PKA/PKC Reset — Nav1.8 f_core40", "Kill_5R5Q_3AroA", "PKA_37C_pH730", "Nav18_Loop12"),
    ]
    print("\n=== BLOCK A POOLED 10-BLOCK STATISTICAL CONTRASTS (BOUNDED f_core40; Uniform = 0.400) ===")
    for lbl, g1, g2, sp in specs_c:
        b1 = groups[g1]["species"][sp]["f_core40_blocks"]
        b2 = groups[g2]["species"][sp]["f_core40_blocks"]
        m1, se1 = float(np.mean(b1)), float(np.std(b1, ddof=1) / math.sqrt(len(b1)))
        m2, se2 = float(np.mean(b2)), float(np.std(b2, ddof=1) / math.sqrt(len(b2)))
        pw = welch_p(b1, b2)
        pmwu = float(stats.mannwhitneyu(b1, b2, alternative="two-sided").pvalue)
        row = {
            "contrast": lbl, "species": sp, "g1": g1, "g2": g2,
            "m1_f40": round(m1, 4), "se1": round(se1, 4),
            "m2_f40": round(m2, 4), "se2": round(se2, 4),
            "delta_f40": round(m2 - m1, 4),
            "g1_Kp_geomean": groups[g1]["species"][sp]["Kp_core_geomean"],
            "g2_Kp_geomean": groups[g2]["species"][sp]["Kp_core_geomean"],
            "welch_p_10blk": pw, "mwu_p_10blk": pmwu,
        }
        contrasts.append(row)
        print(f"  {lbl:78s} | {m1:.3f}±{se1:.3f} -> {m2:.3f}±{se2:.3f} (Kp_geo: {row['g1_Kp_geomean']:.2f}->{row['g2_Kp_geomean']:.2f}) | p_welch={pw:.3e} | p_mwu={pmwu:.3e}")

    # Also add r_frame(Cav1.3, TRPM8) & r_frame(Cav1.3, Nav1.8) contrasts
    for lbl, g1, g2, key in [
        ("WT vs. PKA/PKC Reset — r_x(Cav1.3, TRPM8)", "WT_18C_pH688", "PKA_37C_pH730", "r_frame_Cav13_TRPM8"),
        ("WT vs. 5R->5Q+3AroA — r_x(Cav1.3, TRPM8)", "WT_18C_pH688", "Kill_5R5Q_3AroA", "r_frame_Cav13_TRPM8"),
        ("5R->5Q+3AroA vs. PKA/PKC Reset — r_x(Cav1.3, Nav1.8)", "Kill_5R5Q_3AroA", "PKA_37C_pH730", "r_frame_Cav13_Nav18"),
        ("WT vs. PKA/PKC Reset — r_x(Cav1.3, Nav1.8)", "WT_18C_pH688", "PKA_37C_pH730", "r_frame_Cav13_Nav18"),
    ]:
        b1, b2 = groups[g1][key]["blocks"], groups[g2][key]["blocks"]
        m1, se1 = float(np.mean(b1)), float(np.std(b1, ddof=1) / math.sqrt(len(b1)))
        m2, se2 = float(np.mean(b2)), float(np.std(b2, ddof=1) / math.sqrt(len(b2)))
        pw = welch_p(b1, b2)
        pmwu = float(stats.mannwhitneyu(b1, b2, alternative="two-sided").pvalue)
        contrasts.append({
            "contrast": lbl, "species": key, "g1": g1, "g2": g2,
            "m1_f40": round(m1, 4), "se1": round(se1, 4),
            "m2_f40": round(m2, 4), "se2": round(se2, 4),
            "delta_f40": round(m2 - m1, 4),
            "g1_Kp_geomean": "", "g2_Kp_geomean": "",
            "welch_p_10blk": pw, "mwu_p_10blk": pmwu,
        })
        print(f"  {lbl:78s} | {m1:+.3f}±{se1:.3f} -> {m2:+.3f}±{se2:.3f} | p_welch={pw:.3e} | p_mwu={pmwu:.3e}")

    # Export clean CSVs + JSON
    c1_path = OUT_M8D / "Table_M8D_1b_Dilute50nm_2DPM_kdhCorrected_6Jobs.csv"
    with c1_path.open("w", newline="", encoding="utf-8") as f:
        fields = [
            "job_id", "group", "init_geometry", "temp_C", "pH", "ionic_M", "debye_length_nm", "particle_count",
            "TRPM8_Kp_core", "TRPM8_Kp_rim", "TRPM8_f_core40", "TRPM8_f_core40_bsem", "TRPM8_c_dense", "TRPM8_c_dil_raw",
            "Cav13_Kp_core", "Cav13_f_core40", "Cav13_f_core40_bsem",
            "Nav18_Kp_core", "Nav18_f_core40", "Nav18_f_core40_bsem",
            "AKAP5_Kp_core", "AKAP5_f_core40",
            "r_xy_Cav13_Nav18", "r_prof_Cav13_TRPM8", "r_prof_Cav13_Nav18", "r_frame_Cav13_TRPM8",
        ]
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        for j in jobs:
            t, c, n, a = [j["species"][s] for s in SPECIES]
            w.writerow({
                "job_id": j["job_id"], "group": j["group"], "init_geometry": j["init_geometry"],
                "temp_C": j["temperature_C"], "pH": j["pH"], "ionic_M": j["ionic_M"],
                "debye_length_nm": j["debye_length_nm"], "particle_count": j["particle_count"],
                "TRPM8_Kp_core": t["runner_Kp_core"], "TRPM8_Kp_rim": t["runner_Kp_rim"],
                "TRPM8_f_core40": t["runner_f_core40"], "TRPM8_f_core40_bsem": t["recomp_f_core40_bsem"],
                "TRPM8_c_dense": t["runner_c_dense"], "TRPM8_c_dil_raw": t["runner_c_dil_raw"],
                "Cav13_Kp_core": c["runner_Kp_core"], "Cav13_f_core40": c["runner_f_core40"], "Cav13_f_core40_bsem": c["recomp_f_core40_bsem"],
                "Nav18_Kp_core": n["runner_Kp_core"], "Nav18_f_core40": n["runner_f_core40"], "Nav18_f_core40_bsem": n["recomp_f_core40_bsem"],
                "AKAP5_Kp_core": a["runner_Kp_core"], "AKAP5_f_core40": a["runner_f_core40"],
                "r_xy_Cav13_Nav18": j["runner_r_xy_Cav13_Nav18"],
                "r_prof_Cav13_TRPM8": j["pair_corrs"]["Cav13_CIDR__x__TRPM8_Star4"]["mean_profile_r"],
                "r_prof_Cav13_Nav18": j["pair_corrs"]["Cav13_CIDR__x__Nav18_Loop12"]["mean_profile_r"],
                "r_frame_Cav13_TRPM8": j["pair_corrs"]["Cav13_CIDR__x__TRPM8_Star4"]["mean_frame_r"],
            })

    c2_path = OUT_M8D / "Table_M8D_1b_Dilute50nm_Statistical_Contrasts.csv"
    with c2_path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(contrasts[0].keys()))
        w.writeheader()
        w.writerows(contrasts)

    out_json = {
        "campaign": "Sim_P11_v2_TRPM8_BlockA_kdh_Corrected",
        "audit_fix": "Exact Debye-Huckel k_dh (lambda_D = 0.720 nm @ 180 mM, 0.779 nm @ 150 mM; zero /1000.0 artifact)",
        "total_jobs": len(jobs),
        "total_ns": 300.0,
        "groups": groups,
        "contrasts": contrasts,
        "jobs": jobs,
    }
    (OUT_M8D / "Suite_M8D_1b_Dilute50nm_kdhCorrected_Analysis.json").write_text(json.dumps(out_json, indent=2), encoding="utf-8")
    (SCRATCH / "sim_p11_v2_blocka_results.json").write_text(json.dumps(out_json, indent=2), encoding="utf-8")
    print(f"\n[OK] Exported {c1_path.name}, {c2_path.name}, and JSON caches cleanly (0% GPU load).")


if __name__ == "__main__":
    main()
