"""
CPU-only full statistical & z-profile analysis of Suite M8D-2b
(7 k_dh-corrected 3D binary Cav1.3/Cav1.2 + Nav1.8 miscibility slabs, lambda_D = 0.7885 / 0.7785 nm).
0% GPU load.
"""
from __future__ import annotations

import csv
import json
import math
from pathlib import Path
from typing import Any

import numpy as np
from scipy import stats

ROOT = Path(r"Z:\Matt\Sim_Audit_kdh_PDE_TRPM8_Closure")
RES = ROOT / "results"
OUT_M8D = Path(r"Z:\Matt\TRPM8_Osmo_Cold\06_LLPS_Scaffold_Client_Association_and_SimPlan\Suite_M8D_Completed_Results")
SCRATCH = Path(r"C:\Users\patel\.gemini\antigravity\brain\b01dc75c-51b2-4020-82a0-aab82693f3e0\scratch")

JOBS = [
    ("M8D2b_13_Cav13_Nav18_pH688_18C_slab", "Cav13_WT_pH688_slab", "Cav13_CIDR", "Nav18_Loop12", 18.0, 6.88, "slab"),
    ("M8D2b_14_Cav13_Nav18_pH688_18C_dispersed", "Cav13_WT_pH688_disp", "Cav13_CIDR", "Nav18_Loop12", 18.0, 6.88, "dispersed"),
    ("M8D2b_15_Cav13_Nav18_pH730_18C_RestPhysiolCtrl_slab", "Cav13_WT_pH730_slab", "Cav13_CIDR", "Nav18_Loop12", 18.0, 7.30, "slab"),
    ("M8D2b_16_Cav12_Nav18_pH688_18C_slab", "Cav12_WT_pH688_slab", "Cav12_CIDR", "Nav18_Loop12", 18.0, 6.88, "slab"),
    ("M8D2b_17_Cav12_Nav18_pH688_18C_dispersed", "Cav12_WT_pH688_disp", "Cav12_CIDR", "Nav18_Loop12", 18.0, 6.88, "dispersed"),
    ("M8D2b_19_Cav12_Nav18_pH730_18C_RestPhysiolCtrl_slab", "Cav12_WT_pH730_slab", "Cav12_CIDR", "Nav18_Loop12", 18.0, 7.30, "slab"),
    ("M8D2b_18_Cav12_Nav18_PKA_Phospho_37C_pH730_slab", "Cav12_PKA_37C_pH730", "Cav12_CIDR_pS", "Nav18_Loop12_6pS", 37.0, 7.30, "slab"),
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


def center_z_profile(ref_prof: np.ndarray, tgt_prof: np.ndarray) -> np.ndarray:
    n_f, n_b = ref_prof.shape
    ang_grid = 2.0 * math.pi * (np.arange(n_b) + 0.5) / n_b
    ca, sa = np.cos(ang_grid), np.sin(ang_grid)
    out = np.zeros_like(tgt_prof, dtype=np.float64)
    for f in range(n_f):
        w = ref_prof[f]
        if np.sum(w) <= 0:
            out[f] = tgt_prof[f]
            continue
        ang = math.atan2(float(np.sum(w * sa)), float(np.sum(w * ca)))
        if ang < 0:
            ang += 2.0 * math.pi
        com_bin = int(round(ang / (2.0 * math.pi) * n_b)) % n_b
        out[f] = np.roll(tgt_prof[f], (n_b // 2) - com_bin)
    return out


def safe_pearson(a: np.ndarray, b: np.ndarray) -> float:
    if np.std(a) < 1e-12 or np.std(b) < 1e-12:
        return 0.0
    return float(np.corrcoef(a, b)[0, 1])


def analyze_job(job_id: str, short_id: str, cav_key: str, nav_key: str, temp_C: float, pH: float, geom: str) -> dict[str, Any]:
    jdir = RES / job_id
    js = json.loads((jdir / "result_summary.json").read_text(encoding="utf-8"))
    npz = np.load(jdir / "species_z_profiles.npz")
    lz_nm = float(npz["lz_nm"])

    cav_raw = npz[cav_key].astype(np.float64)
    nav_raw = npz[nav_key].astype(np.float64)
    n_f, n_b = cav_raw.shape
    eq = n_f // 2  # frames 50..100 (25-50 ns)

    tot_raw = cav_raw + nav_raw
    cav_c = center_z_profile(tot_raw, cav_raw)
    nav_c = center_z_profile(tot_raw, nav_raw)

    # Center 40% core bins (32 of 80 bins: 24..56), outer 40% dilute bins (0..16 & 64..80)
    n_core = int(round(0.40 * n_b))  # 32
    lo = (n_b - n_core) // 2         # 24
    hi = lo + n_core                 # 56
    core_idx = np.arange(lo, hi)
    dil_idx = np.concatenate([np.arange(0, 16), np.arange(64, n_b)])

    def sp_metrics(prof_c: np.ndarray, sp_key: str):
        peq = prof_c[eq:]
        f40_t = np.sum(peq[:, core_idx], axis=1) / np.maximum(np.sum(peq, axis=1), 1e-12)
        cdil_t = np.mean(peq[:, dil_idx], axis=1)
        cden_t = np.mean(peq[:, core_idx], axis=1)
        f40_m, f40_sem, f40_blks = five_block_stats(f40_t, 5)
        cdil_m, cdil_sem, cdil_blks = five_block_stats(cdil_t, 5)
        cden_m, cden_sem, cden_blks = five_block_stats(cden_t, 5)
        q3_f40 = float(np.mean(f40_t[: len(f40_t) // 2]))
        q4_f40 = float(np.mean(f40_t[len(f40_t) // 2 :]))
        return {
            "runner_Kp_core": float(js[f"Kp_core_{sp_key}"]),
            "runner_c_dense": float(js[f"c_dense_{sp_key}"]),
            "runner_c_dil_raw": float(js[f"c_dil_raw_{sp_key}"]),
            "runner_f_core40": float(js[f"f_core40_{sp_key}"]),
            "recomp_f_core40_mean": round(f40_m, 4),
            "recomp_f_core40_bsem": round(f40_sem, 4),
            "recomp_f_core40_blocks": [round(x, 4) for x in f40_blks],
            "c_dil_bsem": round(cdil_sem, 4),
            "c_dil_blocks": [round(x, 4) for x in cdil_blks],
            "c_dense_bsem": round(cden_sem, 4),
            "q3_to_q4_f40": [round(q3_f40, 4), round(q4_f40, 4)],
            "mean_z_profile": np.mean(peq, axis=0).tolist(),
        }

    # Frame-by-frame r_misc_z across equilibrated frames 50..100
    r_frame_t = np.array([safe_pearson(cav_c[f], nav_c[f]) for f in range(eq, n_f)])
    rf_m, rf_sem, rf_blks = five_block_stats(r_frame_t, 5)
    r_prof = safe_pearson(np.mean(cav_c[eq:], axis=0), np.mean(nav_c[eq:], axis=0))

    z_centers = ((np.arange(n_b) + 0.5) / n_b - 0.5) * lz_nm

    return {
        "job_id": job_id,
        "short_id": short_id,
        "cav_key": cav_key,
        "nav_key": nav_key,
        "temp_C": temp_C,
        "pH": pH,
        "ionic_M": float(js["ionic_M"]),
        "debye_length_nm": float(js["debye_length_nm"]),
        "init_geometry": geom,
        "box_nm": js["box_nm"],
        "lz_nm": round(lz_nm, 2),
        "particle_count": int(js["particle_count"]),
        "elapsed_min": float(js["elapsed_min"]),
        "runner_r_misc_z": float(js["r_misc_z"]),
        "recomp_r_frame_mean": round(rf_m, 4),
        "recomp_r_frame_bsem": round(rf_sem, 4),
        "recomp_r_frame_blocks": [round(x, 4) for x in rf_blks],
        "recomp_r_prof": round(r_prof, 4),
        "Kp_total_complex": float(js["Kp_total_complex"]),
        "slab_order_O": float(js["slab_order_O"]),
        "c_dense_total_mg_mL": float(js["c_dense_total_mg_mL"]),
        "cav": sp_metrics(cav_c, cav_key),
        "nav": sp_metrics(nav_c, nav_key),
        "z_centers_nm": [round(float(z), 3) for z in z_centers],
    }


def main():
    jobs = [analyze_job(*spec) for spec in JOBS]
    by_short = {j["short_id"]: j for j in jobs}

    print("=== M8D-2b (7 k_dh-CORRECTED 3D BINARY SLABS, EXACT lambda_D = 0.7885 / 0.7785 nm) ===")
    for j in jobs:
        c, n = j["cav"], j["nav"]
        print(
            f"  {j['short_id']:22s} | lD={j['debye_length_nm']:.4f} | Lz={j['lz_nm']:6.1f} | "
            f"Cav: Kp={c['runner_Kp_core']:6.2f} f40={c['runner_f_core40']:.3f}±{c['recomp_f_core40_bsem']:.3f} | "
            f"Nav1.8: Kp={n['runner_Kp_core']:6.2f} cdil={n['runner_c_dil_raw']:5.2f} f40={n['runner_f_core40']:.3f}±{n['recomp_f_core40_bsem']:.3f} (Q3->Q4 {n['q3_to_q4_f40'][0]:.2f}->{n['q3_to_q4_f40'][1]:.2f}) | "
            f"r_misc={j['runner_r_misc_z']:+.3f} (frame {j['recomp_r_frame_mean']:+.3f}±{j['recomp_r_frame_bsem']:.3f}, prof {j['recomp_r_prof']:+.3f})"
        )

    # Statistical contrasts (5-block and pooled 15-block Welch t-test + Mann-Whitney U)
    contrasts = []
    def add_c(lbl, metric, b1, b2, m1_lbl, m2_lbl):
        a, b = np.asarray(b1, float), np.asarray(b2, float)
        m1, se1 = float(np.mean(a)), float(np.std(a, ddof=1) / math.sqrt(len(a)))
        m2, se2 = float(np.mean(b)), float(np.std(b, ddof=1) / math.sqrt(len(b)))
        pw = welch_p(a, b)
        pmwu = float(stats.mannwhitneyu(a, b, alternative="two-sided").pvalue)
        contrasts.append({
            "contrast": lbl, "metric": metric, "ref_group": m1_lbl, "test_group": m2_lbl,
            "n_blk_ref": len(a), "n_blk_test": len(b),
            "ref_mean": round(m1, 4), "ref_sem": round(se1, 4),
            "test_mean": round(m2, 4), "test_sem": round(se2, 4),
            "delta": round(m2 - m1, 4), "welch_p_blk": pw, "mwu_p_blk": pmwu,
        })
        print(f"  {lbl:72s} | {m1:.3f}±{se1:.3f} -> {m2:.3f}±{se2:.3f} | p_W={pw:.3e} | p_MWU={pmwu:.3e}")

    print("\n=== M8D-2b STATISTICAL CONTRASTS ===")
    # Cav1.2 WT (pooled all 3 WT arms: 16, 17, 19) vs Cav1.2 PKA 37C (18)
    c12_wt_nav_f40 = [x for k in ("Cav12_WT_pH688_slab", "Cav12_WT_pH688_disp", "Cav12_WT_pH730_slab") for x in by_short[k]["nav"]["recomp_f_core40_blocks"]]
    c12_wt_nav_cdil = [x for k in ("Cav12_WT_pH688_slab", "Cav12_WT_pH688_disp", "Cav12_WT_pH730_slab") for x in by_short[k]["nav"]["c_dil_blocks"]]
    c12_wt_cav_f40 = [x for k in ("Cav12_WT_pH688_slab", "Cav12_WT_pH688_disp", "Cav12_WT_pH730_slab") for x in by_short[k]["cav"]["recomp_f_core40_blocks"]]
    c12_wt_r = [x for k in ("Cav12_WT_pH688_slab", "Cav12_WT_pH688_disp", "Cav12_WT_pH730_slab") for x in by_short[k]["recomp_r_frame_blocks"]]

    pka = by_short["Cav12_PKA_37C_pH730"]
    add_c("Cav1.2 WT (All 3, 18C) vs PKA 37C (M8D2b_18) — Nav1.8 f_core40", "Nav18_f_core40", c12_wt_nav_f40, pka["nav"]["recomp_f_core40_blocks"], "Cav12_WT_3arms", "Cav12_PKA_37C")
    add_c("Cav1.2 WT (All 3, 18C) vs PKA 37C (M8D2b_18) — Nav1.8 c_dil_raw", "Nav18_c_dil_raw", c12_wt_nav_cdil, pka["nav"]["c_dil_blocks"], "Cav12_WT_3arms", "Cav12_PKA_37C")
    add_c("Cav1.2 WT (All 3, 18C) vs PKA 37C (M8D2b_18) — r_misc_z (frame)", "r_misc_z_frame", c12_wt_r, pka["recomp_r_frame_blocks"], "Cav12_WT_3arms", "Cav12_PKA_37C")
    add_c("Cav1.2 WT (All 3, 18C) vs PKA 37C (M8D2b_18) — Cav1.2 f_core40", "Cav12_f_core40", c12_wt_cav_f40, pka["cav"]["recomp_f_core40_blocks"], "Cav12_WT_3arms", "Cav12_PKA_37C")
    add_c("Cav1.2 WT pH 7.30 slab (19) vs PKA 37C pH 7.30 (18) — Nav1.8 f_core40", "Nav18_f_core40", by_short["Cav12_WT_pH730_slab"]["nav"]["recomp_f_core40_blocks"], pka["nav"]["recomp_f_core40_blocks"], "M8D2b_19", "M8D2b_18")
    add_c("Cav1.2 WT pH 7.30 slab (19) vs PKA 37C pH 7.30 (18) — r_misc_z", "r_misc_z_frame", by_short["Cav12_WT_pH730_slab"]["recomp_r_frame_blocks"], pka["recomp_r_frame_blocks"], "M8D2b_19", "M8D2b_18")
    add_c("Cav1.2 WT pH 6.88 slab (16) vs PKA 37C pH 7.30 (18) — Nav1.8 f_core40", "Nav18_f_core40", by_short["Cav12_WT_pH688_slab"]["nav"]["recomp_f_core40_blocks"], pka["nav"]["recomp_f_core40_blocks"], "M8D2b_16", "M8D2b_18")
    add_c("Cav1.2 WT pH 6.88 slab (16) vs disp (17) — Nav1.8 f_core40 (Bidirectional)", "Nav18_f_core40", by_short["Cav12_WT_pH688_slab"]["nav"]["recomp_f_core40_blocks"], by_short["Cav12_WT_pH688_disp"]["nav"]["recomp_f_core40_blocks"], "M8D2b_16", "M8D2b_17")
    add_c("Cav1.3 WT pH 6.88 slab (13) vs disp (14) — r_misc_z (Bidirectional)", "r_misc_z_frame", by_short["Cav13_WT_pH688_slab"]["recomp_r_frame_blocks"], by_short["Cav13_WT_pH688_disp"]["recomp_r_frame_blocks"], "M8D2b_13", "M8D2b_14")
    add_c("Cav1.3 WT pH 7.30 slab (15) vs pH 6.88 slab (13) — Nav1.8 f_core40", "Nav18_f_core40", by_short["Cav13_WT_pH730_slab"]["nav"]["recomp_f_core40_blocks"], by_short["Cav13_WT_pH688_slab"]["nav"]["recomp_f_core40_blocks"], "M8D2b_15", "M8D2b_13")

    # Export clean CSVs + JSON
    c1 = OUT_M8D / "Table_M8D_2b_Binary_3D_Miscibility_kdhCorrected_7Jobs.csv"
    with c1.open("w", newline="", encoding="utf-8") as f:
        fields = [
            "job_id", "short_id", "temp_C", "pH", "ionic_M", "debye_length_nm", "init_geometry", "lz_nm", "particle_count",
            "Cav_Kp_core", "Cav_f_core40", "Cav_f_core40_bsem", "Cav_c_dense", "Cav_c_dil_raw",
            "Nav18_Kp_core", "Nav18_f_core40", "Nav18_f_core40_bsem", "Nav18_c_dense", "Nav18_c_dil_raw",
            "r_misc_z_runner", "r_misc_z_frame_mean", "r_misc_z_frame_bsem", "r_misc_z_prof",
            "Kp_total_complex", "slab_order_O",
        ]
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        for j in jobs:
            c, n = j["cav"], j["nav"]
            w.writerow({
                "job_id": j["job_id"], "short_id": j["short_id"],
                "temp_C": j["temp_C"], "pH": j["pH"], "ionic_M": j["ionic_M"],
                "debye_length_nm": j["debye_length_nm"], "init_geometry": j["init_geometry"],
                "lz_nm": j["lz_nm"], "particle_count": j["particle_count"],
                "Cav_Kp_core": c["runner_Kp_core"], "Cav_f_core40": c["runner_f_core40"],
                "Cav_f_core40_bsem": c["recomp_f_core40_bsem"], "Cav_c_dense": c["runner_c_dense"], "Cav_c_dil_raw": c["runner_c_dil_raw"],
                "Nav18_Kp_core": n["runner_Kp_core"], "Nav18_f_core40": n["runner_f_core40"],
                "Nav18_f_core40_bsem": n["recomp_f_core40_bsem"], "Nav18_c_dense": n["runner_c_dense"], "Nav18_c_dil_raw": n["runner_c_dil_raw"],
                "r_misc_z_runner": j["runner_r_misc_z"], "r_misc_z_frame_mean": j["recomp_r_frame_mean"],
                "r_misc_z_frame_bsem": j["recomp_r_frame_bsem"], "r_misc_z_prof": j["recomp_r_prof"],
                "Kp_total_complex": j["Kp_total_complex"], "slab_order_O": j["slab_order_O"],
            })

    c2 = OUT_M8D / "Table_M8D_2b_Binary_3D_Statistical_Contrasts.csv"
    with c2.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(contrasts[0].keys()))
        w.writeheader()
        w.writerows(contrasts)

    out_j = {
        "campaign": "Sim_Audit_kdh_PDE_TRPM8_Closure (Suite M8D-2b)",
        "audit_fix": "Exact Debye-Huckel k_dh (lambda_D = 0.7885 nm @ 18 C / 150 mM; 0.7785 nm @ 37 C / 150 mM)",
        "total_jobs": len(jobs),
        "total_ns": 350.0,
        "contrasts": contrasts,
        "jobs": jobs,
    }
    (OUT_M8D / "Suite_M8D_2b_3DSlabs_kdhCorrected_Analysis.json").write_text(json.dumps(out_j, indent=2), encoding="utf-8")
    (SCRATCH / "sim_m8d2b_kdh_results.json").write_text(json.dumps(out_j, indent=2), encoding="utf-8")
    print(f"\n[OK] Exported {c1.name}, {c2.name}, and JSON caches cleanly (0% GPU load).")


if __name__ == "__main__":
    main()
