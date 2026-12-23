"""
CPU-only clean CSV & JSON exporter for Wave 2C (Sim_P11) Blocks B (n=6 pooled) & C (M8D-3b TrueSEP).
0% GPU load. Writes exact drop-in tables matching the v2.10/v2.11 schema.
"""
from __future__ import annotations

import csv
import json
import math
from pathlib import Path
from typing import Any

import numpy as np
from scipy import stats

SCRATCH = Path(r"C:\Users\patel\.gemini\antigravity\brain\b01dc75c-51b2-4020-82a0-aab82693f3e0\scratch")
OUT_STAT = Path(r"Z:\Matt\TRPM8_Osmo_Cold\04_Statistical_Tables_and_Unwrapped_Metrics")
OUT_M8D = Path(r"Z:\Matt\TRPM8_Osmo_Cold\06_LLPS_Scaffold_Client_Association_and_SimPlan\Suite_M8D_Completed_Results")


def welch_p(a, b) -> float:
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    if len(a) < 2 or len(b) < 2:
        return float("nan")
    if np.std(a, ddof=1) < 1e-12 and np.std(b, ddof=1) < 1e-12:
        return 0.0 if abs(np.mean(a) - np.mean(b)) > 1e-9 else 1.0
    return float(stats.ttest_ind(a, b, equal_var=False).pvalue)


def mwu_p(a, b) -> float:
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    if len(a) < 2 or len(b) < 2:
        return float("nan")
    return float(stats.mannwhitneyu(a, b, alternative="two-sided").pvalue)


def cohen_d(a, b) -> float:
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    if len(a) < 2 or len(b) < 2:
        return float("nan")
    sp = math.sqrt(((len(a) - 1) * np.var(a, ddof=1) + (len(b) - 1) * np.var(b, ddof=1)) / max(1, len(a) + len(b) - 2))
    return float((np.mean(b) - np.mean(a)) / sp) if sp > 1e-12 else 0.0


def fmt_val(v: Any, nd: int = 3) -> Any:
    if v is None or (isinstance(v, float) and math.isnan(v)):
        return ""
    return round(float(v), nd)


def export_block_b():
    d = json.loads((SCRATCH / "sim_p11_pooled_n6_results.json").read_text(encoding="utf-8"))
    conds = d["conditions"]

    # Order conditions cleanly: M8C_01..04, M8A_05..14, M8B_15..16
    order = sorted(conds.keys(), key=lambda x: int(x.split("_")[1]))

    # 1) Table1_TRPM8_TMBIM5_All16_Master_Unwrapped_Summary_n6.csv
    t1_fields = [
        "base_id", "suite", "cif", "target_type", "temp_C", "n_reps", "total_ns", "mean_solvated_atoms",
        "unwrapped_rmsd_mean_A", "unwrapped_rmsd_rep_sem_A", "late_drift_Q4_minus_Q3_mean_A",
        "rmsf_global_mean_A", "rmsf_global_sem_A",
        "rmsf_preS1_mean_A", "rmsf_preS1_sem_A",
        "rmsf_S4S5_linker_mean_A", "rmsf_S4S5_linker_sem_A",
        "rmsf_S6_gate_mean_A", "rmsf_S6_gate_sem_A",
        "rmsf_TRP_helix_mean_A", "rmsf_TRP_helix_sem_A",
        "d_667_Q992_mean_A", "d_667_Q992_rep_sem_A", "occ_667_Q992_mean_pct", "occ_667_Q992_rep_sem_pct",
        "d_667_E622_mean_A", "d_667_E622_rep_sem_A", "occ_667_E622_mean_pct",
        "d_667_665_mean_A", "d_667_665_rep_sem_A", "occ_667_665_mean_pct",
        "d_845_D796_mean_A", "d_845_D796_rep_sem_A", "occ_845_D796_mean_pct", "occ_845_D796_rep_sem_pct",
        "d_845_R842_mean_A", "d_845_E1004_mean_A", "d_E622_Q992_mean_A",
        "d_294_325_dyad_mean_A", "d_294_325_dyad_rep_sem_A", "occ_294_325_dyad_38A_pct", "occ_294_325_dyad_35A_pct",
        "d_294_K297_mean_A", "d_325_S321_mean_A", "d_Ca2_dyad_mean_A", "d_Ca2_dyad_rep_sem_A",
    ]
    t1_path = OUT_STAT / "Table1_TRPM8_TMBIM5_All16_Master_Unwrapped_Summary_n6.csv"
    with t1_path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=t1_fields)
        w.writeheader()
        for bid in order:
            c = conds[bid]
            dm = c["dom_rmsf"]
            pr = c["pairs"]
            row = {
                "base_id": bid,
                "suite": c["suite"],
                "cif": c["cif"],
                "target_type": c["target_type"],
                "temp_C": c["temp_C"],
                "n_reps": c["n_reps"],
                "total_ns": c["total_ns"],
                "mean_solvated_atoms": c["mean_atoms"],
                "unwrapped_rmsd_mean_A": fmt_val(c["rmsd_mean"]),
                "unwrapped_rmsd_rep_sem_A": fmt_val(c["rmsd_sem"]),
                "late_drift_Q4_minus_Q3_mean_A": fmt_val(c["drift_mean"]),
                "rmsf_global_mean_A": fmt_val(dm["global"]["mean"]),
                "rmsf_global_sem_A": fmt_val(dm["global"]["sem"]),
            }
            if c["target_type"] == "TRPM8":
                for col_k, dm_k in [("preS1", "preS1"), ("S4S5_linker", "S4S5"), ("S6_gate", "S6"), ("TRP_helix", "TRP")]:
                    row[f"rmsf_{col_k}_mean_A"] = fmt_val(dm[dm_k]["mean"])
                    row[f"rmsf_{col_k}_sem_A"] = fmt_val(dm[dm_k]["sem"])
                row["d_667_Q992_mean_A"] = fmt_val(pr["667_Q992"]["mean_A"])
                row["d_667_Q992_rep_sem_A"] = fmt_val(pr["667_Q992"]["sem_A"])
                row["occ_667_Q992_mean_pct"] = fmt_val(pr["667_Q992"]["occ_pct"], 2)
                row["occ_667_Q992_rep_sem_pct"] = fmt_val(pr["667_Q992"]["occ_sem"], 2)
                row["d_667_E622_mean_A"] = fmt_val(pr["667_E622"]["mean_A"])
                row["d_667_E622_rep_sem_A"] = fmt_val(pr["667_E622"]["sem_A"])
                row["occ_667_E622_mean_pct"] = fmt_val(pr["667_E622"]["occ_pct"], 2)
                row["d_667_665_mean_A"] = fmt_val(pr["667_665"]["mean_A"])
                row["d_667_665_rep_sem_A"] = fmt_val(pr["667_665"]["sem_A"])
                row["occ_667_665_mean_pct"] = fmt_val(pr["667_665"]["occ_pct"], 2)
                row["d_845_D796_mean_A"] = fmt_val(pr["845_D796"]["mean_A"])
                row["d_845_D796_rep_sem_A"] = fmt_val(pr["845_D796"]["sem_A"])
                row["occ_845_D796_mean_pct"] = fmt_val(pr["845_D796"]["occ_pct"], 2)
                row["occ_845_D796_rep_sem_pct"] = fmt_val(pr["845_D796"]["occ_sem"], 2)
                row["d_845_R842_mean_A"] = fmt_val(pr["845_R842"]["mean_A"])
                row["d_845_E1004_mean_A"] = fmt_val(pr["845_E1004"]["mean_A"])
                row["d_E622_Q992_mean_A"] = fmt_val(pr["E622_Q992"]["mean_A"])
            else:
                row["d_294_325_dyad_mean_A"] = fmt_val(pr["294_325_dyad"]["mean_A"])
                row["d_294_325_dyad_rep_sem_A"] = fmt_val(pr["294_325_dyad"]["sem_A"])
                row["occ_294_325_dyad_38A_pct"] = fmt_val(pr["294_325_dyad"]["occ_pct"], 2)
                row["occ_294_325_dyad_35A_pct"] = fmt_val(pr["294_325_dyad"].get("occ35_pct"), 2)
                row["d_294_K297_mean_A"] = fmt_val(pr["294_K297"]["mean_A"])
                row["d_325_S321_mean_A"] = fmt_val(pr["325_S321"]["mean_A"])
                if "Ca2_dyad" in pr:
                    row["d_Ca2_dyad_mean_A"] = fmt_val(pr["Ca2_dyad"]["mean_A"])
                    row["d_Ca2_dyad_rep_sem_A"] = fmt_val(pr["Ca2_dyad"]["sem_A"])
            w.writerow(row)
    print(f"[OK] Wrote {t1_path.name} ({len(order)} conditions)")

    # 2) Table1b_TRPM8_TMBIM5_All69_PerReplicate_Ledger.csv
    t1b_fields = [
        "job_id", "base_id", "replicate", "seed", "suite", "cif", "target_type", "temp_C",
        "n_solvated_atoms", "frames_saved", "prod_ns_actual", "worker_id",
        "rmsd_mean_A", "rmsd_bsem_A", "drift_Q4_minus_Q3_A",
        "rmsf_global_A", "rmsf_preS1_A", "rmsf_S4S5_A", "rmsf_S6_A", "rmsf_TRP_A",
        "d_667_Q992_A", "occ_667_Q992_pct", "d_667_E622_A", "d_667_665_A",
        "d_845_D796_A", "occ_845_D796_pct", "d_294_325_dyad_A", "occ_294_325_38A_pct",
    ]
    all69 = sorted(d["all_69_jobs"], key=lambda j: (int(j["base_id"].split("_")[1]), int(j["replicate"])))
    t1b_path = OUT_STAT / "Table1b_TRPM8_TMBIM5_All69_PerReplicate_Ledger.csv"
    with t1b_path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=t1b_fields)
        w.writeheader()
        for j in all69:
            dm = j["dom_rmsf"]
            pr = j["pairs"]
            row = {
                "job_id": j["job_id"], "base_id": j["base_id"], "replicate": j["replicate"],
                "seed": j.get("seed", ""), "suite": j["suite"], "cif": j["cif"],
                "target_type": j["target_type"], "temp_C": j["temp_C"],
                "n_solvated_atoms": j["n_solvated_atoms"], "frames_saved": j["frames_saved"],
                "prod_ns_actual": j["prod_ns_actual"], "worker_id": j.get("worker_id", ""),
                "rmsd_mean_A": fmt_val(j["rmsd_mean_A"]), "rmsd_bsem_A": fmt_val(j["rmsd_bsem_A"]),
                "drift_Q4_minus_Q3_A": fmt_val(j["drift_Q4_minus_Q3_A"]),
                "rmsf_global_A": fmt_val(dm["global"]),
            }
            if j["target_type"] == "TRPM8":
                row["rmsf_preS1_A"] = fmt_val(dm["preS1"])
                row["rmsf_S4S5_A"] = fmt_val(dm["S4S5"])
                row["rmsf_S6_A"] = fmt_val(dm["S6"])
                row["rmsf_TRP_A"] = fmt_val(dm["TRP"])
                row["d_667_Q992_A"] = fmt_val(pr["667_Q992"]["mean_A"])
                row["occ_667_Q992_pct"] = fmt_val(pr["667_Q992"]["occ_pct"], 2)
                row["d_667_E622_A"] = fmt_val(pr["667_E622"]["mean_A"])
                row["d_667_665_A"] = fmt_val(pr["667_665"]["mean_A"])
                row["d_845_D796_A"] = fmt_val(pr["845_D796"]["mean_A"])
                row["occ_845_D796_pct"] = fmt_val(pr["845_D796"]["occ_pct"], 2)
            else:
                row["d_294_325_dyad_A"] = fmt_val(pr["294_325_dyad"]["mean_A"])
                o38 = pr["294_325_dyad"].get("occ38_pct", pr["294_325_dyad"].get("occ_pct"))
                row["occ_294_325_38A_pct"] = fmt_val(o38, 2)
            w.writerow(row)
    print(f"[OK] Wrote {t1b_path.name} ({len(all69)} trajectories)")

    # 3) Table2_TRPM8_TMBIM5_Hypothesis_and_Statistical_Contrasts_n6.csv (all 18 contrasts)
    all18_specs = [
        ("TMBIM5 Armed ASH325(0) vs. Deprotonated No-Ca2+ Repulsion", True, "294_325_dyad", "M8C_01_TMBIM5_WT_Armed_ASH325_pH72", "M8C_03_TMBIM5_WT_Deprot_NoCa2_RepulsionCtrl"),
        ("TMBIM5 Armed ASH325(0) vs. Ca2+-Chelated Discharged State", True, "294_325_dyad", "M8C_01_TMBIM5_WT_Armed_ASH325_pH72", "M8C_02_TMBIM5_WT_Ca2_Discharged_Asp325minus"),
        ("TMBIM5 Armed ASH325(0) vs. D294R/D325R Kill-Switch", True, "294_325_dyad", "M8C_01_TMBIM5_WT_Armed_ASH325_pH72", "M8C_04_TMBIM5_KillSwitch_D294R_D325R"),
        ("9ZF0 Cold TRPM8 pH 7.4 -> pH 6.8 Acid Brake (His667-Gln992 Clamp)", True, "667_Q992", "M8A_05_9ZF0_ColdAct_WT_pH74_15C", "M8A_06_9ZF0_ColdAct_WT_pH68_AcidBrake_15C"),
        ("9ZF0 Cold TRPM8 pH 7.4 -> pH 6.8 Acid Brake (His845-Asp796 VSLD Relay)", True, "845_D796", "M8A_05_9ZF0_ColdAct_WT_pH74_15C", "M8A_06_9ZF0_ColdAct_WT_pH68_AcidBrake_15C"),
        ("pH 6.8 Acid Brake -> H667Q Kill-Switch Rescue of TRP-Box Clamp", True, "667_Q992", "M8A_06_9ZF0_ColdAct_WT_pH68_AcidBrake_15C", "M8A_10_9ZF0_KillSwitch_H667Q_pH68_15C"),
        ("pH 6.8 Acid Brake -> Dual H667Q+H845Q VSLD Uncoupling", True, "845_D796", "M8A_06_9ZF0_ColdAct_WT_pH68_AcidBrake_15C", "M8A_12_9ZF0_DualKill_H667Q_H845Q_pH68_15C"),
        ("Andersson (2004) Menthol H+-Sparing at pH 6.8 (9PB5 vs. Apo 9ZF0)", True, "845_D796", "M8A_06_9ZF0_ColdAct_WT_pH68_AcidBrake_15C", "M8A_09_9PB5_Menthol_WT_pH68_H845Spared_15C"),
        ("9ZF0 Cold 15 C -> 37 C Warm Relaxation (Pre-S1 Glu622-His667 Bridge)", True, "667_E622", "M8A_05_9ZF0_ColdAct_WT_pH74_15C", "M8A_07_9ZF0_ColdAct_WT_pH74_37C_WarmRelax"),
        ("Closed 8BDC WT vs. Post-LASIK Neuralgia GoF p.D665N (667-Gln992)", True, "667_Q992", "M8A_13_8BDC_Closed_WT_pH74_37C", "M8A_14_8BDC_PostLASIK_GoF_D665N_pH74_37C"),
        ("Closed 8BDC WT vs. Post-LASIK Neuralgia GoF p.D665N (845-Asp796)", True, "845_D796", "M8A_13_8BDC_Closed_WT_pH74_37C", "M8A_14_8BDC_PostLASIK_GoF_D665N_pH74_37C"),
        ("Closed 8BDC WT vs. Post-LASIK Neuralgia GoF p.D665N (667-Glu622)", True, "667_E622", "M8A_13_8BDC_Closed_WT_pH74_37C", "M8A_14_8BDC_PostLASIK_GoF_D665N_pH74_37C"),
        ("Chuang (2004) 9VJR Icilin+Ca2+ Open 15 C -> 37 C Thermal Uncoupling", True, "667_E622", "M8B_15_9VJR_IcilinOpen_15C_pH74", "M8B_16_9VJR_IcilinOpen_37C_WarmArrest"),
        ("Closed 8BDC WT vs. Post-LASIK GoF p.D665N (Direct His667-665 Latch)", False, "667_665", "M8A_13_8BDC_Closed_WT_pH74_37C", "M8A_14_8BDC_PostLASIK_GoF_D665N_pH74_37C"),
        ("9VJR Icilin+Ca2+ Open 15 C -> 37 C Warm Arrest (His667-Gln992 Clamp)", False, "667_Q992", "M8B_15_9VJR_IcilinOpen_15C_pH74", "M8B_16_9VJR_IcilinOpen_37C_WarmArrest"),
        ("9ZF0 Cold 15 C -> 37 C Warm Relaxation (His667-Gln992 Clamp)", False, "667_Q992", "M8A_05_9ZF0_ColdAct_WT_pH74_15C", "M8A_07_9ZF0_ColdAct_WT_pH74_37C_WarmRelax"),
        ("TMBIM5 Ca2+ Discharged vs. Deprot No-Ca2+ Repulsion (Ca2+ Stabilization)", False, "294_325_dyad", "M8C_02_TMBIM5_WT_Ca2_Discharged_Asp325minus", "M8C_03_TMBIM5_WT_Deprot_NoCa2_RepulsionCtrl"),
        ("TMBIM5 Ca2+ Discharged vs. D294R/D325R Kill-Switch", False, "294_325_dyad", "M8C_02_TMBIM5_WT_Ca2_Discharged_Asp325minus", "M8C_04_TMBIM5_KillSwitch_D294R_D325R"),
    ]
    t2_rows = []
    for lbl, is13, pair, rid, tid in all18_specs:
        rc, tc = conds[rid], conds[tid]
        rp, tp = rc["pairs"][pair], tc["pairs"][pair]
        t2_rows.append({
            "contrast": lbl, "is_preregistered_13": is13, "metric_pair": pair,
            "ref_job": rid, "test_job": tid,
            "n_ref": rc["n_reps"], "n_test": tc["n_reps"],
            "ref_dist_A": f"{rp['mean_A']:.3f} +/- {rp['sem_A']:.3f}",
            "test_dist_A": f"{tp['mean_A']:.3f} +/- {tp['sem_A']:.3f}",
            "delta_dist_A": round(tp["mean_A"] - rp["mean_A"], 3),
            "cohen_d_dist": round(cohen_d(rp["reps_A"], tp["reps_A"]), 3),
            "welch_p_rep_dist": welch_p(rp["reps_A"], tp["reps_A"]),
            "mwu_p_rep_dist": mwu_p(rp["reps_A"], tp["reps_A"]),
            "welch_p_blk_dist": welch_p(rp["blocks_A"], tp["blocks_A"]),
            "ref_occ_pct": f"{rp['occ_pct']:.2f} +/- {rp['occ_sem']:.2f}",
            "test_occ_pct": f"{tp['occ_pct']:.2f} +/- {tp['occ_sem']:.2f}",
            "delta_occ_pct": round(tp["occ_pct"] - rp["occ_pct"], 2),
            "welch_p_rep_occ": welch_p(rp["occ_reps"], tp["occ_reps"]),
            "welch_p_blk_occ": welch_p(rp["occ_blocks"], tp["occ_blocks"]),
        })
    t2_path = OUT_STAT / "Table2_TRPM8_TMBIM5_Hypothesis_and_Statistical_Contrasts_n6.csv"
    with t2_path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(t2_rows[0].keys()))
        w.writeheader()
        w.writerows(t2_rows)
    print(f"[OK] Wrote {t2_path.name} ({len(t2_rows)} contrasts)")

    # 4) Table3_TRPM8_Domain_RMSF_n6_Contrasts.csv (all 6 key contrasts x 5 domains = 30 rows)
    rmsf_specs = [
        ("Closed 8BDC WT vs. Post-LASIK GoF p.D665N", "M8A_13_8BDC_Closed_WT_pH74_37C", "M8A_14_8BDC_PostLASIK_GoF_D665N_pH74_37C"),
        ("9ZF0 Cold pH 7.4 -> pH 6.8 Acid Brake", "M8A_05_9ZF0_ColdAct_WT_pH74_15C", "M8A_06_9ZF0_ColdAct_WT_pH68_AcidBrake_15C"),
        ("9ZF0 Acid Brake pH 6.8 -> H667Q Kill-Switch", "M8A_06_9ZF0_ColdAct_WT_pH68_AcidBrake_15C", "M8A_10_9ZF0_KillSwitch_H667Q_pH68_15C"),
        ("9ZF0 Acid Brake pH 6.8 -> 9PB5 Menthol", "M8A_06_9ZF0_ColdAct_WT_pH68_AcidBrake_15C", "M8A_09_9PB5_Menthol_WT_pH68_H845Spared_15C"),
        ("9ZF0 Cold 15 C -> 37 C Warm Relaxation", "M8A_05_9ZF0_ColdAct_WT_pH74_15C", "M8A_07_9ZF0_ColdAct_WT_pH74_37C_WarmRelax"),
        ("9VJR Icilin+Ca2+ Open 15 C -> 37 C Warm Arrest", "M8B_15_9VJR_IcilinOpen_15C_pH74", "M8B_16_9VJR_IcilinOpen_37C_WarmArrest"),
    ]
    t3_rows = []
    for lbl, rid, tid in rmsf_specs:
        rc, tc = conds[rid], conds[tid]
        for dom in ("global", "preS1", "S4S5", "S6", "TRP"):
            rd, td = rc["dom_rmsf"][dom], tc["dom_rmsf"][dom]
            pct = 100.0 * (td["mean"] - rd["mean"]) / rd["mean"]
            t3_rows.append({
                "contrast": lbl, "domain": dom,
                "n_ref": rc["n_reps"], "n_test": tc["n_reps"],
                "ref_mean_A": round(rd["mean"], 3), "ref_sem_A": round(rd["sem"], 3),
                "test_mean_A": round(td["mean"], 3), "test_sem_A": round(td["sem"], 3),
                "pct_change": round(pct, 1),
                "cohen_d": round(cohen_d(rd["reps"], td["reps"]), 3),
                "welch_p_rep": welch_p(rd["reps"], td["reps"]),
                "mwu_p_rep": mwu_p(rd["reps"], td["reps"]),
            })
    t3_path = OUT_STAT / "Table3_TRPM8_Domain_RMSF_n6_Contrasts.csv"
    with t3_path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(t3_rows[0].keys()))
        w.writeheader()
        w.writerows(t3_rows)
    print(f"[OK] Wrote {t3_path.name} ({len(t3_rows)} rows)")

    # 5) Master JSON in 04_Statistical_Tables_and_Unwrapped_Metrics
    json_out = OUT_STAT / "TRPM8_Statistical_Contrasts_n6.json"
    json_out.write_text(json.dumps({
        "total_trajectories": d["total_trajectories"],
        "total_ns": d["total_ns"],
        "total_solvated_atoms": d["total_solvated_atoms"],
        "distance_contrasts_18": t2_rows,
        "domain_rmsf_contrasts_30": t3_rows,
    }, indent=2), encoding="utf-8")
    print(f"[OK] Wrote {json_out.name}")


def export_block_c():
    b = json.loads((SCRATCH / "sim_p11_blockc_m8d3b_results.json").read_text(encoding="utf-8"))

    # 1) All 16 explicit-water epitope MD trajectories
    c1_fields = [
        "job_id", "group", "rep", "source", "n_solvated_atoms", "frames", "prod_ns",
        "min_ab_mean_A", "min_ab_bsem_A", "com_dist_mean_A", "com_dist_bsem_A",
        "heavy_contacts_mean", "heavy_contacts_bsem",
        "sb_total_atom_mean", "sb_total_atom_bsem", "sb_apbm_atom_mean", "sb_ambp_atom_mean",
        "sb_total_res_mean", "sb_total_res_bsem", "sb_apbm_res_mean", "sb_ambp_res_mean",
        "sb_intraA_res_mean", "sb_intraA_sep_res_mean",
        "top_apbm_pair", "top_ambp_pair", "top_intraA_pair",
    ]
    c1_path = OUT_M8D / "Table_M8D_3b_ExplicitWater_Epitope_All16Jobs_TrueSEP.csv"
    with c1_path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=c1_fields)
        w.writeheader()
        for r in b["all_16_jobs"]:
            def fmt_top(lst):
                return f"{lst[0][0]} ({lst[0][1]:.1f}%)" if lst else "none"
            w.writerow({
                "job_id": r["job_id"], "group": r["group"], "rep": r["rep"], "source": r["source"],
                "n_solvated_atoms": r["n_solvated_atoms"], "frames": r["frames"], "prod_ns": r["prod_ns"],
                "min_ab_mean_A": r["min_ab_A"]["mean"], "min_ab_bsem_A": r["min_ab_A"]["bsem"],
                "com_dist_mean_A": r["com_dist_A"]["mean"], "com_dist_bsem_A": r["com_dist_A"]["bsem"],
                "heavy_contacts_mean": r["heavy_contacts"]["mean"], "heavy_contacts_bsem": r["heavy_contacts"]["bsem"],
                "sb_total_atom_mean": r["sb_total_atom"]["mean"], "sb_total_atom_bsem": r["sb_total_atom"]["bsem"],
                "sb_apbm_atom_mean": r["sb_apbm_atom"]["mean"], "sb_ambp_atom_mean": r["sb_ambp_atom"]["mean"],
                "sb_total_res_mean": r["sb_total_res"]["mean"], "sb_total_res_bsem": r["sb_total_res"]["bsem"],
                "sb_apbm_res_mean": r["sb_apbm_res"]["mean"], "sb_ambp_res_mean": r["sb_ambp_res"]["mean"],
                "sb_intraA_res_mean": r["sb_intraA_res"]["mean"], "sb_intraA_sep_res_mean": r["sb_intraA_sep_res"]["mean"],
                "top_apbm_pair": fmt_top(r["top_apbm_pairs_pct"]),
                "top_ambp_pair": fmt_top(r["top_ambp_pairs_pct"]),
                "top_intraA_pair": fmt_top(r["top_intraA_pairs_pct"]),
            })
    print(f"[OK] Wrote {c1_path.name} ({len(b['all_16_jobs'])} trajectories)")

    # 2) Group summary table (8 groups)
    c2_fields = [
        "group", "n_reps", "sb_total_atom_mean", "sb_total_atom_sem",
        "sb_apbm_atom_mean", "sb_ambp_atom_mean",
        "sb_total_res_mean", "sb_total_res_sem", "sb_apbm_res_mean", "sb_ambp_res_mean",
        "sb_intraA_res_mean", "sb_intraA_sep_res_mean", "sb_intraA_sep_res_sem",
        "heavy_contacts_mean", "heavy_contacts_sem", "com_dist_mean_A", "com_dist_sem_A",
    ]
    c2_path = OUT_M8D / "Table_M8D_3b_ExplicitWater_Epitope_GroupSummary_n3.csv"
    with c2_path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=c2_fields)
        w.writeheader()
        for gname in ["WT_Cav13", "4E_Cav13", "TrueSEP_Cav13", "5R5Q_Cav13", "WT_Nav18", "4E_Nav18", "TrueSEP_Nav18", "Recip_Nav18"]:
            g = b["groups"][gname]
            w.writerow({
                "group": gname, "n_reps": g["n"],
                "sb_total_atom_mean": round(g["sb_total_atom"]["mean"], 3),
                "sb_total_atom_sem": round(g["sb_total_atom"]["sem"], 3),
                "sb_apbm_atom_mean": round(g["sb_apbm_atom"]["mean"], 3),
                "sb_ambp_atom_mean": round(g["sb_ambp_atom"]["mean"], 3),
                "sb_total_res_mean": round(g["sb_total_res"]["mean"], 3),
                "sb_total_res_sem": round(g["sb_total_res"]["sem"], 3),
                "sb_apbm_res_mean": round(g["sb_apbm_res"]["mean"], 3),
                "sb_ambp_res_mean": round(g["sb_ambp_res"]["mean"], 3),
                "sb_intraA_res_mean": round(g["sb_intraA_res"]["mean"], 3),
                "sb_intraA_sep_res_mean": round(g["sb_intraA_sep_res"]["mean"], 3),
                "sb_intraA_sep_res_sem": round(g["sb_intraA_sep_res"]["sem"], 3),
                "heavy_contacts_mean": round(g["heavy_contacts"]["mean"], 1),
                "heavy_contacts_sem": round(g["heavy_contacts"]["sem"], 1),
                "com_dist_mean_A": round(g["com_dist_A"]["mean"], 2),
                "com_dist_sem_A": round(g["com_dist_A"]["sem"], 2),
            })
    print(f"[OK] Wrote {c2_path.name} (8 groups)")

    # 3) Statistical contrasts CSV + JSON
    c3_path = OUT_M8D / "Table_M8D_3b_ExplicitWater_Epitope_Contrasts.csv"
    with c3_path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(b["contrasts"][0].keys()))
        w.writeheader()
        w.writerows(b["contrasts"])
    print(f"[OK] Wrote {c3_path.name} ({len(b['contrasts'])} contrasts)")

    cjson_path = OUT_M8D / "Suite_M8D_3b_ExplicitWater_TrueSEP_Analysis.json"
    cjson_path.write_text(json.dumps(b, indent=2), encoding="utf-8")
    print(f"[OK] Wrote {cjson_path.name}")


if __name__ == "__main__":
    export_block_b()
    export_block_c()
    print("=== ALL BLOCK B (n=6) & BLOCK C (M8D-3b TrueSEP) TABLES EXPORTED CLEANLY ===")
