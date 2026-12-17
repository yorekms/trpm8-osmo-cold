#!/usr/bin/env python3
"""
100% CPU-Only Pooled n = 3 (48 Trajectories, 480.0 ns) PBC-Unwrapped Analysis Engine
for TRPM8 + TMBIM5 Explicit-Water GPU Campaigns:
  - Wave 1 (rep1): Z:\Matt\TRPM8_Osmo_Cold\Sim_TRPM8_ExplicitWater_GPU\results (16 jobs, 160.0 ns)
  - Wave 2B (rep2 + rep3): Z:\Matt\Sim_P8_TRPM8_TMBIM5_ExplicitWater_Rep3\results (32 jobs, 320.0 ns)

Strictly zero GPU usage (pure NumPy + SciPy + stdlib; does NOT import OpenMM/CUDA).
"""
from __future__ import annotations

import csv
import json
import math
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Any

import numpy as np
from scipy import stats
from scipy.spatial.distance import cdist

REP1_DIR = Path(r"Z:\Matt\TRPM8_Osmo_Cold\Sim_TRPM8_ExplicitWater_GPU\results")
REP23_DIR = Path(r"Z:\Matt\Sim_P8_TRPM8_TMBIM5_ExplicitWater_Rep3\results")
SCRATCH = Path(r"C:\Users\patel\.gemini\antigravity\brain\b01dc75c-51b2-4020-82a0-aab82693f3e0\scratch")
OUT_TABLES = Path(r"Z:\Matt\TRPM8_Osmo_Cold\04_Statistical_Tables_and_Unwrapped_Metrics")

BASE_CONDITIONS = [
    ("M8C_01_TMBIM5_WT_Armed_ASH325_pH72", "M8C_TMBIM5_ProtonCannon", "AF-Q9H3K2-F1-model_v6.cif", "TMBIM5", 37.0, 7101),
    ("M8C_02_TMBIM5_WT_Ca2_Discharged_Asp325minus", "M8C_TMBIM5_ProtonCannon", "AF-Q9H3K2-F1-model_v6.cif", "TMBIM5", 37.0, 7102),
    ("M8C_03_TMBIM5_WT_Deprot_NoCa2_RepulsionCtrl", "M8C_TMBIM5_ProtonCannon", "AF-Q9H3K2-F1-model_v6.cif", "TMBIM5", 37.0, 7103),
    ("M8C_04_TMBIM5_KillSwitch_D294R_D325R", "M8C_TMBIM5_ProtonCannon", "AF-Q9H3K2-F1-model_v6.cif", "TMBIM5", 37.0, 7104),
    ("M8A_05_9ZF0_ColdAct_WT_pH74_15C", "M8A_TRPM8_ProtonGate", "9ZF0.cif", "TRPM8", 15.0, 7105),
    ("M8A_06_9ZF0_ColdAct_WT_pH68_AcidBrake_15C", "M8A_TRPM8_ProtonGate", "9ZF0.cif", "TRPM8", 15.0, 7106),
    ("M8A_07_9ZF0_ColdAct_WT_pH74_37C_WarmRelax", "M8A_TRPM8_ProtonGate", "9ZF0.cif", "TRPM8", 37.0, 7107),
    ("M8A_08_9ZCV_Desens_WT_pH68_AcidLock_15C", "M8A_TRPM8_ProtonGate", "9ZCV.cif", "TRPM8", 15.0, 7108),
    ("M8A_09_9PB5_Menthol_WT_pH68_H845Spared_15C", "M8A_TRPM8_ProtonGate", "9PB5.cif", "TRPM8", 15.0, 7109),
    ("M8A_10_9ZF0_KillSwitch_H667Q_pH68_15C", "M8A_TRPM8_ProtonGate", "9ZF0.cif", "TRPM8", 15.0, 7110),
    ("M8A_11_9ZF0_KillSwitch_H845Q_pH68_15C", "M8A_TRPM8_ProtonGate", "9ZF0.cif", "TRPM8", 15.0, 7111),
    ("M8A_12_9ZF0_DualKill_H667Q_H845Q_pH68_15C", "M8A_TRPM8_ProtonGate", "9ZF0.cif", "TRPM8", 15.0, 7112),
    ("M8A_13_8BDC_Closed_WT_pH74_37C", "M8A_TRPM8_ProtonGate", "8BDC.cif", "TRPM8", 37.0, 7113),
    ("M8A_14_8BDC_PostLASIK_GoF_D665N_pH74_37C", "M8A_TRPM8_ProtonGate", "8BDC.cif", "TRPM8", 37.0, 7114),
    ("M8B_15_9VJR_IcilinOpen_15C_pH74", "M8B_Icilin_ThermalUncoupling", "9VJR.cif", "TRPM8", 15.0, 7115),
    ("M8B_16_9VJR_IcilinOpen_37C_WarmArrest", "M8B_Icilin_ThermalUncoupling", "9VJR.cif", "TRPM8", 37.0, 7116),
]

TRPM8_DOMAINS = {
    "preS1": (615, 695),
    "S4S5": (850, 866),
    "S6": (965, 988),
    "TRP": (990, 1012),
}


def parse_pdb_pure(pdb_path: Path) -> dict[str, Any]:
    """Pure-Python PDB parser matching OpenMM PDBFile atom ordering (zero GPU imports)."""
    coords_A = []
    ca_idx = []
    ca_resnums = []
    res_heavy: dict[int, list[int]] = {}
    ca_ion_idx = []
    res_oxy: dict[int, list[int]] = {}

    atom_i = 0
    for line in pdb_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        aname = line[12:16].strip()
        rname = line[17:20].strip()
        rnum_str = line[22:26].strip()
        x = float(line[30:38])
        y = float(line[38:46])
        z = float(line[46:54])
        elem = line[76:78].strip() if len(line) >= 78 else ""
        if not elem:
            # Infer element from atom name
            stripped = aname.lstrip("0123456789")
            elem = stripped[0] if stripped else "C"
        coords_A.append((x, y, z))

        if rname == "CA" or elem.upper() == "CA":
            ca_ion_idx.append(atom_i)
        else:
            try:
                rn = int(rnum_str)
            except ValueError:
                rn = None
            if rn is not None:
                if aname == "CA":
                    ca_idx.append(atom_i)
                    ca_resnums.append(rn)
                if elem.upper() != "H":
                    res_heavy.setdefault(rn, []).append(atom_i)
                    if elem.upper() == "O":
                        res_oxy.setdefault(rn, []).append(atom_i)
        atom_i += 1

    return {
        "ref_nm": np.asarray(coords_A, dtype=np.float64) / 10.0,
        "ca_idx": np.asarray(ca_idx, dtype=int),
        "ca_resnums": np.asarray(ca_resnums, dtype=int),
        "res_heavy": {k: np.asarray(v, dtype=int) for k, v in res_heavy.items()},
        "res_oxy": {k: np.asarray(v, dtype=int) for k, v in res_oxy.items()},
        "ca_ion_idx": np.asarray(ca_ion_idx, dtype=int),
    }


def unwrap_triclinic_against_ref(xyz_raw: np.ndarray, box_raw: np.ndarray, ref_nm: np.ndarray) -> np.ndarray:
    out = xyz_raw.astype(np.float64).copy()
    b0 = box_raw[0].astype(np.float64)
    b0_inv = np.linalg.inv(b0)
    drift = np.median(out[0] - ref_nm, axis=0)
    out[0] -= np.round(((out[0] - drift) - ref_nm) @ b0_inv) @ b0
    for f in range(1, out.shape[0]):
        bm = box_raw[f].astype(np.float64)
        bi = np.linalg.inv(bm)
        out[f] -= np.round((out[f] - out[f - 1]) @ bi) @ bm
    return out


def kabsch_align_and_rmsd_rmsf(xyz_nm: np.ndarray, ca_idx: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return (rmsd_t_A relative to frame 0, eq_rmsf_per_ca_A over equilibrated 25-100% frames)."""
    sub_A = xyz_nm[:, ca_idx, :].astype(np.float64) * 10.0
    n_f = sub_A.shape[0]
    ref0 = sub_A[0] - np.mean(sub_A[0], axis=0, keepdims=True)
    aligned = np.empty_like(sub_A)
    rmsd_t = np.zeros(n_f, dtype=np.float64)
    for t in range(n_f):
        mob = sub_A[t] - np.mean(sub_A[t], axis=0, keepdims=True)
        u_m, _, vt_m = np.linalg.svd(mob.T @ ref0)
        d_s = np.sign(np.linalg.det(u_m @ vt_m))
        rot = u_m @ np.diag([1.0, 1.0, d_s]) @ vt_m
        aln = mob @ rot
        aligned[t] = aln
        rmsd_t[t] = math.sqrt(float(np.mean(np.sum((aln - ref0) ** 2, axis=-1))))

    eq_start = n_f // 4
    eq_aln = aligned[eq_start:]
    # Re-align equilibrated CA coordinates to their mean structure for exact RMSF
    mean_pos = np.mean(eq_aln, axis=0, keepdims=True)
    mean_c = mean_pos[0] - np.mean(mean_pos[0], axis=0, keepdims=True)
    eq_aln2 = np.empty_like(eq_aln)
    for t in range(eq_aln.shape[0]):
        mob = eq_aln[t] - np.mean(eq_aln[t], axis=0, keepdims=True)
        u_m, _, vt_m = np.linalg.svd(mob.T @ mean_c)
        d_s = np.sign(np.linalg.det(u_m @ vt_m))
        eq_aln2[t] = mob @ (u_m @ np.diag([1.0, 1.0, d_s]) @ vt_m)
    mean2 = np.mean(eq_aln2, axis=0, keepdims=True)
    rmsf_ca = np.sqrt(np.mean(np.sum((eq_aln2 - mean2) ** 2, axis=-1), axis=0))
    return rmsd_t, rmsf_ca


def pair_dist_series_A(xyz_nm: np.ndarray, idx_a: np.ndarray, idx_b: np.ndarray) -> np.ndarray:
    n_f = xyz_nm.shape[0]
    out = np.empty(n_f, dtype=np.float64)
    for f in range(n_f):
        out[f] = float(np.min(cdist(xyz_nm[f, idx_a, :], xyz_nm[f, idx_b, :]))) * 10.0
    return out


def five_block_stats(arr_eq: np.ndarray) -> tuple[float, float, list[float]]:
    blocks = np.array_split(arr_eq, 5)
    bmeans = [float(np.mean(b)) for b in blocks]
    mean = float(np.mean(arr_eq))
    sem = float(np.std(bmeans, ddof=1) / math.sqrt(len(bmeans)))
    return mean, sem, bmeans


def analyze_one_job(task: dict[str, Any]) -> dict[str, Any]:
    jdir: Path = task["dir"]
    base_id: str = task["base_id"]
    rep: int = task["rep"]
    target_type: str = task["target_type"]
    job_id = base_id if rep == 1 else f"{base_id}_rep{rep}"

    pdb_info = parse_pdb_pure(jdir / "protein_init.pdb")
    js = json.loads((jdir / "result_summary.json").read_text(encoding="utf-8"))
    npz = np.load(jdir / "protein_frames_nm.npz")
    xyz_raw = npz["xyz_nm"]
    box_raw = npz["box_vecs_nm"]

    ref_nm = pdb_info["ref_nm"]
    assert xyz_raw.shape[1] == ref_nm.shape[0], f"{job_id}: atom count mismatch {xyz_raw.shape[1]} vs {ref_nm.shape[0]}"

    xyz_u = unwrap_triclinic_against_ref(xyz_raw, box_raw, ref_nm)
    n_f = xyz_u.shape[0]
    eq_start = n_f // 4
    q3_start = n_f // 2
    q4_start = (3 * n_f) // 4

    rmsd_t, rmsf_ca = kabsch_align_and_rmsd_rmsf(xyz_u, pdb_info["ca_idx"])
    rmsd_mean, rmsd_bsem, rmsd_blocks = five_block_stats(rmsd_t[eq_start:])
    drift_q43 = float(np.mean(rmsd_t[q4_start:]) - np.mean(rmsd_t[q3_start:q4_start]))

    resnums = pdb_info["ca_resnums"]
    res_heavy = pdb_info["res_heavy"]
    dom_rmsf: dict[str, float] = {"global": float(np.mean(rmsf_ca))}
    if target_type == "TRPM8":
        for dname, (rlo, rhi) in TRPM8_DOMAINS.items():
            mask = (resnums >= rlo) & (resnums <= rhi)
            dom_rmsf[dname] = float(np.mean(rmsf_ca[mask])) if np.any(mask) else math.nan

    pair_stats: dict[str, Any] = {}
    series_dump: dict[str, np.ndarray] = {"rmsd_t": rmsd_t.astype(np.float32), "rmsf_ca": rmsf_ca.astype(np.float32), "ca_resnums": resnums.astype(np.int32)}

    if target_type == "TMBIM5":
        pairs = [
            ("294_325_dyad", 294, 325, 3.8),
            ("294_K297", 294, 297, 3.8),
            ("325_S321", 325, 321, 3.8),
        ]
        for pname, r1, r2, cut in pairs:
            if r1 in res_heavy and r2 in res_heavy:
                ds = pair_dist_series_A(xyz_u, res_heavy[r1], res_heavy[r2])
                ds_eq = ds[eq_start:]
                dm, dsem, dblk = five_block_stats(ds_eq)
                occ_arr = (ds_eq < cut).astype(np.float64) * 100.0
                om, osem, oblk = five_block_stats(occ_arr)
                occ35_arr = (ds_eq < 3.5).astype(np.float64) * 100.0
                om35, osem35, oblk35 = five_block_stats(occ35_arr)
                pair_stats[pname] = {
                    "mean_A": dm, "bsem_A": dsem, "blocks_A": dblk,
                    "occ38_pct": om, "occ38_bsem": osem, "occ38_blocks": oblk,
                    "occ35_pct": om35, "occ35_bsem": osem35, "occ35_blocks": oblk35,
                }
                series_dump[f"d_{pname}"] = ds.astype(np.float32)

        # Ca2+ to Asp294/Asp325 sidechain/heavy O distance if present
        if len(pdb_info["ca_ion_idx"]) > 0 and 294 in pdb_info["res_oxy"] and 325 in pdb_info["res_oxy"]:
            dyad_o = np.concatenate([pdb_info["res_oxy"][294], pdb_info["res_oxy"][325]])
            ds_ca = pair_dist_series_A(xyz_u, pdb_info["ca_ion_idx"], dyad_o)
            dm, dsem, dblk = five_block_stats(ds_ca[eq_start:])
            pair_stats["Ca2_dyad"] = {"mean_A": dm, "bsem_A": dsem, "blocks_A": dblk}
            series_dump["d_Ca2_dyad"] = ds_ca.astype(np.float32)
    else:
        pairs = [
            ("667_Q992", 667, 992, 3.8),
            ("667_E622", 667, 622, 3.8),
            ("667_665", 667, 665, 3.8),
            ("845_D796", 845, 796, 3.8),
            ("845_R842", 845, 842, 3.8),
            ("845_E1004", 845, 1004, 3.8),
            ("E622_Q992", 622, 992, 3.8),
        ]
        for pname, r1, r2, cut in pairs:
            if r1 in res_heavy and r2 in res_heavy:
                ds = pair_dist_series_A(xyz_u, res_heavy[r1], res_heavy[r2])
                ds_eq = ds[eq_start:]
                dm, dsem, dblk = five_block_stats(ds_eq)
                occ_arr = (ds_eq < cut).astype(np.float64) * 100.0
                om, osem, oblk = five_block_stats(occ_arr)
                pair_stats[pname] = {
                    "mean_A": dm, "bsem_A": dsem, "blocks_A": dblk,
                    "occ_pct": om, "occ_bsem": osem, "occ_blocks": oblk,
                }
                series_dump[f"d_{pname}"] = ds.astype(np.float32)

    return {
        "job_id": job_id,
        "base_id": base_id,
        "replicate": rep,
        "seed": js.get("seed", task["default_seed"]),
        "suite": task["suite"],
        "cif": task["cif"],
        "target_type": target_type,
        "temp_C": task["temp_C"],
        "n_solvated_atoms": int(js.get("n_solvated_atoms", 0)),
        "frames_saved": int(n_f),
        "prod_ns_actual": round(n_f * 0.02, 2),
        "worker_id": js.get("worker_id", ""),
        "elapsed_min": float(js.get("elapsed_min", 0.0)),
        "rmsd_mean_A": rmsd_mean,
        "rmsd_bsem_A": rmsd_bsem,
        "rmsd_blocks_A": rmsd_blocks,
        "drift_Q4_minus_Q3_A": drift_q43,
        "dom_rmsf": dom_rmsf,
        "pairs": pair_stats,
        "series": series_dump,
    }


def welch_p_safe(a: list[float], b: list[float]) -> float:
    a_arr = np.asarray(a, dtype=np.float64)
    b_arr = np.asarray(b, dtype=np.float64)
    if np.allclose(a_arr, a_arr[0]) and np.allclose(b_arr, b_arr[0]):
        return 1.0 if np.isclose(a_arr[0], b_arr[0]) else 0.0
    res = stats.ttest_ind(a_arr, b_arr, equal_var=False)
    p = float(res.pvalue)
    return 1.0 if math.isnan(p) else p


def main() -> None:
    t0 = time.perf_counter()
    tasks = []
    for base_id, suite, cif, ttype, temp_c, seed1 in BASE_CONDITIONS:
        tasks.append({"base_id": base_id, "rep": 1, "dir": REP1_DIR / base_id, "suite": suite, "cif": cif, "target_type": ttype, "temp_C": temp_c, "default_seed": seed1})
        tasks.append({"base_id": base_id, "rep": 2, "dir": REP23_DIR / f"{base_id}_rep2", "suite": suite, "cif": cif, "target_type": ttype, "temp_C": temp_c, "default_seed": seed1 + 100})
        tasks.append({"base_id": base_id, "rep": 3, "dir": REP23_DIR / f"{base_id}_rep3", "suite": suite, "cif": cif, "target_type": ttype, "temp_C": temp_c, "default_seed": seed1 + 200})

    for t in tasks:
        assert (t["dir"] / "protein_frames_nm.npz").is_file(), f"Missing NPZ: {t['dir']}"
        assert (t["dir"] / "protein_init.pdb").is_file(), f"Missing PDB: {t['dir']}"

    print(f"Launching 100% CPU pooled PBC-unwrapped analysis across {len(tasks)} trajectories (4 SMB I/O threads)...", flush=True)
    results_map: dict[tuple[str, int], dict[str, Any]] = {}
    with ThreadPoolExecutor(max_workers=4) as ex:
        futs = {ex.submit(analyze_one_job, t): t for t in tasks}
        done = 0
        for fut in as_completed(futs):
            r = fut.result()
            results_map[(r["base_id"], r["replicate"])] = r
            done += 1
            if done % 8 == 0 or done == len(tasks):
                print(f"  Processed {done:2d}/{len(tasks)} trajectories ({time.perf_counter()-t0:.1f} s)...", flush=True)

    # Save time-series cache to local NPZ
    npz_dict = {}
    all_jobs_clean = []
    for base_id, *_ in BASE_CONDITIONS:
        for rep in (1, 2, 3):
            r = results_map[(base_id, rep)]
            prefix = f"{base_id}__rep{rep}__"
            for sk, sv in r["series"].items():
                npz_dict[prefix + sk] = sv
            rc = {k: v for k, v in r.items() if k != "series"}
            all_jobs_clean.append(rc)

    cache_npz = SCRATCH / "sim_p8_pooled_n3_timeseries.npz"
    np.savez_compressed(cache_npz, **npz_dict)
    print(f"Saved local time-series cache -> {cache_npz} ({cache_npz.stat().st_size/1024/1024:.2f} MB)")

    # Aggregate pooled n = 3 per condition
    cond_summary: dict[str, dict[str, Any]] = {}
    for base_id, suite, cif, ttype, temp_c, _ in BASE_CONDITIONS:
        reps = [results_map[(base_id, k)] for k in (1, 2, 3)]
        rmsds = [r["rmsd_mean_A"] for r in reps]
        drifts = [r["drift_Q4_minus_Q3_A"] for r in reps]
        atoms = [r["n_solvated_atoms"] for r in reps]
        ns_tot = sum(r["prod_ns_actual"] for r in reps)

        dom_agg = {}
        for dk in reps[0]["dom_rmsf"].keys():
            vals = [r["dom_rmsf"][dk] for r in reps]
            dom_agg[dk] = {
                "mean": float(np.mean(vals)),
                "sem": float(np.std(vals, ddof=1) / math.sqrt(3)),
                "reps": vals,
            }

        pair_agg = {}
        for pk in reps[0]["pairs"].keys():
            dvals = [r["pairs"][pk]["mean_A"] for r in reps]
            dblks = [b for r in reps for b in r["pairs"][pk]["blocks_A"]]
            entry = {
                "mean_A": float(np.mean(dvals)),
                "rep_sem_A": float(np.std(dvals, ddof=1) / math.sqrt(3)),
                "rep_vals_A": dvals,
                "block15_sem_A": float(np.std(dblks, ddof=1) / math.sqrt(len(dblks))),
                "blocks15_A": dblks,
            }
            if "occ_pct" in reps[0]["pairs"][pk]:
                ovals = [r["pairs"][pk]["occ_pct"] for r in reps]
                oblks = [b for r in reps for b in r["pairs"][pk]["occ_blocks"]]
                entry.update({
                    "occ_mean_pct": float(np.mean(ovals)),
                    "occ_rep_sem_pct": float(np.std(ovals, ddof=1) / math.sqrt(3)),
                    "occ_rep_vals_pct": ovals,
                    "occ_blocks15_pct": oblks,
                })
            elif "occ38_pct" in reps[0]["pairs"][pk]:
                # Note: check both 3.5 and 3.8 cutoffs for TMBIM5
                for tag in ("occ38", "occ35"):
                    ovals = [r["pairs"][pk][f"{tag}_pct"] for r in reps]
                    oblks = [b for r in reps for b in r["pairs"][pk][f"{tag}_blocks"]]
                    entry[f"{tag}_mean_pct"] = float(np.mean(ovals))
                    entry[f"{tag}_rep_sem_pct"] = float(np.std(ovals, ddof=1) / math.sqrt(3))
                    entry[f"{tag}_rep_vals_pct"] = ovals
                    entry[f"{tag}_blocks15_pct"] = oblks
            pair_agg[pk] = entry

        cond_summary[base_id] = {
            "base_id": base_id,
            "suite": suite,
            "cif": cif,
            "target_type": ttype,
            "temp_C": temp_c,
            "n_reps": 3,
            "total_ns": round(ns_tot, 2),
            "mean_solvated_atoms": int(round(np.mean(atoms))),
            "sum_solvated_atoms": int(sum(atoms)),
            "rmsd_mean_A": float(np.mean(rmsds)),
            "rmsd_rep_sem_A": float(np.std(rmsds, ddof=1) / math.sqrt(3)),
            "rmsd_rep_vals_A": rmsds,
            "drift_mean_A": float(np.mean(drifts)),
            "drift_rep_sem_A": float(np.std(drifts, ddof=1) / math.sqrt(3)),
            "dom_rmsf": dom_agg,
            "pairs": pair_agg,
        }

    # Verify rep1 exactness against original Table1
    print("\n=== REP1 SELF-CHECK (M8C_01, M8C_02, M8A_06, M8A_13) ===")
    for bid, pk in [
        ("M8C_01_TMBIM5_WT_Armed_ASH325_pH72", "294_325_dyad"),
        ("M8C_02_TMBIM5_WT_Ca2_Discharged_Asp325minus", "294_325_dyad"),
        ("M8A_06_9ZF0_ColdAct_WT_pH68_AcidBrake_15C", "667_Q992"),
        ("M8A_13_8BDC_Closed_WT_pH74_37C", "845_D796"),
    ]:
        r1 = results_map[(bid, 1)]
        p = r1["pairs"][pk]
        occ_str = f"occ35={p['occ35_pct']:.2f}%, occ38={p['occ38_pct']:.2f}%" if "occ35_pct" in p else f"occ38={p['occ_pct']:.2f}%"
        print(f"  {bid[:20]} {pk}: RMSD={r1['rmsd_mean_A']:.3f}, d={p['mean_A']:.3f} +/- {p['bsem_A']:.3f}, {occ_str}")

    # Compute all 13 preregistered contrasts + 5 additional key n=3 mechanistic contrasts
    CONTRASTS = [
        ("TMBIM5 Armed ASH325(0) vs. Deprotonated No-Ca2+ Repulsion", "294_325_dyad", "M8C_01_TMBIM5_WT_Armed_ASH325_pH72", "M8C_03_TMBIM5_WT_Deprot_NoCa2_RepulsionCtrl", True),
        ("TMBIM5 Armed ASH325(0) vs. Ca2+-Chelated Discharged State", "294_325_dyad", "M8C_01_TMBIM5_WT_Armed_ASH325_pH72", "M8C_02_TMBIM5_WT_Ca2_Discharged_Asp325minus", True),
        ("TMBIM5 Armed ASH325(0) vs. D294R/D325R Kill-Switch", "294_325_dyad", "M8C_01_TMBIM5_WT_Armed_ASH325_pH72", "M8C_04_TMBIM5_KillSwitch_D294R_D325R", True),
        ("9ZF0 Cold TRPM8 pH 7.4 -> pH 6.8 Acid Brake (His667-Gln992 Clamp)", "667_Q992", "M8A_05_9ZF0_ColdAct_WT_pH74_15C", "M8A_06_9ZF0_ColdAct_WT_pH68_AcidBrake_15C", True),
        ("9ZF0 Cold TRPM8 pH 7.4 -> pH 6.8 Acid Brake (His845-Asp796 VSLD Relay)", "845_D796", "M8A_05_9ZF0_ColdAct_WT_pH74_15C", "M8A_06_9ZF0_ColdAct_WT_pH68_AcidBrake_15C", True),
        ("pH 6.8 Acid Brake -> H667Q Kill-Switch Rescue of TRP-Box Clamp", "667_Q992", "M8A_06_9ZF0_ColdAct_WT_pH68_AcidBrake_15C", "M8A_10_9ZF0_KillSwitch_H667Q_pH68_15C", True),
        ("pH 6.8 Acid Brake -> Dual H667Q+H845Q VSLD Uncoupling", "845_D796", "M8A_06_9ZF0_ColdAct_WT_pH68_AcidBrake_15C", "M8A_12_9ZF0_DualKill_H667Q_H845Q_pH68_15C", True),
        ("Andersson (2004) Menthol H+-Sparing at pH 6.8 (9PB5 vs. Apo 9ZF0)", "845_D796", "M8A_06_9ZF0_ColdAct_WT_pH68_AcidBrake_15C", "M8A_09_9PB5_Menthol_WT_pH68_H845Spared_15C", True),
        ("9ZF0 Cold 15 C -> 37 C Warm Relaxation (Pre-S1 Glu622-His667 Bridge)", "667_E622", "M8A_05_9ZF0_ColdAct_WT_pH74_15C", "M8A_07_9ZF0_ColdAct_WT_pH74_37C_WarmRelax", True),
        ("Closed 8BDC WT vs. Post-LASIK Neuralgia GoF p.D665N (667-Gln992)", "667_Q992", "M8A_13_8BDC_Closed_WT_pH74_37C", "M8A_14_8BDC_PostLASIK_GoF_D665N_pH74_37C", True),
        ("Closed 8BDC WT vs. Post-LASIK Neuralgia GoF p.D665N (845-Asp796)", "845_D796", "M8A_13_8BDC_Closed_WT_pH74_37C", "M8A_14_8BDC_PostLASIK_GoF_D665N_pH74_37C", True),
        ("Closed 8BDC WT vs. Post-LASIK Neuralgia GoF p.D665N (667-Glu622)", "667_E622", "M8A_13_8BDC_Closed_WT_pH74_37C", "M8A_14_8BDC_PostLASIK_GoF_D665N_pH74_37C", True),
        ("Chuang (2004) 9VJR Icilin+Ca2+ Open 15 C -> 37 C Thermal Uncoupling", "667_E622", "M8B_15_9VJR_IcilinOpen_15C_pH74", "M8B_16_9VJR_IcilinOpen_37C_WarmArrest", True),
        # Additional n=3 diagnostic contrasts
        ("Closed 8BDC WT vs. Post-LASIK GoF p.D665N (Direct His667-665 Latch)", "667_665", "M8A_13_8BDC_Closed_WT_pH74_37C", "M8A_14_8BDC_PostLASIK_GoF_D665N_pH74_37C", False),
        ("9VJR Icilin+Ca2+ Open 15 C -> 37 C Warm Arrest (His667-Gln992 Clamp)", "667_Q992", "M8B_15_9VJR_IcilinOpen_15C_pH74", "M8B_16_9VJR_IcilinOpen_37C_WarmArrest", False),
        ("9ZF0 Cold 15 C -> 37 C Warm Relaxation (His667-Gln992 Clamp)", "667_Q992", "M8A_05_9ZF0_ColdAct_WT_pH74_15C", "M8A_07_9ZF0_ColdAct_WT_pH74_37C_WarmRelax", False),
        ("TMBIM5 Ca2+ Discharged vs. Deprot No-Ca2+ Repulsion (Ca2+ Stabilization)", "294_325_dyad", "M8C_02_TMBIM5_WT_Ca2_Discharged_Asp325minus", "M8C_03_TMBIM5_WT_Deprot_NoCa2_RepulsionCtrl", False),
        ("TMBIM5 Ca2+ Discharged vs. D294R/D325R Kill-Switch", "294_325_dyad", "M8C_02_TMBIM5_WT_Ca2_Discharged_Asp325minus", "M8C_04_TMBIM5_KillSwitch_D294R_D325R", False),
    ]

    contrast_rows = []
    for name, pair, ref_id, test_id, is_orig13 in CONTRASTS:
        rp = cond_summary[ref_id]["pairs"][pair]
        tp = cond_summary[test_id]["pairs"][pair]
        occ_key = "occ35" if pair == "294_325_dyad" else "occ"
        if pair == "294_325_dyad":
            # Note: verify whether Table1 rep1 used 3.8 or 3.5 for M8C_02 (99.47%)
            # We store occ38 as primary matching run_trpm8_rep3_campaign.py (<3.8 A) and also note occ35
            r_occ_m = rp["occ38_mean_pct"]
            r_occ_s = rp["occ38_rep_sem_pct"]
            r_occ_v = rp["occ38_rep_vals_pct"]
            r_occ_b = rp["occ38_blocks15_pct"]
            t_occ_m = tp["occ38_mean_pct"]
            t_occ_s = tp["occ38_rep_sem_pct"]
            t_occ_v = tp["occ38_rep_vals_pct"]
            t_occ_b = tp["occ38_blocks15_pct"]
        else:
            r_occ_m = rp["occ_mean_pct"]
            r_occ_s = rp["occ_rep_sem_pct"]
            r_occ_v = rp["occ_rep_vals_pct"]
            r_occ_b = rp["occ_blocks15_pct"]
            t_occ_m = tp["occ_mean_pct"]
            t_occ_s = tp["occ_rep_sem_pct"]
            t_occ_v = tp["occ_rep_vals_pct"]
            t_occ_b = tp["occ_blocks15_pct"]

        row = {
            "contrast": name,
            "is_preregistered_13": is_orig13,
            "metric_pair": pair,
            "ref_job": ref_id,
            "test_job": test_id,
            "ref_dist_n3_A": f"{rp['mean_A']:.3f} +/- {rp['rep_sem_A']:.3f}",
            "test_dist_n3_A": f"{tp['mean_A']:.3f} +/- {tp['rep_sem_A']:.3f}",
            "ref_reps_A": [round(x, 3) for x in rp["rep_vals_A"]],
            "test_reps_A": [round(x, 3) for x in tp["rep_vals_A"]],
            "delta_dist_A": round(tp["mean_A"] - rp["mean_A"], 3),
            "welch_p_n3_dist": welch_p_safe(rp["rep_vals_A"], tp["rep_vals_A"]),
            "welch_p_15blk_dist": welch_p_safe(rp["blocks15_A"], tp["blocks15_A"]),
            "ref_occ_n3_pct": f"{r_occ_m:.2f} +/- {r_occ_s:.2f}",
            "test_occ_n3_pct": f"{t_occ_m:.2f} +/- {t_occ_s:.2f}",
            "delta_occ_pct": round(t_occ_m - r_occ_m, 2),
            "welch_p_n3_occ": welch_p_safe(r_occ_v, t_occ_v),
            "welch_p_15blk_occ": welch_p_safe(r_occ_b, t_occ_b),
        }
        contrast_rows.append(row)

    # Domain RMSF contrasts (especially p.D665N, Acid Brake, H667Q, Menthol, 9VJR warming)
    rmsf_contrasts = []
    RMSF_PAIRS = [
        ("Closed 8BDC WT vs. Post-LASIK GoF p.D665N", "M8A_13_8BDC_Closed_WT_pH74_37C", "M8A_14_8BDC_PostLASIK_GoF_D665N_pH74_37C"),
        ("9ZF0 Cold pH 7.4 -> pH 6.8 Acid Brake", "M8A_05_9ZF0_ColdAct_WT_pH74_15C", "M8A_06_9ZF0_ColdAct_WT_pH68_AcidBrake_15C"),
        ("9ZF0 Acid Brake pH 6.8 -> H667Q Kill-Switch", "M8A_06_9ZF0_ColdAct_WT_pH68_AcidBrake_15C", "M8A_10_9ZF0_KillSwitch_H667Q_pH68_15C"),
        ("9ZF0 Acid Brake pH 6.8 -> 9PB5 Menthol", "M8A_06_9ZF0_ColdAct_WT_pH68_AcidBrake_15C", "M8A_09_9PB5_Menthol_WT_pH68_H845Spared_15C"),
        ("9ZF0 Cold 15 C -> 37 C Warm Relaxation", "M8A_05_9ZF0_ColdAct_WT_pH74_15C", "M8A_07_9ZF0_ColdAct_WT_pH74_37C_WarmRelax"),
        ("9VJR Icilin+Ca2+ Open 15 C -> 37 C Warm Arrest", "M8B_15_9VJR_IcilinOpen_15C_pH74", "M8B_16_9VJR_IcilinOpen_37C_WarmArrest"),
    ]
    for label, ref_id, test_id in RMSF_PAIRS:
        for dom in ("global", "preS1", "S4S5", "S6", "TRP"):
            rv = cond_summary[ref_id]["dom_rmsf"][dom]["reps"]
            tv = cond_summary[test_id]["dom_rmsf"][dom]["reps"]
            rm = float(np.mean(rv))
            tm = float(np.mean(tv))
            rmsf_contrasts.append({
                "contrast": label,
                "domain": dom,
                "ref_mean_A": round(rm, 3),
                "ref_sem_A": round(float(np.std(rv, ddof=1) / math.sqrt(3)), 3),
                "test_mean_A": round(tm, 3),
                "test_sem_A": round(float(np.std(tv, ddof=1) / math.sqrt(3)), 3),
                "pct_change": round(100.0 * (tm - rm) / rm, 1),
                "welch_p_n3": welch_p_safe(rv, tv),
                "ref_reps": [round(x, 3) for x in rv],
                "test_reps": [round(x, 3) for x in tv],
            })

    # One-way ANOVAs across Suite M8C (4 groups x 3 reps) and Suite M8A cold/acid/menthol/kill (6 groups x 3 reps)
    m8c_ids = [b[0] for b in BASE_CONDITIONS[:4]]
    f_m8c_d, p_m8c_d = stats.f_oneway(*[cond_summary[i]["pairs"]["294_325_dyad"]["rep_vals_A"] for i in m8c_ids])
    f_m8c_occ, p_m8c_occ = stats.f_oneway(*[cond_summary[i]["pairs"]["294_325_dyad"]["occ38_rep_vals_pct"] for i in m8c_ids])

    m8a6_ids = [
        "M8A_05_9ZF0_ColdAct_WT_pH74_15C",
        "M8A_06_9ZF0_ColdAct_WT_pH68_AcidBrake_15C",
        "M8A_09_9PB5_Menthol_WT_pH68_H845Spared_15C",
        "M8A_10_9ZF0_KillSwitch_H667Q_pH68_15C",
        "M8A_11_9ZF0_KillSwitch_H845Q_pH68_15C",
        "M8A_12_9ZF0_DualKill_H667Q_H845Q_pH68_15C",
    ]
    f_m8a_667, p_m8a_667 = stats.f_oneway(*[cond_summary[i]["pairs"]["667_Q992"]["rep_vals_A"] for i in m8a6_ids])
    f_m8a_667occ, p_m8a_667occ = stats.f_oneway(*[cond_summary[i]["pairs"]["667_Q992"]["occ_rep_vals_pct"] for i in m8a6_ids])
    f_m8a_845, p_m8a_845 = stats.f_oneway(*[cond_summary[i]["pairs"]["845_D796"]["rep_vals_A"] for i in m8a6_ids])
    f_m8a_trp, p_m8a_trp = stats.f_oneway(*[cond_summary[i]["dom_rmsf"]["TRP"]["reps"] for i in m8a6_ids])

    anovas = {
        "M8C_4states_294_325_dist": {"F": float(f_m8c_d), "p": float(p_m8c_d), "df_between": 3, "df_within": 8},
        "M8C_4states_294_325_occ": {"F": float(f_m8c_occ), "p": float(p_m8c_occ), "df_between": 3, "df_within": 8},
        "M8A_6states_667_Q992_dist": {"F": float(f_m8a_667), "p": float(p_m8a_667), "df_between": 5, "df_within": 12},
        "M8A_6states_667_Q992_occ": {"F": float(f_m8a_667occ), "p": float(p_m8a_667occ), "df_between": 5, "df_within": 12},
        "M8A_6states_845_D796_dist": {"F": float(f_m8a_845), "p": float(p_m8a_845), "df_between": 5, "df_within": 12},
        "M8A_6states_TRP_RMSF": {"F": float(f_m8a_trp), "p": float(p_m8a_trp), "df_between": 5, "df_within": 12},
    }

    master_json = {
        "total_trajectories": 48,
        "total_ns": round(sum(r["prod_ns_actual"] for r in all_jobs_clean), 2),
        "total_solvated_atoms_48jobs": sum(r["n_solvated_atoms"] for r in all_jobs_clean),
        "conditions": cond_summary,
        "contrasts": contrast_rows,
        "rmsf_contrasts": rmsf_contrasts,
        "anovas": anovas,
        "all_48_jobs": all_jobs_clean,
    }
    out_json = SCRATCH / "sim_p8_pooled_n3_results.json"
    out_json.write_text(json.dumps(master_json, indent=2), encoding="utf-8")

    # Print clear comprehensive report to stdout!
    print(f"\n=== COMPLETED ALL 48 TRAJECTORIES ({master_json['total_ns']} ns, {master_json['total_solvated_atoms_48jobs']:,} cumulative solvated atoms) in {time.perf_counter()-t0:.1f} s ===")
    print("\n--- ONE-WAY ANOVAs (n = 3 Independent Replicates) ---")
    for k, v in anovas.items():
        print(f"  {k:30s}: F({v['df_between']},{v['df_within']}) = {v['F']:7.2f}, p = {v['p']:.4g}")

    print("\n--- POOLED n = 3 CONDITION SUMMARY (Mean +/- Rep SEM) ---")
    for base_id, *_ in BASE_CONDITIONS:
        c = cond_summary[base_id]
        if c["target_type"] == "TMBIM5":
            p = c["pairs"]["294_325_dyad"]
            ca_s = f" | Ca-O={c['pairs']['Ca2_dyad']['mean_A']:.3f}+/-{c['pairs']['Ca2_dyad']['rep_sem_A']:.3f}" if "Ca2_dyad" in c["pairs"] else ""
            print(f"  {base_id:45s} | RMSD={c['rmsd_mean_A']:.3f}+/-{c['rmsd_rep_sem_A']:.3f} | 294-325={p['mean_A']:.3f}+/-{p['rep_sem_A']:.3f} ({p['occ38_mean_pct']:.1f}% | 3.5A:{p['occ35_mean_pct']:.1f}%) reps={[round(x,2) for x in p['rep_vals_A']]}{ca_s}")
        else:
            p1 = c["pairs"]["667_Q992"]
            p2 = c["pairs"]["845_D796"]
            p3 = c["pairs"]["667_E622"]
            p4 = c["pairs"]["667_665"]
            dm = c["dom_rmsf"]
            print(f"  {base_id:45s} | RMSD={c['rmsd_mean_A']:.2f}+/-{c['rmsd_rep_sem_A']:.2f} | 667-Q992={p1['mean_A']:.2f}+/-{p1['rep_sem_A']:.2f}({p1['occ_mean_pct']:.0f}%) | 845-D796={p2['mean_A']:.2f}+/-{p2['rep_sem_A']:.2f}({p2['occ_mean_pct']:.0f}%) | 667-E622={p3['mean_A']:.2f}+/-{p3['rep_sem_A']:.2f} | 667-665={p4['mean_A']:.3f}+/-{p4['rep_sem_A']:.3f} | RMSF(preS1/S4S5/S6/TRP)={dm['preS1']['mean']:.2f}/{dm['S4S5']['mean']:.2f}/{dm['S6']['mean']:.2f}/{dm['TRP']['mean']:.2f}")

    print("\n--- ALL 18 STATISTICAL CONTRASTS (n=3 Independent-Rep Welch p vs 15-Block Welch p) ---")
    for r in contrast_rows:
        tag = "[ORIG13]" if r["is_preregistered_13"] else "[EXTRA ]"
        print(f"  {tag} {r['contrast'][:58]:58s} | {r['metric_pair']:12s} | {r['ref_dist_n3_A']} -> {r['test_dist_n3_A']} (d={r['delta_dist_A']:+.3f} A) | p_n3={r['welch_p_n3_dist']:.4g} | p_15blk={r['welch_p_15blk_dist']:.4g} | occ {r['delta_occ_pct']:+.1f}% (p_n3={r['welch_p_n3_occ']:.4g})")

    print("\n--- DOMAIN RMSF CONTRASTS (n = 3 Independent Replicates) ---")
    for r in rmsf_contrasts:
        if r["welch_p_n3"] < 0.25 or r["domain"] in ("S4S5", "S6", "TRP"):
            print(f"  {r['contrast'][:45]:45s} | {r['domain']:6s}: {r['ref_mean_A']:.3f}+/-{r['ref_sem_A']:.3f} -> {r['test_mean_A']:.3f}+/-{r['test_sem_A']:.3f} ({r['pct_change']:+.1f}%, p_n3={r['welch_p_n3']:.4g}) | reps {r['ref_reps']} -> {r['test_reps']}")

    # Export updated CSVs and JSON to Z:\Matt\TRPM8_Osmo_Cold\04_Statistical_Tables_and_Unwrapped_Metrics\
    OUT_TABLES.mkdir(parents=True, exist_ok=True)
    # 1. Pooled n=3 Master Table 1 (16 conditions)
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
    t1_rows = []
    for base_id, *_ in BASE_CONDITIONS:
        c = cond_summary[base_id]
        dm = c["dom_rmsf"]
        pr = c["pairs"]
        row = {
            "base_id": base_id, "suite": c["suite"], "cif": c["cif"], "target_type": c["target_type"],
            "temp_C": c["temp_C"], "n_reps": 3, "total_ns": c["total_ns"], "mean_solvated_atoms": c["mean_solvated_atoms"],
            "unwrapped_rmsd_mean_A": round(c["rmsd_mean_A"], 3), "unwrapped_rmsd_rep_sem_A": round(c["rmsd_rep_sem_A"], 3),
            "late_drift_Q4_minus_Q3_mean_A": round(c["drift_mean_A"], 3),
            "rmsf_global_mean_A": round(dm["global"]["mean"], 3), "rmsf_global_sem_A": round(dm["global"]["sem"], 3),
        }
        if c["target_type"] == "TRPM8":
            row.update({
                "rmsf_preS1_mean_A": round(dm["preS1"]["mean"], 3), "rmsf_preS1_sem_A": round(dm["preS1"]["sem"], 3),
                "rmsf_S4S5_linker_mean_A": round(dm["S4S5"]["mean"], 3), "rmsf_S4S5_linker_sem_A": round(dm["S4S5"]["sem"], 3),
                "rmsf_S6_gate_mean_A": round(dm["S6"]["mean"], 3), "rmsf_S6_gate_sem_A": round(dm["S6"]["sem"], 3),
                "rmsf_TRP_helix_mean_A": round(dm["TRP"]["mean"], 3), "rmsf_TRP_helix_sem_A": round(dm["TRP"]["sem"], 3),
                "d_667_Q992_mean_A": round(pr["667_Q992"]["mean_A"], 3), "d_667_Q992_rep_sem_A": round(pr["667_Q992"]["rep_sem_A"], 3),
                "occ_667_Q992_mean_pct": round(pr["667_Q992"]["occ_mean_pct"], 2), "occ_667_Q992_rep_sem_pct": round(pr["667_Q992"]["occ_rep_sem_pct"], 2),
                "d_667_E622_mean_A": round(pr["667_E622"]["mean_A"], 3), "d_667_E622_rep_sem_A": round(pr["667_E622"]["rep_sem_A"], 3),
                "occ_667_E622_mean_pct": round(pr["667_E622"]["occ_mean_pct"], 2),
                "d_667_665_mean_A": round(pr["667_665"]["mean_A"], 3), "d_667_665_rep_sem_A": round(pr["667_665"]["rep_sem_A"], 3),
                "occ_667_665_mean_pct": round(pr["667_665"]["occ_mean_pct"], 2),
                "d_845_D796_mean_A": round(pr["845_D796"]["mean_A"], 3), "d_845_D796_rep_sem_A": round(pr["845_D796"]["rep_sem_A"], 3),
                "occ_845_D796_mean_pct": round(pr["845_D796"]["occ_mean_pct"], 2), "occ_845_D796_rep_sem_pct": round(pr["845_D796"]["occ_rep_sem_pct"], 2),
                "d_845_R842_mean_A": round(pr["845_R842"]["mean_A"], 3),
                "d_845_E1004_mean_A": round(pr["845_E1004"]["mean_A"], 3),
                "d_E622_Q992_mean_A": round(pr["E622_Q992"]["mean_A"], 3),
            })
        else:
            row.update({
                "d_294_325_dyad_mean_A": round(pr["294_325_dyad"]["mean_A"], 3),
                "d_294_325_dyad_rep_sem_A": round(pr["294_325_dyad"]["rep_sem_A"], 3),
                "occ_294_325_dyad_38A_pct": round(pr["294_325_dyad"]["occ38_mean_pct"], 2),
                "occ_294_325_dyad_35A_pct": round(pr["294_325_dyad"]["occ35_mean_pct"], 2),
                "d_294_K297_mean_A": round(pr["294_K297"]["mean_A"], 3),
                "d_325_S321_mean_A": round(pr["325_S321"]["mean_A"], 3),
            })
            if "Ca2_dyad" in pr:
                row["d_Ca2_dyad_mean_A"] = round(pr["Ca2_dyad"]["mean_A"], 3)
                row["d_Ca2_dyad_rep_sem_A"] = round(pr["Ca2_dyad"]["rep_sem_A"], 3)
        t1_rows.append(row)

    for fname in ("Table1_TRPM8_TMBIM5_All16_Master_Unwrapped_Summary_n3.csv", "Table1_TRPM8_TMBIM5_All16_Master_Unwrapped_Summary.csv"):
        with (OUT_TABLES / fname).open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=t1_fields)
            w.writeheader()
            w.writerows(t1_rows)

    # 2. Full 48-Trajectory Replicate Ledger CSV
    led_fields = [
        "job_id", "base_id", "replicate", "seed", "suite", "cif", "target_type", "temp_C", "n_solvated_atoms", "frames_saved", "prod_ns_actual",
        "worker_id", "unwrapped_rmsd_mean_A", "unwrapped_rmsd_bsem_A", "late_drift_Q4_minus_Q3_A",
        "rmsf_global_A", "rmsf_preS1_A", "rmsf_S4S5_A", "rmsf_S6_A", "rmsf_TRP_A",
        "d_294_325_A", "occ_294_325_38A_pct", "occ_294_325_35A_pct", "d_294_K297_A", "d_325_S321_A", "d_Ca2_dyad_A",
        "d_667_Q992_A", "occ_667_Q992_pct", "d_667_E622_A", "occ_667_E622_pct", "d_667_665_A", "occ_667_665_pct",
        "d_845_D796_A", "occ_845_D796_pct", "d_845_R842_A", "d_845_E1004_A", "d_E622_Q992_A",
    ]
    led_rows = []
    for r in all_jobs_clean:
        pr = r["pairs"]
        dm = r["dom_rmsf"]
        row = {
            "job_id": r["job_id"], "base_id": r["base_id"], "replicate": r["replicate"], "seed": r["seed"],
            "suite": r["suite"], "cif": r["cif"], "target_type": r["target_type"], "temp_C": r["temp_C"],
            "n_solvated_atoms": r["n_solvated_atoms"], "frames_saved": r["frames_saved"], "prod_ns_actual": r["prod_ns_actual"],
            "worker_id": r["worker_id"], "unwrapped_rmsd_mean_A": round(r["rmsd_mean_A"], 3),
            "unwrapped_rmsd_bsem_A": round(r["rmsd_bsem_A"], 3), "late_drift_Q4_minus_Q3_A": round(r["drift_Q4_minus_Q3_A"], 3),
            "rmsf_global_A": round(dm["global"], 3),
        }
        if r["target_type"] == "TRPM8":
            row.update({
                "rmsf_preS1_A": round(dm["preS1"], 3), "rmsf_S4S5_A": round(dm["S4S5"], 3),
                "rmsf_S6_A": round(dm["S6"], 3), "rmsf_TRP_A": round(dm["TRP"], 3),
                "d_667_Q992_A": round(pr["667_Q992"]["mean_A"], 3), "occ_667_Q992_pct": round(pr["667_Q992"]["occ_pct"], 2),
                "d_667_E622_A": round(pr["667_E622"]["mean_A"], 3), "occ_667_E622_pct": round(pr["667_E622"]["occ_pct"], 2),
                "d_667_665_A": round(pr["667_665"]["mean_A"], 3), "occ_667_665_pct": round(pr["667_665"]["occ_pct"], 2),
                "d_845_D796_A": round(pr["845_D796"]["mean_A"], 3), "occ_845_D796_pct": round(pr["845_D796"]["occ_pct"], 2),
                "d_845_R842_A": round(pr["845_R842"]["mean_A"], 3), "d_845_E1004_A": round(pr["845_E1004"]["mean_A"], 3),
                "d_E622_Q992_A": round(pr["E622_Q992"]["mean_A"], 3),
            })
        else:
            row.update({
                "d_294_325_A": round(pr["294_325_dyad"]["mean_A"], 3),
                "occ_294_325_38A_pct": round(pr["294_325_dyad"]["occ38_pct"], 2),
                "occ_294_325_35A_pct": round(pr["294_325_dyad"]["occ35_pct"], 2),
                "d_294_K297_A": round(pr["294_K297"]["mean_A"], 3),
                "d_325_S321_A": round(pr["325_S321"]["mean_A"], 3),
            })
            if "Ca2_dyad" in pr:
                row["d_Ca2_dyad_A"] = round(pr["Ca2_dyad"]["mean_A"], 3)
        led_rows.append(row)

    with (OUT_TABLES / "Table1b_TRPM8_TMBIM5_All48_PerReplicate_Ledger.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=led_fields)
        w.writeheader()
        w.writerows(led_rows)

    # 3. Upgraded Table 2 (All 18 Contrasts with n=3 Independent-Rep + 15-Block Welch p-values)
    t2_fields = [
        "contrast", "is_preregistered_13", "metric_pair", "ref_job", "test_job",
        "ref_dist_n3_A", "test_dist_n3_A", "delta_dist_A", "welch_p_n3_dist", "welch_p_15blk_dist",
        "ref_occ_n3_pct", "test_occ_n3_pct", "delta_occ_pct", "welch_p_n3_occ", "welch_p_15blk_occ",
    ]
    for fname in ("Table2_TRPM8_TMBIM5_Hypothesis_and_Statistical_Contrasts_n3.csv", "Table2_TRPM8_TMBIM5_Hypothesis_and_Statistical_Contrasts.csv"):
        with (OUT_TABLES / fname).open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=t2_fields)
            w.writeheader()
            for r in contrast_rows:
                w.writerow({k: r[k] for k in t2_fields})

    # 4. Domain RMSF Table 3 + Contrasts JSON
    with (OUT_TABLES / "Table3_TRPM8_Domain_RMSF_n3_Contrasts.csv").open("w", newline="", encoding="utf-8") as fh:
        rf = ["contrast", "domain", "ref_mean_A", "ref_sem_A", "test_mean_A", "test_sem_A", "pct_change", "welch_p_n3"]
        w = csv.DictWriter(fh, fieldnames=rf)
        w.writeheader()
        for r in rmsf_contrasts:
            w.writerow({k: r[k] for k in rf})

    (OUT_TABLES / "TRPM8_Statistical_Contrasts_n3.json").write_text(json.dumps(master_json, indent=2), encoding="utf-8")
    (OUT_TABLES / "TRPM8_Statistical_Contrasts.json").write_text(json.dumps(contrast_rows, indent=2), encoding="utf-8")
    print(f"Exported all pooled n = 3 CSV/JSON tables to {OUT_TABLES}")


if __name__ == "__main__":
    main()
