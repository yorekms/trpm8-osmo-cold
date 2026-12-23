#!/usr/bin/env python3
"""
100% CPU-Only Wave 2C (Sim_P11) Analysis Engine — ZERO GPU IMPORTS:
  1. Pools 21 new Block B (rep4-6) TRPM8 explicit-water trajectories from
     Z:\Matt\Sim_P11_TRPM8_Wave2C_Polish\results\ with our cached 48 Wave 1 + Wave 2B
     trajectories (total = 69 explicit-water trajectories, 689.5 ns; n=6 on M8A_05/06/07/09/10
     and M8B_15/16, n=3 on M8C_01-04 and M8A_08/11/12/13/14).
  2. Analyzes all 10 new Block C (M8D-3b) explicit-water epitope trajectories (including
     official AmberTools 24.8 phosaa14SB true -2e SEP/TPO) and pools them with Sim_P7
     M8D-3 (M8D_19-24) for 16 total epitope trajectories (320.0 ns), decomposing:
       - Intermolecular A+B- (TRPM8 Arg <-> Scaffold Asp/Glu/SEP)
       - Intermolecular A-B+ (TRPM8 Asp/Glu/SEP/TPO <-> Scaffold Arg/Lys)
       - Intramolecular A+A- (TRPM8 Arg <-> TRPM8 SEP/TPO self-chelation!)
       - Top residue-pair occupancies, heavy contacts <= 4.5 A, COM distance, n=3 Welch tests.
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

SCRATCH = Path(r"C:\Users\patel\.gemini\antigravity\brain\b01dc75c-51b2-4020-82a0-aab82693f3e0\scratch")
P11_RES = Path(r"Z:\Matt\Sim_P11_TRPM8_Wave2C_Polish\results")
P7_RES  = Path(r"Z:\Matt\Sim_P7_TRPM8_SuiteM8D_LLPS\results")
P11V2   = Path(r"Z:\Matt\Sim_P11_v2_TRPM8_BlockA_kdh_Corrected")

TRPM8_DOMAINS = {
    "preS1": (615, 695),
    "S4S5": (850, 866),
    "S6": (965, 988),
    "TRP": (990, 1012),
}

BLOCK_B_BASES = [
    ("M8A_05_9ZF0_ColdAct_WT_pH74_15C", "M8A_TRPM8_ProtonGate", "9ZF0.cif", 15.0, 7405),
    ("M8A_06_9ZF0_ColdAct_WT_pH68_AcidBrake_15C", "M8A_TRPM8_ProtonGate", "9ZF0.cif", 15.0, 7406),
    ("M8A_07_9ZF0_ColdAct_WT_pH74_37C_WarmRelax", "M8A_TRPM8_ProtonGate", "9ZF0.cif", 37.0, 7407),
    ("M8A_09_9PB5_Menthol_WT_pH68_H845Spared_15C", "M8A_TRPM8_ProtonGate", "9PB5.cif", 15.0, 7409),
    ("M8A_10_9ZF0_KillSwitch_H667Q_pH68_15C", "M8A_TRPM8_ProtonGate", "9ZF0.cif", 15.0, 7410),
    ("M8B_15_9VJR_IcilinOpen_15C_pH74", "M8B_Icilin_ThermalUncoupling", "9VJR.cif", 15.0, 7415),
    ("M8B_16_9VJR_IcilinOpen_37C_WarmArrest", "M8B_Icilin_ThermalUncoupling", "9VJR.cif", 37.0, 7416),
]


def parse_pdb_full(pdb_path: Path) -> dict[str, Any]:
    coords_A, ca_idx, ca_resnums = [], [], []
    res_heavy: dict[int, list[int]] = {}
    atom_meta: list[dict[str, Any]] = []
    atom_i = 0
    for line in pdb_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        aname = line[12:16].strip()
        rname = line[17:20].strip()
        chain = line[21].strip() or "A"
        rnum_str = line[22:26].strip()
        x = float(line[30:38])
        y = float(line[38:46])
        z = float(line[46:54])
        elem = line[76:78].strip() if len(line) >= 78 else ""
        if not elem:
            s = aname.lstrip("0123456789")
            elem = s[0] if s else "C"
        try:
            rn = int(rnum_str)
        except ValueError:
            rn = -1
        coords_A.append((x, y, z))
        atom_meta.append({"idx": atom_i, "aname": aname, "rname": rname, "chain": chain, "rnum": rn, "elem": elem.upper()})
        if rn >= 0:
            if aname == "CA":
                ca_idx.append(atom_i)
                ca_resnums.append(rn)
            if elem.upper() != "H":
                res_heavy.setdefault(rn, []).append(atom_i)
        atom_i += 1
    return {
        "ref_nm": np.asarray(coords_A, dtype=np.float64) / 10.0,
        "ca_idx": np.asarray(ca_idx, dtype=int),
        "ca_resnums": np.asarray(ca_resnums, dtype=int),
        "res_heavy": {k: np.asarray(v, dtype=int) for k, v in res_heavy.items()},
        "atoms": atom_meta,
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
    sub_A = xyz_nm[:, ca_idx, :].astype(np.float64) * 10.0
    n_f = sub_A.shape[0]
    ref0 = sub_A[0] - np.mean(sub_A[0], axis=0, keepdims=True)
    aligned = np.empty_like(sub_A)
    rmsd_t = np.zeros(n_f, dtype=np.float64)
    for t in range(n_f):
        mob = sub_A[t] - np.mean(sub_A[t], axis=0, keepdims=True)
        u_m, _, vt_m = np.linalg.svd(mob.T @ ref0)
        d_s = np.sign(np.linalg.det(u_m @ vt_m))
        aln = mob @ (u_m @ np.diag([1.0, 1.0, d_s]) @ vt_m)
        aligned[t] = aln
        rmsd_t[t] = math.sqrt(float(np.mean(np.sum((aln - ref0) ** 2, axis=-1))))

    eq_start = n_f // 4
    eq_aln = aligned[eq_start:]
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


def analyze_block_b_job(task: dict[str, Any]) -> dict[str, Any]:
    jdir: Path = task["dir"]
    base_id: str = task["base_id"]
    rep: int = task["rep"]
    job_id = f"{base_id}_rep{rep}"

    pdb_info = parse_pdb_full(jdir / "protein_init.pdb")
    js = json.loads((jdir / "result_summary.json").read_text(encoding="utf-8"))
    npz = np.load(jdir / "protein_frames_nm.npz")
    xyz_raw = npz["xyz_nm"]
    box_raw = npz["box_vecs_nm"]

    ref_nm = pdb_info["ref_nm"]
    assert xyz_raw.shape[1] == ref_nm.shape[0], f"{job_id}: atom mismatch"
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
    for dname, (rlo, rhi) in TRPM8_DOMAINS.items():
        mask = (resnums >= rlo) & (resnums <= rhi)
        dom_rmsf[dname] = float(np.mean(rmsf_ca[mask])) if np.any(mask) else math.nan

    pair_stats: dict[str, Any] = {}
    series_dump: dict[str, np.ndarray] = {
        "rmsd_t": rmsd_t.astype(np.float32),
        "rmsf_ca": rmsf_ca.astype(np.float32),
        "ca_resnums": resnums.astype(np.int32),
    }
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
        "seed": task["seed"],
        "suite": task["suite"],
        "cif": task["cif"],
        "target_type": "TRPM8",
        "temp_C": task["temp_C"],
        "n_solvated_atoms": int(js.get("n_solvated_atoms", 0)),
        "frames_saved": int(n_f),
        "prod_ns_actual": round(n_f * 0.02, 3),
        "worker_id": js.get("worker_id", "Sim_P11"),
        "rmsd_mean_A": rmsd_mean,
        "rmsd_bsem_A": rmsd_bsem,
        "rmsd_blocks_A": rmsd_blocks,
        "drift_Q4_minus_Q3_A": drift_q43,
        "dom_rmsf": dom_rmsf,
        "pairs": pair_stats,
        "_series": series_dump,
    }


def min_img_dists_A(pos1_nm: np.ndarray, pos2_nm: np.ndarray, box_nm: np.ndarray, box_inv: np.ndarray) -> np.ndarray:
    """Exact triclinic minimum-image pairwise distance matrix (in Angstroms) between two atom sets."""
    diff = pos1_nm[:, None, :] - pos2_nm[None, :, :]
    frac = diff @ box_inv
    frac -= np.round(frac)
    cart = frac @ box_nm
    return np.sqrt(np.sum(cart * cart, axis=-1)) * 10.0


def analyze_block_c_job(job_spec: dict[str, Any]) -> dict[str, Any]:
    """Analyze one explicit-water epitope MD job (Sim_P7 or Sim_P11 M8D-3b) with exact PBC min-image distances."""
    jdir: Path = job_spec["dir"]
    jid: str = job_spec["job_id"]
    pdb_info = parse_pdb_full(jdir / "protein_init.pdb")
    atoms = pdb_info["atoms"]
    ai = json.loads((jdir / "atom_indices.json").read_text(encoding="utf-8"))
    js = json.loads((jdir / "result_summary.json").read_text(encoding="utf-8"))
    npz = np.load(jdir / "protein_frames_nm.npz")
    xyz_raw = npz["xyz_nm"].astype(np.float64)
    box_raw = npz["box_vecs_nm"].astype(np.float64)

    n_f = xyz_raw.shape[0]
    eq_start = n_f // 5  # 4.0 to 20.0 ns (frames 160..800 for 800 frames, matching Sim_P7 M8D-3 exact window!)

    chA_heavy = np.asarray(ai["chA_heavy"], dtype=int)
    chB_heavy = np.asarray(ai["chB_heavy"], dtype=int)
    pos_A = np.asarray(ai["pos_A"], dtype=int)
    neg_A = np.asarray(ai["neg_A"], dtype=int)
    pos_B = np.asarray(ai["pos_B"], dtype=int)
    neg_B = np.asarray(ai["neg_B"], dtype=int)

    # Identify residue-level charged groups for exact residue-pair salt bridge decomposition
    def group_by_res(idx_arr):
        grp: dict[tuple[str, int, str], list[int]] = {}
        for i in idx_arr:
            m = atoms[int(i)]
            # Exclude C-terminal OXT/O backbone if needed, keep sidechain charged atoms + SEP/TPO O1P/O2P/O3P
            if m["aname"] in ("O", "OXT") and m["rname"] not in ("ASP", "GLU", "SEP", "TPO"):
                continue
            grp.setdefault((m["chain"], m["rnum"], m["rname"]), []).append(int(i))
        return {k: np.asarray(v, dtype=int) for k, v in grp.items()}

    # Build strict sidechain-only charged residue groups (excluding C-term backbone OXT)
    pos_A_res = {}
    neg_A_res = {}
    pos_B_res = {}
    neg_B_res = {}
    for m in atoms:
        i, ch, rn, rname, an = m["idx"], m["chain"], m["rnum"], m["rname"], m["aname"]
        is_pos = (rname == "ARG" and an in ("NH1", "NH2", "NE")) or (rname == "LYS" and an == "NZ")
        is_neg = (
            (rname == "ASP" and an in ("OD1", "OD2"))
            or (rname == "GLU" and an in ("OE1", "OE2"))
            or (rname in ("SEP", "TPO") and an in ("O1P", "O2P", "O3P"))
        )
        if ch == "A":
            if is_pos: pos_A_res.setdefault((ch, rn, rname), []).append(i)
            if is_neg: neg_A_res.setdefault((ch, rn, rname), []).append(i)
        else:
            if is_pos: pos_B_res.setdefault((ch, rn, rname), []).append(i)
            if is_neg: neg_B_res.setdefault((ch, rn, rname), []).append(i)

    pos_A_res = {k: np.asarray(v, dtype=int) for k, v in pos_A_res.items()}
    neg_A_res = {k: np.asarray(v, dtype=int) for k, v in neg_A_res.items()}
    pos_B_res = {k: np.asarray(v, dtype=int) for k, v in pos_B_res.items()}
    neg_B_res = {k: np.asarray(v, dtype=int) for k, v in neg_B_res.items()}

    # Also compute exact atom-level salt bridges matching atom_indices.json (for 1:1 audit vs runner CSV)
    min_ab_t = np.zeros(n_f)
    hc_t = np.zeros(n_f)
    com_t = np.zeros(n_f)
    sb_apbm_atom_t = np.zeros(n_f)
    sb_ambp_atom_t = np.zeros(n_f)
    sb_apbm_res_t = np.zeros(n_f)
    sb_ambp_res_t = np.zeros(n_f)
    sb_intra_a_res_t = np.zeros(n_f)
    sb_intra_a_sep_t = np.zeros(n_f)

    pair_counts_apbm: dict[str, int] = {}
    pair_counts_ambp: dict[str, int] = {}
    pair_counts_intraA: dict[str, int] = {}
    n_eq = n_f - eq_start

    for f in range(n_f):
        bm = box_raw[f]
        bi = np.linalg.inv(bm)
        # Re-image chain B COM relative to chain A COM so intra-frame distances are exact
        ca_pos = xyz_raw[f, chA_heavy, :]
        cb_pos = xyz_raw[f, chB_heavy, :]
        # First unwrap each chain internally relative to its atom 0
        # (Use exact min-image for all intermolecular pairs!)
        d_ab = min_img_dists_A(ca_pos, cb_pos, bm, bi)
        min_ab_t[f] = float(np.min(d_ab))
        hc_t[f] = float(np.sum(d_ab <= 4.5))

        # Approximate COM min-image using first atom of each chain unwrapped
        comA = np.mean(ca_pos - np.round((ca_pos - ca_pos[0]) @ bi) @ bm, axis=0)
        comB = np.mean(cb_pos - np.round((cb_pos - cb_pos[0]) @ bi) @ bm, axis=0)
        dcom = comA - comB
        dcom -= np.round(dcom @ bi) @ bm
        com_t[f] = float(np.linalg.norm(dcom)) * 10.0

        # Runner-style atom-pair salt bridges (<= 4.0 A)
        if len(pos_A) and len(neg_B):
            sb_apbm_atom_t[f] = float(np.sum(min_img_dists_A(xyz_raw[f, pos_A], xyz_raw[f, neg_B], bm, bi) <= 4.0))
        if len(neg_A) and len(pos_B):
            sb_ambp_atom_t[f] = float(np.sum(min_img_dists_A(xyz_raw[f, neg_A], xyz_raw[f, pos_B], bm, bi) <= 4.0))

        # Residue-pair salt bridges (exact biological count: 1 per residue pair <= 4.0 A!)
        c_apbm = 0
        for ka, ia in pos_A_res.items():
            for kb, ib in neg_B_res.items():
                if float(np.min(min_img_dists_A(xyz_raw[f, ia], xyz_raw[f, ib], bm, bi))) <= 4.0:
                    c_apbm += 1
                    if f >= eq_start:
                        lbl = f"{ka[2]}{ka[1]}-{kb[2]}{kb[1]}"
                        pair_counts_apbm[lbl] = pair_counts_apbm.get(lbl, 0) + 1
        sb_apbm_res_t[f] = c_apbm

        c_ambp = 0
        for ka, ia in neg_A_res.items():
            for kb, ib in pos_B_res.items():
                if float(np.min(min_img_dists_A(xyz_raw[f, ia], xyz_raw[f, ib], bm, bi))) <= 4.0:
                    c_ambp += 1
                    if f >= eq_start:
                        lbl = f"{ka[2]}{ka[1]}-{kb[2]}{kb[1]}"
                        pair_counts_ambp[lbl] = pair_counts_ambp.get(lbl, 0) + 1
        sb_ambp_res_t[f] = c_ambp

        # Intramolecular Chain A (TRPM8 Arg <-> TRPM8 Asp/Glu/SEP/TPO self-chelation!)
        c_intra = 0
        c_intra_sep = 0
        for ka, ia in pos_A_res.items():
            for kn, ineg in neg_A_res.items():
                if float(np.min(min_img_dists_A(xyz_raw[f, ia], xyz_raw[f, ineg], bm, bi))) <= 4.0:
                    c_intra += 1
                    if kn[2] in ("SEP", "TPO"):
                        c_intra_sep += 1
                    if f >= eq_start:
                        lbl = f"{ka[2]}{ka[1]}-{kn[2]}{kn[1]}"
                        pair_counts_intraA[lbl] = pair_counts_intraA.get(lbl, 0) + 1
        sb_intra_a_res_t[f] = c_intra
        sb_intra_a_sep_t[f] = c_intra_sep

    sb_tot_res_t = sb_apbm_res_t + sb_ambp_res_t
    sb_tot_atom_t = sb_apbm_atom_t + sb_ambp_atom_t

    def pack(arr):
        m, s, b = five_block_stats(arr[eq_start:])
        return {"mean": round(m, 4), "bsem": round(s, 4), "blocks": [round(x, 4) for x in b]}

    top_apbm = sorted([(k, round(100.0 * v / n_eq, 1)) for k, v in pair_counts_apbm.items()], key=lambda x: -x[1])[:8]
    top_ambp = sorted([(k, round(100.0 * v / n_eq, 1)) for k, v in pair_counts_ambp.items()], key=lambda x: -x[1])[:8]
    top_intra = sorted([(k, round(100.0 * v / n_eq, 1)) for k, v in pair_counts_intraA.items()], key=lambda x: -x[1])[:8]

    return {
        "job_id": jid,
        "group": job_spec["group"],
        "rep": job_spec["rep"],
        "source": job_spec["source"],
        "n_solvated_atoms": int(ai.get("n_solvated_atoms", js.get("n_solvated_atoms", 0))),
        "frames": int(n_f),
        "prod_ns": round(float(js.get("prod_ns", 20.0)), 2),
        "runner_sb_mean": js.get("mean_salt_bridges_le4p0A"),
        "min_ab_A": pack(min_ab_t),
        "com_dist_A": pack(com_t),
        "heavy_contacts": pack(hc_t),
        "sb_total_res": pack(sb_tot_res_t),
        "sb_apbm_res": pack(sb_apbm_res_t),
        "sb_ambp_res": pack(sb_ambp_res_t),
        "sb_total_atom": pack(sb_tot_atom_t),
        "sb_apbm_atom": pack(sb_apbm_atom_t),
        "sb_ambp_atom": pack(sb_ambp_atom_t),
        "sb_intraA_res": pack(sb_intra_a_res_t),
        "sb_intraA_sep_res": pack(sb_intra_a_sep_t),
        "top_apbm_pairs_pct": top_apbm,
        "top_ambp_pairs_pct": top_ambp,
        "top_intraA_pairs_pct": top_intra,
    }


def welch_p(a, b) -> float:
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    if len(a) < 2 or len(b) < 2:
        return float("nan")
    if np.std(a, ddof=1) < 1e-12 and np.std(b, ddof=1) < 1e-12:
        return 0.0 if abs(np.mean(a) - np.mean(b)) > 1e-9 else 1.0
    return float(stats.ttest_ind(a, b, equal_var=False).pvalue)


def cohen_d(a, b) -> float:
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    sp = math.sqrt(((len(a) - 1) * np.var(a, ddof=1) + (len(b) - 1) * np.var(b, ddof=1)) / max(1, len(a) + len(b) - 2))
    return float((np.mean(b) - np.mean(a)) / sp) if sp > 1e-12 else 0.0


def main():
    t0 = time.time()
    print("=== [1/3] UNWRAPPING 21 NEW BLOCK B (rep4-6) EXPLICIT-WATER TRAJECTORIES (CPU-ONLY) ===")
    b_tasks = []
    for base_id, suite, cif, temp_C, s4 in BLOCK_B_BASES:
        for rep, offset in [(4, 0), (5, 100), (6, 200)]:
            jid = f"{base_id}_rep{rep}"
            jdir = P11_RES / jid
            assert (jdir / "protein_frames_nm.npz").exists(), f"Missing {jdir}"
            b_tasks.append({
                "dir": jdir, "base_id": base_id, "rep": rep, "seed": s4 + offset,
                "suite": suite, "cif": cif, "temp_C": temp_C,
            })

    new_b_jobs = []
    cached_npz_path = SCRATCH / "sim_p11_pooled_n6_timeseries.npz"
    cached_ts = dict(np.load(cached_npz_path)) if cached_npz_path.exists() else {}
    if all(f"{t['base_id']}_rep{t['rep']}__rmsd_t" in cached_ts for t in b_tasks):
        print("  [FAST CACHE] Reusing already-unwrapped 21 Block B timeseries from sim_p11_pooled_n6_timeseries.npz!")
        for t in b_tasks:
            jid = f"{t['base_id']}_rep{t['rep']}"
            js = json.loads((t["dir"] / "result_summary.json").read_text(encoding="utf-8"))
            rmsd_t = cached_ts[f"{jid}__rmsd_t"].astype(np.float64)
            rmsf_ca = cached_ts[f"{jid}__rmsf_ca"].astype(np.float64)
            resnums = cached_ts[f"{jid}__ca_resnums"]
            n_f = len(rmsd_t)
            eq_start, q3_start, q4_start = n_f // 4, n_f // 2, (3 * n_f) // 4
            rmsd_mean, rmsd_bsem, rmsd_blocks = five_block_stats(rmsd_t[eq_start:])
            drift_q43 = float(np.mean(rmsd_t[q4_start:]) - np.mean(rmsd_t[q3_start:q4_start]))
            dom_rmsf = {"global": float(np.mean(rmsf_ca))}
            for dname, (rlo, rhi) in TRPM8_DOMAINS.items():
                mask = (resnums >= rlo) & (resnums <= rhi)
                dom_rmsf[dname] = float(np.mean(rmsf_ca[mask])) if np.any(mask) else math.nan
            pair_stats = {}
            for pname in ("667_Q992", "667_E622", "667_665", "845_D796", "845_R842", "845_E1004", "E622_Q992"):
                k = f"{jid}__d_{pname}"
                if k in cached_ts:
                    ds_eq = cached_ts[k].astype(np.float64)[eq_start:]
                    dm, dsem, dblk = five_block_stats(ds_eq)
                    om, osem, oblk = five_block_stats((ds_eq < 3.8).astype(np.float64) * 100.0)
                    pair_stats[pname] = {"mean_A": dm, "bsem_A": dsem, "blocks_A": dblk, "occ_pct": om, "occ_bsem": osem, "occ_blocks": oblk}
            new_b_jobs.append({
                "job_id": jid, "base_id": t["base_id"], "replicate": t["rep"], "seed": t["seed"],
                "suite": t["suite"], "cif": t["cif"], "target_type": "TRPM8", "temp_C": t["temp_C"],
                "n_solvated_atoms": int(js.get("n_solvated_atoms", 0)), "frames_saved": int(n_f),
                "prod_ns_actual": round(n_f * 0.02, 3), "worker_id": js.get("worker_id", "Sim_P11"),
                "rmsd_mean_A": rmsd_mean, "rmsd_bsem_A": rmsd_bsem, "rmsd_blocks_A": rmsd_blocks,
                "drift_Q4_minus_Q3_A": drift_q43, "dom_rmsf": dom_rmsf, "pairs": pair_stats,
            })
        p8_prev = json.loads((SCRATCH / "sim_p8_pooled_n3_results.json").read_text(encoding="utf-8"))
    else:
        new_b_series = {}
        with ThreadPoolExecutor(max_workers=4) as ex:
            futs = {ex.submit(analyze_block_b_job, t): t["base_id"] + f"_rep{t['rep']}" for t in b_tasks}
            for fut in as_completed(futs):
                res = fut.result()
                ser = res.pop("_series")
                new_b_jobs.append(res)
                for k, arr in ser.items():
                    new_b_series[f"{res['job_id']}__{k}"] = arr
        p8_prev = json.loads((SCRATCH / "sim_p8_pooled_n3_results.json").read_text(encoding="utf-8"))
        old_ts = dict(np.load(SCRATCH / "sim_p8_pooled_n3_timeseries.npz"))
        old_ts.update(new_b_series)
        np.savez_compressed(cached_npz_path, **old_ts)

    all_69 = list(p8_prev["all_48_jobs"]) + sorted(new_b_jobs, key=lambda x: (x["base_id"], x["replicate"]))
    by_base: dict[str, list[dict]] = {}
    for j in all_69:
        by_base.setdefault(j["base_id"], []).append(j)
    for k in by_base:
        by_base[k].sort(key=lambda x: x["replicate"])

    print(f"\nPooled Block B+P8+W1: {len(all_69)} trajectories, {sum(j['prod_ns_actual'] for j in all_69):.1f} ns, {sum(j['n_solvated_atoms'] for j in all_69):,} cumulative atoms ({time.time()-t0:.1f}s)")

    # Summarize all 16 conditions (n=6 on 7 upgraded conditions, n=3 on 9 settled conditions)
    cond_summaries = {}
    for base_id, jlist in sorted(by_base.items()):
        n_rep = len(jlist)
        rmsds = [j["rmsd_mean_A"] for j in jlist]
        drifts = [j["drift_Q4_minus_Q3_A"] for j in jlist]
        cs: dict[str, Any] = {
            "base_id": base_id,
            "n_reps": n_rep,
            "suite": jlist[0]["suite"],
            "cif": jlist[0]["cif"],
            "target_type": jlist[0]["target_type"],
            "temp_C": jlist[0]["temp_C"],
            "mean_atoms": int(round(np.mean([j["n_solvated_atoms"] for j in jlist]))),
            "total_ns": round(sum(j["prod_ns_actual"] for j in jlist), 2),
            "rmsd_mean": float(np.mean(rmsds)),
            "rmsd_sem": float(np.std(rmsds, ddof=1) / math.sqrt(n_rep)),
            "drift_mean": float(np.mean(drifts)),
            "dom_rmsf": {},
            "pairs": {},
        }
        for dname in jlist[0]["dom_rmsf"]:
            vals = [j["dom_rmsf"][dname] for j in jlist]
            cs["dom_rmsf"][dname] = {
                "mean": float(np.mean(vals)),
                "sem": float(np.std(vals, ddof=1) / math.sqrt(n_rep)),
                "reps": vals,
            }
        for pname in jlist[0]["pairs"]:
            dvals = [j["pairs"][pname]["mean_A"] for j in jlist]
            dblks = [x for j in jlist for x in j["pairs"][pname]["blocks_A"]]
            entry = {
                "mean_A": float(np.mean(dvals)),
                "sem_A": float(np.std(dvals, ddof=1) / math.sqrt(n_rep)),
                "reps_A": dvals,
                "blocks_A": dblks,
            }
            if "occ_pct" in jlist[0]["pairs"][pname]:
                ovals = [j["pairs"][pname]["occ_pct"] for j in jlist]
                oblks = [x for j in jlist for x in j["pairs"][pname]["occ_blocks"]]
                entry.update({
                    "occ_pct": float(np.mean(ovals)),
                    "occ_sem": float(np.std(ovals, ddof=1) / math.sqrt(n_rep)),
                    "occ_reps": ovals,
                    "occ_blocks": oblks,
                })
            elif "occ38_pct" in jlist[0]["pairs"][pname]:
                ovals = [j["pairs"][pname]["occ38_pct"] for j in jlist]
                oblks = [x for j in jlist for x in j["pairs"][pname]["occ38_blocks"]]
                o35 = [j["pairs"][pname]["occ35_pct"] for j in jlist]
                entry.update({
                    "occ_pct": float(np.mean(ovals)),
                    "occ_sem": float(np.std(ovals, ddof=1) / math.sqrt(n_rep)),
                    "occ_reps": ovals,
                    "occ_blocks": oblks,
                    "occ35_pct": float(np.mean(o35)),
                })
            cs["pairs"][pname] = entry
        cond_summaries[base_id] = cs

    # Compute key upgraded n=6 distance & RMSF contrasts
    key_dist_contrasts = [
        ("9ZF0 Cold pH 7.4 -> pH 6.8 Acid Clamp (n=6)", "M8A_05_9ZF0_ColdAct_WT_pH74_15C", "M8A_06_9ZF0_ColdAct_WT_pH68_AcidBrake_15C", "667_Q992"),
        ("9ZF0 Cold pH 7.4 -> pH 6.8 VSLD Relay (n=6)", "M8A_05_9ZF0_ColdAct_WT_pH74_15C", "M8A_06_9ZF0_ColdAct_WT_pH68_AcidBrake_15C", "845_D796"),
        ("pH 6.8 Acid -> H667Q Kill-Switch Rescue (n=6)", "M8A_06_9ZF0_ColdAct_WT_pH68_AcidBrake_15C", "M8A_10_9ZF0_KillSwitch_H667Q_pH68_15C", "667_Q992"),
        ("pH 6.8 Acid -> 9PB5 Menthol VSLD (n=6)", "M8A_06_9ZF0_ColdAct_WT_pH68_AcidBrake_15C", "M8A_09_9PB5_Menthol_WT_pH68_H845Spared_15C", "845_D796"),
        ("9ZF0 Cold 15 C -> 37 C Warm Clamp (n=6)", "M8A_05_9ZF0_ColdAct_WT_pH74_15C", "M8A_07_9ZF0_ColdAct_WT_pH74_37C_WarmRelax", "667_Q992"),
        ("9ZF0 Cold 15 C -> 37 C Pre-S1 Bridge (n=6)", "M8A_05_9ZF0_ColdAct_WT_pH74_15C", "M8A_07_9ZF0_ColdAct_WT_pH74_37C_WarmRelax", "667_E622"),
        ("9VJR Icilin+Ca2+ 15 C -> 37 C Q992 (n=6)", "M8B_15_9VJR_IcilinOpen_15C_pH74", "M8B_16_9VJR_IcilinOpen_37C_WarmArrest", "667_Q992"),
        ("9VJR Icilin+Ca2+ 15 C -> 37 C E622 (n=6)", "M8B_15_9VJR_IcilinOpen_15C_pH74", "M8B_16_9VJR_IcilinOpen_37C_WarmArrest", "667_E622"),
    ]
    n6_dist_out = []
    print("\n=== POOLED n=6 DISTANCE CONTRASTS ===")
    for label, r_id, t_id, pair in key_dist_contrasts:
        rp = cond_summaries[r_id]["pairs"][pair]
        tp = cond_summaries[t_id]["pairs"][pair]
        p_d = welch_p(rp["reps_A"], tp["reps_A"])
        p_blk = welch_p(rp["blocks_A"], tp["blocks_A"])
        p_occ = welch_p(rp["occ_reps"], tp["occ_reps"])
        mwu = float(stats.mannwhitneyu(rp["reps_A"], tp["reps_A"], alternative="two-sided").pvalue)
        cd = cohen_d(rp["reps_A"], tp["reps_A"])
        row = {
            "contrast": label, "pair": pair, "ref": r_id, "test": t_id,
            "ref_mean": rp["mean_A"], "ref_sem": rp["sem_A"], "ref_occ": rp["occ_pct"],
            "test_mean": tp["mean_A"], "test_sem": tp["sem_A"], "test_occ": tp["occ_pct"],
            "delta_A": tp["mean_A"] - rp["mean_A"], "delta_occ": tp["occ_pct"] - rp["occ_pct"],
            "cohen_d": cd, "welch_p_n6": p_d, "mwu_p_n6": mwu, "welch_p_occ_n6": p_occ, "welch_p_30blk": p_blk,
        }
        n6_dist_out.append(row)
        print(f"  {label:46s} | {rp['mean_A']:.2f}±{rp['sem_A']:.2f} -> {tp['mean_A']:.2f}±{tp['sem_A']:.2f} A (d={cd:+.2f}) | p_n6={p_d:.4g} | occ_p={p_occ:.4g} | blk30_p={p_blk:.4g}")

    key_rmsf_pairs = [
        ("9ZF0 Cold pH 7.4 -> pH 6.8 Acid (n=6)", "M8A_05_9ZF0_ColdAct_WT_pH74_15C", "M8A_06_9ZF0_ColdAct_WT_pH68_AcidBrake_15C"),
        ("9ZF0 pH 6.8 Acid -> H667Q Kill (n=6)", "M8A_06_9ZF0_ColdAct_WT_pH68_AcidBrake_15C", "M8A_10_9ZF0_KillSwitch_H667Q_pH68_15C"),
        ("9ZF0 pH 6.8 Acid -> 9PB5 Menthol (n=6)", "M8A_06_9ZF0_ColdAct_WT_pH68_AcidBrake_15C", "M8A_09_9PB5_Menthol_WT_pH68_H845Spared_15C"),
        ("9ZF0 Cold 15 C -> 37 C Warm (n=6)", "M8A_05_9ZF0_ColdAct_WT_pH74_15C", "M8A_07_9ZF0_ColdAct_WT_pH74_37C_WarmRelax"),
        ("9VJR Icilin+Ca2+ 15 C -> 37 C (n=6)", "M8B_15_9VJR_IcilinOpen_15C_pH74", "M8B_16_9VJR_IcilinOpen_37C_WarmArrest"),
    ]
    n6_rmsf_out = []
    print("\n=== POOLED n=6 DOMAIN RMSF CONTRASTS ===")
    for label, r_id, t_id in key_rmsf_pairs:
        for dom in ("global", "preS1", "S4S5", "S6", "TRP"):
            rd = cond_summaries[r_id]["dom_rmsf"][dom]
            td = cond_summaries[t_id]["dom_rmsf"][dom]
            pct = 100.0 * (td["mean"] - rd["mean"]) / rd["mean"]
            p_w = welch_p(rd["reps"], td["reps"])
            cd = cohen_d(rd["reps"], td["reps"])
            n6_rmsf_out.append({
                "contrast": label, "domain": dom, "ref_mean": rd["mean"], "ref_sem": rd["sem"],
                "test_mean": td["mean"], "test_sem": td["sem"], "pct_change": pct, "cohen_d": cd, "welch_p_n6": p_w,
            })
            if p_w < 0.25 or dom in ("S6", "TRP", "S4S5"):
                print(f"  {label:40s} | {dom:6s} | {rd['mean']:.3f} -> {td['mean']:.3f} A ({pct:+5.1f}%, d={cd:+.2f}) | p_n6={p_w:.4g}")

    # === [2/3] BLOCK C: ALL 16 EXPLICIT-WATER EPITOPE TRAJECTORIES (Sim_P7 M8D-3 + Sim_P11 M8D-3b) ===
    print("\n=== [2/3] ANALYZING ALL 16 EXPLICIT-WATER EPITOPE TRAJECTORIES (Sim_P7 + Sim_P11 Block C) ===")
    c_specs = [
        # Sim_P7 rep1
        {"dir": P7_RES / "M8D_19_AllAtom_TRPM8_1_22_x_Cav13_1668_1695_WT_18C_pH688", "job_id": "M8D_19_WT_Cav13_rep1", "group": "WT_Cav13", "rep": 1, "source": "Sim_P7"},
        {"dir": P7_RES / "M8D_20_AllAtom_TRPM8_1_22_x_Cav13_1668_1695_4pST_37C_pH730", "job_id": "M8D_20_4E_Cav13_rep1", "group": "4E_Cav13", "rep": 1, "source": "Sim_P7"},
        {"dir": P7_RES / "M8D_21_AllAtom_TRPM8_1_22_x_Nav18_595_630_WT_18C_pH688", "job_id": "M8D_21_WT_Nav18_rep1", "group": "WT_Nav18", "rep": 1, "source": "Sim_P7"},
        {"dir": P7_RES / "M8D_22_AllAtom_TRPM8_1_22_x_Nav18_595_630_Phospho_37C_pH730", "job_id": "M8D_22_4E_Nav18_rep1", "group": "4E_Nav18", "rep": 1, "source": "Sim_P7"},
        {"dir": P7_RES / "M8D_23_AllAtom_TRPM8_22_41_x_Nav18_452_475_WT_18C_pH688", "job_id": "M8D_23_Recip_Nav18_rep1", "group": "Recip_Nav18", "rep": 1, "source": "Sim_P7"},
        {"dir": P7_RES / "M8D_24_AllAtom_TRPM8_1_22_5R5Q_x_Cav13_1668_1695_KillCtrl", "job_id": "M8D_24_5R5Q_Cav13_rep1", "group": "5R5Q_Cav13", "rep": 1, "source": "Sim_P7"},
        # Sim_P11 Block C (10 new jobs)
        {"dir": P11_RES / "M8D3b_19_WT_Cav13_rep2", "job_id": "M8D3b_19_WT_Cav13_rep2", "group": "WT_Cav13", "rep": 2, "source": "Sim_P11"},
        {"dir": P11_RES / "M8D3b_19_WT_Cav13_rep3", "job_id": "M8D3b_19_WT_Cav13_rep3", "group": "WT_Cav13", "rep": 3, "source": "Sim_P11"},
        {"dir": P11_RES / "M8D3b_24_5R5Q_Cav13_rep2", "job_id": "M8D3b_24_5R5Q_Cav13_rep2", "group": "5R5Q_Cav13", "rep": 2, "source": "Sim_P11"},
        {"dir": P11_RES / "M8D3b_24_5R5Q_Cav13_rep3", "job_id": "M8D3b_24_5R5Q_Cav13_rep3", "group": "5R5Q_Cav13", "rep": 3, "source": "Sim_P11"},
        {"dir": P11_RES / "M8D3b_20p_TrueSEP_Cav13_rep1", "job_id": "M8D3b_20p_TrueSEP_Cav13_rep1", "group": "TrueSEP_Cav13", "rep": 1, "source": "Sim_P11"},
        {"dir": P11_RES / "M8D3b_20p_TrueSEP_Cav13_rep2", "job_id": "M8D3b_20p_TrueSEP_Cav13_rep2", "group": "TrueSEP_Cav13", "rep": 2, "source": "Sim_P11"},
        {"dir": P11_RES / "M8D3b_20p_TrueSEP_Cav13_rep3", "job_id": "M8D3b_20p_TrueSEP_Cav13_rep3", "group": "TrueSEP_Cav13", "rep": 3, "source": "Sim_P11"},
        {"dir": P11_RES / "M8D3b_22p_TrueSEP_Nav18_rep1", "job_id": "M8D3b_22p_TrueSEP_Nav18_rep1", "group": "TrueSEP_Nav18", "rep": 1, "source": "Sim_P11"},
        {"dir": P11_RES / "M8D3b_22p_TrueSEP_Nav18_rep2", "job_id": "M8D3b_22p_TrueSEP_Nav18_rep2", "group": "TrueSEP_Nav18", "rep": 2, "source": "Sim_P11"},
        {"dir": P11_RES / "M8D3b_22p_TrueSEP_Nav18_rep3", "job_id": "M8D3b_22p_TrueSEP_Nav18_rep3", "group": "TrueSEP_Nav18", "rep": 3, "source": "Sim_P11"},
    ]

    c_results = []
    with ThreadPoolExecutor(max_workers=4) as ex:
        futs = [ex.submit(analyze_block_c_job, sp) for sp in c_specs]
        for fut in as_completed(futs):
            r = fut.result()
            c_results.append(r)
            print(
                f"  [DONE] {r['job_id']:30s} | atomSB={r['sb_total_atom']['mean']:4.2f} (A+B-={r['sb_apbm_atom']['mean']:4.2f}, A-B+={r['sb_ambp_atom']['mean']:4.2f}) | "
                f"resSB={r['sb_total_res']['mean']:4.2f} (A+B-={r['sb_apbm_res']['mean']:4.2f}, A-B+={r['sb_ambp_res']['mean']:4.2f}) | "
                f"intraA_SEP={r['sb_intraA_sep_res']['mean']:4.2f} | HC={r['heavy_contacts']['mean']:5.1f}",
                flush=True,
            )

    c_results.sort(key=lambda x: (x["group"], x["rep"]))
    c_groups: dict[str, list[dict]] = {}
    for r in c_results:
        c_groups.setdefault(r["group"], []).append(r)

    c_group_summary = {}
    print("\n=== BLOCK C GROUP SUMMARIES (n=3 TRUE REPLICATES) ===")
    for g, rlist in c_groups.items():
        n_g = len(rlist)
        def gstat(key):
            vals = [r[key]["mean"] for r in rlist]
            blks = [b for r in rlist for b in r[key]["blocks"]]
            return {
                "mean": float(np.mean(vals)),
                "sem": float(np.std(vals, ddof=1) / math.sqrt(n_g)) if n_g > 1 else rlist[0][key]["bsem"],
                "reps": vals,
                "blocks": blks,
            }
        gs = {
            "group": g, "n": n_g,
            "sb_total_atom": gstat("sb_total_atom"),
            "sb_apbm_atom": gstat("sb_apbm_atom"),
            "sb_ambp_atom": gstat("sb_ambp_atom"),
            "sb_total_res": gstat("sb_total_res"),
            "sb_apbm_res": gstat("sb_apbm_res"),
            "sb_ambp_res": gstat("sb_ambp_res"),
            "sb_intraA_res": gstat("sb_intraA_res"),
            "sb_intraA_sep_res": gstat("sb_intraA_sep_res"),
            "heavy_contacts": gstat("heavy_contacts"),
            "com_dist_A": gstat("com_dist_A"),
            "top_apbm_per_rep": [r["top_apbm_pairs_pct"][:4] for r in rlist],
            "top_ambp_per_rep": [r["top_ambp_pairs_pct"][:4] for r in rlist],
            "top_intraA_per_rep": [r["top_intraA_pairs_pct"][:4] for r in rlist],
        }
        c_group_summary[g] = gs
        print(
            f"  {g:15s} (n={n_g}) | AtomSB={gs['sb_total_atom']['mean']:.2f}±{gs['sb_total_atom']['sem']:.2f} "
            f"(A+B-={gs['sb_apbm_atom']['mean']:.2f}, A-B+={gs['sb_ambp_atom']['mean']:.2f}) | "
            f"ResSB={gs['sb_total_res']['mean']:.2f}±{gs['sb_total_res']['sem']:.2f} "
            f"(A+B-={gs['sb_apbm_res']['mean']:.2f}, A-B+={gs['sb_ambp_res']['mean']:.2f}) | "
            f"IntraA_SEP={gs['sb_intraA_sep_res']['mean']:.2f}±{gs['sb_intraA_sep_res']['sem']:.2f}"
        )

    c_contrasts = []
    pairs_c = [
        ("WT_Cav13 vs 5R5Q_Cav13 (n=3 vs n=3) — A+B- Arg->Cav1.3", "WT_Cav13", "5R5Q_Cav13", "sb_apbm_res"),
        ("WT_Cav13 vs 5R5Q_Cav13 (n=3 vs n=3) — Total Atom SB", "WT_Cav13", "5R5Q_Cav13", "sb_total_atom"),
        ("WT_Cav13 vs TrueSEP_Cav13 (n=3 vs n=3) — A+B- Arg->Cav1.3", "WT_Cav13", "TrueSEP_Cav13", "sb_apbm_res"),
        ("WT_Cav13 vs TrueSEP_Cav13 (n=3 vs n=3) — A-B+ SEP->Cav1.3", "WT_Cav13", "TrueSEP_Cav13", "sb_ambp_res"),
        ("WT_Cav13 vs TrueSEP_Cav13 (n=3 vs n=3) — Total Atom SB", "WT_Cav13", "TrueSEP_Cav13", "sb_total_atom"),
        ("4E_Nav18 (n=1, 5blk) vs TrueSEP_Nav18 (n=3, 15blk) — Total Atom SB", "4E_Nav18", "TrueSEP_Nav18", "sb_total_atom"),
        ("4E_Nav18 (n=1, 5blk) vs TrueSEP_Nav18 (n=3, 15blk) — A+B- Res SB", "4E_Nav18", "TrueSEP_Nav18", "sb_apbm_res"),
    ]
    print("\n=== BLOCK C STATISTICAL CONTRASTS ===")
    for lbl, g1, g2, metric in pairs_c:
        s1, s2 = c_group_summary[g1][metric], c_group_summary[g2][metric]
        p_rep = welch_p(s1["reps"], s2["reps"]) if (len(s1["reps"]) >= 2 and len(s2["reps"]) >= 2) else float("nan")
        p_blk = welch_p(s1["blocks"], s2["blocks"])
        ratio = s1["mean"] / max(s2["mean"], 1e-6)
        c_contrasts.append({
            "contrast": lbl, "metric": metric, "g1": g1, "g2": g2,
            "m1": s1["mean"], "se1": s1["sem"], "m2": s2["mean"], "se2": s2["sem"],
            "fold_drop": ratio, "welch_p_rep": p_rep, "welch_p_blk": p_blk,
        })
        print(f"  {lbl:64s} | {s1['mean']:.3f} -> {s2['mean']:.3f} ({ratio:6.1f}x) | p_rep={p_rep:.4g} | p_blk={p_blk:.4g}")

    # Save complete local JSONs
    out_b = {
        "total_trajectories": len(all_69),
        "total_ns": round(sum(j["prod_ns_actual"] for j in all_69), 2),
        "total_solvated_atoms": sum(j["n_solvated_atoms"] for j in all_69),
        "conditions": cond_summaries,
        "n6_dist_contrasts": n6_dist_out,
        "n6_rmsf_contrasts": n6_rmsf_out,
        "all_69_jobs": all_69,
    }
    (SCRATCH / "sim_p11_pooled_n6_results.json").write_text(json.dumps(out_b, indent=2), encoding="utf-8")

    out_c = {
        "total_epitope_trajectories": len(c_results),
        "total_ns": round(sum(r["prod_ns"] for r in c_results), 2),
        "total_solvated_atoms": sum(r["n_solvated_atoms"] for r in c_results),
        "groups": c_group_summary,
        "contrasts": c_contrasts,
        "all_16_jobs": c_results,
    }
    (SCRATCH / "sim_p11_blockc_m8d3b_results.json").write_text(json.dumps(out_c, indent=2), encoding="utf-8")

    # Check Sim_P11_v2 status right now
    v2_done = list((P11V2 / "results").glob("*/result_summary.json")) if (P11V2 / "results").exists() else []
    print(f"\n=== [3/3] Sim_P11_v2 (k_dh-corrected Block A) check: {len(v2_done)} / 6 jobs completed ===")
    print(f"Total CPU elapsed: {time.time() - t0:.1f} s (0% GPU load)")


if __name__ == "__main__":
    main()
