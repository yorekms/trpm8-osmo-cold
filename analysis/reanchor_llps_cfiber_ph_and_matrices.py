# /// script
# dependencies = ["numpy", "scipy"]
# ///
"""Re-anchor CALVADOS-2 Ashbaugh-Hatch + Debye-Huckel/Yukawa pairwise amino-acid
interaction matrices and Flory-Huggins/RPA thermodynamics onto physiological
C-fiber pH 7.30 (normal resting cytosol) -> pH 6.88 (Table 1 physiological
TMBIM5 burst-peak acidification), relegating pH 6.50 strictly to ischemic /
nanodomain pore-mouth extreme sensitivity.

Also computes exact residue-pair pH-shift matrices DeltaU_pH = U(6.88) - U(7.30)
and continuous pH titration curves across pH 5.50..7.80 (including pSer/pThr
pKa2 = 6.1 dianionic switch and His pKa = 6.50 protonation switch).
Strictly CPU-only (0% GPU load on RIG3).
"""
from __future__ import annotations

import csv
import json
import math
import re
import sys
from pathlib import Path
import numpy as np

ATLAS_ROOT = Path(r"C:\Users\patel\.gemini\antigravity\scratch\idr-cell-atlas")
sys.path.insert(0, str(ATLAS_ROOT / "src"))
from idr_atlas.biophysics import simulate_idr_in_environment
from idr_atlas.compartments import COMPARTMENTS
from idr_atlas.substrates import SUBSTRATE_REGIMES
from idr_atlas.multicomponent import compute_client_partition

CS_ROOT = Path(r"C:\Users\patel\.gemini\antigravity\scratch\contact-site-idr-llps")
CHAN_DIR = CS_ROOT / "data" / "channelome_idr"
RES_CSV = CS_ROOT / "data" / "gdrive_llps_kit" / "gpu_kit" / "unzipped" / "Linux_to_Windows_GPU_Kit_v1" / "vendor" / "CALVADOS" / "examples" / "slab_mixed" / "input" / "residues_C2RNA.csv"
OUT_DIR = Path(r"Z:\Matt\TRPM8_Osmo_Cold\06_LLPS_Scaffold_Client_Association_and_SimPlan")
OUT_DIR.mkdir(parents=True, exist_ok=True)

C2_PARAMS: dict[str, dict[str, float]] = {}
with RES_CSV.open(encoding="utf-8") as f:
    for r in csv.DictReader(f):
        aa = r["one"].strip()
        if len(aa) == 1 and aa.isupper():
            C2_PARAMS[aa] = {
                "three": r["three"].strip(),
                "mw": float(r["MW"]),
                "lambda": float(r["lambdas"]),
                "sigma": float(r["sigmas"]),
                "q_base": float(r["q"]),
            }
C2_PARAMS["h"] = {"three": "HIP", "mw": 138.1, "lambda": C2_PARAMS["H"]["lambda"], "sigma": C2_PARAMS["H"]["sigma"], "q_base": +1.0}
C2_PARAMS["p"] = {"three": "pST", "mw": 167.0, "lambda": 0.04, "sigma": 0.62, "q_base": -2.0}


def residue_charge(aa: str, ph: float, is_phospho: bool = False) -> float:
    if is_phospho or aa == "p":
        # Exact Henderson-Hasselbalch for phosphoserine/phosphothreonine (pKa2 = 6.10: -1e -> -2e)
        return -1.0 - 1.0 / (1.0 + 10.0 ** (6.10 - ph))
    if aa == "H":
        return 1.0 / (1.0 + 10.0 ** (ph - 6.50))
    if aa in ("R", "K"):
        return +1.0
    if aa in ("D", "E"):
        return -1.0
    return 0.0


def water_eps_r(T: float) -> float:
    return 5321.0 / T + 233.76 - 0.9297 * T + 0.1417e-2 * T**2 - 0.8292e-6 * T**3


def pair_contact_and_b2(lam1: float, sig1: float, q1: float, lam2: float, sig2: float, q2: float,
                        temp_K: float, ionic_M: float, r_grid: np.ndarray) -> tuple[float, float]:
    eps = 0.8368  # kJ/mol
    rc_ah = 2.0
    rc_yu = 4.0
    rt = 8.314462618e-3 * temp_K
    eps_r = water_eps_r(temp_K)
    lB = (1.602176634e-19**2) / (4.0 * math.pi * 8.8541878128e-12 * eps_r * 1.380649e-23 * temp_K) * 1e9  # nm
    kappa = math.sqrt(8.0 * math.pi * lB * ionic_M * 6.02214076e23 * 1e-24)  # nm^-1

    sig = 0.5 * (sig1 + sig2)
    lam = 0.5 * (lam1 + lam2)
    r_min = (2.0 ** (1.0 / 6.0)) * sig

    sr = sig / r_grid
    lj = 4.0 * eps * (sr**12 - sr**6)
    sr_c = sig / rc_ah
    lj_c = 4.0 * eps * (sr_c**12 - sr_c**6)
    u_ah = np.where(r_grid <= r_min, lj + eps * (1.0 - lam) - lam * lj_c, lam * (lj - lj_c))
    u_ah = np.where(r_grid >= rc_ah, 0.0, u_ah)
    u_yu = rt * lB * q1 * q2 * (np.exp(-kappa * r_grid) / r_grid - np.exp(-kappa * rc_yu) / rc_yu)
    u_yu = np.where(r_grid >= rc_yu, 0.0, u_yu)
    u_tot = u_ah + u_yu

    # Contact well depth at r ~ 2^(1/6)*sig (search r in [0.95*r_min, 1.35*r_min])
    mask_c = (r_grid >= 0.95 * r_min) & (r_grid <= 1.35 * r_min)
    u_contact = float(np.min(u_tot[mask_c])) if q1 * q2 <= 0 else float(u_tot[np.argmin(np.abs(r_grid - r_min))])
    # Mayer attractive second-virial integral (nm^3)
    mayer = np.maximum(0.0, np.exp(-np.clip(u_tot / rt, -20.0, 20.0)) - 1.0)
    v_att = float(np.trapezoid(4.0 * math.pi * (r_grid**2) * mayer, r_grid))
    return u_contact, v_att


def build_sequence_matrix(seq_a: str, start_a: int, phos_a: set[int],
                          seq_b: str, start_b: int, phos_b: set[int],
                          temp_K: float, ph: float, ionic_M: float) -> tuple[np.ndarray, np.ndarray]:
    r_grid = np.linspace(0.32, 3.8, 220)
    cache: dict[tuple[str, bool, str, bool], tuple[float, float]] = {}
    na, nb = len(seq_a), len(seq_b)
    U = np.zeros((na, nb), dtype=np.float64)
    V = np.zeros((na, nb), dtype=np.float64)
    for i, a in enumerate(seq_a):
        pa_flag = (start_a + i) in phos_a
        ka = "p" if pa_flag else a
        qa = residue_charge(a, ph, pa_flag)
        for j, b in enumerate(seq_b):
            pb_flag = (start_b + j) in phos_b
            kb = "p" if pb_flag else b
            key = (ka, pa_flag, kb, pb_flag)
            if key not in cache:
                qb = residue_charge(b, ph, pb_flag)
                cache[key] = pair_contact_and_b2(
                    C2_PARAMS[ka]["lambda"], C2_PARAMS[ka]["sigma"], qa,
                    C2_PARAMS[kb]["lambda"], C2_PARAMS[kb]["sigma"], qb,
                    temp_K, ionic_M, r_grid
                )
            U[i, j], V[i, j] = cache[key]
    return U, V


def patch_5aa_matrix(U: np.ndarray, w: int = 5) -> np.ndarray:
    k = np.ones(w, dtype=np.float64)
    tmp = np.apply_along_axis(lambda x: np.convolve(x, k, mode="valid"), 0, U)
    blk = np.apply_along_axis(lambda x: np.convolve(x, k, mode="valid"), 1, tmp)
    return blk / float(w)


def main() -> None:
    chan_62 = {r["Gene"]: r for r in json.loads((CHAN_DIR / "channelome_62_full.json").read_text(encoding="utf-8"))}
    trpm8_seq = json.loads((CHAN_DIR / "Q7Z2W7_uniprot.json").read_text(encoding="utf-8"))["sequence"]["value"]

    m8_ntail = trpm8_seq[:41]
    cav13_seq = chan_62["CACNA1D"]["IDR_Seq"]  # 1637-2035 (399 aa)
    cav12_seq = chan_62["CACNA1C"]["IDR_Seq"]  # 1705-2033 (329 aa)
    nav18_seq = chan_62["SCN10A"]["IDR_Seq"]   # 410-643 (234 aa)

    m8_phos = {9, 17, 20, 21, 26, 27, 29, 31, 32}
    cav12_phos = set(int(p) for p in chan_62["CACNA1C"]["UniProt_pPositions"])
    nav18_phos = set(int(p) for p in chan_62["SCN10A"]["UniProt_pPositions"])
    cav13_phos = set()
    for m in re.finditer(r"R.[ST]|[ST]P", cav13_seq):
        idx = m.start() + (2 if cav13_seq[m.start()] == "R" else 0)
        cav13_phos.add(1637 + idx)

    # 1. Build matrices at ALL FOUR states:
    #    - rest73: 18 C, pH 7.30 (Normal Resting C-Fiber)
    #    - burst688: 18 C, pH 6.88 (Physiological TMBIM5 Burst-Peak Dip!)
    #    - ext65: 18 C, pH 6.50 (Ischemic / Pore-Mouth Extreme)
    #    - phos37: 37 C, pH 7.30 + PKA/PKC 9x pS/pT Phospho Reset
    targets = [
        ("Cav1.3_1637_2035", cav13_seq, 1637, cav13_phos),
        ("Cav1.2_1705_2033", cav12_seq, 1705, cav12_phos),
        ("Nav1.8_410_643",   nav18_seq, 410,  nav18_phos),
    ]
    npz_payload = {}
    hotspot_rows = []

    for tname, tseq, tstart, tphos in targets:
        U_73,  V_73  = build_sequence_matrix(m8_ntail, 1, set(), tseq, tstart, set(), temp_K=291.15, ph=7.30, ionic_M=0.15)
        U_688, V_688 = build_sequence_matrix(m8_ntail, 1, set(), tseq, tstart, set(), temp_K=291.15, ph=6.88, ionic_M=0.15)
        U_65,  V_65  = build_sequence_matrix(m8_ntail, 1, set(), tseq, tstart, set(), temp_K=291.15, ph=6.50, ionic_M=0.15)
        U_off, V_off = build_sequence_matrix(m8_ntail, 1, m8_phos, tseq, tstart, tphos, temp_K=310.15, ph=7.30, ionic_M=0.15)

        P_73  = patch_5aa_matrix(U_73, 5)
        P_688 = patch_5aa_matrix(U_688, 5)
        P_65  = patch_5aa_matrix(U_65, 5)
        P_off = patch_5aa_matrix(U_off, 5)

        npz_payload[f"{tname}_U_rest73"]   = U_73
        npz_payload[f"{tname}_U_burst688"] = U_688
        npz_payload[f"{tname}_U_on"]       = U_688  # Primary physiological state = pH 6.88!
        npz_payload[f"{tname}_U_ext65"]    = U_65
        npz_payload[f"{tname}_U_off"]      = U_off
        npz_payload[f"{tname}_dU_pH73_688"] = U_688 - U_73
        npz_payload[f"{tname}_P_rest73"]   = P_73
        npz_payload[f"{tname}_P_burst688"] = P_688
        npz_payload[f"{tname}_P_on"]       = P_688
        npz_payload[f"{tname}_P_ext65"]    = P_65
        npz_payload[f"{tname}_P_off"]      = P_off

        # Rank top 5 non-overlapping 5-aa patches at physiological burst-peak pH 6.88
        flat_idx = np.argsort(P_688.ravel())
        picked = []
        for fi in flat_idx:
            ia, jb = divmod(int(fi), P_688.shape[1])
            if any(abs(ia - pa) < 5 and abs(jb - pb) < 8 for pa, pb in picked):
                continue
            picked.append((ia, jb))
            sub_u = U_688[ia:ia+5, jb:jb+5]
            bi, bj = divmod(int(np.argmin(sub_u)), 5)
            hotspot_rows.append({
                "Pair_System": f"TRPM8(1-41) x {tname}",
                "Rank": len(picked),
                "TRPM8_5aa_Motif": f"{1+ia}-{m8_ntail[ia:ia+5]}-{5+ia}",
                "Target_5aa_Motif": f"{tstart+jb}-{tseq[jb:jb+5]}-{tstart+jb+4}",
                "Peak_Residue_Contact": f"TRPM8 {m8_ntail[ia+bi]}{1+ia+bi} <-> {tname.split('_')[0]} {tseq[jb+bj]}{tstart+jb+bj}",
                "Patch_5aa_U_Rest73_kJmol": round(float(P_73[ia, jb]), 3),
                "Patch_5aa_U_Burst688_kJmol": round(float(P_688[ia, jb]), 3),
                "Patch_5aa_U_Ext65_kJmol": round(float(P_65[ia, jb]), 3),
                "pH_Shift_73_to_688_kJmol": round(float(P_688[ia, jb] - P_73[ia, jb]), 3),
                "Patch_5aa_U_Phospho37C_kJmol": round(float(P_off[ia, jb]), 3),
                "Mean_Mayer_Vatt_nm3": round(float(np.mean(V_688[ia:ia+5, jb:jb+5])), 3),
            })
            if len(picked) >= 5:
                break

    # Scaffold-scaffold Cav1.3 x Nav1.8
    U_cn_73, _  = build_sequence_matrix(cav13_seq, 1637, set(), nav18_seq, 410, set(), temp_K=291.15, ph=7.30, ionic_M=0.15)
    U_cn_688, V_cn_688 = build_sequence_matrix(cav13_seq, 1637, set(), nav18_seq, 410, set(), temp_K=291.15, ph=6.88, ionic_M=0.15)
    U_cn_65, _  = build_sequence_matrix(cav13_seq, 1637, set(), nav18_seq, 410, set(), temp_K=291.15, ph=6.50, ionic_M=0.15)
    U_cn_off, _ = build_sequence_matrix(cav13_seq, 1637, cav13_phos, nav18_seq, 410, nav18_phos, temp_K=310.15, ph=7.30, ionic_M=0.15)
    P_cn_73, P_cn_688, P_cn_65, P_cn_off = (patch_5aa_matrix(x, 5) for x in (U_cn_73, U_cn_688, U_cn_65, U_cn_off))

    npz_payload["Cav13_x_Nav18_U_rest73"] = U_cn_73
    npz_payload["Cav13_x_Nav18_U_burst688"] = U_cn_688
    npz_payload["Cav13_x_Nav18_P_burst688"] = P_cn_688

    picked_cn = []
    for fi in np.argsort(P_cn_688.ravel()):
        ia, jb = divmod(int(fi), P_cn_688.shape[1])
        if any(abs(ia - pa) < 12 and abs(jb - pb) < 12 for pa, pb in picked_cn):
            continue
        picked_cn.append((ia, jb))
        sub_u = U_cn_688[ia:ia+5, jb:jb+5]
        bi, bj = divmod(int(np.argmin(sub_u)), 5)
        hotspot_rows.append({
            "Pair_System": "Cav1.3(1637-2035) x Nav1.8(410-643) [Scaffold-Scaffold]",
            "Rank": len(picked_cn),
            "TRPM8_5aa_Motif": f"Cav1.3:{1637+ia}-{cav13_seq[ia:ia+5]}-{1641+ia}",
            "Target_5aa_Motif": f"Nav1.8:{410+jb}-{nav18_seq[jb:jb+5]}-{414+jb}",
            "Peak_Residue_Contact": f"Cav1.3 {cav13_seq[ia+bi]}{1637+ia+bi} <-> Nav1.8 {nav18_seq[jb+bj]}{410+jb+bj}",
            "Patch_5aa_U_Rest73_kJmol": round(float(P_cn_73[ia, jb]), 3),
            "Patch_5aa_U_Burst688_kJmol": round(float(P_cn_688[ia, jb]), 3),
            "Patch_5aa_U_Ext65_kJmol": round(float(P_cn_65[ia, jb]), 3),
            "pH_Shift_73_to_688_kJmol": round(float(P_cn_688[ia, jb] - P_cn_73[ia, jb]), 3),
            "Patch_5aa_U_Phospho37C_kJmol": round(float(P_cn_off[ia, jb]), 3),
            "Mean_Mayer_Vatt_nm3": round(float(np.mean(V_cn_688[ia:ia+5, jb:jb+5])), 3),
        })
        if len(picked_cn) >= 5:
            break

    # 2. Export updated Table_LLPS_1 re-anchored cleanly onto pH 7.30 (rest) -> pH 6.88 (burst peak) + pH 6.50 extreme
    pm = COMPARTMENTS["plasma_membrane"]
    conds = [
        ("1. Warm Homeostasis Rest (33 C, 300 mOsm, pH 7.30)", SUBSTRATE_REGIMES["homeostasis"], {"temperature_K": 306.15, "ph": 7.30}),
        ("2. Isotonic Cooling Alone (18 C, 300 mOsm, pH 7.30)", SUBSTRATE_REGIMES["homeostasis"], {"temperature_K": 291.15, "ph": 7.30}),
        ("3. Evaporative Osmo-Cold at Normal Rest pH (18 C, Hyperosm, pH 7.30)", SUBSTRATE_REGIMES["hyperosmotic"], {"temperature_K": 291.15, "ph": 7.30}),
        ("4. Osmo-Cold + TMBIM5 Burst-Peak Dip (18 C, Hyperosm, pH 6.88, 0.51 uM Ca2+)", SUBSTRATE_REGIMES["hyperosmotic"], {"temperature_K": 291.15, "ph": 6.88, "ca_mM": 0.000513}),
        ("5. PKA/PKC Hyper-Phosphorylated Adaptation Reset (37 C, pH 7.30)", SUBSTRATE_REGIMES["hyperphosphorylation"], {"temperature_K": 310.15, "ph": 7.30}),
        ("4b. Sensitivity: Pore-Mouth / Ischemic Extreme (18 C, Hyperosm, pH 6.50, 50 uM Ca2+)", SUBSTRATE_REGIMES["hyperosmotic"], {"temperature_K": 291.15, "ph": 6.50, "ca_mM": 0.05}),
    ]
    v4 = 4.0 ** 0.85
    regime_rows = []
    for cl, reg, ov in conds:
        st_c13 = simulate_idr_in_environment(cav13_seq, pm, reg, overrides=ov)
        st_c12 = simulate_idr_in_environment(cav12_seq, pm, reg, overrides=ov)
        st_n18 = simulate_idr_in_environment(nav18_seq, pm, reg, overrides=ov)
        cp_c12_n18 = compute_client_partition(cav12_seq, nav18_seq, pm, reg, overrides=ov)
        cp_c13_m8  = compute_client_partition(cav13_seq, m8_ntail, pm, reg, overrides=ov)
        cp_c12_m8  = compute_client_partition(cav12_seq, m8_ntail, pm, reg, overrides=ov)
        cp_n18_m8  = compute_client_partition(nav18_seq, m8_ntail, pm, reg, overrides=ov)
        regime_rows.append({
            "Regime": cl,
            "Cav13_chi_margin": round(st_c13.chi_margin, 4),
            "Cav13_csat_uM": round(st_c13.c_sat_uM, 2),
            "Cav12_chi_margin": round(st_c12.chi_margin, 4),
            "Cav12_csat_uM": round(st_c12.c_sat_uM, 2),
            "Nav18_chi_margin": round(st_n18.chi_margin, 4),
            "Nav18_csat_uM": round(st_n18.c_sat_uM, 2),
            "Immiscibility_Cav12_Nav18": round(0.5 * (st_c12.chi_eff + st_n18.chi_eff) - cp_c12_n18.chi_ij, 4),
            "Nav18_in_Cav12_Kp": round(cp_c12_n18.partition_Kp, 2),
            "TRPM8_v1_in_Cav13_Kp": round(cp_c13_m8.partition_Kp, 2),
            "TRPM8_v4_Tetramer_in_Cav13_Kp": round(math.exp(-v4 * cp_c13_m8.delta_g_transfer_kT), 2),
            "TRPM8_v4_Tetramer_in_Cav12_Kp": round(math.exp(-v4 * cp_c12_m8.delta_g_transfer_kT), 2),
            "TRPM8_v4_Tetramer_in_Nav18_Kp": round(math.exp(-v4 * cp_n18_m8.delta_g_transfer_kT), 2),
        })

    # 3. Continuous pH energy titration grid (pH 5.5 -> 7.8) for Ribbon AA Interaction & pH-Switch Plot!
    ph_grid = np.linspace(5.50, 7.80, 47)
    r_grid = np.linspace(0.32, 3.8, 220)
    pair_specs = [
        ("Arg_Asp", "R", False, "D", False),
        ("Arg_Tyr", "R", False, "Y", False),
        ("His_Asp", "H", False, "D", False),
        ("His_Arg", "H", False, "R", False),
        ("pSer_Asp", "S", True, "D", False),
        ("pSer_Arg", "S", True, "R", False),
    ]
    titration = {"ph_grid": ph_grid}
    for pname, a1, p1, a2, p2 in pair_specs:
        k1 = "p" if p1 else a1
        k2 = "p" if p2 else a2
        vals = []
        for ph in ph_grid:
            q1 = residue_charge(a1, float(ph), p1)
            q2 = residue_charge(a2, float(ph), p2)
            u_c, _ = pair_contact_and_b2(
                C2_PARAMS[k1]["lambda"], C2_PARAMS[k1]["sigma"], q1,
                C2_PARAMS[k2]["lambda"], C2_PARAMS[k2]["sigma"], q2,
                291.15, 0.15, r_grid
            )
            vals.append(u_c)
        titration[f"pair_{pname}"] = np.array(vals)

    # Also continuous Kp(v=4) vs pH for Osmo-Cold 18 C & Warm Rest/Burst 33 C
    for tag, reg_obj, tk in [("osmo18", SUBSTRATE_REGIMES["hyperosmotic"], 291.15), ("warm33", SUBSTRATE_REGIMES["homeostasis"], 306.15)]:
        k13, k12, k18 = [], [], []
        for ph in ph_grid:
            ov = {"temperature_K": tk, "ph": float(ph), "ca_mM": 0.000513 if ph <= 6.95 else 0.0001}
            k13.append(math.exp(-v4 * compute_client_partition(cav13_seq, m8_ntail, pm, reg_obj, overrides=ov).delta_g_transfer_kT))
            k12.append(math.exp(-v4 * compute_client_partition(cav12_seq, m8_ntail, pm, reg_obj, overrides=ov).delta_g_transfer_kT))
            k18.append(math.exp(-v4 * compute_client_partition(nav18_seq, m8_ntail, pm, reg_obj, overrides=ov).delta_g_transfer_kT))
        titration[f"kp4_{tag}_cav13"] = np.array(k13)
        titration[f"kp4_{tag}_cav12"] = np.array(k12)
        titration[f"kp4_{tag}_nav18"] = np.array(k18)

    npz_payload.update(titration)
    np.savez_compressed(OUT_DIR / "CALVADOS2_Pairwise_Interaction_Matrices.npz", **npz_payload)

    for fn, data in [
        ("Table_LLPS_1_Triad_Regime_Thermodynamics_and_Client_Kp.csv", regime_rows),
        ("Table_LLPS_2_Top_Residue_Pair_Hotspots_CALVADOS2_Matrix.csv", hotspot_rows),
    ]:
        for dst_dir in [OUT_DIR, Path(r"Z:\Matt\TRPM8_Osmo_Cold\repo_v2_7\analysis\outputs"), Path(r"Z:\Matt\TRPM8_Osmo_Cold\analysis\outputs")]:
            dst_dir.mkdir(parents=True, exist_ok=True)
            with (dst_dir / fn).open("w", newline="", encoding="utf-8") as f:
                w = csv.DictWriter(f, fieldnames=list(data[0].keys()))
                w.writeheader()
                w.writerows(data)

    print("=== RE-ANCHORED REGIMES (pH 7.30 REST -> pH 6.88 BURST PEAK) ===")
    for r in regime_rows:
        print(f"  {r['Regime']}: Cav12_csat={r['Cav12_csat_uM']} uM | Kp4: Cav13={r['TRPM8_v4_Tetramer_in_Cav13_Kp']}x, Cav12={r['TRPM8_v4_Tetramer_in_Cav12_Kp']}x, Nav18={r['TRPM8_v4_Tetramer_in_Nav18_Kp']}x")

    print("\n=== TOP HOTSPOTS: pH 7.30 REST vs pH 6.88 BURST PEAK vs pH 6.50 EXTREME ===")
    for r in hotspot_rows[:8] + hotspot_rows[10:17]:
        print(f"  [{r['Pair_System'][:26]}] {r['TRPM8_5aa_Motif']} x {r['Target_5aa_Motif']} | pH7.30={r['Patch_5aa_U_Rest73_kJmol']:+.3f} | pH6.88={r['Patch_5aa_U_Burst688_kJmol']:+.3f} (dU={r['pH_Shift_73_to_688_kJmol']:+.3f}) | pH6.50={r['Patch_5aa_U_Ext65_kJmol']:+.3f}")

    # Report single-pair pH shifts
    i73 = int(np.argmin(np.abs(ph_grid - 7.30)))
    i688 = int(np.argmin(np.abs(ph_grid - 6.88)))
    i65 = int(np.argmin(np.abs(ph_grid - 6.50)))
    print("\n=== SINGLE RESIDUE-PAIR CALVADOS-2 CONTACT ENERGY vs pH (kJ/mol) ===")
    for pname, *_ in pair_specs:
        arr = titration[f"pair_{pname}"]
        print(f"  {pname:10s}: pH 7.30={arr[i73]:+.3f} | pH 6.88={arr[i688]:+.3f} (dU={arr[i688]-arr[i73]:+.3f}) | pH 6.50={arr[i65]:+.3f} (dU={arr[i65]-arr[i73]:+.3f})")


if __name__ == "__main__":
    main()
