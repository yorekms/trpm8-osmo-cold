# Suite `M8D`: Submembrane LLPS Scaffold–Client Association Atlas, `CALVADOS-2` Amino-Acid Interaction Matrices, 1:1 3D Space-Filling Models & Preregistered 26-Job Simulation Plan

> [!IMPORTANT]
> **Physiological C-Fiber pH Anchor & Hardware Policy (`0%` GPU Load on `RIG3`):**
> All analytical Flory–Huggins/RPA thermodynamics, continuous `pH 5.5–7.8` `CALVADOS-2` + Debye–Hückel/Yukawa pairwise amino-acid interaction matrices, PyMOL OSMesa ray-traced all-atom space-filling renders, and `1:1` 3D `.cif`/`.pdb` assemblies in this directory are anchored directly on **normal C-fiber resting `pH 7.30` → physiological `TMBIM5` burst-peak dip `pH 6.88`** (`pH 6.50` is explicitly isolated as an ischemic/pore-mouth nanodomain sensitivity control) and were computed **100% on CPU (`0%` GPU load on `RIG3`)**. The 26-job `Suite M8D` GPU simulation manifest ([suite_m8d_llps_manifest.json](file:///Z:/Matt/TRPM8_Osmo_Cold/06_LLPS_Scaffold_Client_Association_and_SimPlan/suite_m8d_llps_manifest.json)) is staged ready-to-run for the dedicated GPU workflow conversation.

---

## 1. Directory Inventory (`Z:\Matt\TRPM8_Osmo_Cold\06_LLPS_Scaffold_Client_Association_and_SimPlan\`)

| File | Description |
| :--- | :--- |
| **`TRPM8_Cav13_Nav18_AKAP5_PM_Condensate_FullSpacefill.{cif,pdb}`** | **13-chain, `98,635`-heavy-atom all-atom PM signaling condensate** with explicit asymmetric `Lo` Cholesterol/PSM/`GM1` outer leaflet + `-4e PI(4,5)P2` inner leaflet (`1,511` lipids, `31,448` atoms) and full-sidechain rotamer-grafted IDRs (`TRPM8 1–40`, `Nav1.8 408–650`, `Cav1.3 1590–2035`, `AKAP5 1–250`; zero clashes). |
| **`TRPM8_Full_PM_to_IMM_ElectroMetabolic_Spacefill_1to1.{cif,pdb}`** | **34-chain, `164,198`-heavy-atom vertical `1:1` Ångström 3-bilayer column** spanning PM (`z = 0 Å`) → `30.0 nm` attoliter cytosolic shell → OMM (`VDAC1` dimer, `z = -340 Å`) → IMM (`MICU1/2`–`MCU`–`EMRE` + `M8C_02 TMBIM5`, `z = -485 Å`) with explicit OMM/IMM Cardiolipin bilayers. |
| **`Fig_TRPM8_Cav13_Nav18_Ribbon_AA_Interaction_and_pH_Switch.{png,pdf}`** | **PKA–PDE4D5-style `350-DPI` 5-panel Ribbon AA Interaction & C-Fiber pH-Titration Plate:** Ångström ribbon interlock cutaway, `20 × 20` residue contact matrices (`TRPM8 × Cav1.3`, `TRPM8 × Nav1.8`, repulsive `PKA/PKC pS/pT` switch), and continuous `pH 5.5–7.8` pair-energy & $K_p^{(v=4)}$ titration curves. |
| **`Fig13_LLPS_Scaffold_Client_AminoAcid_Matrix_and_3D_Model.{png,pdf}`** | **`350-DPI` 4-panel manuscript Figure 13** anchored on physiological `pH 7.30 → 6.88` with PyMOL ray-traced `98,635`-atom space-filling Panel d (mirrored to `repo_v2_7\analysis\outputs\`). |
| **`Fig_Spacefill_Masterpiece_TRPM8_Cav13_Nav18_AKAP5_3Bilayer.{png,pdf}`** | **Standalone TLR4-style `350-DPI` 4-panel midnight-navy PyMOL Space-Filling Masterpiece Plate** (PM triad cutaway, `-x Nav1.8` & `+x Cav1.3` hybrid zooms, and 3-bilayer monolith). |
| **`Table_LLPS_1_Triad_Regime_Thermodynamics_and_Client_Kp.csv`** | Exact `idr-cell-atlas` Flory–Huggins + RPA + client-$K_p^{(v=4)}$ thermodynamics across all 5 physiological C-fiber regimes (`33 °C Rest pH 7.30` through `18 °C Burst pH 6.88` & `37 °C +PKA/PKC`) plus Regime `4b` (`pH 6.50` ischemic sensitivity). |
| **`Table_LLPS_2_Top_Residue_Pair_Hotspots_CALVADOS2_Matrix.csv`** | Ranked `5-aa × 5-aa` polymeric avidity hotspots across `pH 7.30` (rest), `pH 6.88` (burst peak), and `pH 6.50` (extreme) with exact $\Delta U(\text{pH }7.30 \to 6.88)$ shifts. |
| **`Table_LLPS_3_Physiological_CFiber_pH_Sensitivity_Sweep.csv`** | Continuous `pH 5.50–7.80` titration sweep of single-residue pairs (`Arg×Asp`, `Arg×Tyr`, `His×Asp`, `His×Arg`, `pSer×Asp`), `Cav1.2`/`Cav1.3` $c_{\text{sat}}$, and tetrameric `TRPM8` client $K_p^{(v=4)}$. |
| **`CALVADOS2_Pairwise_Interaction_Matrices.npz`** | Compressed NumPy archive containing position-resolved `U_rest73`, `U_burst688`, `U_ext65`, `U_off`, `dU_pH73_688`, `P_*` 5-aa patch matrices, and `ph_grid` titration curves. |
| **`suite_m8d_llps_manifest.json`** | Turnkey **26-job** GPU campaign manifest (`v1.1.0`, `Sub-Suites M8D-1, M8D-2, M8D-3`) anchored at `pH 7.30` (rest) vs. `pH 6.88` (burst peak) with dedicated `pH 6.50` sensitivity job `M8D_06c` and Popperian falsification thresholds. |

---

## 2. Exact Residue-Level Amino-Acid Sticker Hotspots & Physiological C-Fiber pH Energy Shifts

1. **pH-Invariant Constitutive Anchors ($\Delta U_{\text{pH }7.30 \to 6.88} = 0.000\text{ kJ/mol}$):**
   - `TRPM8` unresolved cryo-EM N-tail (`1–40`: `MSFRAARLSMRNRRNDTLDSTRTLYSSASRSTDLSYSESD`, `9ZF0` starts at `Leu41`) pairs its poly-Arg/aromatic hubs (`3-FRAAR-7`, `10-MRNRR-14`) with polyacidic acceptors via pH-invariant `Arg × Asp` (`-1.405 kJ/mol`) and `Arg × Tyr` cation–$\pi$ (`-0.711 kJ/mol`) contacts across the entire physiological C-fiber pH range (`6.88–7.30`):
     - **`Cav1.3` (`CACNA1D`):** `1673-EEEDD-1677` (`-4.501 kJ/mol`, flanking the `1684–1804` `11.6% His` Proton-Sensor), `1891-LEDDD-1895` (`-4.199 kJ/mol`), and `1851-CYEDD-1855` (`-3.903 kJ/mol`).
     - **`Cav1.2` (`CACNA1C`):** `1724-EEELD-1728` (`-4.102 kJ/mol`), `1740-EDDIF-1744` (`-3.849 kJ/mol`), and `1944-YQDDE-1948` / `1917-DETYE-1921` (`-3.834` / `-3.777 kJ/mol`, flanking `Ser1928`).
     - **`Nav1.8` (`SCN10A`):** `622-EELEE-626` (`-4.054 kJ/mol`) and `599-EYLDE-603` (`-3.890 kJ/mol`).
   - Consequently, even at **normal resting C-fiber `pH 7.30`** without any acidification, evaporative hyperosmolarity rescues `Cav1.2` from cold dissolution (`c_sat: 831.85 -> 1.70 µM`, `489×`) and recruits tetrameric `TRPM8` to **$K_p^{(v=4)} = 6.89\times$ (`Cav1.3`), `5.18×` (`Cav1.2`), and `4.50×` (`Nav1.8`)** — already `93%` of the extreme `pH 6.50` ceiling!
2. **Bipolar Histidine pH Rheostat During Physiological `TMBIM5` Burst Dip (`pH 7.30 → 6.88`, `q_His: +0.137 → +0.294`):**
   - **`His × Asp` strengthens `+46%` (`-0.368 → -0.537 kJ/mol`, $\Delta U = -0.169$):** Tightens the `Cav1.3 1673-EEEDD × Nav1.8 458-RRHRI` scaffold–scaffold lock (`-4.675 → -4.850 kJ/mol`, $\Delta U = -0.175$) and the reciprocal `TRPM8 36-YSESD × Nav1.8 458-RRHRI` tether (`-3.471 → -3.541 kJ/mol`, $\Delta U = -0.070$), pushing physiological burst-peak enrichment to **$K_p^{(v=4)} = 7.09\times$ (`Cav1.3`), `5.29×` (`Cav1.2`), and `4.59×` (`Nav1.8`)** (and at warm `33 °C` isotonic rest→burst `pH 7.30 → 6.88`: `Cav1.2 c_sat: 0.32 → 0.07 µM`, `TRPM8` in `Cav1.3` `4.42 → 5.58×`).
   - **`His × Arg` weakens (`-0.365 → -0.223 kJ/mol`, $\Delta U = +0.142$):** Slightly loosens `TRPM8 10-MRNRR-14 × Nav1.8 564-HGEDE-568` (`-3.625 → -3.534 kJ/mol`, `+0.091`) as `His564` gains positive charge.
3. **Dianionic `PKA/PKC` `9× pSer/pThr` Ejection Belt ($\text{p}K_{a2} = 6.10$, `TRPM8 9–32`):**
   - `pSer × Asp` electrostatic repulsion **peaks at normal resting `pH 7.30`** (`+2.187 kJ/mol`, `94%` dianionic `-2e`; vs. `+2.099` at `pH 6.88` and `+1.930` at `pH 6.50`), so `PKA/PKC` adaptation reset at `37 °C, pH 7.30` operates at maximal electrostatic efficiency (`-72 e` per tetramer), ejecting `TRPM8` by **`3.4–4.2×`** (`Kp: 4.59–7.09× -> 1.55–1.73×`).

---

## 3. Preregistered 26-Job GPU Simulation Plan (`Suite M8D v1.1.0`)

- **`Sub-Suite M8D-1` (`M8D_01`–`M8D_12` + `M8D_06b/06c`, `14 × 50 ns` 2D-PM Tethered `CALVADOS-2`):** Tests `8` `4×TRPM8(1–41)` star-tetramer hubs + `12` `Cav1.3(1637–2035)` + `16` doubly-tethered `Nav1.8(410–643)` + `12` `AKAP5(1–250)` chains across: (i) `18 °C` isotonic `pH 7.30` (`M8D_01–03`); (ii) `18 °C` hyperosmotic normal-rest **`pH 7.30`** (`M8D_04`) & physiological burst-peak **`pH 6.88`** (`M8D_05, 06, 06b`) plus ischemic sensitivity extreme **`pH 6.50`** (`M8D_06c`); (iii) `37 °C, pH 7.30` `PKA/PKC` hyper-phosphorylated reset (`M8D_07–09`); and (iv) surgical `TRPM8` `5R→5Q + 3Aro→3A` sticker-kill mutant at `pH 6.88` (`M8D_10–12`).
- **`Sub-Suite M8D-2` (`M8D_13`–`M8D_18`, `6 × 50 ns` Bidirectional Binary Slabs):** Measures exact `slab` vs. `dispersed` hysteresis ($|\Delta K_p|$) for `Cav1.3 + Nav1.8` and `Cav1.2 + Nav1.8` at physiological burst-peak `pH 6.88` vs. resting `pH 7.30` (`M8D_15`) and `PKA` reset (`M8D_18`).
- **`Sub-Suite M8D-3` (`M8D_19`–`M8D_24`, `6 × 20 ns` Explicit-Water `Amber14 ff14SB + TIP3P-FB + 150 mM KCl` Peptide Encounter MD):** Atomistic validation of `TRPM8(1–22) × Cav1.3(1668–1695)`, `TRPM8(1–22) × Nav1.8(595–630)`, and `TRPM8(22–41) × Nav1.8(452–475)` contact lifetimes at `18 °C, pH 6.88` vs. `37 °C, pH 7.30` `4×pST` and `5R→5Q` kill controls.
