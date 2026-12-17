# Master Deliverables Index — Explicit-Water All-Atom `TRPM8 + TMBIM5` (`48 / 48` `n = 3`, `479.5 ns`) & `Suite M8D` (`26 / 26`, `1,120 ns`) GPU Campaigns

**Campaign Status:** `74 / 74` Completed (`48 / 48` Explicit-Water `n = 3` Hardened `Suites M8A–M8C` [`Wave 1 rep1` + `Wave 2B Sim_P8 rep2–3`] + `26 / 26` Completed `Suite M8D` [`Sim_P7`], Zero Errors)  
**Cumulative Scale:** `4,628,296` Explicit Atoms across `48` `TRPM8 + TMBIM5` Trajectories (`479.5 ns`) + `1,120.0 ns` `Suite M8D` = **`1,599.5 ns` Total Unbiased GPU Production**

---

## Folder Map (`Z:\Matt\TRPM8_Osmo_Cold\`)

### 1. Executive Presentation (`01_Executive_PowerPoint_Deck\`)
* **`TRPM8_TMBIM5_ExplicitWater_480ns_n3_Executive_Deck.pptx`** — Upgraded **10-slide** widescreen (`16:9`) executive slide deck with all 4 embedded `350-DPI` `n = 3` figures, two-level (`n = 3` seed + `15`-block) Welch/ANOVA statistical audit, 48-job pooled inventory, wet-lab roadmap, and full speaker notes (superseding archival `TRPM8_TMBIM5_ExplicitWater_160ns_Executive_Deck.pptx`).

### 2. Analysis Reports & Guides (`02_Analysis_Reports_and_Guides\`)
* **`01_TRPM8_TMBIM5_480ns_n3_ExplicitWater_Complete_Analysis_Atlas.md`** — Complete pooled `n = 3` (`48 / 48` trajectories, `479.5 ns`) statistical, domain-RMSF, and transparent three-tier Popperian replicate-hardening report (alongside archival Wave-1 `01_TRPM8_TMBIM5_160ns_ExplicitWater_Complete_Analysis_Atlas.md`).

### 3. `350-DPI` Publication Figures (`03_Publication_Figures_350DPI\`)
* **`Fig1_TRPM8_M8C_TMBIM5_ProtonCannon_ExplicitWater_120ns_n3.{png,pdf}`** (and synced canonical `Fig1_..._40ns.{png,pdf}`) — Upgraded 4-panel `n = 3` `Suite M8C` `TMBIM5` dyad (`ANOVA F(3,8) = 103.7, p = 9.62e-7`, `Ca²⁺–O = 2.321 ± 0.0001 Å`, overlaid replicate dots `○/□/△`).
* **`Fig2_TRPM8_M8A_DualHistidine_ProtonGate_Menthol_and_KillSwitches_240ns_n3.{png,pdf}`** (and synced canonical `Fig2_..._80ns.{png,pdf}`) — Upgraded 4-panel `n = 3` `Suite M8A` (`His667–Gln992` confirmed acid clamp `p = 0.020`, transparent bimodal `His845–Asp796` audit, `H667Q` release, and `9PB5` Menthol `+20.8%` `S6` gate preservation).
* **`Fig3_TRPM8_PostLASIK_D665N_GoF_ThermalArrest_and_48Job_n3_Convergence.{png,pdf}`** (and synced canonical `Fig3_..._16Job_Convergence.{png,pdf}`) — Upgraded 4-panel `n = 3` `8BDC` `p.D665N` `3/3`-replicated direct latch expansion (`+0.101 Å, p = 0.0322`), `9ZF0 15→37 °C` `S4–S5` mobilization (`+18.3%, p = 0.00336`), warm clamping, and full `48 / 48` RMSD convergence audit.
* **`FigS_TRPM8_TMBIM5_n3_48Job_Replicate_Hardening_Audit.{png,pdf}`** — Dedicated two-panel replicate-hardening audit contrasting true `n = 3` independent-seed Welch *p*-values vs. pooled `15`-block *p*-values and per-replicate spread.

### 4. Statistical Tables & PBC-Unwrapped Metrics (`04_Statistical_Tables_and_Unwrapped_Metrics\`)
* `Table1_TRPM8_TMBIM5_All16_Master_Unwrapped_Summary_n3.csv` (and synced canonical `Table1_TRPM8_TMBIM5_All16_Master_Unwrapped_Summary.csv`) — Pooled `n = 3` 16-condition table (`Cα RMSD`, domain-resolved `pre-S1 / S4–S5 / S6 / TRP RMSF`, gate distances, and lock occupancies).
* `Table1b_TRPM8_TMBIM5_All48_PerReplicate_Ledger.csv` — Complete per-trajectory ledger across all `48` independent seeds (`rep1`, `rep2`, `rep3`).
* `Table2_TRPM8_TMBIM5_Hypothesis_and_Statistical_Contrasts_n3.csv` (and synced canonical `Table2_...csv`) — All 18 contrasts (`13` preregistered + `5` new `n = 3` contrasts) reporting both true `n = 3` independent-seed Welch *p*-values and pooled `15`-block *p*-values.
* `Table3_TRPM8_Domain_RMSF_n3_Contrasts.csv` & `TRPM8_Statistical_Contrasts_n3.json` — Complete domain-resolved RMSF tests and full JSON archive (including one-way ANOVAs).

### 5. Raw Trajectories, Checkpoints & Topologies (`Sim_TRPM8_ExplicitWater_GPU\`)
* `UNWRAPPED_TRPM8_MASTER_SUMMARY.csv` — Direct copy of the unwrapped master summary alongside `LIVE_TRPM8_SUMMARY.csv`.
* `results\<job_id>\` — All 16 completed per-job folders (`protein_init.pdb`, `protein_final_10ns.pdb`, `protein_traj_500frames.npz`, `final_checkpoint.chk`, `openmm_log.csv`, `result_summary.json`).

### 6. `1:1` Ångström-Accurate All-Human `3D` Signaling Complex Model (`05_3D_Signaling_Complex_PDB_Model\`)
* `TRPM8_ElectroMetabolic_Signaling_Complex_1to1_Scale.{cif,pdb}` — `27`-chain, `96,050`-heavy-atom all-human supramolecular complex (`TRPM8` `9ZF0` + `Nav1.8` `7WE4` + `Cav1.3` `7UHG` + `PMCA1–Neuroplastin` `6A69` + `NHE1–CHP1` `7DSX` across `PM` `z = 0 Å`; `VDAC1` `6G6U` across `OMM` `z = -340 Å` [`30.0 nm` attoliter cytosolic shell]; and `MCU–EMRE–MICU1–MICU2` `6WDN` + `10.0 ns` explicit-water MD `TMBIM5 + Ca²⁺` `M8C_02` across `IMM` `z = -485 Å`).
* `Fig_TRPM8_TMBIM5_Signaling_Complex_1to1_PDB_Scale_Blueprint.{png,pdf}` — `350-DPI` `1:1` orthographic `X–Z` & `X–Y` architectural blueprint.
* `00_SIGNALING_COMPLEX_PDB_GUIDE.md` & `Signaling_Complex_1to1_Geometry_Manifest.json` — Complete `27`-chain coordinate guide, membrane planes, and ChimeraX/PyMOL commands.

### 7. Submembrane LLPS Scaffold–Client Association, `CALVADOS-2` Amino-Acid Matrices, Full All-Atom Space-Filling `3`-Bilayer PDB Models & Preregistered `Suite M8D` Plan (`06_LLPS_Scaffold_Client_Association_and_SimPlan\`)
* `TRPM8_Cav13_Nav18_AKAP5_PM_Condensate_FullSpacefill.{cif,pdb}` & `TRPM8_Full_PM_to_IMM_ElectroMetabolic_Spacefill_1to1.{cif,pdb}` (`Spacefill_FullAtom_Bilayer_Manifest.json`) — Full all-heavy-atom sidechain (`+3,227` grafted IDR sidechain atoms across `974` residues) space-filling assemblies embedded in explicit carved asymmetric lipid bilayers (`98,635` heavy atoms in the 13-chain PM Triad + `Lo` Chol/PSM/GM1 raft & `-4e PI(4,5)P2` bilayer; `164,198` heavy atoms across the complete 34-chain `PM → 30 nm Cytosolic Shell → OMM VDAC1 → IMM Cardiolipin + MCU/MICU1/TMBIM5` 3-bilayer column), alongside backbone baseline `TRPM8_Cav13_Nav18_AKAP5_Condensate_Association_1to1.{cif,pdb}`.
* `Fig_TRPM8_Cav13_Nav18_Ribbon_AA_Interaction_and_pH_Switch.{png,pdf}` — PKA–PDE4D5-style `350-DPI` 5-panel Ribbon AA Interaction & C-Fiber pH-Titration Plate (Ångström ribbon interlock cutaway, `20 × 20` residue contact matrices `TRPM8 × Cav1.3` / `TRPM8 × Nav1.8` / repulsive `PKA/PKC pS/pT` switch, and continuous `pH 5.5–7.8` pair-energy & client $K_p^{(v=4)}$ titration curves).
* `Fig13_LLPS_Scaffold_Client_AminoAcid_Matrix_and_3D_Model.{png,pdf}` — Upgraded `350-DPI` 4-panel publication figure anchored on physiological C-fiber `pH 7.30 → 6.88` (**Manuscript Figure 13**, Subsection `4.4.3`, featuring PyMOL OSMesa ray-traced `98,635`-atom space-filling Panel d).
* `Fig_Spacefill_Masterpiece_TRPM8_Cav13_Nav18_AKAP5_3Bilayer.{png,pdf}` — Standalone TLR4-style `350-DPI` 4-panel dark-studio Space-Filling Masterpiece Plate (full PM triad cutaway, `−x` `Nav1.8 × TRPM8` hybrid surface+sphere zoom, `+x` `Cav1.3 × TRPM8` salt-bridge hybrid zoom, and full 34-chain `164,198`-atom 3-bilayer monolith).
* `pymol_renders\*.png` & `pymol_sessions\*.pse` — Four raw PyMOL OSMesa CPU ray-traced studio renders and four editable `.pse` PyMOL session files (`1_PM_Triad_Full_Spacefill.pse`, `2_Cav13_TRPM8_Coacervate_Hybrid_Zoom.pse`, `3_Nav18_TRPM8_Coacervate_Hybrid_Zoom.pse`, `4_Full_PM_to_IMM_Spacefill_Monolith.pse`).
* `trpm8_llps_3d_spacefill_viewer.html` — Interactive `3Dmol.js` WebGL space-filling studio viewer (live at https://yorekms.github.io/trpm8-osmo-cold/viewer/ and 100% offline via double-click).
* `Matrix_22x22_Canonical_HIP_pST_CALVADOS2_kJmol.csv`, `CALVADOS2_Pairwise_Interaction_Matrices.npz`, `Table_LLPS_1_Triad_Regime_Thermodynamics_and_Client_Kp.csv`, `Table_LLPS_2_Top_Residue_Pair_Hotspots_CALVADOS2_Matrix.csv`, & `Table_LLPS_3_Physiological_CFiber_pH_Sensitivity_Sweep.csv` — Complete `CALVADOS-2` Ashbaugh–Hatch + Yukawa residue-level interaction matrices, physiological C-fiber `pH 7.30 → 6.88` titration sweeps, and `5-aa` patch avidity hotspots (**Manuscript Table 12**).
* `00_SUITE_M8D_SIMULATION_PLAN_AND_MATRIX_ATLAS.md` & `suite_m8d_llps_manifest.json` — Preregistered `26`-job (`1,120 ns`, `v1.1.0`) `Suite M8D` GPU simulation campaign plan (`Sub-Suites M8D-1..3`, anchored at `pH 7.30` rest vs. `pH 6.88` burst peak + `M8D_06c` `pH 6.50` sensitivity extreme) and Popperian falsification thresholds `H1`–`H4`.
* **`Suite_M8D_Completed_Results\` (`26 / 26` COMPLETED, `1,120.0 ns`, Zero Errors; Source Raw Data in `Z:\Matt\Sim_P7_TRPM8_SuiteM8D_LLPS\`):**
  - `01_SUITE_M8D_COMPLETED_26JOB_EMPIRICAL_ATLAS_AND_SCORECARD.md` — Full CPU-only statistical post-processing atlas and transparent Popperian `H1–H4` falsification report.
  - `Fig14_Suite_M8D_Empirical_26Job_Coacervate_and_EpitopeMD.{png,pdf}` — `350-DPI` 4-panel **Manuscript Figure 14** (`M8D-2` 3D co-miscibility & `8,414×` PKA dissolution, `M8D-1` crowded `25 × 25 nm` rigid-ring rim wetting, `M8D-3` explicit-water `83.3×` `5R→5Q` & `6.92×` `4×E` salt-bridge collapse, and `H1–H4` scorecard).
  - `FigS_M8D_All14_2DPM_Profiles_and_All6_AllAtom_ContactMaps.{png,pdf}` — Supplemental `350-DPI` atlas (`M8D_14` two-droplet Ostwald coarsening proof, `14`-job rim-wetting anticorrelogram, and all `6` explicit-water residue-pair heavy-atom contact heatmaps).
  - `Table_M8D_1_2DPM_Quadruple_Coacervate_14Jobs.csv`, `Table_M8D_2_Binary_3D_Miscibility_6Jobs.csv`, `Table_M8D_3_ExplicitWater_Epitope_MD_6Jobs.csv`, `Table_M8D_4_Popperian_H1_H4_Falsification_Scorecard.csv`, `Table_M8D_5_All_Welch_Statistical_Contrasts.csv`, & `Suite_M8D_Complete_Statistical_Analysis.json` (**Manuscript Table 14**).
* `scripts\analyze_sim_p7_suite_m8d_complete.py`, `scripts\audit_m8d3_sequences_and_scorecard.py`, `scripts\render_suite_m8d_publication_figures.py`, `scripts\reanchor_llps_cfiber_ph_and_matrices.py`, `scripts\render_trpm8_ribbon_aa_interaction_and_ph_plate.py`, `scripts\compose_upgraded_fig13_and_spacefill_masterpiece.py`, `compute_aa_matrices.py`, `build_full_spacefill_trpm8_llps_pdb.py`, `render_trpm8_pymol_spacefill_plates.py`, & `build_trpm8_offline_3d_spacefill_viewer.py` — CPU-only reproducible analysis, coordinate, PyMOL ray-tracing, and viewer builder scripts.

### 8. AutoDock Vina Cryo-EM Validation of the TRPM8 VSLD Agonist Pocket (`07_Icilin_Menthol_Vina_Docking\`)
* `Table_Vina_TRPM8_Icilin_Menthol_Acoltremon.csv` — Complete `18`-run CPU AutoDock Vina docking table (`exhaustiveness = 16`, `pH 7.3` protonation) for **Icilin (`CID 161930`)**, **Acoltremon / WS-12 (`CID 11266244`)**, and **`(-)-Menthol` (`CID 16666`)** across 6 cryo-EM TRPM8 receptor states (`9VJR ± Ca²⁺ / HIP845⁺`, `9PB5`, `9ZF0`, `8BDC`), recovering cryo-EM `KX7` icilin at **`1.46 Å` heavy-atom RMSD (`-9.78 kcal/mol`)** and cryo-EM `XUQ` menthol at **`2.48 Å` (`-6.41 kcal/mol`, `5.80 Å` from `His845`)** (**Manuscript Table 13**).
* `vina_runs\` — Prepared receptor `.pdbqt` structures, protonated ligand `.sdf`/`.pdbqt` inputs, and all `18` docked pose `.sdf` files.
