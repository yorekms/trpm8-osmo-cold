# Electro-Metabolic Oscillator Model of Peripheral TRPM8 Osmosensation & Cold Coding (v2.12)

Open-source computational biophysics, **opponent-polarity TRPV4–TRPM8 push–pull osmosensation**, peripheral C-fiber microenvironment modeling, OpenMM/PROPKA cryo-EM electrostatics, **689.5 ns of `n = 6` targeted / `n = 3` baseline explicit-water all-atom GPU MD (`Suites M8A–M8C`, `69/69` trajectories, `7.09M` atoms)**, **`1.46 Å` AutoDock Vina VSLD validation**, **970.0 ns of physically exact `Suite M8D` (`29/29` audited GPU jobs: exact-$\lambda_D$ 3D `M8D-2b` + dilute `50×50 nm` 2D-PM `M8D-1b` + official `AmberTools 24.8 phosaa14SB` `-2e SEP/TPO` `M8D-3b`)** confirming **4/4 LLPS hypotheses (`H1`–`H4`)**, human-genetics modeling, and barometric/condensation psychrometric mobile-application suite accompanying:

> **Yorek MS (2026).** *An Electro-Metabolic Relaxation Oscillator Model of Peripheral TRPM8 Osmosensation and Cold Coding: Human Genetic, Mitochondrial, and Neurovascular Predictions* (Open Chapter-Scale Preprint **v2.12** • 15 Inline Figures + 2 Companion Audit/3D Plates • Tables 1–15 + Table 5B • 98 Physically Exact GPU MD Jobs [1,659.5 ns] • Appendix A • **297 Peer-Reviewed Citations**).

- **Live Interactive Portal, 20-Preset ODE Cockpit, Inline Figures Reader & Live $T_{\text{eff,M8}}$ Calculator:** https://yorekms.github.io/trpm8-osmo-cold/
- **Typeset Edition v2.12 PDF (84 pp, Inline Figures 1–15, Native XeLaTeX Equations & Landscape Tables 1–15 + 5B):** https://yorekms.github.io/trpm8-osmo-cold/assets/TRPM8_Electro_Metabolic_Oscillator_Typeset_Yorek.pdf
- **Interactive 3D Space-Filling PDB Studio (4 WebGL Scenes, 98,635–164,198 Heavy Atoms):** https://yorekms.github.io/trpm8-osmo-cold/viewer/index.html
- **Companion Dew-Point Local VPD, $T_{\text{eff,M8}}$ & N-of-1 Psychophysics Web App:** https://yorekms.github.io/trpm8-osmo-cold/app/index.html
- **10-Slide Executive Deck (`480 ns n = 3` Hardening Summary, `.pptx`):** https://yorekms.github.io/trpm8-osmo-cold/assets/TRPM8_TMBIM5_ExplicitWater_480ns_n3_Executive_Deck.pptx

---

## Key Scientific & Empirical Pillars (v2.12)

Built around a **100% independent, reproducible Human-Behavior-First → Molecular-Specialization** research program uniting:

- **Classical & corneal cold-fiber electrophysiology (1935–2019):** Endogenous $\text{Ca}^{2+}$-controlled oscillating inward currents, $\text{CO}_2$/acidosis inhibition, metabolic sensitivity, biphasic menthol paradox, and James A. Brock's guinea-pig and mouse corneal nerve-terminal impulse (NTI) corpus proving chronic terminal depolarization ($\ge -40\text{ mV}$) and mitochondria-packed TRPM8+ complex bulbar endings.
- **Cutaneous water-activity leverage, opponent-polarity TRPV4–TRPM8 push–pull osmosensation & electro-metabolic dynamics (2000–2026):** Thermodynamic proof that 99.8% stratum corneum + SG2 tight-junction shielding still transmits $+56\text{ to }+89\text{ mOsm/kg}$ to intraepidermal TRPM8+ endings ($dc_{\text{osm}}/da_w \approx -55.8\text{ Osm/kg}$), unified explicitly with the canonical **TRPV4 osmolarity corpus** (**Subsection 4.2.1b**, **Table 5B**, **Table 5 Row 7**): warm/hydrated keratinocyte & corneal epithelial TRPV4 builds the claudin-4/occludin SG2 seal ($S_{\text{SC}} \approx 99.8\%$) while neuronal TRPM8 reads out cool/dry physiological hyperosmolarity (`340–450 mOsm/kg`; direct TRPV4 exclusion `≤467 mOsm/kg` in Quallo et al., 2015), cleanly separating inflamed $\text{PGE}_2$/Src `607 mOsm/kg` hypertonic nociception (Alessandri-Haber et al., 2005), central OVLT glial hypotonic taurine inhibition vs. $\Delta\text{N-TRPV1}$ (Ciura et al., 2011, 2018), and hepatic portal `~15 mOsm` hypoosmotic vasoconstriction (Lechner et al., 2011) via `HC-067047`/`GSK2193874` and *Trpv4* vs. *Trpm8* knockout controls (**Table 10**, #3–#4).
- **Full 7-paradigm dialectical rebuttals, 6-ODE rival benchmarks & empirical OpenMM/PROPKA $\text{p}K_a$ electrostatics:** Complete dialectical steelmanning and quantitative rebuttals of the seven rival paradigms (**Tables 5 & 5B**, **Figure 7**), plus empirical `PDBFixer` + **OpenMM 8.1** Amber14/OBC2 + **PROPKA 3.5** $\text{p}K_a$ and tetrameric Wyman proton-linkage analysis across **11 experimental cryo-EM TRPM8 conformations** (`8BDC`, `9P8Y`, `9ZCU`, `9ZF0`, `9PB5`, `9ZCV`, `9VJN`, `8E4L`, `9VJR`, `9VJQ`, `9VNA`) and **human TMBIM5** (`AF-Q9H3K2`) (**Figure 8**, **Tables 6–7**)—showing `His667` upshifts to $\text{p}K_a = 7.05$ in desensitized TRPM8 (matching $\text{pH}_{1/2} = 7.13$), menthol depresses `His845` $\text{p}K_a$ to `3.22–4.23`, and `TMBIM5 Asp294–Asp325` splits into a $\text{p}K_a = 4.84 / 9.60$ carboxyl proton cannon.
- **Pooled `n = 6` Targeted / `n = 3` Baseline Explicit-Water All-Atom GPU MD (`Suites M8A–M8C`, `69 / 69` Trajectories = `689.5 ns`, `7,085,336` Cumulative Solvated Atoms; v2.12):** Progressive independent-seed hardening (`n = 6` across 7 core TRPM8 states + `n = 3` across 9 settled states; **Figures 9–11**, **Tables 8–9**) confirms:
  - **TMBIM5 Proton-Cannon (`M8C`, `120 ns`, `n = 3`):** One-way ANOVA $F(3,8) = 103.73,\ p = 9.62 \times 10^{-7}$ (`Armed ASH325⁰` `2.630 ± 0.004 Å` [100%] → `Ca²⁺`-discharged `3.146 ± 0.060 Å` [`Ca²⁺–O = 2.321 ± 0.0001 Å` in `3/3` seeds, $p = 0.0130$] → Deprot No-$\text{Ca}^{2+}$ `5.226 ± 0.255 Å` [$p = 0.00951$] → `D294R/D325R` kill-switch `6.569 ± 0.247 Å` [$p = 0.00390$]).
  - **TRPM8 VSLD Acid Relay & Menthol `S6` Preservation (`9ZF0` / `9PB5`, `15 °C`, `n = 6`):** Stepping `pH 7.4 → 6.8` contracts **`His845–Asp796` by `−2.982 Å`** (`7.80 → 4.82 Å`, $d = -1.73$, **`n = 6` Welch `p = 0.0133`**, MWU `p = 0.026`, 30-blk `p = 3.0 × 10⁻⁹`), perturbs **`S4–S5` linker RMSF `+17.1%` (`p = 0.0236`)**, and damps `TRP` RMSF `−12.7%` (`p = 0.064`), while **`(-)-menthol` (`9PB5`, PROPKA `His845` $\text{p}K_a = 4.23$) preserves `+13.9%` higher `S6` pore-gate RMSF (`d = +1.68`, `n = 6` Welch `p = 0.0202`)** and static `His667–Gln992` distance is transparently bimodal at `10 ns` (`p = 0.777`).
  - **Post-LASIK `p.Asp665Asn` (`8BDC`, `n = 3`) & Crushing `n = 6` Thermal Mobilization (`15 → 37 °C`):** Direct `His667–665` pre-S1 latch expands in `3/3` seeds (`+0.101 Å`, `p = 0.0322`); `15 → 37 °C` warming crushingly mobilizes both **`9ZF0`** (`S4–S5 +19.5%`, `p = 0.00160`; Global `+16.4%`, `p = 0.00420`; `pre-S1 +24.2%`, `p = 0.0215`) and **`9VJR` `Icilin+Ca²⁺`** (Global `+14.7%`, `p = 0.00102`; `TRP +17.7%`, `p = 0.00257`; `pre-S1 +21.2%`, `p = 0.00997`).
- **Submembrane LLPS Extension, `1.46 Å` AutoDock Vina & Audited `Suite M8D` Closure (`29 / 29` Physically Exact GPU Jobs = `970.0 ns`; v2.12):** Anchored at normal C-fiber resting `pH 7.30 →` burst-peak `pH 6.88` with `CALVADOS-2` 22×22 matrices, `1.46 Å` AutoDock Vina VSLD redocking, a `164,198`-heavy-atom 3-bilayer structural assembly, and **29 physically exact GPU jobs confirming 4/4 hypotheses (`H1`–`H4`)** (**Figures 13–14**, **Tables 12–14**): exact-$\lambda_D$ 3D binary slabs (`M8D-2b`, `7×50 ns`, $\lambda_D = 0.7885/0.7785\text{ nm}$: `Cav1.3+Nav1.8` & bidirectional de novo `Cav1.2+Nav1.8` `Kp = 37.0, r = +0.838`, `PKA` `Nav1.8_6pS` `3.4×` dilute expulsion `p = 9.49 × 10⁻⁴`), dilute `50×50 nm` 2D-PM quadruple coacervates (`M8D-1b` / `Sim_P11_v2`, `6×50 ns`, $\lambda_D = 0.720/0.778\text{ nm}$: bidirectional WT `TRPM8` capture `Kp = 7.30` slab / `441.2` dispersed, `PKA` total dissolution `p = 4.93 × 10⁻⁷`, surgical `5R→5Q+3AroA` `TRPM8` ejection `p = 1.59 × 10⁻⁷` with intact `Cav1.3+Nav1.8` scaffold `p = 0.227`), and explicit-water PME epitope MD (`M8D-3 + M8D-3b`, `16×20 ns`, `1.75M` atoms, official `AmberTools 24.8 phosaa14SB` `-2.000 e` `SEP`/`TPO`: `174.6×` `5R→5Q` collapse `p = 4.83 × 10⁻⁴` + intramolecular `TRPM8 Arg ↔ SEP/TPO` auto-inhibitory cage collapsing `Nav1.8` SBs `8.0×` `p = 3.90 × 10⁻⁴`).
- **Peripheral C-Fiber Microenvironment & Appendix A Mountain Psychrometrics ($T_{\text{eff,M8}}$):** Cylindrical cable scaling ($R_{\text{in}} = 1.2\text{–}4.8\text{ G}\Omega$, `<0.1 fL` varicosity shells) and 7-state ODE (`analysis/trpm8_cfiber_microenvironment.py`, **Figure 12**, **Table 11**), plus hypobaric diffusivity ($D_v \propto P_0/P_b$), $24\times$ liquid-water thermal-bridge collapse, and ASHRAE-referenced $T_{\text{eff,M8}}$ across an Appalachian treeline-to-wet-canopy transect (`analysis/trpm8_appalachian_transect_teff.py`, **Figure 15**, **Table 15**, **Equations A1–A3**).

---

## Repository Map

```text
trpm8-osmo-cold/
├── index.html                                           # v2.12 Portal: 20-Preset ODE Cockpit, Teff,M8 Calc, Inline Figures Reader & Figs 1–15 + Fig. S
├── README.md                                            # Complete v2.12 project overview & reproducibility guide
├── assets/
│   ├── TRPM8_Electro_Metabolic_Oscillator_Typeset_Yorek.pdf    # Latest v2.12 XeLaTeX Typeset Edition (84 pp, Inline Figs 1–15, 297 refs)
│   ├── TRPM8_TMBIM5_ExplicitWater_480ns_n3_Executive_Deck.pptx # 10-slide Executive Summary Deck
│   ├── trpm8_inline_manuscript.json                            # Structured JSON powering the browser Inline Figures tab
│   └── TRPM8_Electro_Metabolic_Oscillator_Preprint_Yorek.pdf   # Legacy v2.8 end-figures archive PDF (93 pp)
├── docs/
│   ├── manuscript_biorxiv_v2.md                         # Canonical v2.12 manuscript (15 Figs, Tables 1–15 + 5B, Appendix A, 297 refs)
│   ├── trpm8_typeset.tex                                # Generated XeLaTeX source for the 84-pp Typeset Edition
│   ├── MASTER_RESULTS_INDEX.md                          # Complete local/repo master results index (Suites M8A–M8D + Vina + 3D)
│   ├── 07_explicit_water_md_480ns_n3_atlas.md           # Full 48-job (479.5 ns, n = 3) explicit-water MD analysis atlas
│   ├── 08_suite_m8d_llps_plan_and_matrix_atlas.md       # CALVADOS-2 pH 7.30->6.88 analytical matrices & Suite M8D design atlas
│   ├── 09_suite_m8d_completed_26job_empirical_atlas.md  # Completed 26-job (1,120 ns) Suite M8D empirical atlas & H1–H4 scorecard
│   ├── 10_signaling_complex_3d_pdb_guide.md             # 1:1 Ångström 3-bilayer signaling complex PDB/mmCIF construction guide
│   ├── 06_competing_alternatives_and_rebuttals.md       # Full 6-paradigm dialectical steelman, 6-ODE, OpenMM/PROPKA & C-fiber dossier
│   ├── 05_classical_oscillator_to_cmr1_synthesis.md     # 90-year historical & corneal cold-fiber literature synthesis
│   ├── 04_manuscript_outline_and_data_map.md            # Manuscript architecture & reproducibility map
│   ├── 03_nsf_grant_strategy_and_aims.md                # Specific Aims & experimental planning notes
│   ├── 02_human_protocols_H1_to_H5.md                   # Preregistered human falsification protocols (incl. Zero-Evaporation H2-Gel)
│   └── 01_theoretical_framework.md                      # Formal biophysical & anti-labeled-line theory
├── scripts/
│   └── build_typeset_trpm8.py                           # One-command Markdown -> 77-pp XeLaTeX Typeset PDF & inline JSON compiler
├── viewer/
│   ├── index.html                                       # Offline-capable 4-Scene 3D Space-Filling WebGL PDB Studio (98k–164k atoms)
│   ├── fig_spacefill_masterpiece_3bilayer.png           # PyMOL OSMesa ray-traced 3-bilayer space-filling companion plate
│   └── fig_ribbon_aa_interaction_and_ph_switch.png      # Ångström ribbon interlock, 20x20 AA matrices & continuous pH titration
├── analysis/
│   ├── trpm8_oscillator_ode.py                          # 5-ODE electro-metabolic oscillator + genetics + neurovascular module (Figs 3–5)
│   ├── trpm8_rival_rebuttals_ode.py                     # 6-ODE rival benchmarks + cryo-EM/AlphaFold kill-switches (Fig 7)
│   ├── trpm8_propka_openmm_pka.py                       # OpenMM Amber14/OBC2 + PROPKA 3.5 electrostatics across 11 states & TMBIM5 (Fig 8)
│   ├── analyze_sim_p8_pooled_n3.py                      # 48-trajectory (479.5 ns) n = 3 PBC unwrapping, Welch/ANOVA & domain RMSF pipeline
│   ├── render_sim_p8_n3_figures.py                      # 350-DPI Figs 9–11 & Companion Fig. S n = 3 audit renderer
│   ├── build_sim_p8_n3_executive_deck.py                # 10-slide Executive PowerPoint Deck builder
│   ├── trpm8_cfiber_microenvironment.py                 # 7-ODE C-fiber microenvironment, 20 nm cleft & >1.5 um swelling model (Fig 12)
│   ├── reanchor_llps_cfiber_ph_and_matrices.py          # Physiological C-fiber pH 7.30->6.88 CALVADOS-2 matrix & Kp sweep
│   ├── analyze_sim_p7_suite_m8d_complete.py             # 26-job (1,120 ns) Suite M8D empirical analysis & H1–H4 Popperian scorer
│   ├── render_suite_m8d_publication_figures.py          # 350-DPI Fig 14 & Fig S Suite M8D renderer
│   ├── render_trpm8_ribbon_aa_interaction_and_ph_plate.py # Ribbon interlock & continuous pH energy titration plate
│   ├── trpm8_appalachian_transect_teff.py               # Appendix A Appalachian transect & Teff,M8 model (Fig 15, Table 15)
│   ├── build_drive_figures.py                           # Original vector Figs 1–2 & STIX equation blocks
│   ├── power_and_simulation.py                          # Monte Carlo psychrometric sign-inversion & crossover power (Fig 6)
│   ├── analyze_ema_export.py                            # Automated Popperian EMA analysis pipeline
│   └── outputs/
│       ├── explicit_md_n3/                              # Table1, Table1b (48 jobs), Table2, Table3 (domain RMSF) & JSON contrasts
│       ├── suite_m8d_llps/                              # Table_M8D_1–5, Table_LLPS_1–3, 22x22 CALVADOS-2 matrix & manifest JSON
│       ├── vina_docking/                                # 1.46 Å AutoDock Vina docking table (icilin/acoltremon/menthol)
│       └── *.png, *.csv, *.json                         # All 15 manuscript figures, companion audit plates & ODE/PROPKA outputs
├── app/                                                 # Installable Mobile PWA (Dew-Point Local VPD, Teff,M8 & N-of-1 EMA)
└── cloud/                                               # $0 Google Sheets webhook & Supabase PostgreSQL schema + Deploy Guide
```

---

## Reproducing All Manuscript Figures, Tables & the Typeset PDF

Each Python script uses standard scientific Python dependencies (`numpy`, `scipy`, `matplotlib`, `gemmi`, `openmm`, `pdbfixer`, `propka`, `pillow`, `pandas`, `python-pptx`) and runs cleanly via [`uv`](https://docs.astral.sh/uv/):

```bash
uv run analysis/build_drive_figures.py                  # Figures 1, 2 & Equations 1–7
uv run analysis/trpm8_oscillator_ode.py                 # Figures 3, 4 & 5 (29 physiological, genetic & neurovascular regimes)
uv run analysis/power_and_simulation.py                 # Figure 6 (Monte Carlo psychrometrics & crossover power)
uv run analysis/trpm8_rival_rebuttals_ode.py            # Figure 7 (6-ODE rival models & TRPM8 H845Q / TMBIM5 D294R-D325R mutants)
uv run analysis/trpm8_propka_openmm_pka.py --plot-only  # Figure 8 from cached JSON (omit --plot-only for full OpenMM relaxation)
uv run analysis/trpm8_cfiber_microenvironment.py        # Figure 12 (7-ODE healthy vs. diseased C-fiber cleft & swelling model)
uv run analysis/trpm8_appalachian_transect_teff.py      # Figure 15 & Table 15 (Appendix A Appalachian transect & Teff,M8)
uv run analysis/analyze_ema_export.py --demo            # Popperian EMA analysis pipeline

# Rebuild the 77-pp XeLaTeX Typeset Edition PDF + browser Inline Figures JSON directly from docs/manuscript_biorxiv_v2.md:
python scripts/build_typeset_trpm8.py
```
