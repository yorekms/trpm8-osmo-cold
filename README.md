# Electro-Metabolic Oscillator Model of Cutaneous TRPM8 Osmosensation & Cold Coding (v2.9)

Open-source computational biophysics, explicit-water all-atom & CALVADOS-2 GPU molecular dynamics, peripheral C-fiber microenvironment modeling, OpenMM/PROPKA cryo-EM electrostatics, AutoDock Vina VSLD validation, cryo-EM/AlphaFold molecular kill-switches, human-genetics modeling, interactive 3D space-filling structural studio, and barometric/condensation psychrometric mobile-application suite accompanying:

> **Yorek MS (2026).** *An Electro-Metabolic Relaxation Oscillator Model of Peripheral TRPM8 Osmosensation and Cold Coding: Human Genetic, Mitochondrial, and Neurovascular Predictions* (Open Chapter-Scale Preprint v2.9 • 15 Figures • 15 Tables • Appendix A • 271 Peer-Reviewed Citations).

- **Live Interactive Portal, 20-Preset ODE Cockpit, Inline-Figures Reader & Live $T_{\text{eff,M8}}$ Calculator:** https://yorekms.github.io/trpm8-osmo-cold/
- **Typeset Edition PDF (v2.9, 77 pp, Inline Figures 1–15):** https://yorekms.github.io/trpm8-osmo-cold/assets/TRPM8_Electro_Metabolic_Oscillator_Typeset_Yorek.pdf
- **Legacy End-Figures Preprint PDF (v2.8):** https://yorekms.github.io/trpm8-osmo-cold/assets/TRPM8_Electro_Metabolic_Oscillator_Preprint_Yorek.pdf
- **Interactive 4-Scene 3D Space-Filling PDB Studio (`/viewer/`):** https://yorekms.github.io/trpm8-osmo-cold/viewer/
- **Companion Dew-Point Local VPD, $T_{\text{eff,M8}}$ & N-of-1 Psychophysics Web App:** https://yorekms.github.io/trpm8-osmo-cold/app/index.html

Built around a **100% independent, reproducible Human-Behavior-First → Molecular-Specialization** research program uniting:
- **Classical & corneal cold-fiber electrophysiology (1935–2019):** Endogenous $\text{Ca}^{2+}$-controlled oscillating inward currents, $\text{CO}_2$/acidosis inhibition, metabolic sensitivity, biphasic menthol paradox, and James A. Brock's guinea-pig and mouse corneal nerve-terminal impulse (NTI) corpus proving chronic terminal depolarization ($\ge -40\text{ mV}$) and mitochondria-packed TRPM8+ complex bulbar endings.
- **Cutaneous water-activity leverage & electro-metabolic dynamics (2002–2026):** Thermodynamic proof that 99.8% stratum corneum + SG2 tight-junction shielding still transmits $+56\text{ to }+89\text{ mOsm/kg}$ to intraepidermal TRPM8+ endings ($dc_{\text{osm}}/da_w \approx -55.8\text{ Osm/kg}$), coupled to $\text{Na}_\text{v}1.8$, low-voltage $\text{Ca}_\text{v}1.3/\text{Ca}_\text{v}1.2$, cooperative >300 nM `MICU1/MCU`, and physical `TMBIM5–MICU1` $\text{Ca}^{2+}/\text{H}^+$ exchange.
- **Full 6-paradigm dialectical rebuttals, 6-ODE rival benchmarks & empirical OpenMM/PROPKA $\text{p}K_a$ electrostatics (v2.4):** Complete dialectical steelmanning and quantitative rebuttals of the six rival paradigms (**Table 5**), head-to-head 6-ODE comparisons against linear PMCA $\text{H}^+$ import, $\text{Ca}^{2+}$-PLC$\delta$ $\text{PI(4,5)P}_2$ depletion, and pure $\text{Ca}_\text{v}3.2/I_h$ pacing (**Figure 7**), and empirical `PDBFixer` + **OpenMM 8.1** Amber14/OBC2 + **PROPKA 3.5** $\text{p}K_a$ & tetrameric Wyman proton-linkage analysis across **11 experimental cryo-EM TRPM8 conformations** (`8BDC`, `9P8Y`, `9ZCU`, `9ZF0`, `9PB5`, `9ZCV`, `9VJN`, `8E4L`, `9VJR`, `9VJQ`, `9VNA`) and **human TMBIM5** (`AF-Q9H3K2`) (**Figure 8**, **Tables 6–7**)—showing `His667` upshifts to $\text{p}K_a = 7.05$ in desensitized TRPM8 (matching $\text{pH}_{1/2} = 7.13$), menthol depresses `His845` $\text{p}K_a$ to `3.22–4.23`, and `TMBIM5 Asp294–Asp325` splits into a $\text{p}K_a = 4.84 / 9.60$ carboxyl proton cannon.
- **160.0 ns explicit-water all-atom GPU MD (`Suites M8A–M8C`, 16/16 trajectories, `1,543,875` solvated atoms; v2.9):** Unbiased OpenMM `Amber14 ff14SB + TIP3P-FB + 150 mM KCl` trajectories (**Figures 9–11**, **Tables 8–9**, PBC-unwrapped with two-sided 5-block Welch *t*-tests) testing: (i) the `TMBIM5` `Asp294–Asp325` lumenal minimum heavy-atom dyad (`M8C_01` armed `ASH325⁰`: `2.627 ± 0.004 Å`, `100.0%` lock; `M8C_02` bidentate $\text{Ca}^{2+}$-discharged: `3.068 ± 0.012 Å`, $\Delta = +0.441\text{ Å}$, `p = 2.98×10⁻⁷`, `Ca²⁺–O = 2.321 Å`; `M8C_03` uncompensated deprotonated repulsion: `4.812 ± 0.203 Å`, `p = 4.22×10⁻⁴`; `M8C_04` `D294R/D325R` kill-switch: `6.129 ± 0.058 Å`, `p = 3.92×10⁻⁷`); (ii) `TRPM8` dual-histidine acid gating (`His667–Gln992`: `4.591 → 2.870 Å`, `p = 0.0456`; `His845–Asp796`: `8.572 → 4.103 Å`, `p = 1.44×10⁻⁶`) and menthol $\text{H}^+$-sparing (`9PB5`: `7.425 ± 0.083 Å`, `p = 2.80×10⁻⁶`); and (iii) post-LASIK `p.Asp665Asn` closed-gate loosening (`8BDC` at 37 °C: `2.947 → 3.458 Å`, `p = 0.00215`; lower `S6` `RMSF` `+38.9%`) plus `15 → 37 °C` thermal uncoupling in `9ZF0` (`Glu622–His667`: `+0.708 Å`, `p = 0.0312`) and `9VJR` (`RMSD +29.5%`).
- **Healthy vs. diseased peripheral unmyelinated C-fiber microenvironment (v2.5):** Cylindrical cable scaling ($R_{\text{in}} = 1.2\text{–}4.8\text{ G}\Omega$, `<0.1 fL` varicosity cytosolic shells) and a 7-state ODE (`analysis/trpm8_cfiber_microenvironment.py`, **Figure 12**, **Table 11**) contrasting healthy Remak Schwann LKB1/lactate support and ~65.1% human keratinocyte tunneling/Cx43 ensheathment against neuropathic 20 nm cleft $[\text{K}^+]_{\text{sp}}$ / $[\text{Na}^+]_i$ pump rundown, pre-degenerative $>1.5\,\mu\text{m}$ mitochondrial axonal swellings, and $267\times$ higher matrix $\text{Ca}^{2+}$ overload in active diabetic TRPM8+ vs. silent TRPV1+ C-fibers.
- **Submembrane LLPS condensation, 1.46 Å AutoDock Vina VSLD docking & 1,120.0 ns completed `Suite M8D` (26/26 GPU jobs; v2.9):** `CALVADOS-2` residue-pair matrices anchored on physiological C-fiber resting $\text{pH}_i\ 7.30 \to$ burst-peak `6.88` (**Figure 13**, **Table 12**), 18-run AutoDock Vina VSLD validation recovering cryo-EM `9VJR` icilin at `1.46 Å` RMSD (**Table 13**), a clash-free 34-chain `164,198`-heavy-atom 3-bilayer structural assembly (`/viewer/`), and completed 26-job `Suite M8D` (**Figure 14**, **Table 14**) confirming bidirectional 3D $\text{Ca}_\text{v}1.3/\text{Ca}_\text{v}1.2$–$\text{Na}_\text{v}1.8$ co-miscibility (`H1`, `r_z = +0.776 → +0.942`, `p = 0.00112`, `4.1–7.2%` hysteresis), `8,414×` PKA coacervate dissolution (`p = 1.03×10⁻⁶`), and `83.3×` all-atom `TRPM8 MRNRR` `5R→5Q` salt-bridge collapse (`H4`, `p = 0.00418`), while refining crowded `25 × 25 nm` 2D-PM behavior to interfacial rim wetting (`H2`).
- **Appendix A — Barometric psychrometrics, dew-point condensation bridging & TRPM8 Neuro-Effective Temperature $T_{\text{eff,M8}}$ (v2.6–v2.9):** Couples hypobaric vapor diffusivity & evaporative Lewis scaling ($D_v \propto P_0/P_b$; Nishi & Gagge, 1977; Wang et al., 2010; Zhou et al., 2022), $24\times$ liquid-water thermal-bridge insulation collapse (Havenith et al., 2008), and concentric uphill vs. eccentric downhill exertional perfusion hysteresis (Minetti et al., 2002; Johnson et al., 2002) directly to the canonical 5-ODE TRPM8 oscillator (`analysis/trpm8_appalachian_transect_teff.py`, **Figure 15**, **Table 15**, **Equations A1–A3**)—resolving the Appalachian treeline-to-wet-canopy perceptual divergence where commercial "Feels Like" / Wind Chill indices fail by $4.6\text{–}10.5\,^\circ\text{C}$.
- **VSLD $\text{Ca}^{2+}$–icilin coincidence gating, ~2.0× Bay K 8644 frequency doubling & cooperative TMBIM5 + NCLX/TMEM65 mitochondrial efflux (v2.7–v2.9):** Integrates cryo-EM VSLD $\text{Ca}^{2+}$–icilin coincidence gating (Yin et al., 2019; Chuang et al., 2004; Solorza et al., 2026), relief of partial icilin DRG L-type inhibition (Hagenacker et al., 2014) + $\text{Ca}^{2+}$-CaM turnaround yielding stationary ~2.0× submicromolar (−)-(S)-Bay K 8644 burst-frequency doubling (`3 → 6 bursts / 5 min`, `17 → 34 bursts / 30 min`) and universal warming arrest across `50 nM – 10 µM` icilin, plus cooperative `TMBIM5` + $\text{H}^+$-coupled `NCLX`/`TMEM65` mitochondrial $\text{Ca}^{2+}/\text{H}^+$ efflux (Fan et al., 2025; Zhang J et al., 2025; Garbincius et al., 2025; Wasilewska et al., 2026) and *SCN10A* `G1662S` $+7\text{ mV}$ fast-inactivation modeling (Han et al., 2014; Vasylyev et al., 2026).

---

## Repository Map

```text
trpm8-osmo-cold/
├── index.html                                     # Interactive 20-Preset ODE Cockpit, Inline-Figures Reader, Live Teff,M8 Calculator, Figures 1–15
├── viewer/                                        # Interactive 4-Scene 3D Space-Filling PDB Studio (3Dmol.js, 164,198-atom 3-bilayer column)
├── assets/
│   ├── TRPM8_Electro_Metabolic_Oscillator_Typeset_Yorek.pdf   # XeLaTeX Typeset Edition PDF (v2.9, 77 pp, inline Figs 1–15, 271 refs)
│   ├── TRPM8_Electro_Metabolic_Oscillator_Preprint_Yorek.pdf  # Legacy end-figures preprint PDF (v2.8, 258 refs)
│   └── trpm8_inline_manuscript.json               # Compiled JSON bundle powering the web Inline-Figures Reader
├── scripts/
│   └── build_typeset_trpm8.py                     # Markdown -> XeLaTeX PDF & web inline-manuscript compiler
├── docs/
│   ├── manuscript_biorxiv_v2.md                   # Formal chapter-scale bioRxiv / journal manuscript (v2.9, 15 Figs, 15 Tables, 271 refs)
│   ├── trpm8_typeset.tex                          # Generated XeLaTeX source for the v2.9 Typeset Edition
│   ├── 06_competing_alternatives_and_rebuttals.md # Full dialectical steelman, 6-ODE, OpenMM/PROPKA & C-fiber microenvironment dossier
│   ├── 05_classical_oscillator_to_cmr1_synthesis.md # 90-year historical & corneal cold-fiber literature synthesis
│   ├── 04_manuscript_outline_and_data_map.md      # Manuscript architecture & reproducibility map
│   ├── 03_nsf_grant_strategy_and_aims.md          # Specific Aims & experimental planning notes
│   ├── 02_human_protocols_H1_to_H5.md             # Preregistered human falsification protocols (incl. Zero-Evaporation H2-Gel)
│   └── 01_theoretical_framework.md                # Formal biophysical & anti-labeled-line theory
├── analysis/
│   ├── trpm8_oscillator_ode.py                    # 5-ODE electro-metabolic oscillator + AP spiking + genetics + neurovascular module (Figs 3–5)
│   ├── trpm8_rival_rebuttals_ode.py               # 6-ODE rival model benchmarks + cryo-EM/AlphaFold point-mutant kill-switches (Fig 7)
│   ├── trpm8_propka_openmm_pka.py                 # PDBFixer + OpenMM Amber14/OBC2 + PROPKA 3.5 electrostatics across 11 cryo-EM states & TMBIM5 (Fig 8)
│   ├── trpm8_cfiber_microenvironment.py           # 7-ODE healthy vs. diseased C-fiber microenvironment, 20 nm cleft & >1.5 um swelling model (Fig 12)
│   ├── trpm8_appalachian_transect_teff.py         # Appendix A barometric/condensation solver & Appalachian transect (Fig 15, Table 15)
│   ├── build_drive_figures.py                     # 100% original copyright-free Figures 1 & 2 + STIX equation generator
│   ├── power_and_simulation.py                    # Monte Carlo psychrometric sign-inversion & power simulator (Fig 6)
│   ├── analyze_ema_export.py                      # Automated Popperian analysis & falsification pipeline for EMA exports
│   └── outputs/                                   # High-DPI publication figures (Figs 1–15 + Suite M8D supplemental atlas + CSV/JSON metrics)
├── app/                                           # Zero-dependency installable Mobile PWA (iOS & Android, offline retry sync queue)
│   ├── index.html                                 # 4-axis EMA Check-in, N-of-1 Micro-Trials, °F/°C toggle, Dashboard & Export
│   ├── styles.css
│   ├── psychrometrics.js                          # Outdoor dew-point -> Indoor RH & Local Vapor Pressure Deficit (VPD) physics engine
│   ├── app.js                                     # Open-Meteo geocoding/weather, timers, SVG plots, CSV/JSON export, cloud queue
│   ├── manifest.webmanifest
│   └── sw.js
└── cloud/
    ├── google_apps_script.gs                      # $0 Google Sheets collector webhook
    ├── supabase_schema.sql                        # Free-tier Supabase PostgreSQL schema (INSERT-only RLS)
    └── DEPLOY_GUIDE.md                            # Static hosting (GitHub Pages / Netlify Drop) + Sheets setup guide
```

---

## Reproducing All Manuscript Figures & Simulations

Each Python script embeds [PEP 723](https://peps.python.org/pep-0723/) dependency metadata (`numpy`, `scipy`, `matplotlib`, `gemmi`, `openmm`, `pdbfixer`, `propka`, `pillow`, `pandas`), so [`uv`](https://docs.astral.sh/uv/) runs them directly without creating a local `.venv`:

```bash
uv run analysis/build_drive_figures.py            # Figures 1, 2 & Equations 1–7
uv run analysis/trpm8_oscillator_ode.py           # Figures 3, 4 & 5 (29 physiological, genetic & neurovascular regimes)
uv run analysis/power_and_simulation.py           # Figure 6 (Monte Carlo psychrometrics & crossover power)
uv run analysis/trpm8_rival_rebuttals_ode.py      # Figure 7 (6-ODE rival models & TRPM8 H845Q / TMBIM5 D294R-D325R mutants)
uv run analysis/trpm8_propka_openmm_pka.py --plot-only  # Figure 8 from cached JSON (omit --plot-only for full OpenMM relaxation)
uv run analysis/trpm8_cfiber_microenvironment.py  # Figure 12 (7-ODE healthy vs. diseased C-fiber cleft & swelling model)
uv run analysis/trpm8_appalachian_transect_teff.py # Figure 15 & Table 15 (Appendix A Appalachian transect & Teff,M8)
uv run analysis/analyze_ema_export.py --demo      # Popperian EMA analysis pipeline
python3 scripts/build_typeset_trpm8.py            # Compile docs/manuscript_biorxiv_v2.md -> XeLaTeX PDF & web inline JSON (requires xelatex)
```
