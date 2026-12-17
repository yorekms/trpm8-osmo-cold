# 1:1 Ångström-Accurate All-Human Electro-Metabolic Oscillator Signaling Complex (`27` Chains, `96,050` Heavy Atoms)

**Files in `Z:\Matt\TRPM8_Osmo_Cold\05_3D_Signaling_Complex_PDB_Model\`:**
* `TRPM8_ElectroMetabolic_Signaling_Complex_1to1_Scale.cif` — Master `mmCIF` 3D atomic structure (`27` chains, `96,050` heavy atoms, `100%` *Homo sapiens*).
* `TRPM8_ElectroMetabolic_Signaling_Complex_1to1_Scale.pdb` — Legacy-compatible `wwPDB` 3D atomic structure (`1`-character chain IDs, `<99,999` atoms, zero atom truncation; opens directly in PyMOL, UCSF ChimeraX, VMD, and Blender/MolecularNodes).
* `Fig_TRPM8_TMBIM5_Signaling_Complex_1to1_PDB_Scale_Blueprint.{png,pdf}` — `350-DPI` `1:1` orthographic `X–Z` cross-section and `X–Y` plasma-membrane nanodomain blueprint with `100 Å` (`10.0 nm`) scale bar.
* `Signaling_Complex_1to1_Geometry_Manifest.json` — Machine-readable bounding boxes, membrane midplanes, steric clearances, and microdomain distances.

---

## 1. Biological Membrane Planes & True `1:1` Nanodomain Geometry (`10 Å = 1.0 nm`)

Every complex is mathematically aligned (`< 1°`) to its biological transmembrane helical or $\beta$-barrel normal ($\hat{z} = (0, 0, +1)$) with verified inside/outside topology:

| Biological Compartment / Plane | $Z$-Coordinate (`Å`) | Physical Thickness (`nm`) | Structural Significance |
| :--- | :---: | :---: | :--- |
| **Extracellular / Apical SG2 & Tear Cleft** | $> +22.0$ | — | Houses `Cav1.3` $\alpha_2\delta\text{-}1$ dome (`+126.2 Å`), `Neuroplastin` Ig domain (`+57.7 Å`), and `TRPM8` pore turret (`+28.2 Å`). |
| **Plasma Membrane (`PM`) Bilayer** | $-22.0$ to $+22.0$ (`midplane 0.0`) | `4.40 nm` | Co-clusters `TRPM8` (`9ZF0`), `Nav1.8` (`7WE4`), `Cav1.3` (`7UHG`), `PMCA1` (`6A69`), and `NHE1` (`7DSX`). |
| **Attoliter Varicosity Cytosolic Shell** | $-322.0$ to $-22.0$ | **`30.00 nm`** | Exact `30–80 nm` C-fiber varicosity shell (`Section 4.4.2`). `TRPM8`'s cytoplasmic MHR1–4 basket reaches `-104.5 Å`, leaving only **`21.75 nm`** to the `OMM`! |
| **Outer Mitochondrial Membrane (`OMM`)** | $-358.0$ to $-322.0$ (`midplane -340.0`) | `3.60 nm` | Houses high-conductance `VDAC1` $\beta$-barrel porins (`6G6U`, Chains `V`, `W`) gating $\text{Ca}^{2+}$ entry and $\text{H}^+$ efflux. |
| **Mitochondrial Intermembrane Space (`IMS`)** | $-466.0$ to $-358.0$ | **`10.80 nm`** | Houses the `MICU1–MICU2` EF-hand $\text{Ca}^{2+}$-gatekeeper dome (`top = -412.3 Å`, `6.02 nm` below `VDAC1`). |
| **Inner Mitochondrial Membrane (`IMM`)** | $-504.0$ to $-466.0$ (`midplane -485.0`) | `3.80 nm` | Co-complexes the `MCU–EMRE–MICU1–MICU2` uniplex (`6WDN`) `14.89 Å` from `TMBIM5` (`M8C_02`, `10.0 ns` explicit-water MD + inner-sphere pore $\text{Ca}^{2+}$). |
| **Mitochondrial Matrix** | $< -504.0$ | — | Houses `MCU` N-terminal matrix domains (`down to -573.1 Å`) and `TMBIM5` matrix face (`-521.6 Å`). |

---

## 2. Complete `27`-Chain Inventory (`100%` *Homo sapiens*)

| Chain IDs | Complex & Gene Symbol | Experimental Source & Resolution | Heavy Atoms | Preserved Key Functional Residues (`auth_seq_id`) |
| :---: | :--- | :---: | :---: | :--- |
| **`A, B, C, D`** | **TRPM8** Homotetramer (*TRPM8*) | Cryo-EM `9ZF0` (`3.71 Å`, 4 °C Cold-Active) | `29,368` | **`His667`**, **`Gln992`**, **`Glu622`** (Sensor 1 TRP clamp); **`Asp665`** (Post-LASIK GoF); **`His845`**, **`Asp796`**, **`Arg842`** (Sensor 2 VSLD relay) |
| **`N`** | **$\text{Na}_\text{v}1.8$** $\alpha$-Subunit (*SCN10A*) | Cryo-EM `7WE4` (`2.70 Å`, + `A-803467`) | `9,076` | TTX-resistant pore + selective blocker `A-803467` (`95T`) |
| **`L, E, F`** | **$\text{Ca}_\text{v}1.3$** L-Type Holocomplex (*CACNA1D* / *CACNA2D1* / *CACNB3*) | Cryo-EM `7UHG` (`3.00 Å`) | `20,075` | `L` = $\alpha_{1\text{D}}$ pore + filter $\text{Ca}^{2+}$; `E` = extracellular $\alpha_2\delta\text{-}1$; `F` = cytoplasmic $\beta_3$ |
| **`P, Q`** | **PMCA1–Neuroplastin** (*ATP2B1* / *NPTN*) | Cryo-EM `6A69` (`4.11 Å`) | `7,848` | `P` = `PMCA1` P-type $\text{Ca}^{2+}$-ATPase; `Q` = `Neuroplastin` |
| **`H, I, J, K`** | **NHE1–CHP1** Homodimer (*SLC9A1* / *CHP1*) | Cryo-EM `7DSX` (`3.50 Å`) | `10,976` | `H, I` = 13-TM `NHE1` antiporter dimer; `J, K` = cytoplasmic `CHP1` |
| **`V, W`** | **VDAC1** OMM Porin Pair (*VDAC1*) | Lipid-Bilayer X-ray `6G6U` (`2.74 Å`) | `4,324` | `19`-stranded $\beta$-barrel $\text{Ca}^{2+}$ (`V`) and $\text{H}^+$ (`W`) OMM channels |
| **`M, O, R, S`** | **MCU** Pore Tetramer (*MCU*) | Cryo-EM `6WDN` (`3.20 Å`) | `5,732` | `Asp261`/`Glu264` (`DIME` $\text{Ca}^{2+}$ selectivity filter) & matrix NTD |
| **`1, 2, 3, 4`** | **EMRE** Tetramer (*SMDT1*) | Cryo-EM `6WDN` (`3.20 Å`) | `1,508` | Single-pass IMM helices bridging `MCU` to `MICU1` |
| **`U, X`** | **MICU1–MICU2** Gatekeeper (*MICU1* / *MICU2*) | Cryo-EM `6WDN` (`3.20 Å`) | `5,372` | Cooperative `>300 nM` IMS $\text{Ca}^{2+}$-sensing EF-hand heterodimer |
| **`T`** | **TMBIM5** Proton-Cannon + Pore $\text{Ca}^{2+}$ (*GHITM*) | `AF-Q9H3K2` / **`M8C_02` (`10.0 ns` Explicit-Water MD)** | `1,771` | **`Asp294`**, **`Asp325`** + chelated **`CA 401`** (`2.321 Å`), **`Lys297`**, **`Ser321`** |

---

## 3. Quick-Start UCSF ChimeraX & PyMOL Commands

### UCSF ChimeraX
```chimerax
open "Z:/Matt/TRPM8_Osmo_Cold/05_3D_Signaling_Complex_PDB_Model/TRPM8_ElectroMetabolic_Signaling_Complex_1to1_Scale.cif"
hide atoms; show cartoons; show /A:665,667,796,845,992 /T:294,297,321,325,401 atoms
style /T:401 /L:CA sphere
color /A,B,C,D #1f77b4; color /N #ff7f0e; color /L,E,F #d62728; color /P,Q #17becf; color /H,I,J,K #9467bd
color /V,W #9e9e9e; color /M,O,R,S,1,2,3,4,U,X #2ca02c; color /T #e377c2
color /A:667,992 gold; color /A:665 red; color /A:845,796 cyan; color /T:294,325,401 hotpink
lighting soft; graphics silhouettes true
```
