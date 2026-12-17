#!/usr/bin/env python3
"""
Build Upgraded 10-Slide Widescreen (16:9) Executive PowerPoint Deck:
  Z:\Matt\TRPM8_Osmo_Cold\01_Executive_PowerPoint_Deck\TRPM8_TMBIM5_ExplicitWater_480ns_n3_Executive_Deck.pptx
Embeds all 4 upgraded 350-DPI n = 3 publication figures, complete two-level (n = 3 seed + 15-block)
Welch/ANOVA statistical audit tables, domain-resolved RMSFs, and presenter notes. 100% CPU-only.
"""
from __future__ import annotations

import json
from pathlib import Path
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_SHAPE
from pptx.enum.text import PP_ALIGN, MSO_ANCHOR
from pptx.util import Inches, Pt

SCRATCH = Path(r"C:\Users\patel\.gemini\antigravity\brain\b01dc75c-51b2-4020-82a0-aab82693f3e0\scratch")
ART = Path(r"C:\Users\patel\.gemini\antigravity\brain\b01dc75c-51b2-4020-82a0-aab82693f3e0")
OUT_DECK = Path(r"Z:\Matt\TRPM8_Osmo_Cold\01_Executive_PowerPoint_Deck\TRPM8_TMBIM5_ExplicitWater_480ns_n3_Executive_Deck.pptx")

DATA = json.loads((SCRATCH / "sim_p8_pooled_n3_results.json").read_text(encoding="utf-8"))
CONDS = DATA["conditions"]

# Ocean-Sapphire & Slate Theme
C_NAVY = RGBColor(11, 51, 80)
C_ACCENT = RGBColor(3, 105, 161)
C_TEAL = RGBColor(15, 118, 110)
C_VERM = RGBColor(194, 65, 12)
C_PURPLE = RGBColor(109, 40, 217)
C_BG = RGBColor(248, 250, 252)
C_WHITE = RGBColor(255, 255, 255)
C_INK = RGBColor(15, 23, 42)
C_MUTED = RGBColor(71, 85, 105)
C_SOFT = RGBColor(238, 246, 251)
C_BORDER = RGBColor(189, 214, 232)


def add_bg(slide, color=C_BG):
    bg = slide.background
    fill = bg.fill
    fill.solid()
    fill.fore_color.rgb = color


def add_header(slide, kicker: str, title: str, subtitle: str = ""):
    bar = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(0), Inches(0), Inches(13.333), Inches(0.10))
    bar.fill.solid()
    bar.fill.fore_color.rgb = C_ACCENT
    bar.line.fill.background()

    tb = slide.shapes.add_textbox(Inches(0.55), Inches(0.20), Inches(12.2), Inches(1.05))
    tf = tb.text_frame
    tf.word_wrap = True
    tf.margin_left = tf.margin_top = tf.margin_right = tf.margin_bottom = 0

    p0 = tf.paragraphs[0]
    r0 = p0.add_run()
    r0.text = kicker.upper()
    r0.font.name = "Calibri"
    r0.font.size = Pt(10.5)
    r0.font.bold = True
    r0.font.color.rgb = C_ACCENT

    p1 = tf.add_paragraph()
    r1 = p1.add_run()
    r1.text = title
    r1.font.name = "Calibri"
    r1.font.size = Pt(22)
    r1.font.bold = True
    r1.font.color.rgb = C_NAVY

    if subtitle:
        p2 = tf.add_paragraph()
        r2 = p2.add_run()
        r2.text = subtitle
        r2.font.name = "Calibri"
        r2.font.size = Pt(11.5)
        r2.font.color.rgb = C_MUTED


def add_footer(slide, page_num: int, total: int = 10):
    tb = slide.shapes.add_textbox(Inches(0.55), Inches(7.12), Inches(12.2), Inches(0.28))
    tf = tb.text_frame
    p = tf.paragraphs[0]
    r = p.add_run()
    r.text = f"TRPM8 + TMBIM5 Explicit-Water n = 3 Replicate Hardening Atlas (48 / 48 Jobs, 479.5 ns)  •  Matthew S. Yorek, M.S. (UVA)  |  Slide {page_num} / {total}"
    r.font.name = "Calibri"
    r.font.size = Pt(9.0)
    r.font.color.rgb = C_MUTED


def add_notes(slide, text: str):
    slide.notes_slide.notes_text_frame.text = text


def add_kpi_card(slide, left, top, width, height, accent_rgb, big_val, title, body):
    card = slide.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(left), Inches(top), Inches(width), Inches(height))
    card.fill.solid()
    card.fill.fore_color.rgb = C_WHITE
    card.line.color.rgb = C_BORDER
    card.line.width = Pt(1.0)

    stripe = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(left), Inches(top), Inches(width), Inches(0.08))
    stripe.fill.solid()
    stripe.fill.fore_color.rgb = accent_rgb
    stripe.line.fill.background()

    tb = slide.shapes.add_textbox(Inches(left + 0.16), Inches(top + 0.16), Inches(width - 0.32), Inches(height - 0.24))
    tf = tb.text_frame
    tf.word_wrap = True
    p0 = tf.paragraphs[0]
    r0 = p0.add_run()
    r0.text = big_val
    r0.font.name = "Calibri"
    r0.font.size = Pt(22)
    r0.font.bold = True
    r0.font.color.rgb = accent_rgb

    p1 = tf.add_paragraph()
    p1.space_before = Pt(3)
    r1 = p1.add_run()
    r1.text = title
    r1.font.name = "Calibri"
    r1.font.size = Pt(11.5)
    r1.font.bold = True
    r1.font.color.rgb = C_NAVY

    p2 = tf.add_paragraph()
    p2.space_before = Pt(4)
    r2 = p2.add_run()
    r2.text = body
    r2.font.name = "Calibri"
    r2.font.size = Pt(10.0)
    r2.font.color.rgb = C_INK


def add_picture_fitted(slide, img_path: Path, left: float, top: float, max_w: float, max_h: float):
    from PIL import Image
    with Image.open(img_path) as im:
        iw, ih = im.size
    aspect = iw / ih
    w = max_w
    h = w / aspect
    if h > max_h:
        h = max_h
        w = h * aspect
    x = left + (max_w - w) / 2.0
    y = top + (max_h - h) / 2.0
    slide.shapes.add_picture(str(img_path), Inches(x), Inches(y), width=Inches(w), height=Inches(h))


def style_table(tbl, headers, rows, col_widths, font_pt=8.5):
    for ci, w in enumerate(col_widths):
        tbl.columns[ci].width = Inches(w)
    for ci, h in enumerate(headers):
        cell = tbl.cell(0, ci)
        cell.fill.solid()
        cell.fill.fore_color.rgb = C_NAVY
        cell.vertical_anchor = MSO_ANCHOR.MIDDLE
        p = cell.text_frame.paragraphs[0]
        p.alignment = PP_ALIGN.LEFT if ci == 0 else PP_ALIGN.CENTER
        r = p.add_run()
        r.text = h
        r.font.name = "Calibri"
        r.font.size = Pt(font_pt)
        r.font.bold = True
        r.font.color.rgb = C_WHITE

    for ri, row in enumerate(rows, 1):
        bg = C_SOFT if ri % 2 == 0 else C_WHITE
        for ci, val in enumerate(row):
            cell = tbl.cell(ri, ci)
            cell.fill.solid()
            cell.fill.fore_color.rgb = bg
            cell.vertical_anchor = MSO_ANCHOR.MIDDLE
            p = cell.text_frame.paragraphs[0]
            p.alignment = PP_ALIGN.LEFT if ci in (0, len(row) - 1) else PP_ALIGN.CENTER
            r = p.add_run()
            r.text = str(val)
            r.font.name = "Calibri"
            r.font.size = Pt(font_pt)
            r.font.bold = (ci == 0 or "CONFIRMED" in str(val) or "p = 0.00" in str(val) or "p = 0.01" in str(val) or "p = 0.02" in str(val) or "p = 0.03" in str(val))
            r.font.color.rgb = C_TEAL if "CONFIRMED" in str(val) else (C_VERM if "BIMODAL" in str(val) else C_INK)


def main():
    prs = Presentation()
    prs.slide_width = Inches(13.333)
    prs.slide_height = Inches(7.5)
    blank = prs.slide_layouts[6]

    # --- SLIDE 1: HERO COVER ---
    s1 = prs.slides.add_slide(blank)
    add_bg(s1, C_NAVY)
    stripe = s1.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(0), Inches(0), Inches(13.333), Inches(0.14))
    stripe.fill.solid()
    stripe.fill.fore_color.rgb = RGBColor(56, 189, 248)
    stripe.line.fill.background()

    tb = s1.shapes.add_textbox(Inches(0.7), Inches(0.65), Inches(11.9), Inches(2.5))
    tf = tb.text_frame
    tf.word_wrap = True
    p0 = tf.paragraphs[0]
    r0 = p0.add_run()
    r0.text = "EXPLICIT-WATER ALL-ATOM GPU ATLAS  •  FULL n = 3 REPLICATE HARDENING (48 / 48 COMPLETED)"
    r0.font.name = "Calibri"; r0.font.size = Pt(12); r0.font.bold = True; r0.font.color.rgb = RGBColor(125, 211, 252)

    p1 = tf.add_paragraph(); p1.space_before = Pt(8)
    r1 = p1.add_run()
    r1.text = "Human TRPM8 Proton-Gate, TMBIM5 Proton-Cannon &\nPost-LASIK p.Asp665Asn Allostery Across 480 ns (n = 3)"
    r1.font.name = "Calibri"; r1.font.size = Pt(31); r1.font.bold = True; r1.font.color.rgb = C_WHITE

    p2 = tf.add_paragraph(); p2.space_before = Pt(10)
    r2 = p2.add_run()
    r2.text = "Matthew S. Yorek, M.S.  •  Department of Anesthesiology, University of Virginia  •  Wave 1 (rep1) + Wave 2B (Sim_P8 rep2–3)"
    r2.font.name = "Calibri"; r2.font.size = Pt(13.5); r2.font.color.rgb = RGBColor(203, 213, 225)

    add_kpi_card(s1, 0.70, 3.65, 2.80, 2.55, C_ACCENT, "48 / 48 Jobs", "479.5 ns Unwrapped (n = 3)",
                 "4.63M cumulative solvated Amber14 + TIP3P-FB + 150 mM KCl atoms across 16 conditions × 3 independent seeds (7101–7316). Zero crashes.")
    add_kpi_card(s1, 3.72, 3.65, 2.80, 2.55, C_TEAL, "F = 103.7", "TMBIM5 Proton-Cannon",
                 "One-way ANOVA p = 9.62×10⁻⁷. Armed ASH325⁰ 2.63 Å → Ca²⁺ 3.15 Å (Ca²⁺–O 2.321±0.0001 Å) → Deprot 5.23 Å → D294R/325R 6.57 Å.")
    add_kpi_card(s1, 6.74, 3.65, 2.80, 2.55, C_VERM, "p = 0.020", "His667–Gln992 Acid Clamp",
                 "9ZF0 pH 7.4 → 6.8 tightens −1.16 Å (4.20 → 3.05 Å, 52% → 92%, n=3 occ p = 0.019) & damps TRP RMSF −11.6%; H667Q unlocks +0.89 Å.")
    add_kpi_card(s1, 9.76, 3.65, 2.80, 2.55, C_PURPLE, "p = 0.032", "3/3 p.D665N Latch & Warm",
                 "p.D665N expands direct His667–665 latch +0.101 Å in 3/3 seeds (p = 0.032); 9ZF0 warming boosts S4–S5 RMSF +18.3% (p = 0.0034).")

    add_notes(s1, "Cover slide summarizing full n = 3 independent-replicate hardening across all 16 explicit-water TRPM8 + TMBIM5 conditions (48 trajectories, 479.5 ns total, 4.63M cumulative solvated atoms, zero failures).")

    # --- SLIDE 2: ARCHITECTURE & POPPERIAN REPLICATE-HARDENING TAKEAWAYS ---
    s2 = prs.slides.add_slide(blank)
    add_bg(s2)
    add_header(s2, "Replicate Hardening Synthesis", "What Survives True n = 3 Seed Rigor vs. Slow 10-ns Rotamer Variance",
               "Pooling Wave 1 (rep1) + Wave 2B (Sim_P8 rep2–3) directly addresses the #1 MD peer-review critique: single-trajectory block autocorrelation.")
    add_kpi_card(s2, 0.55, 1.48, 3.92, 5.25, C_TEAL, "TIER 1: n = 3 Confirmed", "Independent-Seed Welch p < 0.05",
                 "• Suite M8C TMBIM5 Dyad: ANOVA F(3,8)=103.7 (p=9.6×10⁻⁷); ALL pairwise contrasts p=0.0035–0.013; Ca²⁺–O = 2.321±0.0001 Å.\n\n"
                 "• TRPM8 Sensor 1 (His667–Gln992): pH 7.4 → 6.8 tightens −1.157 Å (p=0.020) & +39.4% lock (p=0.019) in 3/3 seeds.\n\n"
                 "• Post-LASIK p.D665N Direct Latch: His667–665 expands +0.101 Å in 3/3 seeds (3.327 → 3.428 Å, p=0.0322; 15-blk p=1.8×10⁻⁶).\n\n"
                 "• 9ZF0 15→37 °C Thermal Mobilization: S4–S5 RMSF +18.3% (p=0.0034), Global +15.4% (p=0.0207), 667–Q992 occ +22% (p=0.034).")
    add_kpi_card(s2, 4.70, 1.48, 3.92, 5.25, C_ACCENT, "TIER 2: Directional / Trend", "Consistent Across 3 Seeds (p = 0.05–0.18)",
                 "• H667Q Kill-Switch Rescue: Reopens 667–Q992 +0.887 Å (92% → 56%, 15-blk p=0.0037; n=3 p=0.106) and boosts TRP RMSF +34.3% / S6 +21.8%.\n\n"
                 "• Menthol (9PB5) S6 Preservation: Preserves +20.8% higher S6 pore-gate RMSF at pH 6.8 vs apo acid brake (1.16 vs 0.96 Å in 3/3 seeds, n=3 p=0.081), reinforcing PROPKA His845 pKa = 4.23.\n\n"
                 "• 9VJR Icilin+Ca²⁺ 15→37 °C Arrest: All metrics shift in arrest direction (667–Q992 −0.35 Å [+15%], 667–E622 +0.98 Å, TRP RMSF +13.6% p=0.081, RMSD 2.12→2.37 Å).\n\n"
                 "• p.D665N S4–S5 Mobilization: Mean +26.2% (0.80 → 1.01 Å; strong in rep1/rep3, n=3 p=0.32).")
    add_kpi_card(s2, 8.85, 1.48, 3.92, 5.25, C_VERM, "TIER 3: Bimodal at 10 ns", "Honest Downgrade of Wave-1 Single-Seed Signal",
                 "• Distal VSLD His845–Asp796 Pair: Samples two slow-exchanging rotamer basins (~3–4 Å salt-bridge vs ~6–8 Å disengaged) on the 10-ns timescale (ANOVA F(5,12)=0.34, p=0.88).\n\n"
                 "• Wave-1 n = 1 block-level p ~ 10⁻⁶ claims on 845–796 (Menthol vs Apo, Dual Kill vs Acid, 8BDC WT vs p.D665N) were driven by single-seed basin trapping and do NOT hold as static 10-ns distance differences across n = 3 (p = 0.81–0.88).\n\n"
                 "• Mechanistic Gain: Pinpoints His667–Gln992 as the primary fast-equilibrating explicit-water proton brake, while motivating 100-ns enhanced sampling for buried His845.")
    add_footer(s2, 2)
    add_notes(s2, "Three-tier transparent Popperian synthesis distinguishing mechanisms confirmed at n=3 independent-seed Welch p<0.05 from directional trends and slow 10-ns bimodal His845-Asp796 rotamer exchange.")

    # --- SLIDE 3: FIG 1 (SUITE M8C TMBIM5, 120 ns n = 3) ---
    s3 = prs.slides.add_slide(blank)
    add_bg(s3)
    add_header(s3, "Suite M8C (120 ns, n = 3)", "Human TMBIM5 Asp294–Asp325 Mitochondrial Proton-Cannon",
               "12 independent trajectories confirm Armed ASH325⁰ lock (2.63 Å), inner-sphere Ca²⁺ chelation (2.321 Å), COO⁻ repulsion (5.23 Å), & D294R/D325R kill-switch (6.57 Å).")
    add_picture_fitted(s3, ART / "Fig1_TRPM8_M8C_TMBIM5_ProtonCannon_ExplicitWater_120ns_n3.png", 0.35, 1.25, 12.63, 5.75)
    add_footer(s3, 3)
    add_notes(s3, "Suite M8C (120 ns, n=3) achieves F(3,8)=103.7 (p=9.62e-7) with every pairwise contrast significant at n=3 independent-seed level (p=0.0035 to 0.013) and sub-picometer Ca2+-O precision (2.321 +/- 0.0001 A).")

    # --- SLIDE 4: FIG 2 (SUITE M8A TRPM8, 240 ns n = 3) ---
    s4 = prs.slides.add_slide(blank)
    add_bg(s4)
    add_header(s4, "Suite M8A (240 ns at 15 °C, n = 3)", "TRPM8 His667–Gln992 Acid Clamp, Bimodal His845 Audit & Menthol S6 Preservation",
               "Sensor 1 His667–Gln992 acid clamping replicates 3/3 (p = 0.020; occ +39%, p = 0.019), while Menthol preserves +20.8% S6 pore-gate mobility at pH 6.8.")
    add_picture_fitted(s4, ART / "Fig2_TRPM8_M8A_DualHistidine_ProtonGate_Menthol_and_KillSwitches_240ns_n3.png", 0.35, 1.25, 12.63, 5.75)
    add_footer(s4, 4)
    add_notes(s4, "Suite M8A n=3 confirms His667-Gln992 as the fast-equilibrating pre-S1/TRP proton clamp (-1.16 A, p=0.020), transparently reports slow bimodal rotamer variance in buried His845-Asp796 at 10 ns/rep, and demonstrates 3/3 S6 mobility preservation in menthol-bound 9PB5 (+20.8%, p=0.081).")

    # --- SLIDE 5: FIG 3 (POST-LASIK p.D665N, 37 C ARREST & 48/48 CONVERGENCE) ---
    s5 = prs.slides.add_slide(blank)
    add_bg(s5)
    add_header(s5, "Clinical & Thermal (480 ns, 48 / 48 Jobs)", "Post-LASIK p.D665N Latch Expansion, 37 °C Mobilization & 48-Job Convergence",
               "Direct His667–665 latch expands in 3/3 seeds (p = 0.032), 9ZF0 warming significantly mobilizes S4–S5 (+18.3%, p = 0.0034), and all 48 trajectories stay tightly folded.")
    add_picture_fitted(s5, ART / "Fig3_TRPM8_PostLASIK_D665N_GoF_ThermalArrest_and_48Job_n3_Convergence.png", 0.35, 1.25, 12.63, 5.75)
    add_footer(s5, 5)
    add_notes(s5, "Post-LASIK p.D665N reproducibly expands the direct His667-665 pre-S1 latch (+0.101 A in all 3 seeds, p=0.0322) while 15->37 C warming significantly elevates S4-S5 (+18.3%, p=0.0034) and global (+15.4%, p=0.0207) mobility with warm His667-Gln992 clamping (+22%, p=0.034).")

    # --- SLIDE 6: DEDICATED REPLICATE HARDENING AUDIT FIGURE (FigS) ---
    s6 = prs.slides.add_slide(blank)
    add_bg(s6)
    add_header(s6, "Methodological Rigor (Sim_P8 Audit)", "True n = 3 Independent-Seed Significance vs. Pooled Block Inflation",
               "Side-by-side comparison of −log₁₀(Welch p) across n = 3 independent seeds vs. 15 trajectory blocks and per-replicate spread across all key gate pairs.")
    add_picture_fitted(s6, ART / "FigS_TRPM8_TMBIM5_n3_48Job_Replicate_Hardening_Audit.png", 0.35, 1.28, 12.63, 5.65)
    add_footer(s6, 6)
    add_notes(s6, "Dedicated Sim_P8 audit figure illustrating why n=3 independent-seed testing is essential: TMBIM5 dyad, His667-Gln992 acid clamp, and p.D665N 667-665 latch survive true n=3 testing, while buried His845-Asp796 shows multi-Angstrom inter-seed spread.")

    # --- SLIDE 7: MASTER TWO-LEVEL STATISTICAL CONTRASTS TABLE ---
    s7 = prs.slides.add_slide(blank)
    add_bg(s7)
    add_header(s7, "Two-Level Statistical Audit", "Master n = 3 Independent-Seed & 15-Block Welch Contrasts (480 ns)",
               "Complete reporting of true independent-replicate (n = 3) Welch p-values alongside pooled 15-block p-values and Popperian verdicts.")
    t_rows = []
    pick = [
        ("TMBIM5 Armed → Deprot Ctrl", 0, "CONFIRMED (n=3)"),
        ("TMBIM5 Armed → Ca²⁺ Discharged", 1, "CONFIRMED (n=3)"),
        ("TMBIM5 Armed → D294R/D325R Kill", 2, "CONFIRMED (n=3)"),
        ("TMBIM5 Ca²⁺ → Deprot Ctrl", 16, "CONFIRMED (n=3)"),
        ("9ZF0 pH 7.4 → pH 6.8 (667–Q992)", 3, "CONFIRMED (n=3)"),
        ("8BDC WT → p.D665N (667–665 Latch)", 13, "CONFIRMED (n=3)"),
        ("9ZF0 15→37 °C Warm Clamp (667–Q992)", 15, "CONFIRMED (occ)"),
        ("9ZF0 Acid → H667Q Kill (667–Q992)", 5, "TREND / 15-BLK"),
        ("9VJR Open 15→37 °C (667–Q992)", 14, "DIRECTIONAL"),
        ("9VJR Open 15→37 °C (667–E622)", 12, "DIRECTIONAL"),
        ("9ZF0 pH 7.4 → pH 6.8 (845–D796)", 4, "BIMODAL (15-blk)"),
        ("Menthol 9PB5 vs Apo (845–D796)", 7, "BIMODAL (S6 +21%)"),
        ("8BDC WT → p.D665N (845–D796)", 10, "BIMODAL (10 ns)"),
    ]
    for lbl, idx, verdict in pick:
        c = DATA["contrasts"][idx]
        t_rows.append([
            lbl, c["metric_pair"], c["ref_dist_n3_A"].replace("+/-", "±"), c["test_dist_n3_A"].replace("+/-", "±"),
            f"{c['delta_dist_A']:+.3f}", f"{c['welch_p_n3_dist']:.4g}", f"{c['welch_p_15blk_dist']:.3g}",
            f"{c['delta_occ_pct']:+.1f}%", verdict
        ])
    t_shape = s7.shapes.add_table(len(t_rows) + 1, 9, Inches(0.42), Inches(1.30), Inches(12.50), Inches(5.60))
    style_table(
        t_shape.table,
        ["Mechanistic Contrast", "Pair", "Ref (n=3 Å)", "Test (n=3 Å)", "Δd (Å)", "p (n=3)", "p (15-blk)", "ΔOcc", "n=3 Verdict"],
        t_rows,
        [2.55, 1.00, 1.35, 1.35, 0.72, 0.88, 0.90, 0.80, 1.95],
        font_pt=8.4
    )
    add_footer(s7, 7)
    add_notes(s7, "Master statistical table summarizing both n=3 independent-seed Welch p-values and 15-block Welch p-values across all primary contrasts.")

    # --- SLIDE 8: FULL 16-CONDITION (48-JOB) POOLED INVENTORY ---
    s8 = prs.slides.add_slide(blank)
    add_bg(s8)
    add_header(s8, "48-Job Pooled Inventory", "All 16 Conditions (n = 3 Each, 479.5 ns, 4.63M Cumulative Solvated Atoms)",
               "Equilibrated PBC-unwrapped Cα RMSD, domain-resolved RMSF (pre-S1 / S4–S5 / S6 / TRP), and primary gate metrics.")
    inv_rows = []
    for bid, c in CONDS.items():
        short_id = bid.replace("_TMBIM5_", " ").replace("_9ZF0_", " 9ZF0 ").replace("_8BDC_", " 8BDC ").replace("_9VJR_", " 9VJR ").replace("_9ZCV_", " 9ZCV ").replace("_9PB5_", " 9PB5 ")
        short_id = short_id[:30]
        dm = c["dom_rmsf"]
        if c["target_type"] == "TMBIM5":
            dom_str = f"Glob {dm['global']['mean']:.2f}±{dm['global']['sem']:.2f}"
            p = c["pairs"]["294_325_dyad"]
            gate_str = f"294–325: {p['mean_A']:.2f}±{p['rep_sem_A']:.2f} Å ({p['occ35_mean_pct']:.0f}%)"
            if "Ca2_dyad" in c["pairs"]:
                gate_str += f" | Ca–O {c['pairs']['Ca2_dyad']['mean_A']:.3f}"
        else:
            dom_str = f"{dm['preS1']['mean']:.2f} / {dm['S4S5']['mean']:.2f} / {dm['S6']['mean']:.2f} / {dm['TRP']['mean']:.2f}"
            p1, p2 = c["pairs"]["667_Q992"], c["pairs"]["845_D796"]
            gate_str = f"667–Q992: {p1['mean_A']:.2f}±{p1['rep_sem_A']:.2f} ({p1['occ_mean_pct']:.0f}%) | 845–796: {p2['mean_A']:.2f}±{p2['rep_sem_A']:.2f}"
        inv_rows.append([
            short_id, c["cif"].replace("-F1-model_v6.cif", "").replace(".cif", ""), f"{c['temp_C']:.0f}°C",
            f"{c['mean_solvated_atoms']:,}", f"{c['rmsd_mean_A']:.2f}±{c['rmsd_rep_sem_A']:.2f}", dom_str, gate_str
        ])
    t8 = s8.shapes.add_table(len(inv_rows) + 1, 7, Inches(0.42), Inches(1.26), Inches(12.50), Inches(5.72))
    style_table(
        t8.table,
        ["Condition (n = 3 Reps)", "Struct", "T", "Atoms/Rep", "RMSD (Å)", "RMSF preS1/S4S5/S6/TRP", "Primary Equilibrated Gate Metrics (n = 3 Mean ± SEM)"],
        inv_rows,
        [2.50, 0.85, 0.55, 0.90, 1.05, 2.25, 4.40],
        font_pt=7.7
    )
    add_footer(s8, 8)
    add_notes(s8, "Complete 16-condition pooled inventory covering all 48 trajectories (rep1 + rep2 + rep3) with exact domain RMSFs and primary gate coordinates.")

    # --- SLIDE 9: BENCHTOP VALIDATION & TRANSLATIONAL ROADMAP ---
    s9 = prs.slides.add_slide(blank)
    add_bg(s9)
    add_header(s9, "Translational Roadmap", "Four Preregistered Wet-Lab Kill-Switches Hardened by n = 3 MD & Suite M8D",
               "Direct patch-clamp, mitochondrial pHluorin imaging, and corneal neuropathic mutagenesis experiments ready for experimental falsification.")
    add_kpi_card(s9, 0.55, 1.50, 5.95, 2.50, C_TEAL, "1. TMBIM5 D294R/D325R", "Mitochondrial Proton-Cannon Imaging (F = 103.7, p = 9.6×10⁻⁷)",
                 "Reconstitute TMBIM5-KO cells with WT vs. D294R/D325R + matrix SypHer3s & OMM-pHluorin. n = 3 MD proves D294R/D325R expands the dyad to 6.57±0.25 Å (0% lock) with intact 7-TM fold (RMSD 1.54 Å), abolishing Ca²⁺-evoked perimitochondrial H⁺ transients.")
    add_kpi_card(s9, 6.80, 1.50, 5.95, 2.50, C_ACCENT, "2. TRPM8 H667Q Patch-Clamp", "Primary Fast-Equilibrating Proton Brake (n = 3 p = 0.020)",
                 "Inside-out HEK293T patches at 15 °C stepping pHi 7.4 → 6.8 → 6.2. H667Q eliminates the n = 3-confirmed −1.16 Å His667–Gln992 clamp (92% → 56%) and restores TRP/S6 flexibility (+34% / +22%), cleanly isolating Sensor 1 from buried VSLD His845.")
    add_kpi_card(s9, 0.55, 4.25, 5.95, 2.50, C_VERM, "3. Post-LASIK p.D665N Rescue", "3/3 Direct Pre-S1 Latch Expansion (+0.101 Å, p = 0.032)",
                 "Measure spontaneous 37 °C currents and ΔV₁/₂ in human p.Asp665Asn vs. WT TRPM8. All 3/3 seeds show invariant His667–665 latch expansion (+0.101 Å) with mean +26% S4–S5 mobilization, nominating pre-S1/TRP stabilizers for dry-eye/post-LASIK corneal neuralgia.")
    add_kpi_card(s9, 6.80, 4.25, 5.95, 2.50, C_PURPLE, "4. Menthol H⁺-Sparing & M8D", "pKa 4.23 + S6 Mobility (+20.8%) + 83.3× 5R→5Q Collapse",
                 "Combine pHi 6.8 menthol vs. icilin cross-tests (9PB5 keeps S6 mobility +20.8% higher in 3/3 seeds, p=0.081) with Suite M8D TRPM8(5R→5Q) mutagenesis (83.3× Cav1.3 salt-bridge collapse, p=0.0042) and PKA scaffold dissolution (−8,414×).")
    add_footer(s9, 9)
    add_notes(s9, "Four high-leverage wet-lab validation protocols directly grounded in our n=3 hardened explicit-water MD and Suite M8D results.")

    # --- SLIDE 10: DELIVERABLES & FLEET SUMMARY ---
    s10 = prs.slides.add_slide(blank)
    add_bg(s10)
    add_header(s10, "Unified Preprint v2.10 & Deliverables", "74 Completed GPU Trajectories (1,600 ns) & Live Open-Science Portal",
               "All datasets, 350-DPI figures, pooled CSV/JSON tables, XeLaTeX Typeset PDF, and Web Inline Figures Reader synchronized.")
    add_kpi_card(s10, 0.55, 1.50, 3.90, 5.20, C_NAVY, "74 GPU Jobs", "1,599.5 ns Total Production",
                 "• Wave 1 + Wave 2B (Sim_P8): 48 / 48 explicit-water TRPM8 + TMBIM5 trajectories (479.5 ns, 4.63M atoms, full n = 3).\n\n"
                 "• Suite M8D (Sim_P7): 26 / 26 LLPS coacervate & explicit-water epitope MD jobs (1,120.0 ns).\n\n"
                 "• AutoDock Vina: 18 cryo-EM VSLD runs (1.46 Å icilin RMSD).\n\n"
                 "• Zero crashes across all 74 GPU runs; 100% CPU post-processing (0% GPU load on RIG3 during SCN8A rep3).")
    add_kpi_card(s10, 4.70, 1.50, 3.90, 5.20, C_ACCENT, "Z:\\Matt\\ Archive", "Synchronized Local Deliverables",
                 "• 01_Executive_PowerPoint_Deck\\\n  TRPM8_TMBIM5_ExplicitWater_480ns_n3_Executive_Deck.pptx\n\n"
                 "• 02_Analysis_Reports_and_Guides\\\n  01_TRPM8_TMBIM5_480ns_n3_ExplicitWater_Complete_Analysis_Atlas.md\n\n"
                 "• 03_Publication_Figures_350DPI\\\n  Upgraded n=3 Fig1–Fig3 + FigS (PNG + Vector PDF)\n\n"
                 "• 04_Statistical_Tables_and_Unwrapped_Metrics\\\n  Table1 (n=3), Table1b (48-job ledger), Table2 (18 contrasts), Table3 (RMSF), JSON.")
    add_kpi_card(s10, 8.85, 1.50, 3.90, 5.20, C_TEAL, "Live Portal v2.10", "yorekms.github.io/trpm8-osmo-cold",
                 "• XeLaTeX Typeset Edition PDF (Inline Figures 1–15, Tables 1–15, 271 sorted peer-reviewed references).\n\n"
                 "• Browser Inline Figures Reader tab synced from assets/trpm8_inline_manuscript.json.\n\n"
                 "• Interactive 5-ODE Oscillator Cockpit & Dew-Point VPD App.\n\n"
                 "• 4-Scene WebGL 3D Space-Filling PDB Studio (/viewer/) + Ribbon AA pH-Titration Plate.")
    add_footer(s10, 10)
    add_notes(s10, "Final inventory slide linking all local Z-drive archives and live GitHub Pages v2.10 deliverables.")

    OUT_DECK.parent.mkdir(parents=True, exist_ok=True)
    prs.save(str(OUT_DECK))
    print(f"Saved upgraded 10-slide n=3 Executive Deck -> {OUT_DECK} ({OUT_DECK.stat().st_size/1024/1024:.2f} MB)")


if __name__ == "__main__":
    main()
