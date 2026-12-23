#!/usr/bin/env python3
"""
Reusable Markdown -> XeLaTeX Typeset Edition & Web Inline-Figures Compiler for:
  An Electro-Metabolic Relaxation Oscillator Model of Peripheral TRPM8 Osmosensation
  and Cold Coding (Matthew S. Yorek, M.S.)

Reads `docs/manuscript_biorxiv_v2.md` directly so future manuscript additions
recompile automatically in one command:
    python3 scripts/build_typeset_trpm8.py

Outputs:
  docs/trpm8_typeset.tex
  assets/TRPM8_Electro_Metabolic_Oscillator_Typeset_Yorek.pdf
  assets/trpm8_inline_manuscript.json
"""

import json
import re
import shutil
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
MD_PATH = ROOT / "docs" / "manuscript_biorxiv_v2.md"
OUT_TEX = ROOT / "docs" / "trpm8_typeset.tex"
OUT_PDF = ROOT / "assets" / "TRPM8_Electro_Metabolic_Oscillator_Typeset_Yorek.pdf"
OUT_WEB_JSON = ROOT / "assets" / "trpm8_inline_manuscript.json"

FIGURE_MAP = {
    1: {
        "file": "analysis/outputs/fig1_corneal_nerve_interface.png",
        "anchor_heading": "### 2.2",
        "max_h": "4.65in",
        "float_spec": "p",
        "leg_fs": r"\fontsize{7.5pt}{9.6pt}\selectfont",
    },
    2: {
        "file": "analysis/outputs/fig2_mechanistic_circuit.png",
        "anchor_heading": "### 2.3",
        "max_h": "5.25in",
        "float_spec": "p",
        "leg_fs": r"\fontsize{7.6pt}{9.8pt}\selectfont",
    },
    3: {
        "file": "analysis/outputs/trpm8_oscillator_panels.png",
        "anchor_heading": "### 3.2",
        "max_h": "4.85in",
        "float_spec": "p",
        "leg_fs": r"\fontsize{7.5pt}{9.6pt}\selectfont",
    },
    4: {
        "file": "analysis/outputs/fig4_human_genetics_mcu.png",
        "anchor_heading": "### 3.3",
        "max_h": "4.45in",
        "float_spec": "p",
        "leg_fs": r"\fontsize{7.6pt}{9.8pt}\selectfont",
    },
    5: {
        "file": "analysis/outputs/fig5_neurovascular_pharmacology.png",
        "anchor_heading": "### 3.4",
        "max_h": "4.55in",
        "float_spec": "p",
        "leg_fs": r"\fontsize{7.6pt}{9.8pt}\selectfont",
    },
    6: {
        "file": "analysis/outputs/power_comparison.png",
        "anchor_heading": "### 3.5",
        "max_h": "4.10in",
        "float_spec": "htbp",
        "leg_fs": r"\fontsize{8.0pt}{10.4pt}\selectfont",
    },
    7: {
        "file": "analysis/outputs/fig7_rival_models_molecular_test.png",
        "anchor_heading": "#### 4.2.7",
        "max_h": "4.35in",
        "float_spec": "p",
        "leg_fs": r"\fontsize{7.2pt}{9.1pt}\selectfont",
    },
    8: {
        "file": "analysis/outputs/fig8_propka_openmm_electrostatics.png",
        "anchor_heading": "#### 4.2.8",
        "max_h": "4.20in",
        "float_spec": "p",
        "leg_fs": r"\fontsize{7.1pt}{9.0pt}\selectfont",
    },
    9: {
        "file": "analysis/outputs/fig9_explicit_md_m8c_tmbim5_proton_cannon_40ns.png",
        "anchor_heading": "#### 4.2.9",
        "max_h": "4.35in",
        "float_spec": "p",
        "leg_fs": r"\fontsize{7.1pt}{9.0pt}\selectfont",
    },
    10: {
        "file": "analysis/outputs/fig10_explicit_md_m8a_trpm8_dual_histidine_menthol_80ns.png",
        "anchor_heading": "#### 4.2.9",
        "max_h": "4.35in",
        "float_spec": "p",
        "leg_fs": r"\fontsize{7.1pt}{9.0pt}\selectfont",
    },
    11: {
        "file": "analysis/outputs/fig11_explicit_md_postlasik_d665n_thermal_arrest_160ns.png",
        "anchor_heading": "#### 4.2.9",
        "max_h": "4.35in",
        "float_spec": "p",
        "leg_fs": r"\fontsize{7.1pt}{9.0pt}\selectfont",
    },
    12: {
        "file": "analysis/outputs/fig9_cfiber_microenvironment.png",
        "anchor_heading": "#### 4.4.2",
        "max_h": "4.15in",
        "float_spec": "p",
        "leg_fs": r"\fontsize{7.0pt}{8.9pt}\selectfont",
    },
    13: {
        "file": "analysis/outputs/fig13_llps_scaffold_client_interaction_matrix_and_3d_model.png",
        "anchor_heading": "#### 4.4.3",
        "max_h": "4.45in",
        "float_spec": "p",
        "leg_fs": r"\fontsize{7.0pt}{8.9pt}\selectfont",
    },
    14: {
        "file": "analysis/outputs/fig14_suite_m8d_empirical_26job_coacervate_and_epitope_md.png",
        "anchor_heading": "#### 4.4.3",
        "max_h": "5.15in",
        "float_spec": "p",
        "leg_fs": r"\fontsize{6.8pt}{8.6pt}\selectfont",
    },
    15: {
        "file": "analysis/outputs/fig10_appalachian_teff_transect.png",
        "anchor_heading": "## Appendix A.",
        "max_h": "4.05in",
        "float_spec": "p",
        "leg_fs": r"\fontsize{6.9pt}{8.8pt}\selectfont",
    },
}

# Table column geometry configs: (use_landscape, col_ratios, font_pt, leading_pt, tabcolsep_pt, use_longtable)
TABLE_LAYOUTS = {
    1:  (False, [0.18, 0.24, 0.58], 7.7, 9.8, 4.8, True),
    2:  (False, [0.22, 0.09, 0.09, 0.12, 0.18, 0.30], 7.4, 9.4, 4.0, False),
    3:  (False, [0.27, 0.08, 0.13, 0.11, 0.09, 0.32], 7.4, 9.4, 4.0, True),
    4:  (True,  [0.18, 0.14, 0.07, 0.09, 0.08, 0.08, 0.07, 0.29], 7.8, 9.9, 4.2, False),
    5:  (False, [0.04, 0.17, 0.21, 0.28, 0.30], 7.2, 9.2, 4.0, True),
    "5B": (True, [0.16, 0.30, 0.28, 0.26], 7.5, 9.6, 4.0, True),
    6:  (True,  [0.11, 0.16, 0.07, 0.10, 0.11, 0.07, 0.10, 0.28], 7.5, 9.5, 3.8, True),
    7:  (False, [0.18, 0.21, 0.08, 0.09, 0.09, 0.09, 0.26], 7.2, 9.2, 3.8, False),
    8:  (True,  [0.17, 0.11, 0.05, 0.08, 0.11, 0.08, 0.13, 0.27], 7.0, 8.9, 3.2, True),
    9:  (True,  [0.22, 0.13, 0.12, 0.12, 0.09, 0.14, 0.18], 7.2, 9.2, 3.4, True),
    10: (False, [0.04, 0.15, 0.21, 0.24, 0.26, 0.10], 7.2, 9.2, 3.8, True),
    11: (True,  [0.16, 0.21, 0.07, 0.08, 0.11, 0.08, 0.08, 0.21], 7.6, 9.7, 4.0, False),
    12: (True,  [0.16, 0.18, 0.14, 0.15, 0.14, 0.23], 7.1, 9.1, 3.5, True),
    13: (True,  [0.15, 0.11, 0.08, 0.07, 0.09, 0.12, 0.14, 0.24], 7.1, 9.1, 3.4, True),
    14: (True,  [0.17, 0.16, 0.21, 0.19, 0.27], 7.3, 9.3, 3.8, True),
    15: (True,  [0.15, 0.11, 0.10, 0.11, 0.12, 0.12, 0.07, 0.22], 7.6, 9.7, 4.0, False),
}


def escape_tex_text(s: str) -> str:
    repl = [
        ("\\", r"\textbackslash{}"),
        ("{", r"\{"),
        ("}", r"\}"),
        ("$", r"\$"),
        ("&", r"\&"),
        ("%", r"\%"),
        ("#", r"\#"),
        ("_", r"\_"),
        ("^", r"\textasciicircum{}"),
        ("~", r"\textasciitilde{}"),
    ]
    for k, v in repl:
        s = s.replace(k, v)
    return s


def md_inline_to_tex(text: str, link_xrefs: bool = True, is_ref: bool = False) -> str:
    """Convert inline Markdown + LaTeX math ($...$) cleanly to XeLaTeX."""
    ph = {}

    def put(val: str) -> str:
        k = f"ZZZPH{len(ph)}ZZZ"
        ph[k] = val
        return k

    # 1. Protect inline $...$ math spans first so * and _ inside math are untouched
    def repl_math(m):
        inner = m.group(1)
        # Ensure Unicode math inside $...$ is safe
        math_uni = {
            "–": r"\text{--}",
            "−": "-",
            "°": r"^\circ ",
            "±": r"\pm ",
            "×": r"\times ",
            "→": r"\to ",
            "↔": r"\leftrightarrow ",
            "≤": r"\le ",
            "≥": r"\ge ",
            "≈": r"\approx ",
            "Å": r"\text{\AA}",
            "µ": r"\mu ",
            "α": r"\alpha ",
            "β": r"\beta ",
            "δ": r"\delta ",
            "Δ": r"\Delta ",
        }
        for k, v in math_uni.items():
            inner = inner.replace(k, v)
        return put("$" + inner + "$")

    text = re.sub(r"(?<!\$)\$(?!\$)(.+?)(?<!\$)\$(?!\$)", repl_math, text)

    # 2. Protect inline `code` (escape TeX + safe Unicode + allow line-breaks on _ and / in narrow table cols)
    def repl_code(m):
        c = escape_tex_text(m.group(1))
        code_uni = {
            "°": r"\textdegree{}",
            "±": r"$\pm$",
            "µ": r"$\mu$",
            "×": r"$\times$",
            "→": r"$\to$",
            "↔": r"$\leftrightarrow$",
            "−": r"$-$",
            "≈": r"$\approx$",
            "≤": r"$\le$",
            "≥": r"$\ge$",
            "Δ": r"$\Delta$",
            "α": r"$\alpha$",
            "β": r"$\beta$",
            "δ": r"$\delta$",
            "⁰": r"\textsuperscript{0}",
            "¹": r"\textsuperscript{1}",
            "²": r"\textsuperscript{2}",
            "⁴": r"\textsuperscript{4}",
            "⁶": r"\textsuperscript{6}",
            "⁸": r"\textsuperscript{8}",
            "⁺": r"\textsuperscript{+}",
            "⁻": r"\textsuperscript{$-$}",
            "₂": r"\textsubscript{2}",
            "′": r"$'$",
            "–": "--",
            "—": "---",
        }
        for k, v in code_uni.items():
            c = c.replace(k, v)
        c = c.replace(r"\_", r"\_\allowbreak{}").replace("/", r"/\allowbreak{}")
        return put(r"\texttt{" + c + "}")

    text = re.sub(r"`([^`]+)`", repl_code, text)

    # 3. Protect bare URLs, DOIs, and PMIDs
    def repl_url(m):
        url = m.group(0).rstrip(".,;)")
        trail = m.group(0)[len(url):]
        disp = url.replace("https://", "").replace("http://", "")
        return put(f"\\href{{{url}}}{{\\nolinkurl{{{escape_tex_text(disp)}}}}}") + trail

    text = re.sub(r"https?://\S+", repl_url, text)

    def repl_doi(m):
        doi = m.group(1).rstrip(".,;)")
        trail = m.group(1)[len(doi):]
        return put(f"\\href{{https://doi.org/{doi}}}{{\\nolinkurl{{doi:{escape_tex_text(doi)}}}}}") + trail

    text = re.sub(r"doi:(10\.\S+)", repl_doi, text)

    if is_ref:
        def repl_pmid(m):
            pmid = m.group(1)
            return put(f"\\href{{https://pubmed.ncbi.nlm.nih.gov/{pmid}/}}{{PMID:~{pmid}}}")

        text = re.sub(r"PMID:\s*(\d+)", repl_pmid, text)

    # 4. Handle bold/italic markdown cleanly BEFORE escaping TeX specials
    # Use sentinel markers so nested *italic* inside **bold** (e.g., ***TRPM8* GoF**) works cleanly!
    def apply_emphasis(s: str) -> str:
        # Handle **...** allowing single *...* inside (including ***word* rest**)
        out = []
        i = 0
        n = len(s)
        while i < n:
            if s.startswith("**", i):
                # Find matching closing **
                end = s.find("**", i + 2)
                if end != -1:
                    inner = s[i + 2 : end]
                    out.append(put(r"\textbf{" + format_plain_and_italics(inner, link_xrefs) + "}"))
                    i = end + 2
                    continue
            out.append(s[i])
            i += 1
        return format_plain_and_italics("".join(out), link_xrefs)

    def format_plain_and_italics(seg: str, do_xrefs: bool) -> str:
        # Replace *...* italics (not touching spaces around *)
        parts = []
        pos = 0
        for m in re.finditer(r"(?<!\*)\*(?!\s)([^*\n]+?)(?<!\s)\*(?!\*)", seg):
            parts.append(escape_and_unicode(seg[pos : m.start()], do_xrefs))
            parts.append(r"\textit{" + escape_and_unicode(m.group(1), do_xrefs) + "}")
            pos = m.end()
        parts.append(escape_and_unicode(seg[pos:], do_xrefs))
        return "".join(parts)

    def escape_and_unicode(chunk: str, do_xrefs: bool) -> str:
        s = escape_tex_text(chunk)
        uni = {
            "°": r"\textdegree{}",
            "±": r"$\pm$",
            "µ": r"$\mu$",
            "×": r"$\times$",
            "→": r"$\to$",
            "↔": r"$\leftrightarrow$",
            "−": r"$-$",
            "≈": r"$\approx$",
            "≤": r"$\le$",
            "≥": r"$\ge$",
            "Δ": r"$\Delta$",
            "α": r"$\alpha$",
            "β": r"$\beta$",
            "δ": r"$\delta$",
            "⁰": r"\textsuperscript{0}",
            "¹": r"\textsuperscript{1}",
            "²": r"\textsuperscript{2}",
            "⁴": r"\textsuperscript{4}",
            "⁶": r"\textsuperscript{6}",
            "⁸": r"\textsuperscript{8}",
            "⁺": r"\textsuperscript{+}",
            "⁻": r"\textsuperscript{$-$}",
            "₂": r"\textsubscript{2}",
            "′": r"$'$",
            "–": "--",
            "—": "---",
        }
        for k, v in uni.items():
            s = s.replace(k, v)
        if do_xrefs:
            # Clickable internal cross-references to Figures 1..15 and Tables 1..15
            s = re.sub(
                r"\b(Figures?\s+)(1[0-5]|[1-9])([A-H](?:--[A-H])?)?\b",
                lambda m: f"\\hyperref[fig:{m.group(2)}]{{{m.group(1)}{m.group(2)}{m.group(3) or ''}}}",
                s,
            )
            s = re.sub(
                r"\b(Tables?\s+)(1[0-5]|[1-9][A-Z]?)\b",
                lambda m: f"\\hyperref[tab:{m.group(2)}]{{{m.group(1)}{m.group(2)}}}",
                s,
            )
        return s

    result = apply_emphasis(text)

    # Restore placeholders (iterate until nested placeholders fully resolved)
    for _ in range(4):
        changed = False
        for k, v in ph.items():
            if k in result:
                result = result.replace(k, v)
                changed = True
        if not changed:
            break

    return result


def format_display_math_tex(raw_eq: str) -> str:
    r"""Convert a $$... \qquad (N)$$ markdown equation line into crisp centered LaTeX."""
    inner = raw_eq.strip()
    if inner.startswith("$$") and inner.endswith("$$"):
        inner = inner[2:-2].strip()

    tag = None
    m_tag = re.search(r"\\qquad\s*\(([^)]+)\)\s*$", inner)
    if m_tag:
        tag = m_tag.group(1).strip()
        # Strip \text{...} wrapper inside tag if present
        tag = re.sub(r"^\\text\{([^}]+)\}$", r"\1", tag)
        inner = inner[: m_tag.start()].strip()

    # Split very long two-part display equations onto 2 balanced lines inside gather* / aligned so ZERO overfull!
    if tag in ("7", "8", "A1", "A2", "A3") and r", \qquad " in inner:
        parts = [p.strip() for p in inner.split(r", \qquad ")]
        if tag == "A1" and len(parts) == 3:
            body = parts[0] + r", \qquad " + parts[1] + r", \\" + "\n" + parts[2]
        else:
            body = (r", \\" + "\n").join(parts)
        return (
            "\\begin{equation*}\n"
            "\\begin{aligned}\n"
            f"{body}\n"
            "\\end{aligned}\n"
            f"\\tag{{{tag}}}\n"
            "\\end{equation*}"
        )

    if tag:
        return f"\\begin{{equation*}}\n{inner}\n\\tag{{{tag}}}\n\\end{{equation*}}"
    return f"\\begin{{equation*}}\n{inner}\n\\end{{equation*}}"


def split_md_table_row(line: str) -> list:
    """Split a Markdown table row on | while respecting $...$ inline math and \\| escapes."""
    s = line.strip()
    if s.startswith("|"):
        s = s[1:]
    if s.endswith("|"):
        s = s[:-1]
    cells = []
    buf = []
    in_math = False
    i = 0
    while i < len(s):
        ch = s[i]
        if ch == "\\" and i + 1 < len(s) and s[i + 1] == "|":
            buf.append("|")
            i += 2
            continue
        if ch == "$":
            in_math = not in_math
            buf.append(ch)
        elif ch == "|" and not in_math:
            cells.append("".join(buf).strip())
            buf = []
        else:
            buf.append(ch)
        i += 1
    cells.append("".join(buf).strip())
    return cells


def parse_markdown(md_text: str) -> dict:
    """Parse docs/manuscript_biorxiv_v2.md into structured blocks."""
    lines = md_text.splitlines()
    title = ""
    meta = {}
    blocks = []  # ordered list of typed blocks
    figure_legends = {}
    references = []

    i = 0
    n = len(lines)
    in_fig_legends = False
    in_references = False

    while i < n:
        ln = lines[i]
        s = ln.strip()

        if not s or s == "---":
            i += 1
            continue

        # Title
        if s.startswith("# ") and not title:
            title = s[2:].strip()
            i += 1
            continue

        # Frontmatter metadata lines before Significance Statement
        if not blocks and s.startswith("**") and ":**" in s:
            m = re.match(r"^\*\*([^*]+):\*\*\s*(.*)$", s)
            if m:
                meta[m.group(1).strip().lower()] = m.group(2).strip()
                i += 1
                continue

        # Headings
        m_h = re.match(r"^(#{2,4})\s+(.*)$", s)
        if m_h:
            lvl = len(m_h.group(1))
            htext = m_h.group(2).strip()
            if htext.startswith("6. Figure Legends"):
                in_fig_legends = True
                in_references = False
                blocks.append({"type": "figure_index_placeholder", "heading": htext})
                i += 1
                continue
            elif htext == "References":
                in_fig_legends = False
                in_references = True
                i += 1
                continue
            else:
                in_fig_legends = False
                in_references = False
                blocks.append({"type": "heading", "level": lvl, "text": htext, "raw_prefix": m_h.group(1) + " " + htext})
                i += 1
                continue

        # Figure Legends section
        if in_fig_legends:
            m_fl = re.match(r"^-\s+\*\*Figure\s+(\d+)\.\s*(.+?)\*\*\s*(.*)$", s)
            if m_fl:
                fnum = int(m_fl.group(1))
                ftitle = m_fl.group(2).strip().rstrip(".")
                fleg = m_fl.group(3).strip()
                figure_legends[fnum] = {"num": fnum, "title": ftitle, "legend": fleg}
            i += 1
            continue

        # References section
        if in_references:
            if s.startswith("- "):
                references.append(s[2:].strip())
            i += 1
            continue

        # Inline Markdown figure tag ![Figure N...](...) -> emit inline figure marker
        m_img = re.match(r"^!\[Figure\s+(\d+)\b[^\]]*\]\([^)]+\)$", s)
        if m_img:
            blocks.append({"type": "inline_figure", "num": int(m_img.group(1))})
            i += 1
            continue

        # Display equation
        if s.startswith("$$") and s.endswith("$$"):
            blocks.append({"type": "equation", "raw": s})
            i += 1
            continue

        # Table block: **Table N.** (or **Table 5B.**) Caption followed by markdown table
        m_tc = re.match(r"^\*\*Table\s+(\d+[A-Z]?)\.\*\*\s*(.*)$", s)
        if m_tc:
            raw_tnum = m_tc.group(1)
            tnum = int(raw_tnum) if raw_tnum.isdigit() else raw_tnum
            tcap = m_tc.group(2).strip()
            j = i + 1
            while j < n and not lines[j].strip():
                j += 1
            if j < n and lines[j].strip().startswith("|"):
                hdr = split_md_table_row(lines[j])
                j += 2  # skip separator row
                rows = []
                while j < n and lines[j].strip().startswith("|"):
                    row = split_md_table_row(lines[j])
                    rows.append(row)
                    j += 1
                blocks.append({"type": "table", "num": tnum, "caption": tcap, "headers": hdr, "rows": rows})
                i = j
                continue

        # Ordered list (top-level 1. ... 2. ...)
        if re.match(r"^\d+\.\s+", s):
            items = []
            while i < n and re.match(r"^\d+\.\s+", lines[i].strip()):
                items.append(re.sub(r"^\d+\.\s+", "", lines[i].strip()))
                i += 1
            blocks.append({"type": "olist", "items": items})
            continue

        # Unordered list (- ...), potentially containing indented numbered sub-items (  1. ...)
        if s.startswith("- "):
            items = []
            while i < n and lines[i].strip().startswith("- "):
                item_text = lines[i].strip()[2:].strip()
                subitems = []
                i += 1
                while i < n and re.match(r"^\s{2,}\d+\.\s+", lines[i]):
                    subitems.append(re.sub(r"^\s+\d+\.\s+", "", lines[i]).strip())
                    i += 1
                items.append({"text": item_text, "subitems": subitems})
            blocks.append({"type": "ulist", "items": items})
            continue

        # Regular paragraph
        blocks.append({"type": "paragraph", "text": s})
        i += 1

    return {
        "title": title,
        "meta": meta,
        "blocks": blocks,
        "figures": figure_legends,
        "references": references,
    }


def render_table_tex(tb: dict) -> str:
    tnum = tb["num"]
    use_land, ratios, fpt, lpt, tsep, use_lt = TABLE_LAYOUTS[tnum]
    total_w = 9.50 if use_land else 7.06  # inches
    ncols = len(tb["headers"])
    assert len(ratios) == ncols, f"Table {tnum}: {len(ratios)} ratios vs {ncols} cols"

    # Compute exact p{...in} widths subtracting horizontal tabcolsep padding
    pad_in = (2 * ncols * tsep) / 72.27
    usable_in = total_w - pad_in - 0.04
    colspecs = "".join(f">{{\\raggedright\\arraybackslash}}p{{{usable_in * r:.3f}in}}" for r in ratios)

    cap_tex = md_inline_to_tex(tb["caption"], link_xrefs=True)
    hdr_tex = " & ".join(
        f"\\textbf{{\\color{{white}}{md_inline_to_tex(h, link_xrefs=False)}}}" for h in tb["headers"]
    )

    lines = []
    if use_land:
        lines.append(r"\begin{landscape}")

    if use_lt:
        lines.append(r"\vspace{4pt}")
        lines.append(f"{{\\sffamily\\fontsize{{{fpt}pt}}{{{lpt}pt}}\\selectfont")
        lines.append(r"\renewcommand{\arraystretch}{1.24}")
        lines.append(f"\\setlength{{\\tabcolsep}}{{{tsep}pt}}")
        lines.append(f"\\begin{{longtable}}{{@{{}}{colspecs}@{{}}}}")
        lines.append(
            f"\\multicolumn{{{ncols}}}{{@{{}}p{{\\linewidth}}@{{}}}}{{\\phantomsection\\label{{tab:{tnum}}}"
            f"{{\\sffamily\\fontsize{{8.8pt}}{{11pt}}\\selectfont\\bfseries\\color{{brandDark}}Table {tnum}.}} "
            f"{{\\sffamily\\fontsize{{8.1pt}}{{10.4pt}}\\selectfont\\color{{inkMuted}}{cap_tex}}}}} \\\\[5pt]"
        )
        lines.append(r"\toprule")
        lines.append(r"\rowcolor{brandDark} " + hdr_tex + r" \\")
        lines.append(r"\midrule")
        lines.append(r"\endfirsthead")
        lines.append(
            f"\\multicolumn{{{ncols}}}{{@{{}}l}}{{\\sffamily\\fontsize{{8.2pt}}{{10pt}}\\selectfont\\bfseries\\color{{brandDark}}Table {tnum} (continued)}} \\\\[3pt]"
        )
        lines.append(r"\toprule")
        lines.append(r"\rowcolor{brandDark} " + hdr_tex + r" \\")
        lines.append(r"\midrule")
        lines.append(r"\endhead")
        lines.append(r"\midrule")
        lines.append(f"\\multicolumn{{{ncols}}}{{r@{{}}}}{{\\sffamily\\scriptsize\\itshape\\color{{inkMuted}}Continued on next page}} \\\\")
        lines.append(r"\endfoot")
        lines.append(r"\bottomrule")
        lines.append(r"\endlastfoot")
        for ridx, row in enumerate(tb["rows"]):
            bg = r"\rowcolor{brandSoft} " if ridx % 2 == 1 else ""
            cells = " & ".join(md_inline_to_tex(c, link_xrefs=True) for c in row)
            lines.append(bg + cells + r" \\")
        lines.append(r"\end{longtable}}")
        lines.append(r"\vspace{2pt}")
    else:
        env_opts = "" if use_land else "[htbp]"
        if not use_land:
            lines.append(f"\\begin{{table}}{env_opts}")
            lines.append(r"\centering")
        else:
            lines.append(r"\vspace*{\fill}\begin{center}")
        lines.append(f"\\phantomsection\\label{{tab:{tnum}}}")
        lines.append(r"\begin{minipage}{\linewidth}")
        lines.append(
            f"{{\\sffamily\\fontsize{{8.8pt}}{{11pt}}\\selectfont\\bfseries\\color{{brandDark}}Table {tnum}.}} "
            f"{{\\sffamily\\fontsize{{8.1pt}}{{10.4pt}}\\selectfont\\color{{inkMuted}}{cap_tex}}}\\par\\vspace{{5pt}}"
        )
        lines.append(f"{{\\sffamily\\fontsize{{{fpt}pt}}{{{lpt}pt}}\\selectfont")
        lines.append(r"\renewcommand{\arraystretch}{1.24}")
        lines.append(f"\\setlength{{\\tabcolsep}}{{{tsep}pt}}")
        lines.append(f"\\begin{{tabular}}{{@{{}}{colspecs}@{{}}}}")
        lines.append(r"\toprule")
        lines.append(r"\rowcolor{brandDark} " + hdr_tex + r" \\")
        lines.append(r"\midrule")
        for ridx, row in enumerate(tb["rows"]):
            bg = r"\rowcolor{brandSoft} " if ridx % 2 == 1 else ""
            cells = " & ".join(md_inline_to_tex(c, link_xrefs=True) for c in row)
            lines.append(bg + cells + r" \\")
        lines.append(r"\bottomrule")
        lines.append(r"\end{tabular}}")
        lines.append(r"\end{minipage}")
        if not use_land:
            lines.append(r"\end{table}")
        else:
            lines.append(r"\end{center}\vspace*{\fill}")

    if use_land:
        lines.append(r"\end{landscape}")
    return "\n".join(lines)


def render_figure_tex(fnum: int, fig_info: dict) -> str:
    cfg = FIGURE_MAP[fnum]
    img_abs = (ROOT / cfg["file"]).resolve()
    assert img_abs.exists(), f"Missing TRPM8 figure image: {img_abs}"
    ftitle = md_inline_to_tex(fig_info["title"], link_xrefs=False)
    fleg = md_inline_to_tex(fig_info["legend"], link_xrefs=True)
    return f"""\\begin{{figure}}[{cfg['float_spec']}]
\\centering
\\phantomsection\\label{{fig:{fnum}}}
\\begin{{tcolorbox}}[
  enhanced,
  colback=white,
  colframe=brandBorder,
  boxrule=0.6pt,
  arc=3pt,
  left=7pt, right=7pt, top=7pt, bottom=7pt,
  width=\\textwidth
]
\\begin{{center}}
\\includegraphics[width=\\linewidth,height={cfg['max_h']},keepaspectratio]{{{img_abs.as_posix()}}}
\\end{{center}}
\\vspace{{3pt}}
{{\\color{{brandBorder}}\\hrule height 0.5pt}}
\\vspace{{5pt}}
{{\\sffamily\\fontsize{{8.6pt}}{{10.8pt}}\\selectfont\\bfseries\\color{{brandDark}}Figure {fnum}. {ftitle}.}}\\par\\vspace{{2.5pt}}
{{\\sffamily{cfg['leg_fs']}\\color{{inkBody}}{fleg}}}
\\end{{tcolorbox}}
\\end{{figure}}"""


def build_latex(parsed: dict) -> str:
    title = parsed["title"]
    meta = parsed["meta"]
    blocks = parsed["blocks"]
    figures = parsed["figures"]
    references = parsed["references"]

    # Extract Significance Statement and Abstract paragraphs to place in framed masthead boxes
    sig_paras = []
    abs_paras = []
    body_blocks = []
    mode = None
    for b in blocks:
        if b["type"] == "heading" and b["text"] == "Significance Statement":
            mode = "sig"
            continue
        elif b["type"] == "heading" and b["text"] == "Abstract":
            mode = "abs"
            continue
        elif b["type"] == "heading":
            mode = "body"
            body_blocks.append(b)
            continue

        if mode == "sig" and b["type"] == "paragraph":
            sig_paras.append(b["text"])
        elif mode == "abs" and b["type"] == "paragraph":
            abs_paras.append(b["text"])
        else:
            body_blocks.append(b)

    # Determine which figures are already emitted via explicit inline_figure blocks vs. section-end anchors
    inline_fig_nums = {b["num"] for b in body_blocks if b["type"] == "inline_figure"}
    anchor_to_figs = {}
    for fnum, cfg in FIGURE_MAP.items():
        if fnum not in inline_fig_nums:
            anchor_to_figs.setdefault(cfg["anchor_heading"], []).append(fnum)

    kw_tex = md_inline_to_tex(meta.get("keywords", ""), link_xrefs=False)
    sig_tex = "\n\n".join(md_inline_to_tex(p, link_xrefs=False) for p in sig_paras)
    abs_tex = "\n\n".join(md_inline_to_tex(p, link_xrefs=False) for p in abs_paras)

    preamble = f"""%!TEX program = xelatex
\\documentclass[10pt,letterpaper]{{article}}

\\usepackage[
  letterpaper,
  left=0.72in,
  right=0.72in,
  top=0.80in,
  bottom=0.78in,
  headheight=20pt,
  headsep=14pt,
  footskip=22pt
]{{geometry}}

\\usepackage{{fontspec}}
\\usepackage{{unicode-math}}
\\defaultfontfeatures{{Ligatures=TeX}}
\\setmainfont{{TeX Gyre Pagella}}
\\setmathfont{{TeX Gyre Pagella Math}}
\\IfFontExistsTF{{Inter}}{{\\setsansfont[Scale=MatchLowercase]{{Inter}}}}{{\\setsansfont[Scale=MatchLowercase]{{TeX Gyre Heros}}}}
\\IfFontExistsTF{{DejaVu Sans Mono}}{{\\setmonofont[Scale=0.84]{{DejaVu Sans Mono}}}}{{\\setmonofont[Scale=0.84]{{Consolas}}}}

\\usepackage[protrusion=true]{{microtype}}
\\usepackage{{setspace}}
\\setstretch{{1.17}}
\\setlength{{\\parskip}}{{4.2pt}}
\\setlength{{\\parindent}}{{0pt}}
\\widowpenalty=10000
\\clubpenalty=10000
\\emergencystretch=2.2em

\\usepackage[table]{{xcolor}}
\\definecolor{{brandDark}}{{HTML}}{{0B3350}}
\\definecolor{{brandAccent}}{{HTML}}{{0369A1}}
\\definecolor{{brandCyan}}{{HTML}}{{0284C7}}
\\definecolor{{brandSoft}}{{HTML}}{{EEF6FB}}
\\definecolor{{brandTint}}{{HTML}}{{DCEEF9}}
\\definecolor{{brandBorder}}{{HTML}}{{BDD6E8}}
\\definecolor{{inkBody}}{{HTML}}{{18222B}}
\\definecolor{{inkMuted}}{{HTML}}{{4A5E6D}}

\\usepackage{{amsmath}}
\\usepackage{{graphicx}}
\\usepackage{{booktabs}}
\\usepackage{{longtable}}
\\usepackage{{tabularx}}
\\usepackage{{pdflscape}}
\\usepackage{{array}}
\\usepackage{{multicol}}
\\usepackage{{enumitem}}
\\usepackage{{needspace}}
\\usepackage{{placeins}}
\\usepackage{{lastpage}}
\\usepackage[most]{{tcolorbox}}
\\usepackage{{titlesec}}
\\usepackage{{fancyhdr}}
\\usepackage{{xurl}}
\\usepackage[
  colorlinks=true,
  linkcolor=brandAccent,
  citecolor=brandAccent,
  urlcolor=brandAccent,
  pdftitle={{{escape_tex_text(title)}}},
  pdfauthor={{Matthew S. Yorek, M.S.}},
  pdfsubject={{Computational Biophysics Preprint - Typeset Edition with Inline Figures}}
]{{hyperref}}

\\titleformat{{\\section}}
  {{\\needspace{{5\\baselineskip}}\\raggedright\\sffamily\\fontsize{{12.8pt}}{{15.8pt}}\\selectfont\\bfseries\\color{{brandDark}}}}
  {{}}{{0pt}}{{}}[\\vspace{{-4pt}}{{\\color{{brandBorder}}\\rule{{\\textwidth}}{{0.75pt}}}}]
\\titlespacing*{{\\section}}{{0pt}}{{15pt}}{{7pt}}

\\titleformat{{\\subsection}}
  {{\\needspace{{4\\baselineskip}}\\raggedright\\sffamily\\fontsize{{10.5pt}}{{13.4pt}}\\selectfont\\bfseries\\color{{brandAccent}}}}
  {{}}{{0pt}}{{}}
\\titlespacing*{{\\subsection}}{{0pt}}{{11pt}}{{4pt}}

\\titleformat{{\\subsubsection}}
  {{\\needspace{{3\\baselineskip}}\\raggedright\\sffamily\\fontsize{{9.6pt}}{{12.4pt}}\\selectfont\\bfseries\\color{{brandDark}}}}
  {{}}{{0pt}}{{}}
\\titlespacing*{{\\subsubsection}}{{0pt}}{{8pt}}{{3pt}}

\\pagestyle{{fancy}}
\\fancyhf{{}}
\\renewcommand{{\\headrulewidth}}{{0.4pt}}
\\renewcommand{{\\headrule}}{{\\hbox to\\headwidth{{\\color{{brandBorder}}\\leaders\\hrule height \\headrulewidth\\hfill}}}}
\\fancyhead[L]{{\\sffamily\\fontsize{{7.6pt}}{{9pt}}\\selectfont\\bfseries\\color{{brandAccent}}ELECTRO-METABOLIC OSCILLATOR MODEL OF TRPM8 OSMOSENSATION}}
\\fancyhead[R]{{\\sffamily\\fontsize{{7.6pt}}{{9pt}}\\selectfont\\color{{inkMuted}}TYPESET EDITION (INLINE FIGURES) $\\cdot$ YOREK (2026)}}
\\fancyfoot[L]{{\\sffamily\\fontsize{{7.6pt}}{{9pt}}\\selectfont\\color{{inkMuted}}Open Preprint (CC BY 4.0) $\\cdot$ \\href{{https://yorekms.github.io/trpm8-osmo-cold/}}{{Interactive 5-ODE Simulator \\& Portal}}}}
\\fancyfoot[R]{{\\sffamily\\fontsize{{7.6pt}}{{9pt}}\\selectfont\\bfseries\\color{{brandDark}}Page \\thepage\\ of \\pageref{{LastPage}}}}

\\fancypagestyle{{firstpage}}{{
  \\fancyhf{{}}
  \\renewcommand{{\\headrulewidth}}{{0pt}}
  \\fancyfoot[L]{{\\sffamily\\fontsize{{7.6pt}}{{9pt}}\\selectfont\\color{{inkMuted}}Open Access (CC BY 4.0) $\\cdot$ \\href{{https://yorekms.github.io/trpm8-osmo-cold/}}{{yorekms.github.io/trpm8-osmo-cold}}}}
  \\fancyfoot[R]{{\\sffamily\\fontsize{{7.6pt}}{{9pt}}\\selectfont\\bfseries\\color{{brandDark}}Page \\thepage\\ of \\pageref{{LastPage}}}}
}}

\\color{{inkBody}}
\\begin{{document}}
\\thispagestyle{{firstpage}}

% --- JOURNAL MASTHEAD ---
\\vspace*{{-14pt}}
{{\\color{{brandAccent}}\\rule{{\\textwidth}}{{2.4pt}}}}\\par\\vspace{{5pt}}
{{\\sffamily\\fontsize{{7.9pt}}{{10pt}}\\selectfont
  \\textbf{{\\color{{brandAccent}}ORIGINAL RESEARCH ARTICLE}}
  \\quad\\textcolor{{brandBorder}}{{|}}\\quad
  \\textcolor{{inkMuted}}{{COMPUTATIONAL BIOPHYSICS \\& THEORETICAL NEUROSCIENCE}}
  \\hfill
  \\textbf{{\\color{{brandDark}}TYPESET EDITION (INLINE FIGURES)}}
}}\\par\\vspace{{9pt}}

{{\\raggedright\\sffamily\\fontsize{{16.8pt}}{{21.2pt}}\\selectfont\\bfseries\\color{{brandDark}}
  {escape_tex_text(title)}\\par}}\\vspace{{7pt}}

{{\\sffamily\\fontsize{{10.8pt}}{{13.4pt}}\\selectfont\\bfseries\\color{{inkBody}}
  Matthew S. Yorek, M.S.\\textsuperscript{{1,*}}
}}\\par\\vspace{{2pt}}

{{\\raggedright\\sffamily\\fontsize{{8.3pt}}{{11.0pt}}\\selectfont\\color{{inkMuted}}
  \\textsuperscript{{1}}Department of Anesthesiology, University of Virginia, Charlottesville, VA, USA\\par\\vspace{{1.5pt}}
  \\textbf{{*Correspondence:}} \\href{{mailto:yorekms@gmail.com}}{{yorekms@gmail.com}}
  \\quad$\\cdot$\\quad
  \\textbf{{ORCID:}} \\href{{https://orcid.org/0000-0002-4737-9367}}{{0000-0002-4737-9367}}
  \\quad$\\cdot$\\quad
  \\textbf{{Target Category:}} bioRxiv -- Neuroscience / Biophysics\\par\\vspace{{1.5pt}}
  \\textbf{{Interactive 5-ODE Portal:}} \\href{{https://yorekms.github.io/trpm8-osmo-cold/}}{{yorekms.github.io/trpm8-osmo-cold}}
  \\quad$\\cdot$\\quad
  \\textbf{{Source Code:}} \\href{{https://github.com/yorekms/trpm8-osmo-cold}}{{github.com/yorekms/trpm8-osmo-cold}}\\par
}}\\vspace{{8pt}}

% --- SIGNIFICANCE STATEMENT BOX ---
\\begin{{tcolorbox}}[
  enhanced,
  colback=brandSoft,
  colframe=brandBorder,
  borderline west={{3pt}}{{0pt}}{{brandCyan}},
  boxrule=0.5pt,
  arc=3pt,
  left=10pt, right=10pt, top=7pt, bottom=7pt
]
{{\\sffamily\\fontsize{{9.6pt}}{{12pt}}\\selectfont\\bfseries\\color{{brandDark}}Significance Statement}}\\par\\vspace{{3pt}}
{{\\fontsize{{8.9pt}}{{11.9pt}}\\selectfont {sig_tex}}}
\\end{{tcolorbox}}
\\vspace{{5pt}}

% --- ABSTRACT BOX ---
\\begin{{tcolorbox}}[
  enhanced,
  breakable,
  colback=white,
  colframe=brandBorder,
  borderline west={{3pt}}{{0pt}}{{brandDark}},
  boxrule=0.5pt,
  arc=3pt,
  left=10pt, right=10pt, top=7pt, bottom=7pt
]
{{\\sffamily\\fontsize{{9.8pt}}{{12.2pt}}\\selectfont\\bfseries\\color{{brandDark}}Abstract}}\\par\\vspace{{3.5pt}}
{{\\fontsize{{8.9pt}}{{12.0pt}}\\selectfont {abs_tex}\\par\\vspace{{5pt}}
  {{\\color{{brandBorder}}\\hrule height 0.4pt}}\\vspace{{3.5pt}}
  {{\\sffamily\\fontsize{{7.8pt}}{{10.2pt}}\\selectfont\\color{{inkMuted}}\\textbf{{\\color{{brandDark}}Keywords:}} {kw_tex}.}}
}}
\\end{{tcolorbox}}
\\vspace{{4pt}}
"""

    parts = [preamble]
    pending_figs = []
    pending_level = None

    def flush_pending_fig():
        nonlocal pending_figs, pending_level
        if pending_figs:
            for fn in pending_figs:
                if fn in figures:
                    parts.append(render_figure_tex(fn, figures[fn]))
            pending_figs = []
            pending_level = None

    for b in body_blocks:
        btype = b["type"]

        if btype == "heading":
            lvl = b["level"]
            # Flush pending inline figure(s) before leaving their section
            if pending_figs and lvl <= pending_level:
                flush_pending_fig()
            htex = md_inline_to_tex(b["text"], link_xrefs=False)
            # Strip math/formatting for clean PDF bookmark string
            bookmark = re.sub(r"\$[^$]+\$", "", b["text"])
            bookmark = escape_tex_text(bookmark.replace("*", "").replace("`", "").strip())
            if lvl == 2:
                if b["text"].startswith(("5. Declarations", "Appendix A.")):
                    parts.append(r"\FloatBarrier")
                if b["text"].startswith("Appendix A."):
                    parts.append(r"\clearpage")
                parts.append(f"\\section*{{{htex}}}")
                parts.append(f"\\addcontentsline{{toc}}{{section}}{{{bookmark}}}")
            elif lvl == 3:
                parts.append(f"\\subsection*{{{htex}}}")
                parts.append(f"\\addcontentsline{{toc}}{{subsection}}{{{bookmark}}}")
            else:
                parts.append(f"\\subsubsection*{{{htex}}}")
                parts.append(f"\\addcontentsline{{toc}}{{subsubsection}}{{{bookmark}}}")

            # Check if this heading anchors one or more section-end inline figures
            for prefix, fnums in anchor_to_figs.items():
                if b["raw_prefix"].startswith(prefix):
                    pending_figs.extend(fnums)
                    pending_level = lvl
                    break

        elif btype == "inline_figure":
            fn = b["num"]
            if fn in figures:
                parts.append(render_figure_tex(fn, figures[fn]))

        elif btype == "figure_index_placeholder":
            flush_pending_fig()
            parts.append(r"\FloatBarrier")
            parts.append(r"\section*{6. Index of Inline Figures}")
            parts.append(r"\addcontentsline{toc}{section}{6. Index of Inline Figures}")
            parts.append(
                r"{\sffamily\fontsize{8.5pt}{11.2pt}\selectfont\color{inkMuted}"
                f"All {len(figures)} publication figures and their complete legends are embedded inline within the relevant narrative sections of this typeset edition. Click any entry below to jump directly to the figure plate.}}\\par\\vspace{{4pt}}"
            )
            parts.append(r"{\sffamily\fontsize{8.2pt}{10.8pt}\selectfont\begin{itemize}[leftmargin=1.4em,itemsep=2.5pt,topsep=2pt]")
            for fn in sorted(figures.keys()):
                ft = md_inline_to_tex(figures[fn]["title"], link_xrefs=False)
                parts.append(f"  \\item \\hyperref[fig:{fn}]{{\\textbf{{Figure {fn}.}} {ft}}} (page~\\pageref{{fig:{fn}}})")
            parts.append(r"\end{itemize}}")

        elif btype == "paragraph":
            parts.append(md_inline_to_tex(b["text"], link_xrefs=True))

        elif btype == "equation":
            parts.append(format_display_math_tex(b["raw"]))

        elif btype == "table":
            parts.append(render_table_tex(b))

        elif btype == "olist":
            parts.append(r"\begin{enumerate}[leftmargin=1.65em,itemsep=3pt,topsep=3pt]")
            for it in b["items"]:
                parts.append("  \\item " + md_inline_to_tex(it, link_xrefs=True))
            parts.append(r"\end{enumerate}")

        elif btype == "ulist":
            parts.append(r"\begin{itemize}[leftmargin=1.35em,itemsep=3pt,topsep=3pt]")
            for it in b["items"]:
                item_tex = md_inline_to_tex(it["text"], link_xrefs=True)
                if it["subitems"]:
                    sub_lines = [r"\begin{enumerate}[leftmargin=1.5em,itemsep=2.5pt,topsep=2pt]"]
                    for si in it["subitems"]:
                        sub_lines.append("    \\item " + md_inline_to_tex(si, link_xrefs=True))
                    sub_lines.append(r"  \end{enumerate}")
                    parts.append("  \\item " + item_tex + "\n  " + "\n  ".join(sub_lines))
                else:
                    parts.append("  \\item " + item_tex)
            parts.append(r"\end{itemize}")

    # Flush Figure 10 at end of Appendix A
    flush_pending_fig()

    # References (258 peer-reviewed studies in crisp 2-column hanging indent)
    parts.append(r"\clearpage")
    parts.append(f"\\section*{{References ({len(references)} Peer-Reviewed Studies)}}")
    parts.append(r"\addcontentsline{toc}{section}{References}")
    parts.append(r"\setlength{\columnsep}{15pt}")
    parts.append(r"\setlength{\columnseprule}{0.35pt}")
    parts.append(r"\def\columnseprulecolor{\color{brandBorder}}")
    parts.append(r"\begin{multicols}{2}")
    parts.append(r"{\fontsize{7.4pt}{9.5pt}\selectfont\raggedright\interlinepenalty=10000")
    parts.append(r"\begin{list}{}{\setlength{\leftmargin}{1.15em}\setlength{\itemindent}{-1.15em}\setlength{\itemsep}{2.2pt}\setlength{\parsep}{0pt}\setlength{\topsep}{0pt}}")
    for ref in references:
        parts.append("  \\item " + md_inline_to_tex(ref, link_xrefs=False, is_ref=True))
    parts.append(r"\end{list}}")
    parts.append(r"\end{multicols}")
    parts.append(r"\end{document}")

    return "\n\n".join(parts)


def build_web_json(parsed: dict) -> dict:
    """Produce a lightweight JSON structure for the browser Inline Figures tab."""
    inline_fig_nums = {b["num"] for b in parsed["blocks"] if b["type"] == "inline_figure"}
    figs = {}
    for fnum, cfg in FIGURE_MAP.items():
        if fnum in parsed["figures"]:
            figs[str(fnum)] = {
                "num": fnum,
                "image": cfg["file"],
                "anchor_heading": cfg["anchor_heading"],
                "inline": fnum in inline_fig_nums,
                "title": parsed["figures"][fnum]["title"],
                "legend": parsed["figures"][fnum]["legend"],
            }
    return {
        "title": parsed["title"],
        "meta": parsed["meta"],
        "blocks": parsed["blocks"],
        "figures": figs,
        "references": parsed["references"],
    }


def compile_pdf():
    build_dir = ROOT / "docs" / "_build_trpm8"
    build_dir.mkdir(parents=True, exist_ok=True)
    for run in (1, 2):
        cmd = [
            "xelatex",
            "-interaction=nonstopmode",
            "-halt-on-error",
            f"-output-directory={build_dir.as_posix()}",
            OUT_TEX.as_posix(),
        ]
        res = subprocess.run(cmd, capture_output=True, text=True)
        if res.returncode != 0:
            print(f"XeLaTeX failed on pass {run}!")
            print(res.stdout[-3500:])
            print(res.stderr[-1500:])
            raise SystemExit(1)
        print(f"XeLaTeX pass {run} succeeded.")

    built_pdf = build_dir / "trpm8_typeset.pdf"
    shutil.copy2(built_pdf, OUT_PDF)
    print(f"Copied typeset PDF -> {OUT_PDF} ({OUT_PDF.stat().st_size / 1024:.1f} KB)")

    log_text = (build_dir / "trpm8_typeset.log").read_text(errors="ignore")
    overfull = re.findall(r"Overfull \\hbox.*", log_text)
    print(f"Overfull hbox warnings: {len(overfull)}")
    for w in overfull[:15]:
        print(" ", w)
    if shutil.which("pdfinfo"):
        info = subprocess.check_output(["pdfinfo", OUT_PDF.as_posix()], text=True)
        for ln in info.splitlines():
            if ln.startswith(("Pages:", "File size:", "Page size:")):
                print(" ", ln)
    else:
        m_pg = re.findall(r"Output written on .*?\((\d+)\s+pages", log_text)
        if m_pg:
            print(f"  Pages: {m_pg[-1]}")


def main():
    md_text = MD_PATH.read_text(encoding="utf-8")
    parsed = parse_markdown(md_text)
    print(
        f"Parsed TRPM8 markdown: {len(parsed['blocks'])} blocks, "
        f"{len(parsed['figures'])} figures, {len(parsed['references'])} references"
    )
    assert len(parsed["figures"]) == len(FIGURE_MAP), (
        f"Expected {len(FIGURE_MAP)} figures, got {len(parsed['figures'])}"
    )
    assert len(parsed["references"]) >= 258, f"Expected >=258 references, got {len(parsed['references'])}"

    tex = build_latex(parsed)
    OUT_TEX.write_text(tex, encoding="utf-8")
    print(f"Wrote {OUT_TEX} ({len(tex):,} chars)")

    web_data = build_web_json(parsed)
    OUT_WEB_JSON.write_text(json.dumps(web_data, ensure_ascii=False, separators=(",", ":")), encoding="utf-8")
    print(f"Wrote {OUT_WEB_JSON} ({OUT_WEB_JSON.stat().st_size / 1024:.1f} KB)")

    compile_pdf()


if __name__ == "__main__":
    main()
