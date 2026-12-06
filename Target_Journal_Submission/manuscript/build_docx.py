"""Convert Final_Manuscript.md into a Frontiers-style DOCX.
Frontiers author guidelines: single-spaced, page and line numbers, up to 5 heading levels, tables at the end in
editable form, figure captions at the end, figures 300 dpi (also uploaded individually), 5-8 keywords."""
import os, re, glob, json
import pypandoc
import pandas as pd
from docx import Document
from docx.shared import Pt, Mm, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_BREAK
from docx.oxml.ns import qn
from docx.oxml import OxmlElement

HERE = os.path.dirname(os.path.abspath(__file__)); TS = os.path.dirname(HERE)
TAB, FIG = os.path.join(TS, "tables"), os.path.join(TS, "figures")
MAIN_TABLES = [("Table1_datasets", "Table 1. Datasets, group structure defining the new-group scenario, and traits."),
               ("Table2_summary", "Table 2. Performance of 90% prediction intervals under random and new-group cross-validation, pooled over the five datasets (medians over configurations of repeat-averaged metrics; width and interval score in phenotypic-SD units; groups under-covered = share of held-out groups with coverage more than 0.10 below nominal)."),
               ("Table3_tests_main", "Table 3. Paired comparisons of RACP with the standard interval methods under new-group shift (two-sided Wilcoxon signed-rank tests over configurations; Holm-adjusted within metric). Negative differences favour RACP for coverage error and interval score. GBLUP-Gaussian and CQR were compared on the 17 GBLUP configurations only."),
               ("Table5_ablation", "Table 4. Ablation of RACP components (medians over 68 configurations per scenario)."),
               ("Table5_decision_summary", "Table 5. Conformal selection of candidates predicted to exceed the 75th percentile of training phenotypes (Benjamini–Hochberg, target FDR 0.20; GBLUP; means over repeats and configurations)."),
               ("Table8_efficiency", "Table 6. Computational cost of the interval methods for one outer split (single CPU thread; mean of three repeats).")]
SUPP_TABLES = [("TableS1_coverage_vs_nominal", "Supplementary Table S1. Coverage of 90% intervals relative to nominal by scenario and method (one-sample Wilcoxon tests against 0.90)."),
               ("TableS2_alpha_sensitivity", "Supplementary Table S2. Coverage and width at nominal levels 0.95, 0.90 and 0.80."),
               ("TableS3_soy_full_check", "Supplementary Table S3. Check on the full SoyNAM population (all lines; GBLUP)."),
               ("Table3_by_predictor", "Supplementary Table S4. Results by point predictor."),
               ("Table2_main_results", "Supplementary Table S5. Results by scenario, dataset and method."),
               ("Table4_statistical_tests", "Supplementary Table S6. All paired comparisons of RACP with competitors and ablations (Wilcoxon signed-rank; Holm-adjusted within metric and scenario)."),
               ("Table6_robustness", "Supplementary Table S7. Robustness analyses (GBLUP, primary trait, new-group scenario)."),
               ("Table7_decision_analysis", "Supplementary Table S8. Conformal selection results by dataset.")]
FIGS = json.load(open(os.path.join(HERE, "figure_captions.json"))) if os.path.exists(os.path.join(HERE, "figure_captions.json")) else []


def add_line_numbers(doc):
    for s in doc.sections:
        ln = OxmlElement("w:lnNumType"); ln.set(qn("w:countBy"), "1"); ln.set(qn("w:restart"), "continuous"); ln.set(qn("w:distance"), "283")
        s._sectPr.append(ln)


def add_page_numbers(doc):
    for s in doc.sections:
        p = s.footer.paragraphs[0] if s.footer.paragraphs else s.footer.add_paragraph()
        p.alignment = WD_ALIGN_PARAGRAPH.CENTER
        r = p.add_run(); f1 = OxmlElement("w:fldChar"); f1.set(qn("w:fldCharType"), "begin")
        it = OxmlElement("w:instrText"); it.set(qn("xml:space"), "preserve"); it.text = "PAGE"
        f2 = OxmlElement("w:fldChar"); f2.set(qn("w:fldCharType"), "end")
        r._r.append(f1); r._r.append(it); r._r.append(f2)


def style(doc):
    for name in ("Normal", "Body Text", "First Paragraph", "Compact", "Bibliography", "Abstract"):
        try:
            st = doc.styles[name]
        except KeyError:
            continue
        st.font.name = "Times New Roman"; st.font.size = Pt(12)
        st.element.rPr.rFonts.set(qn("w:eastAsia"), "Times New Roman")
        pf = st.paragraph_format; pf.line_spacing = 1.0; pf.space_after = Pt(6)
    for lvl, size in ((1, 12), (2, 12), (3, 12), (4, 12)):
        try:
            st = doc.styles[f"Heading {lvl}"]
        except KeyError:
            continue
        st.font.name = "Times New Roman"; st.font.size = Pt(size); st.font.bold = True; st.font.italic = lvl >= 3
        st.font.color.rgb = RGBColor(0, 0, 0)
        st.element.rPr.rFonts.set(qn("w:eastAsia"), "Times New Roman")
    for name in ("Title",):
        try:
            st = doc.styles[name]; st.font.name = "Times New Roman"; st.font.size = Pt(16); st.font.bold = True; st.font.color.rgb = RGBColor(0, 0, 0)
        except KeyError:
            pass
    for s in doc.sections:
        s.page_width, s.page_height = Mm(210), Mm(297)
        s.left_margin = s.right_margin = Mm(25); s.top_margin = s.bottom_margin = Mm(25)


def set_borders(t):
    from docx.oxml import OxmlElement
    from docx.oxml.ns import qn
    tblPr = t._tbl.tblPr; b = OxmlElement("w:tblBorders")
    for e in ("top", "left", "bottom", "right", "insideH", "insideV"):
        el = OxmlElement(f"w:{e}"); el.set(qn("w:val"), "single"); el.set(qn("w:sz"), "4"); el.set(qn("w:color"), "808080"); b.append(el)
    tblPr.append(b)


def add_table(doc, csv, caption, max_rows=80):
    df = pd.read_csv(csv)
    doc.add_paragraph().add_run(caption).bold = True
    if len(df) > max_rows:
        df = df.head(max_rows)
    t = doc.add_table(rows=1, cols=len(df.columns)); set_borders(t)
    for j, c in enumerate(df.columns):
        cell = t.rows[0].cells[j]; cell.text = ""; run = cell.paragraphs[0].add_run(str(c)); run.bold = True; run.font.size = Pt(8)
    for row in df.itertuples(index=False):
        cells = t.add_row().cells
        for j, v in enumerate(row):
            if isinstance(v, float):
                v = "" if pd.isna(v) else (f"{v:.4f}" if abs(v) < 0.001 and v != 0 else f"{v:.3f}")
            cells[j].text = ""; r = cells[j].paragraphs[0].add_run(str(v)); r.font.size = Pt(7.5)
    doc.add_paragraph()


def main(md="Final_Manuscript.md", out="Final_Manuscript.docx"):
    tmp = os.path.join(HERE, "_pandoc.docx")
    pypandoc.convert_file(os.path.join(HERE, md), "docx", format="markdown+tex_math_dollars+pipe_tables",
                          outputfile=tmp, extra_args=["--number-sections", f"--resource-path={TS}"])
    doc = Document(tmp)
    style(doc)
    # tables (editable) at the end
    doc.add_paragraph().add_run().add_break(WD_BREAK.PAGE)
    h = doc.add_paragraph("Tables"); h.style = doc.styles["Heading 1"]
    for name, cap in MAIN_TABLES:
        p = os.path.join(TAB, name + ".csv")
        if os.path.exists(p):
            add_table(doc, p, cap)
    # figure captions + embedded figures at the end
    doc.add_paragraph().add_run().add_break(WD_BREAK.PAGE)
    h = doc.add_paragraph("Figure captions"); h.style = doc.styles["Heading 1"]
    for f in [f for f in FIGS if not f["label"].startswith("Supplementary")]:
        para = doc.add_paragraph(); r = para.add_run(f["label"] + " "); r.bold = True; para.add_run(f["caption"])
        img = os.path.join(FIG, f["file"] + ".png")
        if os.path.exists(img):
            doc.add_picture(img, width=Mm(170 if f.get("width", 180) > 100 else 85))
    add_line_numbers(doc); add_page_numbers(doc)
    doc.save(os.path.join(HERE, out)); os.remove(tmp)
    print("wrote", out)


def supplementary(out="Supplementary_Material.docx"):
    """Supplementary tables S1-S8, figures S1-S2, pre-registered design and deviations."""
    D = os.path.join(TS, "supplementary", "design")
    md = ["# Supplementary Material {.unnumbered}", "",
          "Prediction intervals for genomic selection fail on new families and genetic groups: diagnosis and group-aware conformal calibration on five crop datasets", "",
          "Contents: Supplementary Tables S1–S8, Supplementary Figures S1–S2, the research design recorded before the experiments (Supplementary Text S1) and the list of deviations from it (Supplementary Text S2).", ""]
    for lab, f in (("Supplementary Text S1. Research design recorded before the experiments", "research_design.md"),
                   ("Supplementary Text S2. Deviations from the recorded design", "deviations.md")):
        body = open(os.path.join(D, f)).read()
        body = "\n".join(("#" + l if l.startswith("#") else l) for l in body.splitlines())  # demote headings
        md += [f"# {lab} {{.unnumbered}}", "", body, ""]
    tmpmd = os.path.join(HERE, "_supp.md"); open(tmpmd, "w").write("\n".join(md))
    tmp = os.path.join(HERE, "_supp.docx")
    pypandoc.convert_file(tmpmd, "docx", format="markdown+tex_math_dollars+pipe_tables", outputfile=tmp)
    doc = Document(tmp); style(doc)
    doc.add_paragraph().add_run().add_break(WD_BREAK.PAGE)
    h = doc.add_paragraph("Supplementary Tables"); h.style = doc.styles["Heading 1"]
    for name, cap in SUPP_TABLES:
        p = os.path.join(TAB, name + ".csv")
        if os.path.exists(p):
            add_table(doc, p, cap, max_rows=400)
    doc.add_paragraph().add_run().add_break(WD_BREAK.PAGE)
    h = doc.add_paragraph("Supplementary Figures"); h.style = doc.styles["Heading 1"]
    for f in [f for f in FIGS if f["label"].startswith("Supplementary")]:
        img = os.path.join(FIG, f["file"] + ".png")
        if os.path.exists(img): doc.add_picture(img, width=Mm(160))
        para = doc.add_paragraph(); r = para.add_run(f["label"] + " "); r.bold = True; para.add_run(f["caption"])
    add_page_numbers(doc)
    doc.save(os.path.join(HERE, out)); os.remove(tmp); os.remove(tmpmd)
    print("wrote", out)


if __name__ == "__main__":
    main()
    supplementary()
