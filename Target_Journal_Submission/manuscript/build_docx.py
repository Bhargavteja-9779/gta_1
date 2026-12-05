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
MAIN_TABLES = [("Table1_datasets", "Table 1. Datasets, group structure defining the shift scenario, and traits."),
               ("Table2_main_results", "Table 2. Interval performance by scenario, dataset and method (α = 0.10). Values are medians over configurations (traits × point predictors) of repeat-averaged metrics; width and interval score in phenotypic-SD units."),
               ("Table4_statistical_tests", "Table 3. Paired comparisons of RACP with each competitor and ablation across configurations (two-sided Wilcoxon signed-rank tests; Holm-adjusted within metric and scenario)."),
               ("Table5_ablation", "Table 4. Ablation of RACP components (medians over configurations)."),
               ("Table7_decision_analysis", "Table 5. Selection of candidates exceeding the training 75th percentile with conformal p-values and Benjamini–Hochberg at q = 0.20 (GBLUP; mean over repeats).")]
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


def add_table(doc, csv, caption, max_rows=80):
    df = pd.read_csv(csv)
    doc.add_paragraph().add_run(caption).bold = True
    if len(df) > max_rows:
        df = df.head(max_rows)
    t = doc.add_table(rows=1, cols=len(df.columns)); t.style = "Table Grid"
    for j, c in enumerate(df.columns):
        cell = t.rows[0].cells[j]; cell.text = ""; run = cell.paragraphs[0].add_run(str(c)); run.bold = True; run.font.size = Pt(8)
    for row in df.itertuples(index=False):
        cells = t.add_row().cells
        for j, v in enumerate(row):
            if isinstance(v, float):
                v = "" if pd.isna(v) else (f"{v:.4f}" if abs(v) < 0.001 and v != 0 else f"{v:.3f}")
            cells[j].text = ""; r = cells[j].paragraphs[0].add_run(str(v)); r.font.size = Pt(8)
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
    for f in FIGS:
        para = doc.add_paragraph(); r = para.add_run(f["label"] + " "); r.bold = True; para.add_run(f["caption"])
        img = os.path.join(FIG, f["file"] + ".png")
        if os.path.exists(img):
            doc.add_picture(img, width=Mm(170 if f.get("width", 180) > 100 else 85))
    add_line_numbers(doc); add_page_numbers(doc)
    doc.save(os.path.join(HERE, out)); os.remove(tmp)
    print("wrote", out)


if __name__ == "__main__":
    main()
