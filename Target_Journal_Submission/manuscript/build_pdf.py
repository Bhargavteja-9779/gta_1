"""Build a reading PDF of the manuscript: pandoc (HTML5 + MathML) -> headless Chromium (Playwright).

The DOCX (build_docx.py) is the submission file; this PDF is a convenience copy with identical text, tables and figures.
"""
import os, json, base64
import pandas as pd
import pypandoc
import subprocess

HERE = os.path.dirname(os.path.abspath(__file__))
TS = os.path.dirname(HERE)
TAB, FIG = os.path.join(TS, "tables"), os.path.join(TS, "figures")
import sys; sys.path.insert(0, HERE)
from build_docx import MAIN_TABLES, FIGS  # noqa: E402

CSS = """
body{font-family:'Times New Roman',Times,serif;font-size:11pt;line-height:1.35;max-width:170mm;margin:auto;color:#111}
h1{font-size:14pt;margin-top:18pt} h2{font-size:12pt} h1.title{font-size:16pt;text-align:center}
table{border-collapse:collapse;font-size:7.5pt;margin:6pt 0 14pt 0;width:100%;page-break-inside:auto}
td,th{border:0.5pt solid #888;padding:2pt 3pt;vertical-align:top} th{background:#f2f2f2}
figure{margin:10pt 0;page-break-inside:avoid} img{max-width:100%}
.cap{font-size:9.5pt} math{font-size:105%}
header#title-block-header{text-align:center}
"""


def table_html(name, cap):
    df = pd.read_csv(os.path.join(TAB, name + ".csv"))
    for c in df.columns:
        if pd.api.types.is_float_dtype(df[c]):
            df[c] = df[c].map(lambda v: "" if pd.isna(v) else f"{v:.3f}")
    return f"<p class='cap'><b>{cap}</b></p>" + df.to_html(index=False, escape=True, border=0)


def main():
    md = open(os.path.join(HERE, "Final_Manuscript.md")).read()
    body = pypandoc.convert_text(md, "html5", format="markdown+tex_math_dollars+pipe_tables", extra_args=["--mathml", "--number-sections", "--standalone",
                                 "--metadata", "pagetitle=Manuscript"])
    extra = ["<h1>Tables</h1>"]
    for name, cap in MAIN_TABLES:
        if os.path.exists(os.path.join(TAB, name + ".csv")):
            extra.append(table_html(name, cap))
    extra.append("<h1>Figures</h1>")
    for f in [f for f in FIGS if not f["label"].startswith("Supplementary")]:
        p = os.path.join(FIG, f["file"] + ".png")
        if os.path.exists(p):
            b64 = base64.b64encode(open(p, "rb").read()).decode()
            extra.append(f"<figure><img src='data:image/png;base64,{b64}'/><figcaption class='cap'><b>{f['label']}</b> {f['caption']}</figcaption></figure>")
    html = body.replace("</head>", f"<style>{CSS}</style></head>").replace("</body>", "\n".join(extra) + "</body>")
    hp = os.path.join(HERE, "_manuscript.html"); open(hp, "w").write(html)
    js = os.path.join(HERE, "_print.js")
    open(js, "w").write("""const { chromium } = require('playwright');
(async () => { const b = await chromium.launch(); const p = await b.newPage();
await p.goto('file://' + process.argv[2]); await p.waitForTimeout(500);
await p.pdf({ path: process.argv[3], format: 'A4', margin: { top: '20mm', bottom: '20mm', left: '18mm', right: '18mm' },
  displayHeaderFooter: true, headerTemplate: '<span></span>',
  footerTemplate: "<div style='font-size:8pt;width:100%;text-align:center'><span class='pageNumber'></span></div>" });
await b.close(); })();""")
    env = dict(os.environ, NODE_PATH="/opt/node-tools/node_modules")
    subprocess.run(["node", js, hp, os.path.join(HERE, "Final_Manuscript.pdf")], check=True, env=env)
    os.remove(js)
    os.remove(hp)
    print("wrote Final_Manuscript.pdf")


if __name__ == "__main__":
    main()
