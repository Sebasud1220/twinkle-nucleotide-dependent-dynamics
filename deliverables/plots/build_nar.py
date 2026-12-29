#!/usr/bin/env python3
"""A mock Nucleic Acids Research layout of the reorganized manuscript: two columns, running heads, figures in place.

Reads the tracked .docx, takes the accepted view of every edit, and renders HTML through Chromium.
This imitates the journal's look. It is not their submission template, and nothing here is a submission-ready file."""
import sys, os, html, re, shutil, tempfile; from pathlib import Path
import docx; from docx.oxml.ns import qn
from docx.table import Table; from docx.text.paragraph import Paragraph
ROOT = Path(__file__).resolve().parents[2]; FIG = ROOT/"paper/figures"; OUT = ROOT/"paper/manuscript"
SRC = OUT/"TWINKLE_manuscript_reorganized.docx"; WORK = Path(os.environ.get("TWINKLE_BUILD_DIR") or Path(tempfile.gettempdir())/"twinkle_nar_build"); WORK.mkdir(parents=True, exist_ok=True)
FIGS = {1: "Fig1_constructs_assays", 2: "Fig2_nucleotide_extent_speed", 3: "Fig3_hydrolysis_vs_unwinding", 4: "Fig4_constructs_unwinding",
        5: "Fig5_constructs_hydrolysis", 6: "Fig6_assembly_binding", 7: "Fig7_pocket", 8: "../../figures/variants/Fig_variants",
        9: "../../figures/variants/Fig_dcap", 10: "Fig8_model"}
WIDE = set(FIGS)   # every main figure is multi-panel and spans both columns.
                   # A single-column figure needs aspect ratio < 1.4 or it renders too small to read.
def deleted(p): 
    r = p.find(qn("w:pPr"))
    return r is not None and r.find(qn("w:rPr")) is not None and r.find(qn("w:rPr")).find(qn("w:del")) is not None
def text_of(p):
    """the accepted view: insertions kept, deletions dropped"""
    out = []
    for r in p.iter(qn("w:r")):
        if any(a.tag == qn("w:del") for a in r.iterancestors()): continue
        out += [t.text or "" for t in r.findall(qn("w:t"))]
    return "".join(out).strip()
def esc(s): return html.escape(s)
def rich(s):
    s = esc(s)
    s = re.sub(r"\(Figure (\d+)([A-K,–\- ]*)\)", lambda m: f"(Figure {m.group(1)}{m.group(2)})", s)
    s = re.sub(r"([ACGT]{12,})", r'<span class="seq">\1</span>', s)   # long nucleotide runs carry no break points of their own
    return s
d = docx.Document(SRC); body = d.element.body
items = []                                        # (kind, payload)
for e in body.iterchildren():
    if e.tag == qn("w:p"):
        if deleted(e): continue
        p = Paragraph(e, d); t = text_of(e)
        if not t: continue
        items.append((p.style.name, t))
    elif e.tag == qn("w:tbl"):
        items.append(("table", Table(e, d)))
# ---------- split the document
legends, flow, refs, i = {}, [], [], 0
while i < len(items):
    k, v = items[i]
    if k != "table" and v.startswith("Figure ") and re.match(r"Figure \d+\.", v): legends[int(re.match(r"Figure (\d+)\.", v).group(1))] = v
    elif k != "table" and v == "Figure legends": pass
    elif k != "table" and v == "References": flow.append(("H2", v)); refs = [x[1] for x in items[i+1:] if x[0] != "table"]; break
    else: flow.append((k, v))
    i += 1
def table_html(t):
    rows = []
    for j, r in enumerate(t.rows):
        tag = "th" if j == 0 else "td"
        rows.append("<tr>"+"".join(f"<{tag}>{esc(c.text.strip())}</{tag}>" for c in r.cells)+"</tr>")
    return "<table>"+"".join(rows)+"</table>"
def figure_html(n):
    f = FIG/f"{FIGS[n]}.png"; src = WORK/f"fig{n}.png"; shutil.copy(f, src)
    leg = legends.get(n, "")
    m = re.match(r"(Figure \d+\.)(.*)", leg, re.S); head, rest = (m.group(1), m.group(2)) if m else ("", leg)
    cls = "fig wide" if n in WIDE else "fig"
    return f'<figure class="{cls}"><img src="{src.name}"><figcaption><b>{esc(head)}</b>{esc(rest)}</figcaption></figure>'
# ---------- place each figure after the paragraph that first cites it
# Methods forward-reference Figures 4, 5 and 6 long before the reader meets them, so a citation
# there does not place the figure; the first citation in any other section does.
NOPLACE = {"materials and methods"}
def cites(v, n): return bool(re.search(rf"Figure {n}(?![0-9])", v)) and not v.startswith("Figure")
first, good, sec = {}, {}, ""
for idx, (k, v) in enumerate(flow[4:]):
    if k == "table": continue
    if k.startswith("Heading 2"): sec = v.strip().lower()
    for n in FIGS:
        if not cites(v, n): continue
        first.setdefault(n, idx)
        if sec not in NOPLACE: good.setdefault(n, idx)
AT = {}
for n in FIGS:
    t = good.get(n, first.get(n))
    if t is not None: AT.setdefault(t, []).append(n)
placed, out = set(), []
title, authors, affil, corr = flow[0][1], flow[1][1], flow[2][1], flow[3][1]
for idx, (k, v) in enumerate(flow[4:]):
    if k == "table": out.append(table_html(v)); continue
    eq = re.match(r"^(Y ?=.*?)\s*\((\d)\)$", v)
    if k.startswith("Heading 2"): out.append(f'<h2>{esc(v)}</h2>')
    elif k.startswith("Heading 3") and v.startswith("Table "):
        m = re.match(r"(Table \d+\.)(.*)", v, re.S); out.append(f'<p class="tabtitle"><b>{esc(m.group(1))}</b>{esc(m.group(2))}</p>')
    elif k.startswith("Heading 3"): out.append(f'<h3>{esc(v)}</h3>')
    elif eq: out.append(f'<p class="eq"><span>{esc(eq.group(1))}</span><span>({eq.group(2)})</span></p>')
    elif v.startswith("Keywords:"): out.append(f'<p class="kw">{esc(v)}</p>')
    else: out.append(f"<p>{rich(v)}</p>")
    for n in sorted(AT.get(idx, [])):
        if n not in placed: out.append(figure_html(n)); placed.add(n)
for n in sorted(set(FIGS)-placed): out.append(figure_html(n))
abstract = ""
for j, (k, v) in enumerate(flow[4:]):
    if k.startswith("Heading 2") and v == "Abstract": abstract = flow[4+j+1][1]; break
out = [x for x in out if "<h2>Abstract</h2>" not in x and esc(abstract) not in x]
REF = "".join(f"<li>{esc(r)}</li>" for r in refs if r and r != "References")
CSS = """
@page { size: A4; margin: 15mm 14mm 14mm; }
body { font: 8.4pt/1.33 "Liberation Serif","DejaVu Serif",serif; color: #111; margin: 0; }
.head { border-bottom: .6pt solid #999; padding-bottom: 2mm; margin-bottom: 3mm; }
h1 { font-size: 15pt; line-height: 1.22; text-align: center; margin: 2mm 6mm 3mm; color: #0d2a4a; }
.auth { text-align: center; font-size: 9.6pt; margin: 0 0 1.5mm; }
.affil, .corr { text-align: center; font-size: 8pt; font-style: italic; color: #333; margin: 0 0 .8mm; }
.abs { font-size: 8.1pt; text-align: justify; margin: 4mm 0 2mm; }
.abs b { font-variant: small-caps; letter-spacing: .4pt; }
.kw { font-size: 8.1pt; margin: 1.5mm 0 4mm; }
.cols { column-count: 2; column-gap: 6.5mm; text-align: justify; hyphens: auto; }
h2 { font-size: 9pt; text-transform: uppercase; letter-spacing: .5pt; margin: 4mm 0 1.2mm; color: #0d2a4a; break-after: avoid; }
h3 { font-size: 8.4pt; margin: 3mm 0 1mm; color: #1b5c8f; break-after: avoid; }
p { margin: 0 0 1.4mm; text-indent: 3.2mm; overflow-wrap: break-word; }
.seq { font-family: "Liberation Mono","DejaVu Sans Mono",monospace; font-size: 7.5pt; word-break: break-all; }
h2 + p, h3 + p, figure + p, table + p, .eq + p { text-indent: 0; }
.eq { display: flex; justify-content: space-between; margin: 1.6mm 0; text-indent: 0; font-style: italic; }
figure { margin: 2.5mm 0 3mm; break-inside: avoid; text-align: center; }
figure img { width: 100%; }
figcaption { font-size: 7.4pt; text-align: justify; margin-top: 1.2mm; line-height: 1.3; }
.wide { column-span: all; }
table { column-span: all; border-collapse: collapse; width: 100%; font-size: 7.4pt; margin: 1mm 0 3mm; break-inside: avoid; }
th, td { border-top: .5pt solid #444; border-bottom: .5pt solid #444; padding: .9mm 1.6mm; text-align: left; vertical-align: top; }
th { background: #f2f5f8; font-weight: bold; }
td:first-child, th:first-child { font-weight: 600; }
.tabtitle { column-span: all; font-size: 7.8pt; text-indent: 0; margin: 3mm 0 .6mm; }
ol.refs { column-count: 2; column-gap: 6.5mm; font-size: 7.3pt; padding-left: 4mm; margin: 1mm 0 0; }
ol.refs li { margin-bottom: .9mm; text-align: left; break-inside: avoid; }
.note { column-span: all; font-size: 7pt; color: #666; border-top: .5pt solid #ccc; margin-top: 4mm; padding-top: 1.5mm; text-indent: 0; }
"""
HTML = f"""<!doctype html><meta charset="utf-8"><title>{esc(title)}</title><style>{CSS}</style>
<div class="head"><h1>{esc(title)}</h1><p class="auth">{esc(authors)}</p><p class="affil">{esc(affil)}</p><p class="corr">{esc(corr)}</p>
<p class="abs"><b>Abstract&nbsp;&nbsp;</b>{esc(abstract)}</p></div>
<div class="cols">{''.join(out)}
<h2>References</h2><ol class="refs">{REF}</ol>
<p class="note">Mock layout in the style of Nucleic Acids Research, generated from the reorganized manuscript. Not the journal's template and not a submission file.</p></div>"""
(WORK/"nar.html").write_text(HTML)
JS = '''const { chromium } = require("playwright");
(async () => {
  const b = await chromium.launch(); const p = await b.newPage();
  await p.goto("file://HTMLPATH"); await p.emulateMedia({ media: "print" });
  await p.pdf({ path: "PDFPATH", format: "A4", printBackground: true, displayHeaderFooter: true,
    margin: { top: "15mm", bottom: "14mm", left: "14mm", right: "14mm" },
    headerTemplate: `<div style="font:7pt 'Liberation Serif',serif;width:100%;padding:0 14mm;color:#444;display:flex;justify-content:space-between;"><span>Nucleic Acids Research</span><span>Urbano <i>et al.</i></span></div>`,
    footerTemplate: `<div style="font:7pt 'Liberation Serif',serif;width:100%;text-align:center;color:#444;"><span class="pageNumber"></span></div>` });
  await b.close();
})();'''
pdfout = OUT/"TWINKLE_manuscript_NAR_mock.pdf"
(WORK/"render.js").write_text(JS.replace("HTMLPATH", str(WORK/"nar.html")).replace("PDFPATH", str(pdfout)))
import subprocess; subprocess.run(["node", str(WORK/"render.js")], check=True)
print(pdfout, len(out), "blocks,", len(refs), "references,", len(legends), "legends")
