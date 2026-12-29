#!/usr/bin/env python3
"""A mock Nucleic Acids Research layout of the matched supplement, to sit beside build_nar.py's main text.

Reads the cleaned supplement .docx, pulls its embedded figures out in document order, and renders HTML
through Chromium. Supplements run single column, which is the journal's own habit and keeps the 30 figures
legible. This imitates the journal's look. It is not their submission template, and nothing here is a
submission-ready file."""
import sys, os, html, re, tempfile, subprocess
from pathlib import Path
import docx
from docx.oxml.ns import qn
from docx.table import Table
from docx.text.paragraph import Paragraph

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT/"paper/manuscript"
SRC = OUT/"TWINKLE_supplement_matched_clean.docx"
WORK = Path(os.environ.get("TWINKLE_BUILD_DIR") or Path(tempfile.gettempdir())/"twinkle_nar_build")/"supp"
WORK.mkdir(parents=True, exist_ok=True)
EMU_MM = 36000
MAXW = 168.0            # text width of A4 at these margins, with a little air

d = docx.Document(SRC)
body = d.element.body

def esc(s): return html.escape(s)
def rich(s):
    s = esc(s)
    s = re.sub(r"([ACGT]{12,})", r'<span class="seq">\1</span>', s)   # same guard as the main text
    return s

_n = [0]
def images_of(p_el):
    """every picture in this paragraph, as (file written to WORK, display width in mm).

    The width comes from the drawing's own wp:extent, so a figure the author sized small in Word
    stays small here instead of being blown up to the full text width."""
    found = []
    for dr in p_el.findall('.//'+qn('w:drawing')):
        blip = dr.find('.//'+qn('a:blip'))
        if blip is None: continue
        rid = blip.get(qn('r:embed'))
        if not rid: continue
        part = d.part.related_parts[rid]
        _n[0] += 1
        name = f"s{_n[0]:03d}{Path(part.partname).suffix or '.png'}"
        (WORK/name).write_bytes(part.blob)
        ext_el = dr.find('.//'+qn('wp:extent'))
        w = int(ext_el.get("cx"))/EMU_MM if ext_el is not None and ext_el.get("cx") else MAXW
        found.append((name, min(w, MAXW)))
    return found

def table_html(t):
    rows = []
    for j, r in enumerate(t.rows):
        tag = "th" if j == 0 else "td"
        rows.append("<tr>"+"".join(f"<{tag}>{esc(c.text.strip())}</{tag}>" for c in r.cells)+"</tr>")
    return "<table>"+"".join(rows)+"</table>"

# ---------- walk the document, pairing each picture with the legend that follows it
items = []
for e in body.iterchildren():
    if e.tag == qn("w:p"):
        p = Paragraph(e, d); t = p.text.strip(); pics = images_of(e)
        if pics: items.append(("img", pics))
        if t: items.append(("p", (p.style.name, t)))
    elif e.tag == qn("w:tbl"):
        items.append(("table", Table(e, d)))

out, i, title, subtitle = [], 0, "", ""
while i < len(items):
    kind, v = items[i]
    if kind == "img":
        cap = ""
        if i+1 < len(items) and items[i+1][0] == "p" and re.match(r"Supplementary Figure S\d+\.", items[i+1][1][1]):
            cap = items[i+1][1][1]; i += 1
        pics = "".join(f'<img src="{n}" style="width:{w:.1f}mm">' for n, w in v)
        m = re.match(r"(Supplementary Figure S\d+\.)(.*)", cap, re.S)
        head, rest = (m.group(1), m.group(2)) if m else ("", cap)
        out.append(f'<figure>{pics}<figcaption><b>{esc(head)}</b>{esc(rest)}</figcaption></figure>')
    elif kind == "table":
        out.append(table_html(v))
    else:
        style, t = v
        if style.startswith("Heading 1") and not title: title = t
        elif not subtitle and style.startswith("First Paragraph") and title and not out: subtitle = t
        elif style.startswith("Heading 1"): out.append(f'<h1 class="sec">{esc(t)}</h1>')
        elif style.startswith("Heading 2"): out.append(f'<h2>{esc(t)}</h2>')
        elif re.match(r"Supplementary Table S\d+\.", t):
            m = re.match(r"(Supplementary Table S\d+\.)(.*)", t, re.S)
            out.append(f'<p class="tabtitle"><b>{esc(m.group(1))}</b>{esc(m.group(2))}</p>')
        else:
            out.append(f"<p>{rich(t)}</p>")
    i += 1

CSS = """
@page { size: A4; margin: 15mm 14mm 14mm; }
body { font: 8.8pt/1.38 "Liberation Serif","DejaVu Serif",serif; color: #111; margin: 0; }
.head { border-bottom: .6pt solid #999; padding-bottom: 2.5mm; margin-bottom: 4mm; }
h1 { font-size: 15pt; text-align: center; margin: 2mm 6mm 2mm; color: #0d2a4a; }
.sub { text-align: center; font-size: 9.4pt; font-style: italic; color: #333; margin: 0 6mm 1mm; }
h1.sec { font-size: 11pt; text-transform: uppercase; letter-spacing: .5pt; text-align: left; margin: 7mm 0 2mm; color: #0d2a4a; break-after: avoid; }
h2 { font-size: 9.6pt; text-transform: uppercase; letter-spacing: .5pt; margin: 5mm 0 1.5mm; color: #0d2a4a; break-after: avoid; }
p { margin: 0 0 1.8mm; text-align: justify; overflow-wrap: break-word; }
h2 + p, h1 + p, figure + p, table + p { text-indent: 0; }
.seq { font-family: "Liberation Mono","DejaVu Sans Mono",monospace; font-size: 7.9pt; word-break: break-all; }
figure { margin: 4mm 0 5mm; break-inside: avoid; text-align: center; page-break-inside: avoid; }
figure img { max-width: 100%; height: auto; }
figcaption { font-size: 7.8pt; text-align: justify; margin-top: 1.6mm; line-height: 1.32; }
table { border-collapse: collapse; width: 100%; font-size: 7.8pt; margin: 1mm 0 4mm; break-inside: avoid; }
th, td { border-top: .5pt solid #444; border-bottom: .5pt solid #444; padding: 1mm 1.8mm; text-align: left; vertical-align: top; }
th { background: #f2f5f8; font-weight: bold; }
td:first-child, th:first-child { font-weight: 600; }
.tabtitle { font-size: 8.2pt; text-indent: 0; margin: 4mm 0 .8mm; text-align: left; }
.note { font-size: 7.4pt; color: #666; border-top: .5pt solid #ccc; margin-top: 6mm; padding-top: 2mm; text-align: left; }
"""

HTML = f"""<!doctype html><meta charset="utf-8"><title>{esc(title)}</title><style>{CSS}</style>
<div class="head"><h1>{esc(title)}</h1><p class="sub">{esc(subtitle)}</p></div>
{''.join(out)}
<p class="note">Mock layout in the style of Nucleic Acids Research, generated from the matched supplement.
Not the journal's template and not a submission file.</p>"""
(WORK/"nar_supp.html").write_text(HTML)

JS = '''const { chromium } = require("playwright");
(async () => {
  const b = await chromium.launch(); const p = await b.newPage();
  await p.goto("file://HTMLPATH"); await p.emulateMedia({ media: "print" });
  await p.pdf({ path: "PDFPATH", format: "A4", printBackground: true, displayHeaderFooter: true,
    margin: { top: "15mm", bottom: "14mm", left: "14mm", right: "14mm" },
    headerTemplate: `<div style="font:7pt 'Liberation Serif',serif;width:100%;padding:0 14mm;color:#444;display:flex;justify-content:space-between;"><span>Nucleic Acids Research — Supplementary information</span><span>Urbano <i>et al.</i></span></div>`,
    footerTemplate: `<div style="font:7pt 'Liberation Serif',serif;width:100%;text-align:center;color:#444;"><span>S<span class="pageNumber"></span></span></div>` });
  await b.close();
})();'''
pdfout = OUT/"TWINKLE_supplement_NAR_mock.pdf"
(WORK/"render.js").write_text(JS.replace("HTMLPATH", str(WORK/"nar_supp.html")).replace("PDFPATH", str(pdfout)))
subprocess.run(["node", str(WORK/"render.js")], check=True)
print(pdfout, len(out), "blocks,", sum(1 for k, _ in items if k == "img"), "figures,", sum(1 for k, _ in items if k == "table"), "tables")
