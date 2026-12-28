#!/usr/bin/env python3
"""One design for every table, in the manuscript and in the supplement.

Rules at the top, under the header row and at the foot; nothing else — no vertical rules, no interior lines, no
shading. One font, black, 9 pt (smaller only where a wide table would otherwise break words mid-word), a bold
header that repeats when a table runs over a page, captions above in the same shape ("Table 3." bold, then the
title), notes below in the same smaller italic. Columns are sized to their content, with a fixed layout, because
Word and LibreOffice lay an autofit table out differently and the same table then looks like two.

Formatting only: no text is added, removed or reworded, so none of it needs a tracked change.
Used by redline.save(); run it on a .docx to restyle that file in place.
"""
import re, sys
from docx import Document
from docx.shared import Pt, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_ALIGN_VERTICAL
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.table import Table
from docx.text.paragraph import Paragraph
from docx.text.run import Run
import copy

BLACK = RGBColor(0, 0, 0)
SIZES = (9, 8.5, 8, 7.5)                 # the first size at which the widest word of every column still fits
CAPTION, NOTE = Pt(9.5), Pt(8.5)
CHAR, MARG = 0.5, 190                    # mean character width as a fraction of the size, and both cell margins
RULE, HAIR = 12, 6                       # eighths of a point: 1.5 pt at the edges, 0.75 pt under the header
CAP = re.compile(r"^((?:Supplementary\s+)?Table\s+S?\d+\s*[.:])(\s*)(.*)$", re.S)
TBLPR = ["tblStyle", "tblpPr", "tblOverlap", "bidiVisual", "tblStyleRowBandSize", "tblStyleColBandSize", "tblW",
         "jc", "tblCellSpacing", "tblInd", "tblBorders", "shd", "tblLayout", "tblCellMar", "tblLook", "tblCaption",
         "tblDescription", "tblPrChange"]                 # tblPr children must stay in this order or Word balks
TCPR = ["cnfStyle", "tcW", "gridSpan", "hMerge", "vMerge", "tcBorders", "shd", "noWrap", "tcMar", "textDirection",
        "tcFitText", "vAlign", "hideMark"]

def _live(p):
    """every run of the paragraph that carries visible text, tracked insertions included (p.runs misses those)"""
    return [Run(r, p) for r in p._p.iter(qn("w:r"))
            if r.getparent().tag != qn("w:del") and r.find(qn("w:t")) is not None]

def _text(p): return "".join(r.text for r in _live(p))

def _split(r, n):
    """cut a run in two after n characters, keeping where it sits and how it is marked up"""
    second = copy.deepcopy(r._r); r._r.addnext(second)
    tail = Run(second, r._parent)
    r.text, tail.text = r.text[:n], r.text[n:]
    return tail

def _put(parent, tag, order):
    """replace or insert a child, keeping the schema order the tag list gives"""
    old = parent.find(qn(f"w:{tag}"))
    if old is not None: parent.remove(old)
    e = OxmlElement(f"w:{tag}"); i = order.index(tag)
    for child in parent:
        name = child.tag.split("}")[1]
        if name in order and order.index(name) > i: child.addprevious(e); return e
    parent.append(e); return e

def _edge(parent, edge, sz):
    e = OxmlElement(f"w:{edge}")
    e.set(qn("w:val"), "single" if sz else "none"); e.set(qn("w:sz"), str(sz or 0))
    e.set(qn("w:space"), "0"); e.set(qn("w:color"), "000000"); parent.append(e)

def _borders(tbl):
    pr = tbl.tblPr
    b = _put(pr, "tblBorders", TBLPR)
    for edge, sz in (("top", RULE), ("left", 0), ("bottom", RULE), ("right", 0), ("insideH", 0), ("insideV", 0)):
        _edge(b, edge, sz)

def _plan(t, total):
    """the largest size at which no word has to break, and a column width for each column"""
    cols = len(t.columns)
    longest_word, longest_text = [1] * cols, [1] * cols
    for row in t.rows:
        cells = row.cells
        for j in range(min(cols, len(cells))):
            txt = cells[j].text.strip()
            longest_word[j] = max(longest_word[j], max((len(x) for x in txt.split()), default=1))
            longest_text[j] = max(longest_text[j], min(len(txt), 26))      # a long entry wraps: cap its claim
    for size in SIZES:
        ch = CHAR * size * 20
        need = [w * ch + MARG for w in longest_word]
        if sum(need) <= total: break
    want = [d * ch + MARG for d in longest_text]
    slack, extra = total - sum(need), [max(a - b, 0) for a, b in zip(want, need)]
    share = sum(extra) or 1
    w = [int(n + (slack * e / share if slack > 0 else 0)) for n, e in zip(need, extra)]
    if sum(w) > total:                                                     # still too wide: squeeze in proportion
        k = total / sum(w); w = [max(int(x * k), 400) for x in w]
    return size, w

def _widths(t, w):
    tbl = t._tbl
    tw = _put(tbl.tblPr, "tblW", TBLPR); tw.set(qn("w:w"), str(sum(w))); tw.set(qn("w:type"), "dxa")
    lay = _put(tbl.tblPr, "tblLayout", TBLPR); lay.set(qn("w:type"), "fixed")
    grid = tbl.find(qn("w:tblGrid"))
    if grid is not None:
        for gc, width in zip(grid.findall(qn("w:gridCol")), w): gc.set(qn("w:w"), str(width))
    for row in t.rows:
        for j, c in enumerate(row.cells):
            if j >= len(w): continue
            tcW = _put(c._tc.get_or_add_tcPr(), "tcW", TCPR)
            tcW.set(qn("w:type"), "dxa"); tcW.set(qn("w:w"), str(w[j]))

def _cell(c, header, font, size):
    tcPr = c._tc.get_or_add_tcPr()
    for tag in ("shd", "tcBorders"):                       # no fills, no stray cell rules
        old = tcPr.find(qn(f"w:{tag}"))
        if old is not None: tcPr.remove(old)
    if header: _edge(_put(tcPr, "tcBorders", TCPR), "bottom", HAIR)        # the one interior rule
    c.vertical_alignment = WD_ALIGN_VERTICAL.BOTTOM if header else WD_ALIGN_VERTICAL.TOP
    for p in c.paragraphs:
        p.alignment = WD_ALIGN_PARAGRAPH.LEFT
        pf = p.paragraph_format
        pf.space_before, pf.space_after, pf.left_indent, pf.first_line_indent = Pt(1.5), Pt(1.5), 0, 0
        for r in p.runs:
            for br in r._r.findall(qn("w:br")): br.getparent().remove(br)   # headers wrap by themselves
            r.font.name, r.font.size, r.font.bold, r.font.italic = font, Pt(size), header, False
            r.font.highlight_color = None; r.font.color.rgb = BLACK

def _rows(t):
    for i, row in enumerate(t.rows):
        trPr = row._tr.get_or_add_trPr()
        for tag in ("tblHeader", "cantSplit"):
            old = trPr.find(qn(f"w:{tag}"))
            if old is not None: trPr.remove(old)
        if i == 0: trPr.append(OxmlElement("w:tblHeader"))                  # repeat the header over a page break
        trPr.append(OxmlElement("w:cantSplit"))

def _caption(p, font):
    """'Table 3.' in bold, its title after it in roman, on one line above the table"""
    text = _text(p).strip()
    m = CAP.match(text)
    if not m: return False
    runs = _live(p)
    if not runs: return False
    pf = p.paragraph_format
    pf.space_before, pf.space_after, pf.keep_with_next = Pt(10), Pt(3), True
    p.alignment = WD_ALIGN_PARAGRAPH.LEFT
    cut = len(m.group(1)) + (len(text) - len(text.lstrip()))     # bold up to the end of "Table 3."
    at, i = 0, 0
    while i < len(runs):                                         # the list grows when a run has to be split
        r = runs[i]; n = len(r.text)
        if at < cut < at + n:                                    # a run that straddles the label: split it
            runs.insert(i + 1, _split(r, cut - at)); n = len(r.text)
        r.font.bold = at < cut
        r.font.size, r.font.name, r.font.italic, r.font.underline = CAPTION, font, False, False
        r.font.color.rgb = BLACK
        at += n; i += 1
    return True

def _note(p, font):
    for r in _live(p):
        r.font.size, r.font.italic, r.font.name = NOTE, True, font
        r.font.color.rgb = BLACK
    pf = p.paragraph_format; pf.space_before, pf.space_after = Pt(3), Pt(10)
    p.alignment = WD_ALIGN_PARAGRAPH.LEFT

def normalize(doc):
    """restyle every table of the document, with its caption and its note"""
    font = doc.styles["Normal"].font.name or "Times New Roman"
    sec = doc.sections[0]
    total = int(sec.page_width.twips - sec.left_margin.twips - sec.right_margin.twips)
    items = []
    for ch in doc.element.body.iterchildren():
        if ch.tag == qn("w:p"): items.append(Paragraph(ch, doc))
        elif ch.tag == qn("w:tbl"): items.append(Table(ch, doc))
    n_cap = n_note = 0
    for k, it in enumerate(items):
        if not isinstance(it, Table): continue
        size, w = _plan(it, total)
        _borders(it._tbl); _widths(it, w); _rows(it)
        for i, row in enumerate(it.rows):
            for c in row.cells: _cell(c, i == 0, font, size)
        for j in range(k - 1, max(k - 5, -1), -1):                     # the caption: the nearest "Table N." above
            if isinstance(items[j], Table): break
            if not _text(items[j]).strip():                            # a spacer: close it up, keep the two together
                items[j].paragraph_format.space_before = items[j].paragraph_format.space_after = Pt(0)
                items[j].paragraph_format.keep_with_next = True
                for r in _live(items[j]): r.font.size = Pt(2)
                continue
            if _caption(items[j], font): n_cap += 1; break    # else: prose between caption and table, keep looking
        for j in range(k + 1, min(k + 3, len(items))):                 # the note: the first text below the table
            if isinstance(items[j], Table): break
            p = items[j]; txt = _text(p).strip()
            if not txt: continue
            if not CAP.match(txt) and not p.style.name.lower().startswith("heading") \
               and len(txt) > 25 and not txt.startswith(("Figure", "Supplementary Figure")):
                _note(p, font); n_note += 1
            break
    return len(doc.tables), n_cap, n_note

if __name__ == "__main__":
    for path in sys.argv[1:]:
        d = Document(path); print(path, "tables %d, captions %d, notes %d" % normalize(d)); d.save(path)
