"""Tracked edits on a copy of a Word file. Original paragraph order is addressed by index; text edits become w:ins / w:del, moves are plain."""
import copy, re, datetime; from lxml import etree
from pathlib import Path
import docx; from docx.shared import Mm; from docx.oxml.ns import qn; from docx.oxml import OxmlElement; from docx.text.paragraph import Paragraph; from docx.text.run import Run
from PIL import Image; Image.MAX_IMAGE_PIXELS = None
AUTHOR, NOW = "Claude", datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
class Redline:
    def __init__(s, path): s.d = docx.Document(path); s.body = s.d.element.body; s.b = list(s.body); s.n = 90000; s.log = []; [s._merge(p) for p in s.body.iter(qn("w:p"))]
    def _merge(s, p):
        """join neighbouring text runs with identical formatting (Word splits them at every edit)"""
        fmt = lambda r: b"" if r.find(qn("w:rPr")) is None else re.sub(rb' w:rsid\w*="\w*"', b"", etree.tostring(r.find(qn("w:rPr")), method="c14n")); plain = lambda r: r.tag == qn("w:r") and r.findall(qn("w:t")) and all(c.tag in (qn("w:rPr"), qn("w:t")) for c in r)
        for r in list(p):
            q = r.getprevious()
            if q is not None and plain(r) and plain(q) and fmt(r) == fmt(q): t = q.findall(qn("w:t"))[-1]; t.text = (t.text or "")+"".join(x.text or "" for x in r.findall(qn("w:t"))); t.set("{http://www.w3.org/XML/1998/namespace}space", "preserve"); p.remove(r)
    def mark(s, tag): e = OxmlElement(tag); s.n += 1; e.set(qn("w:id"), str(s.n)); e.set(qn("w:author"), AUTHOR); e.set(qn("w:date"), NOW); return e
    def P(s, i): return Paragraph(s.b[i] if isinstance(i, int) else i, s.d)
    def _run(s, src, text, bold=None, italic=None):
        r = OxmlElement("w:r")
        if src is not None and src.find(qn("w:rPr")) is not None: r.append(copy.deepcopy(src.find(qn("w:rPr"))))
        t = OxmlElement("w:t"); t.text = text; t.set("{http://www.w3.org/XML/1998/namespace}space", "preserve"); r.append(t)
        if bold is not None: Run(r, None).bold = bold
        if italic is not None: Run(r, None).italic = italic
        return r
    def _dele(s, r):
        for t in r.findall(qn("w:t")): t.tag = qn("w:delText"); t.set("{http://www.w3.org/XML/1998/namespace}space", "preserve")
        d = s.mark("w:del"); r.addprevious(d); d.append(r); return d
    def sub(s, i, old, new, note=None):
        """replace one passage; it must occur exactly once in the live runs of paragraph i"""
        p = s.P(i)._p; hits = [r for r in p.findall(qn("w:r")) if old in "".join(t.text or "" for t in r.findall(qn("w:t")))]
        if len(hits) != 1: raise ValueError(f"[{i}] {len(hits)} runs contain: {old[:70]!r}")
        r = hits[0]; txt = "".join(t.text or "" for t in r.findall(qn("w:t"))); assert txt.count(old) == 1, (i, old); a, z = txt.split(old)
        # trim the common head and tail so only what changed is marked
        k = 0
        while k < min(len(old), len(new)) and old[k] == new[k]: k += 1
        while k and not old[k-1].isspace(): k -= 1
        q = 0
        while q < min(len(old), len(new))-k and old[-1-q] == new[-1-q]: q += 1
        while q and not old[len(old)-q].isspace(): q -= 1
        a, o, n, z = a+old[:k], old[k:len(old)-q], new[k:len(new)-q], old[len(old)-q:]+z; anchor = r; last = None
        for part, kind in ((a, None), (o, "d"), (n, "i"), (z, None)):
            if not part: continue
            e = s._run(r, part); r.addprevious(e)
            if kind == "d": last = s._dele(e)
            elif kind == "i": m = s.mark("w:ins"); e.addprevious(m); m.append(e); last = m
        p.remove(r); s.log.append((i, old, new))
        if note: s.comment(i, note)
    def app(s, i, text):
        """tracked addition at the end of a paragraph"""
        p = s.P(i)._p; src = [r for r in p.iter(qn("w:r")) if r.findall(qn("w:t"))][-1]; m = s.mark("w:ins"); p.append(m); m.append(s._run(src, text)); s.log.append((i, "", text))
    def retext(s, i, parts):
        """replace a whole paragraph; parts = [(text, bold)] or [(text, bold, italic)]"""
        p = s.P(i)._p; rs = [r for r in p.iter(qn("w:r")) if r.findall(qn("w:t"))]; keep = copy.deepcopy(rs[0]) if rs else None
        for r in rs:                                  # earlier edits of ours go away whole; the author's own text is struck
            if r.getparent().tag == qn("w:ins"):
                ins = r.getparent(); ins.remove(r)
                if len(ins) == 0: ins.getparent().remove(ins)
            else: s._dele(r)
        m = s.mark("w:ins"); p.append(m); [m.append(s._run(keep, *q)) for q in parts]; s.log.append((i, "(whole paragraph)", "".join(q[0] for q in parts)))
    def drop(s, i, note=None):
        """tracked deletion of a paragraph"""
        p = s.P(i)._p; ppr = p.get_or_add_pPr(); rpr = ppr.find(qn("w:rPr"))
        if rpr is None: rpr = OxmlElement("w:rPr"); ppr.append(rpr)
        rpr.insert(0, s.mark("w:del")); s.log.append((i, s.P(i).text, "(deleted)")); [s._dele(r) for r in p.findall(qn("w:r")) if r.findall(qn("w:t"))]
        if note: s.comment(i, note)
    def add(s, like, parts, after):
        """tracked new paragraph formatted like paragraph `like`"""
        src = s.b[like]; p = OxmlElement("w:p"); ppr = copy.deepcopy(src.find(qn("w:pPr"))) if src.find(qn("w:pPr")) is not None else OxmlElement("w:pPr"); p.append(ppr); rpr = ppr.find(qn("w:rPr"))
        if rpr is None: rpr = OxmlElement("w:rPr"); ppr.append(rpr)
        rpr.insert(0, s.mark("w:ins")); m = s.mark("w:ins"); p.append(m); r0 = next((r for r in src.iter(qn("w:r")) if r.findall(qn("w:t")) or r.findall(qn("w:delText"))), None); [m.append(s._run(r0, t, b)) for t, b in parts]
        (s.b[after] if isinstance(after, int) else after).addnext(p); s.log.append(("new", "", "".join(t for t, _ in parts))); return p
    def comment(s, i, text):
        p = s.P(i); rs = [Run(r, p) for r in p._p.iter(qn("w:r")) if r.findall(qn("w:t")) or r.findall(qn("w:delText")) or r.findall(qn("w:drawing"))]; s.d.add_comment(runs=[rs[0], rs[-1]], text=text, author=AUTHOR, initials="C")
    def image(s, i, png, width=165, maxh=205):
        """swap the picture in paragraph i, keeping its paragraph"""
        im = Image.open(png).convert("RGB"); w, h = im.size; W = min(width, maxh*w/h); px = int(W/25.4*300); im = im.resize((px, int(px*h/w)), Image.LANCZOS) if px < w else im; tmp = Path(png).with_suffix(".docx300.png"); im.save(tmp, dpi=(300, 300)); p = s.P(i)
        for r in list(p._p.iter(qn("w:r"))):
            if r.findall(qn("w:drawing")): r.getparent().remove(r)
        for q in p._p.iter(qn("w:lastRenderedPageBreak")): q.getparent().remove(q)
        run = p.add_run(); run.add_picture(str(tmp), width=Mm(W)); dp = run._r.find(".//"+qn("wp:docPr")); dp.set("descr", Path(png).stem); tmp.unlink(); s.n += 1; dp.set("id", str(s.n)); return p
    def place(s, seq, before):
        for i in seq: before.addprevious(s.b[i] if isinstance(i, int) else i)
    def blacken(s):
        """one ink for the text: the drafts carried blue, red and green, and headings carry it in their style"""
        n = 0
        for r in s.body.iter(qn("w:r")):
            pr = r.find(qn("w:rPr"))
            if pr is not None:
                h = pr.find(qn("w:highlight"))
                if h is not None: pr.remove(h)
            f = Run(r, None).font
            if f.color is None or f.color.rgb != docx.shared.RGBColor(0, 0, 0): f.color.rgb = docx.shared.RGBColor(0, 0, 0); n += 1
        return n
    def save(s, path):
        import tablestyle; tablestyle.normalize(s.d)      # one design for every table, formatting only
        s.d.save(path); print(path, len(s.log), "edits")
