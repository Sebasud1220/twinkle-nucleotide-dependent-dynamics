#!/usr/bin/env python3
"""Build the two split drafts from the one clean manuscript and supplement.

Reads the accepted (clean) documents, keeps the body items split.py allocates to each paper,
applies that paper's replacement prose, renumbers figures, tables, supplementary items and
references within each paper, restyles the tables and writes a .docx and a .pdf per document.

The sources are never written to. Idempotent: rerunning replaces the outputs."""
import re, sys, shutil, subprocess, copy, io, json
from pathlib import Path
import docx
from docx.oxml.ns import qn
from docx.shared import Mm
from docx.text.paragraph import Paragraph
sys.path.insert(0, str(Path(__file__).resolve().parent))
import split, tablestyle, suppmap

ROOT = Path(__file__).resolve().parents[2]
SRC_M = ROOT/"paper/manuscript/TWINKLE_manuscript_reorganized_clean.docx"
SRC_S = ROOT/"paper/manuscript/TWINKLE_supplement_matched_clean.docx"
OUT = ROOT/"paper/split"
PROM = ROOT/"paper/figures/promoted"       # figs_promoted.py: the same figures at main-figure size
SOFFICE = Path("/root/.claude/skills/synced/3d10b2ed-e9f6-469c-a84d-962744ee6577_73ff2e28-79b8-4e93-afa1-497220c20aec/docx/scripts/office/soffice.py")
XMLSPACE = "{http://www.w3.org/XML/1998/namespace}space"
dangling = []

txt = lambda e: "".join(t.text or "" for t in e.iter(qn("w:t")))
tr = lambda p: [r for r in p.iter(qn("w:r")) if r.findall(qn("w:t"))]

def retoken(p, pattern, fn):
    """rewrite each match of pattern in this paragraph's text, run by run, keeping every other run as it is"""
    spans, off = [], 0
    for r in tr(p):
        for t in r.findall(qn("w:t")):
            spans.append((off, off + len(t.text or ""), t)); off += len(t.text or "")
    full = "".join(t.text or "" for _, _, t in spans)
    n = 0
    for m in reversed(list(pattern.finditer(full))):           # right to left: offsets to the left stay valid
        new = fn(m)
        if new is None or new == m.group(0): continue
        a, z = m.start(), m.end()
        for k, (lo, hi, t) in enumerate([s for s in spans if s[1] > a and s[0] < z]):
            s = t.text or ""; i, j = max(a, lo) - lo, min(z, hi) - lo
            t.text = s[:i] + (new if k == 0 else "") + s[j:]; t.set(XMLSPACE, "preserve")
        n += 1
    return n

# ---------------------------------------------------------------- figures, tables, supplementary
# one pattern for supplementary items (every number carries an S), one for the paper's own figures and tables
SUF = r"(?:[A-K](?:[,\u2013-][A-K])*)?"          # panel letters travel with their number: 6B,C and S17F-H
REF_S = re.compile(r"\b(Supplementary\s+)?(Figures?|Tables?)\s+(S\d+" + SUF + r"(?:\s*(?:,|and|\u2013|-)\s*S\d+" + SUF + r")*)")
REF_N = re.compile(r"\b()(Figures?|Tables?)\s+(\d+" + SUF + r"(?:\s*(?:,|and)\s*\d+" + SUF + r")*)")
PAIR = re.compile(r"\bFigure (\d+(?:[A-K](?:[,\u2013-][A-K])*)?) and Figure (?=\d)")
TOK = re.compile(r"(S?)(\d+)(" + SUF + r")")
def renumber_refs(p, paper, where, main=True):
    """rewrite every figure, table and supplementary reference into this paper's numbering.
    A supplementary figure this paper promotes to a main figure becomes a main-figure reference."""
    prom = split.PROMOTE[paper]
    def fn(m):
        supp, kind, body = bool(m.group(1)), m.group(2), m.group(3)
        isfig = kind.startswith("Figure")
        kept, moved, bad = [], [], False
        for k in TOK.finditer(body):
            s_, n, letter = k.group(1), int(k.group(2)), k.group(3)
            if (s_ or supp) and isfig and n in prom: moved.append(f"{prom[n]}{letter}"); continue
            mp = (split.SFIG if isfig else split.STAB)[paper] if (s_ or supp) else (split.FIG if isfig else split.TAB)[paper]
            if n not in mp:
                dangling.append(f"{where}: {m.group(0)!r} -> {kind} {s_}{n} is not in paper {paper}"); bad = True; kept.append(f"{s_}{n}{letter}")
            else: kept.append(f"{s_}{mp[n]}{letter}")
        if bad: return None
        def join(v): return v[0] if len(v) == 1 else ", ".join(v[:-1]) + " and " + v[-1]
        out = []
        if moved:
            tail = " of the main text" if not main else ""
            out.append(("Figure " if len(moved) == 1 else "Figures ") + join(moved) + tail)
        if kept:
            word = ("Supplementary " if (supp or kept[0].startswith("S")) else "") + (kind[:-1] if kind.endswith("s") and len(kept) == 1 else kind if kind.endswith("s") else kind + ("s" if len(kept) > 1 else ""))
            out.append(f"{word} {join(kept)}")
        return " and ".join(out) if moved and kept else out[0]   # the main figure first
    n = retoken(p, REF_N, fn) + retoken(p, REF_S, fn)
    retoken(p, PAIR, lambda m: f"Figures {m.group(1)} and ")      # "Figure 1A and Figure 2F" reads better joined
    return n   # plain numbers first: a promoted reference becomes "Figure N" and must not be rescanned

# ---------------------------------------------------------------- references
CIT = re.compile(r"\((\d{1,2}(?:\s*[,\u2013-]\s*\d{1,2})*)\)")
iseq = lambda t: bool(re.match(r"^[A-Za-z]+ ?=", t.strip())) or bool(re.search(r"\t\(\d\)$", t))
def nums(g):
    out = []
    for part in g.split(","):
        part = part.strip(); m = re.match(r"^(\d+)\s*[\u2013-]\s*(\d+)$", part)
        if m: out += list(range(int(m.group(1)), int(m.group(2)) + 1))
        elif part.isdigit(): out.append(int(part))
    return out
def collapse(v):
    v = sorted(set(v)); out, i = [], 0
    while i < len(v):
        j = i
        while j + 1 < len(v) and v[j+1] == v[j] + 1: j += 1
        out.append(f"{v[i]}\u2013{v[j]}" if j - i >= 2 else ",".join(str(x) for x in v[i:j+1])); i = j + 1
    return ",".join(out)

def renumber_citations(d, paper):
    body = d.element.body
    paras = [e for e in body.iterchildren() if e.tag == qn("w:p")]
    texts = [txt(e) for e in paras]
    head = texts.index("References")
    refs = [i for i in range(head + 1, len(paras)) if texts[i].strip()]
    comp = copy.deepcopy(paras[refs[-1]])                       # the companion paper, as the next old number
    for t in comp.iter(qn("w:t")): t.text = ""
    tr(comp)[0].findall(qn("w:t"))[0].text = split.COMPANION[paper]
    paras[refs[-1]].addnext(comp); paras.append(comp); refs.append(len(paras) - 1)
    assert len(refs) == split.COMPANION_N, f"{len(refs)} references, expected {split.COMPANION_N}"
    order = []
    for i in range(head):
        if iseq(texts[i]): continue
        for m in CIT.finditer(texts[i]):
            for c in nums(m.group(1)):
                if c not in order and 1 <= c <= len(refs): order.append(c)
    NEW = {old: k + 1 for k, old in enumerate(order)}
    for i in range(head):
        if iseq(texts[i]): continue
        retoken(paras[i], CIT, lambda m: f"({collapse([NEW[c] for c in nums(m.group(1)) if c in NEW])})"
                if all(c in NEW for c in nums(m.group(1))) else None)
    kept = [paras[refs[o - 1]] for o in order]
    anchor = paras[head]
    for e in kept: anchor.addnext(e); anchor = e               # cited, in the new order
    for k, i in enumerate(refs):                                # the rest go
        if k + 1 not in order: body.remove(paras[i])
    return len(order), len(refs) - len(order)

# ---------------------------------------------------------------- building blocks
def set_text(p, s, d):
    """replace a paragraph's text, keeping its style; *italic* marks an italic run"""
    keep = tr(p)[0] if tr(p) else None
    for r in tr(p): r.getparent().remove(r)
    for k, part in enumerate(re.split(r"\*(.+?)\*", s)):
        if not part: continue
        r = copy.deepcopy(keep) if keep is not None else docx.oxml.OxmlElement("w:r")
        for t in r.findall(qn("w:t")): r.remove(t)
        t = docx.oxml.OxmlElement("w:t"); t.text = part; t.set(XMLSPACE, "preserve"); r.append(t)
        if k % 2: docx.text.run.Run(r, None).italic = True
        p.append(r)

def new_para(like, s, d):
    """a new paragraph in the style of an existing one (python-docx cannot look a heading style up by name here)"""
    p = copy.deepcopy(like)
    for r in tr(p): r.getparent().remove(r)
    for e in p.findall(qn("w:bookmarkStart")) + p.findall(qn("w:bookmarkEnd")): p.remove(e)
    set_text(p, s, d)
    return p

# ---------------------------------------------------------------- the main document
def build_main(paper):
    d = docx.Document(SRC_M); body = d.element.body
    items = list(body.iterchildren())
    keep = set(split.KEEP[paper])
    for i, old, new in split.SUB[paper]:
        if retoken(items[i], re.compile(re.escape(old)), lambda m: new) != 1: raise ValueError(f"[{i}] not patched: {old[:50]!r}")
    for i, s in split.REPLACE[paper].items(): set_text(items[i], s, d)
    for i, like in split.RESTYLE[paper].items():
        pr = items[i].find(qn("w:pPr"))
        if pr is not None: items[i].remove(pr)
        pr = copy.deepcopy(items[like].find(qn("w:pPr")))
        if pr is not None: items[i].insert(0, pr)
    for i, adds in split.INSERT[paper].items():
        anchor = items[i]
        for like, s in adds: p = new_para(items[like], s, d); anchor.addnext(p); anchor = p
    for i, e in enumerate(items):
        if e.tag in (qn("w:p"), qn("w:tbl")) and i not in keep: body.remove(e)
    final = [items[i] for i in split.FINAL[paper]]
    for e in body.iterchildren():
        if e.tag == qn("w:p") and e not in final: renumber_refs(e, paper, f"paper {paper} main")
    promote(d, paper)
    cited, dropped = renumber_citations(d, paper)
    tablestyle.normalize(d)
    return d, cited, dropped

def main_render(old):
    """(png, width in mm) of the main-figure rendering of supplementary figure `old`, if there is one"""
    stems = suppmap.FILES.get(old, ([], ""))[0]
    sizes = json.loads((PROM/"sizes.json").read_text()) if (PROM/"sizes.json").exists() else {}
    if len(stems) != 1 or stems[0] not in sizes: return None
    png = PROM/f"{stems[0]}.png"
    return (png, sizes[stems[0]]["width_mm"]) if png.exists() else None

def promote(d, paper):
    """move the supplementary figures this paper promotes into its figure legends, images and all"""
    if not split.PROMOTE[paper]: return
    src = docx.Document(SRC_S); items, blocks = supp_blocks(src)
    anchor = next(e for e in d.element.body.iterchildren()          # the legend of this paper's first figure
                  if e.tag == qn("w:p") and txt(e).strip().startswith("Figure 1."))
    for old in sorted(split.PROMOTE[paper], key=lambda k: split.PROMOTE[paper][k]):
        main = main_render(old)
        for i in blocks[("F", old)]:
            p = copy.deepcopy(items[i])
            drawn = p.find(".//"+qn("w:drawing")) is not None
            if drawn and main:                                    # a main figure carries the paper's ink at 7 pt type,
                png, w = main                                     # not the supplement's black labels shrunk to fit
                for r in list(p.iter(qn("w:r"))):
                    if r.findall(qn("w:drawing")): r.getparent().remove(r)
                anchor.addnext(p); anchor = p
                Paragraph(p, d).add_run().add_picture(str(png), width=Mm(w))
                print(f"  paper {paper}: S{old} -> Figure {split.PROMOTE[paper][old]} from {png.name} at {w} mm")
                continue
            for blip in p.iter(qn("a:blip")):                     # the image is copied into this package, not shared
                rid, _ = d.part.get_or_add_image(io.BytesIO(src.part.related_parts[blip.get(qn("r:embed"))].blob))
                blip.set(qn("r:embed"), rid)
            renumber_refs(p, paper, f"paper {paper} promoted S{old}")
            anchor.addnext(p); anchor = p

# ---------------------------------------------------------------- the supplement
LABEL = re.compile(r"^Supplementary (Figure|Table) S(\d+)\.")
def supp_blocks(d):
    """the item indices of every supplementary figure and table block, keyed ("F"|"T", old number)"""
    items = list(d.element.body.iterchildren())
    labels = [(i, LABEL.match(txt(e).strip())) for i, e in enumerate(items) if e.tag == qn("w:p")]
    labels = [(i, m.group(1), int(m.group(2))) for i, m in labels if m]
    figs = [(i, n) for i, k, n in labels if k == "Figure"]
    tabs = [(i, n) for i, k, n in labels if k == "Table"]
    tabhead = next(i for i, e in enumerate(items) if e.tag == qn("w:p") and txt(e).strip() == "Supplementary tables")
    blocks = {}                                                  # ("F"|"T", old number) -> [item indices]
    prev = next(i for i, e in enumerate(items) if e.tag == qn("w:p") and txt(e).strip() == "Supplementary figures")
    for i, n in figs: blocks[("F", n)] = list(range(prev + 1, i + 1)); prev = i
    ends = [i for i, _ in tabs[1:]] + [len(items)]
    for (i, n), z in zip(tabs, ends): blocks[("T", n)] = list(range(i, z))
    return items, blocks

def build_supp(paper):
    d = docx.Document(SRC_S); body = d.element.body
    items, blocks = supp_blocks(d)
    tabhead = next(i for i, e in enumerate(items) if e.tag == qn("w:p") and txt(e).strip() == "Supplementary tables")
    keep = set(split.SKEEP_FRONT[paper]) | {tabhead}
    for n in split.SFIG[paper]: keep |= set(blocks[("F", n)])
    for n in split.STAB[paper]: keep |= set(blocks[("T", n)])
    for i, s in split.SREPLACE[paper].items(): set_text(items[i], s, d)
    for i, e in enumerate(items):
        if e.tag in (qn("w:p"), qn("w:tbl")) and i not in keep: body.remove(e)
    final = [items[i] for i in split.SFINAL[paper]]
    for e in body.iterchildren():
        if e.tag == qn("w:p") and e not in final: renumber_refs(e, paper, f"paper {paper} supp", main=False)
    tablestyle.normalize(d)
    return d

def pdf(p):
    out = p.with_suffix(".pdf")
    if out.exists(): out.unlink()
    subprocess.run(["python3", str(SOFFICE), "--headless", "--convert-to", "pdf", p.name],
                   cwd=p.parent, check=True, capture_output=True)
    return out

if __name__ == "__main__":
    for paper in (1, 2):
        dest = OUT/f"paper{paper}"; dest.mkdir(parents=True, exist_ok=True)
        d, cited, dropped = build_main(paper)
        f = dest/f"TWINKLE_paper{paper}.docx"; d.save(f); pdf(f)
        s = build_supp(paper)
        g = dest/f"TWINKLE_paper{paper}_supplement.docx"; s.save(g); pdf(g)
        print(f"paper {paper}: {f.name} ({cited} references, {dropped} dropped) and {g.name}")
    if dangling:
        print(f"\n{len(dangling)} dangling cross-references:")
        for x in dict.fromkeys(dangling): print("  " + x)
