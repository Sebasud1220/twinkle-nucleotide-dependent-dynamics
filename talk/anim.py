"""PowerPoint transitions and click animations written straight into slide XML (python-pptx leaves both alone).
Effects: entrance fade or fly-in, exit fade, a straight motion path, and emphasis. One click per step; several shapes in a step move together."""
from pptx.oxml.ns import qn
from lxml import etree
P = "http://schemas.openxmlformats.org/presentationml/2006/main"; A = "http://schemas.openxmlformats.org/drawingml/2006/main"
def E(t, **k):
    e = etree.Element(f"{{{A}}}{t[2:]}" if t.startswith("a:") else f"{{{P}}}{t}")
    for a, v in k.items(): e.set(a, str(v))
    return e
def sub(parent, t, **k): e = E(t, **k); parent.append(e); return e
DIR = {"left": ("-0.4 0", "0 0"), "right": ("0.4 0", "0 0"), "up": ("0 0.35", "0 0"), "down": ("0 -0.35", "0 0")}
class Anim:
    """Anim(slide).step(ids, kind=...)... .write() — each call to step is one mouse click."""
    def __init__(s, slide): s.sl = slide; s.steps = []; s.n = 1
    def step(s, ids, kind="fade", dur=500, dirn="left", path=None, delay=0, after=False, stagger=120):
        s.steps.append(dict(ids=list(ids), kind=kind, dur=dur, dirn=dirn, path=path, delay=delay, after=after, stagger=stagger)); return s
    def _id(s): s.n += 1; return s.n
    def _cbhvr(s, par, spid, dur, extra_attr=None, attrs=()):
        c = sub(par, "cBhvr"); t = sub(c, "cTn", id=s._id(), dur=dur, **(extra_attr or {})); tg = sub(c, "tgtEl"); sub(tg, "spTgt", spid=spid)
        if attrs:
            al = sub(c, "attrNameLst")
            for a in attrs: n = sub(al, "attrName"); n.text = a
        return c
    def _effect(s, par, spid, st):
        k = st["kind"]
        if k in ("fade", "fly", "wipe", "grow"):
            v = sub(par, "set"); c = s._cbhvr(v, spid, 1, dict(fill="hold"), ("style.visibility",)); cc = c.find(qn("p:cTn")); sc = sub(cc, "stCondLst"); sub(sc, "cond", delay=0); cc.remove(sc); cc.insert(0, sc)
            to = sub(v, "to"); sub(to, "a:strVal", val="visible")
            if k == "fade": a = sub(par, "animEffect", transition="in", filter="fade"); s._cbhvr(a, spid, st["dur"])
            elif k == "wipe": a = sub(par, "animEffect", transition="in", filter="wipe(left)"); s._cbhvr(a, spid, st["dur"])
            elif k == "grow":
                a = sub(par, "animEffect", transition="in", filter="fade"); s._cbhvr(a, spid, st["dur"]); sc = sub(par, "animScale"); s._cbhvr(sc, spid, st["dur"], dict(fill="hold")); f = sub(sc, "by"); f.set("x", "100000"); f.set("y", "100000")
            else:
                o, _ = DIR[st["dirn"]]; m = sub(par, "animMotion", origin="layout", path=f"M {o} L 0 0", pathEditMode="relative", ptsTypes=""); s._cbhvr(m, spid, st["dur"], dict(fill="hold")); t = sub(m, "to"); t.set("x", "0"); t.set("y", "0")
                a = sub(par, "animEffect", transition="in", filter="fade"); s._cbhvr(a, spid, st["dur"])
        elif k == "exit":
            a = sub(par, "animEffect", transition="out", filter="fade"); s._cbhvr(a, spid, st["dur"])
            v = sub(par, "set"); c = s._cbhvr(v, spid, 1, dict(fill="hold"), ("style.visibility",)); cc = c.find(qn("p:cTn")); sc = sub(cc, "stCondLst"); sub(sc, "cond", delay=st["dur"]); cc.remove(sc); cc.insert(0, sc)
            to = sub(v, "to"); sub(to, "a:strVal", val="hidden")
        elif k == "motion":
            m = sub(par, "animMotion", origin="layout", path=st["path"], pathEditMode="relative", ptsTypes=""); s._cbhvr(m, spid, st["dur"], dict(fill="hold"))
    PRESET = {"fade": ("10", "entr"), "fly": ("2", "entr"), "wipe": ("22", "entr"), "grow": ("6", "entr"), "exit": ("10", "exit"), "motion": ("0", "path")}
    def write(s):
        if not s.steps: return
        tim = E("timing"); tn = sub(tim, "tnLst"); p0 = sub(tn, "par"); c0 = sub(p0, "cTn", id=1, dur="indefinite", restart="never", nodeType="tmRoot"); ch0 = sub(c0, "childTnLst")
        seq = sub(ch0, "seq", concurrent=1, nextAc="seek"); c1 = sub(seq, "cTn", id=s._id(), dur="indefinite", nodeType="mainSeq"); ch1 = sub(c1, "childTnLst")
        for st in s.steps:
            pid, pcls = s.PRESET[st["kind"]]
            pA = sub(ch1, "par"); cA = sub(pA, "cTn", id=s._id(), fill="hold"); sA = sub(cA, "stCondLst"); sub(sA, "cond", delay="indefinite" if not st["after"] else "0", **({} if not st["after"] else {"evt": "onBegin"})); chA = sub(cA, "childTnLst")
            pB = sub(chA, "par"); cB = sub(pB, "cTn", id=s._id(), fill="hold"); sB = sub(cB, "stCondLst"); sub(sB, "cond", delay=0); chB = sub(cB, "childTnLst")
            for j, spid in enumerate(st["ids"]):
                pC = sub(chB, "par"); cC = sub(pC, "cTn", id=s._id(), presetID=pid, presetClass=pcls, fill="hold", nodeType="clickEffect" if (j == 0 and not st["after"]) else "withEffect", **({"presetSubtype": "0"} if pcls != "path" else {}))
                sC = sub(cC, "stCondLst"); sub(sC, "cond", delay=st["delay"]+min(j, 8)*st["stagger"]); chC = sub(cC, "childTnLst"); s._effect(chC, spid, st)
        for nm, evt in (("prevCondLst", "onPrev"), ("nextCondLst", "onNext")):
            l = sub(seq, nm); c = sub(l, "cond", evt=evt, delay=0); t = sub(c, "tgtEl"); sub(t, "sldTgt")
        sp = s.sl._element
        for old in sp.findall(qn("p:timing")): sp.remove(old)
        sp.append(tim)
def transition(slide, kind="fade", spd="fast"):
    sp = slide._element
    for old in sp.findall(qn("p:transition")): sp.remove(old)
    t = E("transition", spd=spd); sub(t, kind); nxt = sp.find(qn("p:timing"))
    sp.insert(list(sp).index(nxt) if nxt is not None else len(sp), t)
