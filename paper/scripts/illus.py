"""Vector drawing kit: rings assembled from domains, DNA, labels. All coordinates in mm, y up."""
from style import *
from matplotlib.transforms import Affine2D
DNA1, DNA2, CY5, QUE = "#5B7C95", "#9FB6C6", "#D81B60", "#33404A"
def canvas(w, h): F = Fig(w, h); a = F.ax(0, 0, w, h); a.axis("off"); a.set(xlim=(0, w), ylim=(0, h)); return F, a
def blob(a, x, y, rx, ry, ang, fc, z, lw=.55, ec=INK, sh=True, n=2.5):
    """rounded lobe (superellipse) with a soft highlight"""
    t = np.linspace(0, 2*np.pi, 70); c, s = np.cos(t), np.sin(t); p = np.c_[np.sign(c)*np.abs(c)**(2/n)*rx, np.sign(s)*np.abs(s)**(2/n)*ry]; A = np.radians(ang); R = np.array([[np.cos(A), np.sin(A)], [-np.sin(A), np.cos(A)]]); q = p@R+[x, y]; a.add_patch(Polygon(q, fc=fc, ec=ec, lw=lw, zorder=z, joinstyle="round"))
    if sh: h = p*[.55, .42]@R+[x-.18*min(rx, ry), y+.25*min(rx, ry)]; a.add_patch(Polygon(h, fc="white", ec="none", alpha=.22, zorder=z+.01))
def ring_top(a, x, y, R, k="WT", z=5, zbd=True, scale=1.):
    """six subunits seen down the ring axis. Inner lobes = helicase, outer = primase-like, small = ZBD, green = cap over each interface, red curl = distal tail"""
    lost = {"Δtail": {"tail"}, "Δcap": {"cap"}, "ΔCTT": {"cap", "tail"}, "ΔZBD": {"ZBD"}, "ΔPrimase": {"ZBD", "RPD"}}.get(k, set())
    for i in range(6):
        t = np.radians(60*i+30); u = np.array([np.cos(t), np.sin(t)]); v = np.array([-u[1], u[0]]); at = lambda r, s=0: (x+R*(u[0]*r+v[0]*s), y+R*(u[1]*r+v[1]*s))
        if "tail" not in lost:
            b = [at(1.08, .43), at(1.38, .50), at(1.26, .74), at(1.55, .78)]; a.add_patch(PathPatch(MP(b, [1, 4, 4, 4]), fc="none", ec=INK, lw=2.1*R/9, zorder=z-.5, capstyle="round")); a.add_patch(PathPatch(MP(b, [1, 4, 4, 4]), fc="none", ec=DOM["tail"], lw=1.3*R/9, zorder=z-.49, capstyle="round"))
        if "ZBD" not in lost: blob(a, *at(1.62, -.08), .2*R, .24*R, np.degrees(t), DOM["ZBD"], z+.1, lw=.5)
        if "RPD" not in lost: blob(a, *at(1.22, -.02), .25*R, .37*R, np.degrees(t), DOM["RPD"], z+.2, lw=.5)
        blob(a, *at(.74), .34*R, .4*R, np.degrees(t), DOM["helicase"], z+.3+.001*i, lw=.55)
    for i in range(6):
        t = np.radians(60*i+60); u = np.array([np.cos(t), np.sin(t)])
        if "cap" not in lost: blob(a, x+R*.80*u[0], y+R*.80*u[1], .2*R, .095*R, np.degrees(t), DOM["cap"], z+.5, lw=.5, n=2.2)
        if k in ("PPGG", "ΔPP"): a.plot(x+R*.96*u[0], y+R*.96*u[1], "x", color=INK, ms=2.6*R/9*1.3, mew=.9, zorder=z+.7)
def ring_side(a, x, y, R, ang=0, z=5, tail=True, k="WT"):
    """tilted ring threaded by a strand along `ang`; returns nothing, back lobes at z, front lobes at z+3"""
    A = np.radians(ang); ax_ = np.array([np.cos(A), np.sin(A)]); up = np.array([-ax_[1], ax_[0]])
    lost = {"Δtail": {"tail"}, "Δcap": {"cap"}, "ΔCTT": {"cap", "tail"}, "ΔZBD": {"ZBD"}}.get(k, set()); tail = tail and "tail" not in lost
    for i in sorted(range(6), key=lambda i: np.cos(np.radians(60*i+10))):
        t = np.radians(60*i+10); d, h = np.cos(t), np.sin(t); zz = (z+3 if d > 0 else z)+.05*d; c = np.array([x, y])+up*h*R*.78+ax_*d*R*.3
        if tail and i in (1, 4): b = [c+ax_*R*.35, c+ax_*R*.85+up*R*.18*np.sign(h), c+ax_*R*.7+up*R*.62*np.sign(h), c+ax_*R*1.15+up*R*.6*np.sign(h)]; [a.add_patch(PathPatch(MP(b, [1, 4, 4, 4]), fc="none", ec=e, lw=w, zorder=zz-.02+j*.001, capstyle="round")) for j, (e, w) in enumerate(((INK, 2.2*R/9), (DOM["tail"], 1.4*R/9)))]
        if "ZBD" not in lost: blob(a, *(c-ax_*R*.88), R*.17, R*.21, ang, tint(DOM["ZBD"], 0 if d > 0 else .18), zz-.01, lw=.45)
        blob(a, *(c-ax_*R*.50), R*.3, R*.33, ang, tint(DOM["RPD"], 0 if d > 0 else .18), zz, lw=.5); blob(a, *(c+ax_*R*.08), R*.4, R*.37, ang, tint(DOM["helicase"], 0 if d > 0 else .15), zz+.01, lw=.55)
        if "cap" not in lost: blob(a, *(c+ax_*R*.40+up*R*.02), R*.1, R*.2, ang, DOM["cap"], zz+.02, lw=.45)
def bez(p, n=80):
    p = np.array(p, float); t = np.linspace(0, 1, n)[:, None]
    return (1-t)**3*p[0]+3*(1-t)**2*t*p[1]+3*(1-t)*t**2*p[2]+t**3*p[3] if len(p) == 4 else p[0]+(p[1]-p[0])*t
def strand(a, q, side, c=DNA1, z=4, step=1.75, l=1.7, lw=2.1, t0=0., t1=1., rungs=True):
    """one strand: backbone along polyline q with base ticks on `side` (+1 left, -1 right)"""
    q = np.asarray(q); s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(q, axis=0), axis=1))]; L = s[-1]
    if rungs:
        for d in np.arange(step/2+L*t0, L*t1, step):
            p = np.array([np.interp(d, s, q[:, i]) for i in (0, 1)]); e = np.array([np.interp(min(d+.2, L), s, q[:, i]) for i in (0, 1)])-np.array([np.interp(max(d-.2, 0), s, q[:, i]) for i in (0, 1)]); e /= np.linalg.norm(e); n = np.array([-e[1], e[0]])*side; a.plot(*np.c_[p, p+n*l], color=tint(c, .15), lw=1.25, solid_capstyle="butt", zorder=z)
    a.plot(q[:, 0], q[:, 1], color=INK, lw=lw+.9, zorder=z+.1, solid_capstyle="round"); a.plot(q[:, 0], q[:, 1], color=c, lw=lw, zorder=z+.2, solid_capstyle="round")
def ball(a, x, y, r, c, z=8, glow=False):
    if glow: [a.add_patch(Circle((x, y), r*k, fc=c, ec="none", alpha=.13, zorder=z-.1)) for k in (1.6, 2.2, 2.9)]
    a.add_patch(Circle((x, y), r, fc=c, ec=INK, lw=.55, zorder=z)); a.add_patch(Circle((x-r*.3, y+r*.3), r*.33, fc="white", ec="none", alpha=.5, zorder=z+.1))
def arrow(a, p, q, rad=0., lw=1.1, c=INK, z=9, ms=8): a.annotate("", xy=q, xytext=p, arrowprops=dict(arrowstyle="-|>", lw=lw, color=c, connectionstyle=f"arc3,rad={rad}", mutation_scale=ms, shrinkA=0, shrinkB=0), zorder=z)
def lab(a, x, y, t, **k): return a.text(x, y, t, **{**dict(fontsize=7, ha="center", va="center", zorder=12, color=INK), **k})
def step(a, x, y, n, t): a.add_patch(Circle((x, y), 2.3, fc=INK, ec="none", zorder=12)); lab(a, x, y-.08, str(n), color="white", fontweight="bold", fontsize=7.4); lab(a, x+4, y, t, ha="left", fontweight="bold", fontsize=7.8)
