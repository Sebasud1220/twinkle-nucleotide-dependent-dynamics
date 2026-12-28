#!/usr/bin/env python3
"""Phase 5 movies S1-S3 (1920x1080) from real production frames: 50_md_movies.py [COND REP]. No morphs and no smoothing; the time stamp and
stride are printed on each frame. S1 whole hexamer, S2 nucleotide pocket, S3 cap and prolines. Refuses to run without finished production."""
from metrics import *; require_production(); import glob, subprocess, tempfile, pymol2
from PIL import Image, ImageDraw, ImageFont
cond, rep = (sys.argv[1:3]+["ATP", "1"][len(sys.argv)-1:])[:2]; O = ROOT/"figures/md"; O.mkdir(parents=True, exist_ok=True); D = ROOT/f"simulations/{cond}"; f = sorted(x for x in glob.glob(str(D/f"rep{rep}/production_*.xtc")) if "full" not in x); STRIDE = 5
top, x = load(D/"system.cif", f, STRIDE); _, x0 = load(D/"system.cif"); T = md.Trajectory(x, top); S = Sites(top, x0[0]); core = [S.at[(c, n, "CA")] for c in S.ch for n in CORE]; T.superpose(md.Trajectory(x0, top), atom_indices=core); ps = CFG["output"]["traj_ps"]*STRIDE
VIEW = {"S1_hexamer": ("all", "polymer", 0), "S2_pocket": ("(resn ATP+UTP+CTP+DGT+MG) or (chain A and resi 415-424+445+516+558+601+618-632) or (chain B and resi 607-613)", "chain A and resi 421+621+628", 8), "S3_cap": ("chain A and resi 612-634 or (byres resn ATP+UTP+CTP+DGT within 9 of (chain A and resi 621))", "chain A and resi 621-632", 5)}
font = ImageFont.truetype("DejaVuSans.ttf", 34)
with tempfile.TemporaryDirectory() as tmp:
    pdb = f"{tmp}/top.pdb"; T[0].save_pdb(pdb); T.save_dcd(f"{tmp}/t.dcd")
    for name, (show, zoom, buf) in VIEW.items():
        with pymol2.PyMOL() as p:
            c = p.cmd; c.load(pdb, "m"); c.load_traj(f"{tmp}/t.dcd", "m", state=1); c.hide("everything"); c.bg_color("white"); c.set("ray_opaque_background", 1); c.show("cartoon", f"polymer and ({show})")
            for (a, b), k in ((v, k) for k, v in REGIONS.items() if k in REGION_COLORS): c.set_color(k, [int(REGION_COLORS[k][i:i+2], 16)/255 for i in (1, 3, 5)]); c.color(k, f"polymer and resi {a}-{b}")
            c.show("sticks", "resn ATP+UTP+CTP+DGT"); c.show("spheres", "resn MG"); c.set("sphere_scale", .4)
            if name != "S1_hexamer": c.show("sticks", f"({show}) and polymer and not name N+C+O and not hydro and resi 421+445+558+601+607+609+611+613+621+623+628+631+632")
            c.orient(zoom); c.zoom(zoom, buf); n = c.count_states("m")
            for i in range(n):
                c.frame(i+1); q = f"{tmp}/{name}_{i:05d}.png"; c.png(q, 1920, 1080, ray=1); im = Image.open(q).convert("RGB"); ImageDraw.Draw(im).text((50, 1010), f"{cond}, replica {rep}, {i*ps/1000:.1f} ns", fill="#192D3C", font=font); im.save(q)
        subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-framerate", "24", "-i", f"{tmp}/{name}_%05d.png", "-c:v", "libx264", "-crf", "16", "-pix_fmt", "yuv420p", str(O/f"Movie_{name}_{cond}_rep{rep}.mp4")], check=True)
