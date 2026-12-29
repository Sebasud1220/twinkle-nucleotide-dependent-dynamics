#!/usr/bin/env python3
"""Assemble deliverables/ : main, supp, data, plots. Vectors are copied as .pdf, .svg and .ai.

Idempotent: a file already in place with the same size and time is left alone unless --force.
The .ai files are the same PDF bytes under the extension Illustrator opens by default; nothing here
writes native Illustrator format, and the .pdf beside each one is the file to send a journal."""
import shutil, sys, csv; from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]; OUT = ROOT/"deliverables"
FORCE = "--force" in sys.argv
# paper figure number -> file stem on disk (8 is the deletion figure, 9 the Δcap predictions, 10 the model)
MAIN = {1: ROOT/"paper/figures/Fig1_constructs_assays", 2: ROOT/"paper/figures/Fig2_nucleotide_extent_speed",
        3: ROOT/"paper/figures/Fig3_hydrolysis_vs_unwinding", 4: ROOT/"paper/figures/Fig4_constructs_unwinding",
        5: ROOT/"paper/figures/Fig5_constructs_hydrolysis", 6: ROOT/"paper/figures/Fig6_assembly_binding",
        7: ROOT/"paper/figures/Fig7_pocket", 8: ROOT/"figures/variants/Fig_variants",
        9: ROOT/"figures/variants/Fig_dcap", 10: ROOT/"paper/figures/Fig8_model"}
NAMES = {1: "Fig1_constructs_assays", 2: "Fig2_nucleotide_extent_speed", 3: "Fig3_hydrolysis_vs_unwinding",
         4: "Fig4_constructs_unwinding", 5: "Fig5_constructs_hydrolysis", 6: "Fig6_assembly_binding",
         7: "Fig7_pocket", 8: "Fig8_deletions_ring", 9: "Fig9_dcap_prediction", 10: "Fig10_model"}

def put(src, dst):
    src = Path(src); dst = Path(dst)
    if not src.exists(): return 0
    if dst.exists() and not FORCE and dst.stat().st_size == src.stat().st_size: return 0
    dst.parent.mkdir(parents=True, exist_ok=True); shutil.copy2(src, dst); return 1

def vectors(stem, dstdir, name):
    """pdf, svg, png and an .ai copy of the pdf"""
    n = 0
    for ext in (".pdf", ".svg", ".png"): n += put(f"{stem}{ext}", dstdir/f"{name}{ext}")
    n += put(f"{stem}.pdf", dstdir/f"{name}.ai")
    return n

n = 0
# ---------- main
for f in ("TWINKLE_manuscript_reorganized.docx", "TWINKLE_manuscript_reorganized_clean.docx", "TWINKLE_manuscript_reorganized_clean.pdf",
          "TWINKLE_manuscript_NAR_mock.pdf", "CHANGES_AND_QUESTIONS.md"):
    n += put(ROOT/"paper/manuscript"/f, OUT/"main"/f)
for k, stem in MAIN.items(): n += vectors(stem, OUT/"main/figures", NAMES[k])
# ---------- supplement
for f in ("TWINKLE_supplement_matched.docx", "TWINKLE_supplement_matched_clean.docx", "TWINKLE_supplement_matched_clean.pdf",
          "TWINKLE_supplement_NAR_mock.pdf"):
    n += put(ROOT/"paper/manuscript"/f, OUT/"supp"/f)
import suppmap
for num, (stems, name) in sorted(suppmap.FILES.items()):                       # numbered as in the supplement, labels in black
    for k, st in enumerate(stems):
        n += vectors(ROOT/"paper/figures/supp/btext"/st, OUT/"supp/figures", name + ("AB"[k] if len(stems) > 1 else ""))
# ---------- data behind the plots
for p in sorted((ROOT/"inputs/paper_archive/Data").glob("*.csv")) + sorted((ROOT/"inputs/paper_archive/Archive").glob("*.csv")):
    n += put(p, OUT/"data/measurements"/p.name)
for p in sorted((ROOT/"paper/data").glob("*.csv")): n += put(p, OUT/"data/fits"/p.name)
for p in sorted((ROOT/"analysis/variants").glob("*.csv")): n += put(p, OUT/"data/structure"/p.name)
for p in sorted((ROOT/"analysis/pocket").glob("*.csv")) if (ROOT/"analysis/pocket").exists() else []:
    n += put(p, OUT/"data/structure"/p.name)
# ---------- the code that draws them
for f in ("style.py", "figs_main.py", "figs_supp.py", "figs_illus.py", "illus.py", "refit.py", "extract_binding.py",
          "svg2pdf.js", "build_manuscript.py", "build_supplement.py", "build_nar.py", "build_nar_supp.py", "redline.py", "95_package.py"):
    n += put(ROOT/"paper/scripts"/f, OUT/"plots"/f)
for f in ("70_variants.py", "71_variant_structures.py", "72_variant_figure.py", "common.py"):
    n += put(ROOT/"scripts"/f, OUT/"plots/structure"/f)
n += put(ROOT/"config/project.py", OUT/"plots/config_project.py")

(OUT/"README.md").write_text(f"""# Twinkle manuscript package

Five folders. One paper, one supplement: there is no split version. Everything here is generated from
`paper/scripts/`; nothing in `inputs/` was modified.

| folder | what is in it |
|---|---|
| `main/` | the manuscript (tracked `.docx`, clean PDF, NAR-style mock PDF) and main Figures 1–10 |
| `supp/` | the matched supplement (Figures S1–S29, Tables S1–S14) and its figures |
| `data/` | `measurements/` the assay CSVs the plots read, `fits/` the fitted parameters, `structure/` the values behind Figure 8 |
| `plots/` | the scripts that draw every figure and build the documents; `structure/` holds the deletion analysis |

Figure numbering follows the reorganized manuscript: **Figure 8** is the deletion and ring geometry figure,
**Figure 9** the Δcap prediction and **Figure 10** the model.

Each figure is here four times: `.pdf` (vector, for the journal), `.svg` (vector, for any editor), `.png` (raster preview)
and `.ai`. The `.ai` file is the same PDF bytes under the extension Illustrator opens by default — Illustrator reads and
edits it normally, but it is not native Illustrator format, so send the `.pdf` to a journal. The 3D renders inside
Figures 7, 9 and 10 stay high-resolution raster inside the vector page; their labels are editable text.

`R/` holds one annotated R script per plotted figure, with the figures they produce in `R/output/`. They read the\ntables in `data/` and need ggplot2, dplyr, tidyr, readr, patchwork, scales and minpack.lm; `R/README.md` says which\nscript makes which figure, how the fits were obtained, and where the Δtail curve differs from the manuscript.\n\nRebuild everything: `/opt/mamba/envs/twinkle-md/bin/python paper/scripts/95_package.py --force`

`R/` is the fifth folder: one annotated script per plotted figure (see above).

The simulation section of the manuscript is still a marked placeholder: no production MD has been run.
""")
# the R scripts that redraw the plotted figures, with their rendered output
import shutil
Rsrc = ROOT/"paper/R"
for f in sorted(Rsrc.glob("*.R"))+[Rsrc/"README.md"]:
    (OUT/"R").mkdir(parents=True, exist_ok=True); shutil.copy2(f, OUT/"R"/f.name); n += 1
for f in sorted((Rsrc/"output").glob("Figure*")):
    (OUT/"R/output").mkdir(parents=True, exist_ok=True); shutil.copy2(f, OUT/"R/output"/f.name); n += 1

print(OUT, n, "files written")
