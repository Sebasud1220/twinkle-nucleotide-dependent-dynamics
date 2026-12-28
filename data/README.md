# data/

Experimental data for the two Twinkle manuscripts, in three tiers. Nothing here is
edited in place: the raw tier keeps each file's original name and bytes.

| Tier | What belongs in it |
|---|---|
| `raw/` | Exactly as the instrument or the bench wrote it: plate reads, event-level exports, intensities. Read-only in practice; never corrected or renamed. |
| `processed/` | Derived from the raw tier: tidy tables, fits, rate constants, per-recording summaries. Each file says, or can be traced to, which raw file it came from. |
| `plotting/` | The shape a plotting program wants: one row per point, the columns a figure needs. |

`catalogue/index.csv` — checksum, size and shape of every file in the three tiers.
Rebuild with `/opt/mamba/envs/twinkle-md/bin/python scripts/15_data_index.py`.

`catalogue/drive_index.csv` — every file seen in the shared Drive folder, classified,
with its Drive id. The folder is the user's whole *Downloads* directory, not a data
folder: of 286 entries catalogued, 137 have nothing to do with Twinkle.

## Where this came from

Google Drive, folder `1b2XJaXuv3ZcI0q7kWqiNcrelkJNKwJL0` ("Downloads", owned by
surbanodominguez@gmail.com, shared with the Tufts account), pulled 28 December 2026.
Two of its subfolders held the data:

- **`Spreadsheets and Data`** — the assay workbooks (unwinding plate reads, malachite
  green hydrolysis, filter binding intensities) and the tables derived from them.
- **`mass photometry`** — Refeyn event-level CSV exports, one row per landing event.

## What is here

**raw/unwinding** — `Raw data_Unwinding_NTPs.xlsx` (README + `Raw_R1/R2/R3`, 54x68 plate
reads), `Helicase activity_Time courses_total_finall.xlsx`.
**raw/hydrolysis** — `ATPase Timepoint 9-23.xlsx` (time points by UTP concentration),
`ATPase Endpoint 10_2_24.xlsx`, `ATPase 10_17 DNA structures.xlsx`, `malachite green.xlsx`
(standard curve and reads).
**raw/binding** — `Binding Data Intensity 11.2.csv` (filter binding, 2 November 2026; the
header rows are the original export's, left as they are).
**raw/mass_photometry** — 13 event-level exports, 44 MB, 6 columns the Refeyn writes
(`frame_indices, x_coords, y_coords, contrasts, calibrated_values, fit_errors,
diffblur_errors, neareast_neighbour_distances, selections`); 2 869 to 45 319 events each.

**processed** — `tidy_helicase_timecourses.csv` (240 rows that carry their own source
workbook and sheet), `Compilation Helicase data - Compilation unwinding.tsv` (462 rows by
variant, concentration, time, replicate), `summary.csv` (amplitude, initial rate, kobs by
NTP), `twinkle_apparent_fits_summary.csv`, `global_kinetics_summary.csv`, `Rates final.xlsx`,
`twinkle_20bp_fork_kinetic_parameters.xlsx`, `NTP_unwinding_MASTER_n3.xlsx` (holds the raw
sheets *and* the fits, so it sits here rather than in `raw/`),
`Twinkle_raw_processed_data_2026-09-29.xlsx`, `MP_all_constructs_per_recording.csv`.

**plotting** — `helicase_template_UTP.csv`, `UTP_WT_dZBD_for_KaleidaGraph.xlsx`,
`oligomer_dotpanel_points_for_kaleidograph.tsv`.

The figure scripts still read `inputs/paper_archive/Data/*.csv`, which is the paper's own
frozen set of tables. Nothing here is wired into them, and nothing in `inputs/` was touched.

## What was left in Drive, and why

- **19 Refeyn `.mpr` acquisitions, about 2.3 GB.** The binaries behind the event exports.
  Too large for the repository; the CSV exports carry the event-level data.
- **`WT100.csv`, 11.4 MB.** Over the 10 MB per-file limit of the Drive connector, so this
  one recording's events are missing from `raw/mass_photometry` while its siblings are
  there. Drive id `1vvWVR_OARhNXk656890iBkNU_c5CIXLQ`.
- **`Compilation Helicase data.xlsx` and its two duplicate uploads, 16 MB each**, and the
  figure masters `MASTER SHEET_TWINKLE_FIGURES.xlsx`, `Prism_import_data.xlsx`,
  `unwinding.prism`.
- **Gels, instrument files, 44 Sanger order folders, NCBI downloads** — lab records rather
  than assay data for these two papers.
- **Teaching files, other people's coursework, literature exports, another project's
  7S RNA and CSB2 work** — not this project's.

## Open questions

1. **`diff*.csv` and `ibarra*.csv`** in the mass photometry set: the file names give no
   construct. Named as recorded; not mapped to a construct until confirmed.
2. **Drive holds duplicate uploads** of several exports (two `wt25.csv`, two `diff50.csv`,
   three copies of `Compilation Helicase data.xlsx`). One copy of each was taken.
3. **17 folders of analysis output** (`twinkle_unwinding_outputs`, `ntp_pi_run_*`,
   `binding_outputs_*`, `TWINKLE_NAR_2_data_and_code`, the three `MP_*` folders,
   `claude_mp_handoff`, `Gels and Instrument Files`) were catalogued but not opened.
   `catalogue/drive_index.csv` marks them `unknown`.
