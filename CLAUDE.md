# Twinkle WT MD — working rules

Start every session with `STATUS.md`, then `DECISIONS.md`. Read `MANUSCRIPT_CONTEXT.md` instead of the PDF.

## Hard limits
- Conditions: WT Apo, ATP, UTP, CTP, dGTP. On 2026-12-25 the user extended the scope to modelling of ΔZBD, ΔCTT, Δcap and Δtail (after the paper and talk). No PPGG or other mutants, no other nucleotides, no further scope change without approval. Production runs always need separate approval.
- **No production MD without the user's explicit approval** (`hpc/submit_production.sh` refuses unless `config/PRODUCTION_APPROVED` exists; only the user creates it).
- `inputs/` is read-only. Never edit originals.
- Never fabricate results, plots or motions. Figures and movies read real trajectories only and refuse test data for publication output.
- Never compute coupling efficiencies from the manuscript's unmatched assays.

## Conventions
- Python: `/opt/mamba/envs/twinkle-md/bin/python` (rebuild from `environment.yml`).
- Residue numbers are human Q96RR1 everywhere. AF3 = seqid + 31; 8E2L (Lates) = human + 120.
- All constants (regions, motifs, colours, conditions) live in `config/project.py`; run parameters in `config/md.yaml`.
- Replica = unit of replication. Six sites in a ring are not independent.
- Scripts are numbered, idempotent, and skip finished outputs unless `--force`.
- Never load trajectories into the LLM context; scripts write CSV/JSON summaries.
- Update `STATUS.md` after each milestone.
