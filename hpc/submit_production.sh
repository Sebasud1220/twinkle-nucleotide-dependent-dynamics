#!/bin/bash
# Gate: production starts only if (1) the project owner created config/PRODUCTION_APPROVED and (2) all 15 pilots passed QC.
set -euo pipefail; source hpc/site.sh; cd "$TWINKLE_ROOT"
[ -f config/PRODUCTION_APPROVED ] || { echo "REFUSED: config/PRODUCTION_APPROVED is missing. It must be created by the project owner after reading reports/RESOURCES.md."; exit 1; }
bad=0; for i in $(seq 15); do cell "$i"; f="simulations/$COND/rep$REP/qc_pilot.json"; grep -q '"pass": true' "$f" 2>/dev/null || { echo "REFUSED: no passing pilot QC for $COND rep$REP"; bad=1; }; done; [ $bad -eq 0 ]
mkdir -p simulations/logs; sbatch hpc/production.sbatch
