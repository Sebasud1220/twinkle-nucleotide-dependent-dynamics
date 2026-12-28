# Edit once for your cluster; every job sources this file.
export TWINKLE_ROOT="${TWINKLE_ROOT:-$PWD}"           # project folder on the cluster
export TWINKLE_PY="${TWINKLE_PY:-$HOME/miniforge3/envs/twinkle-md/bin/python}"
export PLATFORM="${PLATFORM:-CUDA}"
CONDS=(Apo ATP UTP CTP dGTP)
cell() { COND=${CONDS[$(( ($1-1) / 3 ))]}; REP=$(( ($1-1) % 3 + 1 )); }   # array index 1-15 -> condition, replica
