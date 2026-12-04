#!/bin/bash
# Run every set in order. Usage: bash 04_run_all.sh WORKDIR
set -euo pipefail
W=$1
export MAMBA_ROOT_PREFIX=/opt/mm/root
for s in sim_bareilly ecoli_1405WAEXK campylobacter_0810PADBR bareilly_1203NYJAP listeria_1408MLGX6 enteritidis_sent14b; do
  echo "== $s $(date -u +%FT%TZ)"
  /opt/mm/bin/micromamba run -n study python -I "$(dirname "$0")/03_run_snippy.py" "$s" "$W"
done
echo "== all done $(date -u +%FT%TZ)"
