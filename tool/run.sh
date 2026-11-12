#!/usr/bin/env bash
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
threads="${3:-8}"
export OMP_NUM_THREADS="$threads"
export OMP_WAIT_POLICY=ACTIVE
export GOMP_SPINCOUNT=300000
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
if [ ! -x "$HERE/treebuild" ]; then "$HERE/build.sh"; fi
exec "$HERE/treebuild" "$1" "$2" "$threads"
