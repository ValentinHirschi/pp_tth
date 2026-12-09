#!/usr/bin/env bash
# Portable single-command replay of the independent high-precision 3t1g cut-refinement audit.
# Dependencies: g++ (GCC >= 12 with libquadmath), python3 with numpy and mpmath (optional gmpy2 for speed).
# Single-threaded BLAS/OpenMP, at most 2 local single-thread workers, zero bytecode generation.
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PY="${PYTHON:-<PYTHON>}"

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1

echo "=== 1. Verify pre-comparison protocol digest ==="
(cd "$HERE/protocol" && sha256sum -c pre_comparison_protocol.sha256)

echo "=== 2. Compile precision-templated C++ solver (float64 / float80 / float128) ==="
g++ -O3 -std=gnu++17 -Wall -Wextra "$HERE/src/box3t1g_hp.cpp" -lquadmath -o "$HERE/src/box3t1g_hp"

echo "=== 3. Run pre-comparison independent high-precision campaign ==="
"$PY" -B "$HERE/src/01_run_independent_campaign.py"

echo "=== 4. Run post-comparison audit against release ae36ad8 and first review ==="
"$PY" -B "$HERE/src/02_post_comparison_audit.py"

echo "=== Replay complete ==="
