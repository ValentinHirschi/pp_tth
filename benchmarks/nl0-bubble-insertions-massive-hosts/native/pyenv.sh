# source me: PY = python with numpy + mpmath (+ sympy) from the offline uv cache; single-thread BLAS; no bytecode
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
PY="uv run --offline --no-project --with numpy --with mpmath --with sympy python3 -B"
