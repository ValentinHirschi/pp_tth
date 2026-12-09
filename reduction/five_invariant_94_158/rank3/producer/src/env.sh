export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MALLOC_MMAP_THRESHOLD_=33554432
PY="uv run --no-project --offline --with numpy --with sympy --with mpmath python -B"
FIT_PRIMES="2147482951 2147482949 2147482943 2147482937 2147482921 2147482877"
HOLD_PRIMES="2147482819 2147482817"
ALT_PRIME=2147482801
A=w0_1_2_1_2_0_m1_1_0_0_m2   # ptbar rank 1 (d7), largest |500 GeV contribution| of all 171 rank-3 words
B=w0_1_1_1_3_0_m2_1_0_m1_0   # ptbar rank 3 (d7^2 k.ptbar), h^3, largest ptbar-3 word
C=w0_1_2_1_2_0_m2_1_0_0_m1   # ptbar rank 2 (d7^2), largest ptbar-2 word
D=w0_1_2_1_2_0_0_1_m1_0_m2   # ptbar rank 0 (k.pt), h-independent, 2nd largest overall
E=w0_1_2_1_2_0_0_1_0_m1_m2   # ptbar rank 1 (k.ptbar), 3rd largest overall
