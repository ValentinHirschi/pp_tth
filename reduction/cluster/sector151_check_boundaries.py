"""Two-boundary consistency of the sector-151 scalar series and the two corner words.

The committed ``sector87_check_boundaries`` run with sector-151 bindings: per
word and order |s4 - s0| within the combined L1 estimate, the two corner words
(rows 43/44) against the published kernels, the sector-213 provenance check of
both transports applied to rows 7, 8, 17, 20, 43, 44, the measured s4 - s0 of
those rows per weight, and verify_basis.

    python -B sector151_check_boundaries.py SCALARS_500 SCALARS_P1 --output OUT.json
"""

import sector151_family  # noqa: F401
import sector151_masters  # noqa: F401
import sector151_rebind

sector151_rebind.adopt("sector87_check_boundaries", globals())

if __name__ == "__main__":
    main()  # noqa: F821
