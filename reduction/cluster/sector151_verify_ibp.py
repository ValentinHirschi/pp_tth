"""Independent two-loop IBP checks of the sector-151 tables.

The committed ``sector87_verify_ibp`` run with sector-151 bindings: two-loop
k-IBPs of the own 11-scalar-product family mapped through the bubble at two
rational eps (term-by-term zero), l-IBPs reduced by a fresh Laporta solve,
table holdouts against fresh eliminations, and the two negative controls (one
bubble coefficient and one table cell times 1+1e-6 must be rejected).

    python -B sector151_verify_ibp.py TABLES.json.gz OUT.json
"""

import sector151_family  # noqa: F401
import sector151_masters  # noqa: F401
import sector151_rebind
import sector151_tables  # noqa: F401

sector151_rebind.adopt("sector87_verify_ibp", globals())
import sector151_weights  # noqa: E402,F401

if __name__ == "__main__":
    main()  # noqa: F821
