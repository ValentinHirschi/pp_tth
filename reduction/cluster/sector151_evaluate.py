"""Sector-151 words through the six archived T1 canonical masters (rows 7,8,17,20,43,44).

The committed ``sector87_evaluate`` (exact 6x6 master matrix over truncated
Laurent series, word series, signed series, numeric inverse) run with
sector-151 bindings.
"""

import sector151_family  # noqa: F401
import sector151_masters  # noqa: F401
import sector151_rebind
import sector151_tables  # noqa: F401

sector151_rebind.adopt("sector87_evaluate", globals())
