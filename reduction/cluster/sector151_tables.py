"""Exact reduction tables c_{J,m}(eps) for sector 151 at one rational chart.

Runs the committed ``sector87_tables`` (exact one-loop Laporta at rational eps
samples + Thiele, each coefficient accepted on 3 further samples) with the
sector-151 masters below and sector-151 bindings (``sector151_rebind``).  The
crossing is derived exactly before any row is used
(``sector151_masters.row_terms`` calls ``derive_crossing``).

    python -B sector151_tables.py OUT.json.gz [--point 500_GeV|fixed_mass_paper1] [--workers N] [--timing T.json]
"""

import sys

import sector151_family  # noqa: F401
import sector151_masters  # noqa: F401
import sector151_rebind

MASTERS = (
    (0, 0, 0, 1, 0),  # bubble {C,Ft}, f=0      (T1 rows 7,8)
    (0, 0, 0, 1, 1),  # bubble {C,Ft}, f=1
    (1, 0, 0, 1, 0),  # triangle {A,C,Ft}       (T1 row 17)
    (1, 1, 0, 0, 0),  # triangle {A,N,Ft}       (T1 row 20)
    (1, 1, 0, 1, 0),  # box {A,N,C,Ft}, f=0     (T1 rows 43,44)
    (1, 1, 0, 1, 1),  # box f=1
)
sector151_rebind.adopt("sector87_tables", globals(), MASTERS=MASTERS)
import sector151_weights  # noqa: E402,F401  (aliases sector87_weights for the reused lazy import)

_main_reused = main  # noqa: F821


def main():  # noqa: F811
    _main_reused()
    out = next(a for a in sys.argv[1:] if not a.startswith("-") and a.endswith(".gz"))
    sector151_rebind.relabel_gz(out, "ttH-sector151-one-loop-fractional-reduction-v1", {"sector87_words": "sector151_words"},
                                {"reused_code": "sector87_tables.py (sha256 pinned in sector151_rebind.PINNED)"})


if __name__ == "__main__":
    main()
