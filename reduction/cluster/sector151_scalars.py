"""Per-word scalar Laurent series (eps^-4..1, both T1 boundaries) of the 571 sector-151 words.

The committed ``sector87_scalars`` run with sector-151 bindings.

    python -B sector151_scalars.py TABLES.json.gz OUT.json.gz [--point ...] [--timing T.json]
"""

import sys

import sector151_family  # noqa: F401
import sector151_masters  # noqa: F401
import sector151_rebind
import sector151_tables  # noqa: F401
import sector151_evaluate  # noqa: F401

sector151_rebind.adopt("sector87_scalars", globals())
import sector151_weights  # noqa: E402,F401

_main_reused = main  # noqa: F821


def main():  # noqa: F811
    _main_reused()
    out = [a for a in sys.argv[1:] if not a.startswith("-") and a.endswith(".gz")][1]
    sector151_rebind.relabel_gz(out, "ttH-sector151-scalar-points-v1", None,
                                {"reused_code": "sector87_scalars.py (sha256 pinned in sector151_rebind.PINNED)"})


if __name__ == "__main__":
    main()
