"""pp_tth: QCD matrix elements of p p > t t~ H, tree, one loop and two-loop parts.

>>> import pp_tth
>>> calc = pp_tth.Calculator(precision=1e-6)
>>> point = ["2343056035488559/281474976710656", "-759/625", "-11531/5000", "-57999/20000", "-4131/2500"]
>>> out = calc.evaluate(invariants=point, channel="gg", terms=["|tree|^2", "2Re(1loop tree*)"])
>>> out["2Re(1loop tree*)"]        # one row per point, one column per power of eps  # doctest: +SKIP
>>> out.powers["2Re(1loop tree*)"]
[-2, -1, 0, 1]

``pp_tth.terms()`` lists the terms and what is there for which channel and scheme. ``evaluate(..., detailed=True)`` gives errors, all
digits and the failures point by point. Results show themselves as tables in Jupyter and marimo and have ``to_text``, ``to_json`` and
``to_csv``. Ctrl-C and the interrupt button of a notebook stop a calculation within two seconds; the calculator stays usable.
``progress=True`` shows how far a call is.

The calls for one event (``full_virtual``, ``with_digits``, ``two_loop_light_finite``, ``full_gluon_poles``, ``two_loop_light_poles``,
``born_and_poles``, ``FullVirtualCalculator``, ``LightQuarkCalculator``) are here too; they return dicts per helicity and colour.
"""

from importlib.util import find_spec as _find

# Two extension modules, because they need two versions of Symbolica: `_one_event` in this package has the calls for one event,
# `pp_tth_evaluation` the calculator. `just dev-install` installs both; this package works without the second, which then is missing only for the calculator.
from ._one_event import (
    FullVirtualCalculator,
    LightQuarkCalculator,
    born_and_poles,
    full_gluon_poles,
    full_virtual,
    published_anchor,
    two_loop_light_finite,
    two_loop_light_poles,
    with_digits,
)

if _find("pp_tth_evaluation") is not None:
    from pp_tth_evaluation import (
        AccuracyError,
        BudgetError,
        KinematicsError,
        LicenceError,
        MissingDataError,
        Parameters,
        PpTthError,
        PrecisionWarning,
        UnsupportedError,
        __version__,
        licence_status,
        term_name,
    )

    from . import progress, results
    from ._calculator import Calculator, terms
    from .results import Evaluation, Terms, Values
else:

    def __getattr__(name):
        if name in __all__:
            raise ImportError(f"pp_tth.{name} needs the module pp_tth_evaluation: run `just dev-install` or `pip install ./evaluation/python` in the checkout")
        raise AttributeError(f"module 'pp_tth' has no attribute {name!r}")


__all__ = [
    "AccuracyError",
    "BudgetError",
    "Calculator",
    "Evaluation",
    "FullVirtualCalculator",
    "KinematicsError",
    "LicenceError",
    "LightQuarkCalculator",
    "MissingDataError",
    "Parameters",
    "PpTthError",
    "PrecisionWarning",
    "Terms",
    "UnsupportedError",
    "Values",
    "__version__",
    "born_and_poles",
    "full_gluon_poles",
    "full_virtual",
    "licence_status",
    "progress",
    "published_anchor",
    "results",
    "term_name",
    "terms",
    "two_loop_light_finite",
    "two_loop_light_poles",
    "with_digits",
]
