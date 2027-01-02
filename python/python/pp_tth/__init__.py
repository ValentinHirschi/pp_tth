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
``to_csv``. Ctrl-C and the interrupt button of a notebook stop a calculation within two seconds, the complete two-loop part when its running parts allow it; the calculator stays usable.
``progress=True`` shows how far a call is.

The complete two-loop part, ``"2Re(2loop tree*)"`` and its split by light (nl) and top (nh) loops, takes CPU hours per point and needs
data: ``pp_tth.data("fetch", "--channel", "qqbar")``. Finished parts are saved, and the same call again goes on from them.

The older calls for one event (``full_virtual``, ``with_digits``, ``two_loop_light_finite``, ``full_gluon_poles``,
``two_loop_light_poles``, ``born_and_poles``, ``FullVirtualCalculator``, ``LightQuarkCalculator``) return dicts per helicity and colour.
They are here if their extension is built too, which takes long: ``just dev-install-one-event``.
"""

from importlib.util import find_spec as _find

# Two extension modules, because they need two versions of Symbolica: `_evaluation` has the calculator, `_one_event` the older calls.
# They are built by evaluation/python and by python; each puts its own next to these files, and either one works alone.
_ONE_EVENT = [
    "FullVirtualCalculator",
    "LightQuarkCalculator",
    "born_and_poles",
    "full_gluon_poles",
    "full_virtual",
    "published_anchor",
    "two_loop_light_finite",
    "two_loop_light_poles",
    "with_digits",
]
_CALCULATOR = [
    "AccuracyError",
    "BudgetError",
    "Calculator",
    "Evaluation",
    "KinematicsError",
    "LicenceError",
    "MissingDataError",
    "Parameters",
    "PpTthError",
    "PrecisionWarning",
    "Terms",
    "UnsupportedError",
    "Values",
    "__version__",
    "data",
    "licence_status",
    "progress",
    "results",
    "term_name",
    "terms",
]
__all__ = []

if _find("pp_tth._evaluation") is not None:
    from . import progress, results
    from ._calculator import Calculator, data, terms
    from ._evaluation import (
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
    from .results import Evaluation, Terms, Values

    __all__ += _CALCULATOR

if _find("pp_tth._one_event") is not None:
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

    __all__ += _ONE_EVENT


def __getattr__(name):
    for names, recipe, folder in ((_CALCULATOR, "dev-install", "evaluation/python"), (_ONE_EVENT, "dev-install-one-event", "python")):
        if name in names:
            raise ImportError(f"pp_tth.{name} is not built: run `just {recipe}` or `pip install ./{folder}` in the checkout")
    raise AttributeError(f"module 'pp_tth' has no attribute {name!r}")
