"""Independent scalar evaluation using the published inner table and Laporta plan."""

from fractions import Fraction
from functools import cache
from pathlib import Path

from shared import CHARTS

# isort: split
import sector94_158_map as native

H = Fraction(CHARTS["fixed_mass_paper1"][0])


@cache
def setup(fixed, mask, alternate=False):
    base = Path(fixed)
    inner, words = native.load_inner(base / f"inner-{mask}.json.gz")
    suffix = "-alternate" if alternate else ""
    plan = native.load_plan(base / f"plan-{mask}{suffix}.json.gz")
    return inner, words, plan


def exact(fixed, mask, chart, eps, words):
    inner, all_words, plan = setup(fixed, mask)
    selected = {w: all_words[w] for w in words}
    values, residuals, roots, _ = native.evaluate_map(
        mask, inner, selected, plan, list(map(Fraction, chart)), Fraction(eps), Fraction
    )
    if any(any(v) for v in residuals.values()):
        raise ValueError("nonzero pairing residual in the scalar Laporta solve")
    return values, roots
