"""Use the same reduction order for portable binary64 fixtures on CPython 3.11–3.14."""

from functools import reduce
from operator import add


def ordered_sum(values, start=0):
    # The builtin changed floating-point accumulation in 3.12 and 3.14.
    return reduce(add, values, start)
