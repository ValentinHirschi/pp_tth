"""Native sector 151 (paper T1 sector 93) in the generic five-slot one-loop family.

Sector 151 = canonical lines {0,1,2,4,7}: the massless k-bubble K=(k-p1)^2
[line 4], L=(k-l)^2 [line 2] inside the outer box N=l^2, A=(l-P)^2,
C=(l-pt)^2-1.  B=(l-P+ptbar)^2-1 [line 6] only occurs as a numerator.  Every
word becomes G0 * sum c(eps) J[aA,aN,aB,aC,f] with Ft^(f+eps), Ft=-(l-p1)^2-i0.

The family code is the committed ``sector87_family`` unchanged (it is generic
in the five slots A,N,B,C,Ft; scaleless subsets {Ft}, {N,Ft}, {A,Ft}; {C,Ft} is
not scaleless since (pt-p1)^2 = t13).  Only ``SECTOR`` and the default sector
of ``BubbleMap`` differ.  Importing this module aliases ``sector87_family`` to
it (see ``sector151_rebind``).
"""

import sys
import types

import sector87_family as _f87
from sector87_family import *  # noqa: F401,F403
from sector87_family import ROOT, mask  # noqa: F401  (explicit for linters)

import sector151_rebind

SECTOR = 151


class BubbleMap(_f87.BubbleMap):
    def __init__(self, kin, sector=SECTOR):
        super().__init__(kin, sector)


class _Forwarding(types.ModuleType):
    """Assignments to shared names (e.g. a negative control patching ``bubble_factor``)
    also reach the committed module whose functions use them."""

    def __setattr__(self, name, value):
        super().__setattr__(name, value)
        if name not in _OWN and hasattr(_f87, name):
            setattr(_f87, name, value)


_OWN = {"SECTOR", "BubbleMap"}
sys.modules[__name__].__class__ = _Forwarding
sector151_rebind.alias("sector87_family", sys.modules[__name__])
