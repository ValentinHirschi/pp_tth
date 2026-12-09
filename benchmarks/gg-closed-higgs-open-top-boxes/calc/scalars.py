"""Scalar one-loop integrals A0..D0 for pv.py: three interchangeable backends, selected per run.

  live     OneLOop (libavh_olo.so built from source by external/build_externals.py), called through ctypes with
           exactly the module procedures and argument conversions of the producer's OneLOopBridge 402bf0d binding
           (a0_c, b0cc, c0cc, d0cc; real invariants passed as complex(x, 0); olo_scale(mu); olo_onshell(thr)).
  record   live, and every call (kind, exact binary64 arguments, result) is appended to a ledger.
  table    no library: every call is answered from a ledger shipped with the package (exact-argument lookup); a call
           that is not in the ledger stops the run.  This is how a fresh replay runs on a machine without OneLOop.
All three return OneLOop's (eps^0, eps^-1, eps^-2) in OneLOop's own normalisation; pv.to_raw applies r_Gamma.
"""
import ctypes
import gzip
import json
import os
from pathlib import Path

C3 = ctypes.c_double * 6     # three complex128 = OneLOop rslt(0:2) = (eps^0, eps^-1, eps^-2)


class Result:
    __slots__ = ("epsilon_0", "epsilon_minus_1", "epsilon_minus_2")

    def __init__(self, v):
        self.epsilon_0, self.epsilon_minus_1, self.epsilon_minus_2 = v


def _key(kind, args):
    return kind + ":" + ",".join(float(a).hex() if not isinstance(a, complex) else f"{a.real.hex()}|{a.imag.hex()}"
                                 for a in args)


class Live:
    name = "live"

    def __init__(self, ext=None):
        ext = ext or os.environ.get("PPTTH_EXT")
        if not ext:
            raise SystemExit("live scalars need --ext DIR (external/build_externals.py) or PPTTH_EXT")
        self.path = Path(ext) / "lib" / "libavh_olo.so"
        self.lib = ctypes.CDLL(str(self.path))
        self.ledger = None

    @staticmethod
    def _cplx(x):
        a = (ctypes.c_double * 2)(complex(x).real, complex(x).imag)
        return a

    def _call(self, sym, args):
        r = C3()
        fn = getattr(self.lib, sym)
        cargs = [self._cplx(a) for a in args]
        fn(ctypes.byref(r), *[ctypes.byref(c) for c in cargs])
        return (complex(r[0], r[1]), complex(r[2], r[3]), complex(r[4], r[5]))

    def set_renormalization_scale(self, mu):
        getattr(self.lib, "__avh_olo_dp_MOD_olo_scale")(ctypes.byref(ctypes.c_double(float(mu))))

    def set_onshell_threshold(self, thr):
        getattr(self.lib, "__avh_olo_dp_MOD_olo_onshell")(ctypes.byref(ctypes.c_double(float(thr))))

    def evaluate(self, kind, args):
        sym = {"A0": "__avh_olo_dp_MOD_a0_c", "B0": "__avh_olo_dp_MOD_b0cc", "C0": "__avh_olo_dp_MOD_c0cc",
               "D0": "__avh_olo_dp_MOD_d0cc"}[kind]
        return self._call(sym, args)


class Recorder(Live):
    name = "record"

    def __init__(self, ext=None):
        super().__init__(ext)
        self.ledger = {}
        self.mu = None

    def set_renormalization_scale(self, mu):
        self.mu = float(mu)
        super().set_renormalization_scale(mu)

    def evaluate(self, kind, args):
        v = super().evaluate(kind, args)
        self.ledger[f"mu={self.mu.hex()}|" + _key(kind, args)] = [[x.real, x.imag] for x in v]
        return v


class Table:
    name = "table"

    def __init__(self, ledgers):
        self.ledger = {}
        for p in ledgers:
            self.ledger.update(json.loads(gzip.decompress(Path(p).read_bytes())))
        self.mu = None
        self.hits = 0

    def set_renormalization_scale(self, mu):
        self.mu = float(mu)

    def set_onshell_threshold(self, thr):
        pass

    def evaluate(self, kind, args):
        k = f"mu={self.mu.hex()}|" + _key(kind, args)
        if k not in self.ledger:
            raise SystemExit(f"scalar call not in the shipped ledger: {k}")
        self.hits += 1
        return tuple(complex(*x) for x in self.ledger[k])


_B = {"backend": None}


def use(backend):
    _B["backend"] = backend


def backend():
    return _B["backend"]


def set_renormalization_scale(mu):
    _B["backend"].set_renormalization_scale(mu)


def set_onshell_threshold(thr):
    _B["backend"].set_onshell_threshold(thr)


def one_point(m):
    return Result(_B["backend"].evaluate("A0", [complex(m)]))


def two_point(p, m0, m1):
    return Result(_B["backend"].evaluate("B0", [complex(float(p), 0.0), complex(m0), complex(m1)]))


def three_point(p1, p2, p3, m0, m1, m2):
    return Result(_B["backend"].evaluate("C0", [complex(float(x), 0.0) for x in (p1, p2, p3)] + [complex(m0), complex(m1), complex(m2)]))


def four_point(p1, p2, p3, p4, p12, p23, m0, m1, m2, m3):
    return Result(_B["backend"].evaluate("D0", [complex(float(x), 0.0) for x in (p1, p2, p3, p4, p12, p23)]
                                         + [complex(m) for m in (m0, m1, m2, m3)]))
