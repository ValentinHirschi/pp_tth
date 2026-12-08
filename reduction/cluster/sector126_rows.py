"""[sector126 release version of checks/native-campaign/s126-outer-next-xy/t1_rows.py:
reads the pinned extract (sector126_pinned) instead of the ancillary files.]

Literal published T1 rows of the sector-126 tree as X/Y outer integrands.

Paper loops in the top-crossed D0937 routing: K=P-l (outer) and Lp=l-k-p2 (inner):
z1=(l-P)^2=-y, z2=d7, z3=d8, z4=l^2, z5=C=(k-p1)^2, z6=B, z7=A, z9=(l-p1)^2=-x.
Mu11 is read from the published muijs.m (it involves z1,z2,z3,z4,z9 only).
"""

import re
from fractions import Fraction as Q
from math import factorial

from sector126_family import NV, mono, padd, pmul, power_ratio, ppow, pscale, triangle_parts

ROWS_126 = [1, 2, 3, 4, 5, 6, 7, 8, 12, 13, 14, 15, 16, 18, 19, 21,
            37, 38, 45, 46, 47, 48, 49, 50, 51, 52, 80, 81]


def paper_chart(chart):
    h, s, t13, t14, t23, t24 = map(Q, chart)
    return {"v12": s + t13 + t23 - 2 - h, "v23": s + t14 + t24 - 2 - h, "v34": t13 - 1,
            "v45": s, "v15": t24 - 1, "mTsq": Q(1), "qsq": h}


class Ex:
    """sum over (z exponent tuple of 11, root) -> field coefficient."""

    def __init__(self, t):
        self.t = {k: v for k, v in t.items() if v}

    def __add__(a, b):
        out = dict(a.t)
        for k, v in b.t.items():
            out[k] = out[k] + v if k in out else v
        return Ex(out)

    def __neg__(a):
        return Ex({k: -v for k, v in a.t.items()})

    def __sub__(a, b):
        return a + (-b)

    def __mul__(a, b):
        out = {}
        for (za, ra), x in a.t.items():
            for (zb, rb), y in b.t.items():
                if ra and rb:
                    raise ValueError("two roots in one product")
                k = (tuple(i + j for i, j in zip(za, zb)), ra or rb)
                out[k] = out[k] + x * y if k in out else x * y
        return Ex(out)

    def inverse(a):
        if len(a.t) != 1:
            raise ValueError("division by a sum")
        (z, r), v = next(iter(a.t.items()))
        if r:
            raise ValueError("division by a root")
        return Ex({(tuple(-i for i in z), None): 1 / v})

    def __pow__(a, n):
        if n < 0:
            return a.inverse() ** (-n)
        out = Ex({((0,) * 11, None): a.t and next(iter(a.t.values())) * 0 + 1})
        for _ in range(n):
            out = out * a
        return out


class Parser:
    TOK = re.compile(r"\s*(?:(\d+)|([A-Za-z][A-Za-z0-9]*)|(.))")

    def __init__(self, text, env):
        self.toks = [m.groups() for m in self.TOK.finditer(text) if any(m.groups())]
        self.i = 0
        self.env = env

    def peek(self):
        return self.toks[self.i][2] if self.i < len(self.toks) else None

    def parse(self):
        v = self.expr()
        if self.i != len(self.toks):
            raise ValueError("trailing input")
        return v

    def expr(self):
        v = self.term()
        while self.peek() in ("+", "-"):
            op = self.toks[self.i][2]
            self.i += 1
            w = self.term()
            v = v + w if op == "+" else v - w
        return v

    def starts_atom(self):
        if self.i >= len(self.toks):
            return False
        num, name, op = self.toks[self.i]
        return num is not None or name is not None or op == "("

    def term(self):
        v = self.unary()
        while self.peek() in ("*", "/") or self.starts_atom():
            if self.starts_atom():  # Mathematica implicit product
                v = v * self.unary()
                continue
            op = self.toks[self.i][2]
            self.i += 1
            w = self.unary()
            v = v * w if op == "*" else v * w.inverse()
        return v

    def unary(self):
        if self.peek() == "-":
            self.i += 1
            return -self.unary()
        v = self.atom()
        if self.peek() == "^":
            self.i += 1
            paren = self.peek() == "("
            if paren:
                self.i += 1
            neg = self.peek() == "-"
            if neg:
                self.i += 1
            n = int(self.toks[self.i][0])
            self.i += 1
            if paren:
                if self.peek() != ")":
                    raise ValueError("bad exponent")
                self.i += 1
            v = v ** (-n if neg else n)
        return v

    def atom(self):
        num, name, op = self.toks[self.i]
        self.i += 1
        if op == "(":
            v = self.expr()
            if self.peek() != ")":
                raise ValueError("unmatched parenthesis")
            self.i += 1
            return v
        if num is not None:
            return self.env["const"](int(num))
        return self.env["symbol"](name)


def published_rows(pinned, chart, e, field):
    """Parse every needed row into Ex objects over the field at kinematics chart and regulator e."""
    kin = {k: field(v) for k, v in paper_chart(chart).items()}
    zero = (0,) * 11

    def const(c):
        return Ex({(zero, None): field(c)})

    def symbol(name, mu=None):
        if name == "ep":
            return Ex({(zero, None): e})
        if name in kin:
            return Ex({(zero, None): kin[name]})
        if re.fullmatch(r"z\d+", name):
            z = [0] * 11
            z[int(name[1:]) - 1] = 1
            return Ex({(tuple(z), None): field(1)})
        if name.startswith("sqrt"):
            return Ex({(zero, name): field(1)})
        if name == "Mu11":
            return mu11
        raise ValueError(f"unknown symbol {name}")

    env = {"const": const, "symbol": symbol}
    mu11 = Parser(pinned["mu11"], env).parse()
    rows = [(pinned["rows"][str(r)]["powers"], pinned["rows"][str(r)]["insertion"]) for r in ROWS_126]
    out = {}
    for r, (powers, ins) in zip(ROWS_126, rows):
        powers = tuple(map(int, powers.split(",")))
        mask = sum(1 << k for k, v in enumerate(powers) if v > 0)
        if mask & ~126:
            raise ValueError(f"row {r} leaves the sector-126 tree")
        value = Parser(" ".join(ins.split()), env).parse()
        value = value * Ex({(tuple(-p for p in powers), None): field(1)})
        out[r] = {"powers": powers, "mask": mask, "insertion": " ".join(ins.split()), "expr": value}
    return out, mu11


def bubble_ratio(p, q, e, F):
    """int 1/(A^p C^q) divided by B11 for the same momentum, times the power of the scale."""
    return ((-1) ** (p + q) * power_ratio(e, p + q - 2) * power_ratio(1 - e, 1 - p)
            * power_ratio(1 - e, 1 - q)
            / (F(factorial(p - 1) * factorial(q - 1)) * power_ratio(2 - 2 * e, 2 - p - q)))


def row_integrand(expr, outer, e):
    """Return {root: X- or Y-integrand polynomial} for one parsed row."""
    F = outer.F
    out = {}
    for (z, root), coef in expr.t.items():
        if any(z[i] for i in (7, 9, 10)) or any(z[i] > 0 for i in (4, 5, 6)):
            raise ValueError("unexpected inner numerator or ISP in a published row")
        c, b, a = -z[4], -z[5], -z[6]
        if c == 0:
            continue  # scaleless null bubble
        if a and b:
            inner = triangle_parts(a, b, c, e, outer)
        elif a == 0 and outer.family == "Y":
            ex = [0] * NV
            ex[3] = 2 - b - c
            inner = mono(ex, bubble_ratio(b, c, e, F))
        elif b == 0 and outer.family == "X":
            ex = [0] * NV
            ex[3] = 2 - a - c
            inner = mono(ex, bubble_ratio(a, c, e, F))
        else:
            continue
        # Outer factors: z1=-y, z2=P2, z3=P3, z4=P1, z9=-x.
        if any(v < 0 for v in (z[0], z[8])):
            raise ValueError("unexpected outer propagator power")
        term = pmul(inner, mono((z[3], z[1], z[2], 0, 0), coef))
        term = pmul(term, ppow(pscale(outer.y, F(-1)), z[0], F(1)))
        term = pmul(term, ppow(pscale(outer.x, F(-1)), z[8], F(1)))
        out[root] = padd(out.get(root, {}), term)
    return out


def root_radicands(pinned, chart):
    """Exact radicands of the published square roots at the top-crossed paper chart."""
    kin = {k: v for k, v in paper_chart(chart).items()}
    zero = (0,) * 11
    env = {"const": lambda c: Ex({(zero, None): Q(c)}),
           "symbol": lambda n: Ex({(zero, None): kin[n]})}
    out = {}
    for name, body in pinned["roots"].items():
        try:
            v = Parser(" ".join(body.split()), env).parse()
        except KeyError:
            continue
        out[name] = v.t.get((zero, None), Q(0))
    return out
