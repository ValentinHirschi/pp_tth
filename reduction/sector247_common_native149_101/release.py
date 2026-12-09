"""Complete grouped native-247 row on native masks 149 and 101 = T1 sectors 85 and 147, rows T1[17] and T1[22], at the
archived 500 GeV point.  Standard library only (no mpmath, no network, no temporary files).

From the tracked package files (exact Q(eps) coefficients, fresh-field modular ledgers, literal T1 tables, producer and
reviewer reference numbers, provenance) and the tracked repository inputs (D0409 transports s4/s0, the e951f88 native
planar master bank, the scalar-request kinematics, the published subsector roots, the released five-line fixture and the
released D0409 complete-215 / S95 fixtures), this script

  * verifies MANIFEST.sha256 (every shipped file and every repository input, complete, nothing extra);
  * derives the crossing of native 247 onto T1 223, native 149 -> T1 sector 85 -> row 17 and native 101 -> T1 sector 147
    -> row 22, the 36 rows below T1 223, the parents {245, 215, 183} / {245, 231, 119}, the mids {151, 181, 213} /
    {103, 117, 229} and their routing;
  * checks the literal basis.m rows T1[17] = eps^3 (qsq + v12 - v34)/z5 and T1[22] = eps^3 sqrtG3/z5, the exact c17 and G3
    on the crossed chart, the principal positive sqrtG3 against the published roots and the released D0409 linear map;
  * checks the CRT reconstruction threshold M > 2 H^2 of the four fits and the lowest eps orders;
  * re-evaluates the exact coefficients modulo the ledger primes (complete class = same-order sum of single-parent shares
    in the default chain, with alternate pivoting and in the k-alt 247 ordering; non-feeding parent; doubled parents;
    truncated mid parents; dropped mids; mixed-order and omitted-parent counterexamples; modular pole files);
  * compares the mid functions with the released five-line fixture;
  * contracts the complete class with four master sources (s4, s0, the e951f88 bank and the reviewer's transport-free
    analytic masters): both flavours, total / induced / direct, every raw order, the exp(2 gamma_E eps) measure,
    transport radii, the eps^-3 bound of T1[22] from its tabulated zero weight 1 in GeV^-2;
  * forms the binary64 top-mass control, the exact spin / orientation ledger (total kind) and scores the reviewer's
    induced/direct split (supplied by the review, not recomputed);
  * runs the D0409 complete-215 / S95 convention anchor, the contraction-level negative controls, counts the public row
    union, compares with the producer and the frozen blind predictions, scans every shipped text for private strings,
    and compares everything with the tracked projections.json (or writes one with --output).

    python3 -B -I reduction/sector247_common_native149_101/release.py
    python3 -B -I reduction/sector247_common_native149_101/release.py --output OUT/projections.json
"""
import argparse
import ast
import gzip
import hashlib
import json
import math
import re
import sys
import time
from decimal import Decimal as D, getcontext, localcontext
from fractions import Fraction as Q
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
PKG = "reduction/sector247_common_native149_101"
PREC = 80
getcontext().prec = PREC

INPUTS = {
    "table": "benchmarks/two-loop-D0409-matched-masters.json",
    "alternate": "benchmarks/two-loop-D0409-independent-sources.json",
    "bank": "benchmarks/oracle/native_planar/bank-archived.json.gz",
    "requests": "benchmarks/two-loop-D0496-D0937-family-scalar-requests.json",
    "roots": "benchmarks/two-loop-D0409-subsector-roots.json",
    "five_line": "reduction/sector247_common_five_line/coefficients.json.gz",
    "d0409_215": "reduction/fixtures/two-loop-gg-d0409-complete-215-ordinary.json.gz",
    "d0409_215_physical": "reduction/fixtures/two-loop-gg-d0409-complete-215-physical.json",
    "s95": "reduction/fixtures/two-loop-gg-d0409-complete-95-ordinary.json.gz",
}
FIXTURES = ("coefficients.json.gz", "ledger.json.gz", "paper-tables.json", "producer.json", "review.json")
SHIPPED = ("README.md", "build.py", "provenance.py", "release.py", "test_release.py", "verify_archive.py",
           "provenance.json", "projections.json", "clean-replay.json") + FIXTURES
MANIFEST = "MANIFEST.sha256"
MT_DEC = Q(1733, 10)
MT_BIN64 = Q(3048725841497293, 17592186044416)           # float(173.3).as_integer_ratio()
FLAVOURS = ("n_l^1", "n_l^0")
KINDS = ("total", "induced", "direct")
SOURCES = ("s4", "s0", "bank", "analytic")
TOP = 247
# target -> (T1 row, T1 sector, eps power of the basis.m factor, raw direction, divisor name)
TARGETS = {"149": (17, 85, 3, "X149", "c17"), "101": (22, 147, 3, "X101", "sqrtG3")}
EXPECTED_LINE_MAP = {1: 1, 2: 4, 3: 5, 5: 7, 6: 8, 7: 2, 8: 3}
EXPECTED_CENSUS = {"149": {"sources": [245, 215, 183], "mids": [151, 181, 213], "unreachable": [157],
                           "routing": {151: [215, 183], 181: [245, 183], 213: [245, 215]}},
                   "101": {"sources": [245, 231, 119], "mids": [103, 117, 229], "unreachable": [109],
                           "routing": {103: [231, 119], 117: [245, 119], 229: [245, 231]}}}
MIDS = {"149": ("151", "181", "213"), "101": ("117", "229")}
MASTER_FREE_MID = {"101": "103"}
UNIT = {"149": [1, 0, 1, 0, 1, 0, 0, 1, 0, 0, 0], "101": [1, 0, 1, 0, 0, 1, 1, 0, 0, 0, 0]}
ROW_TEXT = {17: "Topology[{1, 0, 1, 0, 1, 0, 1, 0, 0, 0, 0}, Insertion[(ep^3*(qsq + v12 - v34))/z5]]",
            22: "Topology[{1, 1, 0, 0, 1, 0, 0, 1, 0, 0, 0}, Insertion[(ep^3*sqrtG3)/z5]]"}
PUBLIC_ROWS_AT_PARENT = 28
PRECISION = 24


class ReleaseError(Exception):
    pass


def check(cond, msg):
    if not cond:
        raise ReleaseError(msg)


def sha256_bytes(b):
    return hashlib.sha256(b).hexdigest()


# ----------------------------------------------------------------------------------------------- numerics (stdlib)
def dec(x):
    """Fraction / int / str / Decimal -> Decimal at the working precision."""
    if isinstance(x, D):
        return +x
    if isinstance(x, str):
        return +D(x)
    x = Q(x)
    return D(x.numerator) / D(x.denominator)


def fmt(x, n=PRECISION):
    x = dec(x)
    if not x:
        return "0"
    s = f"{x:.{n - 1}e}"
    mant, exp = s.split("e")
    return f"{mant}e{int(exp)}"


def pi_dec():
    with localcontext() as c:
        c.prec = PREC + 10
        lasts, t, s, n, na, d_, da = 0, D(3), D(3), 1, 0, 0, 24
        while s != lasts:
            lasts = s
            n, na = n + na, na + 8
            d_, da = d_ + da, da + 32
            t = (t * n) / d_
            s += t
    return +s


def euler_gamma_dec():
    """Brent-McMillan: gamma = U/V - O(exp(-4n)); n = 60 gives ~1e-104."""
    with localcontext() as c:
        c.prec = PREC + 30
        n = 60
        nn = D(n * n)
        a = -D(n).ln()
        b = D(1)
        u, v = a, D(1)
        tiny = D(10) ** (-(PREC + 25))
        k = 1
        while True:
            b = b * nn / (k * k)
            a = (a * nn / k + b) / k
            u += a
            v += b
            if k > n and abs(a) < tiny * abs(u) and b < tiny * v:
                break
            k += 1
        return +(u / v)


PI = pi_dec()
GAMMA_E = euler_gamma_dec()
# Cross-check values (first 60 digits of pi and of Euler's constant; standard references).
PI_REF = "3.14159265358979323846264338327950288419716939937510582097494"
GAMMA_REF = "0.577215664901532860606512090082402431042159335939923598805767"
check(abs(PI - D(PI_REF)) < D("1e-59") and abs(GAMMA_E - D(GAMMA_REF)) < D("1e-59"), "pi / gamma_E constants")


def with_exp(by_order):
    """Finite part of e^{2 gamma_E eps} * sum_k c_k eps^k (k <= 0)."""
    g = 2 * GAMMA_E
    return sum((dec(c) * g ** (-k) / math.factorial(-k) for k, c in by_order.items() if k <= 0), D(0))


def sqrt_q(x):
    return Q(dec(x).sqrt())


# ----------------------------------------------------------------------------------------------- exact algebra
def rat(pair):
    return [Q(x) for x in pair[0]], [Q(x) for x in pair[1]]


def pmul(a, b):
    out = [Q(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i + j] += x * y
    return out


def padd(a, b, s=1):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) + s * (b[i] if i < len(b) else 0) for i in range(n)]


def radd(a, b, s=1):
    (n1, d1), (n2, d2) = a, b
    return padd(pmul(n1, d2), pmul(n2, d1), s), pmul(d1, d2)


def rational_equal(a, b):
    return not any(padd(pmul(a[0], b[1]), pmul(b[0], a[1]), -1))


def laurent(num, den, high):
    """Exact Laurent coefficients {k: Fraction} of num/den for k <= high."""
    if not any(num):
        return {}
    vn = next(i for i, x in enumerate(num) if x)
    vd = next(i for i, x in enumerate(den) if x)
    n, d = num[vn:], den[vd:]
    v = vn - vd
    terms = high - v + 1
    if terms <= 0:
        return {}
    inv = [1 / d[0]]
    for k in range(1, terms):
        inv.append(-sum(d[j] * inv[k - j] for j in range(1, min(k, len(d) - 1) + 1)) / d[0])
    out = {}
    for k in range(terms):
        c = sum(n[i] * inv[k - i] for i in range(min(k, len(n) - 1) + 1))
        if c:
            out[k + v] = c
    return out


def mod_eval(r, x, p):
    def ev(poly):
        acc = 0
        for c in reversed(poly):
            acc = (acc * x + c.numerator % p * pow(c.denominator % p, -1, p)) % p
        return acc
    d = ev(r[1])
    return None if d == 0 else ev(r[0]) * pow(d, -1, p) % p


def lines(mask):
    return [k for k in range(1, 9) if mask >> (k - 1) & 1]


def evaluate_poly(expr, env):
    """AST-whitelisted evaluation of a polynomial chart expression (names, integers, + - * ^) over Fractions."""
    def ev(n):
        if isinstance(n, ast.Expression):
            return ev(n.body)
        if isinstance(n, ast.Constant) and isinstance(n.value, int):
            return Q(n.value)
        if isinstance(n, ast.Name):
            check(n.id in env, f"unknown symbol {n.id}")
            return env[n.id]
        if isinstance(n, ast.UnaryOp) and isinstance(n.op, ast.USub):
            return -ev(n.operand)
        if isinstance(n, ast.BinOp):
            a, b = ev(n.left), ev(n.right)
            if isinstance(n.op, ast.Add):
                return a + b
            if isinstance(n.op, ast.Sub):
                return a - b
            if isinstance(n.op, ast.Mult):
                return a * b
            if isinstance(n.op, ast.Pow) and b.denominator == 1 and b >= 0:
                return a ** int(b)
        raise ReleaseError(f"unsupported expression node {ast.dump(n)[:60]}")
    return ev(ast.parse(expr.replace("^", "**"), mode="eval"))


# ----------------------------------------------------------------------------------------------- inputs and manifest
def package_listing(here=HERE):
    """Every regular file of the package directory (bytecode caches excluded) -> bytes."""
    out = {}
    for p in sorted(here.iterdir()):
        if p.is_file():
            out[p.name] = p.read_bytes()
        elif p.name != "__pycache__":
            out[p.name + "/"] = b""
    return out


def read_files(root=ROOT, here=HERE):
    """All bytes the replay reads: package files by name, repository inputs by repository path."""
    files = {f"{PKG}/{k}": v for k, v in package_listing(here).items()}
    for rel in INPUTS.values():
        files[rel] = (root / rel).read_bytes()
    return files


def parse_manifest(text):
    entries = {}
    for line in text.splitlines():
        m = re.fullmatch(r"([0-9a-f]{64})  (\S+)", line)
        check(m is not None, f"malformed manifest line: {line[:80]!r}")
        path = m.group(2)
        check(path not in entries, f"duplicate manifest entry {path}")
        entries[path] = m.group(1)
    return entries


def manifest_text(files):
    """MANIFEST.sha256 in sha256sum format, paths relative to the package directory (sha256sum -c works there)."""
    rows = []
    for name in sorted(SHIPPED):
        rows.append((files[f"{PKG}/{name}"], name))
    for rel in sorted(INPUTS.values()):
        rows.append((files[rel], "../../" + rel))
    return "".join(f"{sha256_bytes(b)}  {p}\n" for b, p in rows)


def verify_manifest(files, skip=()):
    key = f"{PKG}/{MANIFEST}"
    check(key in files, "MANIFEST.sha256 missing")
    entries = parse_manifest(files[key].decode())
    check(not privacy_hits(files[key].decode()), "privacy scan: MANIFEST.sha256")
    present = {k[len(PKG) + 1:] for k in files if k.startswith(PKG + "/")} - {MANIFEST}
    expected_pkg = set(SHIPPED)
    listed_pkg = {p for p in entries if not p.startswith("../")}
    listed_repo = {p[6:] for p in entries if p.startswith("../../")}
    check(listed_pkg == expected_pkg, f"manifest package entries differ: {sorted(listed_pkg ^ expected_pkg)}")
    check(listed_repo == set(INPUTS.values()), f"manifest repository entries differ: {sorted(listed_repo ^ set(INPUTS.values()))}")
    check(present == expected_pkg, f"package directory content differs from the manifest: {sorted(present ^ expected_pkg)}")
    bad = []
    for p, digest in entries.items():
        name = p[6:] if p.startswith("../../") else f"{PKG}/{p}"
        if p in skip:
            continue
        if sha256_bytes(files[name]) != digest:
            bad.append(p)
    check(not bad, f"manifest digest mismatch: {bad}")
    return {"entries": len(entries), "package_files": len(listed_pkg), "repository_inputs": len(listed_repo),
            "skipped": sorted(skip), "manifest_sha256": sha256_bytes(files[key])}


def parse(files):
    def load(name, raw):
        return json.loads(gzip.decompress(raw) if name.endswith(".gz") else raw)
    data = {"files": files}
    for key, rel in INPUTS.items():
        data[key] = load(rel, files[rel])
    for name in FIXTURES + ("provenance.json",):
        data[name.split(".")[0]] = load(name, files[f"{PKG}/{name}"])
    prov = data["provenance"]
    for name in FIXTURES:
        check(sha256_bytes(files[f"{PKG}/{name}"]) == prov["fixtures"][name], f"provenance pin of {name} differs")
    for rel in INPUTS.values():
        check(sha256_bytes(files[rel]) == prov["repository_inputs"][rel], f"provenance pin of {rel} differs")
    return data


def rec(data, q, f, col, kind, name=None):
    return data["coefficients"]["records"][f"{q}|{f}|{col}|{kind}|{name or TARGETS[q][3]}"]


# ----------------------------------------------------------------------------------------------- structure
def crossing(data):
    """Unique (gluon, top) crossing of the literal T1 propagators onto native 247."""
    req = data["requests"]
    order = req["canonical_D0937_family"]["ordered_inverse_propagator_native_edges"]
    by_edge = {e["edge"]: e for e in req["native_loop_edge_momenta"]}
    native = {}
    for i, eid in enumerate(order):
        e = by_edge[eid]
        ck, cl = e["loops"]
        s1, s2, st, stb = e["shift"]
        native[i + 1] = ((Q(cl), Q(ck), Q(s1 - ck), Q(s2 - ck), Q(st), Q(stb)), Q(0) if e["massless"] else Q(1))

    def canon(v):
        for x in v:
            if x:
                return tuple(-y for y in v) if x < 0 else v
        return v

    unit = {n: tuple(Q(int(i == j)) for j in range(6)) for i, n in enumerate(("k", "l", "k1", "k2", "pt", "ptb"))}

    def lin(*terms):
        return tuple(sum(c * v[i] for c, v in terms) for i in range(6))

    l1 = lin((1, unit["k1"]), (1, unit["k2"]), (-1, unit["l"]))
    l2 = lin((1, unit["k"]), (-1, unit["k1"]), (-1, unit["k2"]))
    lookup = {(canon(v), m): k for k, (v, m) in native.items() if k != 4}
    valid = []
    for glabel, p4, p5 in (("k1,k2", unit["k1"], unit["k2"]), ("k2,k1", unit["k2"], unit["k1"])):
        for tlabel, p1, p3 in (("t=-p1, tbar=-p3 (uncrossed)", lin((-1, unit["pt"])), lin((-1, unit["ptb"]))),
                               ("tbar=-p1, t=-p3 (top-crossed)", lin((-1, unit["ptb"])), lin((-1, unit["pt"])))):
            p2 = lin((-1, p1), (-1, p3), (-1, p4), (-1, p5))
            mom = {"l1": l1, "l2": l2, "p1": p1, "p2": p2, "p3": p3, "p4": p4, "p5": p5}
            t1 = {}
            for rho, (expr, mass) in data["paper-tables"]["T1_propagators"].items():
                t1[rho] = (canon(lin(*((1, mom[s]) for s in expr.split("+")))), Q(mass))
            if all(v in lookup for r, v in t1.items() if r != "rho6"):
                valid.append({"gluons": glabel, "tops": tlabel,
                              "map": {lookup[v]: int(r[3:]) for r, v in t1.items() if r != "rho6"}})
    check(len(valid) == 1, f"expected one valid crossing of native 247, found {len(valid)}")
    c = valid[0]
    check(c["tops"].startswith("tbar=-p1"), "the valid crossing is not the top-crossed one")
    check(c["map"] == EXPECTED_LINE_MAP, f"native line map {c['map']} differs from the released witness map")
    return c


def structure(data):
    cross = crossing(data)
    lm = cross["map"]
    tables = data["paper-tables"]
    topo = {int(r): v for r, v in tables["topologies"].items()}
    check(len(topo) == 111, "basis.m must have 111 T1 rows")

    def tsec(v):
        check(all(x in (0, 1) for x in v[:8]) and v[8:] == [0, 0, 0], "T1 topology with dots or numerators")
        return sum(1 << i for i, x in enumerate(v[:8]) if x)

    def sec(m):
        return sum(1 << (lm[k] - 1) for k in lines(m))

    check(4 not in lines(TOP) and sec(TOP) == 223, "native 247 does not map onto T1 223")
    below = sorted(r for r, v in topo.items() if tsec(v) & ~223 == 0 and tsec(v) != 223)
    check(len(below) == 36, f"{len(below)} T1 rows below T1 223")
    out = {"crossing": {"gluons": cross["gluons"], "tops": cross["tops"],
                        "native_line_to_T1_rho": {f"D{k}": f"rho{v}" for k, v in sorted(lm.items())}},
           "rows_below_T1_223": below, "targets": {}}
    pc = data["producer"]["census"]
    for q, (row, tsector, _, _, _) in TARGETS.items():
        m = int(q)
        check(sec(m) == tsector, f"native {q} maps to T1 sector {sec(m)}")
        rows = sorted(r for r, v in topo.items() if tsec(v) == tsector)
        check(rows == [row], f"T1 sector {tsector} rows are {rows}")
        daughters = [TOP & ~(1 << (k - 1)) for k in lines(TOP)]
        sources = sorted((dd for dd in daughters if dd & m == m), reverse=True)
        supersets = sorted(m | (1 << (k - 1)) for k in range(1, 9) if not m >> (k - 1) & 1)
        mids = [s for s in supersets if s & TOP == s]
        unreach = [s for s in supersets if s & TOP != s]
        routing = {s: sorted((dd for dd in sources if dd & s == s), reverse=True) for s in mids}
        e = EXPECTED_CENSUS[q]
        check(sources == e["sources"] and mids == e["mids"] and unreach == e["unreachable"] and routing == e["routing"],
              f"census of {q}: {sources} {mids} {unreach} {routing}")
        check(all(4 in lines(u) for u in unreach), "unreachable supersets must contain D4")
        nm = data["coefficients"]["native_masters"][q]
        check(sorted(map(int, nm["chain_sources"]), reverse=True) == sources, f"fixture chain sources of {q} differ")
        check({int(k): sorted(map(int, v), reverse=True) for k, v in nm["mid_routing"].items()} == routing,
              f"fixture mid routing of {q} differs from the census")
        check(nm["target"] == [UNIT[q]], f"native master of {q} is not UNIT{q}")
        dotted = [x if i != 2 else 2 for i, x in enumerate(UNIT[q])]
        check(nm["raw_direction_X"] == [[dotted, ["1"]]], f"raw direction of {q} is not I{q}(D3^2)")
        if q in MASTER_FREE_MID:
            check(nm["mid"][MASTER_FREE_MID[q]] == [], f"mid {MASTER_FREE_MID[q]} must be master-free")
        check(all(len(nm["mid"][x]) == 2 for x in MIDS[q]), f"mids of {q} must carry two masters (UNIT, DOT3)")
        p = pc[q]
        check(sorted(p["parents"], reverse=True) == sources and p["T1_sector"] == tsector, f"producer census of {q}")
        check(all(sorted(v, reverse=True) == sources for v in p["masks_containing_target"].values()),
              f"producer nf247 masks of {q} (both orderings) differ from the parents")
        check({int(k): sorted(v, reverse=True) for k, v in p["mids_fed_by"].items()} == routing,
              f"producer mid routing of {q} differs")
        out["targets"][q] = {"native_lines": [f"D{k}" for k in lines(m)], "T1_rho": sorted(lm[k] for k in lines(m)),
                             "T1_sector": tsector, "T1_rows": rows, "parents_containing_target": sources,
                             "five_line_supersets": supersets, "mids_reachable_from_247": mids,
                             "unreachable_supersets_contain_D4": unreach,
                             "routing": {str(k): v for k, v in routing.items()},
                             "native_master": nm["target"], "raw_direction": f"I{q}(D3^2) (D3 dotted)",
                             "mid_masters": {k: len(v) for k, v in nm["mid"].items()}}
    out["targets"]["101"]["master_free_mid_103"] = ("mid 103 has no master in either ordering but is fed by both 231 and "
                                                    "119; dropping it is rejected by the chain's coverage check")
    return out


def literal_basis(data, st):
    tables, table = data["paper-tables"], data["table"]
    check(table["ordering"] == ["v12", "v23", "v34", "v45", "v15", "mt²", "q²"], "unexpected chart ordering")
    chart = [Q(x) for x in table["top_crossed_paper_chart"]]
    unc = [Q(x) for x in table["native_paper_chart"]]

    def env(ch):
        return dict(zip(("v12", "v23", "v34", "v45", "v15", "mTsq", "qsq"), ch, strict=True))

    for row, text in ROW_TEXT.items():
        check(tables["definitions"][str(row)] == text, f"T1[{row}] is not the literal basis.m row")
        m = re.fullmatch(r"Topology\[\{([^}]*)\}, Insertion\[(.*)\]\]", text)
        check([int(x) for x in m.group(1).split(",")] == tables["topologies"][str(row)], f"T1[{row}] topology")
    check(st["crossing"]["native_line_to_T1_rho"]["D3"] == "rho5", "z5 must be native D3")
    check(env(chart)["mTsq"] == 1, "m_t must be 1 on the chart")
    c17 = evaluate_poly("qsq + v12 - v34", env(chart))
    c17_unc = evaluate_poly("qsq + v12 - v34", env(unc))
    check(c17 == Q(11821021989479395, 2251799813685248), "c17 differs from the reviewed crossed-chart value")
    check(c17 > 0 and c17_unc != c17, "c17 must be positive and differ on the uncrossed chart")
    G3 = evaluate_poly(tables["radicands"]["sqrtG3"], env(chart))
    check(tables["radicands"]["sqrtG3"] == "(qsq+v23-v45)^2 - 4*mTsq*v45", "sqrtG3 radicand text")
    check(G3 == Q(4247844214627188904664678163153, 1267650600228229401496703205376), "G3 differs")
    check(G3 > 0, "G3 must be positive (real root)")
    pub = [r for r in data["roots"]["roots"] if r["root"] == "sqrtG3"]
    check(len(pub) == 1 and Q(pub[0]["radicand"]) == G3 and pub[0]["physical_sheet"] == "principal" and pub[0]["im"] == "0",
          "published sqrtG3 radicand / sheet differ")
    root = sqrt_q(G3)
    check(abs(dec(root) - D(pub[0]["re"])) < D("1e-75"), "published principal sqrtG3 differs from the exact radicand root")
    check([Q(x) for x in data["roots"]["top_crossed_paper_chart"]] == chart, "roots file uses another chart")
    lm = {m["raw"]: m for m in data["d0409_215_physical"]["linear_map_from_raw_directions_to_published_T1"]}
    check(lm["S85_5"]["canonical"] == 17 and [Q(x) for x in lm["S85_5"]["denominator"]] == [0, 0, 0, c17]
          and lm["S85_5"]["numerator"] == ["1"] and lm["S85_5"]["also_divide_by_root"] == "one",
          "released D0409 map S85_5 -> T1[17] differs from eps^3 c17")
    check(lm["S147_5"]["canonical"] == 22 and [Q(x) for x in lm["S147_5"]["denominator"]] == [0, 0, 0, 1]
          and lm["S147_5"]["numerator"] == ["1"] and lm["S147_5"]["also_divide_by_root"] == "sqrtG3",
          "released D0409 map S147_5 -> T1[22] differs from eps^3 sqrtG3")
    out = {"T1[17]": ROW_TEXT[17], "T1[22]": ROW_TEXT[22],
           "X149": "I149(D3^2) = T1[17] / (eps^3 c17), dot on z5 = rho5 = native D3",
           "X101": "I101(D3^2) = T1[22] / (eps^3 sqrtG3), dot on z5 = rho5 = native D3, principal positive root",
           "c17_crossed": str(c17), "c17_uncrossed_native_chart": str(c17_unc), "G3_crossed": str(G3),
           "sqrtG3_principal": fmt(root, 40), "published_root_file_agrees": True,
           "released_D0409_linear_map_agrees": {"S85_5": "eps^3 c17 -> T1[17]", "S147_5": "eps^3 sqrtG3 -> T1[22]"}}
    return out, chart, c17, c17_unc, root


# ----------------------------------------------------------------------------------------------- exact checks
def reconstruction(data):
    out, all_primes = {}, set()
    co = data["coefficients"]
    for tag, fit in co["fits"].items():
        q, kind = tag.split("|")
        crt = [int(p) for p in fit["crt_primes"]]
        extra = [int(p) for p in fit["stability_primes"] + fit["fresh_primes"]]
        check(len(set(crt)) == len(crt) and not set(crt) & set(extra), f"{tag}: CRT primes repeat or overlap held-out primes")
        M = math.prod(crt)
        recs = [r for k, r in co["records"].items() if k.split("|")[0] == q and (k.split("|")[2] == "16") == (kind == "main")]
        H = max(max(abs(x.numerator), x.denominator) for r in recs for p in ("re", "im") for x in rat(r[p])[0] + rat(r[p])[1])
        deg = max(len(rat(r[p])[i]) - 1 for r in recs for p in ("re", "im") for i in (0, 1))
        check(M.bit_length() == fit["recorded_crt_bits"], f"{tag}: CRT modulus has {M.bit_length()} bits")
        check(H.bit_length() <= fit["max_height_bits_all_functions"], f"{tag}: shipped height exceeds the recorded one")
        check(M > 2 * H * H, f"{tag}: symmetric rational reconstruction threshold M > 2 H^2 fails")
        check(deg <= max(fit["recorded_max_degrees"]) and fit["fit_points_per_prime"] >= 2 * deg + 1, f"{tag}: degrees")
        check(all(fit["fresh_primes_pass"].values()) and len(fit["fresh_primes_pass"]) == 4, f"{tag}: fresh primes")
        all_primes |= set(crt) | set(extra)
        out[tag] = {"crt_primes": len(crt), "crt_modulus_bits": M.bit_length(), "max_height_bits_shipped": H.bit_length(),
                    "log2_M_over_2H2_shipped": f"{math.log2(M) - 1 - 2 * math.log2(H):.2f}", "max_degree": deg,
                    "fit_points_per_prime": fit["fit_points_per_prime"], "holdout_points_per_prime": fit["holdout_points_per_prime"],
                    "stability_primes": len(fit["stability_primes"]), "fresh_primes": len(fit["fresh_primes"]),
                    "functions_in_fit": fit["functions"]}
    out["statement"] = ("M > 2 H^2 with H the largest recovered numerator/denominator: a reconstruction check conditional on "
                        "that height (plus held-out stability and fresh primes), not an a-priori bound.")
    return out, all_primes


def lowest_orders(data):
    by = {}
    for k, r in data["coefficients"]["records"].items():
        q, f, col, kind, name = k.split("|")
        if name.startswith("X") and col == "16":
            lo = min(min(laurent(*rat(r[p]), 2) or {99: 0}) for p in ("re", "im"))
            by.setdefault(q, {})[f"{f}|{col}|{kind}"] = lo
    check(set(by["149"].values()) == {0}, f"raw X149 column-16 coefficients must start at eps^0: {by['149']}")
    check(set(by["101"].values()) == {-1}, f"raw X101 column-16 coefficients must start at eps^-1: {by['101']}")
    return {"X149": "raw coefficient regular at eps = 0 (lowest order 0, all four column-16 records)",
            "X101": "raw coefficient starts at eps^-1 (all four column-16 records)"}


def ledger_checks(data, fit_primes):
    co = data["coefficients"]["records"]
    L = data["ledger"]
    cache, out = {}, {}

    def exact(q, key, name, p, x):
        f, col, kind, part = key
        ck = (q, key, name, p, x)
        if ck not in cache:
            cache[ck] = mod_eval(rat(co[f"{q}|{f}|{col}|{kind}|{name}"]["re" if part == 0 else "im"]), x, p)
        return cache[ck]

    def shares(run):
        by = {}
        for k, v in run["shares"].items():
            p, x, (key, src, name) = ast.literal_eval(k)
            by[(p, x, key, name, src)] = v
        return by

    def compare(q, sums, names=None):
        g = {}
        for (p, x, key, name), v in sums.items():
            if names and name not in names:
                continue
            e = exact(q, key, name, p, x)
            d = g.setdefault(name, {"compared": 0, "equal": 0})
            d["compared"] += 1
            d["equal"] += int(e == v)
        return g

    def total(by, pick=lambda src: True, extra=None):
        acc = {}
        for (p, x, key, name, src), v in by.items():
            if pick(src):
                acc[(p, x, key, name)] = (acc.get((p, x, key, name), 0) + v) % p
        for (p, x, key, name, src), v in (extra or {}).items():
            acc[(p, x, key, name)] = (acc.get((p, x, key, name), 0) + v) % p
        return acc

    for q, (_, _, _, X, _) in TARGETS.items():
        srcs = [f"from{s}" for s in EXPECTED_CENSUS[q]["sources"]]
        nfun = 1 + 2 * len(MIDS[q])
        runs = {k.split("|", 1)[1]: v for k, v in L["runs"].items() if k.startswith(q + "|")}
        base = shares(runs["default"])
        kalt = shares(runs["k_alt_ordering"])
        res = {}
        for name, run in runs.items():
            check(not set(run["primes"]) & fit_primes, f"{q} {name}: ledger prime used by a fit")
            by = shares(run)
            g = compare(q, total(by))
            rec_ = {k[4:]: v for k, v in run["groups_recorded"].items() if k.startswith("all:")}
            check(g == rec_, f"{q} {name}: recomputed {g} differs from the recorded chain groups {rec_}")
            r = {"config": run["config"], "mutate": run["mutate"], "groups": g,
                 "unchanged_functions": sorted(n for n, v in g.items() if v["equal"] == v["compared"]),
                 "changed_functions": sorted(n for n, v in g.items() if v["equal"] == 0)}
            if name in ("default", "alternate_pivoting", "k_alt_ordering") or name.startswith("nonfeeding"):
                check(all(v == {"compared": 96, "equal": 96} for v in g.values()) and len(g) == nfun, f"{q} {name}: {g}")
            if name.startswith("nonfeeding"):
                extra = "from" + name[-3:]
                zs = [v for (p, x, key, nm, src), v in by.items() if src == extra]
                check(len(zs) == 96 * nfun and not any(zs), f"{q} {name}: non-feeding parent shares are not identically zero")
                r["nonfeeding_parent_shares_all_zero"] = f"{len(zs)}/{len(zs)}"
            if name.startswith("negative_double"):
                src = "from" + name[-3:]
                check(g[X]["equal"] == 0, f"{q} {name}: doubled source not detected on {X}")
                lin = total(base, extra={k: v for k, v in base.items() if k[4] == src})
                same = sum(1 for k, v in total(by).items() if lin[k] == v)
                check(same == len(lin), f"{q} {name}: doubled run is not the exact class plus one more {src} share")
                r["doubled_equals_exact_plus_one_default_share"] = f"{same}/{len(lin)}"
            if name.startswith("negative_trunc"):
                check(g[X]["equal"] == 0, f"{q} {name}: truncated mid parent not detected on {X}")
            res[name] = r
        dep, mixed, omit = {}, {}, {}
        for s in srcs:
            cells = [(k, v) for k, v in base.items() if k[3] == X and k[4] == s]
            dep[s] = {"compared": len(cells), "equal": sum(1 for k, v in cells if kalt[k] == v)}
            mix = total(base, pick=lambda src, s=s: src != s, extra={k: v for k, v in kalt.items() if k[4] == s})
            mixed[f"k_alt_{s}_with_default_others"] = compare(q, mix, {X})[X]
            omit[f"omit_{s}"] = compare(q, total(base, pick=lambda src, s=s: src != s), {X})[X]
        mix_all = compare(q, total(kalt), {X})[X]
        check(all(d["equal"] == 0 and d["compared"] == 96 for d in dep.values()), f"{q}: shares are not order dependent {dep}")
        check(all(d["equal"] == 0 for d in list(mixed.values()) + list(omit.values())), f"{q}: a counterexample closes")
        check(mix_all == {"compared": 96, "equal": 96}, f"{q}: the k-alt same-order sum does not close")
        drops = {k.split("|")[1]: v["error"] for k, v in L["drops"].items() if k.startswith(q + "|")}
        check(len(drops) == 3 and all("not covered by a mid plan" in (e or "") for e in drops.values()), f"{q}: drops {drops}")
        out[q] = {"runs": res, "shares_default_vs_k_alt_equal": dep, "mixed_order_counterexamples": mixed,
                  "omitted_parent_counterexamples": omit, "same_order_k_alt_sum": mix_all, "dropped_mids_rejected": drops}
    out["statement"] = ("single-parent shares are order-dependent routing ledgers: only same-order sums over all feeding "
                        "parents equal the complete class; never add a share to the complete class or mix orderings")
    return out


def pole_checks(data):
    co = data["coefficients"]["records"]
    out = {}
    for stem, j in data["ledger"]["poles"].items():
        p = j["prime"]
        check(j["holdout_failures"] == [], f"{stem}: holdout failures")
        s = j["sum_of_shares_equals_all_laurent_coeffs"]
        check(s["checked"] == s["equal"] > 0, f"{stem}: share sums")
        tied = 0
        for key, by in j["keys"].items():
            f, col, kind, part, name = key.split("|")
            q = name[1:]
            lau = laurent(*rat(co[f"{q}|{f}|{col}|{kind}|{name}"]["re" if part == "0" else "im"]), 0)
            lo = min(lau)
            check(lo == by["all"]["lowest_order"], f"{stem} {key}: lowest order {lo} vs {by['all']['lowest_order']}")
            for order, v in by["all"]["pole_coeffs_mod_p"].items():
                c = lau.get(int(order), Q(0))
                check(c.numerator * pow(c.denominator, -1, p) % p == v % p, f"{stem} {key}: exact pole differs mod p")
                tied += 1
            for order in {o for dd in by.values() for o in dd["pole_coeffs_mod_p"]}:
                tot = sum(dd["pole_coeffs_mod_p"].get(order, 0) for src, dd in by.items() if src != "all") % p
                check(tot == by["all"]["pole_coeffs_mod_p"].get(order, 0) % p, f"{stem} {key}: shares do not sum at {order}")
        out[stem] = {"prime": p, "lowest_order_over_all_keys": j["lowest_order_over_all_keys"],
                     "exact_pole_coefficients_tied_to_fixture": tied, "sum_of_shares_equals_all_laurent_coeffs": s}
    check(out["poles-main149"]["lowest_order_over_all_keys"] == {"all": 0, "from183": -1, "from215": 0, "from245": -1},
          "unexpected native-149 pole pattern in the k ordering")
    check(set(out["poles-kalt149"]["lowest_order_over_all_keys"].values()) == {0}, "k-alt 149 shares must start at eps^0")
    for stem in ("poles-main101", "poles-kalt101"):
        check(set(out[stem]["lowest_order_over_all_keys"].values()) == {-1}, f"{stem}: every share must start at eps^-1")
    out["statement"] = ("k ordering: the from183 and from245 shares of X149 carry eps^-1 poles that cancel exactly (mod p) "
                        "in the complete class, which is regular; in k-alt every 149 share is regular. X101: the class and "
                        "every share start at eps^-1 in both orderings. A single share is not even pole-correct.")
    return out


def mid_checks(data):
    five = data["five_line"]["targets"]
    out = {}
    for q, mids in MIDS.items():
        for mid in mids:
            recs, cps = five[mid]["records"], five[mid]["records_cprime"]
            main, spin = [0, 0], [0, 0]
            for f in FLAVOURS:
                for kind in ("total", "induced"):
                    for part in ("re", "im"):
                        for ab, un in (("A", "UNIT"), ("B", "DOT3")):
                            main[0] += 1
                            main[1] += rational_equal(rat(rec(data, q, f, 16, kind, f"{ab}{mid}")[part]),
                                                      rat(recs[f"{f}|16|{kind}|combined"][f"{un}_{part}"]))
            for (f, col), ref in ((("n_l^0", 19), recs["n_l^0|19|total|combined"]), (("n_l^1", 19), recs["n_l^1|19|total|combined"]),
                                  (("cprime", 1), cps["n_l^0|cprime1|total|combined"])):
                for part in ("re", "im"):
                    for ab, un in (("A", "UNIT"), ("B", "DOT3")):
                        spin[0] += 1
                        spin[1] += rational_equal(rat(rec(data, q, f, col, "total", f"{ab}{mid}")[part]), rat(ref[f"{un}_{part}"]))
            check(main == [16, 16] and spin == [12, 12], f"{q}: mid {mid} differs from the released five-line fixture")
            out[f"{q}|{mid}"] = {"column16_total_induced": f"{main[1]}/{main[0]}", "spin_col19_and_cprime": f"{spin[1]}/{spin[0]}"}
    return out


# ----------------------------------------------------------------------------------------------- masters
def master_tables(data):
    t, a = data["table"], data["alternate"]
    check(a["native_event"] == t["native_event"], "the two transports use different events")
    alts = {r["published_row"]: {c["weight"]: c for c in r["coefficients"]} for r in a["canonical"]}
    out = {"s4": {}, "s0": {}, "bank": {}, "analytic": {}}
    for r in t["canonical"]:
        row = r["published_row"]
        if row not in (17, 22):
            continue
        out["s4"][row] = {c["weight"]: ((Q(c["re"]), Q(c["im"])), Q(c["absolute_error"])) for c in r["coefficients"]}
        out["s0"][row] = {w: ((Q(c["alternate_re"]), Q(c["alternate_im"])), Q(c["alternate_error"])) for w, c in alts[row].items()}
    check([Q(x) for x in data["bank"]["chart_v12_v23_v34_v45_v15_mt2_q2"]] == [Q(x) for x in t["top_crossed_paper_chart"]],
          "bank chart differs from the archived chart")
    lab = {x["label"]: x for x in data["bank"]["labels"]}
    for row in (17, 22):
        out["bank"][row] = {w["weight"]: ((Q(w["re"]), Q(w["im"])), Q(w["abs_error"])) for w in lab[f"T1[{row}]"]["weights"]}
        an = data["review"]["analytic_masters_500GeV"][f"T1_{row}_w0_to_6"]
        out["analytic"][row] = {w: ((Q(v[0]), Q(v[1])), Q(0)) for w, v in enumerate(an)}
    for src, tab in out.items():
        for row in (17, 22):
            check(sorted(tab.get(row, {}))[:5] == [0, 1, 2, 3, 4], f"{src}: T1[{row}] lacks a weight 0..4")
    zeros = {}
    for src in ("s4", "s0", "bank"):
        check(out[src][17][0][0] == (0, 0) and out[src][22][0][0] == (0, 0), f"{src}: weight 0 of T1[17]/T1[22] must vanish")
        check(out[src][22][1][0] == (0, 0), f"{src}: weight 1 of T1[22] must be tabulated as exactly zero")
        zeros[src] = {"T1[17]_w0": "0", "T1[22]_w0": "0", "T1[22]_w1": "0", "T1[22]_w1_tabulated_error": fmt(out[src][22][1][1], 5)}
    an = out["analytic"]
    for row, ws in ((17, (0,)), (22, (0, 1))):
        for w in ws:
            check(max(abs(an[row][w][0][0]), abs(an[row][w][0][1])) < Q(1, 10 ** 45), f"analytic T1[{row}] weight {w} not zero")
    zeros["analytic"] = {"max_abs_T1[17]_w0": fmt(max(map(abs, an[17][0][0])), 3),
                         "max_abs_T1[22]_w0_w1": fmt(max(max(map(abs, an[22][w][0])) for w in (0, 1)), 3)}
    return out, zeros


def master_agreement(masters):
    out, worst = {}, Q(0)
    for row in (17, 22):
        r = {}
        for a, b in (("analytic", "s4"), ("analytic", "s0"), ("analytic", "bank"), ("s4", "s0"), ("s4", "bank")):
            sc = max(max(abs(masters[a][row][w][0][i] - masters[b][row][w][0][i]) for i in (0, 1)) / max(1, abs(masters[b][row][w][0][0]))
                     for w in range(5))
            r[f"max_scaled_{a}_vs_{b}"] = fmt(sc, 4)
            worst = max(worst, sc)
        out[f"T1[{row}]"] = r
    check(worst < Q(1, 10 ** 25), f"master sources disagree by {float(worst)}")
    out["metric"] = "per weight 0..4, max(|d re|, |d im|) / max(1, |re|)"
    out["scope"] = ("analytic = the reviewer's transport-free first-principles Feynman-parameter evaluation (50 digits, weights "
                    "0..6) at the archived event; it anchors the masters, the sheet and the chart, NOT the 247 coefficient")
    return out


# ----------------------------------------------------------------------------------------------- contraction
class Contractor:
    def __init__(self, masters, divisors, mt=None, phase=-1, powers=None):
        mt = MT_DEC if mt is None else mt
        self.m = masters
        self.div = divisors                         # target -> rational divisor (c17 exact, sqrtG3 to 80 digits)
        self.phase = phase
        self.powers = powers or {q: TARGETS[q][2] for q in TARGETS}
        self.norm = 256 * PI ** 4 * dec(mt)

    def series(self, q, r):
        p = self.powers[q]
        re_, im_ = laurent(*rat(r["re"]), p), laurent(*rat(r["im"]), p)
        return {k: (re_.get(k, Q(0)), im_.get(k, Q(0))) for k in sorted(set(re_) | set(im_))}

    def contract(self, q, ser, source, wmax=None):
        row, p = TARGETS[q][0], self.powers[q]
        tab = self.m[source][row]
        top = max(tab) if wmax is None else wmax
        res = {}
        for n, (cr, ci) in ser.items():
            cr, ci = cr / self.div[q], ci / self.div[q]
            for w in range(0, 1 - n + p):
                k = n + w - p
                check(w <= top, f"T1[{row}] weight {w} beyond the available range is needed (order {k})")
                (vr, vi), err = tab[w]
                acc = res.setdefault(k, [Q(0), Q(0), D(0)])
                acc[0] += cr * vr - ci * vi
                acc[1] += cr * vi + ci * vr
                acc[2] += dec(cr * cr + ci * ci).sqrt() * dec(err)
        return res

    def born(self, z_im):
        return -self.phase * 2 * dec(z_im) / self.norm


def classes(data, q, f):
    tot, ind = rec(data, q, f, 16, "total"), rec(data, q, f, 16, "induced")
    direct = {p: [[str(x) for x in y] for y in radd(rat(tot[p]), rat(ind[p]), -1)] for p in ("re", "im")}
    return {"total": tot, "induced": ind, "direct": direct}


def born_series(con, q, r, sources=SOURCES):
    ser = con.series(q, r)
    raw, rad = {}, {}
    for s in sources:
        res = con.contract(q, ser, s)
        raw[s] = {k: con.born(v[1]) for k, v in sorted(res.items())}
        rad[s] = {k: v[2] for k, v in res.items()}
    return ser, raw, rad


def born_entry(con, q, r, sources=SOURCES):
    ser, raw, rad = born_series(con, q, r, sources)
    out = {s: {"raw": {str(k): fmt(v) for k, v in raw[s].items()}, "finite_exp": fmt(with_exp(raw[s]))} for s in sources}
    scale = 2 / con.norm
    out["transport_radius_finite_raw_s4_table"] = fmt(scale * rad["s4"].get(0, 0), 5)
    out["transport_radius_finite_exp_s4_table"] = fmt(with_exp({k: scale * v for k, v in rad["s4"].items()}), 5)
    for s in sources:
        if s != "s4":
            out[f"s4_minus_{s}_finite_raw"] = fmt(raw["s4"].get(0, 0) - raw[s].get(0, 0), 5)
            out[f"s4_minus_{s}_finite_exp"] = fmt(with_exp(raw["s4"]) - with_exp(raw[s]), 5)
            out[f"s4_minus_{s}_max_all_orders"] = fmt(max(abs(raw["s4"][k] - raw[s].get(k, 0)) for k in raw["s4"]), 5)
    return out, raw, rad, ser


def physics(data, con):
    phys, raw, sers, rads = {}, {}, {}, {}
    for q, (row, _, _, _, _) in TARGETS.items():
        phys[f"T1[{row}]"] = {}
        for f in FLAVOURS:
            phys[f"T1[{row}]"][f] = {}
            for kind, r in classes(data, q, f).items():
                entry, rr, rad, ser = born_entry(con, q, r)
                for s in SOURCES:
                    tol = D(0) if s != "analytic" else D("1e-40")     # analytic masters: weights 0 (and 1 of T1[22]) < 1e-51
                    check(all(abs(v) <= tol for k, v in rr[s].items() if k < -2),
                          f"T1[{row}] {f} {kind} {s}: Born eps^-4 and eps^-3 must vanish")
                    check(abs(rr[s][-2]) > D("1e-9"), f"T1[{row}] {f} {kind} {s}: Born eps^-2 must be nonzero")
                phys[f"T1[{row}]"][f][kind] = entry
                raw[(q, f, kind)], sers[(q, f, kind)], rads[(q, f, kind)] = rr, ser, rad
    return phys, raw, sers, rads


def pole_statements(con, sers, masters, root):
    """Explicit zeros and the eps^-3 bound of T1[22] from its tabulated zero weight 1, in GeV^-2."""
    scale = 2 / con.norm
    bound = {}
    for f in FLAVOURS:
        c = sers[("101", f, "total")][-1]
        mag = dec(c[0] * c[0] + c[1] * c[1]).sqrt() / dec(root)
        err = masters["s4"][22][1][1]
        bound[f] = {"abs_raw_coefficient_eps^-1_over_sqrtG3": fmt(mag, 8),
                    "born_eps^-3_per_unit_weight1_GeV^-2": fmt(scale * mag, 8),
                    "s4_tabulated_weight1_error": fmt(err, 6),
                    "born_eps^-3_bound_from_tabulated_weight1_error_GeV^-2": fmt(scale * mag * dec(err), 5)}
    return {
        "T1[17]": ("X149 is regular at eps = 0 and the weight 0 of T1[17] vanishes exactly, so the Born eps^-4 and eps^-3 "
                   "coefficients are exactly 0 (no term); the first pole is eps^-2"),
        "T1[22]": ("X101 starts at eps^-1. The eps^-4 Born coefficient multiplies weight 0 of T1[22] and the eps^-3 one weight 1 "
                   "of T1[22]. Both weights vanish ANALYTICALLY (independent review, two proofs: (i) Cheng-Wu: the on-shell "
                   "cancellation of x_A x_B m_t^2 makes the dotted integral UV- and IR-finite at eps = 0, so T1[22] = O(eps^2); "
                   "(ii) canonical DEQ of arXiv:2312.08131v2 anc/T1/deq: row 22 couples only to columns 4, 9, 10, 22 with "
                   "A_{22,4} + 2 A_{22,10} = 0 (checked numerically by the review, below 1e-14 at sampled kinematics; the "
                   "DEQ file is not shipped), while I_4^(0) = -1/2, I_10^(0) = -1, I_9^(0) = I_22^(0) = 0, so "
                   "dI_22^(1) = 0 and with I_22^(1)(s0) = 0 the weight 1 vanishes everywhere). They are tabulated as exact "
                   "zeros in s4, s0 and the bank and are below 1e-51 in the analytic masters. The Born eps^-4 and eps^-3 "
                   "coefficients are therefore exactly 0; the first pole is eps^-2."),
        "T1[22]_eps^-3_bound_if_the_tabulated_weight1_error_were_real_GeV^-2": bound,
        "unit_note": ("the bound is a Born quantity in GeV^-2 (raw coefficient x tabulated weight-1 error x 2/((16 pi^2)^2 m_t)); "
                      "the dimensionless raw-coefficient product (about 1e-24) is a different quantity and is not compared with "
                      "Born bounds"),
    }


def mass_control(raw):
    """Binary64 top mass in the explicit 1/m_t prefactor only; the Born scales by m_dec/m_bin exactly."""
    check(Q(173.3) == MT_BIN64, "float(173.3) changed?")
    ratio = MT_DEC / MT_BIN64
    out = {"decimal_mt": str(MT_DEC), "binary64_mt_exact": str(MT_BIN64), "relative_change_of_prefactor": fmt(ratio - 1, 12),
           "scope": ("only the explicit 1/m_t of the native phase -i/[(16 pi^2)^2 m_t] changes; numerator packets, chart, "
                     "coefficients and masters are fixed. This is not a bound on any other degree-0/1 binary64 effect of the "
                     "numerators."), "signed_shift_binary64_minus_decimal": {}}
    for q, (row, _, _, _, _) in TARGETS.items():
        for f in FLAVOURS:
            c = raw[(q, f, "total")]["s4"]
            out["signed_shift_binary64_minus_decimal"][f"T1[{row}]|{f}"] = {
                "finite_raw": fmt(c[0] * dec(ratio - 1), 6),
                "finite_exp": fmt(with_exp(c) * dec(ratio - 1), 6)}
    return out


# ----------------------------------------------------------------------------------------------- spin
def spin_ledger(data, con, raw, rads):
    out = {}
    for q, (row, _, _, _, _) in TARGETS.items():
        def born(r):
            return born_series(con, q, r, ("s4", "s0"))[1]

        def e2(r):
            return {p: [["0", "0"] + r[p][0], r[p][1]] for p in ("re", "im")}

        def summ(a, b, s=1, sc=None):
            bb = rat(b["re"]), rat(b["im"])
            if sc is not None:
                bb = tuple((pmul(x[0], sc), x[1]) for x in bb)
            return {p: [[str(x) for x in y] for y in radd(rat(a[p]), bb[i], s)] for i, p in enumerate(("re", "im"))}

        packed, cp, orient = rec(data, q, "n_l^0", 19, "total"), rec(data, q, "cprime", 1, "total"), rec(data, q, "n_l^1", 19, "total")
        eff = {"n_l^0": {"P_minus_L68_full_spin_shift": summ(packed, e2(cp)), "packed_col19_2cprime_plus_3cprime_eps": packed,
                         "cprime_eps2": e2(cp), "col19_minus_(2+3eps)cprime_quantization": summ(packed, cp, -1, [Q(2), Q(3)])},
               "n_l^1": {"orientation_D0939_minus_D0937_col19": orient}}
        key = f"T1[{row}]"
        out[key] = {}
        for f, effs in eff.items():
            sub = raw[(q, f, "total")]["s4"][0]
            radius = 2 / con.norm * rads[(q, f, "total")]["s4"][0]
            out[key][f] = {}
            for name, r in effs.items():
                b = born(r)
                fin, ex = b["s4"].get(0, D(0)), with_exp(b["s4"])
                out[key][f][name] = {"laurent_raw_s4": {str(k): fmt(v, 12) for k, v in b["s4"].items()},
                                     "finite_raw": fmt(fin, 12), "finite_exp": fmt(ex, 12),
                                     "s4_minus_s0_finite_raw": fmt(fin - b["s0"].get(0, 0), 3),
                                     "relative_to_column16_total_raw": fmt(abs(fin / sub), 4),
                                     "over_master_transport_radius_raw": fmt(abs(fin) / radius, 4)}
        c = born(cp)["s4"]
        lo = min(c)
        z = D(0)
        l67 = {k: (c.get(k, z) + c.get(k - 1, z)) / 2 for k in range(lo, 1)}
        l78 = {k: -(c.get(k, z) + c.get(k - 1, z) / 2) for k in range(lo, 1)}
        out[key]["n_l^0"]["L67_minus_L68"] = {"finite_raw": fmt(l67[0], 12), "finite_exp": fmt(with_exp(l67), 12)}
        out[key]["n_l^0"]["L78_minus_L68"] = {"finite_raw": fmt(l78[0], 12), "finite_exp": fmt(with_exp(l78), 12)}
    out["identities"] = ("P - L68 = c'(eps+1)(eps+2) = (2c' + 3c' eps) + c' eps^2 for the quadratic fit through D_s = 6, 7, 8; "
                         "L67 - L68 = c'(1+eps)/2; L78 - L68 = -c'(1+eps/2); all formed exactly before contraction")
    out["scope"] = ("total kind from the producer's exact spin fits; the induced/direct split is supplied by the independent "
                    "review only (review_spin_split)")
    return out


REVIEW_EFFECTS = {"D0496_P_minus_L68": ("n_l^0", "P_minus_L68_full_spin_shift"),
                  "D0496_cprime_eps2": ("n_l^0", "cprime_eps2"),
                  "D0939_minus_D0937_orientation": ("n_l^1", "orientation_D0939_minus_D0937_col19"),
                  "D0496_L67_minus_L68": ("n_l^0", "L67_minus_L68"), "D0496_L78_minus_L68": ("n_l^0", "L78_minus_L68"),
                  "D0496_col16_minus_routeA": (None, None), "D0496_col17_vanishing_colour": (None, None)}


def review_spin_split(data, spin):
    split = data["review"]["blind"]["spin_and_orientation_induced_direct_split"]
    out, worst_close, worst_agree = {}, D(0), D(0)
    for q, (row, _, _, _, _) in TARGETS.items():
        s = split[f"T1_{row}_native{q}"]
        res = {}
        for eff, (f, mine_name) in REVIEW_EFFECTS.items():
            r = {}
            for m, mk in (("raw0", "finite_raw"), ("exp0", "finite_exp")):
                t, i, dd = (D(s[c][eff][m]) for c in ("total", "induced", "direct"))
                close = abs(i + dd - t)
                scale = max(abs(i), abs(dd), abs(t))
                check(close <= D("1e-14") * scale, f"T1[{row}] {eff} {m}: review split does not close ({close})")
                worst_close = max(worst_close, close / scale)
                r[mk] = {"total": fmt(t, 4), "induced": fmt(i, 4), "direct": fmt(dd, 4),
                         "opposite_signs": bool(i * dd < 0), "max_part_over_total": fmt(scale / abs(t), 3)}
                if f is not None:
                    mine = D(spin[f"T1[{row}]"][f][mine_name][mk])
                    agree = abs(t - mine) / abs(mine)
                    check(agree < D("1e-10"), f"T1[{row}] {eff} {m}: review total {t} vs exact {mine}")
                    worst_agree = max(worst_agree, agree)
                    r[mk]["review_total_vs_exact_producer_fit_relative"] = fmt(agree, 3)
                else:
                    r[mk]["status"] = "single source: supplied by the review only, no second evaluation"
            res[eff] = r
        out[f"T1[{row}]"] = res
    out["max_split_closure_relative"] = fmt(worst_close, 3)
    out["max_review_total_vs_exact_relative"] = fmt(worst_agree, 3)
    out["label"] = ("SUPPLIED BY THE INDEPENDENT REVIEW (frozen blind_predictions.json): the induced/direct split of every spin "
                    "and orientation effect and the col16-route-A / col17 vanishing-colour controls were computed once by the "
                    "reviewer from the raw binary64 numerator packets with its own below-247 eliminator; the replay checks "
                    "that induced + direct closes on the reviewer's total and that the reviewer's totals agree with the "
                    "producer's exact spin fits, but it does not recompute the split")
    return out


# ----------------------------------------------------------------------------------------------- D0409 convention anchor
def d0409_anchor(data, masters, c17, c17_unc, root):
    srcs = {"D0409 complete-215": (data["d0409_215"]["fit"], data["d0409_215_physical"]),
            "D0409 S95 (complete-95)": (data["s95"]["fit"], data["s95"]["physical"])}
    maps = {"S85_5": ("149", 17), "S147_5": ("101", 22)}
    variants = {"literal": {}, "root_flip_-sqrtG3": {"101": -root}, "c17_uncrossed_chart": {"149": c17_unc},
                "eps_power_off_by_one": "power", "wrong_causal_sheet": "conj"}
    out = {}
    for vname, var in variants.items():
        worst = {}
        for sname, (fit, ph) in srcs.items():
            pub = {r["canonical"]: {c["epsilon"]: c["physical"] for c in r["contributions"] if c["label"] == "complete"}
                   for r in ph["canonical_rows"]}
            for raw_label, (q, row) in maps.items():
                if raw_label not in fit["raw_labels"] or row not in pub:
                    worst.setdefault(f"{sname}|{raw_label}", "not present in this fixture")
                    continue
                t = {c: [x for x in fit["terms"] if x["raw_master"] == raw_label and x["component"] == c] for c in ("real", "imaginary")}
                check(all(len(v) == 1 for v in t.values()), f"{sname} {raw_label} terms")
                r = {"re": [t["real"][0]["numerator"], t["real"][0]["denominator"]],
                     "im": [t["imaginary"][0]["numerator"], t["imaginary"][0]["denominator"]]}
                div = {"149": c17, "101": root}
                if isinstance(var, dict):
                    div.update(var)
                powers = {"149": 3, "101": 3}
                if var == "power":
                    powers = {"149": 2, "101": 2}
                tabs = masters
                if var == "conj":
                    tabs = {"s4": {rw: {w: ((v[0][0], -v[0][1]), v[1]) for w, v in tb.items()} for rw, tb in masters["s4"].items()}}
                con = Contractor(tabs, div, powers=powers)
                res = con.contract(q, con.series(q, r), "s4")
                rel = Q(0)
                for k, (zr, zi, _) in res.items():
                    if k not in pub[row]:
                        continue
                    ref = [Q(x) for x in pub[row][k]["decimal"]]
                    diff = dec((zr - ref[0]) ** 2 + (zi - ref[1]) ** 2).sqrt()
                    mag = dec(ref[0] ** 2 + ref[1] ** 2).sqrt()
                    rel = max(rel, Q(diff / mag) if mag > D("1e-30") else Q(diff))
                worst[f"{sname}|{raw_label}"] = rel
        num = [v for v in worst.values() if not isinstance(v, str)]
        if vname == "literal":
            check(max(num) < Q(1, 10 ** 30), f"D0409 convention anchor fails: {max(num)}")
        out[vname] = {k: (fmt(v, 4) if not isinstance(v, str) else v) for k, v in worst.items()}
    for vname in ("root_flip_-sqrtG3", "c17_uncrossed_chart", "eps_power_off_by_one", "wrong_causal_sheet"):
        moved = [D(v) for v in out[vname].values() if v != "not present in this fixture" and D(v) > D("1e-3")]
        check(moved, f"negative variant {vname} is not detected by the D0409 anchor")
    out["scope"] = ("released D0409-graph raw weights S85_5 (complete-215 and S95) and S147_5 (complete-215; S95 does not "
                    "contain sector 147) through the literal eps^3 c17 / eps^3 sqrtG3 factors and the s4 masters reproduce the "
                    "released physical rows 17 and 22: a master, row, chart, root and sheet convention anchor of ANOTHER "
                    "graph; NOT an anchor of the 247-row coefficient, for which no external anchor exists")
    return out


# ----------------------------------------------------------------------------------------------- controls
def negative_controls(data, masters, base_raw, c17, c17_unc, root):
    out = {}

    def finite(con, q, f, kind="total", r=None):
        rr = born_series(con, q, r or classes(data, q, f)[kind], ("s4",))[1]["s4"]
        return rr.get(0, D(0))

    base = {(q, f): base_raw[(q, f, "total")]["s4"][0] for q in TARGETS for f in FLAVOURS}
    muts = {
        "root_flip_-sqrtG3": Contractor(masters, {"149": c17, "101": -root}),
        "c17_uncrossed_chart": Contractor(masters, {"149": c17_unc, "101": root}),
        "flipped_native_phase": Contractor(masters, {"149": c17, "101": root}, phase=+1),
        "eps_power_lowered_by_one": Contractor(masters, {"149": c17, "101": root}, powers={"149": 2, "101": 2}),
    }
    for name, con in muts.items():
        r = {}
        for q, (row, *_) in TARGETS.items():
            for f in FLAVOURS:
                v = finite(con, q, f)
                rel = abs(v - base[(q, f)]) / abs(base[(q, f)])
                r[f"T1[{row}]|{f}"] = {"finite_raw": fmt(v, 16), "relative_change": fmt(rel, 4)}
        out[name] = r
    for q in TARGETS:
        for f in FLAVOURS:
            row = TARGETS[q][0]
            fl = D(out["root_flip_-sqrtG3"][f"T1[{row}]|{f}"]["relative_change"])
            check(fl == 2 if q == "101" else fl == 0, "root flip must negate T1[22] exactly and leave T1[17]")
            ch = D(out["c17_uncrossed_chart"][f"T1[{row}]|{f}"]["relative_change"])
            check((ch > D("1e-3")) if q == "149" else ch == 0, "uncrossed c17 must move T1[17] only")
            check(D(out["flipped_native_phase"][f"T1[{row}]|{f}"]["relative_change"]) == 2, "phase flip must negate")
            check(D(out["eps_power_lowered_by_one"][f"T1[{row}]|{f}"]["relative_change"]) > D("1e-3"), "eps shift undetected")
    # raising the eps power on T1[22] (raw coefficient from eps^-1) needs weight 5 of the s4 table: rejected
    try:
        finite(Contractor(masters, {"149": c17, "101": root}, powers={"149": 4, "101": 4}), "101", "n_l^0")
        raised = "not rejected"
    except ReleaseError as e:
        raised = f"rejected: {e}"
    check(raised.startswith("rejected"), "raised eps power must need an untransported weight")
    out["eps_power_raised_by_one"] = raised
    # causal sheet: M -> conj(M) is O(1) on the complex masters (rejected at master level against the analytic masters and
    # in the D0409 anchor) but nearly invisible in the CP-even Born projection, because the contracted coefficient is
    # almost purely imaginary; the Born value alone therefore cannot fix the sheet.
    conj = {"s4": {rw: {w: ((v[0][0], -v[0][1]), v[1]) for w, v in tb.items()} for rw, tb in masters["s4"].items()}}
    sheet = {}
    for q, (row, *_) in TARGETS.items():
        for f in FLAVOURS:
            v = finite(Contractor(conj, {"149": c17, "101": root}), q, f)
            rel = abs(v - base[(q, f)]) / abs(base[(q, f)])
            check(0 < rel < D("1e-6"), f"T1[{row}] {f}: causal-sheet Born shift {rel} outside the Born-blind window")
            sheet[f"T1[{row}]|{f}"] = {"finite_raw": fmt(v, 16), "relative_change": fmt(rel, 4)}
    sheet["statement"] = ("M -> conj(M) on the s4 masters moves the finite Born totals by less than 1e-6 relative: the CP-even "
                          "Born projection is nearly sheet-blind, so the sheet is fixed at master level (analytic masters, "
                          "D0409 anchor wrong_causal_sheet), not by the Born value")
    out["wrong_causal_sheet_born"] = sheet
    out["dropped_induced_tails"] = {f"T1[{TARGETS[q][0]}]|{f}": fmt(abs(base_raw[(q, f, "direct")]["s4"][0] - base[(q, f)]) / abs(base[(q, f)]), 4)
                                    for q in TARGETS for f in FLAVOURS}
    out["statement"] = ("each mutation must move the finite totals by more than 1e-3 relative or be rejected; the root flip "
                        "negates T1[22] exactly and cannot affect T1[17], the uncrossed c17 cannot affect T1[22]")
    return out


# ----------------------------------------------------------------------------------------------- bookkeeping
def coverage(data, st):
    u = data["provenance"]["public_row_union"]
    below = st["rows_below_T1_223"]
    public = sorted(u["public_rows_at_parent"])
    new = sorted(TARGETS[q][0] for q in TARGETS)
    check(set(public) <= set(below), "public rows outside the 36")
    check(not set(public) & set(new), "rows 17/22 were already public")
    check(len(public) == u["public_count_at_parent"] == PUBLIC_ROWS_AT_PARENT, "public count at the parent")
    after = sorted(set(public) | set(new))
    check(len(after) == u["public_count_after_release"] == PUBLIC_ROWS_AT_PARENT + 2, "union arithmetic")
    open_rows = sorted(set(below) - set(after))
    check(open_rows == [5, 6, 7, 8, 9, 10], f"open rows {open_rows}")
    return {"parent": u["parent"], "public_rows_at_parent": public, "public_count_at_parent": f"{len(public)}/36",
            "new_directions": new, "public_rows_after_release": after, "public_count_after_release": f"{len(after)}/36",
            "open_rows": open_rows,
            "statement": ("T1[17] and T1[22] are the last two four-line directions below T1 223; the open rows 5-10 are the "
                          "six three-line directions; in-progress private work is never counted; no amplitude total")}


def double_counting(data, raw):
    sh = data["review"]["blind"]["kalt_single_parent_shares_analytic"]
    out = {}
    for q, (row, *_) in TARGETS.items():
        for f, fk in (("n_l^0", "n_l0"), ("n_l^1", "n_l1")):
            shares = sh[f"T1_{row}_native{q}"][fk]
            tot = raw[(q, f, "total")]["analytic"][0]
            vals = {k: D(v["raw"]["0"]) for k, v in shares.items()}
            ssum = sum(vals.values(), D(0))
            check(abs(ssum - tot) <= D("1e-18") * abs(tot), f"T1[{row}] {f}: k-alt shares do not sum to the class")  # printed to ~22 digits
            out[f"T1[{row}]|{f}"] = {"class_total_finite_raw": fmt(tot, 10),
                                     **{k: {"finite_raw": fmt(v, 10), "share_over_total": fmt(v / tot, 4)} for k, v in vals.items()},
                                     "sum_of_k_alt_shares_minus_total": fmt(ssum - tot, 3)}
    r = D(out["T1[22]|n_l^0"]["kalt_from231"]["share_over_total"])
    check(abs(r - D("2.818")) < D("0.01"), f"unexpected 231-share ratio {r}")
    out["warning"] = ("single-parent shares are ordering-dependent routing ledgers contained in the complete class: they must "
                      "never be added to it, to each other across orderings, or to any other result. Example: for T1[22] "
                      "n_l^0 the k-alt 231-only share is +2.82 times the class total. The k-alt shares are SUPPLIED BY THE "
                      "REVIEW (analytic masters); the replay checks only that they sum to the class (max absolute difference "
                      "in GeV^-2 given per class). A default-ordering 231 share is not reproducible from shipped Born-level "
                      "data and is not quoted")
    return out


PUBLIC_NATIVE_CORES = frozenset({"0", "23", "86", "23-86", "31", "33", "87", "101", "149", "149-101", "165", "213", "215",
                                 "244", "247", "247-245", "254"})
NATIVE_TOKEN = r"(?:gg-common-)?native(\d+(?:-\d+(?![A-Za-z]))?)(?:-[A-Za-z0-9]+)?(?:-cluster)?(?:\.json)?"
# Private fragments are written {~...~} and stored REVERSED (decoded at run time), so that this file and its tests
# contain none of them in any form and the scan below also runs, unexempted, over this file itself.  (The first
# release wrote them with one-character regex classes such as "[i]", which hid them only from a literal scan; the
# regular expressions are unchanged.)
def decode(stored):
    return re.sub(r"\{~(.*?)~\}", lambda m: m.group(1)[::-1], stored)


FORBIDDEN_STORED = (r"/{~derahs~}/", r"/{~emoh~}/", r"/{~egarots~}/", r"/{~ehcac-dliub/nommoc~}", r"/{~pmt~}/",
                    r"(?i){~ihcsrihv~}", r"(?i){~seilhpti~}", r"(?i){~xilebu~}", r"\b{~edonb~}\d+",
                    r"(?i){~atadytiratinulacol_pti~}", r"\b{~sitarg~}\b", r"\b{~tsevni-upc~}\b",
                    r"(?i){~elbatpmeerp_upc_boj~}", r"(?i)bearer\s+[A-Za-z0-9]", r"{~-tna-ks~}",
                    r"(?i)(?:password|passwd|secret|token)\s*[=:]\s*['\"]?[A-Za-z0-9/+_.-]{12,}", r"-----BEGIN [A-Z ]*PRIVATE KEY",
                    r"\b[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}\b", r"\b{~f3862f2e~}\b",
                    r"(?i)\b{~inimeg~}\b", r"(?i)\b{~edualc~}\b", r"(?i){~ciporhtna~}", r"(?i)\b{~ianepo~}\b",
                    r"(?i)\b{~-tpg~}\d", r"(?i)\b{~xedoc~}\b", r"(?i)\b{~daerht 3T~}",
                    r"(?<![A-Za-z0-9._%+-])[A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+\.[A-Za-z]{2,}",
                    r"(?i){~tnuocca-edualc~}", r"(?i)\b{~_phg~}[A-Za-z0-9]{20,}")
FORBIDDEN = tuple(decode(rx) for rx in FORBIDDEN_STORED)
ABSOLUTE_TOKEN = r"(?:^|[\s\"'=(\[,])/(?!(?:bin/bash|usr/bin/env)\b)[A-Za-z][A-Za-z0-9_.-]*/"


_FORBIDDEN_RX = [re.compile(rx) for rx in FORBIDDEN]


def privacy_hits(text):
    hits = [m.group(0) for c in _FORBIDDEN_RX for m in c.finditer(text)]
    hits += [m.group(0) for m in re.finditer(ABSOLUTE_TOKEN, text, re.M)]
    hits += [m.group(0) for m in re.finditer(NATIVE_TOKEN, text) if m.group(1) not in PUBLIC_NATIVE_CORES]
    return hits


def privacy_scan(files):
    texts = {}
    for k, b in files.items():
        if not k.startswith(PKG + "/") or k.endswith("/") or k == f"{PKG}/{MANIFEST}":
            continue                            # the manifest (digests and relative names) is scanned by verify_manifest
        texts[k] = (gzip.decompress(b) if k.endswith(".gz") else b).decode()
    hits = {k: privacy_hits(t)[:3] for k, t in texts.items()}
    hits = {k: v for k, v in hits.items() if v}
    check(not hits, f"privacy scan: {hits}")
    return {"files_scanned": len(texts), "forbidden_patterns": len(FORBIDDEN),
            "rules": "forbidden patterns (paths, user, host, cluster, account, partition, provider, thread, token, key, "
                     "e-mail), absolute-path tokens, other private native lanes", "hits": 0}


def compare_external(data, phys, raw, spin):
    prod = data["producer"]["targets"]
    out = {}
    worst, n = D(0), 0
    for q, (row, *_) in TARGETS.items():
        for f in FLAVOURS:
            for kind in KINDS:
                mine, theirs = raw[(q, f, kind)], prod[q]["born_column16"][f"{f}|{kind}"]
                scale = max(abs(v) for v in mine["s4"].values())
                for b in ("s4", "s0"):
                    if f"born_{b}" in theirs:
                        for k, v in theirs[f"born_{b}"].items():
                            worst = max(worst, abs(mine[b].get(int(k), D(0)) - D(v)) / scale)
                            n += 1
                    if f"finite_exp_{b}" in theirs:
                        worst = max(worst, abs(with_exp(mine[b]) - D(theirs[f"finite_exp_{b}"])) / scale)
                        n += 1
                bank = prod[q]["born_column16_bank_masters"][f"{f}|{kind}"]
                for k, v in bank["born_s4"].items():
                    worst = max(worst, abs(mine["bank"].get(int(k), D(0)) - D(v)) / scale)
                    n += 1
    check(worst < D("1e-15"), f"producer Born numbers differ by {worst}")
    out["producer_column16"] = {"values_compared": n, "max_relative_to_largest_order": fmt(worst, 3),
                                "note": "the producer printed binary64 decimal strings (about 16 digits)"}
    # spin: producer printed 12 digits
    ws, ns = D(0), 0
    names = {"P_minus_L68_full_spin_shift|total": ("n_l^0", "P_minus_L68_full_spin_shift"),
             "packed_col19|total": ("n_l^0", "packed_col19_2cprime_plus_3cprime_eps"),
             "cprime_eps2|total": ("n_l^0", "cprime_eps2"),
             "orientation_D0939_minus_D0937_col19|total": ("n_l^1", "orientation_D0939_minus_D0937_col19")}
    for q, (row, *_) in TARGETS.items():
        ps = prod[q]["spin"]
        for pk, (f, mk) in names.items():
            e = ps[f][pk]
            for m in ("finite_raw", "finite_exp"):
                a, b = D(spin[f"T1[{row}]"][f][mk][m]), D(e[m])
                ws = max(ws, abs(a - b) / abs(b))
                ns += 1
    check(ws < D("1e-10"), f"producer spin numbers differ by {ws}")
    out["producer_spin"] = {"values_compared": ns, "max_relative": fmt(ws, 3), "note": "producer printed 12 digits"}
    # controls: root flip and uncrossed chart (producer's own runs)
    ctl = {}
    for q, cname, mname in (("101", "control_neg101-flipG3", "root_flip_-sqrtG3"), ("149", "control_ctl149-uncrossed", "c17_uncrossed_chart")):
        row = TARGETS[q][0]
        for f in FLAVOURS:
            theirs = D(prod[q][cname][f"{f}|total"]["born_s4"]["0"])
            mine = D(data["_negative"][mname][f"T1[{row}]|{f}"]["finite_raw"])
            ctl[f"{mname}|T1[{row}]|{f}"] = fmt(abs(mine - theirs) / abs(theirs), 3)
            check(abs(mine - theirs) <= D("1e-14") * abs(theirs), f"producer control {cname} {f} differs")
    out["producer_controls"] = ctl
    # frozen blind predictions: like for like per source, every class, every order
    bl = data["review"]["blind"]["blind_predictions"]
    wb, nb = D(0), 0
    for q, (row, *_) in TARGETS.items():
        for f, fk in (("n_l^1", "n_l1"), ("n_l^0", "n_l0")):
            for kind in KINDS:
                b = bl[f"T1_{row}_native{q}"][fk][kind]
                mine = raw[(q, f, kind)]
                scale = max(abs(v) for v in mine["s4"].values())
                for src in ("analytic", "s4", "s0"):
                    for k, v in b[f"raw_laurent_GeV_m2_{src}"].items():
                        wb = max(wb, abs(mine[src].get(int(k), D(0)) - D(v)) / scale)
                        nb += 1
                    wb = max(wb, abs(with_exp(mine[src]) - D(b[f"exp_finite_GeV_m2_{src}"])) / scale)
                    nb += 1
    check(wb < D("1e-25"), f"frozen blind predictions differ by {wb}")
    out["review_blind_predictions"] = {"values_compared": nb, "max_relative_to_largest_order": fmt(wb, 3),
                                       "note": ("like-for-like per master source (analytic, s4, s0); blind predictions were "
                                                "frozen before the reviewer read any producer output, but the reviewer used the "
                                                "same binary64 numerator packets, the public 247 triangle plans and weight "
                                                "loader, and the same Born projector as the producer: the agreement tests the "
                                                "reduction and the contraction, not those shared inputs")}
    # eps^-3 bound of T1[22] (GeV^-2) against the review's corrected numbers
    rb = data["review"]["milestone_native_101_analytic_proof"]["residual_sensitivity_eps_m3"]["D0409_s4_err_w1_propagated_Born_GeV_m2"]
    mine = data["_poles"]["T1[22]_eps^-3_bound_if_the_tabulated_weight1_error_were_real_GeV^-2"]
    for f, fk in (("n_l^0", "n_l0"), ("n_l^1", "n_l1")):
        a = D(mine[f]["born_eps^-3_bound_from_tabulated_weight1_error_GeV^-2"])
        check(abs(a - D(rb[fk])) <= D("1e-3") * a, f"eps^-3 bound {f}: {a} vs review {rb[fk]}")
    out["T1[22]_eps^-3_bound_vs_review"] = {f: {"replay": mine[f]["born_eps^-3_bound_from_tabulated_weight1_error_GeV^-2"],
                                               "review": rb[fk]} for f, fk in (("n_l^0", "n_l0"), ("n_l^1", "n_l1"))}
    return out


def hierarchy(phys, mass, spin, data):
    """Uncertainty tiers in GeV^-2 (finite raw unless stated), each component kept separate."""
    rs = data["review"]["milestone"]["uncertainty_and_spin_orientation_split_GeV_m2"]
    out = {}
    for q, (row, *_) in TARGETS.items():
        key = f"T1[{row}]"
        r = {}
        for f in FLAVOURS:
            e = phys[key][f]["total"]
            r[f"{f}|transport_radius_s4_table"] = e["transport_radius_finite_raw_s4_table"]
            for s in ("s0", "bank", "analytic"):
                r[f"{f}|s4_minus_{s}"] = e[f"s4_minus_{s}_finite_raw"]
            r[f"{f}|binary64_mt_shift"] = mass["signed_shift_binary64_minus_decimal"][f"{key}|{f}"]["finite_raw"]
        rr = rs[f"T1_{row}_native{q}"]
        r["n_l^0|col16_minus_routeA (review only)"] = rr["D0496_col16_minus_routeA_raw0"]["total"]
        r["n_l^0|col17_vanishing_colour (review only)"] = rr["D0496_col17_vanishing_colour_raw0"]["total"]
        r["n_l^1|orientation_D0939_minus_D0937"] = spin[key]["n_l^1"]["orientation_D0939_minus_D0937_col19"]["finite_raw"]
        r["n_l^0|cprime_eps2"] = spin[key]["n_l^0"]["cprime_eps2"]["finite_raw"]
        r["n_l^0|P_minus_L68_quadratic_spin_shift"] = spin[key]["n_l^0"]["P_minus_L68_full_spin_shift"]["finite_raw"]
        r["common_degree0_or_degree1_numerator_bias"] = "UNMEASURED: not bounded by any internal check"
        out[key] = r
    out["tiers_GeV^-2"] = [
        "1. master transport: s4 - s0, s4 - bank, s4 - analytic about 1e-30 (s4 table radius up to 1.7e-26)",
        "2. binary64 m_t prefactor (6.56e-17 relative, up to 3.1e-18 absolute) and the review-only colour-route controls "
        "(col16 - route A, col17 vanishing colour) about 1e-17",
        "3. light orientation D0939 - D0937 and the D0496 c' eps^2 term, 2e-14 to 8e-14",
        "4. D0496 quadratic spin shift P - L68, 1.60e-12 (T1[17]) and 5.17e-12 (T1[22]) finite raw",
    ]
    out["not_bounded"] = ("a common numerator bias of degree 0 or 1 in eps shared by the D0496 / D0937 / D0939 binary64 inputs "
                          "is NOT bounded by any internal check (IBP, orderings, banks, spin/orientation differences and the "
                          "D0409 anchors are all invariant under it); the review illustrates that a 1e-12 bias would shift the "
                          "finite values by about 7e-17 to 5e-14 GeV^-2 over both flavours (1e-15 to 5e-14 for n_l^0). None "
                          "of the tiers is a total error.")
    return out


def run(data, timings=None):
    t0 = time.perf_counter()
    stages = {}

    def stage(name, fn, *a):
        t = time.perf_counter()
        r = fn(*a)
        if timings is not None:
            timings[name] = round(time.perf_counter() - t, 3)
        return r

    st = stage("structure", structure, data)
    lit, chart, c17, c17_unc, root = stage("literal_basis", literal_basis, data, st)
    recon, fit_primes = stage("reconstruction", reconstruction, data)
    lows = stage("lowest_orders", lowest_orders, data)
    ledger = stage("ledger", ledger_checks, data, fit_primes)
    poles = stage("poles", pole_checks, data)
    mids = stage("mids", mid_checks, data)
    masters, zeros = stage("masters", master_tables, data)
    agree = master_agreement(masters)
    con = Contractor(masters, {"149": c17, "101": root})
    phys, raw, sers, rads = stage("physics", physics, data, con)
    data["_poles"] = pole_statements(con, sers, masters, root)
    mass = mass_control(raw)
    spin = stage("spin", spin_ledger, data, con, raw, rads)
    split = review_spin_split(data, spin)
    anchor = stage("d0409_anchor", d0409_anchor, data, masters, c17, c17_unc, root)
    data["_negative"] = stage("negative_controls", negative_controls, data, masters, raw, c17, c17_unc, root)
    cov = coverage(data, st)
    dc = double_counting(data, raw)
    ext = stage("compare_external", compare_external, data, phys, raw, spin)
    priv = stage("privacy", privacy_scan, data["files"])
    if timings is not None:
        timings["total"] = round(time.perf_counter() - t0, 3)
    return {
        "schema": "ttH-common247-native149-101-projections-v1",
        "scope": ("complete grouped parent-247 coefficient projected onto T1[17] (native 149, T1 sector 85) and T1[22] "
                  "(native 101, T1 sector 147) at the archived 500 GeV event, both flavour sectors; building blocks of the "
                  "two-loop gg amplitude, NOT an amplitude total, not a physical parent total and not a second-event result; "
                  "the two directions are independent results and are never added"),
        "conventions": {"observable": "bare unaveraged 2 Re sum_h B_h^dagger G M_h in GeV^-2, g_s = |g_Htt| = 1",
                        "scale": "m_t = mu = 173.3 GeV (decimal), archived 500 GeV event, crossed paper chart (m_t = 1)",
                        "measure_raw": "d^Dk/(i pi^{D/2}) per loop, D = 4 - 2 eps; native phase -i/[(16 pi^2)^2 m_t]",
                        "measure_exp": "whole Laurent series times e^{2 gamma_E eps}",
                        "flavours": "n_l^1 = D0937 + D0939, n_l^0 = D0496",
                        "classes": "total = all weighted 247 words; induced = eight-line upper-row tails; direct = total - induced (exact)",
                        "sources": ("s4 = D0409-matched transport, s0 = independent boundary, bank = e951f88 native planar bank, "
                                    "analytic = reviewer's transport-free Feynman-parameter masters (50 digits)"),
                        "column": "16 = Born route A"},
        "structure": st, "literal_basis": lit, "reconstruction": recon, "lowest_orders": lows,
        "ledger": ledger, "poles": poles, "mids_vs_released_five_line": mids,
        "masters": {"explicit_zeros": zeros, "agreement": agree},
        "physics": phys, "pole_structure": data["_poles"], "mass_control": mass, "spin_orientation": spin,
        "review_spin_split": split, "d0409_convention_anchor": anchor, "negative_controls": data["_negative"],
        "coverage": cov, "double_counting": dc, "comparisons": ext, "uncertainty_hierarchy": hierarchy(phys, mass, spin, data),
        "privacy": priv,
        "not_established": [
            "no external anchor of the 247-row coefficient itself (the D0409 and analytic anchors fix masters and conventions only)",
            "no second physical event (500 GeV coefficients only)",
            "a common degree-0 / degree-1 in eps numerator bias of the binary64 inputs is not bounded by any internal check",
            "the induced/direct split of spin and orientation and the col16-route-A / col17 controls exist only as one "
            "reviewer evaluation (supplied by the review, not an exact fit)",
            "no amplitude total: rows 5-10 below T1 223 and every parent outside the 247 row are open",
        ],
    }


def dump(obj):
    return json.dumps(obj, indent=1, sort_keys=True) + "\n"


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--output", type=Path, help="write projections.json here instead of comparing with the tracked one")
    ap.add_argument("--timings", action="store_true", help="print per-stage wall times to stderr")
    a = ap.parse_args(argv)
    t0 = time.perf_counter()
    files = read_files()
    man = None if a.output else verify_manifest(files)
    data = parse(files)
    timings = {}
    proj = run(data, timings)
    text = dump(proj)
    if a.output:
        a.output.write_text(text)
        print(f"wrote {a.output}")
    else:
        tracked = files[f"{PKG}/projections.json"].decode()
        check(text == tracked, "recomputed projections differ from the tracked projections.json")
        print(json.dumps({"replay": "PASS", "manifest_entries": man["entries"], "projections_identical": True,
                          "wall_seconds": round(time.perf_counter() - t0, 2)}))
    if a.timings:
        print(json.dumps(timings), file=sys.stderr)
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except ReleaseError as e:
        print(f"REPLAY FAILED: {e}", file=sys.stderr)
        sys.exit(1)
