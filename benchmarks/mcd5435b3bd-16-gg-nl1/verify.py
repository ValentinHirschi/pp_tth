#!/usr/bin/env python3
"""Offline verifier for benchmarks/mcd5435b3bd-16-gg-nl1 (Python standard library only).

16 gg n_l^1 graphs of the two-loop integral family Mcd5435b3bd, cell gg-two_loop_born-1, archived 500 GeV event,
all released with label after an independent review. Keyed strictly by (stable_id, cell).

    python3 -B verify.py            run every check and negative control, compare with results.json (byte-identical)
    python3 -B verify.py --write    (re)write results.json

Exit status 0 only if every check passes, every negative control is detected and results.json regenerates identically.
Privacy checks compare sha256 digests only: this file holds no private word, path or label in plain text.
"""
import copy
import gzip
import hashlib
import json
import os
import re
import sys
from decimal import Decimal as Dec, getcontext
from fractions import Fraction as Fr

getcontext().prec = 90
HERE = os.path.dirname(os.path.abspath(__file__))
CELL = "gg-two_loop_born-1"
OTHER_CELL = "gg-two_loop_born-0"
CHARTS = ["fam_id", "fam_beam", "fam_heavy", "fam_beam_heavy"]
CONVS = ["raw|mu=m_t", "exp|mu=m_t", "raw|mu^2=1GeV^2", "exp|mu^2=1GeV^2"]
ORDERS = [-4, -3, -2, -1, 0]
M_T = Fr(3048725841497293, 17592186044416)          # binary64(173.3)
CLASH_NAMES = ["D0976", "D0977", "D0978", "D0979", "D0985"]
DEGRADED, SECTOR180, PARTIAL = "02011011", "00101101", "00211011"

# ---------------------------------------------------------------- pinned inputs (sha256 only)
PIN_INPUTS = {
    "values record (producer, 16 values, exact coefficients)": "52edbddb4243bba60f6b7107ad98b925d009c9252848f5698bde73d1d0e302e1",
    "boundary-level bound record (producer, exact 512-bit linear bound)": "32ccf011e37b9eb155aea67c9bda6b88ad59014d3a7c259e1797b13b9d0cabd7",
    "independent review (16/16 release with label)": "ff2dd3aa6b924acebf77f26df58ad385c7b5f7c3b4a23107d418167afa45e465",
    "numerators record (16 exact numerators)": "d95c17551751f533c7ae5b68d26f20a30bf4ae1243d179de0796b98183d73e50",
    "masters record (50 masters, bank)": "9439ca67cb74b6c0db8ce36211e2bebed27cc42e799d6c838fa4cecd5d387518",
    "masters independent review": "62a213f86b5e9b1c4d82ea590fbd8ffab70dbe4b4cffe59ecf0904105ee92a4e",
    "bound run per-graph budget output (source of the shipped Jacobians)": "bb2d1eaf54d82f8d101c06537b8d1b4251767896db0e7af5b660a36ae7f152f0",
    "E-boundary table (source of the shipped SDs)": "9e0bb7cc73eaa6d11678599a962faef2507355b3424c908dc0384b327563ebf5",
}
PIN_BANKS = {"fam_id": "b508f4f751aca986dffcd011ac3facd2f2b1d563e7ccd994c35c85b5c529e07a",
             "fam_beam": "356315cb0a6dcedf0a29c51395c9920372216e2b3a4b59bf808d0e9589870e08",
             "fam_heavy": "26f3ed9bb36e11fc8ddb4f372e7564f97f1c8c4f60798e45614f4613d52552fe",
             "fam_beam_heavy": "1073b8ea080e5e095a59bd29b61f77d0e86356bdf2398164212071b365fd8e71"}
# the 9 release labels of the independent review, verbatim (sha256 of the UTF-8 text, in order)
LABEL_SHA = [
    "3e9fc31d5f318343e78f5c49032cfc3c4911781d5315f0e7f81eed74f5884e50",
    "d3d7c2f5d372456597e6cde725c3b7308abfe533d365a96074ab797f8ca10cff",
    "3487bf25181bae6116c06d0a585be3f30940b28309c15293b8b757f831f3a80b",
    "ff86fdbdeaef0e198c25437c529d3817049d43ab73e7b7c62328c70591f37240",
    "db28b6f61ee6be23a3bc8087786662fff9839db9813c6cc836e19f7d69d6d685",
    "8a3af50b7bb4e60eba1756d40a509e5a679eb5c1766b41287c47955a290dc240",
    "c1666b52a7d549ea93be2f27b5ffd0bd107a4c53d807ce0c0bb1a71817e93427",
    "a606294a84b4486ffc2e1411969125f8243c5953e5cc58d12e0795c396d94ca2",
    "30d67fd755cce921ae80b64ad08663f5625ff78544959ea3e11d48e2c5fe71d5",
]
# ---------------------------------------------------------------- hygiene digests
BANNED_TOKEN_SHA = set([
    "054cb3e0cbb8a8f40cb895f050b3e6cf135bc2db0475e146f23242bd7daeb946",
    "06d503a2c267cbbaed8c69e6024d41f596aa6488c70e654c6ae19bf1e3f1c274",
    "07c76ed560bedbfa7f9942e1c55a61adeb5793492f31e0c4a520c113add75a5b",
    "10c7fb858a3a81d43f693c56fa640df1b1796d3fdc308bd5e9d2e3abb905cb94",
    "16fd5462d7a90a57aa9644ddaddc458d67b23e3e08001c7a0df33dc4120aec6d",
    "2ad53ccf115c74179aba5244d059c43ac81c8f49ac5ba157018bf1228aa97603",
    "2ca9126fd53aff231da777a562ad351b0186ab695cc5bd5ad4e8d04a1a43b542",
    "2cb0f6b927854cf9f971608598335a0d2aed17f4ad83acacb8426474ee85dd80",
    "2df962d37ee229c547fb4ebef038a1eaecd0cd6f1c109746f4a9c1fa80329254",
    "2f115aa30561266bc5117e5c12d2f4ec1b238cee5fd8f102a91fe8b2fb63c5e0",
    "35b5b4cea1f329d9716d48781aede7c38ae4efca52e61030672adf6ef8ed93cd",
    "3dd6928ab68e4d654247a47b0d4dda6cffb307314df6f06fb794d861f834d666",
    "44233d3b357ece52de75ac3e8ca3fd00af8fabb62b213cb1a4f4aedeeccaa654",
    "475205a033b000a55a46f33afa3b5c151168c6ce414bdf9478ff2f97788e37a7",
    "530ba61cb91092870520bfb351babcf75eb3dc7640f166f103540d9f3aa1adbf",
    "55947ba23531728b269ca3db67f8aaf30cb52d65648b33a4740a39c7a6f2782e",
    "57a4674dc1e772291c45d703d128ad13011e4dd769b1a756fea107431072de8a",
    "5cae769aa4ea01b6cab047a77f708020b4aa68536114491329dd1f3ceb403669",
    "5e7d6d6870a1281316eaf0e9694a9fc811747c992b923ba36de7c47a45bb9c59",
    "6081c4b328d136629bde46182536c0ea49534168b149e40fabd62c1cb113589b",
    "62a19ed7c96c4a0d65434458c900a87fe9994b629166235007a1bd5af63ae850",
    "6bbacce6d386bcfc93dd0722620891762f107b46147892cc5be08c953131c0d7",
    "6bd9bc0ccb08cdedb54cc3a4caf6404297aec10d7bd312cc980c78077a87bf5e",
    "7063dece7cccf374d9fa1ee30ff23300fa42477e064e69be7bb6d01c0cfff682",
    "717ddc2fd68c151949e471cf8d9c5040fbaa01c266b904fc8272585c036951f6",
    "74fd3f1c70b533c9dfd57d7d85243c2da09f29df18e9b6f68b9d8dee36a277ef",
    "7d8f4efd71c08133a8c332b4dd3c9bbe0dc7cf9ec55351eb2cd9536ffb7dee8f",
    "7ec5503b4872b25b129726ea0bf10296891e06f16a02475edfa5a443bec5b0f9",
    "80332007feae7b78d14cb58d15fe5c1c7adaa1103a2fdda012e54bc8526c0da8",
    "8dd50c6951151d7362a78a768dc7a325e44533e8c2d32dbc5e1dc9afaa9262d2",
    "94ec70aa889585c42da69bb40f73e01187b9eeed6eb78ee20e6f2c033583203c",
    "9822f98a7c35610041ccc27ef502ee91670d773bb020a4b4cf2e8229c26fb89a",
    "9af211329b2fc82e5efe906062c730082819b23fe8394bc435e0b1bf0458eb54",
    "9e343bcfba4cb6b971aa00376a9aa443d1a3c0487a73a4311d87163a9addf492",
    "a4b818a41f73a5fa8c27acb2bb2fb95a906cdb2d6e5a7b3e17453be1a2d7f2aa",
    "aae4a1510591e53df0352a34b5b7090d39d59918f9a4ce62f4c6744fe3dda007",
    "adfb8672f9f5235bcc3cf9ef76444d6baf0cc612da881ff38d7367bec1e4c4ac",
    "b2183bba2a811a948fe1caac63f0923da822e7cc9e67824e189c2571f4a37f39",
    "b7e0487d11349b0b42c91c37a2888565393bdc103e12578caf499dcb082f70ff",
    "bd7f9b655cbdc8555abd17e1b065518335cf5ae817119d5099dfdc216203bd14",
    "bed0395a9dd81fd91bcea1a166febe73e421db15c8d43888e3091581831e1826",
    "bfb301b26ca5590c4cd741bea37c36d5b4e5fb92dc4880e8c89448bf82b2b94c",
    "c1122c588e9dfb7bbf72185c2c46ef2215a6c7a94c490e7b3f6b177acb9abedc",
    "c52ea77018bc3c2802595c69bdc4f9dd3465fc0802662fbc2e25c92d57c9522f",
    "c857d09db23e6822e3600bc06ad8d58f92ed62bc8efd81c753f77048662cb97d",
    "caea77cb1b0ed766ad1bd9c2fea6e7474c41fadd16e4cc3d27599a043e2f7139",
    "d48657d89f5c4f8ab15d1435abcc9aede378938a966f6d50e7df7160f2e674b6",
    "d91055197a09a9625f14694092965b96031160609a42bc12fb54a4985c0ea2fa",
    "dbd86c4b97244f24f8adff17b395ac0038e4bc7bc4bedfc9b45c6b7f0eacb554",
    "df8dc6705f82c73481db1f2801d78dba2c61bb0f1ca181820558894da8ee7dde",
    "e3753d4eaca0dc02e794515bdc1525ab5d49c830bfa1560cd94d144771b2ac4a",
    "e3cd4a8c6bc8f05d33f55d056c4304736aaedbc1dbb3d7e63d4f6c76a720d89d",
    "e75394d5816117740ee35febddd70f72865164b414572efe359badf615f03293",
    "e8f65d6b8c740809ade63df210949f0b1ae44688afcae216a6510da9eb1972d0",
    "f0020903c8e32cfb56d1e4877b1e5e19e2bb129c54ad28f47d4155550ff4ff66",
    "f14cf9b862c9f0dc4f85d607dd0c97b3a987fe1e6b217167344a92f71852c1f0",
    "f43e729cf64e396cfd06d642f1f51cb77ce3f160ead4137819f831d947a163be",
    "f54933ace0e4d98046b480f9d89d972bbbb1d05a6c94d8ac2be386362cd35dc5",
    "f72ae0c9ef66c9b28790fadd7e6725ab38a5c5d59470f286ff0720eecf36ae00",
    "f9ec3d440f2ad29fabb699ed1e6ac9310bf9ba943abb541035ca32baa97f651e",
    "fe50a84ef6d931ba4d3b5a036db15cb480a63ced840f5678218863302827e178",
    "fe57791e8c548a58daefe5bf00867fbe53c09ea650379458378fd56de2ca1122",
])       # user, host, cluster and batch-system words, run labels, job ids, a control canary
BANNED_ROOT_SHA = set([
    "49a25f9feefaffecad0fcd30c50dc9331cff8b55ece53def6285c09e17e6f5d7",
    "4ea140588150773ce3aace786aeef7f4049ce100fa649c94fbbddb960f1da942",
    "5a9cb6b54ea56d52a69891af8c21afb73d3841611bbabb5d7c61312d81e6e041",
    "92a5dc04bd6f9fb8f29f8066fed8a5c1e81bc59ad48a11283b63736867e4f2a8",
    "a4d26868017c0ccffe2efe50944ef4211834660cca834c6e9f86dec6a88246fa",
])         # private file-system roots, matched as /<word>/
BANNED_CHAR_SHA = "c3641f8544d7c02f3580b07c0f9887f0c6a27ff5ab1d4a3e29caf197cfc299ae"              # the at-sign
TILDE_SHA = "7ace431cb61584cb9b8dc7ec08cf38ac0a2d649660be86d349fb43108b542fa4"                 # home-relative paths: this character followed by a slash
TOKEN_RE = re.compile(r"[a-z0-9_]+")
ROOT_RE = re.compile(r"/([A-Za-z_]+)/")
DOUBLE_RE = re.compile(r"(?<![A-Za-z0-9])([A-Za-z])\1(?![A-Za-z0-9])")
JOBID_RE = re.compile(r"(?<![\w./+-])(?![012]{8}(?![\w/]))[0-9]{7,9}(?![\w/.])")


def sha(b):
    return hashlib.sha256(b).hexdigest()


def sha_s(s):
    return sha(s.encode())


CANARY = sha_s("mcd5435b3bd-canary")[:12]   # not private; its digest is in BANNED_TOKEN_SHA so the word control runs without a private word


# ============================================================================================ context
def load_files():
    out = {}
    for root, dirs, files in os.walk(HERE):
        dirs[:] = sorted(d for d in dirs if d != "__pycache__" and not d.startswith("."))
        for f in sorted(files):
            if f.endswith(".pyc") or (root == HERE and f == "results.json"):
                continue
            p = os.path.join(root, f)
            out[os.path.relpath(p, HERE).replace(os.sep, "/")] = open(p, "rb").read()
    return out


class Ctx:
    def __init__(self, base=None):
        self.files = dict(base.files) if base else load_files()
        self._cache = {}

    def raw(self, rel):
        b = self.files[rel]
        return gzip.decompress(b) if rel.endswith(".gz") else b

    def json(self, rel):
        if rel not in self._cache:
            self._cache[rel] = json.loads(self.raw(rel).decode())
        return self._cache[rel]

    def set_json(self, rel, obj):
        text = (json.dumps(obj, indent=1) + "\n").encode()
        self.files[rel] = gzip.compress(text, mtime=0) if rel.endswith(".gz") else text
        self._cache.pop(rel, None)

    def text(self, rel):
        return self.raw(rel).decode()

    def graphs(self):
        return {g["stable_id"]: g for g in self.json("fixtures/values.json")["graphs"]}

    def graph_fixture(self, sid):
        return self.json("fixtures/graphs/%s.json.gz" % sid)


def fresh(ctx):
    return Ctx(ctx)


# ============================================================================================ constants
def dec(fr):
    return Dec(fr.numerator) / Dec(fr.denominator)


def atan_inv(n):
    x, n2, s, k = Dec(1) / n, n * n, Dec(0), 0
    term = x
    while True:
        t = term / (2 * k + 1)
        if t == 0 or abs(t) < Dec(10) ** -(getcontext().prec + 5):
            break
        s += t if k % 2 == 0 else -t
        term /= n2
        k += 1
    return s


def pi_dec():
    return 16 * atan_inv(5) - 4 * atan_inv(239)


def gamma_dec():
    # Brent-McMillan: gamma = U/V - ln n with exponentially small error e^(-4n)
    n = 60
    a = -Dec(n).ln()
    b = Dec(1)
    u, v = a, b
    k = 1
    eps = Dec(10) ** -(getcontext().prec + 5)
    while True:
        b = b * n * n / (k * k)
        a = (a * n * n / k + b) / k
        u += a
        v += b
        if abs(a) < eps * abs(u) and abs(b) < eps * abs(v):
            break
        k += 1
    return u / v


PI = pi_dec()
GAMMA = gamma_dec()
L_MU = -4 * dec(M_T).ln()                                  # 2 ln(1/m_t^2)
SCALE = Dec(2) / ((16 * PI * PI) ** 2 * dec(M_T))          # 2 / [(16 pi^2)^2 m_t]
CONV_C = {"raw|mu=m_t": Dec(0), "exp|mu=m_t": 2 * GAMMA, "raw|mu^2=1GeV^2": L_MU, "exp|mu^2=1GeV^2": 2 * GAMMA + L_MU}


def exp_series(c, nmax):
    out, t = [], Dec(1)
    for k in range(nmax + 1):
        out.append(t)
        t = t * c / (k + 1)
    return out


def transform(series, c):
    """series: dict n -> Dec (or complex pair); returns exp(c eps) * series for n in ORDERS."""
    e = exp_series(c, 4)
    return {n: sum((e[k] * series.get(n - k, Dec(0)) for k in range(0, n + 5)), Dec(0)) for n in ORDERS}


def rel(a, b):
    a, b = Dec(a), Dec(b)
    if b == 0:
        return Dec(0) if a == 0 else Dec("Infinity")
    return abs(a - b) / abs(b)


def fmt(x, n=4):
    return "%.*e" % (n, float(x))


# ============================================================================================ physics
def laurent_from_rational(num, den, upto):
    """exact Laurent coefficients of num(eps)/den(eps) (ascending lists of Fractions) from the lowest order up to eps^upto"""
    num = [Fr(x) for x in num]
    den = [Fr(x) for x in den]
    if not num:
        return {}
    vn = next(i for i, x in enumerate(num) if x != 0)
    vd = next(i for i, x in enumerate(den) if x != 0)
    nu, de = num[vn:], den[vd:]
    low = vn - vd
    q = []
    for i in range(upto - low + 1):
        s = nu[i] if i < len(nu) else Fr(0)
        for k in range(1, min(i, len(de) - 1) + 1):
            s -= de[k] * q[i - k]
        q.append(s / de[0])
    return {low + i: q[i] for i in range(len(q))}


def bank_index(ctx):
    mb = ctx.json("fixtures/masters-bank.json.gz")
    return {c: {m["row"]: m for m in mb["charts"][c]} for c in CHARTS}


def rebuild_S(ctx, sid, bank=None):
    """exact S_n (raw, mu = m_t) as (Re, Im) Fractions for n in ORDERS from the exact coefficients and the bank"""
    gf = ctx.graph_fixture(sid)
    bank = bank or bank_index(ctx)
    masters = bank[gf["chart"]]
    S = {n: [Fr(0), Fr(0)] for n in ORDERS}
    missing = 0
    for row in gf["coefficients"]["rows"]:
        m = masters[row["row"]]
        g = {o[0]: (Fr(o[1]), Fr(o[2])) for o in m["orders"]}
        kmin, kmax = min(g), max(g)
        for o, cre, cim in row["laurent"]:
            cre, cim = Fr(cre) / M_T, Fr(cim) / M_T
            for n in ORDERS:
                k = n - o
                if k < kmin:
                    continue
                if k > kmax:
                    missing += 1
                    continue
                gr, gi = g[k]
                S[n][0] += cre * gr - cim * gi
                S[n][1] += cre * gi + cim * gr
        lo = min(x[0] for x in row["laurent"]) if row["laurent"] else 0
        hi = max(x[0] for x in row["laurent"]) if row["laurent"] else 0
        if row["laurent"] and hi < -kmin:      # S_0 needs coefficient orders through eps^(-kmin)
            missing += 1
        del lo
    return S, missing


def values_from_S(S):
    """value_n = 2 Im S_n / [(16 pi^2)^2 m_t]; second component -2 Re S_n / [..]; 4 conventions"""
    im = {n: dec(S[n][1]) for n in ORDERS}
    re_ = {n: dec(S[n][0]) for n in ORDERS}
    out = {}
    for c in CONVS:
        ti, tr = transform(im, CONV_C[c]), transform(re_, CONV_C[c])
        out[c] = {n: (SCALE * ti[n], -SCALE * tr[n]) for n in ORDERS}
    return out


def sd_table(ctx):
    t = {}
    for s in ctx.json("fixtures/boundary-sd.json")["sources"]:
        for j, sd in zip(s["orders"], s["sd"]):
            t[(s["source"], j)] = Dec(sd)
    return t


def jac_variants(gf):
    """J^c_n(source, j) for every convention: exact exp(c eps) series product applied to the raw Jacobian before moduli"""
    raw = {}
    for n_s, ents in gf["boundary_jacobian"]["orders"].items():
        for src, j, re_, im in ents:
            raw.setdefault((src, j), {})[int(n_s)] = (Dec(re_), Dec(im))
    out = {}
    for c in CONVS:
        e = exp_series(CONV_C[c], 4)
        d = {}
        for key, ser in raw.items():
            for n in ORDERS:
                r = i = Dec(0)
                for k in range(0, n + 5):
                    if n - k in ser:
                        r += e[k] * ser[n - k][0]
                        i += e[k] * ser[n - k][1]
                if r != 0 or i != 0:
                    d[(key, n)] = (r * r + i * i).sqrt()
        out[c] = d
    return out


def bounds(ctx, sid, sd=None, scale_sd=None):
    """primary linear bound per convention and order: SCALE * sum |J^c_n(source, j)| * SD(source, j)"""
    gf = ctx.graph_fixture(sid)
    sd = sd or sd_table(ctx)
    jv = jac_variants(gf)
    out, by_src = {}, {}
    missing = []
    for c in CONVS:
        out[c] = {n: Dec(0) for n in ORDERS}
        by_src[c] = {n: {} for n in ORDERS}
        for ((src, j), n), a in jv[c].items():
            if (src, j) not in sd:
                missing.append((src, j))
                continue
            f = Dec(scale_sd.get(src, 1)) if scale_sd else Dec(1)
            t = SCALE * a * sd[(src, j)] * f
            out[c][n] += t
            by_src[c][n][src] = by_src[c][n].get(src, Dec(0)) + t
    return out, by_src, sorted(set(missing))


def max_rel(ctx, sid, bnd, convs=CONVS):
    v = ctx.graphs()[sid]["values_GeV-2"]
    m = Dec(0)
    for c in convs:
        for n in ORDERS[1:]:
            x = Dec(v[c][str(n)]["value"])
            if x != 0:
                m = max(m, bnd[c][n] / abs(x))
    return m


# ============================================================================================ checks
def check_manifest(ctx, out):
    lines = ctx.files["MANIFEST.sha256"].decode().splitlines()
    listed = {ln.split("  ", 1)[1]: ln.split("  ", 1)[0] for ln in lines if ln.strip()}
    files = set(ctx.files) - {"MANIFEST.sha256", "results.json"}
    mism = sorted(k for k, h in listed.items() if k in files and sha(ctx.files[k]) != h)
    unl, miss = sorted(files - set(listed)), sorted(set(listed) - files)
    content = ctx.json("fixtures/provenance.json")["shipped_content_sha256"]
    cbad = sorted(k for k, h in content.items() if k not in ctx.files or sha(ctx.raw(k)) != h)
    bad = mism + unl + miss + cbad
    out["manifest"] = {"pass": not bad, "compared": len(listed) + len(content),
                       "measured": {"files_listed": len(listed), "mismatches": mism, "unlisted": unl, "missing": miss,
                                    "fixture_content_hash_mismatches": cbad}}
    return bad


def check_provenance(ctx, out):
    p = ctx.json("fixtures/provenance.json")
    bad = []
    if p["inputs_sha256"] != PIN_INPUTS:
        bad.append("input pins")
    if p["masters_bank_sha256_by_chart"] != PIN_BANKS:
        bad.append("bank pins")
    ids = set(ctx.graphs())
    if set(p["coefficient_files_sha256"]) != ids or any(not re.fullmatch(r"[0-9a-f]{64}", h) for h in p["coefficient_files_sha256"].values()):
        bad.append("coefficient pins")
    k = p["producer_constants"]
    for name, mine in (("pi", PI), ("gamma_E", GAMMA), ("L_mu=2ln(1/mt^2)", L_MU), ("scale_2_over_(16pi^2)^2_mt", SCALE)):
        digits = len(k[name].replace("-", "").replace(".", "").split("e")[0].lstrip("0"))
        if rel(mine, k[name]) > Dec(10) ** -(digits - 2):
            bad.append("constant " + name)
    out["provenance"] = {"pass": not bad, "compared": len(PIN_INPUTS) + len(PIN_BANKS) + len(ids) + 4,
                         "measured": {"input_pins": len(PIN_INPUTS), "bank_pins": len(PIN_BANKS), "coefficient_pins": len(ids),
                                      "constants_recomputed": ["pi (Machin)", "gamma_E (Brent-McMillan)", "L = 2 ln(1/m_t^2)", "2/[(16 pi^2)^2 m_t]"],
                                      "failures": bad}}
    return bad


def check_identity(ctx, out):
    bad = []
    idn = ctx.json("identity.json")
    rt = ctx.json("fixtures/release-table.json")
    keys = [(g["stable_id"], g["cell"]) for g in idn["graphs"]]
    if len(keys) != 16 or len(set(keys)) != 16 or len(set(k[0] for k in keys)) != 16:
        bad.append("16 unique (stable_id, cell) keys")
    if any(c != CELL for _, c in keys):
        bad.append("cell")
    if idn["cell"] != CELL or idn["integral_family"] != "Mcd5435b3bd":
        bad.append("cell/family header")
    ref = {g["stable_id"]: (g["display_name"], g["chart"], g["lines"]) for g in idn["graphs"]}
    for src, rows in (("values", ctx.json("fixtures/values.json")["graphs"]), ("release-table", rt["graphs"])):
        got = {g["stable_id"]: g for g in rows}
        if set(got) != set(ref) or any(g["cell"] != CELL for g in rows) or len(rows) != 16:
            bad.append(src + " keys")
            continue
        for sid, g in got.items():
            if g["display_name"] != ref[sid][0] or ("chart" in g and (g["chart"], g["lines"]) != ref[sid][1:]):
                bad.append(src + " identity " + sid)
    for sid in ref:
        name = "fixtures/graphs/%s.json.gz" % sid
        if name not in ctx.files:
            bad.append("graph fixture missing " + sid)
            continue
        gf = ctx.graph_fixture(sid)
        if (gf["stable_id"], gf["cell"], gf["display_name"], gf["chart"], gf["lines"]) != (sid, CELL) + ref[sid]:
            bad.append("graph fixture identity " + sid)
    per_chart = {}
    for sid, (n, c, l) in ref.items():
        per_chart.setdefault(c, []).append(l)
    if sorted(per_chart) != sorted(CHARTS) or any(sorted(v) != [7, 7, 8, 8] for v in per_chart.values()):
        bad.append("2 + 2 structure per chart")
    names = {v[0]: k for k, v in ref.items()}
    cl = idn["display_name_clashes"]
    if sorted(x["display_name"] for x in cl) != CLASH_NAMES:
        bad.append("clash list")
    for x in cl:
        if x["this_package"] != {"stable_id": names.get(x["display_name"]), "cell": CELL}:
            bad.append("clash own key " + x["display_name"])
        if len(x["other"]) != 1 or x["other"][0]["cell"] != OTHER_CELL or x["other"][0]["stable_id"] in ref \
                or not re.fullmatch(r"[0-9a-f]{32}", x["other"][0]["stable_id"]):
            bad.append("clash other key " + x["display_name"])
    readme = ctx.text("README.md")
    for x in cl:
        if x["display_name"] not in readme or x["other"][0]["stable_id"] not in readme:
            bad.append("clash not in README " + x["display_name"])
    for sid in ref:
        if sid not in readme:
            bad.append("stable_id not in README " + sid)
    out["identity"] = {"pass": not bad, "compared": 16 * 4 + len(cl) * 3,
                       "measured": {"keys": len(set(keys)), "cell": CELL, "charts": {c: sorted(v) for c, v in sorted(per_chart.items())},
                                    "display_name_clashes_with_" + OTHER_CELL: [x["display_name"] for x in cl], "failures": bad}}
    return bad


def check_coefficients(ctx, out):
    bad, rows_n, orders_n = [], 0, 0
    bank = bank_index(ctx)
    for sid in sorted(ctx.graphs()):
        gf = ctx.graph_fixture(sid)
        words = bank[gf["chart"]]
        for row in gf["coefficients"]["rows"]:
            rows_n += 1
            if words[row["row"]]["word"] != row["master_word"]:
                bad.append("row/word %s row %d" % (sid, row["row"]))
            if row["R_re"]["numerator"]:
                bad.append("R_re nonzero %s row %d" % (sid, row["row"]))
            if not row["laurent"]:
                continue
            hi = max(x[0] for x in row["laurent"])
            L = laurent_from_rational(row["R_im"]["numerator"], row["R_im"]["denominator"], hi)
            got = {x[0]: (Fr(x[1]), Fr(x[2])) for x in row["laurent"]}
            exp_ = {k: (Fr(0), v) for k, v in L.items() if v != 0 or k in got}
            if min(L) < -1:
                bad.append("pole beyond eps^-1 %s row %d" % (sid, row["row"]))
            for k in set(got) | set(exp_):
                orders_n += 1
                if got.get(k, (Fr(0), Fr(0))) != exp_.get(k, (Fr(0), Fr(0))):
                    bad.append("laurent %s row %d eps^%d" % (sid, row["row"], k))
                    break
    out["exact_coefficients"] = {"pass": not bad, "compared": orders_n,
                                 "measured": {"graphs": len(ctx.graphs()), "nonzero_rows": rows_n, "laurent_orders_compared_exactly": orders_n,
                                              "rule": "R_r(eps) = i R_im(eps) (R_re = 0); exact Laurent expansion of the shipped rational function "
                                                      "equals the shipped Laurent coefficients; no coefficient pole beyond eps^-1; row <-> master word <-> bank row",
                                              "failures": bad[:10]}}
    return bad


def check_values(ctx, out, keep=None):
    bad, worst, n_cmp = [], Dec(0), 0
    bank = bank_index(ctx)
    rebuilt = {}
    for sid, g in sorted(ctx.graphs().items()):
        S, missing = rebuild_S(ctx, sid, bank)
        if missing:
            bad.append("missing master orders " + sid)
        vals = values_from_S(S)
        rebuilt[sid] = (S, vals)
        for c in CONVS:
            for comp, idx in (("value", 0), ("second_component_minus2ReS", 1)):
                scale = max(abs(Dec(g["values_GeV-2"][c][str(n)][comp])) for n in ORDERS)
                for n in ORDERS:
                    n_cmp += 1
                    shipped = Dec(g["values_GeV-2"][c][str(n)][comp])
                    d = abs(vals[c][n][idx] - shipped) / scale if scale else abs(vals[c][n][idx])
                    worst = max(worst, d)
                    if d > Dec("1e-36"):
                        bad.append("%s %s %s eps^%d" % (sid, c, comp, n))
    if keep is not None:
        keep.update(rebuilt)
    out["central_values"] = {"pass": not bad, "compared": n_cmp,
                             "measured": {"graphs": len(rebuilt), "conventions": CONVS, "orders": "eps^-4..eps^0",
                                          "worst_abs_diff_over_largest_order": fmt(worst, 2), "tolerance": "1e-36",
                                          "rule": "S_n = sum_r sum_o (R_r[o] / m_t) g_r[n-o] in exact rational arithmetic (bank strings read exactly), "
                                                  "value_n = 2 Im S_n / [(16 pi^2)^2 m_t], second component -2 Re S_n / [..], conventions by exp(c eps), "
                                                  "c = 0, 2 gamma_E, L, 2 gamma_E + L with L = 2 ln(1/m_t^2)",
                                          "failures": bad[:10]}}
    return bad


def check_eps_m4(ctx, out, rebuilt=None):
    bad = []
    bank = bank_index(ctx)
    for sid, g in sorted(ctx.graphs().items()):
        S = rebuilt[sid][0] if rebuilt and sid in rebuilt else rebuild_S(ctx, sid, bank)[0]
        if S[-4] != [Fr(0), Fr(0)]:
            bad.append("rebuilt S_-4 nonzero " + sid)
        for c in CONVS:
            x = g["values_GeV-2"][c]["-4"]
            if Dec(x["value"]) != 0 or Dec(x["second_component_minus2ReS"]) != 0:
                bad.append("shipped eps^-4 nonzero %s %s" % (sid, c))
            if Dec(g["primary_bound_GeV-2"][c]["-4"]) != 0:
                bad.append("eps^-4 bound nonzero %s %s" % (sid, c))
    lows = sorted({m["orders"][0][0] for c in CHARTS for m in ctx.json("fixtures/masters-bank.json.gz")["charts"][c]})
    out["eps_m4_exact_zero"] = {"pass": not bad, "compared": 16 * (1 + 4 * 2),
                                "measured": {"rebuilt_S_-4_exactly_zero": 16 - sum("rebuilt" in b for b in bad),
                                             "lowest_master_orders_in_bank": lows,
                                             "reason": "coefficient poles reach eps^-1 at most and masters start at eps^-3 or eps^-2",
                                             "failures": bad}}
    return bad


def check_transport(ctx, out):
    bad, worst, n_cmp = [], Dec(0), 0
    for sid, g in sorted(ctx.graphs().items()):
        v = g["values_GeV-2"]
        for comp in ("value", "second_component_minus2ReS"):
            raw = {n: Dec(v["raw|mu=m_t"][str(n)][comp]) for n in ORDERS}
            scale = max(abs(x) for x in raw.values())
            for c in CONVS[1:]:
                t = transform(raw, CONV_C[c])
                sc = max(scale, max(abs(Dec(v[c][str(n)][comp])) for n in ORDERS))
                for n in ORDERS:
                    n_cmp += 1
                    d = abs(t[n] - Dec(v[c][str(n)][comp])) / sc
                    worst = max(worst, d)
                    if d > Dec("1e-35"):
                        bad.append("%s %s %s eps^%d" % (sid, c, comp, n))
        # mu transport between the exp conventions as well
        e_mt = {n: Dec(v["exp|mu=m_t"][str(n)]["value"]) for n in ORDERS}
        t = transform(e_mt, L_MU)
        sc = max(abs(Dec(v["exp|mu^2=1GeV^2"][str(n)]["value"])) for n in ORDERS)
        for n in ORDERS:
            n_cmp += 1
            if abs(t[n] - Dec(v["exp|mu^2=1GeV^2"][str(n)]["value"])) / sc > Dec("1e-35"):
                bad.append("%s exp mu transport eps^%d" % (sid, n))
    out["raw_exp_mu_relations"] = {"pass": not bad, "compared": n_cmp,
                                   "measured": {"worst_abs_diff_over_largest_order": fmt(worst, 2), "tolerance": "1e-35",
                                                "relations": "exp = raw x exp(2 gamma_E eps); mu^2 = 1 GeV^2 = mu = m_t x exp(L eps); "
                                                             "exp|mu^2 = raw|mu=m_t x exp((2 gamma_E + L) eps) = exp|mu=m_t x exp(L eps); on the shipped values",
                                                "failures": bad[:10]}}
    return bad


def compute_all_bounds(ctx):
    sd = sd_table(ctx)
    res = {}
    for sid in sorted(ctx.graphs()):
        b, by, miss = bounds(ctx, sid, sd)
        res[sid] = {"b": b, "by": by, "missing": miss}
    return res


def check_bounds(ctx, out, keep=None):
    bad, worst, n_cmp = [], Dec(0), 0
    allb = compute_all_bounds(ctx)
    for sid, g in sorted(ctx.graphs().items()):
        if allb[sid]["missing"]:
            bad.append("Jacobian source without SD %s %s" % (sid, allb[sid]["missing"][:3]))
        for c in CONVS:
            for n in ORDERS:
                n_cmp += 1
                shipped = Dec(g["primary_bound_GeV-2"][c][str(n)])
                mine = allb[sid]["b"][c][n]
                d = rel(mine, shipped) if shipped != 0 else (Dec(0) if mine == 0 else Dec(1))
                worst = max(worst, d)
                if d > Dec("1e-12"):
                    bad.append("%s %s eps^%d" % (sid, c, n))
    if keep is not None:
        keep.update(allb)
    out["primary_bound_rebuild"] = {"pass": not bad, "compared": n_cmp,
                                    "measured": {"worst_rel_diff_to_producer": fmt(worst, 2), "tolerance": "1e-12",
                                                 "rule": "bound_n = 2/[(16 pi^2)^2 m_t] x sum_{source, j} |J^c_n(source, j)| SD(source, j); "
                                                         "J^c = exp(c eps) series product of the shipped raw Jacobian, taken before the modulus",
                                                 "failures": bad[:10]}}
    return bad


def review_rows(ctx):
    return {g["stable_id"]: g for g in ctx.json("fixtures/release-table.json")["graphs"]}


def check_headline(ctx, out, allb=None):
    allb = allb or compute_all_bounds(ctx)
    rv = review_rows(ctx)
    names = {g["stable_id"]: g["display_name"] for g in ctx.json("identity.json")["graphs"]}
    bad, table = [], {}
    worst_all = (Dec(0), None)
    for sid in sorted(allb):
        raw_m = max_rel(ctx, sid, allb[sid]["b"], ["raw|mu=m_t"])
        all_m = max_rel(ctx, sid, allb[sid]["b"])
        table[names[sid]] = (raw_m, all_m)
        if all_m > worst_all[0]:
            worst_all = (all_m, names[sid])
        r = rv[sid]["review_columns"]
        if rel(raw_m, r["max_rel_primary_raw_mu_mt"]) > Dec("1e-9") or rel(all_m, r["max_rel_primary_all_variants_eps-3_to_eps0"]) > Dec("1e-9"):
            bad.append("review column " + names[sid])
    claims = [("D1005", "7.569e-06"), ("D1007", "7.569e-06"), ("D1004", "8.321e-06"), ("D1006", "8.321e-06")]
    for n, v in claims:
        if fmt(table[n][0], 3) != v:
            bad.append("claim " + n)
    if fmt(worst_all[0], 3) != "2.205e-05":
        bad.append("max over 16 x 4")
    out["headline_bounds"] = {"pass": not bad, "compared": 2 * 16 + len(claims) + 1,
                              "measured": {"max_rel_primary_raw_mu_mt": {n: fmt(v[0], 4) for n, v in sorted(table.items())},
                                           "max_rel_primary_all_4_conventions": {n: fmt(v[1], 4) for n, v in sorted(table.items())},
                                           "D1005_D1007": fmt(table["D1005"][0], 3), "D1004_D1006": fmt(table["D1004"][0], 3),
                                           "max_over_16x4": fmt(worst_all[0], 3), "max_over_16x4_graph": worst_all[1],
                                           "range": "eps^-3..eps^0 (eps^-4 is exactly 0)", "failures": bad}}
    return bad, table


SENS = [("max_rel_primary_00101101_x2", {SECTOR180: 2}), ("max_rel_primary_00211011_x3", {PARTIAL: 3}),
        ("max_rel_primary_00211011_x10", {PARTIAL: 10}), ("max_rel_primary_all_SD_x3", None)]


def sensitivity_table(ctx):
    sd = sd_table(ctx)
    names = {g["stable_id"]: g["display_name"] for g in ctx.json("identity.json")["graphs"]}
    srcs = sorted({k[0] for k in sd})
    res = {}
    for sid in sorted(ctx.graphs()):
        row = {}
        for col, sc in SENS:
            sc = sc if sc is not None else {s: 3 for s in srcs}
            b, _, _ = bounds(ctx, sid, sd, sc)
            row[col] = max_rel(ctx, sid, b)
        res[sid] = row
    return res, names


def check_sensitivity(ctx, out, sens=None):
    sens, names = sens or sensitivity_table(ctx)
    rv = review_rows(ctx)
    rt = ctx.json("fixtures/release-table.json")
    bad = []
    worst = {col: max(r[col] for r in sens.values()) for col, _ in SENS}
    for sid, row in sens.items():
        for col, _ in SENS:
            if rel(row[col], rv[sid]["review_columns"][col]) > Dec("1e-9"):
                bad.append("%s %s" % (names[sid], col))
    if worst["max_rel_primary_00101101_x2"] > Dec("2.27e-5"):
        bad.append("00101101 x2 column above 2.27e-5")
    summ = rt["sensitivity_worst_over_16_graphs"]
    for col, key in (("max_rel_primary_00101101_x2", "00101101_x2"), ("max_rel_primary_00211011_x3", "00211011_x3"),
                     ("max_rel_primary_00211011_x10", "00211011_x10"), ("max_rel_primary_all_SD_x3", "all_x3")):
        if rel(worst[col], summ[key]) > Dec("1e-9"):
            bad.append("summary " + key)
    out["sensitivity_columns"] = {"pass": not bad, "compared": 16 * len(SENS) + 5,
                                  "measured": {"worst_over_16_graphs_all_4_conventions": {c: fmt(v, 4) for c, v in worst.items()},
                                               "00101101_x2_limit": "<= 2.27e-5",
                                               "rule": "primary bound recomputed with the sector-180 boundary 00101101 SD doubled, the partial-run 00211011 SD x3 / x10, "
                                                       "and every SD x3; max relative over eps^-3..eps^0 and the 4 conventions; equal to the review columns",
                                               "failures": bad}}
    return bad, sens


def check_degraded(ctx, out, allb=None):
    allb = allb or compute_all_bounds(ctx)
    rv = review_rows(ctx)
    names = {g["stable_id"]: (g["display_name"], g["lines"]) for g in ctx.json("identity.json")["graphs"]}
    bad, shares, eps1, dominant = [], {}, {}, {}
    for sid in sorted(allb):
        gf = ctx.graph_fixture(sid)
        js = [(int(n), j) for n, ents in gf["boundary_jacobian"]["orders"].items() for src, j, _, _ in ents if src == DEGRADED]
        if any(j >= 2 for _, j in js):
            bad.append("02011011 eps^2 enters " + names[sid][0])
        if (0, 1) not in js:
            bad.append("02011011 eps^1 missing at eps^0 " + names[sid][0])
        # share of the bound carried by each caveat boundary, max over conventions and orders
        got, where = {}, None
        for c in CONVS:
            for n in ORDERS[1:]:
                tot = allb[sid]["b"][c][n]
                for src, t in allb[sid]["by"][c][n].items():
                    if t / tot > got.get(src, Dec(0)):
                        got[src] = t / tot
                        if src == DEGRADED:
                            where = (c, n)
        for src, want in rv[sid]["share_of_bound_max"].items():
            if abs(got.get(src, Dec(0)) - Dec(str(want))) > Dec("6e-5"):
                bad.append("share %s %s" % (names[sid][0], src))
        shares[names[sid][0]] = float(got.get(DEGRADED, 0))
        # the eps^1 coefficient of 02011011 alone, at eps^0 (raw, mu = m_t)
        sd = sd_table(ctx)
        jall = jac_variants(gf)
        a = jall["raw|mu=m_t"].get(((DEGRADED, 1), 0), Dec(0))
        eps1[names[sid][0]] = float(SCALE * a * sd[(DEGRADED, 1)] / allb[sid]["b"]["raw|mu=m_t"][0])
        if where:
            c, n = where
            per_j = {j: SCALE * jall[c].get(((DEGRADED, j), n), Dec(0)) * sd[(DEGRADED, j)] / allb[sid]["b"][c][n]
                     for j in (-2, -1, 0, 1)}
            jmax = max(per_j, key=lambda j: per_j[j])
            dominant[names[sid][0]] = "eps^%d coefficient, value order eps^%d, %s" % (jmax, n, c)
    seven = [shares[n] for n, l in names.values() if l == 7]
    if not seven or min(seven) < 0.68 or max(seven) > 0.765:
        bad.append("7-line share outside 68-76%")
    out["degraded_02011011"] = {"pass": not bad, "compared": 16 * 3 + 1,
                                "measured": {"eps^2_enters_any_value": any("eps^2" in b for b in bad),
                                             "eps^1_enters_every_eps^0_value": not any("eps^1 missing" in b for b in bad),
                                             "share_of_bound_max_02011011": {n: "%.4f" % v for n, v in sorted(shares.items())},
                                             "7_line_graphs_share_range": "%.2f-%.2f" % (min(seven), max(seven)) if seven else None,
                                             "where_the_02011011_share_peaks": {n: v for n, v in sorted(dominant.items())},
                                             "eps^1_term_share_of_eps^0_bound_raw_mu_mt": {n: "%.4f" % v for n, v in sorted(eps1.items())},
                                             "failures": bad}}
    return bad


def check_inflation(ctx, out, allb=None):
    allb = allb or compute_all_bounds(ctx)
    rv = review_rows(ctx)
    names = {g["stable_id"]: g["display_name"] for g in ctx.json("identity.json")["graphs"]}
    bad, n_cmp = [], 0
    for sid in sorted(allb):
        v = ctx.graphs()[sid]["values_GeV-2"]
        for src, want in rv[sid]["SD_inflation_tolerated_before_rel_1e-4_min"].items():
            best = None
            for c in CONVS:
                for n in ORDERS[1:]:
                    bw = allb[sid]["by"][c][n].get(src, Dec(0))
                    x = abs(Dec(v[c][str(n)]["value"]))
                    if bw == 0 or x == 0:
                        continue
                    f = (Dec("1e-4") * x - allb[sid]["b"][c][n] + bw) / bw
                    best = f if best is None else min(best, f)
            n_cmp += 1
            if best is None or abs(best - Dec(str(want))) > Dec("0.051") + Dec("1e-6") * abs(Dec(str(want))):
                bad.append("%s %s" % (names[sid], src))
    out["sd_inflation_margins"] = {"pass": not bad, "compared": n_cmp,
                                   "measured": {"rule": "smallest factor on one boundary SD that brings any value (eps^-3..eps^0, 4 conventions) to relative bound 1e-4; "
                                                        "equal to the review's figures to their printed 0.1",
                                                "failures": bad}}
    return bad


def check_labels(ctx, out):
    rt = ctx.json("fixtures/release-table.json")
    labs = rt["labels_required"]
    bad = []
    if [sha_s(x) for x in labs] != LABEL_SHA:
        bad.append("release-table labels differ from the review's 9 labels")
    readme = ctx.text("README.md")
    for i, x in enumerate(labs):
        if x not in readme:
            bad.append("README label %d" % (i + 1))
    out["release_labels"] = {"pass": not bad, "compared": 9 * 3,
                             "measured": {"labels": len(labs), "verbatim_in": ["fixtures/release-table.json", "README.md", "results.json"],
                                          "rule": "sha256 of each label equals the review's label, in order", "failures": bad}}
    return bad


def check_release(ctx, out):
    rt = ctx.json("fixtures/release-table.json")
    idn = ctx.json("identity.json")
    bad = []
    dec_ = [g["decision"] for g in rt["graphs"]]
    if dec_.count("release-with-label") != 16 or len(dec_) != 16:
        bad.append("decisions")
    if rt["release_summary"]["release"] != 0 or rt["release_summary"]["release-with-label"] != 16 or rt["release_summary"]["withhold"] != 0:
        bad.append("summary")
    if rt["verdict"] != "PASS-WITH-FINDINGS":
        bad.append("verdict")
    if any(g["dashboard_move"] != "not_started -> complete (release with label)" for g in rt["graphs"]):
        bad.append("moves")
    if any(g["dashboard_status_before"] != "not_started" or g["dashboard_status_after"] != "complete (release with label)" for g in idn["graphs"]):
        bad.append("identity statuses")
    if idn["dashboard_snapshot"]["Mcd5435b3bd_graphs_in_cell"] != 16:
        bad.append("family size in cell")
    out["release_table"] = {"pass": not bad, "compared": 16 * 3 + 4,
                            "measured": {"release": dec_.count("release"), "release-with-label": dec_.count("release-with-label"),
                                         "withhold": dec_.count("withhold"), "verdict": rt["verdict"],
                                         "dashboard_moves": {"cell": CELL, "not_started -> complete (release with label)": 16},
                                         "family_coverage_in_cell_after": "16/16", "failures": bad}}
    return bad


def check_catalogue(ctx, out):
    cat = ctx.json("catalogue_entries.json")
    bad = []
    ids = [s["id"] for s in cat["sources"]]
    if len(ids) != len(set(ids)):
        bad.append("duplicate ids")
    prefix = "benchmarks/mcd5435b3bd-16-gg-nl1/"
    shipped = set(ctx.files) | {"results.json"}        # results.json is regenerated and compared by main()
    for s in cat["sources"]:
        p = s["path"]
        if not p.startswith(prefix) or p[len(prefix):] not in shipped or s.get("revision") is not None:
            bad.append("source " + s["id"])
    mv = cat["dashboard_moves"]
    if mv["cell"] != CELL or len(mv["graphs"]) != 16 or {g["stable_id"] for g in mv["graphs"]} != set(ctx.graphs()) \
            or any(g["from"] != "not_started" or g["to"] != "complete (release with label)" for g in mv["graphs"]):
        bad.append("moves")
    out["catalogue_entries"] = {"pass": not bad, "compared": len(ids) + 16,
                                "measured": {"sources": len(ids), "moves": len(mv["graphs"]),
                                             "rule": "every path is a file of this package, unique ids, revision left to the dashboard steward", "failures": bad}}
    return bad


def private(b):
    t = b.decode("utf-8", "replace")
    low = t.lower()
    toks = set(TOKEN_RE.findall(low)) | set(re.findall(r"[a-z0-9]+", low))
    if any(sha_s(w) in BANNED_TOKEN_SHA for w in toks):
        return "private word"
    if any(sha_s(w.lower()) in BANNED_ROOT_SHA for w in set(ROOT_RE.findall(t))):
        return "private path root"
    chars = set(t)
    if any(sha_s(ch) == BANNED_CHAR_SHA for ch in chars):
        return "at-sign"
    tilde = [ch for ch in chars if sha_s(ch) == TILDE_SHA]
    if tilde and (tilde[0] + "/") in t:
        return "home-relative path"
    if any(m.group(0) != "gg" for m in DOUBLE_RE.finditer(t)):
        return "two-letter label"
    if JOBID_RE.search(t):
        return "job-id-like number"
    return None


def check_hygiene(ctx, out):
    flagged, n = {}, 0
    for rel_ in sorted(ctx.files):
        n += 1
        why = private(ctx.raw(rel_))
        if why:
            flagged[rel_] = why
    out["privacy"] = {"pass": not flagged, "compared": n,
                      "measured": {"files": n, "files_with_private_strings": flagged,
                                   "rule": "results.json: the generated text is scanned by the same rule before it is written or compared; sha256-matched words (user, host, cluster and batch-system words, run labels, job ids), sha256-matched private "
                                           "path roots, the at-sign and home-relative paths (sha256-matched characters), no doubled-letter label other than the "
                                           "physics 'gg', no job-id-like number; every file including results.json and the decompressed .gz files"}}
    return list(flagged)


# ============================================================================================ controls
def controls(ctx):
    res = {}

    def ctl(name, target, change, check, bad, expect=True):
        res[name] = {"target": target, "change": change, "check": check, "detected": bool(bad) == expect,
                     "failures_reported": len(bad) if isinstance(bad, list) else int(bool(bad))}

    ids = sorted(ctx.graphs())
    sid0 = ids[0]
    names = {g["stable_id"]: g["display_name"] for g in ctx.json("identity.json")["graphs"]}
    by_name = {v: k for k, v in names.items()}

    # 1 value digit
    c = fresh(ctx); v = copy.deepcopy(c.json("fixtures/values.json"))
    x = v["graphs"][0]["values_GeV-2"]["raw|mu=m_t"]["0"]
    x["value"] = x["value"][:-8] + ("1" if x["value"][-8] != "1" else "2") + x["value"][-7:]
    c.set_json("fixtures/values.json", v)
    ctl("value_digit_changed", "fixtures/values.json", "one digit (33rd significant) of a raw eps^0 value", "central_values", check_values(c, {}))
    # 2 sign flip of one Laurent coefficient
    c = fresh(ctx); g = copy.deepcopy(c.graph_fixture(sid0)); g["coefficients"]["rows"][0]["laurent"][0][2] = "-" + g["coefficients"]["rows"][0]["laurent"][0][2].lstrip("-")
    if g["coefficients"]["rows"][0]["laurent"][0][2] == ctx.graph_fixture(sid0)["coefficients"]["rows"][0]["laurent"][0][2]:
        g["coefficients"]["rows"][0]["laurent"][0][2] = g["coefficients"]["rows"][0]["laurent"][0][2][1:]
    c.set_json("fixtures/graphs/%s.json.gz" % sid0, g)
    b1, b2 = check_coefficients(c, {}), check_values(c, {})
    ctl("laurent_sign_flip", "fixtures/graphs/<first>.json.gz", "sign of one Laurent coefficient", "exact_coefficients + central_values", b1 and b2)
    # 3 rational-function coefficient changed
    c = fresh(ctx); g = copy.deepcopy(c.graph_fixture(sid0)); num = g["coefficients"]["rows"][1]["R_im"]["numerator"]
    k = next(i for i, x in enumerate(num) if x != "0"); num[k] = str(Fr(num[k]) * 2)
    c.set_json("fixtures/graphs/%s.json.gz" % sid0, g)
    ctl("rational_function_coefficient_doubled", "fixtures/graphs/<first>.json.gz", "one numerator coefficient of R_im doubled", "exact_coefficients", check_coefficients(c, {}))
    # 4 wrong-chart bank
    c = fresh(ctx); mb = copy.deepcopy(c.json("fixtures/masters-bank.json.gz")); mb["charts"]["fam_id"], mb["charts"]["fam_heavy"] = mb["charts"]["fam_heavy"], mb["charts"]["fam_id"]
    c.set_json("fixtures/masters-bank.json.gz", mb)
    ctl("wrong_chart_bank", "fixtures/masters-bank.json.gz", "fam_id and fam_heavy master values swapped", "central_values", check_values(c, {}))
    # 5 shifted master rows
    c = fresh(ctx); mb = copy.deepcopy(c.json("fixtures/masters-bank.json.gz"))
    for ch in CHARTS:
        ords = [m["orders"] for m in mb["charts"][ch]]
        for i, m in enumerate(mb["charts"][ch]):
            m["orders"] = ords[(i + 1) % len(ords)]
    c.set_json("fixtures/masters-bank.json.gz", mb)
    ctl("shifted_master_rows", "fixtures/masters-bank.json.gz", "master values shifted by one row in every chart", "central_values", check_values(c, {}))
    # 6 eps^-4 nonzero
    c = fresh(ctx); v = copy.deepcopy(c.json("fixtures/values.json")); v["graphs"][3]["values_GeV-2"]["exp|mu=m_t"]["-4"]["value"] = "1e-60"
    c.set_json("fixtures/values.json", v)
    ctl("eps_m4_nonzero", "fixtures/values.json", "an eps^-4 value set to 1e-60", "eps_m4_exact_zero", check_eps_m4(c, {}))
    # 7 raw and exp conventions swapped for one graph
    c = fresh(ctx); v = copy.deepcopy(c.json("fixtures/values.json")); gv = v["graphs"][5]["values_GeV-2"]
    gv["raw|mu=m_t"], gv["exp|mu=m_t"] = gv["exp|mu=m_t"], gv["raw|mu=m_t"]
    c.set_json("fixtures/values.json", v)
    ctl("raw_exp_swapped", "fixtures/values.json", "raw and exp blocks (mu = m_t) of one graph swapped", "raw_exp_mu_relations", check_transport(c, {}))
    # 8 mu conventions swapped for one graph
    c = fresh(ctx); v = copy.deepcopy(c.json("fixtures/values.json")); gv = v["graphs"][7]["values_GeV-2"]
    gv["exp|mu=m_t"], gv["exp|mu^2=1GeV^2"] = gv["exp|mu^2=1GeV^2"], gv["exp|mu=m_t"]
    c.set_json("fixtures/values.json", v)
    ctl("mu_blocks_swapped", "fixtures/values.json", "exp mu = m_t and exp mu^2 = 1 GeV^2 blocks of one graph swapped", "raw_exp_mu_relations", check_transport(c, {}))
    # 9 dropped Jacobian source
    sid5 = by_name["D1005"]
    c = fresh(ctx); g = copy.deepcopy(c.graph_fixture(sid5))
    for n_s in g["boundary_jacobian"]["orders"]:
        g["boundary_jacobian"]["orders"][n_s] = [e for e in g["boundary_jacobian"]["orders"][n_s] if e[0] != "10101001"]
    c.set_json("fixtures/graphs/%s.json.gz" % sid5, g)
    ctl("dropped_boundary_source", "fixtures/graphs/<D1005>.json.gz", "every Jacobian entry of boundary 10101001 removed", "primary_bound_rebuild", check_bounds(c, {}))
    # 10 SD halved
    c = fresh(ctx); s = copy.deepcopy(c.json("fixtures/boundary-sd.json"))
    for r in s["sources"]:
        if r["source"] == "20101011":
            r["sd"] = [str(Dec(x) / 2) for x in r["sd"]]
    c.set_json("fixtures/boundary-sd.json", s)
    ctl("sd_halved", "fixtures/boundary-sd.json", "SDs of boundary 20101011 halved", "primary_bound_rebuild", check_bounds(c, {}))
    # 11 Jacobian entries moved to the next boundary order
    c = fresh(ctx); g = copy.deepcopy(c.graph_fixture(sid5))
    for e in g["boundary_jacobian"]["orders"]["0"]:
        if e[0] == "20101011" and e[1] == 0:
            e[1] = -1
    c.set_json("fixtures/graphs/%s.json.gz" % sid5, g)
    ctl("jacobian_wrong_boundary_order", "fixtures/graphs/<D1005>.json.gz", "eps^0 entry of 20101011 at j = 0 relabelled j = -1", "primary_bound_rebuild", check_bounds(c, {}))
    # 12 conjugated Jacobian in one order (changes the convention mixing)
    c = fresh(ctx); g = copy.deepcopy(c.graph_fixture(sid5))
    for e in g["boundary_jacobian"]["orders"]["-1"]:
        e[3] = str(-Dec(e[3]))
    c.set_json("fixtures/graphs/%s.json.gz" % sid5, g)
    ctl("jacobian_conjugated_one_order", "fixtures/graphs/<D1005>.json.gz", "Im J negated for every entry of order eps^-1", "primary_bound_rebuild", check_bounds(c, {}))
    # 13 producer bound halved
    c = fresh(ctx); v = copy.deepcopy(c.json("fixtures/values.json"))
    for gx in v["graphs"]:
        if gx["stable_id"] == sid5:
            gx["primary_bound_GeV-2"]["raw|mu=m_t"]["0"] = repr(float(gx["primary_bound_GeV-2"]["raw|mu=m_t"]["0"]) / 2)
    c.set_json("fixtures/values.json", v)
    ctl("shipped_bound_halved", "fixtures/values.json", "D1005 raw eps^0 bound halved", "primary_bound_rebuild", check_bounds(c, {}))
    # 14 x2 column edited
    c = fresh(ctx); rt = copy.deepcopy(c.json("fixtures/release-table.json"))
    for r in rt["graphs"]:
        if r["display_name"] == "D0977":
            r["review_columns"]["max_rel_primary_00101101_x2"] = r["review_columns"]["max_rel_primary_all_variants_eps-3_to_eps0"]
    c.set_json("fixtures/release-table.json", rt)
    b, _ = check_sensitivity(c, {})
    ctl("x2_column_replaced_by_baseline", "fixtures/release-table.json", "D0977 00101101 x2 column replaced by the unscaled bound", "sensitivity_columns", b)
    # 15 02011011 eps^2 entry injected
    c = fresh(ctx); g = copy.deepcopy(c.graph_fixture(sid0)); g["boundary_jacobian"]["orders"]["0"].append([DEGRADED, 2, "1e-30", "0"])
    c.set_json("fixtures/graphs/%s.json.gz" % sid0, g)
    ctl("degraded_eps2_injected", "fixtures/graphs/<first>.json.gz", "a 1e-30 Jacobian entry for 02011011 at j = 2", "degraded_02011011", check_degraded(c, {}))
    # 16 duplicate key
    c = fresh(ctx); idn = copy.deepcopy(c.json("identity.json")); idn["graphs"][1]["stable_id"] = idn["graphs"][0]["stable_id"]
    c.set_json("identity.json", idn)
    ctl("duplicate_key", "identity.json", "second graph given the first graph's stable_id", "identity", check_identity(c, {}))
    # 17 clash removed
    c = fresh(ctx); idn = copy.deepcopy(c.json("identity.json")); idn["display_name_clashes"].pop(2)
    c.set_json("identity.json", idn)
    ctl("clash_removed", "identity.json", "one display-name clash removed", "identity", check_identity(c, {}))
    # 18 clash pointing at the same cell
    c = fresh(ctx); idn = copy.deepcopy(c.json("identity.json")); idn["display_name_clashes"][0]["other"][0]["cell"] = CELL
    c.set_json("identity.json", idn)
    ctl("clash_wrong_cell", "identity.json", "a clash recorded in the package's own cell", "identity", check_identity(c, {}))
    # 19 label altered in README
    c = fresh(ctx); lab = ctx.json("fixtures/release-table.json")["labels_required"][4]
    c.files["README.md"] = ctx.files["README.md"].replace(lab.encode(), lab.replace("never enters", "rarely enters").encode())
    ctl("readme_label_altered", "README.md", "label 5 reworded", "release_labels", check_labels(c, {}))
    # 20 label dropped from the release table
    c = fresh(ctx); rt = copy.deepcopy(c.json("fixtures/release-table.json")); rt["labels_required"].pop(6)
    c.set_json("fixtures/release-table.json", rt)
    ctl("label_dropped", "fixtures/release-table.json", "label 7 removed", "release_labels", check_labels(c, {}))
    # 21 one graph withheld
    c = fresh(ctx); rt = copy.deepcopy(c.json("fixtures/release-table.json")); rt["graphs"][2]["decision"] = "withhold"
    c.set_json("fixtures/release-table.json", rt)
    ctl("decision_withhold", "fixtures/release-table.json", "one decision set to withhold", "release_table", check_release(c, {}))
    # 22 catalogue path to a missing file
    c = fresh(ctx); cat = copy.deepcopy(c.json("catalogue_entries.json")); cat["sources"][0]["path"] += ".missing"
    c.set_json("catalogue_entries.json", cat)
    ctl("catalogue_missing_file", "catalogue_entries.json", "a source path to a missing file", "catalogue_entries", check_catalogue(c, {}))
    # 23 manifest
    c = fresh(ctx); c.files["identity.json"] = ctx.files["identity.json"] + b" "
    ctl("manifest_byte_appended", "identity.json", "one space appended", "manifest", check_manifest(c, {}))
    # 24-27 privacy (forbidden characters found by digest, the word control uses the canary)
    at = next(chr(i) for i in range(32, 127) if sha_s(chr(i)) == BANNED_CHAR_SHA)
    tl = next(chr(i) for i in range(32, 127) if sha_s(chr(i)) == TILDE_SHA)
    c = fresh(ctx); c.files["fixtures/boundary-sd.json"] = ctx.files["fixtures/boundary-sd.json"] + ("x" + at + "y").encode()
    ctl("privacy_at_sign", "fixtures/boundary-sd.json", "an at-sign appended", "privacy", check_hygiene(c, {}))
    c = fresh(ctx); c.files["README.md"] = ctx.files["README.md"] + (" " + tl + "/x\n").encode()
    ctl("privacy_home_relative_path", "README.md", "a home-relative path appended", "privacy", check_hygiene(c, {}))
    c = fresh(ctx); lbl = next(chr(i) * 2 for i in range(65, 91))
    c.files["identity.json"] = ctx.files["identity.json"].replace(b'"key"', ('"key ' + lbl + '"').encode(), 1)
    ctl("privacy_two_letter_label", "identity.json", "a doubled capital-letter label added to a key", "privacy", check_hygiene(c, {}))
    c = fresh(ctx); g = copy.deepcopy(c.graph_fixture(sid0)); g["note"] = "run by " + CANARY
    c.set_json("fixtures/graphs/%s.json.gz" % sid0, g)
    ctl("privacy_word_inside_gzip", "fixtures/graphs/<first>.json.gz", "a digest-matched word inside a compressed fixture", "privacy", check_hygiene(c, {}))
    c = fresh(ctx); c.files["fixtures/provenance.json"] = ctx.files["fixtures/provenance.json"].replace(b'"rule"', b'"rule /' + CANARY.encode() + b'/x"', 1)
    ctl("privacy_job_and_root", "fixtures/provenance.json", "a digest-matched word written as a path root", "privacy", check_hygiene(c, {}))
    c = fresh(ctx); c.files["README.md"] = ctx.files["README.md"] + ("\njob %d finished\n" % 2 ** 25).encode()
    ctl("privacy_job_number_shape", "README.md", "a job-id-like 8-digit number appended", "privacy", check_hygiene(c, {}))
    return res


# ============================================================================================ main
def run():
    ctx = Ctx()
    checks = {}
    check_manifest(ctx, checks)
    check_provenance(ctx, checks)
    check_identity(ctx, checks)
    check_coefficients(ctx, checks)
    rebuilt = {}
    check_values(ctx, checks, keep=rebuilt)
    check_eps_m4(ctx, checks, rebuilt)
    check_transport(ctx, checks)
    allb = {}
    check_bounds(ctx, checks, keep=allb)
    _, table = check_headline(ctx, checks, allb)
    _, sens = check_sensitivity(ctx, checks)
    check_degraded(ctx, checks, allb)
    check_inflation(ctx, checks, allb)
    check_labels(ctx, checks)
    check_release(ctx, checks)
    check_catalogue(ctx, checks)
    check_hygiene(ctx, checks)
    ctl = controls(ctx)

    rt = ctx.json("fixtures/release-table.json")
    idn = ctx.json("identity.json")
    rvr = review_rows(ctx)
    graphs = []
    for g in idn["graphs"]:
        sid = g["stable_id"]
        vg = ctx.graphs()[sid]
        b = allb[sid]["b"]
        graphs.append({
            "stable_id": sid, "cell": CELL, "display_name": g["display_name"], "chart": g["chart"], "lines": g["lines"],
            "decision": "release-with-label", "labels": "all 9 labels_required",
            "values_GeV-2": {c: {str(n): vg["values_GeV-2"][c][str(n)]["value"] for n in ORDERS} for c in CONVS},
            "primary_bound_GeV-2": {c: {str(n): (fmt(b[c][n], 6) if b[c][n] != 0 else "0") for n in ORDERS} for c in CONVS},
            "max_rel_primary_by_convention": {c: fmt(max_rel(ctx, sid, b, [c]), 4) for c in CONVS},
            "max_rel_primary_all_4_conventions": fmt(table[g["display_name"]][1], 4),
            "max_rel_primary_00101101_x2": fmt(sens[sid]["max_rel_primary_00101101_x2"], 4),
            "max_rel_primary_00211011_x10": fmt(sens[sid]["max_rel_primary_00211011_x10"], 4),
            "max_rel_primary_all_SD_x3": fmt(sens[sid]["max_rel_primary_all_SD_x3"], 4),
            "graph_specific_note": rvr[sid]["graph_specific_note"],
            "dashboard_move": "not_started -> complete (release with label)"})
    n_pass = sum(1 for v in checks.values() if v["pass"])
    n_det = sum(1 for v in ctl.values() if v["detected"])
    return {
        "schema": "mcd5435b3bd-16-gg-nl1/results/v1",
        "package": "benchmarks/mcd5435b3bd-16-gg-nl1",
        "scope": "16 gg n_l^1 single-graph Born interferences of the two-loop family Mcd5435b3bd, cell " + CELL +
                 ", archived 500 GeV event, eps^-4..eps^0, 4 conventions; every graph released with label",
        "key": "(stable_id, cell)",
        "labels_required": rt["labels_required"],
        "release_summary": {"release": 0, "release-with-label": 16, "withhold": 0, "verdict_of_the_independent_review": rt["verdict"]},
        "display_name_clashes": [{"display_name": x["display_name"], "this_package": x["this_package"], "other": x["other"]} for x in idn["display_name_clashes"]],
        "headline": {"max_rel_primary_raw_mu_mt_D1005_D1007": checks["headline_bounds"]["measured"]["D1005_D1007"],
                     "max_rel_primary_raw_mu_mt_D1004_D1006": checks["headline_bounds"]["measured"]["D1004_D1006"],
                     "max_rel_primary_over_16_graphs_x_4_conventions": checks["headline_bounds"]["measured"]["max_over_16x4"],
                     "sensitivity_worst_over_16_graphs": checks["sensitivity_columns"]["measured"]["worst_over_16_graphs_all_4_conventions"],
                     "eps_m4": "exactly 0 for all 16 graphs"},
        "dashboard_moves": {"cell": CELL, "count": 16, "move": "not_started -> complete (release with label)",
                            "integral_family_coverage_in_cell": "16/16"},
        "graphs": graphs,
        "checks": checks,
        "negative_controls": ctl,
        "summary": {"checks": len(checks), "checks_passed": n_pass, "controls": len(ctl), "controls_detected": n_det,
                    "all_pass": n_pass == len(checks) and n_det == len(ctl)},
    }


def main():
    res = run()
    text = json.dumps(res, indent=1) + "\n"
    path = os.path.join(HERE, "results.json")
    ok = res["summary"]["all_pass"]
    if private(text.encode()) or [sha_s(x) for x in res["labels_required"]] != LABEL_SHA:
        print("results text fails the privacy or label rule")
        ok = False
    for k, v in res["checks"].items():
        print("check   %-28s %s  (%s compared)" % (k, "PASS" if v["pass"] else "FAIL", v["compared"]))
    for k, v in res["negative_controls"].items():
        print("control %-40s %s" % (k, "detected" if v["detected"] else "NOT DETECTED"))
    print("checks %d/%d, negative controls %d/%d" % (res["summary"]["checks_passed"], res["summary"]["checks"],
                                                   res["summary"]["controls_detected"], res["summary"]["controls"]))
    if "--write" in sys.argv:
        with open(path, "w") as f:
            f.write(text)
        print("wrote results.json sha256 %s" % sha_s(text))
    else:
        same = os.path.exists(path) and open(path).read() == text
        print("results.json regenerated identically (sha256 %s)" % sha_s(text) if same else "results.json DIFFERS from this run")
        ok = ok and same
    print("VERIFY: %s" % ("PASS" if ok else "FAIL"))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
