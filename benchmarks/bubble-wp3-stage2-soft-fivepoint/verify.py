#!/usr/bin/env python3
"""Offline verifier for benchmarks/bubble-wp3-stage2-soft-fivepoint (Python standard library only).

WP3 stage 2, soft five-point bubbles: 18 graphs, all released with label after an independent two-route review:
6 gg n_l^1 hosts D1032-D1037 [gg-two_loop_born-1] and their 12 gg n_l^0 partners [gg-two_loop_born-0]
(ghost loops D0431-D0436, gluon loops D1577-D1582). Archived 500 GeV and authors 1 TeV events, 4 charts,
metric + longitudinal = total, supported orders eps^-3..eps^0. Keyed strictly by (stable_id, cell).

    python3 -B verify.py            run every check and negative control, compare with results.json (byte-identical)
    python3 -B verify.py --write    (re)write results.json

Exit status 0 only if every check passes, every negative control is detected and results.json regenerates identically.
Privacy checks compare sha256 digests only: this file holds no private word, path or label in plain text.
"""
import copy
import gzip
import hashlib
import json
import math
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
PACKAGE = "benchmarks/bubble-wp3-stage2-soft-fivepoint"
C1, C0 = "gg-two_loop_born-1", "gg-two_loop_born-0"
EVENTS = ["archived500", "authors1tev"]
EVENT_FILE = {"archived500": "fixtures/events/archived-point.json", "authors1tev": "fixtures/events/authors1tev-point.json"}
BASE = "raw|mu^2=1GeV^2"
CHARTS = ["raw|mu=m_t", "exp|mu=m_t", "raw|mu^2=1GeV^2", "exp|mu^2=1GeV^2"]
COMPS = ["c_AB", "c_BA", "c_d"]
PARTS = ["metric", "long", "total"]
ORDERS = [-3, -2, -1, 0, 1]
SUPPORTED = [-3, -2, -1, 0]
EULER_GAMMA = 0.5772156649015329
FLOOR = 1e-14          # floating-point floor of the agreement test, in units of S
GATE = 1e-4            # release gate on allowance / S at eps^-3..eps^0
HEADLINE = 7.7e-5      # published bound on the worst allowance / S at eps^-3..eps^0
TOL_EXACT = 1e-12      # identities that hold up to rounding (in units of S)
HOSTS = ["D1032", "D1033", "D1034", "D1035", "D1036", "D1037"]
GHOSTS = ["D0431", "D0432", "D0433", "D0434", "D0435", "D0436"]
GLUONS = ["D1577", "D1578", "D1579", "D1580", "D1581", "D1582"]
N_CELLS = 18 * 2 * 4 * 3 * 3

# ---------------------------------------------------------------- pinned inputs (sha256 only)
PIN_INPUTS = {
    "independent two-route analytic-eps review (PASS-WITH-FINDINGS, 18/18 release with label, 0 withheld)": "1f4a437037715e508caa36680045f97144b7b95a21f182523bed7998d135b37b",
    "independent review, canonical content sha256": "e2e676c5b3032860d46483e457a7d9b2bf3b115930725e5ae7f4b89bd8c52a05",
    "producer record: one-loop (1+eps)-IBP reduction and pySecDec Route 2": "3169fdc403401f7da71f126460bd56478db93079afaaf9757e3f83095a753979",
    "soft five-point record (longitudinal reference, anchors)": "aa344e46f754dddfc698486e0beffb27ca68d9f40a55c51c5965590a92ddfde1",
    "longitudinal values file pinned by the soft five-point record": "e14f92c3cc9d555979ccf5e5e550c1a6cf703874c7c0ac516bb61631da7446bf",
    "review two-route table": "8a7ac810d7573ac119b3fa2765e1606c38d991fcac9f6c11953ba961afb26be5",
    "review values table": "2ac58a7dda65c14d309dd90fecb4682aa464d53de6bff3f6fbc71fdd92166f81",
    "review identity table": "f915fe2cb1ca7358480e37e2a69f417e104ecf52192b4b883f65bf4a05810a98",
}
EVENT_SHA = {"archived500": "f249cecbe396fc8ea5c21a370212d905454248e3c20ebdad923048280001ff1b",
             "authors1tev": "12dc7cab48c4503f71704a456d2b8dc247d90baf7f985b815b3c431f66e0ffa7"}
# the five required public release labels, verbatim (sha256 of the UTF-8 text, in order)
LABEL_SHA = [
    "d28232fb55bd9b61085529af6cabf9b44069c809f4a9b7a3f8af2f760ea1617a",
    "677bdc7c063012cbd4d727733e315dae6ba75fefec9fa30cf8fd38c6fc870bc0",
    "dc9a9dc094bbfad542921114367a9920ab7158b86299f9cfd1d2080d47678011",
    "8c36588fe147eaf23826411b2f33be9586c428a7899b7acc3345b6a3c139521e",
    "65e98e6810e9db6a265e474bafd67ed290e508bd1a16c69f3c3a9f250f54e2c2",
]
# ---------------------------------------------------------------- hygiene digests
BANNED_TOKEN_SHA = set([
    "00640895490c231d9d848f6fde7e8ce7a87c60472cf08f04fea0dc88c124c0e1",
    "054cb3e0cbb8a8f40cb895f050b3e6cf135bc2db0475e146f23242bd7daeb946",
    "06d503a2c267cbbaed8c69e6024d41f596aa6488c70e654c6ae19bf1e3f1c274",
    "07c76ed560bedbfa7f9942e1c55a61adeb5793492f31e0c4a520c113add75a5b",
    "10c7fb858a3a81d43f693c56fa640df1b1796d3fdc308bd5e9d2e3abb905cb94",
    "16fd5462d7a90a57aa9644ddaddc458d67b23e3e08001c7a0df33dc4120aec6d",
    "1c13014e76da39bcfe59fdd27555720625591a4acbd0bcb85b9156b6e1f6a917",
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
    "576ba7c2e4abb7184ca409154dbbbd5306c1a80747fbce4148ea6271fd21e776",
    "57a4674dc1e772291c45d703d128ad13011e4dd769b1a756fea107431072de8a",
    "57de4cf40144bdf7d00010f2f5557a7d642c2b9705309bfade167dd313e2ca93",
    "5cae769aa4ea01b6cab047a77f708020b4aa68536114491329dd1f3ceb403669",
    "5e7d6d6870a1281316eaf0e9694a9fc811747c992b923ba36de7c47a45bb9c59",
    "6081c4b328d136629bde46182536c0ea49534168b149e40fabd62c1cb113589b",
    "62a19ed7c96c4a0d65434458c900a87fe9994b629166235007a1bd5af63ae850",
    "666a44f0580788557379b5f8ff05bc006a3ecc4b4bd35f0dd08fa27338c2edea",
    "6bbacce6d386bcfc93dd0722620891762f107b46147892cc5be08c953131c0d7",
    "6bd9bc0ccb08cdedb54cc3a4caf6404297aec10d7bd312cc980c78077a87bf5e",
    "7063dece7cccf374d9fa1ee30ff23300fa42477e064e69be7bb6d01c0cfff682",
    "717ddc2fd68c151949e471cf8d9c5040fbaa01c266b904fc8272585c036951f6",
    "74fd3f1c70b533c9dfd57d7d85243c2da09f29df18e9b6f68b9d8dee36a277ef",
    "7d8f4efd71c08133a8c332b4dd3c9bbe0dc7cf9ec55351eb2cd9536ffb7dee8f",
    "7ec5503b4872b25b129726ea0bf10296891e06f16a02475edfa5a443bec5b0f9",
    "80332007feae7b78d14cb58d15fe5c1c7adaa1103a2fdda012e54bc8526c0da8",
    "82a6efe2a510cb14424949f646aae7944385b00654496d02acc5405b73316788",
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
    "c379aa8c5346bc68ad2efa78810782d6c52a2bacc5f47668be8b4d8e664b324e",
    "c52ea77018bc3c2802595c69bdc4f9dd3465fc0802662fbc2e25c92d57c9522f",
    "c70eca6b0f88f44d81a41311647e50fda1ac454ec04ffd442b0eb4743a993131",
    "c857d09db23e6822e3600bc06ad8d58f92ed62bc8efd81c753f77048662cb97d",
    "caea77cb1b0ed766ad1bd9c2fea6e7474c41fadd16e4cc3d27599a043e2f7139",
    "cece8a9cecfb6c7e7ee4f3346d5e2544138bfb6e33bec6042a17333a4d3180b0",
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
    "f5a1971c2ef02a5ab2263f20895b14e7ac1607d21d28805ca8a7ed31ef802364",
    "f72ae0c9ef66c9b28790fadd7e6725ab38a5c5d59470f286ff0720eecf36ae00",
    "f9ec3d440f2ad29fabb699ed1e6ac9310bf9ba943abb541035ca32baa97f651e",
    "fe50a84ef6d931ba4d3b5a036db15cb480a63ced840f5678218863302827e178",
    "fe57791e8c548a58daefe5bf00867fbe53c09ea650379458378fd56de2ca1122",
])       # user, machine and scheduler words, run labels, batch identifiers, a control canary
BANNED_ROOT_SHA = set([
    "00640895490c231d9d848f6fde7e8ce7a87c60472cf08f04fea0dc88c124c0e1",
    "49a25f9feefaffecad0fcd30c50dc9331cff8b55ece53def6285c09e17e6f5d7",
    "4ea140588150773ce3aace786aeef7f4049ce100fa649c94fbbddb960f1da942",
    "5a9cb6b54ea56d52a69891af8c21afb73d3841611bbabb5d7c61312d81e6e041",
    "92a5dc04bd6f9fb8f29f8066fed8a5c1e81bc59ad48a11283b63736867e4f2a8",
    "a4d26868017c0ccffe2efe50944ef4211834660cca834c6e9f86dec6a88246fa",
    "cf10d3eb4b80f1fdd74306ab6e6152f1822b19451b959eba448ba2d0b2beb22b",
])         # private file-system roots, matched as /<word>/
BANNED_CHAR_SHA = "c3641f8544d7c02f3580b07c0f9887f0c6a27ff5ab1d4a3e29caf197cfc299ae"              # the at-sign
TILDE_SHA = "7ace431cb61584cb9b8dc7ec08cf38ac0a2d649660be86d349fb43108b542fa4"                 # home-relative paths: this character followed by a slash
TOKEN_RE = re.compile(r"[a-z0-9_]+")
ROOT_RE = re.compile(r"/([A-Za-z_]+)/")
DOUBLE_RE = re.compile(r"(?<![A-Za-z0-9])([A-Za-z])\1(?![A-Za-z0-9])")
BATCHNUM_RE = re.compile(r"(?<![\w./+-])(?![012]{8}(?![\w/]))[0-9]{7,9}(?![\w/.])")


def sha(b):
    return hashlib.sha256(b).hexdigest()


def sha_s(s):
    return sha(s.encode())


CANARY = sha_s("stage2-soft-fivepoint-canary")[:12]   # not private; its digest is in BANNED_TOKEN_SHA and BANNED_ROOT_SHA so the controls run without a private word


def e6(x):
    return "%.6e" % x


# ============================================================================================ context
def load_ctx():
    out = {}
    for root, dirs, files in os.walk(HERE):
        dirs[:] = sorted(d for d in dirs if d != "__pycache__" and not d.startswith("."))
        for f in sorted(files):
            if f.endswith(".pyc") or (root == HERE and f == "results.json"):
                continue
            p = os.path.join(root, f)
            out[os.path.relpath(p, HERE).replace(os.sep, "/")] = open(p, "rb").read()
    return Ctx(out)


class Ctx(object):
    def __init__(self, files):
        self.files = files            # rel path -> bytes (results.json excluded)
        self._j = {}

    def raw(self, rel):
        b = self.files[rel]
        return gzip.decompress(b) if rel.endswith(".gz") else b

    def json(self, rel):
        if rel not in self._j:
            self._j[rel] = json.loads(self.raw(rel).decode("utf-8"))
        return self._j[rel]

    def copy(self):
        c = Ctx(dict(self.files))
        c._j = copy.deepcopy(self._j)
        return c

    def set_bytes(self, rel, b):
        self.files[rel] = b
        self._j.pop(rel, None)

    def two(self):
        return {(g["stable_id"], g["cell"]): g for g in self.json("fixtures/two-route.json.gz")["graphs"]}

    def lref(self):
        return {(g["stable_id"], g["cell"]): g for g in self.json("fixtures/longitudinal-reference.json.gz")["graphs"]}

    def keys(self):
        return [(g["stable_id"], g["cell"]) for g in self.json("identity.json")["graphs"]]

    def lc(self):
        out = {}
        for ev in EVENTS:
            mt = self.json(EVENT_FILE[ev])["mt_GeV"]
            L = math.log(mt * mt)
            out[ev] = {"raw|mu^2=1GeV^2": 0.0, "raw|mu=m_t": 2 * L, "exp|mu^2=1GeV^2": 2 * EULER_GAMMA, "exp|mu=m_t": 2 * L + 2 * EULER_GAMMA}
        return out


def ent(e, n):
    x = e[str(n)]
    return complex(x[0], x[1]), x[2], complex(x[3], x[4]), x[5], x[6]


def scale(e):
    return max(abs(complex(e[str(n)][0], e[str(n)][1])) for n in (-2, -1, 0, 1))


def iter_cells(ctx):
    for key, g in sorted(ctx.two().items(), key=lambda kv: (kv[1]["cell"] != C1, kv[1]["display_name"])):
        for ev in EVENTS:
            for ch in CHARTS:
                for co in COMPS:
                    for pa in PARTS:
                        yield key, g, ev, ch, co, pa, g["entries"][ev][ch][co][pa]


def allowances(ctx):
    """allowance per (key, ev, ch, co, pa, n): max(delta1, delta2, |R1 - R2|) in the base chart, transported with |l|^k/k!,
    never below the chart's direct value; also returns the worst direct/transported ratio (consistency)"""
    lc = ctx.lc()
    A, cons = {}, 0.0
    two = ctx.two()
    for key, g, ev, ch, co, pa, e in iter_cells(ctx):
        base = two[key]["entries"][ev][BASE][co][pa]
        araw = {-4: 0.0}
        for n in ORDERS:
            v1, d1, v2, d2, _ = ent(base, n)
            araw[n] = max(d1, d2, abs(v1 - v2))
        for n in ORDERS:
            v1, d1, v2, d2, _ = ent(e, n)
            At = sum(abs(lc[ev][ch]) ** k / math.factorial(k) * araw.get(n - k, 0.0) for k in range(0, n + 5))
            Ad = max(d1, d2, abs(v1 - v2))
            cons = max(cons, Ad / At if At else (0.0 if Ad == 0 else float("inf")))
            A[(key, ev, ch, co, pa, n)] = max(At, Ad)
    return A, cons


def res(out, name, bad, compared, measured):
    out[name] = {"pass": not bad, "compared": compared, "measured": measured}
    if bad:
        out[name]["measured"]["failures"] = bad[:20]
        out[name]["measured"]["n_failures"] = len(bad)
    return bad


# ============================================================================================ checks
def check_manifest(ctx, out):
    bad = []
    lines = ctx.files["MANIFEST.sha256"].decode().splitlines()
    listed = {}
    for l in lines:
        h, p = l.split("  ", 1)
        listed[p] = h
    files = set(ctx.files) - {"MANIFEST.sha256"}
    if set(listed) != files:
        bad.append("file set differs from MANIFEST: %s" % sorted(set(listed) ^ files))
    for p, h in sorted(listed.items()):
        if p in ctx.files and sha(ctx.files[p]) != h:
            bad.append("sha256 mismatch: " + p)
    return res(out, "manifest", bad, len(listed), {"files": len(listed), "rule": "every shipped file except MANIFEST.sha256 and results.json is listed with its sha256"})


def check_provenance(ctx, out):
    bad = []
    p = ctx.json("fixtures/provenance.json")
    if p["inputs_sha256"] != PIN_INPUTS:
        bad.append("pinned inputs differ")
    for rel in ("fixtures/two-route.json.gz", "fixtures/longitudinal-reference.json.gz"):
        if sha(ctx.raw(rel)) != p["derived_fixtures"][rel]["decompressed_sha256"]:
            bad.append("decompressed sha256 of " + rel)
    for ev, rel in EVENT_FILE.items():
        if sha(ctx.files[rel]) != EVENT_SHA[ev] or p["derived_fixtures"][rel]["sha256"] != EVENT_SHA[ev]:
            bad.append("event fixture " + rel)
    if [sha_s(x) for x in p["labels_required"]] != LABEL_SHA:
        bad.append("labels_required differ from the pinned label digests")
    return res(out, "provenance", bad, len(PIN_INPUTS) + 5, {"pinned_inputs": len(PIN_INPUTS), "rule": "inputs by sha256 only; derived fixtures and the 5 labels match their digests"})


def check_identity(ctx, out):
    bad = []
    idn = ctx.json("identity.json")
    gs = idn["graphs"]
    keys = [(g["stable_id"], g["cell"]) for g in gs]
    if len(keys) != 18 or len(set(keys)) != 18:
        bad.append("not 18 unique (stable_id, cell) keys")
    if any(not re.fullmatch(r"[0-9a-f]{32}", s) for s, _ in keys):
        bad.append("stable_id format")
    if len(set(s for s, _ in keys)) != len(keys):
        bad.append("a stable_id occurs twice")
    by = {}
    for g in gs:
        by.setdefault(g["cell"], []).append(g)
    if sorted(by) != [C0, C1] or len(by.get(C1, [])) != 6 or len(by.get(C0, [])) != 12:
        bad.append("cell counts (6 + 12)")
    if sorted(g["display_name"] for g in by.get(C1, [])) != HOSTS:
        bad.append("hosts")
    if sorted(g["display_name"] for g in by.get(C0, [])) != sorted(GHOSTS + GLUONS):
        bad.append("partners")
    k2 = {(g["stable_id"], g["cell"]): g for g in gs}
    for g in gs:
        hk = (g["host"]["stable_id"], g["host"]["cell"])
        if hk not in k2 or k2[hk]["cell"] != C1 or k2[hk]["display_name"] != g["host"]["display_name"]:
            bad.append("host of %s" % g["display_name"])
        want = "light-quark loop" if g["display_name"] in HOSTS else ("ghost loop" if g["display_name"] in GHOSTS else "gluon loop")
        if g["bubble"] != want:
            bad.append("bubble of %s" % g["display_name"])
        if g["cell"] == C1 and hk != (g["stable_id"], g["cell"]):
            bad.append("a host must be its own host")
    for h in by.get(C1, []):
        part = [g for g in gs if g["cell"] == C0 and (g["host"]["stable_id"], g["host"]["cell"]) == (h["stable_id"], C1)]
        if sorted(g["bubble"] for g in part) != ["ghost loop", "gluon loop"]:
            bad.append("partners of host %s" % h["display_name"])
    cl = idn["display_name_clash"]["clashes"]
    if [c["display_name"] for c in cl] != GHOSTS:
        bad.append("clash list is not D0431-D0436")
    for c in cl:
        mine = [g for g in gs if g["display_name"] == c["display_name"]]
        if len(mine) != 1 or (mine[0]["stable_id"], mine[0]["cell"]) != (c["this_package"]["stable_id"], c["this_package"]["cell"]) or mine[0]["cell"] != C0:
            bad.append("clash %s: this_package" % c["display_name"])
        o = c["other"]
        if o["cell"] != C1 or o["stable_id"] in set(s for s, _ in keys) or not re.fullmatch(r"[0-9a-f]{32}", o["stable_id"]):
            bad.append("clash %s: other" % c["display_name"])
    if not all(x in idn["display_name_clash"]["summary"] for x in ("D0431-D0436", C0, C1, "NOT")):
        bad.append("clash summary")
    # every other file is keyed by exactly the same (stable_id, cell) set, with the same display names
    names = {k: k2[k]["display_name"] for k in k2}
    for what, rows in (("two-route", ctx.json("fixtures/two-route.json.gz")["graphs"]),
                       ("longitudinal reference", ctx.json("fixtures/longitudinal-reference.json.gz")["graphs"]),
                       ("release table", ctx.json("fixtures/release-table.json")["rows"]),
                       ("catalogue moves", ctx.json("catalogue_entries.json")["dashboard_moves"]["graphs"])):
        rk = [(r["stable_id"], r["cell"]) for r in rows]
        if len(rk) != len(set(rk)) or set(rk) != set(k2) or any(names.get((r["stable_id"], r["cell"])) != r["display_name"] for r in rows):
            bad.append("keys of the %s differ from identity.json" % what)
    return res(out, "identity", bad, 18 + 6, {"graphs": len(gs), "gg-two_loop_born-1": len(by.get(C1, [])), "gg-two_loop_born-0": len(by.get(C0, [])),
                                              "display_name_clashes": len(cl),
                                              "rule": "(stable_id, cell) unique; 6 hosts + 6 ghost + 6 gluon partners; D0431-D0436 clash recorded with distinct gg-two_loop_born-1 stable ids; "
                                                      "two-route, reference, release table and catalogue keyed by the same pairs"})


def check_cells(ctx, out):
    bad = []
    n = 0
    for g in ctx.json("fixtures/two-route.json.gz")["graphs"]:
        try:
            for ev in EVENTS:
                if sorted(g["entries"][ev]) != sorted(CHARTS):
                    bad.append("charts of %s %s" % (g["display_name"], ev))
                for ch in CHARTS:
                    for co in COMPS:
                        if sorted(g["entries"][ev][ch][co]) != sorted(PARTS):
                            bad.append("parts of %s %s %s %s" % (g["display_name"], ev, ch, co))
                            continue
                        for pa in PARTS:
                            e = g["entries"][ev][ch][co][pa]
                            if sorted(e) != sorted(str(x) for x in ORDERS) or any(len(e[str(x)]) != 7 or not all(math.isfinite(v) for v in e[str(x)]) for x in ORDERS):
                                bad.append("orders of %s %s %s %s %s" % (g["display_name"], ev, ch, co, pa))
                            n += 1
        except KeyError as k:
            bad.append("missing %s in %s" % (k, g["display_name"]))
    if n != N_CELLS:
        bad.append("%d cells, expected %d" % (n, N_CELLS))
    return res(out, "cells", bad, n, {"cells": n, "rule": "18 graphs x 2 events x 4 charts x 3 colour components x 3 parts = 1296 cells, orders eps^-3..eps^1, finite numbers"})


def check_agreement(ctx, out):
    bad, per = [], {str(n): 0 for n in ORDERS}
    worst = 0.0
    for key, g, ev, ch, co, pa, e in iter_cells(ctx):
        S = scale(e)
        for n in ORDERS:
            v1, d1, v2, d2, _ = ent(e, n)
            if d1 < 0 or d2 < 0:
                bad.append("negative delta")
            ok = abs(v1 - v2) <= d1 + d2 + FLOOR * S
            if ok:
                per[str(n)] += 1
            elif n in SUPPORTED:
                bad.append("%s %s %s %s %s eps^%d" % (g["display_name"], ev, ch, co, pa, n))
            if d1 + d2 > 0 and n in SUPPORTED:
                worst = max(worst, abs(v1 - v2) / (d1 + d2))
    if any(per[str(n)] != N_CELLS for n in SUPPORTED):
        bad.append("agreement counts %s" % per)
    return res(out, "two_route_agreement", bad, N_CELLS * len(SUPPORTED),
               {"agree_per_order": per, "worst_diff_over_delta1_plus_delta2_eps-3..eps0": e6(worst),
                "rule": "|R1 - R2| <= delta1 + delta2 + 1e-14 S (delta = 3 sigma), S = max_{n=-2..1} |R1(n)| per cell; all 1296 cells at each of eps^-3..eps^0 (eps^1 counted, informational)"})


def check_allowance(ctx, out, keep=None):
    bad = []
    A, cons = allowances(ctx)
    worst_rel = 0.0
    for key, g, ev, ch, co, pa, e in iter_cells(ctx):
        for n in ORDERS:
            a, r = A[(key, ev, ch, co, pa, n)], e[str(n)][6]
            d = abs(a - r) / a if a else abs(r)
            worst_rel = max(worst_rel, d)
            if d > TOL_EXACT:
                bad.append("%s %s %s %s %s eps^%d: %r vs review %r" % (g["display_name"], ev, ch, co, pa, n, a, r))
    if cons > 1 + TOL_EXACT:
        bad.append("direct allowance exceeds the transported one (%r)" % cons)
    if keep is not None:
        keep.update(A)
    return res(out, "allowance_and_chart_transport", bad, N_CELLS * len(ORDERS),
               {"worst_relative_difference_to_review": e6(worst_rel), "worst_direct_over_transported": e6(cons),
                "rule": "allowance = max(delta1, delta2, |R1 - R2|) in raw|mu^2=1GeV^2, transported to chart c as sum_k |l_c|^k/k! A(n-k), never below the chart's direct value; "
                        "recomputed for every entry and equal to the review's allowance; the direct value never exceeds the transported one"})


def check_release_gate(ctx, out, A):
    bad = []
    worst, worst_cell, per_order = 0.0, None, {str(n): 0.0 for n in ORDERS}
    pergraph = {}
    for key, g, ev, ch, co, pa, e in iter_cells(ctx):
        S = scale(e)
        pg = pergraph.setdefault(key, {"cells": 0, "worst": 0.0})
        pg["cells"] += 1
        if S == 0:
            continue
        m = max(A[(key, ev, ch, co, pa, n)] / S for n in SUPPORTED)
        for n in ORDERS:
            per_order[str(n)] = max(per_order[str(n)], A[(key, ev, ch, co, pa, n)] / S)
        pg["worst"] = max(pg["worst"], m)
        if m > GATE:
            bad.append("%s %s %s %s %s: %.3e" % (g["display_name"], ev, ch, co, pa, m))
        if m > worst:
            worst, worst_cell = m, "%s [%s] %s %s %s %s" % (g["display_name"], g["cell"], ev, ch, co, pa)
    if worst > HEADLINE:
        bad.append("worst allowance/S %.4e above the published 7.7e-5" % worst)
    rv = ctx.json("fixtures/release-table.json")["review"]["gate2_summary"]
    for n in ORDERS:
        r = rv["per_order"][str(n)]["worst_allowance_over_S"]
        if abs(per_order[str(n)] - r) > 1e-9 * r:
            bad.append("worst allowance/S at eps^%d %.6e differs from the review %.6e" % (n, per_order[str(n)], r))
    if any(v["cells"] != 72 for v in pergraph.values()):
        bad.append("cells per graph")
    if keep_gate is not None:
        keep_gate.clear()
        keep_gate.update({k: v["worst"] for k, v in pergraph.items()})
    return res(out, "release_gate", bad, N_CELLS,
               {"worst_allowance_over_S_eps-3..eps0": e6(worst), "worst_cell": worst_cell,
                "worst_allowance_over_S_per_order": {k: e6(v) for k, v in per_order.items()},
                "rule": "max over eps^-3..eps^0 of allowance/S <= 1e-4 in every non-zero cell (gate) and <= 7.7e-5 (published); per-order worst equals the review's"})


keep_gate = {}


def check_metric_long_total(ctx, out):
    bad, worst = [], 0.0
    two = ctx.two()
    for key, g, ev, ch, co, pa, e in iter_cells(ctx):
        if pa != "total":
            continue
        m, l = two[key]["entries"][ev][ch][co]["metric"], two[key]["entries"][ev][ch][co]["long"]
        S = scale(e)
        for n in ORDERS:
            for i in (0, 3):
                d = abs(complex(m[str(n)][i], m[str(n)][i + 1]) + complex(l[str(n)][i], l[str(n)][i + 1]) - complex(e[str(n)][i], e[str(n)][i + 1]))
                r = d / S if S else d
                worst = max(worst, r)
                if (S and r > TOL_EXACT) or (not S and d != 0):
                    bad.append("%s %s %s %s eps^%d route %d" % (g["display_name"], ev, ch, co, n, 1 if i == 0 else 2))
    return res(out, "metric_plus_long_equals_total", bad, N_CELLS // 3 * len(ORDERS) * 2,
               {"worst_over_S": e6(worst), "rule": "metric + long = total for both routes at every order, to 1e-12 S"})


def check_value_transport(ctx, out):
    bad, worst = [], 0.0
    lc = ctx.lc()
    two = ctx.two()
    for key, g, ev, ch, co, pa, e in iter_cells(ctx):
        if ch == BASE:
            continue
        b = two[key]["entries"][ev][BASE][co][pa]
        S = scale(e)
        l = lc[ev][ch]
        for n in ORDERS:
            for i in (0, 3):
                pred = sum(l ** k / math.factorial(k) * complex(b[str(n - k)][i], b[str(n - k)][i + 1]) for k in range(0, n + 4))
                d = abs(pred - complex(e[str(n)][i], e[str(n)][i + 1]))
                r = d / S if S else d
                worst = max(worst, r)
                if (S and r > TOL_EXACT) or (not S and d != 0):
                    bad.append("%s %s %s %s %s eps^%d route %d" % (g["display_name"], ev, ch, co, pa, n, 1 if i == 0 else 2))
    return res(out, "chart_transport_values", bad, N_CELLS * 3 // 4 * len(ORDERS) * 2,
               {"worst_over_S": e6(worst), "m_t_GeV": {ev: ctx.json(EVENT_FILE[ev])["mt_GeV"] for ev in EVENTS},
                "rule": "chart c = exp(l_c eps) x raw|mu^2=1GeV^2 for both routes, l = 2 ln(m_t^2/GeV^2), 2 gamma_E, 2 ln(m_t^2/GeV^2) + 2 gamma_E; m_t from the shipped event fixtures; to 1e-12 S"})


def check_colour_zeros(ctx, out):
    bad = []
    zero = {}
    nz = 0
    for key, g, ev, ch, co, pa, e in iter_cells(ctx):
        allz = all(v == 0 for n in ORDERS for v in e[str(n)])
        anyz = scale(e) == 0
        if anyz and not allz:
            bad.append("%s %s %s %s %s: S = 0 but not an exact zero" % (g["display_name"], ev, ch, co, pa))
        if allz:
            nz += 1
            zero.setdefault((key, ev, ch), set()).add((co, pa))
    comp_of = {}
    for (key, ev, ch), s in zero.items():
        cos = set(c for c, _ in s)
        if len(cos) != 1 or len(s) != 3:
            bad.append("zero pattern of %s %s %s" % (key[0], ev, ch))
        comp_of.setdefault(key, set()).update(cos)
    for key in ctx.two():
        if len(comp_of.get(key, ())) != 1:
            bad.append("graph %s: one exactly-zero colour component expected in every event and chart" % key[0])
    n_triples = sum(1 for _ in zero)
    # the reduction-free longitudinal reference has its exact colour zeros at the same places
    lz = 0
    for key, g in ctx.lref().items():
        for ev in EVENTS:
            for ch in CHARTS:
                for co in COMPS:
                    empty = g["long"][ev][ch][co] == {}
                    lz += len(ORDERS) if empty else 0
                    if empty != ((co, "long") in zero.get((key, ev, ch), set())):
                        bad.append("reference colour zero differs: %s %s %s %s" % (g["display_name"], ev, ch, co))
    if nz != 432 or n_triples != 144 or lz != 720:
        bad.append("counts: %d zero cells, %d (graph, event, chart), %d reference long entries" % (nz, n_triples, lz))
    return res(out, "exact_colour_zeros", bad, nz + lz,
               {"exact_zero_cells": nz, "graph_event_chart_with_one_zero_component": n_triples,
                "longitudinal_reference_exact_zero_entries": lz,
                "zero_component_per_graph": {k[0] + " [" + k[1] + "]": sorted(v)[0] for k, v in sorted(comp_of.items()) if len(v) == 1},
                "rule": "432 cells vanish exactly in both routes at every order (one colour component per graph, event and chart, in metric, long and total); "
                        "the reduction-free longitudinal reference vanishes at exactly the same places: 144 long cells x 5 orders = 720 exact colour zeros"})


def check_longitudinal(ctx, out):
    bad, n_ok, n_all, worst, worst_d = [], 0, 0, 0.0, 0.0
    two = ctx.two()
    for key, g in ctx.lref().items():
        for ev in EVENTS:
            for ch in CHARTS:
                for co in COMPS:
                    e = two[key]["entries"][ev][ch][co]["long"]
                    S = scale(e)
                    ref = g["long"][ev][ch][co]
                    for n in ORDERS:
                        v1, d1, _, _, _ = ent(e, n)
                        n_all += 1
                        if ref == {}:
                            ok, diff, dr = abs(v1) <= d1 + FLOOR * S, abs(v1), 0.0
                        else:
                            r = ref[str(n)]
                            diff, dr = abs(v1 - complex(r[0], r[1])), r[2]
                            ok = diff <= d1 + dr + FLOOR * S
                        n_ok += ok
                        if S:
                            worst = max(worst, diff / S)
                        if d1 + dr > 0:
                            worst_d = max(worst_d, diff / (d1 + dr))
                        if not ok:
                            bad.append("%s %s %s %s eps^%d" % (g["display_name"], ev, ch, co, n))
    rv = ctx.json("fixtures/release-table.json")["review"]["gate2_summary"]["longitudinal_vs_reference"]
    if n_all != 2160 or n_ok != 2160:
        bad.append("%d/%d entries agree" % (n_ok, n_all))
    if abs(worst - rv["worst_diff_over_S"]) > 1e-9 * rv["worst_diff_over_S"]:
        bad.append("worst diff/S %.6e differs from the review %.6e" % (worst, rv["worst_diff_over_S"]))
    return res(out, "longitudinal_vs_reduction_free_reference", bad, n_all,
               {"entries": n_all, "agree": n_ok, "worst_diff_over_S": e6(worst), "worst_diff_over_combined_delta": e6(worst_d),
                "rule": "R1 long part vs the direct, unreduced pySecDec long part: |R1 - ref| <= delta1 + delta_ref + 1e-14 S at eps^-3..eps^1 (checks the shared reduction on the long part)"})


def check_eps1(ctx, out, A):
    bad = []
    agree, over, worst, charts = 0, 0, 0.0, {}
    for key, g, ev, ch, co, pa, e in iter_cells(ctx):
        v1, d1, v2, d2, _ = ent(e, 1)
        S = scale(e)
        agree += abs(v1 - v2) <= d1 + d2 + FLOOR * S
        if S:
            r = A[(key, ev, ch, co, pa, 1)] / S
            worst = max(worst, r)
            if r > GATE:
                over += 1
                charts[ch] = charts.get(ch, 0) + 1
    rv = ctx.json("fixtures/release-table.json")["review"]["gate2_summary"]["eps1_informational"]
    if over != 132 or over != rv["cells_over_1e-4"] or sorted(charts) != ["exp|mu=m_t", "raw|mu=m_t"]:
        bad.append("eps^1 cells over 1e-4: %d %s" % (over, charts))
    if abs(worst - rv["worst_allowance_over_S"]) > 1e-9 * rv["worst_allowance_over_S"] or worst > 2.9e-3:
        bad.append("eps^1 worst %.6e" % worst)
    if agree != N_CELLS:
        bad.append("eps^1 agreement %d" % agree)
    return res(out, "eps1_informational_unsupported", bad, N_CELLS,
               {"agree": agree, "cells_over_1e-4": over, "by_chart": charts, "worst_allowance_over_S": e6(worst),
                "rule": "eps^1 is not a supported order: 132/1296 cells (all mu = m_t charts) exceed 1e-4 S, worst <= 2.9e-3 S; the routes still agree in all cells"})


def sig3(x):
    return float("%.2e" % x)


def check_release_table(ctx, out, worst_by_key):
    bad = []
    rt = ctx.json("fixtures/release-table.json")
    rows = rt["rows"]
    if rt["counts"] != {"release": 0, "release-with-label": 18, "withhold": 0} or rt["review"]["verdict"] != "PASS-WITH-FINDINGS":
        bad.append("counts or verdict")
    if any(r["decision"] != "release-with-label" for r in rows) or len(rows) != 18:
        bad.append("decisions")
    # per-graph columns recomputed (3 significant digits, as published)
    cols = {}
    A, _ = allowances(ctx)
    for key, g, ev, ch, co, pa, e in iter_cells(ctx):
        S = scale(e)
        c = cols.setdefault(key, {"d1": 0.0, "d2": 0.0, "df": 0.0, "e1": 0.0})
        if not S:
            continue
        for n in SUPPORTED:
            v1, d1, v2, d2, _ = ent(e, n)
            c["d1"], c["d2"], c["df"] = max(c["d1"], d1 / S), max(c["d2"], d2 / S), max(c["df"], abs(v1 - v2) / S)
        c["e1"] = max(c["e1"], A[(key, ev, ch, co, pa, 1)] / S)
    for r in rows:
        k = (r["stable_id"], r["cell"])
        c = cols.get(k)
        if c is None:
            bad.append("row %s" % r["display_name"])
            continue
        pairs = [("worst_allowance_over_S_eps-3..eps0", worst_by_key.get(k, -1.0)), ("worst_delta_route1_over_S", c["d1"]),
                 ("worst_delta_route2_over_S", c["d2"]), ("worst_route_difference_over_S", c["df"])]
        for name, v in pairs:
            if sig3(v) != r[name]:
                bad.append("%s %s: %.3e vs %r" % (r["display_name"], name, v, r[name]))
        if float("%.3g" % c["e1"]) != r["eps1_informational_worst_allowance_over_S"] and sig3(c["e1"]) != r["eps1_informational_worst_allowance_over_S"]:
            bad.append("%s eps1 column" % r["display_name"])
    rv = rt["review"]
    if not (rv["anchors_max_diff_over_S"] <= 8.3e-11 and rv["ibp_identity_numeric_max_rel"] <= 4.4e-13 and rv["ibp_identities_exact"] == 48
            and round(rv["contour_points"] / 1e8) == 63 and rv["contour_im_f_violations"] == 0
            and rv["gate2_summary"]["longitudinal_vs_reference"]["entries"] == 2160 and rv["gate2_summary"]["longitudinal_vs_reference"]["agree"] == 2160):
        bad.append("review numbers quoted in the labels")
    return res(out, "release_table", bad, 18 * 5 + 6,
               {"rows": len(rows), "rule": "18 rows release-with-label (0 release, 0 withheld, verdict PASS-WITH-FINDINGS); per-graph worst allowance/S, delta1/S, delta2/S, |R1 - R2|/S and "
                                           "eps^1 allowance/S recomputed and equal to the published 3-digit columns; the review numbers quoted in the labels hold"})


def check_labels(ctx, out):
    bad = []
    labels = ctx.json("fixtures/provenance.json")["labels_required"]
    readme = ctx.files["README.md"].decode("utf-8")
    for i, l in enumerate(labels):
        if l not in readme:
            bad.append("label %d missing from README.md" % (i + 1))
    if [sha_s(x) for x in labels] != LABEL_SHA:
        bad.append("labels differ")
    for w in ("D0431-D0436", C0, C1, "(stable_id, cell)", "informational_unsupported_eps1", "release-with-label"):
        if w not in readme:
            bad.append("README.md lacks %r" % w)
    return res(out, "labels", bad, len(labels) + 6, {"labels": len(labels), "rule": "the 5 required labels verbatim in README.md (and results.json), digests pinned; README names the D0431-D0436 clash"})


def check_catalogue(ctx, out):
    bad = []
    c = ctx.json("catalogue_entries.json")
    ids = [s["id"] for s in c["sources"]]
    if len(ids) != len(set(ids)):
        bad.append("duplicate source ids")
    for s in c["sources"]:
        if not s["path"].startswith(PACKAGE + "/") or (s["path"][len(PACKAGE) + 1:] not in ctx.files and s["path"][len(PACKAGE) + 1:] != "results.json") or s["revision"] is not None:
            bad.append("source " + s["id"])
    mv = c["dashboard_moves"]
    cells = {}
    for g in mv["graphs"]:
        cells[g["cell"]] = cells.get(g["cell"], 0) + 1
        if g["from"] != "not_started" or g["to"] != "complete (release with label)":
            bad.append("move %s" % g["display_name"])
    if mv["count"] != 18 or len(mv["graphs"]) != 18 or cells != {C1: 6, C0: 12} or mv["by_cell"] != {C1: 6, C0: 12}:
        bad.append("move counts %s" % cells)
    ex = mv["expected_counts_after_applying"]
    a, f = ex["complete_graphs_all_cells"], ex["family_light-dressed-gluon-on-top-line"]
    if a["after"] != a["before"] + 18 or (a["after"], a["of"]) != (2028, 4482) or (f["after"], f["of"]) != (48, 48) or f["after"] != f["before"] + 6:
        bad.append("expected counts")
    return res(out, "catalogue_entries", bad, len(ids) + 18, {"sources": len(ids), "moves": len(mv["graphs"]), "by_cell": cells,
                                                              "complete_after": "%d/%d" % (a["after"], a["of"]),
                                                              "light-dressed-gluon-on-top-line_after": "%d/%d" % (f["after"], f["of"]),
                                                              "rule": "every path is a file of this package, unique ids, 18 moves (6 + 12) not_started -> complete (release with label)"})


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
    if BATCHNUM_RE.search(t):
        return "batch-identifier-like number"
    return None


def check_privacy(ctx, out):
    flagged = {}
    for rel in sorted(ctx.files):
        why = private(ctx.raw(rel))
        if why:
            flagged[rel] = why
    return res(out, "privacy", sorted(flagged), len(ctx.files),
               {"files": len(ctx.files), "files_with_private_strings": flagged,
                "rule": "every file (decompressed .gz included) and the generated results.json: sha256-matched words (user, machine and scheduler words, run "
                        "labels, batch identifiers), sha256-matched private path roots, the at-sign and home-relative paths (sha256-matched characters), no doubled-letter "
                        "label other than the physics 'gg', no batch-identifier-like number"})


def check_results_structure(res_obj, out):
    bad = []
    for g in res_obj["graphs"]:
        for ev, d in g["values_supported"].items():
            for ch, dc in d.items():
                for co, dp in dc.items():
                    for pa, dn in dp.items():
                        if sorted(dn, key=int) != [str(n) for n in SUPPORTED]:
                            bad.append("%s %s %s %s %s: orders %s" % (g["display_name"], ev, ch, co, pa, sorted(dn)))
        if g["decision"] != "release-with-label":
            bad.append("decision " + g["display_name"])
    if res_obj["supported_orders"] != ["eps^-3", "eps^-2", "eps^-1", "eps^0"] or private(json.dumps(res_obj).encode()):
        bad.append("supported orders or private text")
    return res(out, "results_supported_orders_only", bad, len(res_obj["graphs"]),
               {"rule": "results.json lists exactly eps^-3..eps^0 under values_supported; eps^1 only under informational_unsupported_eps1; the generated text passes the privacy rule"})


# ============================================================================================ build
def build_graphs(ctx, A):
    idn = {(g["stable_id"], g["cell"]): g for g in ctx.json("identity.json")["graphs"]}
    rt = {(r["stable_id"], r["cell"]): r for r in ctx.json("fixtures/release-table.json")["rows"]}
    out = []
    for key, g in sorted(ctx.two().items(), key=lambda kv: (kv[1]["cell"] != C1, kv[1]["display_name"])):
        sup, inf, zeros = {}, {}, set()
        for ev in EVENTS:
            for ch in CHARTS:
                for co in COMPS:
                    for pa in PARTS:
                        e = g["entries"][ev][ch][co][pa]
                        if scale(e) == 0:
                            zeros.add(co)
                            continue
                        sup.setdefault(ev, {}).setdefault(ch, {}).setdefault(co, {})[pa] = {
                            str(n): [e[str(n)][0], e[str(n)][1], A[(key, ev, ch, co, pa, n)]] for n in SUPPORTED}
                        inf.setdefault(ev, {}).setdefault(ch, {}).setdefault(co, {})[pa] = [e["1"][0], e["1"][1], A[(key, ev, ch, co, pa, 1)]]
        i, r = idn[key], rt[key]
        out.append({"stable_id": key[0], "cell": key[1], "display_name": g["display_name"], "bubble": i["bubble"], "role": i["role"], "host": i["host"],
                    "decision": "release-with-label", "labels": "all 5 labels_required",
                    "display_name_clash": ("this D%s is the %s ghost-loop partner, NOT the %s graph of the same name" % (g["display_name"][1:], C0, C1)) if g["display_name"] in GHOSTS else None,
                    "exact_colour_zero_components": sorted(zeros),
                    "worst_allowance_over_S_eps-3..eps0": r["worst_allowance_over_S_eps-3..eps0"],
                    "values_supported": sup,
                    "informational_unsupported_eps1": inf,
                    "dashboard_move": "not_started -> complete (release with label)"})
    return out


def controls(ctx):
    out = {}

    def ctl(name, target, change, check, fn):
        c = ctx.copy()
        try:
            bad = fn(c)
        except Exception as ex:          # a control that crashes a check is detected loudly as well
            bad = ["exception: %s" % type(ex).__name__]
        out[name] = {"target": target, "change": change, "check": check, "detected": bool(bad), "failures_reported": len(bad)}

    def first(c, name, cell=None):
        for g in c.json("fixtures/two-route.json.gz")["graphs"]:
            if g["display_name"] == name and (cell is None or g["cell"] == cell):
                return g
        raise KeyError(name)

    def zero_comp(g):
        for co in COMPS:
            if scale(g["entries"]["archived500"][BASE][co]["total"]) == 0:
                return co

    def nonzero_comp(g):
        for co in COMPS:
            if scale(g["entries"]["archived500"][BASE][co]["total"]) != 0:
                return co

    def m_sign(c):
        g = first(c, "D1035")
        e = g["entries"]["authors1tev"]["raw|mu=m_t"][nonzero_comp(g)]["metric"]["0"]
        e[0], e[1] = -e[0], -e[1]
        return check_agreement(c, {})
    ctl("sign_flip_R1", "fixtures/two-route.json.gz", "R1 of one eps^0 entry negated", "two_route_agreement", m_sign)

    def m_r2(c):
        g = first(c, "D0432")
        e = g["entries"]["archived500"]["exp|mu=m_t"][nonzero_comp(g)]["long"]["-1"]
        e[3] += 10 * (e[2] + e[5]) + 1e-6 * scale(g["entries"]["archived500"]["exp|mu=m_t"][nonzero_comp(g)]["long"])
        return check_agreement(c, {})
    ctl("route2_shifted", "fixtures/two-route.json.gz", "R2 of one eps^-1 entry moved by 10 (delta1 + delta2)", "two_route_agreement", m_r2)

    def m_delta(c):
        g = first(c, "D1580")
        e = g["entries"]["authors1tev"]["raw|mu=m_t"]["c_BA"]["total"]["0"]
        e[2], e[5] = 0.0, 0.0
        return check_agreement(c, {})
    ctl("deltas_zeroed", "fixtures/two-route.json.gz", "delta1 and delta2 of the worst eps^0 entry set to 0", "two_route_agreement", m_delta)

    def m_allow(c):
        g = first(c, "D1033")
        g["entries"]["archived500"]["exp|mu^2=1GeV^2"][nonzero_comp(g)]["metric"]["0"][6] *= 0.5
        return check_allowance(c, {})
    ctl("review_allowance_halved", "fixtures/two-route.json.gz", "the review allowance of one entry halved", "allowance_and_chart_transport", m_allow)

    def m_gate(c):
        g = first(c, "D1034")
        co = nonzero_comp(g)
        for ch in CHARTS:
            e = g["entries"]["archived500"][ch][co]["metric"]
            S = scale(e)
            e["0"][2] = e["0"][5] = 2e-4 * S * 3
        out_ = {}
        A, _ = allowances(c)
        return check_release_gate(c, out_, A)
    ctl("allowance_above_gate", "fixtures/two-route.json.gz", "delta1 = delta2 = 6e-4 S at eps^0 in one cell (all charts)", "release_gate", m_gate)

    def m_total(c):
        g = first(c, "D1036")
        co = nonzero_comp(g)
        e = g["entries"]["archived500"][BASE][co]["total"]
        e["-1"][0] += 1e-9 * scale(e)
        return check_metric_long_total(c, {})
    ctl("total_perturbed", "fixtures/two-route.json.gz", "Re R1 total at eps^-1 moved by 1e-9 S", "metric_plus_long_equals_total", m_total)

    def m_chart(c):
        g = first(c, "D1582")
        co = nonzero_comp(g)
        for pa in PARTS:
            e = g["entries"]["authors1tev"]["exp|mu=m_t"][co][pa]
            e["0"][4] += 1e-9 * scale(e)
        return check_value_transport(c, {})
    ctl("chart_value_perturbed", "fixtures/two-route.json.gz", "Im R2 at eps^0 in exp|mu=m_t moved by 1e-9 S (metric, long and total)", "chart_transport_values", m_chart)

    def m_mt(c):
        d = c.json(EVENT_FILE["archived500"])
        d["mt_GeV"] = 172.5
        return check_value_transport(c, {})
    ctl("wrong_top_mass", EVENT_FILE["archived500"], "m_t = 172.5 GeV instead of 173.3 GeV", "chart_transport_values", m_mt)

    def m_zero(c):
        g = first(c, "D0431", C0)
        g["entries"]["authors1tev"]["raw|mu=m_t"][zero_comp(g)]["long"]["-1"][0] = 1e-30
        return check_colour_zeros(c, {})
    ctl("colour_zero_broken", "fixtures/two-route.json.gz", "an exact colour zero given a 1e-30 entry", "exact_colour_zeros", m_zero)

    def m_cell(c):
        g = first(c, "D1037")
        del g["entries"]["authors1tev"]["exp|mu^2=1GeV^2"]["c_d"]["metric"]
        return check_cells(c, {})
    ctl("cell_missing", "fixtures/two-route.json.gz", "one (event, chart, component, part) removed", "cells", m_cell)

    def m_anchor(c):
        anchor = c.json("identity.json")["display_name_clash"]["clashes"][0]["other"]["stable_id"]
        first(c, "D0431", C0)["stable_id"] = anchor
        return check_identity(c, {})
    ctl("stable_id_of_released_anchor", "fixtures/two-route.json.gz", "the D0431 ghost partner keyed with the stable id of the released D0431 [gg-two_loop_born-1]", "identity", m_anchor)

    def m_cellname(c):
        for g in c.json("identity.json")["graphs"]:
            if g["display_name"] == "D0432":
                g["cell"] = C1
        return check_identity(c, {})
    ctl("cell_relabelled", "identity.json", "D0432 ghost partner relabelled gg-two_loop_born-1", "identity", m_cellname)

    def m_dup(c):
        gs = c.json("identity.json")["graphs"]
        gs.append(copy.deepcopy(gs[3]))
        return check_identity(c, {})
    ctl("duplicate_key", "identity.json", "one (stable_id, cell) row duplicated", "identity", m_dup)

    def m_clash(c):
        cl = c.json("identity.json")["display_name_clash"]["clashes"]
        del cl[1]
        return check_identity(c, {})
    ctl("clash_entry_dropped", "identity.json", "the D0432 clash entry removed", "identity", m_clash)

    def m_eps1(c):
        A, _ = allowances(c)
        r = {"graphs": build_graphs(c, A), "supported_orders": ["eps^-3", "eps^-2", "eps^-1", "eps^0"]}
        g = r["graphs"][4]
        ev = g["values_supported"]["archived500"]["raw|mu=m_t"]
        co = sorted(ev)[0]
        ev[co]["total"]["1"] = g["informational_unsupported_eps1"]["archived500"]["raw|mu=m_t"][co]["total"]
        return check_results_structure(r, {})
    ctl("eps1_shipped_as_supported", "results.json (generated)", "the eps^1 value of one cell moved into values_supported", "results_supported_orders_only", m_eps1)

    def m_lref(c):
        for g in c.json("fixtures/longitudinal-reference.json.gz")["graphs"]:
            if g["display_name"] == "D1577":
                for co in COMPS:
                    d = g["long"]["archived500"]["raw|mu^2=1GeV^2"][co]
                    if d:
                        d["0"][0] *= 1.001
                        break
        return check_longitudinal(c, {})
    ctl("longitudinal_reference_perturbed", "fixtures/longitudinal-reference.json.gz", "Re of one eps^0 reference entry scaled by 1.001", "longitudinal_vs_reduction_free_reference", m_lref)

    def m_pin(c):
        p = c.json("fixtures/provenance.json")
        k = sorted(p["inputs_sha256"])[0]
        p["inputs_sha256"][k] = "0" * 64
        return check_provenance(c, {})
    ctl("pinned_input_changed", "fixtures/provenance.json", "one pinned input digest replaced", "provenance", m_pin)

    def m_manifest(c):
        c.set_bytes("README.md", c.files["README.md"] + b"\n")
        return check_manifest(c, {})
    ctl("manifest_tamper", "README.md", "one byte appended", "manifest", m_manifest)

    def m_label(c):
        t = c.files["README.md"].decode("utf-8").replace("allowances are estimates, not bounds", "allowances are bounds", 1)
        c.set_bytes("README.md", t.encode("utf-8"))
        return check_labels(c, {})
    ctl("label_weakened", "README.md", "label 3 edited ('allowances are estimates, not bounds' -> 'allowances are bounds')", "labels", m_label)

    def m_cat(c):
        del c.json("catalogue_entries.json")["dashboard_moves"]["graphs"][7]
        return check_catalogue(c, {})
    ctl("catalogue_move_missing", "catalogue_entries.json", "one dashboard move removed", "catalogue_entries", m_cat)

    def m_rt(c):
        c.json("fixtures/release-table.json")["rows"][3]["worst_allowance_over_S_eps-3..eps0"] = 1.0e-6
        A, _ = allowances(c)
        check_release_gate(c, {}, A)
        return check_release_table(c, {}, keep_gate)
    ctl("release_table_column_changed", "fixtures/release-table.json", "one published worst allowance/S replaced", "release_table", m_rt)

    def m_eps1count(c):
        c.json("fixtures/release-table.json")["review"]["gate2_summary"]["eps1_informational"]["cells_over_1e-4"] = 131
        A, _ = allowances(c)
        return check_eps1(c, {}, A)
    ctl("eps1_count_changed", "fixtures/release-table.json", "the review's eps^1 count 132 -> 131", "eps1_informational_unsupported", m_eps1count)

    at = next(chr(i) for i in range(32, 127) if sha_s(chr(i)) == BANNED_CHAR_SHA)
    tilde = next(chr(i) for i in range(32, 127) if sha_s(chr(i)) == TILDE_SHA)

    def priv(rel, add):
        def f(c):
            b = c.raw(rel) + add.encode()
            c.set_bytes(rel, gzip.compress(b, mtime=0) if rel.endswith(".gz") else b)
            return check_privacy(c, {})
        return f
    ctl("privacy_at_sign", "fixtures/release-table.json", "an at-sign appended", "privacy", priv("fixtures/release-table.json", " x" + at + "y"))
    ctl("privacy_two_letter_label", "identity.json", "a doubled capital-letter label appended", "privacy", priv("identity.json", " " + "Q" * 2 + " "))
    ctl("privacy_word_inside_gzip", "fixtures/two-route.json.gz", "a digest-matched word inside the compressed fixture", "privacy", priv("fixtures/two-route.json.gz", " " + CANARY + " "))
    ctl("privacy_home_relative_path", "README.md", "a home-relative path appended", "privacy", priv("README.md", " " + tilde + "/x "))
    ctl("privacy_path_root", "catalogue_entries.json", "a digest-matched word written as a path root", "privacy", priv("catalogue_entries.json", " /" + CANARY + "/x "))
    ctl("privacy_batch_number_shape", "README.md", "a batch-identifier-like 8-digit number appended", "privacy", priv("README.md", " " + "".join(str(d) for d in (4, 8, 2, 1, 3, 3, 7, 7)) + " "))
    return out


def run():
    ctx = load_ctx()
    checks = {}
    check_manifest(ctx, checks)
    check_provenance(ctx, checks)
    check_identity(ctx, checks)
    check_cells(ctx, checks)
    check_agreement(ctx, checks)
    A = {}
    check_allowance(ctx, checks, keep=A)
    check_release_gate(ctx, checks, A)
    check_metric_long_total(ctx, checks)
    check_value_transport(ctx, checks)
    check_colour_zeros(ctx, checks)
    check_longitudinal(ctx, checks)
    check_eps1(ctx, checks, A)
    check_release_table(ctx, checks, dict(keep_gate))
    check_labels(ctx, checks)
    check_catalogue(ctx, checks)
    check_privacy(ctx, checks)
    prov = ctx.json("fixtures/provenance.json")
    idn = ctx.json("identity.json")
    cat = ctx.json("catalogue_entries.json")
    graphs = build_graphs(ctx, A)
    res_obj = {
        "schema": "bubble-wp3-stage2-soft-fivepoint/results/v1",
        "package": PACKAGE,
        "scope": "WP3 stage 2 soft five-point bubbles: 18 bare Feynman-gauge single-graph Born interferences (6 gg n_l^1 hosts D1032-D1037 [" + C1 + "], "
                 "12 gg n_l^0 ghost/gluon partners [" + C0 + "]), archived 500 GeV and authors 1 TeV events, 4 charts, metric + long = total; "
                 "supported orders eps^-3..eps^0; every graph released with label",
        "key": "(stable_id, cell)",
        "labels_required": prov["labels_required"],
        "release_summary": {"release": 0, "release-with-label": 18, "withhold": 0, "verdict_of_the_independent_review": "PASS-WITH-FINDINGS"},
        "display_name_clash": idn["display_name_clash"],
        "quantity": ctx.json("fixtures/two-route.json.gz")["quantity"],
        "format": "graphs[i].values_supported[event][chart][component][part][n] = [Re, Im, allowance] (GeV^-2), n = -3..0; central value = Route 1 "
                  "(pure-Rust analytic-eps one-loop masters); cross-check = Route 2 (pySecDec masters), shipped in fixtures/two-route.json.gz; "
                  "allowance = max(delta1, delta2, |R1 - R2|) transported across charts (an estimate, not a bound); "
                  "graphs[i].informational_unsupported_eps1[event][chart][component][part] = [Re, Im, allowance] at eps^1, NOT a supported release value; "
                  "a component listed in exact_colour_zero_components is exactly 0 in every order, part, chart and event",
        "events": {"archived500": "archived 500 GeV event, m_t = 173.3 GeV (fixtures/events/archived-point.json)",
                   "authors1tev": "authors 1 TeV event, m_t = 175 GeV (fixtures/events/authors1tev-point.json)"},
        "charts": CHARTS,
        "supported_orders": ["eps^-3", "eps^-2", "eps^-1", "eps^0"],
        "headline": {"cells": N_CELLS, "two_route_agreement_eps-3..eps0": "%d/%d at every order" % (N_CELLS, N_CELLS),
                     "worst_allowance_over_S_eps-3..eps0": checks["release_gate"]["measured"]["worst_allowance_over_S_eps-3..eps0"],
                     "worst_cell": checks["release_gate"]["measured"]["worst_cell"],
                     "exact_colour_zero_cells": checks["exact_colour_zeros"]["measured"]["exact_zero_cells"],
                     "longitudinal_reference_exact_colour_zeros": checks["exact_colour_zeros"]["measured"]["longitudinal_reference_exact_zero_entries"],
                     "longitudinal_vs_reduction_free_reference": "%d/%d" % (checks["longitudinal_vs_reduction_free_reference"]["measured"]["agree"],
                                                                         checks["longitudinal_vs_reduction_free_reference"]["measured"]["entries"]),
                     "eps1_informational": "%d/%d cells above 1e-4 S (mu = m_t charts), worst %s S" % (checks["eps1_informational_unsupported"]["measured"]["cells_over_1e-4"], N_CELLS,
                                                                                                         checks["eps1_informational_unsupported"]["measured"]["worst_allowance_over_S"])},
        "dashboard_moves": {"count": 18, "by_cell": cat["dashboard_moves"]["by_cell"], "move": "not_started -> complete (release with label)",
                            "expected_counts_after_applying": cat["dashboard_moves"]["expected_counts_after_applying"]},
        "graphs": graphs,
    }
    check_results_structure(res_obj, checks)
    ctl = controls(ctx)
    n_pass = sum(1 for v in checks.values() if v["pass"])
    n_det = sum(1 for v in ctl.values() if v["detected"])
    res_obj["checks"] = checks
    res_obj["negative_controls"] = ctl
    res_obj["summary"] = {"checks": len(checks), "checks_passed": n_pass, "controls": len(ctl), "controls_detected": n_det,
                          "all_pass": n_pass == len(checks) and n_det == len(ctl)}
    return res_obj


LEAF = re.compile(r"\[\s*((?:-?[0-9][0-9.eE+-]*|null)(?:,\s*(?:-?[0-9][0-9.eE+-]*|null))*)\s*\]")


def dump(obj):
    t = json.dumps(obj, indent=1, ensure_ascii=True)
    return LEAF.sub(lambda m: "[" + ", ".join(x.strip() for x in m.group(1).split(",")) + "]", t) + "\n"


def main():
    r = run()
    text = dump(r)
    path = os.path.join(HERE, "results.json")
    ok = r["summary"]["all_pass"]
    if private(text.encode()) or [sha_s(x) for x in r["labels_required"]] != LABEL_SHA:
        print("results text fails the privacy or label rule")
        ok = False
    for k, v in r["checks"].items():
        print("check   %-42s %s  (%s compared)" % (k, "PASS" if v["pass"] else "FAIL", v["compared"]))
        if not v["pass"]:
            print("        ", json.dumps(v["measured"].get("failures", []))[:400])
    for k, v in r["negative_controls"].items():
        print("control %-42s %s" % (k, "detected" if v["detected"] else "NOT DETECTED"))
    print("checks %d/%d, negative controls %d/%d" % (r["summary"]["checks_passed"], r["summary"]["checks"],
                                                   r["summary"]["controls_detected"], r["summary"]["controls"]))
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
