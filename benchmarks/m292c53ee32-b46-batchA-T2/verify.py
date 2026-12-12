"""Offline verifier of the M292c53ee32 (b46) batch-A T2 release (96 single-graph Born interferences in three cells; stdlib only).

    python3 -B verify.py            # all checks and negative controls; compares with results.json; exit code 0 = pass
    python3 -B verify.py --write    # regenerate results.json (release steward only)

Every graph is identified by (stable_id, cell); display names are not unique (20 of the 96 also name a different graph in
another cell; 44 differ from the generator's internal label) and are never used as keys.

The masters these values use are partly not public (T1 rows from the direct-chart master file, T2/ZT2 rows from the
direct-chart transport file), so the values cannot be rebuilt from public inputs. This verifier instead checks:
the released values are the producer's, unchanged (per-graph sha256 digests pinned in fixtures/provenance.json and the digest
set pinned here); their internal consistency (the four variants raw/exp x mu = m_t / mu^2 = 1 GeV^2 are related by
exp(2 gamma_E eps) and exp(-4 ln(m_t) eps) exactly within the stated uncertainties; flags); agreement with the base
reviewer's own contraction within the combined uncertainty; identity and display-name clashes; zero overlap with the
already released b46 batches and with the not-yet-recounted releases; every label (the six standing labels verbatim, the
per-graph review labels, the D0 disclosure on exactly the 14 graphs that use sector 01111111000); the Laporta P1 summary;
the dashboard moves and counts; the catalogue rows; a sha256-based privacy scan of every file (gzip decompressed, this
file included); and the README. Then it runs negative controls, each of which must make exactly its stated checks fail.
"""
import argparse
import copy
import gzip
import hashlib
import json
import re
import sys
from decimal import Decimal as Dec, getcontext
from fractions import Fraction as Fr
from pathlib import Path

getcontext().prec = 90
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
NAME = "m292c53ee32-b46-batchA-T2"
CELLS = ["gg-two_loop_born-1", "gg-two_loop_born-0", "qqbar-two_loop_born-0"]
ALL_CELLS = ["gg-two_loop_born-0", "gg-two_loop_born-1", "qqbar-two_loop_born-0", "qqbar-two_loop_born-1"]
PER_CELL = {"gg-two_loop_born-1": 28, "gg-two_loop_born-0": 56, "qqbar-two_loop_born-0": 12}
PER_CELL_CHART = {"gg-two_loop_born-1|m292_beam": 14, "gg-two_loop_born-1|m292_heavy": 14, "gg-two_loop_born-0|m292_beam": 28,
                  "gg-two_loop_born-0|m292_heavy": 28, "qqbar-two_loop_born-0|m292_beam": 6, "qqbar-two_loop_born-0|m292_heavy": 6}
ORD = ["-4", "-3", "-2", "-1", "0"]
VARIANTS = ["raw|mu=m_t", "exp|mu=m_t", "raw|mu^2=1GeV^2", "exp|mu^2=1GeV^2"]
ROUTES = {"bank", "direct", "t2direct"}
SEP = " at "
MOVE = "not_started -> complete (release with label)"
# ------------------------------------------------------------------ pins
PRODUCER_SHA = "4d5379a1d134affe3a47a1b43b06795e482ed8995021473b3ad69e7ae11abd69"
BASE_REVIEW_SHA = "eb3edeed6a407223e30418ab5eefea8ccb5fb6fbd86ecf5a83dfd51cce86b2c5"
SUPP_REVIEW_SHA = "c98ae779c2c85dd3d50a0c253af35b2152657960ac275106b069979462dc7e5e"
SUPP_CONTENT_SHA = "b18b0d188a33b842a4af241ab922bbff88caae5dbede21a6e057f12e1e28b3e9"
QUOTA_SHA = "76e444c425acda14d02fb4c11af32fea7d02373e1f17fe9e5e042633e104f42a"
ENTRY_SET_SHA = "2a531ad46d313593eef6375ea664e8681b568ffe0cde203317474c046e089c63"          # sha256 of the canonical per-graph producer value digest map
STANDING_LABEL_SHA = ["1e5e40df45f5e4681857096b6687a9a1242e545f8de6e642a66e228320e92736", "e6eda3849a78cdae3939b2185a2e5ea129bd572807debe1965d45d13ded82a3d", "835350fff2d7922a183ce0bf13ff2fa55665b09d47a40b4e30bd92eaea390e0c", "83e3117154546f9f6440a6a94c73f7a9c8d104e5cad1fd7791f683f54039eb98", "981938913d3ad25e933006cf666c7f4791004f22266b9ecfb072c906b6eeabe7", "0779396bdd5a972281789038d02e2f4cc902b5f700e023099adbcb3f07b5d350"]
D0_LABEL_SHA = "5138cacaf6a29adf9fa3712c575cca6c8ea004619539175b8eea48128b1ad4d4"
REVIEW_LABEL_SET_SHA = "1d5b57eaec21af03b5b94778453bc1d3860551557bc530412f79e1299e038dba"
CLASH_SET_SHA = "d408d7adf502a20cb582db6dabe47440cb65753f067abd5f97b070c73b2046e0"
D0_SECTOR = "01111111000"
STRICT_LITERAL_REVIEW_LIST = ["D0098|gg-two_loop_born-0", "D0100|gg-two_loop_born-0", "D0117|gg-two_loop_born-0", "D0119|gg-two_loop_born-0",
                              "D0397|gg-two_loop_born-1", "D0398|gg-two_loop_born-1", "D0411|gg-two_loop_born-1", "D0412|gg-two_loop_born-1",
                              "D0538|gg-two_loop_born-0", "D0539|gg-two_loop_born-0", "D238|qqbar-two_loop_born-0", "D239|qqbar-two_loop_born-0",
                              "D426|qqbar-two_loop_born-0", "D431|qqbar-two_loop_born-0"]
VACUOUS_BATCHES = ["P1-01111111000-m292_beam", "P1-01111111000-m292_heavy", "P3-01111100000-m292_beam", "P3-01111100000-m292_heavy",
                   "P3-11111000000-m292_beam", "P3-10110111000-m292_beam", "P3-10110111000-m292_heavy"]
TABLE_TARGETS = {"m292_heavy": 3526, "m292_beam": 3827}
SNAPSHOT = "ae48c717561c8d39402e1cef2111175ff8d2e65a"
ITEMS_SHA = {
    "dashboard/remaining/gg-two_loop_born-0-items.jsonl": "b9d0747442e10fe5cd4bc62acbcb81cb9a0d3796968249263709c9d646e9211b",
    "dashboard/remaining/gg-two_loop_born-1-items.jsonl": "0f8022c8c846799bad1f8b6763fd25ed5252819a30c1bea0d45b9e3a6742cfa8",
    "dashboard/remaining/qqbar-two_loop_born-0-items.jsonl": "310230ef74d78de3af60eb0665f382386c7bfd852c6ff9e2c1a809c5e1fb789e",
    "dashboard/remaining/qqbar-two_loop_born-1-items.jsonl": "e0bba70d4c22c5dd9a59ed80aef9eff4edc8a9f0d458f05ac2d948da7ec30190",
}
EXPECTED = {"snapshot": 2010, "after_pending": 2038, "after": 2134, "of": 4482, "gg1_after": 421, "gg1_of": 443, "gg1_percent": "95.0%",
            "m292_snapshot": 237, "m292_after": 333, "m292_of": 356}
RELEASED = {  # already released packages: (stable_id, cell) keys must not overlap
    "benchmarks/m292c53ee32-b46-batchA-bank/fixtures/identity.json": "c82351c67acc05f7f0d09325294e6002bb3dfba4faa2ec419eb296e19036ed34",
    "benchmarks/gg-nl0-m292-b46-batchB/fixtures/identity.json": "f9a1fa76aa2f75ae865ad309e0c751fa059807a21aa276687a84308a09b36756",
    "benchmarks/m292c53ee32-b46-batchC/fixtures/identity.json": "efe859c2d7568a7aa52e965411eac8e3c41492085924248c9c9db483c96acffb",
}
PENDING = {  # released, not yet recounted in dashboard/
    "benchmarks/bubble-wp3-stage2-soft-fivepoint/catalogue_entries.json": "7e96afaa14c64a5ed8a59df1f77645ed57553bb22f9906954a4823ee7319b3a0",
    "benchmarks/gg-wp5-withheld-10-graphs/fixtures/catalogue_entries.json": "172dcbce48726ff46502554e76780859212f4ac2a57d3d851669e22d78f25e5a",
}
PUBLIC_BANK = "benchmarks/oracle/native_planar/bank-archived.json.gz"
PUBLIC_BANK_JSON_SHA = "f6bdb827a16feaa4f166b7bafd62a43517d8f66741522cf51cd5c495a6b725a3"   # decompressed; = the reviewers' bank input
GAMMA_E = Dec("0.57721566490153286060651209008240243104215933593992359880576723488486772677766467093694706329174674951")
MT = Fr(3048725841497293, 2 ** 44)  # binary64(173.3)
REVIEW_TOL = Dec("1e-15")             # worst |producer - reviewer| / combined u must stay below this (base review criterion)
README_STATEMENTS = [
    "GAUGE-DEPENDENT SUBSET", "(stable_id, cell)", "archived 500 GeV", "1 TeV", "0 release, 96 release-with-label, 0 withhold",
    "PASS-WITH-FINDINGS", "D0 disclosure", "01111111000", "82 release-with-label, 14 withhold", "2,134 / 4,482", "421 / 443", "95.0%",
    "333 / 356", "2,010 / 4,482", "0c3a188", "184bb9f", "ae48c71", "+18", "+10", "+96", "not_started -> complete (release with label)",
    "20 cross-cell display-name clashes", "44", "python3 -B verify.py", "not publicly released", "masters-t2direct.json", "3526", "3827",
    "4.297e-18", "c98ae779", "eb3edeed", "4d5379a1", "fixtures/catalogue_entries.json", "catalogue-entry.json", "never by display name",
]
# ------------------------------------------------------------------ privacy: banned words, private roots, characters, matched by sha256 only
TOKEN_SHA = frozenset([
    "0478721f1106c2a631a90181bac7efc77767a3903eb9220687bff8a14e940fa7",
    "04bd39cd41f3c517c6b56fb9a20226794fd1875340247ad319f05d7cd667c64b",
    "10c7fb858a3a81d43f693c56fa640df1b1796d3fdc308bd5e9d2e3abb905cb94",
    "19ea4ac2e1a53b1267fe5a61a3b6b81f760ce4223a25b495a5e2b6183da68717",
    "27efb9daee9a9ceb0232ae55b4693822fc8fc76c0d34f277b07773c21b7bdfb2",
    "2a0d57154fef473b63ac3a7f7b6b870df3668bb8b770fd951b584615e9a515ac",
    "2ca9126fd53aff231da777a562ad351b0186ab695cc5bd5ad4e8d04a1a43b542",
    "32d8a267e6484d261d56922e8486aa67a2a7c10f6784d17f7bf56db57637c71a",
    "355b1bbfc96725cdce8f4a2708fda310a80e6d13315aec4e5eed2a75fe8032ce",
    "35b5b4cea1f329d9716d48781aede7c38ae4efca52e61030672adf6ef8ed93cd",
    "37f014aaeb89d7fd49aed0fcef2efb5368f473d1a005202dceed058dd3884825",
    "40b0e71dffc025dea9e63e8bd9e3081bd5f258c9254a658f273bb74e85bd78df",
    "44153058beda8caf0b768413e254d17177330334c81a050e86deb395e36e1930",
    "4a74abaf7ba6819efcd8b53a7a41671d6baa442453e33a3b656c961916bc0c06",
    "4ef97e64a6986a6dfe490005d653203c72df3e4fcd0d51458d5c27975f4358d5",
    "530ba61cb91092870520bfb351babcf75eb3dc7640f166f103540d9f3aa1adbf",
    "54106f134ee902410dab26c5453202ce42c137bcd22bc219434e238cd165a950",
    "57a4674dc1e772291c45d703d128ad13011e4dd769b1a756fea107431072de8a",
    "57de4cf40144bdf7d00010f2f5557a7d642c2b9705309bfade167dd313e2ca93",
    "6081c4b328d136629bde46182536c0ea49534168b149e40fabd62c1cb113589b",
    "644b0d2615ea0e9df37c3d0f416b09a86058ad19374550b82a50b9d2066f7851",
    "666a44f0580788557379b5f8ff05bc006a3ecc4b4bd35f0dd08fa27338c2edea",
    "6ed332bcfa615381511d4d5ba44a293bb476f368f7e9e304f0dff50230d1a85b",
    "7211c9bfcf3d906c82a8153bc39d139e56622393719e183e94b7dfd0c578e9a1",
    "72b289ec78e0a928c565480a435453e30acb92eddb3b78ff168b28737cf6a849",
    "758c5c646e0673a7aca63f5dfe383ab135e403167728ccb43affb2ad6a6c153f",
    "7b5c23764af24c82fc6c484df41bc14056d7174037dda5f6f7bc36fdb8fd55f0",
    "7d8f4efd71c08133a8c332b4dd3c9bbe0dc7cf9ec55351eb2cd9536ffb7dee8f",
    "82a6efe2a510cb14424949f646aae7944385b00654496d02acc5405b73316788",
    "84700fdc972967912df49a7e16bb2031fb7158a67d222e906d0a58cee182fa68",
    "8c4920063497ce60ac8820a22ab9d32f3ad6922f9820762fea544a04b0f4fd51",
    "8dd50c6951151d7362a78a768dc7a325e44533e8c2d32dbc5e1dc9afaa9262d2",
    "93825950e9a77d13947f59e8be0c5f6c81d8bd159985586fb5a01b4d8f63e2cc",
    "9822f98a7c35610041ccc27ef502ee91670d773bb020a4b4cf2e8229c26fb89a",
    "9e343bcfba4cb6b971aa00376a9aa443d1a3c0487a73a4311d87163a9addf492",
    "a16a6f9cfc9324b66cca9287674e3b8899402e024f752842c89b3e0349322760",
    "aae4a1510591e53df0352a34b5b7090d39d59918f9a4ce62f4c6744fe3dda007",
    "b2183bba2a811a948fe1caac63f0923da822e7cc9e67824e189c2571f4a37f39",
    "be4e4dc1f1e4907ebc4040e2a6c2ebcba6bf79cc8211367a3aceedb760503840",
    "bfb301b26ca5590c4cd741bea37c36d5b4e5fb92dc4880e8c89448bf82b2b94c",
    "c1122c588e9dfb7bbf72185c2c46ef2215a6c7a94c490e7b3f6b177acb9abedc",
    "cd2193dfd464c031ce2229a49d90705c46e751dde4018aeb79a1bbf92d5de6c7",
    "d53315bea08cec50d2591fcaf3b32dc5d289cdc6c16b7e8bed8c8e3f7ceaa34e",
    "df6496dc2eca076b91726aee882ba11bfac62313a89cf0bee89995a9f87ee3f9",
    "e5aafe4735e50fc89ad9e2a41c16086634e2d1f75b9c8b64f07938f9b36c14f0",
    "f14cf9b862c9f0dc4f85d607dd0c97b3a987fe1e6b217167344a92f71852c1f0",
    "f72ae0c9ef66c9b28790fadd7e6725ab38a5c5d59470f286ff0720eecf36ae00",
    "f915e42667193be3cc947190df47289c4a4198c51af04b655fa4532746297675",
])
ROOT_SHA = frozenset([
    "49a25f9feefaffecad0fcd30c50dc9331cff8b55ece53def6285c09e17e6f5d7",
    "4ea140588150773ce3aace786aeef7f4049ce100fa649c94fbbddb960f1da942",
    "5a9cb6b54ea56d52a69891af8c21afb73d3841611bbabb5d7c61312d81e6e041",
    "7dfb4cf67742cb0660305e56ef816c53fcec892cae7f6ee39b75f34e659d672c",
    "92a5dc04bd6f9fb8f29f8066fed8a5c1e81bc59ad48a11283b63736867e4f2a8",
    "a0745f7ed88cfac6058d1d4cfb57bc71127a28ad7c6756004142a90aab5ee99f",
    "a4d26868017c0ccffe2efe50944ef4211834660cca834c6e9f86dec6a88246fa",
    "acba25512100f80b56fc3ccd14c65be55d94800cda77585c5f41a887e398f9be",
    "c1be32074782c4bfbe758ab62da48abace638e97a0b84819200c00d0ee6743c4",
    "cf10d3eb4b80f1fdd74306ab6e6152f1822b19451b959eba448ba2d0b2beb22b",
])
AT_SHA = "c3641f8544d7c02f3580b07c0f9887f0c6a27ff5ab1d4a3e29caf197cfc299ae"
TILDE_SHA = "7ace431cb61584cb9b8dc7ec08cf38ac0a2d649660be86d349fb43108b542fa4"
TOKEN_RE = re.compile(r"[a-z0-9]+")
ROOT_RE = re.compile(r"/([A-Za-z_]+)/")
DOUBLE_RE = re.compile(r"(?<![A-Za-z0-9])([A-Za-z])\1(?![A-Za-z0-9])")
BARE_RE = re.compile(r"(?<![A-Za-z0-9])D[0-9]{3,4}(?![0-9])(?! \[(?:gg|qqbar)-two_loop_born-[01]\])")


def sha(b):
    return hashlib.sha256(b).hexdigest()


def sha_s(s):
    return sha(s.encode())


def canon(o):
    return json.dumps(o, sort_keys=True, separators=(",", ":"), ensure_ascii=False).encode()


CANARY = sha_s(NAME + " privacy canary")[:12]                                          # not private; its digest is banned
CANARY_ROOT = "".join(chr(97 + int(c, 16)) for c in sha_s(NAME + " root canary")[:10])  # not private; its digest is banned


def private(b):
    t = b.decode("utf-8", "replace")
    toks = set(TOKEN_RE.findall(t.lower()))
    if any(sha_s(w) in TOKEN_SHA for w in toks):
        return "private word"
    if any(sha_s(w.lower()) in ROOT_SHA for w in set(ROOT_RE.findall(t))):
        return "private path root"
    chars = set(t)
    if any(sha_s(ch) == AT_SHA for ch in chars):
        return "at-sign"
    tl = [ch for ch in chars if sha_s(ch) == TILDE_SHA]
    if tl and (tl[0] + "/") in t:
        return "home-relative path"
    if any(m.group(0) != "gg" for m in DOUBLE_RE.finditer(t)):
        return "doubled-letter label"
    return None


# ============================================================================================ context
class Ctx:
    def __init__(self, files=None):
        if files is None:
            files = {}
            for p in sorted(HERE.rglob("*")):
                if p.is_file() and "__pycache__" not in p.parts:
                    files[p.relative_to(HERE).as_posix()] = p.read_bytes()
        self.files = files
        self._obj = {}
        self.extra = {}

    def raw(self, rel):
        b = self.files[rel]
        return gzip.decompress(b) if rel.endswith(".gz") else b

    def obj(self, rel):
        if rel not in self._obj:
            self._obj[rel] = json.loads(self.raw(rel))
        return self._obj[rel]

    def clone(self):
        c = Ctx(dict(self.files))
        c.extra = copy.deepcopy(self.extra)
        return c

    def edit(self, rel):
        return copy.deepcopy(self.obj(rel))

    def put(self, rel, o, resign=True):
        t = (json.dumps(o, indent=1, ensure_ascii=False) + "\n").encode()
        self.files[rel] = gzip.compress(t, compresslevel=9, mtime=0) if rel.endswith(".gz") else t
        self._obj.pop(rel, None)
        if resign:
            self.resign()

    def put_bytes(self, rel, b, resign=True):
        self.files[rel] = b
        self._obj.pop(rel, None)
        if resign:
            self.resign()

    def resign(self):
        self.files["MANIFEST.sha256"] = manifest_text(self).encode()

    def repo(self, rel):
        if rel in self.extra.get("repo_override", {}):
            return self.extra["repo_override"][rel].encode()
        return (ROOT / rel).read_bytes()


def manifest_text(ctx):
    return "".join("%s  %s\n" % (sha(ctx.files[r]), r) for r in sorted(ctx.files) if r not in ("MANIFEST.sha256", "results.json"))


def keys_of(ctx):
    return [g["key"] for g in ctx.obj("fixtures/identity.json")["graphs"]]


def rows_of(ctx):
    return {r["key"]: r for r in ctx.obj("fixtures/release-table.json")["rows"]}


def vals_of(ctx):
    return ctx.obj("fixtures/release-values.json.gz")["graphs"]


def series(a, n=5):
    c = [Dec(1)]
    for k in range(1, n):
        c.append(c[-1] * a / k)
    return c


def res(out, name, ok, compared, measured):
    out[name] = {"pass": bool(ok), "compared": compared, "measured": measured}


# ============================================================================================ checks
def check_manifest(ctx, out):
    want = ctx.files.get("MANIFEST.sha256", b"").decode()
    have = manifest_text(ctx)
    lines = set(want.splitlines()) ^ set(have.splitlines())
    res(out, "manifest", not lines, len(have.splitlines()),
        {"files": len(have.splitlines()), "differing_lines": sorted(lines)[:6], "rule": "sha256 of every file but MANIFEST.sha256 and results.json"})


def check_pins(ctx, out):
    pv = ctx.obj("fixtures/provenance.json")["inputs_sha256"]
    rt = ctx.obj("fixtures/release-table.json")
    rs = ctx.obj("records/review-summary.json")
    ps = ctx.obj("records/producer-summary.json")
    got = {
        "producer": next(v["file"] for k, v in pv.items() if k.startswith("producer record")) == PRODUCER_SHA == ps["file_sha256"],
        "base_review": next(v["file"] for k, v in pv.items() if k.startswith("base independent review")) == BASE_REVIEW_SHA
        == rt["base_review"]["file_sha256"] == rs["base_review"]["file_sha256"],
        "supplement_review": next(v["file"] for k, v in pv.items() if k.startswith("BINDING supplement")) == SUPP_REVIEW_SHA
        == rt["binding_review"]["file_sha256"] == rs["supplement_review"]["file_sha256"],
        "supplement_content": next(v["content"] for k, v in pv.items() if k.startswith("BINDING supplement")) == SUPP_CONTENT_SHA
        == rt["binding_review"]["content_sha256"] == rs["supplement_review"]["content_sha256"],
        "quota_receipt": next(v["file"] for k, v in pv.items() if k.startswith("release steward quota")) == QUOTA_SHA,
        "snapshot": ctx.obj("fixtures/provenance.json")["dashboard_snapshot"] == {"commit": SNAPSHOT, "items_sha256": ITEMS_SHA}
        == {"commit": ctx.obj("fixtures/identity.json")["dashboard_snapshot"]["commit"],
            "items_sha256": ctx.obj("fixtures/identity.json")["dashboard_snapshot"]["items_sha256"]},
    }
    res(out, "pins", all(got.values()), len(got), got)


def check_values_unchanged(ctx, out):
    prov = ctx.obj("fixtures/provenance.json")["producer_values_digests"]
    V = vals_of(ctx)
    bad = [k for k in keys_of(ctx) if k not in V or sha(canon(V[k]["values_GeV-2"])) != prov.get(k)]
    set_ok = sha(canon(prov)) == ENTRY_SET_SHA and sorted(prov) == sorted(keys_of(ctx)) == sorted(V)
    res(out, "values_unchanged", not bad and set_ok, len(prov),
        {"graphs_with_digest_mismatch": bad[:5], "digest_set_pinned_in_verify_py": set_ok,
         "rule": "sha256 of each shipped values_GeV-2 entry = the producer record's (fixtures/provenance.json), and the digest map = ENTRY_SET_SHA"})


def check_value_structure(ctx, out):
    V, R = vals_of(ctx), rows_of(ctx)
    bad, n, direct, t2 = [], 0, 0, 0
    for k in keys_of(ctx):
        g = V.get(k)
        if g is None:
            bad.append((k, "missing"))
            continue
        e = g["values_GeV-2"]
        if sorted(e) != sorted(VARIANTS) or any(sorted(e[v]) != sorted(ORD) for v in VARIANTS):
            bad.append((k, "shape"))
            continue
        for v in VARIANTS:
            for o in ORD:
                x = e[v][o]
                n += 1
                if len(x) != 5 or x[3] is not True:
                    bad.append((k, v, o, "incomplete"))
                    continue
                val, sec, u = Dec(x[0]), Dec(x[1]), Dec(x[2])
                if u < 0 or x[4] != (abs(val) <= u and abs(sec) <= u):
                    bad.append((k, v, o, "compatible_with_zero"))
        c = g["producer_controls"]
        if not (c["P4_pass"] and c["P6_pass"] and c["P3_negated_exact_sign_flip"] and c["all_orders_complete"]):
            bad.append((k, "producer controls"))
        if g["exact_zero"] or g["missing_words"] or g["words_missing_from_tables"] or g["unavailable_rows_with_nonzero_coefficients"] \
                or g["orders_needing_weight_above_4"]:
            bad.append((k, "missing words or rows"))
        routes = [r.split(SEP)[1] for r in g["rows_used"]]
        if set(routes) - ROUTES or {rt: routes.count(rt) for rt in set(routes)} != {rt: m for rt, m in g["rows_by_master_route"].items() if m}:
            bad.append((k, "routes"))
        if g["rows_used"] != R[k]["rows_used"]:
            bad.append((k, "rows_used differ from the review"))
        direct += "direct" in routes
        t2 += "t2direct" in routes
    ok = not bad and direct == 82 and t2 == 96
    res(out, "value_structure", ok, n, {"bad": bad[:6], "graphs_reading_direct_chart_T1": direct, "graphs_reading_t2direct": t2,
                                        "rule": "4 variants x eps^-4..eps^0 complete; compatible_with_zero = (|value| <= u and |second| <= u); producer controls; "
                                                "no missing word or row; routes bank/direct/t2direct; rows_used = the review's"})


def check_variant_relations(ctx, out):
    mt = Dec(MT.numerator) / Dec(MT.denominator)
    ce, cm = series(2 * GAMMA_E), series(-4 * mt.ln())
    rel = [("exp|mu=m_t", "raw|mu=m_t", ce), ("raw|mu^2=1GeV^2", "raw|mu=m_t", cm), ("exp|mu^2=1GeV^2", "exp|mu=m_t", cm),
           ("exp|mu^2=1GeV^2", "raw|mu^2=1GeV^2", ce)]
    V = vals_of(ctx)
    worst, bad, n = Dec(0), [], 0
    for k in keys_of(ctx):
        e = V[k]["values_GeV-2"]
        for tgt, src, c in rel:
            for i, o in enumerate(ORD):
                for comp in (0, 1):
                    n += 1
                    pred = sum(c[j] * Dec(e[src][ORD[i - j]][comp]) for j in range(i + 1))
                    tol = Dec(e[tgt][o][2]) + sum(abs(c[j]) * Dec(e[src][ORD[i - j]][2]) for j in range(i + 1))
                    dev = abs(Dec(e[tgt][o][comp]) - pred)
                    if dev > tol:
                        bad.append((k, tgt, o, comp))
                    elif tol > 0:
                        worst = max(worst, dev / tol)
    res(out, "variant_relations", not bad, n,
        {"bad": bad[:5], "worst_dev_over_tolerance": "%.3e" % worst,
         "rule": "exp = exp(2 gamma_E eps) raw; mu^2 = 1 GeV^2 = exp(-4 ln(m_t) eps) x (mu = m_t), m_t = binary64(173.3); "
                 "|lhs - series| <= u(lhs) + sum |c_j| u(rhs_j), value and second, eps^-4..eps^0"})


def check_reviewer_agreement(ctx, out):
    V = vals_of(ctx)
    RV = ctx.obj("review/reviewer-values.json.gz")["graphs"]
    worst, bad, n = Dec(0), [], 0
    for k in keys_of(ctx):
        if k not in RV or RV[k]["chart"] != V[k]["chart"] or not RV[k]["orders_below_-4_all_zero"]:
            bad.append((k, "missing, chart or low orders"))
            continue
        for v in VARIANTS:
            e, r = V[k]["values_GeV-2"][v], RV[k]["values"][v]
            mx = max(abs(Dec(e[o][i])) for o in ORD for i in (0, 1))
            for o in ORD:
                if e[o][3] != r[o][3]:
                    bad.append((k, v, o, "complete flag"))
                for i in (0, 1):
                    n += 1
                    dev = abs(Dec(e[o][i]) - Dec(r[o][i]))
                    tol = Dec(e[o][2]) + Dec(r[o][2]) + Dec("1e-100") * mx
                    if tol == 0:
                        if dev != 0:
                            bad.append((k, v, o, i))
                        continue
                    worst = max(worst, dev / tol)
                    if dev > tol:
                        bad.append((k, v, o, i))
    ok = not bad and worst <= REVIEW_TOL and sorted(RV) == sorted(keys_of(ctx))
    res(out, "reviewer_agreement", ok, n, {"bad": bad[:5], "worst_dev_over_combined_u": "%.3e" % worst,
                                           "rule": "|producer - base reviewer| <= u_producer + master_bound_reviewer + 1e-100 x max entry, and worst ratio <= 1e-15"})


def check_identity(ctx, out):
    I = ctx.obj("fixtures/identity.json")
    ks = keys_of(ctx)
    bad = []
    if len(ks) != 96 or len(set(ks)) != 96:
        bad.append("not 96 distinct keys")
    pc, pcc, names = {}, {}, {}
    for g in I["graphs"]:
        sid, cell = g["key"].split("|")
        if (sid, cell) != (g["stable_id"], g["cell"]):
            bad.append((g["key"], "key"))
        pc[cell] = pc.get(cell, 0) + 1
        pcc[cell + "|" + g["chart"]] = pcc.get(cell + "|" + g["chart"], 0) + 1
        names.setdefault((g["display_name"], cell), []).append(g["key"])
        d = g["dashboard_row_at_snapshot"]
        if d["name"] != g["display_name"] or d["status"] != "not_started" or d["integral_family"] != "M292c53ee32":
            bad.append((g["key"], "dashboard row"))
        if g["generator_label_differs_from_display_name"] != (g["generator_label"] != g["display_name"]):
            bad.append((g["key"], "generator flag"))
    if pc != PER_CELL or pcc != PER_CELL_CHART:
        bad.append("per-cell counts")
    if any(len(v) > 1 for v in names.values()):
        bad.append("display name repeated within a cell")
    gen = [x["key"] for x in I["generator_name_notes"]]
    if gen != [g["key"] for g in I["graphs"] if g["generator_label_differs_from_display_name"]] or len(gen) != 44:
        bad.append("generator notes")
    m292 = set(I["dashboard_snapshot"]["m292c53ee32_rows"])
    if any(k + "|not_started" not in m292 for k in ks):
        bad.append("not all keys are not_started M292c53ee32 rows")
    RT = ctx.obj("fixtures/release-table.json")
    V, RV = vals_of(ctx), ctx.obj("review/reviewer-values.json.gz")["graphs"]
    moves = [g["stable_id"] + "|" + g["cell"] for g in ctx.obj("fixtures/catalogue_entries.json")["dashboard_moves"]["graphs"]]
    for nm, other in (("release-table", [r["key"] for r in RT["rows"]]), ("values", list(V)), ("reviewer", list(RV)), ("moves", moves)):
        if sorted(other) != sorted(ks):
            bad.append("key set differs: " + nm)
    for r in RT["rows"]:
        g = next((x for x in I["graphs"] if x["key"] == r["key"]), None)
        if g is None or (r["stable_id"], r["cell"], r["display_name"], r["chart"]) != (g["stable_id"], g["cell"], g["display_name"], g["chart"]):
            bad.append((r["key"], "release-table identity"))
    for k, v in V.items():
        if k.split("|") != [v["stable_id"], v["cell"]]:
            bad.append((k, "values identity"))
    res(out, "identity", not bad, len(ks), {"bad": bad[:6], "per_cell": pc, "per_cell_chart": pcc, "generator_name_notes": len(gen)})


def check_display_name_clashes(ctx, out):
    I = ctx.obj("fixtures/identity.json")
    rows = I["dashboard_rows_sharing_a_released_display_name"]
    bad, pairs = [], []
    for g in I["graphs"]:
        want = sorted((o["stable_id"], o["cell"], o["status"], o["family"]) for o in rows
                      if o["display_name"] == g["display_name"] and (o["stable_id"], o["cell"]) != (g["stable_id"], g["cell"]))
        have = sorted((o["stable_id"], o["cell"], o["status_at_snapshot"], o["family"]) for o in g["display_name_clashes"])
        if want != have or any(c == g["cell"] for _, c, _, _ in want):
            bad.append(g["key"])
        if not any(o["stable_id"] == g["stable_id"] and o["cell"] == g["cell"] for o in rows):
            bad.append((g["key"], "own row missing"))
        pairs += [(g["key"], s + "|" + c) for s, c, _, _ in want]
    glob = sorted((c["released"]["stable_id"] + "|" + c["released"]["cell"], c["other"]["stable_id"] + "|" + c["other"]["cell"])
                  for c in I["display_name_clashes"])
    ok = not bad and sorted(pairs) == glob and len(glob) == 20 and sha(canon(glob)) == CLASH_SET_SHA
    res(out, "display_name_clashes", ok, len(I["graphs"]), {"bad": bad[:5], "cross_cell_clashes": len(glob),
                                                            "all_other_graphs_complete": all(c["other"]["status_at_snapshot"] == "complete" for c in I["display_name_clashes"])})


def other_keys(o):
    g = o.get("graphs") if "graphs" in o else o.get("dashboard_moves", {}).get("graphs")
    it = g.values() if isinstance(g, dict) else g
    return {x["stable_id"] + "|" + x["cell"] for x in it}


def check_overlap(ctx, out):
    ours = set(keys_of(ctx))
    meas, bad = {}, []
    for rel, want in list(RELEASED.items()) + list(PENDING.items()):
        b = ctx.repo(rel)
        ks = set(ctx.extra.get("inject_other", {}).get(rel, [])) | other_keys(json.loads(b))
        hit = sorted(ours & ks)
        meas[rel.split("/")[1]] = {"sha256_ok": sha(b) == want, "graphs": len(ks), "overlap": len(hit)}
        if sha(b) != want or hit:
            bad.append(rel)
    res(out, "overlap", not bad, len(meas), {"packages": meas, "rule": "no (stable_id, cell) of this package is in batchA-bank, batchB, batchC, "
                                                                       "or the WP3 stage-2 and WP5 releases not yet recounted"})


def check_labels(ctx, out):
    RT = ctx.obj("fixtures/release-table.json")
    st = RT["standing_labels_verbatim"]
    bad = []
    if [sha_s(x) for x in st] != STANDING_LABEL_SHA:
        bad.append("standing labels differ from the binding review's public_release_labels")
    for r in RT["rows"]:
        if r["labels"]["standing"] != st:
            bad.append((r["key"], "standing"))
        if st[0] not in r["labels"]["review"]:
            bad.append((r["key"], "gauge label"))
        routes = {x.split(SEP)[1] for x in r["rows_used"]}
        t1 = any("from the direct-chart T1 master file" in x and "(not publicly released)" in x for x in r["labels"]["review"])
        t2 = any(x.startswith("uses T2/ZT2 master rows") and "single master route" in x for x in r["labels"]["review"])
        if t1 != ("direct" in routes) or t2 != ("t2direct" in routes):
            bad.append((r["key"], "master-route labels"))
    if sha(canon({r["key"]: r["labels"]["review"] for r in RT["rows"]})) != REVIEW_LABEL_SET_SHA:
        bad.append("review labels differ from the binding review (after redaction)")
    wbw = [r["key"] for r in RT["rows"] if r["review_checks"]["numerator_word_by_word_fresh_prime"]]
    m = re.search(r"fresh prime \((\d+) graphs\) or .* \((\d+) graphs\)", st[3])
    if not m or (int(m.group(1)), int(m.group(2))) != (len(wbw), 96 - len(wbw)) or wbw != RT["numerator_word_by_word_fresh_prime_keys"]:
        bad.append("numerator label counts")
    if not all(r["review_checks"]["table_cells_used_laporta_verified"] and r["review_checks"]["contraction_pass"]
               and r["review_checks"]["numerator_random_points_pass"] for r in RT["rows"]):
        bad.append("per-graph review checks")
    res(out, "labels", not bad, len(RT["rows"]) * 6, {"bad": bad[:6], "standing_labels": len(st), "numerator_word_by_word_graphs": len(wbw)})


def check_d0_disclosure(ctx, out):
    RT = ctx.obj("fixtures/release-table.json")
    I = ctx.obj("fixtures/identity.json")
    RS = ctx.obj("records/review-summary.json")["supplement_review"]
    byname = {(g["display_name"], g["cell"]): g["key"] for g in I["graphs"]}
    strict = [byname.get(tuple(x.split("|"))) for x in STRICT_LITERAL_REVIEW_LIST]
    from_sectors = [r["key"] for r in RT["rows"] if D0_SECTOR in r["sectors_not_verified_by_base_review"]]
    labelled = [r["key"] for r in RT["rows"] if RT["d0_label"] in r["labels"]["steward"]]
    lit = [r["key"] for r in RT["rows"] if r["verdicts"]["strict_literal_reading"] == "withhold"]
    bad = []
    if None in strict or sorted(strict) != sorted(from_sectors) or sorted(strict) != sorted(labelled) or sorted(strict) != sorted(lit):
        bad.append("D0 graph sets differ (review list, sector use, labels, strict-literal verdicts)")
    if RS["verdict"]["strict_literal_withhold_graphs"] != STRICT_LITERAL_REVIEW_LIST or [x["review_entry"] for x in I["strict_literal_list_resolution"]] != STRICT_LITERAL_REVIEW_LIST \
            or [x["key"] for x in I["strict_literal_list_resolution"]] != strict or RT["strict_literal_reading"]["withhold_keys"] != strict:
        bad.append("strict-literal list")
    if sha_s(RT["d0_label"]) != D0_LABEL_SHA or any(r["labels"]["steward"] not in ([], [RT["d0_label"]]) for r in RT["rows"]):
        bad.append("D0 label text")
    sl = RT["strict_literal_reading"]
    if (sl["release_with_label"], sl["withhold"]) != (82, 14) or "82 release-with-label, 14" not in sl["text_verbatim"]:
        bad.append("strict-literal counts")
    f0 = RS["failed_or_unmet_first"][0]
    if f0["id"] != "D0" or D0_SECTOR not in f0["text"] or "14 graphs" not in f0["text"] or any(b not in f0["text"] for b in VACUOUS_BATCHES):
        bad.append("review D0 finding")
    lap = RS["laporta_P1"]
    for ch in TABLE_TARGETS:
        runs = [r for r in lap["per_chart"][ch]["runs"] if r["top_mask"] == D0_SECTOR]
        sc = runs[0]["supplementary_controls"] if len(runs) == 1 else None
        if not sc or runs[0]["nonzero_dump_cells"] != 0 or runs[0]["mismatches"] != 0 or sc["kind"] != "all-zero" \
                or not sc["laporta_zero_targets_equals_targets"] or sc["table_words_with_terms"] != 0 or sc["perturbed_zero_cell"]["mismatches"] < 1 \
                or len(sc["nonzero_table_injection"]["words"]) != 5 or min(sc["nonzero_table_injection"]["mismatches"]) < 1 or not sc["pass"]:
            bad.append((ch, "sector 01111111000 dump"))
        u = lap["d0_sector_usage"][ch][D0_SECTOR]
        if (u["n"], u["n_used_by_graphs"]) != (15, 15) or runs and runs[0]["words"] != 15:
            bad.append((ch, "sector usage"))
    res(out, "d0_disclosure", not bad, 96, {"bad": bad[:6], "d0_graphs": len(labelled),
                                            "rule": "the D0 label is on exactly the graphs whose base-unverified sectors include 01111111000 = the review's strict-literal list; "
                                                    "both 01111111000 dumps are all-zero with Laporta zero classification and caught supplementary controls"})


def check_laporta_p1(ctx, out):
    lap = ctx.obj("records/review-summary.json")["supplement_review"]["laporta_P1"]
    bad, cells, vac = [], 0, []
    for ch, want in TABLE_TARGETS.items():
        pc = lap["per_chart"][ch]
        if (pc["table_targets"], pc["verified_total"], pc["not_verified"], pc["supplement_mismatches"]) != (want, want, 0, 0) or not pc["all_controls_effective"]:
            bad.append(ch)
        for r in pc["runs"]:
            cells += r["cells_compared"]
            if r["mismatches"] != 0 or not r["pass_effective"]:
                bad.append(r["batch"])
            if not r["pass_preregistered"]:
                vac.append(r["batch"])
        if sum(r["cells_compared"] for r in pc["runs"]) != pc["supplement_cells_compared"]:
            bad.append((ch, "cells"))
    ok = not bad and sorted(vac) == sorted(VACUOUS_BATCHES) and lap["P1_closed"] is True
    res(out, "laporta_p1", ok, cells, {"bad": bad[:5], "cells_compared": cells, "batches_with_vacuous_preregistered_controls": len(vac),
                                       "targets_verified": {ch: lap["per_chart"][ch]["verified_total"] for ch in TABLE_TARGETS}})


def check_release_table(ctx, out):
    RT = ctx.obj("fixtures/release-table.json")
    bad = []
    if RT["binding_review"]["overall"] != "PASS-WITH-FINDINGS" or RT["binding_review"]["summary"].split(" (")[0] != "0 release, 96 release-with-label, 0 withhold of 96":
        bad.append("binding verdict")
    cellchart = {}
    base = {"release-with-label": 0, "withhold": 0}
    for r in RT["rows"]:
        if r["decision"] != "release-with-label" or r["verdicts"]["binding_supplement_review"] != "release-with-label" or r["dashboard_move"] != MOVE:
            bad.append(r["key"])
        cellchart[r["cell"] + "|" + r["chart"]] = cellchart.get(r["cell"] + "|" + r["chart"], 0) + 1
        base[r["verdicts"]["base_review"]] = base.get(r["verdicts"]["base_review"], 0) + 1
        if (r["verdicts"]["base_review"] == "withhold") != bool(r["base_review_withhold_reason"]):
            bad.append((r["key"], "base reason"))
        if r["verdicts"]["base_review"] == "release-with-label" and r["verdicts"]["strict_literal_reading"] != "release-with-label":
            bad.append((r["key"], "base-cleared graph withheld under the strict reading"))
    c = RT["counts"]
    if cellchart != PER_CELL_CHART or c["by_cell_chart"] != PER_CELL_CHART or (c["release"], c["release-with-label"], c["withhold"]) != (0, 96, 0):
        bad.append("counts")
    if base != {"release-with-label": 14, "withhold": 82}:
        bad.append("base review counts")
    res(out, "release_table", not bad, len(RT["rows"]), {"bad": bad[:5], "decisions": {"release-with-label": len(RT["rows"]) - len(bad)},
                                                         "base_review_verdicts": base})


def check_dashboard_moves(ctx, out):
    I = ctx.obj("fixtures/identity.json")["dashboard_snapshot"]
    C = ctx.obj("fixtures/catalogue_entries.json")["dashboard_moves"]
    RT = ctx.obj("fixtures/release-table.json")
    d0 = set(RT["strict_literal_reading"]["withhold_keys"])
    bad = []
    if (C["count"], C["move"]) != (96, MOVE) or len(C["graphs"]) != 96:
        bad.append("move count")
    for g in C["graphs"]:
        k = g["stable_id"] + "|" + g["cell"]
        if (g["from"], g["to"]) != ("not_started", "complete (release with label)") or g["d0_disclosure_label"] != (k in d0):
            bad.append(k)
    snap = {c: I["by_cell"][c]["complete"] for c in ALL_CELLS}
    of = {c: I["by_cell"][c]["of"] for c in ALL_CELLS}
    pend, pend_keys = {c: 0 for c in ALL_CELLS}, set()
    for rel, want in PENDING.items():
        b = ctx.repo(rel)
        if sha(b) != want:
            bad.append(rel)
        for k in other_keys(json.loads(b)):
            pend[k.split("|")[1]] += 1
            pend_keys.add(k)
    ours = {c: 0 for c in ALL_CELLS}
    for g in C["graphs"]:
        ours[g["cell"]] += 1
    after = {c: snap[c] + pend[c] + ours[c] for c in ALL_CELLS}
    m292 = I["m292c53ee32_rows"]
    m_snap = sum(1 for x in m292 if x.endswith("|complete"))
    got = {"snapshot": sum(snap.values()), "after_pending": sum(snap.values()) + sum(pend.values()), "after": sum(after.values()),
           "of": sum(of.values()), "gg1_after": after["gg-two_loop_born-1"], "gg1_of": of["gg-two_loop_born-1"],
           "gg1_percent": "%.1f%%" % (100.0 * after["gg-two_loop_born-1"] / of["gg-two_loop_born-1"]),
           "m292_snapshot": m_snap, "m292_after": m_snap + 96, "m292_of": len(m292)}
    if got != EXPECTED or I["all_cells"] != {"complete": got["snapshot"], "of": got["of"]}:
        bad.append("counts")
    if any(x.rsplit("|", 1)[0] in pend_keys for x in m292):
        bad.append("a pending move touches an M292c53ee32 row")
    E = C["expected_counts_after_applying"]
    shipped = {"snapshot": E["complete_graphs_all_cells"]["complete_at_snapshot"], "after_pending": E["complete_graphs_all_cells"]["after_pending"],
               "after": E["complete_graphs_all_cells"]["after"], "of": E["complete_graphs_all_cells"]["of"],
               "gg1_after": E["by_cell"]["gg-two_loop_born-1"]["after"], "gg1_of": E["by_cell"]["gg-two_loop_born-1"]["of"],
               "gg1_percent": E["gg-two_loop_born-1_percent_after"], "m292_snapshot": E["integral_family_M292c53ee32"]["complete_at_snapshot"],
               "m292_after": E["integral_family_M292c53ee32"]["after"], "m292_of": E["integral_family_M292c53ee32"]["of"]}
    if shipped != EXPECTED or E["snapshot_commit"] != SNAPSHOT:
        bad.append("shipped expected counts")
    res(out, "dashboard_moves", not bad, 96 + len(EXPECTED), {"bad": bad[:5], "counts": got, "by_cell_after": after})


def check_catalogue(ctx, out):
    c = ctx.obj("catalogue-entry.json")["sources"]
    pre = "benchmarks/" + NAME + "/"
    bad = [s["id"] for s in c if not s["path"].startswith(pre) or s["path"][len(pre):] not in ctx.files or s["revision"] is not None]
    ok = not bad and len({s["id"] for s in c}) == len(c) >= 5
    res(out, "catalogue", ok, len(c), {"bad": bad, "sources": len(c)})


def check_public_inputs(ctx, out):
    ps = ctx.obj("records/producer-summary.json")["masters_sha256"]
    b = gzip.decompress((ROOT / PUBLIC_BANK).read_bytes())
    bank = json.loads(b)
    t1 = {x["label"] for x in bank["labels"] if x["family"] == "T1"}
    used = sorted({r.split(SEP)[0] for g in vals_of(ctx).values() for r in g["rows_used"] if r.endswith(SEP + "bank")})
    pinned = [v for k, v in ps.items() if k.startswith("public bank")]
    ok = sha(b) == PUBLIC_BANK_JSON_SHA and pinned == [PUBLIC_BANK_JSON_SHA] and all(u in t1 for u in used)
    res(out, "public_inputs", ok, len(used) + 1, {"public_bank_sha256_ok": sha(b) == PUBLIC_BANK_JSON_SHA, "bank_rows_used": used,
                                                 "all_bank_rows_are_public_T1_rows": all(u in t1 for u in used),
                                                 "note": "rows ' at direct' and ' at t2direct' come from non-public direct-chart files (labelled)"})


def check_privacy(ctx, out):
    flagged = {}
    for rel in sorted(ctx.files):
        if rel == "results.json":
            continue
        why = private(ctx.raw(rel))
        if why:
            flagged[rel] = why
    res(out, "privacy", not flagged, len(ctx.files) - ("results.json" in ctx.files),
        {"files_with_private_strings": flagged, "rule": "no user, host, cluster, scheduler or job word and no private file-system root (all matched by "
                                                       "sha256, so none appears in this file), no at-sign, no home-relative path, no doubled-letter "
                                                       "account label, in every file but results.json (gzip files decompressed; this file included)"})


def check_readme(ctx, out):
    t = ctx.raw("README.md").decode()
    I = ctx.obj("fixtures/identity.json")
    RT = ctx.obj("fixtures/release-table.json")
    miss_ids = [g["stable_id"] for g in I["graphs"] if g["stable_id"] not in t]
    miss_cl = [c["other"]["stable_id"] for c in I["display_name_clashes"] if c["other"]["stable_id"] not in t]
    miss_st = [x for x in README_STATEMENTS if x not in t]
    miss_lab = [x[:40] for x in RT["standing_labels_verbatim"] + [RT["d0_label"]] if x not in t]
    bare = sorted({m.group(0) for m in BARE_RE.finditer(t)})
    ok = not (miss_ids or miss_cl or miss_st or miss_lab or bare)
    res(out, "readme", ok, len(I["graphs"]) + len(I["display_name_clashes"]) + len(README_STATEMENTS) + 7,
        {"stable_ids_missing": miss_ids, "clash_ids_missing": miss_cl, "statements_missing": miss_st, "labels_missing": miss_lab,
         "bare_display_names": bare})


CHECKS = [check_manifest, check_pins, check_values_unchanged, check_value_structure, check_variant_relations, check_reviewer_agreement,
          check_identity, check_display_name_clashes, check_overlap, check_labels, check_d0_disclosure, check_laporta_p1,
          check_release_table, check_dashboard_moves, check_catalogue, check_public_inputs, check_privacy, check_readme]


def run_checks(ctx):
    out = {}
    for f in CHECKS:
        try:
            f(ctx, out)
        except Exception as e:  # a malformed fixture fails its check
            name = f.__name__[len("check_"):]
            out[name] = {"pass": False, "compared": 0, "measured": {"exception": type(e).__name__ + ": " + str(e)[:120]}}
    return out


# ============================================================================================ negative controls
def first_key(ctx, pred):
    return next(k for k in keys_of(ctx) if pred(k))


def controls(ctx):
    ks = keys_of(ctx)
    RT = rows_of(ctx)
    d0 = ctx.obj("fixtures/release-table.json")["strict_literal_reading"]["withhold_keys"]
    k0 = ks[0]
    k_nd0 = first_key(ctx, lambda k: k not in d0)
    C = []

    def ctl(name, change, expect, mut):
        c = ctx.clone()
        mut(c)
        got = sorted(k for k, v in run_checks(c).items() if not v["pass"])
        C.append((name, {"change": change, "checks_that_must_fail": sorted(expect), "failed_checks": got,
                         "failed_for_stated_reason": got == sorted(expect)}))

    def vmut(f, redigest=False):
        def m(c):
            o = c.edit("fixtures/release-values.json.gz")
            f(o["graphs"])
            c.put("fixtures/release-values.json.gz", o)
            if redigest:
                p = c.edit("fixtures/provenance.json")
                p["producer_values_digests"] = {k: sha(canon(v["values_GeV-2"])) for k, v in o["graphs"].items()}
                c.put("fixtures/provenance.json", p)
        return m

    def lastdig(s):
        m = re.match(r"(-?\d\.\d*?)(\d)(e[-+]?\d+)$", s)
        return m.group(1) + str((int(m.group(2)) + 1) % 10) + m.group(3)

    ctl("value_last_digit", "eps^0 raw|mu=m_t value of the first graph: last printed digit +1 (far below u)", ["values_unchanged"],
        vmut(lambda g: g[k0]["values_GeV-2"]["raw|mu=m_t"]["0"].__setitem__(0, lastdig(g[k0]["values_GeV-2"]["raw|mu=m_t"]["0"][0]))))
    ctl("value_sign_flip", "eps^0 raw|mu=m_t value of the first graph negated", ["values_unchanged", "variant_relations", "reviewer_agreement"],
        vmut(lambda g: g[k0]["values_GeV-2"]["raw|mu=m_t"]["0"].__setitem__(0, str(-Dec(g[k0]["values_GeV-2"]["raw|mu=m_t"]["0"][0])))))
    ctl("forged_value_redigested", "exp|mu=m_t eps^-1 second of the first graph x (1 + 1e-12), provenance digests recomputed to match",
        ["values_unchanged", "variant_relations", "reviewer_agreement"],
        vmut(lambda g: g[k0]["values_GeV-2"]["exp|mu=m_t"]["-1"].__setitem__(1, str(Dec(g[k0]["values_GeV-2"]["exp|mu=m_t"]["-1"][1]) * (1 + Dec("1e-12")))), True))
    ctl("uncertainty_inflated", "u of the first graph's eps^0 raw|mu=m_t entry set to 1 (compatible_with_zero flag left false)",
        ["values_unchanged", "value_structure"], vmut(lambda g: g[k0]["values_GeV-2"]["raw|mu=m_t"]["0"].__setitem__(2, "1")))
    ctl("rows_used_dropped", "one master row removed from the first graph's rows_used in the values", ["value_structure"],
        vmut(lambda g: g[k0]["rows_used"].pop()))

    def rmut(f):
        def m(c):
            o = c.edit("review/reviewer-values.json.gz")
            f(o["graphs"])
            c.put("review/reviewer-values.json.gz", o)
        return m

    ctl("reviewer_shift", "reviewer eps^0 exp|mu^2=1GeV^2 value of the first graph x (1 + 1e-15)", ["reviewer_agreement"],
        rmut(lambda g: g[k0]["values"]["exp|mu^2=1GeV^2"]["0"].__setitem__(0, str(Dec(g[k0]["values"]["exp|mu^2=1GeV^2"]["0"][0]) * (1 + Dec("1e-15"))))))
    ctl("reviewer_swap", "reviewer values of the first two graphs swapped", ["reviewer_agreement"],
        rmut(lambda g: (lambda a, b: (g[ks[0]].__setitem__("values", b), g[ks[1]].__setitem__("values", a)))(g[ks[0]]["values"], g[ks[1]]["values"])))

    def tmut(f):
        def m(c):
            o = c.edit("fixtures/release-table.json")
            f(o, {r["key"]: r for r in o["rows"]})
            c.put("fixtures/release-table.json", o)
        return m

    ctl("standing_label_dropped", "the 'identify by (stable_id, cell)' standing label removed from one graph", ["labels"],
        tmut(lambda o, R: R[k0]["labels"]["standing"].pop()))
    ctl("standing_label_edited", "one standing label of one graph edited (Feynman -> Landau)", ["labels"],
        tmut(lambda o, R: R[k0]["labels"]["standing"].__setitem__(0, R[k0]["labels"]["standing"][0].replace("Feynman", "Landau"))))
    ctl("review_label_dropped", "the last review label of one graph removed", ["labels"], tmut(lambda o, R: R[k0]["labels"]["review"].pop()))
    ctl("numerator_flag_flipped", "word-by-word numerator flag set on a graph that had only the random-point check", ["labels"],
        tmut(lambda o, R: R[k_nd0]["review_checks"].__setitem__("numerator_word_by_word_fresh_prime", True)))
    ctl("d0_label_removed", "D0 disclosure removed from one of the 14 graphs", ["d0_disclosure"], tmut(lambda o, R: R[d0[0]]["labels"].__setitem__("steward", [])))
    ctl("d0_label_added", "D0 disclosure added to a graph outside sector 01111111000", ["d0_disclosure"],
        tmut(lambda o, R: R[k_nd0]["labels"].__setitem__("steward", [o["d0_label"]])))
    ctl("d0_sector_removed", "sector 01111111000 removed from one D0 graph's base-unverified sectors", ["d0_disclosure"],
        tmut(lambda o, R: R[d0[0]]["sectors_not_verified_by_base_review"].remove(D0_SECTOR)))
    ctl("d0_text_softened", "the D0 label loses 'would be withheld' (everywhere it appears in the release table)", ["d0_disclosure", "readme"],
        tmut(lambda o, R: [r["labels"].__setitem__("steward", [x.replace("would be withheld", "is released") for x in r["labels"]["steward"]]) for r in o["rows"]]
             + [o.__setitem__("d0_label", o["d0_label"].replace("would be withheld", "is released"))]))
    ctl("decision_withhold", "one graph's decision set to withhold", ["release_table"], tmut(lambda o, R: R[k0].__setitem__("decision", "withhold")))

    def smut(f):
        def m(c):
            o = c.edit("records/review-summary.json")
            f(o["supplement_review"]["laporta_P1"])
            c.put("records/review-summary.json", o)
        return m

    ctl("laporta_mismatch", "one Laporta batch reports 1 mismatch", ["laporta_p1"], smut(lambda L: L["per_chart"]["m292_heavy"]["runs"][0].__setitem__("mismatches", 1)))
    ctl("d0_dump_nonzero", "the beam-chart sector 01111111000 dump reports nonzero cells", ["d0_disclosure"],
        smut(lambda L: next(r for r in L["per_chart"]["m292_beam"]["runs"] if r["top_mask"] == D0_SECTOR).__setitem__("nonzero_dump_cells", 3)))

    def imut(f):
        def m(c):
            o = c.edit("fixtures/identity.json")
            f(o)
            c.put("fixtures/identity.json", o)
        return m

    cl0 = ctx.obj("fixtures/identity.json")["display_name_clashes"][0]
    ctl("clash_dropped", "one cross-cell display-name clash removed from the global list", ["display_name_clashes"],
        imut(lambda o: o["display_name_clashes"].pop(0)))
    ctl("snapshot_count", "gg-two_loop_born-1 complete count at the snapshot +1", ["dashboard_moves"],
        imut(lambda o: o["dashboard_snapshot"]["by_cell"]["gg-two_loop_born-1"].__setitem__("complete", 384)))

    def cmut(f):
        def m(c):
            o = c.edit("fixtures/catalogue_entries.json")
            f(o["dashboard_moves"])
            c.put("fixtures/catalogue_entries.json", o)
        return m

    ctl("keyed_by_display_name", "the first clashing graph's dashboard move given its clash partner's stable_id (matched by display name)", ["dashboard_moves", "identity"],
        cmut(lambda d: next(g for g in d["graphs"] if g["stable_id"] == cl0["released"]["stable_id"]).__setitem__("stable_id", cl0["other"]["stable_id"])))
    ctl("move_string", "one move written 'complete' without the label", ["dashboard_moves"], cmut(lambda d: d["graphs"][0].__setitem__("to", "complete")))

    def other(c):
        c.extra["inject_other"] = {"benchmarks/m292c53ee32-b46-batchC/fixtures/identity.json": [k0]}
    ctl("overlap_injected", "one key of this package added to the released batch C key set", ["overlap"], other)

    def inject(rel, s):
        def m(c):
            o = c.edit(rel)
            o["note"] = o.get("note", "") + s
            c.put(rel, o)
        return m

    ctl("privacy_at_sign", "an at-sign added to the release-table note", ["privacy"], inject("fixtures/release-table.json", " x" + chr(64) + "y"))
    ctl("privacy_word", "a banned word (control canary) added to the producer summary note", ["privacy"], inject("records/producer-summary.json", " " + CANARY))
    ctl("privacy_root", "a private-root path (control canary root) added to the identity note", ["privacy"],
        inject("fixtures/identity.json", " /" + CANARY_ROOT + "/x"))
    ctl("privacy_account_tag", "a two-letter account label added to the catalogue note", ["privacy"], inject("catalogue-entry.json", " by " + chr(72) * 2))
    ctl("privacy_home_path", "a home-relative path added to the review summary note", ["privacy"], inject("records/review-summary.json", " " + chr(126) + "/x"))
    ctl("manifest_tamper", "README.md gets a trailing space, MANIFEST.sha256 not updated", ["manifest"],
        lambda c: c.put_bytes("README.md", c.files["README.md"] + b" ", resign=False))
    ctl("readme_bare_name", "a display name in README.md written without its cell", ["readme"],
        lambda c: c.put_bytes("README.md", c.files["README.md"].replace(b"D0098 [gg-two_loop_born-0]", b"D0098", 1)))

    def pmut(c):
        o = c.edit("records/producer-summary.json")
        k = next(x for x in o["masters_sha256"] if x.startswith("public bank"))
        o["masters_sha256"][k] = "0" * 64
        c.put("records/producer-summary.json", o)
    ctl("public_bank_pin", "the public-bank sha256 in the producer summary replaced", ["public_inputs"], pmut)
    return dict(C)


def run():
    ctx = Ctx()
    out = run_checks(ctx)
    ctl = controls(ctx)
    return {"schema": NAME + "/results/v1",
            "package": "M292c53ee32 (b46) batch A, T2 subset: 96 graphs in gg-two_loop_born-1 (28), gg-two_loop_born-0 (56), "
                       "qqbar-two_loop_born-0 (12); GAUGE-DEPENDENT SUBSET; all release-with-label; keyed by (stable_id, cell)",
            "checks": out, "controls": ctl,
            "summary": {"checks": len(out), "checks_passed": sum(1 for v in out.values() if v["pass"]),
                        "items_compared": sum(v["compared"] for v in out.values()),
                        "controls": len(ctl), "controls_failed_for_stated_reason": sum(1 for v in ctl.values() if v["failed_for_stated_reason"])}}


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--write", action="store_true", help="write results.json (release steward)")
    a = ap.parse_args()
    r = run()
    text = json.dumps(r, indent=1, ensure_ascii=False) + "\n"
    for k, v in r["checks"].items():
        print("%-22s %s  %s" % (k, "PASS" if v["pass"] else "FAIL", json.dumps(v.get("measured", ""), ensure_ascii=False)[:140]))
    for k, v in r["controls"].items():
        print("control %-26s %s" % (k, "fails as required" if v["failed_for_stated_reason"] else "DID NOT FAIL AS REQUIRED %s" % v["failed_checks"]))
    s = r["summary"]
    print("checks %d/%d passed, %d items compared; controls %d/%d failed for the stated reason"
          % (s["checks_passed"], s["checks"], s["items_compared"], s["controls_failed_for_stated_reason"], s["controls"]))
    ok = s["checks_passed"] == s["checks"] and s["controls_failed_for_stated_reason"] == s["controls"]
    path = HERE / "results.json"
    if a.write:
        path.write_text(text)
        print("wrote results.json sha256 %s" % sha(text.encode()))
    else:
        same = path.exists() and path.read_text() == text
        print("results.json regenerated identically (sha256 %s)" % sha(text.encode()) if same else "results.json DIFFERS from this run")
        ok = ok and same
    print("VERIFY: %s" % ("PASS" if ok else "FAIL"))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
