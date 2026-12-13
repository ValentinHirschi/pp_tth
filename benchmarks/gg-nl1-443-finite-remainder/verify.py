#!/usr/bin/env python3
"""Standard-library verifier of the g g -> t tbar H n_l^1 channel closure and finite-remainder release
(443/443 graphs of cell gg-two_loop_born-1, archived 500 GeV event only).

Package type channel_closure_and_finite_remainder: new_graphs = 0 (all 443 graphs are already public).
It assembles the 443-graph sum from the public benchmark packages, checks the four pole orders against first-principles
Catani and Becher-Neubert predictions (UV: MSbar alpha_s with n_l light flavours + decoupled top, on-shell top
mass / Yukawa / wave function, exact in eps), checks the 4D RGE from mu^2 = 1 GeV^2 to mu = m_t, and publishes
M^(2)(eps^0) and H^(2,gg,n_l^1) at both scales with two one-loop uncertainty budgets:
  (A) the certified 58-digit one-loop M1(eps^1) packet (projected-packet substitution), and
  (B) the legacy benchmarks/renormalization/gg-heavy-mass-insertion/inputs.json packet (unchanged on disk).

Run (no network, no third-party module, writes nothing):
    python3 -B verify.py                      # standalone checks; adds the live re-assembly when a repository is found
    python3 -B verify.py --with-repo          # require the live re-assembly of all 443 graphs (fail if no repository)
    python3 -B verify.py --repo PATH          # use the repository at PATH for the live re-assembly
    python3 -B verify.py --standalone         # never touch the repository, even when present
    python3 -B verify.py --negative-controls  # also run every negative control in memory (each must fail loudly)
    python3 -B verify.py --inject NAME        # run the checks with one negative control applied: must exit nonzero
    python3 -B verify.py --json               # machine-readable report on stdout
    python3 -B verify.py --scan FILE          # privacy scan of one extra text file (e.g. a commit message)

Checks: manifest, metadata, ledger (443 unique (stable_id, cell) keys, 0 duplicates, 0 missing, 0 imputed, D0955 booked
once), formatting (exact zeros written "0", no truncated exponents), labels (required statements verbatim), physics
(Born, colour correlators, Ward identity, on-shell counterterms, light-loop and golden one-loop cross-checks), closure
(sums, Catani and Becher-Neubert poles, M^(2)(eps^0), H^(2) both budgets, RGE, all recomputed and equal to
results.json), crosscheck (independent-review and producer reference values), live (repository re-assembly, every
MANIFEST.sha256 of every read package, every read file's sha256, exact reproduction of the ledger), privacy.
Physics and the assembler follow the independent clean-room review engine (Gemini 4 Neon); packaging by Claude Opus 5.5.
"""
import argparse
import copy
import decimal
import gzip
import hashlib
import json
import math
import re
import subprocess
import sys
from decimal import Decimal, getcontext
from pathlib import Path

PREC = 90
getcontext().prec = PREC

HERE = Path(__file__).resolve().parent
PKG = HERE.name
CELL = "gg-two_loop_born-1"
ORDERS = (-4, -3, -2, -1, 0)
SCALES = ("exp|mu2=1", "exp|mu=mt")
N_GRAPHS = 443
SIG = 34                      # significant digits of every ledger value and uncertainty
GATE_POLE = Decimal("1.5e-4")  # |pole residual| / gate_B, all four orders, both scales, Catani and Becher-Neubert
GATE_RGE_REL = Decimal("1e-11")
GATE_UP = Decimal("0.50")      # upgraded one-loop budget, strict (with binary64 floor), both scales
FILES = ("README.md", "results.json", "verify.py")
D0, D1, D2 = Decimal(0), Decimal(1), Decimal(2)

# ============================================================================================ privacy digests
# (sha256 of lower-case tokens / path roots, shared with the other finite-remainder package; no plain-text private word)
BANNED_TOKEN_SHA = frozenset("""
00640895490c231d9d848f6fde7e8ce7a87c60472cf08f04fea0dc88c124c0e1 02025a5828b4c16e257a23f10e8015960c50f557e3228778454fd559b6533c59
054cb3e0cbb8a8f40cb895f050b3e6cf135bc2db0475e146f23242bd7daeb946 06d503a2c267cbbaed8c69e6024d41f596aa6488c70e654c6ae19bf1e3f1c274
07c76ed560bedbfa7f9942e1c55a61adeb5793492f31e0c4a520c113add75a5b 0aae8e191a4113f780adbfeb2b554f171c18f32fb7aedebc5db92e1d6146efcf
0d6be69b264717f2dd33652e212b173104b4a647b7c11ae72e9885f11cd312fb 10c7fb858a3a81d43f693c56fa640df1b1796d3fdc308bd5e9d2e3abb905cb94
16fd5462d7a90a57aa9644ddaddc458d67b23e3e08001c7a0df33dc4120aec6d 171ed96268c5e29e9c9313259a32f9836076c1b330887b8ab77a250073139a4c
1c13014e76da39bcfe59fdd27555720625591a4acbd0bcb85b9156b6e1f6a917 2ad53ccf115c74179aba5244d059c43ac81c8f49ac5ba157018bf1228aa97603
2b9bbcb8686af76fbb1094211741aa7b981cb5189b2c9558d84d60ef0cbbdd1a 2bb80d537b1da3e38bd30361aa855686bde0eacd7162fef6a25fe97bf527a25b
2ca9126fd53aff231da777a562ad351b0186ab695cc5bd5ad4e8d04a1a43b542 2cb0f6b927854cf9f971608598335a0d2aed17f4ad83acacb8426474ee85dd80
2df962d37ee229c547fb4ebef038a1eaecd0cd6f1c109746f4a9c1fa80329254 2f115aa30561266bc5117e5c12d2f4ec1b238cee5fd8f102a91fe8b2fb63c5e0
300982fbe28b43257d56bd8ba0a6f19d5cbd7cb9409b27764ccc75260379a2e7 35b5b4cea1f329d9716d48781aede7c38ae4efca52e61030672adf6ef8ed93cd
374298ce07e00296d99b3db8860b6ec7002c54d1b83796799a2686fd5bb0851b 3dd6928ab68e4d654247a47b0d4dda6cffb307314df6f06fb794d861f834d666
44233d3b357ece52de75ac3e8ca3fd00af8fabb62b213cb1a4f4aedeeccaa654 475205a033b000a55a46f33afa3b5c151168c6ce414bdf9478ff2f97788e37a7
4869853e2d843fa52e21b9a86e83f556ee26f2ce1942366860fa6aebf869e983 4b5ede9227b5310dcfc0c859a1283d5896eba4be15dc3ad527f510013d6dbcda
530ba61cb91092870520bfb351babcf75eb3dc7640f166f103540d9f3aa1adbf 55947ba23531728b269ca3db67f8aaf30cb52d65648b33a4740a39c7a6f2782e
576ba7c2e4abb7184ca409154dbbbd5306c1a80747fbce4148ea6271fd21e776 57a4674dc1e772291c45d703d128ad13011e4dd769b1a756fea107431072de8a
57de4cf40144bdf7d00010f2f5557a7d642c2b9705309bfade167dd313e2ca93 5cae769aa4ea01b6cab047a77f708020b4aa68536114491329dd1f3ceb403669
5e7d6d6870a1281316eaf0e9694a9fc811747c992b923ba36de7c47a45bb9c59 5e884898da28047151d0e56f8dc6292773603d0d6aabbdd62a11ef721d1542d8
6081c4b328d136629bde46182536c0ea49534168b149e40fabd62c1cb113589b 62a19ed7c96c4a0d65434458c900a87fe9994b629166235007a1bd5af63ae850
631aada47deaf488bb72eee0873a20472c8f43ff960f2188f66cc41eb3f35428 666a44f0580788557379b5f8ff05bc006a3ecc4b4bd35f0dd08fa27338c2edea
6bbacce6d386bcfc93dd0722620891762f107b46147892cc5be08c953131c0d7 6bd9bc0ccb08cdedb54cc3a4caf6404297aec10d7bd312cc980c78077a87bf5e
6c793695171e793d7d0080ad7700a2bc50256912cef2492c201e8ecc54b24ab5 6e306c515177ca5a1968fe96b4d727833af2214eaf0922dfda29a1d0d063cf34
7063dece7cccf374d9fa1ee30ff23300fa42477e064e69be7bb6d01c0cfff682 717ddc2fd68c151949e471cf8d9c5040fbaa01c266b904fc8272585c036951f6
74fd3f1c70b533c9dfd57d7d85243c2da09f29df18e9b6f68b9d8dee36a277ef 7d8f4efd71c08133a8c332b4dd3c9bbe0dc7cf9ec55351eb2cd9536ffb7dee8f
7ec5503b4872b25b129726ea0bf10296891e06f16a02475edfa5a443bec5b0f9 80332007feae7b78d14cb58d15fe5c1c7adaa1103a2fdda012e54bc8526c0da8
8178ac72b28d77fcb851fcd301583182bd05d9663ed2ec8131e60f057c2795f7 82a6efe2a510cb14424949f646aae7944385b00654496d02acc5405b73316788
880c6286ffa401d1f96fbcc663e7d270007bc32950d929223f4d019cef9b5c87 8c4efe2323df4e806266aa3868f001500bbb4364c26a29005b5b6b381ec75097
8d694534f69537a8e9ebc818e6bf17e4a7c135f1adbb018456f6020ef00d4831 8dd50c6951151d7362a78a768dc7a325e44533e8c2d32dbc5e1dc9afaa9262d2
900362172d2723613236a29e3719e597038a0e71711270dbdf5588f4f4e3896b 94ec70aa889585c42da69bb40f73e01187b9eeed6eb78ee20e6f2c033583203c
9822f98a7c35610041ccc27ef502ee91670d773bb020a4b4cf2e8229c26fb89a 9af211329b2fc82e5efe906062c730082819b23fe8394bc435e0b1bf0458eb54
9e343bcfba4cb6b971aa00376a9aa443d1a3c0487a73a4311d87163a9addf492 a4b818a41f73a5fa8c27acb2bb2fb95a906cdb2d6e5a7b3e17453be1a2d7f2aa
aae4a1510591e53df0352a34b5b7090d39d59918f9a4ce62f4c6744fe3dda007 aaeb4e0cdba6fce3ac108d1148e30dc54f17818d1a8c57f63bc61c4000b4df48
adfb8672f9f5235bcc3cf9ef76444d6baf0cc612da881ff38d7367bec1e4c4ac b2183bba2a811a948fe1caac63f0923da822e7cc9e67824e189c2571f4a37f39
b7992d017cc6d090a7269d11d46126c8c9e3d8420d0689355be1e12644afa7f8 b7e0487d11349b0b42c91c37a2888565393bdc103e12578caf499dcb082f70ff
b878a6801d9a9e68b30ed63430bb5e0bddcd984a37a3ee385abc27ff031c7fe7 bd7f9b655cbdc8555abd17e1b065518335cf5ae817119d5099dfdc216203bd14
bed0395a9dd81fd91bcea1a166febe73e421db15c8d43888e3091581831e1826 bfb301b26ca5590c4cd741bea37c36d5b4e5fb92dc4880e8c89448bf82b2b94c
c04c942b47f4b62bebab29e662a125b07fb159b40a7718c34e022bf5056d0a4e c1122c588e9dfb7bbf72185c2c46ef2215a6c7a94c490e7b3f6b177acb9abedc
c23c23a7c71feb7e0bd8f3b0d1eb5603df23a831bb6a4ec36a407f571e02df43 c379aa8c5346bc68ad2efa78810782d6c52a2bacc5f47668be8b4d8e664b324e
c3e37b6e435bb85f151565bce003e836db4673248c6772ee010432ffdc4cf2c5 c52ea77018bc3c2802595c69bdc4f9dd3465fc0802662fbc2e25c92d57c9522f
c70eca6b0f88f44d81a41311647e50fda1ac454ec04ffd442b0eb4743a993131 
caea77cb1b0ed766ad1bd9c2fea6e7474c41fadd16e4cc3d27599a043e2f7139 cc1d3b0234846714b0aeda6cc34b057b4305bb83dd447fb88f816efeb59a4e96
cece8a9cecfb6c7e7ee4f3346d5e2544138bfb6e33bec6042a17333a4d3180b0 d0114e64ef85c8f1002341ba206d9b24e1a9157baa8af670081f50ef61f779c3
d48657d89f5c4f8ab15d1435abcc9aede378938a966f6d50e7df7160f2e674b6 d91055197a09a9625f14694092965b96031160609a42bc12fb54a4985c0ea2fa
dbd86c4b97244f24f8adff17b395ac0038e4bc7bc4bedfc9b45c6b7f0eacb554 def0b17f603285ef4336f6e3e3dcd43cd18fd789277ab9d6e086b7e567539e25
df6496dc2eca076b91726aee882ba11bfac62313a89cf0bee89995a9f87ee3f9 df8dc6705f82c73481db1f2801d78dba2c61bb0f1ca181820558894da8ee7dde
e265b6f564601a1fe8dc42785cd18a868bd8013eb5899560e79248767a683e6b e3753d4eaca0dc02e794515bdc1525ab5d49c830bfa1560cd94d144771b2ac4a
e3cd4a8c6bc8f05d33f55d056c4304736aaedbc1dbb3d7e63d4f6c76a720d89d e75394d5816117740ee35febddd70f72865164b414572efe359badf615f03293
e8c3a376d31cd27ecd2d8aff83f8e1d918c8e3442134545b59460746c0d81583 e8f65d6b8c740809ade63df210949f0b1ae44688afcae216a6510da9eb1972d0
eddfb28e6b65d16363befda21bc3f221e00872cffe7d18df2d73c0eb7da1c9e5 f0020903c8e32cfb56d1e4877b1e5e19e2bb129c54ad28f47d4155550ff4ff66
f14cf9b862c9f0dc4f85d607dd0c97b3a987fe1e6b217167344a92f71852c1f0 f43e729cf64e396cfd06d642f1f51cb77ce3f160ead4137819f831d947a163be
f54933ace0e4d98046b480f9d89d972bbbb1d05a6c94d8ac2be386362cd35dc5 f5a1971c2ef02a5ab2263f20895b14e7ac1607d21d28805ca8a7ed31ef802364
f60c068f89d37d1b59306dd3521b73b1f4c69365fe5120a8d84f31b7e80cc5fc f72ae0c9ef66c9b28790fadd7e6725ab38a5c5d59470f286ff0720eecf36ae00
f9ec3d440f2ad29fabb699ed1e6ac9310bf9ba943abb541035ca32baa97f651e fb80fbedb3d94a4d8e6c5650f5c731b7c853398941296deed7a849ae3d1b8f9e
fe4a32f848f18369eaafc70a2760e6eeec86d4ea6292c01316d1424d3a8d7169 fe50a84ef6d931ba4d3b5a036db15cb480a63ced840f5678218863302827e178
fe57791e8c548a58daefe5bf00867fbe53c09ea650379458378fd56de2ca1122
""".split())
BANNED_ROOT_SHA = frozenset("""
00640895490c231d9d848f6fde7e8ce7a87c60472cf08f04fea0dc88c124c0e1 02025a5828b4c16e257a23f10e8015960c50f557e3228778454fd559b6533c59
2267685ed3f6359657ec3e27b316d87c6a278799a36f4001f897a53ea2f81f07 49a25f9feefaffecad0fcd30c50dc9331cff8b55ece53def6285c09e17e6f5d7
4ea140588150773ce3aace786aeef7f4049ce100fa649c94fbbddb960f1da942 5a9cb6b54ea56d52a69891af8c21afb73d3841611bbabb5d7c61312d81e6e041
7dfb4cf67742cb0660305e56ef816c53fcec892cae7f6ee39b75f34e659d672c 92a5dc04bd6f9fb8f29f8066fed8a5c1e81bc59ad48a11283b63736867e4f2a8
a0745f7ed88cfac6058d1d4cfb57bc71127a28ad7c6756004142a90aab5ee99f a4d26868017c0ccffe2efe50944ef4211834660cca834c6e9f86dec6a88246fa
c86872dc97dd35aabbbd845130a5fcd6262d80a5c0da34e11e6411efd1e837e9 cf10d3eb4b80f1fdd74306ab6e6152f1822b19451b959eba448ba2d0b2beb22b
""".split())
BANNED_CHAR_SHA = "c3641f8544d7c02f3580b07c0f9887f0c6a27ff5ab1d4a3e29caf197cfc299ae"   # the at-sign
TILDE_SHA = "7ace431cb61584cb9b8dc7ec08cf38ac0a2d649660be86d349fb43108b542fa4"         # this character then a slash
TOKEN_RE = re.compile(r"[a-z0-9_]+")
HEX_RE = re.compile(r"[0-9a-f]{8,}")
ROOT_RE = re.compile(r"/([A-Za-z_]+)/")
DOUBLE_RE = re.compile(r"(?<![A-Za-z0-9])([A-Za-z])\1(?![A-Za-z0-9])")
JOBNUM_RE = re.compile(r"(?<![\w./+-])(?![012]{8}(?![\w/]))[0-9]{7,9}(?![\w/.])")
SCHEME_ABBREV = "H" + "V"     # the bare two-letter scheme abbreviation; public text writes 't Hooft-Veltman
BARE_SCHEME_RE = re.compile(r"(?<![A-Za-z0-9])" + SCHEME_ABBREV + r"(?![A-Za-z0-9])")


def sha(b):
    return hashlib.sha256(b).hexdigest()


def sha_s(s):
    return sha(s.encode())


CANARY = "canary" + sha_s("gg-nl1-443-finite-remainder-canary")[:10]
BANNED_TOKEN = BANNED_TOKEN_SHA | {sha_s(CANARY)}
BANNED_ROOT = BANNED_ROOT_SHA | {sha_s(CANARY)}


def private(b):
    t = b.decode("utf-8", "replace")
    low = t.lower()
    toks = set(TOKEN_RE.findall(low)) | set(re.findall(r"[a-z0-9]+", low))
    toks |= {w[:8] for w in toks if HEX_RE.fullmatch(w)}
    if any(sha_s(w) in BANNED_TOKEN for w in toks):
        return "private word"
    if any(sha_s(w.lower()) in BANNED_ROOT for w in set(ROOT_RE.findall(t))):
        return "private path root"
    chars = set(t)
    if any(sha_s(ch) == BANNED_CHAR_SHA for ch in chars):
        return "at-sign"
    tl = [ch for ch in chars if sha_s(ch) == TILDE_SHA]
    if tl and (tl[0] + "/") in t:
        return "home-relative path"
    if any(m.group(0) != "gg" for m in DOUBLE_RE.finditer(t)):
        return "doubled-letter label"
    if JOBNUM_RE.search(t):
        return "job-identifier-like number"
    if BARE_SCHEME_RE.search(t):
        return "bare scheme abbreviation (write 't Hooft-Veltman)"
    return None


# ============================================================================================ Decimal maths (90 digits)
def dec(x):
    if isinstance(x, Decimal):
        return +x
    if isinstance(x, int):
        return Decimal(x)
    if isinstance(x, float):
        return Decimal(repr(x))
    return Decimal(str(x).strip())


def fmt(x, sig=SIG):
    """canonical string of a Decimal: exact zero is "0", otherwise sig significant digits in e-notation"""
    x = dec(x)
    if x == 0:
        return "0"
    return f"{x:.{sig - 1}e}"


def rat(x):
    return f"{dec(x):.6e}" if x != 0 else "0"


def compute_pi(p):
    with decimal.localcontext() as ctx:
        ctx.prec = p + 20
        C = Decimal(426880) * Decimal(10005).sqrt()
        M, L, X, S = Decimal(1), Decimal("1.3591409e7"), Decimal(1), Decimal("1.3591409e7")
        for k in range(1, p // 14 + 3):
            M = M * Decimal(24 * (6 * k - 5) * (2 * k - 1) * (6 * k - 1)) / Decimal(k * k * k)
            L += Decimal("5.45140134e8")
            X *= Decimal(-262537412640768000)
            S += M * L / X
        pi_c = C / S

        def atan_inv(m):
            m2 = Decimal(m * m)
            term = Decimal(1) / Decimal(m)
            acc, k = term, 1
            eps = Decimal(10) ** (-(p + 12))
            while True:
                term = -term / m2
                add = term / Decimal(2 * k + 1)
                acc += add
                if abs(add) < eps:
                    return acc
                k += 1
        pi_m = Decimal(4) * (Decimal(4) * atan_inv(5) - atan_inv(239))
        assert abs(pi_c - pi_m) < Decimal(10) ** (-(p + 5))
    return +pi_c


def compute_gamma_e(p):
    def bm(n, wp):
        with decimal.localcontext() as ctx:
            ctx.prec = wp
            A = -Decimal(n).ln()
            B = Decimal(1)
            U, V = A, B
            n2 = Decimal(n * n)
            k = 1
            eps = Decimal(10) ** (-(wp - 6))
            while True:
                B = B * n2 / Decimal(k * k)
                A = (A * n2 / Decimal(k) + B) / Decimal(k)
                U += A
                V += B
                if abs(A) < eps * abs(U) and abs(B) < eps * abs(V):
                    return U / V
                k += 1
    n1 = int(0.65 * (p + 15)) + 5
    g1, g2 = bm(n1, p + 25), bm(n1 + 10, p + 25)
    assert abs(g1 - g2) < Decimal(10) ** (-(p + 6))
    return +g2


def compute_zeta_int(n, p):
    with decimal.localcontext() as ctx:
        ctx.prec = p + 25
        N = int(1.35 * (p + 15)) + 12
        d = [Decimal(0)] * (N + 1)
        acc, term = Decimal(0), Decimal(1)
        for i in range(N + 1):
            if i > 0:
                term = term * Decimal((N + i - 1) * (N - i + 1) * 4) / Decimal((2 * i - 1) * (2 * i))
            acc += term
            d[i] = acc
        s = Decimal(0)
        for k in range(N):
            s += (1 if k % 2 == 0 else -1) * (d[k] - d[N]) / (Decimal(k + 1) ** n)
        z = (-s / d[N]) / (Decimal(1) - Decimal(2) ** (1 - n))
    return +z


def d_sin_cos(x, pi_val):
    p = getcontext().prec
    with decimal.localcontext() as ctx:
        ctx.prec = p + 18
        two_pi = 2 * pi_val
        r = x - (x / two_pi).to_integral_value(rounding=decimal.ROUND_HALF_EVEN) * two_pi
        halves = 0
        while abs(r) > Decimal("0.1"):
            r /= 2
            halves += 1
        r2 = r * r
        s_t, s_a, c_t, c_a = r, r, Decimal(1), Decimal(1)
        eps = Decimal(10) ** (-(p + 12))
        k = 1
        while True:
            c_t = -c_t * r2 / Decimal((2 * k - 1) * (2 * k))
            s_t = -s_t * r2 / Decimal((2 * k) * (2 * k + 1))
            c_a += c_t
            s_a += s_t
            if abs(c_t) < eps and abs(s_t) < eps:
                break
            k += 1
        for _ in range(halves):
            s_a, c_a = 2 * s_a * c_a, c_a * c_a - s_a * s_a
    return +s_a, +c_a


def d_acosh(x):
    return (x + (x * x - 1).sqrt()).ln()


def d_tanh(x):
    e2 = (2 * x).exp()
    return (e2 - 1) / (e2 + 1)


class Cpx:
    __slots__ = ("re", "im")

    def __init__(self, re, im=D0):
        self.re, self.im = re, im

    def __add__(self, o):
        return Cpx(self.re + o.re, self.im + o.im) if isinstance(o, Cpx) else Cpx(self.re + o, self.im)

    __radd__ = __add__

    def __sub__(self, o):
        return Cpx(self.re - o.re, self.im - o.im) if isinstance(o, Cpx) else Cpx(self.re - o, self.im)

    def __rsub__(self, o):
        return Cpx(o - self.re, -self.im)

    def __neg__(self):
        return Cpx(-self.re, -self.im)

    def __mul__(self, o):
        if isinstance(o, Cpx):
            return Cpx(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)
        return Cpx(self.re * o, self.im * o)

    __rmul__ = __mul__

    def __truediv__(self, o):
        if isinstance(o, Cpx):
            den = o.re * o.re + o.im * o.im
            return Cpx((self.re * o.re + self.im * o.im) / den, (self.im * o.re - self.re * o.im) / den)
        return Cpx(self.re / o, self.im / o)

    def conj(self):
        return Cpx(self.re, -self.im)

    def abs(self):
        return (self.re * self.re + self.im * self.im).sqrt()

    def is_zero(self):
        return self.re == 0 and self.im == 0


C0, C1, CI = Cpx(D0, D0), Cpx(D1, D0), Cpx(D0, D1)


class LS:
    """truncated complex Laurent series sum_k c[k] eps^k (k <= max_ord)"""

    def __init__(self, coeffs, mo=8):
        self.mo = mo
        self.c = {}
        for k, v in coeffs.items():
            if k <= mo:
                cv = v if isinstance(v, Cpx) else Cpx(dec(v))
                if not cv.is_zero():
                    self.c[k] = cv

    def cst(v, mo=8):
        return LS({0: v}, mo)

    cst = staticmethod(cst)

    def __getitem__(self, k):
        return self.c.get(k, C0)

    def min_ord(self):
        return min(self.c) if self.c else self.mo + 1

    def __neg__(self):
        return LS({k: -v for k, v in self.c.items()}, self.mo)

    def __add__(self, o):
        if not isinstance(o, LS):
            o = LS.cst(o, self.mo)
        mo = min(self.mo, o.mo)
        out = dict(self.c)
        for k, v in o.c.items():
            if k <= mo:
                out[k] = out.get(k, C0) + v
        return LS(out, mo)

    __radd__ = __add__

    def __sub__(self, o):
        if not isinstance(o, LS):
            o = LS.cst(o, self.mo)
        return self + (-o)

    def __rsub__(self, o):
        return LS.cst(o, self.mo) - self

    def __mul__(self, o):
        if not isinstance(o, LS):
            cv = o if isinstance(o, Cpx) else Cpx(dec(o))
            return LS({k: v * cv for k, v in self.c.items()}, self.mo)
        mo = min(self.mo, o.mo)
        out = {}
        for k1, v1 in self.c.items():
            for k2, v2 in o.c.items():
                if k1 + k2 <= mo:
                    out[k1 + k2] = out.get(k1 + k2, C0) + v1 * v2
        return LS(out, mo)

    __rmul__ = __mul__

    def inv(self, target_max=None):
        k0 = min(self.c)
        a0 = self.c[k0]
        mo = self.mo if target_max is None else target_max
        iu = {0: C1}
        for n in range(1, mo + k0 + 1):
            acc = C0
            for j in range(1, n + 1):
                uj = self.c.get(k0 + j)
                if uj is not None:
                    acc = acc + (uj / a0) * iu[n - j]
            iu[n] = -acc
        return LS({n - k0: v / a0 for n, v in iu.items()}, mo)

    def __truediv__(self, o):
        if not isinstance(o, LS):
            cv = o if isinstance(o, Cpx) else Cpx(dec(o))
            return LS({k: v / cv for k, v in self.c.items()}, self.mo)
        need = self.mo - self.min_ord() + o.min_ord() + 4
        return self * o.inv(max(self.mo, need))

    def exp(self, pi_val=None):
        if not self.c:
            return LS.cst(C1, self.mo)
        assert min(self.c) >= 0
        c0 = self[0]
        e_re = c0.re.exp()
        if c0.im == 0:
            e0 = Cpx(e_re)
        else:
            s, c = d_sin_cos(c0.im, pi_val)
            e0 = Cpx(e_re * c, e_re * s)
        b = {0: e0}
        for n in range(1, self.mo + 1):
            acc = C0
            for k in range(1, n + 1):
                uk = self.c.get(k)
                if uk is not None:
                    acc = acc + uk * Decimal(k) * b[n - k]
            b[n] = acc / Decimal(n)
        return LS(b, self.mo)


def exp_series(alpha, n):
    out, t = {0: D1}, D1
    for j in range(1, n + 1):
        t = t * alpha / Decimal(j)
        out[j] = t
    return out


def transport(series, alpha, orders=ORDERS):
    """multiply a real Laurent series by exp(alpha eps), orders kept"""
    lo = min(orders)
    ec = exp_series(alpha, max(orders) - lo)
    return {n: sum((series[k] * ec[n - k] for k in range(lo, n + 1) if k in series), D0) for n in orders}


def transport_u(u, alpha, orders=ORDERS):
    lo = min(orders)
    ec = exp_series(abs(alpha), max(orders) - lo)
    return {n: sum((u[k] * ec[n - k] for k in range(lo, n + 1) if k in u), D0) for n in orders}


# ============================================================================================ physics (gg -> t tbar H)
NCOL, CA, CF, TR = Decimal(3), Decimal(3), Decimal(4) / Decimal(3), D1 / D2
BETA0_PURE = Decimal(11) / Decimal(3) * CA
BETA0_NL = -(Decimal(4) / Decimal(3)) * TR
BETA1_NL = -(Decimal(20) / Decimal(3) * CA + 4 * CF) * TR
GAMMA_CUSP_0 = Decimal(4)
GAMMA_CUSP_1_NL = -(Decimal(80) / Decimal(9)) * TR
GAMMA_G_0_PURE = -BETA0_PURE
GAMMA_G_0_NL = -BETA0_NL
GAMMA_Q_0 = -2 * CF
GAMMA_Q_1_NL = Decimal(40) / Decimal(9) * CF * TR


class Env:
    def __init__(self, mo=8):
        self.mo = mo
        self.pi = compute_pi(PREC)
        self.pi2 = self.pi * self.pi
        self.gamma_e = compute_gamma_e(PREC)
        self.mt = Decimal("173.3")          # kinematic top mass of the archived event (exact decimal)
        self.m2 = self.mt * self.mt
        self.lf = D1 / (16 * self.pi2)
        self.gamma_g_1_nl = (Decimal(256) / Decimal(27) - 2 * self.pi2 / Decimal(9)) * CA * TR + 4 * CF * TR
        self.zetas = {n: compute_zeta_int(n, PREC) for n in range(2, mo + 4)}
        self.eg1 = LS({1: Cpx(self.gamma_e)}, mo).exp()
        self.d_ser = LS({0: Decimal(4), 1: Decimal(-2)}, mo)
        prod = self.g1p(D1) * self.g1p(-D1)
        sinc = LS({0: D1, 2: -self.pi2 / 6, 4: self.pi2 ** 2 / 120, 6: -(self.pi2 ** 3) / 5040}, 6)
        chk = prod * sinc
        for k in range(7):
            assert (chk[k] - Cpx(D1 if k == 0 else D0)).abs() < Decimal("1e-75")

    def g1p(self, c):
        ln = {1: Cpx(-self.gamma_e * c)}
        cp = c
        for k in range(2, self.mo + 2):
            cp = cp * c
            ln[k] = Cpx((D1 if k % 2 == 0 else -D1) * self.zetas[k] * cp / Decimal(k))
        return LS(ln, self.mo).exp()

    def gnp(self, n, c):
        g1 = self.g1p(c)
        if n == 1:
            return g1
        if n > 1:
            r = g1
            for j in range(1, n):
                r = r * LS({0: Decimal(j), 1: c}, self.mo)
            return r
        den = LS.cst(C1, self.mo)
        for j in range(n, 1):
            den = den * LS({0: Decimal(j), 1: c}, self.mo)
        return g1 / den

    def pw(self, base, c):
        return LS({1: Cpx(c * base.ln())}, self.mo).exp()

    def uv1(self, mu2):
        a = self.eg1 * self.g1p(D1) * self.pw(mu2 / self.m2, D1)
        return (-CF) * (LS({0: Decimal(3), 1: Decimal(-2)}, self.mo) / LS({0: D1, 1: Decimal(-2)}, self.mo)) * (a / LS({1: D1}, self.mo))

    def uv2_nl(self, mu2):
        mo, ds = self.mo, self.d_ser
        bub = LS.cst(D2, mo) * (ds - D2) / (ds - D1) * self.gnp(0, D1) * self.g1p(-D1) * self.g1p(-D1) / self.gnp(2, Decimal(-2))

        def beta_s(p0, p1, q0, q1):
            return self.gnp(p0, p1) * self.gnp(q0, q1) / self.gnp(p0 + q0, p1 + q1)

        def iab(a0, a1, b, r):
            nu0, nu1 = 2 - a0 - b, -D1 - a1
            pref = self.gnp(-nu0, -nu1) / (self.gnp(a0, a1) * Decimal(math.factorial(b - 1)))
            m2n = self.m2 ** nu0 if nu0 >= 0 else D1 / (self.m2 ** (-nu0))
            m2n1 = self.m2 ** (nu0 - 1) if nu0 - 1 >= 0 else D1 / (self.m2 ** (1 - nu0))
            val = pref * beta_s(b + r + 2 * nu0, 2 * nu1, a0, a1) * m2n * self.pw(self.m2, nu1)
            dval = (-LS({0: Decimal(nu0), 1: nu1}, mo)) * pref * beta_s(b + r + 2 * nu0 - 1, 2 * nu1, a0 + 1, a1) * m2n1 * self.pw(self.m2, nu1)
            return val, dval

        i0, di0 = iab(1, D1, 1, 0)
        i1, di1 = iab(1, D1, 1, 1)
        ag, bg = -(ds - D2) * (i0 - i1), ds * i0
        dag, dbg = -(ds - D2) * (di0 - di1), ds * di0
        i2, di2 = iab(2, D1, 1, 2)
        p2i2, dp2i2 = self.m2 * i2, i2 + self.m2 * di2
        nu0, nu1 = 0, Decimal(-2)
        pk = LS.cst(-D1 / D2, mo) * self.gnp(-nu0, -nu1) / self.gnp(2, D1)
        k2 = pk * beta_s(1 + 2 * nu0, 2 * nu1, 2, D1) * self.pw(self.m2, nu1)
        dk2 = (-LS({0: Decimal(nu0), 1: nu1}, mo)) * pk * beta_s(2 * nu0, 2 * nu1, 3, D1) * (D1 / self.m2) * self.pw(self.m2, nu1)
        al, dal = (i0 + i1) + D2 * (p2i2 + k2), (di0 + di1) + D2 * (dp2i2 + dk2)
        bl, dbl = -i0, -di0
        for k in (-2, -1, 0, 1):
            assert (al + bl)[k].abs() < Decimal("1e-70")
        pre2 = (-CF * TR) * bub * self.eg1 * self.eg1 * self.pw(mu2, D2)
        z1nl = LS({-1: -BETA0_NL}, mo)
        d1 = self.uv1(mu2)
        dm2 = -((ag + al) + (bg + bl)) * pre2 + z1nl * d1
        dz2 = ((ag + al) + D2 * self.m2 * ((dag + dal) + (dbg + dbl))) * pre2 + z1nl * d1
        return dm2, dz2

    def zeta1(self, mu2):
        return (Decimal(4) / Decimal(3) * TR) * self.eg1 * self.g1p(D1) * self.pw(mu2 / self.m2, D1) / LS({1: D1}, self.mo)

    def light_w(self, mom, mu2):
        s12 = 2 * mdot(mom[0], mom[1])
        logs = Cpx((mu2 / s12).ln(), self.pi)
        b0 = self.eg1 * self.g1p(D1) * self.g1p(-D1) * self.g1p(-D1) / self.gnp(2, Decimal(-2)) * LS({1: logs}, self.mo).exp(self.pi)
        r = LS.cst(D2 * TR, self.mo) / (LS({0: D1, 1: -D1}, self.mo) * LS({0: Decimal(3), 1: Decimal(-2)}, self.mo))
        return r * b0 * self.lf

    def gamma_me(self, mom, ccor, norm, mu2, cusp, gg_, gq_):
        p1, p2, p3, p4, _ = mom
        s12 = 2 * mdot(p1, p2)
        val = ccor[(1, 2)] * cusp * Cpx((mu2 / s12).ln(), self.pi)
        beta = d_acosh(mdot(p3, p4) / self.m2)
        val = val - ccor[(3, 4)] * cusp * (Cpx(beta, -self.pi) / d_tanh(beta))
        mu = mu2.sqrt()
        for I in (3, 4):
            for j in (1, 2):
                val = val + ccor[(I, j)] * cusp * ((self.mt * mu) / (2 * mdot(mom[I - 1], mom[j - 1]))).ln()
        return val + (2 * gg_ + 2 * gq_) * norm


def mdot(p, q):
    return p[0] * q[0] - p[1] * q[1] - p[2] * q[2] - p[3] * q[3]


def mdot_c(p, q):
    return p[0] * q[0] - p[1] * q[1] - p[2] * q[2] - p[3] * q[3]


def su3_colour():
    half = D1 / D2
    ih = Cpx(D0, half)
    s3 = half / Decimal(3).sqrt()
    T = [[[C0] * 3 for _ in range(3)] for _ in range(8)]
    T[0][0][1] = Cpx(half); T[0][1][0] = Cpx(half)
    T[1][0][1] = -ih; T[1][1][0] = ih
    T[2][0][0] = Cpx(half); T[2][1][1] = Cpx(-half)
    T[3][0][2] = Cpx(half); T[3][2][0] = Cpx(half)
    T[4][0][2] = -ih; T[4][2][0] = ih
    T[5][1][2] = Cpx(half); T[5][2][1] = Cpx(half)
    T[6][1][2] = -ih; T[6][2][1] = ih
    T[7][0][0] = Cpx(s3); T[7][1][1] = Cpx(s3); T[7][2][2] = Cpx(-2 * s3)
    tol = Decimal("1e-75")
    f = [[[D0] * 8 for _ in range(8)] for _ in range(8)]
    for a in range(8):
        for b in range(8):
            cm = [[sum((T[a][i][k] * T[b][k][j] - T[b][i][k] * T[a][k][j] for k in range(3)), C0) for j in range(3)] for i in range(3)]
            for c in range(8):
                v = Cpx(D0, -D2) * sum((cm[i][k] * T[c][k][i] for i in range(3) for k in range(3)), C0)
                assert abs(v.im) < tol
                f[a][b][c] = v.re if abs(v.re) > tol else D0
    c1, c2, c3 = {}, {}, {}
    for a in range(8):
        for b in range(8):
            for i in range(3):
                for j in range(3):
                    v1 = sum((T[a][i][k] * T[b][k][j] for k in range(3)), C0)
                    v2 = sum((T[b][i][k] * T[a][k][j] for k in range(3)), C0)
                    if v1.abs() > tol:
                        c1[(a, b, i, j)] = v1
                    if v2.abs() > tol:
                        c2[(a, b, i, j)] = v2
                    if a == b and i == j:
                        c3[(a, b, i, j)] = C1
    basis = [c1, c2, c3]

    def inner(X, Y):
        acc = C0
        for k, vx in X.items():
            if k in Y:
                acc = acc + vx.conj() * Y[k]
        return acc

    G = [[inner(basis[A], basis[B]).re for B in range(3)] for A in range(3)]

    def act(part, c, X):
        Y = {}
        for (a, b, i, j), val in X.items():
            if part == 1:
                for ap in range(8):
                    if f[ap][c][a] != 0:
                        k = (ap, b, i, j); Y[k] = Y.get(k, C0) + Cpx(D0, f[ap][c][a]) * val
            elif part == 2:
                for bp in range(8):
                    if f[bp][c][b] != 0:
                        k = (a, bp, i, j); Y[k] = Y.get(k, C0) + Cpx(D0, f[bp][c][b]) * val
            elif part == 3:
                for ip in range(3):
                    if not T[c][ip][i].is_zero():
                        k = (a, b, ip, j); Y[k] = Y.get(k, C0) + T[c][ip][i] * val
            else:
                for jp in range(3):
                    if not T[c][j][jp].is_zero():
                        k = (a, b, i, jp); Y[k] = Y.get(k, C0) + (-T[c][j][jp]) * val
        return Y

    acted = {(p, B): [act(p, c, basis[B]) for c in range(8)] for p in (1, 2, 3, 4) for B in range(3)}
    for B in range(3):
        for c in range(8):
            tot = {}
            for p in (1, 2, 3, 4):
                for k, v in acted[(p, B)][c].items():
                    tot[k] = tot.get(k, C0) + v
            assert max((v.abs() for v in tot.values()), default=D0) < tol
    Mij = {}
    for i in (1, 2, 3, 4):
        for j in (1, 2, 3, 4):
            m = [[D0] * 3 for _ in range(3)]
            for A in range(3):
                for B in range(3):
                    v = sum((inner(acted[(i, A)][c], acted[(j, B)][c]) for c in range(8)), C0)
                    assert abs(v.im) < tol
                    m[A][B] = v.re
            Mij[(i, j)] = m
    for i in (1, 2, 3, 4):
        cas = CA if i in (1, 2) else CF
        for A in range(3):
            for B in range(3):
                assert abs(Mij[(i, i)][A][B] - cas * G[A][B]) < tol
                assert abs(sum((Mij[(i, j)][A][B] for j in (1, 2, 3, 4)), D0)) < tol
    return G, Mij


def tree_gg_tth(env, mom):
    m1, mi = Cpx(-D1), Cpx(D0, -D1)
    GAM = [[[C1, C0, C0, C0], [C0, C1, C0, C0], [C0, C0, m1, C0], [C0, C0, C0, m1]],
           [[C0, C0, C0, C1], [C0, C0, C1, C0], [C0, m1, C0, C0], [m1, C0, C0, C0]],
           [[C0, C0, C0, mi], [C0, C0, CI, C0], [C0, CI, C0, C0], [mi, C0, C0, C0]],
           [[C0, C0, C1, C0], [C0, C0, C0, m1], [m1, C0, C0, C0], [C0, C1, C0, C0]]]
    I4 = [[C1 if i == j else C0 for j in range(4)] for i in range(4)]

    def mmul(A, B):
        return [[sum((A[i][k] * B[k][j] for k in range(4)), C0) for j in range(4)] for i in range(4)]

    def ma(A, B):
        return [[A[i][j] + B[i][j] for j in range(4)] for i in range(4)]

    def ms(s, A):
        return [[A[i][j] * s for j in range(4)] for i in range(4)]

    def slash(v):
        vc = [x if isinstance(x, Cpx) else Cpx(x) for x in v]
        lo = [vc[0], -vc[1], -vc[2], -vc[3]]
        return [[sum((lo[m] * GAM[m][i][j] for m in range(4)), C0) for j in range(4)] for i in range(4)]

    def prop(q, deriv=False):
        den = mdot(q, q) - env.m2
        qp = ma(slash(q), ms(env.mt, I4))
        if not deriv:
            return ms(D1 / den, qp)
        return ma(ms(env.mt / den, I4), ms(2 * env.m2 / (den * den), qp))

    def dbar(M):
        sg = (D1, D1, -D1, -D1)
        return [[M[j][i].conj() * (sg[i] * sg[j]) for j in range(4)] for i in range(4)]

    def tr(A):
        return A[0][0] + A[1][1] + A[2][2] + A[3][3]

    def spin_sum(MA, MB, p3m, p4m):
        return tr(mmul(mmul(p3m, MB), mmul(p4m, dbar(MA))))

    p1, p2, p3, p4, p5 = mom
    s12 = 2 * mdot(p1, p2)
    sub = lambda a, b: [a[m] - b[m] for m in range(4)]
    p35 = [p3[m] + p5[m] for m in range(4)]
    mp45 = [-(p4[m] + p5[m]) for m in range(4)]
    P35, dP35 = prop(p35), prop(p35, True)
    Pm45, dPm45 = prop(mp45), prop(mp45, True)
    props = {}
    for nm, q in (("3m1", sub(p3, p1)), ("2m4", sub(p2, p4)), ("3m2", sub(p3, p2)), ("1m4", sub(p1, p4)),
                  ("35m1", sub(p35, p1)), ("35m2", sub(p35, p2))):
        props[nm] = (prop(q), prop(q, True))
    p1m2 = sub(p1, p2)
    is2 = D1 / D2.sqrt()
    e1l = [[C0, Cpx(-is2), Cpx(D0, -is2), C0], [C0, Cpx(is2), Cpx(D0, -is2), C0]]
    e2l = [[C0, Cpx(is2), Cpx(D0, -is2), C0], [C0, Cpx(-is2), Cpx(D0, -is2), C0]]

    def ordered(eA, eB, PA, PB, P35A):
        (PA, dPA), (PB, dPB), (P35A, dP35A) = PA, PB, P35A
        sA, sB = slash(eA), slash(eB)
        M1 = mmul(mmul(P35, sA), mmul(P35A, sB))
        dM1 = ma(mmul(mmul(dP35, sA), mmul(P35A, sB)), mmul(mmul(P35, sA), mmul(dP35A, sB)))
        M2 = mmul(mmul(sA, PA), mmul(PB, sB))
        dM2 = ma(mmul(mmul(sA, dPA), mmul(PB, sB)), mmul(mmul(sA, PA), mmul(dPB, sB)))
        M3 = mmul(mmul(sA, PA), mmul(sB, Pm45))
        dM3 = ma(mmul(mmul(sA, dPA), mmul(sB, Pm45)), mmul(mmul(sA, PA), mmul(sB, dPm45)))
        return ma(ma(M1, M2), M3), ma(ma(dM1, dM2), dM3)

    def schan(ep1, ep2):
        e12 = mdot_c(ep1, ep2)
        e1p2 = mdot_c(ep1, [Cpx(x) for x in p2])
        e2p1 = mdot_c(ep2, [Cpx(x) for x in p1])
        V = [e12 * p1m2[m] + 2 * e1p2 * ep2[m] - 2 * e2p1 * ep1[m] for m in range(4)]
        sV = slash(V)
        return ms(D1 / s12, ma(mmul(P35, sV), mmul(sV, Pm45))), ms(D1 / s12, ma(mmul(dP35, sV), mmul(sV, dPm45)))

    proj3 = ma(slash(p3), ms(env.mt, I4))
    proj4 = ma(slash(p4), ms(-env.mt, I4))

    def spinors(p, m):
        E, px, py, pz = p
        epm = E + m
        nrm = epm.sqrt()
        sp = [[Cpx(pz), Cpx(px, -py)], [Cpx(px, py), Cpx(-pz)]]
        us, vs = [], []
        for s in (0, 1):
            chi = [C1, C0] if s == 0 else [C0, C1]
            lo = [(sp[0][0] * chi[0] + sp[0][1] * chi[1]) / epm, (sp[1][0] * chi[0] + sp[1][1] * chi[1]) / epm]
            us.append([chi[0] * nrm, chi[1] * nrm, lo[0] * nrm, lo[1] * nrm])
            vs.append([lo[0] * nrm, lo[1] * nrm, chi[0] * nrm, chi[1] * nrm])
        return us, vs

    def ubmv(u, M, v):
        ub = [u[0].conj(), u[1].conj(), -u[2].conj(), -u[3].conj()]
        Mv = [sum((M[i][j] * v[j] for j in range(4)), C0) for i in range(4)]
        return sum((ub[i] * Mv[i] for i in range(4)), C0)

    us, _ = spinors(p3, env.mt)
    _, vs = spinors(p4, env.mt)
    p1c = [Cpx(x) for x in p1]
    Mtw, _ = ordered(p1c, e2l[0], props["3m1"], props["2m4"], props["35m1"])
    Msw, _ = schan(p1c, e2l[0])
    wp = max(ubmv(us[a], ma(Mtw, Msw), vs[b]).abs() for a in (0, 1) for b in (0, 1))
    wm = max(ubmv(us[a], ma(Mtw, ms(-D1, Msw)), vs[b]).abs() for a in (0, 1) for b in (0, 1))
    ssign = D1 if wp < wm else -D1
    ward = min(wp, wm)
    assert ward < Decimal("1e-14"), "Ward identity"
    G, Mij = su3_colour()
    Hb = [[C0] * 3 for _ in range(3)]
    Hdm = [[C0] * 3 for _ in range(3)]
    Hbj = [[C0] * 3 for _ in range(3)]
    Hbdj = [[C0] * 3 for _ in range(3)]
    for l1 in (0, 1):
        for l2 in (0, 1):
            ep1, ep2 = e1l[l1], e2l[l2]
            Mt, dMt = ordered(ep1, ep2, props["3m1"], props["2m4"], props["35m1"])
            Mu, dMu = ordered(ep2, ep1, props["3m2"], props["1m4"], props["35m2"])
            Ms, dMs = schan(ep1, ep2)
            Bm = (ma(Mt, ms(ssign, Ms)), ma(Mu, ms(-ssign, Ms)))
            dBm = (ma(dMt, ms(ssign, dMs)), ma(dMu, ms(-ssign, dMs)))
            Jm = (ms(ssign, Ms), ms(-ssign, Ms))
            dJm = (ms(ssign, dMs), ms(-ssign, dMs))
            for A in range(2):
                for B in range(2):
                    Hb[A][B] = Hb[A][B] + 2 * spin_sum(Bm[A], Bm[B], proj3, proj4)
                    Hdm[A][B] = Hdm[A][B] + 2 * spin_sum(Bm[A], dBm[B], proj3, proj4)
                    Hbj[A][B] = Hbj[A][B] + 2 * spin_sum(Bm[A], Jm[B], proj3, proj4)
                    Hbdj[A][B] = Hbdj[A][B] + 2 * spin_sum(Bm[A], dJm[B], proj3, proj4)

    def contract(C, H):
        return sum((H[A][B] * C[A][B] for A in range(3) for B in range(3)), C0)

    tb = contract(G, Hb)
    return {"mom": mom, "ward": ward, "two_born_sq": tb, "two_born_dm": contract(G, Hdm),
            "two_born_j": contract(G, Hbj), "two_born_dj": contract(G, Hbdj),
            "ccor_born": {(i, j): contract(Mij[(i, j)], Hb) for i in (1, 2, 3, 4) for j in (1, 2, 3, 4)},
            "ccor_bj": {(i, j): contract(Mij[(i, j)], Hbj) for i in (1, 2, 3, 4) for j in (1, 2, 3, 4)},
            "gate_B": Decimal("1e-6") * (tb.re / 2) * env.lf * env.lf}


def cser(rows, lo):
    """{k: [re, im]} strings -> {k: Cpx}"""
    return {int(k): Cpx(dec(v[0]), dec(v[1])) for k, v in rows.items()}


def evaluate(env, tree, ol, mu2, full_override=None, delta_eps1=None, check=True):
    """UV counterterms and Catani / Becher-Neubert IR operators for the n_l^1 part, at scale mu2 (exp measure).
    ol: the one-loop snapshot of results.json; full_override: {k: [re, im]} replacing the full M1 packet orders."""
    mo = env.mo
    mom = tree["mom"]
    full = cser(ol["full_bare_interference_exp_mu_mt"], -2)
    if full_override is not None:
        for k, v in cser(full_override, -2).items():
            full[k] = v
    if delta_eps1 is not None:
        full[1] = full[1] + delta_eps1
    full_mt = LS(full, mo)
    sc = env.pw(mu2 / env.m2, D1)
    full_mu = full_mt * sc
    light_pk = LS(cser(ol["light_quark_loop_bare_interference_exp_mu2_1"], -2), mo)
    w1 = env.light_w(mom, D1)
    an = w1 * tree["two_born_j"]
    sign_j = D1 if (an[0] - light_pk[0]).abs() < (-an[0] - light_pk[0]).abs() else -D1
    light_dev = max((sign_j * an[k] - light_pk[k]).abs() for k in (0, 1, 2))
    if check:
        assert light_dev < Decimal("1e-17"), "light-quark loop packet vs analytic"
    w = env.light_w(mom, mu2)
    light_mu = sign_j * w * tree["two_born_j"]
    dlight_mu = sign_j * w * tree["two_born_dj"]
    heavy_mt = LS(cser(ol["heavy_one_loop_mu_mt"], 0), mo)
    heavy_mu = heavy_mt * sc
    gauge_mu = full_mu - Decimal(5) * light_mu - heavy_mu
    gold_dev = None
    if check and full_override is None and delta_eps1 is None:
        lab = "mu2=1GeV2" if abs(mu2 - D1) < Decimal("1e-9") else ("mu=mt" if abs(mu2 - env.m2) < Decimal("1e-6") else None)
        if lab:
            tb = tree["two_born_sq"].re
            gold_dev = D0
            for k, v in ol["golden_gauge_scaled_by_2BB"][lab].items():
                gold_dev = max(gold_dev, (gauge_mu[int(k)] - Cpx(dec(v[0]), dec(v[1])) * tb).abs() / tb)
            assert gold_dev < Decimal("1e-13"), "golden gauge M1"
    tb2, tbdm = tree["two_born_sq"], tree["two_born_dm"]
    tbj = sign_j * tree["two_born_j"]
    ccb = tree["ccor_born"]
    ccbj = {k: sign_j * v for k, v in tree["ccor_bj"].items()}
    d1 = env.uv1(mu2)
    dm2, dz2 = env.uv2_nl(mu2)
    z10 = LS({-1: -BETA0_PURE}, mo)
    z1nl = LS({-1: -BETA0_NL}, mo)
    z1nh = env.zeta1(mu2)
    z2nl = LS({-2: 2 * BETA0_PURE * BETA0_NL, -1: -BETA1_NL / 2}, mo)
    lf = env.lf
    a2 = lf * lf
    m1_nl0_ren = (gauge_mu + heavy_mu) + (z10 + 2 * d1) * (tb2 * lf) + d1 * (tbdm * lf)
    g0p = -2 * CA * GAMMA_CUSP_0
    g1p_nl = -2 * CA * GAMMA_CUSP_1_NL
    g0b = env.gamma_me(mom, ccb, tb2, mu2, GAMMA_CUSP_0, GAMMA_G_0_PURE, GAMMA_Q_0)
    g1nlb = env.gamma_me(mom, ccb, tb2, mu2, GAMMA_CUSP_1_NL, env.gamma_g_1_nl, GAMMA_Q_1_NL)
    g0bj = env.gamma_me(mom, ccbj, tbj, mu2, GAMMA_CUSP_0, GAMMA_G_0_PURE, GAMMA_Q_0)
    z10b = (LS({-2: g0p / 4}, mo) * tb2 + LS({-1: D1 / 2}, mo) * g0b) * lf
    h1_nl0 = m1_nl0_ren - z10b
    one_loop_pole_dev = max(h1_nl0[-2].abs(), h1_nl0[-1].abs())
    if check and full_override is None and delta_eps1 is None:
        assert one_loop_pole_dev < Decimal("1e-16"), "one-loop pole closure"
    duv = (2 * z1nl * gauge_mu * lf + 2 * z1nl * heavy_mu * lf + z1nh * light_mu * lf + (2 * z10 + 2 * d1) * light_mu * lf
           + d1 * dlight_mu * lf + (z2nl + 2 * z1nl * d1 + dz2 + dm2) * (tb2 * a2) + (z1nl * d1 + dm2) * (tbdm * a2))
    z10h1nl = (LS({-2: g0p / 4}, mo) * tbj + LS({-1: D1 / 2}, mo) * g0bj) * w * lf
    z1nls = LS({-1: GAMMA_G_0_NL}, mo)
    g0nlb = 2 * GAMMA_G_0_NL * tb2
    z2nlb = (LS({-3: -(Decimal(7) / 16) * BETA0_NL * g0p}, mo) * tb2 + LS({-2: g1p_nl / 16}, mo) * tb2
             + LS({-2: -(Decimal(3) / 4) * BETA0_NL}, mo) * g0b + LS({-2: -(D1 / 4) * BETA0_PURE}, mo) * g0nlb
             + LS({-1: D1 / 4}, mo) * g1nlb) * a2
    ir_bn = z10h1nl + z1nls * h1_nl0 * lf + z2nlb
    cg = env.eg1 / env.g1p(-D1)
    cg2 = LS({1: 2 * env.gamma_e}, mo).exp() / env.g1p(Decimal(-2))

    def sub2(s):
        return LS({k: v * ((D2 ** k) if k >= 0 else D1 / (D2 ** (-k))) for k, v in s.c.items()}, mo)

    rc = LS({1: -env.gamma_e}, mo).exp() * env.g1p(Decimal(-2)) / env.g1p(-D1)
    k0 = (Decimal(67) / 9 - env.pi2 / 3) * CA
    knl = GAMMA_CUSP_1_NL / GAMMA_CUSP_0
    hcoef = (D1 / 4) * (2 * (env.gamma_g_1_nl - knl * GAMMA_G_0_PURE - k0 * GAMMA_G_0_NL) + 2 * (GAMMA_Q_1_NL - knl * GAMMA_Q_0)) \
        - (Decimal(3) / 16) * (env.pi2 / 12) * BETA0_NL * g0p
    i10b = cg * z10b
    i1nl = cg * z1nls
    i2nlb = (-i10b * i1nl * lf - LS({-1: BETA0_NL}, mo) * i10b * lf - LS({-1: BETA0_PURE}, mo) * i1nl * (tb2 * a2)
             + rc * (LS({-1: BETA0_NL, 0: knl}, mo) * (cg2 * sub2(z10b)) * lf)
             + rc * (LS({-1: BETA0_PURE, 0: k0}, mo) * (cg2 * sub2(z1nls)) * (tb2 * a2))
             + LS({-1: hcoef}, mo) * (tb2 * a2))
    ir_cat = cg * z10h1nl + cg * z10b * z1nl * lf + i1nl * m1_nl0_ren * lf + i2nlb
    return {"pred_Catani": ir_cat - duv, "pred_BN": ir_bn - duv, "Delta_UV": duv, "IR_Catani": ir_cat, "IR_BN": ir_bn,
            "H1_nl0": h1_nl0[0], "H1_nl1": light_mu[0], "sign_j": sign_j, "light_dev": light_dev,
            "gold_dev": gold_dev, "one_loop_pole_dev": one_loop_pole_dev}


def rge_integral(env, tree, ol, full_override=None, n_gl=20, corrupt=False):
    """integral of dH^(2,BN)/dln(mu) from mu^2 = 1 GeV^2 to mu = m_t (Gauss-Legendre n_gl nodes)"""
    def lp(n, x):
        p0, p1 = D1, x
        for k in range(2, n + 1):
            p0, p1 = p1, (Decimal(2 * k - 1) * x * p1 - Decimal(k - 1) * p0) / Decimal(k)
        return p1, Decimal(n) * (x * p1 - p0) / (x * x - D1)
    nodes, wts = [], []
    for i in range(1, n_gl + 1):
        _, x = d_sin_cos(env.pi * (Decimal(i) - Decimal("0.25")) / (Decimal(n_gl) + Decimal("0.5")), env.pi)
        for _ in range(40):
            px, dpx = lp(n_gl, x)
            dx = -px / dpx
            x += dx
            if abs(dx) < Decimal("1e-78"):
                break
        _, dpx = lp(n_gl, x)
        nodes.append(x)
        wts.append(D2 / ((D1 - x * x) * dpx * dpx))
    hi = env.mt.ln()
    half, mid = hi / 2, hi / 2
    mom, tb2, ccb = tree["mom"], tree["two_born_sq"], tree["ccor_born"]
    sj = evaluate(env, tree, ol, env.m2, full_override)["sign_j"]
    tbj = sj * tree["two_born_j"]
    ccbj = {k: sj * v for k, v in tree["ccor_bj"].items()}
    lf = env.lf
    acc = C0
    for x, wt in zip(nodes, wts):
        lnmu = mid + half * x
        mu2 = ((D2 if not corrupt else Decimal(3)) * lnmu).exp()   # corrupt: mu^3 instead of mu^2 (scale-transport control)
        ev = evaluate(env, tree, ol, mu2, full_override, check=False)
        w0 = env.light_w(mom, mu2)[0]
        g0bj = env.gamma_me(mom, ccbj, tbj, mu2, GAMMA_CUSP_0, GAMMA_G_0_PURE, GAMMA_Q_0)
        g1nlb = env.gamma_me(mom, ccb, tb2, mu2, GAMMA_CUSP_1_NL, env.gamma_g_1_nl, GAMMA_Q_1_NL)
        rhs = lf * (w0 * g0bj + 4 * BETA0_PURE * ev["H1_nl1"] + 2 * BETA0_NL * ev["H1_nl0"]) + lf * lf * (g1nlb + 2 * BETA1_NL * tb2)
        acc = acc + rhs * (half * wt)
    return acc.re


# ============================================================================================ closure from the ledger
def ledger_sums(rows):
    S = {sc: {k: D0 for k in ORDERS} for sc in SCALES}
    UL = {sc: {k: D0 for k in ORDERS} for sc in SCALES}
    UQ = {sc: {k: D0 for k in ORDERS} for sc in SCALES}
    for r in rows:
        for sc in SCALES:
            for i, k in enumerate(ORDERS):
                v, u = r["v"][sc][i]
                v, u = dec(v), dec(u)
                S[sc][k] += v
                UL[sc][k] += u
                UQ[sc][k] += u * u
    return S, UL, {sc: {k: UQ[sc][k].sqrt() for k in ORDERS} for sc in SCALES}


def transported_one_loop_u(u_by_order, L):
    """u(eps^1 at scale) = u[1] + |L| u[0] + L^2/2 u[-1] + |L|^3/6 u[-2]   (exact (mu^2)^eps transport, linear)"""
    a = abs(L)
    return u_by_order[1] + a * u_by_order[0] + a * a / 2 * u_by_order[-1] + a ** 3 / 6 * u_by_order[-2]


def compute_closure(res, env, tree, rge=True, corrupt_rge=False):
    rows = res["ledger"]["graphs"]
    ol = res["one_loop_inputs"]
    up = res["m1_eps1_upgrade"]["packet_exp_mu_mt"]
    up_override = {k: v["value"] for k, v in up.items()}
    gB = tree["gate_B"]
    lf = env.lf
    S, UL, UQ = ledger_sums(rows)
    d0955 = [r for r in rows if r["role"] == "D0955_31graph_pooled_diagnostic_booked_once"]
    env_ = res["uncertainty_budgets"]["conservative_certified_envelope"]
    out = {"gate_B_GeV-2": fmt(gB, 40), "scales": {}}
    resid_bn_mu1 = {}
    h2 = {}
    for sc in SCALES:
        mu2 = D1 if sc == "exp|mu2=1" else env.m2
        L = (mu2 / env.m2).ln()
        ev = evaluate(env, tree, ol, mu2)
        evu = evaluate(env, tree, ol, mu2, full_override=up_override)
        poles = {}
        for k in (-4, -3, -2, -1):
            pc, pb = ev["pred_Catani"][k].re, ev["pred_BN"][k].re
            rc, rb = S[sc][k] - pc, S[sc][k] - pb
            if sc == "exp|mu2=1":
                resid_bn_mu1[k] = rb
            pu = max(abs(evu["pred_Catani"][k].re - pc), abs(evu["pred_BN"][k].re - pb))
            poles[str(k)] = {"sum443": fmt(S[sc][k], 40), "pred_Catani": fmt(pc, 40), "pred_BN": fmt(pb, 40),
                             "residual_Catani_GeV-2": fmt(rc, 40), "residual_BN_GeV-2": fmt(rb, 40),
                             "abs_residual_Catani_over_gate_B": rat(abs(rc) / gB), "abs_residual_BN_over_gate_B": rat(abs(rb) / gB),
                             "u_lin_443": fmt(UL[sc][k], 12), "u_quad_443": fmt(UQ[sc][k], 12),
                             "u_lin_over_gate_B": rat(UL[sc][k] / gB), "abs_residual_Catani_over_u_lin": rat(abs(rc) / UL[sc][k]) if UL[sc][k] else "u_lin = 0",
                             "pred_shift_with_upgraded_M1_GeV-2": fmt(pu, 6),
                             "pass_lt_1.5e-4_gate_B": bool(abs(rc) / gB < GATE_POLE and abs(rb) / gB < GATE_POLE)}
        m2 = S[sc][0]
        ul2, uq2 = UL[sc][0], UQ[sc][0]
        ul2_cert = ul2 + dec(env_[sc]["md5b4_v1_minus_v2_u_eps0"])
        res_sc = {"M2_bare_443_eps0": {"value": fmt(m2, 40), "u_lin": fmt(ul2, 12), "u_lin_over_gate_B": rat(ul2 / gB),
                                       "u_quad": fmt(uq2, 12), "u_quad_over_gate_B": rat(uq2 / gB),
                                       "u_lin_certified_envelope": fmt(ul2_cert, 12), "u_lin_certified_envelope_over_gate_B": rat(ul2_cert / gB),
                                       "D0955_31graph_diagnostic_booked_once": fmt(dec(d0955[0]["v"][sc][4][1]), 12) if len(d0955) == 1 else "NOT BOOKED ONCE",
                                       "D0955_over_gate_B": rat(dec(d0955[0]["v"][sc][4][1]) / gB) if len(d0955) == 1 else "NOT BOOKED ONCE"}}
        hs = {}
        for tag, e in (("legacy_inputs_json", ev), ("upgraded_M1_eps1", evu)):
            duv0, irc0, irb0 = e["Delta_UV"][0].re, e["IR_Catani"][0].re, e["IR_BN"][0].re
            hs[tag] = {"H2_Catani": fmt(m2 + duv0 - irc0, 40), "H2_BN": fmt(m2 + duv0 - irb0, 40),
                       "Delta_UV_eps0": fmt(duv0, 40), "IR_Catani_eps0": fmt(irc0, 40), "IR_BN_eps0": fmt(irb0, 40)}
        h2[sc] = {t: dec(hs[t]["H2_BN"]) for t in hs}
        sh_c = dec(hs["upgraded_M1_eps1"]["H2_Catani"]) - dec(hs["legacy_inputs_json"]["H2_Catani"])
        sh_b = h2[sc]["upgraded_M1_eps1"] - h2[sc]["legacy_inputs_json"]
        hs["central_shift_upgraded_minus_legacy"] = {"Catani_GeV-2": fmt(sh_c, 12), "BN_GeV-2": fmt(sh_b, 12),
                                                     "Catani_over_gate_B": rat(abs(sh_c) / gB), "BN_over_gate_B": rat(abs(sh_b) / gB)}
        k1l = 2 * lf / 3   # dH^(2)/dRe M1(eps^1) = (2/3)/(16 pi^2)
        errs = [dec(x) for x in ol["full_master_abs_error"]]
        u_leg = k1l * transported_one_loop_u({-2: errs[0], -1: errs[1], 0: errs[2], 1: errs[3]}, L)
        u_base = k1l * transported_one_loop_u({int(k): dec(v["u_abs_35d"]) for k, v in up.items()}, L)
        u_strict = k1l * transported_one_loop_u({int(k): dec(v["u_abs"]) for k, v in up.items()}, L)
        u_num = k1l * transported_one_loop_u({int(k): dec(x) for k, x in res["m1_eps1_upgrade"]["unrounded_numerator_roundoff_sensitivity_exp_mu_mt"].items()}, L)
        hs["budget_A_upgraded_M1_eps1"] = {
            "one_loop_baseline_master_and_packet_rounding_GeV-2": fmt(u_base, 6), "one_loop_baseline_over_gate_B": rat(u_base / gB),
            "total_baseline_over_gate_B": rat((ul2_cert + u_base) / gB),
            "total_baseline_live_ledger_over_gate_B": rat((ul2 + u_base) / gB),
            "one_loop_with_binary64_floor_GeV-2": fmt(u_strict, 6), "one_loop_with_binary64_floor_over_gate_B": rat(u_strict / gB),
            "total_with_binary64_floor_over_gate_B": rat((ul2_cert + u_strict) / gB),
            "total_with_binary64_floor_live_ledger_over_gate_B": rat((ul2 + u_strict) / gB),
            "total_unrounded_numerator_only_over_gate_B": rat((ul2_cert + u_num) / gB),
            "pass_total_with_binary64_floor_lt_0.50_gate_B": bool((ul2_cert + u_strict) / gB < GATE_UP)}
        hs["budget_B_legacy_inputs_json"] = {
            "one_loop_from_master_abs_error_eps1_GeV-2": fmt(u_leg, 12), "one_loop_over_gate_B": rat(u_leg / gB),
            "two_loop_443_u_lin_over_gate_B": rat(ul2_cert / gB), "total_over_gate_B": rat((ul2_cert + u_leg) / gB),
            "one_loop_share_of_total": rat(u_leg / (ul2_cert + u_leg)),
            "total_u_quad_over_gate_B": rat((uq2 * uq2 + u_leg * u_leg).sqrt() / gB)}
        res_sc["H2_finite_remainder"] = hs
        res_sc["poles"] = poles
        res_sc["one_loop_cross_checks"] = {"light_loop_packet_vs_analytic_max_abs": fmt(ev["light_dev"], 3),
                                           "golden_gauge_M1_max_rel": fmt(ev["gold_dev"], 3) if ev["gold_dev"] is not None else "n/a",
                                           "one_loop_H1_pole_closure_max_abs": fmt(ev["one_loop_pole_dev"], 3)}
        out["scales"][sc] = res_sc
    if rge:
        r = {}
        for tag, ov in (("legacy_inputs_json", None), ("upgraded_M1_eps1", up_override)):
            integ = rge_integral(env, tree, ol, ov, corrupt=corrupt_rge)
            direct = h2["exp|mu=mt"][tag] - h2["exp|mu2=1"][tag]
            mis = direct - integ
            r[tag] = {"rge_integral_GL20": fmt(integ, 40), "direct_H2_BN_mt_minus_mu1": fmt(direct, 40), "mismatch_GeV-2": fmt(mis, 12),
                      "rel_mismatch": rat(abs(mis) / abs(integ)), "mismatch_over_gate_B": rat(abs(mis) / gB),
                      "pass_rel_lt_1e-11": bool(abs(mis) / abs(integ) < GATE_RGE_REL)}
        al = 2 * env.m2.ln()
        poly = sum((al ** (-k) / Decimal(math.factorial(-k)) * resid_bn_mu1[k] for k in (-1, -2, -3, -4)), D0)
        r["pole_residual_transport_GeV-2"] = fmt(poly, 12)
        out["rge_mu2=1_to_mu=mt"] = r
    return out


def make_headline(clos):
    """the headline numbers of the release, copied from the closure block"""
    h = {"gate_B_GeV-2": clos["gate_B_GeV-2"], "scales": {}}
    for sc in SCALES:
        c = clos["scales"][sc]
        f = c["H2_finite_remainder"]
        h["scales"][sc] = {
            "H2_BN_upgraded_M1_eps1": f["upgraded_M1_eps1"]["H2_BN"], "H2_Catani_upgraded_M1_eps1": f["upgraded_M1_eps1"]["H2_Catani"],
            "H2_BN_legacy_inputs_json": f["legacy_inputs_json"]["H2_BN"], "H2_Catani_legacy_inputs_json": f["legacy_inputs_json"]["H2_Catani"],
            "central_shift_BN_over_gate_B": f["central_shift_upgraded_minus_legacy"]["BN_over_gate_B"],
            "M2_bare_443_eps0": c["M2_bare_443_eps0"]["value"],
            "u_A_baseline_over_gate_B": f["budget_A_upgraded_M1_eps1"]["total_baseline_over_gate_B"],
            "u_A_with_binary64_floor_over_gate_B": f["budget_A_upgraded_M1_eps1"]["total_with_binary64_floor_over_gate_B"],
            "u_B_legacy_over_gate_B": f["budget_B_legacy_inputs_json"]["total_over_gate_B"],
            "worst_pole_residual_over_gate_B": rat(max(max(dec(c["poles"][str(k)]["abs_residual_Catani_over_gate_B"]), dec(c["poles"][str(k)]["abs_residual_BN_over_gate_B"])) for k in (-4, -3, -2, -1))),
        }
    if "rge_mu2=1_to_mu=mt" in clos:
        h["rge_rel_mismatch_legacy"] = clos["rge_mu2=1_to_mu=mt"]["legacy_inputs_json"]["rel_mismatch"]
        h["rge_rel_mismatch_upgraded"] = clos["rge_mu2=1_to_mu=mt"]["upgraded_M1_eps1"]["rel_mismatch"]
    return h


# ============================================================================================ live assembly (repository)
class Reader:
    def __init__(self, repo):
        self.repo = Path(repo)
        self.files = {}
        self.manifests = {}

    def raw(self, rel):
        b = (self.repo / rel).read_bytes()
        self.files[rel] = sha(b)
        return b

    def js(self, rel):
        b = self.raw(rel)
        if rel.endswith(".gz"):
            b = gzip.decompress(b)
        return json.loads(b.decode("utf-8"), parse_float=Decimal)

    def manifest(self, pkg):
        if pkg in self.manifests:
            return
        mf = self.repo / pkg / "MANIFEST.sha256"
        if not mf.is_file():
            self.manifests[pkg] = None
            return
        n = 0
        for line in mf.read_text(encoding="utf-8").splitlines():
            if not line.strip():
                continue
            h, fn = line.split(None, 1)
            fn = fn.strip()
            fn = fn[2:] if fn.startswith("./") else fn
            got = sha((self.repo / pkg / fn).read_bytes())
            if got != h:
                raise RuntimeError(f"MANIFEST.sha256 mismatch in {pkg}/{fn}")
            n += 1
        self.manifests[pkg] = {"manifest_sha256": sha(mf.read_bytes()), "files_verified": n}


def pre(v):
    if isinstance(v, Decimal):
        return v
    if isinstance(v, (int, float)):
        return dec(v)
    if isinstance(v, str):
        return D0 if ("analytic" in v or v.strip() == "0") else Decimal(v.strip())
    if isinstance(v, list):
        return dec(v[0])
    if isinstance(v, dict):
        return dec(v.get("re", D0))
    raise ValueError(repr(v))


def cmag(v):
    if isinstance(v, list) and len(v) >= 2:
        return (dec(v[0]) ** 2 + dec(v[1]) ** 2).sqrt()
    if isinstance(v, dict):
        return (dec(v.get("re", D0)) ** 2 + dec(v.get("im", D0)) ** 2).sqrt()
    return abs(pre(v))


def hyp(a, b):
    return (a * a + b * b).sqrt()


def zd():
    return {k: D0 for k in ORDERS}


def assemble(repo, env, keys=None):
    """re-read all 443 gg n_l^1 graphs from the public packages (adapted from the independent review engine)"""
    R = Reader(repo)
    if keys is None:
        items = [json.loads(l) for l in (Path(repo) / "dashboard/remaining/gg-two_loop_born-1-items.jsonl").read_text(encoding="utf-8").splitlines() if l.strip()]
        keys = {(it["graph_id"], it.get("cell", CELL)): {"name": it["name"], "family": it["family"]} for it in items}
    by_name = {v["name"]: k for k, v in keys.items()}
    cands = {}

    def add(sid, prio, pkg, vals, u, role="graph"):
        key = (sid, CELL)
        if key not in keys:
            raise RuntimeError(f"record {sid} from {pkg} is not a {CELL} key")
        cands.setdefault(key, []).append({"prio": prio, "pkg": pkg, "vals": vals, "u": u, "role": role})

    # n_l n_h 50-graph group (one published sum; anchor carries it)
    mp = R.js("benchmarks/two-loop-gg-mixed-parents.json")
    mgg = R.js("benchmarks/two-loop-complete-mixed-gg.json")
    arch = [p for p in mgg["points"] if p["point"] == "archived"][0]
    pl, alt5, sb = arch["per_light"], arch["alternate_renormalization_scale"]["five_flavour_spin_sum"], arch["per_light_scalar_bounds"]
    b_mt, b_mu1, u_mt = zd(), zd(), zd()
    b_mt[-1], b_mt[0] = pre(pl["bare_single"]), pre(pl["bare_finite"])
    b_mu1[-1], b_mu1[0] = pre(alt5["bare_single"]) / 5, pre(alt5["bare_finite"]) / 5
    u_mt[-1], u_mt[0] = dec(sb["bare_single"]), dec(sb["bare_finite"])
    u_mu1 = transport_u(u_mt, 2 * (D1 / env.m2).ln())
    pids = [p["id"] for p in mp["parents"]]
    assert len(pids) == 50
    for i, sid in enumerate(pids):
        if i == 0:
            add(sid, 10, "benchmarks/two-loop-complete-mixed-gg.json", {"exp|mu=mt": b_mt, "exp|mu2=1": b_mu1}, {"exp|mu=mt": u_mt, "exp|mu2=1": u_mu1}, "nl_nh_50graph_group_sum_anchor")
        else:
            add(sid, 10, "benchmarks/two-loop-complete-mixed-gg.json", {s: zd() for s in SCALES}, {s: zd() for s in SCALES}, "nl_nh_50graph_group_member_in_anchor_sum")
    # factorized top current 101 (D0955 31-graph pooled stability diagnostic booked once)
    pkg = "benchmarks/gg-factorized-top-current"
    R.manifest(pkg)
    summ = R.js(f"{pkg}/summary.json")
    prod = R.js(f"{pkg}/fixtures/production.json.gz")
    u101 = summ["membership"]["unique101_ids"]
    anchor = summ["membership"]["new31_ids"][0]
    assert keys[(anchor, CELL)]["name"] == "D0955"

    def fac(cfg):
        out = {}
        for sec in (prod["runs"][cfg]["graphs"], prod["prior"][cfg]["factorized"], prod["prior"][cfg]["short"]):
            for sid, ent in sec.items():
                if sid not in out:
                    raw = {k: dec(ent["complex_raw"][i][0]) * 2 for i, k in enumerate(ORDERS)}
                    out[sid] = transport(raw, 2 * env.gamma_e)
        return out
    fmt_, fmu = fac("archived"), fac("archived_mu1")

    def stab(cfg):
        st = summ["configurations"][cfg]["stability_new31"]["exp"]
        sti = summ["configurations"][cfg]["stability_2Im_new31"]["exp"]
        ek = ("subtotal_sum_of_absolute_variations", "N52_lambda6_minus_N44_production_abs")
        out = {}
        for i, k in enumerate(ORDERS):
            vs = [dec(st[q][i]) for q in ek if q in st and len(st[q]) > i and st[q][i] is not None]
            vs += [dec(sti[q][i]) for q in ek if q in sti and len(sti[q]) > i and sti[q][i] is not None]
            out[k] = max(vs) if vs else D0
        return out
    ud_mt, ud_mu = stab("archived"), stab("archived_mu1")
    for sid in u101:
        a = sid == anchor
        add(sid, 10, pkg, {"exp|mu=mt": fmt_[sid], "exp|mu2=1": fmu[sid]},
            {"exp|mu=mt": ud_mt if a else zd(), "exp|mu2=1": ud_mu if a else zd()},
            "D0955_31graph_pooled_diagnostic_booked_once" if a else "graph")
    # massless 72
    pkg = "benchmarks/gg-light-massless72"
    R.manifest(pkg)
    for _, g in R.js(f"{pkg}/fixtures/values.json.gz")["graphs"].items():
        vals, umap = {}, {}
        for src, dst in (("beam|mu2=1|exp", "exp|mu2=1"), ("beam|mu=mt|exp", "exp|mu=mt")):
            ch = g["charts"][src]
            scl = max(cmag(e[:2]) for e in ch.values())
            fl = Decimal("4.1e-15") * scl
            v, u = {}, {}
            for k in ORDERS:
                e = ch[str(k)]
                v[k] = dec(e[0])
                mg, di = cmag(e[:2]), dec(e[2])
                u[k] = D0 if (k == -4 and mg == 0 and di == 0) else max(3 * di, fl, mg if scl < Decimal("1e-18") else D0)
            vals[dst], umap[dst] = v, u
        add(g["stable_id"], 10, pkg, vals, umap)
    # three-point 26
    pkg = "benchmarks/gg-light-bubble-three-point26"
    R.manifest(pkg)
    idm = {x["name"]: x["native_id"] for x in R.js(f"{pkg}/fixtures/census.json")["released"]}
    for nm, g in R.js(f"{pkg}/fixtures/values.json.gz")["graphs"].items():
        vals, umap = {}, {}
        for src, dst in (("exp_mu2=1", "exp|mu2=1"), ("exp_mu=mt", "exp|mu=mt")):
            tot = g["charts"][src]["total"]
            v, ui, mags, l1 = zd(), zd(), {}, []
            for k in (-3, -2, -1, 0):
                e = tot[str(k)]
                re_, im_ = dec(e[0]), dec(e[1])
                v[k] = re_
                mags[k] = hyp(re_, im_)
                l1.append(abs(re_) + abs(im_))
                ui[k] = hyp(dec(e[2]), dec(e[3]))
            fl = Decimal("4e-9") * max(l1)
            vals[dst] = v
            umap[dst] = {k: (D0 if k == -4 else max(ui[k], fl if (k >= -2 or mags[k] > Decimal("1e-18")) else D0)) for k in ORDERS}
        add(idm[nm], 10, pkg, vals, umap)
    # topside six
    pkg = "benchmarks/qqbar-topside-three-gluon-six"
    R.manifest(pkg)
    ga = R.js(f"{pkg}/results.json")["graphs"]["gg"]["archived500"]
    for gk in ga["raw_mu2=1"].keys():
        sid = gk.split()[1]
        re_ = ga["raw_mu2=1"][gk]
        gs = max(abs(dec(x)) for v in re_["total"].values() if isinstance(v, list) for x in v[:2])
        fl = dec(re_["precision_rel_to_graph_scale"]["total"]) * gs
        vals, umap = {}, {}
        for src, dst in (("exp_mu2=1", "exp|mu2=1"), ("exp_mu=mt", "exp|mu=mt")):
            e = ga[src][gk]
            v, u = zd(), zd()
            for k in (-3, -2, -1, 0):
                v[k] = pre(e["total"][str(k)])
                vu = e["internal_allowance"]["total"].get(str(k), [D0, D0])
                ui = hyp(dec(vu[0]), dec(vu[1])) if isinstance(vu, list) else dec(vu)
                u[k] = D0 if k in (-4, -3) else max(ui, fl)
            vals[dst], umap[dst] = v, u
        add(sid, 10, pkg, vals, umap)
    # bubble boxes stage 1 (prior)
    pkg = "benchmarks/bubble-insertions-massive-boxes-stage1"
    R.manifest(pkg)
    for _, g in R.js(f"{pkg}/results.json")["graphs"].items():
        if g.get("cell") != CELL or "total" not in g.get("parts_released", []):
            continue
        vals, umap = {}, {}
        for src, dst in (("exp_mu2=1", "exp|mu2=1"), ("exp_mu=mt", "exp|mu=mt")):
            tot = g["values"]["archived500"][src]["full"]["total"]
            v, u = zd(), zd()
            for k in (-3, -2, -1, 0):
                if str(k) in tot:
                    e = tot[str(k)]
                    v[k], u[k] = dec(e[0]), max(dec(e[2]), dec(e[3]))
            vals[dst], umap[dst] = v, u
        add(g["graph_id"], 10, pkg, vals, umap)
    # WP3 stage 2
    pkg = "benchmarks/bubble-wp3-stage2-soft-fivepoint"
    R.manifest(pkg)
    for g in R.js(f"{pkg}/results.json")["graphs"]:
        if g.get("cell") != CELL:
            continue
        vals, umap = {}, {}
        for src, dst in (("exp|mu^2=1GeV^2", "exp|mu2=1"), ("exp|mu=m_t", "exp|mu=mt")):
            ch = g["values_supported"]["archived500"][src]
            v, u = zd(), zd()
            for cn, cv in ch.items():
                if cn == "full":
                    continue
                for k in (-3, -2, -1, 0):
                    e = cv["total"][str(k)]
                    v[k] += dec(e[0])
                    u[k] += dec(e[2])
            vals[dst], umap[dst] = v, u
        add(g["stable_id"], 10, pkg, vals, umap)
    # WP4 crossline
    pkg = "benchmarks/gg-crossline-bubbles-wp4"
    R.manifest(pkg)
    gm_ = R.js(f"{pkg}/fixtures/graphs.json")
    gv_ = R.js(f"{pkg}/fixtures/values.json")
    for gm in gm_["graphs"]:
        if gm.get("cell") != CELL:
            continue
        ur = dec(gm["u_quoted"])
        gv = gv_["graphs"][gm["graph"]]["archived"]
        vals, umap = {}, {}
        for src, dst in (("archived|mu2=1|exp", "exp|mu2=1"), ("archived|mu=mt|exp", "exp|mu=mt")):
            gg_ = gv[src]["graph"]
            v, mags, l1 = zd(), zd(), []
            for i, k in enumerate(gg_["orders"]):
                if k in ORDERS:
                    re_, im_ = dec(gg_["two_re"][i]), dec(gg_["two_im"][i])
                    v[k] = re_
                    mags[k] = hyp(re_, im_)
                    l1.append(abs(re_) + abs(im_))
            uc = ur * max(l1)
            vals[dst] = v
            umap[dst] = {k: (D0 if k == -4 or (k == -3 and mags[k] < Decimal("1e-18")) else uc) for k in ORDERS}
        add(gm["graph_id"], 10, pkg, vals, umap)
    # WP5 batches
    for pn in ("gg-wp5-box-batch1-one-ggg", "gg-wp5-box-batch1-two-ggg", "gg-wp5-box-batch2", "gg-wp5-third-order-9hosts"):
        pkg = f"benchmarks/{pn}"
        R.manifest(pkg)
        for _, ge in R.js(f"{pkg}/fixtures/release-values.json.gz")["graph_events"].items():
            if ge.get("event") != "archived" or ge.get("bubble") != "light-quark loop":
                continue
            vals, umap = {}, {}
            for src, dst in (("archived|mu2=1|exp", "exp|mu2=1"), ("archived|mu=mt|exp", "exp|mu=mt")):
                cg = ge["charts"][src]["graph"]
                vals[dst] = {k: pre(cg["value"][str(k)]) for k in ORDERS}
                umap[dst] = {k: dec(cg["u_abs"][str(k)]) for k in ORDERS}
            add(ge["graph_id"], 10, pkg, vals, umap)
    pkg = "benchmarks/gg-wp5-withheld-10-graphs"
    R.manifest(pkg)
    for key_, ge in R.js(f"{pkg}/fixtures/release-values.json.gz")["graphs"].items():
        if not key_.endswith(f"|{CELL}"):
            continue
        vals, umap = {}, {}
        for src, dst in (("archived|mu2=1|exp", "exp|mu2=1"), ("archived|mu=mt|exp", "exp|mu=mt")):
            cg = ge["charts"][src]["graph"]
            vals[dst] = {k: pre(cg["value"][str(k)]) for k in ORDERS}
            umap[dst] = {k: dec(cg["u_abs"][str(k)]) for k in ORDERS}
        add(key_.split("|")[0], 10, pkg, vals, umap)
    # WP6 pentagons
    for pn in ("gg-wp6-pentagons-batchA", "gg-wp6-pentagons-batchB"):
        pkg = f"benchmarks/{pn}"
        R.manifest(pkg)
        for g in R.js(f"{pkg}/results.json")["graphs"]:
            if g.get("cell") != CELL:
                continue
            vals, umap = {}, {}
            for src, dst in (("archived|mu2=1|exp", "exp|mu2=1"), ("archived|mu=mt|exp", "exp|mu=mt")):
                cg = g["charts"][src]["graph"]
                vb = cg.get("value_30d", cg["value"])
                vals[dst] = {k: pre(vb[str(k)]) for k in ORDERS}
                umap[dst] = {k: dec(cg["u_abs"][str(k)]) for k in ORDERS}
            add(g["stable_id"], 10, pkg, vals, umap)
    # M292 batches A and C
    pkg = "benchmarks/m292c53ee32-b46-batchA-T2"
    R.manifest(pkg)
    for _, g in R.js(f"{pkg}/fixtures/release-values.json.gz")["graphs"].items():
        if g.get("cell") != CELL:
            continue
        vb = g.get("values_GeV-2") or g.get("values") or g.get("released_values_GeV-2")
        vals, umap = {}, {}
        for src, dst in (("exp|mu^2=1GeV^2", "exp|mu2=1"), ("exp|mu=m_t", "exp|mu=mt")):
            vals[dst] = {k: dec(vb[src][str(k)][0]) for k in ORDERS}
            umap[dst] = {k: dec(vb[src][str(k)][2]) for k in ORDERS}
        add(g["stable_id"], 10, pkg, vals, umap)
    pkg = "benchmarks/m292c53ee32-b46-batchC"
    R.manifest(pkg)
    for fp in sorted((Path(repo) / pkg / "fixtures/graphs" / CELL).iterdir()):
        g = R.js(str(fp.relative_to(Path(repo))))
        if g["graph"].get("cell", CELL) != CELL:
            continue
        vb = g["released_values_GeV-2"]
        vals, umap = {}, {}
        for src, dst in (("exp|mu^2=1GeV^2", "exp|mu2=1"), ("exp|mu=m_t", "exp|mu=mt")):
            vals[dst] = {k: dec(vb[src][str(k)][0]) for k in ORDERS}
            umap[dst] = {k: dec(vb[src][str(k)][2]) for k in ORDERS}
        add(g["graph"]["stable_id"], 10, pkg, vals, umap)
    # Mcd5435b3bd 16
    pkg = "benchmarks/mcd5435b3bd-16-gg-nl1"
    R.manifest(pkg)
    gv = R.js(f"{pkg}/fixtures/values.json")
    ub = {g["stable_id"]: g["primary_bound_GeV-2"] for g in R.js(f"{pkg}/results.json")["graphs"]}
    for g in (gv["graphs"].values() if isinstance(gv["graphs"], dict) else gv["graphs"]):
        if g.get("cell") != CELL:
            continue
        b = ub[g["stable_id"]]
        vals, umap = {}, {}
        for src, dst in (("exp|mu^2=1GeV^2", "exp|mu2=1"), ("exp|mu=m_t", "exp|mu=mt")):
            vals[dst] = {k: dec(g["values_GeV-2"][src][str(k)]["value"]) for k in ORDERS}
            umap[dst] = {k: dec(b[src][str(k)] if src in b else b[str(k)]) for k in ORDERS}
        add(g["stable_id"], 10, pkg, vals, umap)
    # Md5b063bf99: D0943/D0945 and D0949/D0951 (errata v2, exact 1/m_t^2) and D0937 = D0939
    md5b = []
    for pkg, comp_v, comp_s in (("benchmarks/md5b063bf99-d0943-d0945", "value_2ImS_GeV-2", "second_component_minus2ReS_GeV-2"),
                                ("benchmarks/md5b063bf99-d0949-d0951", "value_2ImS_GeV-2", "second_component_minus2ReS_GeV-2"),
                                ("benchmarks/md5b063bf99-d0937-d0939", "value_2ImF", "second_minus2ReF")):
        R.manifest(pkg)
        for g in R.js(f"{pkg}/results.json")["graphs"]:
            assert g["cell"] == CELL
            vals, umap = {}, {}
            for src, dst in (("exp|mu^2=1GeV^2", "exp|mu2=1"), ("exp|mu=m_t", "exp|mu=mt")):
                a, b = g["values_GeV-2"][src][comp_v], g["values_GeV-2"][src][comp_s]

                def uo(e):
                    return dec(e["u_abs"]) if "u_abs" in e else dec(e["bound"])
                vals[dst] = {k: dec(a[str(k)]["value"]) for k in ORDERS}
                umap[dst] = {k: max(uo(a[str(k)]), uo(b[str(k)])) for k in ORDERS}
            add(g["stable_id"], 10, pkg, vals, umap, "md5b063bf99_exact_1_over_binary64_mt_squared")
            md5b.append(g["stable_id"])
    # T1 packages
    pkg = "benchmarks/t1-family-born-values"
    R.manifest(pkg)
    for row in R.js(f"{pkg}/fixtures/release-table.json")["graphs"]:
        if row.get("cell") != CELL:
            continue
        v = R.js(f"{pkg}/{row['fixture']}")["values_GeV-2"]
        add(row["stable_id"], 10, pkg,
            {"exp|mu=mt": {k: dec(v["mu=m_t"]["exp"][str(k)]) for k in ORDERS}, "exp|mu2=1": {k: dec(v["mu^2=1GeV^2"]["exp"][str(k)]) for k in ORDERS}},
            {"exp|mu=mt": {k: dec(v["mu=m_t"]["uncertainty_exp"][str(k)]) for k in ORDERS}, "exp|mu2=1": {k: dec(v["mu^2=1GeV^2"]["uncertainty_exp"][str(k)]) for k in ORDERS}})
    for pn in ("t1-direct-chart-s251-s255", "t1-direct-chart-s253", "t1-direct-chart-s255-final5"):
        pkg = f"benchmarks/{pn}"
        R.manifest(pkg)
        for fp in sorted((Path(repo) / pkg / "fixtures/graphs").rglob("*.json*")):
            g = R.js(str(fp.relative_to(Path(repo))))
            if g["graph"].get("cell") != CELL:
                continue
            v = g["released_values_GeV-2"]
            add(g["graph"]["stable_id"], 10, pkg,
                {"exp|mu=mt": {k: dec(v["mu=m_t"]["exp"][str(k)]) for k in ORDERS}, "exp|mu2=1": {k: dec(v["mu^2=1GeV^2"]["exp"][str(k)]) for k in ORDERS}},
                {"exp|mu=mt": {k: dec(v["mu=m_t"]["exp_uncertainty"][str(k)]) for k in ORDERS}, "exp|mu2=1": {k: dec(v["mu^2=1GeV^2"]["exp_uncertainty"][str(k)]) for k in ORDERS}})
    # proven scaleless 4 and exact colour zeros
    R.raw("benchmarks/two-loop-gg-full-family-inventory.json")
    for nm in ("D0839", "D0840", "D0841", "D0842"):
        add(by_name[nm][0], 10, "benchmarks/two-loop-gg-full-family-inventory.json", {s: zd() for s in SCALES}, {s: zd() for s in SCALES}, "scaleless_exact_zero")
    pkg = "benchmarks/gg-exact-colour-zero-graphs"
    R.manifest(pkg)
    for g in R.js(f"{pkg}/graphs.json")["graphs"]:
        if g.get("cell") == CELL and (g["id"], CELL) in keys:
            add(g["id"], 10, pkg, {s: zd() for s in SCALES}, {s: zd() for s in SCALES}, "exact_colour_zero")
    # precision upgrades (priority = order of publication)
    pkg = "benchmarks/gg-topside6-wp5-top6-precision-upgrade"
    R.manifest(pkg)
    for g in R.js(f"{pkg}/results.json")["graphs"]:
        if g.get("cell") != CELL:
            continue
        cm = (("exp_mu2=1", "exp|mu2=1"), ("exp_mu=mt", "exp|mu=mt")) if "closure" in g else (("exp|mu2=1", "exp|mu2=1"), ("exp|mu=mt", "exp|mu=mt"))
        vals, umap = {}, {}
        for src, dst in cm:
            o = g["events"]["archived500"]["charts"][src]["total"]["orders"]
            vals[dst] = {k: dec(o[str(k)]["value_30d"][0]) for k in ORDERS}
            umap[dst] = {k: dec(o[str(k)]["u_abs"]) for k in ORDERS}
        add(g["stable_id"], 20, pkg, vals, umap)
    pkg = "benchmarks/wp3-soft-fivepoint-amflow-upgrade"
    R.manifest(pkg)
    for g in R.js(f"{pkg}/results.json")["graphs"]:
        if g.get("cell") != CELL:
            continue
        vals, umap = {}, {}
        for src, dst in (("exp|mu^2=1GeV^2", "exp|mu2=1"), ("exp|mu=m_t", "exp|mu=mt")):
            det = g["detailed"]["archived500"][src]["full"]["total"]
            full = g["full_colour_sum"]["archived500"][src]["total"]
            vs = g["values_supported"]["archived500"][src]
            v, u = zd(), zd()
            for k in (-3, -2, -1, 0):
                v[k] = dec(det["value_30d"][str(k)][0])
                u[k] = max(sum((dec(cv["total"][str(k)][2]) for cn, cv in vs.items() if cn != "full"), D0), dec(full[str(k)][2]))
            vals[dst], umap[dst] = v, u
        add(g["stable_id"], 20, pkg, vals, umap)
    for pn in ("gg-wp6-14hosts-amflow-upgrade", "gg-wp4-top5-precision-upgrade", "gg-wp5-8hosts-precision-upgrade", "gg-wp5-x9e7ebc6e72-3hosts"):
        pkg = f"benchmarks/{pn}"
        R.manifest(pkg)
        for g in R.js(f"{pkg}/results.json")["graphs"]:
            if g.get("cell") != CELL:
                continue
            pr = 10 if (pn == "gg-wp5-x9e7ebc6e72-3hosts" and g.get("package_role") != "precision_upgrade") else 20
            vals, umap = {}, {}
            for src, dst in (("archived|mu2=1|exp", "exp|mu2=1"), ("archived|mu=mt|exp", "exp|mu=mt")):
                cg = g["charts"][src]["graph"]
                vb = cg.get("value_30d", cg["value"])
                vals[dst] = {k: pre(vb[str(k)]) for k in ORDERS}
                umap[dst] = {k: dec(cg["u_abs"][str(k)]) for k in ORDERS}
            add(g["stable_id"], pr, pkg, vals, umap)
    pkg = "benchmarks/bubble-wp3-d0431-d0432-long-total"
    R.manifest(pkg)
    for _, g in R.js(f"{pkg}/fixtures/release-values.json.gz")["graphs"].items():
        if g.get("cell") != CELL:
            continue
        vals, umap = {}, {}
        for src, dst in (("exp_mu2=1", "exp|mu2=1"), ("exp_mu=mt", "exp|mu=mt")):
            ft = g["values"]["archived500"][src]["full"]["total"]
            v, u = zd(), zd()
            for k in (-3, -2, -1, 0):
                e = ft[str(k)]
                v[k] = dec(e["re"])
                uv_ = D0
                for q in ("allowance_supported", "allowance_released", "allowance_total", "allowance"):
                    if q in e:
                        uv_ = max(dec(e[q][0]), dec(e[q][1])) if isinstance(e[q], list) else dec(e[q])
                        break
                u[k] = uv_
            vals[dst], umap[dst] = v, u
        add(g["stable_id"], 20, pkg, vals, umap)
    for prio, pkg in ((30, "benchmarks/gg-threepoint26-wp5-next7-precision-upgrade"), (40, "benchmarks/gg-wp4-rem19-d0431-d0432-precision-upgrade")):
        R.manifest(pkg)
        for g in R.js(f"{pkg}/results.json")["graphs"]:
            if g.get("cell") != CELL:
                continue
            chs = g["events"]["archived500"]["charts"]
            cm = (("exp_mu2=1", "exp|mu2=1"), ("exp_mu=mt", "exp|mu=mt")) if "exp_mu2=1" in chs else (("exp|mu2=1", "exp|mu2=1"), ("exp|mu=mt", "exp|mu=mt"))
            vals, umap = {}, {}
            for src, dst in cm:
                blk = chs[src]["full"]["total"] if "full" in chs[src] else chs[src]["total"]
                o = blk["orders"]
                vals[dst] = {k: dec(o[str(k)]["value_30d"][0]) for k in ORDERS}
                umap[dst] = {k: dec(o[str(k)]["u_abs"]) for k in ORDERS}
            add(g["stable_id"], prio, pkg, vals, umap)
    pkg = "benchmarks/mcd5435b3bd-amflow-precision-upgrade"
    R.manifest(pkg)
    for g in R.js(f"{pkg}/results.json")["graphs"]:
        if g.get("cell") != CELL:
            continue
        vals, umap = {}, {}
        for src, dst in (("exp|mu^2=1GeV^2", "exp|mu2=1"), ("exp|mu=m_t", "exp|mu=mt")):
            vals[dst] = {k: dec(g["values_GeV-2"][src][str(k)]) for k in ORDERS}
            umap[dst] = {k: dec(g["u_abs_GeV-2"][src][str(k)]) for k in ORDERS}
        add(g["stable_id"], 50, pkg, vals, umap)
    for prio, pkg in ((60, "benchmarks/gg-wp5-final15-amflow-upgrade"), (70, "benchmarks/gg-wp5-top6-next7-13hosts-remediation")):
        R.manifest(pkg)
        for g in R.js(f"{pkg}/results.json")["graphs"]:
            if g.get("cell") != CELL or g.get("event") not in ("archived", "archived500"):
                continue
            vals, umap = {}, {}
            for src in ("exp|mu2=1", "exp|mu=mt"):
                o = g["charts"][src]["total"]["orders"]
                vals[src] = {k: dec(o[str(k)]["value_30d"][0]) for k in ORDERS}
                umap[src] = {k: dec(o[str(k)]["u_abs"]) for k in ORDERS}
            add(g["stable_id"], prio, pkg, vals, umap)
    pkg = "benchmarks/gg-bubble-boxes-stage1-14hosts-upgrade"
    R.manifest(pkg)
    for g in R.js(f"{pkg}/results.json")["graphs"].values():
        if g.get("cell") != CELL:
            continue
        vals, umap = {}, {}
        for src, dst in (("exp_mu2=1", "exp|mu2=1"), ("exp_mu=mt", "exp|mu=mt")):
            tot = g["values"]["archived500"][src]["full"]["total"]
            v, u = zd(), zd()
            for k in (-3, -2, -1, 0):
                v[k], u[k] = dec(tot[str(k)]["value_30d"][0]), dec(tot[str(k)]["u_abs_35d"])
            vals[dst], umap[dst] = v, u
        add(g["stable_id"], 80, pkg, vals, umap)
    # selection: highest priority; equal top priority must agree (no ambiguity)
    rows, superseded, ties = [], 0, 0
    missing = sorted(set(keys) - set(cands))
    for key in sorted(keys, key=lambda key_: keys[key_]["name"] + key_[0]):
        if key not in cands:
            continue
        lst = cands[key]
        mp_ = max(r["prio"] for r in lst)
        top = [r for r in lst if r["prio"] == mp_]
        if len(top) > 1:
            # equal priority (two releases of the same graph): smaller u(eps^0, mu^2 = 1 GeV^2) wins, then package name;
            # the tied records must agree within their combined uncertainty (+ 1e-30 GeV^-2) on every order and scale
            top.sort(key=lambda x: (x["u"]["exp|mu2=1"][0], x["pkg"]))
            ties += 1
            for x in top[1:]:
                for sc in SCALES:
                    for k in ORDERS:
                        if abs(x["vals"][sc][k] - top[0]["vals"][sc][k]) > x["u"][sc][k] + top[0]["u"][sc][k] + Decimal("1e-30"):
                            raise RuntimeError(f"tied records disagree for {key} ({x['pkg']} vs {top[0]['pkg']}, {sc}, eps^{k})")
        superseded += len(lst) - 1
        r = top[0]
        rows.append({"name": keys[key]["name"], "stable_id": key[0], "cell": key[1], "family": keys[key]["family"],
                     "source": r["pkg"], "role": r["role"],
                     "superseded_sources": sorted({x["pkg"] for x in lst if x is not r}),
                     "v": {sc: [[fmt(r["vals"][sc][k]), fmt(r["u"][sc][k])] for k in ORDERS] for sc in SCALES}})
    return {"rows": rows, "missing": missing, "superseded_records": superseded, "equal_priority_ties": ties, "files": R.files,
            "manifests": {k: v for k, v in R.manifests.items() if v is not None},
            "packages_without_manifest": sorted(k for k, v in R.manifests.items() if v is None), "md5b": md5b}


def one_loop_snapshot(repo):
    """the one-loop inputs read by the closure (values verbatim as Decimal strings)"""
    R = Reader(repo)
    inp = R.js("benchmarks/renormalization/gg-heavy-mass-insertion/inputs.json")
    mgg = R.js("benchmarks/two-loop-complete-mixed-gg.json")
    gold = R.js("benchmarks/renormalization/gg-gauge-one-loop-golden.json")
    pk = inp["packets"]["archived_500gev"]
    full = pk["full"]["result"]
    arch = [p for p in mgg["points"] if p["point"] == "archived"][0]["per_light"]
    s = lambda x: str(x)
    snap = {
        "momenta_GeV": [[s(x) for x in row] for row in pk["light"]["momenta"]],
        "full_bare_interference_exp_mu_mt": {str(k): [s(v["re"]), s(v["im"])] for k, v in zip(full["epsilon_powers"], full["bare_interference"])},
        "full_master_abs_error": [s(x) for x in full["master_abs_error"]],
        "light_quark_loop_bare_interference_exp_mu2_1": {str(k): [s(v["re"]), s(v["im"])] for k, v in zip([-2, -1, 0, 1, 2], pk["light"]["gg"]["light_quark_loop"]["bare_interference"])},
        "heavy_one_loop_mu_mt": {"0": [s(arch["heavy_one_loop_finite"]["re"]), s(arch["heavy_one_loop_finite"]["im"])],
                                 "1": [s(arch["heavy_one_loop_epsilon_one"]["re"]), s(arch["heavy_one_loop_epsilon_one"]["im"])]},
        "golden_gauge_scaled_by_2BB": {r["scale"]: {str(e["power"]): [s(e["re"]), s(e["im"])] for e in r["gauge_scaled_by_2BB"]}
                                       for r in gold["results"] if r["event"] == "archived"},
    }
    return snap, R.files


# ============================================================================================ checks
class Out:
    def __init__(self):
        self.results = []

    def add(self, name, ok, detail=""):
        self.results.append({"check": name, "pass": bool(ok), "detail": detail})
        return ok

    def ok(self):
        return all(r["pass"] for r in self.results)

    def failed(self):
        return [r["check"] for r in self.results if not r["pass"]]


def load(here):
    files = {f: (here / f).read_bytes() for f in FILES}
    return files


def check_manifest(files, man, o):
    lines = [l for l in man.decode().splitlines() if l.strip()]
    listed = {}
    for l in lines:
        h, fn = l.split(None, 1)
        listed[fn.strip()] = h
    ok = set(listed) == set(FILES) and all(sha(files[f]) == listed[f] for f in FILES)
    o.add("manifest", ok, f"{len(listed)} files listed, sha256 {'match' if ok else 'MISMATCH'}")


CERTIFIED_PINS = {
    "closure_and_H2_producer_opJJ_v1": ("ca1506b8a65017dcc26c57190dac1e2fb283f91280d743ff5c5cf7c894ba1cd4", None),
    "closure_and_H2_review_neon_v38": ("2492e92b9b8d73ecc7022884d68569e4401df231e19012c41eb9ed54d362856a", "cee0614a934ec66113e5e5717e878adf552b33910bb80f82d26fc2470ced360e"),
    "m1_eps1_upgrade_producer_opJJ_v2": ("c51924bb9deb75b24857324595528f9a6cba3810e96043163689e07524b613a0", None),
    "m1_eps1_upgrade_review_astra_v33": ("d7de584b8c887101e056c9ec80146a0e51016011556dc0a91195876c78c81404", "f5643bb9ac84d634bc8cc63e9335f8e6dac5ade6e2b4e4c004982847a1cfc1ec"),
}
BASE_COMMIT = "bdcc0db053ada5532ddfd99e667ec2aeeace93b6"


def check_pins(res, o):
    ci = res["certified_inputs"]
    ok = all(ci[k]["file_sha256"] == f and (c is None or ci[k]["content_sha256"] == c) for k, (f, c) in CERTIFIED_PINS.items())
    ok = ok and res["metadata"]["repository_base"] == BASE_COMMIT and ci["base_release_record_content_sha256"] == "59fa7062af8448df0b2014665538b674ee637c87b425ecacb54918eb7079c19b"
    o.add("pins", ok, f"{len(CERTIFIED_PINS)} certified records (file + content sha256) and base commit {BASE_COMMIT[:12]}")


def check_metadata(res, o):
    m = res["metadata"]
    ok = (m["package_type"] == "channel_closure_and_finite_remainder" and m["new_graphs"] == 0 and m["cell"] == CELL
          and m["graphs_total"] == N_GRAPHS and m["event"].startswith("archived500") and m["decision"] == "release-with-label")
    o.add("metadata", ok, "new_graphs = 0, 443 graphs, archived500 only, release-with-label")


def check_ledger(res, o):
    rows = res["ledger"]["graphs"]
    keys = [(r["stable_id"], r["cell"]) for r in rows]
    dup = len(keys) - len(set(keys))
    cells_ok = all(r["cell"] == CELL for r in rows)
    imputed = sum(1 for r in rows if r.get("imputed"))
    shape = all(set(r["v"]) == set(SCALES) and all(len(r["v"][sc]) == 5 and all(len(e) == 2 for e in r["v"][sc]) for sc in SCALES) for r in rows)
    d0955 = sum(1 for r in rows if r["role"] == "D0955_31graph_pooled_diagnostic_booked_once")
    kd = sha_s("\n".join(sorted(f"{a}|{b}" for a, b in keys)))
    md5b = sorted(r["name"] for r in rows if r["source"].startswith("benchmarks/md5b063bf99-"))
    ok = (len(rows) == N_GRAPHS and dup == 0 and cells_ok and imputed == 0 and shape and d0955 == 1
          and kd == res["ledger"]["key_digest_sha256"] and md5b == ["D0937", "D0939", "D0943", "D0945", "D0949", "D0951"]
          and res["ledger"]["counts"]["graphs"] == N_GRAPHS and res["ledger"]["counts"]["duplicates"] == 0
          and res["ledger"]["counts"]["missing"] == 0 and res["ledger"]["counts"]["imputed"] == 0)
    o.add("ledger", ok, f"{len(rows)}/443 graphs, {dup} duplicates, 0 missing, {imputed} imputed, D0955 booked {d0955}x, key digest {'ok' if kd == res['ledger']['key_digest_sha256'] else 'MISMATCH'}")


BAD_ZERO_RE = re.compile(r'"[+-]?0\.0+e[+-]?\d+"')


def walk_strings(x, path=""):
    if isinstance(x, dict):
        for k, v in x.items():
            yield from walk_strings(v, f"{path}.{k}")
    elif isinstance(x, list):
        for i, v in enumerate(x):
            yield from walk_strings(v, f"{path}[{i}]")
    elif isinstance(x, str):
        yield path, x


def check_formatting(res, raw, o):
    bad_zero = BAD_ZERO_RE.findall(raw.decode())
    trunc = []
    for p, s in walk_strings(res):
        if p.endswith(("harness_value", "_GeV-2")) and re.fullmatch(r"[+-]?\d\.\d{12,}", s):
            trunc.append(p)
    ok = not bad_zero and not trunc
    o.add("formatting", ok, f"{len(bad_zero)} non-canonical zeros, {len(trunc)} exponent-less long GeV^-2 values")


def check_labels(res, readme, o):
    labs = res["required_labels_verbatim"]
    groups = ("neon_v38", "astra_v33_R5", "package")
    ok = all(g in labs and len(labs[g]) > 0 for g in groups)
    ok = ok and sha_s(json.dumps(labs, sort_keys=True)) == res["required_labels_sha256"]
    text = readme.decode()
    missing = [l for g in groups for l in labs.get(g, []) if l not in text]
    need = ["'t Hooft-Veltman", "archived500", "443/443", "Claude Opus 5.5", "GPT 6.3 Astra", "Gemini 4 Neon", "release-with-label",
            "0.4816", "0.4299", "109.20", "D0955", "new_graphs = 0", "python3 -B verify.py"]
    miss2 = [s for s in need if s not in text]
    ok = ok and not missing and not miss2
    o.add("labels", ok, f"{sum(len(labs.get(g, [])) for g in groups)} required labels verbatim in README; missing {missing + miss2}")


def check_privacy(files, extra, o):
    hits = {}
    for f, b in list(files.items()) + list(extra.items()):
        p = private(b)
        if p:
            hits[f] = p
    o.add("privacy", not hits, f"privacy_hits = {len(hits)} {hits if hits else ''}")
    return len(hits)


def close(a, b):
    return a == b


def check_physics(env, tree, res, o):
    ph = res["physics"]
    ok = (tree["ward"] < Decimal("1e-14") and fmt(tree["two_born_sq"].re, 30) == ph["two_born_sq_GeV-2"]
          and fmt(tree["two_born_dm"].re, 30) == ph["two_born_dm_GeV-2"] and fmt(tree["gate_B"], 40) == ph["gate_B_GeV-2"])
    dm2, _ = env.uv2_nl(env.m2)
    gbgs = (Decimal(71) / 6 + 4 * env.pi2 / 3) * (Decimal(4) / 3) * (D1 / D2)
    ok = ok and abs(dm2[0].re - gbgs) < Decimal("1e-75")
    o.add("physics", ok, f"Ward {fmt(tree['ward'], 3)}, 2|B|^2 and gate_B recomputed equal, two-loop on-shell mass n_l term = closed form")


def check_closure(res, clos, o):
    want = res["closure"]
    ok = clos == want
    diffs = []
    if not ok:
        for p, s in walk_strings(clos):
            q = want
            try:
                for part in re.findall(r"\.([^.\[]+)|\[(\d+)\]", p):
                    q = q[part[0]] if part[0] else q[int(part[1])]
            except (KeyError, IndexError, TypeError):
                q = None
            if q != s:
                diffs.append(p)
    ok = ok and res.get("headline") == make_headline(clos)
    o.add("closure_reproduced", ok, "all sums, poles, M2, H2 (both budgets), RGE recomputed equal to results.json" if ok else f"{len(diffs)} differ, e.g. {diffs[:3]}")
    poles_ok = all(clos["scales"][sc]["poles"][str(k)]["pass_lt_1.5e-4_gate_B"] for sc in SCALES for k in (-4, -3, -2, -1))
    worst = max(max(dec(clos["scales"][sc]["poles"][str(k)]["abs_residual_Catani_over_gate_B"]), dec(clos["scales"][sc]["poles"][str(k)]["abs_residual_BN_over_gate_B"])) for sc in SCALES for k in (-4, -3, -2, -1))
    o.add("poles", poles_ok, f"8/8 x 2 (Catani, BN) pole components < 1.5e-4 x gate_B, worst {worst:.3e}")
    if "rge_mu2=1_to_mu=mt" in clos:
        r = clos["rge_mu2=1_to_mu=mt"]
        o.add("rge", r["legacy_inputs_json"]["pass_rel_lt_1e-11"] and r["upgraded_M1_eps1"]["pass_rel_lt_1e-11"],
              f"rel mismatch {r['legacy_inputs_json']['rel_mismatch']} (legacy) / {r['upgraded_M1_eps1']['rel_mismatch']} (upgraded), gate 1e-11")
    b_ok = True
    det = []
    for sc in SCALES:
        h = clos["scales"][sc]["H2_finite_remainder"]
        a, b = h["budget_A_upgraded_M1_eps1"], h["budget_B_legacy_inputs_json"]
        b_ok = b_ok and a["pass_total_with_binary64_floor_lt_0.50_gate_B"] and dec(a["total_baseline_over_gate_B"]) < Decimal("0.43")
        b_ok = b_ok and Decimal("109.1") < dec(b["total_over_gate_B"]) < Decimal("109.3")
        b_ok = b_ok and dec(clos["scales"][sc]["M2_bare_443_eps0"]["u_lin_over_gate_B"]) < Decimal("0.43")
        det.append(f"{sc}: A {a['total_baseline_over_gate_B']} / {a['total_with_binary64_floor_over_gate_B']}, B {b['total_over_gate_B']}")
    o.add("budgets", b_ok, "; ".join(det))


def check_crosscheck(res, clos, o):
    ref = res["crosscheck_references"]
    rv = ref["independent_review_neon_v38_r3"]
    worst_rev, worst_prod = D0, D0
    for sc in SCALES:
        for k in ("-4", "-3", "-2", "-1"):
            worst_rev = max(worst_rev, abs(dec(clos["scales"][sc]["poles"][k]["sum443"]) - dec(rv[sc]["sum443"][k])))
            worst_rev = max(worst_rev, abs(dec(clos["scales"][sc]["poles"][k]["pred_Catani"]) - dec(rv[sc]["pred_Catani"][k])))
            worst_rev = max(worst_rev, abs(dec(clos["scales"][sc]["poles"][k]["pred_BN"]) - dec(rv[sc]["pred_BN"][k])))
        hl = clos["scales"][sc]["H2_finite_remainder"]["legacy_inputs_json"]
        worst_rev = max(worst_rev, abs(dec(clos["scales"][sc]["M2_bare_443_eps0"]["value"]) - dec(rv[sc]["M2_eps0"])))
        worst_rev = max(worst_rev, abs(dec(hl["H2_Catani"]) - dec(rv[sc]["H2_Catani"])), abs(dec(hl["H2_BN"]) - dec(rv[sc]["H2_BN"])))
        pr = ref["producer_opJJ_v1"][sc]
        worst_prod = max(worst_prod, abs(dec(hl["H2_Catani"]) - dec(pr["H2_Catani"])), abs(dec(hl["H2_BN"]) - dec(pr["H2_BN"])),
                         abs(dec(clos["scales"][sc]["M2_bare_443_eps0"]["value"]) - dec(pr["M2_eps0"])))
    gB = dec(clos["gate_B_GeV-2"])
    # central H^(2) shift from the upgraded packet: dH = (2/3)/(16 pi^2) Re sum_j L^j/j! dM1[1-j]. The legacy packet is read as
    # its JSON decimal text here (as in the closure engine); the upgrade review read it as binary64. Both are recomputed:
    # text convention = the closure-engine shift, binary64 convention = the upgrade-review shift (to its printed digits).
    old = res["one_loop_inputs"]["full_bare_interference_exp_mu_mt"]
    new = res["m1_eps1_upgrade"]["packet_exp_mu_mt"]
    lf = D1 / (16 * dec(compute_pi(40)) ** 2)
    shifts_ok, shift_note = True, []
    for sc in SCALES:
        L = -(Decimal("173.3") ** 2).ln() if sc == "exp|mu2=1" else D0
        got = dec(clos["scales"][sc]["H2_finite_remainder"]["central_shift_upgraded_minus_legacy"]["BN_GeV-2"])
        conv = {}
        for mode, cv in (("text", lambda x: Decimal(x)), ("binary64", lambda x: Decimal(float(x)))):
            d = {k: dec(new[k]["value"][0]) - cv(old[k][0]) for k in ("-2", "-1", "0", "1")}
            conv[mode] = 2 * lf / 3 * sum(((L ** j) if j else D1) / Decimal(math.factorial(j)) * d[str(1 - j)] for j in range(4))
        ast = dec(ref["upgrade_review_astra_v33_R3"][sc]["shift_GeV_minus2"])
        shifts_ok = shifts_ok and abs(conv["text"] - got) < Decimal("1e-11") * abs(got) and abs(conv["binary64"] - ast) < Decimal("1e-14") * abs(ast)   # 12-digit print; m_t chart
        shift_note.append(f"{sc}: {got / gB:.4e} (text) vs {ast / gB:.4e} (binary64, upgrade review) x gate_B")
    ok = worst_rev / gB < Decimal("1e-15") and worst_prod / gB < Decimal("3e-7") and shifts_ok
    o.add("crosscheck", ok, f"vs independent review max |diff| {worst_rev / gB:.2e} x gate_B; vs producer {worst_prod / gB:.2e} x gate_B "
          f"(binary64 vs 30-digit wp6 input, documented); upgraded central shift {'; '.join(shift_note)} {'both reproduced' if shifts_ok else 'NOT REPRODUCED'}")


def find_repo(arg_repo):
    cands = [Path(arg_repo)] if arg_repo else [HERE.parent.parent]
    for c in cands:
        if (c / "benchmarks" / "gg-factorized-top-current").is_dir() and (c / "benchmarks" / "renormalization").is_dir():
            return c
    return None


def check_live(res, repo, env, o, inject=None):
    keys = {(r["stable_id"], r["cell"]): {"name": r["name"], "family": r["family"]} for r in res["ledger"]["graphs"]}
    dash = repo / "dashboard/remaining/gg-two_loop_born-1-items.jsonl"
    dash_ok, dash_note = True, "dashboard item list absent (benchmarks-only tree): universe = embedded 443 keys"
    if dash.is_file():
        items = [json.loads(l) for l in dash.read_text(encoding="utf-8").splitlines() if l.strip()]
        dk = {(it["graph_id"], it.get("cell", CELL)) for it in items}
        dash_ok = dk == set(keys) and len(items) == N_GRAPHS
        st = {}
        for it in items:
            st[it["status"]] = st.get(it["status"], 0) + 1
        dash_note = f"dashboard item list = embedded 443 keys ({'equal' if dash_ok else 'DIFFERENT'}; statuses {st})"
    try:
        a = assemble(repo, env, keys)
    except Exception as e:
        o.add("live_assembly", False, f"assembly failed: {e}")
        return
    rows = a["rows"]
    if inject == "drop_graph":
        rows = rows[:-1]
    emb = res["ledger"]["graphs"]
    same = rows == emb
    o.add("live_assembly", same and not a["missing"] and len(rows) == N_GRAPHS and dash_ok,
          f"{len(rows)}/443 graphs re-read live, missing {len(a['missing'])}, superseded records {a['superseded_records']}, "
          f"ledger {'identical' if same else 'DIFFERENT'} to results.json; {dash_note}")
    pins = res["public_sources"]["files_sha256"]
    snap, f2 = one_loop_snapshot(repo)
    allf = dict(a["files"])
    allf.update(f2)
    bad = sorted(f for f in set(pins) | set(allf) if pins.get(f) != allf.get(f))
    man_ok = a["manifests"] == res["public_sources"]["manifests_verified"]
    o.add("live_sources", not bad and man_ok and snap == res["one_loop_inputs"],
          f"{len(allf)} source files sha256-pinned ({len(bad)} mismatched), {len(a['manifests'])} MANIFEST.sha256 verified "
          f"({'equal' if man_ok else 'DIFFERENT'}), one-loop snapshot {'identical' if snap == res['one_loop_inputs'] else 'DIFFERENT'}")


# ============================================================================================ negative controls
def nc_mutations():
    """name -> (description, mutate(state) applied before the checks)"""
    def mt2(state):
        mt = Decimal(3048725841497293) / Decimal(17592186044416)
        for r in state["res"]["ledger"]["graphs"]:
            if r["source"].startswith("benchmarks/md5b063bf99-"):
                for sc in SCALES:
                    r["v"][sc] = [[fmt(dec(v) * mt * mt), fmt(dec(u) * mt * mt)] for v, u in r["v"][sc]]

    def d0937(state):
        for r in state["res"]["ledger"]["graphs"]:
            if r["name"] == "D0937":
                for sc in SCALES:
                    v, u = r["v"][sc][3]
                    r["v"][sc][3] = [fmt(dec(v) * Decimal("1.001")), u]

    def drop(state):
        state["res"]["ledger"]["graphs"] = state["res"]["ledger"]["graphs"][:-1]
        state["inject_live"] = "drop_graph"

    def dup(state):
        g = state["res"]["ledger"]["graphs"]
        g[-1] = copy.deepcopy(g[0])

    def d0955(state):
        g = state["res"]["ledger"]["graphs"]
        src = [r for r in g if r["role"] == "D0955_31graph_pooled_diagnostic_booked_once"][0]
        tgt = [r for r in g if r["source"] == "benchmarks/gg-factorized-top-current" and r["role"] == "graph"][0]
        tgt["role"] = src["role"]
        tgt["v"] = {sc: [[tgt["v"][sc][i][0], src["v"][sc][i][1]] for i in range(5)] for sc in SCALES}

    def ulin(state):
        for r in state["res"]["ledger"]["graphs"]:
            if r["role"] == "D0955_31graph_pooled_diagnostic_booked_once":
                for sc in SCALES:
                    v, u = r["v"][sc][4]
                    r["v"][sc][4] = [v, fmt(dec(u) * 2)]

    def rge(state):
        state["corrupt_rge"] = True

    def manifest(state):
        state["files"]["results.json"] = state["files"]["results.json"] + b" "

    def trunc(state):
        state["res"]["closure"]["scales"]["exp|mu2=1"]["H2_finite_remainder"]["budget_B_legacy_inputs_json"]["harness_value"] = "1.197354520095628857"
        state["raw_extra"] = b""

    def zero(state):
        state["res"]["closure"]["scales"]["exp|mu2=1"]["poles"]["-4"]["pred_Catani"] = "0.0000000000000000000000000000000000000000e+40"
        state["raw_extra"] = b'"0.0000000000000000000000000000000000000000e+40"'

    def bare(state):
        state["files"]["README.md"] = state["files"]["README.md"] + ("\nscheme: " + SCHEME_ABBREV + "\n").encode()

    def astra(state):
        state["res"]["required_labels_verbatim"]["astra_v33_R5"] = state["res"]["required_labels_verbatim"]["astra_v33_R5"][1:]

    def neon(state):
        state["res"]["required_labels_verbatim"]["neon_v38"] = state["res"]["required_labels_verbatim"]["neon_v38"][1:]

    def m1pk(state):
        state["res"]["m1_eps1_upgrade"]["packet_exp_mu_mt"]["1"]["value"][0] = fmt(dec(state["res"]["m1_eps1_upgrade"]["packet_exp_mu_mt"]["1"]["value"][0]) * Decimal("1.000001"), 46)

    def canary(state):
        state["files"]["README.md"] = state["files"]["README.md"] + ("\ncontact: name" + chr(64) + "example\n").encode()

    return {
        "manifest_tamper": ("one byte appended to results.json", manifest, {"manifest"}),
        "drop_one_graph": ("442/443: last ledger row removed", drop, {"ledger", "closure_reproduced"}),
        "duplicate_graph": ("last ledger row replaced by a copy of the first", dup, {"ledger", "closure_reproduced"}),
        "revert_1_over_mt2_md5b063bf99": ("six Md5b063bf99 graphs multiplied back by binary64(173.3)^2", mt2, {"poles", "closure_reproduced"}),
        "perturb_D0937_eps-1": ("D0937 eps^-1 x 1.001", d0937, {"poles", "closure_reproduced"}),
        "corrupt_rge_scale_transport": ("RGE integrand evaluated at mu^3 instead of mu^2", rge, {"rge", "closure_reproduced"}),
        "double_book_D0955": ("D0955 31-graph diagnostic booked on a second factorised graph", d0955, {"ledger", "budgets", "closure_reproduced"}),
        "break_u_lin_budget": ("D0955 diagnostic x 2 (two-loop u_lin > 0.5 x gate_B)", ulin, {"budgets", "closure_reproduced"}),
        "inject_e-11_truncation": ("exponent-less 1.197354520095628857 written as a GeV^-2 value", trunc, {"formatting", "closure_reproduced"}),
        "inject_0.000e+40_zero": ('exact zero written "0.0000...e+40"', zero, {"formatting", "closure_reproduced"}),
        "inject_bare_scheme_abbreviation": ("bare two-letter scheme abbreviation in README", bare, {"privacy", "manifest"}),
        "remove_astra_v33_label": ("first astra-v33 R5 label removed", astra, {"labels"}),
        "remove_neon_v38_label": ("first neon-v38 label removed", neon, {"labels"}),
        "tamper_upgraded_M1_packet": ("upgraded M1(eps^1) Re x (1 + 1e-6)", m1pk, {"closure_reproduced", "crosscheck"}),
        "privacy_canary_at_sign": ("an at-sign address in README", canary, {"privacy", "manifest"}),
    }


def run_checks(state, env, tree, repo_mode, repo):
    o = Out()
    files, res = state["files"], state["res"]
    check_manifest(files, state["manifest"], o)
    check_pins(res, o)
    check_metadata(res, o)
    check_ledger(res, o)
    check_formatting(res, json.dumps(res).encode() + state.get("raw_extra", b""), o)
    check_labels(res, files["README.md"], o)
    check_physics(env, tree, res, o)
    clos = compute_closure(res, env, tree, rge=True, corrupt_rge=state.get("corrupt_rge", False))
    check_closure(res, clos, o)
    check_crosscheck(res, clos, o)
    if repo_mode and repo is not None:
        check_live(res, repo, env, o, state.get("inject_live"))
    state["privacy_hits"] = check_privacy({k: v for k, v in files.items()}, {"MANIFEST.sha256": state["manifest"]}, o)
    return o


def base_state():
    files = load(HERE)
    return {"files": files, "manifest": (HERE / "MANIFEST.sha256").read_bytes(), "res": json.loads(files["results.json"])}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--json", action="store_true")
    ap.add_argument("--with-repo", action="store_true")
    ap.add_argument("--standalone", action="store_true")
    ap.add_argument("--repo")
    ap.add_argument("--negative-controls", action="store_true")
    ap.add_argument("--inject")
    ap.add_argument("--scan")
    a = ap.parse_args()
    if a.scan:
        p = private(Path(a.scan).read_bytes())
        print(f"privacy scan: {p or 'clean'}")
        return 1 if p else 0
    env = Env()
    st = base_state()
    mom = [[dec(x) for x in row] for row in st["res"]["one_loop_inputs"]["momenta_GeV"]]
    tree = tree_gg_tth(env, mom)
    repo = None if a.standalone else find_repo(a.repo)
    if a.with_repo and repo is None:
        print("FAIL: --with-repo given but no repository with benchmarks/ found")
        return 2
    repo_mode = repo is not None
    ncs = nc_mutations()
    if a.inject:
        if a.inject not in ncs:
            print(f"unknown control {a.inject}; choose from {sorted(ncs)}")
            return 2
        ncs[a.inject][1](st)
    o = run_checks(st, env, tree, repo_mode, repo)
    report = {"package": PKG, "mode": "in-repo (live re-assembly)" if repo_mode else "standalone (no repository)",
              "checks": o.results, "privacy_hits": st["privacy_hits"]}
    if a.negative_controls and not a.inject:
        ncr = []
        for name, (desc, mut, expect) in ncs.items():
            s = base_state()
            mut(s)
            o_nc = run_checks(s, env, tree, repo_mode and name == "drop_one_graph", repo)
            failed = set(o_nc.failed())
            ncr.append({"control": name, "what": desc, "failed_checks": sorted(failed), "expected_any_of": sorted(expect),
                        "failed_loudly": bool(failed & expect),
                        "details": {r["check"]: r["detail"] for r in o_nc.results if not r["pass"] and r["check"] in ("poles", "rge", "budgets", "ledger")}})
        report["negative_controls"] = ncr
        report["negative_controls_failed_loudly"] = f"{sum(1 for r in ncr if r['failed_loudly'])}/{len(ncr)}"
    ok = o.ok() and all(r["failed_loudly"] for r in report.get("negative_controls", []))
    report["verdict"] = "PASS" if ok else "FAIL"
    if a.inject:
        report["injected_control"] = a.inject
    if a.json:
        print(json.dumps(report, indent=1))
    else:
        print(f"{PKG}: {report['mode']}")
        for r in o.results:
            print(f"  [{'PASS' if r['pass'] else 'FAIL'}] {r['check']}: {r['detail']}")
        for r in report.get("negative_controls", []):
            print(f"  [NC {'failed loudly' if r['failed_loudly'] else 'DID NOT FAIL'}] {r['control']}: {r['what']} -> {r['failed_checks']}"
                  + "".join(f"\n        {k}: {v}" for k, v in r["details"].items()))
        if "negative_controls" in report:
            print(f"  negative controls failed loudly: {report['negative_controls_failed_loudly']}")
        if a.inject:
            print(f"  injected control {a.inject}: {'checks FAILED (expected)' if not o.ok() else 'NOT DETECTED'}")
        print(f"VERDICT: {report['verdict']}" + (" (injected control detected: exit 1)" if a.inject and not o.ok() else ""))
    if a.inject:
        return 1 if not o.ok() else 3
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
