"""Standard-library reader for the frozen native AMF boundary bank.

The file `fixtures/physical-boundaries.bin` is a RustFlow "AMFLOW-BOUNDARIES"
cache, format version 9 (RustFlow rev 8e5cb6cf, `src/transport_cache.rs`):
a bincode envelope {version, implementation digest, dependency digest,
payload BLAKE3, payload} whose payload is {identities, boundaries, endpoints}.
Every multiprecision number is a Symbolica `Float`: a precision in bits and a
byte string [sign tag, zig-zag LEB128 binary exponent, little-endian
mantissa]. The value is exactly mantissa * 2**(exponent - 8*len(mantissa)),
so this reader returns exact `fractions.Fraction` values. Nothing here needs
the solver, Symbolica or a licence.
"""
from fractions import Fraction
import json

MAGIC = b"AMFLOW-BOUNDARIES\x00\x09"


class Reader:
    def __init__(self, data):
        self.data, self.pos = data, 0

    def take(self, n):
        if self.pos + n > len(self.data):
            raise ValueError("truncated bank")
        out = self.data[self.pos:self.pos + n]
        self.pos += n
        return out

    def u8(self):
        return self.take(1)[0]

    def boolean(self):
        b = self.u8()
        if b > 1:
            raise ValueError("invalid bool")
        return b == 1

    def varu(self):
        b = self.u8()
        if b < 251:
            return b
        width = {251: 2, 252: 4, 253: 8, 254: 16}.get(b)
        if width is None:
            raise ValueError("invalid varint tag")
        return int.from_bytes(self.take(width), "little")

    def vari(self):
        u = self.varu()
        return u // 2 if u % 2 == 0 else -(u + 1) // 2

    def blob(self):
        return self.take(self.varu())

    def text(self):
        return self.blob().decode("utf-8")

    def vec(self, item):
        return [item() for _ in range(self.varu())]

    def option(self, item):
        tag = self.u8()
        if tag == 0:
            return None
        if tag == 1:
            return item()
        raise ValueError("invalid option tag")


def float_value(data):
    """Exact value of one serialized Symbolica Float."""
    tag = data[0]
    if tag == 0:
        return Fraction(0)
    if tag not in (1, 2):
        raise ValueError(f"non-finite or unknown float tag {tag}")
    zigzag, shift, i = 0, 0, 1
    while True:
        byte = data[i]
        i += 1
        zigzag |= (byte & 0x7F) << shift
        shift += 7
        if not byte & 0x80:
            break
    exponent = (zigzag >> 1) ^ -(zigzag & 1)
    mantissa = data[i:]
    value = Fraction(int.from_bytes(mantissa, "little")) * Fraction(2) ** (exponent - 8 * len(mantissa))
    return -value if tag == 2 else value


def read_float(r):
    bits = r.varu()
    return bits, float_value(r.blob())


def read_complex(r):
    (bre, re), (bim, im) = read_float(r), read_float(r)
    return {"bits": (bre, bim), "re": re, "im": im}


def skip_matrix(r):
    r.vec(lambda: r.vec(r.blob))


def read_system(r):
    variant = r.varu()
    if variant == 0:
        r.vec(lambda: (r.blob(), skip_matrix(r)))
        return "dense"
    if variant == 1:
        r.vec(r.blob)
        r.vec(r.blob)
        r.vec(lambda: skip_matrix(r))
        return "canonical"
    raise ValueError("unknown stored system")


def read_continuation(r):
    if r.varu() != 0:
        raise ValueError("unknown continuation")
    r.text()
    r.boolean()
    r.vec(lambda: (r.blob(), r.boolean()))
    return "prescribed-affine-v1"


def read_identity(r):
    key = r.text()
    r.vec(lambda: (r.blob(), r.blob()))
    r.blob()
    system = read_system(r)
    basis = r.vec(r.blob)
    normalization = r.blob().decode("ascii", "replace")
    plus_i0 = r.boolean()
    domain = json.loads(r.text())
    conditions = r.vec(r.blob)
    continuation = r.option(lambda: read_continuation(r))
    return {"key": key, "system": system, "basis_size": len(basis), "normalization": normalization,
            "plus_i0": plus_i0, "domain": domain, "conditions": len(conditions),
            "continuation": continuation}


def read_point(r):
    variant = r.varu()
    if variant == 0:
        inner = read_point(r)
        r.vec(lambda: (r.blob(), r.varu()))
        return {"kind": "algebraic", "inner": inner}
    if variant == 1:
        return {"kind": "exact", "coordinates": len(r.vec(lambda: (r.blob(), r.blob())))}
    if variant == 2:
        n = len(r.vec(lambda: (r.blob(), r.blob())))
        return {"kind": "derived", "coordinates": n, "working_bits": r.varu(), "provenance": r.text()}
    if variant == 3:
        n = len(r.vec(lambda: (r.blob(), read_complex(r))))
        return {"kind": "numerical", "coordinates": n, "working_bits": r.varu(), "provenance": r.text()}
    raise ValueError("unknown stored point")


def read_evidence(r):
    variant = r.varu()
    if variant == 0:
        return "recomputed"
    if variant == 1:
        return "supplied"
    if variant == 2:
        return {"kernel_estimate_hops": r.varu(), "origin": r.text()}
    raise ValueError("unknown evidence")


def read_boundary(r):
    identity = r.varu()
    point = read_point(r)
    kind = r.varu()
    leading, last = r.vari(), r.vari()
    coefficients = r.vec(lambda: r.vec(lambda: read_complex(r)))
    accuracy = {"verified_digits": r.varu(), "working_bits": r.varu(), "input_verified_digits": r.varu()}
    accuracy["comparison_errors"] = r.vec(lambda: r.vec(lambda: read_float(r)[1]))
    accuracy["provenance"] = r.text()
    accuracy["evidence"] = read_evidence(r)
    return {"identity": identity, "point": point, "kind": "physical" if kind == 0 else kind,
            "leading": leading, "last": last, "coefficients": coefficients, "accuracy": accuracy}


def decode(raw):
    if not raw.startswith(MAGIC):
        raise ValueError("not an AMFLOW-BOUNDARIES v9 bank")
    r = Reader(raw[len(MAGIC):])
    envelope = {"version": r.varu(), "implementation_digest": r.text(),
                "dependency_digest": r.text(), "payload_blake3": r.text()}
    payload = r.blob()
    if r.pos != len(r.data):
        raise ValueError("trailing bytes after the envelope")
    p = Reader(payload)
    identities = p.vec(lambda: read_identity(p))
    boundaries = p.vec(lambda: read_boundary(p))
    endpoints = p.varu()
    if p.pos != len(p.data):
        raise ValueError("unparsed payload bytes")
    envelope["payload_bytes"] = len(payload)
    return {"envelope": envelope, "identities": identities, "boundaries": boundaries, "endpoints": endpoints}


def rational(text):
    return Fraction(text)
