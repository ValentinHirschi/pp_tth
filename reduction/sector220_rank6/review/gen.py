"""Independent IBP generator for native mask 220 (review code, written from scratch).

Reads only the family *definition* (propagators, Gram matrix) from the manifest's `source` string and builds
integration-by-parts operators over Q, then reduces them mod p for laporta.rs.  Shares no code with the
producer's solver or verifiers.
"""
import re
from fractions import Fraction as F

MOM = ['k', 'l', 'p1', 'p2', 't', 'tb']
LOOP = ['k', 'l']
EXT = ['p1', 'p2', 't', 'tb']
SPS = [('k', 'k'), ('l', 'l'), ('k', 'l')] + [(q, e) for q in LOOP for e in EXT]


def parse_vec(expr):
    expr = expr.replace(' ', '')
    if expr[0] not in '+-':
        expr = '+' + expr
    v = {m: F(0) for m in MOM}
    for sgn, name in re.findall(r'([+-])([a-z0-9]+)', expr):
        assert name in MOM, name
        v[name] += 1 if sgn == '+' else -1
    return v


def _calls(source, fname):
    out, i = [], 0
    while True:
        i = source.find(fname + '(', i)
        if i < 0:
            return out
        j, depth = i + len(fname) + 1, 1
        args, cur = [], ''
        while depth:
            ch = source[j]
            if ch == '(':
                depth += 1
            elif ch == ')':
                depth -= 1
            if depth == 1 and ch == ',':
                args.append(cur); cur = ''
            elif depth:
                cur += ch
            j += 1
        args.append(cur)
        out.append(args)
        i = j


def parse_family(source):
    props = []
    for name, expr, flag in _calls(source, 'prop'):
        expr = expr.strip()
        m = re.fullmatch(r'(?:\(([^)]*)\)|([a-z0-9]+))\^2(?:-(\w+))?', expr)
        if m:
            mass2 = F(m.group(3)) if m.group(3) else F(0)
            props.append((name, 'quad', parse_vec(m.group(1) or m.group(2)), mass2))
            continue
        m = re.fullmatch(r'sp\((\w+),(\w+)\)', expr)
        assert m, expr
        props.append((name, 'lin', (parse_vec(m.group(1)), parse_vec(m.group(2))), None))
    gram = {}
    for a, b, val in _calls(source, 'gram'):
        gram[(a, b)] = gram[(b, a)] = F(val.strip('()'))
    for a in EXT:
        for b in EXT:
            assert (a, b) in gram, (a, b)
    return props, gram


def dot(u, v, gram):
    """u.v as (const, {sp_index: coeff})."""
    const = F(0)
    lin = [F(0)] * len(SPS)
    for a, ca in u.items():
        if ca == 0:
            continue
        for b, cb in v.items():
            if cb == 0:
                continue
            c = ca * cb
            if a in EXT and b in EXT:
                const += c * gram[(a, b)]
            else:
                key = (a, b) if (a, b) in SPS else (b, a)
                lin[SPS.index(key)] += c
    return const, lin


def solve_inverse(A):
    n = len(A)
    M = [row[:] + [F(int(i == j)) for j in range(n)] for i, row in enumerate(A)]
    for c in range(n):
        piv = next(r for r in range(c, n) if M[r][c] != 0)
        M[c], M[piv] = M[piv], M[c]
        iv = 1 / M[c][c]
        M[c] = [x * iv for x in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c]
                M[r] = [x - f * y for x, y in zip(M[r], M[c])]
    return [row[n:] for row in M]


def build(source):
    """Return (names, ops) with ops[(q,v)] = (dterm_is_d, [(mu0_j, [mu_jm])]) over Q (d kept symbolic)."""
    props, gram = parse_family(source)
    n = len(props)
    assert n == len(SPS) == 11
    # D_j = sum_i A[j][i] s_i + b[j]
    A, b = [], []
    for name, kind, data, m2 in props:
        if kind == 'quad':
            c, lin = dot(data, data, gram)
            A.append(lin); b.append(c - m2)
        else:
            c, lin = dot(data[0], data[1], gram)
            A.append(lin); b.append(c)
    Ainv = solve_inverse(A)  # s = Ainv (D - b)

    def to_D(const, lin):
        # sum_i lin_i s_i + const  ->  mu0 + sum_m mu_m D_m
        mu = [sum(lin[i] * Ainv[i][m] for i in range(n)) for m in range(n)]
        mu0 = const - sum(mu[m] * b[m] for m in range(n))
        return mu0, mu

    ops = []
    for q in LOOP:
        for vname in MOM:
            v = {m: F(int(m == vname)) for m in MOM}
            rows = []
            for name, kind, data, m2 in props:
                if kind == 'quad':
                    cq = data[q]
                    c, lin = dot(data, v, gram)
                    c, lin = 2 * cq * c, [2 * cq * x for x in lin]
                else:
                    cq = data[0][q]
                    c, lin = dot(data[1], v, gram)
                    c, lin = cq * c, [cq * x for x in lin]
                rows.append(to_D(c, lin))
            ops.append(((q, vname), vname == q, rows))
    return [p[0] for p in props], ops, (A, b)


def modp(x, p):
    x = F(x)
    return x.numerator % p * pow(x.denominator % p, p - 2, p) % p


def rust_input(ops, p, eps, top, cut, boxes, targets):
    d = (4 - 2 * eps) % p
    out = [f'{p} 11 {len(ops)}']
    for (_, isdiv, rows) in ops:
        out.append(str(d if isdiv else 0))
        for mu0, mu in rows:
            out.append(' '.join(str(modp(x, p)) for x in [mu0] + mu))
    out.append(f'{top} {cut}')
    out.append(str(len(boxes)))
    for sec, md, mr in boxes:
        out.append(f'{sec} {md} {mr}')
    out.append(str(len(targets)))
    for t in targets:
        out.append(' '.join(map(str, t)))
    return '\n'.join(out) + '\n'
