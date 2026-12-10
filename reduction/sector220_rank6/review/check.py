"""Substitute the producer's table into independent IBP reductions (review code).

For every cut file and every table word w:  R(w) - sum_r c_wr(eps) * B_r  must vanish on every master of the
cut, where B_r = sum_t poly_rt(eps) * R(word_rt) is the literal (root-free) T1 row combination of the manifest
and R is the reduction by laporta.rs.  Also runs negative controls and the alternative-normalization control.

usage: python3 -B check.py OUT.json TABLE.json CUT.json[.gz] [CUT.json[.gz] ...]

Release copy (reduction/sector220_rank6/review): only file handling differs from the reviewer's original
(sha256 c966a1b23ff70f98fb3d904bcb5a968e828d857cbe3fb7a9f841e2379fa2dcf6): the manifest is the package's
inputs/manifest-580.json.gz unless SECTOR220_MANIFEST names a plain JSON copy, and cut files may be gzipped.
"""
import gzip, json, os, sys, random
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
MANIFEST = os.environ.get('SECTOR220_MANIFEST') or os.path.join(HERE, '..', 'inputs', 'manifest-580.json.gz')


def load(path):
    with (gzip.open if path.endswith('.gz') else open)(path, 'rt') as f:
        return json.load(f)
ISP = [0, 1, 5, 8, 9, 10]


def rank(w):
    return -sum(w[i] for i in ISP)


def modq(s, p):
    x = F(s)
    d = x.denominator % p
    assert d, 'denominator divisible by p'
    return x.numerator % p * pow(d, p - 2, p) % p


def poly(cs, x, p):
    v = 0
    for c in reversed(cs):
        v = (v * x + modq(c, p)) % p
    return v


def main():
    out, table_path, cut_paths = sys.argv[1], sys.argv[2], sys.argv[3:]
    man = load(MANIFEST)
    tab = load(table_path)
    words = [t['word'] for t in tab['targets']]
    assert words == man['targets'], 'table order differs from manifest'
    report = {'table': table_path, 'cuts': []}
    for cp in cut_paths:
        cut = load(cp)
        p, eps = cut['p'], cut['eps']
        red = cut['reductions']
        masters = [json.dumps(m) for m in cut['masters']]
        midx = {m: i for i, m in enumerate(masters)}
        nm = len(masters)

        def R(w):
            v = [0] * nm
            for m, c in red.get(json.dumps(w), []):
                v[midx[json.dumps(m)]] = (v[midx[json.dumps(m)]] + c) % p
            return v

        B, Bnorm = {}, {}
        for row in man['basis']:
            v = [0] * nm
            for t in row['terms']:
                c = poly(t['epsilon_polynomial'], eps, p)
                rw = R(t['word'])
                v = [(a + c * b) % p for a, b in zip(v, rw)]
            B[row['row']] = v
            nrm = row['normalization']
            f = pow(eps, nrm['epsilon_power'], p) * pow(poly(nrm['denominator'], eps, p), p - 2, p) % p
            Bnorm[row['row']] = [f * x % p for x in v]
        # rank of the row images on this cut
        rows_nonzero = [r for r, v in B.items() if any(v)]

        def mat_rank(vecs):
            M = [list(v) for v in vecs]
            rk = 0
            for c in range(nm):
                piv = next((i for i in range(rk, len(M)) if M[i][c]), None)
                if piv is None:
                    continue
                M[rk], M[piv] = M[piv], M[rk]
                iv = pow(M[rk][c], p - 2, p)
                M[rk] = [x * iv % p for x in M[rk]]
                for i in range(len(M)):
                    if i != rk and M[i][c]:
                        f = M[i][c]
                        M[i] = [(x - f * y) % p for x, y in zip(M[i], M[rk])]
                rk += 1
            return rk

        coef = {}
        for wi, t in enumerate(tab['targets']):
            coef[wi] = {term['T1_row']: (poly(term['function']['numerator'], eps, p) *
                                         pow(poly(term['function']['denominator'], eps, p), p - 2, p)) % p
                        for term in t['terms']}

        def residual(wi, Bset, cw=None):
            v = R(words[wi])
            for r, c in (cw or coef[wi]).items():
                v = [(a - c * b) % p for a, b in zip(v, Bset[r])]
            return v

        fails = [wi for wi in range(len(words)) if any(residual(wi, B))]
        r6 = [wi for wi in range(len(words)) if rank(words[wi]) == 6]
        # which master columns are actually exercised by rank-six words
        cols_r6 = sorted({i for wi in r6 for i, x in enumerate(R(words[wi])) if x})
        alt_fail = sum(1 for wi in range(len(words)) if any(residual(wi, Bnorm)))
        # negative controls on rank-six rows: mutate the stored rational function of one row of one rank-six word
        # (top numerator coefficient times (1 + 10^-40)), re-evaluate, require the residual to become nonzero;
        # positive control: the unmutated function must still pass.
        rng = random.Random(220 + cut['cut'])
        controls = []
        for r in rows_nonzero:
            wi = rng.choice(r6)
            term = next(t for t in tab['targets'][wi]['terms'] if t['T1_row'] == r)
            num = list(term['function']['numerator'])
            k = max(i for i, c in enumerate(num) if F(c) != 0)
            num[k] = str(F(num[k]) * (1 + F(1, 10**40)))
            cw = dict(coef[wi])
            cw[r] = poly(num, eps, p) * pow(poly(term['function']['denominator'], eps, p), p - 2, p) % p
            controls.append({'word': words[wi], 'T1_row': r, 'mutation': f'numerator coefficient eps^{k} x (1+1e-40)',
                             'caught': any(residual(wi, B, cw))})
        positive_ok = all(not any(residual(wi, B)) for wi in r6)
        rec = {'cut_file': cp, 'cut': cut['cut'], 'p': p, 'eps': eps, 'masters': cut['masters'],
               'table_rows_nonzero_on_cut': rows_nonzero,
               'rank_of_row_images': mat_rank([B[r] for r in rows_nonzero]),
               'words_checked': len(words), 'rank6_words_checked': len(r6),
               'master_columns_hit_by_rank6_words': len(cols_r6),
               'failing_words': [words[wi] for wi in fails],
               'alternative_normalized_rows_failing_words': alt_fail,
               'negative_controls': controls, 'unmutated_rank6_pass': positive_ok,
               'solver': {k: cut[k] for k in ('boxes', 'wall_seconds', 'solver_log')}}
        report['cuts'].append(rec)
        print(cp, 'masters', nm, 'rows', rows_nonzero, 'rank', rec['rank_of_row_images'], 'fail', len(fails),
              'r6', len(r6), 'cols_r6', len(cols_r6), 'alt_fail', alt_fail,
              'controls caught', sum(c['caught'] for c in controls), '/', len(controls), 'unmutated r6 pass', positive_ok)
    json.dump(report, open(out, 'w'), indent=1)


if __name__ == '__main__':
    main()
