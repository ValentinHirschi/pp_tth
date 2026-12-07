#!/usr/bin/env python3
"""Certify the regular scalar Landau surfaces in a disk around the authors' source."""
from fractions import Fraction as F
from itertools import permutations
import json
from pathlib import Path
from reproduce_bank import charts, geometry

HERE = Path(__file__).resolve().parent
RADIUS = F(31, 10000)


def determinant_polynomial(matrix):
    """The matrix entries are pairs (constant, slope) in the complex displacement."""
    n = len(matrix)
    result = [F(0)] * (n + 1)
    for perm in permutations(range(n)):
        sign = (-1) ** sum(perm[i] > perm[j] for i in range(n) for j in range(i + 1, n))
        coeff = [F(sign)]
        for i, j in enumerate(perm):
            a, b = matrix[i][j]
            if not a and not b:
                break
            product = [F(0)] * (len(coeff) + 1)
            for k, v in enumerate(coeff):
                product[k] += a * v
                product[k + 1] += b * v
            coeff = product
        else:
            for k, v in enumerate(coeff):
                result[k] += v
    while result and not result[-1]:
        result.pop()
    return tuple(result)


def labelled_determinants(keys, x, direction):
    next_x = [*x[:2],*(v+d for v,d in zip(x[2:],direction,strict=True))]
    for col, key in enumerate(keys):
        m, at = geometry(key, x)
        _, next_at = geometry(key, next_x)
        g = [[(at[i][j], next_at[i][j] - at[i][j]) for j in range(len(m))] for i in range(len(m))]
        for mask in range(1, 2**len(m)):
            indices = [i for i in range(len(m)) if mask & (1 << i)]
            base, *rest = indices
            cayley = [[(m[i] + m[j] - g[i][j][0], -g[i][j][1]) for j in indices] for i in indices]
            gram = [[tuple(g[base][i][k] + g[base][j][k] - g[i][j][k] for k in (0, 1))
                     for j in rest] for i in rest]
            for name, mat in [('Cayley', cayley), ('Gram', gram)]:
                poly = determinant_polynomial(mat)
                yield (col, mask, name), poly


def main():
    keys = json.loads((HERE.parent / 'master-bank-keys.json').read_text())['gg']
    x = charts()['authors']
    zero, constant, varying = set(), set(), {}
    for label, poly in labelled_determinants(keys,x,(1,0,0,0,0)):
        if len(poly) == 0:
            zero.add(label)
        elif len(poly) == 1:
            constant.add(label)
        else:
            if not poly[0]:
                raise ArithmeticError(f'nonconstant determinant vanishes at the source {label}')
            ratio = sum(abs(v) * RADIUS**k for k,v in enumerate(poly) if k) / abs(poly[0])
            if ratio >= 1:
                raise ArithmeticError(f'disk test inconclusive on {label}: {float(ratio):.12g}')
            varying[label] = ratio
    largest = max(varying, key=varying.get)
    report = {
        'anchor': 'Buccioni et al. finite-epsilon ancillary event, exact rational masses and invariants',
        'directions': 'delta(s12/mt²) = z, four transfers and h held fixed',
        'max_real_displacement': '3/1000',
        'detour_waypoint': 'z_target/2 + i*z_target/4',
        'disk_radius': str(RADIUS),
        'ordered_parents': len(keys),
        'number_of_labelled_determinants_including_repeated_pinches': {
            'structurally_zero_on_entire_slice': len(zero),
            'constant_nonzero': len(constant),
            'varying_nonzero_on_closed_disk': len(varying),
        },
        'test': 'For each nonconstant polynomial P(z), sum_{k>0} |a_k| R^k / |a_0| < 1 with exact rational arithmetic.',
        'largest_ratio': float(varying[largest]),
        'worst_parent_column_pinch_mask_kind': list(largest),
        'scope': 'All modified Cayley and external chord-Gram determinants of the 82 scalar masters and their pinches. The real and specified complex curves stay inside the certified disk and inherit the physical sheet of the anchor.',
    }
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    main()
