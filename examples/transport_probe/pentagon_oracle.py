#!/usr/bin/env python3
"""Generate independent D099 scalar measurements and certify its physical chart.

transport_probe pentagon spec > spec.json
python3 pentagon_oracle.py spec.json MG5/bin/mg5_aMC MG5/HEPTools/collier work
transport_probe pentagon work/reference.json

Use pentagon5d for both Rust commands to vary all five physical coordinates.
Adding --kernel-cache=directory to the last command permits fresh-process reuse.
"""
import argparse
import json
import sys
from decimal import Decimal as D
from fractions import Fraction as F
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'benchmarks' / 'oracle'))
from reproduce_bank import collect_jobs, geometry, raw, run_library
from validate_bank import collier_jobs, gram, norm, run_collier


def determinant(rows):
    """Exact elimination over the rationals, including the empty Gram."""
    rows = [v.copy() for v in rows]
    n = len(rows)
    result = F(1)
    for j in range(n):
        pivot = next((k for k in range(j, n) if rows[k][j]), None)
        if pivot is None:
            return F(0)
        if pivot != j:
            rows[j], rows[pivot] = rows[pivot], rows[j]
            result = -result
        p = rows[j][j]
        result *= p
        for i in range(j + 1, n):
            scale = rows[i][j] / p
            for k in range(j + 1, n):
                rows[i][k] -= scale * rows[j][k]
    return result


def polynomial(values):
    """Power coefficients from exact integer samples 0,...,degree."""
    coeffs = [F(0)] * len(values)
    basis = [F(1)]
    while values:
        for k, c in enumerate(basis):
            coeffs[k] += values[0] * c
        order = len(basis)
        basis = [(a - (order - 1) * b) / order
                 for a, b in zip([F(0)] + basis, basis + [F(0)])]
        values = [b - a for a, b in zip(values, values[1:])]
    return coeffs


def admissible(spec, coordinates):
    anchor = coordinates['0']
    _, h, s, *t = anchor
    radius = F(1, 40)
    stop = max(row[2] for row in coordinates.values())
    a, b, c, d = [1 - v for v in t]
    g = h + 2 - sum(t)
    # Multiplying the transverse Gram determinant by s² gives
    # (ac−s)(bd−s)−(ad+bc−g*s+s²)²/4.
    critical = [s, stop] + ([g/2] if s < g/2 < stop else [])
    worst_cross = max(abs(a*d + b*c - g*x + x*x) for x in critical)
    transverse_lower = ((a*c-stop)*(b*d-stop) - worst_cross**2/4) / stop**2
    if (min(a*c-stop, b*d-stop, transverse_lower, 2*s-a-b-c-d) <= 0
            or max(abs(F(p['ds'])) for p in spec['points']) >= radius):
        raise ValueError('requested path leaves the physical chart or certified disk')
    # The modified Cayley and chord Gram matrices contain all first- and
    # second-type one-loop Landau surfaces of the five-line family and its pinches.
    counts = {'varying': 0, 'constant_nonzero': 0, 'identically_zero': 0}
    relative_margin = F(1)
    for key in spec['sectors']:
        n = len(key['masses'])
        cayley, gram = [], []
        for step in range(n + 1):
            x = anchor.copy()
            x[2] += step
            m, sq = geometry(key, x)
            cayley.append(determinant([[m[i]+m[j]-sq[i][j] for j in range(n)]
                                       for i in range(n)]))
            gram.append(determinant([[(sq[0][i]+sq[0][j]-sq[i][j])/2 for j in range(1,n)]
                                     for i in range(1,n)]))
        for samples in (cayley, gram):
            c0, *tail = polynomial(samples)
            bound = sum(abs(c) * radius**j for j, c in enumerate(tail, 1))
            if not bound:
                counts['constant_nonzero' if c0 else 'identically_zero'] += 1
            else:
                if abs(c0) <= bound:
                    raise ValueError(f'uncertified Landau determinant for {key}')
                relative_margin = min(relative_margin, (abs(c0)-bound)/abs(c0))
                counts['varying'] += 1
    return {'landau_disk_radius': str(radius), 'origin': 'delta_s=0', 'determinants': counts,
            'relative_polynomial_margin_lower_bound': float(relative_margin),
            'physical_real_interval': [str(s), str(stop)],
            'transverse_gram_lower_bound': float(transverse_lower),
            'positive_higgs_energy_numerator_lower_bound': str(2*s-a-b-c-d)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ['spec', 'mg5', 'collier', 'work']:
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    spec = json.loads(args.spec.read_text())
    work = args.work.resolve()
    work.mkdir(parents=True, exist_ok=True)
    coords = {p['ds']: [F(1), F(spec['h']), *map(F, p['coordinates'])] for p in spec['points']}
    if spec.get('chart') == 'five-dimensional':
        determinants = {label: float(gram(x)) for label, x in coords.items()}
        if min(determinants.values()) <= 0:
            raise ValueError('nonphysical Gram matrix at a five-dimensional endpoint')
        proof = {'endpoint_transverse_gram': determinants,
                 'homotopy': 'certified at runtime by the channel Cayley and Gram polynomials'}
    else:
        proof = admissible(spec, coords)
    banks = {'qqbar': [], 'gg': spec['sectors']}
    jobs, columns = collect_jobs(banks, coords)
    low = run_library(args.mg5.resolve(), work, jobs, 8)
    high = run_library(args.mg5.resolve(), work, jobs, 16)
    jobs, indices = collier_jobs(banks, coords)
    collier = run_collier(args.collier.resolve(), work, jobs)
    values = []
    maxima = {name: D(0) for name in ['binary64', 'rerouted_binary128', 'direct_COLLIER']}
    for ds in coords:
        rows = []
        for col, key in enumerate(spec['sectors']):
            position = (ds,'gg',col)
            _, routes = columns[position]
            baseline = raw(routes[0], high)
            trials = {'binary64': raw(routes[0], low), 'rerouted_binary128': raw(routes[1], high),
                      'direct_COLLIER': raw([(D(1), indices[position])], collier)}
            orders = []
            for i in range(0, 6, 2):
                v, w = baseline[i:i+2]
                scale = max(D(1), norm(v,w))
                errors = [D('1e-28') * scale]
                for name, check in trials.items():
                    delta = norm(v-check[i], w-check[i+1])
                    errors.append(delta)
                    maxima[name] = max(maxima[name], delta / scale)
                orders.append([str(v), str(w), str(max(errors))])
            rows.append({'key': key, 'orders': orders})
        values.append(rows)
    if max(maxima.values()) > D('1e-12'):
        raise ValueError(f'insufficient reference agreement: {maxima}')
    report = {'comparisons': {k: str(v) for k, v in maxima.items()},
              'measure': 'bare d^Dk/(i pi^(D/2)), no exp(gamma_E epsilon), mt²=1',
              'pentagon': 'OneLOop binary128 modified-Cayley box sum, direct COLLIER E_cll'}
    (work/'reference.json').write_text(json.dumps({'spec': spec, 'proof': proof,
                                                    'independent': report, 'values': values})+'\n')
    print(json.dumps({'landau_and_phase_space': proof, 'independent': report}, indent=2))


if __name__ == '__main__':
    main()
