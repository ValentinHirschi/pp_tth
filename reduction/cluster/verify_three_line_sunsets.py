"""Check sunset reductions against exact Cartesian moments, parameter integrals and T1 transports."""
import argparse
import gzip
import hashlib
import json
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
from time import perf_counter

import mpmath as mp

from evaluate_three_line_sunsets import POINTS, TABLE, numeric_form
from sunset_integrals import number, sunset
from three_line_sunsets import ROOT, source


def vec(*pieces):
    return tuple(sum(c*v[i] for c, v in pieces) for i in range(4))


def product(a, b):
    return a[0]*b[0] - sum(x*y for x, y in zip(a[1:], b[1:], strict=True))


def square(a):
    return product(a, a)


def det(a, b):
    return a[0]*b[1] - b[0]*a[1]


def scaling_exists(monomials):
    rows = [[Q(x) for x in powers] + [Q(1)] for powers in monomials]
    pivot = 0
    for j in range(3):
        candidate = next((i for i in range(pivot, len(rows)) if rows[i][j]), None)
        if candidate is None:
            continue
        rows[pivot], rows[candidate] = rows[candidate], rows[pivot]
        r = [v/rows[pivot][j] for v in rows[pivot]]
        for i, row in enumerate(rows):
            if i != pivot:
                rows[i] = [a-row[j]*b for a,b in zip(row,r,strict=True)]
        rows[pivot] = r
        pivot += 1
    return not any(not any(row[:3]) and row[-1] for row in rows)


def scaleless(lines):
    # U and F from the two-loop routing minors, including masses on repeated monomials.
    monomials = {}
    for i,j in combinations(range(3),2):
        u = det(lines[i][0], lines[j][0])**2
        if not u:
            continue
        powers = [int(k in (i,j)) for k in range(3)]
        monomials[tuple(powers)] = u
        for k, (_, _, mass) in enumerate(lines):
            p = list(powers)
            p[k] += 1
            monomials[tuple(p)] = monomials.get(tuple(p), 0) + mass*u
    if not monomials:
        return True  # One independent loop is free, so its polynomial integral vanishes.
    momentum = vec(*[(det(lines[(i+1)%3][0],lines[(i+2)%3][0]),line[1]) for i,line in enumerate(lines)])
    monomials[(1,1,1)] = monomials.get((1,1,1), 0) - square(momentum)
    return scaling_exists([p for p, coefficient in monomials.items() if coefficient])


def verify_cartesian(table):
    routing = json.loads((ROOT / "benchmarks/two-loop-D0496-D0937-family-scalar-requests.json").read_bytes())
    native = {item["edge"]: item for item in routing["native_loop_edge_momenta"]}
    if len({v["mask"] for v in table["sectors"]}) != 56:
        raise ValueError("incomplete three-propagator inventory")
    checks = counts = 0
    rank_basis = {}
    events = [(5,4,2,1,0,3,0,1), (6,4,2,1,0,3,0,1), (5,6,2,1,0,3,0,1),
              (5,4,3,2,0,3,0,1), (5,4,2,1,0,4,0,2), (6,5,4,1,2,3,1,0),
              (4,6,3,2,1,4,1,1), (6,6,4,1,2,2,1,2)]
    def massive(plus, x, y):
        minus = Q(1+x*x+y*y, plus)
        return ((plus+minus)/2,x,y,(plus-minus)/2)
    for a,b,u,x,y,v,tx,ty in events:
        p1,p2 = (a,0,0,a), (b,0,0,-b)
        t,tb = massive(u,x,y),massive(v,tx,ty)
        ext = [p1,p2,t,tb]
        P = vec((1,p1),(1,p2))
        chart = (1, square(vec((1,P),(-1,t),(-1,tb))), square(P),
                 *(square(vec((1,p),(-1,h))) for p in (p1,p2) for h in (t,tb)))
        candidate = list(map(Q,chart))
        for j, row in sorted(rank_basis.items()):
            candidate = [a-candidate[j]*b for a,b in zip(candidate,row,strict=True)]
        piv = next((j for j,v in enumerate(candidate) if v), None)
        if piv is not None:
            rank_basis[piv] = [v/candidate[piv] for v in candidate]
        lines = []
        for edge in table["canonical_edges"]:
            e = native[edge]
            a,b = e["loops"]
            r = vec(*zip(e["shift"],ext,strict=True),(-a,P))
            sign = 1 if (b,a) in [(0,1),(1,0),(1,-1)] else -1
            lines.append(((sign*b,sign*a),vec((sign,r)),int(not e["massless"])))
        for sector in table["sectors"]:
            selected = [line for i,line in enumerate(lines) if sector["mask"] & (1<<i)]
            is_zero = scaleless(selected)
            counts += 1
            if is_zero != (sector["Q"] is None):
                raise ValueError(f"Symanzik test failed in {sector['mask']}")
            if is_zero:
                if any(any(Q(c) for c in r[k]) for r in sector["entries"] for k in ("J","V")):
                    raise ValueError("nonzero rule stored for scaleless sector")
                continue
            kept = {f:(r,m) for f,r,m in selected}
            q = vec((1,kept[(0,1)][0]),(-1,kept[(1,0)][0]),(1,kept[(1,-1)][0]))
            if q != vec(*zip(sector["Q"],ext,strict=True)):
                raise ValueError("sunset external momentum mismatch")
            for mean in (Q(2,9), Q(3,5)):
                l = vec((mean,q),(-1,kept[(0,1)][0]))
                k = vec((-(1-mean)/2,q),(-1,kept[(1,0)][0]))
                for row in sector["entries"]:
                    expected = Q(1)
                    if -1 in row["word"]:
                        idx = row["word"].index(-1)
                        if idx < 8:
                            f,r,m = lines[idx]
                            other, mass = kept[f]
                            base = vec((f[0],k),(f[1],l))
                            expected = square(vec((1,base),(1,r))) - m - square(vec((1,base),(1,other))) + mass
                        else:
                            expected = [product(k,t),product(k,tb),product(l,p2)][idx-8]
                    stored = numeric_form(row["J"],chart) + mean*numeric_form(row["V"],chart)
                    if expected != stored:
                        raise ValueError(f"Cartesian numerator mismatch {row['word']}")
                    checks += 1
    if len(rank_basis) != 7:
        raise ValueError("external configurations do not determine all seven affine coefficients")
    return {"sector_classifications_at_rational_events":counts,
            "free_loop_rank_checks":4*len(events),"symanzik_scaling_checks":counts-4*len(events),
            "exact_cartesian_word_moment_checks":checks,"kinematic_coefficient_rank":len(rank_basis)}


def sheet(z):
    return mp.mpc(z, mp.mpf("1e-65")) if z > 1 else z


def upper_gauss(a, b, c, z):
    """Take the physical upper lip of the real Gauss cut, including at complex regulator."""
    if z > 1:
        # mpmath assigns its real argument on the cut to the lower lip.
        return mp.conj(mp.hyp2f1(mp.conj(a), mp.conj(b), mp.conj(c), z))
    return mp.hyp2f1(a, b, c, z)


def massive_integral(a, b, c, z, e, moment=0, *, gauss=None):
    # Integrate the two massless denominators (b,c), then combine
    # their fractional propagator with the massive line of power a.
    half = 2-e
    beta = b+c-half
    gamma = a+b+c-2*half
    pref = ((-1)**(a+b+c) * mp.gamma(gamma) * mp.gamma(half-b) * mp.gamma(half-c)
            * mp.gamma(beta) / (mp.factorial(a-1)*mp.factorial(b-1)*mp.factorial(c-1)*mp.gamma(half)))
    hyper = (mp.hyp2f1(gamma,beta+moment,half+moment,sheet(z)) if gauss is None
             else gauss(gamma,beta+moment,half+moment,z))
    return pref * mp.rf(beta,moment)/mp.rf(half,moment) * hyper


def massless_integral(z,e):
    if not z:
        return 0
    log = mp.log(abs(z)) - (mp.pi*mp.j if z > 0 else 0)
    return -mp.gamma(2*e-1) * mp.gamma(1-e)**3 / mp.gamma(3-3*e) * mp.exp((1-2*e)*log)


def cauchy(samples, phases, radius, max_power):
    return [sum(value*phase**(-p) for value, phase in zip(samples,phases,strict=True)) /
            (len(phases)*radius**p) for p in range(max_power+1)]


def relative(a,b):
    return abs(a-b)/max(1,abs(a),abs(b))


def scalar_and_transport_checks(table, report):
    radius = mp.mpf("0.0006")
    phases = [mp.exp(2*mp.pi*mp.j*k/16) for k in range(16)]
    eps = [radius*p for p in phases]
    worst = graph_gap = canonical_worst = error_ratio = mp.mpf(0)
    canonical_checks = scalar_checks = graph_checks = 0
    distinct = set()
    for name,path in POINTS:
        doc = json.loads(path.read_bytes())
        point = report["points"][name]
        chart = tuple(Q(c) for c in [1,*doc["native_event"]["coordinates"]])
        raw = {}
        for sector in point["sunsets_by_sector"].values():
            z, massive = number(sector["Q_squared"]), sector["massive"]
            key = (z, massive)
            if key not in raw:
                raw[key] = ([[(massive_integral(1,1,1,z,e,m) if massive else massless_integral(z,e)/(1+2*m))
                              for e in eps] for m in (0,1)])
            for samples,tag in zip(raw[key],("J","V"),strict=True):
                actual = cauchy([e*e*x for e,x in zip(eps,samples,strict=True)], phases,radius,2)
                for value, pair in zip(actual,sector[tag],strict=True):
                    worst = max(worst,relative(value,mp.mpc(*pair)))
                    scalar_checks += 1
                distinct.add((name,z,massive,tag))
        if name == "500_GeV":
            for g,receipt in report["signed_graphs_at_500_GeV"].items():
                _,weights,_ = source(g)
                samples = [mp.mpc(0)]*len(eps)
                for sector in table["sectors"]:
                    if sector["Q"] is None:
                        continue
                    label = point["sunsets_by_sector"][str(sector["mask"])]
                    jv = raw[(number(label["Q_squared"]),label["massive"])]
                    for row in sector["entries"]:
                        w = tuple(row["word"])
                        if w not in weights:
                            continue
                        a,b = (number(numeric_form(row[k],chart)) for k in ("J","V"))
                        coeffs = [mp.mpc(*weights[w][power]) for power in range(5)]
                        for i,e in enumerate(eps):
                            samples[i] += mp.polyval(coeffs[::-1], e) * (a*jv[0][i]+b*jv[1][i])
                actual = cauchy([e*e*x for e,x in zip(eps,samples,strict=True)],phases,radius,2)
                for value, pair in zip(actual,receipt["signed_laurent"],strict=True):
                    graph_gap = max(graph_gap,relative(value,mp.mpc(*pair)))
                    graph_checks += 1
        v12,_,v34,s,v15,m,h = map(Q,doc["top_crossed_paper_chart"])
        if m != 1 or [s,m+h+v12,m+v15,m+v34] != [Q(point["sunsets_by_sector"][str(mask)]["Q_squared"]) for mask in (26,152,84,148)]:
            raise ValueError("T1 scalar kinematic crossings disagree")
        canon = {r["published_row"]: r for r in doc["canonical"]}
        rows = {r:[] for r in range(1,9)}
        for i,e in enumerate(eps):
            factor = (1-3*e)*(2-3*e)*(1-2*e)
            rows[1].append(e**2*factor/(1-4*e)*raw[(number(m),True)][0][i])
            rows[4].append(e*factor/number(s)*raw[(number(s),False)][0][i])
            for z,first,second,sign in [(m+h+v12,3,2,-1),(m+v15,5,6,1),(m+v34,7,8,1)]:
                z = number(z)
                im = massive_integral(2,2,1,z,e)
                i0 = massive_integral(1,2,2,z,e)
                rows[first].append(e*e*z*im)
                rows[second].append(sign*e*e*(2*im-(z-1)*i0))
        for row,samples in rows.items():
            actual = cauchy(samples,phases,radius,4)
            for k,value in enumerate(actual):
                item = canon[row]["coefficients"][k]
                if item["weight"] != k:
                    raise ValueError("canonical transport orders changed")
                for prefix,err in [("","primary_error"),("alternate_","alternate_error")]:
                    de = mp.mpc(item[prefix+"re"],item[prefix+"im"])
                    canonical_worst = max(canonical_worst,relative(value,de))
                    # Explicit allowance for numerical Cauchy truncation and printed decimals.
                    error_ratio = max(error_ratio,abs(value-de)/(mp.mpf(item[err])+mp.mpf("1e-33")*max(1,abs(value))))
                    canonical_checks += 1
    if max(worst,graph_gap) > mp.mpf("1e-25") or canonical_worst > mp.mpf("1e-18") or error_ratio > 2:
        raise ValueError(f"independent scalar or transport mismatch: {worst}, {graph_gap}, {canonical_worst}, {error_ratio}")
    return {"unexpanded_scalar_laurent_checks":scalar_checks,
            "distinct_scalar_orders_within_endpoint":3*len(distinct),
            "distinct_scalar_orders_across_endpoints":3*len({x[1:] for x in distinct}),"max_scaled_scalar_difference":mp.nstr(worst,10),
            "unexpanded_signed_graph_checks":graph_checks,"max_scaled_graph_difference":mp.nstr(graph_gap,10),
            "T1_rows":list(range(1,9)),"T1_both_source_weight_0_to_4_checks":canonical_checks,
            "max_scaled_T1_difference":mp.nstr(canonical_worst,10),
            "max_T1_difference_over_transport_and_extraction_allowance":mp.nstr(error_ratio,10)}


def verify_parameter_integral():
    # Cheng-Wu gauge for the two massless lines: (y,1-y). Set
    # t=y(1-y)/(alpha_mass+y(1-y)). Gaussian means along Q are
    # t, (1-t)y, (1-t)(1-y). Integrate directly on both sides of the cut.
    e = mp.mpf(5)/16
    norm = -mp.gamma(2*e-1)
    scale = mp.quad(lambda y: (y*(1-y))**(-e), [0,mp.mpf('.5'),1])
    right = mp.quad(lambda y: y*(y*(1-y))**(-e), [0,mp.mpf('.5'),1])
    worst = mp.mpf(0)
    for z in map(mp.mpf,(-3,0,1,4)):
        points = [0,1/z,1] if z>1 else [0,mp.mpf('.5'),1]
        def integrand(t):
            if t == 0 or t == 1 or 1-z*t == 0:
                return 0
            f = 1-z*t
            phase = mp.exp(-mp.j*mp.pi*(1-2*e)) if f < 0 else 1
            return t**(e-1)*((1-t)*abs(f))**(1-2*e)*phase
        scalar = norm*scale*mp.quad(integrand,points)
        vec_mass = norm*scale*mp.quad(lambda t:t*integrand(t),points)
        vec_light = norm*right*mp.quad(lambda t:(1-t)*integrand(t),points)
        target = massive_integral(1,1,1,z,e)
        vector = massive_integral(1,1,1,z,e,1)
        worst = max(worst,relative(scalar,target),relative(vec_mass,vector),relative(vec_light,(target-vector)/2))
    if worst > mp.mpf("1e-22"):
        raise ValueError(f"Symanzik quadrature disagreement {worst}")
    return {"direct_parameter_integrals":12,"regulator":"5/16","massive_Q_squared":[-3,0,1,4],
            "max_scaled_parameter_difference":mp.nstr(worst,10)}


def threshold_test():
    largest = mp.mpf(0)
    for digits, gap in [(16,"1e-5"),(16,"1e-7"),(35,"1e-18"),(80,"1e-25")]:
        with mp.workdps(digits):
            z=mp.mpf(1)+mp.mpf(gap)
            j,v=sunset(z,True)
            found=[mp.im(j[-1]),mp.im(v[-1])]
        with mp.workdps(4*digits+40):
            t=mp.log(z)
            expected=[mp.pi*(t-mp.sinh(t)),-mp.pi*(z-1)**3/(6*z*z)]
            residual=max(abs(a-b)/abs(b) for a,b in zip(found,expected,strict=True))
            if residual > 20*mp.mpf(10)**(-digits):
                raise ValueError("loss of relative precision on the near-threshold cut")
            largest=max(largest,residual)
    return {"near_threshold_relative_cut_checks":8,"max_observed_relative_cut_residual":mp.nstr(largest,10)}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("physical",type=Path)
    p.add_argument("--table",type=Path,default=TABLE)
    args = p.parse_args()
    mp.mp.dps = 80
    start = perf_counter()
    raw = gzip.decompress(args.table.read_bytes())
    table = json.loads(raw)
    report = json.loads(args.physical.read_bytes())
    if report["table_uncompressed_sha256"] != hashlib.sha256(raw).hexdigest():
        raise ValueError("physical report and symbolic table digests differ")
    exact = verify_cartesian(table)
    t1 = perf_counter()
    results = scalar_and_transport_checks(table,report)
    t2 = perf_counter()
    parameter = verify_parameter_integral()
    print(json.dumps({**exact,**results,**parameter,**threshold_test(),"exact_rule_validation_seconds":t1-start,
                      "hypergeometric_and_DE_validation_seconds":t2-t1,
                      "parameter_quadrature_seconds":perf_counter()-t2,"overall_seconds":perf_counter()-start},indent=2))


if __name__ == "__main__":
    main()
