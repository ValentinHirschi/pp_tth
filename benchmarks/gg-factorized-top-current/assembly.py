"""Join the graph projections by native ID, assemble signed subtotals and measure their pointwise stability."""
import math
from collections import Counter
from decimal import Decimal, localcontext

from inventory import BENCH, SHARED, published_module, read, require
from kernel_replay import GAMMA, ORDERS, complex_rows, exponential, sum_rows

POINTS = ("archived", "archived_mu1", "le4", "q5zr")
MEASURES = ("raw", "exp")


def near(a, b, absolute=3e-19, relative=3e-14):
    return abs(a-b) <= absolute + relative*max(abs(a), abs(b))


def project(row, measure):
    return list(map(float, row[measure]))


def vector_check(x, y, context, absolute=3e-19, relative=3e-14):
    require(len(x) == len(y) and all(near(a,b,absolute,relative) for a,b in zip(x,y)), context)
    return [abs(a-b) for a,b in zip(x,y)]


def check_projection(row):
    raw, exp = (project(row,m) for m in MEASURES)
    require(len(raw) in (5, 6), "Wrong Laurent depth")
    vector_check(raw, [2*z.real for z in complex_rows(row["complex_raw"])], "Wrong 2 Re projection", 2e-22)
    vector_check(exp, exponential(raw,2*GAMMA), "Wrong two-loop exponential convention", 2e-19)


def total(graphs, ids, measure, size):
    # Decimal preserves the input digits of both independent old releases until the final rounding.
    with localcontext() as ctx:
        ctx.prec = 80
        return [float(sum(Decimal(str(graphs[gid][measure][i])) for gid in sorted(ids))) for i in range(size)]


def both(graphs, ids, size):
    return {m: total(graphs,ids,m,size) for m in MEASURES}


def complex_totals(graphs, ids, size):
    raw = sum_rows([complex_rows(graphs[gid]["complex_raw"])[:size] for gid in sorted(ids)])
    return {m:[[z.real,z.imag] for z in values] for m,values in
            (("raw",raw),("exp",exponential(raw,2*GAMMA)))}


def imaginary_projections(graphs):
    out = {}
    for g,row in graphs.items():
        raw = complex_rows(row["complex_raw"])
        out[g]={"raw":[2*z.imag for z in raw],"exp":[2*z.imag for z in exponential(raw,2*GAMMA)]}
    return out


def difference_rows(a, b, ids, size=6):
    return {m: [max(abs(float(a[g][m][i])-float(b[g][m][i])) for g in ids) for i in range(size)] for m in MEASURES}


def event_check(run, expected, scale):
    pt = run["event"]
    require(pt == expected and near(run["mu2_GeV2"],scale,1e-10,0), "Mismatched event, mass or scale")
    p = pt["momenta_GeV"]
    dot = lambda u,v: u[0]*v[0]-sum(x*y for x,y in zip(u[1:],v[1:]))
    require(len(p)==5 and all(len(v)==4 for v in p), "Expected five four-momenta")
    require(max(abs(p[0][i]+p[1][i]-p[2][i]-p[3][i]-p[4][i]) for i in range(4)) < 5e-10, "Momentum not conserved")
    require(max(abs(dot(v,v)-m*m) for v,m in zip(p,(0,0,pt["mt_GeV"],pt["mt_GeV"],pt["mh_GeV"]))) < 1e-8, "Wrong external mass shell")
    return [2*dot(p[0],p[1]), 2*dot(p[0],p[2]), 2*dot(p[1],p[2]), 2*dot(p[0],p[3]), 2*dot(p[1],p[3])]


def expected_events(fixtures):
    old = next(e for e in read(BENCH / "two-loop-complete-mixed-gg.json")["points"] if e["point"]=="archived")
    archived = {**{k:old[k] for k in ("mt_GeV","mh_GeV","momenta_GeV")}, "name":"archived"}
    result = {"archived":archived, "archived_mu1":archived}
    for key in ("le4","q5zr"):
        pt = read(fixtures / f"{key}-point.json")
        result[key] = {k:pt[k] for k in archived}
    return result


def checked_old(inputs, packed, key):
    old_check = published_module("check-two-loop-gg-short-light-union.py")
    if key == "archived":
        require(old_check.combine(packed)["unique_union"] == packed["expected_union"], "Original 70-graph verification failed")
    prior = {}
    for source in ("factorized","short"):
        rows = inputs[source]
        require(set(rows) == set(packed[source]), "Different old graph IDs between scales")
        for gid, row in rows.items():
            check_projection(row)
            require(row["class"] == packed[source][gid]["class"], "Changed old graph class")
            if key == "archived":
                require(all([Decimal(str(x)) for x in row[m][:5]] == [Decimal(x) for x in packed[source][gid][m]]
                            for m in MEASURES), "Original signed graph disagrees with the tracked 70-graph benchmark")
        prior[source] = {g: {**row, **{m: row[m][:5] for m in MEASURES}} for g,row in rows.items()}
    report = old_check.combine({"scope": packed["scope"], **prior})
    common = prior["factorized"].keys() & prior["short"].keys()
    # The existing release selects the ghost/pure-gluon source for the original ten shared graphs.
    old = {**prior["short"], **prior["factorized"]}
    deltas = difference_rows(prior["factorized"],prior["short"],common,5)
    complex_delta = [max(abs(complex_rows(prior["factorized"][g]["complex_raw"])[i] -
                             complex_rows(prior["short"][g]["complex_raw"])[i]) for g in common) for i in range(5)]
    require(max(complex_delta)<3e-20, "Prior overlap differs in complex interference")
    return old, {"prior_overlaps": sorted(common), "scaleless_in_prior_overlap":report["scaleless_overlap_ids"],
                 "beam_reference_zeros_in_prior_overlap":report["polarization_zero_overlap_ids"],
                 "prior_overlap_max_abs_by_order":{**deltas,"complex_raw":complex_delta}}


def transported(rows, ratio):
    scale = 2*math.log(ratio)
    return {gid:{m:[z.real for z in exponential(project(row,m),scale)] for m in MEASURES} for gid,row in rows.items()}


def uncertainty(runs, key, additionally=None, imaginary=False):
    # First difference changes N_box only. Second changes the contour at N34, including triangles and bubbles.
    # At mu2=1 the fixed-event two-loop exponential acts on each variant before taking differences.
    base = "archived" if key == "archived_mu1" else key
    central = runs[key]["graphs"]
    base_central = runs[base]["graphs"]
    n = runs[base+"_N34"]["graphs"]
    l = runs.get(base+"_N34_lambda4",{}).get("graphs")
    if additionally and base+"_N34_lambda4" in additionally:
        l = additionally[base+"_N34_lambda4"]["graphs"]
    if imaginary:
        central,base_central,n = (imaginary_projections(rows) for rows in (central,base_central,n))
        l = imaginary_projections(l) if l is not None else None
    ids = set(central)
    require(ids == set(n) and (l is None or ids <= l.keys()), "Missing quadrature-control graph")
    comparison_central = base_central
    if key == "archived_mu1":
        ratio = runs[key]["mu2_GeV2"]/runs[base]["mu2_GeV2"]
        comparison_central,n,l = (transported(x,ratio) for x in (base_central,n,l))
    output = {}
    for m in MEASURES:
        norm = total(comparison_central,ids,m,6)
        small = total(n,ids,m,6)
        contour = None if l is None else total(l,ids,m,6)
        cn = [abs(a-b) for a,b in zip(norm,small)]
        cl = None if contour is None else [abs(a-b) for a,b in zip(small,contour)]
        joint = cn if cl is None else [x+y for x,y in zip(cn,cl)]
        individual = {}
        for gid in sorted(ids):
            q = [abs(a-b) for a,b in zip(project(comparison_central[gid],m),project(n[gid],m))]
            d = None if l is None else [abs(a-b) for a,b in zip(project(n[gid],m),project(l[gid],m))]
            individual[gid] = [max(a,b) for a,b in zip(q,d)] if d is not None else q
        output[m] = {"N44_minus_N34_abs":cn, "N34_deformation_abs":cl, "subtotal_sum_of_absolute_variations":joint,
                     "per_graph_largest_component_max_over_ids":[max(v[i] for v in individual.values()) for i in range(6)],
                     "sum_abs_graph_coefficients":[sum(abs(float(central[g][m][i])) for g in ids) for i in range(6)]}
        if additionally and base+"_N52_lambda6" in additionally:
            high = additionally[base+"_N52_lambda6"]["graphs"]
            if imaginary:
                high = imaginary_projections(high)
            if key == "archived_mu1":
                high = transported(high,ratio)
            refined = total(high,ids,m,6)
            output[m]["N52_lambda6_minus_N44_production_abs"] = [abs(x-y) for x,y in zip(refined,norm)]
    return output


def assemble(archive, analytic, selection, fixtures, extra=None):
    new = {r["id"] for r in selection if r["new"]}
    current = {r["id"] for r in selection}
    packed = read(BENCH / "two-loop-gg-short-light-union.json.gz")
    old_ids = set(packed["short"]) | set(packed["factorized"])
    require(len(new)==31 and len(current)==33 and current & old_ids == SHARED and not new & old_ids, "Selections are not disjoint")
    runs = archive["runs"]
    events = expected_events(fixtures)
    out = {}
    prior_rows = {}
    for key in POINTS:
        run = runs[key]
        pt = events[key]
        invariants = event_check(run,pt,1 if key=="archived_mu1" else pt["mt_GeV"]**2)
        if key in ("le4","q5zr"):
            rat = read(fixtures / f"{key}-point.json")["rational_inputs"]
            vector_check(invariants,[float(rat[k]) for k in ("s","y13","y23","y14","y24")],"Rational inputs disagree with four-momenta",1e-8,0)
        require(run["basis"] == "helicity" and run["rotation_seed"] is None, "Wrong published external polarization basis")
        rows = run["graphs"]
        require(set(rows)==new, "Wrong 31 directed IDs")
        require(set(analytic[key]) == SHARED, "Independent overlap must comprise both shared IDs")
        for g in list(rows.values()) + list(analytic[key].values()):
            check_projection(g)
        new_total = both(rows,new,6)
        for m in MEASURES:
            vector_check(new_total[m],run["total"][m],"Inconsistent graphwise historical total")
        require(max(abs(x) for x in new_total["raw"][:2]) < 3e-22, "High poles did not cancel")
        if "group_first" in run:
            group = run["group_first"]
            vector_check(new_total["raw"],group["raw"],"Prior group-first sum disagrees")
            seen = []
            for fam in group["families"]:
                seen.extend(fam["ids"])
                vector_check(total(rows,fam["ids"],"raw",6),fam["raw"],"Prior family-first sum disagrees")
            require(set(seen)==new and len(seen)==31, "Prior families do not partition all 31 graphs")
        common = analytic[key]
        if key in archive["prior"]:
            prior_shared = {g:archive["prior"][key]["short"][g] for g in SHARED}
            for g in SHARED:
                for m in MEASURES:
                    vector_check(project(common[g],m),project(prior_shared[g],m),"Closed-form overlap fails earlier short graphs")
            common = prior_shared
        prior_and_current = {**rows, **common}
        curr = both(prior_and_current,current,6)
        require(abs(curr["raw"][2])<2e-20,"The 33-graph double pole is not cancelled by the two shared graphs")
        groups = {}
        for light,lines in sorted({(r["light"],r["top_lines"]) for r in selection}):
            family_ids = {r["id"] for r in selection if (r["light"],r["top_lines"])==(light,lines)}
            groups[f"{light}_top{lines}"] = both(prior_and_current,family_ids,6)
        for n in (2,3,4):
            require(abs(groups[f"bubble_top{n}"]["raw"][2] + groups[f"triangle_top{n}"]["raw"][2]) < 2e-20,
                    "Double pole fails to cancel by top topology")
        entry = {"event":pt,"invariants_s_y13_y23_y14_y24_GeV2":invariants,"mu2_GeV2":run["mu2_GeV2"],
                 "born_GeV_minus2":run["born"], "new31":new_total, "shared2":both(common,SHARED,6),
                 "current33":curr,"current_by_light_and_top_lines":groups, "physical_kernel_count":run["family_count"],
                 "physical_kernel_dimensions":dict(Counter(run["family_dimensions"])), "original_seconds":run["historical_seconds"],
                 "stability_new31":uncertainty(runs,key,extra),
                 "stability_2Im_new31":uncertainty(runs,key,extra,imaginary=True),
                 "complex_new31":complex_totals(rows,new,6),"complex_shared2":complex_totals(common,SHARED,6),
                 "complex_current33":complex_totals(prior_and_current,current,6)}
        if key in ("archived","archived_mu1"):
            old, overlap = checked_old(archive["prior"][key],packed,key)
            prior_rows[key] = old
            unique = {**old,**rows}
            require(len(unique)==101 and set(unique)==old_ids|current and not old.keys() & rows.keys(),"Incorrect combined graph keys")
            union = both(unique,unique,5)
            entry.update({"old70":both(old,old,5),"unique101":union,"old_overlap_checks":overlap})
            entry["complex_old70"] = complex_totals(old,old,5)
            entry["complex_unique101"] = complex_totals(unique,unique,5)
            for m in MEASURES:
                vector_check(union[m],[2*z[0] for z in entry["complex_unique101"][m]],"Complex and signed old/new union disagree")
                alternative = [x+y-z for x,y,z in zip(entry["old70"][m],curr[m],entry["shared2"][m])]
                vector_check(union[m],alternative,"Two shared graph contributions counted incorrectly")
                conditional = entry["stability_new31"][m]["subtotal_sum_of_absolute_variations"]
                entry["stability_new31"][m]["union_relative_if_old70_fixed"] = [
                    abs(dx/x) if abs(x)>1e-20 else None for dx,x in zip(conditional,union[m])]
        out[key] = entry
    scale = out["archived_mu1"]["mu2_GeV2"]/out["archived"]["mu2_GeV2"]
    evolved = transported(runs["archived"]["graphs"],scale)
    differences = difference_rows(evolved,runs["archived_mu1"]["graphs"],new)
    evolved_prior = transported(prior_rows["archived"],scale)
    prior_differences = difference_rows(evolved_prior,prior_rows["archived_mu1"],old_ids,5)
    for m in MEASURES:
        require(max(differences[m]) < 5e-18, "Scale transport failed per directed graph")
        require(max(prior_differences[m]) < 2e-18, "Scale transport failed for a prior unique graph")
        vector_check(out["archived_mu1"]["unique101"][m],exponential(out["archived"]["unique101"][m],2*math.log(scale)),
                     "Scale transport failed for the 101-graph union",2e-17)
        out["archived_mu1"].setdefault("direct_scale_change_max_abs_per_order",{})[m]=differences[m]
        out["archived_mu1"].setdefault("old70_direct_scale_change_max_abs_per_order",{})[m]=prior_differences[m]
    return out
