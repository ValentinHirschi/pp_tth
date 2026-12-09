"""Check stable-ID registries and the numerical coverage of the public fixed-event benchmark."""
from assembly import MEASURES, project, transported, vector_check
from inventory import BENCH, BOX_IDS, BOX_PAIR, SHARED, by_id, read, require
from words import word


def membership(selected, routes):
    orbits = by_id(read(BENCH / "two-loop-gg-flavour-orbits.json.gz")["groups_with_light_traces"],"representative_id")
    old = read(BENCH / "two-loop-gg-short-light-union.json.gz")
    old_ids = set(old["factorized"]) | set(old["short"])
    ids = {g["id"] for g in selected}
    new = {g["id"] for g in selected if g["new"]}
    words = {}
    for g in selected:
        members = orbits[g["id"]]["members"]
        require(g["members"]==[m["id"] for m in members] and [m["ordered_light_pdgs"] for m in members]==[[i] for i in range(1,6)],
                "Incorrect five-flavour assignment for directed stable ID")
        require(g["weight"]=="InternalFermionLoopSign(-1)*ExternalFermionOrderingSign(1)/AutG(1)", "Incorrect native closed-loop or symmetry factor")
        words[g["id"]] = word(routes[g["id"]])
    pairs = [w.split(" x ") for w in words.values()]
    require(len({tuple(p) for p in pairs})==33 and len({p[0] for p in pairs})==3 and len({p[1] for p in pairs})==11,
            "Directed grid is not the full Cartesian product")
    def expand(group):
        return {m["id"] for gid in group for m in orbits[gid]["members"]}
    phys,old_phys = expand(ids),expand(old_ids)
    require(len(phys)==165 and len(expand(new))==155 and len(old_phys)==350 and len(old_phys|phys)==505,
            "Unexpected full physical-flavour union")
    require(ids & old_ids==SHARED and phys & old_phys==expand(SHARED) and not expand(new) & old_phys,"Incorrect native-ID intersection")
    groups = orbits.values()
    mixed = {m["id"] for g in groups if g["closed_heavy_trace_count"]>0 for m in g["members"]}
    two_light = {m["id"] for g in groups if g["light_trace_count"]==2 for m in g["members"]}
    published_mixed = {r["id"] for r in read(BENCH / "two-loop-gg-mixed-parents.json")["parents"]}
    require(len(mixed)==250 and len(two_light)==150 and len(published_mixed)==50 and not phys & (mixed|two_light|published_mixed),
            "Overlap with previous heavy/light selections")
    # The eight-line native registry supplies actual graph IDs. Its generation labels agree with the six-box release.
    eight_lines = read(BENCH / "two-loop-eight-line-classification.json")["eight_line_fixed_label_families"]
    indexed = {g["id"]:g["name"] for family in eight_lines for g in family["graphs"]}
    require(all(indexed.get(g)==name for name,g in BOX_IDS.items()), "Six-box identity differs from eight-line native registry")
    extra_box_scan_id = "3ad7f165573015c917fa94c494825cbe"
    require(routes[extra_box_scan_id]["name"]=="D0940" and routes[BOX_IDS["D0934"]]["name"]=="D0934",
            "Historical six-box scan does not match the one-flavour generator namespace")
    require(set(BOX_IDS.values()).isdisjoint(ids) and BOX_PAIR.isdisjoint(ids) and
            not (expand(BOX_IDS.values())|expand(BOX_PAIR)) & phys,
            "Overlap with published box projections")
    require(set(old["factorized"]).isdisjoint(ids) and len(expand(old["factorized"]))==140, "Overlap with ghost/pure-gluon group")
    union=old_ids|ids
    ghost={g for g in union if orbits[g]["ghost_trace_count"]==1}
    prior_ghost={g for g,row in old["factorized"].items() if row["class"]=="ghost_light"}
    require(ghost==prior_ghost and len(ghost)==12 and len(union-ghost)==89 and
            all(orbits[g]["light_trace_count"]==1 and orbits[g]["closed_heavy_trace_count"]==0 and
                orbits[g]["ghost_trace_count"] in (0,1) for g in union),"Wrong trace content of the 101-graph union")
    return words, {
        "one_light_no_closed_top_or_ghost_census":381, "open_top_words":sorted({p[1] for p in pairs}),
        "directed_light_structures":sorted({p[0] for p in pairs}), "old70_ids":sorted(old_ids),
        "current33_ids":sorted(ids), "new31_ids":sorted(new), "shared_two_ids":sorted(SHARED),
        "unique101_ids":sorted(union), "unique101_with_one_ghost_trace":sorted(ghost),
        "five_flavour_assignments":{"new":155,"current":165,"prior":350,"overlap":10,"union":505},
        "other_native_id_screens":{"published_six_light_boxes":BOX_IDS,"charge_conjugate_pair":sorted(BOX_PAIR),
                                   "mixed_parent_ids":50,"heavy_light_orbit_ids":250,"two_light_orbit_ids":150},
        "six_box_display_names":{g:{"six_box_release":label,"full_five_flavour_down":orbits[g]["members"][0]["name_in_full_run"]}
                                 for label,g in BOX_IDS.items()},
        "shared_display_names":{g:{"linear_one_flavour":orbits[g]["name_in_linear_one_flavour_run"],
                                   "full_five_flavour_down":orbits[g]["members"][0]["name_in_full_run"]} for g in sorted(SHARED)},
        "historical_extra_id_in_box_screen":extra_box_scan_id,
        "historical_missing_id_in_box_screen":BOX_IDS["D0934"]}


def historical_invariance(runs):
    base = runs["archived_N34"]
    result = {}
    for label in ("rotated","linear"):
        record = runs["archived_N34_"+label]
        require(record["basis"] == ("linear" if label=="linear" else "helicity"),"Wrong polarization-basis control")
        require(record["rotation_seed"] == ("7" if label=="rotated" else None),"Wrong spatial rotation control")
        require(record["graphs"].keys()==base["graphs"].keys(),"Control graph inventory changed")
        diffs = {}
        for m in MEASURES:
            diffs[m] = vector_check(record["total"][m],base["total"][m],"Previous rotation/basis total differs",3e-18)
        result[label]=diffs
    return result


def per_graph_stability(archive, extra, key, gid):
    base = "archived" if key=="archived_mu1" else key
    runs = archive["runs"]
    central = runs[base]["graphs"][gid]
    n34 = runs[base+"_N34"]["graphs"][gid]
    lam = (runs.get(base+"_N34_lambda4") or extra[base+"_N34_lambda4"])["graphs"][gid]
    high = extra[base+"_N52_lambda6"]["graphs"][gid]
    if key=="archived_mu1":
        ratio = 1/runs["archived"]["mu2_GeV2"]
        central,n34,lam,high = [transported({gid:r},ratio)[gid] for r in (central,n34,lam,high)]
    out = {}
    for m in MEASURES:
        p,q,l,h = [project(r,m) for r in (central,n34,lam,high)]
        a,b = ([abs(x-y) for x,y in xy] for xy in (zip(p,q),zip(q,l)))
        out[m]={"N44_minus_N34_abs":a,"N34_contour_abs":b,
                "archive_per_graph_max_components":[max(x,y) for x,y in zip(a,b)],
                "N52_lambda6_minus_N44_production_abs":[abs(x-y) for x,y in zip(h,p)]}
    return out


def add_floors(entries):
    for point, row in entries.items():
        for m in MEASURES:
            u = row["stability_new31"][m]
            # Conditional on the stored binary64 graph coefficients. This bounds a naive sum's rounding only.
            eps = 2.**-53
            u["31_term_summation_roundoff_scale"] = [30*eps/(1-30*eps)*v for v in u["sum_abs_graph_coefficients"]]
            finite = abs(row["new31"][m][4])
            u["finite_relative_subtotal_variation"]=u["subtotal_sum_of_absolute_variations"][4]/finite
            u["finite_relative_refinement"]=u["N52_lambda6_minus_N44_production_abs"][4]/finite
            raw33 = abs(row["current33"][m][4])
            u["finite_cancellation_31_plus_shared2"]=(abs(row["new31"][m][4])+abs(row["shared2"][m][4]))/raw33
            u["current33_finite_relative_if_shared2_fixed"] = u["subtotal_sum_of_absolute_variations"][4]/abs(row["current33"][m][4])
            if "unique101" in row:
                u["union_finite_refinement_relative_if_old70_fixed"] = u["N52_lambda6_minus_N44_production_abs"][4]/abs(row["unique101"][m][4])
