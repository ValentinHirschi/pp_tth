"""Numerical comparisons for the two-loop graph products and the independent one-loop controls."""
import math
from collections import Counter, defaultdict

from assembly import MEASURES, difference_rows, project, vector_check
from inventory import SHARED, require
from kernel_replay import GAMMA, ORDERS, complex_rows, exponential, replay, sum_rows


def graph_deltas(left, right):
    """Maximum absolute difference for each order, across all directed IDs. Keep separate real and imaginary residuals."""
    require(left.keys() == right.keys(), "Graphwise comparison has a missing or extra ID")
    raw = difference_rows(left,right,left)
    raw.update({component:[max(abs(getattr(complex_rows(left[g]["complex_raw"])[i]-complex_rows(right[g]["complex_raw"])[i],component))
                               for g in left) for i in range(6)] for component in ("real","imag")})
    return raw


def compare_madloop(native, madloop, point):
    rows = {k.split("|")[1]:v for k,v in madloop["rows"].items() if k.split("|")[0]==point}
    require(rows.keys()==native.keys() and len(rows)==17, "Incomplete physical Born/loop helicity projection")
    modes = ("mode2","mode3")
    stats = {}
    zero_born = 0
    for h, ml in rows.items():
        born = ml["mode2"][0]
        a = native[h]
        vector_check([a[0]],[born],f"Born disagrees with MadLoop for {point}/{h}",absolute=1e-20,relative=8e-14)
        if h != "sum" and born == 0:
            zero_born += 1
        for part, (mode, name) in enumerate(zip(modes,("real","imag"))):
            if mode=="mode3":
                require(ml[mode][0]==born, "MadLoop real and imaginary projection have different Born")
            for i,order in enumerate((-2,-1,0),1):
                reference, value = ml[mode][i], a[i][part]
                delta = abs(reference-value)
                limit = 2e-12 if order==-2 else (1e-10 if order==-1 else 1e-4)
                # Absolute scale is the Born for a vanishing pole. Resonant cancellations can make a component zero.
                require(delta <= 1e-15*born + limit*max(abs(reference), 1e-9*born) + 1e-28,
                        f"MadLoop discrepancy for {point}/{h}/{name}/{order}")
                key = f"{name}_{order}"
                st = stats.setdefault(key,{"max_helicity_abs":0., "max_nonzero_helicity_relative":0.})
                if h=="sum":
                    st["sum_native"],st["sum_madloop"],st["sum_abs"] = value,reference,delta
                    st["sum_relative"] = delta/abs(reference) if reference else None
                    st["sum_Born_scaled_abs"] = delta/born
                else:
                    st["max_helicity_abs"] = max(st["max_helicity_abs"],delta)
                    if reference:
                        st["max_nonzero_helicity_relative"] = max(st["max_nonzero_helicity_relative"],delta/abs(reference))
    require(zero_born==8, "Unexpected massless incoming-helicity selection")
    return stats


def current_checks(weights, grid, run, analytic, selected, words):
    rows = weights["graphs"]
    require(weights["event"]==run["event"]==grid["event"],"Physical current at the wrong event")
    require(weights["mu2_GeV2"]==run["mu2_GeV2"]==grid["mu2_GeV2"],"Physical current at the wrong scale")
    require(weights["basis"]==run["basis"]==grid["basis"]=="helicity","Physical current at the wrong reference")
    require(weights["quadrature"]==grid["quadrature"] and weights["quadrature"] ==
            {"N_box":44,"N_triangle":64,"N_bubble":80,"N_face":64,"lambda":[1,8,8]}, "Different production quadrature")
    dimensions = Counter(len(f["A_GeV2"]) for f in weights["families"].values())
    require(dimensions==Counter(run["family_dimensions"]),"Incorrect number of physical kernel sets")
    require(len(set(grid["top_colour"]))==11, "Missing colour-dressed top tensor")
    fresh = {g:r["graphwise"] for g,r in rows.items()}
    projected = grid["graphs"]
    require(fresh.keys()==projected.keys() and len(fresh)==33,"Incomplete set of 33 physical-current comparisons")
    for g in fresh:
        for m in MEASURES:
            vector_check(project(fresh[g],m),project(projected[g],m),"3 x 11 physical contraction differs",3e-18)
    assembled, joined, per_family_delta = replay(weights,selected,words)
    for g, single in assembled.items():
        vector_check(single,complex_rows(fresh[g]["complex_raw"]),"Independent graphwise weight contraction disagrees",3e-18)
        vector_check(single,complex_rows(projected[g]["complex_raw"]),"Per-graph physical-current tensor disagrees",3e-18)
    check_joined = sum_rows([complex_rows(fresh[g]["complex_raw"]) for g in sorted(fresh)])
    joint_difference = vector_check(joined,check_joined,"Inconsistent same-kernel-before-contraction sum",3e-18)
    originals = run["graphs"]
    historic = {g:fresh[g] for g in originals}
    for g in originals:
        for m in MEASURES:
            vector_check(project(historic[g],m),project(originals[g],m),"Graph result changed in fresh full generation",3e-18)
        vector_check(complex_rows(historic[g]["complex_raw"]),complex_rows(originals[g]["complex_raw"]),"Changed imaginary component",3e-18)
    for g, prior in analytic.items():
        for m in MEASURES:
            vector_check(project(fresh[g],m),project(prior,m),"Independent massive self-energy/light-bubble mismatch",3e-18,2e-11)
        vector_check(complex_rows(fresh[g]["complex_raw"]),complex_rows(prior["complex_raw"]),"Independent massive insertion has different phase",3e-18,2e-11)
    signed = {g:{"complex_raw":[[z.real,z.imag] for z in s],"raw":[2*z.real for z in s],
                 "exp":[2*z.real for z in exponential(s,2*GAMMA)]} for g,s in assembled.items()}
    for g, row in signed.items():
        vector_check(row["exp"],fresh[g]["exp"],"Kernel reconstruction disagrees in exponential measure",3e-18)
    top_pole = defaultdict(list)
    for g,r in fresh.items():
        top_pole[words[g].split(" x ")[1]].append(r["raw"][2])
    require(max(abs(math.fsum(p)) for p in top_pole.values())<1e-20, "Each matched top topology must cancel its double pole")
    return {"graphwise_vs_historical31_max_abs":graph_deltas(historic,originals),
            "graphwise_vs_closed_form2_max_abs":graph_deltas({g:fresh[g] for g in SHARED},analytic),
            "graphwise_vs_product33_max_abs":graph_deltas(fresh,projected),
            "group_first_vs_graphwise_complex_abs":joint_difference, "worst_family_commutation_complex_abs":per_family_delta,
            "kernel_vs_direct_max_abs_by_order":graph_deltas(signed,fresh),
            "double_pole_max_abs_after_each_three_light_topologies":max(abs(math.fsum(p)) for p in top_pole.values()),
            "fresh_preparation_seconds":weights["timing_seconds"]}


def gauge(standard, changed, all_ids, signed_interval=(.02,.025)):
    new, pair = all_ids-SHARED, SHARED
    require(standard["event"]==changed["event"] and standard["basis"]=="helicity" and changed["basis"]=="helicity_ref_top",
            "Different events or wrong reference polarization")
    def group(doc, ids):
        return sum_rows([complex_rows(doc["graphs"][g]["complex_raw"]) for g in sorted(ids)])
    def distance(old, alt, denominator):
        return [abs(b-a)/abs(d) if abs(d)>1e-19 else None for a,b,d in zip(old,alt,denominator)]
    n, na = group(standard,new),group(changed,new)
    o, oa = group(standard,pair),group(changed,pair)
    c, ca = group(standard,all_ids),group(changed,all_ids)
    scale = [max(abs(a),abs(b)) for a,b in zip(n,o)]
    finite_real = abs((na[4]-n[4]).real/n[4].real)
    require(signed_interval[0] < finite_real < signed_interval[1], "31-graph reference sensitivity changed")
    require(all(abs(z-y) < 3e-20+8e-14*d for z,y,d in zip(c[2:5],ca[2:5],scale[2:5])),
            "33-graph reference comparison failed")
    return {"new31_signed_2Re_shift":[2*(b-a).real for a,b in zip(n,na)],
            "new31_relative_2Re_shift":distance([z.real for z in n],[z.real for z in na],[z.real for z in n]),
            "new31_relative_complex_shift":distance(n,na,n),
            "shared2_signed_2Re_shift":[2*(b-a).real for a,b in zip(o,oa)],
            "current33_signed_2Re_shift":[2*(b-a).real for a,b in zip(c,ca)],
            "current33_complex_shift_over_larger_31_or_2_complex":distance(c,ca,scale),
            "current33_relative_2Re_shift":distance([z.real for z in c],[z.real for z in ca],[z.real for z in c]),
            "current33_relative_complex_shift":distance(c,ca,c),
            "opposite_beam_denominators":{"abs_signed_2Re_new31":[abs(2*z.real) for z in n],
                "abs_complex_new31":[abs(z) for z in n],"largest_abs_complex_new31_or_shared2":scale,
                "abs_signed_2Re_current33":[abs(2*z.real) for z in c],"abs_complex_current33":[abs(z) for z in c]},
            "complex_raw_interferences":{label:{cut:[[z.real,z.imag] for z in rows] for cut,rows in
                zip(("new31","shared2","current33"),groups)} for label,groups in
                (("opposite_beam",(n,o,c)),("top_momentum",(na,oa,ca)))}}


def ward_check(grid):
    mass = grid["event"]["mt_GeV"]
    ward = grid["ward"]
    vector_check(ward["-1"]["signed_bare_mass_insertion"],[0.,-3*mass/(16*math.pi**2)],"Wrong analytic sign or residue",1e-13,0)
    for k, bound in (("-1",1e-10),("0",1e-4),("1",1e-3)):
        row = ward[k]
        require(row["bare_plus_counterterm_over_largest"] < bound and row["reversed_counterterm_over_largest"]>.1,
                "Ward residual/wrong-sign control failed for fixed mass insertion")
    return ward


def historical_controls(archive, madloop):
    c = archive["controls"]
    original = c["madloop-topcurrent/topcurrent-madloop.json"]
    require(len(original["rows"])==5*17 and len(madloop["rows"])==7*17 and madloop["generated"]==
            {"born":2,"loops":11,"r2":6,"uv":32}, "Wrong independent oracle inventory")
    require(madloop["selector"]=="set(loop_pdgs)==set([6,21])" and madloop["cuttools_loop_numbers"]==list(range(1,12)) and
            set(madloop["r2_couplings"])=={"R2_GQQ","R2_QQQ","R2_QQT","R2_TTH"},"Wrong MadLoop subset or rational terms")
    for hel, vals in original["rows"].items():
        for mode in ("mode2","mode3"):
            vector_check(vals[mode],madloop["rows"][hel][mode],"Regenerated MadLoop control differs from the archive",1e-18,1e-12)
    native = c["qq_topcurrent_native.json"]
    measured = {}
    for point, data in native.items():
        out = {}
        for i,mode in enumerate(("mode2","mode3")):
            target = madloop["rows"][point+"|sum"][mode]
            val = data[("two_re","two_im")[i]]
            out[("2Re","2Im")[i]]=[abs(val[k]-target[j])/abs(target[j]) if target[j] else abs(val[k])/target[0]
                                     for j,k in enumerate(("-2","-1","0"),1)]
            for j,k in enumerate(("-2","-1","0")):
                reported = c["madloop_comparison.json"][point][("re","im")[i]+"_"+k+"_rel_diff"]
                vector_check([reported],[out[("2Re","2Im")[i]][j]],"Archived MadLoop diagnostic disagrees",3e-17,1e-10)
        measured[point]=out
    high_energy = c["qq_topcurrent_sqrt1200_N44.json"]
    refined = {}
    for mode, component, name in (("mode2","two_re","2Re"),("mode3","two_im","2Im")):
        target = madloop["rows"]["sqrt1200|sum"][mode]
        vector_check([high_energy["born"]],[target[0]],"1.2 TeV N44 Born differs from the independent oracle")
        refined[name] = [abs(high_energy[component][k]-t)/abs(t) if t else abs(high_energy[component][k])/target[0]
                         for k,t in zip(("-2","-1","0"), target[1:])]
        require(refined[name][2] < measured["sqrt1200"][name][2], "High-energy N44 control did not improve finite agreement")
    return {"generated":madloop["generated"],"r2_couplings":madloop["r2_couplings"],"matched_historical_projectors":5*17*2,
            "fresh_projectors":7*17*2,"generation_build_evaluation_wall_seconds":madloop["generation_build_evaluation_wall_seconds"],
            "archived_native_N34_MadLoop_relative_by_order":measured,
            "archived_native_1200GeV_N44_MadLoop_relative_by_order":refined,
            "archived_soft_box_eikonal_six_max_relative":max(r["max_rel_diff_eps-2_to_0"] for r in c["checks.json"]["6_soft_boxes_ibp_vs_eikonal"]),
            "archived_soft_box_eikonal_six_epsilon1_over_largest_pole_or_finite":
                max(r["eps1_rel_diff"] for r in c["checks.json"]["6_soft_boxes_ibp_vs_eikonal"]),
            "archived_22_ghost_calibrations":c["checks.json"]["2_ghost_campaign_calibration"],
            "archived_reference":c["checks.json"]["7_reference_vector_gauge"],
            "archived_short_precision":archive["short_precision"]}


def check_direct_box(weights, direct):
    """Replay every available direct moment and its independent graph contraction."""
    from kernel_replay import contract_terms
    name = direct["family"]
    family = weights["families"][name]
    require(direct["A_GeV2"]==family["A_GeV2"] and direct["direct_N"]==44 and direct["deformation"]==8 and
            direct["monomials"]==20,"Direct-box family or contour mismatch")
    moments = direct["direct_moments"]
    rec = family["powers"]["-2"]
    require(set(moments)==set(map(str,range(5))),"Missing direct box Laurent order")
    measured={}
    for k in moments:
        xs,ys = complex_rows(moments[k]),complex_rows(rec[k])
        require(len(xs)==len(ys)==20,"Incomplete degree-three moments")
        individual=max(abs(x-y)/abs(y) for x,y in zip(xs,ys))
        require(individual<1e-9,"Direct numerical box disagrees with the IBP-reduced moments")
        vector_check([individual],[direct["moments"][k]["maximum_individual_relative"]],"Incorrect direct-box receipt",2e-16)
        measured[k]=individual
    alternative={**family,"powers":{**family["powers"],"-2":moments}}
    ids={g for g,row in weights["graphs"].items() if row["family"]==name}
    require(len(ids)==3 and ids==set(direct["native_ids"])==set(direct["graphs"]),"Wrong physical graph set attached to direct box")
    for g in ids:
        row=weights["graphs"][g]
        a=contract_terms([row],family,weights["prefactors"])
        b=contract_terms([row],alternative,weights["prefactors"])
        vector_check([2*(y-x).real for x,y in zip(a,b)],direct["graphs"][g]["physical_2Re_difference"],"Wrong graph-projected direct-box check",3e-20)
    return {"native_ids":sorted(ids),"maximum_individual_moment_relative_by_order":measured,
            "largest_abs_finite_2Re_shift":max(abs(v["physical_2Re_difference"][4]) for v in direct["graphs"].values()),
            "integration_wall_seconds":direct["integration_wall_seconds"]}
