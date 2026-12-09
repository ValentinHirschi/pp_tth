"""Replay the independent rotated-beam and COLLIER controls against each matched native top-current triplet."""
import hashlib
import json
import math
from collections import defaultdict
from copy import deepcopy

from assembly import check_projection, vector_check
from diagnostics import compare_madloop, gauge
from inventory import FIXTURES, read, require
from kernel_replay import GAMMA, complex_rows, csum, exponential

ORDERS = (-2,-1,0)
SOFT = {"ta~G~H~atb","ta~H~G~atb"}


def packed(values):
    return [[v.real,v.imag] for v in values]


def raw(row):
    return [complex(*row[str(k)]) for k in ORDERS]


def running(row, logscale):
    return exponential(raw(row),logscale)


def conventions(values):
    return {"raw":packed(values),"exp":packed(exponential(values,2*GAMMA))}


def paired_delta(reference, actual):
    return [[2*(r-v).real,2*(r-v).imag] for r,v in zip(reference,actual)]


def numerical_sha256(obj):
    return hashlib.sha256(json.dumps(obj,sort_keys=True,allow_nan=False,separators=(",",":")).encode()).hexdigest()


def clean_export():
    receipt = read(FIXTURES/"clean-export-integration.json")
    weights = read(FIXTURES/"archived-weights.json.gz")
    weights.pop("timing_seconds")
    require(receipt["numerical_sha256_excluding_timing"]==numerical_sha256(weights) and
            receipt["scientific_fields_compared"]==sorted(weights) and receipt["native_graphs"]==len(weights["graphs"])==33 and
            receipt["physical_kernel_sets"]==len(weights["families"])==11 and receipt["numerical_threads"]==1 and
            not receipt["prepared_kernels"] and not receipt["timing_seconds"]["used_prepared_kernels"],"Clean integration evidence changed")
    final=receipt["confirmed_with_box_range_parameter"]
    for field in ("numerical_sha256_excluding_timing","scientific_fields_compared","native_graphs",
                  "physical_kernel_sets","original_campaign_access","numerical_threads"):
        require(final[field]==receipt[field],"Clean regeneration differs at "+field)
    require(final["source_sha256"].keys()==receipt["source_sha256"].keys() and
            not final["timing_seconds"]["used_prepared_kernels"] and
            final["timing_seconds"]["prepare_total_wall"]>final["timing_seconds"]["kernel_lookup_and_integration_wall"]>0,
            "Final-source regeneration lacks its source set or independent kernel timing")
    for fixture,expected in receipt["exact_independent_reproductions"].items():
        doc=read(FIXTURES/(fixture+".json.gz"))
        if expected["exclude_wall_time"]:
            doc.pop("integration_wall_seconds")
        require(numerical_sha256(doc)==expected["numerical_sha256"],"Clean independent reconstruction changed: "+fixture)
    return receipt


def internal_gauge_poles(grid, words):
    ids={word:gid for gid,word in words.items()}
    checks=[]
    for numerator,denominator,expected in (("ta~H~a-Gtb","tH-a~G~atb",-32.),("tH-n~ntb","tH-a~G~atb",-27.),
                                            ("tG-a~H~atb","ta~G~a-Htb",-32.),("tn~n-Htb","ta~G~a-Htb",-27.)):
        top,bottom=(ids["B x "+w] for w in (numerator,denominator))
        ratio=complex(*grid["graphs"][top]["complex_raw"][2])/complex(*grid["graphs"][bottom]["complex_raw"][2])
        require(abs(ratio-expected)<2e-10,"Native Feynman-gauge pole ratio disagrees with the independent R_xi expression")
        checks.append({"numerator_id":top,"denominator_id":bottom,"xi_one_expected":expected,"measured":[ratio.real,ratio.imag]})
    return {"internal_gluon_UV_shift":"(xi-1)*(C_F+C_A/4)*J_tree/(16*pi^2*epsilon), for C_F=4/3 and C_A=3",
            "SU3_coefficient":[25,12],"ratios_at_xi_one":checks}


def falsify_oracles(config, grid, words, refs, cll, rot):
    errors=[]
    a=deepcopy(rot)
    a["current33"]["x"]["0"][1]*=-1
    errors.append(("longitudinal current imaginary part reversed with z-beam inputs fixed",cll,a))
    a=deepcopy(rot)
    a["shared2_independent"]["0"]=[0.,0.]
    errors.append(("uncoupled analytic overlap subtraction omitted",cll,a))
    a=deepcopy(cll)
    l,r="ta~G~H~atb","tn~H~ntb"
    a["triplets"][l],a["triplets"][r]=a["triplets"][r],a["triplets"][l]
    errors.append(("exchanged COLLIER triplets preserving all 33 sums",a,rot))
    a=deepcopy(cll)
    directed={w:g for g,w in words.items()}
    l,r=(directed[p+" x tH-n~ntb"] for p in ("T(g1 g2 G)","T(g1 G g2)"))
    a["individual_poles"][l],a["individual_poles"][r]=a["individual_poles"][r],a["individual_poles"][l]
    errors.append(("reversed triangle orientations preserving each COLLIER triplet",a,rot))
    for name,c,m in errors:
        try:
            compare_oracles("archived",config,grid,words,refs,c,m)
        except ValueError:
            continue
        raise ValueError("Accepted external corruption: "+name)
    return [name for name,_,_ in errors]


def interior_range_check(config, record, words):
    require(record["event"]==config["event"] and record["mu2_GeV2"]==config["mu2_GeV2"] and
            record["quadrature"]=={"N_box":44,"N_triangle":64,"N_bubble":80,"N_face":64,"lambda":[1,8,8],"box_u_max":3.6} and
            set(record["graphs"])==set(words),"Incorrect independent interior-range input")
    for row in record["graphs"].values():
        check_projection(row)
    triplets=config["independent_reviewed_coefficients"]["COLLIER"]["triplets"]
    data={}
    for word in sorted(SOFT):
        exact=complex(*triplets[word]["independent_raw_complex"][2])
        nominal=complex(*triplets[word]["native_raw_complex"][2])
        alt=csum(complex_rows(record["graphs"][gid]["complex_raw"])[4] for gid in triplets[word]["ids"])
        data[word]={"COLLIER":packed([exact])[0],"u3_production":packed([nominal])[0],"u3_6":packed([alt])[0]}
    def delta(field):
        ref=csum(complex(*v["COLLIER"]) for v in data.values())
        val=csum(complex(*v[field]) for v in data.values())
        return paired_delta([ref],[val])[0]
    central,wide=delta("u3_production"),delta("u3_6")
    require(abs(wide[0])>abs(central[0]) and wide[1]*central[1]<0, "Extended range check lost its measured phase dependence")
    return {"soft_triplets":data,"COLLIER_minus_production_2Re_2Im":central,"COLLIER_minus_wider_grid_2Re_2Im":wide,
            "baseline_h":3./44,"wider_h":3.6/44,"seconds":record["timing_seconds"]}


def check_reference_ward(grid, words, receipt, full_madloop, name):
    event=grid["event"]
    scale=grid["mu2_GeV2"]
    require(receipt["event"]==event and receipt["mu2_GeV2"]==scale and receipt["standard_graphs"]==grid["graphs"],
            "Fresh external-Ward control at the wrong event, scale or helicity projection")
    alt={**grid,"basis":"helicity_ref_top","graphs":receipt["alternate_graphs"]}
    ref=gauge(grid,alt,set(words),signed_interval=(0.,10.))
    groups=defaultdict(list)
    for g,w in words.items():
        groups[w.split(" x ")[1]].append(g)
    per_triplet={}
    for word,ids in groups.items():
        require(len(ids)==3,"A transverse Ward comparison has an incomplete triplet")
        x=csum(complex_rows(grid["graphs"][g]["complex_raw"])[4] for g in ids)
        y=csum(complex_rows(alt["graphs"][g]["complex_raw"])[4] for g in ids)
        per_triplet[word]={"ids":sorted(ids),"opposite_beam_complex":packed([x])[0],"top_momentum_complex":packed([y])[0],
                           "finite_abs":abs(x-y),"opposite_beam_magnitude":abs(x),"finite_relative":abs(x-y)/abs(x)}
    require(max(v["finite_relative"] for v in per_triplet.values())<2e-11,"Failed physical triplet reference test")
    ward=receipt["hard_ward"]
    require(set(ward)=={f"leg{l}_{m}" for l in (1,2) for m in ("helicity","helicity_ref_top","time_like")},
            "Missing a hard gluon substitution or unphysical control")
    cases={}
    for mode,probes in ward.items():
        require(set(probes)==set(groups),"Hard external Ward test does not cover eleven triplets")
        for w,p in probes.items():
            vector_check(p["ratio"],[n/d for n,d in zip(p["triplet_norm"],p["bubble_norm"])],"Hard Ward denominator",1e-18)
        maxima=[max(p["ratio"][i] for p in probes.values()) for i in range(3)]
        floor=[min(p["ratio"][i] for p in probes.values()) for i in range(3)]
        numerators=[max(p["triplet_norm"][i] for p in probes.values()) for i in range(3)]
        denominators=[max(p["bubble_norm"][i] for p in probes.values()) for i in range(3)]
        robust=[n/d for n,d in zip(numerators,denominators)]
        if mode.endswith("time_like"):
            require(min(floor)>.1,"Unphysical external Ward control was ineffective")
        else:
            # Zero top-current UV residues can suppress a triplet's individual bubble. The per-order tests retain the physical denominators.
            require(max(robust)<1e-11 and maxima[2]<1e-11,"Physical hard external Ward test failed")
        cases[mode]={"largest_individual_ratio_by_order":maxima,"smallest_individual_ratio_by_order":floor,
            "largest_triplet_norm_by_order":numerators,"largest_bubble_norm_by_order":denominators,
            "largest_triplet_over_largest_bubble_by_order":robust,
            "numerically_zero_double_pole_bubbles":[w for w,p in probes.items() if p["bubble_norm"][0]<1e-11*denominators[0]]}
    light=receipt["light_transversality"]
    require(len(light)==3 and all(v["relative"]<1e-12 and abs(v["relative"]-v["longitudinal_norm"]/v["q_norm_times_vector_norm"])<1e-15
                                   for v in light.values()),"Incorrect light transversality normalization")
    allbeams={"rows":{**full_madloop["rows"],**full_madloop["rotated_rows"]}}
    return {"comparisons":ref,"per_triplet_reference_finite":per_triplet,"hard_Ward_orders":list(ORDERS),
            "hard_Ward_norm":"Euclidean norm over all helicities and SU(3) colours, divided by that triplet's bubble norm",
            "hard_Ward_by_leg_and_polarization":cases,"light_transversality":light,
            "native_rotated_quark_bare_MadLoop":{axis:compare_madloop(proj,allbeams,name+"_"+axis) for axis,proj in receipt["quark_axes"].items()}}


def compare_oracles(key,config,grid,words,refs,cll,rot):
    name="archived" if key=="archived_mu1" else key
    require(rot["event"]==cll["event"]==config["event"] and rot["mu2_GeV2"]==cll["mu2_GeV2"]==config["event"]["mt_GeV"]**2,
            "Independent amplitudes use different external input")
    scale=2*math.log(config["mu2_GeV2"]/rot["mu2_GeV2"])
    native31=complex_rows(config["complex_new31"]["raw"])[2:5]
    native33=complex_rows(config["complex_current33"]["raw"])[2:5]
    pair=running(rot["shared2_independent"],scale)
    vector_check(pair,complex_rows(config["complex_shared2"]["raw"])[2:5],"Uncoupled analytic subtraction differs",3e-18)
    outputs={}
    for axis in ("x","y"):
        current=running(rot["current33"][axis],scale)
        signed=running(rot["new31"][axis],scale)
        vector_check(signed,[a-b for a,b in zip(current,pair)],"Shared pair was not subtracted independently",3e-20)
        outputs[axis]={"current33":conventions(current),"new31":conventions(signed),"new31_minus_native_2Re_2Im":paired_delta(signed,native31)}
    refkey="archived" if name=="archived" else "rational_"+name
    old_ml=refs["rotated_MadLoop"][refkey]
    for field,source in (("shared2_independent","d0439_d0447_analytic_complex"),("current33","tot33_oracle_complex"),("new31","oracle_complex")):
        val=rot[field] if field=="shared2_independent" else rot[field]["x"]
        vector_check(raw(val),[complex(*old_ml[str(k)][source]) for k in ORDERS],"Independent review MadLoop or shared-pair result changed",4e-18)
    groups=defaultdict(list)
    for g,w in words.items():groups[w.split(" x ")[1]].append(g)
    require(cll["triplets"].keys()==groups.keys() and len(groups)==11,"Incorrect independent COLLIER top-current words")
    require(cll["individual_poles"].keys()==words.keys(),"Missing individual COLLIER graph poles")
    graph_poles={}
    for gid,poles in cll["individual_poles"].items():
        value=exponential([complex(*poles[k]) for k in ("-2","-1")],scale)
        reference=complex_rows(grid["graphs"][gid]["complex_raw"])[2:4]
        diff=[x-y for x,y in zip(value,reference)]
        require(abs(diff[0])<1e-18 and abs(diff[1])<2e-13,"Independent directed graph poles disagree: "+gid)
        graph_poles[gid]={"word":words[gid],"independent_complex":packed(value),"native_complex":packed(reference),
                          "delta_2Re_2Im":paired_delta(value,reference)}
    triplets={}
    all_values=[]
    for word,ids in sorted(groups.items()):
        v=cll["triplets"][word]
        phys=exponential([0j,complex(*v["-1"]),complex(*v["0"])],scale)
        r=[csum(complex_rows(grid["graphs"][g]["complex_raw"])[i] for g in ids) for i in (2,3,4)]
        sums=[csum(complex(*graph_poles[g]["independent_complex"][i]) for g in ids) for i in range(2)]
        vector_check(sums,phys[:2],"Independent oriented-colour graph sum differs from the analytic light triplet",3e-19)
        vector_check(phys[:2],r[:2],"COLLIER triplet pole or orientation differs",3e-19)
        delta=paired_delta(phys,r)
        require(max(abs(z) for z in delta[2]) < (2e-12 if word in SOFT else 2e-17),"Unexplained COLLIER triplet finite error")
        triplets[word]={"ids":sorted(ids),"soft_box":word in SOFT,"independent_raw_complex":packed(phys),
                        "native_raw_complex":packed(r),"delta_2Re_2Im":delta}
        all_values.append(phys)
    whole=[csum(p[i] for p in all_values) for i in range(3)]
    cll31=[z-b for z,b in zip(whole,pair)]
    rotated33=running(rot["current33"]["x"],scale)
    vector_check(whole,rotated33,"Independent COLLIER and rotated MadLoop amplitudes disagree",1e-17)
    old_cll=refs["COLLIER"][refkey]
    vector_check([csum(complex(*t["0"]) for t in cll["triplets"].values())],[complex(*old_cll["tot33_cll_0"])],
                 "Recompiled COLLIER tensors differ from the independent release",2e-20)
    for w,old in old_cll["per_triplet"].items():
        vector_check([2*cll["triplets"][w]["0"][0]],[old["cll_2re_0"]],"Recomputed COLLIER triplet differs from reviewer",2e-20)
    sums={scope:[math.fsum(t["delta_2Re_2Im"][2][i] for t in triplets.values() if t["soft_box"]==soft) for i in (0,1)]
          for scope,soft in (("two_soft_box_triplets",True),("nine_other_triplets",False))}
    result={"orders":list(ORDERS),"rotated_MadLoop":outputs,"rotated_cross_beam_J":rot["diagnostics"],"shared2_independent":conventions(pair),
            "COLLIER":{"triplets":triplets,"individual_complex_poles":graph_poles,
                       "shared2_subtracted_new31":conventions(cll31),"current33":conventions(whole),
                       "new31_minus_native_2Re_2Im":paired_delta(cll31,native31),"current33_minus_native_2Re_2Im":paired_delta(whole,native33),
                       "finite_error_attribution":sums,"fixed_sign_Ward_at_mu_mt":cll["ward"]}}
    if "old70" in config:
        hybrid={}
        for convention,values in conventions(cll31).items():
            # The prior sum has a true triple pole. Its own complete exponential conversion is essential here.
            old=complex_rows(config["complex_old70"][convention])[2:5]
            hybrid[convention]=packed([a+b for a,b in zip(old,complex_rows(values))])
        result["independent_new31_plus_published_old70_fixed"]=hybrid
        u=complex_rows(hybrid["raw"])
        result["fixed_old70_union_minus_native_2Re_2Im"]=paired_delta(u,complex_rows(config["complex_unique101"]["raw"])[2:5])
    diagnostics={}
    for measure,values in conventions(cll31).items():
        central=complex_rows(config["complex_new31"][measure])[2:5]
        shift=paired_delta(complex_rows(values),central)
        for i in (0,1):
            require(max(abs(d[i]) for d in shift[:2])<2e-19,"Independently assembled 31 poles disagree")
        finite=[config[group][measure]["subtotal_sum_of_absolute_variations"][4]
                for group in ("stability_new31","stability_2Im_new31")]
        require(all(abs(x)<=u for x,u in zip(shift[2],finite)),"Independent finite result exceeds the measured component variations")
        diagnostics[measure]={"native_2Re_2Im_variation":finite,"COLLIER_2Re_2Im_minus_native":shift[2],
            "fraction_of_observed_variation":[abs(x)/u for x,u in zip(shift[2],finite)]}
    result["finite_residual_against_separate_real_and_imaginary_variations"]=diagnostics
    return result
