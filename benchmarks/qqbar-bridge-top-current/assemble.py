"""Assemble the selected bare quark-channel interference from immutable source records."""
import collections
import json
import math
from pathlib import Path
import re

import census
import map_graphs

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
FIX = HERE / "fixtures"
POWERS = tuple(range(-4, 1))
GAMMA = 0.5772156649015328606
ZETA3 = 1.2020569031595942854
CASE = {
    "archived": ("archived-one-flavour", "archived-N34-prod", "archived-N34-lam4",
                 "archived-N52-lam6", "archived-N44-boxu3p6"),
    "authors": ("authors1tev-N44-prod", "authors1tev-N34-prod", "authors1tev-N34-lam4",
                "authors1tev-N52-lam6", "authors1tev-N44-boxu3p6"),
}
PREVIOUS = (
    "qqbar-topline-nl-graphs.jsonl", "two-loop-current-graphs.json", "two-loop-gluon-self-energy.json",
    "two-loop-bubble-graphs.json", "two-loop-bubble-insertion.json", "two-loop-qq-pentagon-finite.json",
    "two-loop-qq-pentagon-laurent.json", "two-loop-native-numerators.json",
)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def csum(values):
    z=list(values)
    return complex(math.fsum(x.real for x in z),math.fsum(x.imag for x in z))


def pair(z):
    return [z.real,z.imag]


def series(pairs, first=-4):
    return {p:complex(*z) for p,z in enumerate(pairs,first)}


def shift(seq, log, powers=POWERS):
    return {p:csum(z*log**(p-i)/math.factorial(p-i) for i,z in seq.items() if i<=p) for p in powers}


def bubble(s,mu2):
    """Raw one-flavour analytic vacuum polarization through epsilon^2 on the time-like sheet."""
    z1=complex(math.log(mu2/s)-GAMMA+5/3,math.pi)
    z2=((2/3)**2+2**2-1)/2-math.pi**2/12
    z3=((2/3)**3+2**3-1)/3-7*ZETA3/3
    c=-1/(24*math.pi**2)
    return {-1:complex(c),0:c*z1,1:c*(z2+z1**2/2),2:c*(z3+z1*z2+z1**3/6)}


def dressed(pi,one_loop):
    return {p:csum(f*one_loop.get(p-i,0j) for i,f in pi.items()) for p in POWERS}


def convention(raw,name):
    return shift(raw,0. if name=="raw" else 2*GAMMA)


def pairs(seq):
    return [pair(seq[p]) for p in POWERS]


def graph_map():
    one=map_graphs.read(FIX/"qqbar-native-one.json.gz")["routes"]
    five=map_graphs.read(FIX/"qqbar-native-five.json.gz")["routes"]
    if len({r["id"] for r in one})!=87 or len({r["id"] for r in five})!=435:
        raise ValueError("incomplete or duplicated native census")
    by_species={}
    counts={}
    for tag,routes in (("one",one),("five",five)):
        classified=[census.classify(r) for r in routes]
        counts[tag]=dict(collections.Counter(r["class"] for r in classified))
        selected={r["id"] for r in classified if r["class"]=="bridge-bubble x open-top-current"}
        routes_by_id={r["id"]:r for r in routes}
        mapped=map_graphs.match(map_graphs.read(FIX/"one-loop-routes.json.gz"),routes,selected) if tag=="one" else None
        if tag=="one":
            require(mapped==map_graphs.read(FIX/"graph-map.json"),"changed directed contraction map")
            lookup={map_graphs.signature(map_graphs.stripped(routes_by_id[r["two_loop_id"]])):r for r in mapped}
            one_ids=selected
        else:
            require(len(selected)==55 and one_ids<=selected,"incorrect flavour orbit cardinality")
            for uid in sorted(selected):
                r=routes_by_id[uid]
                key=map_graphs.signature(map_graphs.stripped(r))
                ref=lookup[key]
                f=next(abs(t["pdg"]) for t in r["fermions"] if not t["external"])
                orbit=by_species.setdefault(ref["two_loop_id"],{})
                require(f not in orbit and r["weight"]=="InternalFermionLoopSign(-1)*ExternalFermionOrderingSign(-1)/AutG(1)",
                        "duplicated flavour or unexpected native weight")
                orbit[f]=uid
            require(all(set(q)==set(range(1,6)) for q in by_species.values()),"incomplete physical flavours")
    require(all(counts["five"][k]==5*n for k,n in counts["one"].items()),"inconsistent flavour census")
    previous={}
    old_all={r["id"]:r["name"] for r in one}
    for name in PREVIOUS:
        ids=set(re.findall(r'(?<![0-9a-f])[0-9a-f]{32}(?![0-9a-f])',(ROOT/"benchmarks"/name).read_text()))
        previous[name]={"directed_hex_ids":len(ids),"one_flavour_graphs_matched_in_census":sorted(old_all[k] for k in ids & old_all.keys()),
                        "intersecting_selected_ids":sorted(ids & selected)}
        require(not (ids & selected),f"duplicate directed graph in {name}")
    require(len(previous[PREVIOUS[0]]["one_flavour_graphs_matched_in_census"])==8,"missing previous eight-graph source")
    return counts,by_species,previous


def extract(campaign,event):
    central,n34,lam4,n52,range36=CASE[event]
    ref=campaign[central]["scales"]
    rows={}
    for label,mu in zip(("mu2_1","mu_mt"),sorted(ref,key=float),strict=True):
        sc=ref[mu]
        pi=bubble(sc["s"],float(mu))
        raw_total={p:2*z for p,z in series(sc["total"]).items()}
        worst_pi=max(abs(pi[i]-complex(*sc["pi"][i+1])) for i in pi)
        require(worst_pi<3e-13,"analytic light-bubble branch or normalization")
        per_graph={}
        groups=collections.defaultdict(list)
        all_residuals=[]
        for gid,g in sc["graphs"].items():
            h={i:2*z for i,z in series(sc["currents"][g["word"]]).items()}
            raw={i:2*z for i,z in series(g["raw_BM2"]).items()}
            predicted=dressed(pi,h)
            residuals=[abs(predicted[p]-raw[p]) for p in POWERS]
            require(max(residuals)<3e-11*max(map(abs,raw.values()),default=0)+2e-20,"analytic bubble x individual current")
            kap=complex(*g["colour"]);tf=complex(*g["trace_factor"])
            require(abs(tf-.5)<1e-14,"incorrect native light trace factor")
            cls="nonabelian" if abs(kap.imag)>1 else ("CF" if kap.real>0 else "CF_minus_CA_over_2")
            groups[cls].append(raw)
            per_graph[gid]={"name":g["name"],"top_word":g["word"],"kappa":g["colour"],"T_F":g["trace_factor"],
                            "weight":g["weight"],"raw":pairs(convention(raw,"raw")),"exp":pairs(convention(raw,"exp")),
                            "bubble_times_current_max_complex_residual":max(residuals)}
            all_residuals.extend(residuals)
        require(sorted(len(v) for v in groups.values())==[3,4,4],"wrong colour class counts")
        class_sum={k:{p:csum(v[p] for v in vs) for p in POWERS} for k,vs in groups.items()}
        require(max(abs(csum(v[p] for v in class_sum.values())-raw_total[p]) for p in POWERS)<1e-15,"graph sums differ")
        schemes={}
        for cv in ("raw","exp"):
            c=convention(raw_total,cv)
            def sample(name):
                s=campaign[name]["scales"][mu]
                return convention({p:2*z for p,z in series(s["total"]).items()},cv)
            a,b,hi=sample(n34),sample(lam4),sample(n52)
            ex=sample(range36) if range36 else None
            terms={}
            for p in POWERS:
                da=c[p]-a[p]; dl=b[p]-a[p]; dr=hi[p]-c[p]
                terms[str(p)]={"box_grid_abs":[abs(da.real),abs(da.imag)],"contour_abs":[abs(dl.real),abs(dl.imag)],
                              "grid_plus_contour":[abs(da.real)+abs(dl.real),abs(da.imag)+abs(dl.imag)],
                              "N52_lambda6_minus_central":pair(dr),
                              "range36_minus_central":pair(ex[p]-c[p]) if ex else None}
            schemes[cv]={"unit_nl_2B_M2":pairs(c),"nl5_2B_M2":pairs({p:5*z for p,z in c.items()}),"uncertainty_by_power":terms,
                         "colour_group_sums":{k:pairs(convention(v,cv)) for k,v in class_sum.items()}}
        rows[label]={"mu_squared_GeV2":float(mu),"born":sc["born"],"graphs":per_graph,"schemes":schemes,
                     "analytic_bubble_max_residual":worst_pi,"bubble_times_current_max_residual":max(all_residuals)}
    low,high=rows["mu2_1"],rows["mu_mt"]
    log=2*math.log(low["mu_squared_GeV2"]/high["mu_squared_GeV2"])
    for cv in ("raw","exp"):
        src=series(high["schemes"][cv]["unit_nl_2B_M2"])
        actual=series(low["schemes"][cv]["unit_nl_2B_M2"])
        scale={p:abs(shift(src,log)[p]-actual[p]) for p in POWERS}
        require(max(scale.values())<1e-14,"two-loop scale transport differs")
        low["schemes"][cv]["absolute_two_scale_residual"]=[scale[p] for p in POWERS]
    return rows


def build():
    campaign=map_graphs.read(FIX/"production-and-refinements.json.gz")
    counts,orbits,previous=graph_map()
    out={"schema":"qqbar-bridge-top-current/1","observable":"bare HV unaveraged 2 sum B* M2 per unit n_l in GeV^-2, [real, imaginary]",
         "epsilon_powers":list(POWERS),"census":counts,"flavour_orbits":orbits,"earlier_sources":previous,"events":{}}
    for ev in CASE:
        out["events"][ev]=extract(campaign,ev)
    for ev, source in (("archived", campaign["archived-five-flavour"]),
                       ("authors", map_graphs.read(FIX / "authors-five.json.gz"))):
        for mu, row in source["scales"].items():
            label = "mu2_1" if float(mu) == 1.0 else "mu_mt"
            single = out["events"][ev][label]
            spread = []
            for gid, flavours in orbits.items():
                ref = single["graphs"][gid]
                for mid in flavours.values():
                    actual = row["graphs"][mid]
                    require(actual["word"] == ref["top_word"], "changed five-flavour top-current assignment")
                    for p in POWERS:
                        spread.append(abs(2*complex(*actual["raw_BM2"][p+4]) - complex(*ref["raw"][p+4])))
            require(max(spread) < 1e-18, "five-flavour per-graph copies differ")
            five = single["schemes"]["raw"]["nl5_2B_M2"]
            resid = max(abs(2*complex(*row["total"][p+4])-complex(*five[p+4])) for p in POWERS)
            require(resid < 1e-17, "five-flavour sum differs")
            single["five_flavour_direct_max_abs"] = {"copies": max(spread), "total": resid}
    return out
