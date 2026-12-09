"""Replay each physical graph, add common-kernel weights first, and deduplicate the two archived 500 GeV selections."""
import argparse
import hashlib
import json
import math
import sys
import time
from pathlib import Path

# Permit python -B -I /absolute/path/to/verify.py from an unrelated working directory.
sys.path.insert(0,str(Path(__file__).resolve().parent))

from assembly import POINTS, assemble, check_projection, event_check
from controls import negative_controls
from diagnostics import check_direct_box, compare_madloop, current_checks, gauge, historical_controls, ward_check
from inventory import BENCH, FIXTURES, SHARED, by_id, read, require, select
from kernel_replay import ORDERS
from refinements import CASES
from reviewed import (check_reference_ward, clean_export, compare_oracles, falsify_oracles,
                      interior_range_check, internal_gauge_poles, numerical_sha256)
from validation import add_floors, historical_invariance, membership, per_graph_stability

PACKAGE = Path(__file__).resolve().parent


def audit_refinements(records, runs, ids):
    require(set(records)=={f"{key}_N{n}_lambda{l}" for key,n,l in CASES},"Missing a pointwise convergence run")
    for point,n,lam in CASES:
        record = records[f"{point}_N{n}_lambda{lam}"]
        event_check(record,runs[point]["event"],runs[point]["mu2_GeV2"])
        require(set(record["graphs"])==ids and record["quadrature"]=={"N_box":n,"N_triangle":64,"N_bubble":80,
                "N_face":64,"lambda":[lam]*3}, "Wrong convergence projection set or deformation")
        for graph in record["graphs"].values():
            check_projection(graph)


def matching_summary(actual, expected, path="result"):
    if isinstance(expected,dict):
        require(isinstance(actual,dict) and actual.keys()==expected.keys(),"Changed result fields at "+path)
        for k,v in expected.items():
            matching_summary(actual[k],v,path+"/"+k)
    elif isinstance(expected,list):
        require(isinstance(actual,list) and len(actual)==len(expected),"Changed result size at "+path)
        for i,(a,b) in enumerate(zip(actual,expected)):
            matching_summary(a,b,path+f"/{i}")
    elif type(expected) is float:
        require(math.isclose(actual,expected,rel_tol=1e-10,abs_tol=1e-20),"Changed numerical receipt at "+path)
    else:
        require(actual==expected,"Changed result at "+path)


def audit_hashes():
    manifest = read(PACKAGE/"input-sha256.json")
    for path, digest in manifest.items():
        require(hashlib.sha256((BENCH/path).read_bytes()).hexdigest()==digest,"Changed benchmark input: "+path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--json",action="store_true",help="Print the full machine-readable summary")
    parser.add_argument("--controls",action="store_true",help="Also run semantic corruption tests in memory")
    parser.add_argument("--graph",metavar="ID",help="Print one directed graph at all four configurations with its error diagnostics")
    parser.add_argument("--regenerated",nargs=2,action="append",metavar=("POINT","WEIGHTS"),default=[],
                        help="Check an additional fresh full integration at archived, archived_mu1, le4 or q5zr")
    parser.add_argument("--write-summary",type=Path,help="Write an updated summary to a fresh path after all physical checks")
    args = parser.parse_args()
    started = time.perf_counter()
    audit_hashes()
    selected = select()
    routes = by_id(read(FIXTURES/"native-one.json.gz")["routes"])
    words, ids = membership(selected,routes)
    archive = read(FIXTURES/"production.json.gz")
    analytic = read(FIXTURES/"shared-analytic.json.gz")
    refinements = read(FIXTURES/"refinements.json.gz")
    madloop = read(FIXTURES/"madloop.json.gz")
    xyz = read(FIXTURES/"madloop-xyz.json.gz")
    refs = read(FIXTURES/"review-primary.json.gz")
    rot = read(FIXTURES/"rotated-madloop-current.json.gz")
    cll = read(FIXTURES/"collier-triplets.json.gz")
    external = read(FIXTURES/"external-ward.json.gz")
    xy_and_z = {**xyz["rows"],**xyz["rotated_rows"]}
    require(xyz["rows"]==madloop["rows"] and len(xyz["rotated_rows"])==6*17 and
            len(refs["original_MadLoop_helicity_rows"])==9*17 and all(xy_and_z.get(k)==v for k,v in refs["original_MadLoop_helicity_rows"].items()),
            "Independent rotated-beam helicity projectors disagree")
    audit_refinements(refinements,archive["runs"],set(words))
    result = {"schema":"gg-factorized-top-current-release-v1", "orders_new31_and_current33":list(ORDERS),
              "orders_prior70_and_unique101":list(ORDERS[:-1]),
              "observable":"bare HV Feynman-gauge gg -> ttbar H, 2 Re sum_(16 helicities,SU(3) colours) B* M, per light flavour, unit couplings, unaveraged, GeV^-2",
              "loop_measure":"(i/(16 pi^2)) (mu^2)^eps d^Dk/(i pi^(D/2)), i M = sum of diagrams, D=4-2eps, propagators +i0",
              "exp_measure":"exp(2 gamma_E eps) times the entire raw Laurent series",
              "positive_order":"epsilon^1 for the new 31 and complete 33 has no independent external verification",
              "membership":ids, "configurations":assemble(archive,analytic,selected,FIXTURES,refinements),
              "oracle":historical_controls(archive,madloop), "archived_N34_basis_and_rotation":historical_invariance(archive["runs"]),
              "clean_export_regeneration":clean_export()}
    result["oracle"]["MadLoop_extended_projectors"] = len(xy_and_z)*2
    result["oracle"]["MadLoop_projectors_matching_independent_review_logs"] = 9*17*2
    result["oracle"]["MadLoop_extended_generation_build_evaluation_seconds"] = xyz["generation_build_evaluation_wall_seconds"]
    if args.graph:
        require(args.graph in words,"Graph is outside the 33 directed representatives")
        ledger = {"id":args.graph, "word":words[args.graph], "native":next(g for g in selected if g["id"]==args.graph),"configurations":{}}
    for point in POINTS:
        weights = read(FIXTURES/f"{point}-weights.json.gz")
        grid = read(FIXTURES/f"{point}-helicity-grid.json.gz")
        run = archive["runs"][point]
        assembled = result["configurations"][point]
        assembled["independent_assembly"]=current_checks(weights,grid,run,analytic[point],selected,words)
        assembled["fixed_sign_open_top_ward"]=ward_check(grid)
        kinematic_point = "archived" if point=="archived_mu1" else point
        assembled["open_top_MadLoop"]=compare_madloop(grid["quark_madloop_projection"],madloop,kinematic_point)
        assembled["external_reference_and_ward"]=check_reference_ward(grid,words,external[point],xyz,kinematic_point)
        assembled["independent_reviewed_coefficients"]=compare_oracles(point,assembled,grid,words,refs,cll[kinematic_point],rot[kinematic_point])
        soft=assembled["independent_reviewed_coefficients"]["COLLIER"]["triplets"]
        families={weights["graphs"][g]["family"] for v in soft.values() if v["soft_box"] for g in v["ids"]}
        require(len(families)==(2 if kinematic_point=="archived" else 1),"Incorrect physical kernel count for the six soft-box graphs")
        assembled["independent_reviewed_coefficients"]["COLLIER"]["physical_soft_box_kernels"]=sorted(families)
        if point=="q5zr":
            assembled["box_interior_range_stress"]=interior_range_check(assembled,read(FIXTURES/"q5zr-box-range.json.gz"),words)
        if args.graph:
            g=args.graph
            hist = run["graphs"].get(g) or archive["prior"].get(point,{}).get("short",{}).get(g) or analytic[point][g]
            row = {"historical_or_shared_analytic":hist, "physical_grid":grid["graphs"][g],
                   "new_generation_graphwise":weights["graphs"][g]["graphwise"],
                   "independent_COLLIER_poles":assembled["independent_reviewed_coefficients"]["COLLIER"]["individual_complex_poles"][g]}
            if g not in SHARED:
                row["convergence"]=per_graph_stability(archive,refinements,point,g)
            ledger["configurations"][point]=row
        if point=="archived":
            result["internal_gluon_Rxi_check"]=internal_gauge_poles(grid,words)
            result["direct_Q_minus2_box_control"]=check_direct_box(weights,read(FIXTURES/"direct-box.json.gz"))
            alt = read(FIXTURES/"archived-helicity_ref_top-grid.json.gz")
            result["reference_vector_at_500_GeV"]=gauge(grid,alt,set(words))
            if args.controls:
                rejected=negative_controls(selected,routes,weights,grid,archive,analytic,words,madloop)
                rejected+=falsify_oracles(assembled,grid,words,refs,cll[point],rot[point])
    add_floors(result["configurations"])
    for point,file in args.regenerated:
        require(point in POINTS,"Unknown configuration")
        fresh=read(file)
        current_checks(fresh,read(FIXTURES/f"{point}-helicity-grid.json.gz"),archive["runs"][point],analytic[point],selected,words)
        reference=read(FIXTURES/f"{point}-weights.json.gz")
        for measurement in (fresh,reference):
            measurement.pop("timing_seconds")
        digest=numerical_sha256(fresh)
        print(f"Fresh {point} full scientific SHA-256 {digest}, byte-identical numerical fields: "
              f"{digest==numerical_sha256(reference)}",file=sys.stderr)
    expected = PACKAGE/"summary.json"
    # JSON converts dimension-count keys to strings, as in the published report.
    result = json.loads(json.dumps(result,allow_nan=False))
    if expected.exists() and not args.write_summary:
        matching_summary(result,read(expected))
    if args.write_summary:
        require(not args.write_summary.exists(),"Use a fresh summary output path")
        args.write_summary.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    if args.graph:
        print(json.dumps(ledger,indent=2))
    elif args.json:
        print(json.dumps(result,indent=2))
    else:
        print("Verified 33 directed products, 31 new graph IDs, 155 new physical-flavour assignments, and the 101-graph 500 GeV union.")
        for key,row in result["configurations"].items():
            print(f"{key}  31 raw finite {row['new31']['raw'][4]:+.12g}  33 raw finite {row['current33']['raw'][4]:+.12g}",end="")
            if "unique101" in row:
                print(f"  101 raw finite {row['unique101']['raw'][4]:+.12g}  exponential {row['unique101']['exp'][4]:+.12g}",end="")
            print()
        print(f"Computation and file verification took {time.perf_counter()-started:.3f} s; numerical integration timings are in the summary.")
    if args.controls:
        print(f"Rejected {len(rejected)} corruptions: "+", ".join(rejected),file=sys.stderr)


if __name__=="__main__":
    main()
