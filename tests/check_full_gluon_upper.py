"""Compare signed physical gg helicities with the independent three-colour reference.

python -B tests/check_full_gluon_upper.py target/debug/libpp_tth.so checks/full-gluon-native-fixed.csv
"""
import csv
from fractions import Fraction
import importlib.util
import json
import math
from pathlib import Path
import sys

sys.dont_write_bytecode = True
root = Path(__file__).resolve().parents[1] / "benchmarks"
oracle = root / "oracle"


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def chen_momenta(event):
    s, t13, t14, t23, t24 = map(Fraction, event["native_chart"])
    h = Fraction(event["higgs_mass_squared_over_mt_squared"])
    beam = math.sqrt(s) / 2
    et, zt = (float(k) / (4 * beam) for k in (2-t13-t23, t13-t23))
    eu, zu = (float(k) / (4 * beam) for k in (2-t14-t24, t14-t24))
    xt = math.sqrt(et**2 - zt**2 - 1)
    xu = (et*eu - zt*zu - float(h+2-s-t13-t14-t23-t24)/2) / xt
    yu = math.sqrt(eu**2 - zu**2 - xu**2 - 1)
    return [[beam,0,0,beam], [beam,0,0,-beam], [et,xt,0,zt], [eu,xu,yu,zu],
            [2*beam-et-eu,-xt-xu,-yu,-zt-zu]]


def decoded_finite(rows, name):
    out = [None] * 16
    for r in rows:
        if r["point"] == name and r["helicity"] != "sum":
            i = int(r["helicity"].replace("-", "0").replace("+","1"),2)
            out[i] = {part:16*math.pi**2 * (
                float(r[f"five_light_one_top_{part}_0"]) -
                math.pi**2 / 12*float(r[f"five_light_one_top_{part}_m2"]))
                for part in ("re","im")}
    assert all(v is not None for v in out)
    return dict(kind="finite_interference",finite=out)


def main():
    spec=importlib.util.spec_from_file_location("pp_tth",Path(sys.argv[1]).resolve())
    lib=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(lib)
    target={(r["point"],r["helicity"]):r for r in read(oracle/"two_loop_gg/upper_hv.csv")}
    input_rows=read(oracle/"two_loop/chen_gg_one_loop.csv")+read(oracle/"two_loop_gg/boosted_gg_one_loop.csv")
    a=lib.published_anchor()
    actual=json.loads((root/"full-virtual-buccioni.json").read_text())["result"]
    j=actual["epsilon_powers"].index(0)
    def colour(h):
        return [{k:16*math.pi**2*v for k,v in z.items()} for z in h["hard_amplitudes"][j]]
    points=[("authors",a["momenta"],a["top_mass"],a["higgs_mass"],actual["mu_squared"],
             dict(kind="colour_amplitudes",finite=[colour(h) for h in actual["helicities"]]))]
    for name,p in json.loads((oracle/"two_loop/amplitude_points.json").read_text())["points"].items():
        if name.startswith("chen"):
            points.append((name,chen_momenta(p),1.,math.sqrt(Fraction(p["higgs_mass_squared_over_mt_squared"])),
                           1.,decoded_finite(input_rows,name)))
    for p in json.loads((oracle/"two_loop_gg/boosted_born.json").read_text())["events"]:
        name=p["point"]
        points.append((name,[[x/p["mt_GeV"] for x in v] for v in p["momenta_E_px_py_pz_GeV"]],
                       1.,p["mH_GeV"]/p["mt_GeV"],1.,decoded_finite(input_rows,name)))
    rows=[]
    worst={name: 0. for name in ("fourth","third","double")}
    worst_relative={name: 0. for name in worst}
    worst_row={}
    for name,p,mt,mh,mu,hard in points:
        out=lib.full_gluon_poles(p,mt,mh,mu,one_loop_hard=hard)
        helicities=[("".join("+" if x>0 else "-" for x in h["helicities"]), h["interference"]) for h in out["helicities"]]
        for label,s in helicities+[("sum",out["hv_spin_sum"])]:
            r=target[name,label]
            assert abs(float(r["born"])-s["born"]) < 1e-10*s["born"]
            row={"point":name,"helicity":label,"born":s["born"]}
            for k,order in (("fourth","m4"),("third","m3"),("double","m2")):
                delta=[]
                for part in ("re","im"):
                    row[f"hv_{part}_{order}"]=s[k][part]
                    delta.append(s[k][part]-float(r[f"{part}_eps_{order}"]))
                distance=math.hypot(*delta)
                scaled=distance/s["born"]
                relative=distance/max(math.hypot(s[k]["re"],s[k]["im"]),s["born"])
                worst_relative[k]=max(worst_relative[k],relative)
                if scaled>worst[k]:
                    worst[k]=scaled
                    worst_row[k]=dict(point=name,helicity=label,absolute_difference=distance,born=s["born"])
            rows.append(row)
    assert len(rows)==136 and len(target)==len(rows)
    with Path(sys.argv[2]).open("w") as fp:
        writer=csv.DictWriter(fp,fieldnames=rows[0],lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    if max(worst.values()) > 2e-6:
        raise ValueError(f"signed helicity comparison failed: {worst}")
    print(json.dumps(dict(events=8,fixed_helicities=128,independent_spin_sums=8,
        signed_complex_coefficients=408,maximum_complex_difference_over_row_born=worst,
        maximum_complex_difference_over_max_coefficient_or_born=worst_relative,worst_born_normalized_rows=worst_row,
        sources="native physical Born, independent MadLoop finite at seven events and native complete one-loop colour at authors, compared to separate MadLoop/COLLIER bilinears contracted with the Chen operator"),indent=2))


if __name__ == "__main__":
    main()
