"""Corruption tests for stable graph identities, physics conventions, and kernel-first replay."""
from copy import deepcopy

from assembly import check_projection, event_check, checked_old
from diagnostics import current_checks, historical_controls, ward_check
from inventory import BENCH, SHARED, by_id, read
from validation import membership


def negative_controls(sel, routes, weights, grid, archive, analytic, words, madloop):
    caught = []
    def reject(name, check):
        try:
            check()
        except (ValueError, KeyError):
            caught.append(name)
        else:
            raise ValueError("Corrupted input was accepted: " + name)
    select = deepcopy(sel)
    select[0]["members"][1], select[0]["members"][2] = select[0]["members"][2], select[0]["members"][1]
    reject("flavour substitution",lambda:membership(select,routes))
    select = deepcopy(sel)
    next(g for g in select if g["id"] in SHARED)["new"] = True
    reject("shared graph counted as new",lambda:membership(select,routes))
    reject("duplicate directed ID",lambda:by_id(sel+[sel[0]]))
    checksum = read(BENCH / "two-loop-gg-short-light-union.json.gz")
    old = deepcopy(archive["prior"]["archived"])
    gid = next(iter(SHARED))
    del old["short"][gid]
    reject("prior shared self-energy missing",lambda:checked_old(old,checksum,"archived"))
    old = deepcopy(archive["prior"]["archived"])
    old["short"]["c32606de3841dc290798c2e0545ab862"]["class"]="scaleless"
    reject("beam-reference zero relabelled scaleless",lambda:checked_old(old,checksum,"archived"))
    altered = deepcopy(archive["runs"]["archived"])
    altered["event"]["momenta_GeV"][2][1] += .01
    standard=archive["runs"]["archived"]
    reject("changed external momentum",lambda:event_check(altered,standard["event"],standard["mu2_GeV2"]))
    reject("scale mismatch",lambda:event_check(standard,standard["event"],1.))
    g = next(iter(standard["graphs"]))
    wrong = deepcopy(standard["graphs"][g])
    wrong["exp"][4] = wrong["raw"][4]
    reject("missing exponential measure",lambda:check_projection(wrong))
    wrong = deepcopy(standard["graphs"][g])
    wrong["raw"][4] /= 2
    reject("missing factor of two in interference",lambda:check_projection(wrong))

    def rerun(w):
        return current_checks(w,grid,standard,analytic["archived"],sel,words)
    wrong = deepcopy(weights)
    del wrong["graphs"][g]
    reject("missing graph in 3 x 11 physical comparison",lambda:rerun(wrong))
    wrong = deepcopy(weights)
    family = next(iter(wrong["families"].values()))
    family["A_GeV2"][0][1] += 150.
    family["A_GeV2"][1][0] += 150.
    reject("wrong dimensionful threshold in a symmetric kernel",lambda:rerun(wrong))
    wrong = deepcopy(weights)
    left = next(iter(wrong["graphs"].values()))
    same = next(r for r in wrong["graphs"].values() if r is not left and r["family"]==left["family"])
    # Swapping all weights in a physical family leaves its sum intact.
    left["weights"], same["weights"] = same["weights"], left["weights"]
    reject("exchanged graph weights preserving a family sum",lambda:rerun(wrong))
    wrong = deepcopy(weights)
    for series in wrong["graphs"][g]["weights"].values():
        for terms in series.values():
            for z in terms:
                z[0],z[1] = -z[0],-z[1]
    reject("closed-trace weight sign reversed",lambda:rerun(wrong))
    wrong = deepcopy(weights)
    for f in wrong["families"].values():
        for power in f["powers"].values():
            for terms in power.values():
                for z in terms:
                    z[1] = -z[1]
    reject("Feynman kernel boundary conjugated",lambda:rerun(wrong))
    wrong = deepcopy(grid)
    wrong["ward"]["-1"]["signed_bare_mass_insertion"][1] *= -1
    reject("mass-counterterm sign reversed",lambda:ward_check(wrong))
    wrong = deepcopy(madloop)
    wrong["r2_couplings"].remove("R2_QQQ")
    reject("missing self-energy R2 coupling",lambda:historical_controls(archive,wrong))
    return caught
