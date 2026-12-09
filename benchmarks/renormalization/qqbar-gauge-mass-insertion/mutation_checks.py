"""Exercise the acceptance failures discovered by the independent review."""
import copy
from replay import (EVENTS, HERE, ROOT, VALUE, check_event, check_fixture, read, require, series)


def reject(function, expected):
    try:
        function()
    except ValueError as err:
        require(expected in str(err), f"unexpected mutation failure: {err}")
        return
    raise ValueError(f"mutation went undetected: {expected}")


def main():
    report, golden, tables = (read(HERE/path) for path in ("native-report.json.gz","golden.json","signed-tables.json.gz"))
    keys = read(ROOT/"benchmarks/master-bank-keys.json")["qqbar"]
    for name in EVENTS:
        event = report[name]
        g, manifest = golden["events"][name], tables[name]["manifest"]
        def check(edit, match):
            altered = copy.deepcopy(event)
            edit(altered)
            reject(lambda: check_event(name, altered, g, keys, manifest), match)

        def wrong_heavy(e):
            h = next(x for x in e["uv"]["assembly"] if x["monomial"]=="n_h")
            h["total_eps-4_to_0"][-1][0] *= -1
        check(wrong_heavy, "n_h complete UV addition")
        def wrong_tree(e):
            e["D_M1_heavy_parts_hv"]["tree"][VALUE][1][0] *= 2
        check(wrong_tree,"heavy derivative parts sum")
        def wrong_waves(e):
            for row in e["D_M1_gauge_per_helicity_octet_amplitude"]:
                row["D_M1_octet"] = [[0.,0.]]*5
        check(wrong_waves,"(-1, 1")
        check(lambda e: e["route_b_rustred_reduction"].update(rows_verified_equal_to_native_recurrence=1),
              "all 1184 exact rows")
        check(lambda e: e["M1_gauge_hv"].update({"max_amplitude_below_eps^-2":1e-4}),"subleading pole floor")
        def wrong_scalar(e):
            col = next(d for d in e["D_M1_gauge_hv"]["master_demands"] if d["lines"]>=3)
            col.update(first_weight_power=-1,highest_required_power=3,highest_power_for_numerator_sensitivity=3)
        check(wrong_scalar, "uncertainty scalar demand")
        def wrong_response(e):
            e["uv"]["error_responses"]["heavy_conditional_sum"][-1] *= 2
        check(wrong_response,"heavy_conditional_sum")

        # An inflated uncertainty for the derivative must have no effect on the
        # acceptance comparison for a central gauge amplitude. Exercise just this
        # comparison, independently of the separate golden check for each series.
        e = copy.deepcopy(event)
        fields = {"gauge_central":"M1_gauge", "gauge_D_total":"D_M1_gauge",
                  "light_central":"M1_light_all_five", "heavy_central":"M1_heavy", "heavy_D_total":"D_M1_heavy"}
        values = {k: series(e[v+"_hv"][VALUE]) for k,v in fields.items()}
        i = 1
        ref = e["central_verification"]
        expected = complex(*ref["fixed_event_reference"]["gauge_bare"][i])
        shift = 20*(ref["archived_gauge_modelled_abs_error"][i] + e["M1_gauge_hv"]["abs_error"][i])
        values["gauge_central"][i] = expected + shift
        e["D_M1_gauge_hv"]["abs_error"][i] = 1.
        ref["gauge_native_vs_archived"][i]["abs_dev"] = abs(values["gauge_central"][i]-expected)
        reject(lambda: check_fixture(name,e,g,values), "gauge_native_vs_archived combined uncertainty")
        print(f"{name}: rejected eight corrupted acceptance inputs")


if __name__ == "__main__":
    main()
