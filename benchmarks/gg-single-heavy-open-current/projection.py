"""Standard-library stable-ID group sums and helicity-resolved Laurent contraction."""

import itertools
import math

ORDERS = tuple(range(-4, 2))
HELICITIES = {"".join(x) for x in itertools.product("-+", repeat=4)}
B = "B"
T1 = "T(g1 G g2)"
T2 = "T(g1 g2 G)"
EULER = 0.5772156649015328606


def require(test, message):
    if not test:
        raise ValueError(message)


def finite(z):
    return math.isfinite(z.real) and math.isfinite(z.imag)


def near(value, target, message, atol=3e-20, rtol=4e-12):
    require(
        finite(value)
        and finite(target)
        and abs(value - target) <= atol + rtol * abs(target),
        f"{message}: {value} versus {target}",
    )


def csum(seq):
    seq = list(seq)
    return complex(math.fsum(v.real for v in seq), math.fsum(v.imag for v in seq))


def shift(raw, log_factor):
    return [
        csum(raw[i - j] * log_factor**j / math.factorial(j) for j in range(i + 1))
        for i in range(len(raw))
    ]


def group_sum(rows, ids):
    ids = list(ids)
    require(
        ids and len(ids) == len(set(ids)) and all(g in rows for g in ids),
        "invalid or duplicate graph ID",
    )
    require(
        all(len(rows[g]) == len(ORDERS) for g in ids), "missing Laurent coefficient"
    )
    result = [csum(rows[g][i] for g in ids) for i in range(len(ORDERS))]
    require(all(finite(z) for z in result), "nonfinite group projection")
    return result


def packet_check(spin, members):
    known = {B: (0.5, 0), T1: (-0.25j, 0.25), T2: (0.25j, 0.25)}
    require(
        set(spin["states"]) == HELICITIES and set(spin["closed"]) == set(known),
        "spin/closed basis",
    )
    require(
        set(spin["weights"]) == set(members)
        and set(spin["open_colour"])
        == {m["word"].split(" x ")[1] for m in members.values()},
        "spin/route join",
    )
    for word, (cf, cd) in known.items():
        block = spin["closed"][word]
        for key, coefficient in (("f", cf), ("d", cd)):
            near(
                complex(*block["colour_fd"][key]),
                coefficient,
                "directed SU(3) trace",
                atol=1e-15,
            )
        require(
            set(block["vectors"]) == {h[:2] for h in HELICITIES},
            "missing incident helicity",
        )
    for gid in members:
        require(spin["weights"][gid] == -1, "fermion-loop weight")
    for state in spin["states"].values():
        require(
            set(state["current"]) == set(spin["open_colour"]) and state["born"] > 0,
            "missing open current or Born",
        )
        require(
            all(
                set(c) <= {str(i) for i in range(-4, 5)}
                for c in state["current"].values()
            ),
            "unsupported tensor order",
        )
    for lab in spin["closed"][B]["vectors"]:
        v = {w: spin["closed"][w]["vectors"][lab] for w in known}
        for mu in range(4):

            def get(w, k, vectors=v, component=mu):
                return complex(*vectors[w][component].get(str(k), [0, 0]))

            for n in range(-4, 5):
                near(
                    get(T1, n), -get(T2, n), "Furry orientation", atol=3e-17, rtol=5e-13
                )
            pole = 0.5 * get(B, -1) - 0.25j * get(T1, -1) + 0.25j * get(T2, -1)
            near(pole, 0, "closed f-colour UV pole", atol=3e-18)
            for w in known:
                near(get(w, -2), 0, "closed subloop double pole", atol=1e-17)


def contract(
    spin,
    members,
    *,
    conjugate=False,
    swap_vectors=False,
    only_colour=None,
    insertion=None,
):
    """An insertion isolates one open coefficient at a chosen order to measure a Laurent-order response."""
    hel = {}
    for lab, st in spin["states"].items():
        currents = {
            w: {int(i): [complex(*z) for z in row] for i, row in v.items()}
            for w, v in st["current"].items()
        }
        vectors = {}
        for w in spin["closed"]:
            q = {T1: T2, T2: T1}.get(w, w) if swap_vectors else w
            vectors[w] = [
                {
                    int(i): (complex(*a).conjugate() if conjugate else complex(*a))
                    for i, a in v.items()
                }
                for v in spin["closed"][q]["vectors"][lab[:2]]
            ]
        rows = {}
        for gid, info in members.items():
            closed, top = info["word"].split(" x ")
            colour = csum(
                complex(*st["born_colour"][s])
                * complex(*spin["closed"][closed]["colour_fd"][s])
                for s in (("f", "d") if only_colour is None else (only_colour,))
            )
            factor = (
                -1j * spin["weights"][gid] * complex(*spin["open_colour"][top]) * colour
            )
            J = currents[top]
            if insertion is not None:
                target, source = (
                    insertion if isinstance(insertion, tuple) else (insertion, -1)
                )
                J = {target: J.get(source, [0j] * 4)}
            terms = {n: [] for n in ORDERS}
            for j, Jmu in J.items():
                for mu, jm in enumerate(Jmu):
                    for k, vk in vectors[closed][mu].items():
                        if j + k in terms:
                            terms[j + k].append(jm * vk)
            rows[gid] = [factor * csum(terms[n]) for n in ORDERS]
        hel[lab] = rows
    graphs = {
        g: [csum(rows[g][i] for rows in hel.values()) for i in range(len(ORDERS))]
        for g in members
    }
    return graphs, hel


def compare_rows(graphs, event, members, key):
    require(
        set(graphs) == set(event["graphs"]) == set(event["cartesian"]) == set(members),
        f"{key} stable IDs",
    )
    for gid, row in graphs.items():
        archived = event["graphs"][gid]
        require(archived["word"] == members[gid]["word"], "directed ID/word")
        require(
            all(len(archived[field]) == 6 for field in ("raw", "exp", "complex_raw")),
            "directed order list",
        )
        for i, z in enumerate(row):
            near(z, complex(*archived["complex_raw"][i]), f"{key} native graph {gid}")
            near(
                z, complex(*event["cartesian"][gid][i]), f"{key} Cartesian graph {gid}"
            )
            near(2 * z.real, archived["raw"][i], f"{key} real normalization")
        for a, b in zip(shift(row, 2 * EULER), archived["exp"], strict=True):
            near(2 * a.real, b, f"{key} exponential conversion", atol=2e-19)


def depth_and_colour(spin, members, rows):
    total = group_sum(rows, members)
    responses = {}
    for k in (0, 1, 2):
        changed, _ = contract(spin, members, insertion=k)
        group = group_sum(changed, members)
        individual = max(abs(v[k + 3]) for v in changed.values())
        require(
            individual > 1e-9 and abs(group[k + 3]) < 1e-18,
            f"order {k} graph/triplet depth",
        )
        for top in spin["open_colour"]:
            triplet = [g for g, m in members.items() if m["word"].endswith(" x " + top)]
            near(
                group_sum(changed, triplet)[k + 3],
                0,
                "open highest order cancels within triplet",
                atol=2e-19,
            )
        if k < 2:
            near(
                group[k + 4],
                total[3],
                "summed sensitivity to first required open order",
                atol=3e-19,
            )
            require(
                abs(group[k + 4]) > 1e-9,
                "summed open-current perturbation was invisible",
            )
        responses[str(k)] = {
            "individual_change_at_k_minus_1": individual,
            "sum_change_at_k_minus_1": abs(group[k + 3]),
            "sum_change_at_k": abs(group[k + 4]) if k < 2 else None,
        }
    doubling = {}
    for k in (1, 2):
        delta, _ = contract(spin, members, insertion=(k, k))
        largest = max(abs(row[k + 3]) for row in delta.values())
        require(
            largest > 1e-9,
            "individual graph insensitive to its highest open coefficient",
        )
        triplet = [
            group_sum(
                delta, [g for g, m in members.items() if m["word"].endswith(" x " + w)]
            )
            for w in spin["open_colour"]
        ]
        require(
            max(abs(v[k + 3]) for v in triplet) < 2e-18,
            "uncancelled highest open coefficient in a triplet",
        )
        group = group_sum(delta, members)
        if k == 1:
            require(
                abs(group[5]) > 1e-8, "summed positive order insensitive to open J1"
            )
        doubling[str(k)] = {
            "max_graph_shift_at_k_minus_1": largest,
            "max_triplet_shift_at_k_minus_1": max(abs(v[k + 3]) for v in triplet),
            "sum_shift_2Re_2Im_at_epsilon1": [2 * group[5].real, 2 * group[5].imag],
        }
    drows, _ = contract(spin, members, only_colour="d")
    largest_d = max(abs(r[4]) for r in drows.values())
    require(largest_d > 1e-9, "no directed symmetric-colour component")
    for word in spin["open_colour"]:
        ids = [g for g, m in members.items() if m["word"].endswith(" x " + word)]
        require(
            max(abs(v) for v in group_sum(drows, ids)) < 5e-19,
            "symmetric colour fails to cancel",
        )
        require(
            abs(group_sum(rows, ids)[2]) < 5e-20,
            "double pole fails to cancel per open current",
        )
    return {
        "copy_open_pole_to_order": responses,
        "double_actual_native_open_coefficient": doubling,
        "largest_directed_d_colour_finite": largest_d,
    }


def encoded(a):
    return [[x.real, x.imag] for x in a]
