"""Compose the signed native affine loop substitution with the archived D0409→T1 map."""

from three_line_sunsets import EDGES, LINES, add, scale


def canonical(line):
    v, mass = line
    sign = next(1 if x > 0 else -1 for x in v if x)
    return scale(v, sign), mass


def route(s95, campaign, scaleless, counts):
    K, L, p1, p2, t, tb = (tuple(int(i == j) for i in range(6)) for j in range(6))
    minus = lambda v: scale(v, -1)
    P = add(p1, p2)
    k, l = add(L, p1), minus(K)
    loop = {"k": k, "l": l, "k-l": add(k, minus(l))}
    native = [(add(loop[q], (0, 0, *shift)), m) for q, shift, m in LINES]
    d0409 = [
        (add(minus(K), minus(P), tb), 1),
        (add(minus(K), minus(t)), 1),
        (add(K, P), 0),
        (K, 0),
        (L, 0),
        (add(L, p1), 0),
        (add(K, L, p1), 0),
        (add(K, p1), 0),
    ]
    edges = {}
    bank = s95.data("primary")
    witness = bank["native_routing_witness"]
    if (
        witness["beam_exchange"]
        or not witness["top_exchange"]
        or witness["parent"] != "T1"
    ):
        raise ValueError("Wrong crossing or paper family")
    to_paper = {v["edge"] - 4: v for v in witness["edges"]}
    for i, n in enumerate(native, 1):
        matches = [j + 1 for j, d in enumerate(d0409) if canonical(n) == canonical(d)]
        if i == 4 and not matches:
            continue
        if len(matches) != 1 or matches[0] not in to_paper:
            raise ValueError("No unique native-to-paper propagator map")
        e = matches[0]
        edges[i] = {
            "D0409_E": e,
            "native_to_E_momentum_sign": 1 if n == d0409[e - 1] else -1,
            "T1_rho": to_paper[e]["rho"],
            "D0409_edge_to_T1_momentum_sign": to_paper[e]["sign"],
        }
    if set(edges) != {1, 2, 3, 5, 6, 7, 8}:
        raise ValueError("Wrong active native lines")
    data = campaign["campaign"]
    sectors = campaign["published_T1_row_sectors"]
    if len(sectors) != 111 or len(set(sectors)) != 58:
        raise ValueError("Incomplete published T1 basis")
    out = {}
    for m in (247, *sorted(counts)):
        lines = [edges[i] for i in range(1, 9) if m >> (i - 1) & 1]
        old = sum(1 << (x["D0409_E"] - 1) for x in lines)
        paper = sum(1 << (x["T1_rho"] - 1) for x in lines)
        masters = [i for i, v in enumerate(sectors, 1) if v == paper]
        result = data["witness247"][f"mask{m}"]
        if (old, paper, len(masters)) != (
            result["D0409_sector"],
            result["T1_sector_after_t_tbar_exchange"],
            result["published_T1_masters_in_that_sector"],
        ):
            raise ValueError(f"Signed paper map differs for mask {m}")
        if not all(
            r["masters"] == len(masters) for r in data["daughters247"][str(m)]["runs"]
        ):
            raise ValueError(f"Native and published master counts differ for mask {m}")
        out[str(m)] = {
            "D0409_sector": old,
            "T1_sector": paper,
            "published_rows": masters,
            "words": 297 if m == 247 else counts[m],
        }
    containing = [m for m in counts if (out[str(m)]["T1_sector"] & 95) == 95]
    if containing != [215]:
        raise ValueError("Another first-generation daughter can reach T1 sector 95")
    if [r["scaleless_reason"] for r in scaleless["sectors"] if r["mask"] == 243] != [
        "null_bubble_factor"
    ] or tuple(scaleless["canonical_edges"]) != EDGES:
        raise ValueError("Missing signed null-bubble certificate")
    return {
        "native_D_to_D0409_and_T1": edges,
        "sectors": out,
        "open_non_scaleless_daughters": [245, 231, 246, 183, 119],
        "scaleless_daughter": 243,
        "remaining_native_255_masters": [[1] * 8 + [0, 0, j] for j in (-2, -1, 0)],
    }
