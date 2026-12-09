"""Independent HV sewing, colour sums and absolute uncertainty propagation."""

import math
from itertools import product

POWERS = (-2, -1, 0)
COLOURS = range(3)
CHANNELS = ("qqbar", "gg")
SCHEMES = ("bare", "uv_renormalized")
CLASSES = {
    "Box": ("K2",),
    "Triangle(S)": ("K2", "s"),
    "Triangle(R1)": ("K2", "r1"),
    "Triangle(R2)": ("K2", "r2"),
    "Compton(R1)": ("r1",),
    "Compton(R2)": ("r2",),
}
SOURCES = ("bank_scalar", "projection_roundoff", "numerator_one_ulp", "holdout_model")
ORDERS = tuple(product((-1, 1), repeat=4))


def require(test, message):
    if not test:
        raise ValueError(message)


def gram():
    """Sum all external SU(3) indices explicitly with tr(Ta Tb)=delta_ab/2."""
    t = []
    for i, j in ((0, 1), (0, 2), (1, 2)):
        for v in (1, -1j):
            m = [[0j] * 3 for _ in COLOURS]
            m[i][j], m[j][i] = v / 2, complex(v).conjugate() / 2
            t.append(m)
    for diag in ([0.5, -0.5, 0], [x / math.sqrt(12) for x in (1, 1, -2)]):
        t.append([[x if i == j else 0 for j in COLOURS] for i, x in enumerate(diag)])
    g = [[0.0] * 3 for _ in COLOURS]
    for a, A in enumerate(t):
        for b, B in enumerate(t):
            for i, j in product(COLOURS, repeat=2):
                cols = [
                    sum(A[i][k] * B[k][j] for k in COLOURS),
                    sum(B[i][k] * A[k][j] for k in COLOURS),
                    float(a == b and i == j),
                ]
                for c, d in product(COLOURS, repeat=2):
                    g[c][d] += (complex(cols[c]).conjugate() * cols[d]).real
    return g


G = gram()


def sc(rows, lo, hi):
    """Read a required contiguous spectrum; missing coefficients are errors."""
    require([r["power"] for r in rows] == list(range(lo, hi + 1)), f"Laurent support {lo}..{hi}")
    out = {r["power"]: complex(r["re"], r["im"]) for r in rows}
    require(all(math.isfinite(abs(v)) for v in out.values()), "nonfinite amplitude")
    return out


def c(z):
    if isinstance(z, dict):
        require(set(z) == {"re", "im"}, "complex fields")
        z = (z["re"], z["im"])
    require(len(z) == 2 and all(math.isfinite(v) for v in z), "expected finite [Re, Im]")
    return complex(*z)


def product_at(a, b, p):
    return sum(v * b.get(p - j, 0) for j, v in a.items())


def prod(a, b, powers=POWERS):
    return {p: product_at(a, b, p) for p in powers}


def add(*series):
    return {p: sum(a.get(p, 0) for a in series) for p in set().union(*series)}


def mul(k, a):
    return {p: k * v for p, v in a.items()}


def absolute(a):
    return {p: abs(v) for p, v in a.items()}


def conjugate(a):
    return {p: complex(v).conjugate() for p, v in a.items()}


def z_h(mt, mu2):
    l = math.log(mu2 / mt**2)
    return {
        p: (2 / 3) * v / (16 * math.pi**2)
        for p, v in zip(
            (-1, 0, 1, 2),
            [1, l, l * l / 2 + math.pi**2 / 12, l**3 / 6 + l * math.pi**2 / 12 - 1.2020569031595942 / 3],
        )
    }


def inner(left, right):
    return sum(left[i].conjugate() * G[i][j] * right[j] for i, j in product(COLOURS, repeat=2))


def near(a, b, label, rtol=3e-11, atol=2e-20):
    require(abs(a - b) <= atol + rtol * max(abs(a), abs(b)), f"{label}: {a!r} vs {b!r}")


def compare(a, b, label, powers=POWERS, **kw):
    for p in powers:
        near(a[p], b[p], f"{label} epsilon^{p}", **kw)


def sums():
    return {
        s: {k: {p: 0j for p in POWERS} for k in ("interference_2M0M2", "square_M1", "sum")}
        for s in SCHEMES
    }


def export_sums(x):
    return {
        s: {k: {str(p): [v.real, v.imag] for p, v in row.items()} for k, row in xs.items()}
        for s, xs in x.items()
    }


def check_sums(x, data):
    for scheme, parts in x.items():
        for p in POWERS:
            parts["sum"][p] = parts["interference_2M0M2"][p] + parts["square_M1"][p]
        for k, v in parts.items():
            compare(v, sc(data[scheme][k], -2, 0), f"{scheme} {k}")
            if scheme == "uv_renormalized":
                for p in (-2, -1):
                    near(v[p], 0, f"{scheme} {k} UV pole", rtol=0, atol=3e-19)


def product_error(a, b, da, db):
    return add(prod(absolute(a), db), prod(da, absolute(b)), prod(da, db))


def qqbar(e):
    q = e["qqbar"]
    require(q["graphs"] == 6 and q["channel"] == "qqbar", "quark sector")
    require([tuple(h["helicity"]) for h in q["helicities"]] == list(ORDERS), "quark helicity coverage")
    weights = [sc(w, -2, 2) for w in q["one_loop_weights_born_metric_momentum"]]
    require(len(weights) == 3, "quark weights")
    ps, pu = weights[0], sc(q["polarizations"]["P_h_u"], -1, 2)
    z = z_h(e["top_mass_GeV"], e["mu_squared_GeV2"])
    compare(z, sc(q["uv_z_h"], -2, 2), "quark z_h", range(-1, 3), rtol=3e-14, atol=3e-18)
    # Each row is the native response to one scalar cell moving by its quoted error.
    # Complex phases of different cells are unconstrained. Absolute sums include
    # fully correlated inputs and the quadratic terms in both products.
    responses = q["scalar_responses"]
    wanted = {
        (i - 2, m) for i, a in enumerate(q["heavy_scalar_abs_errors"]) for m, u in enumerate(a) if u
    }
    require(
        len(responses) == len(wanted) and {(r["power"], r["master"]) for r in responses} == wanted,
        "quark scalar response coverage",
    )
    dw = [{p: 0.0 for p in range(-2, 3)} for _ in range(3)]
    du = {p: 0.0 for p in range(-2, 3)}
    for r in responses:
        near(
            r["input_error"],
            q["heavy_scalar_abs_errors"][r["power"] + 2][r["master"]],
            "scalar cell",
            0,
            0,
        )
        for p in range(-2, 3):
            for k in range(3):
                dw[k][p] += abs(c(r["delta_weights"][p + 2][k]))
            du[p] += abs(c(r["delta_P_K"][p + 2]))
    table = sums()
    budget = {s: {"interference": 0.0, "square": 0.0} for s in SCHEMES}
    born = 0.0
    classes = [{p: 0j for p in POWERS} for _ in range(2)]
    for h in q["helicities"]:
        B, J, L = map(c, h["currents_born_metric_momentum"])
        near(B, c(h["born_amplitude"]), "quark Born", 0, 0)
        born += 2 * abs(B) ** 2
        tree = mul(B, ps)
        tri = add(mul(J, weights[1]), mul(L, weights[2]))
        m1 = add(tree, tri)
        dress = add(ps, pu)
        chain = mul(B, prod(ps, ps))
        closed = prod(dress, tri)
        m2 = add(chain, closed)
        m1r = add(m1, mul(B, z))
        m2r = add(m2, mul(2, prod(z, m1)), mul(B, prod(z, z)))
        for name, series, lo, hi in [
            ("M1_bare", m1, -1, 2),
            ("M1_uv", m1r, -1, 2),
            ("M2_bare", m2, -2, 0),
            ("M2_uv", m2r, -2, 0),
        ]:
            compare(series, sc(h[name], lo, hi), name, range(lo, hi + 1), atol=6e-19)
        dtri = add(mul(abs(J), dw[1]), mul(abs(L), dw[2]))
        dm1 = add(mul(abs(B), dw[0]), dtri)
        for scheme, one, two, vac, dressing in [
            (SCHEMES[0], m1, m2, ps, dress),
            (SCHEMES[1], m1r, m2r, add(ps, z), add(dress, mul(2, z))),
        ]:
            dtwo = add(
                mul(abs(B), product_error(vac, vac, dw[0], dw[0])),
                product_error(dressing, tri, add(dw[0], du), dtri),
            )
            ib = mul(4 * B.conjugate(), two)
            sq = mul(2, prod(conjugate(one), one))
            suffix = "bare" if scheme == "bare" else "uv"
            compare(ib, sc(h["interference_" + suffix], -2, 0), "quark helicity interference")
            compare(sq, sc(h["square_" + suffix], -2, 0), "quark helicity square")
            for p in POWERS:
                table[scheme]["interference_2M0M2"][p] += ib[p]
                table[scheme]["square_M1"][p] += sq[p]
            budget[scheme]["interference"] += 4 * abs(B) * dtwo[0]
            budget[scheme]["square"] += 2 * product_error(one, one, dm1, dm1)[0]
        for p in POWERS:
            classes[0][p] += 4 * B.conjugate() * chain[p]
            classes[1][p] += 4 * B.conjugate() * closed[p]
    check_sums(table, q["spin_colour_sum"])
    class_ref = q["spin_colour_sum"]["bare_interference_by_class"]
    for v, k in zip(
        classes, ("two_vacuum_chain_open_H_2_graphs", "vacuum_on_closed_H_triangle_4_graphs")
    ):
        compare(v, sc(class_ref[k], -2, 0), "quark directed class")
    near(born, q["born_spin_colour_sum"], "quark Born", 3e-13)
    for a in budget.values():
        a["sum"] = a["interference"] + a["square"]
    return export_sums(table), {"scalar_quadrature": budget}


def rows(a, name):
    r = a[name]
    require(len(r) == 2 and all(len(x) == 16 and all(len(t) == 3 for t in x) for x in r), name)
    return r


def transfer_fit_uncertainties(g):
    """Bound the diagnostic all-helicity fit; the central transfer uses its own integral."""
    inputs = g["sewing_inputs"]
    parents = {p["class"]: p for p in inputs["parents"]}
    result = {}
    for i, transfer in enumerate(inputs["transfer"], 1):
        parent = parents[f"Triangle(R{i})"]
        tree = [c(t) for t in transfer["tree"]]
        norm2 = sum(abs(t) ** 2 for t in tree)
        require(norm2 > 0, "nonzero transfer tree")
        proper = [sc(r, -1, 1) for r in transfer["proper"]]
        result[f"R{i}"] = {}
        for src in SOURCES:
            radii = parent["numerator_one_ulp" if src == "holdout_model" else src]
            scale = 1
            if src == "holdout_model":
                hold = parent["holdout"]
                scale = max(hold["worst_target_residual"], hold["worst_cartesian_residual"]) / math.ulp(
                    1.0
                )
            # The octet is (A_ab - A_ba)/2. Propagate its component radii
            # through F = sum_q tree_q* octet_q / sum_q |tree_q|^2.
            df = [
                sum(abs(t) * (r[0] + r[1]) / 2 for t, r in zip(tree, order, strict=True)) * scale / norm2
                for order in radii
            ]
            di = 0.0
            for row, vertex in zip(g["helicities"], proper, strict=True):
                born = [c(v) for v in row["born_ordered"]] + [0j]
                response = 2 * inner(born, [1, -1, 0])
                di += abs(response) * sum(df[n] * abs(vertex[-n]) for n in (0, 1))
            result[f"R{i}"][src] = {"form_factor_eps0_eps1": df, "proper_finite_interference": di}
    return result


def gg(e):
    g = e["gg"]
    require(g["channel"] == "gg" and g["graphs"] == 44, "gluon sector")
    require([tuple(h["helicity"]) for h in g["helicities"]] == list(ORDERS), "gluon helicity coverage")
    I = g["sewing_inputs"]
    parents = {p["class"]: p for p in I["parents"]}
    require(
        len(I["parents"]) == len(parents) == 6 and parents.keys() == CLASSES.keys(),
        "gluon parent classes",
    )
    kernels = [sc(s, -1, 1) for s in I["s_vertex_ratio"]]
    require(len(kernels) == 16, "s vertex helicities")
    require(len(I["transfer"]) == 2 and len(I["open_current"]) == 16, "gluon sewing coverage")
    for v in I["transfer"]:
        require(len(v["tree"]) == len(v["proper"]) == 16, "transfer helicities")
    z = z_h(e["top_mass_GeV"], e["mu_squared_GeV2"])
    w = sc(g["open_line"]["W_h"], -1, 2)
    ps = sc(g["open_line"]["P_h_s"], -1, 2)
    pol = {k: sc(v, -1, 1) for k, v in g["checks"]["assembly"]["polarizations"].items()}
    for k in ("K2", "s", "r1", "r2"):
        require(k in pol, f"gluon vacuum {k}")
    class_sum = {name: {p: 0j for p in POWERS} for name in parents}
    budget = {
        t: {s: {"interference": 0.0, "square": 0.0} for s in SCHEMES}
        for t in (*SOURCES, "combined_model")
    }
    total = sums()
    uncombined_scalar = {s: 0.0 for s in SCHEMES}
    born = 0.0
    ks = {}
    for name, p in parents.items():
        h = p["holdout"]
        require(
            h["checked_graphs"] > 0
            and h["unchecked_graphs"] == 0
            and h["held_out_sites"] > 0
            and h["meets_requested_tolerance"],
            "missing numerator holdouts",
        )
        ks[name] = max(h["worst_target_residual"], h["worst_cartesian_residual"]) / math.ulp(1.0)
        rows(p, "ordered_eps0_eps1")
        for src in SOURCES[:3]:
            rows(p, src)
    for h, t in enumerate(g["helicities"]):
        b = [c(x) for x in t["born_ordered"]] + [0j]
        j = c(I["open_current"][h])
        born += inner(b, b).real
        m1 = [mul(k, w) for k in (j, -j, 0)]
        m2 = [mul(k, prod(ps, w)) for k in (j, -j, 0)]
        d1 = {src: [0.0] * 3 for src in SOURCES}
        d2 = {src: {s: 0.0 for s in SCHEMES} for src in SOURCES}
        born_row = [2 * sum(b[i].conjugate() * G[i][j] for i in COLOURS) for j in COLOURS]
        for name, p in parents.items():
            a = [{q: c(p["ordered_eps0_eps1"][q][h][col]) for q in (0, 1)} for col in COLOURS]
            dress = add(*(pol[k] for k in CLASSES[name]))
            piece = [prod(dress, v) for v in a]
            if name.startswith("Triangle"):
                octet = mul(0.5, add(a[0], mul(-1, a[1])))
                if name == "Triangle(S)":
                    proper = prod(octet, kernels[h])
                else:
                    v = I["transfer"][int(name[-2]) - 1]
                    proper = prod(sc(v["form_factor"], 0, 1), sc(v["proper"][h], -1, 1))
                piece[0] = add(piece[0], proper)
                piece[1] = add(piece[1], mul(-1, proper))
            for col in COLOURS:
                m1[col] = add(m1[col], a[col])
                m2[col] = add(m2[col], piece[col])
            for pwr in POWERS:
                class_sum[name][pwr] += 2 * inner(b, [v[pwr] for v in piece])
            # Combine the dressing, the UV term, and the proper s-vertex
            # for the same complex parent coefficient before taking magnitudes.
            for src in SOURCES:
                r = p[src] if src != "holdout_model" else p["numerator_one_ulp"]
                k = ks[name] if src == "holdout_model" else 1.0
                for col in COLOURS:
                    d1[src][col] += k * r[0][h][col]
                    for scheme in SCHEMES:
                        dz = z if scheme == "uv_renormalized" else {}
                        for n in (0, 1):
                            weight = born_row[col] * (dress[-n] + dz.get(-n, 0.0))
                            if name == "Triangle(S)" and col < 2:
                                weight += (born_row[0] - born_row[1]) * (1 - 2 * col) * kernels[h][-n] / 2
                            d2[src][scheme] += abs(weight) * k * r[n][h][col]
                            if src == "bank_scalar":
                                # Sum magnitudes separately for each use of the same parent.
                                branches = abs(born_row[col]) * (
                                    sum(abs(pol[bridge][-n]) for bridge in CLASSES[name])
                                    + abs(dz.get(-n, 0.0))
                                )
                                if name == "Triangle(S)" and col < 2:
                                    branches += abs((born_row[0] - born_row[1]) * kernels[h][-n]) / 2
                                uncombined_scalar[scheme] += branches * r[n][h][col]
        ren = [add(m2[col], prod(z, m1[col])) for col in COLOURS]
        for field, ss, lo, hi in [
            ("M1_ordered", m1, 0, 1),
            ("M2_bare_ordered", m2, -2, 0),
            ("M2_uv_ordered", ren, -2, 0),
        ]:
            require(len(t[field]) == 3, "gluon ordered colours")
            for col in COLOURS:
                compare(ss[col], sc(t[field][col], lo, hi), field, range(lo, hi + 1), atol=6e-19)
        for scheme, two, tag in [(SCHEMES[0], m2, "bare"), (SCHEMES[1], ren, "uv")]:
            ib = {p: 2 * inner(b, [v[p] for v in two]) for p in POWERS}
            compare(ib, sc(t["interference_" + tag], -2, 0), "gluon helicity interference")
            for p in POWERS:
                total[scheme]["interference_2M0M2"][p] += ib[p]
            total[scheme]["square_M1"][0] += inner([v[0] for v in m1], [v[0] for v in m1])
        # The central transfer form factor is independently integrated. Its
        # numerical variation belongs to the grid check; native parent errors
        # affect its bridge dressing and M1 but not the direct proper vertex.
        for src, dest in budget.items():
            ss = SOURCES if src == "combined_model" else (src,)
            da = [sum(d1[x][col] for x in ss) for col in COLOURS]
            square = 2 * sum(
                abs(sum(m1[i][0].conjugate() * G[i][j] for i in COLOURS)) * da[j] for j in COLOURS
            )
            square += sum(abs(G[i][j]) * da[i] * da[j] for i, j in product(COLOURS, repeat=2))
            for scheme in SCHEMES:
                dest[scheme]["interference"] += sum(d2[x][scheme] for x in ss)
                dest[scheme]["square"] += square
    near(born, g["born_spin_colour_sum"], "gg Born")
    near(born, g["library_born"], "gg library Born")
    for row in g["checks"]["assembly"]["classes"]:
        compare(class_sum.pop(row["class"]), sc(row["interference_2M0M2"], -2, 0), "gluon directed class")
    require(not class_sum, "missing per-class gluon interference")
    check_sums(total, g["spin_colour_sum"])
    budget["separate_uses_bank_scalar"] = {
        scheme: {"interference": rad, "square": budget["bank_scalar"][scheme]["square"]}
        for scheme, rad in uncombined_scalar.items()
    }
    for source in budget.values():
        for a in source.values():
            a["sum"] = a["interference"] + a["square"]
    return export_sums(total), budget
