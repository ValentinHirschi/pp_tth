"""Compare the two archived D0937 and D0496 Cartesian files before and after the native affine spin bound."""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "reduction/cluster"))
from sources import require


def compare_pair(left_path, right_path):
    import numpy as np
    from verify_light_box_reversal import cartesian

    left, right = (cartesian(p) for p in (left_path, right_path))
    require(left.keys() == right.keys(), "Cartesian reports have different monomial support")
    words = sorted(left)
    a, b = (np.stack([rows[w] for w in words]) for rows in (left, right))
    raw_difference = np.abs(a - b)
    quadratic = [float(np.max(np.abs(v[:, 2]))) for v in (a, b)]
    raw_components = int(np.count_nonzero(a != b))
    for v in (a, b):
        v[:, 0] -= 2 * v[:, 2]
        v[:, 1] -= 3 * v[:, 2]
        v[:, 2] = 0
    difference = np.abs(a - b)
    return {
        "monomials": len(words),
        "shape_monomial_epsilon_spin_colour": list(a.shape),
        "complex_components_per_fit": int(a.size),
        "differing_raw_complex_components": raw_components,
        "raw_max_abs_complex_difference_by_epsilon": raw_difference.max(axis=(0, 2, 3)).tolist(),
        "raw_max_abs_quadratic_by_input": quadratic,
        "differing_affine_complex_components": int(np.count_nonzero(a != b)),
        "differing_affine_binary64_bit_patterns": int(np.count_nonzero(a.view(np.uint64) != b.view(np.uint64))),
        "affine_max_abs_complex_difference_by_epsilon": difference.max(axis=(0, 2, 3)).tolist(),
    }


def compare_fits(restored):
    names = (("D0937", "D0937-H11-source.jsonl", "D0937-all.jsonl"),
             ("D0496", "D0496-all.jsonl", "D0496-independent-fit.jsonl"))
    return {graph: compare_pair(restored / a, restored / b) for graph, a, b in names}


def unconstrained_projection(unbounded, bounded):
    """Compare projecting before/after the affine map using the exact sum of the two binary64 parts."""
    from shared_triangle_chain import native_weights
    from fractions import Fraction as Q
    from boundary import FIX, read

    born = read(FIX/"two-loop-gg-light-box-born.json")
    require(born["point"] == bounded["point"], "Born projector does not match the scalar chart")
    ordered = born["helicities"][bounded["helicity_index"]]["ordered"]
    # Project the light-box colour direction (-6,-6,1) with the SU(3) Gram matrix.
    projector = complex(float(-24*sum(Q(v["re"]) for v in ordered)),float(24*sum(Q(v["im"]) for v in ordered)))
    raw = native_weights(unbounded)
    constrained = native_weights(bounded)
    require(raw.keys() == constrained.keys() and unbounded["cubic_spin_degree_certificate"] is None and
            bounded["cubic_spin_degree_certificate"]["maximum_degree"] == 1,
            "Unconstrained report did not expose its missing native spin-degree certificate")
    maximum = [0., 0., 0.]
    norm = [0., 0., 0.]
    transformed = [0., 0.]
    counts = [0, 0, 0]
    changed_after = [0, 0]
    zero = (0, 0)
    for word in raw:
        values = (raw[word] + [zero] * 3)[:3]
        expected = (constrained[word] + [zero] * 3)[:3]
        for i, (v, w) in enumerate(zip(values, expected)):
            error = tuple(x-y for x, y in zip(v, w))
            counts[i] += sum(bool(z) for z in error)
            maximum[i] = max(maximum[i], *(abs(float(z)) for z in error))
            norm[i] = max(norm[i], *(abs(float(z)) for z in w))
            if i < 2:
                delta = [x - (2+i)*c - y for x,c,y in zip(v, values[2], w)]
                changed_after[i] += sum(bool(z) for z in delta)
                transformed[i] = max(transformed[i], *(abs(float(z)) for z in delta))
    witness_results = []
    for a,b in zip(unbounded["witnesses"],bounded["witnesses"],strict=True):
        require(a["cartesian_and_mu"] == b["cartesian_and_mu"] and a["scalar_coordinates"] == b["scalar_coordinates"],
                "Legacy fit control uses a different loop momentum")
        q = [complex(*v) for v in a["epsilon_coefficients"]]
        v = [complex(*z) for z in b["epsilon_coefficients"]]
        require(v[2] == 0j, "Certified scalar chart contains a quadratic spin term")
        born_c2 = projector*q[2]
        scale = max(abs(z) for z in v[:2])
        witness_results.append({"scalar_coordinates":a["scalar_coordinates"],"cartesian_and_mu":a["cartesian_and_mu"],
            "unconstrained_complex_epsilon2":[q[2].real,q[2].imag],"largest_certified_affine_magnitude":scale,
            "epsilon2_over_largest_certified_affine_magnitude":abs(q[2])/scale,
            "unconstrained_minus_certified_complex_by_order":[[(x-y).real,(x-y).imag] for x,y in zip(q,v)],
            "twice_Born_colour_times_quadratic_real_imag_at_fixed_loop_momenta":[2*born_c2.real,2*born_c2.imag]})
    return {"fixed_loop_chart_witnesses":witness_results,"H11_colour_Born_projector_before_loop_measure":[projector.real,projector.imag],
            "signed_words":len(raw),"real_components_per_order":2*len(raw),
            "differing_components_before_affine":counts,"largest_absolute_difference_before_affine":maximum,
            "largest_absolute_bounded_component":norm,"differing_components_if_affine_applied_after_conversion":changed_after,
            "largest_absolute_difference_if_affine_applied_after_conversion":transformed,
            "relative_to_largest_component_at_that_order":[v/n for v,n in zip(transformed,norm)]}
