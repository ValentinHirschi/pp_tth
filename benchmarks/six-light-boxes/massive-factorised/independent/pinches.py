"""Regenerate the 96 massive-line propagator cancellations on the archived native routing."""

import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

import mpmath as mp

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE.parent.parent)]
import factorised as f
import moments
from regenerate import RULES, massive_jet, moment_key
from replay import MASK_COUNTS, read_pinned


def massive_slots(props, mask):
    """Classify by loop momentum before comparing shifts/masses; K² and L² have identical shifts."""
    selected = [i for i in range(8) if mask & (1 << i)]

    def loop(i):
        a, b = props[i][:2]
        return (a, b) if a > 0 or (a == 0 and b > 0) else (-a, -b)

    (massive,) = {loop(i) for i in selected if props[i][3]}
    return [i for i in selected if loop(i) == massive]


def run():
    mp.mp.dps = 50
    fixture = read_pinned("fixture.json.gz")
    gram = f.gram_from_chart(fixture["kinematic_chart"])
    props, forms = f.load_d0934_chart(gram)
    specs = []
    for mask in sorted(MASK_COUNTS):
        for slot in massive_slots(props, mask):
            for extra in (None, 8, 10):
                denominator = (mask, (slot,) if extra is None else (slot, extra))
                reduced = (mask & ~(1 << slot), () if extra is None else (extra,))
                specs.append((mask, slot, extra, denominator, reduced))
    states = {}
    needed = defaultdict(set)
    for _, _, _, denominator, reduced in specs:
        for key in (denominator, reduced):
            if key in states:
                continue
            mask, numerator = key
            # Append copies of the selected numerator forms as auxiliary slots; all retained propagators keep power +1.
            word = tuple((mask >> i) & 1 for i in range(8)) + (0, 0, 0) + (-1,) * len(numerator)
            loops, terms = f.word_tensor_terms(props, forms + [forms[i] for i in numerator], word, gram)
            loops = tuple(tuple(lines) for lines in loops)
            for i, lines in enumerate(loops):
                if len(lines) >= 3 and any(m for _, m in lines):
                    for term in terms:
                        needed[lines].add(moment_key(lines, term[i], term[i + 2]))
            states[key] = (loops, terms)
    tables = {
        lines: moments.integrate(lines, gram, f.gdot, keys, *RULES["production"][len(lines)])
        for lines, keys in needed.items()
    }
    caches = defaultdict(dict)

    def jet(lines, indices, j, G, abs_sign, cache):
        if lines not in tables:
            return f.one_loop_factor_jet(lines, indices, j, G, abs_sign, cache)
        key = (indices, j)
        if key not in cache:
            cache[key] = massive_jet(lines, indices, j, tables[lines])
        return cache[key]

    values = {}
    for key, (loops, terms) in states.items():
        v = f.contract_tensor_terms(loops, terms, gram, [caches[lines] for lines in loops], (-1, -1), jet)
        values[key] = [f.j_get(v, o) for o in range(-4, 1)]
    rows = []
    for mask, slot, extra, left, right in specs:
        a, b = values[left], values[right]
        scale = max(map(abs, b))
        delta = max(abs(x - y) for x, y in zip(a, b, strict=True))
        category = "box_to_triangle" if len(massive_slots(props, mask)) == 4 else "triangle_to_bubble"
        rows.append(
            {
                "mask": mask,
                "cancelled_slot": slot,
                "extra_numerator_slot": extra,
                "reference": category,
                "scaled_difference": float(delta / scale if scale else delta),
            }
        )
    counts = Counter(r["reference"] for r in rows)
    worst = max(r["scaled_difference"] for r in rows)
    if counts != {"triangle_to_bubble": 72, "box_to_triangle": 24} or not worst < 6e-11:
        raise ValueError(f"Pinch check failed: {counts}, maximum {worst}")
    return {"counts": dict(counts), "worst_scaled_difference": worst, "identities": rows}


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
