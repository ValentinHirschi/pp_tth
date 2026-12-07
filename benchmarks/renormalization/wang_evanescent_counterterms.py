"""Spin-summed one-loop CDR minus HV counterterms at the three Wang gg events.

The quantities are the epsilon coefficient of doubled Born interference in
units m_t = mu = 1 with alpha_s/(4 pi) stripped. The external spin trace and
the Chen colour matrix are independent of the native virtual amplitude.
"""
import json

import numpy as np

from wang_cdr_simple_parts import (
    ORACLE, anomalous_dimensions, ordered_matrix, tree_densities,
)


def internal_mass_overlap(event, metric, step):
    """Return 2 Re <B|m dB/dm>, with only the internal propagator mass varied."""
    def density(mass):
        return np.array([np.sum(rho*metric) for rho in tree_densities(event, mass)])

    # The density is 2 <B|B>, so one half of its derivative is wanted.
    return (density(1-2*step) - 8*density(1-step) + 8*density(1+step)
            - density(1+2*step))/(24*step)


def counterterms(event):
    # ordered_matrix combines the colour metric with the input operator.
    gram = np.array(ordered_matrix(np.eye(3)))[:2, :2]
    h = (event["mH_GeV"]/event["mt_GeV"])**2
    gamma_zero = anomalous_dimensions([1, h, *event["native_chart_over_mt2"]])[0]
    single = np.array(ordered_matrix(np.array(gamma_zero)/2))[:2, :2]
    densities = tree_densities(event)
    born = np.array([np.sum(rho*gram) for rho in densities])
    coarse = internal_mass_overlap(event, gram, 0.00025)
    fine = internal_mass_overlap(event, gram, 0.000125)
    refinement = np.max(abs(fine-coarse))/max(1, np.max(abs(fine)))
    if refinement > 2e-10:
        raise ValueError(f"internal propagator mass derivative failed at {event['point']}")

    cf = 4/3
    beta_zero = 23/3
    # External legs/Yukawa/coupling and internal OS mass insertions.
    # The n_extra(n_extra-1) multiplicity supplies the epsilon^2 densities.
    ultraviolet = (-8*cf*born[1] - (6*cf+beta_zero)*born[2]
                   - 4*cf*fine[1] - 3*cf*fine[2])
    infrared = np.sum(densities[2]*single)
    return {"event": event["point"], "uv": [ultraviolet.real, ultraviolet.imag],
            "ir": [infrared.real, infrared.imag],
            "relative_mass_derivative_refinement": refinement}


if __name__ == "__main__":
    events = json.loads((ORACLE / "boosted_born.json").read_text())["events"]
    print(json.dumps([counterterms(event) for event in events], indent=2))
