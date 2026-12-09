"""Logarithmic moments of the four massive triangles and one box on the physical sheet.

For lambda = j + 2 - n, integrate x**alpha * Delta**lambda * log(Delta-i0)**k.
The change of variables, deformed contour and binary64 rule follow the production
calculation. The exact Cayley matrix is built directly from the native shifts.
"""

import math

import numpy as np


def cayley(lines, gram, dot):
    masses = [m2 for _, m2 in lines]
    invariants = []
    for r, _ in lines:
        row = []
        for s, _ in lines:
            shift = tuple(a - b for a, b in zip(r, s, strict=True))
            row.append(dot(shift, shift, gram))
        invariants.append(row)
    for i, mi in enumerate(masses):
        if mi:
            continue
        neighbours = [j for j in range(len(lines)) if j != i]
        if any(masses[j] == invariants[i][j] == 0 for j in neighbours):
            raise ValueError("Massive factor has a collinear configuration")
        if sum(invariants[i][j] == masses[j] for j in neighbours) >= 2:
            raise ValueError("Massive factor has a soft configuration")
    matrix = [
        [(mi + mj - invariants[i][j]) / 2 for j, mj in enumerate(masses)] for i, mi in enumerate(masses)
    ]
    return np.asarray(matrix, dtype=float)


def tanh_sinh(m):
    step = 3.2 / m
    s = np.arange(-m, m + 1) * step
    u = 0.5 * math.pi * np.sinh(s)
    x = 1.0 / (1.0 + np.exp(-2 * u))
    w = step * 0.5 * math.pi * np.cosh(s) / (2 * np.cosh(u) ** 2)
    interior = (x > 0) & (x < 1) & (w > 1e-300)
    return x[interior], w[interior]


def simplex_chunks(matrix, m):
    """Primary sectors of the simplex, with a further ordered split at each massless corner."""
    n = len(matrix)
    grid, weights = tanh_sinh(m)
    rest = np.stack([g.ravel() for g in np.meshgrid(*([grid] * (n - 2)), indexing="ij")], axis=1)
    wrest = np.prod(
        np.stack([g.ravel() for g in np.meshgrid(*([weights] * (n - 2)), indexing="ij")]), axis=0
    )
    for lead in range(n):
        others = [i for i in range(n) if i != lead]
        sub_sectors = range(n - 1) if matrix[lead, lead] == 0 else [None]
        for sub in sub_sectors:
            for first, wfirst in zip(grid, weights, strict=True):
                u = np.column_stack([np.full(len(rest), first), rest])
                t = u.copy()
                dt = np.broadcast_to(np.eye(n - 1), (len(u), n - 1, n - 1)).copy()
                if sub is not None:
                    for c in range(n - 1):
                        if c != sub:
                            t[:, c] = u[:, sub] * u[:, c]
                            dt[:, c, c] = u[:, sub]
                            dt[:, c, sub] = u[:, c]
                total = 1 + t.sum(axis=1)
                x = np.zeros((len(u), n))
                x[:, lead] = 1 / total
                dx = np.zeros((len(u), n, n - 1))
                for c, i in enumerate(others):
                    x[:, i] = t[:, c] / total
                    dx[:, lead, c] = -1 / total**2
                    for d, j in enumerate(others):
                        dx[:, j, c] = (1.0 if c == d else 0.0) / total - t[:, d] / total**2
                yield x, wfirst * wrest, np.einsum("nij,njk->nik", dx, dt)


def on_contour(matrix, x, jac, tau):
    """Complex nodes, oriented measure and Delta, with a sampled homotopy sign check."""
    n = len(matrix)
    gradient = 2 * x @ matrix
    centred = gradient - np.sum(x * gradient, axis=1)[:, None]
    z = x - 1j * tau * x * centred
    dz = np.broadcast_to(np.eye(n), (len(x), n, n)).astype(complex).copy()
    dz -= (
        1j
        * tau
        * (
            np.einsum("ni,ij->nij", centred, np.eye(n))
            + x[:, :, None] * (2 * matrix[None, :, :] - 2 * gradient[:, None, :])
        )
    )
    det = np.linalg.det(np.einsum("nij,njk->nik", dz, jac)[:, : n - 1, :])
    orientation = np.sign(np.linalg.det(jac[:, : n - 1, :]))
    delta = np.einsum("ni,ij,nj->n", z, matrix, z)
    ratio = np.max(delta.imag / np.maximum(np.abs(delta), 1e-300))
    for fraction in (0.25, 0.5, 0.75):
        midway = x - 1j * (fraction * tau) * x * centred
        value = np.einsum("ni,ij,nj->n", midway, matrix, midway)
        ratio = max(ratio, np.max(value.imag / np.maximum(np.abs(value), 1e-300)))
    if not math.isfinite(ratio) or ratio > 1e-12:
        raise ValueError(f"Deformed contour fails the sampled Im(Delta)/|Delta| guard: {ratio}")
    return z, det * orientation, delta


def physical_log(delta):
    """Return log(Delta - i0), including negative reals reached with either IEEE zero sign."""
    lower = np.array(delta, dtype=complex, copy=True)
    # Assign the imaginary component directly. Reconstructing a complex array with real + 1j*y
    # can turn -0.0 into +0.0 before the logarithm sees the side of its cut.
    lower.imag = np.where(lower.imag < 0.0, lower.imag, -0.0)
    return np.log(lower)


def integrate(lines, gram, dot, keys, m, relative_tau, max_log=6):
    matrix = cayley(lines, gram, dot)
    tau = relative_tau / float(np.max(np.abs(matrix)))
    moments = {key: np.zeros(max_log + 1, dtype=complex) for key in sorted(keys)}
    for x, weights, jac in simplex_chunks(matrix, m):
        z, measure, delta = on_contour(matrix, x, jac, tau)
        log_delta = physical_log(delta)
        powers = [np.ones_like(log_delta)]
        for _ in range(max_log):
            powers.append(powers[-1] * log_delta)
        weight = weights * measure
        node_powers = {}
        for (alpha, exponent), values in moments.items():
            integrand = weight * np.exp(exponent * log_delta) if exponent else weight
            for i, power in enumerate(alpha):
                if power:
                    if (i, power) not in node_powers:
                        node_powers[i, power] = z[:, i] ** power
                    integrand = integrand * node_powers[i, power]
            values += np.array([np.sum(integrand * p) for p in powers])
    if any(not np.all(np.isfinite(v)) for v in moments.values()):
        raise ValueError("Non-finite massive-factor moment")
    return moments
