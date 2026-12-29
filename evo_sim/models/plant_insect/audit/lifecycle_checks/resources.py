"""Independent resources checks; equations preserved from v0.1.13 audit."""

import numpy as np

from .events import close, distance


def reference_alpha(c):
    """Read the label-dependent reference matrix from the saved configuration."""
    names = [f"P{s + 1}" for s in range(len(c.plant_sizes))]
    return np.array([[c.plant_competition_alpha[i][j] for j in names] for i in names])


def neighbor_counts(cells, labels, c):
    """Independent focal-inclusive periodic neighbor counts; each patch counted once."""
    shape = np.asarray(c.spatial["grid_shape"])
    radius = c.spatial["competition_radius"]
    rows = []
    for cell in cells:
        inside = distance(cell, cells, shape) <= radius
        rows.append(np.bincount(labels[inside], minlength=len(c.plant_sizes)))
    return np.asarray(rows, dtype=np.int64).reshape(len(cells), len(c.plant_sizes))


def resolved_alpha(c, founder_cells, founder_labels):
    """Independently rebuild the executed competition matrix for the declared mode.

    For C1 this is the reference matrix. For C0 the label-independent coefficient
    is either the pre-declared constant or re-derived from the saved founder state
    with the same focal-inclusive pairwise total-exposure rule used by production,
    implemented here without importing the production biology module.
    """
    reference = reference_alpha(c)
    spec = c.plant_competition
    if spec["mode"] == "maternal_label":
        return reference, None
    if spec["alpha0_source"] == "fixed":
        alpha0 = float(spec["alpha0"])
        derivation = dict(
            alpha0=alpha0,
            alpha0_source="fixed",
            total_reference_exposure=None,
            total_neighbor_count=None,
            focal_inclusive=True,
            weighting="predeclared_constant",
        )
    else:
        counts = neighbor_counts(founder_cells, founder_labels, c)
        exposure = np.sum(reference[founder_labels] * counts, axis=1)
        total_neighbors = int(counts.sum())
        assert total_neighbors > 0, "founder state has no neighbors"
        alpha0 = float(exposure.sum()) / total_neighbors
        derivation = dict(
            alpha0=alpha0,
            alpha0_source="founder_exposure",
            total_reference_exposure=float(exposure.sum()),
            total_neighbor_count=total_neighbors,
            focal_inclusive=True,
            weighting="pairwise_total_exposure",
        )
    return np.full_like(reference, alpha0), derivation


def local_density(state, c, alpha=None):
    """Independently count focal-inclusive periodic neighbors from saved coordinates."""
    labels, cells = state["plant_species"], state["plant_cells"]
    if alpha is None:
        alpha = reference_alpha(c)
    counts = neighbor_counts(cells, labels, c)
    return 1 / (1 + np.sum(alpha[labels] * counts, axis=1))


def vector(value, labels, prefix):
    if isinstance(value, dict):
        return np.array([value[f"{prefix}{s + 1}"] for s in labels], float)
    values = np.asarray(value, float)
    return np.full(len(labels), float(values)) if values.ndim == 0 else values[labels]


def resource_shares(host, demand, stock):
    """Reconstruct proportional allocation, including ordered floating-point budget repair."""
    total = np.bincount(host, weights=demand, minlength=len(stock))
    gamma = np.ones(len(stock))
    limited = total > stock
    gamma[limited] = stock[limited] / total[limited]
    x = demand * gamma[host]
    consumed = np.bincount(host, weights=x, minlength=len(stock))

    def ordered_total(values):
        amount = 0.0
        for value in values:
            amount += float(value)
        return amount

    # Sum each over-budget host in consumer order. A common factor preserves equal access;
    # a residual near zero must match this repair, not receive a looser global tolerance.
    for plant in np.flatnonzero(consumed > stock):
        selected = np.flatnonzero(host == plant)
        shares = x[selected].copy()
        used = consumed[plant]
        factor = 1.0
        for _ in range(3):
            if used <= stock[plant]:
                break
            correction = np.nextafter(stock[plant] / used, 0.0)
            factor *= correction
            shares *= correction
            used = ordered_total(shares)
        if used > stock[plant]:
            low, high = 0.0, 1.0
            for _ in range(64):
                middle = (low + high) / 2
                if ordered_total(shares * middle) <= stock[plant]:
                    low = middle
                else:
                    high = middle
            factor *= low
            shares *= low
            used = ordered_total(shares)
        gamma[plant] *= factor
        x[selected] = shares
        consumed[plant] = used
    assert (consumed <= stock).all(), "resource budget"
    close(consumed, np.minimum(total, stock), "proportional resource conservation")
    return total, gamma, x, consumed
