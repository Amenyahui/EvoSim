"""Independent resources checks; equations preserved from v0.1.13 audit."""

import numpy as np

from .events import close, distance


def local_density(state, c):
    """Independently count focal-inclusive periodic neighbors from saved coordinates."""
    labels, cells = state["plant_species"], state["plant_cells"]
    names = [f"P{s + 1}" for s in range(len(c.plant_sizes))]
    alpha = np.array([[c.plant_competition_alpha[i][j] for j in names] for i in names])
    counts = np.array(
        [
            np.bincount(
                labels[
                    distance(cell, cells, c.spatial["grid_shape"])
                    <= c.spatial["competition_radius"]
                ],
                minlength=len(names),
            )
            for cell in cells
        ]
    ).reshape(len(cells), len(names))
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
