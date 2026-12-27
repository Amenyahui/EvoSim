"""Patch grid, local encounters, local competition and bounded dispersal."""

import numpy as np


def validate_spatial(c):
    s = c.spatial
    required = {
        "grid_shape",
        "boundary",
        "search_radius",
        "competition_radius",
        "plant_dispersal_radius",
        "insect_dispersal_radius",
        "initial_plant_cells",
    }
    required.add("initial_insect_cells")
    if not isinstance(s, dict) or set(s) != required:
        raise ValueError(f"spatial requires exactly {sorted(required)}")
    shape = s["grid_shape"]
    if (
        not isinstance(shape, (tuple, list))
        or len(shape) != 2
        or any(type(x) is not int or x < 1 for x in shape)
    ):
        raise ValueError("grid_shape requires two positive integers")
    if s["boundary"] != "periodic":
        raise ValueError("Only explicit periodic boundaries are implemented")
    for name in (
        "search_radius",
        "competition_radius",
        "plant_dispersal_radius",
        "insect_dispersal_radius",
    ):
        if type(s[name]) is not int or not 0 <= s[name] <= max(shape):
            raise ValueError(f"{name} must be an integer between 0 and max(grid_shape)")
    cell_fields = [
        ("initial_plant_cells", sum(c.plant_sizes)),
        ("initial_insect_cells", sum(c.insect_sizes)),
    ]
    for name, count in cell_fields:
        cells = s[name]
        if cells is not None:
            cells = np.asarray(cells)
            if (
                cells.shape != (count, 2)
                or cells.dtype.kind not in "iu"
                or ((cells < 0) | (cells >= shape)).any()
            ):
                raise ValueError(f"{name} must provide a valid integer cell per individual")


def distance(origin, targets, shape):
    delta = np.abs(np.asarray(targets) - np.asarray(origin))
    return np.minimum(delta, np.asarray(shape) - delta).max(axis=-1)


def initial_positions(c, plant_species, insect_species):
    shape = np.asarray(c.spatial["grid_shape"])
    rng = np.random.default_rng(np.random.SeedSequence([c.seed, 150, 0]))
    cells = c.spatial["initial_plant_cells"]
    plants = (
        rng.integers(0, shape, size=(len(plant_species), 2))
        if cells is None
        else np.asarray(cells, int).reshape(-1, 2).copy()
    )
    insect_cells = c.spatial["initial_insect_cells"]
    insects = (
        np.random.default_rng(np.random.SeedSequence([c.seed, 150, 2])).integers(
            0, shape, size=(len(insect_species), 2)
        )
        if insect_cells is None
        else np.asarray(insect_cells, int).reshape(-1, 2).copy()
    )
    return plants, insects


def candidate_pools(plant_cells, insect_cells, c):
    # O(Nplant*Ninsect) scan for bounded prototypes; index patch occupants for large runs.
    return [
        np.flatnonzero(
            distance(cell, plant_cells, c.spatial["grid_shape"]) <= c.spatial["search_radius"]
        )
        for cell in insect_cells
    ]


def neighbor_counts(plant_cells, labels, c):
    """Per-label focal-inclusive periodic neighbor counts; each patch counted once.

    Returns an (n_plants, n_plant_types) integer array whose row i holds the number
    of plants of every type inside the Chebyshev radius around plant i, including
    plant i itself. Identical counting is used by C1 and by the C0 derivation.
    """
    shape = tuple(c.spatial["grid_shape"])
    occupancy = np.zeros((*shape, len(c.plant_sizes)), dtype=np.int64)
    np.add.at(occupancy, (plant_cells[:, 0], plant_cells[:, 1], labels), 1)
    radius = c.spatial["competition_radius"]
    offsets = [np.unique(np.arange(-radius, radius + 1) % length) for length in shape]
    neighbors = np.zeros_like(occupancy)
    for row in offsets[0]:
        for col in offsets[1]:
            neighbors += np.roll(occupancy, (int(row), int(col)), axis=(0, 1))
    return neighbors[plant_cells[:, 0], plant_cells[:, 1]]


def local_competition(plant_cells, labels, alpha, c):
    """Count each patch once under periodic boundaries; include the focal plant."""
    counts = neighbor_counts(plant_cells, labels, c)
    with np.errstate(over="raise", invalid="raise", divide="raise"):
        return 1 / (1 + np.sum(alpha[labels] * counts, axis=1))


def founder_weighted_alpha0(plant_cells, labels, reference_alpha, c):
    """Derive the label-independent coefficient that preserves founder exposure.

    Under a reference (label-dependent) matrix the realized competition exposure of
    plant i is E_i = sum_j reference_alpha[s_i, s_j] * n_ij, with n_ij the
    focal-inclusive neighbor counts. A homogeneous matrix with coefficient alpha0
    gives exposure alpha0 * N_i where N_i = sum_j n_ij is the total neighborhood
    size. Requiring identical total exposure over the founder state yields

        alpha0 = sum_i E_i / sum_i N_i.

    This is a pairwise (not per-plant mean) weighting, so it is determined by the
    frozen founder positions and the reference matrix alone. It consumes no random
    numbers and does not depend on any simulation outcome.

    Returns the coefficient together with the totals it was derived from.
    """
    counts = neighbor_counts(plant_cells, labels, c)
    exposure = np.sum(reference_alpha[labels] * counts, axis=1)
    total_neighbors = int(counts.sum())
    if total_neighbors <= 0:
        raise ValueError("cannot derive a homogeneous coefficient without founder neighbors")
    total_exposure = float(exposure.sum())
    return total_exposure / total_neighbors, dict(
        total_reference_exposure=total_exposure,
        total_neighbor_count=total_neighbors,
        focal_inclusive=True,
        weighting="pairwise_total_exposure",
    )


def disperse(origins, radius, shape, rng):
    steps = rng.integers(-radius, radius + 1, size=origins.shape)
    return (origins + steps) % np.asarray(shape)


def offspring_cells(state, host, births, kind, c, rng):
    parents = np.repeat(np.arange(len(births)), births)
    if kind == "plant":
        origins = state.plants.cells[parents]
    else:
        selected = host[parents]
        if (selected < 0).any():
            raise ValueError("Obligate-host offspring cannot originate from an unmatched parent")
        origins = state.plants.cells[selected]
    return disperse(origins, c.spatial[f"{kind}_dispersal_radius"], c.spatial["grid_shape"], rng)
