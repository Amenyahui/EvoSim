"""Competition-mode contract: C0 homogeneous versus C1 maternal-label competition.

Covers the requirements of the scientific optimization plan section 2:
analytic hand checks, boundary cases, label-permutation invariance, the
founder-derived alpha0, configuration validation, and independent audit
agreement. C1 must remain bit-identical to the historical mechanism.
"""

import numpy as np

from evo_sim.models.plant_insect.audit.lifecycle_checks import resources as audit_resources
from evo_sim.models.plant_insect.audit.run import audit_run
from evo_sim.models.plant_insect.batch import save_result
from evo_sim.models.plant_insect.biology import spatial
from evo_sim.models.plant_insect.simulator import simulate
from tests.support import config, raises

HOMOGENEOUS_FIXED = dict(
    mode="homogeneous",
    alpha0=0.0065,
    alpha0_source="fixed",
    provenance=dict(kind="theoretical_placeholder"),
)
HOMOGENEOUS_FOUNDER = dict(
    mode="homogeneous",
    alpha0=None,
    alpha0_source="founder_exposure",
    provenance=dict(kind="theoretical_placeholder"),
)
MATERNAL = dict(
    mode="maternal_label",
    alpha0=None,
    alpha0_source=None,
    provenance=dict(kind="theoretical_placeholder"),
)


def _competition(c, **changes):
    c.plant_competition = dict(changes)
    return c


def _brute_force_counts(cells, labels, shape, radius, n_types):
    """Reference neighbor counts from the definition, independent of both implementations."""
    cells = np.asarray(cells)
    labels = np.asarray(labels)
    out = np.zeros((len(cells), n_types), dtype=np.int64)
    for i, cell in enumerate(cells):
        delta = np.abs(cells - cell)
        delta = np.minimum(delta, np.asarray(shape) - delta)
        inside = delta.max(axis=-1) <= radius
        for label in range(n_types):
            out[i, label] = int(np.count_nonzero(inside & (labels == label)))
    return out


def test_neighbor_counts_match_definition_and_audit():
    """Production and audit neighbor counts equal a direct definition-based count."""
    rng = np.random.default_rng(20261222)
    for shape, radius in (((5, 5), 1), ((5, 5), 0), ((4, 6), 2), ((3, 3), 1), ((7, 2), 3)):
        c = config()
        c.spatial.update(grid_shape=list(shape), competition_radius=radius)
        n_types = len(c.plant_sizes)
        cells = rng.integers(0, np.asarray(shape), size=(40, 2))
        labels = rng.integers(0, n_types, size=40)
        expected = _brute_force_counts(cells, labels, shape, radius, n_types)
        production = spatial.neighbor_counts(cells, labels, c)
        audit = audit_resources.neighbor_counts(cells, labels, c)
        np.testing.assert_array_equal(production, expected)
        np.testing.assert_array_equal(audit, expected)


def test_focal_inclusion_and_boundary_cases():
    """Focal plant counts; radius 0, wraparound, co-located plants and empty populations."""
    c = config()
    c.spatial.update(grid_shape=[5, 5], competition_radius=1)
    # Single isolated plant: only itself is inside the neighborhood.
    cells = np.array([[2, 2]])
    labels = np.array([0])
    np.testing.assert_array_equal(spatial.neighbor_counts(cells, labels, c), [[1, 0]])

    # Periodic wraparound: a plant at (0,0) sees (4,4) and (0,4).
    cells = np.array([[0, 0], [4, 4], [0, 4], [2, 2]])
    labels = np.array([0, 1, 0, 1])
    counts = spatial.neighbor_counts(cells, labels, c)
    np.testing.assert_array_equal(counts[0], [2, 1])

    # Radius 0 counts only the focal patch, including co-located plants.
    c.spatial.update(competition_radius=0)
    cells = np.array([[1, 1], [1, 1], [1, 1], [3, 3]])
    labels = np.array([0, 0, 1, 1])
    counts = spatial.neighbor_counts(cells, labels, c)
    np.testing.assert_array_equal(counts[0], [2, 1])
    np.testing.assert_array_equal(counts[3], [0, 1])

    # Empty population returns an empty result rather than failing.
    empty_cells = np.empty((0, 2), dtype=int)
    empty_labels = np.empty(0, dtype=int)
    assert spatial.neighbor_counts(empty_cells, empty_labels, c).shape == (0, len(c.plant_sizes))
    phi = spatial.local_competition(empty_cells, empty_labels, np.full((2, 2), 0.01), c)
    assert phi.shape == (0,)


def test_phi_matches_hand_computed_small_population():
    """phi equals the analytic form for both production and audit."""
    c = config()
    c.spatial.update(grid_shape=[4, 4], competition_radius=1)
    cells = np.array([[0, 0], [0, 1], [3, 3], [2, 2]])
    labels = np.array([0, 0, 1, 1])
    counts = _brute_force_counts(cells, labels, (4, 4), 1, 2)
    for mode_alpha in (
        np.array([[0.02, 0.005], [0.005, 0.02]]),
        np.full((2, 2), 0.0065),
    ):
        expected = 1 / (1 + np.sum(mode_alpha[labels] * counts, axis=1))
        np.testing.assert_allclose(
            spatial.local_competition(cells, labels, mode_alpha, c), expected, rtol=0, atol=1e-15
        )
        np.testing.assert_allclose(
            audit_resources.local_density(
                dict(plant_species=labels, plant_cells=cells), c, mode_alpha
            ),
            expected,
            rtol=0,
            atol=1e-15,
        )


def test_homogeneous_phi_is_invariant_under_label_permutation():
    """C0 must not depend on the maternal source label; C1 must."""
    rng = np.random.default_rng(7)
    c = config()
    c.spatial.update(grid_shape=[6, 6], competition_radius=1)
    cells = rng.integers(0, 6, size=(60, 2))
    labels = rng.integers(0, len(c.plant_sizes), size=60)
    permutation = rng.permutation(len(labels))
    permuted = labels[permutation]

    alpha_c0 = np.full((2, 2), 0.0065)
    phi_c0 = spatial.local_competition(cells, labels, alpha_c0, c)
    phi_c0_permuted = spatial.local_competition(cells, permuted, alpha_c0, c)
    # Identical per individual, because exposure depends only on total neighborhood size.
    np.testing.assert_array_equal(phi_c0, phi_c0_permuted)

    alpha_c1 = np.array([[0.02, 0.005], [0.005, 0.02]])
    phi_c1 = spatial.local_competition(cells, labels, alpha_c1, c)
    phi_c1_permuted = spatial.local_competition(cells, permuted, alpha_c1, c)
    assert not np.array_equal(phi_c1, phi_c1_permuted)


def test_founder_weighted_alpha0_matches_independent_derivation():
    """alpha0 preserves total founder exposure under the pairwise weighting rule."""
    rng = np.random.default_rng(11)
    c = config()
    c.spatial.update(grid_shape=[6, 6], competition_radius=1)
    cells = rng.integers(0, 6, size=(50, 2))
    labels = rng.integers(0, len(c.plant_sizes), size=50)
    reference = np.array([[0.02, 0.005], [0.005, 0.02]])

    alpha0, derivation = spatial.founder_weighted_alpha0(cells, labels, reference, c)
    counts = _brute_force_counts(cells, labels, (6, 6), 1, 2)
    expected_exposure = float(np.sum(reference[labels] * counts, axis=1).sum())
    expected_total = int(counts.sum())
    assert derivation["total_neighbor_count"] == expected_total
    assert derivation["total_reference_exposure"] == expected_exposure
    assert derivation["focal_inclusive"] is True
    np.testing.assert_allclose(alpha0, expected_exposure / expected_total, rtol=0, atol=1e-15)

    # Total exposure under the derived homogeneous matrix equals the reference total.
    homogeneous = np.full((2, 2), alpha0)
    np.testing.assert_allclose(
        float(np.sum(homogeneous[labels] * counts, axis=1).sum()),
        expected_exposure,
        rtol=1e-12,
        atol=0,
    )

    # The audit derives the same coefficient without importing production biology.
    c.plant_competition = dict(HOMOGENEOUS_FOUNDER)
    audit_alpha, audit_derivation = audit_resources.resolved_alpha(c, cells, labels)
    np.testing.assert_allclose(audit_alpha, homogeneous, rtol=0, atol=1e-15)
    np.testing.assert_allclose(audit_derivation["alpha0"], alpha0, rtol=0, atol=1e-15)
    np.testing.assert_allclose(
        audit_derivation["total_reference_exposure"], expected_exposure, rtol=0, atol=1e-15
    )
    assert audit_derivation["total_neighbor_count"] == expected_total


def test_single_label_makes_c0_founder_identical_to_c1():
    """With a single label present the founder-derived coefficient reduces to alpha_intra.

    This is the sharpest available consistency check on the derivation rule: when only
    one maternal-source label exists, every neighbour is a same-label neighbour, so
    preserving total pairwise exposure must recover the label-dependent matrix exactly
    and the two modes must produce the same competition factor for every individual.
    """
    rng = np.random.default_rng(13)
    c = config()
    c.spatial.update(grid_shape=[6, 6], competition_radius=1)
    cells = rng.integers(0, 6, size=(50, 2))
    labels = np.zeros(50, dtype=np.int64)  # only label 0 is present
    reference = np.array([[0.02, 0.005], [0.005, 0.02]])

    alpha0, derivation = spatial.founder_weighted_alpha0(cells, labels, reference, c)
    np.testing.assert_allclose(alpha0, reference[0, 0], rtol=0, atol=1e-15)
    assert derivation["total_neighbor_count"] > 0

    phi_c1 = spatial.local_competition(cells, labels, reference, c)
    phi_c0 = spatial.local_competition(cells, labels, np.full((2, 2), alpha0), c)
    np.testing.assert_allclose(phi_c1, phi_c0, rtol=1e-12, atol=0)

    # The independent audit must reach the same coefficient without production biology.
    c.plant_competition = dict(HOMOGENEOUS_FOUNDER)
    audit_alpha, audit_derivation = audit_resources.resolved_alpha(c, cells, labels)
    np.testing.assert_allclose(audit_alpha, np.full((2, 2), alpha0), rtol=0, atol=1e-15)
    np.testing.assert_allclose(audit_derivation["alpha0"], reference[0, 0], rtol=0, atol=1e-15)


def test_plant_competition_configuration_contract():
    """The mode block is validated and cannot silently fall back."""
    c = config()
    assert c.plant_competition == MATERNAL
    c.validate()  # The historical default must stay valid and unchanged.

    for bad in (
        dict(
            mode="trait_overlap", alpha0=None, alpha0_source=None, provenance=MATERNAL["provenance"]
        ),
        dict(
            mode="homogeneous", alpha0=None, alpha0_source=None, provenance=MATERNAL["provenance"]
        ),
        dict(
            mode="homogeneous",
            alpha0=0.01,
            alpha0_source="empirical",
            provenance=MATERNAL["provenance"],
        ),
        dict(
            mode="homogeneous",
            alpha0=None,
            alpha0_source="fixed",
            provenance=MATERNAL["provenance"],
        ),
        dict(
            mode="homogeneous",
            alpha0=0.01,
            alpha0_source="founder_exposure",
            provenance=MATERNAL["provenance"],
        ),
        dict(
            mode="homogeneous",
            alpha0=-0.01,
            alpha0_source="fixed",
            provenance=MATERNAL["provenance"],
        ),
        dict(
            mode="homogeneous",
            alpha0=float("nan"),
            alpha0_source="fixed",
            provenance=MATERNAL["provenance"],
        ),
        dict(
            mode="maternal_label",
            alpha0=0.01,
            alpha0_source="fixed",
            provenance=MATERNAL["provenance"],
        ),
        dict(
            mode="maternal_label", alpha0=None, alpha0_source=None, provenance=dict(kind="measured")
        ),
    ):
        raises(_competition(config(), **bad).validate)

    for good in (HOMOGENEOUS_FIXED, HOMOGENEOUS_FOUNDER, MATERNAL):
        _competition(config(), **good).validate()

    # Missing keys are rejected outright.
    raises(_competition(config(), mode="homogeneous").validate)
    raises(
        _competition(config(), **dict(HOMOGENEOUS_FIXED, alpha0_source="fixed", extra=1)).validate
    )


def test_homogeneous_modes_run_and_pass_independent_audit(tmp_path=None):
    """C0 executes a full lifecycle and the independent audit reproduces it."""
    import tempfile
    from pathlib import Path

    results = {}
    for name, block in (
        ("c1", MATERNAL),
        ("c0_fixed", HOMOGENEOUS_FIXED),
        ("c0_founder", HOMOGENEOUS_FOUNDER),
    ):
        c = _competition(config(generations=2), **block)
        c.validate()
        result = simulate(c)
        assert result["metadata"]["status"]["status"] == "completed", name
        assert result["metadata"]["plant_competition_mode"] == block["mode"]
        alpha = np.asarray(result["metadata"]["resolved_plant_competition_alpha"], float)
        if block["mode"] == "homogeneous":
            assert np.all(alpha == alpha[0, 0]), name
            derivation = result["metadata"]["plant_competition_derivation"]
            assert derivation is not None and derivation["alpha0_source"] == block["alpha0_source"]
        else:
            assert not np.all(alpha == alpha[0, 0]), name
            assert result["metadata"]["plant_competition_derivation"] is None
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "run"
            save_result(result, path)
            checked = audit_run(path)
            assert checked["execution_success"], name
            assert checked["genetic_audit"], name
        results[name] = alpha
    # C1 keeps the historical label-dependent matrix.
    np.testing.assert_array_equal(results["c1"], np.array([[0.02, 0.005], [0.005, 0.02]]))


def test_alpha0_derivation_consumes_no_random_draws():
    """Enabling C0 must not perturb the random streams used by other stages."""
    c1 = _competition(config(generations=1), **MATERNAL)
    c0 = _competition(config(generations=1), **HOMOGENEOUS_FOUNDER)
    c1.validate()
    c0.validate()
    r1 = simulate(c1)
    r0 = simulate(c0)
    calls1 = {(x["generation"], x["kind"]): x["meiosis_seed"] for x in r1["metadata"]["slim_calls"]}
    calls0 = {(x["generation"], x["kind"]): x["meiosis_seed"] for x in r0["metadata"]["slim_calls"]}
    assert calls1 == calls0
