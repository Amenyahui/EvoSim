"""Nonoverlapping cohorts, local density, within-generation recovery and rollback."""

import copy
from types import SimpleNamespace

import numpy as np

from evo_sim.models.plant_insect import get_runner, simulate
from evo_sim.models.plant_insect.biology.plants.demography import plant_resource_update
from evo_sim.models.plant_insect.biology.spatial import local_competition
from evo_sim.models.plant_insect.config.schema import config_payload
from tests.support import config, raises


def plant_config(**changes):
    c = config(**dict(dict(plant_sizes=[2, 0], insect_sizes=[0], generations=4), **changes))
    c.plant_demography.update(background_mortality_rate=0.0, defoliation_mortality_rate=0.0)
    c.spatial.update(
        grid_shape=[1, 1],
        search_radius=0,
        competition_radius=0,
        plant_dispersal_radius=0,
        insect_dispersal_radius=0,
        initial_plant_cells=[[0, 0]] * sum(c.plant_sizes),
        initial_insect_cells=None,
    )
    c.sexual_reproduction.update(insect_mate_radius=0)
    c.genetics["mutation_enabled"] = {"plant": False, "insect": False}
    return c


def runner_for(c):
    r = get_runner()
    r.config["parameters"] = config_payload(c)
    r.config["parameters"].pop("generations")
    r.config["simulation_metadata"]["num_steps_per_episode"] = c.generations
    r.init()
    return r


def test_resource_equations_and_invalid_stock():
    c = plant_config()
    spec = c.plant_demography
    spec.update(background_mortality_rate=np.log(2), defoliation_mortality_rate=np.log(4))
    post, damage, survival, recovered = plant_resource_update(
        [10.0, 4.0, 0.0], [0.0, 2.0, 0.0], [10.0, 8.0, 10.0], spec, np.zeros(3)
    )
    np.testing.assert_allclose(post, [10, 2, 0])
    np.testing.assert_allclose(damage, [0, 0.5, 0])
    np.testing.assert_allclose(survival, 0.5 * 4**-damage)
    np.testing.assert_allclose(recovered, [10, 5, 5])
    for stock, consumed, capacity in (
        ([-1], [0], [2]),
        ([3], [0], [2]),
        ([1], [2], [2]),
        ([0], [0], [0]),
    ):
        raises(lambda: plant_resource_update(stock, consumed, capacity, spec, np.zeros(1)))
    for key in ("microsites_per_cell", "newborn_resource_fraction"):
        bad = copy.deepcopy(c)
        bad.plant_demography[key] = 1
        raises(bad.validate)
    for invalid in (-0.1, float("nan"), True, "0.02"):
        bad = copy.deepcopy(c)
        bad.plant_competition_alpha["P1"]["P2"] = invalid
        raises(bad.validate)


def test_low_resource_without_feeding_is_not_damage_and_recovers():
    spec = plant_config().plant_demography
    _, damage, survival, recovered = plant_resource_update([2.5], [0], [10], spec, [0])
    np.testing.assert_array_equal(damage, [0])
    np.testing.assert_allclose(survival, np.exp(-spec["background_mortality_rate"]))
    np.testing.assert_allclose(recovered, 6.25)


def test_periodic_density_counts_focal_once_and_respects_matrix_direction():
    c = plant_config(plant_sizes=[2, 1])
    c.spatial.update(grid_shape=[3, 3], initial_plant_cells=None, competition_radius=0)
    cells, labels = np.array([[0, 0], [0, 1], [2, 2]]), np.array([0, 1, 0])
    alpha = np.array([[0.2, 0.1], [0.4, 0.3]])
    np.testing.assert_allclose(
        local_competition(cells, labels, alpha, c), 1 / np.array([1.2, 1.3, 1.2])
    )
    for radius in (1, 3):
        c.spatial["competition_radius"] = radius
        np.testing.assert_allclose(
            local_competition(cells, labels, alpha, c), 1 / np.array([1.5, 2.1, 1.5])
        )
    np.testing.assert_array_equal(local_competition(cells, labels, np.zeros((2, 2)), c), np.ones(3))


def test_single_cell_has_no_hard_capacity_or_parent_retention():
    c = plant_config(generations=1)
    c.plant_offspring_lambda = {"P1": 20.0, "P2": 20.0}
    result = simulate(c)
    assert result["metadata"]["status"]["status"] == "completed"
    before, after = result["snapshots"]
    assert len(after["plant_ids"]) > len(before["plant_ids"])
    assert not np.intersect1d(before["plant_ids"], after["plant_ids"]).size
    assert (after["plant_cells"] == 0).all() and "plant_microsite" not in after
    for p in result["populations"]:
        if p["kind"] == "plant":
            assert p["N_retained"] == 0 and p["N_next"] == p["N_offspring"]


def test_all_generations_are_newborn_cohorts_with_full_reference_resource():
    result = simulate(plant_config())
    assert result["metadata"]["status"]["status"] == "completed"
    for before, after in zip(result["snapshots"], result["snapshots"][1:]):
        assert not np.intersect1d(before["plant_ids"], after["plant_ids"]).size
        np.testing.assert_array_equal(after["plant_resource"], np.ones(len(after["plant_ids"])))
        ids = {
            r["offspring_id"]
            for r in result["offspring"]
            if r["kind"] == "plant" and r["generation"] == int(after["generation"])
        }
        assert ids == set(after["plant_ids"])
    for row in result["parents"]:
        assert row["expected_maternal_offspring"] is not None
        assert np.isclose(row["conditional_mu"], row["lambda_s"] * row["F_i"] * row["phi_i"])
        assert np.isclose(
            row["expected_maternal_offspring"],
            row["S_i"] * row["mate_probability"] * row["conditional_mu"],
        )


def test_all_density_regulated_offspring_get_native_genotypes_without_lottery():
    c = plant_config(generations=1)
    c.plant_offspring_lambda = {"P1": 20.0, "P2": 20.0}
    result = simulate(c)
    assert len(result["offspring"]) == len(result["plant_proposals"]) > 2
    assert all(row["established"] and row["microsite"] is None for row in result["plant_proposals"])
    assert len(result["gamete_transmissions"]) == 20 * len(result["offspring"])
    assert [call["offspring_count"] for call in result["metadata"]["slim_calls"]] == [
        len(result["offspring"])
    ]


def test_cohort_storage_budget_and_failure_rollback():
    c = plant_config()
    c.plant_offspring_lambda = {"P1": 20.0, "P2": 20.0}
    initial = 2 * sum(c.plant_sizes) * 10
    c.genetics["max_genotype_values_safety"] = 2 * initial - 1
    r = runner_for(c)
    before = copy.deepcopy(r.state["agents"])
    rt = r.state["environment"]["runtime"]
    rng_before, spatial_before = copy.deepcopy(rt.rng), copy.deepcopy(rt.spatial_rng)
    r.step(1)
    assert r.result["metadata"]["status"]["status"] == "computational_limit"
    assert r.result["metadata"]["stored_genotype_values"] == initial
    assert not any(r.result[name] for name in ("plants", "parents", "offspring", "plant_proposals"))
    for kind, values in before.items():
        for key, value in values.items():
            np.testing.assert_array_equal(value, r.state["agents"][kind][key])
    for phase in rng_before:
        for old_taxon, new_taxon in zip(rng_before[phase], rt.rng[phase], strict=True):
            for old, new in zip(old_taxon, new_taxon, strict=True):
                assert old.bit_generator.state == new.bit_generator.state
    assert [r.bit_generator.state for r in spatial_before] == [
        r.bit_generator.state for r in rt.spatial_rng
    ]


def test_tolerance_supports_current_reproduction_without_stock_inheritance():
    c = plant_config(generations=2, insect_sizes=[2], choice_mode="forced")
    c.contact_response["intercept"] = 1000
    r = runner_for(c)
    r.state["agents"]["insects"]["sex"][:] = [0, 1]
    rt = r.state["environment"]["runtime"]
    rt.rng[3][1][0] = SimpleNamespace(poisson=lambda mu: np.full(len(mu), 12, int))
    r.step()
    assert r.result["metadata"]["status"]["status"] == "completed"
    assert sum(row["X"] for row in r.result["plants"]) > 0
    parents = {
        (row["generation"], row["individual_id"]): row
        for row in r.result["parents"]
        if row["kind"] == "plant"
    }
    for row in r.result["plants"]:
        parent = parents[row["generation"], row["plant_id"]]
        factor = max(0, 1 - row["defense_cost"] - row["voc_cost"])
        factor *= row["resource_after_recovery"] / row["resource_capacity"]
        assert np.isclose(parent["F_i"], factor)
        assert np.isclose(parent["W_i"], parent["S_i"] * factor * row["density_phi"])
        assert row["resource_next"] is None and row["R"] == row["resource_capacity"]
