"""Ecological resource conservation retained through the genetic migration."""

from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from evo_sim.models.plant_insect import simulate
from evo_sim.models.plant_insect.audit import audit_run
from evo_sim.models.plant_insect.batch import save_result
from evo_sim.models.plant_insect.biology.insects import feeding as _feeding
from tests.support import config, raises


def test_T15_resource_conservation_and_order():
    rng = np.random.default_rng(901)
    host = rng.integers(0, 7, 1000)
    _, capacity, demand = (
        rng.uniform(0, 1, 1000),
        rng.uniform(0.01, 1, 7),
        rng.uniform(0.1, 2, 1000),
    )
    a = _feeding.allocate_resources(host, capacity, demand)
    assert (a["x"] >= 0).all() and (a["x"] <= a["d"]).all()
    assert (a["X"] <= capacity).all()
    np.testing.assert_allclose(a["X"], np.minimum(a["total_demand"], capacity))
    order = rng.permutation(len(host))
    b = _feeding.allocate_resources(host[order], capacity, demand[order])
    np.testing.assert_allclose(a["x"][order], b["x"])


def test_cited_feeding_curves_run_and_replay_in_independent_audit():
    c = config(model_version="0.1.14", generations=1, insect_sizes=[30])
    raises(c.validate)
    spec = c.chemical_processing
    spec["nutrition_exponent"] = None
    # Synthetic regression inputs exercise the equations and never supply run defaults.
    citation = "https://test.invalid/fixture"
    spec["feeding_response"] = {
        "antifeedant": dict(axis="PSM2", ec50=0.5, slope=2.0, source=citation),
        "recruitment": dict(midpoint=0.4, slope=2.0, upper=0.8, source=citation),
    }
    raises(c.validate)
    spec["toxicity_weights"] = spec["antinutrition_weights"] = [0.0, 0.0]
    c.validate()
    defense = np.array([[1.0, 0.0], [0.0, 0.5]])
    np.testing.assert_allclose(_feeding.feeding_demand(defense, 1.0, spec), [1.0, 0.5])
    probabilities = _feeding.chemical_survival(
        defense, np.zeros_like(defense), np.array([0.0, 0.4]), np.ones(2), spec
    )
    np.testing.assert_allclose(probabilities["nutrition_survival"], [0.0, 0.4])
    result = simulate(c)
    assert result["metadata"]["version"] == "0.1.14"
    assert result["larvae"] and all(row["d"] < row["dmax"] for row in result["larvae"])
    with TemporaryDirectory() as temporary:
        path = Path(temporary) / "run"
        save_result(result, path)
        assert audit_run(path)["transitions"] == 1
