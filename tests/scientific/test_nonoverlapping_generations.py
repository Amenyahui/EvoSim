"""Saved-record and contribution contracts for the authorized cohort replacement."""

import copy
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from evo_sim.models.plant_insect import get_runner, simulate
from evo_sim.models.plant_insect.audit import audit_run
from evo_sim.models.plant_insect.batch import save_result, write_json
from evo_sim.models.plant_insect.biology.spatial import local_competition
from evo_sim.models.plant_insect.config.loader import read_config
from tests.scientific.test_independent_audit import reject_rehashed_tampering
from tests.support import config, raises


def test_selected_density_parameters_and_obsolete_protocol_rejection():
    c = config()
    c.validate()
    assert c.model_version == "0.1.13"
    assert c.demography["plant_overlapping_generations"] is False
    assert c.demography["insect_overlapping_generations"] is False
    np.testing.assert_array_equal(c.resolved_competition(), [[0.02, 0.005], [0.005, 0.02]])
    assert c.spatial["competition_radius"] == 1
    for version in ("0.1.7", "0.1.11", "0.1.12"):
        old = copy.deepcopy(c)
        old.model_version = version
        raises(old.validate)
    for version in ("0.1.11", "0.1.12"):
        old = copy.deepcopy(get_runner().config)
        old["parameters"]["model_version"] = version
        raises(lambda: get_runner(config=old))


def test_density_is_soft_and_plant_specific_not_an_insect_multiplier():
    c = config(generations=2, insect_sizes=[30])
    cells, labels = np.zeros((2, 2), int), np.array([0, 1])
    first = local_competition(cells, labels, c.resolved_competition(), c)
    more = local_competition(
        np.repeat(cells, 3, axis=0), np.repeat(labels, 3), c.resolved_competition(), c
    )
    assert (more > 0).all() and (more < np.repeat(first, 3)).all()
    result = simulate(c)
    assert result["metadata"]["status"]["status"] == "completed"
    for row in result["parents"]:
        if row["kind"] == "insect":
            assert row["phi_i"] == 1
        else:
            assert 0 < row["phi_i"] <= 1
    for before, after in zip(result["snapshots"], result["snapshots"][1:]):
        generation = int(before["generation"])
        for kind in ("plant", "insect"):
            assert not np.intersect1d(before[kind + "_ids"], after[kind + "_ids"]).size
            rows = [
                r for r in result["parents"] if r["generation"] == generation and r["kind"] == kind
            ]
            assert sum(r["realized_recruitment_contribution"] for r in rows) == len(
                after[kind + "_ids"]
            )


def test_independent_audit_rejects_density_retention_and_moment_tampering():
    result = simulate(config(generations=2, insect_sizes=[30]))
    with TemporaryDirectory() as temporary:
        path = Path(temporary) / "run"
        save_result(result, path)
        assert audit_run(path)["transitions"] == 2
        for table, field in (
            ("plants", "density_phi"),
            ("parents", "phi_i"),
            ("populations", "N_retained"),
            ("parents", "expected_maternal_offspring"),
        ):
            reject_rehashed_tampering(
                path, table, lambda frame, key=field: frame.__setitem__(key, frame[key] + 0.1)
            )
        reject_rehashed_tampering(
            path, "plants", lambda frame: frame.__setitem__("resource_next", 1.0)
        )
        metadata = json.loads((path / "metadata.json").read_text(encoding="utf-8"))
        metadata["version"] = "0.1.12"
        write_json(path / "metadata.json", metadata)
        raises(lambda: audit_run(path))


def test_competition_csv_requires_complete_nonnegative_pairs():
    path = (
        Path(__file__).resolve().parents[2]
        / "evo_sim/models/plant_insect/configs/current_base.yaml"
    )
    base = read_config(path)
    c = config()
    del c.plant_competition_alpha["P1"]["P2"]
    raises(c.validate)
    assert "competition" in base["input_sources"]
    assert (
        base["parameters"]["parameter_provenance"]["plant_competition_alpha"]["P1"]["P2"]["kind"]
        == "theoretical_placeholder"
    )
