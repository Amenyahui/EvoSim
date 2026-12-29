"""Saved-data adversarial checks for the independent current life-history auditor."""

import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import numpy as np
import pandas as pd

from evo_sim.models.plant_insect import simulate
from evo_sim.models.plant_insect.audit.lifecycle import check_rows
from evo_sim.models.plant_insect.audit.run import audit_run
from evo_sim.models.plant_insect.batch import save_result, write_json
from evo_sim.models.plant_insect.biology.genetics.qtl import GeneticState
from tests.support import config, raises


def test_audit_accepts_original_slim_source_key():
    """Pre-migration v0.1.13 records retain their original script-source path."""
    result = simulate(config(generations=1))
    with TemporaryDirectory() as temporary:
        path = Path(temporary) / "run"
        save_result(result, path)
        metadata_path = path / "metadata.json"
        metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
        metadata["source_hash"]["models/plant_insect/helpers/slim_reproduction.slim"] = metadata[
            "source_hash"
        ].pop("models/plant_insect/biology/genetics/slim_reproduction.slim")
        write_json(metadata_path, metadata)
        assert audit_run(path)["genetic_audit"]


def test_audit_requires_declared_capacity_scaled_recovery_rule():
    result = simulate(config(generations=0))
    with TemporaryDirectory() as temporary:
        path = Path(temporary) / "run"
        save_result(result, path)
        assert result["metadata"]["plant_recovery_rule"] == "capacity_scaled_damage_v1"
        assert audit_run(path)["genetic_audit"]
        original = json.loads((path / "metadata.json").read_text())
        for rule in (None, "stock_relative_damage_v1"):
            meta = original.copy()
            if rule is None:
                meta.pop("plant_recovery_rule")
            else:
                meta["plant_recovery_rule"] = rule
            write_json(path / "metadata.json", meta)
            raises(lambda: audit_run(path), ValueError)


def test_v016_column_checks_preserve_mixed_values_and_key_validation():
    frame = pd.DataFrame(
        dict(id=[2, 1], value=[0.5, np.nan], flag=["False", "True"], label=["b", "a"])
    )
    expected = {
        (1,): dict(value=None, flag=True, label="a"),
        (2,): dict(value=0.5, flag=False, label="b"),
    }
    check_rows(frame, ("id",), expected, "mixed")
    for column, value in (("value", 0.7), ("flag", "True"), ("label", "wrong")):
        broken = frame.copy()
        broken.loc[broken.id == 2, column] = value
        raises(lambda: check_rows(broken, ("id",), expected, "mixed"), AssertionError)
    raises(lambda: check_rows(frame.iloc[:1], ("id",), expected, "mixed"), AssertionError)
    raises(
        lambda: check_rows(pd.concat([frame, frame.iloc[:1]]), ("id",), expected, "mixed"),
        AssertionError,
    )


def fixture(**changes):
    values = dict(
        generations=2,
        plant_sizes=[4, 4],
        insect_sizes=[12],
        choice_mode="forced",
        resource_capacity={"P1": 0.5, "P2": 0.5},
    )
    values.update(changes)
    c = config(**values)
    c.spatial.update(
        initial_plant_cells=[[0, 0]] * sum(c.plant_sizes) if sum(c.plant_sizes) else None,
        initial_insect_cells=[[0, 0]] * sum(c.insect_sizes) if sum(c.insect_sizes) else None,
    )
    return c


def reject_rehashed_tampering(path, table, corrupt):
    """A hash-valid file must still obey the biological event contract."""
    file = path / f"{table}.csv"
    original, original_meta = file.read_bytes(), (path / "metadata.json").read_bytes()
    frame = pd.read_csv(file, float_precision="round_trip")
    corrupt(frame)
    frame.to_csv(file, index=False)
    metadata = json.loads(original_meta)
    metadata["output_sha256"][file.name] = hashlib.sha256(file.read_bytes()).hexdigest()
    write_json(path / "metadata.json", metadata)
    try:
        raises(lambda: audit_run(path), (AssertionError, KeyError, ValueError))
    finally:
        file.write_bytes(original)
        (path / "metadata.json").write_bytes(original_meta)


def test_audit_reconstructs_panel_and_rejects_rehashed_feedback_tampering():
    c = fixture(
        generations=2,
        insect_sizes=[40],
        genetic_feedback=dict(
            plant="off",
            insect="off",
            panel_source="founder_snapshot",
            protocol_id="E4",
            provenance="independent audit regression",
        ),
    )
    result = simulate(c)
    assert result["metadata"]["status"]["status"] == "completed"
    assert {row["kind"] for row in result["offspring"]} == {"plant", "insect"}
    assert result["mutations"], "exercise discarded pre-replacement births"
    with TemporaryDirectory() as tmp:
        path = Path(tmp) / "run"
        save_result(result, path)
        checked = audit_run(path)
        assert checked["genetic_feedback_audit"] and checked["transitions"] == 2
        assert checked["panel_replacements"] == len(result["offspring"])

        def set_first(frame, column, value):
            frame.loc[frame.index[0], column] = value

        for table, column, target in (
            ("founder_genotype_panel", "panel_species", "H99"),
            ("genetic_feedback_ledger", "panel_sha256", "0" * 64),
            ("offspring", "panel_genotype_id", -1),
            ("gamete_transmissions", "child_allele_id", -1),
            ("mutations", "discarded_by_intervention", False),
            ("parents", "realized_genetic_contribution", 0.0),
            ("host_flows", "genetic_contribution", 0.0),
        ):
            reject_rehashed_tampering(
                path, table, lambda f, col=column, value=target: set_first(f, col, value)
            )


def test_v016_audit_dead_larvae_and_rehashed_tampering():
    result = simulate(fixture())
    assert result["metadata"]["status"]["status"] == "completed"
    assert any(not r["survived_to_adult"] for r in result["offspring"] if r["kind"] == "insect")
    with TemporaryDirectory() as tmp:
        path = Path(tmp) / "run"
        save_result(result, path)
        assert audit_run(path)["genetic_audit"]
        for table, column in (
            ("parents", "realized_recruitment_contribution"),
            ("events", "x"),
            ("larvae", "g"),
            ("host_flows", "genetic_contribution"),
            ("networks", "successful_recruits"),
            ("allele_contributions", "p_parent_weighted"),
            ("genetic_summary", "frequency"),
        ):
            reject_rehashed_tampering(
                path, table, lambda f, col=column: f.__setitem__(col, f[col] + 0.25)
            )

        def corrupt_dead_transmission(frame):
            dead = next(
                r
                for r in result["offspring"]
                if r["kind"] == "insect" and not r["survived_to_adult"]
            )
            selected = (
                (frame.kind == "insect")
                & (frame.generation == dead["generation"])
                & (frame.offspring_id == dead["offspring_id"])
            )
            index = frame[selected].index[0]
            frame.loc[index, "inherited_allele_id"] += 10000

        reject_rehashed_tampering(path, "gamete_transmissions", corrupt_dead_transmission)
        reject_rehashed_tampering(
            path, "offspring", lambda f: f.__setitem__("paternal_id", f.paternal_id + 10000)
        )
        reject_rehashed_tampering(
            path, "oviposition", lambda f: f.__setitem__("event_id", "duplicate")
        )
        assert audit_run(path)["contribution_audit"]


def test_v016_audit_empty_stages_terminal_and_failure():
    depleted = fixture(plant_sizes=[1, 0])
    depleted.plant_demography.update(
        background_mortality_rate=0.0,
        defoliation_mortality_rate=0.0,
        resource_recovery_rate=0.0,
        tolerance_recovery_rate=0.0,
    )
    cases = (
        fixture(generations=0),
        fixture(choice_mode="outside", outside_utility=1e6),
        depleted,
        fixture(insect_sizes=[0]),
        fixture(plant_sizes=[0, 0]),
        fixture(plant_sizes=[0, 0], insect_sizes=[0]),
    )
    with TemporaryDirectory() as tmp:
        for i, c in enumerate(cases):
            result = simulate(c)
            assert result["metadata"]["status"]["status"] in ("completed", "all_species_extinct")
            if i == 1:
                assert result["oviposition"]
                assert all(r["kind"] == "plant" for r in result["offspring"])
                assert not any(r["accepted"] for r in result["oviposition"])
            if i == 2:
                assert result["larvae"]
                later = [r for r in result["larvae"] if r["generation"] == 1]
                assert not any(r["survived_to_adult"] for r in later)
                np.testing.assert_allclose(
                    [row["R"] for row in result["plants"] if row["generation"] == 1],
                    0,
                    rtol=0,
                    atol=1e-14,
                )
                np.testing.assert_allclose(
                    result["snapshots"][-1]["plant_resource"], 0, rtol=0, atol=1e-14
                )
            path = Path(tmp) / str(i)
            save_result(result, path)
            checked = audit_run(path)
            assert checked["contribution_audit"]
            assert not any(
                r["generation"] == len(result["snapshots"]) - 1 for r in result["events"]
            )
        original = GeneticState.fertilize

        def fail_after_larvae(self, *args, **kwargs):
            if args[5] == "plant":
                raise MemoryError("injected after larval survival")
            return original(self, *args, **kwargs)

        with patch.object(GeneticState, "fertilize", fail_after_larvae):
            result = simulate(fixture())
        assert result["metadata"]["status"]["status"] == "computational_limit"
        assert (
            not result["offspring"] and not result["events"] and not result["gamete_transmissions"]
        )
        path = Path(tmp) / "failed"
        save_result(result, path)
        assert audit_run(path)["transitions"] == 0


def test_v016_audit_choice_modes_and_snapshot_exports():
    with TemporaryDirectory() as tmp:
        for i, changes in enumerate(
            (
                dict(shuffle_voc=True),
                dict(tau=0.0),
                dict(choice_mode="outside", tau=0.5),
                dict(olfaction_mode="neutral"),
            )
        ):
            result = simulate(fixture(**changes))
            path = Path(tmp) / str(i)
            save_result(result, path)
            assert audit_run(path)["genetic_audit"]
            with np.load(path / "snapshots/g000000.npz") as data:
                assert (data["insect_birth_host_species"] == -1).all()
