"""Run a small batch and check output separation and overwrite protection."""

import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

from evo_sim.models.plant_insect.audit.run import audit
from evo_sim.models.plant_insect.batch import create_output_directory, run

ROOT = Path(__file__).resolve().parents[2]


def test_versioned_output_directory():
    with TemporaryDirectory() as tmp, patch("evo_sim.models.plant_insect.batch.ROOT", Path(tmp)):
        first = create_output_directory()
        marker = first / "preserve.txt"
        marker.write_text("existing results")
        second = create_output_directory()
        assert first.relative_to(tmp).as_posix() == "codex/validation/v0.1.13/run1"
        assert not (Path(tmp) / "results").exists()
        assert second.name == "run2" and marker.read_text() == "existing results"
        try:
            create_output_directory(first)
        except FileExistsError:
            pass
        else:
            raise AssertionError("explicit output overwrote an existing directory")


def test_streamed_generation_records_match_in_memory():
    import json

    import numpy as np
    import pandas as pd

    from evo_sim.models.plant_insect import simulate
    from evo_sim.models.plant_insect.batch import GenerationSink, save_result
    from tests.support import config

    c = config(generations=3, plant_sizes=[4, 4])
    original = simulate(c)
    assert original["metadata"]["status"]["status"] == "completed"
    snapshots = original["snapshots"]
    birth_sizes = {}
    for row in original["gamete_transmissions"]:
        t = row["generation"]
        birth_sizes[t] = birth_sizes.get(t, 0) + 1
    sizes = [sum(s[k + "_genotypes"].size for k in ("plant", "insect")) for s in snapshots]
    budget = max(
        a + b + birth_sizes.get(t + 1, 0) for t, (a, b) in enumerate(zip(sizes, sizes[1:]))
    )
    assert budget < original["metadata"]["stored_genotype_values"]
    c.genetics["max_genotype_values_safety"] = budget
    with TemporaryDirectory() as tmp:
        ref, streamed = Path(tmp) / "reference", Path(tmp) / "streamed"
        save_result(original, ref)
        sink = GenerationSink(streamed)
        result = simulate(c, record_sink=sink)
        sink.finish(result)
        assert result["metadata"]["status"] == original["metadata"]["status"]
        assert (
            result["metadata"]["stored_genotype_values"]
            == original["metadata"]["stored_genotype_values"]
        )
        for p in ref.rglob("*.npz"):
            with np.load(p) as a, np.load(streamed / p.relative_to(ref)) as b:
                assert set(a.files) == set(b.files)
                for key in a.files:
                    np.testing.assert_array_equal(a[key], b[key])
        for p in ref.glob("*.csv"):
            pd.testing.assert_frame_equal(
                pd.read_csv(p), pd.read_csv(streamed / p.name), check_dtype=False, check_exact=True
            )
        meta = json.loads((streamed / "metadata.json").read_text())
        assert meta["genotype_storage_mode"] == "generation_stream_v1"
        from evo_sim.models.plant_insect.audit.lifecycle import audit_run_lifecycle

        assert audit_run_lifecycle(streamed, meta)["transitions"] == 3


def test_layout():
    from evo_sim.models.plant_insect import get_runner

    config = get_runner().config
    spec = dict(
        replicates=1,
        cases=[dict(name="first", overrides={}), dict(name="second", overrides={})],
        base=dict(config["parameters"], generations=1),
    )
    spec["base"]["generations"] = 1
    with TemporaryDirectory() as tmp:
        batch = Path(tmp) / "batch"
        run(spec, batch)
        assert {p.name for p in batch.iterdir()} == {"settings.json", "data"}
        assert (batch / "data/run_status.csv").is_file()
        assert not list(batch.rglob("*.py"))
        assert not list(batch.rglob("baseline*"))
        report = Path(tmp) / "reports"
        checked = audit(batch, report)
        assert checked["runs"] == 2 and checked["source_matches_current"]
        assert checked["genetically_audited_runs"] == 2
        assert (report / "integrity_audit.json").is_file()
        assert not (batch / "integrity_audit.json").exists()
        import json

        metadata = next((batch / "data").glob("*/rep01/metadata.json"))
        original = json.loads(metadata.read_text())
        changed = json.loads(metadata.read_text())
        changed["source_hash"]["models/plant_insect/analysis/plot_diagnostics.py"] = "changed"
        metadata.write_text(json.dumps(changed))
        try:
            audit(batch, report)
        except AssertionError:
            pass
        else:
            raise AssertionError("strict audit accepted source drift")
        checked = audit(batch, report, allow_plot_source_drift=True)
        assert len(checked["batch_run_source_differences"]) == 1
        changed["source_hash"]["models/plant_insect/simulator.py"] = "changed"
        metadata.write_text(json.dumps(changed))
        try:
            audit(batch, report, allow_plot_source_drift=True)
        except AssertionError:
            pass
        else:
            raise AssertionError("plot exception accepted simulation source drift")
        metadata.write_text(json.dumps(original))
        try:
            run(spec, batch)
        except FileExistsError:
            pass
        else:
            raise AssertionError("Existing results overwritten")
    optimized = subprocess.run(
        [sys.executable, "-O", "-c", "import evo_sim.models.plant_insect.audit"],
        cwd=ROOT,
        capture_output=True,
        text=True,
    )
    assert optimized.returncode != 0 and "assertions are required" in optimized.stderr


if __name__ == "__main__":
    test_layout()
    print("PASS output layout, independent audit and overwrite protection")


def test_long_run_inherits_cases():
    from evo_sim.models.plant_insect.config.loader import read_config

    c = read_config(ROOT / "evo_sim/models/plant_insect/configs/current_200gen.yaml")
    assert c["batch"]["replicates"] == 4
    assert [x["name"] for x in c["batch"]["cases"]] == ["ten_types", "ten_types_no_insects"]
    assert c["parameters"]["resource_capacity"] == {f"P{i}": 10.0 for i in range(1, 11)}
    assert c["simulation_metadata"]["num_steps_per_episode"] == 200
