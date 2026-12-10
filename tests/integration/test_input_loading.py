import hashlib
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

from evo_sim.models.plant_insect import Config, get_runner, simulate
from evo_sim.models.plant_insect.audit.run import audit_run
from evo_sim.models.plant_insect.batch import save_result
from evo_sim.models.plant_insect.config.loader import CONFIG_PATH, read_config
from tests.support import raises

ROOT = Path(__file__).resolve().parents[2]


def test_runtime_configuration_reads_only_main_yaml():
    opened = []
    read_text = Path.read_text

    def read_main(path, *args, **kwargs):
        assert path == CONFIG_PATH
        opened.append(path)
        return read_text(path, *args, **kwargs)

    with (
        patch.object(Path, "read_text", read_main),
        patch.object(
            Path, "read_bytes", side_effect=AssertionError("configuration read another file")
        ),
    ):
        loaded = get_runner().config
        single = read_config("current_single_ancestor")["parameters"]
    assert opened == [CONFIG_PATH, CONFIG_PATH]
    assert set(single["resource_capacity"]) == {"P1"}
    assert set(single["plant_competition_alpha"]["P1"]) == {"P1"}
    assert "P2" not in single["genetics"]["founder_frequencies"]
    assert len(loaded["input_sources"]) == 6 and "input_files" not in loaded
    for source in loaded["input_sources"].values():
        data = (ROOT / source["path"]).read_bytes().replace(b"\r\n", b"\n")
        assert hashlib.sha256(data).hexdigest() == source["sha256"]
    p = loaded["parameters"]
    assert p["plant_sizes"] == [20] * 10 and p["insect_sizes"] == [200]
    assert len(p["genetics"]["loci"]) == 30 and len(p["genetics"]["alleles"]) == 168


def test_incomplete_calibration_remains_empty():
    experimental = read_config("pieris_brassicae_oenin")
    p = experimental["parameters"]
    assert p["model_version"] == "0.1.14"
    response = p["chemical_processing"]["feeding_response"]
    assert response["antifeedant"]["axis"] is None and response["antifeedant"]["ec50"] is None
    assert response["antifeedant"]["source"].endswith("#page=157")
    assert all(value is None for value in response["recruitment"].values())
    assert experimental["calibration_evidence"]["ec50_mM"] == 5.508048354507033
    raises(Config(**dict(p, generations=1)).validate)


def test_saved_runs_preserve_sources_and_audit_independently():
    loaded = read_config("current_base")
    c = Config(**dict(loaded["parameters"], generations=1))
    result = simulate(c, runtime_config=loaded)
    assert result["metadata"]["status"]["status"] == "completed"
    assert result["metadata"]["input_sources"] == loaded["input_sources"]
    with TemporaryDirectory() as tmp:
        output = Path(tmp) / "run"
        save_result(result, output)
        with patch(
            "evo_sim.models.plant_insect.config.loader.CONFIG_PATH", output / "missing.yaml"
        ):
            assert audit_run(output)["genetic_audit"]
