import csv
import hashlib
import json
from pathlib import Path
from shutil import copytree
from tempfile import TemporaryDirectory
from unittest.mock import patch

from evo_sim.models.plant_insect import Config, get_runner, simulate
from evo_sim.models.plant_insect.audit.run import audit_run
from evo_sim.models.plant_insect.batch import save_result
from evo_sim.models.plant_insect.config.loader import CONFIG_PATH, read_config
from tests.support import raises

ROOT = Path(__file__).resolve().parents[2]


def test_configuration_reads_main_yaml_and_only_selected_tables():
    text_reads, byte_reads = [], []
    read_text, read_bytes = Path.read_text, Path.read_bytes

    def read_main(path, *args, **kwargs):
        text_reads.append(path)
        return read_text(path, *args, **kwargs)

    def read_table(path):
        byte_reads.append(path.name)
        return read_bytes(path)

    with patch.object(Path, "read_text", read_main), patch.object(Path, "read_bytes", read_table):
        loaded = get_runner().config
        single = read_config("current_single_ancestor")["parameters"]
    assert text_reads == [CONFIG_PATH, CONFIG_PATH]
    assert byte_reads == [
        "ten_plants_species.csv",
        "ten_plants_competition.csv",
        "loci.csv",
        "ten_plants_alleles.csv",
        "ten_plants_founder_frequencies.csv",
        "ten_plants_reference_traits.csv",
        "single_species.csv",
        "single_competition.csv",
        "loci.csv",
        "alleles.csv",
        "single_founder_frequencies.csv",
        "reference_traits.csv",
    ]
    assert set(single["resource_capacity"]) == {"P1"}
    assert set(single["plant_competition_alpha"]["P1"]) == {"P1"}
    assert "P2" not in single["genetics"]["founder_frequencies"]
    assert "input_files" not in loaded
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
    assert "calibration_evidence" not in experimental
    raises(Config(**dict(p, generations=1)).validate)


def test_source_table_preserves_fits_and_source_digests():
    with (ROOT / "docs/parameter_inventory.csv").open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    sources = [row for row in rows if "Original source table SHA-256" in row["limitation"]]
    assert len(sources) == 18
    for row in sources:
        entry = json.loads(row["current_value"])
        data = (ROOT / entry["path"]).read_bytes().replace(b"\r\n", b"\n")
        assert hashlib.sha256(data).hexdigest() == entry["sha256"]
    by_path = {row["path"]: row for row in rows}
    assert float(by_path["calibration_evidence.ec50_mM"]["current_value"]) == 5.508048354507033
    assert (
        by_path["parameters.chemical_processing.feeding_response.recruitment.source"][
            "current_value"
        ]
        == ""
    )


def test_saved_runs_keep_exact_table_bytes_and_audit_independently():
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        main = folder / CONFIG_PATH.name
        main.write_bytes(CONFIG_PATH.read_bytes())
        inputs = folder / "inputs"
        copytree(CONFIG_PATH.parent / "inputs", inputs)
        species = inputs / "current/species.csv"
        species.write_bytes(species.read_bytes().replace(b"P1,plant,40,1.0,", b"P1,plant,40,1.25,"))
        with patch("evo_sim.models.plant_insect.config.loader.CONFIG_PATH", main):
            loaded = read_config("current_base")
            assert loaded["parameters"]["resource_capacity"] == {"P1": 1.25, "P2": 1.0}
            allele_source = loaded["input_sources"]["alleles"]
            live = folder / allele_source["path"]
            original = live.read_bytes()
            live.write_bytes(b"changed after loading")
            c = Config(**dict(loaded["parameters"], generations=1))
            result = simulate(c, runtime_config=loaded)
            assert result["metadata"]["status"]["status"] == "completed"
            output = folder / "run"
            save_result(result, output)
            assert (output / allele_source["snapshot"]).read_bytes() == original
            for source in loaded["input_sources"].values():
                copy = output / source["snapshot"]
                assert hashlib.sha256(copy.read_bytes()).hexdigest() == source["sha256"]
            main.unlink()
            live.unlink()
            assert audit_run(output)["genetic_audit"]
            copy = output / allele_source["snapshot"]
            copy.write_bytes(b"tampered copy")
            raises(lambda: audit_run(output), AssertionError)
