import copy
import io
import json
from contextlib import redirect_stdout
from dataclasses import MISSING, fields
from pathlib import Path
from shutil import copytree
from tempfile import TemporaryDirectory
from unittest.mock import patch

import numpy as np
import pandas as pd
import yaml

from evo_sim.core.config import merge_config
from evo_sim.models.plant_insect import Config, get_runner, simulate
from evo_sim.models.plant_insect.analysis.diagnose_initial_conditions import main as diagnose
from evo_sim.models.plant_insect.audit.run import audit, audit_run
from evo_sim.models.plant_insect.batch import save_result
from evo_sim.models.plant_insect.biology.genetics.qtl import GeneticState
from evo_sim.models.plant_insect.config.loader import CONFIG_PATH, read_config
from evo_sim.models.plant_insect.config.schema import config_payload
from evo_sim.models.plant_insect.main import main
from tests.support import config, raises


def test_yaml_is_complete_and_missing_parameters_fail():
    document = yaml.safe_load(CONFIG_PATH.read_text(encoding="utf-8"))
    assert {"state", "substeps", "simulation_metadata"}.isdisjoint(document)
    assert {"weights", "sigma", "parameter_provenance", "record_every"}.isdisjoint(
        document["parameters"]
    )
    scenarios = document["scenarios"]
    for name in scenarios:
        loaded = read_config(name)
        values = dict(
            loaded["parameters"], generations=loaded["simulation_metadata"]["num_steps_per_episode"]
        )
        optional = {"study_site", "genetic_feedback"}
        if values["model_version"] != "0.1.13":
            optional.add("functional_modules")
        assert set(values) == {field.name for field in fields(Config)} - optional, name
        for case in loaded["batch"]["cases"]:
            Config(**merge_config(values, case["overrides"])).validate()
    assert all(
        field.default is MISSING and field.default_factory is MISSING
        for field in fields(Config)
        if field.name not in {"eta_shared", "functional_modules", "study_site", "genetic_feedback"}
    )
    values = dict(get_runner().config["parameters"], generations=1)
    historical = Config(**values)
    historical.validate()
    assert historical.genetic_feedback is None
    assert config_payload(historical) == ({"study_site": None} | values)
    raises(Config(**values, genetic_feedback={"protocol_id": "E4"}).validate)
    provenance = get_runner().config["parameters"]["parameter_provenance"]
    provenance["plant_offspring_lambda"]["P1"]["kind"] = "measured"
    assert provenance["plant_offspring_lambda"]["P2"]["kind"] == "theoretical_placeholder"
    for key in values:
        missing = {k: v for k, v in values.items() if k != key}
        if key in {"eta_shared", "functional_modules"}:
            raises(lambda: Config(**missing).validate())
        else:
            raises(lambda: Config(**missing), TypeError)
    for key in ("weights",):
        raises(config(**{key: None}).validate)
    for bounds in ([0.8, 0.2], [-0.1, 1], [0, 1.2], [0, float("nan")], [False, True]):
        raises(config(voc_bounds=bounds).validate)
        c = config()
        c.genetics["phenotype_map"]["bounds"] = bounds
        raises(c.validate)
    for scale in (-1, True, float("inf")):
        c = config()
        c.genetics["phenotype_map"]["effect_scale"] = scale
        raises(c.validate)
    c = config()
    del c.genetics["phenotype_map"]
    raises(c.validate)
    c = config()
    c.genetics["loci"][0]["mutation_mean"][1] = 0.01  # Outside this locus's target.
    raises(c.validate)


def test_nested_yaml_and_case_overrides_preserve_other_parameters():
    raises(lambda: merge_config({}, None))
    original = read_config("current_base")
    with TemporaryDirectory() as tmp:
        path = Path(tmp) / "config.yaml"
        document = yaml.safe_load(CONFIG_PATH.read_text(encoding="utf-8"))
        document["scenarios"].update(
            experiment=dict(
                extends="current_base",
                parameters=dict(
                    genetics=dict(mutation_enabled=dict(plant=False)),
                    spatial=dict(grid_shape=[8, 12], initial_plant_cells=[[1, 2]]),
                ),
                batch=dict(replicates=2),
            ),
            child=dict(
                extends="experiment", parameters=dict(spatial=dict(initial_plant_cells=None))
            ),
            cycle=dict(extends="cycle"),
        )
        path.write_text(yaml.safe_dump(document), encoding="utf-8")
        copytree(CONFIG_PATH.parent / "inputs", path.parent / "inputs")
        with patch("evo_sim.models.plant_insect.config.loader.CONFIG_PATH", path):
            loaded = read_config("experiment")
            assert loaded["parameters"]["spatial"]["grid_shape"] == [8, 12]
            assert loaded["parameters"]["genetics"]["mutation_enabled"] == dict(
                plant=False, insect=True
            )
            assert (
                loaded["parameters"]["genetics"]["loci"]
                == original["parameters"]["genetics"]["loci"]
            )
            assert loaded["batch"]["cases"] == original["batch"]["cases"]
            assert read_config("child")["parameters"]["spatial"]["initial_plant_cells"] is None
            raises(lambda: read_config("cycle"))
            raises(lambda: read_config("missing"))
    base = copy.deepcopy(original["parameters"])
    base["genetics"]["loci"][0]["mutation_rate"] = 0.123
    case = merge_config(base, original["batch"]["cases"][1]["overrides"])
    assert case["genetics"]["loci"][0]["mutation_rate"] == 0.123
    assert case["genetics"]["mutation_enabled"] == dict(plant=False, insect=False)
    case["genetics"]["loci"][0]["mutation_rate"] = 0
    assert base["genetics"]["loci"][0]["mutation_rate"] == 0.123
    assert base["genetics"]["mutation_enabled"] == dict(plant=True, insect=True)


def test_nondefault_mapping_flows_through_simulation_and_independent_audit():
    for eta in (0.0, 1.0):
        c = config(generations=1)
        c.genetics["phenotype_map"] = dict(effect_scale=0.25, bounds=[0.23, 0.51])
        c.validate()
        result = simulate(c)
        assert result["metadata"]["status"]["status"] == "completed"
        state = result["snapshots"][0]
        genetic = GeneticState(c)
        values, raw = genetic.phenotype(state["plant_genotypes"], "plant")
        default = config()
        _, baseline = GeneticState(default).phenotype(state["plant_genotypes"], "plant")
        np.testing.assert_array_equal(raw, baseline / 2)
        np.testing.assert_array_equal(values["D"], np.clip(raw, 0.23, 0.51)[:, : c.n])
        assert any(
            row["clipped_fraction"] > 0
            for row in result["genetic_summary"]
            if row["record_type"] == "trait"
        )
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "run"
            save_result(result, path)
            assert audit_run(path)["genetic_audit"]


def test_configured_mutation_mean_is_applied_and_audited():
    c = config(generations=1, insect_sizes=[40], choice_mode="forced")
    c.spatial.update(initial_plant_cells=[[0, 0]] * 40, initial_insect_cells=[[0, 0]] * 40)
    for locus in c.genetics["loci"]:
        locus["mutation_rate"] = 1.0
        locus["mutation_sd"] = [0.0] * len(locus["mutation_sd"])
        for target in locus["targets"]:
            locus["mutation_mean"][target] = -0.01
    result = simulate(c)
    assert result["mutations"]
    assert all(-0.01 in json.loads(row["delta"]) for row in result["mutations"])
    with TemporaryDirectory() as tmp:
        path = Path(tmp) / "run"
        save_result(result, path)
        assert audit_run(path)["genetic_audit"]


def test_initial_diagnostics_reads_scenarios_and_replicates_from_yaml():
    with TemporaryDirectory() as tmp:
        path, out = Path(tmp) / "initial.yaml", Path(tmp) / "result"
        scenario = dict(
            extends="initial_conditions",
            batch=dict(
                replicates=2,
                cases=[dict(name="custom", overrides=dict(plant_sizes=[2, 3], insect_sizes=[0]))],
            ),
        )
        document = yaml.safe_load(CONFIG_PATH.read_text(encoding="utf-8"))
        document["scenarios"]["custom"] = scenario
        path.write_text(yaml.safe_dump(document), encoding="utf-8")
        copytree(CONFIG_PATH.parent / "inputs", path.parent / "inputs")
        args = ["diagnose", "--scenario", "custom", "--out", str(out)]
        with (
            patch("evo_sim.models.plant_insect.config.loader.CONFIG_PATH", path),
            patch("sys.argv", args),
            redirect_stdout(io.StringIO()),
        ):
            diagnose()
        inputs = out / "data/custom/rep01/inputs"
        assert {p.stem for p in inputs.glob("*.csv")} == {
            "species",
            "competition",
            "loci",
            "alleles",
            "founder_frequencies",
            "reference_traits",
        }
        frame = pd.read_csv(out / "data/summary/initial_conditions_raw.csv")
        assert frame.replicate.tolist() == [1, 2]
        assert (frame.case == "custom").all()
        assert (frame.plants == 5).all() and (frame.insects == 0).all()


def test_external_experiment_yaml_inheritance_and_execution():
    inputs = CONFIG_PATH.parent / "inputs/current"
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        parent = root / "parent" / "experiment.yaml"
        child = root / "child" / "experiment.yaml"
        parent.parent.mkdir()
        child.parent.mkdir()
        species = parent.parent / "species.csv"
        competition = child.parent / "competition.csv"
        species.write_bytes((inputs / "single_species.csv").read_bytes())
        competition.write_bytes((inputs / "single_competition.csv").read_bytes())
        parent.write_text(
            yaml.safe_dump(
                dict(extends="current_single_ancestor", input_files=dict(species="species.csv"))
            ),
            encoding="utf-8",
        )
        child.write_text(
            yaml.safe_dump(
                dict(
                    extends="../parent/experiment.yaml",
                    input_files=dict(competition="competition.csv"),
                    parameters=dict(plant_sizes=[8], insect_sizes=[6]),
                    simulation_metadata=dict(num_steps_per_episode=1),
                    batch=dict(replicates=1, cases=[dict(name="external", overrides={})]),
                )
            ),
            encoding="utf-8",
        )
        loaded = read_config(child)
        assert loaded == read_config(config_path=child) == get_runner(config_path=child).config
        assert get_runner(str(child)).config == loaded
        for name, file in (("species", species), ("competition", competition)):
            assert Path(loaded["input_sources"][name]["path"]) == file
            assert loaded["input_table_bytes"][f"inputs/{name}.csv"] == file.read_bytes()
        raises(lambda: read_config("current", config_path=child))
        cycle = root / "cycle.yaml"
        cycle.write_text("extends: cycle.yaml\n", encoding="utf-8")
        raises(lambda: read_config(config_path=cycle))
        catalog = root / "catalog.yaml"
        catalog.write_bytes(CONFIG_PATH.read_bytes())
        copytree(CONFIG_PATH.parent / "inputs", root / "inputs")
        assert (
            read_config("current_base", config_path=catalog)["parameters"]
            == read_config("current_base")["parameters"]
        )
        out = root / "batch"
        with redirect_stdout(io.StringIO()):
            main(["--config", str(child), "--out", str(out)])
            assert audit(out, min_transitions=1)["acceptance_passed"]
