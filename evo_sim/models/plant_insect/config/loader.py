"""Resolve named scenarios and external experiment YAML files."""

from pathlib import Path

from evo_sim.core.config import merge_config
from evo_sim.core.config import read_config as read_yaml_config

from .input_loader import load_inputs
from .protocol import materialize

CONFIG_PATH = Path(__file__).resolve().parents[1] / "config.yaml"


def _resolve_scenario(base, scenario):
    default = base.pop("default_scenario", None)
    scenarios = base.pop("scenarios", None)
    if not isinstance(scenarios, dict) or not all(isinstance(name, str) for name in scenarios):
        raise ValueError("scenarios must be a mapping with string names")
    base.pop("analysis", None)
    name = default if scenario is None else scenario

    def resolve(name, parents):
        if not isinstance(name, str):
            raise ValueError("Scenario names must be strings")
        if name in parents:
            raise ValueError(f"Cyclic scenario inheritance: {' -> '.join((*parents, name))}")
        if name not in scenarios:
            raise ValueError(f"Unknown scenario {name!r}. Available: {', '.join(scenarios)}")
        if not isinstance(scenarios[name], dict):
            raise ValueError(f"Scenario {name!r} must be a mapping")
        overrides = dict(scenarios[name])
        parent = overrides.pop("extends", None)
        inherited = base if parent is None else resolve(parent, (*parents, name))
        return merge_config(inherited, overrides)

    return resolve(name, ())


def _yaml_path(value):
    return isinstance(value, (str, Path)) and Path(value).suffix.lower() in (".yaml", ".yml")


def _resolve_input_paths(config, directory):
    """Retain the declaring directory when merging input files from different YAMLs."""
    files = config.get("input_files")
    if isinstance(files, dict):
        config["input_files"] = {
            name: str((directory / filename).resolve())
            if isinstance(filename, str) and filename.strip()
            else filename
            for name, filename in files.items()
        }
    return config


def _resolve_experiment(path, scenario, parents=()):
    path = Path(path).resolve()
    if path in parents:
        raise ValueError(f"Cyclic configuration inheritance: {path}")
    document = read_yaml_config(path)
    if "scenarios" in document:
        return _resolve_input_paths(_resolve_scenario(document, scenario), path.parent)

    parent = document.pop("extends", None)
    if parent is not None and (not isinstance(parent, str) or not parent.strip()):
        raise ValueError("extends must name a scenario or a YAML file")
    if _yaml_path(parent):
        inherited = _resolve_experiment(path.parent / parent, scenario, (*parents, path))
    else:
        if parent is not None and scenario is not None and parent != scenario:
            raise ValueError("External experiment extends a different scenario than --scenario")
        inherited = _resolve_input_paths(
            _resolve_scenario(read_yaml_config(CONFIG_PATH), parent or scenario), CONFIG_PATH.parent
        )

    return _resolve_input_paths(merge_config(inherited, document), path.parent)


def read_config(
    scenario: str | Path | None = None,
    *,
    config_path: str | Path | None = None,
    load_tables: bool = True,
) -> dict:
    """Load a built-in scenario or a standalone experiment configuration."""
    if config_path is None and (isinstance(scenario, Path) or _yaml_path(scenario)):
        config_path, scenario = scenario, None
    if config_path is None:
        config = _resolve_scenario(read_yaml_config(CONFIG_PATH), scenario)
        directory = CONFIG_PATH.parent
    else:
        config = _resolve_experiment(config_path, scenario)
        directory = Path(config_path).resolve().parent
    files = config.pop("input_files")
    if load_tables:
        tables, sources, snapshots = load_inputs(files, directory)
        for params in (
            config["parameters"],
            *(case["overrides"] for case in config["batch"]["cases"]),
        ):
            if (
                "observation_reference_traits" in params
                or tables["genetics"].keys() & params.get("genetics", {}).keys()
            ):
                raise ValueError("Configure genetic tables and reference traits via input_files")
        config["parameters"] = merge_config(tables, config["parameters"])
        config["input_sources"] = sources
        config["input_table_bytes"] = snapshots
    return materialize(config)


def read_analysis_config(name: str) -> dict:
    return read_yaml_config(CONFIG_PATH)["analysis"][name]
