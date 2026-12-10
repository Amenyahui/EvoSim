"""Read simulation and analysis settings from the model's main YAML."""

from pathlib import Path

from evo_sim.core.config import merge_config
from evo_sim.core.config import read_config as read_yaml_config

from .input_loader import load_inputs
from .protocol import materialize

CONFIG_PATH = Path(__file__).resolve().parents[1] / "config.yaml"


def read_config(scenario: str | None = None, *, load_tables: bool = True) -> dict:
    base = read_yaml_config(CONFIG_PATH)
    default = base.pop("default_scenario")
    scenarios = base.pop("scenarios")
    base.pop("analysis")
    name = default if scenario is None else scenario

    def resolve(name, parents):
        if name in parents:
            raise ValueError(f"Cyclic scenario inheritance: {' -> '.join((*parents, name))}")
        if name not in scenarios:
            raise ValueError(f"Unknown scenario {name!r}. Available: {', '.join(scenarios)}")
        overrides = dict(scenarios[name])
        parent = overrides.pop("extends", None)
        inherited = base if parent is None else resolve(parent, (*parents, name))
        return merge_config(inherited, overrides)

    config = resolve(name, ())
    files = config.pop("input_files")
    if load_tables:
        tables, sources, snapshots = load_inputs(files, CONFIG_PATH.parent)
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
