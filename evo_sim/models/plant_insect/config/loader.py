"""Read simulation and analysis settings from the model's main YAML."""

from pathlib import Path

from evo_sim.core.config import merge_config
from evo_sim.core.config import read_config as read_yaml_config

CONFIG_PATH = Path(__file__).resolve().parents[1] / "config.yaml"


def read_config(scenario: str | None = None) -> dict:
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

    return resolve(name, ())


def read_analysis_config(name: str) -> dict:
    return read_yaml_config(CONFIG_PATH)["analysis"][name]
