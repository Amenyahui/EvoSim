"""Controlled simulation batches; never overwrite an output directory."""

import argparse
import json
from pathlib import Path

from .batch import run
from .config.loader import read_config


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scenario", help="Experiment name in config.yaml (default: current)")
    parser.add_argument("-c", "--config", type=Path, help="External experiment YAML file")
    parser.add_argument(
        "--out",
        type=Path,
        help="Default: codex/validation/v<version>/run<N>; specify results/ explicitly for research experiments",
    )
    args = parser.parse_args(argv)
    try:
        config = read_config(args.scenario, config_path=args.config)
    except ValueError as error:
        parser.error(str(error))
    spec = dict(
        config["batch"],
        base=dict(
            config["parameters"], generations=config["simulation_metadata"]["num_steps_per_episode"]
        ),
    )
    output = run(spec, args.out, runtime_config=config)
    print(f"Output: {output}")
    status = json.loads((output / "data/status.json").read_text(encoding="utf-8"))
    if not status["execution_success"]:
        raise SystemExit("Batch execution failed; inspect data/run_status.csv and status.json")


if __name__ == "__main__":
    main()
