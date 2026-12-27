"""Reproduce one or both P0-3 simulation stages using the checked-out package."""

import argparse
import json
from pathlib import Path

from evo_sim.core.helpers import source_hashes
from evo_sim.models.plant_insect.batch import run
from evo_sim.models.plant_insect.config.loader import read_config
from evo_sim.models.plant_insect.records.storage import write_json

HERE = Path(__file__).resolve().parent


def read_json(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def shard(root: Path, seed: int, case: dict, config: dict, retry: bool) -> None:
    """Run one seed and treatment with its complete generation ledger."""
    name = case["name"]
    target = root / "runs" / f"seed-{seed}" / name
    horizon = config["simulation_metadata"]["num_steps_per_episode"]
    base = dict(config["parameters"], seed=seed, generations=horizon)
    before = source_hashes()
    attempts = sorted(
        path
        for path in target.glob("attempt-*")
        if path.is_dir() and path.name.removeprefix("attempt-").isdigit()
    )
    for attempt in attempts:
        if (attempt / "worker_complete.json").is_file():
            previous = read_json(attempt / "settings.json")
            same_run = (
                previous["spec"]["cases"] == [case]
                and previous["spec"]["base"] == base
                and previous["source_sha256"] == before
            )
            if not same_run:
                raise RuntimeError(f"Published shard belongs to a different design: {attempt}")
            print(f"Reusing published {name} / {seed}", flush=True)
            return
    if attempts and not retry:
        raise RuntimeError(
            f"Incomplete shard at {target}. Retry when the prior process has exited."
        )
    attempt_number = max(
        (int(attempt.name.removeprefix("attempt-")) for attempt in attempts), default=0
    )
    output = target / f"attempt-{attempt_number + 1:02d}"
    result = run(dict(replicates=1, cases=[case], base=base), output, runtime_config=config)
    after = source_hashes()
    drift = dict(
        added=sorted(after.keys() - before.keys()),
        removed=sorted(before.keys() - after.keys()),
        changed=sorted(key for key in before.keys() & after.keys() if before[key] != after[key]),
    )
    write_json(
        result / "source_freeze.json",
        dict(
            source_frozen=True,
            drift_detected=any(drift.values()),
            drift_at_end=drift,
        ),
    )
    if any(drift.values()):
        raise RuntimeError(f"Source changed while running {output}")
    status = read_json(result / "data" / name / "rep01" / "status.json")
    write_json(result / "worker_complete.json", dict(seed=seed, case=name, **status))


def main() -> None:
    design = read_json(HERE / "design.json")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", type=int, choices=(1, 2), required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--case", choices=design["cases"])
    parser.add_argument("--seed", type=int, choices=design["seeds"])
    parser.add_argument("--retry-incomplete", action="store_true")
    args = parser.parse_args()
    config = read_config(config_path=HERE / "experiment.yaml")
    if args.stage == 2:
        config["simulation_metadata"]["num_steps_per_episode"] = design["generations"]
        config["parameters"]["max_individuals_safety"] = design["max_individuals_safety"]
    for seed in design["seeds"]:
        for case in config["batch"]["cases"]:
            if (args.seed in (None, seed)) and (args.case in (None, case["name"])):
                shard(args.out.resolve(), seed, case, config, args.retry_incomplete)


if __name__ == "__main__":
    main()
