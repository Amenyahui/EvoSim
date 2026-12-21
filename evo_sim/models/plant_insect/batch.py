"""Controlled simulation batches; never overwrite an output directory."""

import re
from pathlib import Path

import pandas as pd

from evo_sim import __version__
from evo_sim.core.helpers import source_hashes
from evo_sim.core.io import atomic_csv

from .config.protocol import replicate_parameters
from .config.schema import Config
from .records.schema import COLUMNS as COLUMNS
from .records.schema import SUCCESS_STATUSES, run_path
from .records.storage import GenerationSink, save_result, write_json
from .records.storage import safe_json as safe_json
from .records.storage import write_input_snapshots as write_input_snapshots
from .simulator import simulate

ROOT = Path(__file__).resolve().parents[3]


def create_output_directory(out=None):
    if out is not None:
        path = Path(out).resolve()
        path.mkdir(parents=True, exist_ok=False)
        return path
    root = ROOT / "codex" / "validation" / f"v{__version__}"
    root.mkdir(parents=True, exist_ok=True)
    numbers = [int(p.name[3:]) for p in root.iterdir() if re.fullmatch(r"run[0-9]+", p.name)]
    number = max(numbers, default=0) + 1
    while True:
        path = root / f"run{number}"
        try:
            path.mkdir()
            return path
        except FileExistsError:
            number += 1


def run(spec, out=None, *, runtime_config=None):
    out = create_output_directory(out)
    write_json(
        out / "settings.json",
        dict(
            version=spec.get("base", {}).get("model_version", "unspecified"),
            purpose=spec.get("purpose"),
            spec=spec,
            source_sha256=source_hashes(),
            pipeline=(
                {k: v for k, v in runtime_config.items() if k != "input_table_bytes"}
                if runtime_config is not None
                else None
            ),
        ),
    )
    (out / "data").mkdir()
    statuses = []
    try:
        if type(spec["replicates"]) is not int or spec["replicates"] < 1:
            raise ValueError("replicates must be a positive integer")
        cases = spec["cases"]
        case_names = [x["name"] for x in cases]
        if (
            not cases
            or len(set(case_names)) != len(case_names)
            or any(
                not isinstance(n, str) or not re.fullmatch(r"[A-Za-z0-9_-]+", n) for n in case_names
            )
        ):
            raise ValueError("case names must be unique simple names")
        for case in cases:
            for rep in range(spec["replicates"]):
                args = replicate_parameters(spec["base"], case["overrides"], rep + 1)
                try:
                    if type(args.get("seed")) is not int:
                        raise ValueError("explicit integer seed required")
                    c = Config(**args)
                    c.validate()
                    folder = run_path(out, case["name"], rep + 1)
                    sink = GenerationSink(folder)
                    result = simulate(c, runtime_config=runtime_config, record_sink=sink)
                except (ValueError, TypeError, KeyError) as error:
                    result = dict(
                        metadata=dict(
                            version=args.get("model_version", "unspecified"),
                            config=args,
                            source_hash=source_hashes(),
                            status=dict(
                                status="invalid_parameter", generation=0, message=str(error)
                            ),
                        )
                    )
                    if runtime_config and "input_table_bytes" in runtime_config:
                        result["input_table_bytes"] = runtime_config["input_table_bytes"]
                        result["metadata"]["input_sources"] = runtime_config["input_sources"]
                folder = run_path(out, case["name"], rep + 1)
                if result["metadata"].get("genotype_storage_mode") == "generation_stream_v1":
                    sink.finish(result)
                else:
                    save_result(result, folder)
                status = dict(
                    case=case["name"],
                    replicate=rep + 1,
                    seed=args.get("seed"),
                    **result["metadata"]["status"],
                )
                statuses.append(status)
                atomic_csv(pd.DataFrame(statuses), out / "data" / "run_status.csv")
                print(case["name"], rep + 1, status["status"], status["generation"], flush=True)
    except (ValueError, TypeError, KeyError) as error:
        write_json(
            out / "data" / "status.json",
            dict(status="invalid_parameter", execution_success=False, message=str(error)),
        )
        return out
    write_json(
        out / "data" / "status.json",
        dict(
            status="finished"
            if all(s["status"] in SUCCESS_STATUSES for s in statuses)
            else "failed",
            execution_success=all(s["status"] in SUCCESS_STATUSES for s in statuses),
            runs=len(statuses),
            successful_runs=sum(s["status"] in SUCCESS_STATUSES for s in statuses),
            outcome_counts=pd.Series([s["status"] for s in statuses]).value_counts().to_dict(),
        ),
    )
    return out


def main():
    """Run the existing batch command through the model entry point."""
    from .main import main as cli_main

    cli_main()


if __name__ == "__main__":
    main()
