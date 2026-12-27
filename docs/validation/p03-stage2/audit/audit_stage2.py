"""Run a full bounded audit and compare the public generation prefix."""

import argparse
import json
import sys
import traceback
from pathlib import Path
from time import perf_counter
from zipfile import ZipFile

from bounded_reader import install_reader
from bounded_tables import file_sha256


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def check_file_prefix(shorter, longer):
    with shorter.open("rb") as left, longer.open("rb") as right:
        for block in iter(lambda: left.read(1024 * 1024), b""):
            assert right.read(len(block)) == block, shorter.name


def check_stage_prefix(before, after, completed):
    expected = read_json(before / "metadata.json")
    observed = read_json(after / "metadata.json")
    left, right = expected["config"], observed["config"]
    assert {name for name in left.keys() | right.keys() if left.get(name) != right.get(name)} == {
        "generations",
        "max_individuals_safety",
    }
    for key in ("python", "numpy", "pandas", "genetics_version", "lifecycle_schema", "source_hash"):
        assert expected[key] == observed[key], key
    for key in ("resolved_plant_competition_alpha", "genetic_feedback_protocol_id"):
        assert expected[key] == observed[key], key
    old_digest, new_digest = expected["output_sha256"], observed["output_sha256"]
    old_regular = {name for name in old_digest if not name.startswith("snapshots/")}
    new_regular = {name for name in new_digest if not name.startswith("snapshots/")}
    assert old_regular == new_regular
    common = min(5, completed)
    checked = {}
    for name in sorted(old_regular - {"status.json"}):
        before_file, after_file = before / name, after / name
        if name in {"genotypes.npz", "phenotypes.npz"}:
            with ZipFile(before_file) as left_archive, ZipFile(after_file) as right_archive:
                keys = {
                    item
                    for item in left_archive.namelist()
                    if int(item.split("_", 1)[0][1:]) <= common
                }
                assert keys == {
                    item
                    for item in right_archive.namelist()
                    if int(item.split("_", 1)[0][1:]) <= common
                }
                for key in keys:
                    assert left_archive.read(key) == right_archive.read(key), (name, key)
                checked[name] = len(keys)
        elif name.startswith("inputs/") or name in {
            "genetic_loci.csv",
            "allele_catalog.csv",
            "founder_genotype_panel.csv",
        }:
            assert old_digest[name] == new_digest[name], name
            assert file_sha256(before_file) == old_digest[name], name
            checked[name] = True
        else:
            short, long = (before_file, after_file) if common == 5 else (after_file, before_file)
            check_file_prefix(short, long)
            checked[name] = True
    for g in range(common + 1):
        name = f"snapshots/g{g:06d}.npz"
        assert file_sha256(before / name) == old_digest[name] == new_digest[name], name
        checked[name] = True
    assert expected.get("genetic_feedback_panel_sha256") == observed.get(
        "genetic_feedback_panel_sha256"
    )
    return dict(common_transitions=common, common_states=common + 1, files=checked)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--attempt", type=Path, required=True)
    parser.add_argument("--stage1", type=Path, required=True)
    parser.add_argument("--report", type=Path, required=True)
    args = parser.parse_args()
    report = args.report
    report.mkdir(parents=True, exist_ok=False)
    started = perf_counter()
    settings = read_json(args.attempt / "settings.json")
    case = settings["spec"]["cases"][0]["name"]
    seed = settings["spec"]["base"]["seed"]
    horizon = settings["spec"]["base"]["generations"]
    replication = seed - 20261101
    assert case in {"E1", "E2", "E3", "E4", "E5", "E6"} and replication in {1, 2, 3, 4}
    assert settings["spec"]["replicates"] == len(settings["spec"]["cases"]) == 1
    folder = args.attempt / "data" / case / "rep01"
    meta = read_json(folder / "metadata.json")
    observed = meta["status"]
    closure = read_json(args.attempt / "worker_complete.json")
    freeze = read_json(args.attempt / "source_freeze.json")
    result = dict(
        case=case,
        seed=seed,
        attempt=int(args.attempt.name.split("-")[-1]),
        attempt_path=str(args.attempt.resolve()),
        report_path=str(report.resolve()),
        status=observed["status"],
        completed_transitions=observed["generation"],
        planned_transitions=horizon,
        execution_success=False,
        horizon_reached=False,
        biological_terminal=False,
        technical_truncation=observed["status"] not in {"completed", "all_species_extinct"},
        audit_status="failed",
        prefix_status="not_checked",
    )
    try:
        assert horizon == 100 and meta["config"]["max_individuals_safety"] == 8000
        assert closure["seed"] == seed and closure["case"] == case
        assert freeze["source_frozen"] and not freeze["drift_detected"]
        assert not any(freeze["drift_at_end"].values())
        result["reader_code_sha256"] = install_reader(args.source)
        from evo_sim.models.plant_insect.audit.run import audit

        summary = audit(args.attempt, report_dir=report, min_transitions=horizon)
        assert summary["runs"] == 1 and summary["source_matches_current"]
        assert summary["transitions"] == observed["generation"]
        assert summary["outcomes"] == {observed["status"]: 1}
        result.update(
            audit_status="passed",
            execution_success=summary["execution_success"],
            horizon_reached=summary["transitions"] == horizon,
            biological_terminal=observed["status"] == "all_species_extinct",
        )
        if summary["states"]:
            before = (
                args.stage1
                / "runs"
                / f"seed-{seed}"
                / case
                / "attempt-01"
                / "data"
                / case
                / "rep01"
            )
            if not before.is_dir():
                before = args.stage1 / "data" / case / f"rep{replication:02d}"
            result["prefix_status"] = "failed"
            comparison = check_stage_prefix(before, folder, summary["transitions"])
            (report / "stage1-prefix.json").write_text(
                json.dumps(comparison, indent=2), encoding="utf-8"
            )
            result["prefix_status"] = "passed"
        else:
            result["prefix_status"] = "no_states"
    except Exception as error:
        result["error"] = repr(error)
        (report / "error.log").write_text(traceback.format_exc(), encoding="utf-8")
    finally:
        result["elapsed_seconds"] = perf_counter() - started
        pending = report / "result.json.part"
        pending.write_text(json.dumps(result, indent=2), encoding="utf-8")
        pending.replace(report / "result.json")
    if result["audit_status"] != "passed" or result["prefix_status"] == "failed":
        sys.exit(1)


if __name__ == "__main__":
    main()
