"""Controlled simulation batches; never overwrite an output directory."""

import argparse
import hashlib
import json
import math
import re
import shutil
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

from evo_sim import __version__
from evo_sim.core.config import merge_config
from evo_sim.core.helpers import source_hashes
from evo_sim.core.io import atomic_csv, atomic_text
from evo_sim.models.plant_insect.config.input_loader import INPUT_TABLES
from evo_sim.models.plant_insect.config.loader import read_config
from evo_sim.models.plant_insect.config.schema import Config

from .simulator import simulate

ROOT = Path(__file__).resolve().parents[3]
SUCCESS_STATUSES = {"completed", "all_species_extinct"}
COLUMNS = {
    "events": (
        "oviposition_event_id egg_index generation reproduction_round adult_cohort seed "
        "insect_id insect_row maternal_id paternal_id species species_id host_row host_id "
        "plant_species birth_host_id birth_host_species accepted reason candidate_count "
        "choice_order q d x g dmax R gamma host_h I_sum W_insect survived_to_adult "
        "insect_life_stage same_species_others other_species_others"
    ),
    "plants": (
        "generation plant_id plant_row species species_id R T gamma X h herbivore_load D_sum "
        "V_emit_mean defense_cost voc_cost W_plant cell_row cell_col "
        "resource_capacity resource_after_feeding defoliation survival_probability survived "
        "resource_recovery resource_next "
        "microsite reproduction_active"
    ),
    "parents": (
        "generation reproduction_round kind species species_id individual_id "
        "sex_or_reproductive_role is_maternal_role S_i F_i W_i lambda_s conditional_mu "
        "mate_probability expected_maternal_offspring maternal_offspring_variance "
        "survived_to_mating_stage eligible_as_mother eligible_as_donor candidate_mate_count "
        "has_mate potential_egg_count offspring_count_as_mother offspring_count_sired "
        "sampling_applied contribution_committed reason mating_row mating_col "
        "candidate_mate_ids candidate_mate_probabilities recruited_count_as_mother "
        "recruited_count_sired realized_recruitment_contribution realized_genetic_contribution "
        "processing_expression_cost sensory_expression_cost reproduction_active propagule_count "
        "expected_propagules propagule_variance"
    ),
    "offspring": (
        "generation kind species offspring_id maternal_id paternal_id maternal_species "
        "paternal_species mutations_maternal mutations_paternal reproduction_round "
        "adult_cohort survived_to_adult offspring_cell cell_row cell_col maternal_cell "
        "paternal_cell genotype oviposition_event_id egg_index birth_host_id "
        "birth_host_species maternal_birth_host_species paternal_birth_host_species "
        "cross_background_pair pair_background_status offspring_sex"
    ),
    "populations": (
        "generation kind species N_start N_survived_to_reproduce N_offspring N_next "
        "N_potential_eggs update_applied extinct_at_generation zero_fitness_count "
        "population_status N_female N_male N_mothers_with_mates N_seed_or_female_parents "
        "N_pollen_or_male_parents total_resource_transfer N_retained N_propagules"
    ),
    "networks": (
        "generation reproduction_round adult_cohort insect_species plant_species N_accept "
        "Q_actual resource_share L_per_insect successful_recruits birth_count "
        "contribution_committed edge_semantics"
    ),
    "allele_contributions": (
        "generation offspring_generation kind species locus_id allele_id N_parent N_offspring "
        "p_parent p_parent_weighted p_offspring delta_parent_contribution delta_transmission "
        "stage"
    ),
    "oviposition": (
        "event_id offspring_id reproduction_round adult_cohort maternal_id egg_index host_id "
        "plant_species accepted reason candidate_count candidate_plant_ids choice_order"
    ),
    "host_flows": (
        "reproduction_round adult_cohort insect_species stage source_host_species "
        "destination_host_species genetic_contribution"
    ),
    "host_groups": "generation insect_species birth_host_species N status",
    "lagged_networks": (
        "reproduction_round adult_cohort insect_species plant_species maternal_offspring "
        "paternal_offspring genetic_contribution recruitment_contribution edge_semantics"
    ),
    "diagnostics": (
        "generation insect_species reference_plant_species insect_count preference q_unlimited "
        "joint_pq cov_pq variance_p variance_q variance_pq panel"
    ),
    "genetic_summary": (
        "generation kind species N record_type locus_id allele_id frequency "
        "observed_heterozygosity gene_diversity mutation_count trait mean variance raw_mean "
        "clipped_fraction"
    ),
    "haplotype_summary": "generation kind species locus_left locus_right allele_left allele_right frequency",
    "genetic_loci": (
        "locus_id organism functional_module targets mutation_rate mutation_mean mutation_sd "
        "chromosome_id position_cM"
    ),
    "allele_catalog": "allele_id locus_id parent_allele_id birth_generation effect",
    "mutations": (
        "event_id role chromosome_id generation reproduction_round adult_cohort kind species "
        "offspring_id locus_id copy parent_allele_id allele_id delta mutation_stream"
    ),
    "gamete_transmissions": (
        "generation reproduction_round adult_cohort kind offspring_id role copy parent_id "
        "chromosome_id locus_id position_cM inherited_allele_id child_allele_id "
        "transmitted_homolog_before_mutation crossover_count switch_before_locus "
        "mutation_event_id"
    ),
}
COLUMNS["events"] += " " + " ".join(
    f"{name}_{axis + 1}"
    for name in ("dose", "processing_capacity", "processed", "residual", "antinutrient")
    for axis in range(2)
)
COLUMNS["events"] += " nutrition_survival toxicity_survival antinutrition_survival"
COLUMNS["larvae"] = COLUMNS["events"]
COLUMNS["oviposition"] += " contact_plant_ids contact_probabilities contact_accepted"
COLUMNS["plants"] += " tolerance_Z recovery_rate resource_after_recovery"
COLUMNS["plants"] += " density_phi"
COLUMNS["parents"] += " phi_i"
COLUMNS["populations"] += " density_phi"
COLUMNS["plant_proposals"] = (
    "event_id reproduction_round offspring_generation maternal_id propagule_index cell_row cell_col "
    "established microsite offspring_id"
)


def safe_json(value):
    if isinstance(value, float) and not math.isfinite(value):
        return f"NONFINITE:{value}"
    if isinstance(value, dict):
        return {k: safe_json(v) for k, v in value.items()}
    if isinstance(value, (tuple, list)):
        return [safe_json(v) for v in value]
    return value


def write_json(path, value):
    atomic_text(path, json.dumps(safe_json(value), indent=2, ensure_ascii=False, allow_nan=False))


def write_input_snapshots(result, out):
    snapshots = result.get("input_table_bytes", {})
    sources = result["metadata"].get("input_sources", {})
    if not snapshots and not any("snapshot" in source for source in sources.values()):
        return  # Programmatic inputs or historical records.
    if set(sources) != set(INPUT_TABLES) or set(snapshots) != {
        f"inputs/{name}.csv" for name in INPUT_TABLES
    }:
        raise ValueError("missing or unexpected input table snapshots")
    (out / "inputs").mkdir()
    for name in INPUT_TABLES:
        path = f"inputs/{name}.csv"
        data = snapshots[path]
        source = sources[name]
        if source["snapshot"] != path or source["sha256"] != hashlib.sha256(data).hexdigest():
            raise ValueError(f"input snapshot does not match its manifest: {name}")
        (out / path).write_bytes(data)


def save_result(result, out):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=False)
    write_input_snapshots(result, out)
    write_json(out / "status.json", result["metadata"]["status"])
    for name, columns in COLUMNS.items():
        if name == "diagnostics" and name not in result:
            continue
        table = pd.DataFrame(result.get(name, []))
        unknown = set(table.columns) - set(columns.split())
        if unknown:
            raise ValueError(f"Undeclared {name} columns: {sorted(unknown)}")
        atomic_csv(table.reindex(columns=columns.split()), out / f"{name}.csv")
    (out / "snapshots").mkdir()
    for state in result.get("snapshots", []):
        np.savez_compressed(out / "snapshots" / f"g{int(state['generation']):06d}.npz", **state)
    if "allele_catalog" in result:
        genotypes, phenotypes = {}, {}
        for state in result["snapshots"]:
            prefix = f"g{int(state['generation']):06d}_"
            for key, value in state.items():
                if key in {
                    kind + suffix
                    for kind in ("plant", "insect")
                    for suffix in ("_genotypes", "_ids", "_species")
                }:
                    genotypes[prefix + key] = value
                if key in (
                    "D",
                    "I",
                    "A",
                    "plant_voc_independent_trait",
                    "plant_chemical_traits",
                    "insect_module_traits",
                ):
                    phenotypes[prefix + key] = value
        np.savez_compressed(out / "genotypes.npz", **genotypes)
        np.savez_compressed(out / "phenotypes.npz", **phenotypes)
    hashes = {
        f.relative_to(out).as_posix(): hashlib.sha256(f.read_bytes()).hexdigest()
        for f in out.rglob("*")
        if f.is_file()
    }
    write_json(
        out / "metadata.json",
        dict(
            result["metadata"],
            stage_key_schema="reproduction-round-adult-cohort-1",
            output_sha256=hashes,
        ),
    )


class GenerationSink:
    """Spool committed rounds and assemble the existing public file format."""

    def __init__(self, out):
        self.out = Path(out)
        self.pending = self.out.with_name(self.out.name + ".pending")
        self.pending.mkdir(parents=True, exist_ok=False)
        self.chunks = []

    def __call__(self, result, genetic):
        chunk = self.pending / f"{len(self.chunks):06d}"
        chunk.mkdir()
        for name, columns in COLUMNS.items():
            if (
                name in ("genetic_loci", "allele_catalog", "mutations")
                or name == "diagnostics"
                and name not in result
            ):
                continue
            if name == "gamete_transmissions":
                rows = genetic.transmissions
            else:
                rows = result.get(name, [])
            table = pd.DataFrame(rows)
            unknown = set(table.columns) - set(columns.split())
            if unknown:
                raise ValueError(f"Undeclared {name} columns: {sorted(unknown)}")
            atomic_csv(table.reindex(columns=columns.split()), chunk / f"{name}.csv")
        for state in result["snapshots"]:
            np.savez_compressed(chunk / f"g{int(state['generation']):06d}.npz", **state)
        atomic_text(chunk / "committed", "ok")
        self.chunks.append(chunk)
        for name in COLUMNS:
            if name in result and name not in ("genetic_loci", "allele_catalog", "mutations"):
                result[name].clear()
        result["snapshots"].clear()
        genetic.transmissions.clear()

    def finish(self, result):
        assembled = self.pending / "assembled"
        assembled.mkdir()
        (assembled / "snapshots").mkdir()
        for name, columns in COLUMNS.items():
            if name == "diagnostics" and name not in result:
                continue
            target = assembled / f"{name}.csv"
            if name in ("genetic_loci", "allele_catalog", "mutations"):
                atomic_csv(
                    pd.DataFrame(result.get(name, [])).reindex(columns=columns.split()), target
                )
                continue
            with target.open("wb") as dest:
                dest.write((",".join(columns.split()) + "\n").encode())
                for chunk in self.chunks:
                    with (chunk / target.name).open("rb") as source:
                        source.readline()
                        shutil.copyfileobj(source, dest)
        with (
            zipfile.ZipFile(
                assembled / "genotypes.npz", "w", compression=zipfile.ZIP_DEFLATED
            ) as genotypes,
            zipfile.ZipFile(
                assembled / "phenotypes.npz", "w", compression=zipfile.ZIP_DEFLATED
            ) as phenotypes,
        ):
            for chunk in self.chunks:
                for path in sorted(chunk.glob("g*.npz")):
                    with np.load(path) as state:
                        for key in state.files:
                            archive = None
                            if key in {
                                kind + suffix
                                for kind in ("plant", "insect")
                                for suffix in ("_genotypes", "_ids", "_species")
                            }:
                                archive = genotypes
                            elif key in (
                                "D",
                                "I",
                                "A",
                                "plant_voc_independent_trait",
                                "plant_chemical_traits",
                                "insect_module_traits",
                            ):
                                archive = phenotypes
                            if archive is not None:
                                member = zipfile.ZipInfo(f"{path.stem}_{key}.npy")
                                member.compress_type = zipfile.ZIP_DEFLATED
                                with archive.open(member, "w", force_zip64=True) as handle:
                                    np.lib.format.write_array(
                                        handle, state[key], allow_pickle=False
                                    )
                    shutil.copyfile(path, assembled / "snapshots" / path.name)
        write_input_snapshots(result, assembled)
        write_json(assembled / "status.json", result["metadata"]["status"])
        hashes = {}
        for path in assembled.rglob("*"):
            if path.is_file():
                digest = hashlib.sha256()
                with path.open("rb") as handle:
                    for block in iter(lambda: handle.read(1024 * 1024), b""):
                        digest.update(block)
                hashes[path.relative_to(assembled).as_posix()] = digest.hexdigest()
        write_json(
            assembled / "metadata.json",
            dict(
                result["metadata"],
                stage_key_schema="reproduction-round-adult-cohort-1",
                output_sha256=hashes,
            ),
        )
        assembled.rename(self.out)
        # Leave the committed chunks in the staging directory until the final publication succeeds.
        shutil.rmtree(self.pending)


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
                args = merge_config(spec["base"], case["overrides"])
                try:
                    if type(args.get("seed")) is not int:
                        raise ValueError("explicit integer seed required")
                    args["seed"] += rep
                    c = Config(**args)
                    c.validate()
                    folder = out / "data" / case["name"] / f"rep{rep + 1:02d}"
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
                folder = out / "data" / case["name"] / f"rep{rep + 1:02d}"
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
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scenario", help="Experiment name in config.yaml (default: current)")
    parser.add_argument(
        "--out",
        type=Path,
        help="Default: codex/validation/v<version>/run<N>; specify results/ explicitly for research experiments",
    )
    args = parser.parse_args()
    try:
        config = read_config(args.scenario)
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
