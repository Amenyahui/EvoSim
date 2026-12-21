"""Write in-memory results and publish streamed generation records."""

import hashlib
import json
import math
import shutil
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

from evo_sim.core.io import atomic_csv, atomic_text

from ..config.input_loader import INPUT_TABLES
from .schema import COLUMNS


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


def read_run_status(path):
    """Read status rows with case names preserved as literal identifiers."""
    return pd.read_csv(path, converters={"case": str})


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
