"""Materialize the selected input tables and retain the exact bytes parsed."""

import csv
import hashlib
import io
import math


def finite(value):
    number = float(value)
    if not math.isfinite(number):
        raise ValueError("finite number required")
    return number


def optional_number(value):
    return finite(value) if value else None


def nonempty(value):
    if not value:
        raise ValueError("empty field")
    return value


def read_table(data, path, columns, keys):
    """Check headers, types and duplicate records; retain file row order."""
    reader = csv.DictReader(io.StringIO(data.decode("utf-8-sig")))
    if (
        reader.fieldnames is None
        or len(reader.fieldnames) != len(columns)
        or set(reader.fieldnames) != set(columns)
    ):
        raise ValueError(f"{path}: expected CSV columns {', '.join(columns)}")
    records, seen = [], set()
    for row in reader:
        try:
            if None in row or any(value is None for value in row.values()):
                raise ValueError("row has the wrong number of cells")
            record = {}
            for key, convert in columns.items():
                record[key] = convert(row[key].strip())
            identity = tuple(record[key] for key in keys)
            if identity in seen:
                raise ValueError(f"duplicate record {identity}")
            seen.add(identity)
            records.append(record)
        except (ValueError, TypeError) as error:
            raise ValueError(f"{path}, line {reader.line_num}: {error}") from error
    if not records:
        raise ValueError(f"{path}: empty CSV table")
    return records


INPUT_TABLES = (
    "species",
    "competition",
    "loci",
    "alleles",
    "founder_frequencies",
    "reference_traits",
)


def provenance_entry(row):
    kind = row["source_kind"]
    entry = {"kind": kind}
    if kind != "theoretical_placeholder":
        entry["source"] = row["source"]
    return entry


def load_inputs(files, directory):
    if not isinstance(files, dict) or set(files) != set(INPUT_TABLES):
        raise ValueError(f"input_files requires paths keyed by {', '.join(INPUT_TABLES)}")
    width = 10
    sources, snapshots = {}, {}

    def coordinates(row, field, kind):
        if kind not in ("plant", "insect"):
            raise ValueError(f"unknown locus organism {kind!r}")
        values = [row.pop(f"{field}_{j}") for j in range(width)]
        size = 5 if kind == "plant" else width
        if any(v is None for v in values[:size]) or any(v is not None for v in values[size:]):
            raise ValueError(f"{field}: required {size} values and empty unused cells for {kind}")
        return values[:size]

    def table(name, columns, keys):
        relative = files[name]
        if not isinstance(relative, str) or not relative.strip():
            raise ValueError(f"input_files.{name} must be a nonempty CSV path")
        path = directory / relative
        try:
            data = path.read_bytes()
            records = read_table(data, path, columns, keys)
        except (OSError, UnicodeError, csv.Error) as error:
            raise ValueError(f"input_files.{name}: {error}") from error
        snapshot = f"inputs/{name}.csv"
        snapshots[snapshot] = data
        sources[name] = dict(
            path=relative, snapshot=snapshot, sha256=hashlib.sha256(data).hexdigest()
        )
        return records

    rows = table(
        "species",
        dict(
            species_id=nonempty,
            organism=nonempty,
            initial_size=int,
            resource_capacity=optional_number,
            max_feeding_demand=optional_number,
            offspring_lambda=finite,
            source_kind=nonempty,
            source=nonempty,
        ),
        ("species_id",),
    )
    if any(row["organism"] not in ("plant", "insect") for row in rows):
        raise ValueError("species.csv organism must be plant or insect")
    p = {}
    provenance = {}
    for kind, prefix, resource in (
        ("plant", "P", "resource_capacity"),
        ("insect", "H", "max_feeding_demand"),
    ):
        group = [row for row in rows if row["organism"] == kind]
        if not group or {row["species_id"] for row in group} != {
            f"{prefix}{i + 1}" for i in range(len(group))
        }:
            raise ValueError(f"species.csv requires consecutive {prefix}1..{prefix}N IDs")
        # Keep numeric IDs in their existing species slots.
        group.sort(key=lambda row: int(row["species_id"][1:]))
        other = "max_feeding_demand" if kind == "plant" else "resource_capacity"
        if any(row[resource] is None or row[other] is not None for row in group):
            raise ValueError(f"species.csv {kind}: fill {resource}, leave {other} empty")
        p[kind + "_sizes"] = [row["initial_size"] for row in group]
        p[resource] = {row["species_id"]: row[resource] for row in group}
        field = kind + "_offspring_lambda"
        p[field] = {row["species_id"]: row["offspring_lambda"] for row in group}
        provenance[field] = {row["species_id"]: provenance_entry(row) for row in group}

    rows = table(
        "competition",
        dict(
            recipient=nonempty,
            competitor=nonempty,
            alpha=finite,
            source_kind=nonempty,
            source=nonempty,
        ),
        ("recipient", "competitor"),
    )
    alpha, alpha_provenance = {}, {}
    for row in rows:
        alpha.setdefault(row["recipient"], {})[row["competitor"]] = row["alpha"]
        alpha_provenance.setdefault(row["recipient"], {})[row["competitor"]] = provenance_entry(row)
    p["plant_competition_alpha"] = alpha
    provenance["plant_competition_alpha"] = alpha_provenance
    p["parameter_provenance"] = provenance

    columns = dict(
        locus_id=nonempty,
        organism=nonempty,
        functional_module=nonempty,
        chromosome_id=nonempty,
        position_cM=finite,
        mutation_rate=finite,
    )
    for field, convert in (("target", int), ("mutation_mean", finite), ("mutation_sd", finite)):
        columns.update(
            {
                f"{field}_{j}": (lambda value, convert=convert: convert(value) if value else None)
                for j in range(width)
            }
        )
    rows = table("loci", columns, ("locus_id",))
    loci = []
    for row in rows:
        targets = coordinates(row, "target", row["organism"])
        if any(value not in (0, 1) for value in targets):
            raise ValueError(f"loci.csv {row['locus_id']}: targets must be 0 or 1")
        row["targets"] = [j for j, value in enumerate(targets) if value]
        for field in ("mutation_mean", "mutation_sd"):
            row[field] = coordinates(row, field, row["organism"])
        loci.append(
            {
                key: row[key]
                for key in (
                    "locus_id",
                    "organism",
                    "functional_module",
                    "targets",
                    "mutation_rate",
                    "mutation_mean",
                    "mutation_sd",
                    "chromosome_id",
                    "position_cM",
                )
            }
        )

    columns = dict(allele_id=int, locus_id=nonempty)
    columns.update({f"effect_{j}": optional_number for j in range(width)})
    rows = table("alleles", columns, ("allele_id",))
    kinds = {locus["locus_id"]: locus["organism"] for locus in loci}
    for row in rows:
        if row["locus_id"] not in kinds:
            raise ValueError("allele references unknown locus")
        row["effect"] = coordinates(row, "effect", kinds[row["locus_id"]])
    alleles = rows

    rows = table(
        "founder_frequencies",
        dict(species_id=nonempty, locus_id=nonempty, allele_id=int, frequency=finite),
        ("species_id", "locus_id", "allele_id"),
    )
    frequencies = {}
    for row in rows:
        entries = frequencies.setdefault(row["species_id"], {}).setdefault(row["locus_id"], [])
        entries.append(dict(allele_id=row["allele_id"], frequency=row["frequency"]))

    columns = dict(species_id=nonempty)
    columns.update({name: finite for name in ("PSM1", "PSM2", "Z", "VOC1", "VOC2")})
    rows = table("reference_traits", columns, ("species_id",))
    reference_traits = {
        "plant_chemical_traits": [
            [row[name] for name in ("PSM1", "PSM2", "Z", "VOC1", "VOC2")] for row in rows
        ],
        "reference_ids": [row["species_id"] for row in rows],
    }
    return (
        dict(
            p,
            genetics=dict(loci=loci, alleles=alleles, founder_frequencies=frequencies),
            observation_reference_traits=reference_traits,
        ),
        sources,
        snapshots,
    )
