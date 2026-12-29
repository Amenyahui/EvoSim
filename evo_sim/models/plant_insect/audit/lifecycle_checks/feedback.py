"""Independent reconstruction of the frozen founder panel and replacement draws."""

import hashlib
import json

import numpy as np
import pandas as pd

from .events import check_rows, require_columns
from .population import reconstruct_founder_genotypes

NO_GENETIC_TRANSMISSION = "no_real_genetic_transmission"
PANEL_COLUMNS = ("kind", "panel_genotype_id", "panel_species", "genotype")
LEDGER_COLUMNS = (
    "intervention_generation",
    "kind",
    "panel_species",
    "panel_sha256",
    "panel_size",
    "draws",
    "replaced_count",
    "panel_draw_stream",
)
REPLACEMENT_COLUMNS = (
    "replaced_by_panel",
    "panel_genotype_id",
    "panel_species",
    "panel_draw_stream",
    "intervention_generation",
)


def read_feedback(path, meta, c, tables, first):
    """Check hashes, founder bytes and schema before any replacement is replayed."""
    protocol = c.genetic_feedback or {}
    assert meta.get("genetic_feedback_protocol_id") == protocol.get("protocol_id")
    disabled = {kind for kind in ("plant", "insect") if protocol.get(kind) == "off"}
    extra = {
        "offspring": (*REPLACEMENT_COLUMNS, "genetic_attribution_reason"),
        "gamete_transmissions": REPLACEMENT_COLUMNS,
        "allele_catalog": ("discarded_by_intervention",),
        "mutations": ("discarded_by_intervention",),
        "parents": ("genetic_attribution_reason",),
        "allele_contributions": ("genetic_attribution_reason",),
        "lagged_networks": ("ecological_recruitment_contribution", "genetic_attribution_reason"),
        "host_flows": ("ecological_parent_role_contribution", "genetic_attribution_reason"),
    }
    if not disabled:
        assert "genetic_feedback_panel_sha256" not in meta
        for name, columns in extra.items():
            assert not set(columns).intersection(tables[name].columns), name
        for name in ("founder_genotype_panel.csv", "genetic_feedback_ledger.csv"):
            assert name not in meta["output_sha256"] and not (path / name).exists(), name
        return disabled, {}, None
    for name, columns in extra.items():
        require_columns(tables[name], columns, name)
    for name in ("founder_genotype_panel.csv", "genetic_feedback_ledger.csv"):
        assert name in meta["output_sha256"], name
    panel = pd.read_csv(path / "founder_genotype_panel.csv", dtype={"genotype": str})
    ledger = pd.read_csv(path / "genetic_feedback_ledger.csv", float_precision="round_trip")
    require_columns(panel, PANEL_COLUMNS, "founder genotype panel")
    require_columns(ledger, LEDGER_COLUMNS, "genetic feedback ledger")
    # A safety abort may precede recording generation zero, even after panel capture.
    recorded_digests = meta["genetic_feedback_panel_sha256"]
    assert set(recorded_digests) <= disabled
    panel_kinds = disabled if first is not None else recorded_digests
    digests = {}
    expected = {}
    for kind in sorted(panel_kinds):
        if first is None:
            loci = [locus for locus in c.genetics["loci"] if locus["organism"] == kind]
            labels, genotypes = reconstruct_founder_genotypes(c, kind, loci)
        else:
            labels, genotypes = (first[kind + suffix] for suffix in ("_species", "_genotypes"))
        digest = hashlib.sha256(np.asarray(labels, dtype="<i8").tobytes())
        digest.update(np.asarray(genotypes, dtype="<i8").tobytes())
        digests[kind] = digest.hexdigest()
        for i, (slot, g) in enumerate(zip(labels, genotypes, strict=True)):
            expected[kind, i] = dict(
                panel_species=f"{'P' if kind == 'plant' else 'H'}{slot + 1}",
                genotype=g.tolist(),
            )
    for row in panel.itertuples():
        key = row.kind, row.panel_genotype_id
        actual = np.asarray(json.loads(row.genotype))
        assert actual.dtype.kind in "iu", key
        np.testing.assert_array_equal(actual, expected[key]["genotype"], err_msg=str(key))
    check_rows(
        panel,
        ("kind", "panel_genotype_id"),
        {key: {"panel_species": row["panel_species"]} for key, row in expected.items()},
        "founder genotype panel",
    )
    assert recorded_digests == digests
    return disabled, digests, ledger


def replay_replacements(kind, child_labels, generation, first, c, rng, digest, ledger_rows):
    """Recreate the whole diploid panel draw for each offspring in ID order."""
    taxon = int(kind == "insect")
    sizes = c.insect_sizes if taxon else c.plant_sizes
    panel_labels = first[kind + "_species"]
    indexes = np.empty(len(child_labels), dtype=int)
    marks = [{} for _ in child_labels]
    for slot in range(len(sizes)):
        species = f"{'H' if taxon else 'P'}{slot + 1}"
        stream = f"NumPy/SeedSequence/{c.seed}/130/9/{taxon}/{slot}"
        available = np.flatnonzero(panel_labels == slot)
        selected = np.flatnonzero(child_labels == slot)
        count = len(selected)
        if count:
            assert len(available), (kind, species, "offspring from an empty founder panel")
            draws = rng[9, taxon, slot].integers(len(available), size=count)
            indexes[selected] = available[draws]
            for i in selected:
                marks[i] = dict(
                    replaced_by_panel=True,
                    panel_genotype_id=int(indexes[i]),
                    panel_species=species,
                    panel_draw_stream=stream,
                    intervention_generation=generation,
                )
        ledger_rows[generation, kind, species] = dict(
            panel_size=len(available),
            draws=count,
            replaced_count=count,
            panel_sha256=digest,
            panel_draw_stream=stream,
        )
    assert all(marks), "offspring label is outside the frozen panel"
    return first[kind + "_genotypes"][indexes], marks
