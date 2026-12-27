"""Frozen founder-panel intervention at the two offspring inheritance stages."""

import hashlib
import json
from dataclasses import dataclass

import numpy as np

from evo_sim.models.plant_insect.records.schema import NO_GENETIC_TRANSMISSION


@dataclass(frozen=True)
class FounderPanel:
    """Read-only, ordered founder diploids with the original species slots."""

    species: np.ndarray
    genotypes: np.ndarray
    sha256: str

    @classmethod
    def capture(cls, species: np.ndarray, genotypes: np.ndarray) -> "FounderPanel":
        labels = species.astype("<i8", copy=False).tobytes()
        copies = genotypes.astype("<i8", copy=False).tobytes()
        digest = hashlib.sha256(labels)
        digest.update(copies)
        return cls(
            np.frombuffer(labels, dtype="<i8"),
            np.frombuffer(copies, dtype="<i8").reshape(genotypes.shape),
            digest.hexdigest(),
        )

    def records(self, kind: str) -> list[dict]:
        prefix = "P" if kind == "plant" else "H"
        return [
            dict(
                kind=kind,
                panel_species=f"{prefix}{slot + 1}",
                panel_genotype_id=i,
                genotype=json.dumps(genotype.tolist()),
            )
            for i, (slot, genotype) in enumerate(zip(self.species, self.genotypes))
        ]


def offspring_genotypes(runtime, genetic, g, labels, ids, mothers, fathers, kind, next_id, cohort):
    """Perform native crossing and, if declared, replace full diploids before selection."""
    first_event, first_transmission = len(genetic.events), len(genetic.transmissions)
    values, child_labels, child_ids, births, next_id = genetic.fertilize(
        g, labels, ids, mothers, fathers, kind, next_id, cohort
    )
    panel = runtime.frozen_founder_panel.get(kind)
    if panel is None:
        return values, child_labels, child_ids, births, next_id, []

    taxon = 0 if kind == "plant" else 1
    prefix = "P" if taxon == 0 else "H"
    draws_by_child = {}
    ledger = []
    genotype = values[kind + "_genotypes"]
    for slot, rng in enumerate(runtime.rng[9][taxon]):
        panel_rows = np.flatnonzero(panel.species == slot)
        children = np.flatnonzero(child_labels == slot)
        size, count = len(panel_rows), len(children)
        if count and not size:
            raise ValueError(f"no frozen founder diploids for newborns in {prefix}{slot + 1}")
        species = f"{prefix}{slot + 1}"
        stream = f"NumPy/SeedSequence/{runtime.c.seed}/130/9/{taxon}/{slot}"
        if count:
            chosen = panel_rows[rng.integers(size, size=count)]
            genotype[children] = panel.genotypes[chosen]
            for child, panel_id in zip(children, chosen):
                annotation = dict(
                    replaced_by_panel=True,
                    panel_genotype_id=int(panel_id),
                    panel_species=species,
                    panel_draw_stream=stream,
                    intervention_generation=cohort,
                )
                draws_by_child[int(child_ids[child])] = annotation
                births[child].update(
                    annotation,
                    genetic_attribution_reason=NO_GENETIC_TRANSMISSION,
                    mutations_maternal=0,
                    mutations_paternal=0,
                )
        ledger.append(
            dict(
                intervention_generation=cohort,
                kind=kind,
                panel_species=species,
                panel_sha256=panel.sha256,
                panel_size=size,
                draws=count,
                replaced_count=count,
                panel_draw_stream=stream,
            )
        )
    for row in genetic.transmissions[first_transmission:]:
        row.update(draws_by_child[row["offspring_id"]])
    genetic.discard_mutations_since(first_event)
    if len(child_ids):
        expressed, _ = genetic.phenotype(genotype, kind)
        values.update(expressed)
    return values, child_labels, child_ids, births, next_id, ledger
