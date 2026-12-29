"""Whole diploids, independent draws, and ecological versus genetic parent roles."""

import json
from collections import defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from evo_sim.models.plant_insect.analysis.summaries.allele_change import decompose_run
from evo_sim.models.plant_insect.analysis.summaries.lineages import _summarize_run, read_design
from evo_sim.models.plant_insect.records.schema import NO_GENETIC_TRANSMISSION
from evo_sim.models.plant_insect.records.storage import save_result
from evo_sim.models.plant_insect.simulator import simulate
from tests.support import config, raises


def treatment(plant, insect, protocol):
    return dict(
        plant=plant,
        insect=insect,
        protocol_id=protocol,
        panel_source="founder_snapshot",
        provenance="P0-3 validation",
    )


def test_feedback_treatment_validation():
    for i, (plant, insect) in enumerate(
        [("on", "on"), ("on", "off"), ("off", "on"), ("off", "off"), ("on", "na"), ("off", "na")],
        start=1,
    ):
        block = treatment(plant, insect, f"E{i}")
        sizes = [0] if insect == "na" else [40]
        config(insect_sizes=sizes, genetic_feedback=block).validate()
        raises(config(insect_sizes=[40 - sizes[0]], genetic_feedback=block).validate)
    for bad in (dict(plant=False), dict(provenance=""), dict(panel_source="adult_snapshot")):
        block = treatment("on", "off", "E2") | bad
        raises(config(genetic_feedback=block).validate)
    config(insect_sizes=[0]).validate()


def test_experiment_births_and_matings_survive_plant_feedback_switch():
    arguments = dict(generations=1, insect_sizes=[40])
    normal = simulate(config(**arguments))
    explicit = simulate(config(**arguments, genetic_feedback=treatment("on", "on", "E1")))
    switched = simulate(config(**arguments, genetic_feedback=treatment("off", "on", "E3")))
    for name in ("offspring", "gamete_transmissions", "parents", "plant_proposals", "mutations"):
        pd.testing.assert_frame_equal(pd.DataFrame(normal[name]), pd.DataFrame(explicit[name]))
    assert switched["plant_proposals"] == normal["plant_proposals"]
    assert switched["oviposition"] == normal["oviposition"]
    assert switched["events"] == normal["events"]
    assert "genetic_feedback_ledger" not in explicit
    # With no breeders there are no synthetic births in either founder slot.
    empty = simulate(
        config(
            generations=1,
            plant_sizes=[0, 1],
            insect_sizes=[0],
            genetic_feedback=treatment("off", "na", "E6"),
        )
    )
    assert not empty["offspring"]
    assert [(x["panel_size"], x["draws"]) for x in empty["genetic_feedback_ledger"]] == [
        (0, 0),
        (1, 0),
    ]


def test_frozen_feedback_replaces_both_taxa_and_separates_parent_attribution():
    c = config(generations=2, insect_sizes=[40], genetic_feedback=treatment("off", "off", "E4"))
    s = simulate(c)
    assert s["metadata"]["status"]["status"] == "completed"
    panel = defaultdict(list)
    for row in s["founder_genotype_panel"]:
        panel[row["kind"], row["panel_species"]].append(row)
    births = defaultdict(list)
    for child in s["offspring"]:
        births[child["generation"], child["kind"], child["species"]].append(child)
    assert {kind for _, kind, _ in births} == {"plant", "insect"}
    for (kind, species), diploids in panel.items():
        taxon = ("plant", "insect").index(kind)
        slot = int(species[1:]) - 1
        rng = np.random.default_rng(np.random.SeedSequence([c.seed, 130, 9, taxon, slot]))
        for generation in (1, 2):
            children = births[generation, kind, species]
            for child, draw in zip(children, rng.integers(len(diploids), size=len(children))):
                assert child["panel_genotype_id"] == diploids[draw]["panel_genotype_id"]
                assert child["genotype"] == diploids[draw]["genotype"]
                assert child["maternal_species"] == species
                assert child["genetic_attribution_reason"] == NO_GENETIC_TRANSMISSION
                assert child["mutations_maternal"] == child["mutations_paternal"] == 0
    assert s["mutations"]
    assert all(row["discarded_by_intervention"] for row in s["mutations"])
    discarded = {row["allele_id"] for row in s["mutations"]}
    assert discarded == {
        row["allele_id"] for row in s["allele_catalog"] if row.get("discarded_by_intervention")
    }
    assert discarded <= {row["child_allele_id"] for row in s["gamete_transmissions"]}
    assert discarded.isdisjoint(row.get("allele_id") for row in s["genetic_summary"])
    assert {row["mutation_count"] for row in s["genetic_summary"] if "mutation_count" in row} == {0}
    assert sum(row["offspring_count_as_mother"] for row in s["parents"]) == len(s["offspring"])
    assert all(row["realized_genetic_contribution"] is None for row in s["parents"])
    assert all(row["realized_recruitment_contribution"] is None for row in s["parents"])
    for row in s["allele_contributions"]:
        assert np.isnan(row["p_parent_weighted"])
        assert row["genetic_attribution_reason"] == NO_GENETIC_TRANSMISSION
    with TemporaryDirectory() as tmp:
        path = Path(tmp) / "E4"
        save_result(s, path)
        changes, _ = decompose_run(path)
        assert changes.delta_mutation.isna().all() and changes.delta_viability.notna().any()
        assert changes.genetic_attribution_reason.eq(NO_GENETIC_TRANSMISSION).all()
        design = read_design(
            dict(distance_threshold=0.25, minimum_cluster_size=2, persistence_generations=2)
        )
        tables, _ = _summarize_run(path, design, ancestry_reference_generation=0)
        ancestry = pd.DataFrame(tables["qtl_ancestry"])
        assert ancestry.loc[ancestry.generation.gt(0), "status"].eq(NO_GENETIC_TRANSMISSION).all()
        assert all(row["recruited_genetic_contribution"] is None for row in tables["transitions"])
        assert (
            json.loads((path / "metadata.json").read_text())["genetic_feedback_protocol_id"] == "E4"
        )
