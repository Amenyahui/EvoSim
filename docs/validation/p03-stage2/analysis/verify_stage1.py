"""Compare the stage-2 analysis pipeline with the independent stage-1 products."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from analyze import endpoint_metrics


def verify(reference, generated):
    counts = pd.read_csv(reference / "ecological_demography.csv")
    timeline = pd.read_csv(generated / "trajectories.csv.gz")
    status = pd.read_csv(generated / "run_status.csv")
    assert len(status) == 24 and status.audit_pass.all()
    keys = ["case", "seed", "generation", "kind"]
    snapshots = counts.merge(timeline, on=keys, validate="one_to_one")
    assert len(snapshots) == 240
    assert snapshots.start.eq(snapshots.N_start).all()
    shifted = counts.assign(generation=counts.generation + 1)
    newborn = shifted.merge(timeline, on=keys, validate="one_to_one")
    assert len(newborn) == 240
    assert newborn.offspring.eq(newborn.N_birth).all()
    assert newborn.next.eq(newborn.N_recruit).all()

    expected = pd.read_csv(reference / "cohort_allele_frequencies.csv")
    expected["scope"] = np.where(expected.kind.eq("plant"), "P", "H") + (
        expected.species_slot + 1
    ).astype(str)
    expected["generation"] += expected.stage.isin(["larvae", "recruited"]).astype(int)
    expected["stage"] = expected.stage.replace({"larvae": "birth"})
    actual = pd.read_csv(generated / "cohort_allele_frequencies.csv.gz")
    keys += ["scope", "stage", "locus_id", "allele_id"]
    allele = expected.merge(
        actual,
        on=keys,
        how="left",
        validate="one_to_one",
        suffixes=("_old", "_new"),
    )
    assert len(allele) == len(expected) == 168_712
    assert allele.N_old.eq(allele.N_new).all()
    np.testing.assert_allclose(allele.frequency_old, allele.frequency_new, rtol=0, atol=1e-15)
    print(
        f"Stage 1 parity: {len(status)} audited runs, {len(snapshots)} abundance records, "
        f"{len(newborn)} birth and recruitment records, {len(allele)} allele-frequency cells."
    )


def verify_censoring():
    """An observed loss survives a later technical gap, while other outcomes stay unknown."""
    prefix = pd.DataFrame(
        {
            "generation": [0, 0, 1, 1, 2, 2],
            "kind": ["plant", "insect"] * 3,
            "N_start": [20, 3, 19, 2, 19, 0],
        }
    )
    value = (
        pd.DataFrame(endpoint_metrics(prefix, 5, "E1", 20261102))
        .set_index(
            ["kind", "window", "metric"],
        )
        .value
    )
    assert value["insect", "horizon", "extant"] == 0
    assert value["insect", "horizon", "first_extinction"] == 2
    assert value["both", "horizon", "restricted_survival_time"] == 2
    assert np.isnan(value["plant", "horizon", "extant"])
    assert np.isnan(value["plant", "terminal", "N_start"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("reference", type=Path)
    parser.add_argument("generated", type=Path)
    args = parser.parse_args()
    verify_censoring()
    verify(args.reference, args.generated)
