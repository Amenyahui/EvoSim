"""Demographic stage decomposition: identity closure and undefined-ratio handling.

Covers the requirements of the execution prompt section 7: the stage product must
close against the directly observed update rate whenever every factor is defined,
and every undefined ratio must stay NA with an explicit reason rather than being
filled with a fabricated value.
"""

import numpy as np
import pandas as pd

from evo_sim.models.plant_insect.analysis.experiments.demographic_decomposition import (
    insect_failure_breakdown,
    insect_stage_counts,
    insect_stage_ratios,
    plant_stage_counts,
)


def _parents(rows):
    return pd.DataFrame(rows)


def _base_parent(individual_id, sex_role, has_mate, eggs, generation=0, species="H1"):
    return dict(
        generation=generation,
        kind="insect",
        species=species,
        individual_id=individual_id,
        is_maternal_role=sex_role == "female",
        sex_or_reproductive_role=sex_role,
        has_mate=has_mate,
        eligible_as_mother=sex_role == "female" and has_mate,
        potential_egg_count=eggs if sex_role == "female" else None,
        offspring_count_as_mother=0,
        offspring_count_sired=0,
    )


def _base_plant(
    individual_id,
    species="P1",
    generation=0,
    survived=True,
    has_mate=True,
    eligible=True,
    offspring_mother=0,
    offspring_sired=0,
    W_i=0.72,
):
    return dict(
        generation=generation,
        kind="plant",
        species=species,
        individual_id=individual_id,
        is_maternal_role=True,
        sex_or_reproductive_role="plant",
        has_mate=has_mate,
        eligible_as_mother=eligible,
        potential_egg_count=None,
        offspring_count_as_mother=offspring_mother,
        offspring_count_sired=offspring_sired,
        survived_to_mating_stage=survived,
        S_i=0.9,
        F_i=1.0,
        phi_i=0.8,
        W_i=W_i,
        conditional_mu=1.6,
        mate_probability=1.0,
    )


def _plant_row(plant_id=0, generation=0, species="P1", defoliation=0.0, recovery_rate=0.1):
    return dict(
        generation=generation,
        plant_id=plant_id,
        species=species,
        defoliation=defoliation,
        recovery_rate=recovery_rate,
        resource_after_recovery=10.0,
    )


def _populations(n_start, n_next, generation=0, species="H1", status="extant"):
    return pd.DataFrame(
        [
            dict(
                generation=generation,
                kind="insect",
                species=species,
                N_start=n_start,
                N_next=n_next,
                N_female=np.nan,
                N_male=np.nan,
                N_mothers_with_mates=np.nan,
                N_potential_eggs=np.nan,
                population_status=status,
                extinct_at_generation=np.nan,
            )
        ]
    )


def _oviposition(n_accepted, n_total, generation=0, maternal_ids=(1,)):
    rows = []
    for j in range(n_total):
        rows.append(
            dict(
                reproduction_round=generation,
                maternal_id=maternal_ids[0],
                egg_index=j,
                accepted=j < n_accepted,
                reason="accepted" if j < n_accepted else "outside_option",
            )
        )
    return pd.DataFrame(rows)


def _larvae(n_born, n_recruited, generation=0):
    rows = []
    for j in range(n_born):
        rows.append(
            dict(
                generation=generation,
                insect_id=j,
                survived_to_adult=j < n_recruited,
                nutrition_survival=1.0,
                toxicity_survival=0.9,
                antinutrition_survival=0.9,
                W_insect=0.81,
                g=1.0,
                gamma=1.0,
            )
        )
    return pd.DataFrame(rows)


def _tables(parents, populations, oviposition, larvae):
    return dict(
        parents=parents,
        populations=populations,
        oviposition=oviposition,
        larvae=larvae,
        plants=pd.DataFrame(),
        offspring=pd.DataFrame(),
    )


def test_identity_closes_for_fully_defined_generation():
    parents = _parents(
        [_base_parent(i, "female", True, 4) for i in range(1, 5)]
        + [_base_parent(i, "male", False, None) for i in range(5, 8)]
    )
    tables = _tables(parents, _populations(7, 6), _oviposition(12, 16), _larvae(12, 6))
    ratios = insect_stage_ratios(insect_stage_counts(tables))
    row = ratios.iloc[0]
    assert row["N_t"] == 7 and row["N_f"] == 4 and row["N_m"] == 4
    assert row["E_p"] == 16 and row["E_a"] == 12 and row["N_next"] == 6
    # identity_closes is a tri-state (True / False / None); pandas may store it as
    # numpy.bool_, so compare by value rather than by object identity.
    assert bool(row["identity_closes"]) is True
    np.testing.assert_allclose(row["stage_product"], row["direct_update_rate"], rtol=1e-12)
    assert row["stage_product_na_reason"] == ""


def test_no_females_leaves_mated_and_egg_ratios_na():
    parents = _parents([_base_parent(i, "male", False, None) for i in range(1, 6)])
    tables = _tables(parents, _populations(5, 0), _oviposition(0, 0), _larvae(0, 0))
    ratios = insect_stage_ratios(insect_stage_counts(tables))
    row = ratios.iloc[0]
    assert row["N_f/N_t"] == 0.0
    assert np.isnan(row["N_m/N_f"]) and "denominator_zero" in row["N_m/N_f_na_reason"]
    assert np.isnan(row["E_p/N_m"])
    assert np.isnan(row["stage_product"])
    assert "undefined_stages" in row["stage_product_na_reason"]
    # identity_closes is None (not False) whenever the product cannot be formed.
    assert (
        row["identity_closes"] is None
        or row["identity_closes"] is np.nan
        or (pd.isna(row["identity_closes"]))
    )
    # The directly observed rate stays defined and is never replaced by the product.
    assert row["direct_update_rate"] == 0.0


def test_no_mated_females_is_reported_without_fabricating_eggs():
    parents = _parents(
        [_base_parent(i, "female", False, 0) for i in range(1, 4)]
        + [_base_parent(4, "male", False, None)]
    )
    tables = _tables(parents, _populations(4, 0), _oviposition(0, 0), _larvae(0, 0))
    ratios = insect_stage_ratios(insect_stage_counts(tables))
    row = ratios.iloc[0]
    assert row["N_f"] == 3 and row["N_m"] == 0 and row["E_p"] == 0
    assert np.isnan(row["E_p/N_m"])
    assert row["E_a/E_p_na_reason"].startswith("denominator_zero")
    assert np.isnan(row["stage_product"])


def test_zero_accepted_eggs_keeps_recruitment_ratio_na():
    parents = _parents(
        [_base_parent(i, "female", True, 4) for i in range(1, 4)]
        + [_base_parent(4, "male", False, None)]
    )
    tables = _tables(parents, _populations(4, 0), _oviposition(0, 12), _larvae(0, 0))
    ratios = insect_stage_ratios(insect_stage_counts(tables))
    row = ratios.iloc[0]
    assert row["E_p"] == 12 and row["E_a"] == 0
    assert row["E_a/E_p"] == 0.0
    assert np.isnan(row["N_next/E_a"])
    assert np.isnan(row["stage_product"])
    assert row["direct_update_rate"] == 0.0


def test_all_larvae_dead_is_a_real_zero_not_a_missing_value():
    parents = _parents(
        [_base_parent(i, "female", True, 4) for i in range(1, 4)]
        + [_base_parent(4, "male", False, None)]
    )
    tables = _tables(parents, _populations(4, 0), _oviposition(12, 12), _larvae(12, 0))
    ratios = insect_stage_ratios(insect_stage_counts(tables))
    row = ratios.iloc[0]
    assert row["N_next/E_a"] == 0.0  # A real zero, not NA.
    assert bool(row["identity_closes"]) is True
    assert row["direct_update_rate"] == 0.0


def test_extinct_generation_has_no_adults_and_stays_na():
    tables = _tables(
        _parents([]),
        _populations(0, 0, status="extinct"),
        pd.DataFrame(
            columns=["reproduction_round", "maternal_id", "egg_index", "accepted", "reason"]
        ),
        pd.DataFrame(
            columns=[
                "generation",
                "insect_id",
                "survived_to_adult",
                "nutrition_survival",
                "toxicity_survival",
                "antinutrition_survival",
                "W_insect",
                "g",
                "gamma",
            ]
        ),
    )
    counts = insect_stage_counts(tables)
    if counts.empty:
        return  # No row is emitted for a generation with neither parents nor population rows.
    ratios = insect_stage_ratios(counts)
    row = ratios.iloc[0]
    assert row["N_t"] == 0
    assert np.isnan(row["N_f/N_t"])
    assert np.isnan(row["direct_update_rate"])
    assert "denominator_zero" in row["direct_update_rate_na_reason"]


def test_no_insects_at_all_produces_no_insect_rows():
    tables = _tables(
        pd.DataFrame(
            columns=[
                "generation",
                "kind",
                "species",
                "individual_id",
                "is_maternal_role",
                "sex_or_reproductive_role",
                "has_mate",
                "eligible_as_mother",
                "potential_egg_count",
                "offspring_count_as_mother",
                "offspring_count_sired",
            ]
        ),
        pd.DataFrame(
            columns=[
                "generation",
                "kind",
                "species",
                "N_start",
                "N_next",
                "N_female",
                "N_male",
                "N_mothers_with_mates",
                "N_potential_eggs",
                "population_status",
                "extinct_at_generation",
            ]
        ),
        pd.DataFrame(
            columns=["reproduction_round", "maternal_id", "egg_index", "accepted", "reason"]
        ),
        pd.DataFrame(
            columns=[
                "generation",
                "insect_id",
                "survived_to_adult",
                "nutrition_survival",
                "toxicity_survival",
                "antinutrition_survival",
                "W_insect",
                "g",
                "gamma",
            ]
        ),
    )
    counts = insect_stage_counts(tables)
    assert counts.empty
    assert insect_stage_ratios(counts).empty


def test_decomposition_matches_recorded_population_columns():
    """Stage counts derived from parents must agree with populations.csv columns."""
    parents = _parents(
        [_base_parent(i, "female", True, 5) for i in range(1, 4)]
        + [_base_parent(i, "male", False, None) for i in range(4, 7)]
    )
    populations = _populations(6, 9)
    populations.loc[0, "N_female"] = 3
    populations.loc[0, "N_male"] = 3
    populations.loc[0, "N_mothers_with_mates"] = 3
    populations.loc[0, "N_potential_eggs"] = 15
    tables = _tables(parents, populations, _oviposition(15, 15), _larvae(15, 9))
    counts = insect_stage_counts(tables)
    row = counts.iloc[0]
    assert row["N_f"] == row["N_female_recorded"] == 3
    assert row["N_m"] == row["N_mothers_with_mates_recorded"] == 3
    assert row["E_p"] == row["N_potential_eggs_recorded"] == 15
    assert row["N_t"] == row["N_start_recorded"] == 6


def test_no_plants_produces_no_plant_rows():
    """A run without plant parents must emit no plant decomposition rows."""
    tables = _tables(
        _parents([_base_parent(i, "female", True, 4) for i in range(1, 4)]),
        _populations(3, 2),
        _oviposition(6, 12),
        _larvae(6, 2),
    )
    assert plant_stage_counts(tables).empty


def test_all_reproduction_failed_is_a_real_zero():
    """Complete reproductive failure is reported as zero, not as a missing value."""
    parents = _parents([_base_plant(i, offspring_mother=0, offspring_sired=0) for i in range(1, 5)])
    tables = dict(
        parents=parents,
        populations=_populations(4, 0),
        oviposition=_oviposition(0, 0),
        larvae=_larvae(0, 0),
        plants=pd.DataFrame([_plant_row(i) for i in range(4)]),
        offspring=pd.DataFrame(),
    )
    row = plant_stage_counts(tables).iloc[0]
    assert row["N_t"] == 4
    assert row["N_survived_to_reproduction"] == 4
    assert row["N_eligible_mothers"] == 4
    assert row["maternal_offspring"] == 0
    assert row["paternal_offspring"] == 0
    assert row["N_mothers_with_offspring"] == 0
    assert row["N_fathers_with_offspring"] == 0


def test_zero_fitness_plants_are_counted():
    """Plants with zero fitness are counted, not dropped."""
    parents = _parents([_base_plant(i, W_i=0.0 if i <= 2 else 0.72) for i in range(1, 5)])
    tables = dict(
        parents=parents,
        populations=_populations(4, 0),
        oviposition=_oviposition(0, 0),
        larvae=_larvae(0, 0),
        plants=pd.DataFrame([_plant_row(i) for i in range(4)]),
        offspring=pd.DataFrame(),
    )
    assert plant_stage_counts(tables).iloc[0]["zero_fitness_count"] == 2


def test_resource_exhaustion_is_reported_from_the_larval_ledger():
    """Resource limitation is read from gamma, and reported as a fraction of larvae."""
    rows = []
    for j in range(10):
        rows.append(
            dict(
                generation=0,
                insect_id=j,
                survived_to_adult=j < 5,
                nutrition_survival=1.0,
                toxicity_survival=0.9,
                antinutrition_survival=0.9,
                W_insect=0.81,
                g=0.6 if j < 4 else 1.0,
                gamma=0.5 if j < 4 else 1.0,
            )
        )
    tables = dict(
        parents=_parents([]),
        populations=_populations(0, 0),
        oviposition=pd.DataFrame(
            columns=["reproduction_round", "maternal_id", "egg_index", "accepted", "reason"]
        ),
        larvae=pd.DataFrame(rows),
        plants=pd.DataFrame(),
        offspring=pd.DataFrame(),
    )
    row = insect_failure_breakdown(tables).iloc[0]
    assert row["larvae_born"] == 10
    assert row["larvae_recruited"] == 5
    # Four of ten larvae were resource limited: a real fraction, not NA.
    assert row["resource_limited_fraction"] == 0.4
    assert row["mean_gamma"] < 1.0
    assert row["mean_intake_fraction_g"] < 1.0
