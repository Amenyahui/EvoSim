"""Demographic stage decomposition of the recorded insect and plant life history.

This is an analysis extension: it reads committed ledgers only and never modifies
simulation state or raw records.

The insect replacement identity is

    N_{t+1}/N_t = (N_f/N_t) (N_m/N_f) (E_p/N_m) (E_a/E_p) (N_{t+1}/E_a)

with N_t adults, N_f females, N_m females holding at least one locally available
mate, E_p potential eggs, E_a accepted eggs and N_{t+1} recruited adults. A ratio
whose denominator is zero is reported as NA together with the reason; such a
ratio is never replaced by a filler value and the product is only reported when
every factor is defined.

The observed one-round ratio N_{t+1}/N_t is a realized update rate. It is not an
unconstrained R0 and is not labelled as one.
"""

import numpy as np
import pandas as pd

INSECT_STAGES = (
    ("female_fraction", "N_f/N_t"),
    ("mated_female_fraction", "N_m/N_f"),
    ("potential_eggs_per_mated_female", "E_p/N_m"),
    ("oviposition_acceptance", "E_a/E_p"),
    ("larval_recruitment", "N_next/E_a"),
)


def _ratio(numerator, denominator):
    """Return (value, reason). NA with an explicit reason when undefined."""
    if denominator is None or denominator == 0:
        return np.nan, f"denominator_zero:{denominator}"
    return float(numerator) / float(denominator), ""


def _load(run):
    tables = {}
    for name in ("populations", "parents", "oviposition", "larvae", "plants", "offspring"):
        tables[name] = pd.read_csv(run / f"{name}.csv", low_memory=False)
    return tables


def _select(frame, **conditions):
    """Filter a ledger by equality, tolerating an empty frame or a missing column."""
    if frame is None or frame.empty:
        return frame if frame is not None else pd.DataFrame()
    mask = pd.Series(True, index=frame.index)
    for column, value in conditions.items():
        if column not in frame.columns:
            return frame.iloc[0:0]
        mask &= frame[column] == value
    return frame[mask]


def _flag(series):
    """Ledger booleans are stored as text after CSV round-trip."""
    return series.astype(str).isin(["True", True])


def _int_or_nan(value):
    try:
        if value is None or (isinstance(value, float) and np.isnan(value)):
            return np.nan
        return int(value)
    except (TypeError, ValueError):
        return np.nan


def _first(frame, column):
    """First value of a column, or NA when the frame is empty or lacks the column."""
    if frame is None or frame.empty or column not in frame.columns:
        return np.nan
    return frame[column].iloc[0]


def _column(frame, name, dtype=float):
    """A column as a numeric series, or an empty one when it is absent."""
    if frame is None or frame.empty or name not in frame.columns:
        return pd.Series(dtype=dtype)
    return pd.to_numeric(frame[name], errors="coerce")


def _count(frame, name):
    """Sum a ledger column after coercing to numbers; absent or empty means zero."""
    series = _column(frame, name)
    return int(series.fillna(0).sum()) if len(series) else 0


def insect_stage_counts(tables):
    """Per generation and insect type: the raw stage counts behind the identity."""
    parents = tables["parents"]
    insect_parents = _select(parents, kind="insect")
    oviposition = tables["oviposition"]
    populations = tables["populations"]
    if insect_parents.empty and _select(populations, kind="insect").empty:
        return pd.DataFrame()
    rows = []
    generations = sorted(
        set(insect_parents["generation"].unique() if not insect_parents.empty else [])
        | set(
            _select(populations, kind="insect")["generation"].unique()
            if not _select(populations, kind="insect").empty
            else []
        )
    )
    insect_types = sorted(
        set(insect_parents["species"].unique() if not insect_parents.empty else [])
        | set(
            _select(populations, kind="insect")["species"].unique()
            if not _select(populations, kind="insect").empty
            else []
        )
    )
    for generation in generations:
        for species in insect_types:
            par = _select(insect_parents, generation=generation, species=species)
            pop = _select(populations, generation=generation, kind="insect", species=species)
            if par.empty and pop.empty:
                continue
            n_t = int(len(par))
            females = par[_flag(par["is_maternal_role"])] if n_t else par
            n_f = int(len(females))
            mated = females[_flag(females["has_mate"])] if n_f else females
            n_m = int(len(mated))
            e_p = _count(par, "potential_egg_count")
            ov = _select(oviposition, reproduction_round=generation)
            accepted = ov[_flag(ov["accepted"])] if not ov.empty else ov
            maternal_ids = set(females["individual_id"].tolist()) if n_f else set()
            e_a = (
                int(accepted[accepted["maternal_id"].isin(maternal_ids)].shape[0])
                if not accepted.empty and maternal_ids
                else 0
            )
            n_next = _int_or_nan(_first(pop, "N_next"))
            n_next = 0 if np.isnan(n_next) else n_next
            rows.append(
                dict(
                    generation=int(generation),
                    insect_species=species,
                    N_t=n_t,
                    N_start_recorded=_int_or_nan(_first(pop, "N_start")),
                    N_f=n_f,
                    N_m=n_m,
                    E_p=e_p,
                    E_a=e_a,
                    N_next=n_next,
                    N_female_recorded=_int_or_nan(_first(pop, "N_female")),
                    N_male_recorded=_int_or_nan(_first(pop, "N_male")),
                    N_mothers_with_mates_recorded=_int_or_nan(_first(pop, "N_mothers_with_mates")),
                    N_potential_eggs_recorded=_int_or_nan(_first(pop, "N_potential_eggs")),
                    population_status=str(_first(pop, "population_status"))
                    if not pop.empty
                    else "unknown",
                    extinct_at_generation=_first(pop, "extinct_at_generation"),
                )
            )
    return pd.DataFrame(rows)


def insect_stage_ratios(counts):
    """Apply the identity per row, keeping undefined factors as NA with a reason."""
    rows = []
    for row in counts.itertuples(index=False):
        record = dict(
            generation=row.generation,
            insect_species=row.insect_species,
            N_t=row.N_t,
            N_f=row.N_f,
            N_m=row.N_m,
            E_p=row.E_p,
            E_a=row.E_a,
            N_next=row.N_next,
        )
        values, reasons = {}, {}
        for key, label in INSECT_STAGES:
            numerator, denominator = {
                "female_fraction": (row.N_f, row.N_t),
                "mated_female_fraction": (row.N_m, row.N_f),
                "potential_eggs_per_mated_female": (row.E_p, row.N_m),
                "oviposition_acceptance": (row.E_a, row.E_p),
                "larval_recruitment": (row.N_next, row.E_a),
            }[key]
            value, reason = _ratio(numerator, denominator)
            values[key] = value
            reasons[key] = reason
            record[label] = value
            record[f"{label}_na_reason"] = reason
        direct, direct_reason = _ratio(row.N_next, row.N_t)
        record["direct_update_rate"] = direct
        record["direct_update_rate_na_reason"] = direct_reason
        if all(np.isfinite(values[key]) for key, _ in INSECT_STAGES):
            product = 1.0
            for key, _ in INSECT_STAGES:
                product *= values[key]
            record["stage_product"] = product
            record["stage_product_na_reason"] = ""
            record["identity_closes"] = bool(np.isclose(product, direct, rtol=1e-9, atol=0))
        else:
            record["stage_product"] = np.nan
            missing = [label for key, label in INSECT_STAGES if not np.isfinite(values[key])]
            record["stage_product_na_reason"] = "undefined_stages:" + ",".join(missing)
            record["identity_closes"] = None
        record["population_status"] = row.population_status
        rows.append(record)
    return pd.DataFrame(rows)


def insect_failure_breakdown(tables):
    """Why potential eggs did not become accepted eggs, and what killed larvae."""
    oviposition = tables["oviposition"]
    larvae = tables["larvae"]
    generations = sorted(
        set(oviposition["reproduction_round"].unique() if not oviposition.empty else [])
        | set(larvae["generation"].unique() if not larvae.empty else [])
    )
    rows = []
    for generation in generations:
        ov = _select(oviposition, reproduction_round=generation)
        lar = _select(larvae, generation=generation)
        reasons = ov["reason"].value_counts().to_dict() if not ov.empty else {}
        record = dict(
            generation=int(generation),
            potential_eggs=int(len(ov)),
            accepted_eggs=int(_flag(ov["accepted"]).sum()) if not ov.empty else 0,
        )
        for reason in ("accepted", "rejected", "outside_option", "no_candidate"):
            record[f"oviposition_reason_{reason}"] = int(reasons.get(reason, 0))
        record["larvae_born"] = int(len(lar))
        record["larvae_recruited"] = (
            int(_flag(lar["survived_to_adult"]).sum()) if not lar.empty else 0
        )
        for name, column in (
            ("mean_nutrition_survival", "nutrition_survival"),
            ("mean_toxicity_survival", "toxicity_survival"),
            ("mean_antinutrition_survival", "antinutrition_survival"),
            ("mean_survival_probability", "W_insect"),
            ("mean_intake_fraction_g", "g"),
            ("mean_gamma", "gamma"),
        ):
            record[name] = float(lar[column].mean()) if len(lar) else np.nan
        record["resource_limited_fraction"] = (
            float((lar["gamma"] < 1).mean()) if len(lar) else np.nan
        )
        rows.append(record)
    return pd.DataFrame(rows)


def plant_stage_counts(tables):
    """Plant side: survival to reproduction, recovery, maternal output, mate access."""
    parents = tables["parents"]
    plants = tables["plants"]
    plant_parents = _select(parents, kind="plant")
    if plant_parents.empty:
        return pd.DataFrame()
    rows = []
    for generation in sorted(plant_parents["generation"].unique()):
        par = _select(plant_parents, generation=generation)
        pl = _select(plants, generation=generation)
        survived = _flag(par["survived_to_mating_stage"])
        has_mate = _flag(par["has_mate"])
        eligible = _flag(par["eligible_as_mother"])
        recovered = pl["resource_after_recovery"] if not pl.empty else pd.Series(dtype=float)
        rows.append(
            dict(
                generation=int(generation),
                N_t=int(len(par)),
                N_survived_to_reproduction=int(survived.sum()),
                N_with_mate=int((has_mate & survived).sum()),
                N_eligible_mothers=int(eligible.sum()),
                maternal_offspring=int(par["offspring_count_as_mother"].sum()),
                paternal_offspring=int(par["offspring_count_sired"].sum()),
                N_mothers_with_offspring=int((par["offspring_count_as_mother"] > 0).sum()),
                N_fathers_with_offspring=int((par["offspring_count_sired"] > 0).sum()),
                mean_S_i=float(par["S_i"].mean()) if len(par) else np.nan,
                mean_F_i=float(par["F_i"].mean()) if len(par) else np.nan,
                mean_phi_i=float(par["phi_i"].mean()) if len(par) else np.nan,
                mean_W_i=float(par["W_i"].mean()) if len(par) else np.nan,
                mean_conditional_mu=float(par["conditional_mu"].mean()) if len(par) else np.nan,
                mean_mate_probability=(
                    float(par["mate_probability"].mean()) if len(par) else np.nan
                ),
                mean_defoliation=float(pl["defoliation"].mean()) if len(pl) else np.nan,
                mean_recovered_resource=(
                    float(recovered.dropna().mean()) if recovered.notna().any() else np.nan
                ),
                mean_recovery_rate=float(pl["recovery_rate"].mean()) if len(pl) else np.nan,
                zero_fitness_count=int((par["W_i"] == 0).sum()),
            )
        )
    return pd.DataFrame(rows)


def decompose_run(run):
    """Return the four decomposition tables for one committed replicate directory."""
    from pathlib import Path

    run = Path(run)
    tables = _load(run)
    counts = insect_stage_counts(tables)
    return dict(
        insect_stage_counts=counts,
        insect_stage_ratios=insect_stage_ratios(counts) if not counts.empty else pd.DataFrame(),
        insect_failure_breakdown=insect_failure_breakdown(tables),
        plant_stage_counts=plant_stage_counts(tables),
    )
