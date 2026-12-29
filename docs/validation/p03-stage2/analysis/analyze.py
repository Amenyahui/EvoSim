"""Read audited P0-3 runs and summarize independent replicates."""

import argparse
import csv
import gzip
import hashlib
import json
from io import BytesIO
from itertools import product
from pathlib import Path

import numpy as np
import pandas as pd

CASES = ("E1", "E2", "E3", "E4", "E5", "E6")
CONTRASTS = {
    "plant_feedback_insect_on": {"E1": 1, "E3": -1},
    "plant_feedback_insect_off": {"E2": 1, "E4": -1},
    "insect_feedback_plant_on": {"E1": 1, "E2": -1},
    "insect_feedback_plant_off": {"E3": 1, "E4": -1},
    "feedback_interaction": {"E1": 1, "E2": -1, "E3": -1, "E4": 1},
    "plant_feedback_no_insect": {"E5": 1, "E6": -1},
    "insect_presence_plant_on": {"E1": 1, "E5": -1},
    "insect_presence_plant_off": {"E3": 1, "E6": -1},
}
TRAITS = {
    "plant": ("PSM1", "PSM2", "Z", "VOC1", "VOC2"),
    "insect": (
        "I1",
        "I2",
        "met_E1",
        "met_E2",
        "met_mu1",
        "met_mu2",
        "sense_E1",
        "sense_E2",
        "sense_mu1",
        "sense_mu2",
        "G1_raw",
        "G2_raw",
    ),
}


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def divide(num, den):
    return num / den if den else np.nan


def rounds(path, time, columns):
    """Yield one ordered cohort at a time, including cohorts split across input chunks."""
    previous = pd.DataFrame(columns=columns)
    for frame in pd.read_csv(path, usecols=columns, chunksize=50_000):
        if frame.empty:
            continue
        frame = pd.concat([previous, frame], ignore_index=True) if len(previous) else frame
        final = frame[time].iloc[-1]
        for generation, data in frame.loc[frame[time].ne(final)].groupby(time, sort=False):
            yield int(generation), data
        previous = frame.loc[frame[time].eq(final)]
    if len(previous):
        yield int(previous[time].iloc[0]), previous


class Cohorts:
    """Lazy ordered reader for tables whose empty cohorts have no rows."""

    def __init__(self, path, time, columns):
        self.groups = rounds(path, time, columns)
        self.empty = pd.DataFrame(columns=columns)
        self.pending = next(self.groups, None)

    def at(self, generation):
        if self.pending is None or self.pending[0] > generation:
            return self.empty
        time, frame = self.pending
        if time != generation:
            raise ValueError(f"out-of-order cohort {time}, expected {generation}")
        self.pending = next(self.groups, None)
        return frame


def frequency(g, num_alleles):
    n = len(g)
    if n == 0:
        return np.full((g.shape[2], num_alleles), np.nan)
    return np.asarray(
        [
            np.bincount(g[:, :, l].ravel(), minlength=num_alleles) / (2 * n)
            for l in range(g.shape[2])
        ]
    )


def distance(left, right):
    return np.abs(left - right).sum(axis=1).mean() / 2


def composition(genotype, phenotype, labels, slots, num_alleles):
    """Keep population-weighted composition and each real founder/pool stratum."""
    masks = {"all": np.ones(len(labels), dtype=bool)}
    masks.update({s: labels == s for s in slots})
    result = {}
    for slot, mask in masks.items():
        g, values = genotype[mask], phenotype[mask]
        result[slot] = (
            len(g),
            frequency(g, num_alleles),
            values.mean(axis=0) if len(g) else np.full(values.shape[1], np.nan),
            np.unique(g.reshape(len(g), 2 * g.shape[-1]), axis=0).shape[0] if len(g) else 0,
        )
    return result


def summarize_run(path, horizon, freq_writer, trait_writer):
    meta = read_json(path / "metadata.json")
    cfg = meta["config"]
    case = cfg["genetic_feedback"]["protocol_id"]
    seed = cfg["seed"]
    status = meta["status"]
    assert not any(cfg["genetics"]["mutation_enabled"].values())
    assert cfg["chemical_processing"]["processing_scale"] == [1.0, 1.0]
    assert cfg["plant_competition"]["mode"] == "maternal_label"
    assert cfg["generations"] == horizon
    slots = {k: range(len(cfg[f"{k}_sizes"])) for k in TRAITS}
    catalog = pd.read_csv(path / "allele_catalog.csv")
    locus_table = pd.read_csv(path / "genetic_loci.csv")
    loci = {k: locus_table.loc[locus_table.organism.eq(k), "locus_id"].tolist() for k in TRAITS}
    locus_alleles = catalog.groupby("locus_id").allele_id.agg(list).to_dict()
    num_alleles = int(catalog.allele_id.max() + 1)
    pop = pd.read_csv(path / "populations.csv")
    networks = pd.read_csv(path / "networks.csv").groupby("generation")
    children = Cohorts(
        path / "offspring.csv",
        "adult_cohort",
        [
            "adult_cohort",
            "kind",
            "offspring_id",
            "genotype",
            "species",
            "paternal_species",
        ],
    )
    larvae = Cohorts(
        path / "larvae.csv",
        "reproduction_round",
        [
            "reproduction_round",
            "insect_id",
            "processing_capacity_1",
            "processing_capacity_2",
            "gamma",
            "d",
            "x",
            "nutrition_survival",
            "toxicity_survival",
            "antinutrition_survival",
        ],
    )
    plants = Cohorts(
        path / "plants.csv",
        "generation",
        [
            "generation",
            "plant_id",
            "survived",
            "defoliation",
            "X",
            "R",
        ],
    )
    rows, labels_out, host_out = [], [], []
    base = dict(case=case, seed=seed)
    additions = tuple(sorted((path / "snapshots").glob("g*.npz")))
    observed_last = len(additions) - 1
    committed = min(observed_last, int(status["generation"]))
    if additions:
        assert len(additions) == committed + 1
    founder = {}
    previous = {}
    initial = {k: np.asarray(cfg[f"{k}_sizes"]) for k in TRAITS}

    def slot_name(kind, slot):
        return "all" if slot == "all" else f"{'P' if kind == 'plant' else 'H'}{slot + 1}"

    def emit(g, kind, stage, comps):
        names = TRAITS[kind]
        for slot, (n, freqs, means, distinct) in comps.items():
            name = slot_name(kind, slot)
            for trait, value in zip(names, means, strict=True):
                trait_writer.writerow([case, seed, g, kind, name, stage, n, distinct, trait, value])
            if n and freq_writer is not None:
                for locus, per_locus in zip(loci[kind], freqs, strict=True):
                    for allele in locus_alleles[locus]:
                        freq_writer.writerow(
                            [case, seed, g, kind, name, stage, n, locus, allele, per_locus[allele]]
                        )

    def comparison(g, kind, endpoint, first, second, *, traits=True):
        per_slot = {}
        for slot, (n, freq, mean, _) in first.items():
            m, other_freq, other_mean, _ = second[slot]
            values = {f"{endpoint}_allele_tv": distance(freq, other_freq)}
            if traits:
                values.update(
                    {
                        f"{endpoint}_{trait}": diff
                        for trait, diff in zip(
                            TRAITS[kind],
                            mean - other_mean,
                            strict=True,
                        )
                    }
                )
            per_slot[slot] = values
            if slot != "all":
                labels_out.append(
                    dict(
                        **base,
                        generation=g,
                        kind=kind,
                        scope=slot_name(kind, slot),
                        comparison=endpoint,
                        n_first=n,
                        n_second=m,
                        **values,
                    )
                )
        weights = initial[kind]
        out = dict(per_slot["all"])
        for metric in out.copy():
            active = np.flatnonzero(weights)
            out[f"{metric}_founder_weighted"] = (
                np.average([per_slot[s][metric] for s in active], weights=weights[active])
                if len(active)
                else np.nan
            )
        return out

    for file in additions:
        with np.load(file, allow_pickle=False) as saved:
            state = dict(saved)
        g = int(state["generation"])
        assert file.stem == f"g{g:06d}"
        frame = {"plant": {}, "insect": {}}
        current = {}
        for kind, values in (
            ("plant", state["plant_chemical_traits"]),
            ("insect", np.column_stack([state["I"], state["insect_module_traits"]])),
        ):
            genotype = state[f"{kind}_genotypes"]
            species = state[f"{kind}_species"]
            current[kind] = composition(genotype, values, species, slots[kind], num_alleles)
            adult = current[kind]
            emit(g, kind, "start", adult)
            n = len(species)
            frame[kind].update(N_start=n, N_distinct_start=adult["all"][3])
            counts = np.bincount(species, minlength=len(slots[kind]))
            for s, count in enumerate(counts):
                labels_out.append(
                    dict(
                        **base,
                        generation=g,
                        kind=kind,
                        scope=slot_name(kind, s),
                        comparison="start_abundance",
                        N_start=int(count),
                        share=divide(count, n),
                    )
                )
            if kind == "plant":
                pi = counts / n if n else np.full(len(counts), np.nan)
                p0 = initial["plant"] / initial["plant"].sum()
                frame[kind].update(
                    label_tv=np.abs(pi - p0).sum() / 2,
                    effective_labels=np.exp(-(pi[pi > 0] * np.log(pi[pi > 0])).sum())
                    if n
                    else np.nan,
                    labels_present=int(np.count_nonzero(counts)),
                )

        if g == 0:
            founder = current
            for kind in TRAITS:
                frame[kind].update(
                    {
                        "N_founder": founder[kind]["all"][0],
                        "N_distinct_founder": founder[kind]["all"][3],
                    }
                )
        else:
            birthed = children.at(g)
            larval = larvae.at(g - 1)
            p_birth = birthed.loc[birthed.kind.eq("plant")]
            i_birth = birthed.loc[birthed.kind.eq("insect")]
            assert len(p_birth) == current["plant"]["all"][0]
            assert len(i_birth) == len(larval)
            if len(i_birth):
                larval = larval.set_index("insect_id").loc[i_birth.offspring_id]
            i_genotypes = np.asarray([json.loads(x) for x in i_birth.genotype], np.int64).reshape(
                len(i_birth),
                2,
                len(loci["insect"]),
            )
            i_labels = np.asarray([int(x[1:]) - 1 for x in i_birth.species], dtype=int)
            i_traits = np.full((len(i_birth), len(TRAITS["insect"])), np.nan)
            i_traits[:, :2] = larval[["processing_capacity_1", "processing_capacity_2"]]
            # Match cohort IDs to the audited newborn genes, including recruits that left larvae.
            recruit = np.isin(i_birth.offspring_id, state["insect_ids"])
            assert int(recruit.sum()) == current["insect"]["all"][0]
            i_actual = composition(i_genotypes, i_traits, i_labels, slots["insect"], num_alleles)
            emit(g, "plant", "birth", current["plant"])
            emit(g, "insect", "birth", i_actual)
            emit(g, "insect", "recruited", current["insect"])
            for kind, birth in (("plant", current["plant"]), ("insect", i_actual)):
                birth_count = birth["all"][0]
                frame[kind].update(
                    N_birth=birth_count,
                    N_distinct_birth=birth["all"][3],
                    birth_duplicate_share=divide(birth_count - birth["all"][3], birth_count),
                    N_recruit=current[kind]["all"][0],
                    recruit_rate=divide(current[kind]["all"][0], birth_count),
                )
                frame[kind].update(comparison(g, kind, "birth_vs_founder", birth, founder[kind]))
                frame[kind].update(comparison(g, kind, "birth_vs_parent", birth, previous[kind]))
            frame["insect"].update(
                comparison(
                    g,
                    "insect",
                    "recruit_vs_birth",
                    current["insect"],
                    i_actual,
                )
            )
            frame["insect"].update(
                resource_limited_share=(larval.gamma < 1 - 1e-12).mean(),
                larval_demand=larval.d.sum(),
                actual_intake=larval.x.sum(),
                larval_nutrition_survival=larval.nutrition_survival.mean(),
                larval_toxicity_survival=larval.toxicity_survival.mean(),
                larval_antinutrition_survival=larval.antinutrition_survival.mean(),
            )
            frame["plant"].update(
                cross_label_father_share=(
                    p_birth.species.ne(p_birth.paternal_species).mean() if len(p_birth) else np.nan
                ),
            )
            if cfg["genetic_feedback"]["plant"] == "on":
                mixture = {}
                for s in slots["plant"]:
                    observed = p_birth.loc[p_birth.species.eq(slot_name("plant", s))]
                    previous_n, pf, pm, _ = previous["plant"][s]
                    mixture_frequency = np.full_like(pf, np.nan)
                    mixture_trait = np.full_like(pm, np.nan)
                    if len(observed):
                        fathers = observed.paternal_species.value_counts(normalize=True)
                        mixture_frequency = pf / 2
                        mixture_trait = pm / 2
                        for paternal, weight in fathers.items():
                            _, ff, fm, _ = previous["plant"][int(paternal[1:]) - 1]
                            mixture_frequency += weight * ff / 2
                            mixture_trait += weight * fm / 2
                    mixture[s] = previous_n, mixture_frequency, mixture_trait, 0
                lengths = np.asarray([current["plant"][s][0] for s in slots["plant"]])
                nonempty = np.flatnonzero(lengths)
                if len(nonempty):
                    mixture["all"] = (
                        int(lengths.sum()),
                        np.average(
                            [mixture[s][1] for s in nonempty], axis=0, weights=lengths[nonempty]
                        ),
                        np.average(
                            [mixture[s][2] for s in nonempty], axis=0, weights=lengths[nonempty]
                        ),
                        0,
                    )
                else:
                    mixture["all"] = 0, np.full_like(pf, np.nan), np.full_like(pm, np.nan), 0
                frame["plant"].update(
                    comparison(
                        g,
                        "plant",
                        "source_mix_vs_parent",
                        mixture,
                        previous["plant"],
                    )
                )
                frame["plant"].update(
                    comparison(
                        g,
                        "plant",
                        "birth_vs_source_mix",
                        current["plant"],
                        mixture,
                    )
                )

        plant_ledger = plants.at(g)
        if g < committed:
            mask = np.isin(
                state["plant_ids"],
                plant_ledger.loc[plant_ledger.survived.eq(True), "plant_id"],
            )
            survivors = composition(
                state["plant_genotypes"][mask],
                state["plant_chemical_traits"][mask],
                state["plant_species"][mask],
                slots["plant"],
                num_alleles,
            )
            emit(g, "plant", "survived", survivors)
            frame["plant"].update(
                comparison(g, "plant", "survivor_vs_start", survivors, current["plant"])
            )
            frame["plant"].update(
                N_survived=survivors["all"][0],
                plant_survival=divide(survivors["all"][0], current["plant"]["all"][0]),
                defoliation=plant_ledger.defoliation.mean(),
                intake_total=plant_ledger.X.sum(),
                intake_per_plant=divide(plant_ledger.X.sum(), len(plant_ledger)),
            )
            if g in networks.groups:
                host = (
                    networks.get_group(g)
                    .groupby("plant_species")[
                        [
                            "N_accept",
                            "Q_actual",
                            "successful_recruits",
                        ]
                    ]
                    .sum()
                )
                available = pd.Series(
                    np.bincount(state["plant_species"], minlength=len(slots["plant"])),
                    index=[slot_name("plant", s) for s in slots["plant"]],
                )
                host = host.reindex(available.index, fill_value=0).assign(N_plant=available)
                accepts = int(host.N_accept.sum())
                egg_total = pop.loc[
                    pop.generation.eq(g) & pop.kind.eq("insect"), "N_potential_eggs"
                ].sum()
                frame["insect"].update(
                    eggs=egg_total,
                    acceptance_rate=divide(accepts, egg_total),
                    host_use_tv=(host.N_accept / accepts - available / available.sum()).abs().sum()
                    / 2
                    if accepts and available.sum()
                    else np.nan,
                )
                host_out.extend(
                    dict(**base, generation=g, plant_species=slot, **values)
                    for slot, values in host.to_dict("index").items()
                )
        for kind, population in frame.items():
            rows.append(dict(**base, generation=g, kind=kind, **population))
        previous = current

    # Absorbing extinction is known after the last biological snapshot. Extend only known zeros.
    if status["status"] == "all_species_extinct":
        for g, kind in product(range(committed + 1, horizon + 1), TRAITS):
            rows.append(
                dict(
                    **base,
                    generation=g,
                    kind=kind,
                    N_start=0,
                    N_birth=0,
                    N_recruit=0,
                    N_distinct_start=0,
                    N_distinct_birth=0,
                    labels_present=0 if kind == "plant" else np.nan,
                    intake_total=0 if kind == "plant" else np.nan,
                    actual_intake=0 if kind == "insect" else np.nan,
                )
            )
            labels_out.extend(
                dict(
                    **base,
                    generation=g,
                    kind=kind,
                    scope=slot_name(kind, slot),
                    comparison="start_abundance",
                    N_start=0,
                    share=np.nan,
                )
                for slot in slots[kind]
            )
    return pd.DataFrame(rows), labels_out, host_out, status


def local_audit_pass(path):
    checks = path.parents[2] / "audits" / "development_checks.csv"
    if not checks.is_file():
        return False
    frame = pd.read_csv(checks, dtype={"case": str})
    selected = frame.loc[frame.case.eq(path.parent.name) & frame.replicate.eq(int(path.name[3:]))]
    columns = ["genetic_audit", "contribution_audit", "genetic_feedback_audit"]
    return len(selected) == 1 and selected[columns].eq(True).all(axis=None)


def endpoint_metrics(frame, horizon, case, seed):
    lines = []
    window = int(np.ceil(horizon / 5))
    for kind in TRAITS:
        applicable = kind == "plant" or case not in {"E5", "E6"}
        source = frame.loc[frame.kind.eq(kind)].set_index("generation") if len(frame) else frame
        if applicable and len(source):
            n = source.N_start
            extinction = n.index[n.eq(0)]
            first = int(extinction[0]) if len(extinction) else np.nan
            extant = int(n[horizon] > 0) if horizon in n else 0 if len(extinction) else np.nan
            survival_time = (
                min(first, horizon) if len(extinction) else horizon if horizon in n else np.nan
            )
            for metric, value in (
                ("extant", extant),
                ("first_extinction", first),
                ("restricted_survival_time", survival_time),
            ):
                lines.append(
                    dict(
                        case=case,
                        seed=seed,
                        kind=kind,
                        window="horizon",
                        metric=metric,
                        value=value,
                        n_observed=int(pd.notna(value)),
                    )
                )
            for metric in source.select_dtypes(include="number").columns.difference(["seed"]):
                before_birth = "survivor_vs_" in metric or metric in {
                    "N_survived",
                    "plant_survival",
                    "defoliation",
                    "intake_total",
                    "intake_per_plant",
                    "eggs",
                    "acceptance_rate",
                    "host_use_tv",
                }
                final = horizon - int(before_birth)
                for label, available in (
                    ("terminal", source.loc[source.index == final, metric]),
                    (
                        "last20",
                        source.loc[
                            source.index.to_series().between(final - window + 1, final), metric
                        ],
                    ),
                    (
                        "all",
                        source.loc[
                            source.index.to_series().between(0 if before_birth else 1, final),
                            metric,
                        ],
                    ),
                ):
                    # Exactly observed final state for terminal, and fixed fully covered windows for means.
                    expected = (
                        1 if label == "terminal" else window if label == "last20" else horizon
                    )
                    value = available.mean() if len(available) == expected else np.nan
                    lines.append(
                        dict(
                            case=case,
                            seed=seed,
                            kind=kind,
                            window=label,
                            metric=metric,
                            value=value,
                            n_observed=int(available.notna().sum()),
                        )
                    )
                for checkpoint in sorted({5, 19, 30, 60, horizon} & set(range(1, horizon + 1))):
                    observed = source.get(metric, pd.Series(dtype=float)).get(
                        checkpoint - int(before_birth), np.nan
                    )
                    lines.append(
                        dict(
                            case=case,
                            seed=seed,
                            kind=kind,
                            window=f"g{checkpoint}",
                            metric=metric,
                            value=observed,
                            n_observed=int(pd.notna(observed)),
                        )
                    )

    if len(frame) and case not in {"E5", "E6"}:
        at_h = frame.loc[frame.generation.eq(horizon)].set_index("kind").N_start
        extinct_ever = frame.loc[frame.N_start.eq(0), "generation"]
        first = int(extinct_ever.min()) if len(extinct_ever) else np.nan
        values = {
            "extant": int(at_h.gt(0).all())
            if len(at_h) == 2
            else 0
            if len(extinct_ever)
            else np.nan,
            "first_extinction": first,
            "restricted_survival_time": min(first, horizon)
            if len(extinct_ever)
            else horizon
            if len(at_h) == 2
            else np.nan,
        }
        lines.extend(
            dict(
                case=case,
                seed=seed,
                kind="both",
                window="horizon",
                metric=metric,
                value=value,
                n_observed=int(pd.notna(value)),
            )
            for metric, value in values.items()
        )
    return lines


def distributions(values, keys):
    return (
        values.groupby(keys, dropna=False)
        .value.agg(
            n="count",
            mean="mean",
            median="median",
            min="min",
            max="max",
            q25=lambda v: v.quantile(0.25),
            q75=lambda v: v.quantile(0.75),
        )
        .reset_index()
    )


def comparisons(endpoints):
    rng = np.random.default_rng(2026122502)
    effects = []
    for (kind, window, metric), frame in endpoints.groupby(["kind", "window", "metric"]):
        values = frame.pivot(index="seed", columns="case", values="value")
        for contrast, weights in CONTRASTS.items():
            if not set(weights) <= set(values.columns):
                continue
            selected = values[list(weights)]
            complete = selected.dropna()
            observed = complete.to_numpy() @ list(weights.values())
            n = len(observed)
            if n >= 2:
                resampled = rng.choice(observed, size=(10_000, n)).mean(axis=1)
                lo, hi = np.quantile(resampled, [0.025, 0.975])
            else:
                lo = hi = np.nan
            effects.append(
                dict(
                    kind=kind,
                    window=window,
                    metric=metric,
                    contrast=contrast,
                    n_common_seed=n,
                    n_each=";".join(f"{k}:{selected[k].count()}" for k in weights),
                    effect=observed.mean() if n else np.nan,
                    ci95_low=lo,
                    ci95_high=hi,
                )
            )
    return pd.DataFrame(
        effects,
        columns=[
            "kind",
            "window",
            "metric",
            "contrast",
            "n_common_seed",
            "n_each",
            "effect",
            "ci95_low",
            "ci95_high",
        ],
    )


def analyze(
    run_root, output, horizon, seeds, audit_index=None, run_manifest=None, *, skip_frequencies=False
):
    output.mkdir(parents=True, exist_ok=False)
    dependencies = [
        Path(__file__),
        Path(__file__).with_name("analysis_plan.md"),
        run_manifest,
        audit_index,
    ]
    inputs = {file: file.read_bytes() for file in dependencies if file is not None}
    paths = {}
    manifest = {}
    if run_manifest is None:
        for file in run_root.glob("**/data/E*/rep*/metadata.json"):
            meta = read_json(file)
            key = meta["config"]["genetic_feedback"]["protocol_id"], int(meta["config"]["seed"])
            if key in paths:
                raise ValueError(f"multiple run folders for {key}")
            paths[key] = file.parent
    else:
        for row in pd.read_csv(BytesIO(inputs[run_manifest])).itertuples():
            key = row.case, int(row.seed)
            if key in manifest:
                raise ValueError(f"multiple final manifest rows for {key}")
            manifest[key] = row
            if pd.notna(row.path):
                folder = run_root / row.path / "data" / row.case / "rep01"
                if (folder / "metadata.json").is_file():
                    meta = read_json(folder / "metadata.json")
                    cfg = meta["config"]
                    assert (cfg["genetic_feedback"]["protocol_id"], cfg["seed"]) == key
                    paths[key] = folder
    indexed = {}
    if audit_index is not None:
        for row in pd.read_csv(BytesIO(inputs[audit_index])).itertuples():
            key = row.case, int(row.seed)
            if run_manifest is not None and int(row.attempt) != int(manifest[key].attempt):
                continue
            if key in paths and Path(row.attempt_path).resolve() != paths[key].parents[2].resolve():
                raise ValueError(f"audited folder does not match the active attempt {key}")
            if key in indexed:
                raise ValueError(f"duplicate audit row for the active attempt {key}")
            indexed[key] = row.audit_status == "passed" and row.prefix_status == "passed"
    states, data, labels, hosts, endpoints = [], [], [], [], []
    with (
        gzip.open(
            output / "cohort_allele_frequencies.csv.gz", "wt", encoding="utf-8", newline=""
        ) as freq,
        gzip.open(
            output / "cohort_trait_means.csv.gz", "wt", encoding="utf-8", newline=""
        ) as trait,
    ):
        f, t = csv.writer(freq), csv.writer(trait)
        f.writerow(
            [
                "case",
                "seed",
                "generation",
                "kind",
                "scope",
                "stage",
                "N",
                "locus_id",
                "allele_id",
                "frequency",
            ]
        )
        t.writerow(
            [
                "case",
                "seed",
                "generation",
                "kind",
                "scope",
                "stage",
                "N",
                "N_distinct",
                "trait",
                "mean",
            ]
        )
        for key in product(CASES, seeds):
            case, seed = key
            path = paths.get(key)
            status = read_json(path / "status.json") if path else {}
            record = manifest.get(key)
            audited = bool(path) and (
                indexed.get(key, False) if audit_index is not None else local_audit_pass(path)
            )
            states.append(
                dict(
                    case=case,
                    seed=seed,
                    status=status.get("status", "not_started"),
                    last_reported_generation=status.get("generation"),
                    audit_pass=audited,
                    execution_state=getattr(record, "state", None),
                    attempt=getattr(record, "attempt", None),
                    message=status.get("message"),
                    run_path=str(path) if path else None,
                    metadata_sha256=hashlib.sha256(
                        (path / "metadata.json").read_bytes()
                    ).hexdigest()
                    if path
                    else None,
                )
            )
            if audited:
                print(f"READ {case} {seed}", flush=True)
                frame, label, host, _ = summarize_run(
                    path, horizon, None if skip_frequencies else f, t
                )
                if len(frame):
                    data.append(frame)
                labels.extend(label)
                hosts.extend(host)
                endpoints.extend(endpoint_metrics(frame, horizon, case, seed))
    pd.DataFrame(states).to_csv(output / "run_status.csv", index=False)
    if not data:
        raise ValueError("no audited snapshots available")
    trajectories = pd.concat(data, ignore_index=True)
    trajectories.to_csv(output / "trajectories.csv.gz", index=False)
    pd.DataFrame(labels).to_csv(output / "slot_diagnostics.csv.gz", index=False)
    pd.DataFrame(hosts).to_csv(output / "host_label_network.csv.gz", index=False)
    values = pd.DataFrame(endpoints)
    values.to_csv(output / "replicate_endpoints.csv", index=False)
    distributions(values, ["case", "kind", "window", "metric"]).to_csv(
        output / "treatment_summary.csv",
        index=False,
    )
    comparisons(values).to_csv(output / "contrasts.csv", index=False)
    pd.DataFrame(
        {
            "kind": list(TRAITS),
            "planned_seeds": len(seeds),
            "horizon": horizon,
        }
    ).to_csv(output / "design.csv", index=False)
    provenance = {
        "horizon": horizon,
        "seeds": list(seeds),
        "run_root": str(run_root.resolve()),
        "inputs_sha256": {
            str(file.resolve()): hashlib.sha256(data).hexdigest() for file, data in inputs.items()
        },
        "numpy": np.__version__,
        "pandas": pd.__version__,
    }
    (output / "analysis_provenance.json").write_text(
        json.dumps(provenance, indent=2) + "\n",
        encoding="utf-8",
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("run_root", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--horizon", type=int, required=True)
    parser.add_argument("--seeds", type=int, nargs="+", default=range(20261102, 20261106))
    parser.add_argument("--audit-index", type=Path)
    parser.add_argument("--run-manifest", type=Path)
    parser.add_argument("--skip-frequencies", action="store_true")
    args = parser.parse_args()
    analyze(
        args.run_root,
        args.output,
        args.horizon,
        args.seeds,
        args.audit_index,
        args.run_manifest,
        skip_frequencies=args.skip_frequencies,
    )
