"""Paired probes using a89dcb8's actual allele catalog and unchanged coefficients.

Separating event uniforms are selected from analytical probabilities, then held
fixed between branches. They demonstrate a causal path, not its typical size.
"""

import copy
import hashlib
import json
from types import SimpleNamespace

import numpy as np

from evo_sim.models.plant_insect import Config
from evo_sim.models.plant_insect.biology.agents import InsectPopulation, PlantPopulation
from evo_sim.models.plant_insect.biology.genetics.qtl import GeneticState
from evo_sim.models.plant_insect.biology.insects.feeding import (
    allocate_resources,
    chemical_survival,
)
from evo_sim.models.plant_insect.biology.insects.host_selection import (
    contact_acceptance,
)
from evo_sim.models.plant_insect.biology.insects.sensory import choice_probabilities
from evo_sim.models.plant_insect.biology.plants.defense import fecundity
from evo_sim.models.plant_insect.biology.plants.demography import plant_resource_update
from evo_sim.models.plant_insect.biology.spatial import establish_propagules
from evo_sim.models.plant_insect.biology.traits import maternal_fecundity, scores
from evo_sim.models.plant_insect.config.schema import config_payload
from evo_sim.models.plant_insect.records.contributions import contributions
from evo_sim.models.plant_insect.simulation.stages.adult_reproduction import sample_parents
from tests.support import base_runner


def catalog_pair(kind, axis):
    """Change one mother's homozygous QTL only; keep the default mutation kernel."""
    c = Config(**dict(copy.deepcopy(base_runner().config["parameters"]), generations=0))
    c.validate()
    genetic = GeneticState(c)
    low = np.empty((3, 2, len(genetic.loci[kind])), dtype=int)
    for l, locus in enumerate(genetic.loci[kind]):
        low[:, :, l] = next(a.allele_id for a in genetic.alleles if a.locus_id == locus["locus_id"])
    l = next(i for i, locus in enumerate(genetic.loci[kind]) if locus["targets"] == [axis])
    options = [a for a in genetic.alleles if a.locus_id == genetic.loci[kind][l]["locus_id"]]
    high = low.copy()
    high[0, :, l] = options[1].allele_id
    values = [genetic.phenotype(g, kind)[0] for g in (low, high)]
    key = "plant_chemical_traits" if kind == "plant" else "insect_module_traits"
    traits = np.array([v[key][0] for v in values])
    np.testing.assert_array_equal(np.delete(traits[0], axis), np.delete(traits[1], axis))
    expected = (
        2
        * c.genetics["phenotype_map"]["effect_scale"]
        * (options[1].effect[axis] - options[0].effect[axis])
    )
    np.testing.assert_allclose(traits[1, axis] - traits[0, axis], expected)
    assert traits[1, axis] > traits[0, axis]
    return dict(
        c=c,
        genetic=genetic,
        genomes=[low, high],
        values=values,
        kind=kind,
        axis=axis,
        locus=l,
        options=[a.allele_id for a in options],
        traits=traits,
        parameter_hash=hashlib.sha256(
            json.dumps(config_payload(c), sort_keys=True).encode()
        ).hexdigest(),
    )


def family(pair, branch, mothers, survived):
    """Transmit actual copies through SLiM, keeping birth and recruitment separate."""
    genetic = copy.deepcopy(pair["genetic"])
    mothers = np.asarray(mothers, int)
    fathers = np.full(len(mothers), 2, int)
    values, _, _, _, _ = genetic.fertilize(
        pair["genomes"][branch],
        np.zeros(3, int),
        np.arange(3),
        mothers,
        fathers,
        pair["kind"],
        3,
        1,
    )
    rows = [{}, {}, {}]
    survived = np.asarray(survived, bool)
    contributions(rows, mothers, fathers, survived)
    focal = [
        r
        for r in genetic.transmissions
        if r["locus_id"] == genetic.loci[pair["kind"]][pair["locus"]]["locus_id"]
    ]
    inherited = np.array([r["inherited_allele_id"] for r in focal], int).reshape(-1, 2)
    child = values[pair["kind"] + "_genotypes"][:, :, pair["locus"]]
    candidate = pair["options"][1]
    retained = (
        pair["genomes"][branch][:, :, pair["locus"]]
        if pair["kind"] == "plant"
        else np.empty((0, 2), int)
    )
    next_copies = np.concatenate((retained, child[survived]))
    assert sum(r["realized_genetic_contribution"] for r in rows) == len(mothers)
    assert sum(r["realized_recruitment_contribution"] for r in rows) == int(survived.sum())
    return values, dict(
        maternal_births=rows[0]["offspring_count_as_mother"],
        maternal_recruits=rows[0]["recruited_count_as_mother"],
        target_birth_contribution=rows[0]["realized_genetic_contribution"],
        target_recruitment_contribution=rows[0]["realized_recruitment_contribution"],
        paternal_birth_contribution=rows[2]["realized_genetic_contribution"],
        p_gamete=float((inherited == candidate).mean()),
        p_birth=float((child == candidate).mean()),
        p_recruit=float((child[survived] == candidate).mean()) if survived.any() else None,
        p_next=float((next_copies == candidate).mean()) if len(next_copies) else None,
        N_retained=len(retained),
        N_next=len(next_copies),
        mutations=len(genetic.events),
    )


def inheritance_witness(pair):
    """Equal-sized paired crosses share meiosis and mutation draws without disabling either."""
    results = [family(pair, branch, [0], [True]) for branch in (0, 1)]
    key = "plant_chemical_traits" if pair["kind"] == "plant" else "insect_module_traits"
    child = np.array([v[key][0] for v, _ in results])
    np.testing.assert_array_equal(
        np.delete(child[0], pair["axis"]), np.delete(child[1], pair["axis"])
    )
    np.testing.assert_allclose(
        child[1, pair["axis"]] - child[0, pair["axis"]],
        (pair["traits"][1, pair["axis"]] - pair["traits"][0, pair["axis"]]) / 2,
    )
    assert [r["p_gamete"] for _, r in results] == [0, 0.5]
    return dict(
        locus=pair["genetic"].loci[pair["kind"]][pair["locus"]]["locus_id"],
        alleles=pair["options"],
        parent_trait=pair["traits"][:, pair["axis"]].tolist(),
        child_trait=child[:, pair["axis"]].tolist(),
        p_gamete=[0, 0.5],
        non_target_child_coordinates_identical=True,
        unchanged_parameter_sha256=pair["parameter_hash"],
    )


def poisson_quantile(mean, uniform):
    """Small-mean Poisson inverse CDF; a controlled draw, not a replacement model."""
    term = mass = np.exp(-mean)
    count = 0
    while uniform > mass:
        count += 1
        term *= mean / count
        mass += term
    return count


def plant_stage(pair, consumed, stock=None):
    """Separate actual damage, mortality, recovery and maternal output at default rates."""
    c = pair["c"]
    stock = np.ones(3) if stock is None else np.asarray(stock)
    result = []
    for v, x in zip(pair["values"], consumed, strict=True):
        post, h, survival, recovery = plant_resource_update(
            stock, x, np.ones(3), c.plant_demography, v["plant_chemical_traits"][:, 2]
        )
        chemical = v["plant_chemical_traits"]
        factor, cost, voc_cost = fecundity(v["D"], chemical[:, 3:5], c, chemical)
        factor *= recovery
        result.append(
            dict(
                post=post,
                h=h,
                survival=survival,
                recovery=recovery,
                F=factor,
                W=survival * factor,
                mu=c.resolved_demography()[0][0] * factor,
                psm_cost=cost,
                voc_cost=voc_cost,
            )
        )
    return result


def plant_realization(pair, stage):
    """Shared Poisson quantiles, survival uniforms and finite vacant-site establishment."""
    mu = np.array([r["mu"] for r in stage])
    u = np.empty(3)
    u[0] = np.exp(-mu[:, 0]).mean()  # separates count 0 from count 1 for the target
    u[1] = (np.exp(-mu[:, 1]).max() + ((1 + mu[:, 1]) * np.exp(-mu[:, 1])).min()) / 2
    u[2] = np.exp(-mu[:, 2]).min() / 2

    class Stream:
        def random(self, size):
            return np.zeros(size)

        def poisson(self, means):
            if not len(means):
                return np.empty(0, int)
            return np.array([poisson_quantile(m, q) for m, q in zip(means, u, strict=True)], int)

    result = []
    for branch, data in enumerate(stage):
        c = pair["c"]
        pop = PlantPopulation(
            np.arange(3), np.zeros(3, int), pair["values"][branch]["D"], cells=np.zeros((3, 2), int)
        )
        runtime = SimpleNamespace(
            c=c,
            lp=c.resolved_demography()[0],
            rng={2: {0: [Stream(), Stream()]}, 3: {0: [Stream(), Stream()]}},
        )
        counts, _, rows, _ = sample_parents(pop, "plant", data["survival"], data["F"], runtime, 0)
        mothers = np.repeat(np.arange(3), counts)
        assert counts[1] == 1 and counts[2] == 0 and counts[0] in (0, 1)
        cells = np.ones((len(mothers), 2), int)  # adjacent vacant patch; at most two proposals
        winners, _ = establish_propagules(cells, np.arange(3), c, np.random.default_rng(10))
        assert len(winners) == len(mothers)
        _, record = family(pair, branch, mothers[winners], np.ones(len(winners), bool))
        record.update(
            expected_propagules=rows[0]["expected_propagules"],
            conditional_mean=rows[0]["conditional_mu"],
            poisson_uniform=float(u[0]),
        )
        result.append(record)
    return result


def record(pair, prediction, stage, actual, assertions, effects):
    """Returned only after every test assertion passed; also used by the validation report."""
    assert (
        pair["parameter_hash"]
        == hashlib.sha256(
            json.dumps(config_payload(pair["c"]), sort_keys=True).encode()
        ).hexdigest()
    )
    return dict(
        prediction=prediction,
        inheritance=inheritance_witness(pair),
        stage=stage,
        actual=actual,
        assertions=assertions,
        effects=effects,
        passed=True,
    )


def test_catalog_psm_counterfactual():
    pair = catalog_pair("plant", 0)
    insect = catalog_pair("insect", 0)["values"][0]
    psm = np.array([v["D"][0] for v in pair["values"]])
    acceptance = contact_acceptance(
        psm, insect["insect_module_traits"][0], pair["c"].contact_response
    )
    exposure = chemical_survival(
        psm,
        np.repeat(insect["I"][[0]], 2, axis=0),
        np.ones(2),
        np.ones(2),
        pair["c"].chemical_processing,
    )
    assert acceptance[1] < acceptance[0]
    assert exposure["survival_probability"][1] < exposure["survival_probability"][0]
    stage = plant_stage(pair, [[0.5, 0, 0]] * 2)
    assert stage[1]["psm_cost"][0] > stage[0]["psm_cost"][0]
    assert stage[1]["F"][0] < stage[0]["F"][0]
    result = plant_realization(pair, stage)
    assert result[0]["maternal_births"] == 1 and result[1]["maternal_births"] == 0
    return record(
        pair,
        "More PSM raises cost and dose; with this negative G it lowers acceptance. Fixed feeding damage isolates the maternal cost path.",
        dict(
            acceptance=acceptance.tolist(),
            dose=exposure["dose"].tolist(),
            residual=exposure["residual"].tolist(),
            larval_survival=exposure["survival_probability"].tolist(),
            plant_W=[r["W"][0] for r in stage],
        ),
        result,
        [
            "only PSM1 differs",
            "contact acceptance decreases",
            "residual toxicity increases",
            "maternal output and actual contribution decrease",
        ],
        "direct cost and insect survival; contact direction conditional on G; fixed damage excludes immediate defense benefit",
    )


def test_catalog_voc_counterfactual():
    pair = catalog_pair("plant", 3)
    female = catalog_pair("insect", 0)["traits"][0]
    probabilities = [
        choice_probabilities(
            scores(v["plant_chemical_traits"][:2, 3:5], female, pair["c"]),
            pair["c"].tau,
            pair["c"].outside_utility,
            "outside",
        )
        for v in pair["values"]
    ]
    assert probabilities[1][0] > probabilities[0][0]
    uniform = (probabilities[0][0] + probabilities[1][0]) / 2
    hosts = [int(np.searchsorted(p.cumsum(), uniform)) for p in probabilities]
    assert hosts == [1, 0]
    consumed = [allocate_resources(np.array([h]), np.ones(3), np.ones(1))["X"] for h in hosts]
    stage = plant_stage(pair, consumed)
    result = plant_realization(pair, stage)
    assert stage[1]["voc_cost"][0] > stage[0]["voc_cost"][0]
    assert result[1]["maternal_births"] < result[0]["maternal_births"]
    return record(
        pair,
        "VOC1 increases approach to this plant for the fixed female; redirected feeding and VOC cost lower its maternal output in this assay.",
        dict(
            olfactory_probabilities=[p.tolist() for p in probabilities],
            choice_uniform=float(uniform),
            hosts=hosts,
            plant_W=[r["W"][0] for r in stage],
        ),
        result,
        [
            "PSM and Z unchanged",
            "same choice uniform redirects host",
            "plant load and stage fitness change",
            "established maternal contribution changes",
        ],
        "direct signal and cost; direction conditional on sensory tuning; outside option retained",
    )


def test_catalog_z_counterfactual():
    pair = catalog_pair("plant", 2)
    clean = plant_stage(pair, [[0, 0, 0]] * 2, [0.25] * 3)
    np.testing.assert_array_equal(clean[0]["recovery"], clean[1]["recovery"])
    stage = plant_stage(pair, [[0.5, 0, 0]] * 2)
    np.testing.assert_array_equal(stage[0]["survival"], stage[1]["survival"])
    assert stage[1]["recovery"][0] > stage[0]["recovery"][0]
    c = pair["c"].plant_demography
    expected = 1 - 0.5 * np.exp(
        -c["resource_recovery_rate"] - c["tolerance_recovery_rate"] * pair["traits"][:, 2] * 0.5
    )
    np.testing.assert_allclose([r["recovery"][0] for r in stage], expected)
    result = plant_realization(pair, stage)
    assert [r["maternal_births"] for r in result] == [0, 1]
    return record(
        pair,
        "Z has no extra undamaged recovery; at equal positive damage it raises recovery and maternal output, without changing mortality.",
        dict(
            undamaged_recovery=[r["recovery"][0] for r in clean],
            damaged_recovery=expected.tolist(),
            plant_W=[r["W"][0] for r in stage],
        ),
        result,
        [
            "undamaged response zero",
            "damage-dependent recovery equals analytic equation",
            "mortality identical",
            "newborn genetic contribution changes",
        ],
        "conditional direct recovery; no direct mortality effect; next-round resource feedback",
    )


def test_catalog_i_counterfactual():
    pair = catalog_pair("insect", 0)
    children = [family(pair, b, [0], [True])[0] for b in (0, 1)]
    processing = np.array([v["I"][0] for v in children])
    exposure = chemical_survival(
        np.ones((2, 2)), processing, np.ones(2), np.ones(2), pair["c"].chemical_processing
    )
    probability = exposure["survival_probability"]
    assert probability[1] > probability[0]
    uniform = probability.mean()
    alive = uniform < probability
    actual = []
    delayed = []
    for b in (0, 1):
        values, contribution = family(pair, b, [0, 1], [alive[b], True])
        np.testing.assert_allclose(values["I"][0], processing[b])
        actual.append(contribution)
        selected = np.array([alive[b], True])
        adults = InsectPopulation(
            ids=np.arange(2)[selected],
            species=np.zeros(int(selected.sum()), int),
            resistance=values["I"][selected],
            preference=values["A"][selected],
            cells=np.zeros((int(selected.sum()), 2), int),
            sex=np.array([0, 1])[selected],
        )  # Same latent sex uniforms: target daughter, background son.

        class EggStream:
            def poisson(self, means):
                return np.array([poisson_quantile(mean, 0.5) for mean in means], int)

        factor = maternal_fecundity(values["insect_module_traits"][selected], pair["c"])[0]
        runtime = SimpleNamespace(
            c=pair["c"], li=pair["c"].resolved_demography()[1], rng={3: {1: [EggStream()]}}
        )
        counts, _, _, _ = sample_parents(adults, "insect", np.ones(len(adults)), factor, runtime, 1)
        eggs = int(counts.sum())
        # A fixed next-round host and common zero acceptance uniforms isolate
        # the delayed abundance path; chemistry never changes individual demand.
        consumption = allocate_resources(np.zeros(eggs, int), [1], np.ones(eggs))["X"][0]
        _, _, plant_survival, plant_recovery = plant_resource_update(
            [1], [consumption], [1], pair["c"].plant_demography, [0.45]
        )
        delayed.append(
            dict(
                next_potential_eggs=eggs,
                next_consumption=float(consumption),
                next_plant_survival=float(plant_survival[0]),
                next_plant_recovery=float(plant_recovery[0]),
            )
        )
    assert [r["maternal_births"] for r in actual] == [1, 1]
    assert [r["maternal_recruits"] for r in actual] == [0, 1]
    assert delayed[0]["next_potential_eggs"] == 0 < delayed[1]["next_potential_eggs"]
    assert delayed[0]["next_consumption"] == 0 < delayed[1]["next_consumption"]
    assert delayed[0]["next_plant_survival"] > delayed[1]["next_plant_survival"]
    neutral = chemical_survival(
        np.zeros((2, 2)), processing, np.ones(2), np.ones(2), pair["c"].chemical_processing
    )
    np.testing.assert_array_equal(neutral["survival_probability"], [1, 1])
    allocation = allocate_resources(np.array([0, 1]), np.ones(2), np.ones(2))
    np.testing.assert_array_equal(allocation["X"], [1, 1])
    costs = [maternal_fecundity(v["insect_module_traits"], pair["c"])[0][0] for v in pair["values"]]
    assert costs[1] < costs[0]
    return record(
        pair,
        "Inherited met_E1 raises offspring I, reducing residual toxicity at fixed intake. Parent expression has a separate female egg cost.",
        dict(
            child_I=processing.tolist(),
            dose=exposure["dose"].tolist(),
            residual=exposure["residual"].tolist(),
            survival=probability.tolist(),
            survival_uniform=float(uniform),
            neutral_survival=[1, 1],
            food_demand=allocation["d"].tolist(),
            plant_consumption=allocation["X"].tolist(),
            female_F=costs,
            delayed_feedback=delayed,
        ),
        actual,
        [
            "intake and dose unchanged",
            "residual decreases",
            "birth contribution unchanged",
            "recruitment contribution changes",
            "zero-PSM viability effect absent",
            "fixed latent sex and egg uniforms transmit recruitment differences to next-round host damage",
        ],
        "conditional direct larval survival; no direct current-round damage effect; more recruits enable delayed demographic feedback",
    )


def test_catalog_olfactory_counterfactual():
    results = []
    for axis in (4, 6):
        pair = catalog_pair("insect", axis)
        volatile = np.array([[1, 0], [0, 1]])
        probabilities = [
            choice_probabilities(
                scores(volatile, t, pair["c"]), pair["c"].tau, pair["c"].outside_utility, "outside"
            )
            for t in pair["traits"]
        ]
        assert not np.allclose(probabilities[0], probabilities[1])
        uniform = (probabilities[0][0] + probabilities[1][0]) / 2
        hosts = [int(np.searchsorted(p.cumsum(), uniform)) for p in probabilities]
        assert set(hosts) == {0, 1}
        child_I = family(pair, 0, [0], [True])[0]["I"]
        performance = chemical_survival(
            [[0.3, 0.5], [0.35, 0.5]],
            np.repeat(child_I, 2, axis=0),
            np.ones(2),
            np.ones(2),
            pair["c"].chemical_processing,
        )["survival_probability"]
        survival_uniform = performance.mean()
        actual = []
        for b, h in enumerate(hosts):
            values, contribution = family(
                pair, b, [0, 1], [survival_uniform < performance[h], True]
            )
            np.testing.assert_allclose(values["I"][0], child_I[0])
            actual.append(contribution)
        assert actual[0]["maternal_recruits"] != actual[1]["maternal_recruits"]
        factors = [
            maternal_fecundity(v["insect_module_traits"], pair["c"])[0][0] for v in pair["values"]
        ]
        assert factors[1] < factors[0] if axis == 4 else factors[1] == factors[0]
        neutral = [scores(np.zeros((2, 2)), t, pair["c"]) for t in pair["traits"]]
        np.testing.assert_array_equal(neutral[0], neutral[1])
        results.append(
            record(
                pair,
                "At fixed VOC and contact response, sensory variation changes host probabilities and offspring recruitment; expression also costs eggs, tuning alone does not.",
                dict(
                    olfactory_probabilities=[p.tolist() for p in probabilities],
                    hosts=hosts,
                    choice_uniform=float(uniform),
                    host_survival=performance.tolist(),
                    survival_uniform=float(survival_uniform),
                    female_F=factors,
                ),
                actual,
                [
                    "PSM, G and I fixed",
                    "same event uniforms",
                    "recruitment contribution changes",
                    "zero-VOC sensory effect absent",
                ],
                "direct female behavior; conditional on VOC/performance; expression cost separate from tuning",
            )
        )
    return dict(subcases=results, passed=True)


def test_catalog_g_counterfactual():
    pair = catalog_pair("insect", 8)
    psm = np.array([[0.3, 0.5]])
    probability = np.array(
        [contact_acceptance(psm, t, pair["c"].contact_response)[0] for t in pair["traits"]]
    )
    uniform = probability.mean()
    accepted = uniform < probability
    assert accepted.tolist() == [False, True]
    actual = [
        family(pair, b, ([0] if accepted[b] else []) + [1], [True] * (1 + int(accepted[b])))[1]
        for b in (0, 1)
    ]
    assert [r["maternal_births"] for r in actual] == [0, 1]
    factors = [
        maternal_fecundity(v["insect_module_traits"], pair["c"])[0][0] for v in pair["values"]
    ]
    assert factors[0] == factors[1]
    neutral = [
        contact_acceptance([[0, 0.5]], t, pair["c"].contact_response)[0] for t in pair["traits"]
    ]
    assert neutral[0] == neutral[1]
    return record(
        pair,
        "G1 changes female contact acceptance and successful egg output, with no expression cost or larval feeding effect.",
        dict(
            acceptance=probability.tolist(),
            contact_uniform=float(uniform),
            female_F=factors,
            zero_PSM1_acceptance=neutral,
        ),
        actual,
        [
            "olfaction and I fixed",
            "accepted eggs and actual birth contribution change",
            "zero relevant PSM gives no G1 effect",
        ],
        "direct female acceptance; sex-limited expression, inherited by both sexes; no direct larval G effect",
    )


def test_catalog_z_capacity_trigger_has_zero_small_consumption_limit():
    pair = catalog_pair("plant", 2)
    rows = []
    previous_gain = None
    for epsilon in (1e-3, 1e-6, 1e-9):
        damaged = plant_stage(pair, [[epsilon, 0, 0]] * 2, [epsilon, 1, 1])
        clean = plant_stage(pair, [[0, 0, 0]] * 2, [epsilon, 1, 1])
        for branch, z in enumerate(pair["traits"][:, 2]):
            data, control = damaged[branch], clean[branch]
            np.testing.assert_allclose(data["h"][0], 1)
            expected = 1 - np.exp(
                -pair["c"].plant_demography["resource_recovery_rate"]
                - pair["c"].plant_demography["tolerance_recovery_rate"] * z * epsilon
            )
            np.testing.assert_allclose(data["recovery"][0], expected)
            baseline = 1 - np.exp(-pair["c"].plant_demography["resource_recovery_rate"])
            gain = data["recovery"][0] - baseline
            bound = (
                np.exp(-pair["c"].plant_demography["resource_recovery_rate"])
                * pair["c"].plant_demography["tolerance_recovery_rate"]
                * z
                * epsilon
            )
            assert 0 < gain <= bound + 1e-16 and data["recovery"][0] <= 1
            np.testing.assert_allclose(
                data["survival"][0],
                np.exp(
                    -pair["c"].plant_demography["background_mortality_rate"]
                    - pair["c"].plant_demography["defoliation_mortality_rate"]
                ),
            )
            rows.append(
                dict(
                    Z=float(z),
                    stock=epsilon,
                    consumed=epsilon,
                    H=1,
                    damaged_recovery=float(data["recovery"][0]),
                    undamaged_recovery=float(control["recovery"][0]),
                    Z_gain=float(gain),
                    Z_gain_bound=float(bound),
                    consumed_capacity_fraction=epsilon,
                    damaged_W=float(data["W"][0]),
                    undamaged_W=float(control["W"][0]),
                )
            )
        gains = np.array([r["Z_gain"] for r in rows[-2:]])
        if previous_gain is not None:
            assert (gains < previous_gain / 100).all()
        previous_gain = gains
    return dict(
        prediction="At fixed K=1, as R=X tends to zero, mortality H stays 1 but the capacity-scaled trigger and extra Z recovery both tend to zero.",
        actual=rows,
        inheritance=inheritance_witness(pair),
        assertions=[
            "actual absolute loss tends to zero",
            "relative damage stays 1",
            "Z recovery gain tends to zero and obeys its linear-in-X bound",
            "relative damage mortality remains unchanged",
            "resource never exceeds K",
        ],
        effects="corrected small-consumption limit; no added cap on compensation; all coefficients unchanged",
        passed=True,
    )


def test_catalog_reciprocal_selection_gradients():
    """Opponent variation changes relative stage fitness, not merely mean abundance."""
    plant = catalog_pair("plant", 0)
    insect = catalog_pair("insect", 0)
    contact = catalog_pair("insect", 8)
    c = plant["c"]
    psm = np.array([v["D"][0] for v in plant["values"]])
    response = np.array([v["I"][0] for v in insect["values"]])
    survival = np.array(
        [
            chemical_survival(
                np.repeat(d[None, :], 2, axis=0),
                response,
                np.ones(2),
                np.ones(2),
                c.chemical_processing,
            )["survival_probability"]
            for d in psm
        ]
    )
    advantage = survival[:, 1] / survival[:, 0]
    assert advantage[1] > advantage[0]
    # A single egg sees two plants differing only in PSM1. Enumerate approach,
    # contact rejection and one possible retry; outside exits leave both unbitten.
    plants = plant["values"][1]
    volatile = plants["plant_chemical_traits"][:2, 3:5]
    outcomes = []
    for host in (0, 1, -1):
        consumption = allocate_resources(np.array([host]), np.ones(3), np.ones(1))["X"]
        outcomes.append(plant_stage(plant, [consumption, consumption])[1])
    loads, fitness = [], []
    for female in contact["traits"]:
        q = choice_probabilities(scores(volatile, female, c), c.tau, c.outside_utility, "outside")
        acceptance = contact_acceptance(plants["D"][:2], female, c.contact_response)
        retry = np.array(
            [
                choice_probabilities(
                    scores(volatile[[i]], female, c), c.tau, c.outside_utility, "outside"
                )[0]
                for i in (0, 1)
            ]
        )
        p0 = acceptance[0] * (q[0] + q[1] * (1 - acceptance[1]) * retry[0])
        p1 = acceptance[1] * (q[1] + q[0] * (1 - acceptance[0]) * retry[1])
        weights = np.array([p0, p1, 1 - p0 - p1])
        assert (weights >= 0).all() and np.isclose(weights.sum(), 1)
        expected = weights @ np.array([outcome["W"][:2] for outcome in outcomes])
        loads.append([float(p0), float(p1)])
        fitness.append(expected.tolist())
    ratio = np.array(fitness)[:, 0] / np.array(fitness)[:, 1]
    assert not np.isclose(ratio[0], ratio[1], rtol=0, atol=1e-8)
    assert ratio[1] < ratio[0]  # Neutral G1 removes the higher-PSM avoidance benefit.
    return dict(
        prediction="Higher plant PSM increases the relative larval survival benefit of I; insect G changes the relative stage fitness of high- versus low-PSM plants.",
        actual=dict(
            larval_survival=survival.tolist(),
            high_I_relative_survival=advantage.tolist(),
            plant_attack_probabilities=loads,
            expected_plant_W=fitness,
            high_PSM_relative_plant_W=ratio.tolist(),
        ),
        assertions=[
            "PSM-by-I relative survival interaction",
            "G-by-PSM relative plant fitness interaction",
            "all non-target conditions fixed",
        ],
        effects="bidirectional conditional stage-selection gradients; no inference of realized long-term reciprocal adaptation",
        passed=True,
    )
