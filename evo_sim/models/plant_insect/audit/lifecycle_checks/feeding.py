"""Independent feeding checks; equations preserved from v0.1.13 audit."""

import numpy as np


def module_profiles(values, c):
    """Independent saved-data reconstruction, deliberately separate from runtime kernels."""
    f = c.functional_modules
    z = np.asarray(f["chemical_features"])
    processing = np.exp(-0.5 * ((values[:, 2:4, None] - z) / f["processing_width"]) ** 2)
    processing /= f["processing_idle"] + processing.sum(axis=2, keepdims=True)
    I = np.sum(values[:, :2, None] * processing, axis=1)
    sensing = np.exp(-0.5 * ((values[:, 6:8, None] - z) / f["sensory_width"]) ** 2)
    return I, np.sum(values[:, 4:6, None] * sensing, axis=1)


def module_scores(V, x, c):
    f = c.functional_modules
    if c.olfaction_mode == "neutral":
        return np.full(len(V), c.b)
    affinity = np.exp(
        -0.5 * ((x[6:8, None] - np.asarray(f["chemical_features"])) / f["sensory_width"]) ** 2
    )
    activation = V @ affinity.T
    return c.b + (activation / (f["sensory_half"] + activation)) @ (
        x[4:6] * np.asarray(f["sensory_valence"])
    )


def module_choice(V, x, c, forced=False):
    scores = module_scores(V, x, c)
    if forced or c.choice_mode == "forced":
        logits = (scores - scores.max()) * c.tau
        mass = np.exp(logits)
        return np.append(mass / mass.sum(), 0.0)
    logits = (
        np.append(scores, c.outside_utility / c.tau)
        if c.tau >= 1
        else np.append(scores * c.tau if c.tau else np.zeros(len(scores)), c.outside_utility)
    )
    logits = (logits - logits.max()) * (c.tau if c.tau >= 1 else 1)
    mass = np.exp(logits)
    probability = mass / mass.sum()
    return probability / probability.sum()


def contact_probability(PSM, traits, c):
    """Independently reconstruct the post-contact Bernoulli probability."""
    utility = c.contact_response["intercept"] + c.contact_response["slope"] * (
        np.asarray(PSM) @ (2 * traits[8:10] - 1)
    )
    return np.exp(-np.logaddexp(0, -utility))


def dose_response(exposure, midpoint, slope):
    with np.errstate(divide="ignore", over="ignore"):
        z = slope * (np.log(exposure) - np.log(midpoint))
    tail = np.exp(-np.abs(z))
    return np.where(z >= 0, 1.0, tail) / (1.0 + tail)


def reconstructed_demand(PSM, maximum, c):
    response = c.chemical_processing.get("feeding_response")
    if response is None:
        return maximum
    fit = response["antifeedant"]
    axis = int(fit["axis"] == "PSM2")
    return maximum * dose_response(PSM[..., axis], fit["ec50"], -fit["slope"])


def chemical_outcomes(PSM, processing, intake, maximum, c):
    """Independently reconstruct dose, processing, hazards and nutritional survival."""
    spec = c.chemical_processing
    dose = np.asarray(intake)[..., None] * PSM * np.asarray(spec["dose_scale"])
    capacity = processing * np.asarray(spec["processing_scale"])
    processed = np.minimum(dose, capacity)
    residual = dose - processed
    g = np.asarray(intake) / maximum
    response = spec.get("feeding_response")
    if response is None:
        nutrition = np.zeros_like(g)
        np.power(g, spec["nutrition_exponent"], out=nutrition, where=g > 0)
    else:
        fit = response["recruitment"]
        nutrition = fit["upper"] * dose_response(g, fit["midpoint"], fit["slope"])
    toxicity = np.exp(-(residual * np.asarray(spec["toxicity_weights"])).sum(axis=-1))
    antinutrition = np.exp(-(dose * np.asarray(spec["antinutrition_weights"])).sum(axis=-1))
    return dict(
        dose=dose,
        processing_capacity=capacity,
        processed=processed,
        residual=residual,
        antinutrient=dose,
        nutrition_survival=nutrition,
        toxicity_survival=toxicity,
        antinutrition_survival=antinutrition,
        survival_probability=nutrition * toxicity * antinutrition,
    )
