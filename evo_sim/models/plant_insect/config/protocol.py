"""Fixed lifecycle and compatibility fields for the plant–insect protocol."""

from evo_sim.core.config import merge_config

from .schema import DEMOGRAPHY

PIPELINE = {
    "simulation_metadata": {"device": "cpu", "calibration": False, "num_substeps_per_step": 1},
    "state": {
        "initialization_function": {"generator": "initialize_community"},
        "agents": {
            "plants": {
                "properties": [
                    "ids",
                    "species",
                    "defense",
                    "voc_trait",
                    "chemical_traits",
                    "cells",
                    "genotypes",
                    "resource",
                    "microsite",
                ]
            },
            "insects": {
                "properties": [
                    "ids",
                    "species",
                    "resistance",
                    "preference",
                    "sex",
                    "cells",
                    "genotypes",
                    "birth_host_id",
                    "birth_host_species",
                    "adult_cohort",
                ]
            },
        },
    },
    "substeps": {
        "0": {
            "name": "resource_coupled_plants_larval_recruitment",
            "active_agents": [],
            "transition": {
                "advance": {
                    "generator": "advance_generation",
                    "input_variables": {
                        "runtime": "environment/runtime",
                        "agents": "agents",
                        "terminated": "terminated",
                    },
                    "output_variables": ["agents", "terminated"],
                    "arguments": {"fixed": {}},
                }
            },
        }
    },
}

FIXED_PARAMETERS = {
    "insect_pop": None,
    "n": 2,
    "record_every": 1,
    "sI0": 0.0,
    "mapping": "independent_psm_voc",
    "B": None,
    "weights": [0.5, 0.5],
    "sigma": 0.2,
    "unmatched_insect_fitness": 0.0,
    "rho_voc": None,
    "voc_bounds": None,
    "insect_life_history": "adult_oviposition_larval_feeding",
    "resource_unit": "normalized_edible_dry_biomass",
    "demand_unit": "normalized_edible_dry_biomass",
    "feeding_window": "one_generation_larval_feeding",
    "demand_window": "one_generation_larval_feeding",
    "life_history": "nonoverlapping_plants_larval_insects",
    "illustrative_only": True,
    "demography": DEMOGRAPHY,
    "parameter_provenance": {
        "resources": {"kind": "theoretical_placeholder"},
        "inherited_ecology": {"kind": "theoretical_placeholder"},
        "plant_demography": {"kind": "theoretical_placeholder"},
    },
    "spatial": {"boundary": "periodic"},
    "genetics": {
        "mode": "sexual_qtl",
        "schema_version": "slim-qtl-6",
        "ploidy": 2,
        "inheritance": "biparental_meiosis",
        "provenance": {
            "mapping": {"source_kind": "theoretical_placeholder"},
            "mutation": {"source_kind": "theoretical_placeholder"},
            "founders": {"source_kind": "theoretical_placeholder"},
            "limits": {"source_kind": "implementation_choice"},
            "genome_map": {"source_kind": "theoretical_placeholder"},
        },
        "recombination_model": "slim_haldane_marker_map",
    },
    "sexual_reproduction": {
        "insect_mating_system": "dioecious",
        "father_sampling": "uniform_with_replacement",
        "provenance": {"source_kind": "theoretical_placeholder"},
    },
    "chemical_processing": {"provenance": {"kind": "theoretical_placeholder"}},
    "contact_response": {"provenance": {"kind": "theoretical_placeholder"}},
}


def materialize(config):
    """Keep the established runtime and audit payload while exposing only controls in YAML."""
    config = merge_config(PIPELINE, config)
    config["parameters"] = merge_config(FIXED_PARAMETERS, config["parameters"])
    return config
