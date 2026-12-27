"""Plant reproduction stage; preserve v0.1.13 draw and execution order."""

from dataclasses import dataclass

import numpy as np

from evo_sim.models.plant_insect.biology.agents import CommunityState
from evo_sim.models.plant_insect.records.contributions import contributions
from evo_sim.models.plant_insect.simulation.genetic_feedback import offspring_genotypes

from .adult_reproduction import draw_fathers
from .larval_development import LarvalDevelopment
from .offspring_genetics import OffspringGenetics
from .plant_dynamics import PlantDynamics


@dataclass
class PlantReproduction:
    """Values produced by this stage, before transition commit."""

    pmothers: np.ndarray
    pfathers: np.ndarray
    pvalues: dict
    pids: np.ndarray
    precords: list[dict]
    next_p: int
    pcells: np.ndarray
    feedback_ledger: list[dict]


def reproduce_plants(
    runtime,
    current: CommunityState,
    t: int,
    *,
    offspring: OffspringGenetics,
    larvae: LarvalDevelopment,
    plant_update: PlantDynamics,
) -> PlantReproduction:
    """Inherit all density-regulated offspring; start their next-generation stock at K."""
    pl = current.plants.species
    plants = current.plants
    pmothers = plant_update.propagule_mothers
    pfathers = draw_fathers(plants, pmothers, plant_update.pcandidates, runtime, 0)
    runtime.stage = "plant_meiosis_mutation"
    pvalues, child_pl, pids, precords, next_p, ledger = offspring_genotypes(
        runtime,
        offspring.genetic,
        plants.genotypes,
        pl,
        plants.ids,
        pmothers,
        pfathers,
        "plant",
        runtime.next_ids[0],
        t + 1,
    )
    pcells = plant_update.proposal_cells
    pvalues.update(
        plant_species=child_pl,
        plant_ids=pids,
        plant_cells=pcells,
        plant_resource=larvae.maximum[pmothers].copy(),
    )
    contributions(
        plant_update.prows,
        pmothers,
        pfathers,
        np.ones(len(pids), bool),
        genetic_feedback="plant" not in runtime.frozen_founder_panel,
    )
    return PlantReproduction(
        pmothers=pmothers,
        pfathers=pfathers,
        pvalues=pvalues,
        pids=pids,
        precords=precords,
        next_p=next_p,
        pcells=pcells,
        feedback_ledger=ledger,
    )
