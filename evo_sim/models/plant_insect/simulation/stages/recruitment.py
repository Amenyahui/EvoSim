"""Recruitment stage; preserve v0.1.13 draw and execution order."""

from dataclasses import dataclass

from evo_sim.models.plant_insect.biology.agents import CommunityState

from .larval_development import LarvalDevelopment
from .offspring_genetics import OffspringGenetics
from .plant_reproduction import PlantReproduction


@dataclass
class Recruitment:
    """Values produced by this stage, before transition commit."""

    birth_state: CommunityState
    recruitment_state: CommunityState
    next_state: CommunityState


def recruit(
    *,
    offspring: OffspringGenetics,
    larvae: LarvalDevelopment,
    plant_births: PlantReproduction,
) -> Recruitment:
    """Replace both parental cohorts with new plants and surviving insect offspring."""
    birth_state = CommunityState.from_arrays(dict(plant_births.pvalues, **offspring.hvalues))
    recruited_hvalues = {key: value[larvae.survived] for key, value in offspring.hvalues.items()}
    recruited_hvalues["insect_cells"] = larvae.adult_cells
    recruitment_state = CommunityState.from_arrays(dict(plant_births.pvalues, **recruited_hvalues))
    recruitment_state.validate()
    return Recruitment(
        birth_state=birth_state,
        recruitment_state=recruitment_state,
        next_state=recruitment_state,
    )
