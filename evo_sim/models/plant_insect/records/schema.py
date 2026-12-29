"""Persisted plant–insect table columns, run statuses, and paths."""

from pathlib import Path

SUCCESS_STATUSES = {"completed", "all_species_extinct"}
NO_GENETIC_TRANSMISSION = "no_real_genetic_transmission"
COLUMNS = {
    "events": (
        "oviposition_event_id egg_index generation reproduction_round adult_cohort seed "
        "insect_id insect_row maternal_id paternal_id species species_id host_row host_id "
        "plant_species birth_host_id birth_host_species accepted reason candidate_count "
        "choice_order q d x g dmax R gamma host_h I_sum W_insect survived_to_adult "
        "insect_life_stage same_species_others other_species_others"
    ),
    "plants": (
        "generation plant_id plant_row species species_id R T gamma X h herbivore_load D_sum "
        "V_emit_mean defense_cost voc_cost W_plant cell_row cell_col "
        "resource_capacity resource_after_feeding defoliation survival_probability survived "
        "resource_recovery resource_next "
        "microsite reproduction_active"
    ),
    "parents": (
        "generation reproduction_round kind species species_id individual_id "
        "sex_or_reproductive_role is_maternal_role S_i F_i W_i lambda_s conditional_mu "
        "mate_probability expected_maternal_offspring maternal_offspring_variance "
        "survived_to_mating_stage eligible_as_mother eligible_as_donor candidate_mate_count "
        "has_mate potential_egg_count offspring_count_as_mother offspring_count_sired "
        "sampling_applied contribution_committed reason mating_row mating_col "
        "candidate_mate_ids candidate_mate_probabilities recruited_count_as_mother "
        "recruited_count_sired realized_recruitment_contribution realized_genetic_contribution "
        "processing_expression_cost sensory_expression_cost reproduction_active propagule_count "
        "expected_propagules propagule_variance"
    ),
    "offspring": (
        "generation kind species offspring_id maternal_id paternal_id maternal_species "
        "paternal_species mutations_maternal mutations_paternal reproduction_round "
        "adult_cohort survived_to_adult offspring_cell cell_row cell_col maternal_cell "
        "paternal_cell genotype oviposition_event_id egg_index birth_host_id "
        "birth_host_species maternal_birth_host_species paternal_birth_host_species "
        "cross_background_pair pair_background_status offspring_sex"
    ),
    "populations": (
        "generation kind species N_start N_survived_to_reproduce N_offspring N_next "
        "N_potential_eggs update_applied extinct_at_generation zero_fitness_count "
        "population_status N_female N_male N_mothers_with_mates N_seed_or_female_parents "
        "N_pollen_or_male_parents total_resource_transfer N_retained N_propagules"
    ),
    "networks": (
        "generation reproduction_round adult_cohort insect_species plant_species N_accept "
        "Q_actual resource_share L_per_insect successful_recruits birth_count "
        "contribution_committed edge_semantics"
    ),
    "allele_contributions": (
        "generation offspring_generation kind species locus_id allele_id N_parent N_offspring "
        "p_parent p_parent_weighted p_offspring delta_parent_contribution delta_transmission "
        "stage"
    ),
    "oviposition": (
        "event_id offspring_id reproduction_round adult_cohort maternal_id egg_index host_id "
        "plant_species accepted reason candidate_count candidate_plant_ids choice_order"
    ),
    "host_flows": (
        "reproduction_round adult_cohort insect_species stage source_host_species "
        "destination_host_species genetic_contribution"
    ),
    "host_groups": "generation insect_species birth_host_species N status",
    "lagged_networks": (
        "reproduction_round adult_cohort insect_species plant_species maternal_offspring "
        "paternal_offspring genetic_contribution recruitment_contribution edge_semantics"
    ),
    "diagnostics": (
        "generation insect_species reference_plant_species insect_count preference q_unlimited "
        "joint_pq cov_pq variance_p variance_q variance_pq panel"
    ),
    "genetic_summary": (
        "generation kind species N record_type locus_id allele_id frequency "
        "observed_heterozygosity gene_diversity mutation_count trait mean variance raw_mean "
        "clipped_fraction"
    ),
    "haplotype_summary": "generation kind species locus_left locus_right allele_left allele_right frequency",
    "genetic_loci": (
        "locus_id organism functional_module targets mutation_rate mutation_mean mutation_sd "
        "chromosome_id position_cM"
    ),
    "allele_catalog": "allele_id locus_id parent_allele_id birth_generation effect",
    "mutations": (
        "event_id role chromosome_id generation reproduction_round adult_cohort kind species "
        "offspring_id locus_id copy parent_allele_id allele_id delta mutation_stream"
    ),
    "gamete_transmissions": (
        "generation reproduction_round adult_cohort kind offspring_id role copy parent_id "
        "chromosome_id locus_id position_cM inherited_allele_id child_allele_id "
        "transmitted_homolog_before_mutation crossover_count switch_before_locus "
        "mutation_event_id"
    ),
}
COLUMNS["events"] += " " + " ".join(
    f"{name}_{axis + 1}"
    for name in ("dose", "processing_capacity", "processed", "residual", "antinutrient")
    for axis in range(2)
)
COLUMNS["events"] += " nutrition_survival toxicity_survival antinutrition_survival"
COLUMNS["larvae"] = COLUMNS["events"]
COLUMNS["oviposition"] += " contact_plant_ids contact_probabilities contact_accepted"
COLUMNS["plants"] += " tolerance_Z recovery_rate resource_after_recovery"
COLUMNS["plants"] += " density_phi"
COLUMNS["parents"] += " phi_i"
COLUMNS["populations"] += " density_phi"
COLUMNS["plant_proposals"] = (
    "event_id reproduction_round offspring_generation maternal_id propagule_index cell_row cell_col "
    "established microsite offspring_id"
)

PANEL_DRAW_COLUMNS = (
    "replaced_by_panel panel_genotype_id panel_species panel_draw_stream intervention_generation"
)
FEEDBACK_COLUMNS = {
    "offspring": f"{PANEL_DRAW_COLUMNS} genetic_attribution_reason",
    "gamete_transmissions": PANEL_DRAW_COLUMNS,
    "mutations": "discarded_by_intervention",
    "allele_catalog": "discarded_by_intervention",
    "parents": "genetic_attribution_reason",
    "allele_contributions": "genetic_attribution_reason",
    "host_flows": "ecological_parent_role_contribution genetic_attribution_reason",
    "lagged_networks": "ecological_recruitment_contribution genetic_attribution_reason",
    "founder_genotype_panel": "kind panel_species panel_genotype_id genotype",
    "genetic_feedback_ledger": (
        "intervention_generation kind panel_species panel_sha256 panel_size "
        "draws replaced_count panel_draw_stream"
    ),
}


def result_columns(result):
    """Keep the historical columns unless a founder-panel intervention is enabled."""
    if "genetic_feedback_ledger" not in result:
        return COLUMNS
    columns = COLUMNS.copy()
    for name, extension in FEEDBACK_COLUMNS.items():
        columns[name] = f"{columns.get(name, '')} {extension}".strip()
    return columns


def run_path(batch, case, replicate):
    """Path to a one-based replicate within a saved batch."""
    return Path(batch) / "data" / case / f"rep{int(replicate):02d}"


def report_directory(batch):
    """Directory for audit reports belonging to a saved batch."""
    return Path(batch).resolve() / "audits"
