# ==============================================================================
# Identify disease-associated pathways to compare to our custom modules
# ==============================================================================

# We use two different methods to identify pathways significantly associated 
#  with disease, using only EC or only metabolite data:
#
# (1) ORA (over-representation analysis) - in which we use the same FDR 
#  thresholds as previously determined (also used to decide which nodes will be 
#  anchors") and use a hypergeometric test to find which pathways are 
#  significantly represented among these anchor nodes.
#
# (2) We first estimate pathway abundance by summing relative abundance of all 
#  pathway-related EC's ("uniform mapping", adopting the term from the EMPANANDA 
#  paper), and then calculate differential abundance for this pathway variable 
#  as we did for the EC's. (This approach is only relevant for the EC's, as 
#  metabolite values cannot be summed)

suppressMessages(library(tidyr))
suppressMessages(library(jsonlite))
suppressMessages(library(dplyr))
suppressMessages(library(readr))
suppressMessages(library(vegan))
suppressMessages(library(permute))
suppressMessages(library(fgsea))
suppressMessages(library(Maaslin2))
suppressMessages(library(igraph))
options(scipen = 999)

source('src/utils/kegg_utils.R')
source('src/2_prep_data/load_data.R')
source('src/3_differential_abundance_analysis/utils.R')

# ------------------------------------------------------------------------------
# Settings ----
# ------------------------------------------------------------------------------

# Input folders
RES_DIR <- "src/4_module_discovery/outputs_musicc"
DATASETS <- list.dirs(RES_DIR, full.names = F, recursive = F)
NETWORK_FILE <- "global_networks/kegg_mapformula_clean/enzyme_compound_edges.csv"

# Read KEGG files
DB_DIR <- "dbs/kegg_files_2024"
ec_to_pwy <- read_ec_to_pwy(DB_DIR)
mtb_to_pwy <- read_metab_to_pwy(DB_DIR)
pwy_names <- read_delim(
  file.path(DB_DIR, "map_title.tab"), 
  show_col_types = F, 
  delim = "\t", 
  escape_double = FALSE, 
  col_names = FALSE, 
  trim_ws = TRUE
  ) %>%
  rename(pathway = X1) %>%
  rename(pathway_name = X2) %>%
  mutate(pathway = paste0('map', pathway))

# Read nodes in the "clean" network
clean_net <- read_csv(NETWORK_FILE, show_col_types = F) %>%
  mutate(enzyme_id = paste0('EC', enzyme_id))

# Filter accordingly
ec_to_pwy <- ec_to_pwy %>% filter(EC %in% clean_net$enzyme_id)
mtb_to_pwy <- mtb_to_pwy %>% filter(metabolite %in% clean_net$compound_id)

# Reformat mapping from pathways to EC's/metabolites as required by the "fgsea" package
pathway2ecs <- with(ec_to_pwy, split(EC, pathway))
pathway2mtbs <- with(mtb_to_pwy, split(metabolite, pathway))

# Record pathway size per pathway
pwy_size <- ec_to_pwy %>%
  group_by(pathway) %>%
  summarise(total_ECs_in_pathway = n_distinct(EC)) %>%
  full_join(
    mtb_to_pwy %>%
      group_by(pathway) %>%
      summarise(total_metabs_in_pathway = n_distinct(metabolite)),
    by = 'pathway'
  )

# Misc.
CHOSEN_SETTINGS <- 'FDR_THRES=0.1__MAX_DIST_BTWN_REDS=4__CUTREE_H=0.8'
DA_config <- read_json('src/3_differential_abundance_analysis/config.json')$config
EPS <- 0.000000001
  
# ------------------------------------------------------------------------------
# Read data ----
# ------------------------------------------------------------------------------

# Read p-values per dataset
pval_ecs <- list()
pval_mtbs <- list()
DATASETS2 <- DATASETS

for (d in DATASETS2) {
  # Get study groups
  study_group_1 <- DA_config$datasets[[d]]$study_group_1
  study_group_2 <- DA_config$datasets[[d]]$study_group_2

  rdata_file <- file.path(RES_DIR, d, 
                          CHOSEN_SETTINGS, 'module_results',
                          paste0(d, '_graph_and_data.rdata'))
  
  # If the file doesn't exit, we skip this dataset for the remaining analysis
  if (!file.exists(rdata_file)) {
    message('Skipping dataset ', d, ': No modules found for this dataset, no need to compare to pathway-level analysis')
    DATASETS <- DATASETS[DATASETS != d]
    next
  }
  
  # Get p-values + DA classification
  tmp_env <- new.env()
  load(rdata_file, envir = tmp_env) 
  
  tmp <- tmp_env$g_all_colors %>% 
    as_data_frame('vertices') %>% 
    tibble::remove_rownames() %>%
    select(name, type, starts_with('mean_value_'), pval, da_color) %>%
    rename(feature = name) %>% 
    filter(da_color %in% 1:2)
  
  # Feature increases in disease?
  tmp$increases_in_disease <- 
    tmp[[paste0('mean_value_', study_group_2)]] > 
    tmp[[paste0('mean_value_', study_group_1)]]
  
  pval_ecs[[d]] <- tmp %>% filter(type == 'EC') 
  pval_mtbs[[d]] <- tmp %>% filter(type == 'Metabolite')
}

rm(tmp, d, tmp_env)

# ------------------------------------------------------------------------------
# Pathway-disease associations: Approach #1 (ORA) ----
# ------------------------------------------------------------------------------

ora_results_ec <- data.frame()
ora_results_mtb <- data.frame()

for (d in DATASETS) {
  message('Running ORA for: ', d)
  
  # First - ORA for EC's
  tmp <- pval_ecs[[d]] 
  
  # Fetch EC's that are over-/under-represented in disease
  over_represented_feats <- tmp %>% 
    filter(increases_in_disease) %>% 
    filter(da_color == 1) %>% 
    pull(feature)
  under_represented_feats <- tmp %>% 
    filter(!increases_in_disease) %>% 
    filter(da_color == 1) %>% 
    pull(feature)
  
  # For each pathway, only consider ECs measured in this dataset for the ORA
  pathway2ecs_dataset <- lapply(pathway2ecs, function(pwy_ecs, data_ecs) {pwy_ecs[pwy_ecs %in% data_ecs]}, data_ecs = tmp$feature)

  # Run ORA 
  ora_res_over <- fora(pathway2ecs_dataset,
                       genes=over_represented_feats,
                       universe=tmp$feature)
  ora_res_under <- fora(pathway2ecs_dataset,
                        genes=under_represented_feats,
                        universe=tmp$feature)
  ora_res_any <- fora(pathway2ecs_dataset, 
                      genes=c(over_represented_feats,under_represented_feats), 
                      universe=tmp$feature)
  
  ora_res_over <- ora_res_over %>%
    mutate(dataset = d) %>%
    mutate(direction = 'Over-represented in disease') %>%
    # Only consider pathways that had at least an overlap of 3 features with the observed data
    filter(size >= 3) %>%
    # Then, re-compute the FDR
    mutate(padj = p.adjust(pval, 'fdr')) 
  
  ora_res_under <- ora_res_under %>%
    mutate(dataset = d) %>%
    mutate(direction = 'Under-represented in disease') %>%
    filter(size >= 3) %>%
    mutate(padj = p.adjust(pval, 'fdr')) 
  
  ora_res_any <- ora_res_any %>% 
    mutate(dataset = d) %>% 
    mutate(direction = 'Associated with disease') %>%
    filter(size >= 3) %>%
    mutate(padj = p.adjust(pval, 'fdr')) 
  
  # Save
  ora_results_ec <- bind_rows(
    ora_results_ec,
    ora_res_over,
    ora_res_under,
    ora_res_any
  ) 
  
  # Now run the same for metabolites
  tmp <- pval_mtbs[[d]] 
  
  # Fetch metabolites that are over-/under-represented in disease
  over_represented_feats <- tmp %>% 
    filter(increases_in_disease) %>% 
    filter(da_color == 1) %>% 
    pull(feature)
  under_represented_feats <- tmp %>% 
    filter(!increases_in_disease) %>% 
    filter(da_color == 1) %>% 
    pull(feature)
  
  pathway2mtbs_dataset <- lapply(pathway2mtbs, function(pwy_ecs, data_ecs) {pwy_ecs[pwy_ecs %in% data_ecs]}, data_ecs = tmp$feature)
  
  # Run ORA 
  ora_res_over <- fora(pathway2mtbs_dataset,
                       genes=over_represented_feats,
                       universe=tmp$feature)
  ora_res_under <- fora(pathway2mtbs_dataset,
                        genes=under_represented_feats,
                        universe=tmp$feature)
  ora_res_any <- fora(pathway2mtbs_dataset, 
                      genes=c(over_represented_feats,under_represented_feats), 
                      universe=tmp$feature)
  
  ora_res_over <- ora_res_over %>%
    mutate(dataset = d) %>%
    mutate(direction = 'Over-represented in disease') %>%
    # For metabolites we choose a lower threshold as observed metabolites are much more sparse
    filter(size >= 3) %>%
    mutate(padj = p.adjust(pval, 'fdr')) 
  
  ora_res_under <- ora_res_under %>%
    mutate(dataset = d) %>%
    mutate(direction = 'Under-represented in disease') %>%
    filter(size >= 3) %>%
    mutate(padj = p.adjust(pval, 'fdr')) 
  
  ora_res_any <- ora_res_any %>% 
    mutate(dataset = d) %>% 
    mutate(direction = 'Associated with disease') %>%
    filter(size >= 3) %>%
    mutate(padj = p.adjust(pval, 'fdr')) 
  
  # Save
  ora_results_mtb <- bind_rows(
    ora_results_mtb,
    ora_res_over,
    ora_res_under,
    ora_res_any
  ) 
}

# Add test name
ora_results_ec$test_name <- 'ORA-ECs'
ora_results_mtb$test_name <- 'ORA-Metabolites'

# Slightly rename columns
ora_results_ec <- ora_results_ec %>%
  rename(pathway_data_overlap = size) %>%
  rename(signif_nodes_in_pathway = overlap)

ora_results_mtb <- ora_results_mtb %>%
  rename(pathway_data_overlap = size) %>%
  rename(signif_nodes_in_pathway = overlap)

# Clean up
rm(ora_res_any, ora_res_over, 
   ora_res_under, d, tmp, 
   over_represented_feats, 
   under_represented_feats)

message('Completed ORA')

# ------------------------------------------------------------------------------
# Pathway-disease associations: Approach #2 (DA on pathway abundances) ----
# ------------------------------------------------------------------------------

da_pathways <- data.frame()

for (d in DATASETS) {
  message('Running DA analysis on pathways for: ', d)
  
  # Pre-process EC data
  dat <- load_from_data_dir(data_path = "data", d)
  ecs <- preprocess_ecs(dat$ecs)
  
  # Aggregate by pathways ("uniform - fractional")
  pwy_abundances <- ecs %>%
    tidyr::pivot_longer(cols = -Sample, names_to = 'EC', values_to = 'relab') %>%
    left_join(ec_to_pwy %>% select(EC, pathway), by = 'EC', relationship = "many-to-many") %>%
    filter(!is.na(pathway)) %>%
    group_by(EC, Sample) %>%
    mutate(ec_coef = 1 / n()) %>%
    ungroup() %>%
    mutate(pwy_relab = relab * ec_coef) %>%
    group_by(Sample, pathway) %>%
    summarise(relab = sum(pwy_relab), .groups = 'drop') %>%
    tidyr::pivot_wider(id_cols = Sample, names_from = pathway, values_from = relab)
  
  # Pull additional information for DA analysis from the config.json file
  fixed_effects <- unlist(DA_config$datasets[[d]]$fixed_eff_cols)
  rand_effects <- NULL
  if ('rand_eff_cols' %in% names(DA_config$datasets[[d]])) 
    rand_effects <- DA_config$datasets[[d]]$rand_eff_cols
  study_group_col <- DA_config$datasets[[d]]$study_group_col
  
  # Limit the metadata to the two study groups specified in config
  study_group_1 <- DA_config$datasets[[d]]$study_group_1
  study_group_2 <- DA_config$datasets[[d]]$study_group_2
  metadata <- dat$metadata %>% 
    filter(!!as.symbol(study_group_col) %in% c(study_group_1,study_group_2))
  
  # Compute DA p-values for pathway features
  tmp <- compute_da_scores(
    feat_table = pwy_abundances, 
    metadata = metadata, 
    score_type = "NONE_LM",
    study_group_col = study_group_col, 
    sample_id_column = 'Sample',
    metadata_cols_fix_effects = fixed_effects, 
    metadata_cols_rand_effects = rand_effects,
    output_file = NULL)
  
  # Mark whether pathway increases/decreases in disease
  tmp$increases_in_disease <- 
    tmp[[paste0('mean_value_', study_group_2)]] > 
    tmp[[paste0('mean_value_', study_group_1)]]
  
  # Save
  da_pathways <- bind_rows(da_pathways, tmp %>% mutate(dataset = d))
}

da_pathways <- da_pathways %>% 
  select(dataset, feature, pval, FDR, increases_in_disease) %>%
  rename(pathway = feature)

rm(d, dat, tmp, 
   metadata, fixed_effects, 
   rand_effects, study_group_col, 
   study_group_1, study_group_2, 
   pwy_abundances, ecs)
message('Completed DA on pathways')

# ------------------------------------------------------------------------------
# Merge all results into a single table and save ----
# ------------------------------------------------------------------------------

pwy_dis_associations <- bind_rows(
  da_pathways %>%
    mutate(test_name = 'Pathway-level DA') %>%
    mutate(direction = ifelse(increases_in_disease, 'Over-represented in disease', 'Under-represented in disease')) %>%
    select(-increases_in_disease),
  ora_results_ec %>% rename(FDR = padj) %>% select(-overlapGenes),
  ora_results_mtb %>% rename(FDR = padj) %>% select(-overlapGenes)
) %>%
  left_join(pwy_names, by = 'pathway') %>%
  left_join(pwy_size, by = 'pathway')

pwy_dis_associations %>%
  write_tsv('src/6_misc_analysis/pathway_level_analysis_results_musicc_v2.tsv')

# Also save as a supplementary table 
pwy_dis_associations %>%
  filter(FDR < 0.1) %>%
  select(dataset, test_name, pathway, pathway_name, pval, FDR, direction) %>%
  rename(Dataset = dataset) %>%
  rename(`Test name` = test_name) %>%
  rename(`KEGG pathway ID` = pathway) %>%
  rename(`Pathway name` = pathway_name) %>%
  rename(`P-value` = pval) %>%
  rename(Direction = direction) %>%
  write_tsv('docs/supplementary_table_s8_musicc.tsv')
