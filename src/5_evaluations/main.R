# ==============================================================================
# Module validations and evaluations
# ==============================================================================

suppressMessages(library(tidyr))
suppressMessages(library(dplyr))
suppressMessages(library(readr))
suppressMessages(library(igraph))
suppressMessages(library(logger))
suppressMessages(library(jsonlite))
suppressMessages(library(ggplot2))

options(scipen = 999)
set.seed(2727)

source('src/utils/kegg_utils.R')
source('src/5_evaluations/utils.R')

# ------------------------------------------------------------------------------
# Settings ----
# ------------------------------------------------------------------------------

# Misc. parameters / paths
OUT_DIR <- "src/4_module_discovery/outputs_musicc"
GLOBAL_NETWORK <- 'global_networks/kegg_mapformula_clean/enzyme_compound_edges.csv'
MIN_OVERLAP_PWYS <- 3 # Minimal overlap between KEGG pathway and module in order for pair to be considered
N_PERMS <- 499 # Should match "src/4_module_discovery/config.json"
CHOSEN_SETTINGS <- 'FDR_THRES=0.1__MAX_DIST_BTWN_REDS=4__CUTREE_H=0.8'
EPS <- 0.000000001
dataset_names <- 
  c('esrd_wang'='Wang et al. (ESRD)',
    'ibd_franzosa_CD'='Franzosa et al. (CD)',
    'ibd_franzosa_UC'='Franzosa et al. (UC)',
    'ibs_jeffery'='Jeffery et al. (IBS)')

# Read global network file
global_net <- read_csv(GLOBAL_NETWORK, show_col_types = FALSE) %>%
  mutate(enzyme_id = paste0('EC', enzyme_id))
n_nodes_global_net <- n_distinct(global_net$enzyme_id) + n_distinct(global_net$compound_id)

# Kegg files required for later steps
DB_DIR <- "dbs/kegg_files_2024"
ec_to_pwy <- read_ec_to_pwy(DB_DIR)
mtb_to_pwy <- read_metab_to_pwy(DB_DIR)

# Mappings from codes to names
KEGG_COMPOUNDS <- 'dbs/kegg_files_2024/compound'
ENZYME_db_path = 'dbs/expasy_files/enzyme.dat'
compound_names <- parse_compounds(KEGG_COMPOUNDS)
ec_names <- get_ec_names(ENZYME_db_path)

# Output files
FULL_MODULES <- 'src/5_evaluations/full_modules_musicc.tsv'
MOD_OVERVIEW <- 'src/5_evaluations/module_overview_musicc.tsv'
ALL_PWY_OVERLAPS <- 'src/5_evaluations/all_pwy_overlaps_musicc.tsv'

# ------------------------------------------------------------------------------
# Read outputs from module discovery process ----
# ------------------------------------------------------------------------------

rdata_files <- list.files(OUT_DIR, pattern = '.rdata', recursive = T, full.names = T)
datasets <- c()

# Initialize empty lists to save data in
outputs <- list()
mod_overview_perm <- data.frame()
full_modules <- data.frame()
full_modules_perm <- data.frame()

# Iterate over outputs and save in lists
for (rdata_file in rdata_files) {
  tmp <- strsplit(rdata_file, split = '/')[[1]]
  DATASET <- tmp[4]
  log_info('Reading data from: ', DATASET)
  datasets <- unique(c(datasets, DATASET))
  SETTINGS <- tmp[5]
  
  if (! DATASET %in% names(outputs)) outputs[[DATASET]] <- c()
  outputs[[DATASET]] <- c(outputs[[DATASET]], SETTINGS)
  
  # Load rdata
  tmp_env <- new.env()
  load(rdata_file, envir = tmp_env)
  
  # Save to tables
  mod_overview_perm <- bind_rows(
    mod_overview_perm, 
    tmp_env$modules_perm %>% 
      mutate(dataset = DATASET, settings = SETTINGS) %>% 
      relocate(dataset, settings)
  )
  full_modules <- bind_rows(
    full_modules, 
    tmp_env$full_modules %>% 
      mutate(dataset = DATASET, settings = SETTINGS) %>% 
      relocate(dataset, settings)
  )
  full_modules_perm <- bind_rows(
    full_modules_perm, 
    tmp_env$full_modules_perm %>% 
      mutate(dataset = DATASET, settings = SETTINGS) %>% 
      relocate(dataset, settings)
  )
}
rm(tmp_env)

# ------------------------------------------------------------------------------
# Quick modules overview per setting ----
# ------------------------------------------------------------------------------

tmp <- full_modules %>% mutate(Permutation_ID = -1) %>%
  bind_rows(full_modules_perm) %>%
  group_by(dataset, settings, module_id, Permutation_ID) %>%
  summarise(n_total = n(),
            n_total_metabs = sum(type == 'Metabolite'),
            n_total_ECs = sum(type == 'EC'),
            n_p_vals = sum(!is.na(pval)),
            mean_p_val = mean(pval, na.rm=TRUE),
            mean_red_p_val = mean(ifelse(core_red_set, pval, NA), na.rm=TRUE),
            .groups = 'drop')

mod_overview_perm <- mod_overview_perm %>%
  left_join(tmp, by = c('dataset','settings','module_id','Permutation_ID'))

settings_overview <- 
  # Make sure permutations that resulted in no module at all are also listed here...
  data.frame(Permutation_ID = c(-1,1:N_PERMS)) %>%
  cross_join(mod_overview_perm %>% 
               select(dataset, settings) %>% 
               distinct()) %>%
  # Now add stats per permutation
  left_join(mod_overview_perm, 
            by = c('dataset','settings','Permutation_ID')) %>%
  group_by(dataset, settings, Permutation_ID) %>%
  summarise(n_modules = sum(!is.na(n_reds)),
            n_reds_in_modules = sum(n_reds, na.rm=T),
            mean_module_reds = mean(n_reds, na.rm=T),
            mean_module_size = mean(n_total, na.rm=T),
            .groups = 'drop')

plot_overview_per_setting(
  settings_overview %>% mutate(dataset = dataset_names[dataset]),
  plot_file = 'src/5_evaluations/settings_overview.png'
  )

# ------------------------------------------------------------------------------
# Supplementary Table S5, S6 ----
# ------------------------------------------------------------------------------

# module_overview %>%
#   select(dataset, module_id, module_p_val_topology,n_reds,n_red_metabs,n_red_ECs,n_total) %>%
#   arrange(module_p_val_topology) %>%
#   rename(Dataset = dataset) %>%
#   rename(`Module ID` = module_id) %>%
#   mutate(module_p_val_topology = round(module_p_val_topology, 7)) %>%
#   rename(`Module p-value (network permutation test)` = module_p_val_topology) %>%
#   rename(`No. of DA nodes in module` = n_reds) %>%
#   rename(`No. of DA metabolites in module` = n_red_metabs) %>%
#   rename(`No. of DA ECs in module` = n_red_ECs) %>%
#   rename(`Full module size` = n_total) %>%
#   write_tsv(file = 'docs/supplementary_table_s5_musicc.tsv')

# # Also save table as is
# module_overview %>% write_tsv(file = MOD_OVERVIEW)

full_modules %>%
  filter(settings == CHOSEN_SETTINGS) %>%
  select(dataset, module_id, node, type, pval, core_red_set) %>%
  rename(Dataset = dataset) %>%
  rename(`Module ID` = module_id) %>%
  mutate(`Node description` = ifelse(node %in% names(compound_names), compound_names[node], NA)) %>%
  mutate(`Node description` = ifelse(node %in% names(ec_names), ec_names[node], `Node description`)) %>%
  rename(`Node name` = node) %>%
  rename(`Node type` = type) %>%
  mutate(pval = round(pval, 7)) %>%
  rename(`DA p-value` = pval) %>%
  rename(`Is a 'red' node` = core_red_set) %>%
  write_tsv(file = 'docs/supplementary_table_s6_musicc.tsv')

# Also save table as is
full_modules %>% filter(settings == CHOSEN_SETTINGS) %>%
  write_tsv(file = FULL_MODULES)

# ------------------------------------------------------------------------------
# Get significantly overlapping pathways per module ----
# ------------------------------------------------------------------------------

# Create a single table mapping node names to pathways in KEGG, 
#  removing nodes not in global network
node_to_pwy <- bind_rows(
  ec_to_pwy %>% rename(node = EC),
  mtb_to_pwy %>% rename(node = metabolite)
) %>%
  filter(node %in% global_net$enzyme_id | node %in% global_net$compound_id) %>%
  group_by(pathway) %>%
  mutate(pathway_size = n()) %>%
  ungroup()

# Place holder for all module-pathway overlaps
all_pwy_overlaps <- data.frame()

# Per module, find which pathways does it overlap with
#  and mark those with a significant overlap using a Fisher's test
for (DATASET in datasets) {
  log_info('Computing overlaps with KEGG pathways for dataset: ', DATASET)
  
  for (SETTINGS in c(CHOSEN_SETTINGS)) {
    modules <- mod_overview_perm %>% filter(dataset == DATASET & settings == SETTINGS & Permutation_ID == -1)
    if(nrow(modules) == 0) next;
    
    # Place holder for pathway enrichment results
    pwy_overlaps <- data.frame()
    
    # File to write results to
    PWY_DIR <- file.path(OUT_DIR, DATASET, SETTINGS, 'pathway_comparisons')
    dir.create(PWY_DIR, showWarnings = F, recursive = T)
    outfile <- file.path(PWY_DIR, 'module_pathway_ora.csv')
    
    # Iterate over modules
    for (mod_id in modules$module_id) {
      # Fetch module nodes
      module_all_nodes <- full_modules %>% 
        filter(dataset == DATASET & settings == SETTINGS & module_id == mod_id) %>% 
        pull(node) 
      
      # Get overlaps with pathways
      pwy_overlaps_tmp <- node_to_pwy %>%
        filter(node %in% module_all_nodes) %>%
        group_by(pathway, pathway_description, pathway_size) %>%
        summarise(n_overlap = n(),
                  n_EC_overlap = sum(grepl('EC',node)),
                  n_metab_overlap = sum(!grepl('EC',node)),
                  .groups = 'drop') %>%
        filter(n_overlap >= MIN_OVERLAP_PWYS) %>%
        mutate(dataset = DATASET) %>%
        mutate(settings = SETTINGS) %>%
        mutate(module_id = mod_id) %>%
        mutate(module_size = length(module_all_nodes)) %>%
        relocate(dataset, settings, module_id, module_size)
      
      # Skip if no pathway overlaps
      if (nrow(pwy_overlaps_tmp) == 0) next;
      
      # Compute overlap significance with a hypergeometric test
      pwy_overlaps_tmp$hypergeometric_p <- sapply(1:nrow(pwy_overlaps_tmp),
             function(i, pwy_overlaps_tmp, n_nodes_global_net) {
               # White balls (m) = module nodes
               # Black balls (n) = nodes not in module
               # Number of balls drawn (k) = pathway size
               # q = actual overlap (number of drawn white balls)
               phyper(
                 q = pwy_overlaps_tmp$n_overlap[i]-1, 
                 m = pwy_overlaps_tmp$module_size[i], 
                 n = n_nodes_global_net - pwy_overlaps_tmp$module_size[i], 
                 k = pwy_overlaps_tmp$pathway_size[i], 
                 lower.tail = F
                 )
             },
             pwy_overlaps_tmp, 
             n_nodes_global_net
             )
      
      pwy_overlaps <- bind_rows(pwy_overlaps, pwy_overlaps_tmp)
    }
    
    # Add FDR (at the dataset/setting level)
    pwy_overlaps <- pwy_overlaps %>%
      mutate(hypergeometric_FDR = 
               p.adjust(hypergeometric_p, method = 'fdr'))
    
    # Write to file
    write_csv(pwy_overlaps, file = outfile)
    
    # Record
    all_pwy_overlaps <- bind_rows(all_pwy_overlaps, pwy_overlaps)
  }
}

# ------------------------------------------------------------------------------
# Supplementary Table S7 ----
# ------------------------------------------------------------------------------

# Table S7: Modules significant overlaps with KEGG pathways
all_pwy_overlaps %>%
  select(dataset, module_id, pathway, 
         pathway_description, module_size, 
         pathway_size, n_EC_overlap, 
         n_metab_overlap, hypergeometric_FDR) %>%
  filter(hypergeometric_FDR <= 0.1) %>%
  rename(Dataset = dataset) %>%
  rename(`Module ID` = module_id) %>%
  rename(`KEGG pathway code` = pathway) %>%
  rename(`KEGG pathway description` = pathway_description) %>%
  rename(`Module size` = module_size) %>%
  rename(`Pathway size` = pathway_size) %>%
  rename(`No. of EC nodes in overlap` = n_EC_overlap) %>%
  rename(`No. of metabolite nodes in overlap` = n_metab_overlap) %>%
  mutate(hypergeometric_FDR = round(hypergeometric_FDR, 7)) %>%
  rename(`Hypergeometric test - FDR` = hypergeometric_FDR) %>%
  write_tsv(file = 'docs/supplementary_table_s7.tsv')

all_pwy_overlaps %>% 
  write_tsv(file = ALL_PWY_OVERLAPS)

log_info('Done')

