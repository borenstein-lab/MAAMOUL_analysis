# ==============================================================================
# Construct a global metabolic network based on the KEGG database
# ==============================================================================

library(readr)
library(tidyr)
library(dplyr)
library(igraph)
source('multi_view_network_modules/src/utils/kegg_utils.R')
source('multi_view_network_modules/src/utils/graph_utils.R')
source('multi_view_network_modules/src/utils/misc_utils.R')

# ------------------------------------------------------------------------------
# Settings
# ------------------------------------------------------------------------------

RAW_KEGG_DIR <- "multi_view_network_modules/dbs/kegg_files_2024"
MAPFORMULA <- 'reaction_mapformula.lst'
REAC_EC_FILE <- 'reaction_enzyme.list'
EC_FILE <- "enzyme"
TAXONOMY_FILE <- "taxonomic_rank"

FULL_KEGG_NETWORK_DIR <- "multi_view_network_modules/global_networks/kegg_mapformula_full"
FULL_KEGG_NETWORK_EDGES <- "enzyme_compound_edges.csv"

CLEAN_KEGG_NETWORK_DIR <- "multi_view_network_modules/global_networks/kegg_mapformula_clean"
CLEAN_KEGG_NETWORK_EDGES <- "enzyme_compound_edges.csv"

dir.create(FULL_KEGG_NETWORK_DIR, showWarnings = F)
dir.create(CLEAN_KEGG_NETWORK_DIR, showWarnings = F)

# Parameters for network cleaning
REMOVE_HIGH_DEGREE_NODES <- TRUE
MAX_NODE_DEGREE <- 20
REMOVE_DEPRECATED_ECS <- TRUE
REMOVE_NON_BACTERIAL_ECS <- TRUE
MIN_CONNECTED_COMPNENT_SIZE <- 10

# ------------------------------------------------------------------------------
# Load raw KEGG data
# ------------------------------------------------------------------------------

# 1. Load main reactions file ('mapformula')
mapformula <- read_delim(
  file.path(RAW_KEGG_DIR, MAPFORMULA), 
  delim = "\t", # Dummy 
  col_names = 'tmp',
  escape_double = FALSE, 
  show_col_types = FALSE,
  trim_ws = TRUE
  ) %>%
  separate(
    col = tmp, 
    into = paste0('V',1:10), 
    remove = TRUE, 
    fill = 'right') %>%
  rename(reaction_id = V1) %>%
  select(-V2) %>%
  pivot_longer(
    cols = -reaction_id, 
    names_to = 'tmp', 
    values_to = 'compound_id', 
    values_drop_na = TRUE
    ) %>%
  select(-tmp) %>%
  distinct()

# 2. Load reaction to EC mapping
reac_ec <- read_delim(
  file.path(RAW_KEGG_DIR, REAC_EC_FILE), 
  delim = "\t", 
  escape_double = FALSE, 
  show_col_types = FALSE,
  col_names = c('reaction_id','enzyme_id'), 
  trim_ws = TRUE
  ) %>%
  mutate(enzyme_id = gsub('ec\\:','',enzyme_id)) %>%
  mutate(reaction_id = gsub('rn\\:','',reaction_id)) %>%
  distinct() %>%
  # Remove "general" rections (those linked to multiple enzymes in KEGG)
  group_by(reaction_id) %>%
  filter(n() <= 5) %>%
  ungroup()

# ------------------------------------------------------------------------------
# Create an EC-compound table
# ------------------------------------------------------------------------------

enzyme_compound <- reac_ec %>%
  inner_join(mapformula, by = 'reaction_id') %>%
  select(enzyme_id, compound_id) %>%
  distinct()

# ------------------------------------------------------------------------------
# Save full, unfiltered, network
# ------------------------------------------------------------------------------

write_csv(enzyme_compound, file = file.path(FULL_KEGG_NETWORK_DIR, FULL_KEGG_NETWORK_EDGES))
message('The raw network includes ', n_distinct(enzyme_compound$enzyme_id), 
        ' EC nodes, ', n_distinct(enzyme_compound$compound_id), 
        ' compound nodes, and ', nrow(enzyme_compound), ' edges.')
# The raw network includes 3793 EC nodes, 4516 compound nodes, and 12241 edges.

# ------------------------------------------------------------------------------
# Create a "clean" version of the network
# ------------------------------------------------------------------------------

# 1. Remove high-degree metabolite nodes
if (REMOVE_HIGH_DEGREE_NODES) {
  comp_ranks <- enzyme_compound %>%
    group_by(compound_id) %>%
    summarise(rank = n(), .groups = 'drop') %>%
    mutate(remove = (rank > MAX_NODE_DEGREE))
  message(sum(comp_ranks$remove), ' compounds are removed as they have a degree > ', MAX_NODE_DEGREE)
  comps_to_keep <- comp_ranks %>% filter(!remove) %>% pull(compound_id)
  enzyme_compound <- enzyme_compound %>% filter(compound_id %in% comps_to_keep)
  
  ec_ranks <- enzyme_compound %>%
    group_by(enzyme_id) %>%
    summarise(rank = n(), .groups = 'drop') %>%
    mutate(remove = (rank > MAX_NODE_DEGREE))
  message(sum(ec_ranks$remove), ' ECs are removed as they have a degree > ', MAX_NODE_DEGREE)
  ecs_to_keep <- ec_ranks %>% filter(!remove) %>% pull(enzyme_id)
  enzyme_compound <- enzyme_compound %>% filter(enzyme_id %in% ecs_to_keep)
  
  message('The updated network includes ', n_distinct(enzyme_compound$enzyme_id), 
          ' EC nodes, ', n_distinct(enzyme_compound$compound_id), 
          ' compound nodes, and ', nrow(enzyme_compound), ' edges.')
  # 27 compounds are removed as they have a degree > 20
  # 24 ECs are removed as they have a degree > 20
  # The updated network includes 3752 EC nodes, 4321 compound nodes, and 10697 edges.
}

# 2. Remove deprecated EC's from the graph
# (Note: we chose not to update them to the new EC ID's after observing cases where reactions seem different)
if (REMOVE_DEPRECATED_ECS) {
  deprecated_ec_mapping <- parse_ec_mapping_expasy('multi_view_network_modules/dbs/expasy_files/enzyme.dat')
  ecs_to_rem <- unique(enzyme_compound$enzyme_id[enzyme_compound$enzyme_id %in% gsub('EC','',names(deprecated_ec_mapping))])
  enzyme_compound <- enzyme_compound %>% filter(! enzyme_id %in% ecs_to_rem)
  message('Removed ', length(ecs_to_rem), ' deprecated ECs found in the network')
  message('The updated network includes ', n_distinct(enzyme_compound$enzyme_id), 
          ' EC nodes, ', n_distinct(enzyme_compound$compound_id), 
          ' compound nodes, and ', nrow(enzyme_compound), ' edges.')
  # Removed 0 deprecated ECs found in the network
  # The updated network includes 3752 EC nodes, 4321 compound nodes, and 10697 edges.
}

# 3. Keep only enzymes that are linked to bacterial taxa in KEGG
if (REMOVE_NON_BACTERIAL_ECS) {
  bacterial_codes <- parse_taxonomic_rank(file.path(RAW_KEGG_DIR, TAXONOMY_FILE))
  kegg_ecs <- parse_enzyme_file(file.path(RAW_KEGG_DIR, EC_FILE))
  ecs_to_keep <- kegg_ecs %>%
    filter(enzyme_id %in% enzyme_compound$enzyme_id) %>%
    filter(organism_id %in% bacterial_codes) %>%
    pull(enzyme_id) %>%
    unique()
  message('Only ', length(ecs_to_keep),' of ', n_distinct(enzyme_compound$enzyme_id), ' ecs are retained as they are linked to bacterial organism ids in KEGG')
  enzyme_compound <- enzyme_compound %>% filter(enzyme_id %in% ecs_to_keep)
  message('The updated network includes ', n_distinct(enzyme_compound$enzyme_id), 
          ' EC nodes, ', n_distinct(enzyme_compound$compound_id), 
          ' compound nodes, and ', nrow(enzyme_compound), ' edges.')
  # Only 2348 of 3752 ecs are retained as they are linked to bacterial organism ids in KEGG
  # The updated network includes 2348 EC nodes, 2861 compound nodes, and 6636 edges.
}

# 4. Remove small connected components
g <- graph_from_data_frame(enzyme_compound, directed = F)
nodes_to_keep <- remove_small_connected_components(g, MIN_CONNECTED_COMPNENT_SIZE, return_nodes_only = TRUE)
enzyme_compound <- enzyme_compound %>% filter(enzyme_id %in% nodes_to_keep & compound_id %in% nodes_to_keep)
# Found 13 connected components of size >= 10
# Only 4711 of 5209 nodes are retained as they are included in these connected components

# ------------------------------------------------------------------------------
# Save 'clean' network
# ------------------------------------------------------------------------------

write_csv(enzyme_compound, file = file.path(CLEAN_KEGG_NETWORK_DIR, CLEAN_KEGG_NETWORK_EDGES))
message('The clean network includes ', n_distinct(enzyme_compound$enzyme_id), 
        ' EC nodes, ', n_distinct(enzyme_compound$compound_id), 
        ' compound nodes, and ', nrow(enzyme_compound), ' edges.')
# The clean network includes 2172 EC nodes, 2539 compound nodes, and 6253 edges.

# Also save a configuration file to document specific network-cleaning parameters
write_csv(
  data.frame(PARAMETER = c('REMOVE_HIGH_DEGREE_NODES',
                           'MAX_NODE_DEGREE',
                           'REMOVE_DEPRECATED_ECS',
                           'REMOVE_NON_BACTERIAL_ECS',
                           'MIN_CONNECTED_COMPNENT_SIZE'),
             VALUE = c(REMOVE_HIGH_DEGREE_NODES,
                       MAX_NODE_DEGREE,
                       REMOVE_DEPRECATED_ECS,
                       REMOVE_NON_BACTERIAL_ECS,
                       MIN_CONNECTED_COMPNENT_SIZE)), 
  file = file.path(CLEAN_KEGG_NETWORK_DIR, 'config.csv')
)
message('Done')
