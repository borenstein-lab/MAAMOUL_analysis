# ==============================================================================
# Main pipeline for identifying modules using random coloring by p-values 
# (Part 1: module identification and graph permutations)
# ==============================================================================

library(MAAMOUL)
library(logger)
library(tidyverse)
library(jsonlite)
options(scipen = 999)

# ------------------------------------------------------------------------------
# 1. Settings ----
# ------------------------------------------------------------------------------

# Choose dataset ----
DATASET <- 'ibs_jeffery'
log_info('Dataset: ', DATASET)

# Read configuration and dataset name ----
config <- read_json('src/4_module_discovery/config.json')$config

# Get settings from config file ----
CLEAN_NETWORK_FILE <- config$network_file
DATA_DIR <- config$data_dir
N_THREADS <- config$threads

# Random coloring parameters
params <- list()
params$FDR_THRES <- config$pipeline_params$FDR_THRES
params$N_REPEATS <- config$pipeline_params$N_REPEATS
params$MAX_DIST_BTWN_NODES <- config$pipeline_params$MAX_DIST_BTWN_NODES # Number of edges
params$CLUST_METHOD <- config$pipeline_params$CLUST_METHOD
params$CUTREE_H <- config$pipeline_params$CUTREE_H
params$MIN_MOD_SIZE <- config$pipeline_params$MIN_MOD_SIZE
params$MIN_METS_IN_MOD <- config$pipeline_params$MIN_METS_IN_MOD
params$MIN_ECS_IN_MOD <- config$pipeline_params$MIN_ECS_IN_MOD

# Validation parameters
params$N_VAL_PERM <- config$pipeline_params$N_VAL_PERM 

# Steiner params
params$STEINER_MODE <- config$pipeline_params$STEINER_MODE 

# Function for listing main parameters
get_param_string <- function(params) {
  main_params <- c('FDR_THRES','MAX_DIST_BTWN_NODES','CUTREE_H')
  params <- params[main_params]
  paste(sapply(names(params), function(x, params) paste(x, params[[x]], sep = '='), params), collapse = '__')
}
log_info('Using parameters: ', get_param_string(params))

# Output folders ----
OUT_DIR <- file.path(config$out_dir, DATASET, get_param_string(params))
BUM_PLOTS_DIR <- file.path(OUT_DIR, 'bum_plots')
MODULE_RESULTS_DIR <- file.path(OUT_DIR, 'module_results')

# ------------------------------------------------------------------------------
# 2. Run MAAMOUL
# ------------------------------------------------------------------------------

maamoul_results <- maamoul(
  global_network_edges = CLEAN_NETWORK_FILE,
  ec_pvals = file.path(DATA_DIR, DATASET, "ec_pvals_musicc.tsv"),
  metabolite_pvals = file.path(DATA_DIR, DATASET, "mtb_pvals.tsv"),
  out_dir = OUT_DIR,
  NODE_FDR_THRESHOLD = params$FDR_THRES,
  N_REPEATS = params$N_REPEATS,
  MAX_DIST_BTWN_NODES = params$MAX_DIST_BTWN_NODES,
  HCLUST_METHOD = params$CLUST_METHOD,
  CUTREE_H = params$CUTREE_H,
  MIN_MOD_SIZE = params$MIN_MOD_SIZE,
  MIN_ECS_IN_MOD = params$MIN_ECS_IN_MOD,
  MIN_METS_IN_MOD = params$MIN_METS_IN_MOD,
  N_VAL_PERM = params$N_VAL_PERM,
  N_THREADS = N_THREADS
)
