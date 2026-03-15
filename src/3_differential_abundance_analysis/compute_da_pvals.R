# ==============================================================================
# Differential abundance analysis of both microbiome and metabolome data. 
# Resulting p-values per feature are written to files.
# ==============================================================================

library(readr)
library(tidyr)
library(dplyr)
library(Maaslin2)
library(vegan)
library(janitor)
library(tibble)
library(jsonlite)

source('src/2_prep_data/load_data.R')
source('src/3_differential_abundance_analysis/utils.R')
source('src/utils/misc_utils.R')
source('src/utils/kegg_utils.R')
config <- read_json('src/3_differential_abundance_analysis/config.json')$config
deprecated_ec_mapping <- parse_ec_mapping_expasy('dbs/expasy_files/enzyme.dat')
set.seed(710)

# General settings
ec_score_type <- config$score_types$ec
mtb_score_type <- config$score_types$mtb
datasets <- names(config$datasets)

# Iterate over datasets, compute DA per dataset ----
for (dataset in datasets) {
  message(Sys.time(),': Started processing dataset ', dataset)
  
  # Load and process data
  dat <- load_from_data_dir(dataset)
  ecs <- dat$ecs
  # ecs <- preprocess_ecs(dat$ecs) # commented out as MUSiCC-normalized abundances are already pre-processed
  if (!is.null(dat$mtbs))
    mtbs <- preprocess_mtbs(dat$mtbs, dat$mtb.map) %>% 
      # (Just a patch for cases where sample ID's are numbers)
      mutate(Sample = as.character(Sample)) 
  
  # Pull additional information for DA analysis from the config.json file
  fixed_effects <- unlist(config$datasets[[dataset]]$fixed_eff_cols)
  rand_effects <- NULL
  if ('rand_eff_cols' %in% names(config$datasets[[dataset]])) 
    rand_effects <- config$datasets[[dataset]]$rand_eff_cols
  study_group_col <- config$datasets[[dataset]]$study_group_col
  
  # Limit the metadata to the two study groups specified in config
  metadata <- dat$metadata %>% 
    filter(!!as.symbol(study_group_col) %in% 
             c(config$datasets[[dataset]]$study_group_1,
               config$datasets[[dataset]]$study_group_2))
  
  # Output file names
  output_file_ec <- file.path(config$files$data_dir, dataset, 
                              config$files$ec_pvals)
  output_file_mtb <- file.path(config$files$data_dir, dataset, 
                               config$files$mtb_pvals)
  
  # Compute DA p-values for EC features
  all_pvals_ecs <- compute_da_scores(
    feat_table = ecs, 
    metadata = metadata, 
    score_type = ec_score_type,
    study_group_col = study_group_col, 
    sample_id_column = 'Sample',
    metadata_cols_fix_effects = fixed_effects, 
    metadata_cols_rand_effects = rand_effects,
    output_file = NULL)
  message(Sys.time(), ': Finished EC scores computation')
  
  # Map deprecated EC's to updated EC's
  all_pvals_ecs <- map_deprecated_ecs(all_pvals_ecs, deprecated_ec_mapping)
  
  # Write to file
  write_delim(all_pvals_ecs, output_file_ec, delim = "\t")
  
  # Compute DA p-values for metabolite features
  if (is.null(dat$mtbs)) next;
  all_pvals_mtbs <- compute_da_scores(
    feat_table = mtbs,
    metadata = metadata,
    score_type = mtb_score_type,
    study_group_col = study_group_col,
    sample_id_column = 'Sample',
    metadata_cols_fix_effects = fixed_effects,
    metadata_cols_rand_effects = rand_effects,
    output_file = NULL)
  message(Sys.time(), ': Finished metabolite scores computation')

  # Add KEGG annotations to metabolites
  all_pvals_mtbs <- add_mtb_mapping(all_pvals_mtbs,
                                     mtb_map = dat$mtb.map)

  # Write to file
  write_delim(all_pvals_mtbs, output_file_mtb, delim = "\t")
}

# Print some statistics for supplementary table 1
if (FALSE) {
  for (dataset in datasets) {
    message('Statistics for: ', dataset)
    dat <- load_from_data_dir(dataset)
    ecs <- preprocess_ecs(dat$ecs) 
    metadata <- dat$metadata
    study_group_col <- config$datasets[[dataset]]$study_group_col
    study_group_1 <- config$datasets[[dataset]]$study_group_1
    study_group_2 <- config$datasets[[dataset]]$study_group_2
    
    # Limit metadata to samples with metagenomics
    metadata <- metadata %>% filter(Sample %in% ecs$Sample)
    
    # Print - number of healthy samples + individuals
    message('# healthy samples: ', sum(metadata[[study_group_col]] == study_group_1))
    if ('Subject' %in% names(metadata))
      message('# healthy subjects: ', 
              n_distinct(metadata$Subject[metadata[[study_group_col]] == study_group_1]))
    
    # Print - number of disease samples + individuals
    message('# disease samples: ', sum(metadata[[study_group_col]] == study_group_2))
    if ('Subject' %in% names(metadata))
      message('# disease subjects: ', 
              n_distinct(metadata$Subject[metadata[[study_group_col]] == study_group_2]))
  }
}
