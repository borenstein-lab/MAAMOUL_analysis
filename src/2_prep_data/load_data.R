# ==============================================================================
# Functions for loading data and pre-processing it 
# ==============================================================================

load_from_data_dir <- function(dataset_name, 
                               data_path = "./data",
                               mtb_file = 'mtb.tsv', 
                               mtb_map_file = 'mtb.map.tsv', 
                               ecs_file = 'ecs_musicc.tsv', 
                               metadata_file = 'metadata.tsv') {
  require(readr)
  
  ecs <- read_delim(file.path(data_path, dataset_name, ecs_file), 
                    delim = "\t", escape_double = FALSE, 
                    trim_ws = TRUE, show_col_types = FALSE)
  
  if (file.exists(file.path(data_path, dataset_name, mtb_file))) {
    mtbs <- read_delim(file.path(data_path, dataset_name, mtb_file), 
                       delim = "\t", escape_double = FALSE, 
                       trim_ws = TRUE, show_col_types = FALSE)
    
    mtb.map <- read_delim(file.path(data_path, dataset_name, mtb_map_file), 
                          delim = "\t", escape_double = FALSE, 
                          trim_ws = TRUE, show_col_types = FALSE)
  } else {
    mtbs <- NULL
    mtb.map <- NULL
  }
  
  metadata <- read_delim(file.path(data_path, dataset_name, metadata_file), 
                         delim = "\t", escape_double = FALSE, 
                         trim_ws = TRUE, show_col_types = FALSE)
    
  return(list(ecs = ecs, mtbs = mtbs, mtb.map = mtb.map, metadata = metadata))
}

remove_rare_features <- function(feat_table, 
                                 filter_method = 'both', 
                                 prevalence_cutoff = 0.1, 
                                 avg_abundance_cutoff = 0.00001) {
  require(dplyr)
  
  # Argument verifications 
  if (prevalence_cutoff < 0 | prevalence_cutoff > 1) error('Provided an invalid prevalence_cutoff value')
  if (avg_abundance_cutoff < 0) error('Provided an invalid avg_abundance_cutoff value')
  
  # Initialize table with all current features
  new_feat_table <- feat_table
  n_samples <- nrow(feat_table)
  n_taxa_before_filter <- ncol(feat_table)-1
  
  # Prevalence calculations (number of non-zero values per feature)
  if (filter_method %in% c('prevalence', 'both')) {
    frequencies <- colSums(new_feat_table[,-1]>0, na.rm = TRUE) / n_samples
    new_feat_table <- new_feat_table[,c(TRUE, frequencies > prevalence_cutoff)]
  }
  
  # Average abundance calculations
  if (filter_method %in% c('avg_abundance', 'both')) {
    avg_abundances <- colSums(new_feat_table[,-1], na.rm = TRUE) / n_samples
    new_feat_table <- new_feat_table[,c(TRUE, avg_abundances > avg_abundance_cutoff)]
  }
  
  n_taxa_after_filter <- ncol(new_feat_table)-1
  message(n_taxa_before_filter-n_taxa_after_filter, ' of ',n_taxa_before_filter, ' features were dropped (too rare).')
  
  return(new_feat_table)
}

remove_unclassified_features <- function(feat_table, 
                                         unclassified_labels = c('UNGROUPED',
                                                                 'UNMAPPED',
                                                                 'd__Bacteria;__',
                                                                 'Unassigned;__',
                                                                 'd__Bacteria;__;__;__;__;__',
                                                                 'Unassigned;__;__;__;__;__')) {
  # Required libraries loading
  require(dplyr)
  n_feats_before_filter <- ncol(feat_table)-1
  
  # Filter
  new_feat_table <- feat_table %>% select(-any_of(unclassified_labels))
  
  # Print results
  n_feats_after_filter <- ncol(new_feat_table)-1
  message(n_feats_before_filter - n_feats_after_filter, ' of ',n_feats_before_filter, ' features were dropped (unidentified taxa/function).')
  
  return(new_feat_table)
}

tss_transform <- function(feat_table) {
  require(vegan)
  require(dplyr)
  relab_df <- decostand(feat_table %>% select(-1), method = 'total', MARGIN = 1)
  relab_df <- bind_cols(feat_table %>% select(1), relab_df)
  return(relab_df)
}

remove_unannotated_mtbs <- function(mtbs, mtb.map, annotation_columns = c('KEGG')) {
  n_feats_before_filter <- nrow(mtb.map)
  # Quick validation 
  if((ncol(mtbs) - 1 != nrow(mtb.map)) | (sum(! colnames(mtbs)[-1] %in% mtb.map$Compound) > 0)) 
    stop('Metabolite mapping file does not match mtb data')
  for (anot in annotation_columns)
    mtb.map <- mtb.map %>% filter(!is.na(get({{anot}})))
  mtbs <- mtbs %>% select(1, all_of(mtb.map$Compound))
  message(n_feats_before_filter - nrow(mtb.map), ' of ',n_feats_before_filter, ' features were dropped (no metabolite ID).')
  return(mtbs)
}

impute_missing_mtb_values <- function(mtbs) {
  require(janitor)
  
  # First remove constant columns
  n_feats_before_filter <- ncol(mtbs)-1
  mtbs <- remove_constant(mtbs, na.rm= TRUE)
  if (ncol(mtbs) - 1 < n_feats_before_filter) 
    message(n_feats_before_filter - (ncol(mtbs) - 1), ' of ',n_feats_before_filter, ' features were dropped (constant value).')
  
  # Now impute
  mtbs_imputed <- mtbs %>%
    mutate_at(-1, function(x) ifelse(x==0, NA, x)) %>%
    mutate_at(-1, function(x) ifelse(is.na(x), min(x, na.rm = T)/2, x)) 
  return(mtbs_imputed)
}

log_transform <- function(feat_table) {
  return(feat_table %>% mutate(across(-1, log1p)))
}

preprocess_ecs <- function(ecs) {
  ecs <- remove_unclassified_features(ecs)
  ecs <- tss_transform(ecs)
  ecs <- remove_rare_features(ecs)
  return(ecs)
}

preprocess_mtbs <- function(mtbs, mtb.map) {
  mtbs <- remove_unannotated_mtbs(mtbs, mtb.map)
  mtbs <- remove_rare_features(mtbs, filter_method = 'prevalence')
  mtbs <- impute_missing_mtb_values(mtbs) # Also removes constant columns
  mtbs <- log_transform(mtbs)
  return(mtbs)
}