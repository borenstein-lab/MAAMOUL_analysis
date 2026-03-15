# ==============================================================================
# Utility functions for computing node scores
# ==============================================================================

# See https://github.com/biobakery/biobakery/wiki/maaslin2#32-running-maaslin-2
run_maaslin2 <- function(feat_table, 
                         metadata, 
                         sample_id_column = 'Sample', 
                         metadata_cols_to_analyze = NULL,
                         metadata_cols_fix_effects = NULL,
                         metadata_cols_rand_effects = NULL,
                         output_dir = "MaAsLin2_output",
                         normalization_method = "TSS", # Relevant choices: TSS, CLR, NONE 
                         transformation_method = "LOG", # Relevant choices: LOG, AST (values between -1 and 1), NONE
                         analysis_method = "LM", # Relevant choices: LM, CPLM (compound poisson LM, use with transform = 'NONE')
                         quiet = TRUE) {
  
  require(tidyr)
  require(Maaslin2)
  require(dplyr)
  require(tibble)
  
  # If no metadata_cols_to_analyze provided, run the MaAsLin2 on all the metadata columns.
  if (is.null(metadata_cols_to_analyze))
    metadata_cols_to_analyze = colnames(metadata)
  
  # Check if metadata columns are discrete (1, 0 and NA).
  for (col in metadata_cols_to_analyze){ 
    if (length(unique(metadata[,col])) > 3)
      warning(paste0("Too many values in metadata in the ", col, " column"))
  }
  
  # Create output directory (will be deleted if not required).
  if (!dir.exists(output_dir))
    dir.create(output_dir)
  
  # Convert sample_id column to rownames for MaAsLin2 run.
  metadata <- metadata %>% remove_rownames %>% column_to_rownames(var=sample_id_column)
  feat_table <- feat_table %>% remove_rownames %>% column_to_rownames(var=sample_id_column)
  
  # Remove samples not in both tables, and order samples identically
  samples_to_include <- intersect(row.names(metadata), row.names(feat_table))
  metadata <- metadata[samples_to_include,]
  feat_table <- feat_table[samples_to_include,,drop=FALSE]
  if (!quiet) print(paste0('Found ', length(samples_to_include), ' samples shared between feature table and metadata'))
  
  # Check that all the metadata_cols_rand_effects are not in metadata_cols_to_analyze.
  for (rand_col in metadata_cols_rand_effects) {
    if (rand_col %in% metadata_cols_to_analyze)
      stop(paste0("Shared column between metadata_cols_rand_effects and metadata_cols_to_analyze: ", 
                  rand_col, "\nTry again with different metadata_cols_rand_effects!\n"))
  }
  if (!quiet)
    print(paste('Using random effects:', 
              ifelse(
                length(metadata_cols_rand_effects)==0, 
                "<none>", 
                paste(metadata_cols_rand_effects, collapse = ','))))
  
  # Check that all fixed effects and random effects are indeed in the metadata table
  for (colu in c(metadata_cols_fix_effects, metadata_cols_rand_effects)) {
    if (! colu %in% colnames(metadata)) stop(paste('Column', colu, ' (requested fixed/random effect) is missing from metadata table'))
  }
  
  # Go over fixed effects and perform one-hot encoding if needed
  fixed_cols_final_names <- c()
  for (fixed_col in metadata_cols_fix_effects) {
    
    # Validate that metadata_cols_fix_effects are not in metadata_cols_to_analyze.
    if (fixed_col %in% metadata_cols_to_analyze)
      stop(paste0("Shared column between metadata_cols_fix_effects and metadata_cols_to_analyze: ", 
                  fixed_col, "\nTry again with different metadata_cols_fix_effects!\n"))
    
    # Check if fixed column is numeric with less than 5 unique values or categorical. Perform one-hot encoding in these cases.
    if (((is.numeric(metadata[, fixed_col])) & 
         (n_distinct(metadata[, fixed_col]) < 5)) | 
        (!is.numeric(metadata[, fixed_col]))) {
      
      # Print a message if there are more than 5 categories in the metadata_cols_fix_effects because it might affect the FDR correction.
      if (n_distinct(metadata[[fixed_col]]) > 5)
        warning("Too many unique values in ", fixed_col, " column. It might affect the FDR correction and omit some significant results!")
      
      # Perform one-hot encoding for columns if they have more then 2 categories.
      # Note that one category is redundant in linear models so we use N_categories - 1 columns only
      if (n_distinct(metadata[[fixed_col]]) > 2) {
        if (!quiet) print(paste0("Performing one-hot encoding on ", fixed_col))
        fixed_cols_final_names <- c(fixed_cols_final_names, paste(fixed_col, unique(metadata[[fixed_col]]), sep = '_'))
        tmp_metadata_rownames <- rownames(metadata)
        metadata <- metadata %>% mutate(value = 1)  %>% spread(fixed_col, value,  fill = 0, sep = '_')
        rownames(metadata) <- tmp_metadata_rownames
        
        # Remove redundant columns
        redun_column <- last(fixed_cols_final_names)
        fixed_cols_final_names <- fixed_cols_final_names[fixed_cols_final_names != redun_column]
        metadata[[redun_column]] <- NULL
        
      } else { # Categorical with 2 values or less. One-hot is not needed 
        fixed_cols_final_names <- c(fixed_cols_final_names, fixed_col)
      }
      
    } else { # Numeric case, one-hot is not needed  
      fixed_cols_final_names <- c(fixed_cols_final_names, fixed_col)
    }
  }
  if (!quiet) print(paste('Using fixed effects:', paste(fixed_cols_final_names, collapse = ',')))
  
  # Rum MaAsLin2
  maaslin2_all_results <- data.frame() # Initialize
  
  for (col in metadata_cols_to_analyze) {
    if (!quiet) print(paste0('Working on column: ', col))
    
    # For multi-category variables, we run differential abundance separately for each pair of categories
    for (pair in combn(na.omit(unique(metadata[[col]])), 2, simplify = FALSE)) {
      
      # Keep only the two selected values (also drop missing values)
      tmp_metadata <- metadata[(!is.na(metadata[[col]])) & (metadata[[col]] %in% pair), ]
      
      # Get the final list of samples for which DA will be calculated
      samples_to_include <- intersect(row.names(tmp_metadata), row.names(feat_table))
      tmp_metadata <- tmp_metadata[samples_to_include,,drop=F]
      tmp_feat_table <- feat_table[samples_to_include,,drop=F]
      
      # Remove constant columns if exist
      tmp_metadata <- tmp_metadata[, apply(tmp_metadata, 2, n_distinct) > 1]
      
      # Fix column names if needed
      colnames(tmp_metadata) <- make.names(colnames(tmp_metadata))
      if (!is.null(metadata_cols_rand_effects))
        metadata_cols_rand_effects <- make.names(metadata_cols_rand_effects)
      
      suppressMessages({
        invisible(capture.output(tmp_results <- Maaslin2(
          input_data = tmp_feat_table, 
          input_metadata = tmp_metadata, 
          output = paste(output_dir, "/", col, sep=""),
          fixed_effects = make.names(c(col, fixed_cols_final_names)),
          random_effects = metadata_cols_rand_effects,
          normalization = normalization_method,
          transform = transformation_method,
          analysis_method = analysis_method,
          min_prevalence = 0,
          plot_scatter = FALSE,
          max_significance = 0.1,
          plot_heatmap = FALSE
        )))
      })
      
      tmp_results$results$pair_a <- as.character(pair[[1]])
      tmp_results$results$pair_b <- as.character(pair[[2]])
      
      # Save all results
      maaslin2_all_results <- bind_rows(
        maaslin2_all_results,
        tmp_results$results
      )
    }
  }
  
  # New FDR 
  maaslin2_all_results$FDR <- p.adjust(maaslin2_all_results$pval, 'fdr')
  
  # Return results only for columns in metadata_cols_to_analyze (and not in fixed effects).
  maaslin2_all_results <- maaslin2_all_results[maaslin2_all_results$metadata %in% metadata_cols_to_analyze, ]
  
  # Delete unneeded maaslin outputs
  unlink(output_dir, recursive=TRUE)
  return(maaslin2_all_results)
}

# A non-parametric alternative equivalent to linear regression models
get_rank_regression_F_test <- function(feat_table, 
                                      metadata, 
                                      sample_id_column = 'Sample', 
                                      metadata_cols_to_analyze = NULL,
                                      metadata_cols_fix_effects = NULL,
                                      quiet = TRUE) {
  require(dplyr)
  require(Rfit)
  require(rlme)
  
  # If no metadata_cols_to_analyze provided, run the MaAsLin2 on all the metadata columns.
  if (is.null(metadata_cols_to_analyze))
    metadata_cols_to_analyze = colnames(metadata)
  
  # Check if metadata columns are discrete (1, 0 and NA).
  for (col in metadata_cols_to_analyze){ 
    if (length(unique(metadata[,col])) > 3)
      warning(paste0("Too many values in metadata in the ", col, " column"))
  }
  
  # Remove samples not in both tables, and order samples identically
  samples_to_include <- intersect(metadata[[sample_id_column]], feat_table[[sample_id_column]])
  metadata <- metadata[metadata[[sample_id_column]] %in% samples_to_include,]
  feat_table <- feat_table[feat_table[[sample_id_column]] %in% samples_to_include,]
  if (!quiet) print(paste0('Found ', length(samples_to_include), ' samples shared between feature table and metadata'))
  
  # Go over fixed effects 
  fixed_cols_final_names <- c()
  for (fixed_col in metadata_cols_fix_effects) {
    
    # Validate that metadata_cols_fix_effects are not in metadata_cols_to_analyze.
    if (fixed_col %in% metadata_cols_to_analyze)
      stop(paste0("Shared column between metadata_cols_fix_effects and metadata_cols_to_analyze: ", 
                  fixed_col, "\nTry again with different metadata_cols_fix_effects!\n"))
    fixed_cols_final_names <- c(fixed_cols_final_names, fixed_col)
  }
  fixed_cols_final_names <- make.names(fixed_cols_final_names)
  
  # Place holder for rfit results
  rfit_all_results <- data.frame() # Initialize
  
  # Iterate over all metadata columns to analyze
  for (col in metadata_cols_to_analyze) {
    if (!quiet) print(paste0('Working on column: ', col))

    # Fix column names if needed
    tmp_df <- metadata %>% left_join(feat_table, by = sample_id_column)
    colnames(tmp_df) <- make.names(colnames(tmp_df))
    
    # Iterate over all features in feature table
    for (feat in make.names(names(feat_table))[-1]) {
      
      # Create formulas
      form_str_full <- paste(feat, paste(c(col, fixed_cols_final_names), collapse = ' + '), sep = ' ~ ')
      form_str_reduced <- paste(feat, paste(fixed_cols_final_names, collapse = ' + '), sep = ' ~ ')
      
      # Train rank-based models with and without the column of interest
      # (Initialize the full model at the reduced model fit, as recommended in Rfit package documentation)
      fit_reduced <- rfit(as.formula(form_str_reduced), data = tmp_df)
      fit_full <- rfit(as.formula(form_str_full), data = tmp_df, yhat0=fit_reduced$fitted)
      
      # Use an F-statistic to test the contribution of `col` to the model fit
      #  Note, drop.test cannot run when fitF$D1 >= fitR$D1 (see ?drop.test). 
      #  Due to rounding issues, this may also happen for fitR$D1-fitF$D1 < EPSILON.
      #  We give a P=1 score in these cases.
      if (fit_full$D1 < fit_reduced$D1) {
        tmp_results <- drop.test(fit_full, fit_reduced)
        Fstat = ifelse(is.na(tmp_results$`F`), NA, as.matrix(tmp_results$`F`)[1,1]) # rfit sometimes returns a matrix form and sometimes a single value, and so we first cast to matrix form
        Pval = ifelse(is.na(tmp_results$p.value), NA, as.matrix(tmp_results$p.value)[1,1])
      } else {
        Fstat = NA
        Pval = 1
      }
      
      # Save
      rfit_all_results <- bind_rows(
        rfit_all_results,
        data.frame(
          feature = feat,
          N = length(fit_full$y),
          Fstat = Fstat,
          P = Pval
        )
      )
    } # Done iterating over features from feat_table 
  } # Done iterating over metadata columns of interest
  
  # New FDR 
  rfit_all_results$FDR <- p.adjust(rfit_all_results$P, 'fdr')
  
  return(rfit_all_results)
}

# Main function
compute_da_scores <- function(feat_table, # Either table or path to tsv file
                              metadata, # Either table or path to tsv file
                              score_type,
                              study_group_col = 'Study.Group', 
                              sample_id_column = 'Sample',
                              metadata_cols_fix_effects = NULL,
                              metadata_cols_rand_effects = NULL,
                              null_dist = FALSE,
                              n_permutations_null_dist = ifelse(null_dist, 999, 1),
                              output_file = NULL) {
  
  require(readr)
  require(dplyr)
  
  # Argument validations
  if (! score_type %in% c('TSS_LM','CLR_LM','TSS_LOG_LM','NONE_LM','LOG_LM','RFIT'))
    stop('Invalid score_type requested')
  
  if (score_type == 'RFIT' & !is.null(metadata_cols_rand_effects))
    stop('Rfit does not support random effects')
  
  # 1.A. Read feature table
  if (is.character(feat_table)) {
    if (file.exists(feat_table)) {
      feat_table <- read_delim(feat_table, 
                               delim = "\t", escape_double = FALSE, 
                               trim_ws = TRUE, show_col_types = FALSE)
      print('Read feature table')
    } else stop('Feature table file does not exist: ', feat_table)
  }
  if (! sample_id_column %in% names(feat_table)) stop('Sample_id_column missing from feature table')
  
  # 1.B. Read metadata table
  if (is.character(metadata)) {
    if (file.exists(metadata)) {
      metadata <- read_delim(metadata, 
                             delim = "\t", escape_double = FALSE, 
                             trim_ws = TRUE, show_col_types = FALSE)
      print('Read metadata file')
    } else stop('Metadata file does not exist: ', metadata)
  }
  if (! sample_id_column %in% names(metadata)) stop('Sample_id_column missing from metadata table')
  if (! study_group_col %in% names(metadata)) stop('Study_group_col missing from feature table')
  if (n_distinct(metadata[[study_group_col]]) != 2) 
    stop('Study_group_col should have exactly 2 distinct values (corresponding to exactly two study groups)')
  
  # 1.C. Get only samples shared between feature table and metadata
  shared_samps <- intersect(feat_table[[sample_id_column]], metadata[[sample_id_column]])
  if (length(shared_samps) < 20) stop("Not enough shared samples between feature table and metadata")
  print(paste0('Keeping ', length(shared_samps), ' samples for analysis, shared between feature table and metadata'))
  feat_table <- feat_table[feat_table[[sample_id_column]] %in% shared_samps,]
  metadata <- metadata[metadata[[sample_id_column]] %in% shared_samps,]
  
  # 2. Compute scores
  print(paste0('Computing scores of type: ', score_type, ' for ', 
          ncol(feat_table)-1, ' features in the data'))
  
  # If no permutations requested, this runs once only on the true unpermuted data
  da_res <- list() # Place holder for multiple runs in case of permutation tests
  
  for (i in 1:n_permutations_null_dist) {
    # Print progress
    cat('.')
    if (i%%100==0) cat('\n')
    
    # Permute labels if required
    if (null_dist) metadata[[sample_id_column]] <- sample(metadata[[sample_id_column]])
    
    if (score_type == 'TSS_LM') {
      da <- run_maaslin2(
        feat_table, 
        metadata, 
        sample_id_column = sample_id_column, 
        metadata_cols_to_analyze = c(study_group_col),
        metadata_cols_fix_effects = metadata_cols_fix_effects,
        metadata_cols_rand_effects = metadata_cols_rand_effects,
        normalization_method = 'TSS',
        transformation_method = 'NONE'
      ) 
      # Extract only p-values/fdr's to serve as node scores
      da_res[[i]] <- da %>% select(feature, N, coef, stderr, pval, FDR)
      
    } else if (score_type == 'CLR_LM') {
      da <- run_maaslin2(
        feat_table, 
        metadata, 
        sample_id_column = sample_id_column, 
        metadata_cols_to_analyze = c(study_group_col),
        metadata_cols_fix_effects = metadata_cols_fix_effects,
        metadata_cols_rand_effects = metadata_cols_rand_effects,
        normalization_method = 'CLR',
        transformation_method = 'NONE'
      ) 
      
      # Extract only p-values/fdr's to serve as node scores
      da_res[[i]] <- da %>% select(feature, N, coef, stderr, pval, FDR)
      
    } else if (score_type == 'TSS_LOG_LM') {
      da <- run_maaslin2(
        feat_table, 
        metadata, 
        sample_id_column = sample_id_column, 
        metadata_cols_to_analyze = c(study_group_col),
        metadata_cols_fix_effects = metadata_cols_fix_effects,
        metadata_cols_rand_effects = metadata_cols_rand_effects,
        normalization_method = 'TSS',
        transformation_method = 'LOG'
      ) 
      
      # Extract only p-values/fdr's to serve as node scores
      da_res[[i]] <- da %>% select(feature, N, coef, stderr, pval, FDR)
      
    } else if (score_type == 'NONE_LM') {
      da <- run_maaslin2(
        feat_table, 
        metadata, 
        sample_id_column = sample_id_column, 
        metadata_cols_to_analyze = c(study_group_col),
        metadata_cols_fix_effects = metadata_cols_fix_effects,
        metadata_cols_rand_effects = metadata_cols_rand_effects,
        normalization_method = 'NONE',
        transformation_method = 'NONE'
      ) 
      
      # Extract only p-values/fdr's to serve as node scores
      da_res[[i]] <- da %>% select(feature, N, coef, stderr, pval, FDR)
      
    } else if (score_type == 'LOG_LM') {
      da <- run_maaslin2(
        feat_table, 
        metadata, 
        sample_id_column = sample_id_column, 
        metadata_cols_to_analyze = c(study_group_col),
        metadata_cols_fix_effects = metadata_cols_fix_effects,
        metadata_cols_rand_effects = metadata_cols_rand_effects,
        normalization_method = 'NONE',
        transformation_method = 'LOG'
      ) 
      
      # Extract only p-values/fdr's to serve as node scores
      da_res[[i]] <- da %>% select(feature, N, coef, stderr, pval, FDR)
      
    } else { #'RFIT'
      rfit_scores <- get_rank_regression_F_test(
        feat_table, 
        metadata, 
        sample_id_column = sample_id_column, 
        metadata_cols_to_analyze = c(study_group_col),
        metadata_cols_fix_effects = metadata_cols_fix_effects
      )
      da_res[[i]] <- rfit_scores %>% select(-Fstat) 
    }
    
    # 3. Add group means
    tmp <- feat_table %>% 
      left_join(metadata %>% select(all_of(c(sample_id_column, study_group_col))), by = sample_id_column) %>% 
      select(-1) %>% 
      pivot_longer(cols = -all_of(c(study_group_col)), names_to = 'feature') %>% 
      mutate(feature = make.names(feature)) %>%
      group_by_at(c(study_group_col, 'feature')) %>% 
      summarise(avg = mean(value), .groups='drop') %>%
      pivot_wider(id_cols = feature, names_from = all_of(study_group_col), values_from = avg, names_prefix = 'mean_value_')
    da_res[[i]] <- da_res[[i]] %>% left_join(tmp, by = 'feature')
    
  } # Completed permutations
  
  # 4. Organize final table
  if (length(da_res) == 1) {
    da_final <- da_res[[1]]
  } else {
    # Permutation case
    for (i in 1:n_permutations_null_dist) {
      names(da_res[[i]])[-(1:2)] <- paste(names(da_res[[i]])[-(1:2)], i, sep = '_')
    }
    da_final <- plyr::join_all(da_res, by=c('feature','N'), type='left')
  }
  
  # 5. Save to file
  if (!is.null(output_file)) {
    write_delim(da_final, output_file, delim = "\t")
    print(paste('Wrote scores to file:', output_file))
    return ()
  } else return (da_final)
}

add_mtb_mapping <- function(all_scores_mtbs, mtb_map, mtb_codes = c('KEGG')) {
  # Reorganize mapping table
  mtb_map <- mtb_map %>% 
    mutate(feature = make.names(Compound)) %>%
    select(all_of(c('feature', mtb_codes))) 
  
  # Add useful codes to scores table
  all_scores_mtbs2 <- all_scores_mtbs %>%
    left_join(mtb_map, by = "feature")
  
  # Sanity check
  if (nrow(all_scores_mtbs2) != nrow(all_scores_mtbs)) 
    stop('Error mapping metabolites. Check whether there are duplicated metabolites in either table.')
  
  return(all_scores_mtbs2)
}
