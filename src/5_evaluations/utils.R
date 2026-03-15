# Plotting functions for evaluations
plot_overview_per_setting <- function(settings_overview, plot_file) {
  tmp <- settings_overview %>% 
    mutate(permuted = Permutation_ID>0) %>%
    mutate(settings = paste0('Main settings:\n--------------------\n', gsub('__','\n',settings)))
  
  p <- ggplot(tmp %>% filter(!permuted), mapping = aes(x = dataset, y = n_reds_in_modules)) +
    geom_violin(data = tmp %>% filter(permuted),
                fill = 'grey', color = 'black', # draw_quantiles = c(0.25, 0.5, 0.75),
                scale = 'width', alpha = 0.5) +
    geom_point(size = 2.5, shape = 21, fill = 'firebrick', color = 'black') +
    facet_grid(~ settings) +
    theme_bw() +
    xlab(NULL) +
    ylab('Total number of anchor nodes\nincluded in final modules') +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 12)) +
    theme(plot.margin = margin(0.3,0.3,0.3,1.3, "cm")) +
    theme(strip.background = element_rect(fill = 'grey95'))
  ggsave(plot_file, p, width = 9.4, height = 4.5, dpi = 1200)
  log_info('Saved plot: ', plot_file)
}

plot_average_pvals_per_module_size <- function(
    modules_null, 
    modules_true, 
    OUT_DIR, 
    DATASET, 
    CHOSEN_SETTINGS
) {
  # Remove bins where there are <= 2 data points, to avoid ggplot warnings
  modules_null <- modules_null %>%
    group_by(n_total_bin) %>%
    filter(n() > 2) %>% 
    ungroup()
  
  # Prepare plot 
  p <- ggplot(modules_null, aes(x = -log10(mean_p_val))) +
    geom_density(
      alpha = 0.4, 
      fill = 'grey30',
      linewidth = 0.2
    ) +
    geom_vline(
      data = modules_true, 
      aes(xintercept = -log10(mean_p_val)), 
      color = 'firebrick', 
      alpha = 0.7,
      linewidth = 0.6
    ) +
    theme_bw() +
    scale_y_continuous(expand = c(0,0)) +
    ylab('Density') +
    xlab('Average p-value (-log10)') +
    coord_flip() +
    labs(subtitle = 'Module size (only nodes with p-values)') +
    facet_grid(~ n_total_bin) +
    theme(strip.background = element_blank()) +
    theme(strip.text = element_text(face = 'bold')) +
    theme(axis.text.x = element_blank()) +
    theme(axis.ticks.x = element_blank()) +
    theme(plot.subtitle = element_text(hjust = 0.5, color = 'grey40')) +
    theme(panel.grid.major = element_blank(), 
          panel.grid.minor = element_blank())
  
  plot_file <- file.path(OUT_DIR, DATASET, CHOSEN_SETTINGS, 
                         'module_results/avg_pvals_by_module_size.png')
  ggsave(plot_file, p, width = 6.7, height = 2.6, dpi = 1200)
  log_info('Saved plot: ', plot_file)
}

