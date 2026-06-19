# =====================================================
# Tears_DIA vs Tears_DDA: lecture pipeline playback
# =====================================================

# Packages (loading libraries) ----------

packages <- c("tidyverse", "patchwork", "scales", "pheatmap", "RColorBrewer", "ggrepel")

for (pkg in packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}

library(tidyverse)
library(patchwork)
library(scales)
library(pheatmap)
library(RColorBrewer)
library(ggrepel)

# Paths (specifying file paths / locations) --------

dia_dir       <- "D:/R/Tears_DIA"
fragpipe_dir  <- "D:/R/Tears_DDA"

dia_pg_file   <- file.path(dia_dir,      "Report_training_data.pg_matrix.tsv")
dia_pr_file   <- file.path(dia_dir,      "Report_training_data.pr_matrix.tsv")
dda_psm_file  <- file.path(fragpipe_dir, "psm.tsv")

out_dir <- "D:/R/output_figures"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Colours & theme --------------

col_dia  <- "#2F6DB3"
col_dda  <- "#E76F6A"
col_dark <- "#1F2937"

theme_pub <- function(base_size = 11) {
  theme_classic(base_size = base_size) +
    theme(
      text             = element_text(color = col_dark),
      axis.text        = element_text(color = col_dark),
      axis.title       = element_text(face  = "bold"),
      plot.title       = element_text(face  = "bold", hjust = 0.5),
      plot.subtitle    = element_text(hjust = 0.5, size = rel(0.85)),
      legend.title     = element_text(face  = "bold"),
      strip.text       = element_text(face  = "bold"),
      plot.margin      = margin(8, 8, 8, 8)
    )
}

# Helper functions (reading main file types, cleaning, matrix, etc.) ----

read_matrix <- function(path) {
  if (!file.exists(path)) stop("File not found: ", path)
  readr::read_tsv(path, show_col_types = FALSE, guess_max = 100000) %>%
    mutate(across(where(is.character), ~ na_if(.x, "")))
}

clean_uniprot_id <- function(x) {
  x <- as.character(x)
  pipe_id <- stringr::str_match(x, "\\|([^|]+)\\|")[, 2]
  x <- ifelse(!is.na(pipe_id), pipe_id, x)
  x <- stringr::str_split_fixed(x, "[;,]", 2)[, 1]
  x <- stringr::str_remove(x, "-\\d+$")
  stringr::str_trim(x)
}

clean_peptide_sequence <- function(x) {
  x <- as.character(x)
  has_flanking <- stringr::str_detect(x, "^[A-Z]\\..+\\.[A-Z]$")
  x <- ifelse(has_flanking,
              stringr::str_match(x, "^[A-Z]\\.(.+)\\.[A-Z]$")[, 2], x)
  x <- stringr::str_replace_all(x, "\\[[^\\]]*\\]", "")
  x <- stringr::str_replace_all(x, "\\([^\\)]*\\)", "")
  x <- stringr::str_replace_all(x, "[^A-Z]", "")
  stringr::str_trim(x)
}

detect_entity_col <- function(df, candidates) {
  hit <- intersect(candidates, names(df))
  if (length(hit) == 0) stop("Column not found from: ", paste(candidates, collapse=", "))
  hit[1]
}

detect_dia_sample_cols <- function(df, sample_regex) {
  nm  <- names(df)
  cols <- nm[stringr::str_detect(nm, regex(sample_regex, ignore_case = TRUE))]
  if (length(cols) == 0)
    stop("No DIA sample columns found with regex: ", sample_regex,
         "\nAvailable:\n", paste(nm, collapse = "\n"))
  cols
}

extract_dda_run <- function(psm_df) {
  from_file     <- if ("Spectrum File" %in% names(psm_df))
    stringr::str_extract(psm_df[["Spectrum File"]], "Pool_DDA_R[1-8]")
  else rep(NA_character_, nrow(psm_df))

  from_spectrum <- if ("Spectrum" %in% names(psm_df))
    stringr::str_extract(psm_df[["Spectrum"]], "Pool_DDA_R[1-8]")
  else rep(NA_character_, nrow(psm_df))

  dplyr::coalesce(from_file, from_spectrum)
}

filter_fragpipe_psm <- function(psm_df, q_cutoff = 0.01) {
  df <- psm_df
  if ("Is Decoy"       %in% names(df))
    df <- df %>% filter(is.na(.data[["Is Decoy"]])       | .data[["Is Decoy"]]       == FALSE)
  if ("Is Contaminant" %in% names(df))
    df <- df %>% filter(is.na(.data[["Is Contaminant"]]) | .data[["Is Contaminant"]] == FALSE)
  if ("Qvalue"         %in% names(df))
    df <- df %>% filter(!is.na(.data[["Qvalue"]]),          .data[["Qvalue"]] <= q_cutoff)
  df
}

make_obj_from_wide <- function(mat, method, level, sample_cols) {
  mat_long <- mat %>%
    pivot_longer(cols = all_of(sample_cols), names_to = "sample", values_to = "value") %>%
    mutate(method = method, level = level, detected = !is.na(value) & value > 0)
  list(wide = mat, long = mat_long, sample_cols = sample_cols, entity_col = "entity")
}

clean_dia_matrix <- function(df, entity_candidates, method, level,
                              sample_regex, entity_cleaner = identity) {
  entity_col  <- detect_entity_col(df, entity_candidates)
  sample_cols <- detect_dia_sample_cols(df, sample_regex)

  mat <- df %>%
    select(entity = all_of(entity_col), all_of(sample_cols)) %>%
    mutate(entity = entity_cleaner(entity)) %>%
    filter(!is.na(entity), entity != "") %>%
    mutate(across(all_of(sample_cols), ~ suppressWarnings(as.numeric(.x)))) %>%
    group_by(entity) %>%
    summarise(across(all_of(sample_cols), ~ sum(.x, na.rm = TRUE)), .groups = "drop")

  make_obj_from_wide(mat, method = method, level = level, sample_cols = sample_cols)
}

build_dda_from_psm <- function(psm_df, level = c("Protein", "Peptide")) {
  level            <- match.arg(level)
  expected_samples <- paste0("Pool_DDA_R", 1:8)

  psm_df <- psm_df %>%
    mutate(sample = extract_dda_run(.)) %>%
    filter(!is.na(sample), sample %in% expected_samples)

  if (level == "Protein") {
    entity_col <- detect_entity_col(psm_df, c("Protein ID", "Protein", "Mapped Proteins"))
    count_df   <- psm_df %>%
      mutate(entity = clean_uniprot_id(.data[[entity_col]])) %>%
      filter(!is.na(entity), entity != "") %>%
      count(entity, sample, name = "value")
  } else {
    entity_col <- detect_entity_col(psm_df, c("Peptide", "Modified Peptide", "Extended Peptide"))
    count_df   <- psm_df %>%
      mutate(entity = clean_peptide_sequence(.data[[entity_col]])) %>%
      filter(!is.na(entity), entity != "") %>%
      count(entity, sample, name = "value")
  }

  mat <- count_df %>%
    tidyr::pivot_wider(names_from = sample, values_from = value, values_fill = 0)

  missing_samples <- setdiff(expected_samples, names(mat))
  for (s in missing_samples) mat[[s]] <- 0

  mat <- mat %>% select(entity, all_of(expected_samples)) %>% arrange(entity)
  make_obj_from_wide(mat, method = "DDA", level = level, sample_cols = expected_samples)
}

summarise_identification <- function(obj, min_replicates = 4) {
  long   <- obj$long
  n_reps <- length(unique(long$sample))

  entity_stats <- long %>%
    group_by(method, level, entity) %>%
    summarise(
      n_present  = sum(detected),
      mean_value = mean(value[detected], na.rm = TRUE),
      cv = {
        x <- value[detected]
        if (length(x) >= 2 && mean(x, na.rm = TRUE) > 0)
          100 * sd(x, na.rm = TRUE) / mean(x, na.rm = TRUE)
        else NA_real_
      },
      .groups = "drop"
    )

  unfiltered_total       <- entity_stats %>% filter(n_present >= 1)            %>% nrow()
  filtered_total         <- entity_stats %>% filter(n_present >= min_replicates) %>% nrow()
  avg_per_rep_unfiltered <- long %>% filter(detected) %>%
    group_by(sample) %>% summarise(n = n_distinct(entity)) %>% pull(n) %>% mean()

  filtered_entities      <- entity_stats %>% filter(n_present >= min_replicates) %>% pull(entity)
  avg_per_rep_filtered   <- long %>%
    filter(entity %in% filtered_entities, detected) %>%
    group_by(sample) %>% summarise(n = n_distinct(entity)) %>% pull(n) %>% mean()

  list(
    summary = tibble(
      method                 = unique(long$method),
      level                  = unique(long$level),
      n_replicates           = n_reps,
      unfiltered_total       = round(unfiltered_total, 1),
      unfiltered_avg_per_rep = round(avg_per_rep_unfiltered, 1),
      filtered_total         = round(filtered_total, 1),
      filtered_avg_per_rep   = round(avg_per_rep_filtered, 1)
    ),
    entity_stats = entity_stats
  )
}

# Plot functions ---------------------------------------------

plot_identification_panel <- function(summary_df, level_name, filtered = FALSE) {
  level_title <- ifelse(level_name == "Protein", "Proteins", "Peptides")
  ylab        <- paste("Number of", tolower(level_title))
  value_cols  <- if (!filtered)
    c(Unique = "unfiltered_total", `Avg./replicate` = "unfiltered_avg_per_rep")
  else
    c(Unique = "filtered_total",   `Avg./replicate` = "filtered_avg_per_rep")

  plot_df <- summary_df %>%
    filter(level == level_name) %>%
    select(method, !!!syms(value_cols)) %>%
    setNames(c("method", names(value_cols))) %>%
    pivot_longer(-method, names_to = "metric", values_to = "value") %>%
    mutate(method = factor(method, c("DIA","DDA")),
           metric = factor(metric, names(value_cols)))

  ggplot(plot_df, aes(metric, value, fill = method)) +
    geom_col(position = position_dodge(0.75), width = 0.65,
             color = "black", linewidth = 0.25) +
    geom_text(aes(label = round(value, 0)),
              position = position_dodge(0.75), vjust = -0.35,
              size = 3.8, fontface = "bold") +
    scale_fill_manual(values = c(DIA = col_dia, DDA = col_dda)) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
    labs(title = ifelse(filtered,
                        paste0(level_title, "\n(≥50% replicates)"),
                        level_title),
         x = NULL, y = ylab, fill = NULL) +
    theme_pub(12) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "bold"),
          legend.position = "right")
}

plot_completeness <- function(entity_stats_all, level_name) {
  df <- entity_stats_all %>%
    filter(level == level_name, n_present >= 1) %>%
    count(method, n_present) %>%
    group_by(method) %>%
    mutate(percent = 100 * n / sum(n), n_present = factor(n_present, 1:8)) %>%
    ungroup()

  ggplot(df, aes(method, percent, fill = n_present)) +
    geom_col(color = "black", linewidth = 0.2, width = 0.65) +
    scale_fill_manual(values = c("1"="#263238","2"="#8E44AD","3"="#17A2B8",
                                  "4"="#F1C40F","5"="#C0392B","6"="#27AE60",
                                  "7"="#E74C3C","8"="#2F6DB3"), drop = FALSE) +
    scale_y_continuous(limits = c(0,100), expand = c(0,0)) +
    labs(title = paste0(level_name,"s"), x = NULL,
         y = paste0("% ", tolower(level_name),"s detected"),
         fill = "Replicates\npresent") +
    theme_pub() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "bold"))
}

plot_cv_hist <- function(entity_stats_all, level_name) {
  df <- entity_stats_all %>%
    filter(level == level_name, n_present >= 4, !is.na(cv), is.finite(cv)) %>%
    mutate(cv_clip = pmin(cv, 50))

  med_df <- df %>%
    group_by(method) %>%
    summarise(median_cv = median(cv, na.rm = TRUE))

  ggplot(df, aes(cv_clip, fill = method)) +
    geom_histogram(bins = 35, color = "black", alpha = 0.65, position = "identity") +
    geom_vline(data = med_df, aes(xintercept = median_cv, color = method),
               linewidth = 0.8, linetype = "dashed") +
    geom_text(data = med_df,
              aes(x = median_cv, y = Inf,
                  label = paste0("Median: ", round(median_cv,1), "%"),
                  color = method),
              inherit.aes = FALSE, angle = 90, vjust = 1.5, hjust = 1.05,
              fontface = "bold", size = 3.2) +
    facet_wrap(~method, nrow = 1, scales = "free_y") +
    scale_fill_manual(values  = c(DIA = col_dia, DDA = col_dda)) +
    scale_color_manual(values = c(DIA = col_dia, DDA = col_dda)) +
    labs(title = paste0(level_name, " CV distribution"),
         x = "% CV (capped at 50%)", y = paste0(level_name, " count")) +
    theme_pub() + theme(legend.position = "none")
}

plot_cv_categories <- function(entity_stats_all, level_name) {
  df <- entity_stats_all %>%
    filter(level == level_name, n_present >= 4, !is.na(cv), is.finite(cv)) %>%
    mutate(cv_class = case_when(cv < 10 ~ "CV < 10%",
                                cv <= 20 ~ "CV 10–20%",
                                TRUE     ~ "CV > 20%"),
           cv_class = factor(cv_class, c("CV < 10%","CV 10–20%","CV > 20%"))) %>%
    count(method, cv_class) %>%
    group_by(method) %>%
    mutate(percent = 100 * n / sum(n)) %>%
    ungroup()

  ggplot(df, aes(method, percent, fill = cv_class)) +
    geom_col(color = "black", linewidth = 0.25, width = 0.65) +
    geom_text(aes(label = paste0(round(percent,1), "%\n(", n, ")")),
              position = position_stack(vjust = 0.5), size = 3, fontface = "bold") +
    scale_fill_manual(values = c("CV < 10%"="#4F74B8","CV 10–20%"="#F8766D","CV > 20%"="#4DB870")) +
    scale_y_continuous(limits = c(0,100), expand = c(0,0)) +
    labs(title = paste0(level_name,"s"), x = NULL,
         y = paste0("% ", tolower(level_name),"s"), fill = NULL) +
    theme_pub() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "bold"))
}

ellipse_df <- function(x0, y0, a, b, n = 200) {
  t <- seq(0, 2*pi, length.out = n)
  tibble(x = x0 + a*cos(t), y = y0 + b*sin(t))
}

plot_venn2 <- function(dia_set, dda_set, title = "Proteins") {
  common   <- length(intersect(dia_set, dda_set))
  dia_only <- length(setdiff(dia_set, dda_set))
  dda_only <- length(setdiff(dda_set, dia_set))

  ell <- bind_rows(
    ellipse_df(0,   0, 1.4, 0.85) %>% mutate(group = "DIA"),
    ellipse_df(1.3, 0, 1.1, 0.7)  %>% mutate(group = "DDA")
  )

  ggplot() +
    geom_polygon(data = ell, aes(x, y, group = group, fill = group),
                 alpha = 0.55, color = "black", linewidth = 0.6) +
    annotate("text", x = -0.55, y = 0,    label = dia_only, fontface = "bold", size = 4.5) +
    annotate("text", x =  0.67, y = 0,    label = common,   fontface = "bold", size = 4.5) +
    annotate("text", x =  1.8,  y = 0,    label = dda_only, fontface = "bold", size = 4.5) +
    annotate("text", x = -1.25, y = 0.95, label = "DIA",    fontface = "bold", size = 4) +
    annotate("text", x =  2.15, y = 0.85, label = "DDA",    fontface = "bold", size = 4) +
    scale_fill_manual(values = c(DIA = col_dia, DDA = col_dda)) +
    coord_equal() +
    labs(title = title) +
    theme_void(11) +
    theme(legend.position = "none",
          plot.title = element_text(face = "bold", hjust = 0.5))
}

plot_correlation <- function(dia_stats, dda_stats, level_name) {
  df <- dia_stats %>%
    select(entity, dia_mean = mean_value) %>%
    inner_join(dda_stats %>% select(entity, dda_mean = mean_value), by = "entity") %>%
    filter(dia_mean > 0, dda_mean > 0) %>%
    mutate(dia_log = log2(dia_mean / 1e5), dda_log = log2(dda_mean))

  if (nrow(df) < 3) stop("Not enough common entities for correlation: ", level_name)
  ct <- cor.test(df$dia_log, df$dda_log, method = "pearson")

  ggplot(df, aes(dia_log, dda_log)) +
    geom_point(shape = 21, size = 1.8, stroke = 0.35,
               color = col_dda, fill = alpha(col_dda, 0.25)) +
    geom_smooth(method = "lm", se = FALSE, color = col_dia, linewidth = 0.8) +
    annotate("text", x = min(df$dia_log), y = max(df$dda_log), hjust = 0, vjust = 1,
             label = paste0("r = ", round(ct$estimate, 3),
                            "\np = ", signif(ct$p.value, 3),
                            "\nn = ", nrow(df)),
             fontface = "bold", size = 3.5) +
    labs(title = paste0("Common ", tolower(level_name),"s"),
         x = "DIA log2(intensity / 100,000)",
         y = "DDA log2(PSM count)") +
    theme_pub()
}

# Heatmap function --------------------------------------------

plot_heatmap_dda_dia <- function(dia_obj, dda_obj, top_n = 50, out_path) {
  # Select proteins present in both datasets and detected in at least ≥4 replicates.
  dia_filtered <- dia_obj$long %>%
    group_by(entity) %>%
    filter(sum(detected) >= 4) %>%
    ungroup() %>%
    select(entity, sample, value) %>%
    mutate(method = "DIA")

  dda_filtered <- dda_obj$long %>%
    group_by(entity) %>%
    filter(sum(detected) >= 4) %>%
    ungroup() %>%
    select(entity, sample, value) %>%
    mutate(method = "DDA")

  common_proteins <- intersect(
    unique(dia_filtered$entity),
    unique(dda_filtered$entity)
  )

  # Select the top N most variable proteins (by standard deviation across all DIA replicates).
  top_proteins <- dia_filtered %>%
    filter(entity %in% common_proteins) %>%
    group_by(entity) %>%
    summarise(var = var(log2(value + 1), na.rm = TRUE)) %>%
    slice_max(var, n = top_n) %>%
    pull(entity)

  # Build matrix: rows = proteins, cols = DIA_R1..R8 | DDA_R1..R8
  dia_mat <- dia_obj$wide %>%
    filter(entity %in% top_proteins) %>%
    column_to_rownames("entity") %>%
    as.matrix()
  colnames(dia_mat) <- paste0("DIA_R", seq_len(ncol(dia_mat)))

  dda_mat <- dda_obj$wide %>%
    filter(entity %in% top_proteins) %>%
    column_to_rownames("entity") %>%
    as.matrix()
  colnames(dda_mat) <- paste0("DDA_R", seq_len(ncol(dda_mat)))

  combined <- cbind(log2(dia_mat[top_proteins, ] + 1),
                    log2(dda_mat[top_proteins, ] + 1))

  # Scale rows (z-score)
  combined_scaled <- t(scale(t(combined)))

  # Annotation for columns
  ann_col <- data.frame(
    Method = c(rep("DIA", ncol(dia_mat)), rep("DDA", ncol(dda_mat))),
    row.names = colnames(combined_scaled)
  )
  ann_colors <- list(Method = c(DIA = col_dia, DDA = col_dda))

  png(out_path, width = 12, height = 10, units = "in", res = 300)
  pheatmap(
    combined_scaled,
    annotation_col    = ann_col,
    annotation_colors = ann_colors,
    color             = colorRampPalette(rev(brewer.pal(9, "RdBu")))(100),
    cluster_cols      = FALSE,
    show_colnames     = TRUE,
    show_rownames     = nrow(combined_scaled) <= 60,
    fontsize_row      = 6,
    fontsize_col      = 8,
    border_color      = NA,
    main              = paste0("Top ", top_n, " variable proteins — DIA vs DDA\n(z-scored log2 intensity)")
  )
  dev.off()
  message("Heatmap saved to: ", out_path)
}

# PCA function -----------------------

plot_pca_dda_dia <- function(dia_obj, dda_obj, out_path, min_replicates = 4) {
  
  # filter to proteins detected in >= min_replicates in BOTH datasets
  dia_keep <- dia_obj$long %>%
    group_by(entity) %>%
    filter(sum(detected, na.rm = TRUE) >= min_replicates) %>%
    pull(entity) %>% unique()
  
  dda_keep <- dda_obj$long %>%
    group_by(entity) %>%
    filter(sum(detected, na.rm = TRUE) >= min_replicates) %>%
    pull(entity) %>% unique()
  
  common_proteins <- intersect(dia_keep, dda_keep)
  if (length(common_proteins) < 5)
    stop("Too few common proteins for PCA (n = ", length(common_proteins), ")")
  
  # build log2 matrices: rows = proteins, cols = samples
  dia_mat <- dia_obj$wide %>%
    filter(entity %in% common_proteins) %>%
    column_to_rownames("entity") %>%
    select(all_of(dia_obj$sample_cols)) %>%
    as.matrix()
  colnames(dia_mat) <- paste0("DIA_R", seq_len(ncol(dia_mat)))
  
  dda_mat <- dda_obj$wide %>%
    filter(entity %in% common_proteins) %>%
    column_to_rownames("entity") %>%
    select(all_of(dda_obj$sample_cols)) %>%
    as.matrix()
  colnames(dda_mat) <- paste0("DDA_R", seq_len(ncol(dda_mat)))
  
  combined <- cbind(log2(dia_mat[common_proteins, ] + 1),
                    log2(dda_mat[common_proteins, ] + 1))
  
  # replace any remaining NA
  row_medians <- apply(combined, 1, median, na.rm = TRUE)
  for (i in seq_len(nrow(combined))) {
    bad <- !is.finite(combined[i, ])
    if (any(bad)) combined[i, bad] <- row_medians[i]
  }
  combined <- combined[apply(combined, 1, function(x) all(is.finite(x))), ]
  message(sprintf("Proteins after imputation: %d", nrow(combined)))
  
  # PCA: samples as rows
  # prcomp expects samples in rows, features in columns
  pca_res <- prcomp(t(combined), center = TRUE, scale. = TRUE)
  
  # variance explained
  var_exp  <- summary(pca_res)$importance["Proportion of Variance", ]
  pct      <- round(var_exp * 100, 1)
  
  cat("\n─────────────────────────────────────────\n")
  cat("PCA variance explained (protein-level, DIA + DDA merged):\n")
  for (i in 1:min(5, length(pct))) {
    cat(sprintf("  PC%d: %.1f%%\n", i, pct[i]))
  }
  cat(sprintf("  PC1–PC5 cumulative: %.1f%%\n",
              sum(pct[1:min(5, length(pct))])))
  cat("─────────────────────────────────────────\n")
  
  # build scores data frame for plotting
  scores <- as.data.frame(pca_res$x[, 1:min(5, ncol(pca_res$x))]) %>%
    rownames_to_column("sample") %>%
    mutate(method = if_else(str_starts(sample, "DIA"), "DIA", "DDA"))
  
  # scree bar (PC1–PC5)
  scree_df <- tibble(
    PC      = paste0("PC", 1:min(5, length(pct))),
    var_pct = pct[1:min(5, length(pct))]
  ) %>% mutate(PC = factor(PC, PC))
  
  p_scree <- ggplot(scree_df, aes(PC, var_pct)) +
    geom_col(fill = "#4F74B8", color = "black", linewidth = 0.3, width = 0.65) +
    geom_text(aes(label = paste0(var_pct, "%")),
              vjust = -0.4, fontface = "bold", size = 3.8) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
    labs(title = "Scree plot (PC1–PC5)",
         x = NULL, y = "Variance explained (%)") +
    theme_pub(11)
  
  # PC1, PC2, PC3, PC4, PC5 scatter
  make_scatter <- function(xpc, ypc) {
    ggplot(scores, aes(.data[[xpc]], .data[[ypc]],
                       fill = method, label = sample)) +
      geom_hline(yintercept = 0, linetype = "dashed", color = "grey70") +
      geom_vline(xintercept = 0, linetype = "dashed", color = "grey70") +
      geom_point(shape = 21, size = 4.5, stroke = 0.6, color = "black") +
      geom_text_repel(size = 2.8, max.overlaps = 20, show.legend = FALSE,
                      box.padding = 0.4, segment.color = "grey50") +
      scale_fill_manual(values = c(DIA = col_dia, DDA = col_dda)) +
      labs(
        title = paste0(xpc, " vs ", ypc),
        x     = paste0(xpc, " (", pct[as.integer(sub("PC", "", xpc))], "%)"),
        y     = paste0(ypc, " (", pct[as.integer(sub("PC", "", ypc))], "%)"),
        fill  = "Method"
      ) +
      theme_pub(11)
  }
  
  p_pc12 <- make_scatter("PC1", "PC2")
  p_pc34 <- make_scatter("PC3", "PC4")
  p_pc15 <- make_scatter("PC1", "PC5")
  
  # Assemble figure
  fig_pca <- (p_pc12 | p_pc34 | p_pc15) / p_scree +
    plot_layout(heights = c(2, 1)) +
    plot_annotation(
      tag_levels = "A",
      title      = paste0("Figure 7: PCA — DIA vs DDA (", length(common_proteins),
                          " common proteins, log2 intensity)"),
      theme      = theme(plot.title = element_text(face = "bold", hjust = 0.5))
    )
  
  ggsave(out_path, fig_pca, width = 18, height = 11, dpi = 300)
  message("PCA figure saved to: ", out_path)
  
  invisible(list(pca = pca_res, scores = scores, var_pct = pct, n_proteins = nrow(combined)))
}

# Missing value / structure summary ----------------------

check_dataset_structure <- function(obj, label) {
  wide <- obj$wide
  n_proteins <- nrow(wide)
  n_samples  <- length(obj$sample_cols)
  vals       <- wide %>% select(all_of(obj$sample_cols)) %>% as.matrix()
  pct_missing <- round(100 * mean(is.na(vals) | vals == 0), 1)

  cat("\n─────────────────────────────────────────\n")
  cat("Dataset:", label, "\n")
  cat("Proteins / entities:", n_proteins, "\n")
  cat("Samples / replicates:", n_samples, "\n")
  cat("Columns:", paste(obj$sample_cols, collapse = ", "), "\n")
  cat("Missing / zero values:", pct_missing, "%\n")
  cat("─────────────────────────────────────────\n")
}

# Read data -----------------------------------------
message("Reading DIA-NN data …")
dia_pg_raw <- read_matrix(dia_pg_file)
dia_pr_raw <- read_matrix(dia_pr_file)

dia_protein <- clean_dia_matrix(
  dia_pg_raw,
  entity_candidates = c("Protein.Group", "Protein.Ids", "Genes", "Protein.Names"),
  method = "DIA", level = "Protein",
  sample_regex   = "Pool_DIA_R[1-8]",
  entity_cleaner = clean_uniprot_id
)

dia_peptide <- clean_dia_matrix(
  dia_pr_raw,
  entity_candidates = c("Stripped.Sequence", "Modified.Sequence", "Precursor.Id"),
  method = "DIA", level = "Peptide",
  sample_regex   = "Pool_DIA_R[1-8]",
  entity_cleaner = clean_peptide_sequence
)

message("Reading FragPipe DDA data …")
psm_dda_raw <- read_matrix(dda_psm_file)
message("Raw PSM rows: ", nrow(psm_dda_raw))

psm_dda <- filter_fragpipe_psm(psm_dda_raw, q_cutoff = 0.01) %>%
  mutate(sample = extract_dda_run(.)) %>%
  filter(!is.na(sample), str_detect(sample, "Pool_DDA_R[1-8]"))
message("Filtered PSM rows: ", nrow(psm_dda))

dda_protein <- build_dda_from_psm(psm_dda, level = "Protein")
dda_peptide <- build_dda_from_psm(psm_dda, level = "Peptide")

# Structure check -----------------------------------

check_dataset_structure(dia_protein, "DIA — Protein level")
check_dataset_structure(dia_peptide, "DIA — Peptide level")
check_dataset_structure(dda_protein, "DDA — Protein level")
check_dataset_structure(dda_peptide, "DDA — Peptide level")

# Summarise -------------------------------------------

dia_protein_sum <- summarise_identification(dia_protein, min_replicates = 4)
dia_peptide_sum <- summarise_identification(dia_peptide, min_replicates = 4)
dda_protein_sum <- summarise_identification(dda_protein, min_replicates = 4)
dda_peptide_sum <- summarise_identification(dda_peptide, min_replicates = 4)

all_summaries    <- bind_rows(dia_protein_sum$summary, dia_peptide_sum$summary,
                               dda_protein_sum$summary, dda_peptide_sum$summary)
all_entity_stats <- bind_rows(dia_protein_sum$entity_stats, dia_peptide_sum$entity_stats,
                               dda_protein_sum$entity_stats, dda_peptide_sum$entity_stats)

print(all_summaries)
write_csv(all_summaries,    file.path(out_dir, "identification_summary.csv"))
write_csv(all_entity_stats, file.path(out_dir, "entity_cv_summary.csv"))

# Figure 2: Identification counts -----------------------

fig2 <- (plot_identification_panel(all_summaries, "Protein", FALSE) |
          plot_identification_panel(all_summaries, "Peptide", FALSE)) /
         (plot_identification_panel(all_summaries, "Protein", TRUE)  |
          plot_identification_panel(all_summaries, "Peptide", TRUE)) +
  plot_annotation(tag_levels = "A",
                  title = "Figure 2: Identification counts — DIA vs DDA",
                  theme = theme(plot.title = element_text(face = "bold", hjust = 0.5)))

ggsave(file.path(out_dir, "Figure2_identification_counts.png"), fig2,
       width = 10, height = 8, dpi = 300)
message("Figure 2 saved.")

# Figure 3: Overlap (Venn) & Correlation --------------

dia_prot_set   <- dia_protein_sum$entity_stats %>% filter(n_present >= 1) %>% pull(entity)
dda_prot_set   <- dda_protein_sum$entity_stats %>% filter(n_present >= 1) %>% pull(entity)
dia_pept_set   <- dia_peptide_sum$entity_stats %>% filter(n_present >= 1) %>% pull(entity)
dda_pept_set   <- dda_peptide_sum$entity_stats %>% filter(n_present >= 1) %>% pull(entity)
dia_prot_set_f <- dia_protein_sum$entity_stats %>% filter(n_present >= 4) %>% pull(entity)
dda_prot_set_f <- dda_protein_sum$entity_stats %>% filter(n_present >= 4) %>% pull(entity)
dia_pept_set_f <- dia_peptide_sum$entity_stats %>% filter(n_present >= 4) %>% pull(entity)
dda_pept_set_f <- dda_peptide_sum$entity_stats %>% filter(n_present >= 4) %>% pull(entity)

fig3 <- (plot_venn2(dia_prot_set,   dda_prot_set,   "Proteins (all)")       |
          plot_venn2(dia_pept_set,   dda_pept_set,   "Peptides (all)"))       /
         (plot_correlation(dia_protein_sum$entity_stats, dda_protein_sum$entity_stats, "Protein") |
          plot_correlation(dia_peptide_sum$entity_stats, dda_peptide_sum$entity_stats, "Peptide")) /
         (plot_venn2(dia_prot_set_f, dda_prot_set_f, "Proteins (≥4 reps)")   |
          plot_venn2(dia_pept_set_f, dda_pept_set_f, "Peptides (≥4 reps)")) +
  plot_annotation(tag_levels = "A",
                  title = "Figure 3: Overlap & Correlation",
                  theme = theme(plot.title = element_text(face = "bold", hjust = 0.5)))

ggsave(file.path(out_dir, "Figure3_overlap_correlation.png"), fig3,
       width = 10, height = 13, dpi = 300)
message("Figure 3 saved.")

# Figure 4: Data completeness -----------------------

fig4 <- (plot_completeness(all_entity_stats, "Protein") |
          plot_completeness(all_entity_stats, "Peptide")) +
  plot_annotation(tag_levels = "A",
                  title = "Figure 4: Data Completeness",
                  theme = theme(plot.title = element_text(face = "bold", hjust = 0.5)))

ggsave(file.path(out_dir, "Figure4_data_completeness.png"), fig4,
       width = 9, height = 5, dpi = 300)
message("Figure 4 saved.")

# Figure 5: CV reproducibility ----------------------

fig5 <- (plot_cv_hist(all_entity_stats, "Protein") |
          plot_cv_hist(all_entity_stats, "Peptide")) /
         (plot_cv_categories(all_entity_stats, "Protein") |
          plot_cv_categories(all_entity_stats, "Peptide")) +
  plot_annotation(tag_levels = "A",
                  title = "Figure 5: Reproducibility (CV)",
                  theme = theme(plot.title = element_text(face = "bold", hjust = 0.5)))

ggsave(file.path(out_dir, "Figure5_reproducibility_CV.png"), fig5,
       width = 11, height = 8, dpi = 300)
message("Figure 5 saved.")

# Figure 6: Heatmap DDA vs DIA -------------------------

plot_heatmap_dda_dia(
  dia_obj  = dia_protein,
  dda_obj  = dda_protein,
  top_n    = 50,
  out_path = file.path(out_dir, "Figure6_heatmap_DIA_vs_DDA.png")
)

# Figure 7: PCA DIA vs DDA ------------------------------

pca_result <- plot_pca_dda_dia(
  dia_obj  = dia_protein,
  dda_obj  = dda_protein,
  out_path = file.path(out_dir, "Figure7_PCA_DIA_vs_DDA.png")
)

message("\n✓ All figures saved to: ", out_dir)
message("Done.")
