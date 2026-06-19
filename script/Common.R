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
