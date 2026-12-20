args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 12L) {
  stop(
    paste(
      "Usage: Rscript run_stage7_enricher_from_stage6.R",
      "<assignment_tsv> <output_dir> <branch_label> <gate_label>",
      "<nonlinker_threshold|-1> <linker_threshold|-1>",
      "<go_dir> <kegg_dir> <kegg_id_map_or_NA>",
      "<loc_term2gene_or_NA> <loc_term2name_or_NA> <loc_label>"
    )
  )
}

assignment_path <- normalizePath(args[[1]], mustWork = TRUE)
output_dir <- args[[2]]
branch_label <- args[[3]]
gate_label <- args[[4]]
non_thr <- as.integer(args[[5]])
link_thr <- as.integer(args[[6]])
go_dir <- normalizePath(args[[7]], mustWork = TRUE)
kegg_dir <- normalizePath(args[[8]], mustWork = TRUE)
kegg_id_map_path <- args[[9]]
loc_t2g_path <- args[[10]]
loc_t2n_path <- args[[11]]
loc_label <- args[[12]]

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(dplyr)
  library(readr)
  library(tibble)
  library(stringr)
  library(tidyr)
})

normalize_gene <- function(x) {
  x <- replace_na(as.character(x), "")
  x <- str_trim(x)
  x <- str_replace(x, "\\.\\d+$", "")
  x <- str_replace(x, "^cds-", "")
  x <- str_replace(x, "^ath:", "")
  x
}

compute_length_gate <- function(df, gate_label, non_thr, link_thr) {
  if (gate_label == "no_length") {
    return(rep(TRUE, nrow(df)))
  }
  is_linker <- df$position_class_human10 == "Linker IDR"
  (is_linker & df$length >= link_thr) | (!is_linker & df$length >= non_thr)
}

read_term_tables <- function(term2gene_path, term2name_path) {
  t2g <- readr::read_tsv(term2gene_path, show_col_types = FALSE) %>%
    transmute(term = as.character(term), gene = normalize_gene(gene)) %>%
    filter(term != "", gene != "") %>%
    distinct()
  t2n <- readr::read_tsv(term2name_path, show_col_types = FALSE) %>%
    transmute(term = as.character(term), name = as.character(name)) %>%
    filter(term != "", name != "") %>%
    distinct()
  list(
    t2g = readr::read_tsv(term2gene_path, show_col_types = FALSE) %>%
      transmute(term = as.character(term), gene = normalize_gene(gene)) %>%
      filter(term != "", gene != "") %>%
      distinct(),
    t2n = t2n,
    term_n = n_distinct(t2g$term)
  )
}

run_enricher_single <- function(cluster_label, cluster_genes, universe_genes, t2g, t2n) {
  tested <- sort(unique(cluster_genes[cluster_genes %in% universe_genes]))
  if (length(tested) < 10L) {
    return(list(
      status = "not_tested",
      tested_gene_n = length(tested),
      result = tibble()
    ))
  }

  fit <- tryCatch(
    clusterProfiler::enricher(
      gene = tested,
      universe = universe_genes,
      TERM2GENE = t2g,
      TERM2NAME = t2n,
      pAdjustMethod = "BH",
      pvalueCutoff = 0.05,
      qvalueCutoff = 0.05,
      minGSSize = 10,
      maxGSSize = 500
    ),
    error = function(e) e
  )

  if (inherits(fit, "error")) {
    return(list(
      status = "error",
      tested_gene_n = length(tested),
      result = tibble(
        cluster_label = cluster_label,
        error_message = conditionMessage(fit)
      )
    ))
  }

  res_tbl <- as_tibble(as.data.frame(fit))
  if (nrow(res_tbl) == 0L) {
    return(list(
      status = "no_significant_terms",
      tested_gene_n = length(tested),
      result = tibble()
    ))
  }

  res_tbl <- res_tbl %>%
    mutate(
      cluster_label = cluster_label,
      tested_gene_n = length(tested)
    ) %>%
    select(cluster_label, tested_gene_n, everything())

  list(
    status = "significant",
    tested_gene_n = length(tested),
    result = res_tbl
  )
}

run_source <- function(filtered_tbl, source_label, t2g, t2n, gene_col = "gene_id") {
  source_genes <- sort(unique(t2g$gene))
  source_tbl <- filtered_tbl %>%
    filter(.data[[gene_col]] %in% source_genes)

  universe_genes <- source_tbl %>%
    distinct(.data[[gene_col]]) %>%
    arrange(.data[[gene_col]]) %>%
    pull(.data[[gene_col]])

  cluster_gene_sets <- source_tbl %>%
    group_by(cluster_label) %>%
    summarise(gene_ids = list(sort(unique(.data[[gene_col]]))), .groups = "drop")

  status_rows <- list()
  result_rows <- list()
  for (i in seq_len(nrow(cluster_gene_sets))) {
    cl <- cluster_gene_sets$cluster_label[[i]]
    genes <- cluster_gene_sets$gene_ids[[i]]
    res <- run_enricher_single(cl, genes, universe_genes, t2g, t2n)
    status_rows[[i]] <- tibble(
      source = source_label,
      cluster_label = cl,
      status = res$status,
      tested_gene_n = res$tested_gene_n
    )
    if (nrow(res$result) > 0L) {
      result_rows[[i]] <- res$result %>% mutate(source = source_label)
    }
  }

  list(
    source_label = source_label,
    filtered_subset_gene_n = n_distinct(filtered_tbl[[gene_col]]),
    filtered_annotation_row_n = nrow(source_tbl),
    universe_n = length(universe_genes),
    source_gene_n = length(source_genes),
    term_n = n_distinct(t2g$term),
    tested_cluster_n = n_distinct(cluster_gene_sets$cluster_label),
    cluster_gene_sets = cluster_gene_sets %>%
      mutate(
        source = source_label,
        gene_n = vapply(gene_ids, length, integer(1)),
        gene_list = vapply(gene_ids, function(x) paste(x, collapse = ";"), character(1))
      ) %>%
      select(source, cluster_label, gene_n, gene_list),
    status_tbl = bind_rows(status_rows),
    result_tbl = bind_rows(result_rows)
  )
}

assignment_tbl <- readr::read_tsv(assignment_path, show_col_types = FALSE) %>%
  mutate(
    gene_id = normalize_gene(gene_id),
    cluster_id = as.integer(assigned_cluster),
    cluster_label = paste0("Cluster_", sprintf("%02d", cluster_id)),
    d_min_ge_1_5 = as.logical(d_min_ge_1_5)
  )

assignment_tbl$pass_length_gate <- compute_length_gate(assignment_tbl, gate_label, non_thr, link_thr)
assignment_tbl$pass_stage7_subset <- assignment_tbl$d_min_ge_1_5 & assignment_tbl$pass_length_gate

if (!identical(kegg_id_map_path, "NA")) {
  kegg_id_map <- readr::read_tsv(normalizePath(kegg_id_map_path, mustWork = TRUE), show_col_types = FALSE) %>%
    transmute(
      gene_id = normalize_gene(gene_id),
      kegg_key = normalize_gene(kegg_key)
    ) %>%
    filter(gene_id != "", kegg_key != "") %>%
    distinct()
  assignment_tbl <- assignment_tbl %>% left_join(kegg_id_map, by = "gene_id")
} else {
  assignment_tbl <- assignment_tbl %>% mutate(kegg_key = gene_id)
}

filtered_tbl <- assignment_tbl %>%
  filter(pass_stage7_subset, gene_id != "")

go_bp <- read_term_tables(file.path(go_dir, "goslim_plant_bp_term2gene.tsv"), file.path(go_dir, "goslim_plant_bp_term2name.tsv"))
go_mf <- read_term_tables(file.path(go_dir, "goslim_plant_mf_term2gene.tsv"), file.path(go_dir, "goslim_plant_mf_term2name.tsv"))
go_cc <- read_term_tables(file.path(go_dir, "goslim_plant_cc_term2gene.tsv"), file.path(go_dir, "goslim_plant_cc_term2name.tsv"))
kegg <- read_term_tables(file.path(kegg_dir, "kegg_term2gene.tsv"), file.path(kegg_dir, "kegg_term2name.tsv"))

go_bp_res <- run_source(filtered_tbl, "GO_BP", go_bp$t2g, go_bp$t2n, gene_col = "gene_id")
go_mf_res <- run_source(filtered_tbl, "GO_MF", go_mf$t2g, go_mf$t2n, gene_col = "gene_id")
go_cc_res <- run_source(filtered_tbl, "GO_CC", go_cc$t2g, go_cc$t2n, gene_col = "gene_id")
kegg_res <- run_source(filtered_tbl, "KEGG", kegg$t2g, kegg$t2n, gene_col = "kegg_key")

loc_res <- NULL
if (!identical(loc_t2g_path, "NA") && !identical(loc_t2n_path, "NA")) {
  loc <- read_term_tables(normalizePath(loc_t2g_path, mustWork = TRUE), normalizePath(loc_t2n_path, mustWork = TRUE))
  loc_res <- run_source(filtered_tbl, loc_label, loc$t2g, loc$t2n, gene_col = "gene_id")
}

readr::write_tsv(go_bp_res$result_tbl, file.path(output_dir, "go_bp_enrichment_all_clusters.tsv"), na = "")
readr::write_tsv(go_mf_res$result_tbl, file.path(output_dir, "go_mf_enrichment_all_clusters.tsv"), na = "")
readr::write_tsv(go_cc_res$result_tbl, file.path(output_dir, "go_cc_enrichment_all_clusters.tsv"), na = "")
readr::write_tsv(kegg_res$result_tbl, file.path(output_dir, "kegg_enrichment_all_clusters.tsv"), na = "")
if (!is.null(loc_res)) {
  readr::write_tsv(loc_res$result_tbl, file.path(output_dir, "localization_enrichment_all_clusters.tsv"), na = "")
}

cluster_gene_sets_tbl <- bind_rows(
  go_bp_res$cluster_gene_sets,
  go_mf_res$cluster_gene_sets,
  go_cc_res$cluster_gene_sets,
  kegg_res$cluster_gene_sets,
  if (!is.null(loc_res)) loc_res$cluster_gene_sets else NULL
)
readr::write_tsv(cluster_gene_sets_tbl, file.path(output_dir, "cluster_gene_sets.tsv"), na = "")

status_tbl <- bind_rows(
  go_bp_res$status_tbl,
  go_mf_res$status_tbl,
  go_cc_res$status_tbl,
  kegg_res$status_tbl,
  if (!is.null(loc_res)) loc_res$status_tbl else NULL
) %>%
  mutate(branch_label = branch_label, gate_label = gate_label) %>%
  relocate(branch_label, gate_label, source, cluster_label)
readr::write_tsv(status_tbl, file.path(output_dir, "cluster_enrichment_test_status.tsv"), na = "")

source_summary_tbl <- bind_rows(
  tibble(source = "GO_BP", filtered_subset_gene_n = go_bp_res$filtered_subset_gene_n, universe_gene_n = go_bp_res$universe_n, annotation_gene_n = go_bp_res$source_gene_n, filtered_annotation_row_n = go_bp_res$filtered_annotation_row_n, term_n = go_bp_res$term_n, tested_cluster_n = go_bp_res$tested_cluster_n, significant_cluster_n = ifelse(nrow(go_bp_res$result_tbl) > 0L, n_distinct(go_bp_res$result_tbl$cluster_label), 0L), significant_row_n = nrow(go_bp_res$result_tbl)),
  tibble(source = "GO_MF", filtered_subset_gene_n = go_mf_res$filtered_subset_gene_n, universe_gene_n = go_mf_res$universe_n, annotation_gene_n = go_mf_res$source_gene_n, filtered_annotation_row_n = go_mf_res$filtered_annotation_row_n, term_n = go_mf_res$term_n, tested_cluster_n = go_mf_res$tested_cluster_n, significant_cluster_n = ifelse(nrow(go_mf_res$result_tbl) > 0L, n_distinct(go_mf_res$result_tbl$cluster_label), 0L), significant_row_n = nrow(go_mf_res$result_tbl)),
  tibble(source = "GO_CC", filtered_subset_gene_n = go_cc_res$filtered_subset_gene_n, universe_gene_n = go_cc_res$universe_n, annotation_gene_n = go_cc_res$source_gene_n, filtered_annotation_row_n = go_cc_res$filtered_annotation_row_n, term_n = go_cc_res$term_n, tested_cluster_n = go_cc_res$tested_cluster_n, significant_cluster_n = ifelse(nrow(go_cc_res$result_tbl) > 0L, n_distinct(go_cc_res$result_tbl$cluster_label), 0L), significant_row_n = nrow(go_cc_res$result_tbl)),
  tibble(source = "KEGG", filtered_subset_gene_n = kegg_res$filtered_subset_gene_n, universe_gene_n = kegg_res$universe_n, annotation_gene_n = kegg_res$source_gene_n, filtered_annotation_row_n = kegg_res$filtered_annotation_row_n, term_n = kegg_res$term_n, tested_cluster_n = kegg_res$tested_cluster_n, significant_cluster_n = ifelse(nrow(kegg_res$result_tbl) > 0L, n_distinct(kegg_res$result_tbl$cluster_label), 0L), significant_row_n = nrow(kegg_res$result_tbl)),
  if (!is.null(loc_res)) tibble(source = loc_label, filtered_subset_gene_n = loc_res$filtered_subset_gene_n, universe_gene_n = loc_res$universe_n, annotation_gene_n = loc_res$source_gene_n, filtered_annotation_row_n = loc_res$filtered_annotation_row_n, term_n = loc_res$term_n, tested_cluster_n = loc_res$tested_cluster_n, significant_cluster_n = ifelse(nrow(loc_res$result_tbl) > 0L, n_distinct(loc_res$result_tbl$cluster_label), 0L), significant_row_n = nrow(loc_res$result_tbl)) else NULL
) %>%
  mutate(
    membership_fraction_within_stage7_subset = ifelse(filtered_subset_gene_n > 0, universe_gene_n / filtered_subset_gene_n, 0),
    membership_rule = "annotation_list_membership_within_stage7_subset",
    p_adjust_method = "BH",
    pvalue_cutoff = 0.05,
    qvalue_cutoff = 0.05,
    min_gs_size = 10,
    max_gs_size = 500
  ) %>%
  mutate(branch_label = branch_label, gate_label = gate_label) %>%
  relocate(branch_label, gate_label, source)
readr::write_tsv(source_summary_tbl, file.path(output_dir, "source_universe_summary.tsv"), na = "")

run_metadata_tbl <- tibble(
  assignment_path = assignment_path,
  branch_label = branch_label,
  gate_label = gate_label,
  non_linker_threshold = ifelse(non_thr < 0L, NA_integer_, non_thr),
  linker_threshold = ifelse(link_thr < 0L, NA_integer_, link_thr),
  go_dir = go_dir,
  kegg_dir = kegg_dir,
  kegg_id_map_path = ifelse(identical(kegg_id_map_path, "NA"), NA_character_, kegg_id_map_path),
  localization_term2gene_path = ifelse(identical(loc_t2g_path, "NA"), NA_character_, loc_t2g_path),
  localization_term2name_path = ifelse(identical(loc_t2n_path, "NA"), NA_character_, loc_t2n_path),
  localization_label = ifelse(identical(loc_label, "NA"), NA_character_, loc_label),
  stage7_subset_row_n = nrow(filtered_tbl),
  stage7_subset_gene_n = n_distinct(filtered_tbl$gene_id),
  membership_rule = "length_gate_and_dmin_and_annotation_list_membership",
  p_adjust_method = "BH",
  pvalue_cutoff = 0.05,
  qvalue_cutoff = 0.05,
  min_gs_size = 10,
  max_gs_size = 500,
  added_item_2026_03_31 = TRUE
)
readr::write_tsv(run_metadata_tbl, file.path(output_dir, "run_metadata.tsv"), na = "")
capture.output(sessionInfo(), file = file.path(output_dir, "R_sessionInfo.txt"))

summary_lines <- c(
  paste0("# stage7 summary: ", branch_label, " / ", gate_label),
  "",
  paste0("- assignment_path: ", assignment_path),
  paste0("- branch_label: ", branch_label),
  paste0("- gate_label: ", gate_label),
  paste0("- non_linker_threshold: ", ifelse(non_thr < 0L, "NA", non_thr)),
  paste0("- linker_threshold: ", ifelse(link_thr < 0L, "NA", link_thr)),
  paste0("- filtered_idr_rows_after_dmin_and_gate: ", nrow(filtered_tbl)),
  paste0("- unique_filtered_genes: ", n_distinct(filtered_tbl$gene_id)),
  "",
  "## Source Summary",
  ""
)

source_lines <- source_summary_tbl %>%
  mutate(line = paste0("- ", source, ": universe=", universe_gene_n, ", annotation genes=", annotation_gene_n, ", significant rows=", significant_row_n)) %>%
  pull(line)

status_lines <- status_tbl %>%
  group_by(source, status) %>%
  summarise(n = n(), .groups = "drop") %>%
  mutate(line = paste0("- ", source, " / ", status, ": ", n)) %>%
  pull(line)

writeLines(c(summary_lines, source_lines, "", "## Test Status", "", status_lines), file.path(output_dir, "enrichment_summary.md"))
