#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(parallel)
  library(pvclust)
})

parse_args <- function(argv) {
  out <- list(
    `centroid-tsv` = NULL,
    `output-dir` = NULL,
    nboot = 1000L,
    seed = 1L,
    `au-threshold` = 0.95,
    `parallel-jobs` = 1L
  )
  i <- 1
  while (i <= length(argv)) {
    key <- argv[[i]]
    if (!startsWith(key, "--")) {
      stop(paste("Unexpected argument:", key))
    }
    if (i == length(argv)) {
      stop(paste("Missing value for", key))
    }
    value <- argv[[i + 1]]
    name <- sub("^--", "", key)
    if (!(name %in% names(out))) {
      stop(paste("Unknown option:", key))
    }
    out[[name]] <- value
    i <- i + 2
  }
  out$nboot <- as.integer(out$nboot)
  out$seed <- as.integer(out$seed)
  out$`au-threshold` <- as.numeric(out$`au-threshold`)
  out$`parallel-jobs` <- max(1L, as.integer(out$`parallel-jobs`))
  out
}

opt <- parse_args(commandArgs(trailingOnly = TRUE))
if (is.null(opt$`centroid-tsv`) || is.null(opt$`output-dir`)) {
  stop("--centroid-tsv and --output-dir are required")
}

outdir <- opt$`output-dir`
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

centroids <- read.delim(opt$`centroid-tsv`, check.names = FALSE, stringsAsFactors = FALSE)
if (!("community_id" %in% colnames(centroids))) {
  stop("centroid table must contain community_id")
}
feature_cols <- grep("^gin_", colnames(centroids), value = TRUE)
if (length(feature_cols) < 2) {
  stop("centroid table must contain gin_* feature columns")
}
if (nrow(centroids) < 3) {
  stop("pvclust requires at least 3 communities")
}

mat <- t(as.matrix(centroids[, feature_cols]))
storage.mode(mat) <- "double"
colnames(mat) <- centroids$community_id

cosine_dist <- function(x) {
  norms <- sqrt(colSums(x * x))
  norms[norms == 0] <- NA_real_
  sim <- crossprod(x) / outer(norms, norms)
  sim[is.na(sim)] <- 0
  sim[sim > 1] <- 1
  sim[sim < -1] <- -1
  as.dist(1 - sim)
}

set.seed(opt$seed)
cl <- NULL
if (opt$`parallel-jobs` > 1L) {
  cl <- makeCluster(opt$`parallel-jobs`)
}
pv <- tryCatch(
  {
    pvclust(
      mat,
      method.hclust = "average",
      method.dist = cosine_dist,
      nboot = opt$nboot,
      parallel = if (is.null(cl)) FALSE else cl
    )
  },
  finally = {
    if (!is.null(cl)) {
      stopCluster(cl)
    }
  }
)

saveRDS(pv, file.path(outdir, "pvclust_result.rds"))

pdf(file.path(outdir, "pvclust_dendrogram.pdf"), width = 9, height = 6)
plot(pv, main = "IFC merge pvclust: average linkage on 1 - cosine")
pvrect(pv, alpha = 1 - opt$`au-threshold`)
dev.off()

edges <- pv$edges
write.table(edges, file = file.path(outdir, "pvclust_edges.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

merge_mat <- pv$hclust$merge
labels <- pv$hclust$labels
branch_members <- vector("list", nrow(merge_mat))
for (i in seq_len(nrow(merge_mat))) {
  left <- merge_mat[i, 1]
  right <- merge_mat[i, 2]
  left_members <- if (left < 0) labels[-left] else branch_members[[left]]
  right_members <- if (right < 0) labels[-right] else branch_members[[right]]
  branch_members[[i]] <- sort(c(left_members, right_members))
}

branch_df <- data.frame(
  pv_branch_id = sprintf("PV_%03d", seq_len(nrow(merge_mat))),
  branch_index = seq_len(nrow(merge_mat)),
  si = edges$si,
  au = edges$au,
  bp = edges$bp,
  se_si = edges$se.si,
  se_au = edges$se.au,
  se_bp = edges$se.bp,
  community_n = vapply(branch_members, length, integer(1)),
  community_ids = vapply(branch_members, paste, character(1), collapse = ","),
  stringsAsFactors = FALSE
)
write.table(
  branch_df,
  file = file.path(outdir, "pvclust_all_branches.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

picked_df <- branch_df[
  branch_df$au >= opt$`au-threshold` &
    branch_df$community_n >= 2 &
    branch_df$community_n < ncol(mat),
  c("pv_branch_id", "community_n", "community_ids")
]

write.table(
  picked_df,
  file = file.path(outdir, "pvclust_supported_branches.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

metadata <- data.frame(
  key = c("method_hclust", "method_dist", "nboot", "seed", "au_threshold", "parallel_jobs", "community_n", "feature_n"),
  value = c("average", "1_minus_cosine", opt$nboot, opt$seed, opt$`au-threshold`, opt$`parallel-jobs`, ncol(mat), nrow(mat)),
  stringsAsFactors = FALSE
)
write.table(
  metadata,
  file = file.path(outdir, "pvclust_run_metadata.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
