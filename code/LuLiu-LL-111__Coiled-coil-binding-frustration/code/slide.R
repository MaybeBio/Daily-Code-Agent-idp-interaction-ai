library(bio3d)
library(pracma)


get_backbone_centroids <- function(pdb, sel, bb = c("N", "CA", "C", "O")) {
  at <- pdb$atom[sel$atom, ]
  at <- subset(at, elety %in% bb)
  split_list <- split(at, at$resno)
  cents <- t(sapply(split_list, function(df) {
    colMeans(cbind(df$x, df$y, df$z))
  }))
  resid <- as.integer(names(split_list))

  list(coords = cents, resid = resid)
}


rotate_about_axis <- function(pts, ctr, dir, theta) {
  v <- dir / sqrt(sum(dir^2))
  t(apply(pts, 1, function(p) {
    x <- p - ctr
    xr <- x * cos(theta) +
      cross(v, x) * sin(theta) +
      v * (sum(v * x)) * (1 - cos(theta))
    ctr + xr
  }))
}


generate_cc_series <- function(pdb_file,
                               chain_A = "A",
                               chain_B = "B",
                               orientation = c("parallel", "antiparallel"),
                               step_mode = c("heptad", "residue"),
                               heptad_len = 7,
                               rise_per_res = 1.5,
                               rot_per_res = 100 * pi / 180,
                               start = 0,
                               n_steps = NULL,
                               scan_sign = 1,
                               out_prefix = NULL) {
  orientation <- match.arg(orientation)
  step_mode <- match.arg(step_mode)
  pdb <- read.pdb(pdb_file)
  selA <- atom.select(pdb, chain = chain_A)
  selB <- atom.select(pdb, chain = chain_B)
  if (length(selA$atom) == 0) stop("Chain A not found in pdb.")
  if (length(selB$atom) == 0) stop("Chain B not found in pdb.")
  bbA <- get_backbone_centroids(pdb, selA)
  bbB <- get_backbone_centroids(pdb, selB)
  common <- intersect(bbA$resid, bbB$resid)
  if (length(common) < 10) {
    stop("Too few common residue numbers between chain A and B.")
  }
  idxA <- match(common, bbA$resid)
  idxB <- match(common, bbB$resid)
  coordsA <- bbA$coords[idxA, , drop = FALSE]
  coordsB <- bbB$coords[idxB, , drop = FALSE]
  if (orientation == "antiparallel") {
    coordsB <- coordsB[nrow(coordsB):1, , drop = FALSE]
  }
  if (start > 0) {
    if (start >= nrow(coordsA)) stop("start is too large.")
    coordsA_axis <- coordsA[(start + 1):nrow(coordsA), , drop = FALSE]
    coordsB_axis <- coordsB[1:(nrow(coordsB) - start), , drop = FALSE]
  } else if (start < 0) {
    s <- abs(start)
    if (s >= nrow(coordsB)) stop("start is too negative.")
    coordsA_axis <- coordsA[1:(nrow(coordsA) - s), , drop = FALSE]
    coordsB_axis <- coordsB[(s + 1):nrow(coordsB), , drop = FALSE]
  } else {
    coordsA_axis <- coordsA
    coordsB_axis <- coordsB
  }
  if (nrow(coordsA_axis) != nrow(coordsB_axis) || nrow(coordsA_axis) < 5) {
    stop("Invalid paired coordinate set after applying start.")
  }
  midpts <- (coordsA_axis + coordsB_axis) / 2
  pca_mid <- prcomp(midpts, center = TRUE, scale. = FALSE)
  ctr <- pca_mid$center
  dir <- pca_mid$rotation[, 1]
  dir <- dir / sqrt(sum(dir^2))
  a_vec <- coordsA_axis[nrow(coordsA_axis), ] - coordsA_axis[1, ]
  if (sum(dir * a_vec) < 0) {
    dir <- -dir
  }
  if (step_mode == "residue") {
    dTheta <- rot_per_res
    dZ <- rise_per_res
    max_steps_default <- floor((nrow(midpts) - 1) / 1)
    step_tag <- "res"
  } else {
    dTheta <- (heptad_len * rot_per_res) %% (2 * pi)
    dZ <- heptad_len * rise_per_res
    max_steps_default <- floor((nrow(midpts) - 1) / heptad_len)
    step_tag <- "hep"
  }
  if (is.null(n_steps)) {
    n_steps <- max_steps_default
  } else {
    n_steps <- min(n_steps, max_steps_default)
  }
  xyzB_orig <- matrix(pdb$xyz[selB$xyz], ncol = 3, byrow = TRUE)
  if (is.null(out_prefix)) {
    out_prefix <- sub("\\.pdb$", "", basename(pdb_file))
  }
  message("Orientation: ", orientation)
  message("Step mode: ", step_mode)
  message("Start offset (residues): ", start)
  message("Scan sign: ", scan_sign)
  message("Number of generated models: ", n_steps)
  message(sprintf("Axis direction = [%.4f, %.4f, %.4f]", dir[1], dir[2], dir[3]))
  message(sprintf("Axis center    = [%.4f, %.4f, %.4f]", ctr[1], ctr[2], ctr[3]))
  for (i in seq_len(n_steps)) {
    theta_i <- scan_sign * i * dTheta
    z_i <- scan_sign * i * dZ
    xyzB_rot <- rotate_about_axis(xyzB_orig, ctr, dir, theta_i)
    xyzB_new <- xyzB_rot + matrix(dir * z_i,
                                  nrow = nrow(xyzB_rot),
                                  ncol = 3,
                                  byrow = TRUE)
    pdb_new <- pdb
    pdb_new$xyz[selB$xyz] <- as.vector(t(xyzB_new))
    dir_tag <- ifelse(scan_sign == 1, "right", "left")
    out_name <- sprintf("%s_%s_%s%02d.pdb", out_prefix, dir_tag, step_tag, i)
    write.pdb(pdb_new, file = out_name)
    message("Wrote: ", out_name)
  }
  invisible(list(
    center = ctr,
    axis = dir,
    midpoints = midpts,
    coordsA_axis = coordsA_axis,
    coordsB_axis = coordsB_axis
  ))
}



setwd("")
generate_cc_series(
  pdb_file = "13.pdb",
  chain_A = "A",
  chain_B = "B",
  orientation = "parallel",
  step_mode = "heptad",
  start = 0,
  scan_sign = 1,
  out_prefix = "13_parallel"
)


generate_cc_series(
  pdb_file = "13.pdb",
  chain_A = "A",
  chain_B = "B",
  orientation = "antiparallel",
  step_mode = "heptad",
  start = 0,
  scan_sign = 1,
  out_prefix = "13_antiparallel"
)

generate_cc_series(
  pdb_file = "13.pdb",
  chain_A = "A",
  chain_B = "B",
  orientation = "antiparallel",
  step_mode = "heptad",
  start = 0,
  scan_sign = -1,
  out_prefix = "13_antiparallel"
)

