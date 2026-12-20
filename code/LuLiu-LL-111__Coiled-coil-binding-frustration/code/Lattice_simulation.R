seed<-2
set.seed(seed)
library(ggplot2)
library(RColorBrewer)
library(data.table)
library(dplyr)
library(tibble)
library(tidyr)
library(rlang)
alpha <- 0.99
fft_frec<-1
wd<-0.4
sigma<-1
ratio_thr<-0.2
R<-5
df<-5
max_wave<-5
half_deg<-60
gamma<-0.02
rotate_ratio<-2
save_frec<-1
row_matsize<-40
col_matsize<-40
threshold<-10
mat <- matrix(0, nrow = row_matsize, ncol = col_matsize)
n_pairs<-200
num_heptad<-8
attempt_time<-1
break_frec<-10
break_frec1<-10
move_pro<-0.4
eps <- 0.1
slide_prob <- 0.15
attrac_threshold<-2
thr <- 0.5
thr1 <- 0.15
potential<-read.table("potential.txt", sep="\t",header=T, row.names=1)
names(potential)<-c("E_ele", "E_vdw", "sum", "direction", "slide", "seq")
potential$score <- potential$E_vdw + potential$E_ele
U0<-median(potential$score) 
energies<-potential$score
total<-8
id<-"13_13"
T <- 298.15
kB <- 0.0083144621   
beta <- 1/(kB * T)    
delta_t <- 1
f <-0.01
E_target <- -200  
p_target <- 0.3
frec1<-100
frec_doub<-1
koff_star <- -log(1 - p_target) / delta_t
k0_needed <- koff_star * exp(-f * beta * E_target)
koff0 <- k0_needed
koff_eff <- koff0 * exp(f * beta * energies)
p_unbind <- 1 - exp(-koff_eff * delta_t)


bind_prob <- function(score, method = c("minmax","rank","quantile_minmax","logistic"),q_low = 0.1, q_high = 0.9, logistic_scale = NULL, tie.method = "average", out_min = 0, out_max = 1) {
  method <- match.arg(method)
  n <- length(score)
  clamp_quantiles <- function(x, lowp, highp) {
    ql <- as.numeric(quantile(x, lowp, na.rm=TRUE))
    qh <- as.numeric(quantile(x, highp, na.rm=TRUE))
    pmin(pmax(x, ql), qh)
  }
  if (method == "minmax") {
    smin <- min(score, na.rm=TRUE); smax <- max(score, na.rm=TRUE)
    if (smax == smin) return(rep(1, n))
    p <- 1 - (score - smin) / (smax - smin)
  } else if (method == "rank") {
    r <- rank(score, ties.method = tie.method)
    p <- 1 - (r - 1) / (n - 1)
  } else if (method == "quantile_minmax") {
    s2 <- clamp_quantiles(score, q_low, q_high)
    smin <- min(s2, na.rm=TRUE); smax <- max(s2, na.rm=TRUE)
    if (smax == smin) p <- rep(1, n) else p <- 1 - (score - smin)/(smax - smin)
    p <- pmin(pmax(p, 0), 1)
  } else if (method == "logistic") {
    m <- median(score, na.rm=TRUE)
    lam <- if (is.null(logistic_scale)) { sd(score, na.rm=TRUE)/2 } else logistic_scale
    p_raw <- 1 / (1 + exp((score - m) / lam))
    p <- (p_raw - min(p_raw, na.rm=TRUE)) / diff(range(p_raw, na.rm=TRUE))
  } else stop("unknown method")
  p <- as.numeric(p)
  p[is.na(p)] <- 0
  p <- pmin(pmax(p, 0), 1)
  p <- out_min + (out_max - out_min) * p
  return(p)
}


potential$score <- potential$E_vdw + potential$E_ele
p_bind <- bind_prob(potential$score, method = "logistic",
                    logistic_scale = sd(potential$score, na.rm = TRUE), out_min = 1,out_max = 1)
potential$bind<- p_bind
potential$unbind<- p_unbind
pot_data<-potential[potential$seq==id,]
pot_data<-pot_data[pot_data$slide!=0,]


min_image_diff <- function(d, L) {
  half <- L / 2
  ((d + half) %% L) - half
}


segments_intersect_open_torus <- function(x1, y1, x2, y2,
                                          x3, y3, x4, y4,
                                          Lx, Ly,
                                          eps = 1e-9) {
  ax <- 0; ay <- 0
  bx <- min_image_diff(x2 - x1, Lx)
  by <- min_image_diff(y2 - y1, Ly)
  cx <- min_image_diff(x3 - x1, Lx)
  cy <- min_image_diff(y3 - y1, Ly)
  dx <- min_image_diff(x4 - x1, Lx)
  dy <- min_image_diff(y4 - y1, Ly)
  abx <- bx; aby <- by
  cdx <- dx - cx; cdy <- dy - cy

  den <- abx * cdy - aby * cdx
  if (abs(den) < eps) {
    return(FALSE)
  }
  acx <- cx; acy <- cy
  t <- (acx * cdy - acy * cdx) / den
  u <- (acx * aby - acy * abx) / den
  (t > eps && t < 1 - eps && u > eps && u < 1 - eps)
}


has_crossing <- function(tbl, row_matsize, col_matsize) {
  if (is.null(tbl) || nrow(tbl) < 2) return(FALSE)
  for (nm in c("x1","y1","x2","y2")) {
    if (!nm %in% names(tbl)) stop("Missing column in tbl: ", nm)
    tbl[[nm]] <- as.numeric(tbl[[nm]])
  }
  n <- nrow(tbl)
  Lx <- as.numeric(col_matsize)
  Ly <- as.numeric(row_matsize)
  x1 <- tbl$x1; y1 <- tbl$y1
  x2 <- tbl$x2; y2 <- tbl$y2
  for (i in 1:(n-1)) {
    for (j in (i+1):n) {
      share_endpoint <- (
        (x1[i] == x1[j] && y1[i] == y1[j]) ||
        (x1[i] == x2[j] && y1[i] == y2[j]) ||
        (x2[i] == x1[j] && y2[i] == y1[j]) ||
        (x2[i] == x2[j] && y2[i] == y2[j])
      )
      if (share_endpoint) next

      if (segments_intersect_open_torus(
        x1[i], y1[i], x2[i], y2[i],
        x1[j], y1[j], x2[j], y2[j],
        Lx = Lx, Ly = Ly
      )) {
        return(TRUE)  
      }
    }
  }
  FALSE
}


distribute <- function(row_matsize, col_matsize, n_pairs, mat) {
  tbl <- matrix(NA, nrow = n_pairs, ncol = 7)
  colnames(tbl) <- c("id", "x1", "y1", "x2", "y2", "direct1", "direct2")
  neighbors <- matrix(c(-1, 0, 0, -1, 0, 1, 1, 0), ncol = 2, byrow = TRUE)
  pairs_added <- 0
  while (pairs_added < n_pairs) {
    x1 <- sample(1:col_matsize, 1)
    y1 <- sample(1:row_matsize, 1)
    if (mat[x1, y1] != 0) next
    possible <- neighbors + matrix(c(x1, y1),
                                   nrow = nrow(neighbors),
                                   ncol = 2,
                                   byrow = TRUE)
    possible[, 1] <- ((possible[, 1] - 1) %% row_matsize) + 1
    possible[, 2] <- ((possible[, 2] - 1) %% col_matsize) + 1
    empty_idx <- which(mat[cbind(possible[, 1], possible[, 2])] == 0)
    if (length(empty_idx) == 0) next
    choice <- sample(empty_idx, 1)
    x2 <- possible[choice, 1]
    y2 <- possible[choice, 2]
    if (mat[x1, y1] != 0 || mat[x2, y2] != 0) next
    mat[x1, y1] <- 1
    mat[x2, y2] <- 2
    
    pairs_added <- pairs_added + 1
    tbl[pairs_added, "id"] <- pairs_added
    tbl[pairs_added, "x1"] <- x1
    tbl[pairs_added, "y1"] <- y1
    tbl[pairs_added, "x2"] <- x2
    tbl[pairs_added, "y2"] <- y2
    if (y1 == y2){
      tbl[pairs_added, "direct1"] <- "random"
      tbl[pairs_added, "direct2"] <- tbl[pairs_added, "direct1"]
    } else if (x1 == x2){
      tbl[pairs_added, "direct1"] <- "random"
      tbl[pairs_added, "direct2"] <- tbl[pairs_added, "direct1"]
    }
  }
  return(list(mat = mat, tbl = tbl))
}


tbl <- as.data.frame(distribute(row_matsize, col_matsize, n_pairs, mat)$tbl)


update_cw <- function(data, target = c("x2y2","x1y1")) {
  data <- as.data.frame(data)
  target <- match.arg(target)
  if (target == "x1y1") {
    tmp <- data$direct1
    data$direct1 <- data$direct2
    data$direct2 <- tmp
    dx <- sign(data$x1 - data$x2)
    dy <- sign(data$y1 - data$y2)
  } else {
    dx <- sign(data$x2 - data$x1)
    dy <- sign(data$y2 - data$y1)
  }
  has_dir <- function(data, dir) (data$direct1 == dir) | (data$direct2 == dir)
  m <- (dx == 1 & dy == 1 & data$direct2 == "left")
  if (any(m)) data$direct2[m] <- sample(c("up","left"), sum(m), replace = TRUE)
  m_left  <- (dx == 1 & dy == 0 & has_dir(data, "left"))
  m_right <- (dx == 1 & dy == 0 & !m_left & has_dir(data, "right"))
  if (any(m_left))  { data$direct1[m_left] <- "up";   data$direct2[m_left] <- "up" }
  if (any(m_right)) { data$direct1[m_right] <- "down"; data$direct2[m_right] <- "down" }
  m <- (dx == 1 & dy == -1 & data$direct2 == "up")
  if (any(m)) data$direct2[m] <- sample(c("up","right"), sum(m), replace = TRUE)
  m_down <- (dx == 0 & dy == -1 & has_dir(data, "down"))
  m_up   <- (dx == 0 & dy == -1 & !m_down & has_dir(data, "up"))
  if (any(m_down)) { data$direct1[m_down] <- "left"; data$direct2[m_down] <- "left" }
  if (any(m_up))   { data$direct1[m_up]   <- "right"; data$direct2[m_up]   <- "right" }
  m <- (dx == -1 & dy == -1 & data$direct2 == "right")
  if (any(m)) data$direct2[m] <- sample(c("down","right"), sum(m), replace = TRUE)
  m_right <- (dx == -1 & dy == 0 & has_dir(data, "right"))
  m_left  <- (dx == -1 & dy == 0 & !m_right & has_dir(data, "left"))
  if (any(m_right)) { data$direct1[m_right] <- "down"; data$direct2[m_right] <- "down" }
  if (any(m_left))  { data$direct1[m_left]  <- "up";   data$direct2[m_left]  <- "up" }
  m <- (dx == -1 & dy == 1 & data$direct2 == "down")
  if (any(m)) data$direct2[m] <- sample(c("down","left"), sum(m), replace = TRUE)
  m_down <- (dx == 0 & dy == 1 & has_dir(data, "down"))
  m_up   <- (dx == 0 & dy == 1 & !m_down & has_dir(data, "up"))
  if (any(m_down)) { data$direct1[m_down] <- "left";  data$direct2[m_down] <- "left" }
  if (any(m_up))   { data$direct1[m_up]   <- "right"; data$direct2[m_up]   <- "right" }
  if (target == "x1y1") {
    tmp <- data$direct1
    data$direct1 <- data$direct2
    data$direct2 <- tmp
  }
  data
}


update_ccw <- function(data, target = c("x2y2","x1y1")) {
  data <- as.data.frame(data)
  target <- match.arg(target)
  if (target == "x1y1") {
    tmp <- data$direct1
    data$direct1 <- data$direct2
    data$direct2 <- tmp
    dx <- sign(data$x1 - data$x2)
    dy <- sign(data$y1 - data$y2)
  } else {
    dx <- sign(data$x2 - data$x1)
    dy <- sign(data$y2 - data$y1)
  }
  has_dir <- function(data, dir) (data$direct1 == dir) | (data$direct2 == dir)
  m <- (dx == -1 & dy == 1 & data$direct2 == "right")
  if (any(m)) data$direct2[m] <- sample(c("up","right"), sum(m), replace = TRUE)
  m_left  <- (dx == -1 & dy == 0 & has_dir(data, "left"))
  m_right <- (dx == -1 & dy == 0 & !m_left & has_dir(data, "right"))
  if (any(m_left))  { data$direct1[m_left] <- "down"; data$direct2[m_left] <- "down" }
  if (any(m_right)) { data$direct1[m_right] <- "up";   data$direct2[m_right] <- "up" }
  m <- (dx == -1 & dy == -1 & data$direct2 == "up")
  if (any(m)) data$direct2[m] <- sample(c("up","left"), sum(m), replace = TRUE)
  m_down <- (dx == 0 & dy == -1 & has_dir(data, "down"))
  m_up   <- (dx == 0 & dy == -1 & !m_down & has_dir(data, "up"))
  if (any(m_down)) { data$direct1[m_down] <- "right"; data$direct2[m_down] <- "right" }
  if (any(m_up))   { data$direct1[m_up]   <- "left";  data$direct2[m_up]   <- "left" }
  m <- (dx == 1 & dy == -1 & data$direct2 == "left")
  if (any(m)) data$direct2[m] <- sample(c("down","left"), sum(m), replace = TRUE)
  m_right <- (dx == 1 & dy == 0 & has_dir(data, "right"))
  m_left  <- (dx == 1 & dy == 0 & !m_right & has_dir(data, "left"))
  if (any(m_right)) { data$direct1[m_right] <- "up";   data$direct2[m_right] <- "up" }
  if (any(m_left))  { data$direct1[m_left]  <- "down"; data$direct2[m_left]  <- "down" }
  m <- (dx == 1 & dy == 1 & data$direct2 == "down")
  if (any(m)) data$direct2[m] <- sample(c("down","right"), sum(m), replace = TRUE)
  m_down <- (dx == 0 & dy == 1 & has_dir(data, "down"))
  m_up   <- (dx == 0 & dy == 1 & !m_down & has_dir(data, "up"))
  if (any(m_down)) { data$direct1[m_down] <- "right"; data$direct2[m_down] <- "right" }
  if (any(m_up))   { data$direct1[m_up]   <- "left";  data$direct2[m_up]   <- "left" }
  if (target == "x1y1") {
    tmp <- data$direct1
    data$direct1 <- data$direct2
    data$direct2 <- tmp
  }
  data
}


unify_na <- function(df) {
  df[] <- lapply(df, function(col) {
    col <- as.character(col)   
    col[is.na(col)] <- "NA"    
    col
  })
  return(df)
}


pbc_delta <- function(a, b, matsize) {
  (a - b + matsize/2) %% matsize - matsize/2
}


find_endpoints <- function(clu_tbl) {
  rows <- integer(0)
  ends <- integer(0)
  ends_info_list <- list()
  e <- 1
  for (i in seq_along(clu_tbl)) {
    tmp <- clu_tbl[[i]]
    if (!is.data.frame(tmp) ||
        nrow(tmp) == 0L ||
        !all(c("row1","row2") %in% names(tmp))) {
      next
    }
    allv <- c(tmp$row1, tmp$row2)
    if (length(allv) == 0) next
    deg <- table(allv)
    end_nodes   <- as.integer(names(deg)[deg == 1])
    inner_nodes <- as.integer(names(deg)[deg > 1])
    if (length(end_nodes) > 0) {
      for (n in end_nodes) {
        idx <- which(tmp$row1 == n | tmp$row2 == n)[1]
        ends_info_list[[e]] <- data.frame(
          cluster_id = if (!is.null(names(clu_tbl))) names(clu_tbl)[i] else as.character(i),
          end        = n,
          slide      = if ("slide" %in% names(tmp)) tmp$slide[idx] else NA_real_,
          row_in_sub = idx,
          stringsAsFactors = FALSE
        )
        e <- e + 1
      }
    }
    ends <- unique(c(ends, end_nodes))
    rows <- unique(c(rows, inner_nodes))
  }
  ends_info <- if (length(ends_info_list)) {
    do.call(rbind, ends_info_list)
  } else {
    data.frame(
      cluster_id = character(0),
      end        = integer(0),
      slide      = numeric(0),
      row_in_sub = integer(0),
      stringsAsFactors = FALSE
    )
  }
  list(
    rows = rows,
    ends = ends,
    ends_info = ends_info
  )
}


find_matches <- function(tbl, Lx, Ly, clu_tbl) {
  idx_drop <- find_endpoints(clu_tbl)$rows
  if (length(idx_drop)) {
    keep <- setdiff(seq_len(nrow(tbl)), idx_drop)
    tbl_sub   <- tbl[keep, , drop = FALSE]
    orig_idx  <- keep    
  } else {
    tbl_sub  <- tbl
    orig_idx <- seq_len(nrow(tbl_sub))
  }
  tbl_sub$x1 <- as.numeric(as.character(tbl_sub$x1))
  tbl_sub$x2 <- as.numeric(as.character(tbl_sub$x2))
  tbl_sub$y1 <- as.numeric(as.character(tbl_sub$y1))
  tbl_sub$y2 <- as.numeric(as.character(tbl_sub$y2))
  right_idx <- which(tbl_sub$direct1 == "right" | tbl_sub$direct2 == "right")
  left_idx  <- which(tbl_sub$direct1 == "left"  | tbl_sub$direct2 == "left")
  hor_df <- data.frame()
  if (length(right_idx) > 0 && length(left_idx) > 0) {
    combos <- expand.grid(r = right_idx, l = left_idx)
    combos <- combos[combos$r != combos$l, , drop = FALSE]
    hor_list <- apply(combos, 1, function(row) {
      i_sub <- row[1]; j_sub <- row[2]
      i <- orig_idx[i_sub]
      j <- orig_idx[j_sub]
      r_x1 <- tbl_sub$x1[i_sub]; r_x2 <- tbl_sub$x2[i_sub]
      r_y1 <- tbl_sub$y1[i_sub]; r_y2 <- tbl_sub$y2[i_sub]
      r_d1 <- tbl_sub$direct1[i_sub]; r_d2 <- tbl_sub$direct2[i_sub]
      l_x1 <- tbl_sub$x1[j_sub]; l_x2 <- tbl_sub$x2[j_sub]
      l_y1 <- tbl_sub$y1[j_sub]; l_y2 <- tbl_sub$y2[j_sub]
      l_d1 <- tbl_sub$direct1[j_sub]; l_d2 <- tbl_sub$direct2[j_sub]
      c1 <- (pbc_delta(l_x1, r_x1, Lx) == 1 && pbc_delta(l_y1, r_y1, Ly) == 0) && (r_d1 == "right") && (l_d1 == "left")
      c2 <- (pbc_delta(l_x2, r_x1, Lx) == 1 && pbc_delta(l_y2, r_y1, Ly) == 0) && (r_d1 == "right") && (l_d2 == "left")
      c3 <- (pbc_delta(l_x1, r_x2, Lx) == 1 && pbc_delta(l_y1, r_y2, Ly) == 0) && (r_d2 == "right") && (l_d1 == "left")
      c4 <- (pbc_delta(l_x2, r_x2, Lx) == 1 && pbc_delta(l_y2, r_y2, Ly) == 0) && (r_d2 == "right") && (l_d2 == "left")
      matched <- (c1 || c2 || c3 || c4)
      dy_r <- pbc_delta(r_y2, r_y1, Ly)
      dy_l <- pbc_delta(l_y2, l_y1, Ly)
      c1_direct <- if (c1) ifelse(sign(dy_r) == sign(dy_l), "para", "antian") else NA
      c2_direct <- if (c2) ifelse(sign(dy_r) == sign(dy_l), "para", sample(c("anti","antian"), 1)) else NA
      c3_direct <- if (c3) ifelse(sign(dy_r) == sign(dy_l), "para", sample(c("anti","antian"), 1)) else NA
      c4_direct <- if (c4) ifelse(sign(dy_r) == sign(dy_l), "para", "anti") else NA
      num_matched <- sum(c(c1, c2, c3, c4))
      data.frame(
        type = "horizontal",
        row1 = i,  
        row2 = j,
        c1 = c1, c2 = c2, c3 = c3, c4 = c4,
        c1_direct = c1_direct, c2_direct = c2_direct,
        c3_direct = c3_direct, c4_direct = c4_direct,
        matched = matched, num_matched = num_matched,
        stringsAsFactors = FALSE
      )
    }, simplify = FALSE)
    hor_df <- do.call(rbind, hor_list)
  }
  up_idx   <- which(tbl_sub$direct1 == "up"   | tbl_sub$direct2 == "up")
  down_idx <- which(tbl_sub$direct1 == "down" | tbl_sub$direct2 == "down")
  ver_df <- data.frame()
  if (length(up_idx) > 0 && length(down_idx) > 0) {
    combos2 <- expand.grid(u = up_idx, d = down_idx)
    combos2 <- combos2[combos2$u != combos2$d, , drop = FALSE]
    ver_list <- apply(combos2, 1, function(row) {
      i_sub <- row[1]; j_sub <- row[2]
      i <- orig_idx[i_sub]
      j <- orig_idx[j_sub]
      u_x1 <- tbl_sub$x1[i_sub]; u_x2 <- tbl_sub$x2[i_sub]
      u_y1 <- tbl_sub$y1[i_sub]; u_y2 <- tbl_sub$y2[i_sub]
      u_d1 <- tbl_sub$direct1[i_sub]; u_d2 <- tbl_sub$direct2[i_sub]
      d_x1 <- tbl_sub$x1[j_sub]; d_x2 <- tbl_sub$x2[j_sub]
      d_y1 <- tbl_sub$y1[j_sub]; d_y2 <- tbl_sub$y2[j_sub]
      d_d1 <- tbl_sub$direct1[j_sub]; d_d2 <- tbl_sub$direct2[j_sub]
      c1 <- (pbc_delta(d_y1, u_y1, Ly) == 1) && (pbc_delta(d_x1, u_x1, Lx) == 0) && (u_d1 == "up") && (d_d1 == "down")
      c2 <- (pbc_delta(d_y2, u_y1, Ly) == 1) && (pbc_delta(d_x2, u_x1, Lx) == 0) && (u_d1 == "up") && (d_d2 == "down")
      c3 <- (pbc_delta(d_y1, u_y2, Ly) == 1) && (pbc_delta(d_x1, u_x2, Lx) == 0) && (u_d2 == "up") && (d_d1 == "down")
      c4 <- (pbc_delta(d_y2, u_y2, Ly) == 1) && (pbc_delta(d_x2, u_x2, Lx) == 0) && (u_d2 == "up") && (d_d2 == "down")
      matched <- (c1 || c2 || c3 || c4)
      dx_u <- pbc_delta(u_x2, u_x1, Lx)
      dx_d <- pbc_delta(d_x2, d_x1, Lx)
      c1_direct <- if (c1) ifelse(sign(dx_u) == sign(dx_d), "para", "antian") else NA
      c2_direct <- if (c2) ifelse(sign(dx_u) == sign(dx_d), "para", sample(c("anti","antian"), 1)) else NA
      c3_direct <- if (c3) ifelse(sign(dx_u) == sign(dx_d), "para", sample(c("anti","antian"), 1)) else NA
      c4_direct <- if (c4) ifelse(sign(dx_u) == sign(dx_d), "para", "anti") else NA
      num_matched <- sum(c(c1, c2, c3, c4))
      data.frame(
        type = "vertical",
        row1 = i,
        row2 = j,
        c1 = c1, c2 = c2, c3 = c3, c4 = c4,
        c1_direct = c1_direct, c2_direct = c2_direct,
        c3_direct = c3_direct, c4_direct = c4_direct,
        matched = matched, num_matched = num_matched,
        stringsAsFactors = FALSE
      )
    }, simplify = FALSE)
    ver_df <- do.call(rbind, ver_list)
  }
  res <- list(horizontal = hor_df, vertical = ver_df)
  res <- lapply(res, unify_na)
  return(res)
}


rm_single <- function(pair){
  cols <- c("c1_direct", "c2_direct", "c3_direct", "c4_direct")
  if(!all(cols %in% names(pair))) stop("Missing one of direct cols in pair")
  clean_col <- function(x){
    x <- as.character(x)
    x[is.na(x)] <- NA
    x <- trimws(x)
    x <- gsub("\\p{C}|\\p{Z}", "", x, perl = TRUE)
    x <- tolower(x)
    x[x == "" | x == "na"] <- NA
    x
  }
  pair[cols] <- lapply(pair[cols], clean_col)
  cond1 <- !is.na(pair$c1_direct) & grepl("\\bpara\\b", pair$c1_direct, perl = TRUE)
  cond2 <- !is.na(pair$c2_direct) & grepl("\\b(?:anti|antian)\\b", pair$c2_direct, perl = TRUE)
  cond3 <- !is.na(pair$c3_direct) & grepl("\\b(?:anti|antian)\\b", pair$c3_direct, perl = TRUE)
  cond4 <- !is.na(pair$c4_direct) & grepl("\\bpara\\b", pair$c4_direct, perl = TRUE)
  remove_mask <- cond1 | cond2 | cond3 | cond4
  idx <- which(remove_mask)
  if(length(idx) == 0){
    return(pair)
  } else {
    return(pair[!remove_mask, , drop = FALSE])
  }
}


prob_from_score <- function(score, mode = c("low", "high"), alpha = 1,
                            auto_scale = TRUE, clip_lower = -700) {
  mode <- match.arg(mode)
  s <- as.numeric(score)
  bad <- !is.finite(s)
  if (all(bad)) return(rep(1/length(s), length(s)))
  s[bad] <- median(s[!bad])
  if (auto_scale) {
    sdv <- sd(s, na.rm = TRUE)
    rng <- diff(range(s, na.rm = TRUE))
    scale_factor <- if (!is.na(sdv) && sdv > 0) sdv else if (rng > 0) rng else 1
    alpha_eff <- alpha / scale_factor
  } else {
    alpha_eff <- alpha
  }
  x <- if (mode == "low") -alpha_eff * s else alpha_eff * s
  x <- x - max(x, na.rm = TRUE)
  x <- pmax(x, clip_lower)   
  w <- exp(x)
  if (!is.finite(sum(w)) || sum(w) <= .Machine$double.eps) {
    p <- rep(1/length(w), length(w))
  } else {
    p <- w / sum(w)
  }
  return(p)
}


arrange_chain <- function(pair) {
  if (!all(c("row1", "row2") %in% names(pair))) {
    stop("Input data frame must contain both 'row1' and 'row2' columns")
  }
  n <- nrow(pair)
  if (n == 0) return(list())
  vals <- cbind(
    as.character(pair$row1),
    as.character(pair$row2)
  )
  all_ids <- unique(as.character(unlist(pair[, c("row1", "row2")])))
  id_to_rows <- lapply(all_ids, function(id) {
    which(pair$row1 == id | pair$row2 == id)
  })
  names(id_to_rows) <- all_ids
  neighbors <- vector("list", n)
  for (i in seq_len(n)) {
    ids_i <- vals[i, ]
    linked_rows <- unique(unlist(id_to_rows[ids_i]))
    linked_rows <- setdiff(linked_rows, i)
    neighbors[[i]] <- linked_rows
  }
  comp <- rep(NA_integer_, n)
  comp_id <- 0L
  for (i in seq_len(n)) {
    if (!is.na(comp[i])) next
    comp_id <- comp_id + 1L
    stack <- i
    comp[i] <- comp_id
    while (length(stack) > 0) {
      v <- stack[length(stack)]
      stack <- stack[-length(stack)]
      if (is.na(v) || v < 1 || v > n) next
      for (w in neighbors[[v]]) {
        if (is.na(w) || w < 1 || w > n) next
        if (is.na(comp[w])) {
          comp[w] <- comp_id
          stack <- c(stack, w)
        }
      }
    }
  }
  chains <- vector("list", comp_id)
  for (k in seq_len(comp_id)) {
    nodes <- which(comp == k)
    if (length(nodes) == 1) {
      df <- data.frame(orig_row = nodes,
                       row1 = pair$row1[nodes],
                       row2 = pair$row2[nodes],
                       pos_in_chain = 1L,
                       component = k,
                       stringsAsFactors = FALSE)
      chains[[k]] <- df
      next
    }
    deg <- sapply(nodes, function(x) length(intersect(neighbors[[x]], nodes)))
    if (any(deg == 1)) {
      start <- nodes[which(deg == 1)[1]]
    } else {
      start <- nodes[1]
    }
    ordered <- integer(0)
    visited <- rep(FALSE, n)
    prev <- NA_integer_
    cur <- start
    repeat {
      if (is.na(cur) || cur < 1 || cur > n) break
      ordered <- c(ordered, cur)
      visited[cur] <- TRUE
      cand <- setdiff(intersect(neighbors[[cur]], nodes), prev)
      nexts <- cand[!visited[cand]]
      if (length(nexts) == 0) break
      prev <- cur
      cur <- nexts[1]
    }
    remaining <- setdiff(nodes, ordered)
    while (length(remaining) > 0) {
      appended <- FALSE
      for (u in ordered) {
        nbrs <- intersect(neighbors[[u]], remaining)
        if (length(nbrs) > 0) {
          ordered <- c(ordered, nbrs[1])
          remaining <- setdiff(remaining, nbrs[1])
          appended <- TRUE
          break
        }
      }
      if (!appended) {
        ordered <- c(ordered, remaining)
        break
      }
    }
    df <- data.frame(orig_row = ordered,
                     row1 = pair$row1[ordered],
                     row2 = pair$row2[ordered],
                     pos_in_chain = seq_along(ordered),
                     component = k,
                     stringsAsFactors = FALSE)
    chains[[k]] <- df
  }
  names(chains) <- paste0("component_", seq_len(comp_id))
  return(chains)
}


pairbe <- function(row_1, row_2) {
  if ((row_1$x1 - row_2$x1 == 0 & abs(row_1$y1 - row_2$y1) == 1) |
      (abs(row_1$x1 - row_2$x1) == 1 & row_1$y1 - row_2$y1 == 0)) {
    r1 <- 1; r2 <- 1
  } else if ((row_1$x1 - row_2$x2 == 0 & abs(row_1$y1 - row_2$y2) == 1) |
             (abs(row_1$x1 - row_2$x2) == 1 & row_1$y1 - row_2$y2 == 0)) {
    r1 <- 1; r2 <- 2
  } else if ((row_1$x2 - row_2$x1 == 0 & abs(row_1$y2 - row_2$y1) == 1) |
             (abs(row_1$x2 - row_2$x1) == 1 & row_1$y2 - row_2$y1 == 0)) {
    r1 <- 2; r2 <- 1
  } else if ((row_1$x2 - row_2$x2 == 0 & abs(row_1$y2 - row_2$y2) == 1) |
             (abs(row_1$x2 - row_2$x2) == 1 & row_1$y2 - row_2$y2 == 0)) {
    r1 <- 2; r2 <- 2
  } else {
    r1 <- NA; r2 <- NA
  }
  return(c(r1 = r1, r2 = r2))
}


fast_link <- function(tbl, col_matsize, row_matsize) {
  pts <- rbind(
    data.frame(row = tbl$id, x = as.integer(tbl$x1), y = as.integer(tbl$y1), end = 1L),
    data.frame(row = tbl$id, x = as.integer(tbl$x2), y = as.integer(tbl$y2), end = 2L)
  )
  pts$idx <- seq_len(nrow(pts))
  key <- paste(pts$x, pts$y)
  dx <- c( 1,-1, 0, 0)
  dy <- c( 0, 0, 1,-1)
  k <- 4L
  wrap <- function(v, L) ((as.integer(v) - 1L) %% L) + 1L
  nx <- wrap(rep(pts$x, each = k) + rep(dx, times = nrow(pts)), col_matsize)
  ny <- wrap(rep(pts$y, each = k) + rep(dy, times = nrow(pts)), row_matsize)
  n_owner_idx <- rep(pts$idx, each = k)
  n_owner_row <- rep(pts$row, each = k)
  nkey <- paste(nx, ny)
  hit_idx <- match(nkey, key, nomatch = 0L)
  if (!any(hit_idx)) {
    return(data.frame(
      row1=integer(), row2=integer(),
      row1_x1=integer(), row1_y1=integer(), row1_x2=integer(), row1_y2=integer(),
      row2_x1=integer(), row2_y1=integer(), row2_x2=integer(), row2_y2=integer(),
      matched_1=integer(), matched_2=integer(), matched_3=integer(), matched_4=integer(),
      n_contacts=integer()
    ))
  }
  hit_mask <- hit_idx > 0L
  owner_idx <- n_owner_idx[hit_mask]
  target_idx <- hit_idx[hit_mask]
  row_a <- pts$row[owner_idx]
  row_b <- pts$row[target_idx]
  keep <- row_a != row_b
  if (!any(keep)) {
    return(data.frame(
      row1=integer(), row2=integer(),
      row1_x1=integer(), row1_y1=integer(), row1_x2=integer(), row1_y2=integer(),
      row2_x1=integer(), row2_y1=integer(), row2_x2=integer(), row2_y2=integer(),
      matched_1=integer(), matched_2=integer(), matched_3=integer(), matched_4=integer(),
      n_contacts=integer()
    ))
  }
  owner_idx <- owner_idx[keep]; target_idx <- target_idx[keep]
  row_a <- row_a[keep]; row_b <- row_b[keep]
  row1 <- pmin(row_a, row_b)
  row2 <- pmax(row_a, row_b)
  touch_x1 <- ifelse(row_a <= row_b, pts$x[owner_idx],  pts$x[target_idx])
  touch_y1 <- ifelse(row_a <= row_b, pts$y[owner_idx],  pts$y[target_idx])
  touch_x2 <- ifelse(row_a <= row_b, pts$x[target_idx], pts$x[owner_idx])
  touch_y2 <- ifelse(row_a <= row_b, pts$y[target_idx], pts$y[owner_idx])
  id_vec <- tbl$id
  x1_map <- setNames(as.integer(tbl$x1), id_vec)
  y1_map <- setNames(as.integer(tbl$y1), id_vec)
  x2_map <- setNames(as.integer(tbl$x2), id_vec)
  y2_map <- setNames(as.integer(tbl$y2), id_vec)
  r1_code <- ifelse(touch_x1 == x1_map[as.character(row1)] &
                      touch_y1 == y1_map[as.character(row1)], 1L,
                    ifelse(touch_x1 == x2_map[as.character(row1)] &
                             touch_y1 == y2_map[as.character(row1)], 2L, NA_integer_))
  r2_code <- ifelse(touch_x2 == x1_map[as.character(row2)] &
                      touch_y2 == y1_map[as.character(row2)], 1L,
                    ifelse(touch_x2 == x2_map[as.character(row2)] &
                             touch_y2 == y2_map[as.character(row2)], 2L, NA_integer_))
  ok <- !(is.na(r1_code) | is.na(r2_code))
  if (!any(ok)) {
    return(data.frame(
      row1=integer(), row2=integer(),
      row1_x1=integer(), row1_y1=integer(), row1_x2=integer(), row1_y2=integer(),
      row2_x1=integer(), row2_y1=integer(), row2_x2=integer(), row2_y2=integer(),
      matched_1=integer(), matched_2=integer(), matched_3=integer(), matched_4=integer(),
      n_contacts=integer()
    ))
  }
  row1 <- row1[ok]; row2 <- row2[ok]
  r1_code <- r1_code[ok]; r2_code <- r2_code[ok]
  key_pair <- paste(row1, row2, r1_code, r2_code, sep = "__")
  df_ev <- unique(data.frame(row1, row2, r1_code, r2_code, key_pair, stringsAsFactors = FALSE))
  key_grp <- paste(df_ev$row1, df_ev$row2, sep = "__")
  groups <- split(df_ev, key_grp)
  agg_list <- lapply(groups, function(g) {
    n_ct <- nrow(g)            
    m1 <- if (n_ct >= 1) g$r1_code[1] else 0L
    m2 <- if (n_ct >= 1) g$r2_code[1] else 0L
    m3 <- if (n_ct >= 2) g$r1_code[2] else 0L
    m4 <- if (n_ct >= 2) g$r2_code[2] else 0L
    data.frame(row1 = g$row1[1], row2 = g$row2[1],
               matched_1 = as.integer(m1),
               matched_2 = as.integer(m2),
               matched_3 = as.integer(m3),
               matched_4 = as.integer(m4),
               n_contacts = as.integer(n_ct))
  })
  flags <- do.call(rbind, agg_list)
  rows_map <- tbl[, c("id","x1","y1","x2","y2")]
  res <- merge(flags, rows_map, by.x = "row1", by.y = "id", all.x = TRUE, sort = FALSE)
  names(res)[names(res) %in% c("x1","y1","x2","y2")] <- c("row1_x1","row1_y1","row1_x2","row1_y2")
  res <- merge(res, rows_map, by.x = "row2", by.y = "id", all.x = TRUE, sort = FALSE)
  names(res)[names(res) %in% c("x1","y1","x2","y2")] <- c("row2_x1","row2_y1","row2_x2","row2_y2")
  res <- res[, c("row1","row2",
                 "row1_x1","row1_y1","row1_x2","row1_y2",
                 "row2_x1","row2_y1","row2_x2","row2_y2",
                 "matched_1","matched_2","matched_3","matched_4","n_contacts")]
  rownames(res) <- NULL
  res
}


unmatch_struct <- function(rowi) {
  cond1 <- (rowi$row1_x1 == rowi$row1_x2 & rowi$row2_y1 == rowi$row2_y2)
  cond2 <- (rowi$row1_y1 == rowi$row1_y2 & rowi$row2_x1 == rowi$row2_x2)
  cond3 <- (rowi$row1_y1 == rowi$row1_y2 & rowi$row2_y1 == rowi$row2_y2 & rowi$row1_y1 == rowi$row2_y1)
  cond4 <- (rowi$row1_x1 == rowi$row1_x2 & rowi$row2_x1 == rowi$row2_x2 & rowi$row1_x1 == rowi$row2_x1)
  as.integer(cond1 | cond2 | cond3 | cond4)
}


find_in_row <- function(rowi, val) {
  hits <- c()
  if (val %in% c(rowi$row1)) {
    hits <- c(hits, "row1")
  } else if (val %in% c(rowi$row2)){
    hits <- c(hits, "row2")
  }
  return(hits)
}


mid <- function(d, L) {
  half <- L / 2
  res  <- ((d + half) %% L) - half   
  flip <- abs(d) == half
  if (any(flip, na.rm = TRUE)) {
    res[flip] <- half * sign(d[flip])
  }
  res
}


get_direction_pbc <- function(p1, p2, row_matsize, col_matsize) {
  dx <- mid(p2[1] - p1[1], col_matsize)
  dy <- mid(p2[2] - p1[2], row_matsize)
  if (any(is.na(c(dx, dy)))) return(NA_character_)
  if (dx == 0 && dy == 0) return("same")
  if (abs(dx) >= abs(dy)) {
    if (dx > 0) "right" else "left"
  } else {
    if (dy > 0) "up" else "down"
  }
}


set_direction1 <- function(tbl, col_matsize, row_matsize) {
  mid <- function(d, L) {              
    half <- L / 2
    res  <- ((d + half) %% L) - half
    flip <- abs(d) == half
    if (any(flip, na.rm = TRUE)) res[flip] <- half * sign(d[flip])
    res
  }
  quadrant_of <- function(dx, dy) {
    if (dx > 0 && dy > 0) return("NE")
    if (dx < 0 && dy > 0) return("NW")
    if (dx > 0 && dy < 0) return("SE")
    return("SW") # dx<0 && dy<0
  }
  ALLOW <- list(
    NE = list(`1` = c("left","down"),  `2` = c("up","right")),
    NW = list(`1` = c("right","down"), `2` = c("up","left")),
    SE = list(`1` = c("left","up"),    `2` = c("right","down")),
    SW = list(`1` = c("right","up"),   `2` = c("left","down"))
  )
  MATE <- list(
    NE = c(left="up",  down="right", up="left",  right="down"),
    NW = c(right="up", down="left",  up="right", left="down"),
    SE = c(left="down", up="right",  down="left", right="up"),
    SW = c(right="down", up="left",  down="right", left="up")
  )
  assign_pair_dirs <- function(i_row, loc, dir, q) {
    if (loc == 1) {
      tbl$direct1[i_row] <<- dir
      tbl$direct2[i_row] <<- MATE[[q]][[dir]]
    } else {
      tbl$direct2[i_row] <<- dir
      tbl$direct1[i_row] <<- MATE[[q]][[dir]]
    }
  }
  ntbl<-tbl
  if (!nrow(tbl)) return(tbl)
  if (!("direct1" %in% names(tbl))) tbl$direct1 <- NA_character_
  if (!("direct2" %in% names(tbl))) tbl$direct2 <- NA_character_
  result <- fast_link(tbl, col_matsize, row_matsize)
  if (!nrow(result)) return(tbl)
  num_cols <- c("row1_x1","row1_y1","row1_x2","row1_y2",
                "row2_x1","row2_y1","row2_x2","row2_y2")
  for (cc in num_cols) result[[cc]] <- as.numeric(result[[cc]])
  for (l in seq_len(nrow(result))) {
    p1 <- if (result$matched_1[l] == 1)
            c(result$row1_x1[l], result$row1_y1[l]) else
            c(result$row1_x2[l], result$row1_y2[l])
    p2 <- if (result$matched_2[l] == 1)
            c(result$row2_x1[l], result$row2_y1[l]) else
            c(result$row2_x2[l], result$row2_y2[l])
    result$dir12[l] <- get_direction_pbc(p1, p2, row_matsize, col_matsize)
    result$dir21[l] <- get_direction_pbc(p2, p1, row_matsize, col_matsize)
  }
  single_pair <- result
  if (!nrow(single_pair)) return(tbl)
  reasons <- apply(single_pair, 1, function(r) unmatch_struct(as.list(r)))
  single_pair <- single_pair[reasons == 0, , drop = FALSE]
  if (!nrow(single_pair)) return(tbl)
  rows_u <- as.numeric(unique(c(single_pair$row1, single_pair$row2)))
  for (i in seq_along(rows_u)) {
    idx_row <- rows_u[i]
    if (ntbl$cluster_size[idx_row] > 1) next
    idx <- which(single_pair$row1 == idx_row | single_pair$row2 == idx_row)
    if (!length(idx)) next
    tmp <- single_pair[idx, , drop = FALSE]
    pt1 <- c(as.numeric(tbl$x1[idx_row]), as.numeric(tbl$y1[idx_row]))
    pt2 <- c(as.numeric(tbl$x2[idx_row]), as.numeric(tbl$y2[idx_row]))
    dx  <- mid(pt2[1] - pt1[1], col_matsize)
    dy  <- mid(pt2[2] - pt1[2], row_matsize)
    if (dx == 0 || dy == 0) {
      pos <- ifelse(tmp$row1 == idx_row, "row1",
             ifelse(tmp$row2 == idx_row, "row2", "none"))
      directions <- character(length(pos))
      for (k in seq_along(pos)) {
        directions[k] <- if (pos[k] == "row1") tmp$dir12[k] else tmp$dir21[k]
      }
      if (length(directions) > 1) {
        tab <- table(directions)
        best_dir <- sample(names(tab)[tab == max(tab)], 1)
        tbl$direct1[idx_row] <- best_dir
        tbl$direct2[idx_row] <- best_dir
      } else {
        tbl$direct1[idx_row] <- directions[1]
        tbl$direct2[idx_row] <- directions[1]
      }
      next
    }
    q <- quadrant_of(dx, dy)
    pos <- ifelse(tmp$row1 == idx_row, "row1",
           ifelse(tmp$row2 == idx_row, "row2", "none"))
    loc <- integer(length(pos))
    for (j in seq_along(pos)) {
      loc[j] <- if (pos[j] == "row1") tmp$matched_1[j] else tmp$matched_2[j]
    }
    directions <- character(length(pos))
    for (k in seq_along(pos)) {
      directions[k] <- if (pos[k] == "row1") tmp$dir12[k] else tmp$dir21[k]
    }
    picked <- FALSE
    for (k in seq_along(loc)) {
      allow_k <- ALLOW[[q]][[as.character(loc[k])]]
      dir_k   <- directions[k]
      if (dir_k %in% allow_k) {
        assign_pair_dirs(idx_row, loc[k], dir_k, q)
        picked <- TRUE
        break
      }
    }
    if (!picked) {
      loc_f <- if (length(loc)) loc[1] else 1
      dir_f <- ALLOW[[q]][[as.character(loc_f)]][1]
      assign_pair_dirs(idx_row, loc_f, dir_f, q)
    }
  }
  return(tbl)
}


find_pairs <- function(tbl, nx, ny) {
  stopifnot(all(c("x1","y1","x2","y2") %in% names(tbl)))
  n <- nrow(tbl)
  if (n < 2) return(data.frame(i=integer(), j=integer(), orientation=character()))
  
  wrap1 <- function(v, n) ((as.integer(v) - 1L) %% as.integer(n)) + 1L
  min_image_delta <- function(da, n) {
    da <- as.integer(da); n <- as.integer(n)
    d <- ((da + n %/% 2L) %% n) - n %/% 2L
    if ((n %% 2L) == 0L) d[d == -n/2L] <- n/2L
    d
  }
  norm_pair_on_ring <- function(a, b, n) {
    a <- as.integer(a); b <- as.integer(b)
    d <- min_image_delta(b - a, n)
    if (d < 0L) { d <- -d; a <- b }
    paste(a, wrap1(a + d, n), sep = "-")
  }
  adjacent_mod1 <- function(a, b, n) {
    abs(min_image_delta(a - b, n)) == 1L
  }
  norm_row <- function(i) {
    x1 <- as.integer(tbl$x1[i]); y1 <- as.integer(tbl$y1[i])
    x2 <- as.integer(tbl$x2[i]); y2 <- as.integer(tbl$y2[i])
    dx <- min_image_delta(x2 - x1, nx)
    dy <- min_image_delta(y2 - y1, ny)
    sdx <- if (dx == 0L) 0L else if (dx > 0L) 1L else -1L
    sdy <- if (dy == 0L) 0L else if (dy > 0L) 1L else -1L
    orient <- if (sdx == 0L && sdy != 0L) "V"
      else if (sdy == 0L && sdx != 0L)     "H"
      else if (sdx == sdy)                  "Dpos"  
      else                                  "Dneg"  
    x_rng <- norm_pair_on_ring(x1, x2, nx)   
    y_rng <- norm_pair_on_ring(y1, y2, ny)  
    x_const <- as.integer(sub("-.*", "", x_rng))
    y_const <- as.integer(sub("-.*", "", y_rng))
    list(
      orient = orient,
      x_rng = x_rng, y_rng = y_rng,
      x_const = x_const , y_const =  y_const 
    )
  }
  meta <- lapply(seq_len(n), norm_row)
  out_i <- integer(); out_j <- integer(); out_o <- character()
  for (i in 1:(n-1)) for (j in (i+1):n) {
    mi <- meta[[i]]; mj <- meta[[j]]
    if (mi$orient != mj$orient) next
    o <- mi$orient
    ok <- FALSE
    if (o == "H") {
      ok <- (mi$x_rng == mj$x_rng) && adjacent_mod1(mi$y_const, mj$y_const, ny)
    } else if (o == "V") {
      ok <- (mi$y_rng == mj$y_rng) && adjacent_mod1(mi$x_const, mj$x_const, nx)
    } else {
      ok <- ((mi$x_rng == mj$x_rng)  && adjacent_mod1(mi$y_const, mj$y_const, ny)) ||
                 ((mi$y_rng==mj$y_rng) && adjacent_mod1(mi$x_const, mj$x_const, nx))
    }
    if (ok) {
      out_i <- c(out_i, i); out_j <- c(out_j, j); out_o <- c(out_o, o)
    }
  }
  data.frame(i = out_i, j = out_j, orientation = out_o,
             row.names = NULL, stringsAsFactors = FALSE)
}


adjust_match <- function(tbl, row1, row2, col_matsize, row_matsize) {
  stopifnot(all(c("x1","y1","x2","y2") %in% names(tbl)))
  stopifnot(is.numeric(row1), is.numeric(row2),
            row1 >= 1, row1 <= nrow(tbl),
            row2 >= 1, row2 <= nrow(tbl))
  for (nm in c("x1","y1","x2","y2")) tbl[[nm]] <- as.integer(tbl[[nm]])
  wrap1 <- function(v, n) ((as.integer(v) - 1L) %% as.integer(n)) + 1L
  others_idx <- setdiff(seq_len(nrow(tbl)), c(row1, row2))
  occ <- if (length(others_idx)) {
    rbind(
      data.frame(x = as.integer(tbl$x1[others_idx]), y = as.integer(tbl$y1[others_idx])),
      data.frame(x = as.integer(tbl$x2[others_idx]), y = as.integer(tbl$y2[others_idx]))
    )
  } else {
    data.frame(x = integer(0), y = integer(0))
  }
  r1 <- tbl[row1, c("x1","y1","x2","y2"), drop = FALSE]
  r2 <- tbl[row2, c("x1","y1","x2","y2"), drop = FALSE]
  actions <- list(
    list(which="row1", dx= 0L, dy=+1L, dir="up"),
    list(which="row1", dx= 0L, dy=-1L, dir="down"),
    list(which="row2", dx= 0L, dy=+1L, dir="up"),
    list(which="row2", dx= 0L, dy=-1L, dir="down"),
    list(which="row1", dx=+1L, dy= 0L, dir="right"),
    list(which="row1", dx=-1L, dy= 0L, dir="left"),
    list(which="row2", dx=+1L, dy= 0L, dir="right"),
    list(which="row2", dx=-1L, dy= 0L, dir="left"),
    list(which="row1", dx=+1L, dy=+1L, dir="up_right"),
    list(which="row1", dx=-1L, dy=-1L, dir="down_left"),
    list(which="row2", dx=+1L, dy=+1L, dir="up_right"),
    list(which="row2", dx=-1L, dy=-1L, dir="down_left"),
    list(which="row1", dx=-1L, dy=+1L, dir="up_left"),
    list(which="row1", dx=+1L, dy=-1L, dir="down_right"),
    list(which="row2", dx=-1L, dy=+1L, dir="up_left"),
    list(which="row2", dx=+1L, dy=-1L, dir="down_right")
  )
  if (r1$x1 == r1$x2) {
    idxs <- 1:4                 
  } else if (r1$y1 == r1$y2) {
    idxs <- 5:8                  
  } else if ((r1$x1 > r1$x2 && r1$y1 > r1$y2) ||
             (r1$x1 < r1$x2 && r1$y1 < r1$y2)) {
    idxs <- 9:12                 
  } else {
    idxs <- 13:16               
  }
  idxs <- sample(idxs, length(idxs))  
  try_move_and_check <- function(seg_row, dx, dy) {
    seg <- list(
      x1 = as.integer(tbl$x1[seg_row]), y1 = as.integer(tbl$y1[seg_row]),
      x2 = as.integer(tbl$x2[seg_row]), y2 = as.integer(tbl$y2[seg_row])
    )
    cand <- list(
      x1 = wrap1(seg$x1 + dx, col_matsize),
      y1 = wrap1(seg$y1 + dy, row_matsize),
      x2 = wrap1(seg$x2 + dx, col_matsize),
      y2 = wrap1(seg$y2 + dy, row_matsize)
    )
    clash_occ <- any( (occ$x == cand$x1 & occ$y == cand$y1) |
                      (occ$x == cand$x2 & occ$y == cand$y2) )
    if (clash_occ) return(list(ok = FALSE))
    tmp_tbl <- tbl
    tmp_tbl$x1[seg_row] <- cand$x1; tmp_tbl$y1[seg_row] <- cand$y1
    tmp_tbl$x2[seg_row] <- cand$x2; tmp_tbl$y2[seg_row] <- cand$y2
    pairs <- find_pairs(tmp_tbl, nx = col_matsize, ny = row_matsize)
    forms_pair <- nrow(pairs) > 0 && any(pairs$i == seg_row | pairs$j == seg_row)
    if (has_crossing(tmp_tbl, row_matsize = row_matsize, col_matsize = col_matsize)) {
      return(list(ok = FALSE))
    }
    if (forms_pair) {
      return(list(ok = FALSE))
    } else {
      return(list(ok = TRUE, tbl = tmp_tbl))
    }
  }
  for (k in idxs) {
    act <- actions[[k]]
    if (act$which == "row1") {
      res <- try_move_and_check(row1, act$dx, act$dy)
      if (isTRUE(res$ok)) return(res$tbl)
    } else {
      res <- try_move_and_check(row2, act$dx, act$dy)
      if (isTRUE(res$ok)) return(res$tbl)
    }
  }
  tbl
}


adjust_tbl <- function(tbl, col_matsize, row_matsize) {
  result <- find_pairs(tbl, col_matsize, row_matsize)
  if (nrow(result) == 0) return(tbl)
  has_cluster <- "cluster_size" %in% names(tbl)
  for (m in seq_len(nrow(result))) {
    row1 <- result$i[m]
    row2 <- result$j[m]
    if (has_cluster) {
      cs1 <- tbl$cluster_size[row1]
      cs2 <- tbl$cluster_size[row2]
      if (!isTRUE(cs1 == 1L) || !isTRUE(cs2 == 1L)) next
    }
    if (runif(1) >= frec_doub) next
    new_tbl <- adjust_match(tbl, row1, row2, col_matsize, row_matsize)
    if (!identical(new_tbl, tbl)) {
      tbl <- new_tbl
    }
  }
  tbl
}


merge_chain <- function(clu_tbl, verbose = FALSE) {
  clu_tbl <- Filter(function(df) {
    is.data.frame(df) &&
      nrow(df) > 0L &&
      all(c("row1","row2") %in% names(df))
  }, clu_tbl)
  if (length(clu_tbl) <= 1L) {
    return(list(
      clu_tbl = clu_tbl,
      merges  = 0L
    ))
  }
  merges <- 0L
  if (verbose) {
    cat("[merge_chain] start: edges =", count_edges(clu_tbl),
        ", clusters =", count_clusters(clu_tbl), "\n")
  }
  flip_rows <- function(x) x[nrow(x):1, , drop = FALSE]
  pos_end <- function(df, e) {
    n <- nrow(df)
    head_has <- (df$row1[1] == e) | (df$row2[1] == e)
    tail_has <- (df$row1[n] == e) | (df$row2[n] == e)
    if (head_has && !tail_has) return("head")
    if (tail_has && !head_has) return("tail")
    if (head_has && tail_has)  return("both")
    return("middle")
  }
  get_end_slide <- function(df, e, pos) {
    if (!("slide" %in% names(df))) return(NA_real_)
    n <- nrow(df)
    idx <- NA_integer_

    if (pos == "head") {
      idx <- 1L
    } else if (pos == "tail") {
      idx <- n
    } else {
      w <- which(df$row1 == e | df$row2 == e)
      if (length(w) > 0L) idx <- w[1L]
    }
    if (is.na(idx) || idx < 1L || idx > n) return(NA_real_)
    as.numeric(df$slide[idx])
  }
  repeat {
    ep_res  <- find_endpoints(clu_tbl)
    ep_info <- ep_res$ends_info

    if (!is.data.frame(ep_info) || nrow(ep_info) == 0L) {
      break
    }

    id_vec <- if (!is.null(names(clu_tbl))) {
      names(clu_tbl)
    } else {
      as.character(seq_along(clu_tbl))
    }
    id_to_idx <- setNames(seq_along(id_vec), id_vec)
    n_clu   <- length(id_vec)
    changed <- FALSE
    for (ii in seq_len(n_clu - 1L)) {
      id_i   <- id_vec[ii]
      ends_i <- ep_info$end[ep_info$cluster_id == id_i]
      if (length(ends_i) == 0L) next
      for (jj in (ii + 1L):n_clu) {
        id_j   <- id_vec[jj]
        ends_j <- ep_info$end[ep_info$cluster_id == id_j]
        if (length(ends_j) == 0L) next
        common <- intersect(ends_i, ends_j)
        if (length(common) == 0L) next
        idx_i <- id_to_idx[[id_i]]
        idx_j <- id_to_idx[[id_j]]
        if (is.null(clu_tbl[[idx_i]]) || is.null(clu_tbl[[idx_j]])) next
        df_i  <- clu_tbl[[idx_i]]
        df_j  <- clu_tbl[[idx_j]]
        all_cols <- union(names(df_i), names(df_j))
        df_i[setdiff(all_cols, names(df_i))] <- NA
        df_j[setdiff(all_cols, names(df_j))] <- NA
        df_i <- df_i[, all_cols, drop = FALSE]
        df_j <- df_j[, all_cols, drop = FALSE]
        chosen_e      <- NA_real_
        chosen_pos_i  <- NA_character_
        chosen_pos_j  <- NA_character_
        chosen_slide_i <- NA_real_
        chosen_slide_j <- NA_real_
        for (e in common) {
          pos_i <- pos_end(df_i, e)
          pos_j <- pos_end(df_j, e)
          if (pos_i == "middle" || pos_j == "middle") next
          pos_i2 <- if (pos_i == "both") "head" else pos_i
          pos_j2 <- if (pos_j == "both") "tail" else pos_j
          s_i <- get_end_slide(df_i, e, pos_i2)
          s_j <- get_end_slide(df_j, e, pos_j2)
          if (is.na(s_i) || is.na(s_j)) next
          if (s_i + s_j >= num_heptad) {
            chosen_e       <- e
            chosen_pos_i   <- pos_i2
            chosen_pos_j   <- pos_j2
            chosen_slide_i <- s_i
            chosen_slide_j <- s_j
            break
          }
        }
        if (is.na(chosen_e)) {
          next
        }
        e    <- chosen_e
        pos_i <- chosen_pos_i
        pos_j <- chosen_pos_j
        if (pos_i == "tail" && pos_j == "head") {
          df_i2 <- df_i
          df_j2 <- df_j
        } else if (pos_i == "head" && pos_j == "tail") {
          df_i2 <- flip_rows(df_i)
          df_j2 <- flip_rows(df_j)
        } else if (pos_i == "head" && pos_j == "head") {
          df_i2 <- flip_rows(df_i)
          df_j2 <- df_j
        } else if (pos_i == "tail" && pos_j == "tail") {
          df_i2 <- df_i
          df_j2 <- flip_rows(df_j)
        } else {
          if (verbose) {
            cat(sprintf(
              "[merge_chain] WARNING: endpoint %s at pos_i=%s, pos_j=%s, use raw rbind\n",
              as.character(e), pos_i, pos_j
            ))
          }
          df_i2 <- df_i
          df_j2 <- df_j
        }
        df_merged <- rbind(df_i2, df_j2)
        clu_tbl[[idx_i]] <- df_merged
        clu_tbl[[idx_j]] <- NULL
        merges  <- merges + 1L
        changed <- TRUE
        if (verbose) {
          cat(sprintf(
            "[merge_chain] merge clusters %s(%s) & %s(%s) via endpoint %s; slide_i+slide_j=%.1f >= %d; now %d clusters\n",
            id_i, pos_i, id_j, pos_j, as.character(e),
            as.numeric(chosen_slide_i + chosen_slide_j), num_heptad,
            count_clusters(clu_tbl)
          ))
        }
        break  
      }
      if (changed) break 
    }
    if (!changed) break
  }
  if (length(clu_tbl) > 0L) {
    ep_df <- do.call(rbind, lapply(seq_along(clu_tbl), function(i) {
      df <- clu_tbl[[i]]
      if (!is.data.frame(df) || nrow(df) == 0L) return(NULL)
      ends_i <- unique(c(df$row1, df$row2))
      data.frame(
        cluster_idx = i,
        end         = as.numeric(ends_i),
        stringsAsFactors = FALSE
      )
    }))
    if (!is.null(ep_df) && nrow(ep_df) > 0L) {
      ep_df <- ep_df[is.finite(ep_df$end), , drop = FALSE]
      if (nrow(ep_df) > 0L) {
        split_by_end <- split(ep_df$cluster_idx, ep_df$end)
        drop_idx_list <- lapply(split_by_end, function(cl_idx) {
          cl_idx <- unique(cl_idx)
          if (length(cl_idx) <= 1L) return(integer(0))
          keep_old <- min(cl_idx)      
          setdiff(cl_idx, keep_old)    
        })
        drop_idx <- unique(unlist(drop_idx_list, use.names = FALSE))
        if (length(drop_idx) > 0L) {
          keep_idx <- setdiff(seq_along(clu_tbl), drop_idx)
          if (verbose) {
            cat("[merge_chain] dropping NEW clusters with ambiguous endpoints.\n")
            cat("  drop_idx =", paste(sort(drop_idx), collapse = ","), "\n")
          }
          clu_tbl <- clu_tbl[keep_idx]
        }
      }
    }
  }
  if (verbose) {
    cat("[merge_chain] end  : edges =", count_edges(clu_tbl),
        ", clusters =", count_clusters(clu_tbl),
        ", merges =", merges, "\n")
  }
  list(
    clu_tbl = clu_tbl,
    merges  = merges
  )
}


make_pair_key <- function(a, b) {
  a2 <- as.integer(a)
  b2 <- as.integer(b)
  paste(pmin(a2, b2), pmax(a2, b2), sep = "_")
}


existing_pairs <- function(clu_tbl) {
  if (!is.list(clu_tbl) || length(clu_tbl) == 0) return(character(0))
  pairs <- unlist(
    lapply(clu_tbl, function(df) {
      if (!is.data.frame(df)) return(NULL)
      if (!all(c("row1","row2") %in% names(df))) return(NULL)
      make_pair_key(df$row1, df$row2)
    }),
    use.names = FALSE
  )
  unique(pairs)
}


filter_single_pair <- function(single_pair, clu_tbl) {
  if (!is.data.frame(single_pair) ||
      nrow(single_pair) == 0L ||
      !all(c("row1", "row2") %in% names(single_pair))) {
    return(single_pair)
  }
  if (!is.list(clu_tbl) || length(clu_tbl) == 0L) {
    return(single_pair)
  }
  pair_list <- lapply(clu_tbl, function(df) {
    if (!is.data.frame(df) || nrow(df) == 0L) return(NULL)
    if (!all(c("row1", "row2") %in% names(df))) return(NULL)
    data.frame(
      row1 = as.integer(df$row1),
      row2 = as.integer(df$row2)
    )
  })
  pair_list <- Filter(Negate(is.null), pair_list)
  if (length(pair_list) == 0L) {
    return(single_pair)
  }
  existing_pairs <- do.call(rbind, pair_list)
  existing_keys <- apply(existing_pairs, 1, function(v) {
    if (any(is.na(v))) return(NA_character_)
    paste(sort(as.integer(v)), collapse = "_")
  })
  sp_pairs <- single_pair[, c("row1", "row2"), drop = FALSE]
  sp_keys  <- apply(sp_pairs, 1, function(v) {
    if (any(is.na(v))) return(NA_character_)
    paste(sort(as.integer(v)), collapse = "_")
  })
  keep <- !(sp_keys %in% existing_keys)
  keep[is.na(keep)] <- TRUE

  single_pair[keep, , drop = FALSE]
}


single_pair_slide <- function(tbl, row_matsize, col_matsize,clu_tbl = list(), debug = FALSE) {
  if (debug) {
    cat("[single_pair_slide] IN  : edges =",
        count_edges(clu_tbl),
        "clusters =", count_clusters(clu_tbl), "\n")
  }
  orig_clu_tbl <- clu_tbl
  fm <- find_matches(tbl, col_matsize, row_matsize, clu_tbl)
  slide_info <- find_endpoints(clu_tbl)$ends_info
  clust_list <- data.frame(seq = numeric(0),
                           cluster = integer(0),
                           stringsAsFactors = FALSE)
  horiz <- if (!is.null(fm$horizontal) && is.data.frame(fm$horizontal))
    fm$horizontal else data.frame()
  vert  <- if (!is.null(fm$vertical)   && is.data.frame(fm$vertical))
    fm$vertical   else data.frame()
  if (nrow(horiz) > 0 && nrow(vert) > 0) {
    combine <- rbind(`rownames<-`(horiz, NULL),
                     `rownames<-`(vert,  NULL))
  } else if (nrow(horiz) > 0) {
    combine <- `rownames<-`(horiz, NULL)
  } else if (nrow(vert) > 0) {
    combine <- `rownames<-`(vert,  NULL)
  } else {
    combine <- data.frame()
  }
  if (debug) {
    cat("  [single_pair_slide] combine nrow =",
        ifelse(is.data.frame(combine), nrow(combine), 0), "\n")
    if (is.data.frame(combine) && nrow(combine) > 0) {
      utils::str(combine)
    }
  }
  if (!is.data.frame(combine) || nrow(combine) == 0) {
    clust_list <- build_clust_list(orig_clu_tbl, tbl)
    if (debug) {
      cat("[single_pair_slide] EARLY0 (no matches), keep orig; edges =",
          count_edges(orig_clu_tbl),
          "clusters =", count_clusters(orig_clu_tbl), "\n")
    }
    empty_double <- combine
    return(list(clu_tbl = orig_clu_tbl,
                clu_list = clust_list,
                double   = empty_double,
                table    = NULL))
  }
  for (cc in c("c1", "c2", "c3", "c4")) {
    if (cc %in% names(combine)) {
      col <- combine[[cc]]
      if (is.factor(col) || is.character(col)) {
        combine[[cc]] <- as.logical(as.character(col))
      } else {
        combine[[cc]] <- as.logical(col)
      }
    } else {
      combine[[cc]] <- FALSE
    }
  }
  if (!("num_matched" %in% names(combine)))
    combine$num_matched <- rowSums(combine[, c("c1","c2","c3","c4"),
                                           drop = FALSE], na.rm = TRUE)
  combine$num_matched <- as.integer(as.numeric(combine$num_matched))
  combine[c("c1","c2","c3","c4")] <- lapply(
    combine[c("c1","c2","c3","c4")],
    function(x) {
      if (is.logical(x)) return(x)
      x == "TRUE"
    }
  )
  mask_double <- (combine$c1 & combine$c4) | (combine$c2 & combine$c3)
  mask_single <- (combine$c1 != combine$c4) | (combine$c2 != combine$c3)
  mask_double[is.na(mask_double)] <- FALSE
  mask_single[is.na(mask_single)] <- FALSE
  double_pair <- combine[mask_double, , drop = FALSE]
  single_pair <- combine[mask_single, , drop = FALSE]
  single_pair$num_matched <- rowSums(
    single_pair[, c("c1","c2","c3","c4"), drop = FALSE],
    na.rm = TRUE
  )
  single_pair <- single_pair[single_pair$num_matched == 1, , drop = FALSE]
  single_pair <- filter_single_pair(single_pair, orig_clu_tbl)
    double_pair <- double_pair[double_pair$num_matched == 2,, drop = FALSE]
  pair <- if (nrow(single_pair) > 0) {rm_single(single_pair)
          } else {data.frame()}
  cl1 <- tbl$cluster[as.numeric(pair$row1)]
  cl2 <- tbl$cluster[as.numeric(pair$row2)]
  valid <- !is.na(pair$row1) & !is.na(pair$row2) &
         !is.na(cl1)      & !is.na(cl2)
  keep <- valid & (cl1 != cl2)
  pair <- pair[keep, , drop = FALSE]
  if (!is.data.frame(pair) || nrow(pair) == 0) {
    clust_list <- build_clust_list(orig_clu_tbl, tbl)
    if (debug) {
      cat("[single_pair_slide] EARLY1 (no single pair), keep orig; edges =",
          count_edges(orig_clu_tbl),
          "clusters =", count_clusters(orig_clu_tbl), "\n")
    }
    return(list(clu_tbl = orig_clu_tbl,
                clu_list = clust_list,
                double   = double_pair,
                table    = NULL))
  }
  count   <- table(c(pair$row1, pair$row2))
  seq_two <- names(count[count >= 1])
  seq_info <- lapply(seq_len(nrow(pair)), function(ii) {
    x   <- pair[ii, c("row1", "row2")]
    idx <- which(x %in% seq_two)
    if (length(idx) > 0) {
      list(row_index = ii, col_index = idx, value = x[idx])
    } else NULL
  })
  seq_info <- Filter(Negate(is.null), seq_info)
  if (length(seq_info) == 0) {
    clust_list <- build_clust_list(orig_clu_tbl, tbl)
    if (debug) {
      cat("[single_pair_slide] EARLY2 (no seq_info), keep orig; edges =",
          count_edges(orig_clu_tbl),
          "clusters =", count_clusters(orig_clu_tbl), "\n")
    }
    return(list(clu_tbl = orig_clu_tbl,
                clu_list = clust_list,
                double   = double_pair,
                table    = NULL))
  }
  row_idx <- vapply(seq_info, function(x) x$row_index, integer(1))
  mess    <- pair[row_idx, , drop = FALSE]
  direct_cols <- c("c1_direct", "c2_direct", "c3_direct", "c4_direct")
  data_list   <- arrange_chain(mess)
  has_slide_info <- is.data.frame(slide_info) && nrow(slide_info) > 0L
  if (has_slide_info) {
    slide_info$end   <- as.numeric(slide_info$end)
    slide_info$slide <- as.numeric(slide_info$slide)
  }
  for (k in seq_along(data_list)) {
    tmp <- data_list[[k]]
    tmp$row1 <- as.numeric(tmp$row1)
    tmp$row2 <- as.numeric(tmp$row2)
    orig_idx <- tmp$orig_row
    num_rows <- nrow(tmp)
    if (num_rows == 0L) next
    if (!"slide" %in% names(tmp)) tmp$slide <- rep(NA_integer_, num_rows)
    if (num_rows == 1L) {
      if (has_slide_info) {
        in1 <- tmp$row1[1] %in% slide_info$end
        in2 <- tmp$row2[1] %in% slide_info$end
        if (in1 && in2) {
          idx1_slide <- slide_info$slide[slide_info$end == tmp$row1[1]]
          idx2_slide <- slide_info$slide[slide_info$end == tmp$row2[1]]
          cand <- c(idx1_slide, idx2_slide)
          cand <- cand[is.finite(cand) & !is.na(cand) & cand >= 1]
          lim <- max(1L, min(as.integer(cand)))
          lim <- min(lim, max(1L, num_heptad - 1L))
          tmp$slide[1] <- sample.int(lim, 1L)
        } else if (in1 | in2) {
          end_val <- if (in1) tmp$row1[1] else tmp$row2[1]
          slides  <- slide_info$slide[slide_info$end == end_val]
          slides  <- slides[is.finite(slides) & !is.na(slides)]
          start <- max(1L, num_heptad - max(slides))
          endv  <- max(1L, num_heptad - 1L)
          if (start > endv) start <- endv
          tmp$slide[1] <- if (start == endv) start else sample(start:endv, 1L)
        } else {
          ub <- max(1L, num_heptad - 1L)
          tmp$slide[1] <- sample.int(ub, 1L)
        }
      } else {
        ub <- max(1L, num_heptad - 1L)
        tmp$slide[1] <- sample.int(ub, 1L)
      }
    } else {
      ub <- max(1L, num_heptad - 1L)
      tmp$slide[1] <- sample.int(ub, 1L)
      for (j in 2:num_rows) {
        start <- max(1L, num_heptad - tmp$slide[j - 1])
        endv  <- max(1L, num_heptad - 1L)
        if (start > endv) start <- endv
        tmp$slide[j] <- if (start == endv) start else sample(start:endv, 1L)
      }
    }
    direct_vals <- mess[orig_idx,
                        intersect(direct_cols, names(mess)),
                        drop = FALSE]
    direct_vals <- data.frame(lapply(direct_vals, as.character),
                              stringsAsFactors = FALSE)
    direction <- apply(direct_vals, 1, function(x) {
      vals <- x[!is.na(x) & x != "NA"]
      if (length(vals) == 0) NA_character_ else paste(vals, collapse = ";")
    })
    tmp$direction <- sub(";.*$", "", direction)

    data_list[[k]] <- tmp[, setdiff(names(tmp),
                                    c("pos_in_chain", "component")),
                          drop = FALSE]
  }
  len <- length(clu_tbl)
  for (k in seq_along(data_list)) {
    tmp_df <- data_list[[k]]
    if (!is.data.frame(tmp_df) || nrow(tmp_df) == 0) next
    for (j in seq_len(nrow(tmp_df))) {
      tmp_data <- tmp_df[j, , drop = FALSE]
      dir_val  <- sub(";.*$", "", tmp_data$direction)
      energy_rows <- pot_data[
        which(pot_data$slide == tmp_data$slide &
                pot_data$direction == dir_val),
        , drop = FALSE
      ]
      if (!is.data.frame(energy_rows) || nrow(energy_rows) == 0) next
      prob <- prob_from_score(energy_rows$sum, mode = "low", alpha = 1)
      prob <- suppressWarnings(as.numeric(prob))
      prob[!is.finite(prob)] <- 0
      nr <- nrow(energy_rows)
      if (length(prob) != nr || sum(prob) <= 0) prob <- rep(1 / nr, nr)
      bound_flag <- FALSE
      attempts   <- 0L
      while (attempts < attempt_time && !bound_flag) {
        attempts <- attempts + 1L
        pick <- if (nr == 1L) 1L else sample.int(nr, 1L, prob = prob)
        choosed <- energy_rows[pick, , drop = FALSE]
        bound_flag <- (runif(1) <= choosed$bind)
      }
      if (bound_flag) {
        tobind <- tmp_data[, setdiff(names(tmp_data), names(choosed)),
                           drop = FALSE]
        idx <- k + len
        if (length(clu_tbl) < idx ||
            is.null(clu_tbl[[idx]]) ||
            !is.data.frame(clu_tbl[[idx]])) {
          clu_tbl[[idx]] <- cbind(choosed, tobind)
        } else {
          clu_tbl[[idx]] <- rbind(clu_tbl[[idx]], cbind(choosed, tobind))
        }
      }
    }
  }
  clu_tbl <- merge_chain(clu_tbl)$clu_tbl
  clu_tbl <- Filter(function(x) is.data.frame(x) && nrow(x) > 0, clu_tbl)
  clust_list <- build_clust_list(clu_tbl, tbl)
  if (debug) {
    cat("[single_pair_slide] OUT : edges =",
        count_edges(clu_tbl),
        "clusters =", count_clusters(clu_tbl), "\n")
  }
  pair_grid <- if (length(clu_tbl) == 0) data.table::data.table()
  else data.table::rbindlist(clu_tbl, fill = TRUE)
  tmp_res <- list()
  if (is.data.frame(fm$horizontal) && nrow(fm$horizontal) > 0)
    tmp_res <- c(tmp_res, list(fm$horizontal))
  if (is.data.frame(fm$vertical)   && nrow(fm$vertical)   > 0)
    tmp_res <- c(tmp_res, list(fm$vertical))
  result_tbl <- if (length(tmp_res) == 0) data.table::data.table()
  else data.table::rbindlist(tmp_res, fill = TRUE)
  table <- NULL
  if (nrow(pair_grid) > 0 &&
      is.data.frame(result_tbl) &&
      nrow(result_tbl) > 0) {
    pair_grid$pair  <- paste(pair_grid$row1,  pair_grid$row2,  sep = "_")
    result_tbl$pair <- paste(result_tbl$row1, result_tbl$row2, sep = "_")
    tbl_matched <- result_tbl[result_tbl$pair %in% pair_grid$pair,
                              , drop = FALSE]
    if (nrow(tbl_matched) > 0) {
      merged <- merge(
        tbl_matched,
        as.data.frame(pair_grid)[,
          c("pair","slide","direction","sum","bind","unbind"),
          drop = FALSE],
        by = "pair", all.x = TRUE
      )
      merged$r_1 <- NA_real_; merged$r_2 <- NA_real_
      for (i in seq_len(nrow(merged))) {
        data1 <- tbl[as.integer(merged$row1[i]), , drop = FALSE]
        data2 <- tbl[as.integer(merged$row2[i]), , drop = FALSE]
        row_1 <- as.list(lapply(data1[, c("x1","y1","x2","y2")], as.numeric))
        row_2 <- as.list(lapply(data2[, c("x1","y1","x2","y2")], as.numeric))
        r <- pairbe(row_1, row_2)
        merged$r_1[i] <- r["r1"]; merged$r_2[i] <- r["r2"]
      }
      table <- merged
    }
  }
  list(clu_tbl = clu_tbl,
       clu_list = clust_list,
       double   = double_pair,
       table    = table)
}


count_edges <- function(clu_tbl) {
  if (!is.list(clu_tbl) || length(clu_tbl) == 0) return(0L)
  sum(vapply(clu_tbl, function(x) {
    if (is.data.frame(x)) nrow(x) else 0L
  }, integer(1)))
}


count_clusters <- function(clu_tbl) {
  if (!is.list(clu_tbl) || length(clu_tbl) == 0) return(0L)
  sum(vapply(clu_tbl, function(x) {
    is.data.frame(x) && nrow(x) > 0L
  }, logical(1)))
}


double_pair_slide <- function(tbl, row_matsize, col_matsize, clu_tbl = list(), debug = FALSE) {
  result <- single_pair_slide(tbl, row_matsize, col_matsize, clu_tbl, debug = debug)
  clu_tbl <- result$clu_tbl
  clust_list <- result$clu_list
  double_pair <- result$double
  direct_cols <- c("c1_direct", "c2_direct", "c3_direct", "c4_direct")
  dp_nrow <- if (!is.null(double_pair) && is.data.frame(double_pair)) nrow(double_pair) else 0L
  if (debug) cat("DEBUG double_pair_slide: double_pair nrow =", dp_nrow, "\n")
  double_clu_tbl <- vector("list", max(1, dp_nrow))
  if (dp_nrow > 0) {
    double_pair[] <- lapply(double_pair, function(x) {
      if (is.character(x)) {
        x[x == "antian"] <- "anti"
      }
      x
    })
    direction <- apply(double_pair[, direct_cols, drop = FALSE], 1, function(x) {
      vals <- x[!is.na(x) & x != "NA"]
      if (length(vals) == 0) NA else vals[1]
    })
    dou_data <- cbind(orig_row = seq_len(dp_nrow), double_pair[, c("row1", "row2"), drop = FALSE])
    for (ii in seq_len(dp_nrow)) {
      energy_rows <- pot_data[which(pot_data$direction == direction[ii] & pot_data$slide == 0), , drop = FALSE]
      if (nrow(energy_rows) == 0) {
        double_clu_tbl[[ii]] <- data.frame()
        next
      }
      prob <- prob_from_score(energy_rows$sum, mode = "low", alpha = beta)
      bound_flag <- FALSE
      attempts <- 0
      while (attempts < attempt_time && !bound_flag) {
        attempts <- attempts + 1
        choosed <- energy_rows[sample(seq_len(nrow(energy_rows)), 1, prob = prob), , drop = FALSE]
        bound_flag <- (runif(1) < choosed$bind)
      }
      if (bound_flag) {
        double_clu_tbl[[ii]] <- cbind(choosed, dou_data[ii, , drop = FALSE])
      } else {
        double_clu_tbl[[ii]] <- NULL
      }
    }
  } else {
    double_clu_tbl <- list()
  }
  clu_tbl <- c(clu_tbl, double_clu_tbl)
  if (length(clu_tbl) > 0) {
    if (!is.null(clust_list) && is.data.frame(clust_list) && nrow(clust_list) > 0) {
      num <- as.integer(max(clust_list$cluster, na.rm = TRUE))
    } else {
      num <- 0L
    }
    if (debug) {
      cat("DEBUG: clust_list class:", class(clust_list), " nrow:", if (is.data.frame(clust_list)) nrow(clust_list) else NA, "\n")
      cat("DEBUG: computed num =", num, "\n")
    }
    success_idx <- integer(0)
    if (length(double_clu_tbl) > 0) {
      success_idx <- which(sapply(double_clu_tbl, function(x) is.data.frame(x) && nrow(x) > 0))
    }
    if (length(success_idx) == 0) {
      clust_double_list <- list()
    } else {
      clust_double_list <- lapply(success_idx, function(ii) {
        tmp <- double_pair[ii, , drop = FALSE]
        rows <- unique(na.omit(c(tmp$row1, tmp$row2)))
        if (debug) {
          cat("== Iteration", ii, "==\n")
          print(tmp)
          cat(" rows:", if (length(rows) > 0) paste(rows, collapse = " ") else "(empty)",
              " (length =", length(rows), ")\n")
          cat(" ii+num candidate:", ii + num, "\n")
        }
        if (length(rows) == 0) return(NULL)
        data.frame(seq = as.character(tbl$id[as.integer(rows)]),
                   cluster = rep(as.integer(ii + num), length(rows)),
                   stringsAsFactors = FALSE)
      })
      clust_double_list <- Filter(Negate(is.null), clust_double_list)
    }
    clust_double <- if (length(clust_double_list) > 0) do.call(rbind, clust_double_list) else NULL
    if (is.null(clust_list) || !is.data.frame(clust_list) || nrow(clust_list) == 0) {
      clust_list <- data.frame(seq = numeric(0), cluster = integer(0), stringsAsFactors = FALSE)
    } else {
      clust_list$seq <- as.numeric(as.character(clust_list$seq))
      clust_list$cluster <- as.integer(clust_list$cluster)
    }
    if (!is.null(clust_double) && nrow(clust_double) > 0) {
      clust_double$seq <- as.numeric(as.character(clust_double$seq))
      clust_double$cluster <- as.integer(clust_double$cluster)
      if (nrow(clust_list) > 0) {
        clust_double <- clust_double %>% dplyr::filter(!seq %in% clust_list$seq)
        if (nrow(clust_double) == 0) clust_double <- NULL
      }
    }
    if (!is.null(clust_double) && nrow(clust_double) > 0) {
      allclu <- dplyr::bind_rows(clust_list, clust_double)
    } else {
      allclu <- clust_list
    }
    if (nrow(allclu) > 0) {
      allclu <- allclu %>%
        group_by(cluster) %>%
        mutate(cluster_size = n()) %>%
        ungroup()
    } else {
      allclu <- data.frame(seq = numeric(0),
                           cluster = integer(0),
                           cluster_size = integer(0),
                           stringsAsFactors = FALSE)
    }
  } else {
    allclu <- tbl %>%
      mutate(seq = seq_len(n()), cluster = seq_len(n()), cluster_size = 1) %>%
      select(seq, cluster, cluster_size)
  }

  if (debug) {
    cat("DEBUG double_pair_slide: returning clu_tbl length:", length(clu_tbl),
        " ; allclu rows:", nrow(allclu), "\n")
    if (nrow(allclu) > 0) str(allclu)
  }
  return(list(clu_tbl = clu_tbl, clu_list = allclu))
}

normalize_clulist <- function(x) {
  if (is.null(x)) {
    return(data.frame(seq = character(0), cluster = integer(0), cluster_size = integer(0), stringsAsFactors = FALSE))
  }
  if (is.list(x) && !is.data.frame(x)) {
    df_elems <- Filter(is.data.frame, x)
    if (length(df_elems) > 0) {
      x <- tryCatch(do.call(rbind, df_elems), error = function(e) x)
    }
  }
  if (is.data.frame(x)) {
    if (!("seq" %in% names(x))) {
      candidates <- intersect(c("seq", "id", "ID", "Seq"), names(x))
      if (length(candidates) >= 1) names(x)[which(names(x) == candidates[1])] <- "seq"
    }
    if (!("cluster" %in% names(x))) x$cluster <- NA_integer_
    if (!("cluster_size" %in% names(x))) x$cluster_size <- NA_integer_
    x$seq <- as.character(x$seq)
    x$cluster <- as.integer(as.numeric(as.character(x$cluster)))
    x$cluster_size <- as.integer(as.numeric(as.character(x$cluster_size)))
    for (col in c("seq", "cluster", "cluster_size")) {
      if (!col %in% names(x)) x[[col]] <- vector(mode = ifelse(col == "seq", "character", "integer"), length = 0)
    }
    return(x[, c("seq", "cluster", "cluster_size"), drop = FALSE])
  }
  data.frame(seq = character(0), cluster = integer(0), cluster_size = integer(0), stringsAsFactors = FALSE)
}

assignlist_to_tbl<- function(tbl, clust_list, row_matsize = NULL, col_matsize = NULL, debug = FALSE) {
  result <- normalize_clulist(clust_list)
  if (!("id" %in% names(tbl))) {
    if (debug) message("assignlist_to_tbl_safe: no 'id' column; creating from row numbers")
    tbl$id <- as.character(seq_len(nrow(tbl)))
  } else {
    tbl$id <- as.character(tbl$id)
  }
  if (debug) {
    message("assignlist_to_tbl_safe: normalized result rows = ", nrow(result))
    if (nrow(result) > 0) print(utils::head(result))
  }
  if (nrow(result) > 0) {
    result <- result %>%
      dplyr::arrange(dplyr::desc(cluster_size), cluster) %>%
      dplyr::distinct(seq, .keep_all = TRUE)
  }
  out <- tbl
  out$cluster <- NA_integer_
  out$cluster_size <- NA_integer_
  if (nrow(result) > 0) {
    idx <- match(out$id, result$seq)
    matched <- which(!is.na(idx))
    if (length(matched) > 0) {
      out$cluster[matched] <- result$cluster[idx[matched]]
      out$cluster_size[matched] <- result$cluster_size[idx[matched]]
    }
  }
  missing_idx <- which(is.na(out$cluster))
  if (nrow(result) > 0 && !all(is.na(result$cluster))) {
    start_val <- as.integer(max(result$cluster, na.rm = TRUE) + 1L)
  } else {
    start_val <- 1L
  }
  if (length(missing_idx) > 0) {
    out$cluster[missing_idx] <- seq(start_val, length.out = length(missing_idx))
  }
  out$cluster_size[is.na(out$cluster_size)] <- 1L
  if (debug) {
    message("assignlist_to_tbl_safe: finished. nrow(tbl)=", nrow(tbl), "; assigned clusters=", sum(!is.na(out$cluster)))
  }
  return(out)
}


safe_nrow <- function(x) {
  if (is.null(x)) return(0L)
  if (length(x) == 1 && is.na(x)) return(0L)
  if (is.data.frame(x) || is.matrix(x)) {
    nr <- tryCatch(nrow(x), error = function(e) NA)
    if (is.na(nr)) return(0L)
    return(as.integer(nr))
  }
  if (is.list(x)) return(as.integer(length(x)))
  if (is.atomic(x)) return(as.integer(length(x)))
  return(0L)
}


split_one_cluster <- function(df) {
  if (!is.data.frame(df) || nrow(df) == 0) return(list())
  if (!all(c("row1","row2") %in% names(df))) return(list(df))
  df2 <- df
  df2$list_id <- NULL
  df2$row_id  <- NULL
  nodes <- unique(c(df2$row1, df2$row2))
  nodes <- nodes[!is.na(nodes)]
  if (length(nodes) == 0) return(list(df2))
  neigh_list <- lapply(nodes, function(v) integer(0))
  names(neigh_list) <- as.character(nodes)
  for (k in seq_len(nrow(df2))) {
    a <- df2$row1[k]; b <- df2$row2[k]
    if (is.na(a) || is.na(b)) next
    na <- as.character(a); nb <- as.character(b)
    neigh_list[[na]] <- unique(c(neigh_list[[na]], b))
    neigh_list[[nb]] <- unique(c(neigh_list[[nb]], a))
  }
  visited <- setNames(rep(FALSE, length(nodes)), as.character(nodes))
  comps <- list()
  for (v in nodes) {
    vname <- as.character(v)
    if (visited[[vname]]) next
    queue <- c(v)
    comp_nodes <- integer(0)
    while (length(queue) > 0) {
      cur  <- queue[1]
      queue <- queue[-1]
      cname <- as.character(cur)
      if (visited[[cname]]) next
      visited[[cname]] <- TRUE
      comp_nodes <- c(comp_nodes, cur)
      nb <- neigh_list[[cname]]
      nb <- nb[!visited[as.character(nb)]]
      queue <- c(queue, nb)
    }
    sub <- df2[df2$row1 %in% comp_nodes & df2$row2 %in% comp_nodes, , drop = FALSE]
    if (nrow(sub) > 0) {
      comps[[length(comps) + 1L]] <- sub
    }
  }
  if (length(comps) == 0) comps <- list(df2)
  comps
}


split_cluster_tbl <- function(cluster_tbl) {
  out <- list()
  for (i in seq_along(cluster_tbl)) {
    df <- cluster_tbl[[i]]
    if (!is.data.frame(df) || safe_nrow(df) == 0) next
    comps <- split_one_cluster(df)
    if (length(comps) > 0) {
      out <- c(out, comps)   
    }
  }
  out
}


remove_idx_break <- function(cluster_tbl, idx_break, debug = FALSE) {
  cluster_info_list <- lapply(seq_along(cluster_tbl), function(i) {
    df <- cluster_tbl[[i]]
    if (is.data.frame(df) && nrow(df) > 0) {
      df$list_id <- i
      df$row_id  <- seq_len(nrow(df))
      return(df)
    } else {
      return(NULL)
    }
  })
  cluster_info_list <- Filter(Negate(is.null), cluster_info_list)
  if (length(cluster_info_list) == 0) {
    if (debug) cat("DEBUG remove_idx_break: cluster_info_list is empty\n")
    if (length(idx_break) == 0) return(cluster_tbl)
    return(cluster_tbl)
  }
  cluster_info <- do.call(rbind, cluster_info_list)
  if (length(idx_break) == 0) return(cluster_tbl)
  idx_break <- idx_break[!is.na(idx_break)]
  if (length(idx_break) == 0) return(cluster_tbl)
  idx_break <- as.integer(idx_break)
  valid_idx <- idx_break[idx_break >= 1 & idx_break <= nrow(cluster_info)]
  if (length(valid_idx) == 0) return(cluster_tbl)
  j <- valid_idx
  list_idx <- cluster_info$list_id[j]
  rmrow    <- cluster_info$row_id[j]
  keep <- !is.na(list_idx) & !is.na(rmrow)
  if (!all(keep) && debug) {
    cat("DEBUG remove_idx_break: some idx_break entries had NA list_idx/rmrow and were ignored\n")
  }
  list_idx <- list_idx[keep]
  rmrow <- rmrow[keep]
  if (length(list_idx) == 0) return(cluster_tbl)
  to_delete <- split(rmrow, list_idx)
  for (li in names(to_delete)) {
    li_int <- suppressWarnings(as.integer(li))
    if (is.na(li_int) || li_int < 1 || li_int > length(cluster_tbl)) {
      if (debug) cat("DEBUG remove_idx_break: skipping invalid list index:", li, "\n")
      next
    }
    rows <- to_delete[[li]]
    rows <- rows[!is.na(rows) &
                   rows >= 1 &
                   rows <= safe_nrow(cluster_tbl[[li_int]])]
    if (length(rows) == 0) next
    cluster_tbl[[li_int]] <- cluster_tbl[[li_int]][-rows, , drop = FALSE]
  }
  cluster_tbl <- cluster_tbl[sapply(cluster_tbl, function(x) safe_nrow(x) > 0)]
  if (length(cluster_tbl) == 0) return(cluster_tbl)
  cluster_tbl <- split_cluster_tbl(cluster_tbl)
  cluster_tbl
}


break_chain <- function(tbl, row_matsize, col_matsize, clu_tbl, thre,debug = FALSE) {
  cluster_tbl <- clu_tbl
  if (is.null(cluster_tbl) || length(cluster_tbl) == 0) {
    if (debug) cat("DEBUG break_chain: cluster_tbl empty -> returning original\n")
    return(list(tbl = tbl, clu_tbl = clu_tbl))
  }
  cluster_info_list <- lapply(seq_along(cluster_tbl), function(i) {
    df <- cluster_tbl[[i]]
    if (is.data.frame(df) && nrow(df) > 0) {
      df$list_id <- i
      df$row_id  <- seq_len(nrow(df))
      df
    } else {
      NULL
    }
  })
  cluster_info_list <- Filter(Negate(is.null), cluster_info_list)
  if (length(cluster_info_list) == 0) {
    if (debug) cat("DEBUG break_chain: no valid cluster entries\n")
    return(list(tbl = tbl, clu_tbl = clu_tbl))
  }
  cluster_info <- do.call(rbind, cluster_info_list)
  if (safe_nrow(cluster_info) == 0) {
    if (debug) cat("DEBUG break_chain: cluster_info has zero rows\n")
    return(list(tbl = tbl, clu_tbl = clu_tbl))
  }
  if (!"unbind" %in% names(cluster_info)) {
    stop("cluster_info does not contain 'unbind' column")
  }
  len      <- nrow(cluster_info)
  test_num <- sum(cluster_info$unbind > thre)
  break_point <- min(len, test_num)
  if (break_point <= 0) {
    if (debug) cat("DEBUG break_chain: break_point <= 0, no breaking\n")
    return(list(tbl = tbl, clu_tbl = clu_tbl))
  }
  probs   <- prob_from_score(cluster_info$unbind, mode = "high", alpha = 1)
  tmp_idx <- sample(seq_len(len), size = break_point, prob = probs)
  rand    <- runif(length(tmp_idx), min = 0, max = 2 * thre)
  sel_rel <- which(cluster_info$unbind[tmp_idx] > rand)
  if (length(sel_rel) == 0) {
    if (debug) cat("DEBUG break_chain: no selected edges pass random threshold\n")
    clu_tbl_new <- cluster_tbl
  } else {
    idx_break  <- tmp_idx[sel_rel]
    clu_tbl_new <- remove_idx_break(cluster_tbl, idx_break, debug = debug)
  }
  clust_list <- data.frame(seq = integer(),
                           cluster = integer(),
                           stringsAsFactors = FALSE)
  for (i in seq_along(clu_tbl_new)) {
    tmp <- clu_tbl_new[[i]]
    if (!is.data.frame(tmp) || nrow(tmp) == 0) next
    rows <- unique(c(tmp$row1, tmp$row2))
    rows <- rows[!is.na(rows)]
    if (length(rows) == 0) next

    clust_list <- rbind(
      clust_list,
      data.frame(seq = rows,
                 cluster = i,
                 stringsAsFactors = FALSE)
    )
  }
  if (nrow(clust_list) == 0) {
    if (debug) cat("DEBUG break_chain: clust_list empty after breaking\n")
    return(list(tbl = tbl, clu_tbl = clu_tbl_new))
  }
  clust_list$cluster <- as.numeric(as.character(clust_list$cluster))
  clust_list <- clust_list[order(clust_list$cluster), ]
  clust_list <- clust_list %>%
    dplyr::group_by(cluster) %>%
    dplyr::mutate(cluster_size = n()) %>%
    dplyr::ungroup()
  tbl_new <- assignlist_to_tbl(tbl, clust_list, row_matsize, col_matsize)
  list(tbl = tbl_new, clu_tbl = clu_tbl_new)
}


make_gaussian_kernel <- function(sigma, R) {
  r <- floor(R)
  x <- -r:r
  kx <- dnorm(x, mean = 0, sd = sigma)
  k  <- outer(kx, kx)
  k / sum(k)
}


trans <- function(tbl, row_matsize, col_matsize){
  mat <- matrix(0, nrow = row_matsize, ncol = col_matsize)
  x1 <- as.integer(tbl$x1)
  y1 <- as.integer(tbl$y1)
  x2 <- as.integer(tbl$x2)
  y2 <- as.integer(tbl$y2)
  x1 <- pmin(pmax(x1, 1), col_matsize)
  y1 <- pmin(pmax(y1, 1), row_matsize)
  x2 <- pmin(pmax(x2, 1), col_matsize)
  y2 <- pmin(pmax(y2, 1), row_matsize)
  mat[cbind(y1, x1)] <- 1
  mat[cbind(y2, x2)] <- 2
  return(mat)
}


circ_idx <- function(idx, n) { ((idx - 1) %% n) + 1 }


fft2 <- function(x) {
  fft(apply(x, 2, fft))
}


ifft2 <- function(x) {
  Re(fft(apply(x, 2, fft), inverse = TRUE)) / length(x)
}


convolve2d_fft <- function(mat, kernel) {
  mat <- as.matrix(mat)
  storage.mode(mat)    <- "double"
  storage.mode(kernel) <- "double"
  if (!is.numeric(mat) || !is.numeric(kernel))
    stop("mat and kernel must be numeric matrices")
  M <- nrow(mat); N <- ncol(mat)
  kr <- nrow(kernel); kc <- ncol(kernel)
  center_r <- (kr %/% 2) + 1
  center_c <- (kc %/% 2) + 1
  kernel_padded <- matrix(0, M, N)
  u <- 1:kr; v <- 1:kc
  rpos <- ((u - center_r) %% M) + 1
  cpos <- ((v - center_c) %% N) + 1
  for (i in seq_len(kr)) kernel_padded[rpos[i], cpos] <- kernel[i, ]
  conv_cplx <- fft2(mat) * fft2(kernel_padded)
  conv_real <- ifft2(conv_cplx)
  conv_real[abs(conv_real) < 1e-12] <- 0
  conv_real
}


compute_density <- function(tbl, sigma, R, row_matsize, col_matsize) {
  mat <- trans(tbl, row_matsize, col_matsize)                 
  occ <- (mat != 0) * 1                      
  kernel <- make_gaussian_kernel(sigma, R) 
  rho <- convolve2d_fft(occ, kernel)
  return(rho)
}


make_offsets <- function(R) {
  r <- floor(R)
  x <- -r:r; y <- -r:r
  gx <- rep(x, each = length(y))
  gy <- rep(y, times = length(x))
  mask <- (gx^2 + gy^2) <= R^2
  offsets <- cbind(gx[mask], gy[mask])   
  offsets <- offsets[!(offsets[,1] == 0 & offsets[,2] == 0), , drop = FALSE]
  return(offsets)
}


cluster_density <- function(tbl, row_matsize, col_matsize, R, sigma) {
     tbl1<-tbl
  offsets <- make_offsets(R)   
  k <- nrow(offsets)
  rho <- compute_density(tbl1, sigma, R, row_matsize, col_matsize)
  clusters <- unique(tbl1$cluster)
  tbl1$density <- NA_real_
  for (cl in clusters) {
    idx <- which(tbl1$cluster == cl)
    tmp <- tbl1[idx, c("x1","y1","x2","y2")]
    tmp_data <- matrix(t(as.matrix(tmp)), ncol=2, byrow=TRUE)
    tmp_data <- matrix(as.numeric(tmp_data), ncol = ncol(tmp_data))
    n <- nrow(tmp_data)
    all_coords <- matrix(0, n*k, 2)
    all_coords[,1] <- rep(tmp_data[,1], each=k) + rep(offsets[,1], times=n)
    all_coords[,2] <- rep(tmp_data[,2], each=k) + rep(offsets[,2], times=n)
    all_coords[, 1] <- ((all_coords[, 1] - 1) %% col_matsize) + 1
    all_coords[, 2] <- ((all_coords[, 2] - 1) %% row_matsize) + 1
    coord_unique <- unique(all_coords)
    rho_value <- mean(rho[cbind(coord_unique[,2], coord_unique[,1])])
    tbl1$density[idx] <- rho_value
  }
  return(tbl1)
}


diffusion_probabilities <- function(tbl, row_matsize, col_matsize, R, gamma, sigma) {   
  tbl<-cluster_density(tbl, row_matsize, col_matsize, R, sigma)
  size <- tbl$cluster_size
  sur_density <- tbl$density
  move_prob <- (alpha ^ sur_density) * (beta ^ (size - 1))
  tbl$move_prob<-move_prob
  return(tbl)
}


random_set <- function(tbl) {
  if (!("direct1" %in% names(tbl))) tbl$direct1 <- NA_character_
  if (!("direct2" %in% names(tbl))) tbl$direct2 <- NA_character_
  if (is.factor(tbl$direct1)) tbl$direct1 <- as.character(tbl$direct1)
  if (is.factor(tbl$direct2)) tbl$direct2 <- as.character(tbl$direct2)
  pick_dir <- function(i) {
    if (!is.na(tbl$x1[i]) && !is.na(tbl$x2[i]) &&
        as.integer(tbl$x1[i]) == as.integer(tbl$x2[i])) {
      sample(c("left","right"), 1L)
    } else if (!is.na(tbl$y1[i]) && !is.na(tbl$y2[i]) &&
               as.integer(tbl$y1[i]) == as.integer(tbl$y2[i])) {
      sample(c("up","down"), 1L)
    } else {
      sample(c("up","down","left","right"), 1L)
    }
  }
  idx1 <- which(!is.na(tbl$direct1) & tbl$direct1 == "random")
  if (length(idx1) > 0) {
    dirs1 <- vapply(idx1, pick_dir, FUN.VALUE = character(1))
    tbl$direct1[idx1] <- dirs1
    need_sync <- idx1[ is.na(tbl$direct2[idx1]) | tbl$direct2[idx1] == "random" ]
    if (length(need_sync) > 0) {
      tbl$direct2[need_sync] <- dirs1[match(need_sync, idx1)]
    }
  }
  idx2 <- which(!is.na(tbl$direct2) & tbl$direct2 == "random")
  if (length(idx2) > 0) {
    dirs2 <- vapply(idx2, pick_dir, FUN.VALUE = character(1))
    tbl$direct2[idx2] <- dirs2
  }
  tbl
}


random_set <- function(tbl) {
  if (!("direct1" %in% names(tbl))) tbl$direct1 <- NA_character_
  if (!("direct2" %in% names(tbl))) tbl$direct2 <- NA_character_
  if (is.factor(tbl$direct1)) tbl$direct1 <- as.character(tbl$direct1)
  if (is.factor(tbl$direct2)) tbl$direct2 <- as.character(tbl$direct2)
  n <- nrow(tbl)
  dir_all <- rep(NA_character_, n)
  use1 <- !is.na(tbl$direct1) & tbl$direct1 != "random"
  dir_all[use1] <- tbl$direct1[use1]
  use2 <- is.na(dir_all) & !is.na(tbl$direct2) & tbl$direct2 != "random"
  dir_all[use2] <- tbl$direct2[use2]
  pick_dir <- function(i) {
    if (!is.na(tbl$x1[i]) && !is.na(tbl$x2[i]) &&
        as.integer(tbl$x1[i]) == as.integer(tbl$x2[i])) {
      sample(c("left","right"), 1L)
    } else if (!is.na(tbl$y1[i]) && !is.na(tbl$y2[i]) &&
               as.integer(tbl$y1[i]) == as.integer(tbl$y2[i])) {
      sample(c("up","down"), 1L)
    } else {
      sample(c("up","down","left","right"), 1L)
    }
  }
  need_random <- is.na(dir_all) |
    ((!is.na(tbl$direct1) & tbl$direct1 == "random") &
     is.na(dir_all)) |
    ((!is.na(tbl$direct2) & tbl$direct2 == "random") &
     is.na(dir_all))
  if (any(need_random)) {
    idx <- which(need_random)
    dir_all[idx] <- vapply(idx, pick_dir, FUN.VALUE = character(1))
  }
  is_vert  <- !is.na(tbl$x1) & !is.na(tbl$x2) &
              (as.integer(tbl$x1) == as.integer(tbl$x2))
  is_horiz <- !is.na(tbl$y1) & !is.na(tbl$y2) &
              (as.integer(tbl$y1) == as.integer(tbl$y2))
  fix_mismatch_all <- function(dirvec) {
    bad_vert <- which(is_vert & !is.na(dirvec) & dirvec %in% c("up","down"))
    if (length(bad_vert) > 0) {
      dirvec[bad_vert] <- sample(c("left","right"),
                                 length(bad_vert), replace = TRUE)
    }
    bad_horiz <- which(is_horiz & !is.na(dirvec) & dirvec %in% c("left","right"))
    if (length(bad_horiz) > 0) {
      dirvec[bad_horiz] <- sample(c("up","down"),
                                  length(bad_horiz), replace = TRUE)
    }
    dirvec
  }
  dir_all <- fix_mismatch_all(dir_all)
  tbl$direct1 <- dir_all
  tbl$direct2 <- dir_all
  tbl
}


find_complementary_celllist <- function(tbl, threshold) {
  complement <- c("up" = "down", "down" = "up",
                  "left" = "right", "right" = "left")
  points <- dplyr::bind_rows(
    tbl %>% dplyr::select(id, x = x1, y = y1, direct = direct1),
    tbl %>% dplyr::select(id, x = x2, y = y2, direct = direct2)
  )
  points$x <- as.numeric(points$x)
  points$y <- as.numeric(points$y)
  points$cell_x <- floor(points$x / threshold)
  points$cell_y <- floor(points$y / threshold)
  cell_list <- split(points, interaction(points$cell_x, points$cell_y))
  results <- list()
  for (i in seq_len(nrow(points))) {
    p <- points[i, ]
    comp_dir <- complement[p$direct]
    neigh_cells <- expand.grid(
      cx = (p$cell_x-1):(p$cell_x+1),
      cy = (p$cell_y-1):(p$cell_y+1)
    )
    matches <- data.frame()
    for (k in seq_len(nrow(neigh_cells))) {
      key <- paste(neigh_cells$cx[k], neigh_cells$cy[k], sep=".")
      if (key %in% names(cell_list)) {
        cand <- cell_list[[key]]
        cand <- cand[cand$id != p$id & cand$direct == comp_dir, ]
        if (nrow(cand) > 0) {
          cand$dist <- sqrt((cand$x - p$x)^2 + (cand$y - p$y)^2)
          cand <- cand[cand$dist <= threshold, ]
          if (nrow(cand) > 0) {
            matches <- rbind(matches, cand)
          }
        }
      }
    }
    if (nrow(matches) > 0) {
      results[[length(results) + 1]] <- data.frame(
        p_id = p$id, p_x = p$x, p_y = p$y, p_dir = p$direct,
        match_id = matches$id, match_x = matches$x, match_y = matches$y, 
        match_dir = matches$direct, dist = matches$dist
      )
    }
  }
  if (length(results) == 0) return(NULL)
  dplyr::bind_rows(results)
}


sector_mask <- function(grid_x, grid_y, origin = c(0,0),
                        direction = "right", half_deg = half_deg, r = 5) {
  ox <- origin[1]; oy <- origin[2]
  direction_angle <- c("right" = 0, "up" = 90, "left" = 180, "down" = -90)
  dir_deg <- direction_angle[[direction]]
  dx <- as.numeric(grid_x) - ox
  dy <- as.numeric(grid_y) - oy
  dist <- sqrt(dx^2 + dy^2)
  ang_deg <- atan2(dy, dx) * 180 / pi
  rel <- (ang_deg - dir_deg + 180) %% 360 - 180
  mask <- (dist <= r) & (abs(rel) <= half_deg)
  points <- data.frame(x = grid_x[mask], y = grid_y[mask])
  return(points)
}


wrapPi <- function(x) {
  ((x + pi) %% (2*pi)) - pi
}


min_image <- function(vec, Lx, Ly) {
  # vec: c(x, y)
  dx <- ((vec[1] + Lx/2) %% Lx) - Lx/2
  dy <- ((vec[2] + Ly/2) %% Ly) - Ly/2
  c(dx, dy)
}


images_of_point <- function(P, Lx, Ly) {
  shifts <- expand.grid(dx = c(-Lx,0,Lx), dy = c(-Ly,0,Ly))
  imgs <- t(apply(shifts, 1, function(s) P + c(s[1], s[2])))
  return(imgs)
}


dir_to_vec <- function(dir) {
  if (is.character(dir)) {
    switch(tolower(dir),
           right = c(1,0),
           left  = c(-1,0),
           up    = c(0,1),
           down  = c(0,-1),
           stop("unknown direction string"))
  } else if (is.numeric(dir) && length(dir) == 2) {
    return(as.numeric(dir))
  } else {
    stop("source_dir must be 'right'/'left'/'up'/'down' or numeric vector length 2")
  }
}


get_other_point <- function(data, match_x, match_y) {
  if (data$x1 == match_x && data$y1 == match_y) {
    return(c(x = data$x2, y = data$y2))
  } else if (data$x2 == match_x && data$y2 == match_y) {
    return(c(x = data$x1, y = data$y1))
  } else {
    stop("match_x, match_y is not in this line")
  }
}


rotate_single <- function(tbl, data, direct, row_matsize, col_matsize) {
  nrow_mat <- row_matsize
  ncol_mat <- col_matsize
  orig_data <- data
  for (nm in c("x1","y1","x2","y2")) {
    tbl[[nm]]  <- as.integer(tbl[[nm]])
    data[[nm]] <- as.integer(data[[nm]])
  }
  if (sample(1:2, 1) == 1) {
    cell1 <- cbind(data$x1, data$y1); cell2 <- cbind(data$x2, data$y2); target <- "x2y2"
  } else {
    cell1 <- cbind(data$x2, data$y2); cell2 <- cbind(data$x1, data$y1); target <- "x1y1"
  }
  neighbors <- matrix(c(
     0,  1,   1,  1,   1,  0,   1, -1,
     0, -1,  -1, -1,  -1,  0,  -1,  1
  ), ncol = 2, byrow = TRUE)
  rel <- as.integer(cell2 - cell1)
  half_x <- ncol_mat / 2
  half_y <- nrow_mat / 2
  if (rel[1] >  half_x) rel[1] <- rel[1] - ncol_mat
  if (rel[1] < -half_x) rel[1] <- rel[1] + ncol_mat
  if (rel[2] >  half_y) rel[2] <- rel[2] - nrow_mat
  if (rel[2] < -half_y) rel[2] <- rel[2] + nrow_mat
  idx <- which(neighbors[,1] == rel[1] & neighbors[,2] == rel[2])
  if (length(idx) == 0) return(data)
  chosen_angle <- sample(c(45, -45), 1)
  get_candidate <- function(angle) {
    steps   <- angle / 45
    new_idx <- ((idx - 1 + steps) %% 8) + 1
    cand    <- as.integer(cell1 + neighbors[new_idx, ])
    cand[1] <- ((cand[1] - 1L) %% ncol_mat) + 1L
    cand[2] <- ((cand[2] - 1L) %% nrow_mat) + 1L
    cand
  }
  candidate1 <- get_candidate(chosen_angle)
  candidate2 <- get_candidate(-chosen_angle)
  is_occupied <- function(cand) {
    occ_end <- any((tbl$x1 == cand[1] & tbl$y1 == cand[2]) |
                   (tbl$x2 == cand[1] & tbl$y2 == cand[2]))
    if (occ_end) return(TRUE)
    tmp_tbl <- tbl
    row_idx <- which(
      (tmp_tbl$x1 == orig_data$x1 & tmp_tbl$y1 == orig_data$y1 &
       tmp_tbl$x2 == orig_data$x2 & tmp_tbl$y2 == orig_data$y2) |
      (tmp_tbl$x1 == orig_data$x2 & tmp_tbl$y1 == orig_data$y2 &
       tmp_tbl$x2 == orig_data$x1 & tmp_tbl$y2 == orig_data$y1)
    )
    if (length(row_idx) == 0) {
      return(FALSE)
    }
    if (target == "x2y2") {
      tmp_tbl$x2[row_idx] <- cand[1]
      tmp_tbl$y2[row_idx] <- cand[2]
    } else {
      tmp_tbl$x1[row_idx] <- cand[1]
      tmp_tbl$y1[row_idx] <- cand[2]
    }
    if (has_crossing(tmp_tbl, row_matsize = row_matsize,
                     col_matsize = col_matsize)) {
      return(TRUE)
    }
    FALSE
  }
  occ1 <- is_occupied(candidate1)
  occ2 <- is_occupied(candidate2)
  chosen <- if (!occ1 & !occ2) {
    if (runif(1) < 0.5) candidate1 else candidate2
  } else if (!occ1) {
    candidate1
  } else if (!occ2) {
    candidate2
  } else {
    c(NA, NA)
  }
  if (!anyNA(chosen)) {
    if (target == "x2y2") {
      data$x2 <- chosen[1]; data$y2 <- chosen[2]
    } else {
      data$x1 <- chosen[1]; data$y1 <- chosen[2]
    }
    if (all(chosen == candidate1)) {
      angle <- chosen_angle
    } else if (all(chosen == candidate2)) {
      angle <- -chosen_angle
    } else {
      angle <- NA
    }
    if (!is.na(angle)) {
      if (angle == 45)  data <- update_cw(data,  target = target)
      if (angle == -45) data <- update_ccw(data, target = target)
    }
  }
  data
}


rotate_around_match <- function(tbl, data, match_x, match_y, match_dir = NA, row_matsize, col_matsize, rows_to_exclude = NULL) {
  wrap <- function(v, L) ((v - 1) %% L) + 1
  min_image <- function(d, L) {
    half <- L / 2
    if (d >  half) d <- d - L
    if (d < -half) d <- d + L
    d
  }
  data <- as.data.frame(data)
  data$x1 <- as.integer(data$x1); data$y1 <- as.integer(data$y1)
  data$x2 <- as.integer(data$x2); data$y2 <- as.integer(data$y2)

  anchor_is <- NULL
  if (data$x1 == match_x && data$y1 == match_y) anchor_is <- "x1"
  else if (data$x2 == match_x && data$y2 == match_y) anchor_is <- "x2"
  else {
    return(NULL)
  }

  if (anchor_is == "x1") {
    anchor <- c(x = data$x1, y = data$y1)
    other  <- c(x = data$x2, y = data$y2)
    target_moved <- "x2y2"
  } else {
    anchor <- c(x = data$x2, y = data$y2)
    other  <- c(x = data$x1, y = data$y1)
    target_moved <- "x1y1"
  }
  neighbors <- matrix(c(
     0,  1,   1,  1,   1,  0,   1, -1,
     0, -1,  -1, -1,  -1,  0,  -1,  1
  ), ncol = 2, byrow = TRUE)
  relx <- other["x"] - anchor["x"]
  rely <- other["y"] - anchor["y"]
  relx <- min_image(relx, col_matsize)
  rely <- min_image(rely, row_matsize)
  rel <- as.integer(c(relx, rely))
  idx <- which(neighbors[,1] == rel[1] & neighbors[,2] == rel[2])
  if (length(idx) == 0) {
    return(NULL)
  }
  is_occupied_by_others <- function(x, y, rows_to_exclude = NULL) {
    all_others <- rbind(
      data.frame(x = tbl$x1, y = tbl$y1),
      data.frame(x = tbl$x2, y = tbl$y2)
    )
    if (!is.null(rows_to_exclude)) {
      rm_idx <- c(rows_to_exclude, nrow(tbl) + rows_to_exclude) # second block offset
      all_others <- all_others[-rm_idx, , drop = FALSE]
    }
    any(paste(x, y) %in% paste(all_others$x, all_others$y))
  }
  rows_to_exclude <- NULL
  match_rows <- which( (tbl$x1 == data$x1 & tbl$y1 == data$y1 & tbl$x2 == data$x2 & tbl$y2 == data$y2) |
                       (tbl$x1 == data$x2 & tbl$y1 == data$y2 & tbl$x2 == data$x1 & tbl$y2 == data$y1) )
  if (length(match_rows) > 0) rows_to_exclude <- match_rows
  for (angle in c(45, -45)) {
    steps <- angle / 45
    new_idx <- ((idx - 1 + steps) %% 8) + 1
    cand_rel <- neighbors[new_idx, ]
    cand_pos <- anchor + as.integer(cand_rel)
    cand_pos[1] <- wrap(cand_pos[1], col_matsize)
    cand_pos[2] <- wrap(cand_pos[2], row_matsize)
    if (cand_pos[1] == anchor[1] && cand_pos[2] == anchor[2]) next
    if (is_occupied_by_others(cand_pos[1], cand_pos[2], rows_to_exclude)) next
    rotated <- data
    if (anchor_is == "x1") {
      rotated$x2 <- as.integer(cand_pos[1]); rotated$y2 <- as.integer(cand_pos[2])
    } else {
      rotated$x1 <- as.integer(cand_pos[1]); rotated$y1 <- as.integer(cand_pos[2])
    }
    if (angle == 45) {
      rotated <- update_cw(rotated, target = target_moved)
    } else {
      rotated <- update_ccw(rotated, target = target_moved)
    }
    if (!is.na(match_dir)) {
      if (anchor_is == "x1") {
        if (!is.null(rotated$direct1) && rotated$direct1 == match_dir) {
          return(rotated)
        } else {
          next
        }
      } else {
        if (!is.null(rotated$direct2) && rotated$direct2 == match_dir) {
          return(rotated)
        } else {
          next
        }
      }
    } else {
      return(rotated)
    }
  }
  return(NULL)
}


rotate_single <- function(tbl, data, direct, row_matsize, col_matsize) {
  as.data.frame(data)
}


rotate_around_match <- function(tbl, data, match_x, match_y, match_dir = NA,
                                row_matsize, col_matsize, rows_to_exclude = NULL) {
  as.data.frame(data)
}


check_path_clear <- function(start_points, delx, dely, row_matsize, col_matsize, other_points) {
  wrap <- function(v, L) ((v - 1) %% L) + 1
  steps <- max(abs(as.integer(delx)), abs(as.integer(dely)))
  if (steps == 0) return(TRUE)
  for (s in seq_len(steps)) {
    step_dx <- round(delx * s / steps)
    step_dy <- round(dely * s / steps)
    step_x <- wrap(start_points$x - step_dx, col_matsize)
    step_y <- wrap(start_points$y - step_dy, row_matsize)
    if (any(paste(step_x, step_y) %in% paste(other_points$x, other_points$y))) {
      return(FALSE)
    }
  }
  return(TRUE)
}


attenuation_by_blockers <- function(S, blockers, T, Lx, Ly,Rb = 0.5, rt = 0.5, source_dir, beam_halfangle = pi/4) {
  blockers <- as.matrix(blockers)
  S <- as.numeric(S)
  T <- as.numeric(T)
  if (is.null(blockers) || length(blockers) == 0) return(1)
  if (is.list(blockers)) {
    blockers <- do.call(rbind, lapply(blockers, function(x) as.numeric(x)))
  } else {
    blockers <- as.matrix(blockers)
  }
  if (ncol(blockers) != 2) stop("blockers must have 2 columns (x,y).")
  rST <- min_image(T - S, Lx, Ly)
  dST <- sqrt(sum(rST^2))
  if (dST == 0) return(0)  
  phiT <- atan2(rST[2], rST[1])
  svec <- dir_to_vec(source_dir)
  phiSdir <- atan2(svec[2], svec[1])
  if (abs(wrapPi(phiT - phiSdir)) > beam_halfangle) {
    return(0) 
  }
  beta <- if (dST > 0) asin(min(1, rt / dST)) else (pi/2)
  if (beta <= 0) {
  }
  intervals <- list()
  add_interval <- function(a, b) {
    if (b < a) { tmp <- a; a <- b; b <- tmp }
    intervals[[length(intervals) + 1]] <<- c(a, b)
  }
  eps <- 1e-12
  for (i in seq_len(nrow(blockers))) {
    B <- blockers[i, ]
    Bimgs <- images_of_point(B, Lx, Ly)
    for (j in seq_len(nrow(Bimgs))) {
      Bimg <- Bimgs[j, ]
      rSB_raw <- min_image(Bimg - S, Lx, Ly)
      dSB <- sqrt(sum(rSB_raw^2))
      if (dSB == 0) {
        return(0)
      }
      alpha <- asin(min(1, Rb / dSB))
      phiB <- atan2(rSB_raw[2], rSB_raw[1])
      rel <- wrapPi(phiB - phiT)
      int_start <- rel - alpha
      int_end   <- rel + alpha
      seg_start <- max(int_start, -beta)
      seg_end   <- min(int_end,   beta)
      if (seg_end > seg_start + eps) {
        add_interval(seg_start, seg_end)
      }
    }
  }
  if (length(intervals) == 0) {
    return(1)  
  }
  mat <- do.call(rbind, intervals)
  mat <- mat[order(mat[,1]), , drop = FALSE]
  merged <- list()
  cur_start <- mat[1,1]; cur_end <- mat[1,2]
  if (nrow(mat) >= 2) {
    for (k in 2:nrow(mat)) {
      s <- mat[k,1]; e <- mat[k,2]
      if (s <= cur_end + eps) {
        cur_end <- max(cur_end, e)
      } else {
        merged[[length(merged) + 1]] <- c(cur_start, cur_end)
        cur_start <- s; cur_end <- e
      }
    }
  }
  merged[[length(merged) + 1]] <- c(cur_start, cur_end)
  merged_mat <- do.call(rbind, merged)
  blocked_length <- sum(merged_mat[,2] - merged_mat[,1])
  if (beta < 1e-9) {
    covers_zero <- any(merged_mat[,1] <= 0 & merged_mat[,2] >= 0)
    return(ifelse(covers_zero, 0, 1))
  }
  blocked_fraction <- min(1, blocked_length / (2 * beta))
  A_final <- 1 - blocked_fraction
  A_final <- max(0, min(1, A_final))
  return(A_final)
}


find_location <- function(table, tbl) {
  row_1 <- as.numeric(table$row1)
  row_2 <- as.numeric(table$row2)
  table$x_row1 <- ifelse(table$r_1 == 1, tbl$x1[row_1], tbl$x2[row_1])
  table$y_row1 <- ifelse(table$r_1 == 1, tbl$y1[row_1], tbl$y2[row_1])
  table$x_row2 <- ifelse(table$r_2 == 1, tbl$x1[row_2], tbl$x2[row_2])
  table$y_row2 <- ifelse(table$r_2 == 1, tbl$y1[row_2], tbl$y2[row_2])
  return(table)
}


find_location_other <- function(table, tbl) {
  row_1 <- as.numeric(table$row1)
  row_2 <- as.numeric(table$row2)
  table$x_row1 <- ifelse(table$r_1 == 1, tbl$x2[row_1], tbl$x1[row_1])
  table$y_row1 <- ifelse(table$r_1 == 1, tbl$y2[row_1], tbl$y1[row_1])
  table$x_row2 <- ifelse(table$r_2 == 1, tbl$x2[row_2], tbl$x1[row_2])
  table$y_row2 <- ifelse(table$r_2 == 1, tbl$y2[row_2], tbl$y1[row_2])
  return(table)
}


identify_match <- function(tbl, row_matsize, col_matsize, clu_tbl=NULL) {
  empty_xy <- function() {
    data.frame(
      x = numeric(0),
      y = numeric(0),
      slide = numeric(0),
      match = character(0),
      stringsAsFactors = FALSE
    )
  }
  result <- single_pair_slide(tbl, row_matsize, col_matsize,clu_tbl)
  table <- result$table
  double_pair <- result$double
  double_info <- empty_xy()
  if (!is.null(double_pair) && nrow(double_pair) > 0) {
    rows <- as.numeric(c(double_pair$row1, double_pair$row2))
    if (length(rows) > 0) {
      tmp <- tbl[rows, , drop = FALSE]
      if (nrow(tmp) > 0) {
        df1 <- data.frame(x = tmp$x1, y = tmp$y1)
        df2 <- data.frame(x = tmp$x2, y = tmp$y2)
        di <- rbind(df1, df2)
        if (nrow(di) > 0) {
          di$slide <- 0
          di$match <- "matched"
          double_info <- data.frame(
            x = as.numeric(di$x),
            y = as.numeric(di$y),
            slide = as.numeric(di$slide),
            match = as.character(di$match),
            stringsAsFactors = FALSE
          )
        }
      }
    }
  }
  mergedpro <- find_location(table, tbl)
  all_with_pair <- empty_xy()
  if (is.data.frame(mergedpro) && nrow(mergedpro) > 0) {
    rows_expanded <- lapply(seq_len(nrow(mergedpro)), function(i) {
      data.frame(
        x     = c(mergedpro$x_row1[i], mergedpro$x_row2[i]),
        y     = c(mergedpro$y_row1[i], mergedpro$y_row2[i]),
        slide = mergedpro$slide[i],
        match = "matched",
        stringsAsFactors = FALSE
      )
    })
    all_with_pair <- do.call(rbind, rows_expanded)
    if (is.null(all_with_pair)) all_with_pair <- empty_xy()
  }
  mergedpro1 <- find_location_other(table, tbl)
  all_with_pair1 <- empty_xy()
  if (is.data.frame(mergedpro1) && nrow(mergedpro1) > 0) {
    rows_expanded1 <- lapply(seq_len(nrow(mergedpro1)), function(i) {
      data.frame(
        x     = c(mergedpro1$x_row1[i], mergedpro1$x_row2[i]),
        y     = c(mergedpro1$y_row1[i], mergedpro1$y_row2[i]),
        slide = mergedpro1$slide[i],
        match = "unmatched",
        stringsAsFactors = FALSE
      )
    })
    all_with_pair1 <- do.call(rbind, rows_expanded1)
    if (is.null(all_with_pair1)) all_with_pair1 <- empty_xy()
  }
  combined <- empty_xy()
  if (nrow(all_with_pair) > 0 && nrow(all_with_pair1) > 0) {
    combined <- dplyr::bind_rows(
      all_with_pair,
      dplyr::anti_join(all_with_pair1, all_with_pair, by = c("x", "y"))
    )
  } else if (nrow(all_with_pair) > 0) {
    combined <- all_with_pair
  } else if (nrow(all_with_pair1) > 0) {
    combined <- all_with_pair1
  }
  final_result <- combined
  if (nrow(double_info) > 0) {
    final_result <- dplyr::bind_rows(final_result, double_info)
  }
  if (nrow(final_result) > 0) {
    final_result <- dplyr::distinct(final_result, x, y, .keep_all = TRUE)
  } else {
    final_result <- empty_xy()
  }
  return(final_result)
}


assign_to_tbl <- function(tbl, clu_list,row_matsize, col_matsize, debug = FALSE) {
  if (!("id" %in% names(tbl))) {
    if (debug) message("assign_to_tbl: no 'id' column; creating from row numbers")
    tbl$id <- as.character(seq_len(nrow(tbl)))
  } else {
    tbl$id <- as.character(tbl$id)
  }
  if ("cluster" %in% names(tbl)) tbl$cluster <- NA_integer_
  if ("cluster_size" %in% names(tbl)) tbl$cluster_size <- NA_integer_
  raw_clu <- tryCatch({
    clu_list
  }, error = function(e) {
    warning("assign_to_tbl: double_pair_slide() error: ", conditionMessage(e))
    NULL
  })
  result <- normalize_clulist(raw_clu)
  if (is.null(result)) {
    result <- data.frame(seq = character(0), cluster = integer(0), cluster_size = integer(0), stringsAsFactors = FALSE)
  }
  if (debug) {
    message("assign_to_tbl: normalized result rows = ", nrow(result))
    if (nrow(result) > 0) print(utils::head(result))
  }
  if (nrow(result) > 0) {
    result <- result %>%
      dplyr::arrange(dplyr::desc(cluster_size), cluster) %>%
      dplyr::distinct(seq, .keep_all = TRUE)
  }
  out <- tbl
  out$cluster <- NA_integer_
  out$cluster_size <- NA_integer_
  if (nrow(result) > 0) {
    idx <- match(out$id, result$seq)
    matched <- which(!is.na(idx))
    if (length(matched) > 0) {
      out$cluster[matched] <- result$cluster[idx[matched]]
      out$cluster_size[matched] <- result$cluster_size[idx[matched]]
    }
  }
  missing_idx <- which(is.na(out$cluster))
  if (nrow(result) > 0 && !all(is.na(result$cluster))) {
    start_val <- as.integer(max(result$cluster, na.rm = TRUE) + 1L)
  } else {
    start_val <- 1L
  }
  if (length(missing_idx) > 0) {
    out$cluster[missing_idx] <- seq(start_val, length.out = length(missing_idx))
  }
  if (!("cluster_size" %in% names(out))) out$cluster_size <- NA_integer_
  out$cluster_size[is.na(out$cluster_size)] <- 1L
  if (debug) {
    message("assign_to_tbl: finished. nrow(tbl)=", nrow(tbl), "; nrow(out)=", nrow(out))
  }
  return(out)
}


computate_force <- function(tbl, row_matsize, col_matsize, threshold, clu_tbl) {
  match_info   <- identify_match(tbl, row_matsize, col_matsize, clu_tbl)
  matched_data <- find_complementary_celllist(tbl, threshold)
  matched_data$combine1 <- paste(matched_data$p_x,      matched_data$p_y,      sep = "_")
  matched_data$combine2 <- paste(matched_data$match_x,  matched_data$match_y,  sep = "_")
  unique_id <- unique(matched_data$combine1)
  total_pro <- data.frame(
    id  = unique_id,
    pro = numeric(length(unique_id)),
    x   = integer(length(unique_id)),
    y   = integer(length(unique_id)),
    direction = rep("random", length(unique_id)),
    stringsAsFactors = FALSE
  )
  id_split  <- strsplit(total_pro$id, "_")
  id_matrix <- do.call(rbind, lapply(id_split, function(x) as.integer(x)))
  total_pro$x <- id_matrix[, 1]
  total_pro$y <- id_matrix[, 2]
  for (i in seq_along(unique_id)) {
    combined <- rbind(
      data.frame(x = tbl$x1, y = tbl$y1),
      data.frame(x = tbl$x2, y = tbl$y2)
    )
    tmp     <- matched_data[matched_data$combine1 == unique_id[i], , drop = FALSE]
    direct  <- tmp$p_dir[1]
    total_pro$direction[i] <- direct
    origin_data      <- data.frame(x = tmp$p_x[1], y = tmp$p_y[1])
    origin_data$slide <- floor(total / 2)
    idx <- which(match_info$x == origin_data$x & match_info$y == origin_data$y)
    if (length(idx) > 0) {
      if (match_info$match[idx] == "matched") {
        next
      } else if (match_info$match[idx] == "unmatched") {
        origin_data$slide <- total - match_info$slide[idx]
      }
    }
    need_pot <- c("slide", "sum", "bind", "direction")
    if (!exists("pot_data") || !is.data.frame(pot_data) || !all(need_pot %in% names(pot_data))) {
      origin_data$force <- 0
    } else {
      energy_rows <- pot_data[pot_data$slide == origin_data$slide, , drop = FALSE]

      if (!is.data.frame(energy_rows) || nrow(energy_rows) == 0L) {
        origin_data$force <- 0
      } else {
        prob <- prob_from_score(energy_rows$sum, mode = "low", alpha = beta)
        prob <- suppressWarnings(as.numeric(prob))
        prob[!is.finite(prob)] <- 0
        nr <- nrow(energy_rows)
        if (length(prob) != nr || sum(prob) <= 0) prob <- rep(1 / nr, nr)
        pick <- if (nr == 1L) 1L else sample.int(nr, 1L, prob = prob)
        choosed <- energy_rows[pick, , drop = FALSE]
        if (!("bind" %in% names(choosed)) || !is.finite(choosed$bind[1])) {
          origin_data$force <- 0
        } else {
          origin_data$force <- choosed$bind[1]
        }
      }
    }
    all_points <- sector_mask(
      as.numeric(combined$x), as.numeric(combined$y),
      origin    = c(as.numeric(tmp$p_x)[1], as.numeric(tmp$p_y)[1]),
      direction = direct, half_deg = half_deg, r = 10
    )
    points <- sector_mask(
      as.numeric(tmp$match_x), as.numeric(tmp$match_y),
      origin    = c(as.numeric(tmp$p_x)[1], as.numeric(tmp$p_y)[1]),
      direction = direct, half_deg = half_deg, r = 10
    )
    res_points <- all_points[!(all_points$x == origin_data$x[1] & all_points$y == origin_data$y[1]), , drop = FALSE]
    origin_vec <- origin_data[1, c("x","y")]
    if (nrow(res_points) > 0L) {
      res_points$dist <- vapply(seq_len(nrow(res_points)), function(ii) {
        dx <- ((as.numeric(res_points$x[ii]) - as.numeric(origin_vec$x) + col_matsize/2) %% col_matsize) - col_matsize/2
        dy <- ((as.numeric(res_points$y[ii]) - as.numeric(origin_vec$y) + row_matsize/2) %% row_matsize) - row_matsize/2
        sqrt(dx*dx + dy*dy)
      }, numeric(1))
    } else {
      res_points$dist <- numeric(0)
    }
    contrib <- numeric(0)
    if (nrow(points) > 0L && nrow(res_points) > 0L) {
      contrib <- numeric(nrow(points))
      for (j in seq_len(nrow(points))) {
        hit <- which(res_points$x == points$x[j] & res_points$y == points$y[j])
        if (length(hit) == 0L) { contrib[j] <- 0; next }
        t_dist   <- res_points$dist[hit]
        blockerj <- res_points[res_points$dist < t_dist, c("x","y"), drop = FALSE]
        if (nrow(blockerj) == 0L) {
          A_j <- 1
        } else {
          A_j <- attenuation_by_blockers(
            origin_data[, c("x","y")], blockerj[, c("x","y")], points[j, ],
            col_matsize, row_matsize, Rb = 0.5, rt = 0.5,
            source_dir = direct, beam_halfangle = pi/4
          )
          if (length(A_j) == 0L || !is.finite(A_j)) A_j <- 1
        }
        gdist <- 1 / (1 + t_dist)
        contrib[j] <- A_j * gdist * origin_data$force
      }
    }
    total_pro$pro[i] <- sum(contrib)
  }
  total_pro$direction <- ifelse(total_pro$pro == 0, "random", total_pro$direction)
  for (k in seq_len(nrow(total_pro))) {
    if (total_pro$direction[k] %in% c("left", "down")) {
      total_pro$pro[k] <- -total_pro$pro[k]
    }
  }
  return(total_pro)
}


movedirect <- function(tbl, row_matsize,col_matsize, threshold, clu_tbl) {
  if (missing(clu_tbl) || is.null(clu_tbl)) clu_tbl <- list()
  stopifnot(is.list(clu_tbl))
  total_pro <- computate_force(tbl, row_matsize,col_matsize, threshold, clu_tbl)
  idx <- which(total_pro$pro != 0)
  tmp_data <- total_pro[idx, ]
  tmp_data$idx <- NA_integer_
  for (i in seq_len(nrow(tmp_data))) {
    tmp_data$idx[i] <- which(
      (tmp_data$x[i] == tbl$x1 & tmp_data$y[i] == tbl$y1) |
      (tmp_data$x[i] == tbl$x2 & tmp_data$y[i] == tbl$y2)
    )
  }
  uniqueidx <- unique(tmp_data$idx)
  move_direct <- data.frame(row = 1:nrow(tbl), direction = "random", pro = 0, stringsAsFactors = FALSE)
  for (i in seq_along(uniqueidx)) {
    index <- which(tmp_data$idx == uniqueidx[i])
    if (length(index) == 2) {
      if (tmp_data$direction[index[1]] == tmp_data$direction[index[2]]) {
        move_direct$direction[uniqueidx[i]] <- tmp_data$direction[index[1]]
        move_direct$pro[uniqueidx[i]] <- tmp_data$pro[index[1]]
      } else {
        large_idx <- index[which.max(tmp_data$pro[index])]
        move_direct$direction[uniqueidx[i]] <- tmp_data$direction[large_idx]
        move_direct$pro[uniqueidx[i]] <- tmp_data$pro[large_idx]
      }
    } else if (length(index) == 1) {
      move_direct$direction[uniqueidx[i]] <- tmp_data$direction[index]
      move_direct$pro[uniqueidx[i]] <- tmp_data$pro[index]
    }
  }
  result <- tbl
  move_id <- which(move_direct$pro != 0)
  nmove_direct <- move_direct[move_id, ]
  move_clusters <- result$cluster[move_id]
  uniclusters <- unique(move_clusters)
  if (length(uniclusters) == 0) {
    return(data.frame(
      cluster = integer(0),
      direction1 = character(0), pro1 = numeric(0),
      direction2 = character(0), pro2 = numeric(0),
      direction3 = character(0), pro3 = numeric(0),
      direction4 = character(0), pro4 = numeric(0),
      stringsAsFactors = FALSE
    ))
  }
  clu_move <- data.frame(
    cluster = uniclusters,
    direction1 = "right", pro1 = 0,
    direction2 = "left",  pro2 = 0,
    direction3 = "up",    pro3 = 0,
    direction4 = "down",  pro4 = 0,
    stringsAsFactors = FALSE
  )
  for (i in seq_along(uniclusters)) {
    id <- which(move_clusters == uniclusters[i])
    dirs <- nmove_direct$direction[id]
    prs  <- nmove_direct$pro[id]
    clu_move$pro1[i] <- sum(prs[dirs == "right"], na.rm = TRUE)
    clu_move$pro2[i] <- -sum(prs[dirs == "left" ], na.rm = TRUE)
    clu_move$pro3[i] <- sum(prs[dirs == "up"   ], na.rm = TRUE)
    clu_move$pro4[i] <- -sum(prs[dirs == "down" ], na.rm = TRUE)
  }
  return(clu_move)
}


tbl <- as.data.frame(distribute(row_matsize,col_matsize, n_pairs, mat)$tbl)


softmax <- function(x, temp = 1) {
  x <- as.numeric(x)
  if (!any(is.finite(x))) return(rep(1/length(x), length(x)))
  x[!is.finite(x)] <- min(x[is.finite(x)], na.rm = TRUE)  
  z <- (x - max(x, na.rm = TRUE)) / temp                  
  p <- exp(z)
  p / sum(p)
}


build_clust_list <- function(clu_tbl, tbl) {
  clust_list <- data.frame(seq = character(0),
                           cluster = integer(0),
                           stringsAsFactors = FALSE)
  if (!length(clu_tbl)) return(clust_list)
  tbl$id <- as.character(tbl$id)
  for (k in seq_along(clu_tbl)) { 
    tmp <- clu_tbl[[k]]
    if (!is.data.frame(tmp) || nrow(tmp) == 0) next
    rows <- unique(na.omit(c(tmp$row1, tmp$row2)))
    if (length(rows) == 0) next
    idx <- match(rows, tbl$id)
    seq_ids <- tbl$id[idx] 
    df_tmp <- data.frame(
      seq     = as.character(seq_ids),
      cluster = rep(as.integer(k), length(seq_ids)),
      stringsAsFactors = FALSE
    )
    clust_list <- rbind(clust_list, df_tmp)
  }
  if (nrow(clust_list) > 0) {
    clust_list$seq <- factor(clust_list$seq, levels = as.character(tbl$id))
    clust_list <- clust_list[order(clust_list$seq), , drop = FALSE]
    clust_list$seq <- as.character(clust_list$seq)
  }
  clust_list
}


diffusion1 <- function(tbl, idx, row_matsize, col_matsize, clu_tbl) {
  mv <- matrix(c(1,0,  -1,0,  0,1,  0,-1), ncol = 2, byrow = TRUE)
  directions <- c("right","left","up","down")
  wrap_x <- function(coord) ((coord - 1) %% col_matsize) + 1
  wrap_y <- function(coord) ((coord - 1) %% row_matsize) + 1
  remove_points <- function(mat, pts) {
    if (is.null(mat) || nrow(mat) == 0) return(matrix(ncol = 2, nrow = 0))
    if (is.null(pts) || nrow(pts) == 0) return(mat)
    keys_mat <- paste(mat[,1], mat[,2], sep = ",")
    keys_pts <- paste(pts[,1], pts[,2], sep = ",")
    keep <- !(keys_mat %in% keys_pts)
    if (any(keep)) {
      mat[keep, , drop = FALSE]
    } else {
      matrix(ncol = 2, nrow = 0)
    }
  }
  occupied_all <- rbind(
    cbind(as.numeric(tbl$x1), as.numeric(tbl$y1)),
    cbind(as.numeric(tbl$x2), as.numeric(tbl$y2))
  )
  if (!exists("threshold", inherits = TRUE)) {
    threshold <- 0
  } else {
    threshold <- get("threshold", inherits = TRUE)
  }
  move_res <- movedirect(tbl, row_matsize, col_matsize, threshold, clu_tbl)
  clusters_to_move <- unique(tbl$cluster[idx])
  clusters_to_move <- clusters_to_move[!is.na(clusters_to_move)]
  if (length(clusters_to_move) == 0) return(tbl)
  clusters_to_move <- sample(clusters_to_move)
  for (cl in clusters_to_move) {
    cluster_rows <- which(tbl$cluster == cl)
    if (length(cluster_rows) == 0) next
    orig_points <- rbind(
      cbind(as.numeric(tbl$x1[cluster_rows]), as.numeric(tbl$y1[cluster_rows])),
      cbind(as.numeric(tbl$x2[cluster_rows]), as.numeric(tbl$y2[cluster_rows]))
    )
    occ_minus_self <- remove_points(occupied_all, orig_points)
    in_move_res <- !is.null(move_res) && is.data.frame(move_res) &&
      nrow(move_res) > 0 &&
      any(as.character(move_res$cluster) == as.character(cl))
    if (!in_move_res) {
      try_order <- sample(1:4)
    } else {
      row_mr <- move_res[match(as.character(cl),
                               as.character(move_res$cluster)), , drop = FALSE]
      if (nrow(row_mr) == 0 || !all(paste0("pro",1:4) %in% names(row_mr))) {
        try_order <- sample(1:4)
      } else {
        pro_vec <- as.numeric(row_mr[1, paste0("pro", 1:4), drop = TRUE])
        pro_vec[is.na(pro_vec)] <- 0
        if (sum(pro_vec) == 0) {
          try_order <- sample(1:4)
        } else {
          order_key <- as.numeric(pro_vec) 
          p <- softmax(order_key, temp = 1) 
          try_order <- sample.int(4, size = 4, replace = FALSE, prob = p)
        }
      }
    }
    moved <- FALSE
    for (d in try_order) {
      dx <- mv[d, 1]
      dy <- mv[d, 2]
      new_x1 <- wrap_x(tbl$x1[cluster_rows] + dx)
      new_y1 <- wrap_y(tbl$y1[cluster_rows] + dy)
      new_x2 <- wrap_x(tbl$x2[cluster_rows] + dx)
      new_y2 <- wrap_y(tbl$y2[cluster_rows] + dy)
      new_points <- rbind(
        cbind(new_x1, new_y1),
        cbind(new_x2, new_y2)
      )
      new_keys <- paste(new_points[,1], new_points[,2], sep = ",")
      occ_keys <- if (nrow(occ_minus_self) > 0)
        paste(occ_minus_self[,1], occ_minus_self[,2], sep = ",")
      else
        character(0)
      conflict <- any(duplicated(new_keys)) || any(new_keys %in% occ_keys)
      if (!conflict) {
        tbl$x1[cluster_rows] <- new_x1
        tbl$y1[cluster_rows] <- new_y1
        tbl$x2[cluster_rows] <- new_x2
        tbl$y2[cluster_rows] <- new_y2
        occupied_all <- rbind(occ_minus_self, new_points)
        moved <- TRUE
        break
      }
    }
  }
  return(tbl)
}


.int_wrap <- function(v, L) { ((as.integer(round(v)) - 1L) %% as.integer(L)) + 1L }


occupied_map <- function(tbl) {
  keys <- c(paste(tbl$x1, tbl$y1, sep = "_"),
            paste(tbl$x2, tbl$y2, sep = "_"))
  clu  <- c(tbl$cluster, tbl$cluster)
  data.frame(key = keys, cluster = clu, stringsAsFactors = FALSE)
}


find_conflicts <- function(tbl) {
  om <- occupied_map(tbl)
  tab <- tapply(om$cluster, om$key, function(z) length(unique(z)))
  dup_keys <- names(which(tab > 1L))
  if (length(dup_keys) == 0L) return(list())
  out <- lapply(dup_keys, function(k) unique(om$cluster[om$key == k]))
  names(out) <- dup_keys
  out
}


translate_cluster <- function(tbl, cluster_id, dx, dy, nx = NULL, ny = NULL) {
  idx <- which(tbl$cluster == cluster_id)
  if (!length(idx)) return(tbl)
  x1 <- tbl$x1[idx] + dx; y1 <- tbl$y1[idx] + dy
  x2 <- tbl$x2[idx] + dx; y2 <- tbl$y2[idx] + dy
  x1 <- .int_wrap(x1, nx); y1 <- .int_wrap(y1, ny)
  x2 <- .int_wrap(x2, nx); y2 <- .int_wrap(y2, ny)
  tbl$x1[idx] <- as.integer(x1); tbl$y1[idx] <- as.integer(y1)
  tbl$x2[idx] <- as.integer(x2); tbl$y2[idx] <- as.integer(y2)
  tbl
}


cluster_centroid <- function(tbl, cluster_id) {
  sub <- tbl[tbl$cluster == cluster_id, , drop = FALSE]
  if (nrow(sub) == 0L) return(c(NA_real_, NA_real_))
  P   <- rbind(cbind(sub$x1, sub$y1), cbind(sub$x2, sub$y2))
  colMeans(P)
}


preferred_dirs_4 <- function(from_centroid, to_centroid) {
  dirs <- matrix(c(1,0, -1,0, 0,1, 0,-1), ncol = 2, byrow = TRUE)
  if (any(!is.finite(from_centroid)) || any(!is.finite(to_centroid))) {
    return(dirs)  
  }
  v <- from_centroid - to_centroid
  if (!any(v != 0)) return(dirs)  
  score <- dirs %*% v
  dirs[order(score, decreasing = TRUE, na.last = TRUE), , drop = FALSE]
}

try_move_dirs <- function(tbl, cl, dirs,nx, ny,max_wave = 10L,ratio_thr = 1.0) {
  for (d in dirs) {
    res <- tryCatch(
      move_and_push(tbl = tbl,target_cluster = cl,dir = d, step = 1L,nx = nx,ny = ny,max_wave = max_wave,ratio_thr = ratio_thr),
      error = function(e) {
        list(tbl = tbl,moved = FALSE, reason = "error_in_move_and_push", error = e)
      }
    )
    if (isTRUE(res$moved)) {
      message(sprintf("cluster %s moved by dir=%s (reason=%s, R=%.3f)",
                      cl, d,
                      if (!is.null(res$reason)) res$reason else "",
                      if (!is.null(res$crowd_ratio)) res$crowd_ratio else NA_real_))
      return(list(tbl = res$tbl, moved = TRUE, reason = res$reason))
    } else {
      message(sprintf("cluster %s dir=%s failed/blocked (%s)",
                      cl, d,
                      if (!is.null(res$reason)) res$reason else "no_reason"))
    }
  }
  list(tbl = tbl, moved = FALSE, reason = "all_dirs_blocked")
}


move_and_push <- function(tbl, target_cluster, dir = c("right","left","up","down"), step = 1L, dx = NULL, dy = NULL, nx = NULL, ny = NULL, max_wave = 5L, ratio_thr = 0.5) {
  stopifnot(all(c("x1","y1","x2","y2","cluster","cluster_size") %in% names(tbl)))
  if (!(target_cluster %in% tbl$cluster)) return(list(tbl = tbl, moved = FALSE))
  size_of <- with(unique(tbl[, c("cluster","cluster_size")]),
                  setNames(cluster_size, as.character(cluster)))
  target_sz <- size_of[as.character(target_cluster)]
  if (!is.finite(target_sz) || target_sz <= 0)
    return(list(tbl = tbl, moved = FALSE))
  if (!is.null(dx) && !is.null(dy)) {
    mv <- c(as.integer(dx), as.integer(dy))
  } else {
    dir <- match.arg(dir)
    mv <- switch(dir,right = c(+step, 0L), left  = c(-step, 0L), up    = c(0L, +step), down  = c(0L, -step))
  }
  dry <- translate_cluster(tbl, target_cluster, mv[1], mv[2], nx, ny)
  c_t <- cluster_centroid(dry, target_cluster)
  move_one_step_away_try4 <- function(tt, victim, attractor_centroid) {
    c_v <- cluster_centroid(tt, victim)
    dirs <- preferred_dirs_4(from_centroid = c_v, to_centroid = attractor_centroid)
    dx1 <- dirs[1,1]
    dy1 <- dirs[1,2]
    t2  <- translate_cluster(tt, victim, dx1, dy1, nx, ny)
    return(t2)  
   }
  moved_set <- integer(0)
  wave <- 0L
  conf0 <- find_conflicts(dry)
  queued <-if (length(conf0)) unique(unlist(conf0, use.names = FALSE)) else integer(0)
  queue <- as.integer(setdiff(queued, c(target_cluster)))
  repeat {
    wave <- wave + 1L
    if (wave > max_wave) {
      return(list(tbl = tbl, moved = FALSE, reason = "max_wave_exceeded"))
    }
    move_list <- queue
    if (length(move_list) > 0L) {
      for (cl in move_list) {
        dry <- move_one_step_away_try4(dry, cl, c_t)
      }
      moved_set <- c(moved_set, move_list)
    }
    conf <- find_conflicts(dry)
    if (!length(conf)) {
      break
    }
    all_conf_clus <- unique(unlist(conf, use.names = FALSE))
    new_q <- setdiff(as.integer(all_conf_clus), c(target_cluster))
    if (length(new_q) == 0L) {
      return(list(tbl = tbl, moved = FALSE, reason = "deadlock_no_new_movees",
                  still_conflicts = conf, moved_participants = moved_set))
    }
    queue <- unique(new_q) 
  }
  if (length(moved_set) > 0L) {
    freq_tab <- table(as.integer(moved_set))
    cl_ids <- names(freq_tab)
    sz_vec <- size_of[cl_ids]          
    times_vec <- as.numeric(freq_tab)  
    per_cluster_cost <- sz_vec * times_vec
    total_cost <- sum(per_cluster_cost, na.rm = TRUE)
  } else {
    total_cost <- 0
  }
  R <- total_cost / as.numeric(target_sz)
  if (is.finite(R) && R < ratio_thr) {
    return(list(tbl = dry,moved = TRUE, reason = "ok_moved",moved_participants = moved_set,crowd_ratio = R))
  } else {
    return(list(tbl = tbl,moved = FALSE, reason = "too_expensive", moved_participants = moved_set, crowd_ratio = R))
  }
}


diffusion2 <- function(tbl, idx, row_matsize, col_matsize, ratio_thr, clu_tbl) {
  if (!exists("eps", inherits = TRUE)) {
    eps <- 1e-6
  } else {
    eps <- get("eps", inherits = TRUE)
  }
  if (!exists("threshold", inherits = TRUE)) {
    threshold <- 0
  } else {
    threshold <- get("threshold", inherits = TRUE)
  }
  move_res <- movedirect(tbl, row_matsize, col_matsize, threshold, clu_tbl)
  if (!is.data.frame(move_res)) stop("movedirect must return a data.frame")
  req_cols <- c("x1","y1","x2","y2","cluster")
  miss <- setdiff(req_cols, names(tbl))
  if (length(miss) > 0) {
    stop("Missing column in tbl: ", paste(miss, collapse = ", "))
  }
  for (col in req_cols) {
    tbl[[col]] <- as.numeric(tbl[[col]])
  }
  directions <- c("right","left","up","down")
  required_pro_cols <- paste0("pro", 1:4)
  clusters_to_move <- unique(tbl$cluster[idx])
  clusters_to_move <- clusters_to_move[!is.na(clusters_to_move)]
  if (length(clusters_to_move) == 0) return(tbl)
  clusters_to_move <- sample(clusters_to_move)
  for (cl in clusters_to_move) {
    in_move_res <- !is.null(move_res) && is.data.frame(move_res) &&
      nrow(move_res) > 0 &&
      any(as.character(move_res$cluster) == as.character(cl))
    if (!in_move_res) {
      dirs <- sample(directions)
      out <- try_move_dirs(tbl, cl, dirs, nx = col_matsize,ny = row_matsize, max_wave  = 10L, ratio_thr = ratio_thr)
      tbl <- out$tbl
      next
    } else {
      clu_idx <- which(as.character(move_res$cluster) == as.character(cl))[1]
      row_mr <- move_res[clu_idx, , drop = FALSE]

      if (!all(required_pro_cols %in% names(row_mr))) {
        dirs <- sample(directions)
      } else {
        pro_vec <- suppressWarnings(as.numeric(row_mr[1, required_pro_cols]))
        pro_vec[is.na(pro_vec)] <- 0
        if (sum(pro_vec) <= 0) {
          dirs <- sample(directions)
        } else {
          p <- softmax(pro_vec, temp = 1)
          try_order <- sample.int(4, size = 4, replace = FALSE, prob = p)
          dirs <- directions[try_order]
        }
      }
      out <- try_move_dirs(tbl, cl, dirs, nx = col_matsize,ny = row_matsize, max_wave  = 10L, ratio_thr = ratio_thr)
      tbl <- out$tbl
      next
    }
  }
  tbl
}


rotate <- function(tbl, data_subset, direct, row_matsize,col_matsize) {
  for (i in 1:nrow(data_subset)) {
    tbl[match(data_subset$id[i], tbl$id), ] <- rotate_single(tbl, data_subset[i, ], direct, row_matsize,col_matsize)
  }
  return(tbl)
}


rotate_each_step <- function(tbl, row_matsize, col_matsize) {
  tmp_tbl <- tbl
  singles_idx <- which(tmp_tbl$cluster_size == 1L | is.na(tmp_tbl$cluster_size))
  tmp_n <- length(singles_idx)
  if (tmp_n == 0L) {
    return(tmp_tbl)
  }
  tmp_rotate <- floor(tmp_n / max(1, rotate_ratio))
  tmp_rotate <- max(1L, tmp_rotate)
  rotate_num <- sample(seq_len(tmp_rotate), 1L)
  rotate_num <- min(rotate_num, tmp_n)
  choosed_chain <- tmp_tbl[singles_idx[sample(tmp_n, rotate_num)],
                           , drop = FALSE]
  tmp_tbl <- rotate(tmp_tbl, choosed_chain, direct,
                    row_matsize, col_matsize)
  tmp_tbl
}


move_direction <- function(row_matsize, col_matsize, n_pairs, mat, steps, 
                           break_frec = 0,    
                           fft_frec   = 10,   
                           gamma      = 1, 
                           save_frec  = 10) { 
  dist_res <- distribute(row_matsize, col_matsize, n_pairs, mat)
  tbl <- as.data.frame(dist_res$tbl)
  tbl$cluster      <- seq_len(n_pairs)
  tbl$cluster_size <- 1L
  new_tbl       <- tbl
  clu_tbl       <- NULL      
  saved_results <- list()         
  cluster_rand  <- NULL            
  for (i in seq_len(steps)) {
    cat("Running step ", i, " / ", steps, "\n"); flush.console()
    cat("  [DEBUG] before double_pair_slide: edges =",
        count_edges(clu_tbl),
        ", clusters =",
        count_clusters(clu_tbl), "\n")
    ntbl <- rotate_each_step(tbl, row_matsize, col_matsize)
    ntbl <- adjust_tbl(ntbl, col_matsize, row_matsize)
    ntbl <- set_direction1(ntbl, col_matsize, row_matsize)
    ntbl <- random_set(ntbl)
    res      <- double_pair_slide(ntbl, row_matsize, col_matsize, clu_tbl,  debug = TRUE)
    clu_tbl  <- res$clu_tbl     
    clu_list <- res$clu_list
    tmp_tbl  <- assign_to_tbl(ntbl, clu_list, row_matsize, col_matsize)
    cat("  [DEBUG] after  double_pair_slide: edges =",
        count_edges(clu_tbl),
        ", clusters =",
        count_clusters(clu_tbl), "\n")
   if (break_frec > 0 && (i %% break_frec == 0)) {
         bc      <- break_chain(tmp_tbl, row_matsize, col_matsize, clu_tbl, thr, debug = FALSE)
          tmp_tbl <- bc$tbl
         clu_tbl <- bc$clu_tbl
    }
    if (fft_frec > 0 && ((i - 1) %% fft_frec == 0)) {
      new_tbl <- diffusion_probabilities(tmp_tbl, row_matsize, col_matsize, R, gamma, sigma)
      cat("  After diffusion_probabilities: move_prob NA =",
          sum(is.na(new_tbl$move_prob)), "\n")
      cluster_ids <- sort(na.omit(unique(new_tbl$cluster)))
      if (length(cluster_ids) > 0) {
        cluster_rand <- matrix(
          runif(length(cluster_ids) * fft_frec),
          nrow = length(cluster_ids),
          ncol = fft_frec
        )
        rownames(cluster_rand) <- as.character(cluster_ids)
      } else {
        idx     <- seq_len(nrow(new_tbl))
        new_tbl <- diffusion(new_tbl, idx, row_matsize, col_matsize, clu_tbl)
        cluster_rand <- NULL
      }
    } else if (!is.null(cluster_rand)) {
      tbl2 <- diffusion_probabilities(tmp_tbl, row_matsize, col_matsize, R, gamma, sigma)
      cluster_moveprob <- tapply(tbl2$move_prob, tbl2$cluster, mean)
      cluster_ids      <- as.integer(names(cluster_moveprob))
      if (length(cluster_ids) > 0) {
        needed_ids <- as.character(cluster_ids)
        have_ids   <- rownames(cluster_rand)
        if (is.null(have_ids) || !all(needed_ids %in% have_ids)) {
          cluster_rand <- matrix(
            runif(length(cluster_ids) * fft_frec),
            nrow = length(cluster_ids),
            ncol = fft_frec
          )
          rownames(cluster_rand) <- needed_ids
        }
        j <- ((i - 1) %% fft_frec) + 1L
        cluster_rand_j <- cluster_rand[needed_ids, j]
        move_clusters <- cluster_ids[cluster_rand_j < cluster_moveprob]
        idx <- which(tbl2$cluster %in% move_clusters)
        new_tbl <- tbl2
        if (length(idx) > 0) {
          new_tbl <- diffusion1(tbl2, idx, row_matsize, col_matsize, clu_tbl)
        }
      } else {
        new_tbl <- tbl2
      }
    } else {
      new_tbl <- tmp_tbl
    }
    idx_single <- which(new_tbl$cluster_size == 1L)
    if (length(idx_single) > 0) {
      new_tbl[idx_single, c("direct1", "direct2")] <- "random"
    }
    if (save_frec > 0 && (i %% save_frec == 0)) {
      step_name <- paste0("step_", i)
      saved_results[[step_name]] <- list(
        tbl    = new_tbl,  
        clu_tbl = clu_tbl 
      )
    }
    tbl <- new_tbl
  }
  list(
    saved = saved_results,  
    final = new_tbl,       
    clu   = clu_tbl         
  )
}


data<-move_direction(row_matsize,col_matsize, n_pairs, mat, steps=200, break_frec=10, fft_frec = 10, gamma = 1, save_frec = 1)
tbl<-data$saved$step_200$tbl


plot_lattice_cluster <- function(df, row_matsize, col_matsize) {
  df <- df %>%
    mutate(size_group = case_when(
      cluster_size <= 1        ~ "1",
      cluster_size == 2        ~ "2",
      cluster_size == 3        ~ "3",
      cluster_size == 4        ~ "4",
      cluster_size == 5        ~ "5",
      cluster_size >= 6        ~ ">=6"
    ))
  pal <- brewer.pal(5, "Set1")
  size_cols <- c(
    "1"   = "black",   
    "2"   = pal[1],    
    "3"   = pal[2],   
    "4"   = pal[3],   
    "5"   = pal[4],   
    ">=6" = pal[5]   
  )

  segments <- df %>%
    rowwise() %>%
    do({
      x1 <- .$x1; y1 <- .$y1
      x2 <- .$x2; y2 <- .$y2
      grp <- .$size_group
      dx <- x2 - x1
      dy <- y2 - y1
      if (abs(dx) > col_matsize/2)
        x2 <- ifelse(dx > 0, x2 - col_matsize, x2 + col_matsize)
      if (abs(dy) > row_matsize/2)
        y2 <- ifelse(dy > 0, y2 - row_matsize, y2 + row_matsize)
      data.frame(x = x1, y = y1, xend = x2, yend = y2,
                 size_group = grp)
    }) %>%
    ungroup()
  ggplot() +
    geom_segment(
      data = segments,
      aes(x = x, y = y, xend = xend, yend = yend, color = size_group),
      linewidth = 1, alpha = 0.7, na.rm = TRUE
    ) +
    geom_point(
      data = df,
      aes(x = x1, y = y1, color = size_group),
      size = 3, na.rm = TRUE
    ) +
    geom_point(
      data = df,
      aes(x = x2, y = y2, color = size_group),
      size = 3, na.rm = TRUE
    ) +
    scale_x_continuous(limits = c(1, col_matsize), breaks = 1:col_matsize) +
    scale_y_continuous(limits = c(1, row_matsize), breaks = 1:row_matsize) +
    coord_fixed() +
    scale_color_manual(
      values = size_cols,
      name   = "cluster_size",
      drop   = FALSE
    ) +
    theme_minimal() +
    theme(
      panel.grid.major = element_line(color = "grey80", linewidth = 0.3),
      panel.grid.minor = element_blank()
    )
}


plot_lattice_cluster(tbl, row_matsize,col_matsize)


clu_tbl<-data$clu
col_matsize_new<-100
mat <- matrix(0, nrow = row_matsize, ncol = col_matsize_new)


fix_tbl_unwrap_x <- function(tbl, old_size_x, new_size_x) {
  if (is.null(tbl) || nrow(tbl) == 0) return(tbl)
  tbl_fixed <- tbl
  for (cname in c("x1","x2")) {
    if (!(cname %in% names(tbl_fixed))) stop("Missing column in tbl: ", cname)
    tbl_fixed[[cname]] <- as.numeric(tbl_fixed[[cname]])
  }
  unwrap_idx <- integer(0)
  unwrap_x <- function(x1, x2, box, i) {
    dx <- x2 - x1
    if (dx > box/2) {
      unwrap_idx <<- c(unwrap_idx, i)
      x2 <- x2 - box
    } else if (dx < -box/2) {
      unwrap_idx <<- c(unwrap_idx, i)
      x2 <- x2 + box
    }
    return(c(x1, x2))
  }
  for (i in seq_len(nrow(tbl_fixed))) {
    xx <- unwrap_x(tbl_fixed$x1[i], tbl_fixed$x2[i], old_size_x, i)
    tbl_fixed$x1[i] <- xx[1]; tbl_fixed$x2[i] <- xx[2]
  }
  shift <- floor((new_size_x - old_size_x)/2)
  tbl_fixed$x1 <- tbl_fixed$x1 + shift
  tbl_fixed$x2 <- tbl_fixed$x2 + shift
  return(list(tbl = tbl_fixed, idx = unwrap_idx))
}


trans_clust <- function(tbl, row_matsize, old_size_x, new_size_x) {
  fx <- fix_tbl_unwrap_x(tbl, old_size_x, new_size_x)
  tbl_1 <- fx$tbl
  tmp <- tbl_1
  clusters <- unique(tmp$cluster[tmp$cluster_size > 1])
  for (cl in clusters) {
    idx <- which(tmp$cluster == cl & tmp$cluster_size > 1)
    if (length(idx) <1) next
    x_all <- c(tmp$x1[idx], tmp$x2[idx])
    x_range <- max(x_all) - min(x_all)
    if (x_range > old_size_x / 2) {
      xmids <- (tmp$x1[idx] + tmp$x2[idx]) / 2
      ord <- order(xmids)
      if (length(ord) < 2) next
      gaps <- diff(xmids[ord])
      if (length(gaps) == 0) next
      if (max(gaps)<=2) next
      gap_idx <- which.max(gaps)
      left_idx  <- idx[ord[1:gap_idx]]
      right_idx <- idx[ord[(gap_idx + 1):length(ord)]]
      if (length(left_idx) > length(right_idx)) {
        tmp$x1[right_idx] <- tmp$x1[right_idx] - old_size_x
        tmp$x2[right_idx] <- tmp$x2[right_idx] - old_size_x
      } else {
        tmp$x1[left_idx] <- tmp$x1[left_idx] + old_size_x
        tmp$x2[left_idx] <- tmp$x2[left_idx] + old_size_x
      }
    }
  }
  tbl_out <- tbl_1
  tbl_out$x1 <- tmp$x1
  tbl_out$x2 <- tmp$x2
  return(tbl_out)
}


tbl_fixed<-trans_clust(tbl, row_matsize, col_matsize, col_matsize_new) 

plot_lattice_cluster(tbl_fixed, row_matsize, col_matsize_new)


make_gaussian_kernel_xy <- function(sigma_x, sigma_y, R_x, R_y) {
  rx <- ceiling(max(R_x, 3*sigma_x))
  ry <- ceiling(max(R_y, 3*sigma_y))
  x <- -rx:rx; y <- -ry:ry
  K <- outer(y, x, function(yy, xx) {
    inside <- (xx*xx)/(R_x*R_x) + (yy*yy)/(R_y*R_y) <= 1
    val <- exp(-0.5*((xx/sigma_x)^2 + (yy/sigma_y)^2))
    ifelse(inside, val, 0)
  })
  K / sum(K)
}


scale_x <- col_matsize_new / col_matsize
sigma_x <- sigma * scale_x
R_x     <- R * scale_x
sigma_y <- sigma
R_y <- R


convolve2d_fft <- function(mat, kernel) {
  mat <- as.matrix(mat)
  storage.mode(mat)    <- "double"
  storage.mode(kernel) <- "double"
  if (!is.numeric(mat) || !is.numeric(kernel))
    stop("mat and kernel must be numeric matrices")
  M <- nrow(mat); N <- ncol(mat)
  kr <- nrow(kernel); kc <- ncol(kernel)
  center_r <- (kr %/% 2) + 1
  center_c <- (kc %/% 2) + 1
  kernel_padded <- matrix(0, M, N)
  u <- 1:kr; v <- 1:kc
  rpos <- ((u - center_r) %% M) + 1
  cpos <- ((v - center_c) %% N) + 1
  for (i in seq_len(kr)) kernel_padded[rpos[i], cpos] <- kernel[i, ]
  conv_cplx <- fft2(mat) * fft2(kernel_padded)
  conv_real <- ifft2(conv_cplx)
  conv_real[abs(conv_real) < 1e-12] <- 0
  conv_real
}


compute_density1 <- function(tbl, sigma_x, sigma_y, R_x, R_y, row_matsize, col_matsize) {
  mat <- trans(tbl, row_matsize, col_matsize)                 
  occ <- (mat != 0) * 1                      
  kernel <- make_gaussian_kernel_xy(sigma_x, sigma_y, R_x, R_y)
  rho <- convolve2d_fft(occ, kernel)
  return(rho)
}


make_offsets1 <- function(Rx, Ry) {
  rx <- max(1L, ceiling(Rx))
  ry <- max(1L, ceiling(Ry))
  dx <- -rx:rx; dy <- -ry:ry
  grid <- expand.grid(dx = dx, dy = dy)
  inside <- (grid$dx^2) / (Rx^2) + (grid$dy^2) / (Ry^2) <= 1
  as.matrix(grid[inside, , drop = FALSE])
}


cluster_density1 <- function(tbl, row_matsize, col_matsize, sigma_x, sigma_y, R_x, R_y) {
     tbl1<-tbl
  offsets <- make_offsets1(R_x, R_y)   
  k <- nrow(offsets)
  rho <- compute_density1(tbl1, sigma_x, sigma_y, R_x, R_y, row_matsize, col_matsize)
  clusters <- unique(tbl1$cluster)
  tbl1$density <- NA_real_
  for (cl in clusters) {
    idx <- which(tbl1$cluster == cl)
    tmp <- tbl1[idx, c("x1","y1","x2","y2")]
    tmp_data <- matrix(t(as.matrix(tmp)), ncol=2, byrow=TRUE)
    tmp_data <- matrix(as.numeric(tmp_data), ncol = ncol(tmp_data))
    n <- nrow(tmp_data)
    all_coords <- matrix(0, n*k, 2)
    all_coords[,1] <- rep(tmp_data[,1], each=k) + rep(offsets[,1], times=n)
    all_coords[,2] <- rep(tmp_data[,2], each=k) + rep(offsets[,2], times=n)
    all_coords[, 1] <- ((all_coords[, 1] - 1) %% col_matsize) + 1
    all_coords[, 2] <- ((all_coords[, 2] - 1) %% row_matsize) + 1
    coord_unique <- unique(all_coords)
    rho_value <- mean(rho[cbind(coord_unique[,2], coord_unique[,1])])
    tbl1$density[idx] <- rho_value
  }
  return(tbl1)
}


diffusion_probabilities1 <- function(tbl, row_matsize, col_matsize, sigma_x, sigma_y, R_x, R_y, gamma) {   
  tbl<-cluster_density1(tbl, row_matsize, col_matsize, sigma_x, sigma_y, R_x, R_y)
  size <- tbl$cluster_size
  sur_density <- tbl$density
  move_prob <- (alpha ^ sur_density) * (beta ^ (size - 1))
  tbl$move_prob<-move_prob
  return(tbl)
}


apply_diffusion_mixed <- function(tbl,idx, row_matsize,col_matsize,ratio_thr, clu_tbl) {
  if (length(idx) == 0L) {
    return(tbl)
  }
  sub_idx_tbl <- tbl[idx, , drop = FALSE]
  clus_info <- unique(sub_idx_tbl[, c("cluster", "cluster_size")])
  big_clusters    <- clus_info$cluster[clus_info$cluster_size > 1]
  single_clusters <- clus_info$cluster[clus_info$cluster_size == 1]
  if (length(big_clusters) > 0L) {
    big_idx <- which(tbl$cluster %in% big_clusters)
  } else {
    big_idx <- integer(0)
  }
  if (length(single_clusters) > 0L) {
    small_idx <- which(tbl$cluster %in% single_clusters)
  } else {
    small_idx <- integer(0)
  }
  tbl_after_big <- tbl
  if (length(big_idx) > 0L) {
    tbl_after_big <- diffusion2(tbl_after_big, idx  = big_idx, row_matsize = row_matsize,col_matsize = col_matsize, ratio_thr   = ratio_thr, clu_tbl)
  }
  tbl_after_small <- tbl_after_big
  if (length(small_idx) > 0L) {
    tbl_after_small <- diffusion1(tbl_after_small, idx  = small_idx, row_matsize = row_matsize,col_matsize = col_matsize, clu_tbl)
  }
  tbl_after_small
}


set_random_direction <- function(tbl) {
  dirs <- c("up", "down", "left", "right")
  m <- (tbl$direct1 == "random") | (tbl$direct2 == "random")
  if (!any(m)) return(tbl)
  new_dirs <- sample(dirs, sum(m), replace = TRUE)
  tbl$direct1[m & tbl$direct1 == "random"] <- new_dirs
  tbl$direct2[m & tbl$direct2 == "random"] <- new_dirs
  tbl
}


move_direction1_auto <- function(tbl = NULL,
                                 row_matsize = NULL,  
                                 col_matsize = NULL,
                                 from_params = list(n_pairs = NULL, mat = NULL),
                                 steps, break_frec,
                                 fft_frec, gamma, save_frec,
                                 sigma_x = sigma_x,
                                  sigma_y = sigma_y,
                                 R_x = NULL, R_y = NULL,
                                 seed = NULL) {
  min_image_diff <- function(d, L) {
    half <- L / 2
    res  <- ((d + half) %% L) - half
    flip <- abs(d) == half
    if (any(flip, na.rm = TRUE)) {
      res[flip] <- half * sign(d[flip])
    }
    res
  }
  normalize_pairs_min_image <- function(tbl, col_matsize, row_matsize) {
    if (is.null(tbl) || nrow(tbl) == 0) return(tbl)
    dx_raw <- tbl$x2 - tbl$x1
    dy_raw <- tbl$y2 - tbl$y1
    dx <- min_image_diff(dx_raw, col_matsize)
    dy <- min_image_diff(dy_raw, row_matsize)
    x2n <- tbl$x1 + dx
    y2n <- tbl$y1 + dy
    wrap <- function(v, L) ((as.integer(round(v)) - 1L) %% L) + 1L
    tbl$x2 <- wrap(x2n, col_matsize)
    tbl$y2 <- wrap(y2n, row_matsize)
    tbl
  }
  if (!is.null(tbl)) {
    tbl <- normalize_pairs_min_image(tbl, col_matsize, row_matsize)
  }
  new_tbl  <- NULL
  if (exists("clu_tbl", inherits = TRUE)) {
    clu_tbl <- get("clu_tbl", inherits = TRUE)
  } else {
    clu_tbl <- NULL
  }
  probs         <- NULL  
  cluster_rand  <- NULL  
  saved_results <- list()
  for (i in seq_len(steps)) {
    cat("Running step ", i, " / ", steps, "\n"); flush.console()
    ntbl <- rotate_each_step(tbl, row_matsize, col_matsize)
    ntbl <- adjust_tbl(ntbl, col_matsize, row_matsize)
    ntbl <- set_direction1(ntbl, col_matsize, row_matsize)
    ntbl <- random_set(ntbl)
    res      <- double_pair_slide(ntbl, row_matsize, col_matsize, clu_tbl)
    clu_tbl  <- res$clu_tbl
    clu_list <- res$clu_list
    tmp_tbl <- assignlist_to_tbl(ntbl, clu_list,row_matsize = row_matsize, col_matsize = col_matsize)
   if (break_frec > 0 && (i %% break_frec == 0)) {
         bc      <- break_chain(tmp_tbl, row_matsize, col_matsize, clu_tbl, thr1, debug = FALSE)
          tmp_tbl <- bc$tbl
         clu_tbl <- bc$clu_tbl
    }
    if (fft_frec > 0 && ((i - 1) %% fft_frec == 0)) {
      new_tbl <- diffusion_probabilities1(tmp_tbl, row_matsize, col_matsize,sigma_x, sigma_y, R_x, R_y, gamma)
      cat("  After diffusion_probabilities: move_prob NA =",
          sum(is.na(new_tbl$move_prob)), "\n")
      cluster_ids <- sort(na.omit(unique(new_tbl$cluster)))
      if (length(cluster_ids) > 0) {
        cluster_rand <- matrix(
          runif(length(cluster_ids) * fft_frec),
          nrow = length(cluster_ids),
          ncol = fft_frec
        )
        rownames(cluster_rand) <- as.character(cluster_ids)
        probs <- cluster_rand[as.character(new_tbl$cluster), , drop = FALSE]
      } else {
        idx     <- seq_len(nrow(new_tbl))
        new_tbl <- diffusion(new_tbl, idx, row_matsize, col_matsize, clu_tbl)
        cluster_rand <- NULL
        probs        <- NULL
      }
    } else if (!is.null(cluster_rand)) {
      tbl2 <- diffusion_probabilities1(tmp_tbl, row_matsize, col_matsize,sigma_x, sigma_y, R_x, R_y, gamma)
      cluster_moveprob <- tapply(tbl2$move_prob, tbl2$cluster, mean)
      cluster_ids      <- as.integer(names(cluster_moveprob))
      if (length(cluster_ids) > 0) {
        needed_ids <- as.character(cluster_ids)
        have_ids   <- rownames(cluster_rand)
        if (is.null(have_ids) || !all(needed_ids %in% have_ids)) {
          cluster_rand <- matrix(
            runif(length(cluster_ids) * fft_frec),
            nrow = length(cluster_ids),
            ncol = fft_frec
          )
          rownames(cluster_rand) <- needed_ids
        }
        j <- ((i - 1) %% fft_frec) + 1L
        cluster_rand_j <- cluster_rand[needed_ids, j]
        move_clusters <- cluster_ids[cluster_rand_j < cluster_moveprob]
        idx <- which(tbl2$cluster %in% move_clusters)
        new_tbl <- tbl2
        if (length(idx) > 0) {
          new_tbl <- apply_diffusion_mixed(
            tbl2, idx,
            row_matsize, col_matsize,
            ratio_thr = ratio_thr,
            clu_tbl   = clu_tbl
          )
        }
      } else {
        new_tbl <- tbl2
      }

    } else {
      new_tbl <- tmp_tbl
    }
    idx_single <- which(new_tbl$cluster_size == 1)
    if (length(idx_single) > 0) {
      new_tbl[idx_single, c("direct1", "direct2")] <- "random"
    }
    if (save_frec > 0 && (i %% save_frec == 0)) {
      step_name <- paste0("step_", i)
      saved_results[[step_name]] <- list(
        tbl    = new_tbl,  
        clu_tbl = clu_tbl 
      )
    }
    tbl <- new_tbl
  }
  list(
    saved = saved_results,  
    final = new_tbl,       
    clu   = clu_tbl         
  )
}


data1<-move_direction1_auto(
  tbl = tbl_fixed,
  row_matsize = row_matsize,
  col_matsize = col_matsize_new,
  steps = 20000,
  break_frec = break_frec1,
  fft_frec = 5,
  gamma = 1,
  save_frec = 1,
  sigma_x = sigma_x,
  sigma_y = sigma_y,
  R_x = R_x,
  R_y = R_y  
)


tmp_tbl1 <- data1$final


plot_lattice_cluster1 <- function(df, row_matsize, col_matsize) {
  df <- df %>%
    mutate(
      size_group = ifelse(cluster_size > 2, "> 2", "≤ 2"),
      size_group = factor(size_group, levels = c("≤ 2", "> 2"))
    ) %>%
    arrange(size_group)
  size_cols <- c(
    "≤ 2" = "grey50",
    "> 2" = "red"
  )
  segments <- df %>%
    rowwise() %>%
    do({
      x1 <- .$x1; y1 <- .$y1
      x2 <- .$x2; y2 <- .$y2
      grp <- .$size_group
      
      dx <- x2 - x1
      dy <- y2 - y1
      
      if (abs(dx) > col_matsize / 2)
        x2 <- ifelse(dx > 0, x2 - col_matsize, x2 + col_matsize)
      if (abs(dy) > row_matsize / 2)
        y2 <- ifelse(dy > 0, y2 - row_matsize, y2 + row_matsize)
      
      data.frame(
        x = x1, y = y1,
        xend = x2, yend = y2,
        size_group = grp
      )
    }) %>%
    ungroup()
  ggplot() +
    geom_segment(
      data = segments,
      aes(x = x, y = y, xend = xend, yend = yend, color = size_group),
      linewidth = 1, alpha = 0.7, na.rm = TRUE
    ) +
    geom_point(
      data = df,
      aes(x = x1, y = y1, color = size_group),
      size = 3, na.rm = TRUE
    ) +
    geom_point(
      data = df,
      aes(x = x2, y = y2, color = size_group),
      size = 3, na.rm = TRUE
    ) +
    scale_x_continuous(limits = c(1, col_matsize), breaks = 1:col_matsize) +
    scale_y_continuous(limits = c(1, row_matsize), breaks = 1:row_matsize) +
    coord_fixed() +
    scale_color_manual(
      values = size_cols,
      name   = "Cluster size",
      drop   = FALSE
    ) +
    theme_minimal() +
    theme(
      panel.grid.major = element_line(color = "grey80", linewidth = 0.3),
      panel.grid.minor = element_blank()
    )
}


plot_lattice_cluster1(tmp_tbl1, row_matsize,col_matsize_new)


write.table(tmp_tbl1, file = "result.txt", sep  = "\t",  row.names = FALSE, col.names = TRUE, quote = FALSE)

