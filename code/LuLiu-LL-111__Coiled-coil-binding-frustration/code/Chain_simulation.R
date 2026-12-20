df<-read.table("31.txt", sep="\t",header=T)
potential<-read.table("potential.txt", sep="\t",header=T, row.names=1)
library(dplyr)
names(potential)<-c("E_ele", "E_vdw", "sum", "direction", "slide", "seq")
potential$score <- potential$E_vdw + potential$E_ele
U0<-median(potential$score) 
timestep<-10000
num_pro<-5000
energies<-potential$score
total<-8
lam_scale<-2
id<-"31_31"
T <- 298.15
kB <- 0.0083144621   
beta <- 1/(kB * T)
koff0 <- 1e-2       
delta_t <- 1
f <-0.01
E_target <- -200  
p_target <- 0.3
frec1<-20
break_num<-20
test_num<-5
attempt_time <- 5
frec<-20
thr<-0.08
df[df == "para_anti2"] <- "antian"
df[df == "para_anti1"] <- "anti"


koff_star <- -log(1 - p_target) / delta_t
k0_needed <- koff_star * exp(-f * beta * E_target)
koff0 <- k0_needed
koff_eff <- koff0 * exp(f * beta * energies)
p_unbind <- 1 - exp(-koff_eff * delta_t)
mean_unbind<-mean(p_unbind)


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


for (i in 1:nrow(df)){
    tmp_data1<-pot_data[pot_data$direction==df$source_1[i],]
    data1<-tmp_data1[tmp_data1$slide==df$slide_1[i],]
    df$pot1[i]<-mean(data1$sum)
    tmp_data2<-pot_data[pot_data$direction==df$source_2[i],]
    data2<-tmp_data2[tmp_data2$slide==df$slide_2[i],]
    df$pot2[i]<-mean(data2$sum)
}


prob<-function(E){
    weights<-exp(-(E - min(E)) *beta)
    prob <- weights/sum(weights)
    return(prob)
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


split_chain <- function(df, idx_break) {
  n <- nrow(df)
  if (n == 0 || length(idx_break) == 0) return(list(df))
  brk <- sort(unique(as.integer(idx_break)))
  brk <- brk[is.finite(brk) & brk >= 1 & brk <= n]
  if (length(brk) == 0) return(list(df))
  parts <- list()
  start <- 1
  for (b in brk) {
    if (b - 1 >= start) {
      parts <- append(parts, list(df[start:(b - 1), , drop = FALSE]))
    }
    start <- b + 1
  }
  if (start <= n) {
    parts <- append(parts, list(df[start:n, , drop = FALSE]))
  }
  parts <- Filter(function(x) nrow(x) > 0, parts)
  return(parts)
}


link <- function(pot_data, num_pro, total, frec1, prob, max_n = 20) {
  idx_rel <- which(pot_data$slide %in% 1:7)
  if (length(idx_rel) == 0) stop("No samples meet the initial conditions")
  tmp_data<-pot_data[idx_rel,]
  prob <- prob_from_score(tmp_data$score, mode = "low", alpha = 1)
  initial  <- tmp_data[sample(nrow(tmp_data), 1, prob = prob), , drop = FALSE]
  directions <- c("para", "anti", "antian")
  add_to <- c("left", "right")
  com_data_list <- list(initial)
  added <- 0           
  step <- 0            
  added_per_step <- integer(0)  
  while (added < num_pro) {
    step <- step + 1
    n_chains <- length(com_data_list)
    if (n_chains == 0) break
    k <- min(max_n, n_chains, num_pro - added)
    sel_idx <- if (k == n_chains) seq_len(n_chains) else sample(seq_len(n_chains), size = k)

    new_list <- list()
    for (j in seq_len(n_chains)) {
      if (!(j %in% sel_idx)) new_list <- append(new_list, list(com_data_list[[j]]))
    }
    for (s in sel_idx) {
      chain <- com_data_list[[s]]
      direct <- sample(directions, size = 1)
      add <- sample(add_to, size = 1)
      if (add == "left") {
        if (direct == "anti") n_direct <- "antian" else if (direct == "antian") n_direct <- "anti" else n_direct <- "para"
        direct <- n_direct
      }
      tmp_data <- pot_data[pot_data$direction == direct, , drop = FALSE]
      if (add == "right") {
        ref_slide <- chain$slide[nrow(chain)]
      } else {
        ref_slide <- chain$slide[1]
      }
      new_data <- tmp_data[which(tmp_data$slide + ref_slide >= total), , drop = FALSE]
      if (nrow(new_data) == 0) {
        new_list <- append(new_list, list(chain))
      } else {
           prob <- prob_from_score(new_data$score, mode = "low", alpha = 1)
           bound_flag <- FALSE
           attempts <- 0
           insertion <- NULL
            while (attempts <= attempt_time && !bound_flag) {
               attempts <- attempts + 1
               insertion <- new_data[sample(nrow(new_data), 1, prob = prob), , drop = FALSE]
               bound_flag <- (runif(1) < insertion$bind)
        }
        if (bound_flag) {
          if (add == "right") chain <- rbind(chain, insertion) else chain <- rbind(insertion, chain)
          new_list <- append(new_list, list(chain))
          } else {
          new_list <- append(new_list, list(chain))
         }
       }
    } 
    added <- added + k
    added_per_step <- c(added_per_step, k)
    if (step %% frec1 == 0) {
      final_list <- list()
      n <- length(new_list)
      if (n == 0) {
        com_data_list <- final_list
      } else {
        bnum <- n
        break_chain <- sample(seq_len(n), bnum)
        other_idxs <- setdiff(seq_len(n), break_chain)
        if (length(other_idxs) > 0) {
          for (oi in other_idxs) final_list <- append(final_list, list(new_list[[oi]]))
        }
        for (i in break_chain) {
          chain <- new_list[[i]]
          if (is.null(chain) || nrow(chain) == 0) {
            final_list <- append(final_list, list(chain))
            next
          }
          len <- nrow(chain)
          if (len == 1) {
            p_cut <- as.numeric(chain$unbind[1])
            if (!(is.finite(p_cut) && p_cut > thr && runif(1) < p_cut)) {
              final_list <- append(final_list, list(chain))
            }
            next
          }
          test_num <- sum(chain$unbind > thr)
          break_point <- min(len, test_num)
          if (break_point <= 0) {
            final_list <- append(final_list, list(chain))
            next
          }
          probs <- prob_from_score(chain$score, mode = "high", alpha = 1)
          tmp_idx <- sample(seq_len(nrow(chain)), size = break_point, prob = probs)
          rand <- runif(length(tmp_idx), min = 0, max = 2*thr)
          sel_rel <- which(chain$unbind[tmp_idx] > rand)
          if (length(sel_rel) == 0) {
            final_list <- append(final_list, list(chain))
          } else {
            idx_break <- tmp_idx[sel_rel]
            parts <- split_chain(chain, idx_break)
            if (length(parts) > 0) {
              for (p in parts) final_list <- append(final_list, list(p))
            } else {
              final_list <- append(final_list, list(chain))
            }
          }
        }
        com_data_list <- final_list
      }
    } else {
      com_data_list <- new_list
    }
  }
  return(list(chains = com_data_list, added_per_step = added_per_step))
}


result1<-link(pot_data, num_pro, total, frec1, prob, max_n = 20)


stact <- function(chain) {
  num <- integer(length(chain))
  for (i in seq_along(chain)) {
    num[i] <- nrow(chain[[i]])
  }
  count <- sort(unique(num))
  data <- matrix(0, nrow = length(count), ncol = 2)
  colnames(data) <- c("length", "count")
  for (i in seq_along(count)) {
    data[i, 1] <- count[i]
    data[i, 2] <- sum(num == count[i])
  }
  return(data)
}


merge_chain <- function(poly1, poly2, pot_data, total, rng_seed = NULL) {
  if (!is.null(rng_seed)) set.seed(rng_seed)
  if (!is.data.frame(poly1)) poly1 <- as.data.frame(poly1)
  if (!is.data.frame(poly2)) poly2 <- as.data.frame(poly2)
  if (!is.data.frame(pot_data)) pot_data <- as.data.frame(pot_data)
  req_cols <- c("slide", "direction", "bind")
  if (!all(req_cols %in% names(pot_data))) {
    stop("pot_data must contain columns: ", paste(req_cols, collapse = ", "))
  }
  if (!is.numeric(total) || length(total) != 1) stop("total must be a single numeric value")
  start1 <- poly1[1, , drop = FALSE]
  end1   <- poly1[nrow(poly1), , drop = FALSE]
  start2 <- poly2[1, , drop = FALSE]
  end2   <- poly2[nrow(poly2), , drop = FALSE]
  combos <- list(
    list(x = "start1", y = "start2", xrow = start1, yrow = start2),
    list(x = "end1",   y = "start2", xrow = end1,   yrow = start2),
    list(x = "start1", y = "end2",   xrow = start1, yrow = end2),
    list(x = "end1",   y = "end2",   xrow = end1,   yrow = end2)
  )
  candidates <- vector("list", length(combos))
  for (i in seq_along(combos)) {
    base_slide_sum <- as.numeric(combos[[i]]$xrow$slide) + as.numeric(combos[[i]]$yrow$slide)
    candidates[[i]] <- list(info = combos[[i]], base_slide = base_slide_sum)
  }
  eligible_idx <- which(sapply(candidates, function(z) z$base_slide >= total))
  if (length(eligible_idx) == 0) {
    return(NULL)
  }
  pot_slide <- vector("list", length(eligible_idx))
  directions = c("para", "anti", "antian")
  for (k in seq_along(eligible_idx)) {
    i <- eligible_idx[k]
    comb <- candidates[[i]]$info
    minslide <- min(as.numeric(comb$xrow$slide), as.numeric(comb$yrow$slide))
    if (minslide < 1) {
      pot_slide[[k]] <- NA
      next
    }
    cho_slide <- sample.int(minslide, 1)    
    cha_slide <- total - cho_slide            
    direct <- sample(directions, 1)
    matches <- which(pot_data$slide == cha_slide & pot_data$direction == direct)
    if (length(matches) == 0) {
      pot_slide[[k]] <- NA
      next
    }
    prob <- prob_from_score(pot_data$score[matches], mode = "low", alpha = 1)
    final_idx <- matches[sample.int(length(matches), size = 1, prob = prob)]
    if (runif(1) < pot_data$bind[final_idx]) {
      pot_slide[[k]] <- pot_data[final_idx, , drop = FALSE]
      pot_slide[[k]]$._combo_index <- i
      pot_slide[[k]]$._cho_slide <- cho_slide
    } else {
      pot_slide[[k]] <- NA
    }
  }
  if (all(sapply(pot_slide, function(x) is.na(x)[1]))) {
    return(NULL)
  }
  valid_pos <- which(!is.na(pot_slide))
  best_pos <- valid_pos[sample.int(length(valid_pos), 1)]
  best_entry <- pot_slide[[best_pos]]
  best_combo_idx <- best_entry$._combo_index
  best_combo <- candidates[[best_combo_idx]]$info
  insert_row <- best_entry[, setdiff(names(best_entry), c("._combo_index", "._cho_slide")), drop = FALSE]
  orient_poly <- function(poly, which_end) {
    if (which_end %in% c("start1", "end2")) {
      return(poly[nrow(poly):1, , drop = FALSE])
    } else {
      return(poly)
    }
  }
  poly1_oriented <- orient_poly(poly1, best_combo$x)
  poly2_oriented <- orient_poly(poly2, best_combo$y)
  final_poly <-   rbind(poly1_oriented, insert_row, poly2_oriented)
  rownames(final_poly) <- NULL
  return(as.data.frame(final_poly))
}


stact <- function(chain) {
  num <- integer(length(chain))
  for (i in seq_along(chain)) {
    num[i] <- nrow(chain[[i]])
  }
  count <- sort(unique(num))
  data <- matrix(0, nrow = length(count), ncol = 2)
  colnames(data) <- c("length", "count")
  for (i in seq_along(count)) {
    data[i, 1] <- count[i]
    data[i, 2] <- sum(num == count[i])
  }
  return(data)
}


dynamic_from_init <- function(init_chains, pot_data, total, frec, prob, timestep,
                              max_n = 20) {
  chains <- init_chains
  if (!is.list(chains)) chains <- as.list(chains)
  for (t in seq_len(timestep)) {
    n <- length(chains)
    if (n == 0) break
    sel_use <- n
    if (sel_use %% 2 == 1) sel_use <- if (sel_use > 1) sel_use - 1 else 0
    if (sel_use == 0) {
      new_list <- chains
    } else {
      sel_idxs <- sample(seq_len(n), sel_use)
      shuffled <- sample(sel_idxs)
      pairs <- matrix(shuffled, ncol = 2, byrow = TRUE)
      other_idxs <- setdiff(seq_len(n), sel_idxs)
      new_list <- list()
      added_flag <- rep(FALSE, n)
      if (length(other_idxs) > 0) {
        for (oi in other_idxs) {
          new_list <- append(new_list, list(chains[[oi]]))
          added_flag[oi] <- TRUE
        }
      }
      for (r in seq_len(nrow(pairs))) {
        a <- pairs[r, 1]; b <- pairs[r, 2]
        merged <- merge_chain(chains[[a]],chains[[b]],pot_data = pot_data,total = total)
        if (!is.null(merged) && !(is.logical(merged) && is.na(merged))) {
          new_list <- append(new_list, list(merged))
          added_flag[a] <- TRUE; added_flag[b] <- TRUE
        } else {
          if (!added_flag[a]) { new_list <- append(new_list, list(chains[[a]])); added_flag[a] <- TRUE }
          if (!added_flag[b]) { new_list <- append(new_list, list(chains[[b]])); added_flag[b] <- TRUE }
        }
      }
    }
    if (t %% frec == 0) {
      final_list <- list()
      m <- length(new_list)
      if (m == 0) {
        com_data_list <- final_list
      } else {
        bnum <- m
        break_chain <- sample(seq_len(m), bnum)
        other_idxs2 <- setdiff(seq_len(m), break_chain)
        if (length(other_idxs2) > 0) {
          for (oi in other_idxs2) final_list <- append(final_list, list(new_list[[oi]]))
        }
        for (i in break_chain) {
          chain <- new_list[[i]]
          if (is.null(chain) || nrow(chain) == 0) {
            final_list <- append(final_list, list(chain))
            next
          }
          len <- nrow(chain)
          if (len == 1) {
            p_cut <- as.numeric(chain$unbind[1])
            if (!(is.finite(p_cut) && p_cut > thr && runif(1) < p_cut)) {
              final_list <- append(final_list, list(chain))
            }
            next
          }
          test_num <- sum(chain$unbind > thr)
          break_point <- min(len, test_num)
          if (break_point <= 0) {
            final_list <- append(final_list, list(chain))
            next
          }
          probs <- prob_from_score(chain$score, mode = "high", alpha = 1)
          tmp_idx <- sample(seq_len(nrow(chain)), size = break_point, prob = probs)
          rand <- runif(length(tmp_idx), min = 0, max = 2*thr)
          sel_rel <- which(chain$unbind[tmp_idx] > rand)
          if (length(sel_rel) == 0) {
            final_list <- append(final_list, list(chain))
          } else {
            idx_break <- tmp_idx[sel_rel]
            parts <- split_chain(chain, idx_break)
            if (length(parts) > 0) {
              for (p in parts) final_list <- append(final_list, list(p))
            } else {
              final_list <- append(final_list, list(chain))
            }
          }
        }
        com_data_list <- final_list
      }
    } else {
      com_data_list <- new_list
    }
    chains <- com_data_list
  }
  return(chains)
}


seed_links <- function(n_init,
                       pot_data, total,
                       frec1,
                       num_pro_each,
                       max_n = 20,
                       base_seed = NULL) {
  if (!is.null(base_seed)) set.seed(base_seed)
  out <- list()
  for (i in seq_len(n_init)) {
    if (!is.null(base_seed)) set.seed(sample.int(1e9, 1))
    li <- link(pot_data, num_pro = num_pro_each, total = total, frec1 = frec1,
               prob = NULL, max_n = max_n)
    chains_i <- if (is.list(li) && !is.null(li$chains)) li$chains else li
    if (length(chains_i)) out <- c(out, chains_i)
  }

  out <- Filter(function(x) is.data.frame(x) && nrow(x) > 0, out)
  return(out)
}


n_reps <- 15
n_init   <- 5  
num_pro_each <- ceiling(num_pro / n_init)
base_seed <- 20251022
set.seed(base_seed)
rep_seeds <- sample.int(1e8, n_reps)
all_summary <- list()


for (r in seq_len(n_reps)) {
  message(sprintf(">>> Running replicate %d / %d", r, n_reps))
  set.seed(rep_seeds[r]) 
 init_chains <- seed_links(
    n_init        = n_init,
    pot_data      = pot_data,
    total         = total,
    frec1         = frec1,
    num_pro_each  = num_pro_each,
    max_n         = 20,
    base_seed     = NULL  
  )
  chains <- dynamic_from_init(init_chains, pot_data, total, frec, prob, timestep, max_n = 20)
  stat_mat <- stact(chains)
  stat_df  <- as.data.frame(stat_mat, stringsAsFactors = FALSE)
  sizes <- vapply(chains, nrow, integer(1))
  stat_df$run           <- r
  stat_df$n_chains      <- length(chains)
  stat_df$mean_length   <- if (length(sizes)) mean(sizes)   else NA_real_
  stat_df$median_length <- if (length(sizes)) median(sizes) else NA_real_
  stat_df$max_length    <- if (length(sizes)) max(sizes)    else NA_integer_
  all_summary[[r]] <- stat_df
}

summary_out <- do.call(rbind, all_summary)
summary_out <- summary_out[, c("run","length","count","n_chains","mean_length","median_length","max_length")]
write.table(summary_out, file = "31_summary.txt", sep = "\t", row.names = FALSE, quote = FALSE)

