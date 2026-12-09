# =====================================================================================================
# Aunts & uncles (g = 1, q = 2): conditional-independence versions
#
# Focal's grandmother (the q-th ancestor) has her children at different ages.
#  * OLDER aunts/uncles (born before the parent): the grandmother is known to be alive (she later produces the
#    parent), so births at earlier ages are independent. No conditioning on her death age is needed (Section 2.9).
#  * YOUNGER aunts/uncles (born after the parent): births at different ages share the grandmother's survival path.
#    Conditional on her age of death (equivalently, the number m of post-parent birth years she survives for), the
#    cohorts are independent; we convolve within each scenario and mix over scenarios with weights P(m) (Eq 26).
# =====================================================================================================

.prefix_weights <- function(S_chron) {
  # S_chron: P(alive) at successive (chronological) events, relative to being alive at the start
  S_ord <- cummin(pmin(1, S_chron)); S_full <- c(1, S_ord, 0); M <- length(S_chron)
  S_full[seq_len(M + 1L)] - S_full[2L:(M + 2L)]            # P(alive for exactly the first m events), m = 0..M
}
.mix_prefix <- function(p_m, pmfs, Q) {
  delta0 <- c(1, rep(0, Q - 1L)); cum <- delta0; tot <- p_m[1L] * cum
  for (m in seq_along(pmfs)) {
    cum <- as.numeric(convoluion_nth(2, list(cum, pmfs[[m]])))
    tot <- tot + p_m[m + 1L] * cum
  }
  tot
}
# Younger aunts/uncles pmfs conditional on grandmother's age at parent's birth (b_2con), parent's age at Focal's birth (b_1con)
.ya_conditional <- function(b_2con, b_1con, time_gran_mother_ch_i, ctx) {
  Q <- ctx$Q; Q_seq <- seq_len(Q); Q_seq2 <- (Q + 1L):(2L * Q)
  delta0 <- c(1, rep(0, Q - 1L)); e2 <- e_vector(2L, Q)
  gcache <- ctx$gcache; qcache <- ctx$qcache
  ages <- b_2con + b_1con - ctx$s1_range + ctx$y            # grandmother's age at each potential birth
  valid <- vapply(seq_along(ctx$s1_range), function(j) {
    !is.null(ctx$repo_gran[[ctx$time_ch_vals[j]]]) && (ages[j] %in% ctx$b2_ages) && (b_1con + ctx$y > ctx$s1_range[j])
  }, logical(1))
  idx <- which(valid)
  if (length(idx) == 0L) return(list(aunts = delta0, uncles = delta0))
  idx <- idx[order(ctx$s1_range[idx], decreasing = TRUE)]  # chronological: larger s1 = born earlier
  S <- numeric(length(idx)); aunt_p <- vector("list", length(idx)); unc_p <- vector("list", length(idx))
  for (k in seq_along(idx)) {
    j <- idx[k]; age <- ages[j]; tch <- ctx$time_ch_vals[j]
    # P(grandmother alive at this birth | alive when she produced the parent)
    gkey <- paste(b_2con, age, time_gran_mother_ch_i, sep = "_")
    v <- gcache[[gkey]]
    if (is.null(v)) {
      v <- U_kin_death(b_2con, age - 1L, list(ctx$mfvecs, ctx$mmvecs), time_gran_mother_ch_i, Q) %*% ctx$gran_vec
      gcache[[gkey]] <- v
    }
    S[k] <- as.numeric(v[2L])
    # Cohort-size pmfs GIVEN grandmother alive at that birth
    qkey <- paste(age, tch, sep = "_")
    qq <- qcache[[qkey]]
    if (is.null(qq)) {
      f_vec <- ctx$repo_gran[[tch]]
      qq <- list(a = as.numeric(Q_matrix(age, Q, f_vec, ctx$birth_ratio, sex_producer = "Female", sex_offspring = "Female") %*% e2),
                 u = as.numeric(Q_matrix(age, Q, f_vec, ctx$birth_ratio, sex_producer = "Female", sex_offspring = "Male") %*% e2))
      qcache[[qkey]] <- qq
    }
    pp <- ctx$U_cache[[j]] %*% c(qq$a, qq$u)                   # newborn cohort survives to age s1
    aunt_p[[k]] <- as.numeric(pp[Q_seq]); unc_p[[k]] <- as.numeric(pp[Q_seq2])
  }
  p_m <- .prefix_weights(S)
  list(aunts = .mix_prefix(p_m, aunt_p, Q), uncles = .mix_prefix(p_m, unc_p, Q))
}


# ---------------------------------------- COMBINED ----------------------------------------
#' Title Combined aunts & uncles probability mass function
#'
#' @param y Scalar. Age of Focal individual
#' @param s1_range Vector. Age range of Focal's aunts & uncles
#' @param mfvecs List. Time-dependent list of age-specific mortality rates for females
#' @param mmvecs List. Time-dependent list of age-specific mortality rates for males
#' @param ffvecs List. Time-dependent list of age-specific fertility rates for females
#' @param fmvecs List. Time-dependent list of age-specific fertility rates for males
#' @param Q Scalar. Maximum number of kin-type: here the maximum number of female/male aunts & uncles (e.g., << Q aunts)
#' @param birth_ratio Scalar. Ratio of male to females born
#' @param time Character. The time-period at present which corresponds to Focal's age (e.g., Focal could be 10 in "2020")
#' @param combined_sex Boolean. If TRUE we combine aunts & uncles; if FALSE we return both vectors.
#'
#' @return Vector: if combined = TRUE and overll pmf of the number of aunts & uncles; if FALSE separate pmfs for aunts & uncles
#' @export
#'
auncles_PMF_optimised_IND <- function(y, s1_range, mfvecs, mmvecs, ffvecs, fmvecs, Q, birth_ratio, time) {
  Q_seq <- seq_len(Q); Q_seq2 <- (Q + 1):(2*Q)
  # Pre-compute all time variables once
  time_numeric <- as.numeric(time); time_mother_foc <- time_numeric - y; time_mother_foc_ch <- as.character(time_mother_foc)
  # Cache max fertile age calculation
  max_age_fertile <- max(which(ffvecs[[2]][["f_vec"]] > 0), which(fmvecs[[2]][["f_vec"]] > 0))
  # backcasting static t0 rates
  create_padding_optimized <- function(base_list, padding) {
    base_item <- base_list[[1]]; base_year <- base_item[["year"]]
    years <- base_year - seq_len(padding)
    pad_list <- lapply(years, function(yr) {
      item <- base_item
      item[["year"]] <- yr
      return(item)
    })
    return(c(rev(pad_list), base_list))
  }
  first_year <- as.numeric(ffvecs[[1]][["year"]])
  padding_time <- time_numeric - 3 * max_age_fertile
  if (padding_time < first_year) {
    padding <- first_year - padding_time
    if (padding > 0) {
      mfvecs <- create_padding_optimized(mfvecs, padding)
      mmvecs <- create_padding_optimized(mmvecs, padding)
      ffvecs <- create_padding_optimized(ffvecs, padding)
      fmvecs <- create_padding_optimized(fmvecs, padding)
    }
  }
  # Pre-compute reproduction probabilities over time
  time_dep_repro_probs <- prob_ages_parents(list(mfvecs, mmvecs), list(ffvecs, fmvecs), birth_ratio, FALSE, NULL)
  female_line <- time_dep_repro_probs[[1]]; male_line <- time_dep_repro_probs[[2]]
  # Create time lookup cahe
  year_lookup <- setNames(seq_along(female_line), sapply(female_line, function(x) as.character(x[["year"]])))
  t_focal_born_index <- year_lookup[time_mother_foc_ch]
  probable_ages_of_b2 <- female_line[[t_focal_born_index]][["mother_prob"]]
  actual_ages_of_b2 <- which(probable_ages_of_b2 > 0) - 1
  # We at least know that gran is alive when she produces Focal's mother / father. Younger aunts are her offspring after these events
  gran_vec <- c(e_vector(2L, Q), e_vector(2L, Q))
  list_a_unique <- vector("list", 2)
  s1_range_len <- length(s1_range)
  time_gran_a_values <- time_numeric - s1_range
  time_gran_a_ch_values <- as.character(time_gran_a_values)
  unique_times <- unique(time_gran_a_ch_values)
  newborn_aunt_cache <- setNames(vector("list", length(unique_times)), unique_times)
  newborn_unc_cache <- setNames(vector("list", length(unique_times)), unique_times)
  for(time_val in unique_times) {
    idx <- year_lookup[time_val]
    if(!is.na(idx) && idx <= length(ffvecs)) {
      newborn_aunt_cache[[time_val]] <- fert_dists(ffvecs[[idx]][["f_vec"]], Q, birth_ratio, sex_producer = "Female", sex_offspring = "Female")
      newborn_unc_cache[[time_val]] <- fert_dists(ffvecs[[idx]][["f_vec"]], Q, birth_ratio, sex_producer = "Female", sex_offspring = "Male")
    }
  }
  repo_gran <- new.env(hash = TRUE, size = length(unique_times))
  for (time_val in unique_times) {
    idx <- year_lookup[time_val]
    if (!is.na(idx) && idx <= length(ffvecs)) {
      repo_gran[[time_val]] <- ffvecs[[idx]][["f_vec"]]
    }
  }
  # Pre-compute death probabilities for all s1_range values
  U_prob_aunt_cache <- lapply(seq_along(s1_range), function(j) {
    s1 <- s1_range[j]
    time_gran_a_ch <- time_gran_a_ch_values[j]
    U_kin_death(0, s1-1, list(mfvecs, mmvecs), time_gran_a_ch, Q)
  })
  # Process both sexes
  for(sex_idx in 1:2) {
    sex_type <- c("f", "m")[sex_idx]
    # Get probable ages based on sex
    probable_ages_of_b1 <- if(sex_type == "f") {
      female_line[[t_focal_born_index]][["mother_prob"]]
    } else {
      male_line[[t_focal_born_index]][["father_prob"]]
    }
    actual_ages_of_b1 <- which(probable_ages_of_b1 > 0) - 1
    # Create combinations
    combs_df <- expand.grid(age_b1_focal = actual_ages_of_b1, age_b2_b1 = actual_ages_of_b2, stringsAsFactors = FALSE)
    combs_df$prob_mother <- probable_ages_of_b1[combs_df$age_b1_focal + 1]
    combs_df$time_b2_b1 <- time_numeric - (y + combs_df$age_b1_focal)
    combs_df$time_b2_b1_ch <- as.character(combs_df$time_b2_b1)
    unique_times_b2 <- unique(combs_df$time_b2_b1_ch)
    time_indices_b2 <- setNames(year_lookup[unique_times_b2], unique_times_b2)
    combs_df$prob_gran <- vapply(seq_len(nrow(combs_df)), function(i) {
      time_ch <- combs_df$time_b2_b1_ch[i]
      age_b2 <- combs_df$age_b2_b1[i]
      idx <- time_indices_b2[time_ch]
      if(!is.na(idx) && idx <= length(female_line)) {
        female_line[[idx]][["mother_prob"]][age_b2 + 1]
      } else {
        0
      }
    }, numeric(1))
    n_combs <- nrow(combs_df)
    prob_products <- combs_df$prob_mother * combs_df$prob_gran
    rho_probs <- Matrix::Matrix(matrix(prob_products, nrow = 1), sparse = TRUE)
    rho_probs_mat <- Matrix::Matrix(matrix(1, nrow = 2*Q, ncol = 1), sparse = TRUE) %*% rho_probs
    dist_mat_gran <- Matrix::Matrix(matrix(0, nrow = 2*Q, ncol = n_combs), sparse = TRUE)
    dist_mat_gran[c(1, 1 + Q), ] <- 1
    b1_vals <- combs_df$age_b1_focal; b2_vals <- combs_df$age_b2_b1
    time_gran_mother_ch_vals <- combs_df$time_b2_b1_ch
    ctx <- list(y = y, s1_range = s1_range, mfvecs = mfvecs, mmvecs = mmvecs, Q = Q, birth_ratio = birth_ratio,
                time_ch_vals = time_gran_a_ch_values, repo_gran = repo_gran, U_cache = U_prob_aunt_cache,
                gran_vec = gran_vec, b2_ages = b2_vals, gcache = new.env(hash = TRUE), qcache = new.env(hash = TRUE))
    # Conditioning loop
    for(i in seq_len(n_combs)) {
      ## conditional ages of mother and grandmother in ancestral sequence
      b_2con <- b2_vals[i]; b_1con <- b1_vals[i]
      ## Given above sequence, the time period when grandmother has mother (or father if male line)
      time_gran_mother_ch_i <- time_gran_mother_ch_vals[i]
      # Possible ages grandmother at older aunt
      ages_gran_a <- b_2con + b_1con - s1_range + y
      # list of age-specific older aunts, the total of which is the convolution of indidivuals
      list_oa <- lapply(seq_along(s1_range), function(j) {
        s1 <- s1_range[j] ## age of aunt
        time_gran_oa_ch <- time_gran_a_ch_values[j] # time when gran had aunt
        age_gran_oa <- ages_gran_a[j] # age of gran at event (birth of aunt)
        U_prob_aunt <- U_prob_aunt_cache[[j]] # prob aunt survives from birth to s1
        # Cached values here
        newborn_oaunt <- newborn_aunt_cache[[time_gran_oa_ch]] # age-specific offspring pmf for aunt to female newborns, time deps
        newborn_ounc <- newborn_unc_cache[[time_gran_oa_ch]] # age-specific offspring pmf for aunt to male newborns, time deps
        if( (age_gran_oa %in% b2_vals && s1 > y + b_1con) ) { # filter to fertile gran
          older_aunt_at_birth <- newborn_oaunt[[(age_gran_oa+1)]]
          older_uncle_at_birth <- newborn_ounc[[(age_gran_oa+1)]]
          older_puncles <- c(older_aunt_at_birth, older_uncle_at_birth) ## sex-structued pmfs of newborn aunts
          pp <- U_prob_aunt %*% older_puncles ## surved to age s1
        } else {
          pp <- rep(c(c(1, rep(0, Q-1)), c(1, rep(0, Q-1)))) # no event
        }
        return(list("aunts" = pp[Q_seq], "uncles" = pp[Q_seq2]))
      })
      oaunts_over_s1 <- lapply(1:length(list_oa), function(x){list_oa[[x]][["aunts"]]})
      ouncles_over_s1 <- lapply(1:length(list_oa), function(x){list_oa[[x]][["uncles"]]})
      tot_oaunts <- convoluion_nth(length(oaunts_over_s1), oaunts_over_s1)
      tot_ouncles <- convoluion_nth(length(ouncles_over_s1), ouncles_over_s1)

      # Younger: conditional on grandmother's survival path (independent cohorts within scenario, mixed over scenarios).
      # Older aunts/uncles need no such conditioning (grandmother alive by construction), so they are independent of the younger mixture.
      res_y <- .ya_conditional(b_2con, b_1con, time_gran_mother_ch_i, ctx)
      tot_yaunts <- res_y$aunts; tot_yuncles <- res_y$uncles

      tot_auntT <- convoluion_nth(2, list(tot_oaunts, tot_yaunts))
      tot_uncT <- convoluion_nth(2, list(tot_ouncles, tot_yuncles))
      dist_mat_gran[, i] <- c(tot_auntT, tot_uncT) ## convoution of ages in s1_range gives total pmf (still conditional on b1,b2)
    }
    # Sum over the conditionals for each line of ascent (i.e., the female and male lines are deffo independent)
    matrix_result <- (rho_probs_mat * dist_mat_gran) %*% Matrix::Matrix(rep(1, ncol(dist_mat_gran)), sparse = TRUE)
    list_a_unique[[sex_idx]] <- matrix_result
  }
  pmf_f_ff <- list_a_unique[[1]][Q_seq] ## aunts born from mother's mother
  pmf_m_ff <- list_a_unique[[1]][Q_seq2] ## uncles born from mother's mother
  pmf_f_mf <- list_a_unique[[2]][Q_seq] ## aunts born from father's mother
  pmf_m_mf <- list_a_unique[[2]][Q_seq2] ## uncles born from father's mother
  # lines of ascent are independent: if we go up through mother, we have different probable outcomes than if we go through father.
  # This means the overall sex-specific pmfs can be convolved over lines of ascent
  fem_aunts <- convoluion_nth(2, list(pmf_f_ff, pmf_f_mf)) ## convolve lines of ascent --> overall females
  male_aunts <- convoluion_nth(2, list(pmf_m_ff, pmf_m_mf)) ## convolve lines of ascent
  return(c(fem_aunts, male_aunts))
}
