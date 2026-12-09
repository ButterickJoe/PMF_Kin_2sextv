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

# ---------------------------------------- YOUNGER ----------------------------------------
#' Title Younger aunts & uncles probability mass function
#'
#' @param y Scalar. Age of Focal individual
#' @param s1_range Vector. Age range of Focal's younger aunts & uncles
#' @param mfvecs List. Time-dependent list of age-specific mortality rates for females
#' @param mmvecs List. Time-dependent list of age-specific mortality rates for males
#' @param ffvecs List. Time-dependent list of age-specific fertility rates for females
#' @param fmvecs List. Time-dependent list of age-specific fertility rates for males
#' @param Q Scalar. Maximum number of kin-type: here the maximum number of female/male younger aunts & uncles (e.g., << Q aunts)
#' @param birth_ratio Scalar. Ratio of male to females born
#' @param time Character. The time-period at present which corresponds to Focal's age (e.g., Focal could be 10 in "2020")
#' @param combined_sex Boolean. If TRUE we combine aunts & uncles; if FALSE we return both vectors.
#'
#' @return Vector: if combined = TRUE and overll pmf of the number of younger aunts & uncles; if FALSE separate pmfs for aunts & uncles
#' @export
#'
ya_PMF_optimised_IND <- function(y, s1_range, mfvecs, mmvecs, ffvecs, fmvecs, Q, birth_ratio, time) {
  Q_seq <- seq_len(Q); Q_seq2 <- (Q + 1L):(2L * Q); Q2 <- 2L * Q
  time_numeric <- as.numeric(time); time_mother_foc <- time_numeric - y; time_mother_foc_ch <- as.character(time_mother_foc)
  # Backpadding if we need to go before time-variant rates to locate grandmother
  max_age_fertile <- max(which(ffvecs[[2]][["f_vec"]] > 0));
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
  padding_time <- time_numeric - 3L * max_age_fertile
  if (padding_time < first_year) {
    padding <- first_year - padding_time
    if (padding > 0) {
      mfvecs <- create_padding_optimized(mfvecs, padding)
      mmvecs <- create_padding_optimized(mmvecs, padding)
      ffvecs <- create_padding_optimized(ffvecs, padding)
      fmvecs <- create_padding_optimized(fmvecs, padding)
    }
  }
  # Pre-compute reproduction probabilities
  time_dep_repro_probs <- prob_ages_parents(list(mfvecs, mmvecs), list(ffvecs, fmvecs), birth_ratio, FALSE, NULL)
  female_line <- time_dep_repro_probs[[1]]; male_line <- time_dep_repro_probs[[2]] ## Two lines of ascent to grandmother: by mum or dad
  # Find years of demographic events easier using this search:
  years_char <- vapply(female_line, function(x) as.character(x[["year"]]), character(1))
  year_lookup <- seq_along(female_line)
  names(year_lookup) <- years_char
  # Find the time-period of Focal's birth and the probable ages of her mother and father -- need to go to their mothers
  t_focal_born_index <- year_lookup[time_mother_foc_ch]
  probable_ages_of_b2 <- female_line[[t_focal_born_index]][["mother_prob"]]
  actual_ages_of_b2 <- which(probable_ages_of_b2 > 0) - 1L
  # We at least know that gran is alive when she produces Focal's mother / father. Younger aunts are her offspring after these events
  gran_vec <- c(e_vector(2L, Q), e_vector(2L, Q))
  # This is a list of unique aunts of lenght two: those aunts who come from mother's mother, and those from father's mother
  list_a_unique <- vector("list", 2L)
  # length of aunts possible age-range, time at which gran must have gave birth accordingly, charcater values
  s1_range_len <- length(s1_range); time_gran_ya_values <- time_numeric - s1_range; time_gran_ya_ch_values <- as.character(time_gran_ya_values)
  # all ages which gran must survive to after giving birth to Focal's mother/father
  unique_times <- unique(time_gran_ya_ch_values)
  repo_gran <- new.env(hash = TRUE, size = length(unique_times))
  for (time_val in unique_times) {
    idx <- year_lookup[time_val]
    if (!is.na(idx) && idx <= length(ffvecs)) {
      repo_gran[[time_val]] <- ffvecs[[idx]][["f_vec"]]
    }
  }
  U_prob_aunt_cache <- lapply(seq_along(s1_range), function(j) {
    s1 <- s1_range[j]
    time_gran_ya_ch <- time_gran_ya_ch_values[j]
    U_kin_death(0L, s1 , list(mfvecs, mmvecs), time_gran_ya_ch, Q)
  })
  # Process both sexes
  for (sex_idx in 1:2) {
    sex_type <- c("f", "m")[sex_idx]
    # Get probable ages of parents based on sex
    if (sex_type == "f") { probable_ages_of_b1 <- female_line[[t_focal_born_index]][["mother_prob"]] }
    else { probable_ages_of_b1 <- male_line[[t_focal_born_index]][["father_prob"]] }
    actual_ages_of_b1 <- which(probable_ages_of_b1 > 0) - 1L
    combs_df <- expand.grid(age_b1_focal = actual_ages_of_b1, age_b2_b1 = actual_ages_of_b2, stringsAsFactors = FALSE)
    combs_df$prob_mother <- probable_ages_of_b1[combs_df$age_b1_focal + 1]
    combs_df$time_b2_b1 <- time_numeric - (y + combs_df$age_b1_focal)
    combs_df$time_b2_b1_ch <- as.character(combs_df$time_b2_b1)
    # times gran has mother/father
    unique_times_b2 <- unique(combs_df$time_b2_b1_ch)
    time_indices_b2 <- setNames(year_lookup[unique_times_b2], unique_times_b2)
    # lookup times
    unique_times_b2 <- unique(combs_df$time_b2_b1_ch)
    time_indices_b2 <- year_lookup[unique_times_b2]
    names(time_indices_b2) <- unique_times_b2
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

    combs_df$prob_product <- combs_df$prob_mother * combs_df$prob_gran
    combs_df <- subset(combs_df, prob_product > 0)
    n_combs <- nrow(combs_df)
    rho_probs <- Matrix::Matrix(matrix(combs_df$prob_product, nrow = 1), sparse = TRUE)
    rho_probs_mat <- Matrix::Matrix(matrix(1, nrow = 2*Q, ncol = 1), sparse = TRUE) %*% rho_probs
    # Pre-allocate result matrix
    dist_mat_gran <- Matrix::Matrix(matrix(0, nrow = Q2, ncol = n_combs), sparse = TRUE)
    dist_mat_gran[c(1L, 1L + Q), ] <- 1
    # Extract vectors
    b1_vals <- combs_df$age_b1_focal; b2_vals <- combs_df$age_b2_b1
    time_gran_mother_ch_vals <- combs_df$time_b2_b1_ch
    ctx <- list(y = y, s1_range = s1_range, mfvecs = mfvecs, mmvecs = mmvecs, Q = Q, birth_ratio = birth_ratio,
                time_ch_vals = time_gran_ya_ch_values, repo_gran = repo_gran, U_cache = U_prob_aunt_cache,
                gran_vec = gran_vec, b2_ages = b2_vals, gcache = new.env(hash = TRUE), qcache = new.env(hash = TRUE))
    # Conditioning on ages of mother and grandmother -- the big loop
    for (i in seq_len(n_combs)) {
      b_2con <- b2_vals[i]; b_1con <- b1_vals[i]
      time_gran_mother_ch_i <- time_gran_mother_ch_vals[i]
      # Conditional on grandmother's survival path: independent cohorts within each scenario, mixed over scenarios
      res <- .ya_conditional(b_2con, b_1con, time_gran_mother_ch_i, ctx)
      tot_aunts <- res$aunts; tot_uncles <- res$uncles
      dist_mat_gran[, i] <- c(tot_aunts, tot_uncles) ## convoution of ages in s1_range gives total pmf (still conditional on b1,b2)
    }
    # Optimized final matrix operations
    matrix_result <- (dist_mat_gran * rho_probs_mat) %*% Matrix::Matrix(rep(1, ncol(dist_mat_gran)), sparse = TRUE)
    list_a_unique[[sex_idx]] <- matrix_result
  }
  # Going clockwise: aunts from mother's mother, uncles from mother's mother, aunts from father's mother, uncles from father's mother
  pmf_f_ff <- list_a_unique[[1L]][Q_seq]; pmf_m_ff <- list_a_unique[[1L]][Q_seq2]
  pmf_f_mf <- list_a_unique[[2L]][Q_seq]; pmf_m_mf <- list_a_unique[[2L]][Q_seq2]
  # Final convolutions over lines of ascent which are independent (over different age-bases and probabilities)
  fem_aunts <- convoluion_nth(2L, list(pmf_f_ff, pmf_f_mf)); male_aunts <- convoluion_nth(2L, list(pmf_m_ff, pmf_m_mf))
  return(c(fem_aunts, male_aunts))
}
