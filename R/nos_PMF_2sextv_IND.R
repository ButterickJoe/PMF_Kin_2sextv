#' Title Niblings from older siblings probability mass function (conditional-independence version)
#'
#' Nieces/nephews through older siblings of Focal (g = 2, q = 1, Eq. 28). For each older sibling
#' cohort (present age s1 > y, born at t - s1 to mother aged (b1 + y) - s1), reproduction of a
#' single sibling across chronological ages a = s1 - s2 (yielding niblings of present age s2) is
#' conditionally independent given that sibling's survival path, and J siblings in the cohort are
#' independent copies (G operator). Across independent older sibling cohorts s1, counts convolve.
#'
#' @param y Scalar. Age of Focal individual
#' @param s2_range Vector. Age range of Focal's older niblings
#' @param mfvecs,mmvecs,ffvecs,fmvecs Time-dependent lists of mortality/fertility rates (female/male)
#' @param Q Scalar. Maximum kin number per sex
#' @param birth_ratio Scalar. Ratio of male to females born
#' @param time Character. Period at which Focal is age y
#'
#' @return Matrix (2Q x 1): pmf of number of nieces (first Q) and nephews (last Q)
#' @export
nos_PMF_optimised_IND <- function(y, s2_range, mfvecs, mmvecs, ffvecs, fmvecs, Q, birth_ratio, time) {
  Q_seq <- seq_len(Q)
  Q_seq2 <- (Q + 1L):(2L * Q)
  Q2 <- 2L * Q
  time_numeric <- as.numeric(time)
  time_mother_foc_ch <- as.character(time_numeric - y)
  # Candidate older sibling ages s1 > y
  max_mum_age <- if (n_ages > 0L) { max(ages_mum) } else { 0L }
  s1_cands <- seq.int(from = as.integer(y) + 1L, to = as.integer(max_mum_age + y))
  s1_cands <- s1_cands[s1_cands > y]
  max_s1 <- if (length(s1_cands) > 0L) { max(s1_cands) } else { as.integer(y) + 1L }

  # Backcast demographic schedules if earliest older-sibling birth year precedes data
  create_padding_optimized <- function(base_list, padding) {
    base_item <- base_list[[1]]
    base_year <- base_item[["year"]]
    years <- base_year - seq_len(padding)
    pad_list <- lapply(years, function(yr) {
      item <- base_item
      item[["year"]] <- yr
      item
    })
    c(rev(pad_list), base_list)
  }

  first_year <- as.numeric(ffvecs[[1]][["year"]])
  boundary_time <- time_numeric - max_s1
  if (boundary_time < first_year) {
    padding <- as.integer(first_year - boundary_time)
    if (padding > 0L) {
      mfvecs <- create_padding_optimized(mfvecs, padding)
      mmvecs <- create_padding_optimized(mmvecs, padding)
      ffvecs <- create_padding_optimized(ffvecs, padding)
      fmvecs <- create_padding_optimized(fmvecs, padding)
    }
  }

  # Fertility look-ups (female / male)
  fvec_lookup <- new.env(hash = TRUE, parent = emptyenv())
  for (i in seq_along(ffvecs)) {fvec_lookup[[as.character(ffvecs[[i]][["year"]])]] <- ffvecs[[i]][["f_vec"]]}
  mvec_lookup <- new.env(hash = TRUE, parent = emptyenv())
  for (i in seq_along(fmvecs)) {mvec_lookup[[as.character(fmvecs[[i]][["year"]])]] <- fmvecs[[i]][["f_vec"]]}
  # parental age weights after any backcasting
  pa <- prob_ages_parents(list(mfvecs, mmvecs),
                          list(ffvecs, fmvecs),
                          birth_ratio,
                          filter = TRUE,
                          time = time_mother_foc_ch)
  prob_mum <- pa[[1]][["mother_prob"]]; ages_mum <- which(prob_mum > 0) - 1L; n_ages <- length(ages_mum)
  prob_dad <- pa[[2]][["father_prob"]]; ages_dad <- which(prob_dad > 0) - 1L

  rho_probs <- prob_mum[ages_mum + 1L]; rho_probs_mat <- matrix(rho_probs, nrow = Q2, ncol = n_ages, byrow = TRUE)
  dist_mat_mum <- Matrix::Matrix(0, nrow = Q2, ncol = n_ages, sparse = TRUE)
  dist_mat_mum[1L, ] <- 1; dist_mat_mum[1L + Q, ] <- 1
  delta0 <- c(1, rep(0, Q - 1L)); e2 <- e_vector(2L, Q)
  mother_vec <- c(e_vector(2L, Q), e_vector(2L, Q))
  conv2 <- function(a, b) { as.numeric(convoluion_nth(2L, list(a, b))) }
  # Mixture over prefix scenarios: sum_m p_m * (conv of first m pmfs) in chronological order
  mix_prefix <- function(p_m, pmfs) {
    cum <- delta0; tot <- p_m[1L] * cum
    for (m in seq_along(pmfs)) {
      cum <- conv2(cum, pmfs[[m]]); tot <- tot + p_m[m + 1L] * cum
    }
    tot
  }
  prefix_weights <- function(S_chron) {
    S_ord <- cummin(pmin(1, S_chron)); S_full <- c(1, S_ord, 0)
    M <- length(S_chron); S_full[seq_len(M + 1L)] - S_full[2L:(M + 2L)]
  }
  # Nibling survival blocks to age s2 (female / male), one per s2 in s2_range
  u_nibs <- lapply(seq_along(s2_range), function(j) {
    U <- as.matrix(U_kin_death(0L, s2_range[j] - 1L,list(mfvecs, mmvecs),as.character(time_numeric - s2_range[j]),Q))
    list(Female = U[Q_seq, Q_seq], Male = U[Q_seq2, Q_seq2])
  })
  # Q matrices: producer sex, offspring sex, age, time
  Q_cache <- new.env(hash = TRUE, parent = emptyenv())
  get_Qmat <- function(sex_p, sex_o, age, time_ch) {
    fert_ages <- if (sex_p == "Female") { ages_mum } else { ages_dad }
    if (age < 0 || !(age %in% fert_ages)) { return(NULL) }
    f_vec <- if (sex_p == "Female") { fvec_lookup[[time_ch]] } else { mvec_lookup[[time_ch]] }
    if (is.null(f_vec)) { return(NULL) }
    key <- paste(sex_p, sex_o, age, time_ch, sep = "_")
    out <- Q_cache[[key]]
    if (is.null(out)) {
      out <- Q_matrix(age, Q, f_vec, birth_ratio, sex_producer = sex_p, sex_offspring = sex_o)
      Q_cache[[key]] <- out
    }
    out
  }
  # Newborn sibling pmfs for a female mother at age mum_age_os and birth year time_ch
  sib_birth_cache <- new.env(hash = TRUE, parent = emptyenv())
  get_sib_birth_pmfs <- function(mum_age_os, time_ch) {
    f_vec <- fvec_lookup[[time_ch]]
    if (is.null(f_vec) || mum_age_os < 0 || mum_age_os >= length(f_vec)) return(NULL)
    key <- paste(mum_age_os, time_ch, sep = "_")
    out <- sib_birth_cache[[key]]
    if (is.null(out)) {
      n_f <- fert_dists(f_vec, Q, birth_ratio, sex_producer = "Female", sex_offspring = "Female")[[1L + mum_age_os]]
      n_m <- fert_dists(f_vec, Q, birth_ratio, sex_producer = "Female", sex_offspring = "Male")[[1L + mum_age_os]]
      out <- list(Female = as.numeric(n_f), Male = as.numeric(n_m))
      sib_birth_cache[[key]] <- out
    }
    out
  }
  # Sibling survival from birth (time t - s1) to reproductive age a
  surv_cache <- new.env(hash = TRUE, parent = emptyenv())
  sib_alive_prob <- function(sex_p, s1, a) {
    if (a <= 0) return(1)
    key <- paste(sex_p, s1, a, sep = "_")
    out <- surv_cache[[key]]
    if (is.null(out)) {
      v <- U_kin_death(0L, a - 1L, list(mfvecs, mmvecs), as.character(time_numeric - s1), Q) %*% mother_vec
      out <- as.numeric(v[if (sex_p == "Female") 2L else Q + 2L])
      surv_cache[[key]] <- out
    }
    out
  }
  # G matrix for an older sibling cohort born s1 years ago (sex_p) -> niblings of sex_o (aged in s2_range)
  G_cache <- new.env(hash = TRUE, parent = emptyenv())
  get_G <- function(s1, sex_p, sex_o) {
    key <- paste(s1, sex_p, sex_o, sep = "_"); G <- G_cache[[key]]
    if (!is.null(G)) return(G)

    a_all <- s1 - s2_range
    valid_j <- which(a_all >= 0)
    chron <- valid_j[order(a_all[valid_j])] # reproduce at youngest age first

    pmfs <- list()
    S <- numeric(0)
    for (j in chron) {
      Qm <- get_Qmat(sex_p, sex_o, a_all[j], as.character(time_numeric - s2_range[j]))
      if (is.null(Qm)) next
      base <- as.numeric(Qm %*% e2) # one reproducing sibling -> newborn niblings pmf
      pmfs[[length(pmfs) + 1L]] <- as.numeric(u_nibs[[j]][[sex_o]] %*% base) # niblings surviving to s2
      S <- c(S, sib_alive_prob(sex_p, s1, a_all[j])) # sibling alive at reproductive age a
    }

    phi <- if (length(pmfs) == 0L) delta0 else mix_prefix(prefix_weights(S), pmfs)
    G <- matrix(0, Q, Q)
    pw <- delta0
    G[, 1L] <- pw
    for (j in 2:Q) {
      pw <- conv2(pw, phi)
      G[, j] <- pw
    }
    G_cache[[key]] <- G
    G
  }

  # Main loop over maternal ages b1 when Focal is born
  for (i in seq_len(n_ages)) {
    mum_age_foc <- ages_mum[i]
    # Mother's age when older sibling aged s1 was born: b_os = (b1 + y) - s1
    b_os_vec <- mum_age_foc + y - s1_cands
    ok <- which((s1_cands > y) & (b_os_vec %in% ages_mum))

    if (length(ok) == 0L) {
      dist_mat_mum[, i] <- c(delta0, delta0)
      next
    }

    s1_i <- s1_cands[ok]
    b_os_i <- b_os_vec[ok]

    niece_cohorts <- list()
    neph_cohorts <- list()

    for (k in seq_along(ok)) {
      t_sib_birth_ch <- as.character(time_numeric - s1_i[k])
      sib_pmfs <- get_sib_birth_pmfs(b_os_i[k], t_sib_birth_ch)
      if (is.null(sib_pmfs)) next

      # Survival of older sibling cohort from birth (t - s1) to present (time t)
      U_curr <- as.matrix(U_kin_death(0L, s1_i[k] - 1L, list(mfvecs, mmvecs), t_sib_birth_ch, Q))
      c_f <- as.numeric(U_curr[Q_seq, Q_seq] %*% sib_pmfs$Female)
      c_m <- as.numeric(U_curr[Q_seq2, Q_seq2] %*% sib_pmfs$Male)

      niece_cohorts[[length(niece_cohorts) + 1L]] <- conv2(
        as.numeric(get_G(s1_i[k], "Female", "Female") %*% c_f),
        as.numeric(get_G(s1_i[k], "Male", "Female") %*% c_m)
      )
      neph_cohorts[[length(neph_cohorts) + 1L]] <- conv2(
        as.numeric(get_G(s1_i[k], "Female", "Male") %*% c_f),
        as.numeric(get_G(s1_i[k], "Male", "Male") %*% c_m)
      )
    }

    tot_niece <- if (length(niece_cohorts) == 0L) delta0 else as.numeric(convoluion_nth(length(niece_cohorts), niece_cohorts))
    tot_neph  <- if (length(neph_cohorts) == 0L) delta0 else as.numeric(convoluion_nth(length(neph_cohorts), neph_cohorts))
    dist_mat_mum[, i] <- c(tot_niece, tot_neph)
  }

  (dist_mat_mum * rho_probs_mat) %*% rep(1, ncol(dist_mat_mum))
}
