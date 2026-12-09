#' Title Niblings from younger siblings probability mass function (conditional-independence version)
#'
#' Nieces/nephews through younger siblings of Focal (g = 2, q = 1). Reproduction at different ages is
#' conditionally independent given survival paths, at two levels:
#'  (i)  Focal's mother: given she is alive for exactly the first m sibling births (her death age),
#'       the sibling cohorts are independent;
#'  (ii) each younger sibling: given the sibling's death age, her/his niblings born at different ages s2
#'       are independent (Eq 19 of the paper). J siblings of a cohort are independent copies (G operator).
#'
#' @param y Scalar. Age of Focal individual
#' @param s2_range Vector. Age range of Focal's younger niblings
#' @param mfvecs,mmvecs,ffvecs,fmvecs Time-dependent lists of mortality/fertility rates (female/male)
#' @param Q Scalar. Maximum kin number per sex
#' @param birth_ratio Scalar. Ratio of male to females born
#' @param time Character. Period at which Focal is age y
#'
#' @return Matrix (2Q x 1): pmf of number of nieces (first Q) and nephews (last Q)
#' @export
nys_PMF_optimised_IND <- function(y, s2_range, mfvecs, mmvecs, ffvecs, fmvecs, Q, birth_ratio, time) {
  Q_seq <- seq_len(Q); Q_seq2 <- (Q + 1L):(2L * Q); Q2 <- 2L * Q
  time_numeric <- as.numeric(time)
  time_mother_foc_ch <- as.character(time_numeric - y)

  max_fertile_range <- length(which(prob_ages_parents(list(mfvecs, mmvecs), list(ffvecs, fmvecs), birth_ratio,
                                                      filter = TRUE, time = time_mother_foc_ch)[[1]][["mother_prob"]] > 0))
  create_padding_optimized <- function(base_list, padding) {
    base_item <- base_list[[1]]; base_year <- base_item[["year"]]
    years <- base_year - seq_len(padding)
    pad_list <- lapply(years, function(yr) { item <- base_item; item[["year"]] <- yr; item })
    c(rev(pad_list), base_list)
  }
  first_year <- as.numeric(ffvecs[[1]][["year"]])
  boundary_time <- time_numeric - (y + max_fertile_range)
  if (boundary_time < first_year) {
    padding <- first_year - boundary_time
    if (padding > 0) {
      mfvecs <- create_padding_optimized(mfvecs, padding); mmvecs <- create_padding_optimized(mmvecs, padding)
      ffvecs <- create_padding_optimized(ffvecs, padding); fmvecs <- create_padding_optimized(fmvecs, padding)
    }
  }
  # Fertility look-ups (female / male)
  fvec_lookup <- new.env(hash = TRUE)
  for (i in seq_along(ffvecs)) fvec_lookup[[as.character(ffvecs[[i]][["year"]])]] <- ffvecs[[i]][["f_vec"]]
  mvec_lookup <- new.env(hash = TRUE)
  for (i in seq_along(fmvecs)) mvec_lookup[[as.character(fmvecs[[i]][["year"]])]] <- fmvecs[[i]][["f_vec"]]

  # Parental ages
  pa <- prob_ages_parents(list(mfvecs, mmvecs), list(ffvecs, fmvecs), birth_ratio, filter = TRUE, time = time_mother_foc_ch)
  prob_mum <- pa[[1]][["mother_prob"]]
  ages_mum <- which(prob_mum > 0) - 1L; n_ages <- length(ages_mum)
  prob_dad <- pa[[2]][["father_prob"]]
  ages_dad <- which(prob_dad > 0) - 1L
  rho_probs <- prob_mum[ages_mum + 1L]
  rho_probs_mat <- matrix(rho_probs, nrow = Q2, ncol = n_ages, byrow = TRUE)
  dist_mat_mum <- Matrix::Matrix(0, nrow = Q2, ncol = n_ages, sparse = TRUE)
  dist_mat_mum[1L, ] <- 1; dist_mat_mum[1L + Q, ] <- 1

  delta0 <- c(1, rep(0, Q - 1L)); e2 <- e_vector(2L, Q)
  mother_vec <- c(e_vector(2L, Q), e_vector(2L, Q))
  conv2 <- function(a, b) as.numeric(convoluion_nth(2, list(a, b)))
  # mixture over prefix scenarios: sum_m p_m * (conv of first m pmfs)   (pmfs in chronological order)
  mix_prefix <- function(p_m, pmfs) {
    cum <- delta0; tot <- p_m[1L] * cum
    for (m in seq_along(pmfs)) { cum <- conv2(cum, pmfs[[m]]); tot <- tot + p_m[m + 1L] * cum }
    tot
  }
  prefix_weights <- function(S_chron) {           # S_chron: P(alive) at each successive event
    S_ord <- cummin(pmin(1, S_chron)); S_full <- c(1, S_ord, 0); M <- length(S_chron)
    S_full[seq_len(M + 1L)] - S_full[2L:(M + 2L)]
  }

  # Niece survival blocks to age s2 (female / male), one per s2
  u_nys <- lapply(seq_along(s2_range), function(j) {
    U <- as.matrix(U_kin_death(0L, s2_range[j] - 1L, list(mfvecs, mmvecs), as.character(time_numeric - s2_range[j]), Q))
    list(Female = U[Q_seq, Q_seq], Male = U[Q_seq2, Q_seq2])
  })

  # Memoised Q matrices: producer sex, offspring sex, age, time
  Q_cache <- new.env(hash = TRUE)
  get_Qmat <- function(sex_p, sex_o, age, time_ch) {
    fert_ages <- if (sex_p == "Female") ages_mum else ages_dad
    if (age < 0 || !(age %in% fert_ages)) return(NULL)
    f_vec <- if (sex_p == "Female") fvec_lookup[[time_ch]] else mvec_lookup[[time_ch]]
    if (is.null(f_vec)) return(NULL)
    key <- paste(sex_p, sex_o, age, time_ch, sep = "_")
    out <- Q_cache[[key]]
    if (is.null(out)) { out <- Q_matrix(age, Q, f_vec, birth_ratio, sex_producer = sex_p, sex_offspring = sex_o); Q_cache[[key]] <- out }
    out
  }
  # Sibling survival (single sibling, born at time t - s1) to reproductive age a
  surv_cache <- new.env(hash = TRUE)
  sib_alive_prob <- function(sex_p, s1, a) {
    key <- paste(sex_p, s1, a, sep = "_")
    out <- surv_cache[[key]]
    if (is.null(out)) {
      v <- U_kin_death(0L, a - 1L, list(mfvecs, mmvecs), as.character(time_numeric - s1), Q) %*% mother_vec
      out <- as.numeric(v[if (sex_p == "Female") 2L else Q + 2L]); surv_cache[[key]] <- out
    }
    out
  }

  # G matrix for a sibling cohort born s1 years ago (sex_p) -> niblings of sex_o (aged within s2_range)
  # column j+1 = (phi)^{*j}, with phi = d-mixture of convolutions over s2 (conditionally independent given sibling's death age)
  G_cache <- new.env(hash = TRUE)
  get_G <- function(s1, sex_p, sex_o) {
    key <- paste(s1, sex_p, sex_o, sep = "_")
    G <- G_cache[[key]]
    if (!is.null(G)) return(G)
    a_all <- s1 - s2_range
    chron <- order(a_all)                                  # reproduce at youngest age first
    pmfs <- list(); S <- numeric(0)
    for (j in chron) {
      Qm <- get_Qmat(sex_p, sex_o, a_all[j], as.character(time_numeric - s2_range[j]))
      if (is.null(Qm)) next
      base <- as.numeric(Qm %*% e2)                         # one reproducing sibling -> newborn niblings pmf
      pmfs[[length(pmfs) + 1L]] <- as.numeric(u_nys[[j]][[sex_o]] %*% base)  # niblings survive to s2
      S <- c(S, sib_alive_prob(sex_p, s1, a_all[j]))        # sibling alive at that reproductive age
    }
    phi <- if (length(pmfs) == 0L) delta0 else mix_prefix(prefix_weights(S), pmfs)
    G <- matrix(0, Q, Q); pw <- delta0; G[, 1L] <- pw
    for (j in 2:Q) { pw <- conv2(pw, phi); G[, j] <- pw }
    G_cache[[key]] <- G
    G
  }

  # Candidate sibling ages (as in original: reproductive age + s2), strictly younger than Focal; chronological order
  s1_cands <- sort(unique(as.vector(outer(ages_mum, s2_range, "+"))), decreasing = TRUE)
  s1_cands <- s1_cands[s1_cands < y & s1_cands >= 0]
  mother_pmf_cache <- new.env(hash = TRUE)

  for (i in seq_len(n_ages)) {
    mum_age_foc <- ages_mum[i]
    b_vec <- mum_age_foc + y - s1_cands                       # mother's age at each sibling birth
    ok <- which(b_vec %in% ages_mum)
    if (length(ok) == 0L) { dist_mat_mum[, i] <- c(delta0, delta0); next }
    s1_i <- s1_cands[ok]; b_i <- b_vec[ok]

    S_mum <- numeric(length(ok)); coh_f <- vector("list", length(ok)); coh_m <- vector("list", length(ok))
    keep <- logical(length(ok))
    for (k in seq_along(ok)) {
      ck <- paste(mum_age_foc, b_i[k], time_mother_foc_ch, sep = "_")
      v <- mother_pmf_cache[[ck]]
      if (is.null(v)) {
        v <- U_kin_death(mum_age_foc, b_i[k] - 1L, list(mfvecs, mmvecs), time_mother_foc_ch, Q) %*% mother_vec
        mother_pmf_cache[[ck]] <- v
      }
      S_mum[k] <- as.numeric(v[2L])                           # P(mother alive at sibling birth)
      Qs <- get_Qmat("Female", "Female", b_i[k], as.character(time_numeric - s1_i[k]))
      Qb <- get_Qmat("Female", "Male",   b_i[k], as.character(time_numeric - s1_i[k]))
      if (is.null(Qs) || is.null(Qb)) next
      keep[k] <- TRUE
      c_f <- as.numeric(Qs %*% e2); c_m <- as.numeric(Qb %*% e2) # sibling-cohort size pmfs GIVEN mother alive
      # Niblings from this cohort: G applied to cohort sizes, sisters and brothers independent given mother alive
      coh_f[[k]] <- list(Female = conv2(as.numeric(get_G(s1_i[k], "Female", "Female") %*% c_f),
                                        as.numeric(get_G(s1_i[k], "Male",   "Female") %*% c_m)),
                         Male   = conv2(as.numeric(get_G(s1_i[k], "Female", "Male") %*% c_f),
                                        as.numeric(get_G(s1_i[k], "Male",   "Male") %*% c_m)))
    }
    idx <- which(keep)
    if (length(idx) == 0L) { dist_mat_mum[, i] <- c(delta0, delta0); next }
    p_m <- prefix_weights(S_mum[idx])                         # mother alive for exactly first m births
    tot_niece <- mix_prefix(p_m, lapply(idx, function(k) coh_f[[k]]$Female))
    tot_neph  <- mix_prefix(p_m, lapply(idx, function(k) coh_f[[k]]$Male))
    dist_mat_mum[, i] <- c(tot_niece, tot_neph)
  }
  (dist_mat_mum * rho_probs_mat) %*% rep(1, ncol(dist_mat_mum))
}
