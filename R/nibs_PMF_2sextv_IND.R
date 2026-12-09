#' Title Combined niblings probability mass function (conditional-independence version)
#'
#' Computes the combined PMF of nieces (first Q) and nephews (last Q) of present ages in
#' `s2_range` arising from both younger siblings (s1 < y) and older siblings (s1 > y) of Focal,
#' conditioning on maternal age at Focal's birth and applying conditional-independence survival
#' mixtures (`mix_prefix` / `prefix_weights`) and cohort replication (`G` operator).
#'
#' @param y Scalar. Age of Focal individual
#' @param s2_range Vector. Age range of Focal's niblings (combined younger and older)
#' @param mfvecs,mmvecs,ffvecs,fmvecs Time-dependent lists of mortality/fertility rates (female/male)
#' @param Q Scalar. Maximum kin number per sex
#' @param birth_ratio Scalar. Ratio of male to females born
#' @param time Character. Period at which Focal is age y
#'
#' @return Matrix (2Q x 1): overall PMF of nieces (first Q) and nephews (last Q)
#' @export
nibs_PMF_optimised_IND <- function(y, s2_range, mfvecs, mmvecs, ffvecs, fmvecs, Q, birth_ratio, time) {
  Q_seq <- seq_len(Q)
  Q_seq2 <- (Q + 1L):(2L * Q)
  Q2 <- 2L * Q
  s2_range <- sort(unique(as.integer(s2_range)))
  time_numeric <- as.numeric(time)
  time_mother_foc_ch <- as.character(time_numeric - y)

  # Initial parental age check to determine backcasting horizon
  pa_init <- prob_ages_parents(
    list(mfvecs, mmvecs),
    list(ffvecs, fmvecs),
    birth_ratio,
    filter = TRUE,
    time = time_mother_foc_ch
  )
  ages_mum_init <- which(pa_init[[1]][["mother_prob"]] > 0) - 1L
  max_fertile_range <- length(ages_mum_init)
  max_mum_age_init <- if (length(ages_mum_init) > 0L) max(ages_mum_init) else 0L
  max_os_age <- as.integer(y) + as.integer(max_mum_age_init)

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
  boundary_time <- min(
    time_numeric - (y + max_fertile_range),
    time_numeric - max_os_age
  )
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
  for (i in seq_along(ffvecs)) {
    fvec_lookup[[as.character(ffvecs[[i]][["year"]])]] <- ffvecs[[i]][["f_vec"]]
  }
  mvec_lookup <- new.env(hash = TRUE, parent = emptyenv())
  for (i in seq_along(fmvecs)) {
    mvec_lookup[[as.character(fmvecs[[i]][["year"]])]] <- fmvecs[[i]][["f_vec"]]
  }

  # Parental ages after backcasting
  pa <- prob_ages_parents(
    list(mfvecs, mmvecs),
    list(ffvecs, fmvecs),
    birth_ratio,
    filter = TRUE,
    time = time_mother_foc_ch
  )
  prob_mum <- pa[[1]][["mother_prob"]]
  ages_mum <- which(prob_mum > 0) - 1L
  n_ages <- length(ages_mum)
  prob_dad <- pa[[2]][["father_prob"]]
  ages_dad <- which(prob_dad > 0) - 1L

  rho_probs <- prob_mum[ages_mum + 1L]
  rho_probs_mat <- matrix(rho_probs, nrow = Q2, ncol = n_ages, byrow = TRUE)
  dist_mat_mum <- Matrix::Matrix(0, nrow = Q2, ncol = n_ages, sparse = TRUE)
  dist_mat_mum[1L, ] <- 1
  dist_mat_mum[1L + Q, ] <- 1

  delta0 <- c(1, rep(0, Q - 1L))
  e2 <- e_vector(2L, Q)
  mother_vec <- c(e_vector(2L, Q), e_vector(2L, Q))
  conv2 <- function(a, b) as.numeric(convoluion_nth(2L, list(a, b)))

  # Mixture over prefix scenarios: sum_m p_m * (conv of first m pmfs) in chronological order
  mix_prefix <- function(p_m, pmfs) {
    cum <- delta0
    tot <- p_m[1L] * cum
    for (m in seq_along(pmfs)) {
      cum <- conv2(cum, pmfs[[m]])
      tot <- tot + p_m[m + 1L] * cum
    }
    tot
  }

  prefix_weights <- function(S_chron) {
    S_ord <- cummin(pmin(1, S_chron))
    S_full <- c(1, S_ord, 0)
    M <- length(S_chron)
    S_full[seq_len(M + 1L)] - S_full[2L:(M + 2L)]
  }

  # Nibling survival blocks to age s2 (female / male), one per s2 in s2_range
  u_nibs <- lapply(seq_along(s2_range), function(j) {
    U <- as.matrix(U_kin_death(
      0L,
      max(0L, s2_range[j] - 1L),
      list(mfvecs, mmvecs),
      as.character(time_numeric - s2_range[j]),
      Q
    ))
    list(Female = U[Q_seq, Q_seq], Male = U[Q_seq2, Q_seq2])
  })

  # Memoised Q matrices: producer sex, offspring sex, age, time
  Q_cache <- new.env(hash = TRUE, parent = emptyenv())
  get_Qmat <- function(sex_p, sex_o, age, time_ch) {
    fert_ages <- if (sex_p == "Female") ages_mum else ages_dad
    if (age < 0 || !(age %in% fert_ages)) return(NULL)
    f_vec <- if (sex_p == "Female") fvec_lookup[[time_ch]] else mvec_lookup[[time_ch]]
    if (is.null(f_vec)) return(NULL)
    key <- paste(sex_p, sex_o, age, time_ch, sep = "_")
    out <- Q_cache[[key]]
    if (is.null(out)) {
      out <- Q_matrix(age, Q, f_vec, birth_ratio, sex_producer = sex_p, sex_offspring = sex_o)
      Q_cache[[key]] <- out
    }
    out
  }

  # Memoised newborn sibling pmfs for a female mother at age mum_age_os and birth year time_ch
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

  # Memoised sibling survival from birth (time t - s1) to reproductive age a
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

  # G matrix for a sibling cohort born s1 years ago (sex_p) -> niblings of sex_o (aged in s2_range)
  G_cache <- new.env(hash = TRUE, parent = emptyenv())
  get_G <- function(s1, sex_p, sex_o) {
    key <- paste(s1, sex_p, sex_o, sep = "_")
    G <- G_cache[[key]]
    if (!is.null(G)) return(G)

    a_all <- s1 - s2_range
    valid_j <- which(a_all >= 0)
    chron <- valid_j[order(a_all[valid_j])]

    pmfs <- list()
    S <- numeric(0)
    for (j in chron) {
      Qm <- get_Qmat(sex_p, sex_o, a_all[j], as.character(time_numeric - s2_range[j]))
      if (is.null(Qm)) next
      base <- as.numeric(Qm %*% e2)
      pmfs[[length(pmfs) + 1L]] <- as.numeric(u_nibs[[j]][[sex_o]] %*% base)
      S <- c(S, sib_alive_prob(sex_p, s1, a_all[j]))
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

  # Candidate sibling ages across younger (s1 < y) and older (s1 > y) cohorts
  s1_ys_cands <- sort(unique(as.vector(outer(ages_mum, s2_range, "+"))), decreasing = TRUE)
  s1_ys_cands <- s1_ys_cands[s1_ys_cands < y & s1_ys_cands >= 0]

  max_mum_age <- if (n_ages > 0L) max(ages_mum) else 0L
  s1_os_cands <- seq.int(from = as.integer(y) + 1L, to = as.integer(max_mum_age + y))
  s1_os_cands <- s1_os_cands[s1_os_cands > y]

  mother_pmf_cache <- new.env(hash = TRUE, parent = emptyenv())

  for (i in seq_len(n_ages)) {
    mum_age_foc <- ages_mum[i]

    # --- A. Younger siblings (s1 < y) ---
    b_ys_vec <- mum_age_foc + y - s1_ys_cands
    ok_ys <- which(b_ys_vec %in% ages_mum)
    if (length(ok_ys) == 0L) {
      tot_niece_ys <- delta0
      tot_neph_ys  <- delta0
    } else {
      s1_y <- s1_ys_cands[ok_ys]
      b_y  <- b_ys_vec[ok_ys]

      S_mum <- numeric(length(ok_ys))
      coh_ys_f <- vector("list", length(ok_ys))
      coh_ys_m <- vector("list", length(ok_ys))
      keep_ys <- logical(length(ok_ys))

      for (k in seq_along(ok_ys)) {
        ck <- paste(mum_age_foc, b_y[k], time_mother_foc_ch, sep = "_")
        v <- mother_pmf_cache[[ck]]
        if (is.null(v)) {
          v <- U_kin_death(mum_age_foc, b_y[k] - 1L, list(mfvecs, mmvecs), time_mother_foc_ch, Q) %*% mother_vec
          mother_pmf_cache[[ck]] <- v
        }
        S_mum[k] <- as.numeric(v[2L])

        Qs <- get_Qmat("Female", "Female", b_y[k], as.character(time_numeric - s1_y[k]))
        Qb <- get_Qmat("Female", "Male",   b_y[k], as.character(time_numeric - s1_y[k]))
        if (is.null(Qs) || is.null(Qb)) next
        keep_ys[k] <- TRUE

        c_f <- as.numeric(Qs %*% e2)
        c_m <- as.numeric(Qb %*% e2)

        coh_ys_f[[k]] <- conv2(
          as.numeric(get_G(s1_y[k], "Female", "Female") %*% c_f),
          as.numeric(get_G(s1_y[k], "Male",   "Female") %*% c_m)
        )
        coh_ys_m[[k]] <- conv2(
          as.numeric(get_G(s1_y[k], "Female", "Male") %*% c_f),
          as.numeric(get_G(s1_y[k], "Male",   "Male") %*% c_m)
        )
      }

      idx_ys <- which(keep_ys)
      if (length(idx_ys) == 0L) {
        tot_niece_ys <- delta0
        tot_neph_ys  <- delta0
      } else {
        p_m <- prefix_weights(S_mum[idx_ys])
        tot_niece_ys <- mix_prefix(p_m, lapply(idx_ys, function(k) coh_ys_f[[k]]))
        tot_neph_ys  <- mix_prefix(p_m, lapply(idx_ys, function(k) coh_ys_m[[k]]))
      }
    }

    # --- B. Older siblings (s1 > y) ---
    b_os_vec <- mum_age_foc + y - s1_os_cands
    ok_os <- which((s1_os_cands > y) & (b_os_vec %in% ages_mum))
    if (length(ok_os) == 0L) {
      tot_niece_os <- delta0
      tot_neph_os  <- delta0
    } else {
      s1_o <- s1_os_cands[ok_os]
      b_o  <- b_os_vec[ok_os]

      niece_os_cohorts <- list()
      neph_os_cohorts  <- list()

      for (k in seq_along(ok_os)) {
        t_sib_birth_ch <- as.character(time_numeric - s1_o[k])
        sib_pmfs <- get_sib_birth_pmfs(b_o[k], t_sib_birth_ch)
        if (is.null(sib_pmfs)) next

        U_curr <- as.matrix(U_kin_death(0L, s1_o[k] - 1L, list(mfvecs, mmvecs), t_sib_birth_ch, Q))
        c_f <- as.numeric(U_curr[Q_seq, Q_seq] %*% sib_pmfs$Female)
        c_m <- as.numeric(U_curr[Q_seq2, Q_seq2] %*% sib_pmfs$Male)

        niece_os_cohorts[[length(niece_os_cohorts) + 1L]] <- conv2(
          as.numeric(get_G(s1_o[k], "Female", "Female") %*% c_f),
          as.numeric(get_G(s1_o[k], "Male",   "Female") %*% c_m)
        )
        neph_os_cohorts[[length(neph_os_cohorts) + 1L]] <- conv2(
          as.numeric(get_G(s1_o[k], "Female", "Male") %*% c_f),
          as.numeric(get_G(s1_o[k], "Male",   "Male") %*% c_m)
        )
      }

      tot_niece_os <- if (length(niece_os_cohorts) == 0L) delta0 else as.numeric(convoluion_nth(length(niece_os_cohorts), niece_os_cohorts))
      tot_neph_os  <- if (length(neph_os_cohorts)  == 0L) delta0 else as.numeric(convoluion_nth(length(neph_os_cohorts),  neph_os_cohorts))
    }

    # Combine younger and older sibling niblings given maternal age mum_age_foc
    dist_mat_mum[, i] <- c(
      conv2(tot_niece_ys, tot_niece_os),
      conv2(tot_neph_ys,  tot_neph_os)
    )
  }

  (dist_mat_mum * rho_probs_mat) %*% rep(1, ncol(dist_mat_mum))
}
