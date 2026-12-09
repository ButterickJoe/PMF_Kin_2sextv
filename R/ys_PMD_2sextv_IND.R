# Helper to compute conditional probabilities of mother's death age d >= b1,
# given mother is alive at age b1 at time t_foc_birth (time - y).
# Returns a list with ages `d_ages` and probabilities `probs` summing to 1.
calc_maternal_death_probs <- function(b1, max_age, mfvecs, t_foc_birth, fvec_lookup) {
  d_ages <- b1:max_age
  n_d <- length(d_ages)
  probs <- numeric(n_d)
  cum_surv <- 1.0

  for (idx in seq_len(n_d)) {
    d_val <- d_ages[idx]
    yr_ch <- as.character(t_foc_birth + (d_val - b1))
    m_entry <- fvec_lookup[[yr_ch]] # we'll pass a mortality lookup or extract below
    m_val <- m_entry$m_vec[d_val + 1L]
    if (is.na(m_val)) m_val <- 1.0
    q_val <- min(max(m_val, 0.0), 1.0)
    u_val <- 1.0 - q_val

    if (idx < n_d) {
      probs[idx] <- cum_surv * q_val
      cum_surv <- cum_surv * u_val
    } else {
      # Remaining probability mass for surviving through max_age
      probs[idx] <- cum_surv
    }
  }

  list(d_ages = d_ages, probs = probs)
}

# Mother's survival state vector at age x = b1 + y - s1 given death age d_f
# Assumes index 1 = dead/0, index 2 = alive/1 (matching c(e_vector(2L, Q), e_vector(2L, Q)))
mother_state_at_age <- function(d_f, repro_age, Q) {
  alive <- as.integer(d_f > repro_age)
  state_idx <- if (alive == 1L) 2L else 1L
  c(e_vector(state_idx, Q), e_vector(state_idx, Q))
}
#' Title Younger siblings unconditional probability of death function (updated lineage)
#'
#' @param y Scalar. Age of Focal individual
#' @param s1_range Vector. Age range of Focal's younger siblings
#' @param mfvecs List. Time-dependent list of age-specific mortality rates for females
#' @param mmvecs List. Time-dependent list of age-specific mortality rates for males
#' @param ffvecs List. Time-dependent list of age-specific fertility rates for females
#' @param fmvecs List. Time-dependent list of age-specific fertility rates for males
#' @param Q Scalar. Block length / kin-count dimension used in Q_matrix and D_kin_death
#' @param birth_ratio Scalar. Ratio of male to females born
#' @param time Character or numeric. Current time period corresponding to Focal age y
#' @param combined_sex Boolean. If TRUE combine sisters and brothers; if FALSE return stacked female/male pmf
#'
#' @return Vector of unconditional kin-death probabilities
#' @export
ys_PMD_optimised_IND <- function(y, s1_range, mfvecs, mmvecs, ffvecs, fmvecs, Q, birth_ratio, time, combined_sex = FALSE) {
  if (y <= min(s1_range)) {
    return(c(e_vector(1L, Q), e_vector(1L, Q)))
  }

  Q_seq <- seq_len(Q)
  Q_seq2 <- (Q + 1L):(2L * Q)
  Q2 <- 2L * Q
  s1_range_len <- length(s1_range)

  time_numeric <- as.numeric(time)
  time_mother_foc <- time_numeric - y
  time_mother_foc_ch <- as.character(time_mother_foc)

  # Back-pad rates if Focal was born before first available rate year
  first_year <- as.numeric(ffvecs[[1]][["year"]])
  boundary_time <- time_mother_foc
  if (boundary_time < first_year) {
    backcast_time <- first_year - boundary_time
    if (backcast_time > 0) {
      padding <- backcast_time
      create_padding_optimized <- function(base_list) {
        base_item <- base_list[[1]]
        base_year <- as.numeric(base_item[["year"]])
        pad_list <- vector("list", padding)
        years <- base_year - rev(seq_len(padding))
        for (i in seq_along(pad_list)) {
          pad_list[[i]] <- base_item
          pad_list[[i]][["year"]] <- years[i]
        }
        pad_list
      }
      mfvecs <- c(create_padding_optimized(mfvecs), mfvecs)
      mmvecs <- c(create_padding_optimized(mmvecs), mmvecs)
      ffvecs <- c(create_padding_optimized(ffvecs), ffvecs)
      fmvecs <- c(create_padding_optimized(fmvecs), fmvecs)
    }
  }

  # Lookup tables for fertility and female mortality by year
  fvec_years <- vapply(ffvecs, function(x) as.character(x[["year"]]), character(1))
  fvec_lookup <- new.env(hash = TRUE, size = length(ffvecs))
  for (i in seq_along(ffvecs)) {
    fvec_lookup[[fvec_years[i]]] <- list(index = i, f_vec = ffvecs[[i]][["f_vec"]])
  }

  mvec_years <- vapply(mfvecs, function(x) as.character(x[["year"]]), character(1))
  mf_lookup <- new.env(hash = TRUE, size = length(mfvecs))
  for (i in seq_along(mfvecs)) {
    mf_lookup[[mvec_years[i]]] <- mfvecs[[i]][["m_vec"]]
  }

  # Maternal age distribution rho_{b1} at Focal's birth
  probable_ages_result <- prob_ages_parents(
    list(mfvecs, mmvecs), list(ffvecs, fmvecs),
    birth_ratio, filter = TRUE, time = time_mother_foc_ch
  )
  probable_ages_of_mothering <- probable_ages_result[[1]][["mother_prob"]]
  actual_ages_of_mothering <- which(probable_ages_of_mothering > 0) - 1L
  n_ages <- length(actual_ages_of_mothering)
  max_mothering_age <- max(actual_ages_of_mothering)
  max_mort_age <- length(mfvecs[[1]][["m_vec"]]) - 1L

  rho_probs <- probable_ages_of_mothering[actual_ages_of_mothering + 1L]
  if (combined_sex) {
    rho_probs_mat <- matrix(rho_probs, nrow = Q, ncol = n_ages, byrow = TRUE)
    dist_mat_mum <- matrix(0, nrow = Q, ncol = n_ages)
  } else {
    rho_probs_mat <- matrix(rho_probs, nrow = Q2, ncol = n_ages, byrow = TRUE)
    dist_mat_mum <- matrix(0, nrow = Q2, ncol = n_ages)
  }

  # Times when younger siblings of age s1 were born: time - s1
  time_mother_ys_values <- time_numeric - s1_range
  time_mother_ys_ch_values <- as.character(time_mother_ys_values)

  # Mother's age when producing younger sibling of age s1: (b1 + y) - s1
  age_matrix <- outer(actual_ages_of_mothering + y, s1_range, "-")

  # Death matrices for younger siblings dying between birth (age 0) and present age s1
  d_prob_ys <- vector("list", s1_range_len)
  for (j in seq_along(s1_range)) {
    s1 <- s1_range[j]
    if (s1 > 0) {
      d_prob_ys[[j]] <- D_kin_death(0, s1 - 1L, list(mfvecs, mmvecs), time_mother_ys_ch_values[j], Q)
    } else {
      d_prob_ys[[j]] <- diag(Q2)
    }
  }

  # Precompute reproduction matrices Q_matrix(age, Q, f_vec, ...) by year and age
  Q_mother <- new.env(hash = TRUE, size = length(unique(time_mother_ys_ch_values)))
  for (time_ch in unique(time_mother_ys_ch_values)) {
    lookup_result <- fvec_lookup[[time_ch]]
    if (!is.null(lookup_result)) {
      f_vec <- lookup_result$f_vec
      Q_sis_list <- vector("list", length(actual_ages_of_mothering))
      Q_bro_list <- vector("list", length(actual_ages_of_mothering))
      for (idx in seq_along(actual_ages_of_mothering)) {
        age <- actual_ages_of_mothering[idx]
        Q_sis_list[[idx]] <- Q_matrix(age, Q, f_vec, birth_ratio, sex_producer = "Female", sex_offspring = "Female")
        Q_bro_list[[idx]] <- Q_matrix(age, Q, f_vec, birth_ratio, sex_producer = "Female", sex_offspring = "Male")
      }
      Q_mother[[time_ch]] <- list(newborn_ysis = Q_sis_list, newborn_ybro = Q_bro_list)
    }
  }

  age_to_index <- new.env(hash = TRUE, size = length(actual_ages_of_mothering))
  for (idx in seq_along(actual_ages_of_mothering)) {
    age_to_index[[as.character(actual_ages_of_mothering[idx])]] <- idx
  }

  zero_pmf <- c(e_vector(1L, Q), e_vector(1L, Q))
  valid_conditions_matrix <- outer(rep(y, n_ages), s1_range, ">") & (age_matrix %in% actual_ages_of_mothering)

  for (i in seq_len(n_ages)) {
    mum_age_foc <- actual_ages_of_mothering[i]
    age_mum_ys_vec <- age_matrix[i, ]
    valid_conditions <- valid_conditions_matrix[i, ]

    # Conditional distribution of mother's death age d_1^f given alive at age b1 at time - y
    d_ages <- mum_age_foc:max_mort_age
    d_probs <- numeric(length(d_ages))
    cum_surv <- 1.0
    for (k in seq_along(d_ages)) {
      d_val <- d_ages[k]
      yr_d <- as.character(time_mother_foc + (d_val - mum_age_foc))
      m_vec <- mf_lookup[[yr_d]]
      q_val <- if (!is.null(m_vec) && (d_val + 1L) <= length(m_vec)) {
        min(max(m_vec[d_val + 1L], 0.0), 1.0)
      } else {
        1.0
      }
      if (k < length(d_ages)) {
        d_probs[k] <- cum_surv * q_val
        cum_surv <- cum_surv * (1.0 - q_val)
      } else {
        d_probs[k] <- cum_surv
      }
    }

    # Accumulate unconditional death pmf across conditional maternal death ages d_1^f
    acc_given_b1 <- if (combined_sex) rep(0, Q) else rep(0, Q2)

    for (k in seq_along(d_ages)) {
      d_f <- d_ages[k]
      w_d <- d_probs[k]
      if (w_d <= 0) next

      sisters_list <- vector("list", s1_range_len)
      brothers_list <- vector("list", s1_range_len)

      for (j in seq_along(s1_range)) {
        age_mum_ys <- age_mum_ys_vec[j]
        time_mother_ys_ch <- time_mother_ys_ch_values[j]
        D_prob <- d_prob_ys[[j]]

        if (valid_conditions[j]) {
          fert_data <- Q_mother[[time_mother_ys_ch]]
          age_idx <- age_to_index[[as.character(age_mum_ys)]]
          if (!is.null(fert_data) && !is.null(age_idx) && age_mum_ys <= max_mothering_age) {
            Q_ys <- fert_data$newborn_ysis[[age_idx]]
            Q_yb <- fert_data$newborn_ybro[[age_idx]]
            mum_state <- mother_state_at_age(d_f, age_mum_ys, Q)
            ys_newborns <- block_diag_function(list(Q_ys, Q_yb)) %*% mum_state
            pp <- as.vector(D_prob %*% ys_newborns)
          } else {
            pp <- zero_pmf
          }
        } else {
          pp <- zero_pmf
        }

        sisters_list[[j]] <- pp[Q_seq]
        brothers_list[[j]] <- pp[Q_seq2]
      }

      tot_sis <- convoluion_nth(s1_range_len, sisters_list)
      tot_bro <- convoluion_nth(s1_range_len, brothers_list)

      pmf_d <- if (combined_sex) {
        convoluion_nth(2, list(tot_sis, tot_bro))
      } else {
        c(tot_sis, tot_bro)
      }

      acc_given_b1 <- acc_given_b1 + w_d * pmf_d
    }

    dist_mat_mum[, i] <- acc_given_b1
  }

  as.vector((dist_mat_mum * rho_probs_mat) %*% rep(1, ncol(dist_mat_mum)))
}
