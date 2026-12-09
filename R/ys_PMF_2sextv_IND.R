#' Title Younger siblings probability mass function
#'
#' @param y Scalar. Age of Focal individual
#' @param s1_range Vector. Age range of Focal's younger siblings
#' @param mfvecs List. Time-dependent list of age-specific mortality rates for females
#' @param mmvecs List. Time-dependent list of age-specific mortality rates for males
#' @param ffvecs List. Time-dependent list of age-specific fertility rates for females
#' @param fmvecs List. Time-dependent list of age-specific fertility rates for males
#' @param Q Scalar. Maximum number of kin-type: here the maximum number of female/male younger siblings (e.g., << Q brothers)
#' @param birth_ratio Scalar. Ratio of male to females born
#' @param time Character. The time-period at present which corresponds to Focal's age (e.g., Focal could be 10 in "2020")
#' @param combined_sex Boolean. If TRUE we combine sisters and brothers; if FALSE we return both vectors.
#'
#' @return Vector: if combined = TRUE and overll pmf of the number of younger siblings; if FALSE pmfs for sisters and brothers
#' @export
ys_PMF_optimised_IND <- function(y, s1_range, mfvecs, mmvecs, ffvecs, fmvecs, Q, birth_ratio, time, combined_sex = FALSE) {

  # Sibs are younger than Focal
  if (y <= min(s1_range)) { stop("Younger siblings has to be strictly younger") }
  # Useful indices for selecting females/males from block-structured vectors
  Q_seq <- seq_len(Q); Q_seq2 <- (Q + 1L):(2L * Q); Q2 <- 2L * Q
  # Convert time to numeric. Establish year of Focal's birth
  time_numeric <- as.numeric(time); time_mother_foc_ch <- as.character(time_numeric - y)

  # If we have to project to the past before the first set of tv rates, we back-pad:
  create_padding_optimized <- function(base_list, padding) {
    base_item <- base_list[[1]]; base_year <- base_item[["year"]]
    years <- base_year - seq_len(padding)
    pad_list <- lapply(years, function(yr) {
      item <- base_item
      item[["year"]] <- yr
      return(item)
    })
    return(rev(pad_list))
  }
  # Padding (since s1 < y Focals current age defines the maximum back)
  first_year <- as.numeric(ffvecs[[1]][["year"]]); boundary_time <- time_numeric - y
  if (boundary_time < first_year) {
    padding <- first_year - boundary_time
    if (padding > 0) {
      mfvecs <- c(create_padding_optimized(mfvecs, padding), mfvecs); mmvecs <- c(create_padding_optimized(mmvecs, padding), mmvecs)
      ffvecs <- c(create_padding_optimized(ffvecs, padding), ffvecs); fmvecs <- c(create_padding_optimized(fmvecs, padding), fmvecs)
    }
  }

  # Main function now...
  # Mother's initial survival vector (assuming mother is alive at Focal's birth)
  mother_vec <- c(e_vector(2L, Q), e_vector(2L, Q))
  # Create look-up for fertility vectors (f_vecs)
  fvec_lookup <- new.env(hash = TRUE, size = length(ffvecs))
  for (i in seq_along(ffvecs)) {
    fvec_lookup[[as.character(ffvecs[[i]][["year"]])]] <- list(index = i, f_vec = ffvecs[[i]][["f_vec"]])
  }
  # Find the maternal age distribution (mother's only) for the year Focal is born
  probable_ages_result <- prob_ages_parents(list(mfvecs, mmvecs), list(ffvecs, fmvecs), birth_ratio, filter = TRUE, time = time_mother_foc_ch)
  probable_ages_of_mothering <- probable_ages_result[[1]][["mother_prob"]]
  actual_ages_of_mothering <- which(probable_ages_of_mothering > 0) - 1L
  n_ages <- length(actual_ages_of_mothering)
  max_mothering_age <- max(actual_ages_of_mothering)

  # Pre-calculate rho_probs and initialize dist_mat_mum (e.g., sum over b1 with probs rho_b1)
  rho_probs <- probable_ages_of_mothering[actual_ages_of_mothering + 1L]
  rho_probs_mat <- matrix(rho_probs, nrow = if (combined_sex) Q else Q2, ncol = n_ages, byrow = TRUE)
  dist_mat_mum <- Matrix::Matrix(0, nrow = if (combined_sex) Q else Q2, ncol = n_ages, sparse = TRUE)
  if (!combined_sex) {
    dist_mat_mum[1L, ] <- 1; dist_mat_mum[1L + Q, ] <- 1 # [0 kin] probability for sis and bro
  } else {
    dist_mat_mum[1L, ] <- 1 # [0 kin] probability for combined sex
  }
  # Ages and times for younger siblings (y < s1)
  time_mother_ys_values <- time_numeric - s1_range; time_mother_ys_ch_values <- as.character(time_mother_ys_values)
  age_matrix <- outer(actual_ages_of_mothering + y, s1_range, "-")
  valid_conditions_matrix <- outer(rep(y, n_ages), s1_range, ">") & (age_matrix %in% actual_ages_of_mothering)
  # Pre-calculate U_kin_death for younger sisters: Survival to age s1 for all s1_range values
  u_prob_ys_list <- lapply(seq_along(s1_range), function(j) {
    s1 <- s1_range[j]
    time_ch <- time_mother_ys_ch_values[j]
    U_kin_death(0L, s1 - 1L, list(mfvecs, mmvecs), time_ch, Q)
  })
  # Pre-calculate Q matrices for mother's reproduction, grouped by time
  Q_mother <- new.env(hash = TRUE, size = length(unique(time_mother_ys_ch_values)))
  unique_times <- unique(time_mother_ys_ch_values)
  for (time_ch in unique_times) {
    lookup_result <- fvec_lookup[[time_ch]]
    if (!is.null(lookup_result)) {
      f_vec <- lookup_result$f_vec
      Q_data <- lapply(actual_ages_of_mothering, function(age) {
        Q_sis <- Q_matrix(age, Q, f_vec, birth_ratio, sex_producer = "Female", sex_offspring = "Female")
        Q_bro <- Q_matrix(age, Q, f_vec, birth_ratio, sex_producer = "Female", sex_offspring = "Male")
        list(Q_sis = Q_sis, Q_bro = Q_bro)
      })
      Q_mother[[time_ch]] <- Q_data
    }
  }
  # Create age-to-index look-up for Q_mother (since Q_data is indexed by actual_ages_of_mothering)
  age_to_index <- new.env(hash = TRUE, size = length(actual_ages_of_mothering))
  for (idx in seq_along(actual_ages_of_mothering)) {
    age_to_index[[as.character(actual_ages_of_mothering[idx])]] <- idx
  }

  # Cache mother PMFs (U_kin_death(b_foc, b_ys-1) %*% mother_vec)
  mother_pmf_cache <- new.env(hash = TRUE, size = n_ages * length(s1_range))

  # NOTE (conditional independence): births in different years are NOT independent marginally,
  # because they share the mother's survival path. Conditional on the mother being alive, the
  # per-year birth-and-survival pmfs are independent. We therefore condition on m = the number
  # of sibling-birth years (in chronological order) for which the mother is alive, convolve the
  # first m conditionally independent pmfs, and mix over m with P(M = m).
  birth_order <- order(s1_range, decreasing = TRUE)  # chronological: larger s1 = earlier birth
  M <- length(s1_range)
  delta0 <- c(1, rep(0, Q - 1L))

  #### Main loop over ages of mother when she had Focal:
  for (i in seq_len(n_ages)) {
    mum_age_foc <- actual_ages_of_mothering[i]
    age_mum_ys_vec <- age_matrix[i, ]
    valid_conditions <- valid_conditions_matrix[i, ]

    # Mother's probability of being alive at each sibling birth, given alive at Focal's birth
    S_alive <- numeric(M)
    for (j in seq_len(M)) {
      cache_key <- paste(mum_age_foc, age_mum_ys_vec[j], time_mother_foc_ch, sep = "_")
      mother_pmf_at_ys <- mother_pmf_cache[[cache_key]]
      if (is.null(mother_pmf_at_ys)) {
        mother_pmf_at_ys <- U_kin_death(mum_age_foc, age_mum_ys_vec[j] - 1L, list(mfvecs, mmvecs), time_mother_foc_ch, Q) %*% mother_vec
        mother_pmf_cache[[cache_key]] <- mother_pmf_at_ys
      }
      S_alive[j] <- as.numeric(mother_pmf_at_ys[2L])  # P(mother alive at birth j)
    }
    S_ord <- cummin(pmin(1, S_alive[birth_order]))    # chronological, non-increasing
    S_full <- c(1, S_ord, 0)
    p_m <- S_full[seq_len(M + 1L)] - S_full[2L:(M + 2L)]  # P(alive for exactly m births), m = 0..M

    # Conditional pmfs for each birth year GIVEN the mother is alive at that birth
    cond_pmf <- lapply(seq_len(M), function(j) {
      age_mum_ys <- age_mum_ys_vec[j]; time_mother_ys_ch <- time_mother_ys_ch_values[j]
      if (valid_conditions[j]) {
        fert_data_list <- Q_mother[[time_mother_ys_ch]]
        if (!is.null(fert_data_list) && age_mum_ys <= max_mothering_age) {
          age_idx <- age_to_index[[as.character(age_mum_ys)]]
          if (!is.null(age_idx)) {
            Q_mats <- fert_data_list[[age_idx]]
            ys_newborns <- c(Q_mats$Q_sis %*% mother_vec[Q_seq],
                             Q_mats$Q_bro %*% mother_vec[Q_seq2])
            pp <- as.numeric(u_prob_ys_list[[j]] %*% ys_newborns)
            return(list(sis = pp[Q_seq], bro = pp[Q_seq2]))
          }
        }
      }
      list(sis = delta0, bro = delta0)
    })
    cond_pmf <- cond_pmf[birth_order]

    # Mix over mother's survival scenario m; within each scenario, convolve independent pieces
    cum_sis <- delta0; cum_bro <- delta0
    scen <- function(s, b) if (combined_sex) convoluion_nth(2, list(s, b)) else c(s, b)
    tot <- p_m[1L] * scen(cum_sis, cum_bro)
    for (m in seq_len(M)) {
      cum_sis <- convoluion_nth(2, list(cum_sis, cond_pmf[[m]]$sis))
      cum_bro <- convoluion_nth(2, list(cum_bro, cond_pmf[[m]]$bro))
      tot <- tot + p_m[m + 1L] * scen(cum_sis, cum_bro)
    }
    dist_mat_mum[, i] <- tot
  }
  # Final: times the PMFs by probabilities of ancestral events, and sum!
  matrix_result <- (dist_mat_mum * rho_probs_mat) %*% rep(1, ncol(dist_mat_mum))
  return(matrix_result)
}
