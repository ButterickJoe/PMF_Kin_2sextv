#' Title Older siblings probability mass function (Refactored)
#'
#' @param y Scalar. Age of Focal individual
#' @param s1_range Vector. Age range of Focal's older siblings
#' @param mfvecs List. Time-dependent list of age-specific mortality rates for females
#' @param mmvecs List. Time-dependent list of age-specific mortality rates for males
#' @param ffvecs List. Time-dependent list of age-specific fertility rates for females
#' @param fmvecs List. Time-dependent list of age-specific fertility rates for males
#' @param Q Scalar. Maximum number of kin-type: here the maximum number of female/male older siblings (e.g., << Q brothers)
#' @param birth_ratio Scalar. Ratio of male to females born
#' @param time Character. The time-period at present which corresponds to Focal's age (e.g., Focal could be 10 in "2020")
#' @param combined_sex Boolean. If TRUE we combine sisters and brothers; if FALSE we return both vectors.
#'
#' @return Vector: if combined = TRUE and overll pmf of the number of older siblings; if FALSE pmfs for sisters and brothers
#' @export
os_PMF_optimised <- function(y, s1_range, mfvecs, mmvecs, ffvecs, fmvecs, Q, birth_ratio, time, combined_sex = FALSE) {

  # --- Initial Setup and Validation ---
  if (y >= max(s1_range)) { stop("Older siblings have to be strictly older") }

  Q_seq <- seq_len(Q); Q_seq2 <- (Q + 1L):(2L * Q); Q2 <- 2L * Q
  max_s1 <- max(s1_range)

  # Convert time to numeric values, and establish year of Focal's birth
  time_numeric <- as.numeric(time)
  time_mother_foc_ch <- as.character(time_numeric - y)

  # --- Internal Padding Function (Vectorized) ---
  create_padding_optimized <- function(base_list, padding) {
    base_item <- base_list[[1]]; base_year <- base_item[["year"]]
    years <- base_year - seq_len(padding)

    # Use lapply to generate the padding list in a vectorized manner
    pad_list <- lapply(years, function(yr) {
      item <- base_item
      item[["year"]] <- yr
      return(item)
    })
    return(rev(pad_list))
  }

  # --- Backcasting/Padding Time-Variant Rates ---
  first_year <- as.numeric(ffvecs[[1]][["year"]])
  boundary_time <- time_numeric - max_s1

  if (boundary_time < first_year) {
    padding <- first_year - boundary_time
    if (padding > 0) {
      mfvecs <- c(create_padding_optimized(mfvecs, padding), mfvecs)
      mmvecs <- c(create_padding_optimized(mmvecs, padding), mmvecs)
      ffvecs <- c(create_padding_optimized(ffvecs, padding), ffvecs)
      fmvecs <- c(create_padding_optimized(fmvecs, padding), fmvecs)
    }
  }

  # --- Kin Survival and Reproduction Setup ---

  # Create fast lookup for fertility vectors (f_vecs)
  fvec_lookup <- new.env(hash = TRUE, size = length(ffvecs))
  for (i in seq_along(ffvecs)) {
    fvec_lookup[[as.character(ffvecs[[i]][["year"]])]] <- list(index = i, f_vec = ffvecs[[i]][["f_vec"]])
  }

  # Find the maternal age distribution (mother's only) for the year Focal is born
  probable_ages_result <- prob_ages_parents(list(mfvecs, mmvecs), list(ffvecs, fmvecs), birth_ratio, filter = TRUE, time = time_mother_foc_ch)
  probable_ages_of_mothering <- probable_ages_result[[1]][["mother_prob"]]
  actual_ages_of_mothering <- which(probable_ages_of_mothering > 0) - 1L
  n_ages <- length(actual_ages_of_mothering)

  # Pre-calculate rho_probs and initialize dist_mat_mum
  rho_probs_vec <- probable_ages_of_mothering[actual_ages_of_mothering + 1L]
  rho_probs_mat <- matrix(rho_probs_vec,
                          nrow = if (combined_sex) Q else Q2,
                          ncol = n_ages,
                          byrow = TRUE)

  dist_mat_mum <- Matrix::Matrix(0,
                                 nrow = if (combined_sex) Q else Q2,
                                 ncol = n_ages,
                                 sparse = TRUE)

  # Initialize the 0 kin probability (first row for each sex)
  if (!combined_sex) {
    dist_mat_mum[1L, ] <- 1; dist_mat_mum[1L + Q, ] <- 1
  } else {
    dist_mat_mum[1L, ] <- 1
  }

  # Ages and times for older siblings (y < s1)
  time_mother_os_values <- time_numeric - s1_range
  time_mother_os_ch_values <- as.character(time_mother_os_values)
  age_matrix <- outer(actual_ages_of_mothering + y, s1_range, "-")

  # Pre-calculate U_kin_death (Survival to age s1) for all s1_range values
  # This loop is replaced by lapply for cleaner list construction and pre-calculation.
  u_prob_os_list <- lapply(seq_along(s1_range), function(j) {
    s1 <- s1_range[j]
    time_ch <- time_mother_os_ch_values[j]
    U_kin_death(0L, s1 - 1L, list(mfvecs, mmvecs), time_ch, Q)
  })

  # Pre-calculate mother's offspring PMFs (fertility distributions) by time
  mother_off_pmfs <- new.env(hash = TRUE, size = length(unique(time_mother_os_ch_values)))
  unique_times <- unique(time_mother_os_ch_values)

  for (time_ch in unique_times) {
    lookup_result <- fvec_lookup[[time_ch]]
    if (!is.null(lookup_result)) {
      f_vec <- lookup_result$f_vec

      # fert_dists returns a list indexed 1 + age (from 0 to max_age)
      newborn_osis_all <- fert_dists(f_vec, Q, birth_ratio, sex_producer = "Female", sex_offspring = "Female")
      newborn_obro_all <- fert_dists(f_vec, Q, birth_ratio, sex_producer = "Female", sex_offspring = "Male")

      mother_off_pmfs[[time_ch]] <- list(newborn_osis = newborn_osis_all,
                                         newborn_obro = newborn_obro_all,
                                         max_age = length(f_vec) - 1L) # Max age is length - 1 (since 0-indexed)
    }
  }

  # Summing over conditional ages of mother at Focal (b_foc)
  for (i in seq_len(n_ages)) {
    mum_age_foc <- actual_ages_of_mothering[i]
    age_mum_os_vec <- age_matrix[i, ]

    # Check that sibling is older than Focal and mother was fertile
    valid_conditions <- (y < s1_range) & (age_mum_os_vec %in% actual_ages_of_mothering)

    # Calculation for PMFs of older siblings (s1) for a fixed mother age (b_foc)
    pmf_list_j <- lapply(seq_along(s1_range), function(j) {
      age_mum_os <- age_mum_os_vec[j]
      time_mother_os_ch <- time_mother_os_ch_values[j]

      # Default PMF is 0 kin : (1, 0, 0, ..., 1, 0, 0, ...)
      default_pp <- c(c(1, rep(0, Q - 1L)), c(1, rep(0, Q - 1L)))

      if (valid_conditions[j]) {
        fert_data <- mother_off_pmfs[[time_mother_os_ch]]

        # Check if fertility data exists for the time period and mother's age is within the fertile range
        if (!is.null(fert_data) && age_mum_os >= 0 && age_mum_os <= fert_data$max_age) {

          # Access fertility PMFs using 1-based indexing for the age
          n_os <- fert_data$newborn_osis[[1L + age_mum_os]]
          n_ob <- fert_data$newborn_obro[[1L + age_mum_os]]

          older_sibs_at_birth <- c(n_os, n_ob) # PMF for sisters (Q) and brothers (Q)

          # Apply survival (U_prob is pre-calculated from u_prob_os_list)
          U_prob <- u_prob_os_list[[j]]
          pp <- U_prob %*% older_sibs_at_birth
          return(pp)
        }
      }
      return(default_pp)
    })

    # Separate the resulting PMFs by sex
    sisters_list <- lapply(pmf_list_j, function(pp) pp[Q_seq])
    brothers_list <- lapply(pmf_list_j, function(pp) pp[Q_seq2])

    # Convolve the sex-and-age-specific PMFs to get total numbers
    tot_sis <- convoluion_nth(length(sisters_list), sisters_list)
    tot_bro <- convoluion_nth(length(brothers_list), brothers_list)

    if (combined_sex) {
      # Combine sisters and brothers PMFs
      dist_mat_mum[, i] <- convoluion_nth(2, list(tot_sis, tot_bro))
    } else {
      # Store separate PMFs
      dist_mat_mum[, i] <- c(tot_sis, tot_bro)
    }
  }

  # Final step: Weighted sum over conditional probabilities of mother being b_foc
  matrix_result <- (dist_mat_mum * rho_probs_mat) %*% rep(1, ncol(dist_mat_mum))
  return(matrix_result)
}
