# Title Older siblings probability mass function (Optimized)
  #'
  #' @param y Scalar. Age of Focal individual
  #' @param mfvecs List. Time-dependent list of age-specific mortality rates for females
  #' @param mmvecs List. Time-dependent list of age-specific mortality rates for males
  #' @param ffvecs List. Time-dependent list of age-specific fertility rates for females
  #' @param fmvecs List. Time-dependent list of age-specific fertility rates for males
  #' @param Q Scalar. Maximum number of kin-type: here the maximum number of female/male older siblings
  #' @param birth_ratio Scalar. Ratio of male to females born
  #' @param time Character. The time-period at present which corresponds to Focal's age
  #'
  #' @return List: Two vectors (cond. death PMF, cond. born PMF)
#' @export
os_PMD_optimised_con <- function(y, mfvecs, mmvecs, ffvecs, fmvecs, Q, birth_ratio, time) {

  # --- 1. SETUP & CONSTANTS ---
  Q_seq <- seq_len(Q); Q_seq2 <- (Q + 1L):(2L * Q); Q2 <- 2L * Q
  time_numeric <- as.numeric(time); time_mother_foc <- time_numeric - y; time_mother_foc_ch <- as.character(time_mother_foc)

  # Find the max fertile age (for s1_range)
  lenF <- which(ffvecs[[1]]$f_vec > 0) %>% length()
  # Define the prospective range of older sibling ages
  # s1 must be > y. Max high enough to cover all fertile ages plus Focal.
  s1_range <- (y + 1):(y + lenF + 1); max_s1 <- max(s1_range); s1_range_len <- length(s1_range)

  # backcasting
  create_padding_optimized <- function(base_list, padding) {
    base_item <- base_list[[1]]; base_year <- base_item[["year"]]
    years <- base_year - seq_len(padding)
    pad_list <- lapply(years, function(yr) {
      item <- base_item; item[["year"]] <- yr; return(item)
    })
    return(c(rev(pad_list), base_list))
  }
  # padding prior to t_0
  first_year <- as.numeric(ffvecs[[1]][["year"]])
  boundary_time <- time_numeric - max_s1
  if (boundary_time < first_year) {
    padding <- first_year - boundary_time
    if (padding > 0) {
      mfvecs <- create_padding_optimized(mfvecs, padding)
      mmvecs <- create_padding_optimized(mmvecs, padding)
      ffvecs <- create_padding_optimized(ffvecs, padding)
      fmvecs <- create_padding_optimized(fmvecs, padding)
    }
  }

  # Create fast lookup for fertility pmfs
  fvec_lookup <- new.env(hash = TRUE, size = length(ffvecs))
  fvec_years <- vapply(ffvecs, function(x) as.character(x[["year"]]), character(1))
  for (i in seq_along(ffvecs)) {
    fvec_lookup[[fvec_years[i]]] <- list(index = i, f_vec = ffvecs[[i]][["f_vec"]])
  }

  # Mother's age probs
  probable_ages_parenting <- prob_ages_parents(
    list(mfvecs, mmvecs), list(ffvecs, fmvecs),
    birth_ratio, filter = TRUE, time = time_mother_foc_ch
  )
  #probable_ages_parenting <- prob_ages_parents(list(mfvecs, mmvecs), list(ffvecs, fmvecs), birth_ratio, filter = TRUE, time = time_mother_foc_ch)
  probable_ages_mother <- probable_ages_parenting[[1]][["mother_prob"]]
  actual_ages_of_parenting <- which(probable_ages_mother > 0) - 1L # R list issue (0 = 1 and so on)
  min_fertile_age <- actual_ages_of_parenting[1] # Minimum age mother can be

  # Condition: Mother's age at Focal's birth must be > min_fertile_age
  # (i.e., it must be possible for her to have a child before Focal in the conditioning)
  is_conditional <- actual_ages_of_parenting > min_fertile_age
  conditional_actual_ages_of_focal <- actual_ages_of_parenting[is_conditional]
  if (length(conditional_actual_ages_of_focal) == 0) {
    # if min fertile age is possible or no ages are possible
    return(list(rep(0, Q2), rep(0, Q2)))
  }
  conditional_probable_ages_focal_raw <- probable_ages_mother[conditional_actual_ages_of_focal + 1L]

  # Normalization factor: 1 - P(mother at min fertile age)
  normalization_factor <- 1 - probable_ages_mother[min_fertile_age + 1L]
  rho_probs_vec <- conditional_probable_ages_focal_raw / normalization_factor
  n_conditional_ages <- length(conditional_actual_ages_of_focal)

  # conditional pmfs of sisters , given > 0 born
  I_0_mat <- diag(Q); I_0_mat[1,1] <- 0
  I_0_bd_mat <- block_diag_function(list(I_0_mat,I_0_mat))
  nuvec <- rep(1, Q) %*% t(e_vector(1, Q)); nu_mat <- block_diag_function(list(nuvec, nuvec))

  # Pre-cache Kin death/survival matrices
  T_os_cache <- new.env(hash = TRUE, size = s1_range_len)
  U_birth_cache <- new.env(hash = TRUE, size = s1_range_len)

  for (s1 in s1_range) {
    s1_ch <- as.character(s1)
    # U_birth
    time_mother_os_ch <- as.character(time_numeric - s1)
    age_u_end <- s1 - y - 1L # Survival age: 0 to s1 - y - 1
    if (age_u_end >= 0) {
      U_birth <- U_kin_death(0L, age_u_end, list(mfvecs, mmvecs), time_mother_os_ch, Q)
      U_birth_cache[[s1_ch]] <- U_birth
      # T_os = D_kin * I_0_bd * U_kin_post_focal
      time_death_start_ch <- as.character(time_numeric - s1 + y)
      age_d_start <- s1 - y     # Death age: s1 - y to s1 - 1
      # D_kin(s1 - y, s1 - 1) %*% I_0_bd_mat
      D_prob <- D_kin_death(age_d_start, s1 - 1L, list(mfvecs, mmvecs), time_death_start_ch, Q) %*% I_0_bd_mat
      # T = D * U
      T_os_cache[[s1_ch]] <- D_prob %*% U_birth
    }
  }
  # Pre-cache Fertility PMFs (mother_off_pmfs)
  mother_off_pmfs <- new.env(hash = TRUE, size = length(unique(as.character(time_numeric - s1_range))))
  unique_times_fert <- unique(as.character(time_numeric - s1_range))
  for (time_ch in unique_times_fert) {
    lookup_result <- fvec_lookup[[time_ch]]
    if (!is.null(lookup_result)) {
      f_vec <- lookup_result$f_vec
      newborn_osis_all <- fert_dists(f_vec, Q, birth_ratio, sex_producer = "Female", sex_offspring = "Female")
      newborn_obro_all <- fert_dists(f_vec, Q, birth_ratio, sex_producer = "Female", sex_offspring = "Male")
      mother_off_pmfs[[time_ch]] <- list(newborn_osis = newborn_osis_all, newborn_obro = newborn_obro_all)
    }
  }
  # Pre-allocate result matrix
  dist_mat_con <- Matrix::Matrix(matrix(0, nrow = Q2, ncol = n_conditional_ages), sparse = TRUE)
  # The first entry (0 deaths) is not 1 because we condition on L > 0
  dist_mat_born <- Matrix::Matrix(matrix(0, nrow = Q2, ncol = n_conditional_ages), sparse = TRUE)

  # --- BIG LOOP over b1 conditional ages of mother:::

  # Store sister/brother lists for final convolution outside the inner loop
  sisters_list_all <- vector("list", n_conditional_ages); brothers_list_all <- vector("list", n_conditional_ages)
  pi_f_vec <- numeric(n_conditional_ages); pi_m_vec <- numeric(n_conditional_ages)
  for (i in seq_along(conditional_actual_ages_of_focal)) {
    mum_age_foc <- conditional_actual_ages_of_focal[i]
    sisters_vec <- rep(0, Q); brothers_vec <- rep(0, Q);

    # Inner age range (s1) and mother ages (age_mum_os)
    poss_mother <- mum_age_foc + y - s1_range
    indx <- which(poss_mother %in% actual_ages_of_parenting)
    age_mum_os_vec <- poss_mother[indx]
    s1_range_actual <- mum_age_foc + y - age_mum_os_vec
    if (length(s1_range_actual) == 0) {
      next # Skip if no older siblings are possible for this mum_age_foc
    }
    time_mother_os_ch_values_actual <- as.character(time_numeric - s1_range_actual)
    sisters_list_born <- vector("list", length(s1_range_actual))
    brothers_list_born <- vector("list", length(s1_range_actual))

    # Inner iterating over possible older sibling ages s1
    for (j in seq_along(s1_range_actual)) {
      s1 <- s1_range_actual[j]; age_mum_os <- age_mum_os_vec[j];
      time_mother_os_ch <- time_mother_os_ch_values_actual[j]
      s1_ch <- as.character(s1)
      # Pre-cached Transition Matrices and Fertility
      T_os <- T_os_cache[[s1_ch]]
      fert_data <- mother_off_pmfs[[time_mother_os_ch]]
      idx_os <- 1L + age_mum_os
      if (is.null(fert_data) || is.null(T_os) || is.null(U_birth) ||
          idx_os < 1L || idx_os > length(fert_data$newborn_osis)) {
        next
      }

      U_birth <- U_birth_cache[[s1_ch]]
      n_os <- fert_data$newborn_osis[[1L + age_mum_os]]
      n_ob <- fert_data$newborn_obro[[1L + age_mum_os]]
      older_sibs_at_birth <- c(n_os, n_ob)

      # Newborn Survival (nu)
      nu <- nu_mat %*% U_birth %*% older_sibs_at_birth

      # Conditional PMF (pp)
      nu1 <- 1/(1-nu);
      # pi_1 and pi_2 are (1 - P(no sister)) and (1 - P(no brother))
      pi_1 <- (1 - nu[1]) * rep(1, Q); pi_2 <- (1 - nu[Q+1]) * rep(1, Q);
      # pp: Contribution to PMD, using the cached T_os matrix
      pp <- c(pi_1, pi_2) * nu1 * (T_os %*% older_sibs_at_birth)
      # Accumulate PMD and Normalization factors
      pi_f_vec[i] <- pi_f_vec[i] + pi_1[1]; pi_m_vec[i] <- pi_m_vec[i] + pi_2[1];

      sisters_vec <- sisters_vec + pp[Q_seq]
      brothers_vec <- brothers_vec + pp[Q_seq2]

      # store by age, sisters ever born (and alive at Focal age 0)
      sisters_list_born[[j]] <- n_os; brothers_list_born[[j]] <- n_ob
    }

    # Total sisters when Focal is born
    tot_sis <- convoluion_nth(length(s1_range_actual), sisters_list_born)
    tot_bro <- convoluion_nth(length(s1_range_actual), brothers_list_born)

    # Conditional on those born > 0, and died between Focal 0 and age y, appropriately normalised over all ages
    sisters_vec <- if (pi_f_vec[i] > 0) sisters_vec / pi_f_vec[i] else rep(0, Q)
    brothers_vec <- if (pi_m_vec[i] > 0) brothers_vec / pi_m_vec[i] else rep(0, Q)
    dist_mat_con[, i] <- c(sisters_vec, brothers_vec)
    dist_mat_born[, i] <- c(tot_sis, tot_bro)
  }

  # Weight over mother's conditional ages
  rho_probs <- matrix(rho_probs_vec, nrow = Q2, ncol = n_conditional_ages, byrow = TRUE)
  matrix_result_cond_death <- (dist_mat_con * rho_probs) %*% rep(1, ncol(dist_mat_con))
  matrix_result_cond_born <- (dist_mat_born * rho_probs) %*% rep(1, ncol(dist_mat_born))
  return(list(matrix_result_cond_death , matrix_result_cond_born))
}
