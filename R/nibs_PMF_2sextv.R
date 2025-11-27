
#' Title Niblings from older siblings probability mass function
#'
#' @param y Scalar. Age of Focal individual
#' @param s2_range Vector. Age range of Focal's niblings (combined younger and older)
#' @param mfvecs List. Time-dependent list of age-specific mortality rates for females
#' @param mmvecs List. Time-dependent list of age-specific mortality rates for males
#' @param ffvecs List. Time-dependent list of age-specific fertility rates for females
#' @param fmvecs List. Time-dependent list of age-specific fertility rates for males
#' @param Q Scalar. Maximum number of kin-type: here the maximum number of female/male older siblings (e.g., << Q brothers)
#' @param birth_ratio Scalar. Ratio of male to females born
#' @param time Character. The time-period at present which corresponds to Focal's age (e.g., Focal could be 10 in "2020")
#'
#' @return Vector: overall pmf
#' @export
nibs_PMF_optimised <- function(y, s2_range, mfvecs, mmvecs, ffvecs, fmvecs, Q, birth_ratio, time) {
  Q_seq <- seq_len(Q); Q_seq2 <- (Q + 1L):(2L * Q); Q2 <- 2L * Q
  max_s2 <- max(s2_range)
  time_numeric <- as.numeric(time)
  time_mother_foc_ch <- as.character(time_numeric - y)

  max_fertile_range <- which( (prob_ages_parents(list(mfvecs, mmvecs),
                                               list(ffvecs, fmvecs),
                                               birth_ratio,filter = TRUE,
                                               time = time_mother_foc_ch)[[1]][["mother_prob"]]) > 0) %>%
    length()
  # For padding pre time-variant rates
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
  # Apply padding
  first_year <- as.numeric(ffvecs[[1]][["year"]])
  boundary_time <- time_numeric - (y + max_fertile_range)
  if (boundary_time < first_year) {
    padding <- first_year - boundary_time
    if (padding > 0) {
      mfvecs <- create_padding_optimized(mfvecs, padding)
      mmvecs <- create_padding_optimized(mmvecs, padding)
      ffvecs <- create_padding_optimized(ffvecs, padding)
      fmvecs <- create_padding_optimized(fmvecs, padding)
    }
  }
  # Create fast lookup for fertility vectors (f_vecs)
  fvec_lookup <- new.env(hash = TRUE, size = length(ffvecs))
  for (i in seq_along(ffvecs)) {
    fvec_lookup[[as.character(ffvecs[[i]][["year"]])]] <- list(index = i, f_vec = ffvecs[[i]][["f_vec"]])
  }
  mvec_lookup <- new.env(hash = TRUE, size = length(fmvecs))
  for (i in seq_along(fmvecs)) {
    mvec_lookup[[as.character(fmvecs[[i]][["year"]])]] <- list(index = i, f_vec = fmvecs[[i]][["f_vec"]])
  }
  # Find the maternal age distribution
  probable_ages_result <- prob_ages_parents(list(mfvecs, mmvecs), list(ffvecs, fmvecs), birth_ratio, filter = TRUE, time = time_mother_foc_ch)
  probable_ages_of_mothering <- probable_ages_result[[1]][["mother_prob"]]
  actual_ages_of_mothering <- which(probable_ages_of_mothering > 0) - 1L
  n_ages <- length(actual_ages_of_mothering)

  probable_ages_of_fathering <- probable_ages_result[[2]][["father_prob"]]
  actual_ages_of_fathering <- which(probable_ages_of_fathering > 0) - 1L
  n_ages_m <- length(actual_ages_of_fathering)

  # Pre-calculate rho_probs and initialize dist_mat_mum
  rho_probs_vec <- probable_ages_of_mothering[actual_ages_of_mothering + 1L]
  rho_probs_mat <- matrix(rho_probs_vec, nrow = Q2, ncol = n_ages, byrow = TRUE)
  dist_mat_mum <- Matrix::Matrix(0, nrow = Q2, ncol = n_ages, sparse = TRUE)
  dist_mat_mum[1L, ] <- 1

  # Ages and times when siblings have niblings
  time_s_ns_values <- time_numeric - s2_range
  time_s_ns_ch_values <- as.character(time_s_ns_values)

  # Pre-calculate nieces/nephews U_kin_death (Survival to age s2) for all s2_range values
  u_prob_n_list <- lapply(seq_along(s2_range), function(j) {
    s2 <- s2_range[j]
    time_ch <- time_s_ns_ch_values[j]
    U_kin_death(0L, s2 - 1L, list(mfvecs, mmvecs), time_ch, Q)
  })

  # age index lookups
  age_to_index_map <- new.env(hash = TRUE, size = n_ages)
  for (idx in seq_len(n_ages)) {
    age_to_index_map[[as.character(actual_ages_of_mothering[idx])]] <- idx
  }
  age_to_index_map_male <- new.env(hash = TRUE, size = n_ages_m)
  for (idx in seq_len(n_ages_m)) {
    age_to_index_map_male[[as.character(actual_ages_of_fathering[idx])]] <- idx
  }

  # Pre-calculate Q_matrices for all required times and store with index maps
  sibs_off_Qs_F <- new.env(hash = TRUE, size = length(unique(time_s_ns_ch_values)))
  sibs_off_Qs_M <- new.env(hash = TRUE, size = length(unique(time_s_ns_ch_values)))
  unique_times_s_rep <- unique(time_s_ns_ch_values)
  for (time_ch in unique_times_s_rep) {
    lookup_result_f <- fvec_lookup[[time_ch]]
    lookup_result_m <- mvec_lookup[[time_ch]]
    if (!is.null(lookup_result_f)) {
      f_vec <- lookup_result_f$f_vec
      Q_data <- lapply(actual_ages_of_mothering, function(age) {
        Q_ff <- Q_matrix(age, Q, f_vec, birth_ratio, sex_producer = "Female", sex_offspring = "Female")
        Q_fm <- Q_matrix(age, Q, f_vec, birth_ratio, sex_producer = "Female", sex_offspring = "Male")
        list(Q_sis_neice = Q_ff, Q_sis_nephew = Q_fm)
      })
      sibs_off_Qs_F[[time_ch]] <- list(Q_data = Q_data, age_map = age_to_index_map)
    }
    if (!is.null(lookup_result_m)) {
      m_vec <- lookup_result_m$f_vec
      Q_data <- lapply(actual_ages_of_fathering, function(age) {
        Q_mf <- Q_matrix(age, Q, m_vec, birth_ratio, sex_producer = "Male", sex_offspring = "Female")
        Q_mm <- Q_matrix(age, Q, m_vec, birth_ratio, sex_producer = "Male", sex_offspring = "Male")
        list(Q_bro_niece = Q_mf, Q_bro_nephew = Q_mm)
      })
      sibs_off_Qs_M[[time_ch]] <- list(Q_data = Q_data, age_map = age_to_index_map_male)
    }
  }
  Q_no_rep <- matrix(0, Q, Q)
  Q_no_rep[1,] <- 1

  # Summing over conditional ages of mother at Focal (b_foc)
  for (i in seq_len(n_ages)) {
    mum_age_foc <- actual_ages_of_mothering[i]
    # Conditioning on mother's age, we independently calculate NYS and NOS below, and convolve!
    # NOS
    nibs_os_list <- lapply(seq_along(s2_range), function(j) {
      s2 <- s2_range[j]
      time_nibs_born <- as.numeric(time) - s2
      # All possible ages of OS when Focal is born (s1)
      s1_values <- actual_ages_of_mothering + s2
      mum_age_os_values <- mum_age_foc - s1_values + y
      # Find valid older siblings based on age constraints
      valid_conditions <- (y < s1_values) & (mum_age_os_values %in% actual_ages_of_mothering)
      valid_indices <- which(valid_conditions)
      # Base case: No valid older siblings for this s2
      if (length(valid_indices) == 0) {
        return(rep(c(1, rep(0, Q-1)), 2))
      }
      sibling_contributions <- lapply(valid_indices, function(k) {
        s1 <- s1_values[k]
        time_mother_os_ch <- as.character(time_numeric - s1)
        mum_age_os <- mum_age_os_values[k]
        age_sibs_have_niece <- s1 - s2
        time_os_have_niece_ch <- as.character(time_nibs_born)

        # Mother has older sibling (os)
        f_vec <- fvec_lookup[[time_mother_os_ch]]$f_vec
        newborn_osis_all <- fert_dists(f_vec, Q, birth_ratio, sex_producer = "Female", sex_offspring = "Female")
        newborn_obro_all <- fert_dists(f_vec, Q, birth_ratio, sex_producer = "Female", sex_offspring = "Male")
        older_sibs_at_birth <- c(newborn_osis_all[[1L + mum_age_os]], newborn_obro_all[[1L + mum_age_os]])

        # Survival of older sib to reproduce s1 - s2
        U_sibs <- U_kin_death(0L, age_sibs_have_niece - 1L, list(mfvecs, mmvecs), time_mother_os_ch, Q)
        older_sibs_at_reproduction <- U_sibs %*% older_sibs_at_birth

        # Fertility (Q_sibs) and Niece/Nephew PMF
        current_dataF <- sibs_off_Qs_F[[time_os_have_niece_ch]]
        current_dataM <- sibs_off_Qs_M[[time_os_have_niece_ch]]
        q_data_indexF <- current_dataF$age_map[[as.character(age_sibs_have_niece)]]
        q_data_indexM <- current_dataM$age_map[[as.character(age_sibs_have_niece)]]
        if(!is.null(q_data_indexF)){Q_sibsF <- current_dataF$Q_data[[q_data_indexF]] }
        else{Q_sibsF <- list(Q_sis_neice = Q_no_rep, Q_sis_nephew = Q_no_rep)}
        if(!is.null(q_data_indexM)){Q_sibsM <- current_dataM$Q_data[[q_data_indexM]] }
        else{Q_sibsM <- list(Q_bro_niece = Q_no_rep, Q_bro_nephew = Q_no_rep)}
        # Niece (Female offspring)
        sis_reprod_niece <- Q_sibsF$Q_sis_neice %*% older_sibs_at_reproduction[Q_seq]
        bro_reprod_niece <- Q_sibsM$Q_bro_niece %*% older_sibs_at_reproduction[Q_seq2]
        newborn_niece <- convoluion_nth(2, list(sis_reprod_niece, bro_reprod_niece))
        # Nephew (Male offspring)
        sis_reprod_nephew <- Q_sibsF$Q_sis_nephew %*% older_sibs_at_reproduction[Q_seq]
        bro_reprod_nephew <- Q_sibsM$Q_bro_nephew %*% older_sibs_at_reproduction[Q_seq2]
        newborn_nephew <- convoluion_nth(2, list(sis_reprod_nephew, bro_reprod_nephew))

        return(list(niece = newborn_niece, nephew = newborn_nephew))
      }) #
      # Final convolution NOS for this s2 (j)
      niece_list <- lapply(sibling_contributions, "[[", "niece")
      nephew_list <- lapply(sibling_contributions, "[[", "nephew")
      tot_niece <- convoluion_nth(length(niece_list), niece_list)
      tot_neph <- convoluion_nth(length(nephew_list), nephew_list)
      # Apply survival to age s2 (niece/nephew)
      survived_nibs <- u_prob_n_list[[j]] %*% c(tot_niece, tot_neph)
      return(survived_nibs)
    })
    # Final convolution over s2 (j) results
    niece_os_list_full <- lapply(nibs_os_list, function(pp) pp[Q_seq])
    nephew_os_list_full <- lapply(nibs_os_list, function(pp) pp[Q_seq2])

    # NYS
    nibs_ys_list <- lapply(seq_along(s2_range), function(j) {
      s2 <- s2_range[j]
      time_nibs_born <- as.numeric(time) - s2
      # All possible ages of OS when Focal is born (s1)
      s1_values <- actual_ages_of_mothering + s2
      mum_age_ys_values <- mum_age_foc - s1_values + y
      # Find valid older siblings based on age constraints
      valid_conditions <- (y > s1_values) & (mum_age_ys_values %in% actual_ages_of_mothering)
      valid_indices <- which(valid_conditions)
      # Base case: No valid older siblings for this s2
      if (length(valid_indices) == 0) {
        return(rep(c(1, rep(0, Q-1)), 2))
      }
      sibling_contributions <- lapply(valid_indices, function(k) {
        s1 <- s1_values[k]
        time_mother_ys_ch <- as.character(time_numeric - s1)
        mum_age_ys <- mum_age_ys_values[k]
        age_sibs_have_niece <- s1 - s2
        time_ys_have_niece_ch <- as.character(time_nibs_born)

        # Mother has younger sibling (ys)
        f_vec <- fvec_lookup[[time_mother_ys_ch]]$f_vec
        mother_at_ys <- U_kin_death(mum_age_foc, mum_age_ys - 1L, list(mfvecs, mfvecs), time_mother_foc_ch, Q) %*% rep(c(0, 1, rep(0, Q-2)), 2)
        Q_sis <- Q_matrix(mum_age_ys, Q, f_vec, birth_ratio, sex_producer = "Female", sex_offspring = "Female")
        Q_bro <- Q_matrix(mum_age_ys, Q, f_vec, birth_ratio, sex_producer = "Female", sex_offspring = "Male")
        younger_sibs_at_birth <- c(Q_sis %*% mother_at_ys[Q_seq] , Q_bro %*% mother_at_ys[Q_seq])

        # Survival ys to reproduction s1 - s2
        U_sibs <- U_kin_death(0L, age_sibs_have_niece - 1L, list(mfvecs, mmvecs), time_mother_ys_ch, Q)
        younger_sibs_at_reproduction <- U_sibs %*% younger_sibs_at_birth

        # Fertility (Q_sibs) and Niece/Nephew using lookups --
        current_dataF <- sibs_off_Qs_F[[time_ys_have_niece_ch]]
        current_dataM <- sibs_off_Qs_M[[time_ys_have_niece_ch]]
        q_data_indexF <- current_dataF$age_map[[as.character(age_sibs_have_niece)]]
        q_data_indexM <- current_dataM$age_map[[as.character(age_sibs_have_niece)]]

        if(!is.null(q_data_indexF)){Q_sibsF <- current_dataF$Q_data[[q_data_indexF]] }
        else{Q_sibsF <- list(Q_sis_neice = Q_no_rep, Q_sis_nephew = Q_no_rep)}
        if(!is.null(q_data_indexM)){Q_sibsM <- current_dataM$Q_data[[q_data_indexM]] }
        else{Q_sibsM <- list(Q_bro_niece = Q_no_rep, Q_bro_nephew = Q_no_rep)}

        # Niece (Female offspring)
        sis_reprod_niece <- Q_sibsF$Q_sis_neice %*% younger_sibs_at_reproduction[Q_seq]
        bro_reprod_niece <- Q_sibsM$Q_bro_niece %*% younger_sibs_at_reproduction[Q_seq2]
        newborn_niece <- convoluion_nth(2, list(sis_reprod_niece, bro_reprod_niece))
        # Nephew (Male offspring)
        sis_reprod_nephew <- Q_sibsF$Q_sis_nephew %*% younger_sibs_at_reproduction[Q_seq]
        bro_reprod_nephew <- Q_sibsM$Q_bro_nephew %*% younger_sibs_at_reproduction[Q_seq2]
        newborn_nephew <- convoluion_nth(2, list(sis_reprod_nephew, bro_reprod_nephew))

        return(list(niece = newborn_niece, nephew = newborn_nephew))
      }) # End of inner lapply (k loop replacement)
      # Final convolution for this s2 (j)
      niece_list <- lapply(sibling_contributions, "[[", "niece")
      nephew_list <- lapply(sibling_contributions, "[[", "nephew")
      tot_niece <- convoluion_nth(length(niece_list), niece_list)
      tot_neph <- convoluion_nth(length(nephew_list), nephew_list)
      # Apply survival to age s2 (niece/nephew)
      survived_nibs <- u_prob_n_list[[j]] %*% c(tot_niece, tot_neph)
      return(survived_nibs)
    })
    # Final convolution NYS over s2 (j) results
    niece_ys_list_full <- lapply(nibs_ys_list, function(pp) pp[Q_seq])
    nephew_ys_list_full <- lapply(nibs_ys_list, function(pp) pp[Q_seq2])

    tot_niece_os <- convoluion_nth(length(niece_os_list_full), niece_os_list_full)
    tot_niece_ys <- convoluion_nth(length(niece_ys_list_full), niece_ys_list_full)
    tot_neph_os <- convoluion_nth(length(nephew_os_list_full), nephew_os_list_full)
    tot_neph_ys <- convoluion_nth(length(nephew_ys_list_full), nephew_ys_list_full)

    tot_nieceT <- convoluion_nth(2, list(tot_niece_os, tot_niece_ys))
    tot_nephT <- convoluion_nth(2, list(tot_neph_os, tot_neph_ys))
    dist_mat_mum[, i] <- c(tot_nieceT, tot_nephT)
  }
  # Weighted sum over conditional probabilities of mother being b_foc
  matrix_result <- (dist_mat_mum * rho_probs_mat) %*% rep(1, ncol(dist_mat_mum))
  return(matrix_result)
}
