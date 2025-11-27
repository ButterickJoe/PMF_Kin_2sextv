



#' Title Younger siblings probability death function2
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
#'
ys_PMD_optimised <- function(y, s1_range, mfvecs, mmvecs, ffvecs, fmvecs, Q, birth_ratio, time, combined_sex = FALSE) {
  # siblings younger than Focal
  if (y <= min(s1_range)) { matrix_result <- c(e_vector(1L, Q), e_vector(1L, Q)) }
  else{
  # For later extraction of female and male kin (sis and bro)
  Q_seq <- seq_len(Q); Q_seq2 <- (Q + 1L):(2L * Q); Q2 <- 2L * Q
  max_s1 <- max(s1_range) # max age younger siblings can be
  s1_range_len <- length(s1_range) # length of ages younger siblings can be
  # Convert time to numeric and establish year of Focal's birth
  time_numeric <- as.numeric(time); time_mother_foc <- time_numeric - y; time_mother_foc_ch <- as.character(time_mother_foc)
  # If mother had younger sister time - s1 years ago, and we don't have time-variant rates, we pad using static rates:
  # this step can be avoided by processing input data before running -- i.e., padding with static rates for t < t0
  first_year <- as.numeric(ffvecs[[1]][["year"]]) ## first time-period of variant rates
  boundary_time <- time_numeric - y ## earliest time-period when younger sibling born
  if (boundary_time < first_year) { # if younger sibling born before we have variant rates pad the past with t0 rates
    backcast_time <- first_year - y
    if (backcast_time > 0) {
      padding <- backcast_time ## number of years to back-pad
      create_padding_optimized <- function(base_list) {
        base_item <- base_list[[1]]; base_year <- base_item[["year"]]
        # list to pad                             # years we pad
        pad_list <- vector("list", padding + 1L); years <- base_year - seq_len(padding + 1L)
        for (i in seq_along(pad_list)) {
          pad_list[[i]] <- base_item; pad_list[[i]][["year"]] <- years[i]
        }
        return(rev(pad_list))
      }
      # update the period rates
      pad_mv1 <- create_padding_optimized(mfvecs); pad_mv2 <- create_padding_optimized(mmvecs)
      pad_fv1 <- create_padding_optimized(ffvecs); pad_fv2 <- create_padding_optimized(fmvecs)
      # new lists of time-variant rates with enough padding before t0 to calculate the year when younger sibling born
      mfvecs <- c(pad_mv1, mfvecs); mmvecs <- c(pad_mv2, mmvecs); ffvecs <- c(pad_fv1, ffvecs); fmvecs <- c(pad_fv2, fmvecs)
    }
  }
  ############################################ Now the actual function ##############################################################

  # parents are alive when Focal is born
  mother_vec <- c(e_vector(2L, Q), e_vector(2L, Q)) # we call mother vec due to the female dominance assumption
  # Look for the year when mother had Focal
  fvec_years <- vapply(ffvecs, function(x) as.character(x[["year"]]), character(1))
  fvec_lookup <- new.env(hash = TRUE, size = length(ffvecs))
  for (i in seq_along(ffvecs)) {
    fvec_lookup[[fvec_years[i]]] <- list(index = i, f_vec = ffvecs[[i]][["f_vec"]])
  }
  # Find the maternal age distribution (mother's only) for the year Focal is born
  probable_ages_result <- prob_ages_parents(list(mfvecs, mmvecs), list(ffvecs, fmvecs), birth_ratio, filter = TRUE, time = time_mother_foc_ch)
  probable_ages_of_mothering <- probable_ages_result[[1]][["mother_prob"]] ## rho_b1 values
  actual_ages_of_mothering <- which(probable_ages_of_mothering > 0) - 1L # b1 values
  n_ages <- length(actual_ages_of_mothering) # number of fertile ages
  max_mothering_age <- max(actual_ages_of_mothering) # max age mother can be
  # the probabilities corresponding to mother being b1 at Focal's birth
  if(combined_sex){
    rho_probs <- probable_ages_of_mothering[actual_ages_of_mothering + 1L]
    rho_probs_mat <- matrix(rho_probs, nrow = Q, ncol = n_ages, byrow = TRUE) # no need to be sparse here
    dist_mat_mum <- Matrix::Matrix(matrix(0, nrow = Q, ncol = n_ages), sparse = TRUE)
    dist_mat_mum[1L, ] <- 1
  }
  else{
    rho_probs <- probable_ages_of_mothering[actual_ages_of_mothering + 1L]
    rho_probs_mat <- matrix(rho_probs, nrow = Q2, ncol = n_ages, byrow = TRUE) # no need to be sparse here
    dist_mat_mum <- Matrix::Matrix(matrix(0, nrow = Q2, ncol = n_ages), sparse = TRUE)
    dist_mat_mum[1L, ] <- 1; dist_mat_mum[1L + Q, ] <- 1
  }
  # Create a sequence of times when mother had younger sibling: time - age sib
  time_mother_ys_values <- time_numeric - s1_range; time_mother_ys_ch_values <- as.character(time_mother_ys_values)
  # all ages mother could have had younger sibling, given s1 in the s1_range, and b1 in fertile range
  age_matrix <- outer(actual_ages_of_mothering + y, s1_range, "-")
  # create list of survival matrices for younger siblings, based on the time-period they're born
  u_prob_ys <- new.env(hash = TRUE, size = s1_range_len)
  for (j in seq_along(s1_range)) {
    s1 <- s1_range[j]
    time_ch <- time_mother_ys_ch_values[j]
    u_prob_ys[[as.character(j)]] <- D_kin_death(0, s1 - 1L, list(mfvecs, mmvecs), time_ch, Q)
  }

  # create a list of Q matrices: period and age specific reproduction matrices (F in text)
  Q_mother <- new.env(hash = TRUE, size = length(unique(time_mother_ys_ch_values)))
  unique_times <- unique(time_mother_ys_ch_values)
  for (time_ch in unique_times) {
    lookup_result <- fvec_lookup[[time_ch]]
    if (!is.null(lookup_result)) {
      f_vec <- lookup_result$f_vec
      # Only compute for ages that are actually in actual_ages_of_mothering
      Q_sis_list <- vector("list", length(actual_ages_of_mothering))
      Q_bro_list <- vector("list", length(actual_ages_of_mothering))
      for (idx in seq_along(actual_ages_of_mothering)) {
        age <- actual_ages_of_mothering[idx]
        Q_sis_list[[idx]] <- Q_matrix(age, Q, f_vec, birth_ratio, sex_producer = "Female", sex_offspring = "Female")
        Q_bro_list[[idx]] <- Q_matrix(age, Q, f_vec, birth_ratio, sex_producer = "Female", sex_offspring = "Male")
      }
      Q_mother[[time_ch]] <- list(newborn_ysis = Q_sis_list, newborn_ybro = Q_bro_list, ages = actual_ages_of_mothering) # Q_mother a list of time and age and sex
    }
  }
  # Create age lookup for faster indexing
  age_to_index <- new.env(hash = TRUE, size = length(actual_ages_of_mothering))
  for (idx in seq_along(actual_ages_of_mothering)) {
    age_to_index[[as.character(actual_ages_of_mothering[idx])]] <- idx
  }
  # Conditions: Focal older than sibling y > s1 & mother fertile when having siblings
  valid_conditions_matrix <- outer(rep(y, n_ages), s1_range, ">") & (age_matrix %in% actual_ages_of_mothering)
  # Cache mother PMFs to avoid recalculation
  mother_pmf_cache <- new.env(hash = TRUE, size = n_ages * s1_range_len)
  # Loop over conditional ages of Focal's mother when having Focal. Take the convolution of younger siblings age s1 in Sigma = totals
  for (i in seq_len(n_ages)) {
    mum_age_foc <- actual_ages_of_mothering[i]
    age_mum_ys_vec <- age_matrix[i, ]
    # age specific lists of sis/bro which we convolve to get overall numbers
    sisters_list <- vector("list", s1_range_len); brothers_list <- vector("list", s1_range_len)
    # Get valid conditions for this row
    valid_conditions <- valid_conditions_matrix[i, ]
    for (j in seq_along(s1_range)) {
      s1 <- s1_range[j]
      age_mum_ys <- age_mum_ys_vec[j]
      time_mother_ys_ch <- time_mother_ys_ch_values[j]
      # Cache key for mother PMF
      cache_key <- paste(mum_age_foc, age_mum_ys, time_mother_foc_ch, sep = "_")
      # Re-use saved value if repeated occurance of mother age focal and mother age ys
      mother_pmf_at_ys <- mother_pmf_cache[[cache_key]]
      if (is.null(mother_pmf_at_ys)) {
        mother_pmf_at_ys <- U_kin_death(mum_age_foc, age_mum_ys - 1L, list(mfvecs, mmvecs), time_mother_foc_ch, Q) %*% mother_vec
        mother_pmf_cache[[cache_key]] <- mother_pmf_at_ys
      }
      # Use stored matrix for younger siblings survival
      U_prob <- u_prob_ys[[as.character(j)]]
      if (valid_conditions[j]) {
        # Use stored Q matrices for mother's reproduction at year "time_mother_ys_ch"
        fert_data <- Q_mother[[time_mother_ys_ch]]
        if (!is.null(fert_data) && age_mum_ys <= max_mothering_age) {
          # use the age index to get explicit Q mats frm the list
          age_idx <- age_to_index[[as.character(age_mum_ys)]] ## here fert_data[[age_index]] gives us Q( age reproduction; time_reproduction )
          if (!is.null(age_idx)) {
            Q_ys <- fert_data$newborn_ysis[[age_idx]]; Q_yb <- fert_data$newborn_ybro[[age_idx]] # matrices for repro females and males
            ys_newborns <- block_diag_function(list(Q_ys, Q_yb)) %*% mother_pmf_at_ys # newborns are mother --> fem offsp , male offsp
            pp <- U_prob %*% ys_newborns ## newborns survive to age s1
          } else { pp <- c(c(1, rep(0, Q - 1L)), c(1, rep(0, Q - 1L))) } ##
        } else { pp <- c(c(1, rep(0, Q - 1L)), c(1, rep(0, Q - 1L))) } ##
      } else { pp <- c(c(1, rep(0, Q - 1L)), c(1, rep(0, Q - 1L))) } ## if any of the conditions are not met we have 0 kin pmfs c(1, 00000000 etc)

      sisters_list[[j]] <- pp[Q_seq]; brothers_list[[j]] <- pp[Q_seq2] ## add age j to the list of age-specific pmfs for sis and bro
    }
    # total sisers/brothers are the convolutions of the age-specific pmfs
    tot_sis <- convoluion_nth(s1_range_len, sisters_list); tot_bro <- convoluion_nth(s1_range_len, brothers_list)
    if(combined_sex){
      dist_mat_mum[, i] <- convoluion_nth(2, list(tot_sis, tot_bro))
    }
    else{
      dist_mat_mum[, i] <- c(tot_sis, tot_bro) ## with probability rho_b1 the pmf fills the column representing age b1 of mother
    }
  }
  # times the pmfs by probabilities of ancestral events, and sum!
  matrix_result <- (dist_mat_mum * rho_probs_mat) %*% rep(1, ncol(dist_mat_mum))}
  return(matrix_result)
}
