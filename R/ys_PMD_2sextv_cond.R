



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
ys_PMD_optimised_con <- function(y, mfvecs, mmvecs, ffvecs, fmvecs, Q, birth_ratio, time) {

  lenF <- which(ffvecs[[1]]$f_vec>0) %>% length()
  s1_range <- max(0, y - 1 - lenF) : (y - 1) ## prospective range of younger sister before conditioning on age of mother at Focal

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
  # Parental probs
  probable_ages_parenting <- prob_ages_parents(list(mfvecs, mmvecs), list(ffvecs, fmvecs), birth_ratio, filter = TRUE, time = time_mother_foc_ch)
  probable_ages_parenting <- probable_ages_parenting[[1]][["mother_prob"]] ## female dominance
  actual_ages_of_parenting <- which(probable_ages_parenting > 0) - 1L # R list issue (0 = 1 and so on)
  probable_ages_parenting1 <- probable_ages_parenting[actual_ages_of_parenting + 1L]

  ## To produce conditional death prob. | YS born ...
  ## we need mother to produce an younger sister: mother ages at Focal < n_max_fertile
  conditional_probable_ages_focal <- c(probable_ages_parenting1[1:(-1+length(probable_ages_parenting1))],0) / (1 - probable_ages_parenting1[length(probable_ages_parenting1)])
  conditional_actual_ages_of_focal <- actual_ages_of_parenting[1:(-1+length(actual_ages_of_parenting))]
  conditional_probable_ages_focal <- conditional_probable_ages_focal[1:(-1+length(conditional_probable_ages_focal))]
  n_conditional_ages <- length(conditional_actual_ages_of_focal) # number of summand terms to condition on

  rho_probs <- conditional_probable_ages_focal
  rho_probs <- matrix(rho_probs, nrow = Q2, ncol = n_conditional_ages, byrow = TRUE) # no need to be sparse here
  # Pre-allocate result matrix
  dist_mat_con <- Matrix::Matrix(matrix(0, nrow = Q2, ncol = n_conditional_ages), sparse = TRUE)
  dist_mat_con[1L, ] <- 1; dist_mat_con[1L + Q, ] <- 1
  dist_mat_born <- dist_mat_con

  # Create a sequence of times when mother had younger sibling: time - age sib
  time_mother_ys_values <- time_numeric - s1_range; time_mother_ys_ch_values <- as.character(time_mother_ys_values)

  ## For constructing the conditional PMFs
  I_0_mat <- diag(Q); I_0_mat[1,1] <- 0
  I_0_bd_mat <- block_diag_function(list(I_0_mat,I_0_mat))
  nuvec <- rep(1, Q)%*%t(e_vector(1, Q)); nu_mat <- block_diag_function(list(nuvec, nuvec))
  # create a list of Q matrices: period and age specific reproduction matrices (F in text)
  Q_mother <- new.env(hash = TRUE, size = length(unique(time_mother_ys_ch_values)))
  unique_times <- unique(time_mother_ys_ch_values)
  for (time_ch in unique_times) {
    lookup_result <- fvec_lookup[[time_ch]]
    if (!is.null(lookup_result)) {
      f_vec <- lookup_result$f_vec
      # Only compute for ages that are actually in actual_ages_of_mothering
      Q_sis_list <- vector("list", length(actual_ages_of_parenting))
      Q_bro_list <- vector("list", length(actual_ages_of_parenting))
      for (idx in seq_along(actual_ages_of_parenting)) {
        age <- actual_ages_of_parenting[idx]
        Q_sis_list[[idx]] <- Q_matrix(age, Q, f_vec, birth_ratio, sex_producer = "Female", sex_offspring = "Female")
        Q_bro_list[[idx]] <- Q_matrix(age, Q, f_vec, birth_ratio, sex_producer = "Female", sex_offspring = "Male")
      }
      Q_mother[[time_ch]] <- list(newborn_ysis = Q_sis_list, newborn_ybro = Q_bro_list, ages = actual_ages_of_parenting) # Q_mother a list of time and age and sex
    }
  }
  # Create age lookup for faster indexing
  age_to_index <- new.env(hash = TRUE, size = length(actual_ages_of_parenting))
  for (idx in seq_along(actual_ages_of_parenting)) {
    age_to_index[[as.character(actual_ages_of_parenting[idx])]] <- idx
  }
  # Cache mother PMFs to avoid recalculation
  mother_pmf_cache <- new.env(hash = TRUE, size = n_conditional_ages * s1_range_len)
  I_0_mat <- diag(Q); I_0_mat[1,1] <- 0
  I_0_bd_mat <- block_diag_function(list(I_0_mat,I_0_mat))
  nuvec <- rep(1, Q) %*% t(e_vector(1, Q)); nu_mat <- block_diag_function(list(nuvec, nuvec))
  for (i in seq_along(conditional_actual_ages_of_focal)) {
    mum_age_foc <- conditional_actual_ages_of_focal[i]
    sisters_vec <- rep(0, Q); brothers_vec <- rep(0, Q); pi_f <- 0; pi_m <- 0
    poss_mother <-  mum_age_foc + y - s1_range
    indx <- which(poss_mother %in% actual_ages_of_parenting)
    age_mum_ys_vec <- poss_mother[indx]
    s1_range_actual <- mum_age_foc + y - age_mum_ys_vec
    sisters_list <- vector("list", s1_range_actual %>% length()); brothers_list <- vector("list", s1_range_actual %>% length())
    time_mother_ys_values <- time_numeric - s1_range_actual
    time_mother_ys_ch_values <- as.character(time_mother_ys_values)
    # Get valid conditions for this row
    for (j in seq_along(s1_range_actual)) {
      s1 <- s1_range_actual[j]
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
      D_prob <- D_kin_death(0, s1 - 1L, list(mfvecs, mmvecs), time_mother_ys_ch, Q) %*% I_0_bd_mat
      # Use stored Q matrices for mother's reproduction at year "time_mother_ys_ch"
      fert_data <- Q_mother[[time_mother_ys_ch]]
      # use the age index to get explicit Q mats frm the list
      age_idx <- age_to_index[[as.character(age_mum_ys)]] ## here fert_data[[age_index]] gives us Q( age reproduction; time_reproduction )
      Q_ys <- fert_data$newborn_ysis[[age_idx]]; Q_yb <- fert_data$newborn_ybro[[age_idx]] # matrices for repro females and males
      ys_newborns <- block_diag_function(list(Q_ys, Q_yb)) %*% mother_pmf_at_ys # newborns are mother --> fem offsp , male offsp
      nu <- nu_mat %*% ys_newborns; nu1 <- 1/(1-nu);
      pi_1 <- (1 - nu[1]) * rep(1, Q); pi_2 <- (1 - nu[Q+1]) * rep(1, Q);
      pp <-  nu1 * (D_prob %*% ys_newborns) * c(pi_1, pi_2)
      pi_f <- pi_f + pi_1[1]; pi_m <- pi_m + pi_2[1];
      sisters_vec <- sisters_vec + pp[Q_seq]
      brothers_vec <- brothers_vec + pp[Q_seq2]## add age j to the list of age-specific pmfs for sis and bro
      sisters_list[[j]] <- ys_newborns[Q_seq]; brothers_list[[j]] <- ys_newborns[Q_seq2]
    }
    sisters_vec <- sisters_vec * (1/pi_f); brothers_vec <- brothers_vec * (1/pi_m)
    tot_sis <- convoluion_nth(s1_range_actual %>% length(), sisters_list)
    tot_bro <- convoluion_nth(s1_range_actual %>% length(), brothers_list)

    dist_mat_con[, i] <- c(sisters_vec, brothers_vec) ## with probability rho_b1 the pmf fills the column representing age b1 of mother
    dist_mat_born[, i] <- c(tot_sis, tot_bro) ## with probability rho_b1 the pmf fills the column representing age b1 of mother


  }
  matrix_result_cond_death <- (dist_mat_con * rho_probs) %*% rep(1, ncol(dist_mat_con))
  matrix_result_cond_born <- (dist_mat_born * rho_probs) %*% rep(1, ncol(dist_mat_born))
  return(list(matrix_result_cond_death , matrix_result_cond_born))
}
