


#' Title Older siblings probability mass function2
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
#'
os_PMD_optimised <- function(y, s1_range, mfvecs, mmvecs, ffvecs, fmvecs, Q, birth_ratio, time, combined_sex = FALSE) {
  # Check siblings are older than Focal
  if (y >= max(s1_range)) { stop("Older siblings have to be strictly older")  }
  # selecting males and females from the vectors!
  Q_seq <- seq_len(Q); Q_seq2 <- (Q + 1L):(2L * Q); Q2 <- 2L * Q
  max_s1 <- max(s1_range); s1_range_len <- length(s1_range) # max and length of ages of siblings
  # Convert time to numeric values, and establish year of Focal's birth. This grounds time-variations.
  time_numeric <- as.numeric(time); time_mother_foc <- time_numeric - y; time_mother_foc_ch <- as.character(time_mother_foc)
  # Do we need to pad years before our first time period -- i.e., the assumption of a stable demography before t_0
  # This can be avoided by extending "input data"
  first_year <- as.numeric(ffvecs[[1]][["year"]])
  boundary_time <- time_numeric - max_s1
  if (boundary_time < first_year) {
    backcast_time <- first_year - max_s1
    if (backcast_time > 0) {
      padding <- backcast_time
      create_padding_optimized <- function(base_list) {
        base_item <- base_list[[1]]; base_year <- base_item[["year"]]
        pad_list <- vector("list", padding + 1L)
        years <- base_year - seq_len(padding + 1L)
        for (i in seq_along(pad_list)) {
          pad_list[[i]] <- base_item; pad_list[[i]][["year"]] <- years[i]
        }
        return(rev(pad_list))
      }
      pad_mv1 <- create_padding_optimized(mfvecs); pad_mv2 <- create_padding_optimized(mmvecs)
      pad_fv1 <- create_padding_optimized(ffvecs); pad_fv2 <- create_padding_optimized(fmvecs)
      mfvecs <- c(pad_mv1, mfvecs); mmvecs <- c(pad_mv2, mmvecs); ffvecs <- c(pad_fv1, ffvecs); fmvecs <- c(pad_fv2, fmvecs)
    }
  }
  ######################################################### Now to the main function ########################################################################
  # Create time-dependent period fertility rates by age
  fvec_years <- vapply(ffvecs, function(x) as.character(x[["year"]]), character(1))
  fvec_lookup <- new.env(hash = TRUE, size = length(ffvecs))
  for (i in seq_along(ffvecs)) {
    fvec_lookup[[fvec_years[i]]] <- list(index = i, f_vec = ffvecs[[i]][["f_vec"]])
  }
  # Older siblings come via mother alone. So find the year when mother had these offspring
  probable_ages_result <- prob_ages_parents(list(mfvecs, mmvecs), list(ffvecs, fmvecs), birth_ratio, filter = TRUE, time = time_mother_foc_ch)
  probable_ages_of_mothering <- probable_ages_result[[1]][["mother_prob"]] ## female dominance
  actual_ages_of_mothering <- which(probable_ages_of_mothering > 0) - 1L # R list issue (0 = 1 and so on)
  n_ages <- length(actual_ages_of_mothering) # number of summand terms to condition on
  # the probabilities corresponding to mother being b1 at Focal's birth
  if(combined_sex){
    rho_probs <- probable_ages_of_mothering[actual_ages_of_mothering + 1L]
    rho_probs <- matrix(rho_probs, nrow = Q, ncol = n_ages, byrow = TRUE) # no need to be sparse here
    # Pre-allocate result matrix
    dist_mat_mum <- Matrix::Matrix(matrix(0, nrow = Q, ncol = n_ages), sparse = TRUE)
    dist_mat_mum[1L, ] <- 1
  }
  else{
    rho_probs <- probable_ages_of_mothering[actual_ages_of_mothering + 1L]
    rho_probs <- matrix(rho_probs, nrow = Q2, ncol = n_ages, byrow = TRUE) # no need to be sparse here
    # Pre-allocate result matrix
    dist_mat_mum <- Matrix::Matrix(matrix(0, nrow = Q2, ncol = n_ages), sparse = TRUE)
    dist_mat_mum[1L, ] <- 1; dist_mat_mum[1L + Q, ] <- 1
  }
  # Times when mother could have reproduced an older sister, given s1_range of their current age
  time_mother_os_values <- time_numeric - s1_range; time_mother_os_ch_values <- as.character(time_mother_os_values)
  # all ages mother could have had older sibling, given s1 in the s1_range, and b1 in fertile range
  age_matrix <- outer(actual_ages_of_mothering + y, s1_range, "-")
  u_prob_os <- new.env(hash = TRUE, size = s1_range_len)
  for (j in seq_along(s1_range)) {
    s1 <- s1_range[j]
    time_ch <- time_mother_os_ch_values[j]
    time_ch_d <- as.character(as.numeric(time_ch) + s1 - y)
    u_prob_os[[as.character(j)]] <- D_kin_death(s1 - y, s1 - 1L, list(mfvecs, mmvecs), time_ch_d, Q) %*%
                                    U_kin_death(0L, s1 - y - 1L, list(mfvecs, mmvecs), time_ch, Q) # each year * age combo -> different matrix
  }
  # store fertility distributions and survival probabilities (from different time-periods of birth)
  mother_off_pmfs <- new.env(hash = TRUE, size = length(unique(time_mother_os_ch_values)))
  unique_times <- unique(time_mother_os_ch_values)
  for (time_ch in unique_times) {
    lookup_result <- fvec_lookup[[time_ch]]
    if (!is.null(lookup_result)) {
      f_vec <- lookup_result$f_vec
      # here we have mother's offspring number probabilities (older siblings) by time-period when these happen and then by age of mother
      max_age <- length(f_vec)
      newborn_osis_all <- fert_dists(f_vec, Q, birth_ratio, sex_producer = "Female", sex_offspring = "Female")
      newborn_obro_all <- fert_dists(f_vec, Q, birth_ratio, sex_producer = "Female", sex_offspring = "Male")
      mother_off_pmfs[[time_ch]] <- list(newborn_osis = newborn_osis_all, newborn_obro = newborn_obro_all, max_age = max_age)
    }
  }
  # Summing over conditional ages of mother at Focal (b1)
  for (i in seq_len(n_ages)) {
    mum_age_foc <- actual_ages_of_mothering[i]
    age_mum_os_vec <- age_matrix[i, ] # vector of ages when mother could possibly have had an older sister, given her age at Focal
    # these are the conditional age-specifc pmfs for sisters and brothers. We take the convolution of each sex to find overall numbers
    sisters_list <- vector("list", s1_range_len); brothers_list <- vector("list", s1_range_len)
    # check that mother is fertile and sibling older than Focal!
    valid_conditions <- (y < s1_range) & (age_mum_os_vec %in% actual_ages_of_mothering)
    for (j in seq_along(s1_range)) {
      s1 <- s1_range[j]; age_mum_os <- age_mum_os_vec[j]; time_mother_os_ch <- time_mother_os_ch_values[j] # os age, mother age at os, time she gave birth os
      U_prob <- u_prob_os[[as.character(j)]] # prob os survives from birth to age s1
      if (valid_conditions[j]) {# only compute if there is a need to -- otherwise we have the empty event -- no offspring born
        fert_data <- mother_off_pmfs[[time_mother_os_ch]] # filter mothers offspring pmfs by year
        if (!is.null(fert_data) && age_mum_os <= fert_data$max_age) {
          n_os <- fert_data$newborn_osis[[1L + age_mum_os]]; n_ob <- fert_data$newborn_obro[[1L + age_mum_os]] # filter mothers offspring pmfs by age of mother

          older_sibs_at_birth <- c(n_os, n_ob) ## newborns

          pp <- U_prob %*% older_sibs_at_birth
        } else { pp <- c(c(1, rep(0, Q - 1L)), c(1, rep(0, Q - 1L))) }
      } else { pp <- c(c(1, rep(0, Q - 1L)), c(1, rep(0, Q - 1L))) }
      sisters_list[[j]] <- pp[Q_seq]; brothers_list[[j]] <- pp[Q_seq2] # extract female (sisters) and male (brothers)
    }
    # convolve the sex-and-age-specific pmfs to get total numbers
    tot_sis <- convoluion_nth(s1_range_len, sisters_list); tot_bro <- convoluion_nth(s1_range_len, brothers_list)
    if(combined_sex){
      dist_mat_mum[, i] <- convoluion_nth(2, list(tot_sis, tot_bro)) ## with probability rho_b1 the pmf fills the column representing age b1 of mother
    }
    else{dist_mat_mum[, i] <- c(tot_sis, tot_bro)} ## with probability rho_b1 the pmf fills the column representing age b1 of mother}
  }
  matrix_result <- (dist_mat_mum * rho_probs) %*% rep(1, ncol(dist_mat_mum)) # weighted sum over conditional probs of mother being b1
  return(matrix_result)
}
