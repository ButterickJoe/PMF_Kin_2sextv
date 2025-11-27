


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
os_PMD_optimised_con <- function(y, mfvecs, mmvecs, ffvecs, fmvecs, Q, birth_ratio, time) {

  lenF <- which(ffvecs[[1]]$f_vec>0) %>% length()
  s1_range <- (y + 1):(y + 3 + lenF) ## prospective range of older sister before conditioning on age of mother at Focal

  # For extraction of vectors!
  Q_seq <- seq_len(Q); Q_seq2 <- (Q + 1L):(2L * Q); Q2 <- 2L * Q
  max_s1 <- max(s1_range); s1_range_len <- length(s1_range) # max and length of ages of siblings
  # Convert time to numeric values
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
  # Parental probs
  probable_ages_parenting <- prob_ages_parents(list(mfvecs, mmvecs), list(ffvecs, fmvecs), birth_ratio, filter = TRUE, time = time_mother_foc_ch)
  probable_ages_parenting <- probable_ages_parenting[[1]][["mother_prob"]] ## female dominance
  actual_ages_of_parenting <- which(probable_ages_parenting > 0) - 1L # R list issue (0 = 1 and so on)
  probable_ages_parenting1 <- probable_ages_parenting[actual_ages_of_parenting + 1L]
  ## To produce conditional death probs we need mother to produce an older sister: ages at Fcoal > n_min
  conditional_probable_ages_focal <- c(0, probable_ages_parenting1[2:length(probable_ages_parenting1)]) / (1 - probable_ages_parenting1[1])
  conditional_actual_ages_of_focal <- actual_ages_of_parenting[2:length(actual_ages_of_parenting)]
  conditional_probable_ages_focal <- conditional_probable_ages_focal[2:length(conditional_probable_ages_focal)]

  n_conditional_ages <- length(conditional_actual_ages_of_focal) # number of summand terms to condition on
  # the probabilities corresponding to mother being b1 at Focal's birth

  rho_probs <- conditional_probable_ages_focal
  rho_probs <- matrix(rho_probs, nrow = Q2, ncol = n_conditional_ages, byrow = TRUE) # no need to be sparse here
  # Pre-allocate result matrix
  dist_mat_con <- Matrix::Matrix(matrix(0, nrow = Q2, ncol = n_conditional_ages), sparse = TRUE)
  dist_mat_con[1L, ] <- 1; dist_mat_con[1L + Q, ] <- 1
  dist_mat_born <- dist_mat_con

  time_mother_os_values <- time_numeric - s1_range; time_mother_os_ch_values <- as.character(time_mother_os_values)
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
  I_0_mat <- diag(Q); I_0_mat[1,1] <- 0
  I_0_bd_mat <- block_diag_function(list(I_0_mat,I_0_mat))
  nuvec <- rep(1, Q) %*% t(e_vector(1, Q)); nu_mat <- block_diag_function(list(nuvec, nuvec))
 "d_prob_os <- new.env(hash = TRUE, size = length(s1_range))
  u_prob_os <- new.env(hash = TRUE, size = length(s1_range))
  for (j in seq_along(s1_range)) {
    s1 <- s1_range[j]
    time_mother_os_ch <- time_mother_os_ch_values[j]
    time_ch_d <- as.character(as.numeric(time_mother_os_ch) + s1 - y)
    u_prob_os[[as.character(j)]] <- U_kin_death(0L, s1 - y - 1L, list(mfvecs, mmvecs), time_mother_os_ch, Q)
    d_prob_os[[as.character(j)]] <- D_kin_death(s1 - y, s1 - 1L, list(mfvecs, mmvecs), time_ch_d, Q) %*%
                                    I_0_bd_mat %*% U_kin_death(0L, s1 - y - 1L, list(mfvecs, mmvecs), time_mother_os_ch, Q)

  }
  "
  # Summing over conditional ages of mother at Focal (b1)
  for (i in seq_along(conditional_actual_ages_of_focal)) {
    mum_age_foc <- conditional_actual_ages_of_focal[i]
    sisters_vec <- rep(0, Q); brothers_vec <- rep(0, Q); pi_f <- 0; pi_m <- 0
    poss_mother <-  mum_age_foc + y - s1_range
    indx <- which(poss_mother %in% actual_ages_of_parenting)
    age_mum_os_vec <- poss_mother[indx]
    s1_range_actual <- mum_age_foc + y - age_mum_os_vec
    time_mother_os_values <- time_numeric - s1_range_actual
    time_mother_os_ch_values <- as.character(time_mother_os_values)

    sisters_list <- vector("list", s1_range_actual %>% length()); brothers_list <- vector("list", s1_range_actual %>% length())

    for (j in seq_along(s1_range_actual)) {

      s1 <- s1_range_actual[j]; age_mum_os <- age_mum_os_vec[j];
      time_mother_os_ch <- time_mother_os_ch_values[j] # os age, mother age at os, time she gave birth os
      time_ch_d <- as.character(as.numeric(time_ch) + s1 - y)

      fert_data <- mother_off_pmfs[[time_mother_os_ch]]
        n_os <- fert_data$newborn_osis[[1L + age_mum_os]]
        n_ob <- fert_data$newborn_obro[[1L + age_mum_os]] # filter mothers offspring pmfs by age of mother

        older_sibs_at_birth <- c(n_os, n_ob) ## newborns
        nu <- nu_mat %*% U_kin_death(0L, s1 - y - 1L, list(mfvecs, mmvecs), time_mother_os_ch, Q) %*% older_sibs_at_birth
        #nu <- nu_mat %*% (u_prob_os[[as.character(j)]]) %*% older_sibs_at_birth
        nu1 <- 1/(1-nu); pi_1 <- (1 - nu[1]) * rep(1, Q); pi_2 <- (1 - nu[Q+1]) * rep(1, Q);
        pp <-  c(pi_1, pi_2) * nu1 * (D_kin_death(s1 - y, s1 - 1L, list(mfvecs, mmvecs), time_ch_d, Q) %*% I_0_bd_mat %*% U_kin_death(0L, s1 - y - 1L, list(mfvecs, mmvecs), time_mother_os_ch, Q) %*% older_sibs_at_birth)
        #pp <- nu1 * c(pi_1,pi_2) * (d_prob_os[[as.character(j)]]) %*% older_sibs_at_birth
        pi_f <- pi_f + pi_1[1]; pi_m <- pi_m + pi_2[1];

      sisters_vec <- sisters_vec + pp[Q_seq]
      brothers_vec <- brothers_vec + pp[Q_seq2] # extract female (sisters) and male (brothers)
      sisters_list[[j]] <- n_os; brothers_list[[j]] <- n_ob
    }
    # convolve the sex-and-age-specific pmfs to get total numbers (newborn -- ever existed)
    tot_sis <- convoluion_nth(s1_range_actual %>% length(), sisters_list)
    tot_bro <- convoluion_nth(s1_range_actual %>% length(), brothers_list)

    ## conditional deaths
    sisters_vec <- sisters_vec / pi_f; brothers_vec <- brothers_vec / pi_m

    dist_mat_con[, i] <- c(sisters_vec, brothers_vec) ## with probability rho_b1 the pmf fills the column representing age b1 of mother
    dist_mat_born[, i] <- c(tot_sis, tot_bro)
    }

    matrix_result_cond_death <- (dist_mat_con * rho_probs) %*% rep(1, ncol(dist_mat_con))
    matrix_result_cond_born <- (dist_mat_born * rho_probs) %*% rep(1, ncol(dist_mat_born))

    return(list(matrix_result_cond_death , matrix_result_cond_born))
}

