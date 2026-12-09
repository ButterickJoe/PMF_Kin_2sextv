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
#' Title Younger siblings conditional probability of death function (updated lineage)
#'
#' @param y Scalar. Age of Focal individual
#' @param mfvecs List. Time-dependent list of age-specific mortality rates for females
#' @param mmvecs List. Time-dependent list of age-specific mortality rates for males
#' @param ffvecs List. Time-dependent list of age-specific fertility rates for females
#' @param fmvecs List. Time-dependent list of age-specific fertility rates for males
#' @param Q Scalar. Block length / kin-count dimension
#' @param birth_ratio Scalar. Ratio of male to females born
#' @param time Character or numeric. Current time period corresponding to Focal age y
#'
#' @return List containing conditional death pmf and conditional born pmf
#' @export
#' Title Younger siblings conditional probability of death function (updated lineage)
#'
#' @param y Scalar. Age of Focal individual
#' @param mfvecs List. Time-dependent list of age-specific mortality rates for females
#' @param mmvecs List. Time-dependent list of age-specific mortality rates for males
#' @param ffvecs List. Time-dependent list of age-specific fertility rates for females
#' @param fmvecs List. Time-dependent list of age-specific fertility rates for males
#' @param Q Scalar. Maximum number of kin-type (block dimension in Q_matrix / D_kin_death)
#' @param birth_ratio Scalar. Ratio of male to females born
#' @param time Character or numeric. The time-period at present corresponding to Focal age y
#'
#' @return List of two vectors/matrices: conditional death pmf and conditional born pmf
#' @export
ys_PMD_optimised_con_IND <- function(y, mfvecs, mmvecs, ffvecs, fmvecs, Q, birth_ratio, time) {
  lenF <- which(ffvecs[[1]]$f_vec > 0) %>% length()
  s1_range <- max(0, y - 1L - lenF):(y - 1L)

  Q_seq <- seq_len(Q)
  Q_seq2 <- (Q + 1L):(2L * Q)
  Q2 <- 2L * Q
  s1_range_len <- length(s1_range)

  time_numeric <- as.numeric(time)
  time_mother_foc <- time_numeric - y
  time_mother_foc_ch <- as.character(time_mother_foc)

  first_year <- as.numeric(ffvecs[[1]][["year"]])
  boundary_time <- time_numeric - y
  if (boundary_time < first_year) {
    backcast_time <- first_year - y
    if (backcast_time > 0) {
      padding <- backcast_time
      create_padding_optimized <- function(base_list) {
        base_item <- base_list[[1]]
        base_year <- base_item[["year"]]
        pad_list <- vector("list", padding + 1L)
        years <- base_year - seq_len(padding + 1L)
        for (i in seq_along(pad_list)) {
          pad_list[[i]] <- base_item
          pad_list[[i]][["year"]] <- years[i]
        }
        rev(pad_list)
      }
      mfvecs <- c(create_padding_optimized(mfvecs), mfvecs)
      mmvecs <- c(create_padding_optimized(mmvecs), mmvecs)
      ffvecs <- c(create_padding_optimized(ffvecs), ffvecs)
      fmvecs <- c(create_padding_optimized(fmvecs), fmvecs)
    }
  }

  mother_alive_vec <- c(e_vector(2L, Q), e_vector(2L, Q))
  mother_dead_vec  <- c(e_vector(1L, Q), e_vector(1L, Q))

  fvec_years <- vapply(ffvecs, function(x) as.character(x[["year"]]), character(1))
  fvec_lookup <- new.env(hash = TRUE, size = length(ffvecs))
  for (i in seq_along(ffvecs)) {
    fvec_lookup[[fvec_years[i]]] <- list(index = i, f_vec = ffvecs[[i]][["f_vec"]])
  }

  probable_ages_parenting <- prob_ages_parents(
    list(mfvecs, mmvecs), list(ffvecs, fmvecs),
    birth_ratio, filter = TRUE, time = time_mother_foc_ch
  )[[1]][["mother_prob"]]

  actual_ages_of_parenting <- which(probable_ages_parenting > 0) - 1L
  max_mothering_age <- max(actual_ages_of_parenting)
  probable_ages_parenting1 <- probable_ages_parenting[actual_ages_of_parenting + 1L]

  conditional_probable_ages_focal <- c(probable_ages_parenting1[seq_len(length(probable_ages_parenting1) - 1L)], 0) /
    (1 - probable_ages_parenting1[length(probable_ages_parenting1)])
  conditional_actual_ages_of_focal <- actual_ages_of_parenting[seq_len(length(actual_ages_of_parenting) - 1L)]
  conditional_probable_ages_focal <- conditional_probable_ages_focal[seq_len(length(conditional_probable_ages_focal) - 1L)]
  n_conditional_ages <- length(conditional_actual_ages_of_focal)

  rho_probs <- matrix(conditional_probable_ages_focal, nrow = Q2, ncol = n_conditional_ages, byrow = TRUE)
  dist_mat_con  <- Matrix::Matrix(matrix(0, nrow = Q2, ncol = n_conditional_ages), sparse = TRUE)
  dist_mat_born <- Matrix::Matrix(matrix(0, nrow = Q2, ncol = n_conditional_ages), sparse = TRUE)

  I_0_mat <- diag(Q)
  I_0_mat[1L, 1L] <- 0
  I_0_bd_mat <- block_diag_function(list(I_0_mat, I_0_mat))
  nuvec <- rep(1, Q) %*% t(e_vector(1L, Q))
  nu_mat <- block_diag_function(list(nuvec, nuvec))

  time_mother_ys_ch_all <- as.character(time_numeric - s1_range)
  Q_mother <- new.env(hash = TRUE, size = length(unique(time_mother_ys_ch_all)))
  for (time_ch in unique(time_mother_ys_ch_all)) {
    lookup_result <- fvec_lookup[[time_ch]]
    if (!is.null(lookup_result)) {
      f_vec <- lookup_result$f_vec
      Q_sis_list <- vector("list", length(actual_ages_of_parenting))
      Q_bro_list <- vector("list", length(actual_ages_of_parenting))
      for (idx in seq_along(actual_ages_of_parenting)) {
        age <- actual_ages_of_parenting[idx]
        Q_sis_list[[idx]] <- Q_matrix(age, Q, f_vec, birth_ratio, sex_producer = "Female", sex_offspring = "Female")
        Q_bro_list[[idx]] <- Q_matrix(age, Q, f_vec, birth_ratio, sex_producer = "Female", sex_offspring = "Male")
      }
      Q_mother[[time_ch]] <- list(newborn_ysis = Q_sis_list, newborn_ybro = Q_bro_list, ages = actual_ages_of_parenting)
    }
  }

  age_to_index <- new.env(hash = TRUE, size = length(actual_ages_of_parenting))
  for (idx in seq_along(actual_ages_of_parenting)) {
    age_to_index[[as.character(actual_ages_of_parenting[idx])]] <- idx
  }

  surv_cache <- new.env(hash = TRUE, size = n_conditional_ages * (max_mothering_age + 2L))
  get_mother_surv <- function(b1, target_age) {
    if (target_age <= b1) return(1.0)
    key <- paste(b1, target_age, sep = "_")
    val <- surv_cache[[key]]
    if (is.null(val)) {
      pmf <- U_kin_death(b1, target_age - 1L, list(mfvecs, mmvecs), time_mother_foc_ch, Q) %*% mother_alive_vec
      val <- as.numeric(pmf[2L])
      surv_cache[[key]] <- val
    }
    val
  }

  for (i in seq_len(n_conditional_ages)) {
    mum_age_foc <- conditional_actual_ages_of_focal[i]
    poss_mother <- mum_age_foc + y - s1_range
    indx <- which(poss_mother %in% actual_ages_of_parenting)
    age_mum_ys_vec <- poss_mother[indx]
    s1_range_actual <- mum_age_foc + y - age_mum_ys_vec
    n_s1 <- length(s1_range_actual)

    if (n_s1 == 0L) {
      dist_mat_con[1L, i] <- 1
      dist_mat_con[1L + Q, i] <- 1
      dist_mat_born[1L, i] <- 1
      dist_mat_born[1L + Q, i] <- 1
      next
    }

    time_mother_ys_ch_values <- as.character(time_numeric - s1_range_actual)

    D_prob_list <- vector("list", n_s1)
    for (j in seq_len(n_s1)) {
      D_prob_list[[j]] <- D_kin_death(0, s1_range_actual[j] - 1L, list(mfvecs, mmvecs), time_mother_ys_ch_values[j], Q) %*% I_0_bd_mat
    }

    d_grid <- mum_age_foc:(max_mothering_age + 1L)
    n_d <- length(d_grid)
    d_probs <- numeric(n_d)
    for (k in seq_len(n_d)) {
      d_val <- d_grid[k]
      s_curr <- get_mother_surv(mum_age_foc, d_val)
      if (k < n_d) {
        s_next <- get_mother_surv(mum_age_foc, d_val + 1L)
        d_probs[k] <- max(0.0, s_curr - s_next)
      } else {
        d_probs[k] <- max(0.0, s_curr)
      }
    }

    acc_con_f  <- rep(0, Q); acc_con_m  <- rep(0, Q)
    acc_born_f <- rep(0, Q); acc_born_m <- rep(0, Q)
    norm_f <- 0.0; norm_m <- 0.0

    for (k in seq_len(n_d)) {
      w_d <- d_probs[k]
      if (w_d <= 0) next
      d_f <- d_grid[k]

      sisters_vec <- rep(0, Q)
      brothers_vec <- rep(0, Q)
      pi_f <- 0.0
      pi_m <- 0.0
      sisters_list <- vector("list", n_s1)
      brothers_list <- vector("list", n_s1)

      for (j in seq_len(n_s1)) {
        age_mum_ys <- age_mum_ys_vec[j]
        time_mother_ys_ch <- time_mother_ys_ch_values[j]
        D_prob <- D_prob_list[[j]]

        fert_data <- Q_mother[[time_mother_ys_ch]]
        age_idx <- age_to_index[[as.character(age_mum_ys)]]
        Q_ys <- fert_data$newborn_ysis[[age_idx]]
        Q_yb <- fert_data$newborn_ybro[[age_idx]]

        mum_state <- if (d_f > age_mum_ys) mother_alive_vec else mother_dead_vec
        ys_newborns <- block_diag_function(list(Q_ys, Q_yb)) %*% mum_state

        nu <- as.vector(nu_mat %*% ys_newborns)
        p_pos_f <- max(0.0, 1.0 - nu[1L])
        p_pos_m <- max(0.0, 1.0 - nu[Q + 1L])

        nu1 <- ifelse(nu < 1.0, 1.0 / (1.0 - nu), 0.0)
        pi_1 <- p_pos_f * rep(1, Q)
        pi_2 <- p_pos_m * rep(1, Q)
        pp <- as.vector(nu1 * (D_prob %*% ys_newborns) * c(pi_1, pi_2))

        pi_f <- pi_f + p_pos_f
        pi_m <- pi_m + p_pos_m
        sisters_vec <- sisters_vec + pp[Q_seq]
        brothers_vec <- brothers_vec + pp[Q_seq2]

        sisters_list[[j]] <- as.vector(ys_newborns[Q_seq])
        brothers_list[[j]] <- as.vector(ys_newborns[Q_seq2])
      }

      tot_sis <- as.vector(convoluion_nth(n_s1, sisters_list))
      tot_bro <- as.vector(convoluion_nth(n_s1, brothers_list))

      p_any_f <- max(0.0, 1.0 - tot_sis[1L])
      p_any_m <- max(0.0, 1.0 - tot_bro[1L])

      if (pi_f > 0 && p_any_f > 0) {
        acc_con_f  <- acc_con_f  + (w_d * p_any_f) * (sisters_vec / pi_f)
        acc_born_f <- acc_born_f + (w_d * p_any_f) * tot_sis
        norm_f <- norm_f + (w_d * p_any_f)
      }
      if (pi_m > 0 && p_any_m > 0) {
        acc_con_m  <- acc_con_m  + (w_d * p_any_m) * (brothers_vec / pi_m)
        acc_born_m <- acc_born_m + (w_d * p_any_m) * tot_bro
        norm_m <- norm_m + (w_d * p_any_m)
      }
    }

    if (norm_f > 0) {
      acc_con_f  <- acc_con_f  / norm_f
      acc_born_f <- acc_born_f / norm_f
    } else {
      acc_con_f[1L] <- 1; acc_born_f[1L] <- 1
    }

    if (norm_m > 0) {
      acc_con_m  <- acc_con_m  / norm_m
      acc_born_m <- acc_born_m / norm_m
    } else {
      acc_con_m[1L] <- 1; acc_born_m[1L] <- 1
    }

    dist_mat_con[, i]  <- c(acc_con_f, acc_con_m)
    dist_mat_born[, i] <- c(acc_born_f, acc_born_m)
  }

  matrix_result_cond_death <- (dist_mat_con * rho_probs) %*% rep(1, ncol(dist_mat_con))
  matrix_result_cond_born  <- (dist_mat_born * rho_probs) %*% rep(1, ncol(dist_mat_born))

  list(matrix_result_cond_death, matrix_result_cond_born)
}
