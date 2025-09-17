

ya_PMF_optimised <- function(y, s1_range, mfvecs, mmvecs, ffvecs, fmvecs, Q, birth_ratio, time) {

  # Pre-compute constants
  Q_seq <- seq_len(Q)
  Q_seq2 <- (Q + 1L):(2L * Q)
  Q2 <- 2L * Q

  # Convert to numeric once
  time_numeric <- as.numeric(time)
  time_mother_foc <- time_numeric - y
  time_mother_foc_ch <- as.character(time_mother_foc)

  # Optimize padding with vectorized operations
  max_age_fertile <- max(which(ffvecs[[2]][["f_vec"]] > 0))
  padding_time <- time_numeric - 2L * max_age_fertile

  if (padding_time < as.numeric(ffvecs[[1]][["year"]])) {
    backcast_time <- as.numeric(ffvecs[[1]][["year"]]) - padding_time
    if (backcast_time > 0) {
      padding <- backcast_time

      # Faster padding creation using vectorized approach
      create_padding_fast <- function(base_list, yr_offset) {
        base_item <- base_list[[1]]
        base_year <- base_item[["year"]]

        # Pre-allocate list
        pad_list <- vector("list", padding + 1L)

        # Vectorized year calculation
        years <- base_year - (yr_offset + seq_len(padding + 1L) - 1L)

        for (i in seq_along(pad_list)) {
          pad_list[[i]] <- base_item
          pad_list[[i]][["year"]] <- years[i]
        }
        return(rev(pad_list))
      }

      # Apply padding
      pad_mv1 <- create_padding_fast(mfvecs, 1L)
      pad_mv2 <- create_padding_fast(mmvecs, 1L)
      pad_fv1 <- create_padding_fast(ffvecs, 1L)
      pad_fv2 <- create_padding_fast(fmvecs, 1L)

      mfvecs <- c(pad_mv1, mfvecs)
      mmvecs <- c(pad_mv2, mmvecs)
      ffvecs <- c(pad_fv1, ffvecs)
      fmvecs <- c(pad_fv2, fmvecs)
    }
  }

  # Pre-compute reproduction probabilities
  time_dep_repro_probs <- prob_ages_parents(list(mfvecs, mmvecs), list(ffvecs, fmvecs), birth_ratio, FALSE, NULL)
  female_line <- time_dep_repro_probs[[1]]
  male_line <- time_dep_repro_probs[[2]]

  # Optimized lookup using named vector instead of setNames
  years_char <- vapply(female_line, function(x) as.character(x[["year"]]), character(1))
  year_lookup <- seq_along(female_line)
  names(year_lookup) <- years_char

  # Pre-compute key values
  t_focal_born_index <- year_lookup[time_mother_foc_ch]
  probable_ages_of_b2 <- female_line[[t_focal_born_index]][["mother_prob"]]
  actual_ages_of_b2 <- which(probable_ages_of_b2 > 0) - 1L

  # Pre-compute gran vector
  gran_vec <- c(e_vector(2L, Q), e_vector(2L, Q))

  # Pre-allocate with correct size
  list_a_unique <- vector("list", 2L)

  # Pre-compute time-related values
  s1_range_len <- length(s1_range)
  time_gran_ya_values <- time_numeric - s1_range
  time_gran_ya_ch_values <- as.character(time_gran_ya_values)

  # Optimized caching using hash table approach
  unique_times <- unique(time_gran_ya_ch_values)
  f_vec_cache <- new.env(hash = TRUE, size = length(unique_times))

  for (time_val in unique_times) {
    idx <- year_lookup[time_val]
    if (!is.na(idx) && idx <= length(ffvecs)) {
      f_vec_cache[[time_val]] <- ffvecs[[idx]][["f_vec"]]
    }
  }

  # Pre-compute death probabilities with parallel processing if available
  if (requireNamespace("parallel", quietly = TRUE) && s1_range_len > 10) {
    cl <- parallel::makeCluster(min(4, parallel::detectCores() - 1))
    on.exit(parallel::stopCluster(cl), add = TRUE)

    U_prob_aunt_cache <- parallel::parLapply(cl, seq_along(s1_range), function(j) {
      s1 <- s1_range[j]
      time_gran_ya_ch <- time_gran_ya_ch_values[j]
      U_kin_death(0L, s1 - 1L, list(mfvecs, mmvecs), time_gran_ya_ch, Q)
    })
  } else {
    U_prob_aunt_cache <- lapply(seq_along(s1_range), function(j) {
      s1 <- s1_range[j]
      time_gran_ya_ch <- time_gran_ya_ch_values[j]
      U_kin_death(0L, s1 - 1L, list(mfvecs, mmvecs), time_gran_ya_ch, Q)
    })
  }

  # Process both sexes with optimized operations
  for (sex_idx in 1:2) {
    sex_type <- c("f", "m")[sex_idx]

    # Get probable ages based on sex
    if (sex_type == "f") {
      probable_ages_of_b1 <- female_line[[t_focal_born_index]][["mother_prob"]]
    } else {
      probable_ages_of_b1 <- male_line[[t_focal_born_index]][["father_prob"]]
    }

    actual_ages_of_b1 <- which(probable_ages_of_b1 > 0) - 1L
    combs_dt <- data.table::CJ(age_b1_focal = actual_ages_of_b1, age_b2_b1 = actual_ages_of_b2)
    # Vectorized operations with data.table
    combs_dt[, prob_mother := probable_ages_of_b1[age_b1_focal + 1L]]
    combs_dt[, time_b2_b1 := time_numeric - (y + age_b1_focal)]
    combs_dt[, time_b2_b1_ch := as.character(time_b2_b1)]
    combs_df <- as.data.frame(combs_dt)

    # Optimized probability lookup using vectorized operations
    unique_times_b2 <- unique(combs_df$time_b2_b1_ch)
    time_indices_b2 <- year_lookup[unique_times_b2]
    names(time_indices_b2) <- unique_times_b2

    # Pre-allocate prob_gran vector
    n_combs <- nrow(combs_df)
    prob_gran <- numeric(n_combs)

    # Vectorized probability assignment
    for (i in seq_len(n_combs)) {
      time_ch <- combs_df$time_b2_b1_ch[i]
      age_b2 <- combs_df$age_b2_b1[i]
      idx <- time_indices_b2[time_ch]
      if (!is.na(idx) && idx <= length(female_line)) {
        prob_gran[i] <- female_line[[idx]][["mother_prob"]][age_b2 + 1L]
      }
    }
    combs_df$prob_gran <- prob_gran

    # Optimized matrix operations using base R matrices
    prob_products <- combs_df$prob_mother * combs_df$prob_gran
    rho_probs_vec <- rep(prob_products, each = Q2)

    # Pre-allocate result matrix
    dist_mat_gran <- Matrix::Matrix(matrix(0, nrow = Q2, ncol = n_combs), sparse = TRUE)
    dist_mat_gran[c(1L, 1L + Q), ] <- 1

    # Extract vectors for vectorized operations
    b1_vals <- combs_df$age_b1_focal
    b2_vals <- combs_df$age_b2_b1
    time_gran_mother_ch_vals <- combs_df$time_b2_b1_ch

    # Pre-compute ages_gran_ya matrix
    ages_gran_ya_mat <- outer(b2_vals + b1_vals + y, s1_range, "-")

    # Optimized conditioning loop
    for (i in seq_len(n_combs)) {
      b_2con <- b2_vals[i]
      b_1con <- b1_vals[i]
      time_gran_mother_ch_i <- time_gran_mother_ch_vals[i]

      ages_gran_ya <- ages_gran_ya_mat[i, ]

      # Pre-allocate list_ya
      aunts_list <- vector("list", s1_range_len)
      uncles_list <- vector("list", s1_range_len)

      for (j in seq_along(s1_range)) {
        s1 <- s1_range[j]
        time_gran_ya_ch <- time_gran_ya_ch_values[j]
        age_gran_ya <- ages_gran_ya[j]

        # Use cached values
        U_prob_aunt <- U_prob_aunt_cache[[j]]
        f_vec <- f_vec_cache[[time_gran_ya_ch]]

        if (!is.null(f_vec) && (age_gran_ya %in% b2_vals) && (b_1con + y > s1)) {
          gran_pmf_at_ya <- U_kin_death(b_2con, age_gran_ya - 1L, list(mfvecs, mfvecs), time_gran_mother_ch_i, Q) %*% gran_vec
          Q_aunts <- Q_matrix(age_gran_ya, Q, f_vec, birth_ratio, sex_producer = "Female", sex_offspring = "Female")
          Q_uncles <- Q_matrix(age_gran_ya, Q, f_vec, birth_ratio, sex_producer = "Female", sex_offspring = "Male")
          younger_puncles <- block_diag_function(list(Q_aunts, Q_uncles)) %*% gran_pmf_at_ya
          pp <- U_prob_aunt %*% younger_puncles
        } else {
          pp <- c(c(1, rep(0, Q - 1L)), c(1, rep(0, Q - 1L)))
        }
        aunts_list[[j]] <- pp[Q_seq]; uncles_list[[j]] <- pp[Q_seq2]
      }

      # Optimized convolutions
      tot_aunts <- convoluion_nth(length(aunts_list), aunts_list)
      tot_uncles <- convoluion_nth(length(uncles_list), uncles_list)

      dist_mat_gran[, i] <- c(tot_aunts, tot_uncles)
    }

    # Optimized final matrix operations
    weighted_dist <- dist_mat_gran * Matrix::Matrix(matrix(prob_products, nrow = Q2, ncol = n_combs, byrow = TRUE), sparse = TRUE)
    matrix_result <- rowSums(weighted_dist)

    list_a_unique[[sex_idx]] <- matrix_result
  }

  # Extract results with integer indexing
  pmf_f_ff <- list_a_unique[[1L]][Q_seq]
  pmf_m_ff <- list_a_unique[[1L]][Q_seq2]
  pmf_f_mf <- list_a_unique[[2L]][Q_seq]
  pmf_m_mf <- list_a_unique[[2L]][Q_seq2]

  # Final convolutions
  fem_aunts <- convoluion_nth(2L, list(pmf_f_ff, pmf_f_mf))
  male_aunts <- convoluion_nth(2L, list(pmf_m_ff, pmf_m_mf))

  return(c(fem_aunts, male_aunts))
}
