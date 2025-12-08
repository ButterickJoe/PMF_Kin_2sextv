
`%>%` <- magrittr::`%>%`

# Set up parallel backend once globally
setup_parallel <- function(n_workers = NULL) {
  if(is.null(n_workers)) {
    n_workers <- max(1, parallel::detectCores() - 1)
  }
  plan(multisession, workers = n_workers)
  registerDoFuture()
}


ya_PMF_optimal1 <- function(y, s1_range, mfvecs, mmvecs, ffvecs, fmvecs, Q, birth_ratio, time) {

  # Pre-compute constants
  Q_seq <- seq_len(Q)
  Q_seq2 <- (Q + 1):(2*Q)
  time_numeric <- as.numeric(time)
  time_mother_foc <- time_numeric - y
  time_mother_foc_ch <- as.character(time_mother_foc)

  # Cache max fertile age calculation with better logic
  max_age_fertile <- max(which(ffvecs[[2]][["f_vec"]] > 0))
  padding_time <- time_numeric - 2 * max_age_fertile

  # Optimize padding with vectorized operations
  if(padding_time < as.numeric(ffvecs[[1]][["year"]])) {
    backcast_time <- as.numeric(ffvecs[[1]][["year"]]) - padding_time
    if(backcast_time > 0) {
      padding <- backcast_time

      # Much faster padding creation - avoid repeated list operations
      create_efficient_padding <- function(base_list) {
        base_item <- base_list[[1]]
        base_year <- base_item[["year"]]

        # Vectorize year adjustments
        year_offsets <- seq_len(padding + 1)

        # Create all padding items at once
        pad_items <- lapply(year_offsets, function(offset) {
          item <- base_item
          item[["year"]] <- base_year - offset
          item
        })

        return(rev(pad_items))
      }

      # Apply to all vectors simultaneously
      pad_mv1 <- create_efficient_padding(mfvecs); pad_mv2 <- create_efficient_padding(mmvecs)
      pad_fv1 <- create_efficient_padding(ffvecs); pad_fv2 <- create_efficient_padding(fmvecs)

      # Use more efficient concatenation
      mfvecs <- c(pad_mv1, mfvecs); mmvecs <- c(pad_mv2, mmvecs); ffvecs <- c(pad_fv1, ffvecs); fmvecs <- c(pad_fv2, fmvecs)
    }
  }

  # Pre-compute reproduction probabilities
  time_dep_repro_probs <- prob_ages_parents(list(mfvecs, mmvecs), list(ffvecs, fmvecs), birth_ratio, FALSE, NULL)
  female_line <- time_dep_repro_probs[[1]]
  male_line <- time_dep_repro_probs[[2]]

  # Create optimized lookup table using vapply for speed
  year_lookup <- setNames(seq_along(female_line),
                          vapply(female_line, function(x) as.character(x[["year"]]), character(1)))

  t_focal_born_index <- year_lookup[time_mother_foc_ch]
  probable_ages_of_b2 <- female_line[[t_focal_born_index]][["mother_prob"]]
  actual_ages_of_b2 <- which(probable_ages_of_b2 > 0) - 1

  # Pre-compute gran vector once
  gran_vec <- c(e_vector(2, Q), e_vector(2, Q))

  # Pre-compute time-related values
  s1_range_len <- length(s1_range)
  time_gran_ya_values <- time_numeric - s1_range
  time_gran_ya_ch_values <- as.character(time_gran_ya_values)

  # Optimized f_vec_cache creation
  unique_times <- unique(time_gran_ya_ch_values)
  f_vec_cache <- setNames(vector("list", length(unique_times)), unique_times)

  # Vectorize cache population
  valid_indices <- year_lookup[unique_times]
  valid_mask <- !is.na(valid_indices) & valid_indices <= length(ffvecs)

  for(i in seq_along(unique_times)) {
    if(valid_mask[i]) {
      f_vec_cache[[unique_times[i]]] <- ffvecs[[valid_indices[i]]][["f_vec"]]
    }
  }

  # Parallel pre-computation of death probabilities
  U_prob_aunt_cache <- foreach(j = seq_along(s1_range)) %dopar% {
                                 source("R/U_matrix_tv_2sex.R")
                                 U_kin_death(0, s1_range[j]-1, list(mv1, mv2), time_gran_ya_ch_values[j], Q)
                               }

  # Pre-compute condition vectors for faster lookups
  b2_lookup <- setNames(rep(TRUE, length(actual_ages_of_b2)), actual_ages_of_b2)

  # Pre-allocate result structure
  list_a_unique <- foreach(sex_idx = 1:2) %dopar% {
    source("R/U_matrix_tv_2sex.R")
    source("R/Q_matrix_tv_2sex.R")
    source("R/fert_dist_poisson.R")

    sex_type <- c("f", "m")[sex_idx]

    # Get probable ages based on sex
    probable_ages_of_b1 <- if(sex_type == "f") {
      female_line[[t_focal_born_index]][["mother_prob"]]
    } else {
      male_line[[t_focal_born_index]][["father_prob"]]
    }

    actual_ages_of_b1 <- which(probable_ages_of_b1 > 0) - 1

    # Create combinations more efficiently
    n_b1 <- length(actual_ages_of_b1); n_b2 <- length(actual_ages_of_b2)

    # Pre-allocate and fill arrays directly (faster than expand.grid)
    age_b1_focal <- rep(actual_ages_of_b1, each = n_b2); age_b2_b1 <- rep(actual_ages_of_b2, times = n_b1)

    # Vectorized probability and time computations
    prob_mother <- rep(probable_ages_of_b1[actual_ages_of_b1 + 1], each = n_b2)
    time_b2_b1 <- time_numeric - (y + age_b1_focal)
    time_b2_b1_ch <- as.character(time_b2_b1)

    # Optimized probability lookup - eliminate vapply loop
    unique_times_b2 <- unique(time_b2_b1_ch)
    time_indices_b2 <- year_lookup[unique_times_b2]
    names(time_indices_b2) <- unique_times_b2

    # Vectorized probability assignment using match
    prob_gran <- numeric(length(time_b2_b1_ch))
    for(time_val in unique_times_b2) {
      mask <- time_b2_b1_ch == time_val
      idx <- time_indices_b2[time_val]
      if(!is.na(idx) && idx <= length(female_line)) {
        ages_subset <- age_b2_b1[mask]
        prob_gran[mask] <- female_line[[idx]][["mother_prob"]][ages_subset + 1]
      }
    }

    n_combs <- length(age_b1_focal)

    # Efficient sparse matrix creation
    prob_products <- prob_mother * prob_gran

    # Create sparse matrices more efficiently
    rho_probs_vec <- Matrix::Matrix(matrix(prob_products, nrow = 1, ncol = n_combs), sparse = TRUE)
    ones_2Q <- Matrix::Matrix(rep(1, 2*Q), nrow = 2*Q, ncol = 1, sparse = TRUE)
    rho_probs_mat <- ones_2Q %*% rho_probs_vec

    # Pre-allocate result matrix efficiently
    dist_mat_gran <- Matrix::sparseMatrix(i = rep(c(1, 1 + Q), each = n_combs), j = rep(seq_len(n_combs), 2), x = 1, dims = c(2*Q, n_combs))

    # Pre-compute condition checks outside the loop
    b1_plus_y <- age_b1_focal + y
    age_gran_ya_matrix <- outer(age_b2_b1 + age_b1_focal, s1_range, "-") + y

    # Main computation loop with better vectorization
    foreach::foreach(i = seq_len(n_combs)) %dopar% {
      source("R/U_matrix_tv_2sex.R")
      source("R/Q_matrix_tv_2sex.R")
      source("R/convolution_and_fourier.R")

      b_2con <- age_b2_b1[i]; b_1con <- age_b1_focal[i]
      time_gran_mother_ch_i <- time_b2_b1_ch[i]

      # Pre-compute all ages for this combination
      ages_gran_ya <- age_gran_ya_matrix[i, ]

      # Vectorized conditions check
      valid_conditions <- (b_1con + y > s1_range) & vapply(ages_gran_ya, function(age) !is.na(b2_lookup[as.character(age)]), logical(1))

      # Process valid s1 values
      list_ya <- foreach::foreach(j = seq_along(s1_range)) %dopar% {
        s1 <- s1_range[j]
        time_gran_ya_ch <- time_gran_ya_ch_values[j]
        age_gran_ya <- ages_gran_ya[j]

        # Use cached values
        U_prob_aunt <- U_prob_aunt_cache[[j]]
        f_vec <- f_vec_cache[[time_gran_ya_ch]]
        if(!is.null(f_vec) && valid_conditions[j]) {
          # Compute gran PMF
          gran_pmf_at_ya <- U_kin_death(b_2con, age_gran_ya-1, list(mfvecs, mfvecs), time_gran_mother_ch_i, Q) %*% gran_vec
          # Compute Q matrices
          Q_aunts <- Q_matrix(age_gran_ya, Q, f_vec, birth_ratio, sex_producer = "Female", sex_offspring = "Female")
          Q_uncles <- Q_matrix(age_gran_ya, Q, f_vec, birth_ratio, sex_producer = "Female", sex_offspring = "Male")
          younger_puncles <- block_diag_function(list(Q_aunts, Q_uncles)) %*% gran_pmf_at_ya
          pp <- U_prob_aunt %*% younger_puncles
        } else {
          pp <- c(c(1, rep(0, Q-1)), c(1, rep(0, Q-1)))
        }
        list("aunts" = pp[Q_seq], "uncles" = pp[Q_seq2])
      }
      aunts_over_s1 <- lapply(1:length(list_ya), function(x){list_ya[[x]][["aunts"]]})
      uncles_over_s1 <- lapply(1:length(list_ya), function(x){list_ya[[x]][["uncles"]]})
      tot_aunts <- convoluion_nth(length(aunts_over_s1), aunts_over_s1)
      tot_uncles <- convoluion_nth(length(uncles_over_s1), uncles_over_s1)
      dist_mat_gran[, i] <- c(tot_aunts, tot_uncles)
    }
    matrix_result <- as.vector( (rho_probs_mat * dist_mat_gran) %*% rep(1, ncol(dist_mat_gran)) )
    return(matrix_result)
  }

  # Final result for each (4 possible) lines of acent to: mother's mum/dad and father's mum/dad
  pmf_f_ff <- list_a_unique[[1]][Q_seq] ## aunts born from mother's mother
  pmf_m_ff <- list_a_unique[[1]][Q_seq2] ## uncles born from mother's mother
  pmf_f_mf <- list_a_unique[[2]][Q_seq] ## aunts born from father's mother
  pmf_m_mf <- list_a_unique[[2]][Q_seq2] ## uncles born from father's mother

  # Final convolutions
  fem_aunts <- convoluion_nth(2, list(pmf_f_ff, pmf_f_mf))
  male_aunts <- convoluion_nth(2, list(pmf_m_ff, pmf_m_mf))

  return(c(fem_aunts, male_aunts))
}


