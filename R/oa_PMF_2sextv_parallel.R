


#' Title Older aunts & uncles probability mass function
#'
#' @param y Scalar. Age of Focal individual
#' @param s1_range Vector. Age range of Focal's older aunts & uncles
#' @param mfvecs List. Time-dependent list of age-specific mortality rates for females
#' @param mmvecs List. Time-dependent list of age-specific mortality rates for males
#' @param ffvecs List. Time-dependent list of age-specific fertility rates for females
#' @param fmvecs List. Time-dependent list of age-specific fertility rates for males
#' @param Q Scalar. Maximum number of kin-type: here the maximum number of female/male older aunts & uncles (e.g., << Q aunts)
#' @param birth_ratio Scalar. Ratio of male to females born
#' @param time Character. The time-period at present which corresponds to Focal's age (e.g., Focal could be 10 in "2020")
#' @param combined_sex Boolean. If TRUE we combine aunts & uncles; if FALSE we return both vectors.
#'
#' @return Vector: if combined = TRUE and overll pmf of the number of older aunts & uncles; if FALSE separate pmfs for aunts & uncles
#' @export
#'
oa_PMF_optimised1 <- function(y, s1_range, mfvecs, mmvecs, ffvecs, fmvecs, Q, birth_ratio, time, n_cores) {

  # Extract results using efficient indexing
  Q_seq <- seq_len(Q); Q_seq2 <- (Q + 1):(2*Q)

  # Pre-compute all time variables once
  time_numeric <- as.numeric(time); time_mother_foc <- time_numeric - y; time_mother_foc_ch <- as.character(time_mother_foc)

  # Cache max fertile age calculation
  max_age_fertile <- max(which(ffvecs[[2]][["f_vec"]] > 0), which(fmvecs[[2]][["f_vec"]] > 0))


  # --- Internal Padding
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

  # --- Backcasting/Padding Time-Variant Rates ---
  first_year <- as.numeric(ffvecs[[1]][["year"]])
  padding_time <- time_numeric - 2 * max_age_fertile

  if (padding_time < first_year) {
    padding <- first_year - padding_time
    if (padding > 0) {
      mfvecs <- create_padding_optimized(mfvecs, padding)
      mmvecs <- create_padding_optimized(mmvecs, padding)
      ffvecs <- create_padding_optimized(ffvecs, padding)
      fmvecs <- create_padding_optimized(fmvecs, padding)
    }
  }

  # Pre-compute reproduction probabilities
  time_dep_repro_probs <- prob_ages_parents(list(mfvecs, mmvecs), list(ffvecs, fmvecs), birth_ratio, FALSE, NULL)
  female_line <- time_dep_repro_probs[[1]]; male_line <- time_dep_repro_probs[[2]]

  # Create lookup table for time indices (major optimization)
  year_lookup <- setNames(seq_along(female_line), sapply(female_line, function(x) as.character(x[["year"]])))
  t_focal_born_index <- year_lookup[time_mother_foc_ch]
  probable_ages_of_b2 <- female_line[[t_focal_born_index]][["mother_prob"]]
  actual_ages_of_b2 <- which(probable_ages_of_b2 > 0) - 1

  # Pre-allocate result structure
  list_a_unique <- vector("list", 2)

  # Pre-compute all time-related values outside loops
  s1_range_len <- length(s1_range)
  time_gran_oa_values <- time_numeric - s1_range
  time_gran_oa_ch_values <- as.character(time_gran_oa_values)

  # Create comprehensive lookup tables using base R
  unique_times <- unique(time_gran_oa_ch_values)
  newborn_oaunt_cache <- setNames(vector("list", length(unique_times)), unique_times)
  newborn_ounc_cache <- setNames(vector("list", length(unique_times)), unique_times)
  for(time_val in unique_times) {
    idx <- year_lookup[time_val]
    if(!is.na(idx) && idx <= length(ffvecs)) {
      newborn_oaunt_cache[[time_val]] <- fert_dists(ffvecs[[idx]][["f_vec"]], Q, birth_ratio, sex_producer = "Female", sex_offspring = "Female")
      newborn_ounc_cache[[time_val]] <- fert_dists(ffvecs[[idx]][["f_vec"]], Q, birth_ratio, sex_producer = "Female", sex_offspring = "Male")
    }
  }

  # Pre-compute death probabilities for all s1_range values
  U_prob_aunt_cache <- lapply(seq_along(s1_range), function(j) {
    s1 <- s1_range[j]
    time_gran_oa_ch <- time_gran_oa_ch_values[j]
    U_kin_death(0, s1-1, list(mfvecs, mmvecs), time_gran_oa_ch, Q)
  })

  # Create function to apply in parallel
  conditional_pmf_oa <- function(i) {
    # Conditional ages of mother and grandmother
    b_2con <- b2_vals[i]; b_1con <- b1_vals[i]
    time_gran_mother_ch_i <- time_gran_mother_ch_vals[i]
    # Calculate possible ages grandmother at older aunt
    ages_gran_a <- b_2con + b_1con - s1_range + y
    # convolution list of older lineage
    list_oa <- lapply(seq_along(s1_range), function(j) {
      s1 <- s1_range[j]
      time_gran_oa_ch <- time_gran_a_ch_values[j]
      age_gran_oa <- ages_gran_a[j]
      U_prob_aunt <- U_prob_aunt_cache[[j]]
      newborn_oaunt <- newborn_aunt_cache[[time_gran_oa_ch]]
      newborn_ounc <- newborn_unc_cache[[time_gran_oa_ch]]
      # check constraints
      if ((age_gran_oa %in% b2_vals && s1 > y + b_1con) && !is.null(newborn_oaunt) && (age_gran_oa+1) <= length(newborn_oaunt)) {
        older_aunt_at_birth <- newborn_oaunt[[(age_gran_oa+1)]]
        older_uncle_at_birth <- newborn_ounc[[(age_gran_oa+1)]]
        older_puncles <- c(older_aunt_at_birth, older_uncle_at_birth)
        pp <- U_prob_aunt %*% older_puncles
      } else {
        # Identity element for convolution (P(k=0)=1 for female and male kin)
        pp <- c(c(1, rep(0, Q-1)), c(1, rep(0, Q-1)))
      }
      return(list("aunts" = pp[Q_seq], "uncles" = pp[Q_seq2]))
    })
    oaunts_over_s1 <- lapply(list_oa, function(x){x[["aunts"]]})
    ouncles_over_s1 <- lapply(list_oa, function(x){x[["uncles"]]})
    tot_oaunts <- convoluion_nth(length(oaunts_over_s1), oaunts_over_s1)
    tot_ouncles <- convoluion_nth(length(ouncles_over_s1), ouncles_over_s1)

    return(c(tot_oaunts, tot_ouncles))
  }

  # Process both sexes in ancestral sequences -- we can go through mother and father to gran
  for(sex_idx in 1:2) {
    sex_type <- c("f", "m")[sex_idx]
    # Get probable ages based on sex
    probable_ages_of_b1 <- if(sex_type == "f") {
      female_line[[t_focal_born_index]][["mother_prob"]]
    } else {
      male_line[[t_focal_born_index]][["father_prob"]]
    }
    actual_ages_of_b1 <- which(probable_ages_of_b1 > 0) - 1
    # Create combinations
    combs_df <- expand.grid(age_b1_focal = actual_ages_of_b1, age_b2_b1 = actual_ages_of_b2, stringsAsFactors = FALSE)
    combs_df$prob_mother <- probable_ages_of_b1[combs_df$age_b1_focal + 1]
    combs_df$time_b2_b1 <- time_numeric - (y + combs_df$age_b1_focal)
    combs_df$time_b2_b1_ch <- as.character(combs_df$time_b2_b1)

    # times gran has mother/father
    unique_times_b2 <- unique(combs_df$time_b2_b1_ch)
    time_indices_b2 <- setNames(year_lookup[unique_times_b2], unique_times_b2)

    combs_df$prob_gran <- vapply(seq_len(nrow(combs_df)), function(i) {
      time_ch <- combs_df$time_b2_b1_ch[i]
      age_b2 <- combs_df$age_b2_b1[i]
      idx <- time_indices_b2[time_ch]
      if(!is.na(idx) && idx <= length(female_line)) {
        female_line[[idx]][["mother_prob"]][age_b2 + 1]
      } else {
        0
      }
    }, numeric(1))

    # Filter combinations with non-zero probability
    combs_df$prob_product <- combs_df$prob_mother * combs_df$prob_gran
    combs_df <- subset(combs_df, prob_product > 0)
    n_combs <- nrow(combs_df)
    if (n_combs == 0) {
      list_a_unique[[sex_idx]] <- Matrix::Matrix(matrix(0, nrow = Q2, ncol = 1), sparse = TRUE)
      next
    }
    # Extract variables needed by the cluster workers
    b1_vals <- combs_df$age_b1_focal; b2_vals <- combs_df$age_b2_b1
    time_gran_mother_ch_vals <- combs_df$time_b2_b1_ch
    prob_products <- combs_df$prob_product
    # Initialize Cluster
    cl <- parallel::makeCluster(n_cores)
    # Export required environment and functions to all nodes
    parallel::clusterExport(cl, varlist = c("Q", "Q_seq", "Q_seq2", "y", "s1_range", "mfvecs", "mmvecs",
                                            "b1_vals", "b2_vals", "time_gran_mother_ch_vals",
                                            "time_gran_a_ch_values", "gran_vec", "U_prob_aunt_cache",
                                            "newborn_aunt_cache", "newborn_unc_cache", "repo_gran",
                                            "birth_ratio", "conditional_pmf_calc", "convoluion_nth"),
                            envir = environment())
    # Export required packages and functions in R/folder
    parallel::clusterEvalQ(cl, {
      suppressPackageStartupMessages(library(Matrix))
      capture.output({
        r_files <- list.files("R/", pattern = "\\.R$", full.names = TRUE, recursive = TRUE)
        for(file in r_files) {
          tryCatch({
            source(file)
            #cat("Sourced:", file, "\n")
          }, error = function(e) {
            #cat("Error sourcing", file, ":", conditionMessage(e), "\n")
          })
        }
      })
    })
    # Run the parallel
    results_list <- parallel::parLapply(cl, seq_len(n_combs), conditional_pmf_oa)
    # Stop Cluster
    parallel::stopCluster(cl)
    # Recombine results
    if (any(sapply(results_list, is.null))) {
      warning("Some parallel calculation threads failed or returned NULL. Check environment setup.")
      results_list <- results_list[!sapply(results_list, is.null)]
      # Filter prob_products to match successful results if failures occurred
      successful_indices <- which(!sapply(results_list, is.null))
      prob_products <- prob_products[successful_indices]
      n_combs <- length(results_list)
    }

    dist_mat_gran <- do.call(cbind, results_list)
    # Final matrix operations
    rho_probs <- Matrix::Matrix(matrix(prob_products, nrow = 1), sparse = TRUE)
    rho_probs_mat <- Matrix::Matrix(matrix(1, nrow = Q2, ncol = 1), sparse = TRUE) %*% rho_probs
    matrix_result <- (rho_probs_mat * Matrix::Matrix(dist_mat_gran, sparse = TRUE)) %*% Matrix::Matrix(rep(1, n_combs), sparse = TRUE)
    list_a_unique[[sex_idx]] <- matrix_result # unique pmf for total (younger + older) aunts/uncles, from mother/fathers ancestor.
  }
  # Final convolutions over lines of ascent
  pmf_f_ff <- list_a_unique[[1]][Q_seq]
  pmf_m_ff <- list_a_unique[[1]][Q_seq2]
  pmf_f_mf <- list_a_unique[[2]][Q_seq]
  pmf_m_mf <- list_a_unique[[2]][Q_seq2]

  fem_aunts <- convoluion_nth(2, list(pmf_f_ff, pmf_f_mf))
  male_aunts <- convoluion_nth(2, list(pmf_m_ff, pmf_m_mf))
  return(c(fem_aunts, male_aunts))
}
