#' Title Unconditional PMF for grandparents (Optimized)
#'
#' @param y age of Focal at present
#' @param s0_range Vector. age range of grandparent at present
#' @param mfvecs List. year list of age-specific survivorship for females
#' @param mmvecs List. year list of age-specific survivorship for males
#' @param ffvecs List. year list of age-specific fertilities for females
#' @param fmvecs List. year list of age-specific fertilities for males
#' @param Q Scalar. Life-time maximum kin-number
#' @param birth_ratio Scalar. Ratio of female to male births (e.g., 0.5)
#' @param time Scalar. Current time (year)
#'
#' @return Vector. PMF for the number-distribution of older aunts of age s1 when Focal is y
grandparents_PMF_optimized <- function(y, s0_range, mfvecs, mmvecs, ffvecs, fmvecs, Q, birth_ratio, time){

  # --- 1. PRE-CALCULATION AND INDEXING ---
  time_numeric <- as.numeric(time)
  time_mother_foc <- time_numeric - y
  time_mother_foc_ch <- as.character(time_mother_foc)

  # Calculate max fertile age once
  max_age_fertile <- which(ffvecs[[1]][["f_vec"]] > 0) %>% max()
  padding_time <- time_numeric - 2 * max_age_fertile

  # --- 2. TIME PADDING REFACTOR ---
  # Helper function to pad the demographic data lists
  pad_demographic_data <- function(d_vecs, padding_start_year) {
    if (padding_start_year > as.numeric(d_vecs[[1]][["year"]])) return(d_vecs)

    current_year <- as.numeric(d_vecs[[1]][["year"]])
    needed_padding <- current_year - padding_start_year
    pad_list <- vector("list", needed_padding)

    # Use the first element (oldest year) for static backcasting
    static_rate_element <- d_vecs[[1]]

    for (i in 1:needed_padding) {
      new_element <- static_rate_element
      new_element[["year"]] <- current_year - i
      pad_list[[i]] <- new_element
    }

    return(c(rev(pad_list), d_vecs))
  }

  if (padding_time < as.numeric(ffvecs[[1]][["year"]])) {
    mfvecs <- pad_demographic_data(mfvecs, padding_time)
    mmvecs <- pad_demographic_data(mmvecs, padding_time)
    ffvecs <- pad_demographic_data(ffvecs, padding_time)
    fmvecs <- pad_demographic_data(fmvecs, padding_time)
  }

  fvec1 <- ffvecs; fvec2 <- fmvecs; mvec1 <- mfvecs; mvec2 <- mmvecs

  time_dep_repro_probs <- prob_ages_parents(list(mvec1,mvec2), list(fvec1,fvec2), birth_ratio, FALSE, NULL)
  female_line <- time_dep_repro_probs[[1]]
  male_line <- time_dep_repro_probs[[2]]

  # Pre-calculate time lookup vectors (faster than list-to-vector conversion in loop)
  female_years <- as.character(sapply(female_line, '[[', "year"))
  male_years <- as.character(sapply(male_line, '[[', "year"))

  t_focal_born_index <- which(female_years == time_mother_foc_ch) # Index for mother of focal

  # unique avectors in C_q set
  scenarios <- list(
    "ff" = list(b1_line = female_line, b1_key = "mother_prob", b2_line = female_line, b2_key = "mother_prob", m_vec = mvec1, m_years = female_years),
    "fm" = list(b1_line = female_line, b1_key = "mother_prob", b2_line = male_line,   b2_key = "father_prob", m_vec = mvec2, m_years = male_years),
    "mf" = list(b1_line = male_line,   b1_key = "father_prob", b2_line = female_line, b2_key = "mother_prob", m_vec = mvec1, m_years = female_years),
    "mm" = list(b1_line = male_line,   b1_key = "father_prob", b2_line = male_line,   b2_key = "father_prob", m_vec = mvec2, m_years = male_years)
  )

  gran_vec <- e_vector(2, Q) # Assuming e_vector is needed
  list_a_unique <- list()
  for(avec in names(scenarios)){
      scen <- scenarios[[avec]]

      # Repro of Mother to Focal (age b1) and Grandmother to mother (age b2)
      probable_ages_of_b1 <- scen$b1_line[[t_focal_born_index]][[scen$b1_key]]
      actual_ages_of_b1 <- which(probable_ages_of_b1 > 0) - 1

      # Valid ages for b1
      if (length(actual_ages_of_b1) == 0) {
        return(list("pmf" = Matrix::Matrix(matrix(0, nrow = Q, ncol = 1), sparse = T), "line_of_acent" = avec))
      }

      # We only need the actual ages of b2, not the full b2 PMF vector yet
      b2_line_years <- as.character(sapply(scen$b2_line, '[[', "year"))

      # Assuming the max fertile age is consistent for the second lineage
      max_b2_age <- length(scen$b2_line[[t_focal_born_index]][[scen$b2_key]]) - 1
      actual_ages_of_b2 <- 0:max_b2_age # Assuming full range must be checked against later time-dep prob

      combs_df <- expand.grid(
        age_b1_focal = actual_ages_of_b1,
        age_b2_b1 = actual_ages_of_b2
      )

      # Joint Probability and Grandparent Current Age
      combs_df$prob_b1 <- probable_ages_of_b1[combs_df$age_b1_focal + 1]
      combs_df$time_b2_b1 <- time_numeric - (y + combs_df$age_b1_focal)

      # Calculate the PMF (prob_b2) for each unique time_b2_b1
      potential_times_when_b2_has_b1_ch <- as.character(unique(combs_df$time_b2_b1))

      # Map time to index for the second lineage (b2)
      b2_time_indices <- match(potential_times_when_b2_has_b1_ch, b2_line_years)

      # Pre-extract all necessary b2 PMFs
      b2_pmf_list <- lapply(b2_time_indices, function(i) {
        if (is.na(i)) return(numeric(max_b2_age + 1)) # Handle time outside data range
        scen$b2_line[[i]][[scen$b2_key]]
      })
      names(b2_pmf_list) <- potential_times_when_b2_has_b1_ch

      # Vectorized assignment of prob_b2
      combs_df$prob_b2 <- unlist(lapply(1:nrow(combs_df), function(i) {
        t_ch <- as.character(combs_df$time_b2_b1[i])
        age <- combs_df$age_b2_b1[i]
        b2_pmf_list[[t_ch]][age + 1]
      }))

      # Calculate the combined PMF (rho_probs)
      rho_probs_vec <- combs_df$prob_b1 * combs_df$prob_b2

      # Age range of gran so she's s0 now (current age of grandparent)
      combs_df$age_b2_range <- combs_df$age_b1_focal + combs_df$age_b2_b1 + y

      # Find combinations that fall into the desired s0_range
      index_list_gpars <- which(combs_df$age_b2_range %in% s0_range)

      # Initialize the distribution matrix for the PMFs
      dist_mat_gran <- Matrix::Matrix(matrix(0, nrow = Q, ncol = nrow(combs_df)), sparse = TRUE)

      if (length(index_list_gpars) > 0) {

        # Filter to only the relevant rows
        relevant_combs <- combs_df[index_list_gpars, ]

        U_prob_list <- lapply(1:nrow(relevant_combs), function(i) {
          row <- relevant_combs[i, ]
          time_gran_mother_ch <- as.character(row$time_b2_b1)
          # Assuming U_kin_death -- top-left QxQ block
          U_prob_full <- U_kin_death(row$age_b2_b1, row$age_b2_range - 1, list(scen$m_vec, scen$m_vec), time_gran_mother_ch, Q)
          return(U_prob_full[1:Q, 1:Q])
        })

        # Calculate the grandpars_pmf for each relevant combination
        grandpars_pmf_list <- lapply(U_prob_list, function(U_prob) {
          U_prob %*% gran_vec
        })

        # Fill the columns of the sparse matrix
        for(k in 1:length(index_list_gpars)) {
          col_index <- index_list_gpars[k]
          dist_mat_gran[, col_index] <- grandpars_pmf_list[[k]]
        }
      }

      # The result is the weighted sum of PMFs across all paths
      matrix_result <- dist_mat_gran %*% rho_probs_vec

      list_a_unique[[(1+length(list_a_unique))]] <- list("pmf" = matrix_result, "line_of_acent" = avec)
    }

  # FINAL CONVOLUTION ---

  # Separate by line of ascent
  pmfs_raw <- sapply(list_a_unique, function(x) as.matrix(x$pmf)) # Q x 4 matrix
  pmfs_list <- split(pmfs_raw, rep(1:ncol(pmfs_raw), each = nrow(pmfs_raw))) # Convert back to list of Qx1 vectors

  grandmothers_pmfs <- pmfs_list[c(1, 3)] # ff, mf
  grandfathers_pmfs <- pmfs_list[c(2, 4)] # fm, mm

  grandmothers <- convoluion_nth(2, grandmothers_pmfs)
  grandfathers <- convoluion_nth(2, grandfathers_pmfs)

  return(c(grandmothers, grandfathers))
}
