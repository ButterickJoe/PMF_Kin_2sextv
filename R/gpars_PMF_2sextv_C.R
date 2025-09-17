

future::plan("multisession", workers = 10)
`%do%` <- foreach::`%do%`

#' Title Unconditional PMF for grandparents
#'
#' @param y age of Focal at present
#' @param s0_range Vector. age range of grandparent at present
#' @param mfvecs List. year list of age-specific survivorship for females
#' @param mmvecs List. year list of age-specific survivorship for males
#' @param ffvecs List. year list of age-specific fertilities for females
#' @param fmvecs List. year list of age-specific fertilities for males
#' @param Q Scalar. Life-time maximum kin-number
#'
#' @return Vector. PMF for the number-distribution of older aunts of age s1 when Focal is y
#'
grandparents_PMF_cantorSpace  <- function(y, s0_range, mfvecs, mmvecs, ffvecs, fmvecs, Q, birth_ratio, time){

  time_mother_foc <- as.numeric(time) - y ##
  time_mother_foc_ch <- as.character(time_mother_foc) ##
  time_numeric <- as.numeric(time)
  max_age_fertile <- which(ffvecs[[2]][["f_vec"]] > 0)%>%max()
  padding_time <- time_numeric - 2*max_age_fertile
  ## the below extends the t_0 boundary to static rates iff current time
  ## we simply atime_dep_repro_probsend to the beginning of the lists the first demographic rates and update year to year - 1
  ## E.g., 1950 -> 1949 -> 1948 (but we maintain the 1950 rates)
  if(padding_time < as.numeric(ffvecs[[1]][["year"]])){
    mv11 <- mfvecs; mv22 <- mmvecs; fv11 <- ffvecs; fv22 <- fmvecs
    backcast_time <-  as.numeric(ffvecs[[1]][["year"]]) - padding_time
    pad_fv1 <- list(); pad_fv2 <- list(); pad_mv1 <- list(); pad_mv2 <- list()
    if(backcast_time > 0 ){
      padding <- backcast_time
      yr_back <- 1
      while(padding >= 0){
        to_add_mft <- mv11[[1]]; to_add_mmt <- mv22[[1]]; to_add_fft <- fv11[[1]]; to_add_fmt <- fv22[[1]]
        to_add_mft[["year"]] <- to_add_mft[["year"]] - yr_back; to_add_mmt[["year"]] <- to_add_mmt[["year"]] - yr_back
        to_add_fft[["year"]] <- to_add_fft[["year"]] - yr_back; to_add_fmt[["year"]] <- to_add_fmt[["year"]] - yr_back
        pad_mv1[[(1+length(pad_mv1))]] <- to_add_mft; pad_mv2[[(1+length(pad_mv2))]] <- to_add_mmt
        pad_fv1[[(1+length(pad_fv1))]] <- to_add_fft; pad_fv2[[(1+length(pad_fv2))]] <- to_add_fmt
        padding <- padding - 1; yr_back <- yr_back + 1
      }
      pad_mv1 <- rev(pad_mv1); pad_mv2 <- rev(pad_mv2); pad_fv1 <- rev(pad_fv1); pad_fv2 <- rev(pad_fv2)
    }
    mfvecs <- c(pad_mv1, mfvecs); mmvecs <- c(pad_mv2, mmvecs); ffvecs <- c(pad_fv1, ffvecs); fmvecs <- c(pad_fv2, fmvecs)
  }
  fvec1 <- ffvecs; fvec2 <- fmvecs; mvec1 <- mfvecs; mvec2 <- mmvecs

  time_dep_repro_probs <- prob_ages_parents(list(mvec1,mvec2), list(fvec1,fvec2), birth_ratio, FALSE, NULL)
  female_line <- time_dep_repro_probs[[1]]
  male_line <- time_dep_repro_probs[[2]]
  t_focal_born_index <- which(lapply(1:length(female_line), function(x){female_line[[x]][["year"]]}) == time_mother_foc_ch)
  gran_vec <- e_vector(2, Q)
  list_a_unique <- list()
  foreach::foreach(avec = c("ff","fm","mf","mm"))%do%{
    if(avec == "ff"){
      probable_ages_of_b1 <- female_line[[t_focal_born_index]][["mother_prob"]]
      probable_ages_of_b2 <- female_line[[t_focal_born_index]][["mother_prob"]]
      second_lineage <- female_line; pstring <- "mother_prob"; mv <- mvec1
      }
    else if(avec == "fm"){
      probable_ages_of_b1 <- female_line[[t_focal_born_index]][["mother_prob"]]
      probable_ages_of_b2 <- male_line[[t_focal_born_index]][["father_prob"]]
      second_lineage <- male_line; pstring <- "father_prob"; mv <- mvec2
    }
    else if(avec == "mf"){
      probable_ages_of_b1 <- male_line[[t_focal_born_index]][["father_prob"]]
      probable_ages_of_b2 <- female_line[[t_focal_born_index]][["mother_prob"]]
      second_lineage <- female_line; pstring <- "mother_prob"; mv <- mvec1
    }
    else{
      probable_ages_of_b1 <- male_line[[t_focal_born_index]][["father_prob"]]
      probable_ages_of_b2 <- male_line[[t_focal_born_index]][["father_prob"]]
      second_lineage <- male_line; pstring <- "father_prob"; mv <- mvec2
    }
    actual_ages_of_b1 <- which(probable_ages_of_b1 > 0) - 1
    actual_ages_of_b2 <- which(probable_ages_of_b2 > 0) - 1
    combs_df <- expand.grid(age_b1_focal = actual_ages_of_b1,
                            age_b2_b1 = actual_ages_of_b2)
    combs_df$prob_b1 = probable_ages_of_b1[combs_df$age_b1_focal+1]
    combs_df$time_b2_b1 = time_numeric - (y + combs_df$age_b1_focal)
    potential_times_when_b2_has_b1 <- combs_df$time_b2_b1 %>% unique()
    potential_times_when_b2_has_b1_ch <- as.character(potential_times_when_b2_has_b1)
    combs_df$prob_b2 <- 0
    for(i in potential_times_when_b2_has_b1_ch){
      idx <- which(combs_df$time_b2_b1 == i)
      ages <- combs_df$age_b2_b1[idx]
      t_b2_b1_index <- which(lapply(1:length(second_lineage),
                                    function(x){second_lineage[[x]][["year"]]}) == i)
      combs_df$prob_b2[idx] <- (second_lineage[[t_b2_b1_index]][[pstring]])[ages+1]
    }
    rho_probs <- Matrix::Matrix(matrix(diag(outer(combs_df$prob_b1, combs_df$prob_b2, "*")), nrow = 1), sparse = T)
    rho_probs_mat <- rep(1, Q) %*% rho_probs ## gives the bi-variate pmf of grandmother ages of reproduction
    b1 <- combs_df$age_b1_focal # age of mother
    b2 <- combs_df$age_b2_b1 # age of grandmother
    time_b2_b1 <- combs_df$time_b2_b1
    # age range of gran so she's s0 now
    age_b2_range <- b1 + b2 + y
    index_list_gpars <- which(age_b2_range %in% s0_range)
    dist_mat_gran <- Matrix::Matrix(matrix(0, nrow = Q, ncol = nrow(combs_df)), sparse = TRUE)
    dist_mat_gran[1, ] <- 1  # so that unless filled the rows are pmfs of zero newborns (no aunts yet!)
    if (length(index_list_gpars) > 0) {
      for (i in index_list_gpars) {
        time_gran_mother_ch <- as.character(time_b2_b1[i])
        U_prob <- (U_kin_death(b2[i], age_b2_range[i] - 1, list(mv,mv), time_gran_mother_ch, Q))[1:Q,1:Q]
        grandpars_pmf <- U_prob %*% gran_vec
        dist_mat_gran[, i] <- grandpars_pmf
      }
    }
    matrix_result <- (rho_probs_mat*dist_mat_gran) %*% rep(1, ncol(dist_mat_gran))
    list_a_unique[[(1+length(list_a_unique))]] <- list("pmf" = matrix_result, "line_of_acent" = avec)
  }
  grandmothers <- which(lapply(1:length(list_a_unique), function(x){a <- list_a_unique[[x]][["line_of_acent"]]
                                                                    a %>% endsWith("f")}) == TRUE)
  grandfathers <- which(lapply(1:length(list_a_unique), function(x){a <- list_a_unique[[x]][["line_of_acent"]]
                                                                    a %>% endsWith("m")}) == TRUE)
  pmfs <- lapply(1:length(list_a_unique), function(x){a <- as.matrix(list_a_unique[[x]][["pmf"]])})
  grandmothers <- convoluion_nth(2, pmfs[grandmothers])
  grandfathers <- convoluion_nth(2, pmfs[grandfathers])
  return(c(grandmothers,grandfathers))
}


