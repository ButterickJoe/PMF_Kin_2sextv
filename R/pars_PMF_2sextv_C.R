
future::plan("multisession", workers = 10)
`%do%` <- foreach::`%do%`

#' Title Unconditional PMF for grandparents
#'
#' @param y age of Focal at present
#' @param s0_range Vector. age range of parent at present
#' @param mfvecs List. year list of age-specific survivorship for females
#' @param mmvecs List. year list of age-specific survivorship for males
#' @param ffvecs List. year list of age-specific fertilities for females
#' @param fmvecs List. year list of age-specific fertilities for males
#' @param Q Scalar. Life-time maximum kin-number
#'
#' @return Vector. PMF for the number-distribution of older aunts of age s1 when Focal is y
#'
parents_PMF_cantorSpace  <- function(y, s0_range, mfvecs, mmvecs, ffvecs, fmvecs, Q, birth_ratio, time){

  time_mother_foc <- as.numeric(time) - y ##
  time_mother_foc_ch <- as.character(time_mother_foc) ##
  time_numeric <- as.numeric(time)
  max_age_fertile <- which(ffvecs[[2]][["f_vec"]] > 0)%>%max()
  padding_time <- time_numeric - max_age_fertile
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
  par_vec <- e_vector(2, Q)
  list_a_unique <- list()
  foreach::foreach(avec = c("f","m"))%do%{
    if(avec == "f"){
      probable_ages_of_b1 <- female_line[[t_focal_born_index]][["mother_prob"]]
      pstring <- "mother_prob"; mv <- mvec1
    }
    else{
      probable_ages_of_b1 <- male_line[[t_focal_born_index]][["father_prob"]]
      pstring <- "father_prob"; mv <- mvec2
    }
    actual_ages_of_b1 <- which(probable_ages_of_b1 > 0) - 1
    rho_probs <- Matrix::Matrix(matrix(probable_ages_of_b1[(actual_ages_of_b1+1)],nrow =1), sparse = TRUE)
    rho_probs_mat <- rep(1, Q) %*% rho_probs ## gives the bi-variate pmf of grandmother ages of reproduction
    b1 <- actual_ages_of_b1 # age of mother/father
    parent_range <- b1 + y # possible ages of parent at present
    index_list_pars <- which(parent_range %in% s0_range)
    dist_mat_pars <- Matrix::Matrix(matrix(0, nrow = Q, ncol = length(actual_ages_of_b1)), sparse = TRUE)
    dist_mat_pars[1, ] <- 1  #
    if (length(index_list_pars) > 0) {
      for (i in index_list_pars) {
        U_prob <- (U_kin_death(b1[i], parent_range[i] - 1, list(mv,mv), time_mother_foc_ch, Q))[1:Q,1:Q]
        pars_pmf <- U_prob %*% par_vec
        dist_mat_pars[, i] <- pars_pmf
      }
    }
    matrix_result <- (rho_probs_mat*dist_mat_pars) %*% rep(1, ncol(dist_mat_pars))
    list_a_unique[[(1+length(list_a_unique))]] <- list("pmf" = matrix_result, "line_of_acent" = avec)
  }
  mother <- list_a_unique[[1]][["pmf"]]
  father <- list_a_unique[[2]][["pmf"]]
  return(rbind(mother,father))
}


