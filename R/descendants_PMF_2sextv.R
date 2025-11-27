

#' Title probability that Focal of age y has sons and daughters of age s1
#'
#' @param y Scalar. Age of Focal individual
#' @param s1_range Vector. Age range of Focal's offspring
#' @param mfvecs List. Time-dependent list of age-specific mortality rates for females
#' @param mmvecs List. Time-dependent list of age-specific mortality rates for males
#' @param ffvecs List. Time-dependent list of age-specific fertility rates for females
#' @param fmvecs List. Time-dependent list of age-specific fertility rates for males
#' @param Q Scalar. Maximum number of kin-type: here the maximum number of female/male
#' @param birth_ratio Scalar. Ratio of male to females born
#' @param time Character. The time-period at present which corresponds to Focal's age (e.g., Focal could be 10 in "2020")
#' @param combined_sex Boolean. If TRUE we combine offspring; if FALSE we return both vectors.
#'
#' @return Vector: if combined = TRUE overall pmf of the number of offspring; if FALSE pmfs for daughters and sons
#' @export
offs_PMF <- function(y, s1_range, mfvecs, mmvecs, ffvecs, fmvecs, Q, birth_ratio, time, sex_Focal, combined_sex = FALSE){


  Q_seq <- seq_len(Q); Q_seq2 <- (Q + 1L):(2L * Q); Q2 <- 2L * Q

  s1_range_len <- length(s1_range)
  time_numeric <- as.numeric(time)
  first_year <- as.numeric(ffvecs[[1]][["year"]])
  boundary_time <- time_numeric - max(s1_range)
  if (boundary_time < first_year) {
    backcast_time <- first_year - max(s1_range)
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
  fvec1 <- ffvecs; fvec2 <- fmvecs; mvec1 <- mfvecs; mvec2 <- mmvecs

  dau_list <- vector("list", s1_range_len); sons_list <- vector("list", s1_range_len)

  for(j in seq_along(s1_range)){
    s1 <- s1_range[j]
    time_focal_has_offsping <- as.numeric(time) - s1
    time_focal_has_offsping_ch <- as.character(time_focal_has_offsping)

    index_focal_off <- which(lapply(1:length(fvec1), function(year){fvec1[[year]][["year"]]}) == time_focal_has_offsping_ch)
    f_vec <- fvec1[[index_focal_off]][["f_vec"]]
    newborn_daughter <- fert_dists(f_vec, Q, birth_ratio, sex_Focal, sex_offspring = "Female")
    newborn_son <- fert_dists(f_vec, Q, birth_ratio, sex_Focal, sex_offspring = "Male")
    newborn_daughter <- newborn_daughter[[(y-s1)]]
    newborn_son <- newborn_son[[(y-s1)]]
    offspring_newborn <- c(newborn_daughter,newborn_son)
    U_prob <- U_kin_death(0, (s1-1), list(mvec1,mvec2), time_focal_has_offsping_ch, Q)
    offspring_after_suv <- U_prob %*% offspring_newborn

    dau_list[[j]] <- offspring_after_suv[Q_seq]; sons_list[[j]] <- offspring_after_suv[Q_seq2] # extract female (sisters) and male (brothers)
  }

  tot_dau <- convoluion_nth(s1_range_len, dau_list); tot_son <- convoluion_nth(s1_range_len, sons_list)
  if(combined_sex){
    kin_out <- convoluion_nth(2, list(tot_dau, tot_son)) ## with probability rho_b1 the pmf fills the column representing age b1 of mother
  }
  else{kin_out <- c(tot_dau, tot_son)}
  return(kin_out)
}
