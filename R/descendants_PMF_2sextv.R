

#' Title probability that Focal of age y has sons and daughters of age s1
#'
#' @param y (at present -- y in pdf document)
#' @param s1 (at present -- s_1 in pdf document)
#' @param b1 (age of mother when had focal, b_1 in pdf document)
#' @param U_mat (matrix of static survival probs -- subdiagonal)
#' @param F_mat (matrix of static fertility rates -- first row)
#' @param Q (the number of kin categories 0, 1, 2, ..., Q-1, i.e., max Q-1 kin over life)
#'
#' @return the pdf of older sisters of Focal age s_1, when focal is aged y, conditioned on mother being age b_1 at focal

offs_PMF <- function(y, s1, mfvecs, mmvecs, ffvecs, fmvecs, Q, birth_ratio, time, sex_Focal){

  fvec1 <- ffvecs; fvec2 <- fmvecs; mvec1 <- mfvecs; mvec2 <- mmvecs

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
  return(offspring_after_suv)
}
