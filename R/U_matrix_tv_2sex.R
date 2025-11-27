
`%>%` <- magrittr::`%>%`

#' Title k kin survive probability
#'
#' @param k number of kin which survive
#' @param age_start age at which we begin survival
#' @param age_stop age at which we stop (kin live up to age_stop)
#' @param mort_data list of time-variant vectors of age-specific survival probabilities
#' @param time year at which we begin survivorship pre
#'
#' @return a probability that all k kin survive from age_start to age_stop
#'
all_k_suv <- function(k, age_start, age_stop, mort_data, time){
  U_mat_list <- mort_data
  start_index <- which( lapply( 1:length(U_mat_list), function(x){ U_mat_list[[x]][["year"]] } ) == time)
  available_range <- length(U_mat_list[start_index : length(U_mat_list)])
  boundary_cut <- (age_stop - age_start) - available_range + 1
  if(boundary_cut > 0 ){
    padding <- boundary_cut
    while(padding >= 0){
      to_add <- U_mat_list[[length(U_mat_list)]]
      to_add[["year"]] <- to_add[["year"]] + 1
      U_mat_list[[(1+length(U_mat_list))]] <- to_add
      padding <- padding - 1
    }
  }
  U_mat_list_padded <- U_mat_list[start_index : length(U_mat_list)]
  U_mat_list_padded <- lapply(1:length(U_mat_list_padded), function(x){U_mat_list_padded[[x]][["u_vec"]]})
  mat_U <- do.call("cbind", U_mat_list_padded) ## time period by column, and ages by row
  age_start <- age_start + 1
  age_stop <- age_stop + 1
  u <- mgcv::sdiag(mat_U, k = - (age_start - 1))
  u <- u[1 : (-age_start + age_stop)] %>% prod()
  f <- u^k
  return(f)
}
#' Title j out of k survive probability
#'
#' @param k number of kin to project
#' @param j number of kin which survive
#' @param age_start age at which we begin survival
#' @param age_stop age at which we stop (kin live up to age_stop)
#' @param mort_data list of time-variant vectors of age-specific survival probabilities
#' @param time year at which we begin survivorship
#'
#' @return a probability that out of k kin, j survive from age_start to age_stop
#'
k_to_j <- function(k, j, age_start , age_stop, mort_data, time){
  U_mat_list <- mort_data
  start_index <- which( lapply( 1:length(U_mat_list), function(x){ U_mat_list[[x]][["year"]] } ) == time)
  available_range <- length(U_mat_list[start_index : length(U_mat_list)])
  boundary_cut <- (age_stop - age_start) - available_range + 1
  if(boundary_cut > 0 ){
    padding <- boundary_cut
    while(padding >= 0){
      to_add <- U_mat_list[[length(U_mat_list)]]
      to_add[["year"]] <- to_add[["year"]] + 1
      U_mat_list[[(1+length(U_mat_list))]] <- to_add
      padding <- padding - 1
    }
  }
  U_mat_list_padded <- U_mat_list[start_index : length(U_mat_list)]
  U_mat_list_padded <- lapply(1:length(U_mat_list_padded), function(x){U_mat_list_padded[[x]][["u_vec"]]})
  mat_U <- do.call("cbind", U_mat_list_padded) ## time period by column, and ages by row
  age_start <- age_start + 1
  age_stop <- age_stop + 1
  u <- mgcv::sdiag(mat_U, k = - (age_start - 1))
  u <- u[1 : (age_stop - age_start)] %>% prod()
  f = choose(k,j)*u^(j)*(1-u)^(k-j)
  return(f)
}
#' Title U_proj (2-sex time-variant)
#'
#' @param age_start age at which we begin survival
#' @param age_stop age at which we stop (kin live up to age_stop)
#' @param U_mat_lists a 2-sex list of list of time-variant vectors of age-specific survival probabilities
#' @param time year at which we begin survivorship
#'
#' @return a matrix which projects pmfs from age_start to age_stop, beginning at year time.
#'
U_kin_death <- function(age_start, age_stop, U_mat_lists, time, Q){
  U_sex_list <- list()
  for(sex in 1:2){
    U_mat_list <- U_mat_lists[[sex]]
  if(age_start > age_stop || (age_start < 0 && age_stop < 0) ){
    U_prob <- diag(Q)
  }
  else{
    U_prob <- matrix(0, Q, Q)
    U_prob[1,1] <- 1
    if(ncol(U_prob)>2){
      for(i in 2:(-1+nrow(U_prob))){
        for(j in (i+1):ncol(U_prob)){
          U_prob[i,j] <- k_to_j(j-1, i-1, age_start, age_stop, U_mat_list, time)
        }
      }
      for(i in 2:nrow(U_prob)){
        U_prob[1,i] <- k_to_j(i-1, 0, age_start, age_stop, U_mat_list, time)
        U_prob[i,i] <- all_k_suv(i-1, age_start, age_stop, U_mat_list, time)
      }
    }
    else{U_prob[2,2] <- all_k_suv(1, age_start, age_stop, U_mat_list, time)
    U_prob[1,2] <- 1- U_prob[2,2]}
    }
  U_sex_list[[(1+length(U_sex_list))]] <- U_prob}
  return(block_diag_function(U_sex_list))
}
block_diag_function <- function(mat_list){
  s = length(mat_list)
  u1 = mat_list[[1]]
  dims <- dim(u1)
  r = dims[1]
  diagmat <- matrix(0, nrow = (r*s), ncol = (r*s))
  for(i in 1:s){
    diagmat = diagmat + kronecker(E_matrix(i,i,s,s), mat_list[[i]])
  }
  return(diagmat)
}
E_matrix <- function(i,j,n,m){
  E <- matrix(0, nrow = (n), ncol = (m))
  E[i,j] <- 1
  return(E)

}
