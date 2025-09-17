
#' Title Two sex time-variant probability of parenting
#'
#' @param mvecs list of year specific sex-specific mortalities
#' @param fvecs list of year specific sex-specific fertilities
#' @param alpha birth ratio (male:female)
#' @param time year we wish output for
#'
#' @return probability mother/father of age 0, 100 when having offspring
#'
prob_ages_parents <- function(mvecs, fvecs, alpha, filter = TRUE, time){
  fvec1 <- fvecs[[1]]; fvec2 <- fvecs[[2]]; mvec1 <- mvecs[[1]]; mvec2 <- mvecs[[2]]
  nn <- length(mvec1[[1]][["u_vec"]])
  list_stable_dists <- list()
  rho_f_list <- list(); rho_m_list <- list()
  for(year in unlist(lapply(1:length(fvec1), function(x){fvec1[[x]][["year"]]}))){
    index <- which(lapply(1:length(fvec1), function(x){fvec1[[x]][["year"]]}) == year)
    FF <- Matrix::Matrix(matrix(0, 2*nn, 2*nn), sparse = T)
    ff <- Matrix::Matrix(matrix(0, nrow = nn, ncol = nn), sparse = T); fm <- Matrix::Matrix(matrix(0, nrow = nn, ncol = nn), sparse = T)
    ff[1,] <- fvec1[[index]][["f_vec"]]; fm[1,] <- fvec2[[index]][["f_vec"]]
    FF[1:nn,1:nn] <- (1-alpha)*ff; FF[(1+nn):(2*nn),1:nn] <- alpha*ff
    uf <- Matrix::Matrix(matrix(0, nrow = nn, ncol = nn), sparse = T); um <- Matrix::Matrix(matrix(0, nrow = nn, ncol = nn), sparse = T)
    diag(uf[-1,-ncol(uf)]) <- mvec1[[index]][["u_vec"]][1:(nn-1)]
    uf[nrow(uf),ncol(uf)] <- mvec1[[index]][["u_vec"]][[nn]]
    diag(um[-1,-ncol(um)]) <- mvec2[[index]][["u_vec"]][1:(nn-1)]
    um[nrow(um),ncol(um)] <- mvec2[[index]][["u_vec"]][[nn]]
    UU <- Matrix::Matrix(block_diag_function(list(uf, um)), sparse = T)
    A <- UU + FF
    if(index == 1){
      st_pop <- SD(A)
      list_stable_dists[[index]] <- st_pop
    }
    else{
      tr_pop <- A %*% (list_stable_dists[[(-1+index)]])
      st_pop <- tr_pop / sum(tr_pop)
      list_stable_dists[[index]] <- st_pop
    }
    tv_pop_structure <- st_pop
    rho_f <- ff[1,]*tv_pop_structure[1:nn]; rho_m <- fm[1,]*tv_pop_structure[(1+nn):(2*nn)]
    rho_f <- rho_f/sum(rho_f); rho_m <- rho_m/sum(rho_m)
    rho_f_list[[(1+length(rho_f_list))]] <- list("mother_prob" = rho_f, "year" = year)
    rho_m_list[[(1+length(rho_m_list))]] <- list("father_prob" = rho_m, "year" = year)
  }
  if(filter){
  index_out <- which(lapply(1:length(fvec1), function(x){fvec1[[x]][["year"]]}) == time)
  return(list(rho_f_list[[index_out]], rho_m_list[[index_out]]))}
  else{return(list(rho_f_list, rho_m_list))}
}

SD <- function(PM) {
  spectral_stuff <- eigen(PM)
  spectral_stuff <- Re(spectral_stuff$vectors[, which.max(abs(spectral_stuff$values))])
  # normalise...
  vec_lambda <- spectral_stuff/sum(spectral_stuff)
  return(vec_lambda)
}
e_vector <- function(i, n){
  e <- rep(0, n)
  e[i] <- 1
  return(e)
}
