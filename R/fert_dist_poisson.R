#' Title
#'
#' @param r rate
#' @param k occurance
#'
#' @return Poisson distribution with parameters r,k

pois_fert_pdf <- function(r,k){
  pdf <- r^k*exp(-r)/factorial(k)
  return(pdf)
}

#' Title
#'
#' @param f_vec fertility vector of age-specific ASFR
#' @param Q Maximum number of offspring
#'
#' @return Newborn probability distribution: Prob(number of newborns = 0,1,2,...,Q)

fert_dists <- function(f_vec, Q, birth_ratio, sex_producer = "Female", sex_offspring = "Female"){

  if(sex_offspring == "Female"){alpha <- 1 - birth_ratio}
  else{alpha <- birth_ratio}

  n <- length(f_vec)
  fert_pdfs_list <- list()
  fert_pdfs_list <- lapply(1:n, function(x){
    pvec <- rep(0, Q)
    for(k in 1:length(pvec)){
      pvec[k] <- pois_fert_pdf(alpha*f_vec[x] , (k-1) )
    }
    fert_pdfs_list[[x]] <- pvec
  })
  return(fert_pdfs_list)
}
