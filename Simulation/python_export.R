


mv1 <- readr::read_rds("data/female_mort_vecs_1922_2070.Rds")
mv2 <- readr::read_rds("data/male_mort_vecs_1922_2070.Rds")
fv1 <- readr::read_rds("data/female_fert_vecs_1938_2070.Rds")
fv2 <- readr::read_rds("data/male_fert_vecs_1938_2070.Rds")


mort_start <- which(sapply(1:length(mv1), function(x){mv1[[x]]$year}) == fv1[[1]]$year)
mort_female_1938_2070 <- mv1[mort_start:length(mv1)]
mort_male_1938_2070 <- mv2[mort_start:length(mv2)]
fert_female_1938_2070 <- fv1
fert_male_1938_2070 <- fv2

male_mort_df <- do.call("rbind" , lapply(1:length(mort_male_1938_2070),
                                         function(x){u <- mort_male_1938_2070[[x]][["u_vec"]]
                                         year <- mort_male_1938_2070[[x]][["year"]]
                                         data.frame(year = year,
                                                    age = 0:(-1+length(u)),
                                                    mort = u)}))
write.csv(male_mort_df, "data/Simulation_data//m_mort_dat.csv")

female_mort_df <- do.call("rbind" , lapply(1:length(mort_female_1938_2070),
                                           function(x){u <- mort_female_1938_2070[[x]][["u_vec"]]
                                           year <- mort_female_1938_2070[[x]][["year"]]
                                           data.frame(year = year,
                                                      age = 0:(-1+length(u)),
                                                      mort = u)}))
write.csv(female_mort_df, "data/Simulation_data/f_mort_dat.csv")


male_fert_df <- do.call("rbind" , lapply(1:length(fert_male_1938_2070),
                                         function(x){f <- fert_male_1938_2070[[x]][["f_vec"]]
                                         year <- fert_male_1938_2070[[x]][["year"]]
                                         data.frame(year = year,
                                                    age = 0:(-1+length(f)),
                                                    fert = f)}))
write.csv(male_fert_df, "data/Simulation_data/m_fert_dat.csv")

female_fert_df <- do.call("rbind" , lapply(1:length(fert_female_1938_2070),
                                           function(x){f <- fert_female_1938_2070[[x]][["f_vec"]]
                                           year <- fert_female_1938_2070[[x]][["year"]]
                                           data.frame(year = year,
                                                      age = 0:(-1+length(f)),
                                                      fert = f)}))
write.csv(female_fert_df, "data/Simulation_data/f_fert_dat.csv")


alpha <- 0.51

fvec1 <- fert_female_1938_2070; fvec2 <- fert_male_1938_2070;
mvec1 <- mort_male_1938_2070; mvec2 <- mort_female_1938_2070
nn <- length(mort_male_1938_2070[[1]][["u_vec"]])

list_stable_dists <- list(); f_stable_dists <- list(); m_stable_dists <- list()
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
  list_stable_dists[[(1+length(list_stable_dists))]] <- list("year" = year, "pop" = tv_pop_structure)
  f_stable_dists[[(1+length(f_stable_dists))]] <- list("year" = year, "pop" = tv_pop_structure[1:nn])
  m_stable_dists[[(1+length(m_stable_dists))]] <- list("year" = year, "pop" = tv_pop_structure[(1+nn):(2*nn)])
}

male_ps_df <- do.call("rbind" , lapply(1:length(m_stable_dists),
                                         function(x){p <- m_stable_dists[[x]][["pop"]]
                                         year <- m_stable_dists[[x]][["year"]]
                                         data.frame(year = year,
                                                    age = 0:(-1+length(p)),
                                                    ps = p)}))
write.csv(male_ps_df, "data/Simulation_data/m_ps_dat.csv")

female_ps_df <- do.call("rbind" , lapply(1:length(f_stable_dists),
                                       function(x){p <- f_stable_dists[[x]][["pop"]]
                                       year <- f_stable_dists[[x]][["year"]]
                                       data.frame(year = year,
                                                  age = 0:(-1+length(p)),
                                                  ps = p)}))
write.csv(female_ps_df, "data/Simulation_data/f_ps_dat.csv")

