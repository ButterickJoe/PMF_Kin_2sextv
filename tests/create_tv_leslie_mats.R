
############################### Mortality
### Females
mort_df_fem <- read.csv("data/UK_mort_f.txt", skip = 2, sep = "")
mort_df_fem <- mort_df_fem %>% as.data.frame()
mort_df_fem <- mort_df_fem %>% dplyr::select(Year, Age, qx) %>% mutate(Sex = "Female")
mort_df_fem$Age[mort_df_fem$Age == "110+"] <- 110
mort_df_fem$Age <- as.numeric(mort_df_fem$Age)
mort_df_fem$Year <- as.numeric(mort_df_fem$Year)
mort_df_fem <- mort_df_fem %>% filter(Year < 2021, Year > 1949, Age < 101)
fem_mort_list <- list()
for(yr in mort_df_fem$Year %>% unique()){
  temp <- mort_df_fem %>% filter(Year == yr)
  u_vec <- 1 - temp$qx
  fem_mort_list[[(1+length(fem_mort_list))]] <- list("u_vec" = u_vec, "year" = yr)
}
saveRDS(fem_mort_list, "data/female_mort_vecs.Rds")
### Males
mort_df_mal <- read.csv("data/UK_mort_m.txt", skip = 2, sep = "")
mort_df_mal <- mort_df_mal %>% as.data.frame()
mort_df_mal <- mort_df_mal %>% dplyr::select(Year, Age, qx) %>% mutate(Sex = "Male")
mort_df_mal$Age[mort_df_mal$Age == "110+"] <- 110
mort_df_mal$Age <- as.numeric(mort_df_mal$Age)
mort_df_mal$Year <- as.numeric(mort_df_mal$Year)
mort_df_mal <- mort_df_mal %>% filter(Year < 2021, Year > 1949, Age < 101)
mal_mort_list <- list()
for(yr in mort_df_mal$Year %>% unique()){
  temp <- mort_df_mal %>% filter(Year == yr)
  u_vec <- 1 - temp$qx
  mal_mort_list[[(1+length(mal_mort_list))]] <- list("u_vec" = u_vec, "year" = yr)
}
saveRDS(mal_mort_list, "data/male_mort_vecs.Rds")

################################# Fertility ##########################
## Males
male_fert_df <- read.csv("data/male_asfr_ests.csv")
male_fert_df <- as.data.frame(male_fert_df)
male_fert_df <- male_fert_df %>% filter(Year > 1949)
mal_fert_list <- list()
for(yr in male_fert_df$Year %>% unique()){

  temp <- filter(male_fert_df, Year == yr)
  ages_range <- temp$Age
  too_young <- seq(0, (ages_range %>% min() - 1), 1)
  lower_fill <- rep(0, length(too_young))
  too_old <- seq((ages_range %>% max() + 1), 100, 1)
  upper_fill <- rep(0, length(too_old) )
  check_age <- c(too_young,temp$Age,too_old)
  if(!identical(check_age,seq(0,100,1))){print("error")}
  f_vec <- c(lower_fill, temp$Rate, upper_fill)
  mal_fert_list[[(1+length(mal_fert_list))]] <- list("f_vec" = f_vec, "year" = yr)
}
saveRDS(mal_fert_list, "data/male_fert_vecs.Rds")
## Females
fem_fert_df <- read.csv("data/UK_fert_fem_1938.txt", skip = 2, sep = "")
fem_fert_df <- as.data.frame(fem_fert_df)
fem_fert_df$Age[fem_fert_df$Age == "12-"] <- 12
fem_fert_df$Age[fem_fert_df$Age == "55+"] <- 55
fem_fert_df$Age <- as.numeric(fem_fert_df$Age)
fem_fert_df <- fem_fert_df %>% filter(Year > 1949)
fem_fert_list <- list()
for(yr in fem_fert_df$Year %>% unique()){
  temp <- filter(fem_fert_df, Year == yr)
  ages_range <- temp$Age
  too_young <- seq(0, (ages_range %>% min() - 1), 1)
  lower_fill <- rep(0, length(too_young))
  too_old <- seq((ages_range %>% max() + 1), 100, 1)
  upper_fill <- rep(0, length(too_old) )
  check_age <- c(too_young,temp$Age,too_old)
  if(!identical(check_age,seq(0,100,1))){print("error")}
  f_vec <- c(lower_fill, temp$ASFR, upper_fill)
  fem_fert_list[[(1+length(fem_fert_list))]] <- list("f_vec" = f_vec, "year" = yr)
}
saveRDS(fem_fert_list, "data/female_fert_vecs.Rds")
