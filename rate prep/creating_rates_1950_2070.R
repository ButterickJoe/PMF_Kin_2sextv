
############################### Mortality
### Females
mort_df_fem <- read.csv("data/UK_mort_f_1922_2022.txt", skip = 2, sep = "")
mort_df_fem <- mort_df_fem %>% as.data.frame()
mort_df_fem <- mort_df_fem %>% dplyr::select(Year, Age, qx) %>% mutate(Sex = "Female")
mort_df_fem$Age[mort_df_fem$Age == "110+"] <- 110
mort_df_fem$Age <- as.numeric(mort_df_fem$Age)
mort_df_fem$Year <- as.numeric(mort_df_fem$Year)
mort_df_fem <- mort_df_fem %>% filter(Year < 2023, Year > 1922, Age < 101)


mort_df_fem$Year %>% unique()
mort_df_fem %>% head()
mort_df_fem_1923_2022 <- mort_df_fem

proj_sx <- readr::read_rds("data/SX_Proj.Rds")

mort_df_fem_2023_2070 <- proj_sx %>% as.data.frame() %>%
  filter(Sex == "Female", Age < 101) %>%
  mutate(qx = 1 - sx) %>% dplyr::select(-sx) %>%
  arrange(Year, Age)

c_order <- colnames(mort_df_fem_1923_2022)
c_order
new_ordering <- match(c_order, colnames(mort_df_fem_2023_2070))
new_ordering
mort_df_fem_2023_2070 <- mort_df_fem_2023_2070[,new_ordering]

head(mort_df_fem_2023_2070)
head(mort_df_fem_1923_2022)

mort_df_fem_2023_2070$Age%>%unique()
mort_df_fem_1923_2022$Age%>%unique()

mort_df_fem <- rbind(mort_df_fem_1923_2022, mort_df_fem_2023_2070)

fem_mort_list <- list()
for(yr in mort_df_fem$Year %>% unique()){
  temp <- mort_df_fem %>% filter(Year == yr)
  u_vec <- 1 - temp$qx
  fem_mort_list[[(1+length(fem_mort_list))]] <- list("u_vec" = u_vec, "year" = yr)
}
fem_mort_list
saveRDS(fem_mort_list, "data/female_mort_vecs_1922_2070.Rds")

### Males
mort_df_mal <- read.csv("data/UK_mort_m_1922_2022.txt", skip = 2, sep = "")
mort_df_mal <- mort_df_mal %>% as.data.frame()
mort_df_mal <- mort_df_mal %>% dplyr::select(Year, Age, qx) %>% mutate(Sex = "Male")
mort_df_mal$Age[mort_df_mal$Age == "110+"] <- 110
mort_df_mal$Age <- as.numeric(mort_df_mal$Age)
mort_df_mal$Year <- as.numeric(mort_df_mal$Year)
mort_df_mal <- mort_df_mal %>% filter(Year < 2023, Year > 1922, Age < 101)

mort_df_mal_1922_2022 <- mort_df_mal

mort_df_male_2023_2070 <- proj_sx %>% as.data.frame() %>%
  filter(Sex == "Male", Age < 101) %>%
  mutate(qx = 1 - sx) %>% dplyr::select(-sx) %>%
  arrange(Year, Age)

c_order <- colnames(mort_df_mal_1922_2022)
c_order
new_ordering <- match(c_order, colnames(mort_df_male_2023_2070))
new_ordering
mort_df_male_2023_2070 <- mort_df_male_2023_2070[,new_ordering]

head(mort_df_male_2023_2070)
head(mort_df_mal_1922_2022)


mort_df_mal <- rbind(mort_df_mal_1922_2022, mort_df_male_2023_2070)


mal_mort_list <- list()
for(yr in mort_df_mal$Year %>% unique()){
  temp <- mort_df_mal %>% filter(Year == yr)
  u_vec <- 1 - temp$qx
  mal_mort_list[[(1+length(mal_mort_list))]] <- list("u_vec" = u_vec, "year" = yr)
}
mal_mort_list
saveRDS(mal_mort_list, "data/male_mort_vecs_1922_2070.Rds")

################################# Fertility ##########################
## Males
male_fert_df <- read.csv("data/male_asfr_ests.csv")
male_fert_df <- as.data.frame(male_fert_df)
male_fert_df$Year %>% unique()
male_fert_df <- male_fert_df %>% filter(Year < 2071)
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

saveRDS(mal_fert_list, "data/male_fert_vecs_1938_2070.Rds")

## Females
fem_fert_df <- read.csv("data/UK_fert_fem_1938_2022.txt", skip = 2, sep = "")
fem_fert_df <- as.data.frame(fem_fert_df)
fem_fert_df$Age[fem_fert_df$Age == "12-"] <- 12
fem_fert_df$Age[fem_fert_df$Age == "55+"] <- 55
fem_fert_df$Age <- as.numeric(fem_fert_df$Age)

fem_fert_df$Age%>%unique()
fem_fert_df$Year%>%unique()

fem_fert_df_1938_2022 <- fem_fert_df %>% filter(Age < 45) %>% mutate(Sex = "Female")

proj_asfr <- readr::read_rds("data/ASFR_Proj.Rds")

fem_fert_df_1938_2022 %>% head()

fem_fert_df_2023_2070 <- proj_asfr %>% as.data.frame() %>% filter(Sex == "Female", Age < 101) %>%
  arrange(Year, Age)


c_order <- colnames(fem_fert_df_1938_2022)
c_order
new_ordering <- match(c_order, colnames(fem_fert_df_2023_2070))
new_ordering
fem_fert_df_2023_2070 <- fem_fert_df_2023_2070[,new_ordering]

head(fem_fert_df_1938_2022)
head(fem_fert_df_2023_2070)
fem_fert_df <- rbind(fem_fert_df_1938_2022, fem_fert_df_2023_2070)

fem_fert_df_1938_2022 %>% filter(Year == 2022) %>% ggplot(aes(x = Age, y = ASFR)) + geom_point(color = "blue") +
  geom_point(data = fem_fert_df_2023_2070 %>% filter(Year == 2023), aes(y = ASFR), color = "red")

fem_fert_list <- list()
for(yr in fem_fert_df$Year %>% unique()){
  if(yr < 2023){
    temp <- filter(fem_fert_df, Year == yr)
    ages_range <- temp$Age
    too_young <- seq(0, (ages_range %>% min() - 1), 1)
    lower_fill <- rep(0, length(too_young))
    too_old <- seq((ages_range %>% max() + 1), 100, 1)
    upper_fill <- rep(0, length(too_old) )
    check_age <- c(too_young,temp$Age,too_old)
    if(!identical(check_age,seq(0,100,1))){print("error")}
    f_vec <- c(lower_fill, temp$ASFR, upper_fill)}
  else{
    temp <- filter(fem_fert_df, Year == yr)
    f_vec <- temp$ASFR
  }

  fem_fert_list[[(1+length(fem_fert_list))]] <- list("f_vec" = f_vec, "year" = yr)
}
fem_fert_list[[20]]$f_vec %>% length()
fem_fert_list[[100]]$f_vec %>% length()
saveRDS(fem_fert_list, "data/female_fert_vecs_1938_2070.Rds")
