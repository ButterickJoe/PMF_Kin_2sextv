load_all()

library(magrittr)
library(ggplot2)
library(readr)

mv1 <- readr::read_rds("data/female_mort_vecs.Rds")
mv2 <- readr::read_rds("data/male_mort_vecs.Rds")
fv1 <- readr::read_rds("data/female_fert_vecs.Rds")
fv2 <- readr::read_rds("data/male_fert_vecs.Rds")
mother_max
mother_max <- which(fv1[[1]][["f_vec"]]>0) %>% max()
mother_min <- which(fv1[[1]][["f_vec"]]>0) %>% min()
mother_min
fater_max <- which(fv1[[2]][["f_vec"]]>0) %>% max()
fater_max
fater_min <- which(fv1[[2]][["f_vec"]]>0) %>% min()
fater_min

year_series <- seq(1950,2020)
year_series_ch <- as.character(year_series)

year <- "2000"
mx <- which(fv1[[1]][["f_vec"]] > 0)%>%max()
pd <- as.numeric(year) - 3*mx
if(pd < as.numeric(fv1[[1]][["year"]])){
  mv11 <- mv1; mv22 <- mv2; fv11 <- fv1; fv22 <- fv2
  bd <-  as.numeric(fv1[[1]][["year"]]) - pd
  pad_fv1 <- list(); pad_fv2 <- list(); pad_mv1 <- list(); pad_mv2 <- list()
  if(bd > 0 ){
    pad <- bd
    yr_back <- 1
    while(pad >= 0){
      to_add_mft <- mv11[[1]]; to_add_mmt <- mv22[[1]]; to_add_fft <- fv11[[1]]; to_add_fmt <- fv22[[1]]
      to_add_mft[["year"]] <- to_add_mft[["year"]] - yr_back; to_add_mmt[["year"]] <- to_add_mmt[["year"]] - yr_back
      to_add_fft[["year"]] <- to_add_fft[["year"]] - yr_back; to_add_fmt[["year"]] <- to_add_fmt[["year"]] - yr_back
      pad_mv1[[(1+length(pad_mv1))]] <- to_add_mft; pad_mv2[[(1+length(pad_mv2))]] <- to_add_mmt
      pad_fv1[[(1+length(pad_fv1))]] <- to_add_fft; pad_fv2[[(1+length(pad_fv2))]] <- to_add_fmt
      pad <- pad - 1; yr_back <- yr_back + 1
    }
    pad_mv1 <- rev(pad_mv1); pad_mv2 <- rev(pad_mv2); pad_fv1 <- rev(pad_fv1); pad_fv2 <- rev(pad_fv2)
  }
  mv11 <- c(pad_mv1, mv11); mv22 <- c(pad_mv2, mv22); fv11 <- c(pad_fv1, fv11); fv22 <- c(pad_fv2, fv22)
}
fv1 <- fv11; fv2 <- fv22; mv1 <- mv11; mv2 <- mv22



future::plan("multisession", workers = 10)
`%do%` <- foreach::`%do%`

year <- "2020"

df_tv <- data.frame()
foreach::foreach(age_focal = 0:20)%do%{
  y_example <- age_focal

  pmf_a_old <- oa_PMF_optimal(y_example, (age_focal+fater_min+1):min(age_focal+60,100), mv1, mv2, fv1, fv2, 7, 0.55, year)
  pmf_a_young <- ya_PMF_optimal(y_example, (age_focal+10):(fater_max-1), mv1, mv2, fv1, fv2, 7, 0.55, year)

  temp <- data.frame(numbers = seq(0,6),
                     prob_aunt = convoluion_nth(2, list(pmf_a_old[1:7],pmf_a_young[1:7])),
                     prob_uncle = convoluion_nth(2, list(pmf_a_old[8:14],pmf_a_young[8:14])),
                     focal_age = age_focal,
                     period = year)

  df_tv <- rbind(df_tv, temp)
}

df_tv

df_tv %>% head()
library(dplyr)
df_tv %>%
  reshape2::melt(id = c("numbers","period","focal_age")) %>%
  mutate(prob = value,
         sex = variable) %>%
  group_by(sex, focal_age, variable) %>%
  summarise(check = sum(prob)) %>%
  ungroup()


labss <- c("prob_aunt" = "Aunts", "prob_uncle" = "Uncles")
p_all <- df_tv %>%
  reshape2::melt(id = c("numbers","period","focal_age")) %>%
  mutate(prob = value,
         sex = variable) %>%
  ggplot(aes(x = focal_age, y = prob, color = as.factor(numbers))) +
  facet_wrap(~sex, scales = "free", labeller = as_labeller(labss))+
  geom_line(aes(linetype = as.factor(period))) + theme_bw() +
  labs(y = "Probability",
       x = "Age of typical Focal sampled from population",
       color = "Number of kin",
       linetype = "Time period") +
  theme(text = element_text(size=13),
        strip.text = element_text(size=13),
        axis.text.x = element_text(size = 13),
        axis.title.x = element_text(size = 13),
        axis.text.y = element_text(size = 13),
        axis.title.y = element_text(size = 13),
        legend.position = "top") + ylim(c(0,1)) +
  scale_x_continuous(breaks = seq(0,50,5))
p_all
ggsave("tests/au_period.png", p_all)

saveRDS(df_tv, "tests/oa_2000_foc_0_10.Rds")


df_tv <- data.frame()
for(age_focal in 0:20){
  y_example <- age_focal
  oa_list <- list()
  ya_list <- list()
  foreach::foreach(aunt_age = (age_focal+10):min(age_focal+60,100))%do%{
    oa_list[[(1+length(oa_list))]] <-
      oa_PMF_cantorSpace(y_example, aunt_age, mv1, mv2, fv1, fv2, 7, 0.55, as.character(2000+age_focal))
    ya_list[[(1+length(ya_list))]] <-
      ya_PMF_cantorSpace(y_example, aunt_age, mv1, mv2, fv1, fv2, 7, 0.55, as.character(2000+age_focal))
  }
  t_a_old <- lapply(1:length(oa_list), function(x){a <- oa_list[[x]][1:7]})
  pmf_a_old  <- convoluion_nth(length(t_a_old), t_a_old)
  t_u_old  <- lapply(1:length(oa_list), function(x){u <- oa_list[[x]][8:14]})
  pmf_u_old  <- convoluion_nth(length(t_u_old), t_u_old)

  t_a_young <- lapply(1:length(ya_list), function(x){a <- ya_list[[x]][1:7]})
  pmf_a_young  <- convoluion_nth(length(t_a_young), t_a_young)
  t_u_young  <- lapply(1:length(ya_list), function(x){u <- ya_list[[x]][8:14]})
  pmf_u_young  <- convoluion_nth(length(t_u_young), t_u_young)

  temp <- data.frame(numbers = seq(0,6),
                     prob_aunt = convoluion_nth(2, list(pmf_a_old,pmf_a_young)),
                     prob_uncle = convoluion_nth(2, list(pmf_u_old,pmf_u_young)),
                     focal_age = age_focal,
                     cohort = "2000")

  df_tv <- rbind(df_tv, temp)
}



df_tv %>%
  reshape2::melt(id = c("numbers","cohort","focal_age")) %>%
  mutate(prob = value,
         sex = variable) %>%
  group_by(sex, focal_age, variable) %>%
  summarise(check = sum(prob)) %>%
  ungroup()


labss <- c("prob_aunt" = "Aunts", "prob_uncle" = "Uncles")
p_all <- df_tv %>%
  reshape2::melt(id = c("numbers","cohort","focal_age")) %>%
  mutate(prob = value,
         sex = variable) %>%
  ggplot(aes(x = focal_age, y = prob, color = as.factor(numbers))) +
  facet_wrap(~sex, scales = "free", labeller = as_labeller(labss))+
  geom_line(aes(linetype = as.factor(cohort))) + theme_bw() +
  labs(y = "Probability",
       x = "Age of typical Focal sampled from population",
       color = "Number of kin",
       linetype = "Cohort") +
  theme(text = element_text(size=13),
        strip.text = element_text(size=13),
        axis.text.x = element_text(size = 13),
        axis.title.x = element_text(size = 13),
        axis.text.y = element_text(size = 13),
        axis.title.y = element_text(size = 13),
        legend.position = "top") + ylim(c(0,1))
p_all
