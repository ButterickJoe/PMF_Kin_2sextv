load_all()



mv1 <- readr::read_rds("data/female_mort_vecs.Rds")
mv2 <- readr::read_rds("data/male_mort_vecs.Rds")
fv1 <- readr::read_rds("data/female_fert_vecs.Rds")
fv2 <- readr::read_rds("data/male_fert_vecs.Rds")

mother_max <- which(fv1[[1]][["f_vec"]]>0) %>% max()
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


check<-parents_PMF_cantorSpace(0, seq(14,60), mv1, mv2, fv1, fv2, 7, 0.55, "2000")
plot(check)

year_series <- seq(2000,2020)
year_series_ch <- as.character(year_series)

year_series <- "2000"

pars_df <- data.frame()
for(year in year_series_ch){
  for(age_focal in 0:50){
    prob_pars <- parents_PMF_cantorSpace(age_focal, seq(min((age_focal+14),100), min(100,(age_focal+60))), mv1, mv2, fv1, fv2, 7, 0.55, year)
    temp <- data.frame(focal_age = age_focal,
                       numbers = seq(0,6),
                       prob_mother = prob_pars[1:7],
                       prob_dad = prob_pars[8:14],
                       period = year)
    pars_df <- rbind(pars_df, temp)
  }
}

pars_df

pars_df$period <- as.numeric(pars_df$period)
pars_df$focal_age <- as.numeric(pars_df$focal_age)
pars_df <- pars_df %>%
  reshape2::melt(id = c("numbers","period","focal_age")) %>%
  mutate(prob = value,
         sex = variable)

pars_df %>% filter(prob != "prob_mother", prob != "prob_dad") %>%
  group_by(focal_age, period)

labss <- c("prob_mother" = "Mother", "prob_dad" = "Father")

pars_er_plt <- pars_df %>% filter(period %in% c(2000, 2010, 2020), numbers %in% c(0,1)) %>%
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
        legend.position = "top") + ylim(c(0,1))

pars_er_plt
ggsave("tests/pars_period.png", pars_er_plt)


df_tv_pars <- pars_df
df_tv_pars$cohort <- df_tv_pars$period - df_tv_pars$focal_age

df_tv_pars %>% head()

df_tv_pars %>% filter(cohort %in% c(1970, 1980, 1990), numbers %in% c(0,1)) %>%
  ggplot(aes(x = focal_age, y = prob, color = as.factor(numbers))) +
  geom_line() +
  facet_grid(cohort~sex, scales = "free") + theme_bw() +
  labs(y = "Probability",
       x = "Age of Focal",
       color = "Number of kin") +
  theme(text = element_text(size=13),
        strip.text = element_text(size=13),
        axis.text.x = element_text(size = 13),
        axis.title.x = element_text(size = 13),
        axis.text.y = element_text(size = 13),
        axis.title.y = element_text(size = 13),
        legend.position = "top") + ylim(c(0,1)) + theme(legend.position = "top") +
  scale_x_continuous(limits = c(0, 20), breaks = seq(0, 20, 5),
                     labels = seq(0,20,5),
                     sec.axis = sec_axis(trans=~.+1970,
                                         name = "Time period",
                                         breaks = seq(1970,1990,5)))




####################


g_pars_df <- data.frame()
for(year in year_series_ch){
  for(age_focal in 0:20){
    prob_g_pars <- grandparents_PMF_cantorSpace(age_focal, seq(min((age_focal+28),100), 100), mv1, mv2, fv1, fv2, 7, 0.55, year)
    temp <- data.frame(focal_age = age_focal,
                       numbers = seq(0,6),
                       prob_gmother = prob_g_pars[1:7],
                       prob_gdad = prob_g_pars[8:14],
                       period = year)
    g_pars_df <- rbind(g_pars_df, temp)
  }
}


df_tv_gpars <- g_pars_df

df_tv_gpars$period <- as.numeric(df_tv_gpars$period)
df_tv_gpars$focal_age <- as.numeric(df_tv_gpars$focal_age)
df_tv_gpars <- df_tv_gpars %>%
  reshape2::melt(id = c("numbers","period","focal_age")) %>%
  mutate(prob = value,
         sex = variable)


df_tv_gpars %>% head()

labss <- c("prob_gmother" = "Grandmothers (<=2)", "prob_gdad" = "Grandfathers (<=2)")

gploy <- df_tv_gpars %>% filter(period %in% c(2000, 2010, 2020), numbers %in% c(0,1,2)) %>%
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
        legend.position = "top") + ylim(c(0,1))
ggsave("tests/gpars_period.png", gploy, width = 8.5, height = 5.5)

gploy
df_tv_gpars$cohort <- df_tv_gpars$period - df_tv_gpars$focal_age

df_tv_gpars$cohort %>% unique()

gployc <- df_tv_gpars %>% filter(cohort %in% c(1990, 2000, 2010), numbers %in% c(0,1,2)) %>%
  ggplot(aes(x = focal_age, y = prob, color = as.factor(numbers))) +
  geom_line(aes(linetype = as.factor(cohort))) +
  facet_grid(~sex, scales = "free", labeller = as_labeller(labss)) + theme_bw() +
  labs(y = "Probability",
       x = "Age of Focal",
       color = "Number of kin",
       linetype = "Cohort") +
  theme(text = element_text(size=13),
        strip.text = element_text(size=13),
        axis.text.x = element_text(size = 13),
        axis.title.x = element_text(size = 13),
        axis.text.y = element_text(size = 13),
        axis.title.y = element_text(size = 13),
        legend.position = "top") + ylim(c(0,1)) + theme(legend.position = "top")
ggsave("tests/gpars_coh.png", gployc, width = 8.5, height = 5.5)

