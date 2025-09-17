
library(readr)



mv1 <- readr::read_rds("data/female_mort_vecs.Rds")
mv2 <- readr::read_rds("data/male_mort_vecs.Rds")
fv1 <- readr::read_rds("data/female_fert_vecs.Rds")
fv2 <- readr::read_rds("data/male_fert_vecs.Rds")

mother_fertile_range_max <- which(fv1[[1]][["f_vec"]]>0) %>% length()
year_series <- seq(2010,2020)
year_series <- 2020
year_series_ch <- as.character(year_series)

df_tv_OS <- data.frame()
for(year in year_series_ch){
  for(age_focal in 0:20){
  sibs <- os_PMF_optimised(age_focal, (age_focal+1):(age_focal+mother_fertile_range_max), mv1, mv2, fv1, fv2, 7, 0.55, year, combined_sex = FALSE)
  sibs <- sibs[,1]
  temp <- data.frame(numbers = seq(0,6),
                     prob_sis = sibs[1:7],
                     prob_bro = sibs[8:14],
                     focal_age = age_focal,
                     period = year)
  df_tv_OS <- rbind(df_tv_OS, temp)
  }
}

df_tv_OS$period <- as.numeric(df_tv_OS$period)
df_tv_OS$focal_age <- as.numeric(df_tv_OS$focal_age)
df_tv_OS <- df_tv_OS %>%
  reshape2::melt(id = c("numbers","period","focal_age")) %>%
  mutate(prob = value,
         sex = variable)
saveRDS(df_tv, "tests/os_1950_2020_foc_0_20.Rds")

df_tv <- readr::read_rds("tests/os_1950_2020_foc_0_20.Rds")


df_tv_OS$period %>% unique()

f_labs <- c("prob_sis" = "Older sisters",
            "prob_bro" = "Older brothers")

df_tv_OS %>% filter(period %in% c(2010, 2015, 2020)) %>%
  ggplot(aes(x = focal_age, y = prob, color = as.factor(numbers))) +
  facet_wrap(~sex, scales = "free", labeller = as_labeller(f_labs))+
  geom_line(aes(linetype = as.factor(period))) + theme_minimal() +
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

plt_period <- df_tv_OS %>% filter(period %in% seq(1950, 2020, 20)) %>%
  ggplot(aes(x = focal_age, y = prob, color = as.factor(numbers))) +
  facet_wrap(~sex, scales = "free", labeller = as_labeller(f_labs))+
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

df_tv_OS %>% filter(focal_age %in% c(0, 10, 20)) %>%
  ggplot(aes(x = period, y = prob, color = as.factor(numbers))) +
  facet_wrap(~sex, scales = "free", labeller = as_labeller(f_labs)) +
  geom_line(aes(linetype = as.factor(focal_age))) + theme_minimal() +
  labs(y = "Probability",
       x = "Time period",
       color = "Number of kin",
       linetype = "Age of Focal individual") +
  theme(text = element_text(size=13),
        strip.text = element_text(size=13),
        axis.text.x = element_text(size = 13),
        axis.title.x = element_text(size = 13),
        axis.text.y = element_text(size = 13),
        axis.title.y = element_text(size = 13),
        legend.position = "top") + ylim(c(0,1))

plt_tv <- df_tv_OS %>% filter(focal_age %in% seq(0, 20, 5)) %>%
  ggplot(aes(x = period, y = prob, color = as.factor(numbers))) +
  facet_wrap(~sex, scales = "free", labeller = as_labeller(f_labs)) +
  geom_line(aes(linetype = as.factor(focal_age))) + theme_bw() +
  labs(y = "Probability",
       x = "Time period",
       color = "Number of kin",
       linetype = "Age of Focal individual") +
  theme(text = element_text(size=13),
        strip.text = element_text(size=13),
        axis.text.x = element_text(size = 13),
        axis.title.x = element_text(size = 13),
        axis.text.y = element_text(size = 13),
        axis.title.y = element_text(size = 13),
        legend.position = "top") + ylim(c(0,1))

plt_period
plt_tv
ggsave("tests/os_period.png", plt_period, width = 8, height = 6)
ggsave("tests/os_tv.png", plt_tv, width = 8, height = 6)

df_tv_os <- df_tv_OS
df_tv_os$cohort <- df_tv_os$period - df_tv_os$focal_age

f_labs_coh <- c("prob_sis" = "Older sisters",
            "prob_bro" = "Older brothers",
            "2010" = "2010 cohort", "2000" = "2000 cohort")

df_tv_os$cohort %>% unique()

c2010 <- df_tv_os %>% filter(cohort == 2010) %>%
  ggplot(aes(x = focal_age, y = prob, color = as.factor(numbers))) +
  geom_line() +
  facet_grid(cohort~sex, scales = "free", labeller = as_labeller(f_labs_coh)) + theme_bw() +
  labs(y = "Probability",
       x = "",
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
                     sec.axis = sec_axis(trans=~.+2010,
                                         name = "Time period",
                                         breaks = seq(2010,2030,5))) +
  guides(color = guide_legend(nrow = 1)) +
  theme(plot.margin = unit(c(0,1,-1,0), 'lines'))

c1970
cccplot <- df_tv_os %>% filter(cohort %in% c(2000,2010)) %>%
  ggplot(aes(x = focal_age, y = prob, color = as.factor(numbers))) +
  geom_line(aes(linetype = factor(cohort) )) +
  facet_grid(~sex, scales = "free", labeller = as_labeller(f_labs_coh)) + theme_bw() +
  labs(y = "Probability",
       x = "Age of Focal",
       color = "Number of kin") +
  theme(text = element_text(size=13),
        strip.text = element_text(size=13),
        axis.text.x = element_text(size = 13),
        axis.title.x = element_text(size = 13),
        axis.text.y = element_text(size = 13),
        axis.title.y = element_text(size = 13),
        legend.position = "top") + ylim(c(0,1))  + theme(legend.position = "top")


cccplot
ggsave("tests/os_coh.png", cccplot, width = 8, height = 6)


########################################


ys_PMF_optimised(10, 1, mv1, mv2, fv1, fv2, 7, 0.55, "2020", combined_sex = TRUE)

df_tv_YS <- data.frame()
for(year in year_series_ch){
  for(age_focal in 1:20){
    sibs <-
      ys_PMF_optimised(age_focal, max(0,(age_focal - mother_fertile_range_max)): (-1+age_focal), mv1, mv2, fv1, fv2, 7, 0.55, year, combined_sex = FALSE)
    sibs <- sibs[,1]

    temp <- data.frame(numbers = seq(0,6),
                       prob_sis = sibs[1:7],
                       prob_bro = sibs[8:14],
                       focal_age = age_focal,
                       period = year)

    df_tv_YS <- rbind(df_tv_YS, temp)
  }
}

df_tv_YS$period <- as.numeric(df_tv_YS$period)
df_tv_YS$focal_age <- as.numeric(df_tv_YS$focal_age)
df_tv_YS <- df_tv_YS %>%
  reshape2::melt(id = c("numbers","period","focal_age")) %>%
  mutate(prob = value,
         sex = variable)

saveRDS(df_tv_YS, "tests/ys_1950_2020_foc_0_20.Rds")

f_labs_ys <- c("prob_sis" = "Younger sisters",
            "prob_bro" = "Younger brothers")

plt_tv_ys <- df_tv_YS %>% filter(period %in% seq(1950, 2020, 20)) %>%
  ggplot(aes(x = focal_age, y = prob, color = as.factor(numbers))) +
  facet_wrap(~sex, scales = "free", labeller = as_labeller(f_labs_ys))+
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


plt_af_ys <- df_tv_YS %>% filter(focal_age %in% seq(1, 20, 5)) %>%
  ggplot(aes(x = period, y = prob, color = as.factor(numbers))) +
  facet_wrap(~sex, scales = "free", labeller = as_labeller(f_labs_ys))+
  geom_line(aes(linetype = as.factor(focal_age))) + theme_bw() +
  labs(y = "Probability",
       x = "Time period",
       color = "Number of kin",
       linetype = "Age of Focal") +
  theme(text = element_text(size=13),
        strip.text = element_text(size=13),
        axis.text.x = element_text(size = 13),
        axis.title.x = element_text(size = 13),
        axis.text.y = element_text(size = 13),
        axis.title.y = element_text(size = 13),
        legend.position = "top") + ylim(c(0,1))

plt_af_ys
plt_tv_ys
ggsave("tests/ys_period.png", plt_tv_ys, width = 8, height = 6)
ggsave("tests/ys_tv.png", plt_af_ys, width = 8, height = 6)

df_tv_YS <- readr::read_rds("tests/ys_1950_2020_foc_0_20.Rds")
df_tv_ys <- df_tv_YS
df_tv_ys$cohort <- df_tv_ys$period - df_tv_ys$focal_age

f_labs_ys_coh <- c("prob_sis" = "Younger sisters",
               "prob_bro" = "Younger brothers",
               "1970" = "1970 cohort", "2000" = "2000 cohort")

cohys <- df_tv_ys %>% filter(cohort %in% c(2000,2010)) %>%
  ggplot(aes(x = focal_age, y = prob, color = as.factor(numbers))) +
  geom_line(aes(linetype = factor(cohort) )) +
  facet_grid(~sex, scales = "free", labeller = as_labeller(f_labs_coh)) + theme_bw() + theme_bw() +
  labs(y = "Probability",
       x = "",
       color = "Number of kin") +
  theme(text = element_text(size=13),
        strip.text = element_text(size=13),
        axis.text.x = element_text(size = 13),
        axis.title.x = element_text(size = 13),
        axis.text.y = element_text(size = 13),
        axis.title.y = element_text(size = 13),
        legend.position = "top") + ylim(c(0,1)) + theme(legend.position = "top")

cohys

ggsave("tests/ys_coh.png", cohys, width = 8, height = 6)

