#load packages
library(JMbayes2)
library(tidyverse)
library(ggthemes)
library(ggsci)

#load data
dat_long_com <- read.csv("~/r_projects/Data for NTproBNP/Datasets/df_ptcy.csv") %>% 
  mutate(
  diagn = case_when(
    diagn %in% "ALL" ~ "ALL",
    diagn %in% c("MDS/MPN", "SLL/MDS", "MDS/AML & MDS-EB2", "MDS & MPN", "AML & MDS-EB2", "MDS") ~ "AML/MDS",
    diagn %in% "Lymphoma" ~ "Lymphoma",
    TRUE ~ "Other"),
  cond = case_when(
    cond %in% c("Flu/TBI2x6/postCy", "Flu/TBI 2x5/postCy", "Flu/TBI 2x6/postCy", "Flu/TBI2x5/postCy") ~ "Flu/TBI/postCy based",
    cond %in% c("Bu3/Flu/postCy", "Bu4 (TDM)/Flu/post Cy", "Bu4(TDM)/Flu/postCy", "Bu4(TDM)/Flu/post Cy", "Bu4(TDM)/Cy", "Bu4 (TDM) / Cy", "Bu/Flu/TBI2X2/postCy", "Bu/Flu/postCy") ~ "Bu/Flu/postCy based",
    cond %in% c("Cy/Flu/TBI1x2/postCy", "Cy/Flu/TBI 1x2/postCy") ~ "Cy/Flu/TBI1x2/postCy"),
  hctci = factor(ifelse(hctci == 0, "0", ifelse(hctci <=2, "1-2", "≥3")), levels = c("0", "1-2", "≥3")),
  ebmt = factor(ifelse(ebmt == 0, "0", ifelse(ebmt <=2, "1-2", "≥3")), levels = c("0", "1-2", "≥3")),
  irs2 = cut(irs, breaks = c(-Inf, 4, Inf), labels = c("0-3", ">=4")),
  type = factor(case_when(type %in% "sib" ~ "related", TRUE ~ "unrelated"), levels = c("related", "unrelated")),
  ef45 = factor(ifelse(ef <45, "<45", ">=45"), levels = c("<45", ">=45")),
  event = factor(events, levels = c(1, 0), labels = c("Cardiac event/death", "No event")),
  hfm = factor(hfm, levels = c("No", "Yes")),
  b_ntprobnp = factor(ifelse(b_ntprobnp <125, "<125", ">=125"), levels = c("<125", ">=125")),
  comp_event = factor(if_else(sp_event == "Death", 1, if_else(sp_event == "Heart failure", 2, if_else(sp_event == "IC", 3, 0))))
  )

#drop levels of EBMT score
dat_long_com$ebmt <- droplevels(dat_long_com$ebmt)

#6948695: MUD donor
dat_long_com$type[dat_long_com$patientnr == "6948695"] <- "unrelated"

#rearrange patients
dat_long_com <- dat_long_com %>%
  group_by(patientnr) %>%
  slice(1:n()) %>%
  ungroup()

#number of measurements per patient w:1200, h:676
m_dat <- dat_long_com %>% 
  group_by(patientnr) %>% 
  summarise(n = n())

m_dat %>% 
  ggplot() + 
  geom_histogram(aes(x = n), alpha = 0.5) + 
  theme_fivethirtyeight() + 
  theme(legend.position = "none",
        plot.background = element_rect(fill = "white"),
        panel.background = element_rect(fill = "white"),
        legend.background = element_rect(fill = "white"),
        panel.grid.major.x = element_blank(),
        strip.background = element_rect(fill = "white")) +
  scale_x_continuous(breaks = seq(1,12, by = 1)) 


#make a spaghetti plot w:1200, h:676
dat_long_com %>%
  ggplot(aes(x = time, y = ntprobnp, group = patientnr, color = factor(event))) +
  geom_line(alpha = 0.3) +
  theme_fivethirtyeight() +
  theme(legend.position = "none",
        plot.background = element_rect(fill = "white"),
        panel.background = element_rect(fill = "white"),
        legend.background = element_rect(fill = "white"),
        strip.background = element_rect(fill = "white"),
        panel.grid.major = element_blank(),
        axis.line = element_line(),
        axis.ticks = element_line()) +
  xlim(c(0,21)) +
  scale_y_continuous(trans = "log10") +
  stat_smooth(aes(group = event), method = "lm", formula = "y ~ ns(x, 3)", na.rm = T, se = F) +
  facet_wrap(~event) +
  scale_color_nejm()

# a mixed effects linear regression model for NTproBNP continuous
(lmm_fit_nt <- lme(log2(ntprobnp + 0.001) ~ time, data = dat_long_com, random = ~ time | patientnr, control = lmeControl(opt = "optim")))
