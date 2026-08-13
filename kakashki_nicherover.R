library(tidyverse)
library(glue)
library(ggpubr)
library(nicheROVER)
library(nichetools)
library(gsheet)
#library(plyr)
library(dunn.test)
library(DescTools)
library(cowplot)
#library(raster)
#library(sf)
#library('cgwtools')
#library(DescTools)
#library(ggrepel)
#library(wPerm)
#library(SIBER)

#Upload data####
df<-gsheet2tbl('https://docs.google.com/spreadsheets/d/1pPwbjGdJ_3kC8Qe4EZOeO0b-fwxLCXvRWNQ3YGk9WLg/edit?gid=812010788#gid=812010788')

samples<-df %>% 
  group_by(species3) %>%
  summarise(n = n())
  
set.seed(179)
posteriors<-df %>% 
  split(.$species3) %>% 
  map(~ select(., D13C, D15N)) %>% 
  map(~ niw.post(nsample = 1000, X = .))

mu<-extract_mu(posteriors)
sigma<-extract_sigma(posteriors)

#Normality####
p_c13<-df %>% 
  split(.$species3) %>% 
  map(~ LillieTest(.$D13C)[['p.value']])
p_n15<-df %>% 
  split(.$species3) %>% 
  map(~ LillieTest(.$D15N)[['p.value']])

p_c13_adj<-p.adjust(unlist(p_c13), method = 'holm')
p_n15_adj<-p.adjust(unlist(p_n15), method = 'holm')

p_adj<-p.adjust(c(unlist(p_c13), unlist(p_n15)), method = 'holm')

#Estimated Mu d13C####
plot1<-ggplot(subset(mu, isotope == 'D13C'), aes(mu_est, fill = sample_name))+
  geom_density(alpha = .8)+
  theme_classic()+
  scale_fill_viridis_d(begin = .2, end = 1,
                       option = "D", name = "Cohort",
                       labels = c(expression(italic('D. armeniaca')~' ♀'),
                                  expression(italic('D. armeniaca')~' juv'),
                                  expression(italic('D. valentini')~' ♀'),
                                  expression(italic('D. valentini')~' juv'),
                                  expression(italic('D. valentini')~' ♂')))+
  xlab(expression(Estimated ~mu~', ‰'))+
  ylab('Density')+
  #ggtitle(expression(delta^13 ~C))+
  ggtitle('b')+
  theme(plot.title = element_text(size = 18,
                                  vjust = -3,
                                  hjust = .1),
        axis.title = element_text(size = 16),
        legend.title = element_text(size = 16))

#Estimated Mu d15N####
plot2<-ggplot(subset(mu, isotope == 'D15N'), aes(mu_est, fill = sample_name))+
  geom_density(alpha = .8)+
  theme_classic()+
  scale_fill_viridis_d(begin = .2, end = 1,
                       option = "D", name = "Cohort")+
  xlab(expression(Estimated ~mu~', ‰'))+
  ylab('')+
  #ggtitle(expression(delta^15 ~N))+
  ggtitle('c')+
  theme(plot.title = element_text(size = 18,
                                  vjust = -3,
                                  hjust = .1),
        axis.title = element_text(size = 16),
        legend.position = 'none')

#Ellipses####
ellipse <- niche_ellipse(dat_mu = mu, dat_sigma = sigma, set_seed = 179, n = 100)
plot4<-ggplot(ellipse, aes(d13c, d15n,
                     group = interaction(sample_number, sample_name),
                     color = sample_name)) + 
  geom_polygon(fill = NA,
               linewidth = 0.5)+
  theme_classic()+
  scale_colour_viridis_d(begin = .2, end = 1,
                       option = "D", name = "Cohort")+
  xlab(expression(delta^13 ~C~', ‰'))+
  ylab(expression(delta^15 ~N~', ‰'))+
  theme(axis.title = element_text(size = 16),
        legend.position = 'none')

#Niche overlap####
over_stat <- overlap(posteriors, nreps = 1000, nprob = 1000, 
                     alpha = 0.95)
overlap <- extract_overlap(data = over_stat) %>%
  group_by(sample_name_a, sample_name_b) %>% 
  summarise(
    estimate = mean(niche_overlap),
    lower = quantile(niche_overlap_perc, probs = 0.025, na.rm = TRUE), 
    upper = quantile(niche_overlap_perc, probs = 0.975, na.rm = TRUE)
  ) %>%
  mutate(overlap = glue('{round(estimate, 2)} ({round(lower, 2)} - {round(upper, 2)})')) %>%
  select(c('sample_name_a', 'sample_name_b', 'overlap')) %>%
  pivot_wider(names_from = sample_name_b, values_from = overlap) %>%
  column_to_rownames('sample_name_a')

#Niche size####
size <- extract_niche_size(posteriors) %>%
  group_by(sample_name) %>%
  mutate(estimate = mean(niche_size),
         lower = quantile(niche_size, probs = 0.025, na.rm = TRUE), 
         upper = quantile(niche_size, probs = 0.975, na.rm = TRUE)
         )

ggplot(size)+ 
  geom_violin(aes(sample_name, niche_size, fill = sample_name))+
  geom_linerange(aes(sample_name, niche_size,
                     ymin = lower,
                     ymax = upper),
                 linewidth = 1,
                 alpha = .7)+
  geom_point(aes(sample_name, estimate), size = 3)+
  theme_classic()+
  scale_fill_viridis_d(begin = 0.2, end = 1,
                         option = "D", name = "Cohort")+
  xlab('Cohort')+
  ylab('Niche size')+
  theme(axis.title = element_text(size = 16),
        legend.position = 'none')+
  scale_x_discrete(labels = c(expression(italic('D. armeniaca')~' ♀'),
                              expression(italic('D. armeniaca')~' juv'),
                              expression(italic('D. valentini')~' ♀'),
                              expression(italic('D. valentini')~' juv'),
                              expression(italic('D. valentini')~' ♂')))

size<-size %>%
  group_by(sample_name) %>%
  slice_head(n=1)
    
#Niche centroids####
se<-function(x){return(sd(x)/sqrt(length(x)))}
centroids<-df %>%
  group_by(species3) %>%
  mutate(mean_c13 = mean(D13C),
         lower_c13 = mean(D13C) - se(D13C), 
         upper_c13 = mean(D13C) + se(D13C),
         mean_n15 = mean(D15N),
         lower_n15 = mean(D15N) - se(D15N), 
         upper_n15 = mean(D15N) + se(D15N)) %>%
  slice_head(n=1)
  

plot3<-ggplot(centroids) + 
  geom_point(data=df, aes(D13C, D15N, fill = species3),
             shape=21,
             alpha=.5)+
  geom_errorbar(aes(x=mean_c13,
                    ymin = lower_n15,
                    ymax = upper_n15,
                    color = species3))+
  geom_errorbarh(aes(y=mean_n15,
                    xmin = lower_c13,
                    xmax = upper_c13,
                    color = species3))+
  geom_point(aes(mean_c13, mean_n15, fill = species3), size = 3, shape = 21)+
  theme_classic()+
  scale_colour_viridis_d(begin = .2, end = 1,
                         option = "D", name = "Cohort")+
  scale_fill_viridis_d(begin = .2, end = 1,
                         option = "D", name = "Cohort")+
  xlab(expression(delta^13 ~C~', ‰'))+
  ylab(expression(delta^15 ~N~', ‰'))+
  ggtitle('a')+
  theme(axis.title = element_text(size = 16),
        legend.title = element_text(size = 16),
        plot.title = element_text(size = 18,
                                  vjust = -3,
                                  hjust = .04),
        legend.position = 'none')
#KW test####
anova(with(df, aov(D13C~species3)))
anova(with(df, lm(D15N~species3))) #*
TukeyHSD(with(df, aov(D15N~species3)))
anova(with(df, lm(D13C*D15N~species3)))
#Fig 1 ####
# Extract the legend from plot1
legend <- get_legend(plot1)

# Remove the legend from plot1 for later arrangement
plot1_no_legend <- plot1 + theme(legend.position = "none")

ggdraw() +
  draw_plot(plot3, x = 0, y = 0.4, width = 0.9, height = 0.6) +  
  draw_plot(legend, x = 0.9, y = 0.4, width = 0.1, height = 0.6) + 
  draw_plot(plot1_no_legend, x = 0, y = 0, width = 0.5, height = 0.4) + 
  draw_plot(plot2, x = 0.5, y = 0, width = 0.5, height = 0.4) 
#Fig 2 ####
ggdraw() +
  draw_plot(plot4, x = 0, y = 0, width = 0.9, height = 1) +  
  draw_plot(legend, x = 0.9, y = 0, width = 0.1, height = 1)