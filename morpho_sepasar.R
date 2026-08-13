library(tidyverse)
library(dunn.test)
library(asbio)
library(StatMatch)

df<-read.csv('morpho_sepasar.csv')

ggplot(df, aes(hl, fill = sp))+
  geom_density(alpha = 0.5)+
  theme_classic()
ggplot(df, aes(hw, fill = sp))+
  geom_density(alpha = 0.5)+
  theme_classic()
ggplot(df, aes(hh, fill = sp))+
  geom_density(alpha = 0.5)+
  theme_classic()
ggplot(df, aes(mo, fill = sp))+
  geom_density(alpha = 0.5)+
  theme_classic()

ggplot(df, aes(log(hl), fill = sp))+
  geom_density(alpha = 0.5)+
  theme_classic()
ggplot(df, aes(log(hw), fill = sp))+
  geom_density(alpha = 0.5)+
  theme_classic()
ggplot(df, aes(log(hh), fill = sp))+
  geom_density(alpha = 0.5)+
  theme_classic()
ggplot(df, aes(log(mo), fill = sp))+
  geom_density(alpha = 0.5)+
  theme_classic()

log_df <- df[, 3:6] %>%
  log() %>%
  as.matrix()

p <- ncol(log_df)
v_iso <- rep(1/sqrt(p), p)

msize <- log_df %*%
  v_iso

log_df <- as.data.frame(log_df)
log_df$sp <- df$sp
log_df$msize <- msize[, 1]

ggplot(log_df, aes(msize, hl, colour = sp))+
  geom_point(size = 2, alpha = 0.7) +
  geom_smooth(se = F, method = 'lm')+
  theme_classic()
ggplot(log_df, aes(msize, hw, colour = sp))+
  geom_point(size = 2, alpha = 0.7) +
  geom_smooth(se = F, method = 'lm')+
  theme_classic()
ggplot(log_df, aes(msize, hh, colour = sp))+
  geom_point(size = 2, alpha = 0.7) +
  geom_smooth(se = F, method = 'lm')+
  theme_classic()
ggplot(log_df, aes(msize, mo, colour = sp))+
  geom_point(size = 2, alpha = 0.7) +
  geom_smooth(se = F, method = 'lm')+
  theme_classic()

hl.norm <- lm(hl ~ msize, data = log_df)$residuals
hw.norm <- lm(hw ~ msize, data = log_df)$residuals
hh.norm <- lm(hh ~ msize, data = log_df)$residuals
mo.norm <- lm(mo ~ msize, data = log_df)$residuals

df_norm <- data_frame(sp = log_df$sp,
                      msize = msize[, 1],
                      hl = hl.norm,
                      hw = hw.norm,
                      hh = hh.norm,
                      mo = mo.norm)

pca <- prcomp(df_norm[, -c(1:2)] %>% scale)
variance_explained <- pca$sdev^2 / sum(pca$sdev^2)
pca$rotation

pca <- data_frame(PC1 = pca$x[,'PC1'], PC2 = pca$x[, 'PC2'], Species = df_norm$sp)

ggplot(pca, aes(x = PC1, y = PC2, label = Species, color=Species, fill = Species))+
  stat_ellipse(geom="polygon", level=0.95, alpha=0.1)+
  geom_point(alpha = 0.8, size=15)+ 
  theme_classic()+
  xlab("PC1 (41.8%)")+
  ylab("PC2 (38.4%)")+
  theme(text=element_text(size=60,  family="serif"))+
  scale_colour_manual(name = "Species", values = c("#13f10a", "#00b7ee", "#f0260e"),
                    labels = c(expression(italic('D. armeniaca')), expression(italic('D. valentini')~ '♀'), expression(italic('D. valentini')~ '♂')))+
  scale_fill_manual(name = "Species", values = c("#13f10a", "#00b7ee", "#f0260e"),
                    labels = c(expression(italic('D. armeniaca')), expression(italic('D. valentini')~ '♀'), expression(italic('D. valentini')~ '♂')))


ggplot(pca, aes(x = PC1, y = PC2, label = Species, color=Species, fill = Species))+
  stat_ellipse(geom="polygon", level=0.95, alpha=0.1)+
  geom_point(alpha = 0.8, size=3)+ 
  theme_classic()+
  xlab("PC1 (41.8%)")+
  ylab("PC2 (38.4%)")+
  theme(text=element_text(size=16,  family="serif"))+
  scale_colour_manual(name = "Species", values = c("#13f10a", "#00b7ee", "#f0260e"),
                      labels = c(expression(italic('D. armeniaca')), expression(italic('D. valentini')~ '♀'), expression(italic('D. valentini')~ '♂')))+
  scale_fill_manual(name = "Species", values = c("#13f10a", "#00b7ee", "#f0260e"),
                    labels = c(expression(italic('D. armeniaca')), expression(italic('D. valentini')~ '♀'), expression(italic('D. valentini')~ '♂')))

shapiro.test(df$hl)
shapiro.test(df$hw)
shapiro.test(df$hh)
shapiro.test(df$mo)

with(df_norm, dunn.test(hl, sp, method = 'holm', altp = T))
with(df_norm, dunn.test(hw, sp, method = 'holm', altp = T))
with(df_norm, dunn.test(hh, sp, method = 'holm', altp = T))
with(df_norm, dunn.test(mo, sp, method = 'holm', altp = T))

with(df, dunn.test(svl, sp, method = 'holm', altp = T))

mah.arm <- subset(df_norm, sp == 'D_armeniaca')[, 3:6] %>%
  as.matrix()
mah.vaf <- subset(df_norm, sp == 'D_valentini_F')[, 3:6] %>%
  as.matrix()
mah.vam <- subset(df_norm, sp == 'D_valentini_M')[, 3:6] %>%
  as.matrix()

mahalanobis.dist(mah.arm, mah.vam)
