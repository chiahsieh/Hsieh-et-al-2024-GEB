#
# This R script performs the statistical analyses and visualization in the manuscript
#
# Main outputs: 
#   I. Niche conservatism: 
#        1. Difference in multi-trait phylogenetic signal 
#        2. Relationship between phylogenetic structure and functional structure 
#   II. Regression models: 
#        1. Model-averaged standardized coefficients from 95% confidence set of community structures
#        2. Summed model weights of each predictor from 95% confidence set of community structures
#              95confidence_set_predictor_summed_weight.csv
#
# Supplementary 
#   Supp_I. Distribution of community structures (Supplementary Information Figure S) 
#   Supp_II. Relationship between tip speciation rate and colonization time 

library(dplyr); library(ggplot2); library(ggpubr)
setwd("/Users/ch72/Documents/Rice/Lab/Project/TEAM_PD/Draft/Submission/Revision_2/Supplementary_Information")
#call eco-evolutionary predictors and community structures
SES.Structure.cov <- read.csv("./TEAM_PD_FD_Model_variables.csv")
SES.Structure.cov$region <- factor(SES.Structure.cov$region, levels = c("S.E.Asia", "Africa", "C.America", "S.America"))

#I. Niche conservatism (Figure 2) =======
##1. Phylogenetic statistics between regional species' ecological strategies -------
###(1) Visualization -------
PS.raw <- read.csv("./Phylogenetic_signal_niche_by_realm_raw.csv")
PS.summ <- PS.raw %>% group_by(Class, Realm) %>% summarize(PS.mean = round(mean(Phylo_signal),2))
PS.summ$Class <- factor(PS.summ$Class,levels = c("M", "A"), labels = c("Mammalia", "Aves"))
PS.summ$Region <- factor(PS.summ$Realm, levels = c("SEAsia","Africa","CAmerica","SAmerica"),
                         labels = c("S.E.Asia","Africa","C.America","S.America"))

region.colors <- c("S.E.Asia" = "#e6aaf0", "Africa" = "#ffb453", "C.America" = "#2c7da0", "S.America" ="#adc9bc")

Phylo.Statistics <- ggplot(PS.summ, aes(Class, PS.mean, col = Region)) +
  geom_jitter(alpha = 0.8, size = 4, width = 0.1) +
  scale_color_manual(values = region.colors) +
  ylim(c(0.25,1)) +  theme_bw() + 
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(), 
        panel.border = element_blank(), panel.grid = element_line("white"),
        panel.background = element_blank(),
        axis.line = element_line(colour = "black", linewidth = 0.5), axis.ticks  = element_line(size =1)) +
  theme(axis.text  = element_text(size = 14), axis.title  = element_text(size = 14),
        legend.text = element_text(size = 12), legend.title = element_text(size = 14))+
  #theme(legend.position = "none") +
  labs(x = "", y = "Multi-trait phylogenetic signal", col = "Region")
###(2) t.test of phylogenetic statistics between mammals and birds -----
t.test(PS.mean~Class, data = PS.summ)

##2. Relationships between functional and phylogenetic structures-------
library(reshape2)
SES.MD <- dcast(SES.Structure.cov[,c("Site_code","mpd.obs.z", "index", "Class", "region")], Site_code+Class~index, value.var = "mpd.obs.z")
SES.MD <- left_join(SES.MD, unique(SES.Structure.cov[, c("Site_code", "region" )]), join_by(Site_code==Site_code))
SES.MND <- dcast(SES.Structure.cov[,c("Site_code","mntd.obs.z", "index", "Class", "region")], Site_code+Class~index, value.var = "mntd.obs.z")
SES.MND <- left_join(SES.MND, unique(SES.Structure.cov[, c("Site_code", "region" )]), join_by(Site_code==Site_code))

###(1) Community structure visualization ------
figure2b <- ggplot(SES.MD[SES.MD$Class == "Mammalia",], aes(x = PD, y = FD)) +
  ylim(-2.5, 2.3) + 
  geom_hline(yintercept = 0, color = "grey60", lty =2) + 
  geom_smooth(method = "lm", color = "grey40", fill = "grey80") + 
  geom_point(aes(color = region), size =3) + scale_color_manual(values = region.colors) +
  theme_bw() + theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(), 
                     panel.border = element_blank(), panel.grid = element_line("white"),
                     panel.background = element_blank(),
                     axis.line = element_line(colour = "black", size = 0.5), axis.ticks  = element_line(size =1)) +
  theme(axis.text = element_text(size = 12), axis.title = element_text(size = 12), legend.position = "none") +
  labs(x="SES.MPD", y= "SES.MFD", Region="Region")

figure2c <-  ggplot(SES.MND[SES.MD$Class == "Mammalia",], aes(x = PD, y = FD)) +
  ylim(-2.5, 2.3) + 
  geom_hline(yintercept = 0, color = "grey60", lty =2) + 
  geom_smooth(method = "lm", color = "grey40", fill = "grey80") + 
  geom_point(aes(color =  region), size =3) + scale_color_manual(values = region.colors) +
  theme_bw() + theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(), 
                     panel.border = element_blank(), panel.grid = element_line("white"),
                     panel.background = element_blank(),
                     axis.line = element_line(colour = "black", size = 0.5), axis.ticks  = element_line(size =1)) +
  theme(axis.text = element_text(size = 12), axis.title = element_text(size = 12), legend.position = "none") +
  labs(x="SES.MNPD", y= "SES.MNFD", Region="Region") 

figure2d <-  ggplot(SES.MD[SES.MD$Class == "Aves",], aes(x = PD, y = FD)) +
  ylim(-2.5, 2.3) + 
  geom_hline(yintercept = 0, color = "grey60", lty =2) + 
  geom_smooth(method = "lm", color = "grey40", fill = "grey80") + 
  geom_point(aes(color =  region), size =3) + scale_color_manual(values = region.colors) +
  theme_bw() + theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(), 
                     panel.border = element_blank(), panel.grid = element_line("white"),
                     panel.background = element_blank(),
                     axis.line = element_line(colour = "black", size = 0.5), axis.ticks  = element_line(size =1)) +
  theme(axis.text = element_text(size = 12), axis.title = element_text(size = 12), legend.position = "none") +
  labs(x="SES.MPD", y= "SES.MFD", Region="Region") 

figure2e <-  ggplot(SES.MND[SES.MD$Class == "Aves",], aes(x = PD, y = FD)) +
  ylim(-2.5, 2.3) + 
  geom_hline(yintercept = 0, color = "grey60", lty =2) + 
  geom_smooth(method = "lm", color = "grey40", fill = "grey80") + 
  geom_point(aes(color =  region), size =3) +  scale_color_manual(values = region.colors) +
  theme_bw() + theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(), 
                     panel.border = element_blank(), panel.grid = element_line("white"),
                     panel.background = element_blank(),
                     axis.line = element_line(colour = "black", size = 0.5), axis.ticks  = element_line(size =1)) +
  theme(axis.text = element_text(size = 12), axis.title = element_text(size = 12), legend.position = "none") +
  labs(x="SES.MNPD", y= "SES.MNFD", Region="Region") 

###(2) Community structure regression model ------
summary(lm(FD~PD, data = SES.MD[SES.MD$Class == "Mammalia",]))
summary(lm(FD~PD, data = SES.MND[SES.MND$Class == "Mammalia",]))
summary(lm(FD~PD, data = SES.MD[SES.MD$Class == "Aves",]))
summary(lm(FD~PD, data = SES.MND[SES.MND$Class == "Aves",]))

## Combine figures
figure2.right <- ggarrange(figure2b, figure2c, figure2d, figure2e, ncol = 2, nrow =2,
                          labels = c("(b)", "(c)", "(d)","(e)"),hjust=0.2, align = "hv")
ggarrange(NULL,Phylo.Statistics, NULL,figure2.right, ncol = 4, widths = c(0.01 ,0.5, 0.05,0.8),
          labels = c("","(a)","",""), hjust=0.2)+ bgcolor("white") + border("white")


#II. Regression model  (Figure 3, 4, 5) =======================
### 1. Check collinearity among SES.Structure.covariates for mammals: All correlation coeff. are <= 0.7 ------
library("PerformanceAnalytics")
unique.predictors <- SES.Structure.cov[SES.Structure.cov$Class == "Mammalia" & SES.Structure.cov$index == "PD",]
unique.predictors <- unique.predictors[,c( "M.mean.colonize.time", "A.mean.colonize.time", "Temp_deep_CV","LC_change", 
                                           "Modern_BIO4",  "EVI_mean_long", "EVI_sea_long","elev_range",  "Shannon")]
colnames(unique.predictors) <- c( "M.colonize.time", "A.colonize.time", "Temp_deep_CV","LC_change", 
                                  "Modern_BIO4",  "EVI_mean_long", "EVI_sea_long","Elev_range",  "Shannon")

#Check collinearity among predictors
chart.Correlation(unique.predictors, histogram=TRUE, pch=19) 

##2. Run model average for community Structures: all possible combinations of predictors-----------------
library(MuMIn) 
### Mammal --------------------------------------------------------------------------------------
model.cov <- c("M.mean.colonize.time", "A.mean.colonize.time", "Temp_deep_CV","LC_change", 
               "Modern_BIO4",  "EVI_mean_long", "EVI_sea_long","elev_range",  "Shannon")

lm.M.PD.cov.scale <- data.frame(scale(SES.Structure.cov[SES.Structure.cov$Class == "Mammalia" & SES.Structure.cov$index == "PD", model.cov]))
lm.M.PD.cov.scale <- cbind(lm.M.PD.cov.scale, SES.Structure.cov[SES.Structure.cov$Class == "Mammalia" & SES.Structure.cov$index == "PD", c("Site_code","mpd.obs.z", "mntd.obs.z")])

#### SES.MPD  -------
full.model.M.MPD <- lm(mpd.obs.z ~ M.mean.colonize.time + Temp_deep_CV + LC_change + Modern_BIO4 + 
                         EVI_mean_long + EVI_sea_long + elev_range + Shannon, data = lm.M.PD.cov.scale,  na.action = na.fail)
M.MPD.dredge <- MuMIn::dredge(full.model.M.MPD, rank = "AICc", evaluate=TRUE,beta = T, trace= F)
M.MPD.dredge.95p.avg <- model.avg(get.models(M.MPD.dredge, cumsum(weight) <= .95), fit=TRUE, rank = "AICc")
summary(M.MPD.dredge.95p.avg)

#### SES.MNPD  -------
full.model.M.MNPD <- lm(mntd.obs.z ~ M.mean.colonize.time + Temp_deep_CV + LC_change + Modern_BIO4 + 
                          EVI_mean_long + EVI_sea_long + elev_range + Shannon, data = lm.M.PD.cov.scale,  na.action = na.fail)

M.MNPD.dredge <- MuMIn::dredge(full.model.M.MNPD, rank = "AICc", beta=TRUE, evaluate=TRUE, trace= F, extra=list("adjR^2"))
M.MNPD.dredge.95p.avg <- model.avg(get.models(M.MNPD.dredge, cumsum(weight) <= .95),fit=TRUE)
summary(M.MNPD.dredge.95p.avg)


lm.M.FD.cov.scale <- data.frame(scale(SES.Structure.cov[SES.Structure.cov$Class == "Mammalia" & SES.Structure.cov$index == "FD", model.cov]))
lm.M.FD.cov.scale <- cbind(lm.M.FD.cov.scale, SES.Structure.cov[SES.Structure.cov$Class == "Mammalia" & SES.Structure.cov$index == "FD", c("Site_code","mpd.obs.z", "mntd.obs.z")])
#### SES.MFD  -------
full.model.M.MFD <- lm(mpd.obs.z  ~  M.mean.colonize.time + Temp_deep_CV + LC_change + Modern_BIO4 + 
                         EVI_mean_long + EVI_sea_long + elev_range + Shannon,  data = lm.M.FD.cov.scale,  na.action = na.fail)

M.MFD.dredge <- MuMIn::dredge(full.model.M.MFD, rank = "AICc", beta=TRUE, evaluate=TRUE, trace= F, extra=list("adjR^2"))
M.MFD.dredge.95p.avg <- model.avg(get.models(M.MFD.dredge, cumsum(weight) <= .95),fit=TRUE)
summary(M.MFD.dredge.95p.avg)

#### SES.MNFD  -------
full.model.M.MNFD <- lm(mntd.obs.z  ~  M.mean.colonize.time + Temp_deep_CV + LC_change + Modern_BIO4 + 
                          EVI_mean_long + EVI_sea_long + elev_range + Shannon,  data = lm.M.FD.cov.scale,  na.action = na.fail)

M.MNFD.dredge <- MuMIn::dredge(full.model.M.MNFD, rank = "AICc", beta=TRUE, evaluate=TRUE, trace= F, extra=list("adjR^2"))
M.MNFD.dredge.95p.avg <- model.avg(get.models(M.MNFD.dredge, cumsum(weight) <= .95),fit=TRUE)
summary(M.MNFD.dredge.95p.avg)

M.summ <- rbind(
  data.frame(summary(M.MPD.dredge.95p.avg)$coefmat.subset[-1,], model = rep("(a) SES.MPD", nrow(summary(M.MPD.dredge.95p.avg)$coefmat.subset[-1,])),
             lci.95 = confint(M.MPD.dredge.95p.avg, level = 0.95)[-1,1],
             uci.95 = confint(M.MPD.dredge.95p.avg, level = 0.95)[-1,2],
             lci.90 = confint(M.MPD.dredge.95p.avg, level = 0.90)[-1,1],
             uci.90 = confint(M.MPD.dredge.95p.avg, level = 0.90)[-1,2],
             var = row.names(summary(M.MPD.dredge.95p.avg)$coefmat.subset[-1,])),
  data.frame(summary(M.MNPD.dredge.95p.avg)$coefmat.subset[-1,], model = rep("(b) SES.MNPD", nrow(summary(M.MNPD.dredge.95p.avg)$coefmat.subset[-1,])),
             lci.95 = confint(M.MNPD.dredge.95p.avg, level = 0.95)[-1,1],
             uci.95 = confint(M.MNPD.dredge.95p.avg, level = 0.95)[-1,2],
             lci.90 = confint(M.MNPD.dredge.95p.avg, level = 0.90)[-1,1],
             uci.90 = confint(M.MNPD.dredge.95p.avg, level = 0.90)[-1,2],
             var = row.names(summary(M.MNPD.dredge.95p.avg)$coefmat.subset[-1,])),
  data.frame(summary(M.MFD.dredge.95p.avg)$coefmat.subset[-1,], model = rep("(c) SES.MFD", nrow(summary(M.MFD.dredge.95p.avg)$coefmat.subset[-1,])),
             lci.95 = confint(M.MFD.dredge.95p.avg, level = 0.95)[-1,1],
             uci.95 = confint(M.MFD.dredge.95p.avg, level = 0.95)[-1,2],
             lci.90 = confint(M.MFD.dredge.95p.avg, level = 0.90)[-1,1],
             uci.90 = confint(M.MFD.dredge.95p.avg, level = 0.90)[-1,2],
             var = row.names(summary(M.MFD.dredge.95p.avg)$coefmat.subset[-1,])),
  data.frame(summary(M.MNFD.dredge.95p.avg)$coefmat.subset[-1,], model = rep("(d) SES.MNFD", nrow(summary(M.MNFD.dredge.95p.avg)$coefmat.subset[-1,])),
             lci.95 = confint(M.MNFD.dredge.95p.avg, level = 0.95)[-1,1],
             uci.95 = confint(M.MNFD.dredge.95p.avg, level = 0.95)[-1,2],
             lci.90 = confint(M.MNFD.dredge.95p.avg, level = 0.90)[-1,1],
             uci.90 = confint(M.MNFD.dredge.95p.avg, level = 0.90)[-1,2],
             var = row.names(summary(M.MNFD.dredge.95p.avg)$coefmat.subset[-1,])))

M.summ$var <- factor(M.summ$var, levels = rev(c("Temp_deep_CV","LC_change", 
                                                "Modern_BIO4",  "EVI_mean_long", "EVI_sea_long","elev_range",  "Shannon", "M.mean.colonize.time")))
M.summ$model <- factor(M.summ$model, levels = c("(a) SES.MPD", "(b) SES.MNPD", "(c) SES.MFD", "(d) SES.MNFD"))

ggplot(M.summ, aes(x = var, y =  Estimate)) +
  facet_wrap(~model, ncol = 4) +
  scale_x_discrete(labels = rev(c("Temperature variablity\n since 3.3 Mya", 
                                  "Land cover change\n since Holocene", "Temperature seasonality", "Productivity means", "Productivity seasonality",
                                  "Elevation range","Habitat diversity","Colonization time"))) +
  geom_hline(yintercept = 0, lty = 2, col = "grey60") +
  geom_point(size = 4) + ylim(-1.1,1.1) +
  geom_linerange(aes(x = var, ymin = lci.95, ymax = uci.95), lwd = 1) +
  theme_bw() + theme( panel.spacing = unit(1.5, "lines"),
                      panel.grid.major = element_blank(), panel.grid.minor = element_blank(), 
                      axis.line = element_line(colour = "black"), legend.position = "none") +
  theme(axis.text = element_text(size = 14),
        strip.text.x = element_text(size = 16, face="bold"),
        axis.title = element_text(size = 16),
        strip.background = element_rect(fill =NA, color = NA)) +
  labs(x="", y= "Model averaged standardized coefficient") +
  coord_flip()

### Bird --------------------------------------------------------------------------------------------------
lm.A.PD.cov.scale <- data.frame(scale(SES.Structure.cov[SES.Structure.cov$Class == "Aves" & SES.Structure.cov$index == "PD", model.cov]))
lm.A.PD.cov.scale <- cbind(lm.A.PD.cov.scale, SES.Structure.cov[SES.Structure.cov$Class == "Aves" & SES.Structure.cov$index == "PD", c("Site_code","mpd.obs.z", "mntd.obs.z")])

#### SES.MPD  -------
full.model.A.MPD <- lm(mpd.obs.z ~ A.mean.colonize.time + Temp_deep_CV + LC_change + Modern_BIO4 + 
                         EVI_mean_long + EVI_sea_long + elev_range + Shannon, data = lm.A.PD.cov.scale,  na.action = na.fail)
A.MPD.dredge <- MuMIn::dredge(full.model.A.MPD, rank = "AICc", evaluate=TRUE,beta = T, trace= F)
A.MPD.dredge.95p.avg <- model.avg(get.models(A.MPD.dredge, cumsum(weight) <= .95), fit=TRUE, rank = "AICc")
summary(A.MPD.dredge.95p.avg)

#### SES.MNPD  -------
full.model.A.MNPD <- lm(mntd.obs.z ~ A.mean.colonize.time + Temp_deep_CV + LC_change + Modern_BIO4 + 
                          EVI_mean_long + EVI_sea_long + elev_range + Shannon, data = lm.A.PD.cov.scale,  na.action = na.fail)

A.MNPD.dredge <- MuMIn::dredge(full.model.A.MNPD, rank = "AICc", beta=TRUE, evaluate=TRUE, trace= F, extra=list("adjR^2"))
A.MNPD.dredge.95p.avg <- model.avg(get.models(A.MNPD.dredge, cumsum(weight) <= .95),fit=TRUE)
summary(A.MNPD.dredge.95p.avg)

lm.A.FD.cov.scale <- data.frame(scale(SES.Structure.cov[SES.Structure.cov$Class == "Aves" & SES.Structure.cov$index == "FD", model.cov]))
lm.A.FD.cov.scale <- cbind(lm.A.FD.cov.scale, SES.Structure.cov[SES.Structure.cov$Class == "Aves" & SES.Structure.cov$index == "FD", c("Site_code","mpd.obs.z", "mntd.obs.z")])
#### SES.MFD  -------
full.model.A.MFD <- lm(mpd.obs.z  ~  A.mean.colonize.time + Temp_deep_CV + LC_change + Modern_BIO4 + 
                         EVI_mean_long + EVI_sea_long + elev_range + Shannon,  data = lm.A.FD.cov.scale,  na.action = na.fail)

A.MFD.dredge <- MuMIn::dredge(full.model.A.MFD, rank = "AICc", beta=TRUE, evaluate=TRUE, trace= F, extra=list("adjR^2"))
A.MFD.dredge.95p.avg <- model.avg(get.models(A.MFD.dredge, cumsum(weight) <= .95),fit=TRUE)
summary(A.MFD.dredge.95p.avg)

#### SES.MNFD  -------
full.model.A.MNFD <- lm(mntd.obs.z  ~  A.mean.colonize.time + Temp_deep_CV + LC_change + Modern_BIO4 + 
                          EVI_mean_long + EVI_sea_long + elev_range + Shannon,  data = lm.A.FD.cov.scale,  na.action = na.fail)

A.MNFD.dredge <- MuMIn::dredge(full.model.A.MNFD, rank = "AICc", beta=TRUE, evaluate=TRUE, trace= F, extra=list("adjR^2"))
A.MNFD.dredge.95p.avg <- model.avg(get.models(A.MNFD.dredge, cumsum(weight) <= .95),fit=TRUE)
summary(A.MNFD.dredge.95p.avg)

A.summ <- rbind(
  data.frame(summary(A.MPD.dredge.95p.avg)$coefmat.subset[-1,], model = rep("(a) SES.MPD", nrow(summary(A.MPD.dredge.95p.avg)$coefmat.subset[-1,])),
             lci.95 = confint(A.MPD.dredge.95p.avg, level = 0.95)[-1,1],
             uci.95 = confint(A.MPD.dredge.95p.avg, level = 0.95)[-1,2],
             lci.90 = confint(A.MPD.dredge.95p.avg, level = 0.90)[-1,1],
             uci.90 = confint(A.MPD.dredge.95p.avg, level = 0.90)[-1,2],
             var = row.names(summary(A.MPD.dredge.95p.avg)$coefmat.subset[-1,])),
  data.frame(summary(A.MNPD.dredge.95p.avg)$coefmat.subset[-1,], model = rep("(b) SES.MNPD", nrow(summary(A.MNPD.dredge.95p.avg)$coefmat.subset[-1,])),
             lci.95 = confint(A.MNPD.dredge.95p.avg, level = 0.95)[-1,1],
             uci.95 = confint(A.MNPD.dredge.95p.avg, level = 0.95)[-1,2],
             lci.90 = confint(A.MNPD.dredge.95p.avg, level = 0.90)[-1,1],
             uci.90 = confint(A.MNPD.dredge.95p.avg, level = 0.90)[-1,2],
             var = row.names(summary(A.MNPD.dredge.95p.avg)$coefmat.subset[-1,])),
  data.frame(summary(A.MFD.dredge.95p.avg)$coefmat.subset[-1,], model = rep("(c) SES.MFD", nrow(summary(A.MFD.dredge.95p.avg)$coefmat.subset[-1,])),
             lci.95 = confint(A.MFD.dredge.95p.avg, level = 0.95)[-1,1],
             uci.95 = confint(A.MFD.dredge.95p.avg, level = 0.95)[-1,2],
             lci.90 = confint(A.MFD.dredge.95p.avg, level = 0.90)[-1,1],
             uci.90 = confint(A.MFD.dredge.95p.avg, level = 0.90)[-1,2],
             var = row.names(summary(A.MFD.dredge.95p.avg)$coefmat.subset[-1,])),
  data.frame(summary(A.MNFD.dredge.95p.avg)$coefmat.subset[-1,], model = rep("(d) SES.MNFD", nrow(summary(A.MNFD.dredge.95p.avg)$coefmat.subset[-1,])),
             lci.95 = confint(A.MNFD.dredge.95p.avg, level = 0.95)[-1,1],
             uci.95 = confint(A.MNFD.dredge.95p.avg, level = 0.95)[-1,2],
             lci.90 = confint(A.MNFD.dredge.95p.avg, level = 0.90)[-1,1],
             uci.90 = confint(A.MNFD.dredge.95p.avg, level = 0.90)[-1,2],
             var = row.names(summary(A.MNFD.dredge.95p.avg)$coefmat.subset[-1,])))

A.summ$var <- factor(A.summ$var, levels = rev(c("Temp_deep_CV","LC_change", 
                                                "Modern_BIO4",  "EVI_mean_long", "EVI_sea_long","elev_range",  "Shannon","A.mean.colonize.time")))
A.summ$model <- factor(A.summ$model, levels = c("(a) SES.MPD", "(b) SES.MNPD", "(c) SES.MFD", "(d) SES.MNFD"))

ggplot(A.summ, aes(x = var, y =  Estimate)) +
  facet_wrap(~model, ncol = 4) +
  scale_x_discrete(labels = rev(c("Temperature variablity\n since 3.3 Mya", 
                                  "Land cover change\n since Holocene", "Temperature seasonality", "Productivity means", "Productivity seasonality",
                                  "Elevation range","Habitat diversity","Colonization time"))) +
  geom_hline(yintercept = 0, lty = 2, col = "grey60") +
  geom_point(size = 4) +
  geom_linerange(aes(x = var, ymin = lci.95, ymax = uci.95), lwd = 1) +
  theme_bw() + theme( panel.spacing = unit(1.5, "lines"),
                      panel.grid.major = element_blank(), panel.grid.minor = element_blank(), 
                      axis.line = element_line(colour = "black"), legend.position = "none") +
  theme(axis.text = element_text(size = 14),
        strip.text.x = element_text(size = 16, face="bold"),
        axis.title = element_text(size = 16),
        strip.background = element_rect(fill =NA, color = NA)) +
  labs(x="", y= "Model averaged standardized coefficient") +
  coord_flip()

##2. Summed model weights --------------------------------------------------------------------------------------------------
sw <- as.data.frame(rbind(cbind(names(M.MPD.dredge.95p.avg$sw), M.MPD.dredge.95p.avg$sw, 
                                rep("Mammalia", length(M.MPD.dredge.95p.avg$sw)),
                                rep("SES.MPD", length(M.MPD.dredge.95p.avg$sw))),
                          cbind(names(M.MNPD.dredge.95p.avg$sw), M.MNPD.dredge.95p.avg$sw,
                                rep("Mammalia", length(M.MPD.dredge.95p.avg$sw)),
                                rep("SES.MNPD", length(M.MNPD.dredge.95p.avg$sw))),
                          cbind(names(M.MFD.dredge.95p.avg$sw), M.MFD.dredge.95p.avg$sw,
                                rep("Mammalia", length(M.MFD.dredge.95p.avg$sw)),
                                rep("SES.MFD", length(M.MFD.dredge.95p.avg$sw))),
                          cbind(names(M.MNFD.dredge.95p.avg$sw), M.MNFD.dredge.95p.avg$sw,
                                rep("Mammalia", length(M.MNFD.dredge.95p.avg$sw)),
                                rep("SES.MNFD", length(M.MNFD.dredge.95p.avg$sw))),
                          cbind(names(A.MPD.dredge.95p.avg$sw), A.MPD.dredge.95p.avg$sw, 
                                rep("Aves", length(A.MPD.dredge.95p.avg$sw)),
                                rep("SES.MPD", length(A.MPD.dredge.95p.avg$sw))),
                          cbind(names(A.MNPD.dredge.95p.avg$sw), A.MNPD.dredge.95p.avg$sw, 
                                rep("Aves", length(A.MNPD.dredge.95p.avg$sw)),
                                rep("SES.MNPD", length(A.MNPD.dredge.95p.avg$sw))),
                          cbind(names(A.MFD.dredge.95p.avg$sw), A.MFD.dredge.95p.avg$sw,
                                rep("Aves", length(A.MFD.dredge.95p.avg$sw)),
                                rep("SES.MFD", length(M.MFD.dredge.95p.avg$sw))),
                          cbind(names(A.MNFD.dredge.95p.avg$sw), A.MNFD.dredge.95p.avg$sw,
                                rep("Aves", length(A.MNFD.dredge.95p.avg$sw)),
                                rep("SES.MNFD", length(A.MNFD.dredge.95p.avg$sw)))))

sw$V2 <- round(as.numeric(as.character(sw$V2)),3)
colnames(sw) <- c("Predictor", "SW", "Class","Structure")

sw$Predictor <- factor(sw$Predictor, levels = c( "Temp_deep_CV","LC_change", 
                                                "Modern_BIO4",  "EVI_mean_long", "EVI_sea_long","elev_range",  "Shannon",
                                                "M.mean.colonize.time", "A.mean.colonize.time"),
                       labels = c("Temperature variability since 3.3 Mya", "Land cover change since Holocene",
                                  "Temperature seasonality", "Productivity means", "Productivity seasonality", "Elevation range", "Habitat diversity",
                                  "Colonization time", "Colonization time"))
sw$Structure <- factor(sw$Structure, levels = c("SES.MPD", "SES.MNPD", "SES.MFD", "SES.MNFD"))
sw$Class <- factor(sw$Class, levels = c("Mammalia", "Aves"))

model.col <- c("SES.MPD" = "#838383", "SES.MNPD" = "#dbb374", "SES.MFD" = "dodgerblue3", "SES.MNFD" = "#17b0cb")
sw1 <- ggplot(data = sw[sw$Class == "Mammalia",], aes(x= Predictor, y= SW, fill = Structure)) +
  facet_wrap(~Class, ncol = 1)+
  geom_hline(yintercept = 0.5, lty = 2, col = "grey60") +
  geom_bar(stat="identity", position=position_dodge())+
  ylim(c(0,1.3)) +
  scale_fill_manual(values = model.col) +
  theme_bw() + 
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(), 
        panel.border = element_blank(),
        panel.grid = element_line("white"),
        panel.background = element_blank(),
        axis.line = element_line(colour = "black", linewidth = 0.5),
        axis.ticks  = element_line(size =1)) +
  scale_x_discrete(labels = c( "Temperature variability\n since 3.3 Mya", 
                              "Land cover change\n since Holocene", "Temperature seasonality", "Productivity means", "Productivity seasonality",
                              "Elevation range","Habitat diversity","Colonization time")) +
  theme(axis.text.x  = element_text(size = 16, angle= 60,  hjust = 1),
        axis.text.y  = element_text(size = 16),
        axis.title.y  = element_text(size = 18, face = "bold"),
        legend.text = element_text(size = 18),
        legend.title = element_text(size = 18, face = "bold"),
        strip.background = element_blank(),
        strip.text = element_blank(),
        plot.title = element_text(face="bold"))+
  theme(legend.position = "top") + 
  annotate("segment", x=-Inf, xend=Inf, y=-Inf, yend=-Inf, size =1)+
  labs(x = "", y = "Relative variable importance", fill = "Community structure") 

sw2 <- ggplot(data = sw[sw$Class == "Aves",], aes(x= Predictor, y= SW, fill = Structure)) +
  geom_hline(yintercept = 0.5, lty = 2, col = "grey60") +
  geom_bar(stat="identity", position=position_dodge())+
  ylim(c(0,1.3)) +
  scale_fill_manual(values = model.col) +
  theme_bw() + 
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(), 
        panel.border = element_blank(),
        panel.grid = element_line("white"),
        panel.background = element_blank(),
        axis.line = element_line(colour = "black", size = 0.5),
        axis.ticks  = element_line(size =1)) +
  scale_x_discrete(labels = c("Temperature variability\n since 3.3 Mya", 
                              "Land cover change\n since Holocene", "Temperature seasonality", "Productivity means", "Productivity seasonality",
                              "Elevation range","Habitat diversity","Colonization time")) +
  theme(axis.text.x  = element_text(size = 16, angle= 60,  hjust = 1),
        axis.text.y  = element_text(size = 16),
        axis.title.y  = element_text(size = 18, face = "bold"),
        legend.text = element_text(size = 18),
        legend.title = element_text(size = 18, face = "bold"),
        strip.background = element_blank(),
        strip.text = element_blank(),
        plot.title = element_text(face="bold"))+
  theme(legend.position = "top") + 
  annotate("segment", x=-Inf, xend=Inf, y=-Inf, yend=-Inf, size =1)+
  labs(x = "", y = "Relative variable importance", fill = "Community structure")

ggarrange(sw1+ rremove("ylab") + rremove("xlab")+ rremove("x.text"), 
          NULL,
          sw2 + rremove("ylab"), nrow = 3, heights = c(0.4, 0.03, 0.95), 
          labels = c("(a)","","(b)"), hjust = 0, vjust = 0.8,font.label = list(size = 16), common.legend = T)+
  bgcolor("white") + border("white")


# Supp_I. Distribution of community structures (Supplementary Information Figure S) =======
figureS11 <- rbind(data.frame(SES.Value = SES.Structure.cov[SES.Structure.cov$Class == "Mammalia" & SES.Structure.cov$index =="PD",]$mpd.obs.z,
                            Class = "Mammalia",Structure = "SES.MPD",
                            Region  = SES.Structure.cov[SES.Structure.cov$Class == "Mammalia" & SES.Structure.cov$index =="PD",]$region),
                 data.frame(SES.Value = SES.Structure.cov[SES.Structure.cov$Class == "Mammalia" & SES.Structure.cov$index =="PD",]$mntd.obs.z,
                            Class = "Mammalia",Structure = "SES.MNPD",
                            Region  = SES.Structure.cov[SES.Structure.cov$Class == "Mammalia" & SES.Structure.cov$index =="PD",]$region),
                 data.frame(SES.Value = SES.Structure.cov[SES.Structure.cov$Class == "Mammalia" & SES.Structure.cov$index =="FD",]$mpd.obs.z,
                            Class = "Mammalia",Structure = "SES.MFD",
                            Region  = SES.Structure.cov[SES.Structure.cov$Class == "Mammalia" & SES.Structure.cov$index =="PD",]$region),
                 data.frame(SES.Value = SES.Structure.cov[SES.Structure.cov$Class == "Mammalia" & SES.Structure.cov$index =="FD",]$mntd.obs.z,
                            Class = "Mammalia",Structure = "SES.MNFD",
                            Region  = SES.Structure.cov[SES.Structure.cov$Class == "Mammalia" & SES.Structure.cov$index =="PD",]$region),
                 #bird
                 data.frame(SES.Value = SES.Structure.cov[SES.Structure.cov$Class == "Aves" & SES.Structure.cov$index =="PD",]$mpd.obs.z,
                            Class = "Aves",Structure = "SES.MPD",
                            Region  = SES.Structure.cov[SES.Structure.cov$Class == "Aves" & SES.Structure.cov$index =="PD",]$region),
                 data.frame(SES.Value = SES.Structure.cov[SES.Structure.cov$Class == "Aves" & SES.Structure.cov$index =="PD",]$mntd.obs.z,
                            Class = "Aves",Structure = "SES.MNPD",
                            Region  = SES.Structure.cov[SES.Structure.cov$Class == "Aves" & SES.Structure.cov$index =="FD",]$region),
                 data.frame(SES.Value = SES.Structure.cov[SES.Structure.cov$Class == "Aves" & SES.Structure.cov$index =="FD",]$mpd.obs.z,
                            Class = "Aves",Structure = "SES.MFD",
                            Region  = SES.Structure.cov[SES.Structure.cov$Class == "Aves" & SES.Structure.cov$index =="FD",]$region),
                 data.frame(SES.Value = SES.Structure.cov[SES.Structure.cov$Class == "Aves" & SES.Structure.cov$index =="FD",]$mntd.obs.z,
                            Class = "Aves",Structure = "SES.MNFD",
                            Region  = SES.Structure.cov[SES.Structure.cov$Class == "Aves" & SES.Structure.cov$index =="FD",]$region))

figureS11$Structure <- factor(figureS11$Structure, levels = c("SES.MPD", "SES.MNPD", "SES.MFD","SES.MNFD"))
figureS11$Region <- factor(figureS11$Region, levels = c("S.E.Asia", "Africa", "C.America", "S.America"))
figureS11$Class <- factor(figureS11$Class, levels = c("Mammalia", "Aves"))

figureS11.plot <- ggplot(data = figureS11, aes(x= Structure, y= SES.Value, color = Region, shape = Class, group = Class)) +
  ylim(c(-2.5,3)) +
  geom_hline(yintercept = 0, colour = "grey60", linetype = 2) +
  geom_hline(yintercept = 1.96, colour = "grey80", linetype = 2) +
  geom_hline(yintercept = -1.96, colour = "grey80", linetype = 2) +
  scale_color_manual(values = region.colors,
                     label = c("S.E. Asia", "Africa",  "C. America", "S. America")) +
  scale_shape_manual(values=c(16, 17))+
  geom_point(position=position_jitterdodge(jitter.width = 0.6),
             size = 3, alpha = 0.8) +
  geom_text(x=0.9, y= -2.3, label="clustered", col = "grey80") +
  geom_text(x=0.9, y= 2.3, label="overdispersed", col = "grey80") +
  theme_bw() + 
  theme(axis.text  = element_text(size = 12),
        axis.title.y  = element_text(size = 14),
        axis.ticks  = element_line(size =1), axis.line = element_line(size = 0.25),
        panel.grid = element_line("white"),
        line = element_line(size = 5),
        legend.text = element_text(size = 10))+ 
  labs(x = "", y = "Standardized effect size", color = "Region", shape = "Class")

# Supp_II. Relationship between tip speciation rate and colonization time  =====
##Visualize and linear regression model
unique.colonzation.time.sp.speciation <- SES.Structure.cov[SES.Structure.cov$Class == "Mammalia" & SES.Structure.cov$index == "PD",]
unique.colonzation.time.sp.speciation <- unique.colonzation.time.sp.speciation[,c( "M.mean.colonize.time", "A.mean.colonize.time", "M.mean.DR", "A.mean.DR")]

ggplot() +
  geom_point(data = unique.colonzation.time.sp.speciation, aes(x = M.mean.colonize.time, y = M.mean.DR),size = 3, color = "forestgreen") +  
  geom_smooth( data = unique.colonzation.time.sp.speciation, aes(x = M.mean.colonize.time, y = M.mean.DR), method = "lm", color = "forestgreen", fill = "forestgreen") + 
  geom_point(data = unique.colonzation.time.sp.speciation, aes(x = A.mean.colonize.time, y = A.mean.DR),size = 3, color = "goldenrod3") +  
  geom_smooth( data = unique.colonzation.time.sp.speciation, aes(x = A.mean.colonize.time, y = A.mean.DR), method = "lm", color = "goldenrod3", fill = "goldenrod3") + 
  theme_bw() + theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(), 
                     panel.border = element_blank(), panel.grid = element_line("white"),
                     panel.background = element_blank(),
                     axis.line = element_line(colour = "black", size = 0.5), axis.ticks  = element_line(size =1)) +
  theme(axis.text = element_text(size = 12), axis.title = element_text(size = 12), legend.position = "right") +
  labs(x="Colonization time", y= "Mean tip speciation rate", color = "Class", fill = "Class") 

summary(lm(M.mean.DR~M.mean.colonize.time, data = unique.colonzation.time.sp.speciation))
summary(lm(A.mean.DR~A.mean.colonize.time, data = unique.colonzation.time.sp.speciation))

