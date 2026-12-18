#
# This R script compares the standardized effect sizes of phylogenetic community structure and niche conservatism
#   relative to regional species pools and relative to global species pool across 15 TEAM study site 
#   - Using mammal species as an example. 
#  
# Species have matched phylogeny and functional traits are considered as global species pool
#   - 5257 mammal species
# 
#  Input: 1. Species occurrence in 15 TEAM study sites with scientific name to link trait datasets and phylogeny
#               TEAM_SpList_unify_name.csv (this study)
#         2. 1-k credible sets of species-level, time-calibrated phylogeny (acquired from VertLife http://vertlife.org)
#               (1) mammal_tree.nex
#         3. Species-level trait datasets
#               (1) trait_data_imputed.csv  (acquired from Soria et al., 2021. Ecology)
#         4. Phylogenetic statistics relative to regional species pool 
#               Phylogenetic_signal_niche_by_realm_raw.csv (this study)
#         5. Phylogenetic structure relative to regional species pool 
#               TEAM_PD_FD_Model_variables.csv (this study)
#    
# Output: 1. The modified S3 statistic value of four tropical regional species pools of mammals
#               Phylogenetic_signal_niche_by_global_species_pool_raw.csv
#         2. Mammal observed and tip-shuffled mpd and mnpd relative to global species pool 
#               TEAM_PD_global_species_pool.csv

library(data.table); library(dplyr); library(stringr)
library(phytools);library(ape); library(picante)
library(adiv)
library(ggplot2); library(ggpubr)

setwd("/Users/ch72/Documents/Rice/Lab/Project/TEAM_PD/Draft/Submission/Data_Code")
source("./PhylogenyFunctions.R")

#I. Collect the global species pool of mammals ==================================
#call phylogeny data
mammal.tree <- read.nexus("mammal_tree.nex") 
length(mammal.tree[[1]]$tip.label) #5911 species 

#call functional trait data 
M.Func <- fread("/Users/ch72/Documents/Rice/Lab/Data/Mammal_Trait/COMBINE/trait_data_imputed.csv")    #Data from Soria et al. 2021. Ecology. COMBINE dataset
M.Func<- M.Func[,c("iucn2020_binomial","adult_mass_g","det_diet_breadth_n","trophic_level",
                   "foraging_stratum", "activity_cycle","habitat_breadth_n")]
length(unique(M.Func$iucn2020_binomial))
M.Func$iucn2020_binomial <- str_replace(M.Func$iucn2020_binomial, ' ', '_')

M.Func.full <- M.Func[M.Func$iucn2020_binomial %in% mammal.tree[[1]]$tip.label,]
#Sylvilagus_brasiliensis does not have habitat_breadth_n
#1 habitat type: https://www.iucnredlist.org/species/87491102/45191186#habitat-ecology
M.Func.full[M.Func.full$iucn2020_binomial == "Sylvilagus_brasiliensis",]$habitat_breadth_n <- 1
#Loxodonta_africana      does not have habitat_breadth_n
#6 habitat types: https://www.iucnredlist.org/species/181008073/204401095#habitat-ecology
M.Func.full[M.Func.full$iucn2020_binomial == "Loxodonta_africana",]$habitat_breadth_n <- 6
M.Func.full <- unique(M.Func.full)

M.Func.full.no.na <- M.Func.full[is.na(M.Func.full$adult_mass_g) == F,]
M.Func.full.no.na <- M.Func.full[is.na(M.Func.full$trophic_level) == F,]
M.Func.full.no.na <- M.Func.full[is.na(M.Func.full$foraging_stratum) == F,]
M.Func.full.no.na <- M.Func.full[is.na(M.Func.full$activity_cycle) == F,]
M.Func.full.no.na <- M.Func.full[is.na(M.Func.full$det_diet_breadth_n) == F,]
M.Func.full.no.na <- M.Func.full[is.na(M.Func.full$habitat_breadth_n) == F,]
length(M.Func.full.no.na$iucn2020_binomial) #5257 species have sufficient ecological traits 
M.Func.full.no.na$iucn2020_binomial <- gsub(" ", "_", M.Func.full.no.na$iucn2020_binomial)

#all 5257 species match with phylogeny 
nrow(M.Func.full.no.na[M.Func.full.no.na$iucn2020_binomial %in% mammal.tree[[1]]$tip.label,]) 

# II. Measure phylogenetic statistics for the phylogenetic signal in the full mammal tree of global species pool  ========
#
#      Required: PhylogenyFunctions.R (this study)
#      Output:  The modified S3 statistic value of four tropical regional species pools of mammals 
#                 Phylogenetic_signal_niche_by_global_species_pool_raw.csv
#

# Create functional trait matrix of the global species pool 
M.Func.global.sp <- data.frame(occur = rep(1, length(unique(M.Func.full.no.na$iucn2020_binomial))))
M.Func.global.sp$Sci_name <- sort(unique(M.Func.full.no.na$iucn2020_binomial))

M.Func.global.sp.presence <- M.Func.global.sp[,-2]
names(M.Func.global.sp.presence) <- M.Func.global.sp$Sci_name

M.Func.global <- data.frame(M.Func.full.no.na[,-1])
rownames(M.Func.global) <- M.Func.full.no.na$iucn2020_binomial

dist.M.Func.global <- dist(M.Func.global)


#set tree sampling parameters for measuring phylogenetic structures
set.seed(123)
sample.tree.n <- 100
sample.tree <- sample(1:1000, size =  sample.tree.n, replace = F)
#Sample the 10 trees from the 100 sampled tree to measure pylogenetic statistics 
# relative to global species pool
sample.tree.PS.n <- 10
sample.tree.PS <- sample(sample.tree, size =  sample.tree.PS.n, replace = F)

##1. Measure node weight distribution ------ 
M.PS.global.dt <- c()
for (z in 1:sample.tree.PS.n) {
  print(z)
  #matched.tree <- ape::drop.tip(mammal.tree[[sample.tree.PS[z]]], mammal.tree[[sample.tree.PS[z]]]$tip.label[!mammal.tree[[sample.tree.PS[z]]]$tip.label %in% M.Func.full.no.na$iucn2020_binomial]) 
  matched.tree <- ape::drop.tip(mammal.tree[[sample.tree.PS.other[z]]], mammal.tree[[sample.tree.PS.other[z]]]$tip.label[!mammal.tree[[sample.tree.PS.other[z]]]$tip.label %in% M.Func.full.no.na$iucn2020_binomial]) 
  M.dec.wt.global <- decdiv(matched.tree, M.Func.global.sp.presence, dist.M.Func.global, option = 2, formula = "QE")
  ## Measure Phylogenetic signal with ordered node weights with function PS.order()
  # Modified S3 Statistics from Prinzing et al. 2021
  M.PS.global.dt <- rbind(M.PS.global.dt,
                          data.frame(Realm = "Complete tree",
                                     Phylo_signal = PS.order(M.dec.wt.global, matched.tree)[[2]],
                                     Phylo_tree = sample.tree.PS.other[z]))
}
write.csv(M.PS.global.dt, "Phylogenetic_signal_niche_by_global_species_pool_raw.csv", row.names = F)

##2. Compare phylogenetic signals between regional species pools and the global species pool ----------------
#call phylogenetic signals relative to regional species pool
PS.raw <- read.csv("./Phylogenetic_signal_niche_by_realm_raw.csv")
PS.summ <- PS.raw[PS.raw$Class == "M",] %>% group_by(Class, Realm) %>% summarize(PS.mean = round(mean(Phylo_signal),2))
PS.summ$Pool <- "Regional"

PS.compare <- rbind(PS.summ,
                 data.frame(Class = "M",
                            Realm = "Global",
                            PS.mean = round(mean(M.PS.global.dt$Phylo_signal),2),
                            Pool = "Global"))

##Visualize the differences
PS.compare$Region <- factor(PS.compare$Realm, levels = c("SEAsia","Africa","CAmerica","SAmerica", "Global"),
                            labels = c("S.E.Asia","Africa","C.America","S.America", "Global"))
region.colors <- c("S.E.Asia" = "#e6aaf0", "Africa" = "#ffb453", "C.America" = "#2c7da0", "S.America" ="#adc9bc",
                   "Global" = "grey40")
Phylo.Statistics.compare <- ggplot(PS.compare, aes(Pool, PS.mean, col = Region)) +
  geom_jitter(alpha = 0.8, size = 4, width = 0.1) +
  scale_color_manual(values = region.colors) +
  ylim(c(0.25,1)) +  theme_bw() + 
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(), 
        panel.border = element_blank(), panel.grid = element_line("white"),
        panel.background = element_blank(),
        axis.line = element_line(colour = "black", linewidth = 0.5), axis.ticks  = element_line(size =1)) +
  theme(axis.text  = element_text(size = 14), axis.title  = element_text(size = 14),
        legend.text = element_text(size = 12), legend.title = element_text(size = 14))+
  labs(x = "", y = "Phylogenetic statistics", col = "Region")


# III. Measure phylogenetic structure by tip-shuffling with the full mammal tree of global species pool  ========
#
#      Output: Mammal observed and tip-shuffled mpd and mnpd relative to global species pool (Figure S13)
#                   TEAM_PD_global_species_pool.csv
#      
## Species list of the global species pool
M.global.sp <- M.Func.full.no.na$iucn2020_binomial

## Species list of TEAM study sites
SpList <- fread("TEAM_SpList_unify_name.csv")
SpList.M <- SpList[SpList$Class== "Mammalia",]
unique(SpList.M$site_code)

## 1. Generate species absence-presence occurrence in the global species pool for each study site ----
observed.comm.full.M.abp <- data.frame(BBS = rep(0, length(unique(mammal.tree[[1]]$tip.label))),
                                       NAK = rep(0, length(unique(mammal.tree[[1]]$tip.label))),
                                       PSH = rep(0, length(unique(mammal.tree[[1]]$tip.label))),
                                       BIF = rep(0, length(unique(mammal.tree[[1]]$tip.label))),
                                       UDZ = rep(0, length(unique(mammal.tree[[1]]$tip.label))),
                                       NNN = rep(0, length(unique(mammal.tree[[1]]$tip.label))),
                                       KRP = rep(0, length(unique(mammal.tree[[1]]$tip.label))),
                                       CAX = rep(0, length(unique(mammal.tree[[1]]$tip.label))),
                                       COU = rep(0, length(unique(mammal.tree[[1]]$tip.label))),
                                       CSN = rep(0, length(unique(mammal.tree[[1]]$tip.label))),
                                       YAS = rep(0, length(unique(mammal.tree[[1]]$tip.label))),
                                       YAN = rep(0, length(unique(mammal.tree[[1]]$tip.label))),
                                       MAS = rep(0, length(unique(mammal.tree[[1]]$tip.label))),
                                       BCI = rep(0, length(unique(mammal.tree[[1]]$tip.label))),
                                       VB = rep(0, length(unique(mammal.tree[[1]]$tip.label))))
observed.comm.full.M.abp$Sci_name <- sort(unique(mammal.tree[[1]]$tip.label))

### Fill in community species presence 
observed.comm.full.M.abp[observed.comm.full.M.abp$Sci_name %in% 
                           SpList.M[SpList.M$site_code == "BBS",]$Sci_name_phylo,]$BBS <- 1
observed.comm.full.M.abp[observed.comm.full.M.abp$Sci_name %in% 
                           SpList.M[SpList.M$site_code == "NAK",]$Sci_name_phylo,]$NAK <- 1
observed.comm.full.M.abp[observed.comm.full.M.abp$Sci_name %in% 
                           SpList.M[SpList.M$site_code == "PSH",]$Sci_name_phylo,]$PSH <- 1
observed.comm.full.M.abp[observed.comm.full.M.abp$Sci_name %in% 
                           SpList.M[SpList.M$site_code == "BIF",]$Sci_name_phylo,]$BIF <- 1
observed.comm.full.M.abp[observed.comm.full.M.abp$Sci_name %in% 
                           SpList.M[SpList.M$site_code == "UDZ",]$Sci_name_phylo,]$UDZ <- 1
observed.comm.full.M.abp[observed.comm.full.M.abp$Sci_name %in% 
                           SpList.M[SpList.M$site_code == "NNN",]$Sci_name_phylo,]$NNN <- 1
observed.comm.full.M.abp[observed.comm.full.M.abp$Sci_name %in% 
                           SpList.M[SpList.M$site_code == "KRP",]$Sci_name_phylo,]$KRP <- 1
observed.comm.full.M.abp[observed.comm.full.M.abp$Sci_name %in% 
                           SpList.M[SpList.M$site_code == "CAX",]$Sci_name_phylo,]$CAX <- 1
observed.comm.full.M.abp[observed.comm.full.M.abp$Sci_name %in% 
                           SpList.M[SpList.M$site_code == "COU",]$Sci_name_phylo,]$COU <- 1
observed.comm.full.M.abp[observed.comm.full.M.abp$Sci_name %in% 
                           SpList.M[SpList.M$site_code == "CSN",]$Sci_name_phylo,]$CSN <- 1
observed.comm.full.M.abp[observed.comm.full.M.abp$Sci_name %in% 
                           SpList.M[SpList.M$site_code == "YAS",]$Sci_name_phylo,]$YAS <- 1
observed.comm.full.M.abp[observed.comm.full.M.abp$Sci_name %in% 
                           SpList.M[SpList.M$site_code == "YAN",]$Sci_name_phylo,]$YAN <- 1
observed.comm.full.M.abp[observed.comm.full.M.abp$Sci_name %in% 
                           SpList.M[SpList.M$site_code == "MAS",]$Sci_name_phylo,]$MAS <- 1
observed.comm.full.M.abp[observed.comm.full.M.abp$Sci_name %in% 
                           SpList.M[SpList.M$site_code == "BCI",]$Sci_name_phylo,]$BCI <- 1
observed.comm.full.M.abp[observed.comm.full.M.abp$Sci_name %in% 
                           SpList.M[SpList.M$site_code == "VB",]$Sci_name_phylo,]$VB <- 1

observed.comm.full.M.abp.t <- t(observed.comm.full.M.abp[,-16])
colnames(observed.comm.full.M.abp.t) <- observed.comm.full.M.abp$Sci_name

## 2. Shuffling tip-label across the 100 mammal trees of the global species pool ----------
TEAM.M.observed.ses.sim.global <- c()
for (z in 1:sample.tree.PS.n){
  print(z)
  #5257 species of the global species pool
  matched.tree <- ape::drop.tip(mammal.tree[[sample.tree.PS[z]]], mammal.tree[[sample.tree.PS[z]]]$tip.label[!mammal.tree[[sample.tree.PS[z]]]$tip.label %in% M.global.sp]) 
  CleanTree.observed <- match.phylo.comm(phy = matched.tree, comm = observed.comm.full.M.abp.t)$phy
  CleanComm.observed <- match.phylo.comm(phy = matched.tree, comm = observed.comm.full.M.abp.t)$comm
  TEAM.M.cophenDist <- cophenetic.phylo(CleanTree.observed)
  TEAM.M.observed.ses.sim.global <- rbind(TEAM.M.observed.ses.sim.global,
                                        cbind(rownames(observed.comm.full.M.abp.t), 
                                              as.data.table(ses.mpd(CleanComm.observed, TEAM.M.cophenDist, null.model = c("taxa.labels"),
                                                                    abundance.weighted = FALSE, runs = 10000, iterations = 0))[,!c("runs")],
                                              as.data.table(ses.mntd(CleanComm.observed, TEAM.M.cophenDist, null.model = c("taxa.labels"),
                                                                     abundance.weighted = FALSE, runs = 10000, iterations = 0))[,c("mntd.obs","mntd.rand.mean","mntd.rand.sd","mntd.obs.rank","mntd.obs.z", "mntd.obs.p","runs")],
                                              sample.tree[z]))
}

## 3. Compare the phylogeny structure relative to regional species pool and global species pool ----------
TEAM.M.observed.ses.sim.region <- read.csv("Revision/Final/TEAM_PD_FD_Model_variables.csv")
TEAM.M.observed.ses.sim.region <- TEAM.M.observed.ses.sim.region[TEAM.M.observed.ses.sim.region$index == "PD" &
                                                                   TEAM.M.observed.ses.sim.region$Class == "Mammalia" ,]

TEAM.M.observed.ses.sim.global.summ <- TEAM.M.observed.ses.sim.global %>% group_by(V1) %>%
  summarise(mpd.obs.z.global = round(mean(mpd.obs.z),2), mntd.obs.z.global = round(mean(mntd.obs.z),2))
colnames(TEAM.M.observed.ses.sim.global.summ) <- c("Site_code", "mpd.obs.z.global","mntd.obs.z.global")
write.csv(TEAM.M.observed.ses.sim.global.summ, "./TEAM_PD_global_species_pool.csv", row.names = F)

##Visualize the differences
TEAM.M.observed.ses.sim.global.summ.compare <- left_join(TEAM.M.observed.ses.sim.global.summ, TEAM.M.observed.ses.sim.global.summ,
                                                         join_by(Site_code == Site_code))

ses.phylo.compare <- left_join(TEAM.M.observed.ses.sim.region, TEAM.M.observed.ses.sim.global.summ,
                        join_by(Site_code == Site_code))
region.colors <- c("S.E.Asia" = "#e6aaf0", "Africa" = "#ffb453", "C.America" = "#2c7da0", "S.America" ="#adc9bc")

MPD <- ggplot(ses.phylo.compare, aes(mpd.obs.z, mpd.obs.z.global, color = region_realm)) +
  ylim(c(-3,2)) +  xlim(c(-3,2)) +
  geom_hline(yintercept = 0, colour = "grey60", linetype = 2) +
  geom_vline(xintercept = 0, colour = "grey60", linetype = 2) +
  scale_color_manual(values = region.colors,
                     label = c("S.E. Asia", "Africa",  "C. America", "S. America")) +
  geom_point(size = 3, alpha = 0.8) +
  theme_bw() + 
  theme(axis.text  = element_text(size = 12),
        axis.title = element_text(size = 14),
        axis.ticks  = element_line(linewidth =1), axis.line = element_line(linewidth = 0.25),
        panel.grid = element_line("white"),
        line = element_line(linewidth = 5),
        legend.title = element_text(size = 14),
        legend.text = element_text(size = 14))+ 
  theme(legend.position = "none") +
  labs(x = "SES.PD relative to\nregional species pool", y = "SES.MPD relative to\nglobal speices pool", color = "Region")

MNPD <- ggplot(ses.phylo.compare, aes(mntd.obs.z, mntd.obs.z.global, color = region_realm)) +
  #ylim(c(-3,2)) +  xlim(c(-3,2)) +
  geom_hline(yintercept = 0, colour = "grey60", linetype = 2) +
  geom_vline(xintercept = 0, colour = "grey60", linetype = 2) +
  scale_color_manual(values = region.colors,
                     label = c("S.E. Asia", "Africa",  "C. America", "S. America")) +
  geom_point(size = 3, alpha = 0.8) +
  theme_bw() + 
  theme(axis.text  = element_text(size = 12),
        axis.title = element_text(size = 14),
        axis.ticks  = element_line(linewidth =1), axis.line = element_line(linewidth = 0.25),
        panel.grid = element_line("white"),
        line = element_line(linewidth = 5),
        legend.title = element_text(size = 14),
        legend.text = element_text(size = 14)) +
  theme(legend.position = "none") +
  labs(x = "SES.MNPD relative to\nregional species pool", y = "SES.MNPD relative to\nglobal speices pool", color = "Region")

ggarrange(MPD, MNPD,NULL, labels = c("(a)", "(b)", ""), hjust = 0.01,nrow = 1, ncol = 3, 
          widths = c(1,1,0.01) ,common.legend = T) + bgcolor("white") + border("white")

