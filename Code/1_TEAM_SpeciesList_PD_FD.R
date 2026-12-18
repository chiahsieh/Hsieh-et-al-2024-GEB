#
# This R script measures the standardized effect sizes of phylogenetic and functional community structure 
#   relative to regional species pools across 15 TEAM study site and combine the eco-evolutionary predictors in the study
#
#  Input: 1. Species occurrence in 15 TEAM study sites with scientific name to link trait datasets and phylogeny
#               TEAM_SpList_unify_name.csv (this study)
#         2. 1-k credible sets of species-level, time-calibrated phylogeny (acquired from VertLife http://vertlife.org)
#               (1) mammal_tree.nex
#               (2) bird_tree.nex
#         3. Species-level trait datasets
#               (1) trait_data_imputed.csv  (acquired from Soria et al., 2021. Ecology)
#               (2) TEAM_Aves_Trait_unify_mammal.csv (acquired raw trait data from Wilman et al., 2014. Ecology)
#
#  Output: Standardized community phylogenetic and functional structure 
#          with eco-evolutionary predictors in 15 TEAM study sites
#             TEAM_PD_FD_Model_variables.csv
#

library(data.table); library(dplyr); library(stringr)

#Species list of TEAM study sites
SpList <- fread("./TEAM_SpList_unify_name.csv")

#Group TEAM sites by tropical region 
Holt.realm.list <- list(Holt.realm.SEAsia = c("BBS","PSH","NAK"),
                        Holt.realm.Afro = c( "BIF","UDZ", "NNN", "KRP"),
                        Holt.realm.SAmerica = c("CAX","COU","CSN","YAS","YAN", "MAS"),
                        Holt.realm.CAmerica = c("BCI","VB"))


# I. Measure phylogenetic structure by tip-shuffling with region-level sampling species pool ========
#
#      Temporary output: 
#              1. Mammal standardized effect sizes of MPD and MNPD by shuffling taxa label  
#                   TEAM.M.observed.ses.sim
#              2. Bird standardized effect sizes of MPD and MNPD by shuffling taxa label  
#                   TEAM.A.observed.ses.sim

library(phytools);library(ape); library(picante)

#call phylogeny data
mammal.tree <- read.nexus("mammal_tree.nex") #1-k credible set downloaded from http://vertlife.org/data/birds/
bird.tree<- read.nexus("bird_tree.nex")     #1-k credible set downloaded from http://vertlife.org/data/mammals/

set.seed(123)
sample.tree.n <- 100
sample.tree <- sample(1:1000, size =  sample.tree.n, replace = F)

### Mammal ------------------------------------------------------------------------------------------
SpList.M <- SpList[SpList$Class== "Mammalia",]
unique(SpList.M$site_code)

TEAM.M.observed.ses.sim <- data.table()  
for (j in 1:length(Holt.realm.list)){
  #generate realm-level sampling pool with absence-presence occurrence for each study site 
  observed.comm.realm.M.abp = as.data.table(unique(SpList.M[site_code %in% Holt.realm.list[[j]]]$site_code)); colnames(observed.comm.realm.M.abp) <- "site_code"
  for (i in 1:length(unique(SpList.M[site_code %in% Holt.realm.list[[j]]]$Sci_name_phylo))){
    table <- as.data.table(SpList.M[site_code %in% Holt.realm.list[[j]]][Sci_name_phylo == sort(unique(SpList.M[site_code %in% Holt.realm.list[[j]]]$Sci_name_phylo))[i]]$site_code)
    table$occur <- rep(1, length(table$V1)); colnames(table)<- c("site_code", sort(unique(SpList.M[site_code %in% Holt.realm.list[[j]]]$Sci_name_phylo))[i])
    observed.comm.realm.M.abp <- merge(observed.comm.realm.M.abp, table, by = "site_code", all.x = T)
  }
  observed.comm.realm.M.abp[is.na(observed.comm.realm.M.abp)==T] <- 0  
  ncol(observed.comm.realm.M.abp)
  
  #shuffling tip-label across realm-level sampling pool
  for (z in 1:sample.tree.n){
    print(z)
    observed.pruned.tree <- ape::drop.tip(mammal.tree[[sample.tree[z]]], mammal.tree[[sample.tree[z]]]$tip.label[!mammal.tree[[sample.tree[z]]]$tip.label %in% colnames(observed.comm.realm.M.abp[,!c("site_code")])]) 
    CleanTree.observed <- match.phylo.comm(phy = observed.pruned.tree, comm = observed.comm.realm.M.abp)$phy
    CleanComm.observed <- match.phylo.comm(phy = observed.pruned.tree, comm = observed.comm.realm.M.abp)$comm
    TEAM.M.cophenDist <- cophenetic.phylo(CleanTree.observed)
    #measure mean pairwise phylogenetic distance across all pairs and nearest pairs
    #with null method that randomized phylogenetic distance by shuffling taxa labels 
    TEAM.M.ses.taxa.shuffle <- cbind(observed.comm.realm.M.abp$site_code, 
                                     as.data.table(ses.mpd(CleanComm.observed, TEAM.M.cophenDist, null.model = c("taxa.labels"),
                                                           abundance.weighted = FALSE, runs = 10000, iterations = 0))[,!c("runs")],
                                     as.data.table(ses.mntd(CleanComm.observed, TEAM.M.cophenDist, null.model = c("taxa.labels"),
                                                            abundance.weighted = FALSE, runs = 10000, iterations = 0))[,c("mntd.obs","mntd.rand.mean","mntd.rand.sd","mntd.obs.rank","mntd.obs.z", "mntd.obs.p","runs")],
                                     sample.tree[z])
    
    TEAM.M.observed.ses.sim <- rbind(TEAM.M.observed.ses.sim, TEAM.M.ses.taxa.shuffle)
  }
}

### Bird ------------------------------------------------------------------------------------------
SpList.A <- SpList[Class== "Aves",]
unique(SpList.A$site_code)

TEAM.A.observed.ses.sim <- data.table()  
for (j in 1:length(Holt.realm.list)){
  #generate realm-level sampling pool with absence-presence occurrence for each study site 
  observed.comm.realm.A.abp = as.data.table(unique(SpList.A[site_code %in% Holt.realm.list[[j]]]$site_code)); colnames(observed.comm.realm.A.abp) <- "site_code"
  for (i in 1:length(unique(SpList.A[site_code %in% Holt.realm.list[[j]]]$Sci_name_phylo))){
    table <- as.data.table(SpList.A[site_code %in% Holt.realm.list[[j]]][Sci_name_phylo == sort(unique(SpList.A[site_code %in% Holt.realm.list[[j]]]$Sci_name_phylo))[i]]$site_code)
    table$occur <- rep(1, length(table$V1)); colnames(table)<- c("site_code", sort(unique(SpList.A[site_code %in% Holt.realm.list[[j]]]$Sci_name_phylo))[i])
    observed.comm.realm.A.abp <- merge(observed.comm.realm.A.abp, table, by = "site_code", all.x = T)
  }
  observed.comm.realm.A.abp[is.na(observed.comm.realm.A.abp)==T] <- 0  
  ncol(observed.comm.realm.A.abp)
  #shuffling tip-label across realm-level sampling pool
  for (z in 1:sample.tree.n){
    print(z)
    observed.pruned.tree <- ape::drop.tip(bird.tree[[sample.tree[z]]], bird.tree[[sample.tree[z]]]$tip.label[!bird.tree[[sample.tree[z]]]$tip.label %in% colnames(observed.comm.realm.A.abp[,!c("site_code")])]) 
    CleanTree.observed <- match.phylo.comm(phy = observed.pruned.tree, comm = observed.comm.realm.A.abp)$phy
    CleanComm.observed <- match.phylo.comm(phy = observed.pruned.tree, comm = observed.comm.realm.A.abp)$comm
    TEAM.A.cophenDist <- cophenetic.phylo(CleanTree.observed)
    #measure mean pairwise phylogenetic distance across all pairs and nearest pairs
    #with null method that randomized phylogenetic distance by shuffling taxa labels 
    TEAM.A.ses.taxa.shuffle <- cbind(observed.comm.realm.A.abp$site_code, 
                                     as.data.table(ses.mpd(CleanComm.observed, TEAM.A.cophenDist, null.model = c("taxa.labels"),
                                                           abundance.weighted = FALSE, runs = 10000, iterations = 0))[,!c("runs")],
                                     as.data.table(ses.mntd(CleanComm.observed, TEAM.A.cophenDist, null.model = c("taxa.labels"),
                                                            abundance.weighted = FALSE, runs = 10000, iterations = 0))[,c("mntd.obs","mntd.rand.mean","mntd.rand.sd","mntd.obs.rank","mntd.obs.z", "mntd.obs.p","runs")],
                                     sample.tree[z])
    
    TEAM.A.observed.ses.sim <- rbind(TEAM.A.observed.ses.sim, TEAM.A.ses.taxa.shuffle)
  }
}

# II. Measure functional structure with region-level sampling species pool  ========
#   independent from phylogeny by tip-shuffling 
#
# Temporary output: 
#         1. Mammal standardized effect sizes of MFD and MNFD by shuffling taxa label  
#              TEAM.M.observed.ses.Func
#         2. Bird standardized effect sizes of MFD and MNFD by shuffling taxa label  
#              TEAM.A.observed.ses.Func

library(mFD)

### Mammal ------------------------------------------------------------------------------------------
#call functional trait data
M.Func <- fread("./trait_data_imputed.csv")    #Data from Soria et al. 2021. Ecology.
M.Func <- M.Func[,c("iucn2020_binomial","adult_mass_g","det_diet_breadth_n","trophic_level",
                    "foraging_stratum", "activity_cycle","habitat_breadth_n")]
M.Func$iucn2020_binomial <- str_replace(M.Func$iucn2020_binomial, ' ', '_')
M.Func <- M.Func[!duplicated(M.Func),]

#Sylvilagus_brasiliensis does not have habitat_breadth_n
#1 habitat type: https://www.iucnredlist.org/species/87491102/45191186#habitat-ecology
M.Func[M.Func$iucn2020_binomial == "Sylvilagus_brasiliensis",]$habitat_breadth_n <- 1
#Loxodonta_africana      does not have habitat_breadth_n
#6 habitat types: https://www.iucnredlist.org/species/181008073/204401095#habitat-ecology
M.Func[M.Func$iucn2020_binomial == "Loxodonta_africana",]$habitat_breadth_n <- 6

TEAM.M.observed.ses.Func <- data.table() 
for (j in 1:length(Holt.realm.list)){
  print(j)
  #generate realm-level sampling pool with absence-presence occurrence for each study site 
  observed.comm.realm.M.abp <- as.data.table(unique(SpList.M[site_code %in% Holt.realm.list[[j]]]$site_code)); colnames(observed.comm.realm.M.abp) <- "site_code"
  for (i in 1:length(unique(SpList.M[site_code %in% Holt.realm.list[[j]]]$Sci_name_trait))){
    table <- as.data.table(SpList.M[site_code %in% Holt.realm.list[[j]]][Sci_name_trait == sort(unique(SpList.M[site_code %in% Holt.realm.list[[j]]]$Sci_name_trait))[i]]$site_code)
    table$occur <- rep(1, length(table$V1)); colnames(table)<- c("site_code", sort(unique(SpList.M[site_code %in% Holt.realm.list[[j]]]$Sci_name_trait))[i])
    observed.comm.realm.M.abp <- merge(observed.comm.realm.M.abp, table, by = "site_code", all.x = T)
  }
  observed.comm.realm.M.abp[is.na(observed.comm.realm.M.abp)==T] <- 0  
  #community matrix
  comm <- observed.comm.realm.M.abp[,2:ncol(observed.comm.realm.M.abp)]; row.names(comm) <- observed.comm.realm.M.abp$site_code
  #pairwise functional distance for realm-level sampling pool by Gower distance
  M.Func.Realm <- data.frame(M.Func[iucn2020_binomial %in% colnames(comm)][,2:ncol(M.Func[iucn2020_binomial %in% colnames(comm)])])
  row.names(M.Func.Realm) <- M.Func[iucn2020_binomial %in% colnames(comm)]$iucn2020_binomial
  M.Func.Realm$trophic_level <- factor(M.Func.Realm$trophic_level)
  M.Func.Realm$foraging_stratum <- factor(M.Func.Realm$foraging_stratum)
  M.Func.Realm$activity_cycle <- factor(M.Func.Realm$activity_cycle)
  print(identical(row.names(M.Func.Realm), row.names(t(comm))))
  M.Func.Realm.dist <- as.matrix(mFD::funct.dist( M.Func.Realm,
                                                  data.frame(trait_name = colnames(M.Func.Realm),
                                                             trait_type = c("Q", "Q", "N", "N", "N", "Q")),
                                                  metric = "gower",
                                                  scale_euclid  = "scale_center",
                                                  ordinal_var   = "classic",
                                                  weight_type   = "equal",
                                                  stop_if_NA    = TRUE))
  #measure mean pairwise functional distance across all pairs and nearest pairs
  #with null method that randomized functional distance by shuffling taxa labels
  TEAM.M.ses.taxa.shuffle <- cbind(observed.comm.realm.M.abp$site_code, 
                                   null = "taxa.labels",
                                   as.data.table(ses.mpd(comm, M.Func.Realm.dist, null.model = c("taxa.labels"),
                                                         abundance.weighted = FALSE, runs = 10000, iterations = 0))[,!c("runs")],
                                   as.data.table(ses.mntd(comm, M.Func.Realm.dist, null.model = c("taxa.labels"),
                                                          abundance.weighted = FALSE, runs = 10000, iterations = 0))[,c("mntd.obs","mntd.rand.mean","mntd.rand.sd","mntd.obs.rank","mntd.obs.z", "mntd.obs.p","runs")])
  TEAM.M.observed.ses.Func <- rbind(TEAM.M.observed.ses.Func, TEAM.M.ses.taxa.shuffle)
}

### Bird ------------------------------------------------------------------------------------------
A.Func.Elton <- fread("./TEAM_Aves_Trait_unify_mammal.csv") #Data from Wilman et al. 2014. Ecology. Elton traits 1.0 dataset. Trait unified with mammals' trait values
SpList.A <- SpList[SpList$Class == "Aves",]

TEAM.A.observed.ses.Func <- data.table() 
for (j in 1:length(Holt.realm.list)){
  print(j)
  #generate realm-level sampling pool with absence-presence occurrence for each study site 
  observed.comm.realm.A.abp <- as.data.table(unique(SpList.A[SpList.A$site_code %in% Holt.realm.list[[j]]]$site_code)); colnames(observed.comm.realm.A.abp) <- "site_code"
  for (i in 1:length(unique(SpList.A[site_code %in% Holt.realm.list[[j]]]$Sci_name_trait))){
    table <- as.data.table(SpList.A[site_code %in% Holt.realm.list[[j]]][Sci_name_trait == sort(unique(SpList.A[site_code %in% Holt.realm.list[[j]]]$Sci_name_trait))[i]]$site_code)
    table$occur <- rep(1, length(table$V1)); colnames(table)<- c("site_code", sort(unique(SpList.A[site_code %in% Holt.realm.list[[j]]]$Sci_name_trait))[i])
    observed.comm.realm.A.abp <- merge(observed.comm.realm.A.abp, table, by = "site_code", all.x = T)
  }
  observed.comm.realm.A.abp[is.na(observed.comm.realm.A.abp)==T] <- 0  
  #Community matrix
  comm <- observed.comm.realm.A.abp[,2:ncol(observed.comm.realm.A.abp)]; row.names(comm) <- observed.comm.realm.A.abp$site_code
  A.Func.Realm <- data.frame(A.Func.Elton[Sci_name_trait %in% colnames(comm)][,5:ncol(A.Func.Elton[Sci_name_trait %in% colnames(comm)])])
  row.names(A.Func.Realm) <- A.Func.Elton[Sci_name_trait %in% colnames(comm)]$Sci_name_trait
  A.Func.Realm$Trophic_level <- factor(A.Func.Realm$Trophic_level)
  A.Func.Realm$ForStrat <- factor(A.Func.Realm$ForStrat)
  #A.Func.Realm$Nocturnal <- factor(A.Func.Realm$Nocturnal)
  print(identical(row.names(A.Func.Realm), row.names(t(comm))))
  #A.Func.Elton.Realm.gowdis <- as.matrix(gowdis(A.Func.Elton.Realm))
  A.Func.Realm.dist <- as.matrix(mFD::funct.dist( A.Func.Realm,
                                                  data.frame(trait_name = colnames(A.Func.Realm),
                                                             trait_type = c("Q", "Q", "N", "N", "Q", "Q")),
                                                  metric = "gower",
                                                  scale_euclid  = "scale_center",
                                                  ordinal_var   = "classic",
                                                  weight_type   = "equal",
                                                  stop_if_NA    = TRUE))
  TEAM.A.ses.taxa.shuffle <- cbind(observed.comm.realm.A.abp$site_code, 
                                   as.data.table(ses.mpd(comm, A.Func.Realm.dist, null.model = c("taxa.labels"),
                                                         abundance.weighted = FALSE, runs = 10000, iterations = 0))[,!c("runs")],
                                   as.data.table(ses.mntd(comm, A.Func.Realm.dist, null.model = c("taxa.labels"),
                                                          abundance.weighted = FALSE, runs = 10000, iterations = 0))[,c("mntd.obs","mntd.rand.mean","mntd.rand.sd","mntd.obs.rank","mntd.obs.z", "mntd.obs.p","runs")])
  TEAM.A.observed.ses.Func <- rbind(TEAM.A.observed.ses.Func, TEAM.A.ses.taxa.shuffle)
}

# III. Measure standardized phylogenetic and functional structure  =========================
## Mean phylogenetic values over 100 phylogenetic trees
TEAM.observed.ses.PD <- rbind(TEAM.M.observed.ses.sim %>% group_by(V1) %>%
                                summarise(mpd.obs.z = round(mean(mpd.obs.z),4), mntd.obs.z = round(mean(mntd.obs.z),4),
                                          Class = "Mammalia", index = "PD"),
                              TEAM.A.observed.ses.sim %>% group_by(V1) %>%
                                summarise(mpd.obs.z = round(mean(mpd.obs.z),4), mntd.obs.z = round(mean(mntd.obs.z),4),
                                          Class = "Aves", index = "PD"))

SES.structure <- rbind(TEAM.observed.ses.PD, 
                       rbind(data.frame(TEAM.M.observed.ses.Func[,c("V1", "mpd.obs.z", "mntd.obs.z"),],
                                        Class = "Mammalia", index = "FD"),
                             data.frame(TEAM.A.observed.ses.Func[,c("V1", "mpd.obs.z", "mntd.obs.z"),],
                                        Class = "Aves", index = "FD")))
colnames(SES.structure) <- c("Site_code", "mpd.obs.z", "mntd.obs.z", "Class", "index")

# IV. Measure colonization time estimated by max branch length ==============
#
#      Output: Mean colonization time over 100 sampled trees
#                mean.evo.time
library(adiv)
source("./PhylogenyFunctions.R")
### Mammal ---------------------------------
M.mean.colonize.time <- data.table()
for (i in 1: length(sort(unique(SpList.M$site_code)))){
  for (z in 1:sample.tree.n){
    observed.pruned.tree <- ape::drop.tip(mammal.tree[[sample.tree[z]]], 
                                          mammal.tree[[sample.tree[z]]]$tip.label[!mammal.tree[[sample.tree[z]]]$tip.label %in% 
                                                                                    SpList.M[site_code == sort(unique(SpList.M$site_code))[i],]$Sci_name_phylo])
    M.mean.colonize.time <- rbind(M.mean.colonize.time,
                                  cbind(sort(unique(SpList.M$site_code))[i],
                                        evo.time.max(observed.pruned.tree),
                                        sample.tree[z]))
  }  
} 
colnames(M.mean.colonize.time) <- c("site_code","Max_branch_length", "sample.tree")

### Bird ---------------------------------
A.mean.colonize.time <- data.table()
for (i in 1: length(sort(unique(SpList.A$site_code)))){
  for (z in 1:sample.tree.n){
    observed.pruned.tree <- ape::drop.tip(bird.tree[[sample.tree[z]]], bird.tree[[sample.tree[z]]]$tip.label[!bird.tree[[sample.tree[z]]]$tip.label %in% 
                                                                                                               SpList.A[site_code == sort(unique(SpList.A$site_code))[i],]$Sci_name_phylo])
    A.mean.colonize.time <- rbind(A.mean.colonize.time,
                                  cbind(sort(unique(SpList.A$site_code))[i],
                                        evo.time.max(observed.pruned.tree),
                                        sample.tree[z]))
  }  
} 
colnames(A.mean.colonize.time) <- c("site_code","Max_branch_length", "sample.tree")

mean.colonize.time <- cbind(M.mean.colonize.time %>% group_by(site_code) %>% 
                              summarize(M.mean.colonize.time = mean(as.numeric(as.character(Max_branch_length)))),
                            A.mean.colonize.time %>% group_by(site_code) %>% 
                              summarize(A.mean.colonize.time =  mean(as.numeric(as.character(Max_branch_length)))))
mean.colonize.time <- mean.colonize.time[,-3]

# V. Measure tip speciation rate for each community ==============
#
#      Output: Mean tip speciation rate over 100 sampled trees
#                mean.DR

## Measure tip speciation rate at species-level across full tree -----------------------
## Source function: DRstat from Title and Rabosky 2019 Methods in Ecology and Evolution 
## https://besjournals.onlinelibrary.wiley.com/doi/10.1111/2041-210X.13153
source("./tipRates_dryad/sourceScripts/tipRateFunctions.R")

### Mammal ------------------------------------------------------------------------------------------------
#estimate tip speciation rate for each species on the complete tree, over 100 sampled trees
TEAM.M.DR <- data.table()
for (z in 1:sample.tree.n){
  DR.whole <- DRstat(mammal.tree[[sample.tree[z]]])
  DR.TEAM.M <- data.frame(Species = names(DR.whole), DR = DR.whole,
                          sample.tree = rep(sample.tree[z], length(DR.whole)))
  DR.TEAM.M <- DR.TEAM.M[DR.TEAM.M$Species %in% SpList.M$Sci_name_phylo, ]
  TEAM.M.DR <- rbind(TEAM.M.DR, DR.TEAM.M)
}

#Calculate mean speciation rate for each species over 100 sampled trees
TEAM.M.DR.sp <- TEAM.M.DR  %>%  group_by(Species) %>%
  summarize(mean.DR = mean(DR))
#Join species mean tip speciation rate to community species occurrence
SpList.M.DR <- full_join(SpList.M[,c("Sci_name_phylo","site_code")], TEAM.M.DR.sp,
                        join_by(Sci_name_phylo == Species))

### Bird ------------------------------------------------------------------------------------------------
TEAM.A.DR <- data.table()
for (z in 1:sample.tree.n){
  DR.whole <- DRstat(bird.tree[[sample.tree[z]]])
  DR.TEAM.A <- data.frame(Species = names(DR.whole), DR = DR.whole,
                          sample.tree = rep(sample.tree[z], length(DR.whole)))
  DR.TEAM.A <- DR.TEAM.A[DR.TEAM.A$Species %in% SpList.A$Sci_name_phylo, ]
  TEAM.A.DR <- rbind(TEAM.A.DR, DR.TEAM.A)
}

#Calculate mean speciation rate for each species over 100 sampled trees
TEAM.A.DR.sp <- TEAM.A.DR  %>%  group_by(Species) %>%
  summarize(mean.DR = mean(DR))
#Join species mean tip speciation rate to community species occurrence
SpList.A.DR <- full_join(SpList.A[,c("Sci_name_phylo","site_code")], TEAM.A.DR.sp,
                         join_by(Sci_name_phylo == Species))

#Combine community mean tip speciation rate
mean.tip.sp.rate <- cbind(SpList.M.DR %>%  group_by(site_code) %>%
                            summarize(M.mean.DR = round(mean(mean.DR),2)),
                          SpList.A.DR %>%  group_by(site_code) %>%
                            summarize(A.mean.DR = round(mean(mean.DR),2)))
mean.tip.sp.rate <- mean.tip.sp.rate[,-3]

# VI. Combine environmental predictor, colonization time, and standardized community structure for linear regression ========
##Env: temporary variable, the environmental variables extracted from global environmental datasets
TEAM.PD.FD.Env <- left_join(Env, mean.colonize.time, join_by(Site_code==site_code)) 
TEAM.PD.FD.Env <- left_join(TEAM.PD.FD.Env, mean.tip.sp.rate, join_by(Site_code==site_code))
TEAM.PD.FD.Env <- full_join(TEAM.PD.FD.Env, SES.structure, join_by(Site_code==Site_code)) 
write.csv(TEAM.PD.FD.Env, "./TEAM_PD_FD_Model_variables.csv", row.names = F) #provided for following statistical analyses
