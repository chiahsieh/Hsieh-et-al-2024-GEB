#
# This R script measures the multi-trait phylogenetic signal in ecological strategies within each regional species pool
#  byt the modified S3 statistic from Prinzing et al. 2021 New Phytologist
#
# Required: PhylogenyFunctions.R
# Output:  The modified S3 statistic value of four tropical regional species pools of mammals and birds
#             Phylogenetic_signal_niche_by_realm_raw.csv
#

library(data.table); library(stringr)
library(adiv); library(ape)

SpList.ex <- fread("./TEAM_SpList_unify_name.csv")

Holt.realm.list <- list(SEAsia = c("BBS","PSH","NAK"),
                        Africa = c( "BIF","UDZ", "NNN", "KRP"),
                        SAmerica = c("CAX","COU","CSN","YAS","YAN", "MAS"),
                        CAmerica = c("BCI","VB"))

#source function to order nodes and edges of phylogeny 
source("./PhylogenyFunctions.R")

#call phylogeny data
mammal.tree <- read.nexus("mammal_tree.nex")  #1-k credible set downloaded from http://vertlife.org/data/birds/
bird.tree<- read.nexus("bird_tree.nex")       #1-k credible set downloaded from http://vertlife.org/data/birds/

#call functional trait data
M.Func <- fread("./trait_data_imputed.csv")    #Data from Soria et al. 2021. Ecology. COMBINE dataset
M.Func<- M.Func[,c("iucn2020_binomial","adult_mass_g","det_diet_breadth_n","trophic_level",
                   "foraging_stratum", "activity_cycle","habitat_breadth_n")]
M.Func$iucn2020_binomial <- str_replace(M.Func$iucn2020_binomial, ' ', '_')
M.Func <- M.Func[!duplicated(M.Func)]
#Sylvilagus_brasiliensis does not have habitat_breadth_n
#1 habitat type: https://www.iucnredlist.org/species/87491102/45191186#habitat-ecology
M.Func[ iucn2020_binomial == "Sylvilagus_brasiliensis",]$habitat_breadth_n <- 1
#Loxodonta_africana      does not have habitat_breadth_n
#6 habitat types: https://www.iucnredlist.org/species/181008073/204401095#habitat-ecology
M.Func[ iucn2020_binomial == "Loxodonta_africana",]$habitat_breadth_n <- 6

A.Func <- read.csv("./TEAM_Aves_Trait_unify_mammal.csv") #Data from Wilman et al. 2014. Ecology. Elton traits 1.0 dataset. Trait unified with mammals' trait values

set.seed(123)
sample.tree.n <- 100
sample.tree <- sample(1:1000, size =  sample.tree.n, replace = F)

#----------------------------------------
# Mammal 
#----------------------------------------
SpList.M <- SpList.ex[Class== "Mammalia",]
unique(SpList.M$site_code)
    
M.PS.dt <- data.frame() 
for (z in 1:sample.tree.n){  
  for (j in 1:length(Holt.realm.list)){
  #Create realm species list
  M.realm.sp <- data.frame(occur = rep(1, length(unique(SpList.M[site_code %in% Holt.realm.list[[j]]]$Sci_name))))
  M.realm.sp$Sci_name <- unique(SpList.M[site_code %in% Holt.realm.list[[j]]]$Sci_name)
  M.realm.sp <- merge(M.realm.sp, SpList.M[!duplicated(Sci_name),][, c("Sci_name", "Sci_name_trait", "Sci_name_phylo")])

  #presence vector of realm species by phylo name
  M.realm.sp.presence <- rep(1, length(unique(SpList.M[site_code %in% Holt.realm.list[[j]]]$Sci_name_phylo)))
  names(M.realm.sp.presence) <- sort(M.realm.sp$Sci_name_phylo)

  #Functional matrix of realm species by phylo name
  M.Func.Realm <- data.frame(merge(M.realm.sp, M.Func, by.x = "Sci_name_trait",by.y = "iucn2020_binomial", all.x = T))
  M.Func.Realm <- M.Func.Realm[order( M.Func.Realm$Sci_name_phylo),]
  rownames(M.Func.Realm) <- M.Func.Realm$Sci_name_phylo
  M.Func.Realm <- M.Func.Realm[,!names(M.Func.Realm) %in% c("Sci_name_trait", "Sci_name","Sci_name_phylo", "occur")]

  print(identical(rownames(M.Func.Realm), names(M.realm.sp.presence)))

  observed.pruned.tree <- ape::drop.tip(mammal.tree[[sample.tree[z]]], 
                                      mammal.tree[[sample.tree[z]]]$tip.label[!mammal.tree[[sample.tree[z]]]$tip.label %in% names(M.realm.sp.presence)]) 

  ## Need to compare option 1 and 2
  M.dec.wt <- decdiv(observed.pruned.tree, M.realm.sp.presence, dist(M.Func.Realm), option = 2, formula = "QE")
      # The return results are not in the order of descending across tree but in the order of node label
  
  ## Measure Phylogenetic signal with ordered node weights with function PS.order()
  # Modified S3 Statistics from Prinzing et al. 2021
  M.PS.dt <- rbind(M.PS.dt, data.frame(Realm = names(Holt.realm.list)[j],
                                    Phylo_signal = PS.order(M.dec.wt, observed.pruned.tree)[[2]],
                                    Phylo_tree = sample.tree[z]))
  }
}  

#----------------------------------------
# Bird
#----------------------------------------
SpList.A <- SpList.ex[Class== "Aves",]

A.PS.dt <- data.frame()
for ( z in 1:sample.tree.n) {
  for (j in 1:length(Holt.realm.list)) {
  #Create realm species list
  A.realm.sp <- data.frame(occur = rep(1, length(unique(SpList.A[site_code %in% Holt.realm.list[[j]]]$Sci_name))))
  A.realm.sp$Sci_name <- unique(SpList.A[site_code %in% Holt.realm.list[[j]]]$Sci_name)
  A.realm.sp <- merge(A.realm.sp, SpList.A[!duplicated(Sci_name),][, c("Sci_name", "Sci_name_trait", "Sci_name_phylo")])

  #presence vector of realm species by phylo name
  A.realm.sp.presence <- rep(1, length(unique(SpList.A[site_code %in% Holt.realm.list[[j]]]$Sci_name_phylo)))
  names(A.realm.sp.presence) <- sort(A.realm.sp$Sci_name_phylo)

  #Functional matrix of realm species by phylo name
  A.Func.Realm <- data.frame(merge(A.realm.sp, A.Func, by = "Sci_name_trait", all.x = T))
  A.Func.Realm <- A.Func.Realm[order( A.Func.Realm$Sci_name_phylo),]
  rownames(A.Func.Realm) <- A.Func.Realm$Sci_name_phylo
  A.Func.Realm <- A.Func.Realm[,!names(A.Func.Realm) %in% c("Sci_name_trait", "Sci_name","Sci_name_phylo", "occur")]

  print(identical(rownames(A.Func.Realm), names(A.realm.sp.presence)))

  observed.pruned.tree <- ape::drop.tip(bird.tree[[sample.tree[z]]], 
                                      bird.tree[[sample.tree[z]]]$tip.label[!bird.tree[[sample.tree[z]]]$tip.label %in% names(A.realm.sp.presence)]) 

  #Compare option one and two
  A.dec.wt <- decdiv(observed.pruned.tree, A.realm.sp.presence, dist(A.Func.Realm), option = 2, formula = "QE")
  
  A.PS.dt <- rbind(A.PS.dt, data.frame(Realm = names(Holt.realm.list)[j],
                                       Phylo_signal =  PS.order(A.dec.wt, observed.pruned.tree)[[2]],
                                       Phylo_tree = sample.tree[z]))
  
  }
}  

PS.dt <- rbind(data.frame(M.PS.dt, Class = "M"),
               data.frame(A.PS.dt, Class = "A"))
write.csv(PS.dt, "Phylogenetic_signal_niche_by_realm_raw.csv", row.names = F)
