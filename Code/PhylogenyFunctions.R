library(adiv); library(ape)

# 1. Function used collect all parent nodes (edges) and edge length information for each species 
#    and measure the distance to root for each tip (species)
evo.time.max <- function (observed.pruned.tree) {
  # Collect all edges from a tip to the root of community phylogentic
  edges <- vector()
  #provide the node the nearest to the species
  daughterNode <- match(observed.pruned.tree$tip.label[1], observed.pruned.tree$tip.label) 
  while (daughterNode != (length(observed.pruned.tree$tip.label) + 1)) {
    #get parent node. tree$edge[,2] is daughter node, and tree$edge[,1] is parent node 
    parentNode <-  observed.pruned.tree$edge[which(observed.pruned.tree$edge[,2] == daughterNode), 1] 
    #subset edges with length by parent node and daughter node
    #wh.M <- c(wh.M, which.edge(observed.pruned.tree, daughterNode))
    edges <- c(edges,  observed.pruned.tree$edge.length[which(observed.pruned.tree$edge[,1] == parentNode &  observed.pruned.tree$edge[,2] == daughterNode)])
    #tracing back from the node nearest to tip toward the root by reassigning daughter node as parent node
    #and stop when daughterNode reach to the root
    daughterNode <- parentNode
  }
  return(sum(edges))
}


# 2. Function used to measure PS from Prinzing et al. 2021 
PS.order <- function (decdiv, observed.pruned.tree) {
  #input node weights ordered by distance to the root with tree information
  #function to order node weight by distance to the root from decdiv()
  node.edge.length <- vector()
  for (i in 1: length(decdiv)){ 
    edges <- vector()
    daughterNode <- rownames(decdiv)[i] #provide the node 
    while (daughterNode != (length(observed.pruned.tree$tip.label) + 1)) {
      #get parent node. tree$edge[,2] is daughter node, and tree$edge[,1] is parent node 
      parentNode <-  observed.pruned.tree$edge[which(observed.pruned.tree$edge[,2] == daughterNode), 1] 
      #subset edges with length by parent node and daughter node
      #wh.M <- c(wh.M, which.edge(observed.pruned.tree, daughterNode))
      edges <- c(edges,  observed.pruned.tree$edge.length[which(observed.pruned.tree$edge[,1] == parentNode &  observed.pruned.tree$edge[,2] == daughterNode)])
      #tracing back from the node nearest to tip toward the root by reassigning daughter node as parent node
      #and stop when daughterNode reach to the root
      daughterNode <- parentNode
    }
    node.edge.length <- rbind(node.edge.length, data.frame(node = rownames(decdiv)[i], dist.to.root = sum(edges)))
  }
  node.edge.length <- node.edge.length[order(node.edge.length$dist.to.root),] 
  #Get node weights ordered by distance to root
  ordered.decdiv <- merge(node.edge.length, decdiv, by.x = "node", by.y = "row.names", sort = F)
  #Measure phylogenetic signal with ordered node weights
  wt <- sapply(1:length(ordered.decdiv[,3]), function(x) x * (ordered.decdiv[x,3]/sum(ordered.decdiv[,3])))
  Phylo.signal <- 1 - (1/length(ordered.decdiv[,3]))*sum(wt)
  wt.list <- list(data.frame(ordered.decdiv,
                             Node.order = seq(from = 1, to = nrow(ordered.decdiv), by = 1)),
                  Phylo.signal)
  return(wt.list)
} 


