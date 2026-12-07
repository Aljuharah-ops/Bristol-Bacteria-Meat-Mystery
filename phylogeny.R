# Packages (from the practical)
if (!require(remotes)) {
  install.packages("remotes")
}
remotes::install_github("evo-palaeo/treesurgeon")
library(treesurgeon)

# Set the working directory to the folder containing aligned.fasta
# setwd("C:/Users/jwman/OneDrive/Desktop/Tree")

# Read the protein alignment
pdat <- read.phyDat("aligned.fasta", format = "fasta", type = "AA")
pdat

# LG distances and NJ tree
dist_lg <- dist.ml(pdat, model = "LG")
nj_tree <- nj(dist_lg)
plot(nj_tree, cex = 0.6, no.margin = TRUE, type = "unrooted", lab4ut = "axial")

# Root with the outgroup
OG <- which(nj_tree$tip.label == "OG_Escherichia_coli_P0A8V2.1")
OG
rooted_NJtree <- root_node(nj_tree, OG)
plot(rooted_NJtree, cex = 0.6, no.margin = TRUE)

# Maximum likelihood tree (LG model, NNI)
fit <- pml(nj_tree, data = pdat, model = "LG")
fitLG <- optim.pml(fit, rearrangement = "NNI", model = "LG")
rooted_LGtree <- root_node(fitLG$tree, OG)
plot(rooted_LGtree, cex = 0.6, no.margin = TRUE)

# Bootstrap support (100 replicates; multicore = F on Windows)
bs <- bootstrap.pml(fitLG, bs = 100, multicore = F, optNni = TRUE, control = pml.control(trace = 0))
rooted_LGtree <- clade_support(trees = bs, con = rooted_LGtree, digits = 2)
plot(rooted_LGtree, cex = 0.6, no.margin = TRUE, use.edge.length = F)
nodelabels(text = rooted_LGtree$node.label, col = "darkred", cex = 0.6, frame = "none")