###################################################
# Simulate Phylogenetic Expression Data
# - Generates phylogenetic tree, assigns conditions
# - Simulates gene expression count data
# - Saves all data for downstream analysis
###################################################

# Load required packages
library(compcodeR)
library(phytools)
library(ape)
library(this.path)

# Setting up working directory path
setwd(this.dir())

set.seed(123)  # For reproducibility

## --------------------------
## PARAMETERS
## --------------------------
n_sample        <- 10         
n_reps          <- 3            
n_conditions    <- 2
n_genes         <- 2000         
n_diffexp       <- 200          

## --------------------------
## READ & PREPARE TREE
## --------------------------
tree <- read.newick('../data/Clupeoidei_genus.nwk')
sampled_tips <- sample(tree$tip.label, n_sample)
tree <- keep.tip(tree, sampled_tips)
species_names <- tree$tip.label

## --------------------------
## ASSIGN CONDITIONS TO SPECIES
## --------------------------
# Assign conditions (user adjustable)
cond_assign <- rep(1:n_conditions, length.out = n_sample)
names(cond_assign) <- species_names

# Add replicates to the tree 
expanded_tree <- tree
for (i in seq_along(species_names)) {
  expanded_tree$tip.label[i] <- paste0(species_names[i], "_rep1")
}
for (sp in species_names) {
  for (r in 2:n_reps) {
    expanded_tree <- bind.tip(
      expanded_tree, 
      tip.label = paste0(sp, "_rep", r), 
      where = which(expanded_tree$tip.label == paste0(sp, "_rep1")), 
      position = 0
    )
  }
}

# Create species and condition vectors for all samples
expanded_tips <- expanded_tree$tip.label
sample_species <- sub("_rep.*", "", expanded_tips)
id.species <- factor(sample_species, levels = species_names)
id.condition <- cond_assign[sample_species]
names(id.species) <- names(id.condition) <- expanded_tips

samples.per.cond <- sum(id.condition == 1)

## --------------------------
## SIMULATE SYNTHETIC DATA
## --------------------------
phylo_sim <- generateSyntheticData(
  dataset = "phylo_sim",
  n.vars = n_genes,
  samples.per.cond = samples.per.cond,
  n.diffexp = n_diffexp,
  seqdepth = 1e7,
  effect.size = 3,
  fraction.upregulated = 0.5,
  tree = expanded_tree,
  id.species = id.species,
  id.condition = id.condition,
  model.process = "BM",
  prop.var.tree = 0.9
)

## --------------------------
## PLOT DATA
## --------------------------

pdf('../outputs/plots/simulated_data-on-the-tree.pdf')
plot(expanded_tree, label.offset = 0.01)
tiplabels(pch = 19, col = c("#D55E00", "#009E73")[id.condition])
dev.off()

## --------------------------
## SAVE DATA
## --------------------------

save(phylo_sim, expanded_tree, file = '../data/sim_data.RData')
write.csv(phylo_sim@count.matrix, '../data/count_matrix.csv')
write.csv(phylo_sim@length.matrix, '../data/length_matrix.csv')
write.tree(expanded_tree, '../data/simulated_expanded-tree.nwk')
write.tree(tree, '../data/simulated_tree.nwk')
saveRDS(phylo_sim, '../data/phylosim.rds')
