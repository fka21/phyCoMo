###################################################
# Analyze Expression Phylogenetic Signal
# - Loads simulated data
# - Calculates Pagel's lambda, corrections, TPM norm
# - Generates heatmaps and RF distance analysis
###################################################

# Load required packages
library(tidyverse)
library(phytools)
library(ape)
library(glmmTMB)
library(pbapply)
library(pheatmap)

## --------------------------
## LOAD DATA
## --------------------------
load('../data/sim_data.RData')
expr_mat        <- phylo_sim@count.matrix
lengths         <- phylo_sim@length.matrix
annots          <- phylo_sim@sample.annotations

tree            <- read.tree('../data/simulated_tree.nwk')
expnaded_tree   <- read.tree('../data/simulated_expanded-tree.nwk')
## --------------------------
## SIMPLE NORMALIZATION (LOG)
## --------------------------

# Collapse replicates (genes x species mean)
# Doing this because I don't want to artificially inflate the lambda values
# as replicates are polytomies on the tree
collapsed_mat <- as.data.frame(expr_mat) %>%
  rownames_to_column("gene") %>%
  pivot_longer(-gene, names_to = "sample") %>%
  mutate(species = sub("_rep.*", "", sample)) %>%
  group_by(gene, species) %>%
  summarize(expr_mean = mean(value), .groups='drop') %>%
  pivot_wider(names_from = species, values_from = expr_mean)
collapsed_mat <- collapsed_mat %>% column_to_rownames("gene")
expr_species <- as.matrix(collapsed_mat)
norm_counts <- log2(expr_species + 1)

## --------------------------
## PHYLOGENETIC SIGNAL: PAGEL'S LAMBDA
## --------------------------
# Example: for one gene
gene_id <- 1
lambda_est <- phylosig(tree, norm_counts[gene_id,], method = "lambda")
cat("Example gene 1 lambda:", lambda_est$lambda, "\n")

# For all genes
phylosignal <- pbapply(norm_counts, 1, function(x)
  phylosig(tree, x, method = 'lambda')$lambda)

## --------------------------
## PHYLOGENY-ADJUSTED COUNTS (GLMM, NB)
## --------------------------
# Random effect: species (removes spp variance)
corrected_counts <- pbapply(expr_species, 1, function(gene_expr) {
  df <- data.frame(expr = gene_expr, species = colnames(expr_species))
  fit <- glmmTMB(expr ~ (1 | species), family = nbinom2, data = df)
  resid(fit)
})
corrected_counts <- abs(t(corrected_counts))

phylosignal_corrected <- pbapply(corrected_counts, 1, function(x)
  phylosig(tree, x, method = 'lambda')$lambda)

## --------------------------
## TPM NORMALIZATION
## --------------------------
# 1. RPK calculation
rpk <- expr_species / (lengths / 1000)
# 2. Library scaling
scaling_factors <- colSums(rpk) / 1e6
# 3. TPM
TPM <- t( t(rpk) / scaling_factors ) + 1

## GLMM correction on TPM (lognormal model)
tpmcorrected_counts <- pbapply(TPM, 1, function(gene_expr) {
  df <- data.frame(expr = gene_expr, species = colnames(TPM))
  fit <- glmmTMB(expr ~ (1 | species), family = lognormal, data = df)
  resid(fit)
})
tpmcorrected_counts <- abs(t(tpmcorrected_counts))

phylosignal_tpmcorrected <- pbapply(tpmcorrected_counts, 1, function(x)
  phylosig(tree, x, method = 'lambda')$lambda)

## --------------------------
## PLOT PHYLOSIGNAL HISTOGRAMS
## --------------------------
pdf('plots/lambda_distributions.pdf', height = 8, width = 5)
par(mfrow = c(2, 1))
hist(phylosignal, breaks = 20, main = 'Unadjusted counts', xlab = 'Lambda', col = "#999999")
hist(phylosignal_corrected, breaks = 20, main = 'Phylogeny adjusted\ncounts', xlab = 'Lambda', col = "#56B4E9")
hist(phylosignal_tpmcorrected, breaks = 20, main = 'Phylogeny adjusted\nTPM', xlab = 'Lambda', col = "#E69F00")
dev.off()
cat("Phylosignal histograms saved.\n")

## --------------------------
## SAMPLE-SAMPLE CORRELATION & HEATMAPS
## --------------------------
cor_tpmc <- cor(tpmcorrected_counts, method = "pearson")
annotation <- data.frame(Condition = annots$id.condition)
rownames(annotation) <- colnames(expr_species)
pheatmap(cor_tpmc, annotation_col = annotation, filename = 'plots/tpm-adjusted_sample_correlation_heatmap.pdf')
cat("Heatmap saved.\n")

## --------------------------
## ROBINSON-FOULDS DISTANCE & DENDROGRAM
## --------------------------
cor_mat <- cor(corrected_counts, method = "pearson")
dist_mat <- as.dist(1 - cor_mat)
hc_samples <- hclust(dist_mat, method = "average")
dend_phylo <- as.phylo(hc_samples)
rf_dist <- ape::dist.topo(tree, dend_phylo)
cat("Robinson-Foulds distance:", rf_dist[1], "\n")

pdf('plots/sample_vs_species_trees.pdf')
par(mfrow = c(1,2))
plot(tree, main = "Species Tree")
plot(dend_phylo, main = "Sample Clustering Dendrogram")
par(mfrow = c(1,1))
dev.off()
cat("Species and clustering dendrograms saved.\n")

writeLines(as.character(rf_dist), "results/rf_distance.txt")

cat("Analysis completed!\n")
