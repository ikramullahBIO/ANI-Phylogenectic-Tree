# ==============================
# ANI-Based Phylogenetic Tree
# Author: Ikram Ullah
# ==============================

# Install packages if needed
if(!require(ape)) install.packages("ape")
if(!require(tidyverse)) install.packages("tidyverse")

library(ape)
library(tidyverse)

# ------------------------------
# 1. Load ANI file
# ------------------------------
ani_file <- "E:/Bacillus_Anthracis_ANI/ani_results.txt"

ani_df <- read.delim(ani_file, header=FALSE, stringsAsFactors=FALSE)
colnames(ani_df) <- c("Query", "Reference", "ANI", "Mappings", "TotalFragments")

# ------------------------------
# 2. Build ANI matrix
# ------------------------------
genomes <- unique(c(ani_df$Query, ani_df$Reference))

ani_mat <- matrix(NA, nrow=length(genomes), ncol=length(genomes),
                  dimnames=list(genomes, genomes))

for(i in 1:nrow(ani_df)){
  q <- ani_df$Query[i]
  r <- ani_df$Reference[i]
  val <- ani_df$ANI[i]
  ani_mat[q, r] <- val
  ani_mat[r, q] <- val
}

diag(ani_mat) <- 100

# ------------------------------
# 3. Convert ANI to Distance
# ------------------------------
dist_mat <- 100 - ani_mat

# Convert to distance object
dist_obj <- as.dist(dist_mat)

# ------------------------------
# 4. Build Neighbor-Joining Tree
# ------------------------------
tree_nj <- nj(dist_obj)

# ------------------------------
# 5. Plot Tree
# ------------------------------
plot(tree_nj,
     main="Phylogenetic Tree (ANI-based)\nBacillus anthracis Genomes",
     cex=0.8)

# Add bootstrap-like support display (optional visual)
add.scale.bar()

# ------------------------------
# 6. Save Tree as PDF
# ------------------------------
pdf("E:/Bacillus_Anthracis_ANI/ANI_Phylogenetic_Tree.pdf", width=8, height=6)
plot(tree_nj,
     main="Phylogenetic Tree (ANI-based)\nBacillus anthracis Genomes",
     cex=0.8)
add.scale.bar()
dev.off()
