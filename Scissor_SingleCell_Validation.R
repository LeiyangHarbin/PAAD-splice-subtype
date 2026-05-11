# --- Setup ---
# Please set the project root directory accordingly.
proj_dir <- "<your_project_dir>"
setwd(file.path(proj_dir, "scissor"))

library(Scissor)       # main algorithm
library(dplyr)
library(tidyr)
library(Seurat)        # for single-cell object manipulation

# ========== User-supplied data ==========
# Before running, ensure the following objects are available:
#   1. mRNA: normalized bulk expression matrix (genes x samples), same as used for subtyping.
#   2. label.csv: a file with columns "Sample" and "Group" (Group: 1=IME, 2=IMS).
#      The script will convert Group to binary (0/1) where 1 indicates IME (original Subtype 2).
#   3. sce: a Seurat object containing processed single-cell data (GSE155698) with cell type annotation
#      stored in meta.data$celltype.
load("mRNA.Rdata")
group <- read.csv("label.csv", header = FALSE)
colnames(group) <- c("Sample", "Group")
# Convert to binary: 0 for IMS, 1 for IME (original Subtype 2)
group$Group <- group$Group - 1
rownames(group) <- group$Sample
group <- group[, -1, drop = FALSE]
# Verify grouping
table(group)

# Load your preprocessed single-cell Seurat object (sce)
# load("sce.rda")   # uncomment and adjust path

# ========== Scissor analysis ==========
tag <- c("0", "1")  # 0: IMS, 1: IME
# Ensure celltype is the active identity
Idents(sce) <- sce$celltype
res <- Scissor(mRNA, sce, group, tag = tag, alpha = 0, family = "binomial")

# Add Scissor labels to Seurat metadata
Scissor_select <- rep("NotAssigned", ncol(sce))
names(Scissor_select) <- colnames(sce)
Scissor_select[res$Scissor_pos] <- "good"   # IMS cells (Scissor+)
Scissor_select[res$Scissor_neg] <- "poor"   # IME cells (Scissor-)
sce <- AddMetaData(sce, metadata = Scissor_select, col.name = "scissor")

# Save the annotated Seurat object for downstream use
saveRDS(sce, file = "sce_scissor.rds")

# ========== Cell composition statistics ==========
# Overall Scissor cell counts
scissor_counts <- table(sce$scissor)
write.csv(as.data.frame(scissor_counts), "scissor_cell_counts.csv", row.names = FALSE)

# Cell type proportions within each Scissor group
celltype_scissor_table <- table(sce$celltype, sce$scissor)
celltype_scissor_prop <- prop.table(celltype_scissor_table, margin = 2) * 100  # percentage per column
write.csv(as.data.frame.matrix(celltype_scissor_prop), "celltype_proportion_by_scissor.csv")

# ========== Marker analysis for key genes ==========
# Focus on the genes of interest from the RBP-ASE module
key_genes <- c("PABPC1L", "CDC37", "EIF4A1", "GSS", "RANBP1", "VPS28")

# Extract expression data for these genes (ensure they exist in sce)
available_genes <- intersect(key_genes, rownames(sce))
if (length(available_genes) == 0) stop("None of the key genes found in the Seurat object.")
message("Genes available: ", paste(available_genes, collapse = ", "))

# Find differentially expressed markers (Scissor+ vs Scissor-) for each cell type
# restricting to the available key genes
Idents(sce) <- sce$celltype
all_celltypes <- unique(sce$celltype)
marker_list <- list()

for (ct in all_celltypes) {
  sce_ct <- subset(sce, idents = ct)
  if (length(unique(sce_ct$scissor)) < 2) next  # skip if only one Scissor group present
  Idents(sce_ct) <- sce_ct$scissor
  # Use min.pct=0, logfc.threshold=0 to keep all results for the key genes
  de <- FindMarkers(sce_ct, ident.1 = "good", ident.2 = "poor",
                    features = available_genes,
                    min.pct = 0, logfc.threshold = 0, only.pos = FALSE)
  if (nrow(de) > 0) {
    de$gene <- rownames(de)
    de$celltype <- ct
    marker_list[[ct]] <- de
  }
}
marker_all <- do.call(rbind, marker_list)
write.csv(marker_all, "key_gene_markers_by_celltype.csv", row.names = FALSE)

# Optional: save raw expression statistics (mean expression per group)
# (This can be used for dot plot recreation)
dot_data <- FetchData(sce, vars = c(available_genes, "celltype", "scissor"))
dot_summary <- dot_data %>%
  group_by(celltype, scissor) %>%
  summarise(across(all_of(available_genes), mean, .names = "mean_{.col}"), .groups = "drop")
write.csv(dot_summary, "key_gene_mean_expression.csv", row.names = FALSE)

# ========== Heatmap matrix (optional) ==========
# If one wants to recreate the heatmap (Fig. 7?), the log2FC matrix can be saved.
# Here we generate a simple matrix of log2FC for the key genes across cell types,
# using the 'good' vs 'poor' comparison.
fc_matrix <- marker_all %>%
  tidyr::pivot_wider(id_cols = gene, names_from = celltype, values_from = avg_log2FC)
write.csv(fc_matrix, "key_gene_log2FC_matrix.csv", row.names = FALSE)