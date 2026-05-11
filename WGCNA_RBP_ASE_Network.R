# --- Setup ---
proj_dir <- "<your_project_dir>"   # e.g., "E:/MyProject/TCGASpliceSeq"
setwd(file.path(proj_dir, "PAAD"))

library(dplyr)
library(WGCNA)
library(tidyr)
library(limma)

########### WGCNA to identify regulatory modules based on RBP signatures ###########

# Read input data
corList1 <- read.csv("cluster/dRBP/cor_dRBP_and_dASE-up.csv")
corList2 <- read.csv("cluster/dRBP/cor_dRBP_and_dASE-down.csv")
corList1 <- corList1[which(as.numeric(corList1$pvalue) < 0.05 & abs(as.numeric(corList1$cor)) >= 0.3), ]
corList2 <- corList2[which(as.numeric(corList2$pvalue) < 0.05 & abs(as.numeric(corList2$cor)) >= 0.3), ]

load("interData/mRNA.Rdata")
load("interData/PSI.Rdata")
RBPsig <- read.csv("cluster/dRBP/signature_RBP.csv", head = TRUE)[, 2]
SampleLabel <- read.csv("cluster/label.csv", head = FALSE)
colnames(SampleLabel) <- c("Sample", "Label")
corASE <- unique(c(corList1[which(corList1$RBP %in% RBPsig), 1],
                   corList2[which(corList2$RBP %in% RBPsig), 1]))

# Normalization (gene expression)
SigRBPexp <- mRNA[rowMeans(mRNA) > 0.1, ]
SigRBPexp <- log2(SigRBPexp + 1)
SigRBPexp <- t(scale(t(SigRBPexp)))

# Normalization (PSI)
psi_logit <- function(x) log(x / (1 - x))
psi_process <- PSI
psi_process[psi_process < 0.01] <- 0.01
psi_process[psi_process > 0.99] <- 0.99
corPSI <- apply(psi_process, 1, psi_logit) %>% t()
corPSI <- t(scale(t(corPSI)))

gene_sub <- SigRBPexp[rownames(SigRBPexp) %in% RBPsig, ]
ase_sub <- corPSI[rownames(corPSI) %in% corASE, ]
combined_mat <- rbind(gene_sub, ase_sub)

# --- WGCNA ---
powers <- c(c(1:10), seq(from = 12, to = 20, by = 2))
sft <- pickSoftThreshold(t(combined_mat), powerVector = powers, verbose = 5)

softPower <- 7   # chosen based on scale-free topology plot
adjacency <- adjacency(t(combined_mat), power = softPower)
TOM <- TOMsimilarity(adjacency)
dissTOM <- 1 - TOM
hierTOM <- hclust(as.dist(dissTOM), method = "average")

net <- blockwiseModules(
  t(combined_mat),
  power = softPower,
  maxBlockSize = 2000,
  TOMType = "unsigned",
  minModuleSize = 10,
  reassignThreshold = 0,
  mergeCutHeight = 0.25,
  numericLabels = TRUE,
  pamRespectsDendro = FALSE,
  verbose = 3
)

# --- Module-trait relationships ---
group_factor <- factor(SampleLabel[, 2], levels = c(1, 2), labels = c("case", "control"))
design1 <- model.matrix(~0 + group_factor)
colnames(design1) <- levels(group_factor)

moduleColors <- labels2colors(net$colors)
MEs0 <- moduleEigengenes(t(combined_mat), moduleColors)$eigengenes
MEs <- orderMEs(MEs0)
moduleTraitCor <- cor(MEs, design1, use = "p")
nSamples <- length(SampleLabel$Sample)
moduleTraitPvalue <- corPvalueStudent(moduleTraitCor, nSamples)
write.csv(moduleTraitCor, "cluster/dRBP/WGCNA/module_trait_correlation.csv")
write.csv(moduleTraitPvalue, "cluster/dRBP/WGCNA/module_trait_pvalue.csv")

# --- Gene-module assignment ---
gene_module_df <- data.frame(
  gene_id = rownames(combined_mat),
  module_color = moduleColors
)
write.csv(gene_module_df, "cluster/dRBP/WGCNA/gene_module_assignment.csv", row.names = FALSE)

# RBP distribution across modules (just saved as table)
RBP_module_info <- gene_module_df %>%
  filter(gene_id %in% RBPsig) %>%
  arrange(module_color)
write.csv(RBP_module_info, "cluster/dRBP/WGCNA/RBP_module_distribution.csv", row.names = FALSE)

# --- Identify direct interactions: correlation + TOM ---
get_rbp_cor_network <- function(rbp, module) {
  module_genes <- gene_module_df$gene_id[gene_module_df$module_color == module]
  module_expr <- t(combined_mat[module_genes, ])
  rbp_expr <- t(combined_mat[rbp, , drop = FALSE])
  cor_matrix <- WGCNA::cor(rbp_expr, module_expr, use = "p", method = "pearson")
  cor_df <- data.frame(
    gene = colnames(cor_matrix),
    rbp = rbp,
    correlation = as.numeric(cor_matrix),
    stringsAsFactors = FALSE
  )
  n_samples <- ncol(combined_mat)
  cor_df$p.value <- corPvalueStudent(cor_df$correlation, nSamples = n_samples)
  cor_df$fdr <- p.adjust(cor_df$p.value, method = "fdr")
  cor_df[order(-abs(cor_df$correlation)), ]
}

get_tom_neighbors <- function(rbp, module) {
  module_genes <- gene_module_df$gene_id[gene_module_df$module_color == module]
  module_idx <- which(rownames(combined_mat) %in% module_genes)
  rbp_idx <- which(rownames(combined_mat) == rbp)
  if (!(rbp_idx %in% module_idx)) {
    warning(paste(rbp, "not found in module", module))
    return(data.frame(gene = character(0), rbp = character(0), TOM = numeric(0)))
  }
  rbp_pos <- which(module_idx == rbp_idx)
  module_tom <- TOM[module_idx, module_idx]
  rbp_tom <- module_tom[rbp_pos, ]
  tom_df <- data.frame(
    gene = rownames(combined_mat)[module_idx],
    rbp = rbp,
    TOM = as.numeric(rbp_tom),
    stringsAsFactors = FALSE
  )
  tom_df <- tom_df[tom_df$gene != rbp, ]
  tom_df[order(-tom_df$TOM), ]
}

target_rbps <- c("PABPC1", "CSDE1", "SNRNP70", "ANKHD1", "PABPC1L", "ZFP36")
target_modules <- c("black", "blue", "blue", "turquoise", "turquoise", "turquoise")

rbp_networks <- list()
for (i in seq_along(target_rbps)) {
  rbp_networks[[target_rbps[i]]] <- get_rbp_cor_network(target_rbps[i], target_modules[i])
}
all_rbp_cor <- do.call(rbind, rbp_networks)

tom_neighbors <- list()
for (i in seq_along(target_rbps)) {
  tom_neighbors[[target_rbps[i]]] <- get_tom_neighbors(target_rbps[i], target_modules[i])
}
all_tom_neighbors <- do.call(rbind, tom_neighbors)

combined_network <- merge(all_rbp_cor, all_tom_neighbors, by = c("gene", "rbp"))
write.csv(combined_network, "cluster/dRBP/WGCNA/WGCNA_CorandTOM_combinedNet.csv", row.names = FALSE)

# Mark AS events and high-confidence interactions
combined_network$is_ASE <- combined_network$gene %in% corASE
ase_network <- subset(combined_network, is_ASE)
ase_network$importance <- abs(ase_network$correlation) * ase_network$TOM
high_confidence_ase <- subset(
  ase_network,
  abs(correlation) > 0.6 & TOM > 0.1 & fdr < 0.05
)
write.csv(high_confidence_ase,
          "cluster/dRBP/WGCNA/RBP_ASE_high_confidence_interactions.csv",
          row.names = FALSE)

# --- Submodule eigengene (PABPC1L example) ---
target_features <- c("PABPC1L", high_confidence_ase$gene)
submodule_data <- combined_mat[target_features, ]
me_result <- moduleEigengenes(t(submodule_data), colors = rep(1, nrow(submodule_data)))
submodule_me <- me_result$eigengenes
colnames(submodule_me) <- "ME_submodule"
submodule_me$Sample <- colnames(submodule_data)
submodule_me$Subtype <- factor(SampleLabel$Label[match(submodule_me$Sample, SampleLabel$Sample)],
                               levels = c(1, 2),
                               labels = c("Subtype1", "Subtype2"))
write.csv(submodule_me, "cluster/dRBP/WGCNA/PABPC1L_submodule_ME.csv", row.names = FALSE)

# --- Metabolic pathway correlation ---- 
load(file.path(proj_dir, "METAFlux/Score/PAAD_pathway_score.rda"))

test_up <- as.data.frame(matrix(NA, nrow = nrow(all_pathway_score), ncol = 4))
test_up[, 1] <- "WGCNA-ME"
test_up[, 2] <- rownames(all_pathway_score)
colnames(test_up) <- c('ME', 'Pathway', 'cor', 'pvalue')
for (i in 1:nrow(test_up)) {
  test_up[i, 3] <- cor(as.numeric(submodule_me$ME_submodule),
                       as.numeric(all_pathway_score[test_up[i, 2], ]))
  test_up[i, 4] <- cor.test(as.numeric(submodule_me$ME_submodule),
                            as.numeric(all_pathway_score[test_up[i, 2], ]))$p.value
}
write.csv(test_up, "cluster/dRBP/WGCNA/submodule_metabolism_cor.csv", row.names = FALSE)

# Feature-level correlation with metabolism (overall + per subtype)
rm(list = ls())
load("interData/mRNA.Rdata")
load("interData/PSI.Rdata")
load(file.path(proj_dir, "METAFlux/Score/PAAD_pathway_score.rda"))
features <- read.csv("cluster/dRBP/WGCNA/RBP_ASE_high_confidence_interactions.csv", head = TRUE)
feature_ase <- features$gene

test_all <- data.frame(
  feature_ASE = rep(feature_ase, each = nrow(all_pathway_score)),
  Pathway = rep(rownames(all_pathway_score), times = length(feature_ase)),
  cor = NA, pvalue = NA
)
for (i in 1:nrow(test_all)) {
  test_all$cor[i] <- cor(as.numeric(PSI[test_all$feature_ASE[i], ]),
                         as.numeric(all_pathway_score[test_all$Pathway[i], ]))
  test_all$pvalue[i] <- cor.test(as.numeric(PSI[test_all$feature_ASE[i], ]),
                                 as.numeric(all_pathway_score[test_all$Pathway[i], ]))$p.value
}
test_all <- test_all[test_all$pvalue < 0.05, ]
write.csv(test_all, "cluster/dRBP/WGCNA/CorWithMetabolismPath_all.csv", row.names = FALSE)

subtype <- read.csv("cluster/label.csv", head = FALSE)
colnames(subtype) <- c("Sample", "Subtype")

sub1_data <- test_all
sub1_data$cor <- NA
sub1_data$pvalue <- NA
for (i in 1:nrow(sub1_data)) {
  samp1 <- subtype$Sample[subtype$Subtype == 1]
  sub1_data$cor[i] <- cor(as.numeric(PSI[sub1_data$feature_ASE[i], samp1]),
                          as.numeric(all_pathway_score[sub1_data$Pathway[i], samp1]))
  sub1_data$pvalue[i] <- cor.test(as.numeric(PSI[sub1_data$feature_ASE[i], samp1]),
                                  as.numeric(all_pathway_score[sub1_data$Pathway[i], samp1]))$p.value
}
sub1_data <- sub1_data[sub1_data$pvalue < 0.05 & abs(sub1_data$cor) >= 0.3, ]
write.csv(sub1_data, "cluster/dRBP/WGCNA/CorWithMetabolismPath_subtype1.csv", row.names = FALSE)

sub2_data <- test_all
sub2_data$cor <- NA
sub2_data$pvalue <- NA
for (i in 1:nrow(sub2_data)) {
  samp2 <- subtype$Sample[subtype$Subtype == 2]
  sub2_data$cor[i] <- cor(as.numeric(PSI[sub2_data$feature_ASE[i], samp2]),
                          as.numeric(all_pathway_score[sub2_data$Pathway[i], samp2]))
  sub2_data$pvalue[i] <- cor.test(as.numeric(PSI[sub2_data$feature_ASE[i], samp2]),
                                  as.numeric(all_pathway_score[sub2_data$Pathway[i], samp2]))$p.value
}
sub2_data <- sub2_data[sub2_data$pvalue < 0.05 & abs(sub2_data$cor) >= 0.3, ]
write.csv(sub2_data, "cluster/dRBP/WGCNA/CorWithMetabolismPath_subtype2.csv", row.names = FALSE)

###### --- Module Cox survival regression ---
library(survival)
library(survminer)

load("interData/clin.Rdata")
clin <- clin[, -c(1, 3)]
colnames(clin) <- c("status", "time")
clin[which(clin$status == 'Dead'), 1] <- 1
clin[which(clin$status == 'Alive'), 1] <- 0
clin$status <- as.numeric(clin$status)
clin$Sample <- rownames(clin)

MEs_with_sample <- MEs
MEs_with_sample$Sample <- rownames(MEs_with_sample)
surv_analysis_data <- merge(MEs_with_sample, clin, by = "Sample")

cox_results <- data.frame(Module = character(), HR = numeric(), HR_lower = numeric(),
                          HR_upper = numeric(), p_value = numeric(), stringsAsFactors = FALSE)
module_columns <- setdiff(colnames(surv_analysis_data), c("Sample", "status", "time"))

for (module in module_columns) {
  cox_model <- coxph(as.formula(paste("Surv(time, status) ~", module)),
                     data = surv_analysis_data)
  cox_summary <- summary(cox_model)
  cox_results <- rbind(cox_results, data.frame(
    Module = module,
    HR = cox_summary$coefficients[2],
    HR_lower = cox_summary$conf.int[3],
    HR_upper = cox_summary$conf.int[4],
    p_value = cox_summary$coefficients[5]
  ))
}
cox_results$fdr <- p.adjust(cox_results$p_value, method = "fdr")
cox_results <- cox_results[order(cox_results$p_value), ]
write.csv(cox_results, "cluster/dRBP/WGCNA/module_cox_survival_analysis.csv", row.names = FALSE)