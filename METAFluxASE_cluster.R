# --- Setup ---
# Please set your own project root directory and ensure all data files are placed accordingly.
proj_dir <- "<your_project_dir>"   # e.g., "E:/MyProject/TCGASpliceSeq"
setwd(proj_dir)

library(tidyr)
library(dplyr)
library(ConsensusClusterPlus)
library(survival)
library(survminer)
library(cluster)
library(mclust)
library(ggplot2)
library(reshape2)
library(tidyverse)
library(org.Hs.eg.db)
library(clusterProfiler)

### 1. Subtyping based on metabolism-related alternative splicing events

mASE <- read.table('METAFlux/METAFluxASE/PAAD_METAFluxASE_filtered.txt', sep='\t',
                   stringsAsFactors = FALSE, check.names = FALSE, header = TRUE)
PSI <- read.table('ProcessedData/PSI_PAAD.txt', sep='\t',
                  stringsAsFactors = FALSE, check.names = FALSE, header = TRUE, row.names = 1)
colnames(PSI) <- gsub("_", "-", colnames(PSI))

# Clinical information
clinical <- readRDS('TCGAbiolinks/TCGA-PAAD_clinical.RDS')[, 1:45]
rownames(clinical) <- clinical$submitter_id
clin <- clinical[, colnames(clinical) %in% c("vital_status", "days_to_last_follow_up",
                                             "days_to_death", "age_at_index", "tumor_stage")]
clin <- clin %>%
  mutate(days_to_death = ifelse(is.na(days_to_death), days_to_last_follow_up, days_to_death))

# Align multi-omics data
load('TCGAbiolinks/TCGA-PAAD_mRNA.Rdata')
Sample <- data@colData$sample
Patient <- data@colData$patient
mRNA <- as.data.frame(data@assays@data$tpm_unstrand)

pSample <- grep('-01A', Sample)
Patient <- Patient[pSample]
mRNA <- mRNA[, pSample]
symbol <- data@rowRanges$gene_name
gene_type <- data@rowRanges$gene_type
proteingene <- which(gene_type == 'protein_coding')
symbol <- symbol[proteingene]
mRNA <- mRNA[proteingene, ]
mRNA <- cbind(symbol, mRNA)

# Average expression per gene symbol
mRNA <- t(sapply(split(mRNA[, -1], mRNA$symbol),
                 function(x) colMeans(x[, 1:(ncol(x))])))
colnames(mRNA) <- Patient
# Remove genes with zero expression in more than half of the samples
mRNA <- mRNA[-which(apply(mRNA, 1, function(x) length(which(x == 0))) > ncol(mRNA)/2), ]

common_sample <- Reduce(intersect, list(colnames(mRNA), colnames(PSI), rownames(clin)))
mRNA <- mRNA[, common_sample]
save(mRNA, file = "PAAD/interData/mRNA.Rdata")
PSI <- PSI[, common_sample]
save(PSI, file = "PAAD/interData/PSI.Rdata")
clin <- clin[common_sample, ]
save(clin, file = "PAAD/interData/clin.Rdata")

# Consensus clustering + survival analysis
mASE_PSI <- PSI[unique(mASE[, 1]), ]
allDist <- c("pearson", "spearman", "euclidean", "binary", "maximum", "canberra", "minkowski")
setwd(file.path(proj_dir, "PAAD/pam"))
for (i in allDist) {
  dir.create(i)
  dir.create(paste0(i, "/cluster_label"))
  dir.create(paste0(i, "/cluster_survival"))
}

# Function to safely calculate average silhouette width
safe_calculate_ASW <- function(cluster_result, data_matrix, distance_metric, method_name) {
  asw_results <- data.frame(K = 2:20, ASW = NA)
  for (k in 2:20) {
    tryCatch({
      if (k <= length(cluster_result)) {
        if (is.list(cluster_result[[k]])) {
          cluster_labels <- cluster_result[[k]]$consensusClass
        } else if (is.vector(cluster_result[[k]])) {
          cluster_labels <- cluster_result[[k]]
        } else if (is.list(cluster_result) && !is.null(cluster_result$consensusClass)) {
          cluster_labels <- cluster_result$consensusClass
        } else {
          label_file <- paste0("cluster_label/cluster_label.k=", k, ".consensusClass.csv")
          if (file.exists(label_file)) {
            cluster_labels <- read.csv(label_file, header = FALSE)[, 2]
          } else {
            warning(paste("Cannot extract labels for k =", k))
            next
          }
        }
        if (ncol(data_matrix) != length(cluster_labels)) {
          data_for_dist <- t(data_matrix)
        } else {
          data_for_dist <- data_matrix
        }
        if (distance_metric %in% c("pearson", "spearman")) {
          dist_matrix <- as.dist(1 - cor(data_for_dist, method = distance_metric, use = "complete.obs"))
        } else {
          dist_matrix <- dist(t(data_for_dist), method = distance_metric)
        }
        sil <- silhouette(cluster_labels, dist = dist_matrix)
        asw_results$ASW[asw_results$K == k] <- mean(sil[, 3])
      }
    }, error = function(e) {
      cat("Error for k =", k, ":", e$message, "\n")
    })
  }
  asw_results <- asw_results[!is.na(asw_results$ASW), ]
  if (nrow(asw_results) == 0) {
    warning("No valid ASW values calculated")
    return(NULL)
  }
  optimal_k <- asw_results$K[which.max(asw_results$ASW)]
  optimal_asw <- max(asw_results$ASW, na.rm = TRUE)
  p <- ggplot(asw_results, aes(x = K, y = ASW)) +
    geom_line(color = "blue", size = 1) +
    geom_point(color = "red", size = 2) +
    geom_vline(xintercept = optimal_k, linetype = "dashed", color = "darkgreen") +
    labs(title = paste("Average Silhouette Width -", method_name),
         subtitle = paste("Optimal K =", optimal_k, "(ASW =", round(optimal_asw, 3), ")"),
         x = "Number of Clusters (K)", y = "Average Silhouette Width") +
    theme_bw() +
    scale_x_continuous(breaks = asw_results$K)
  return(list(plot = p, data = asw_results))
}

for (j in allDist) {
  mASE_PSI <- as.matrix(mASE_PSI)
  storeDir <- file.path(proj_dir, "PAAD/pam", j)
  setwd(storeDir)
  res <- ConsensusClusterPlus(mASE_PSI,
                              maxK = 20,
                              reps = 1000,
                              pItem = 0.8,
                              pFeature = 1,
                              clusterAlg = "pam",
                              distance = j,
                              corUse = "complete.obs",
                              seed = 123, plot = "pdf",
                              writeTable = TRUE,
                              title = "cluster_label")
  
  sampleLabels <- lapply(res[-1], function(x) x$consensusClass)
  
  clinicInfo <- cbind(rownames(clin), clin[, c(2, 4)])
  colnames(clinicInfo) <- c("Samples", "fustat", "futime")
  clinicInfo$futime <- clinicInfo$futime / 365
  clinicInfo[which((clinicInfo$futime > 5) & (clinicInfo$fustat == 'Dead')), 2] <- 'Alive'
  clinicInfo <- clinicInfo %>%
    mutate(fustat = case_when(
      fustat == "Dead" ~ 1,
      fustat == "Alive" ~ 0,
      TRUE ~ as.numeric(NA)
    ))
  clinicInfo[which(clinicInfo$futime > 5), 3] <- 5
  
  for (i in seq_along(sampleLabels)) {
    pdf(paste0(j, "/cluster_survival/PAAD_", i + 1, "_class.pdf"))
    fit <- survfit(Surv(futime, fustat) ~ sampleLabels[[i]], data = clinicInfo)
    print(ggsurvplot(fit,
                     pval = TRUE, conf.int = FALSE, conf.int.style = "step", pval.method = TRUE,
                     risk.table = TRUE,
                     risk.table.col = "strata",
                     linetype = "strata",
                     surv.median.line = "hv",
                     ggtheme = theme_bw(),
                     palette = rainbow(length(unique(sampleLabels[[i]])))))
    dev.off()
  }
  
  allPValue <- NULL
  for (m in seq_along(sampleLabels)) {
    diff <- survdiff(Surv(futime, fustat) ~ sampleLabels[[m]], data = clinicInfo)
    pValue <- 1 - pchisq(diff$chisq, df = m)
    pValue <- c(m + 1, pValue)
    allPValue <- rbind(allPValue, pValue)
  }
  allPValue <- matrix(as.numeric(allPValue), ncol = 2)
  allPValue <- data.frame(allPValue)
  colnames(allPValue) <- c("clusterNum", "pVal")
  allPValue <- mutate(allPValue, logP = -log(pVal, 10))
  d <- ggplot(allPValue, aes(x = clusterNum, y = logP, fill = logP)) +
    geom_bar(stat = "identity") +
    labs(x = "clusterNum", y = "pValue") +
    geom_text(aes(label = signif(pVal, 2)), vjust = -0.5, size = 3)
  ggsave(paste0(j, "/cluster_survival/cluster_pVal.pdf"), plot = d)
  
  # ASW calculation
  asw_result <- safe_calculate_ASW(res, mASE_PSI, j, j)
  if (!is.null(asw_result)) {
    ggsave(paste0(j, "/cluster_survival/ASW_", j, ".pdf"),
           asw_result$plot, width = 10, height = 6)
    write.table(asw_result$data,
                paste0(j, "/cluster_survival/ASW_data_", j, ".txt"),
                sep = "\t", row.names = FALSE, quote = FALSE)
  }
  print(j)
}

# Similarity analysis between clustering results
setwd(proj_dir)
file_path <- "PAAD/pam/{method}/cluster_label/cluster_label.k=2.consensusClass.csv"
cluster_results <- list()
for (method in allDist) {
  file_name <- gsub("\\{method\\}", method, file_path)
  cluster_results[[method]] <- read.csv(file_name, header = FALSE)[, 2]
}

num_methods <- length(allDist)
similarity_matrix <- matrix(NA, nrow = num_methods, ncol = num_methods)
rownames(similarity_matrix) <- colnames(similarity_matrix) <- allDist

for (i in 1:num_methods) {
  for (j in i:num_methods) {
    if (i != j) {
      similarity_matrix[i, j] <- adjustedRandIndex(cluster_results[[allDist[i]]],
                                                   cluster_results[[allDist[j]]])
      similarity_matrix[j, i] <- similarity_matrix[i, j]
    }
  }
}

melted_similarity <- melt(similarity_matrix)
ggplot(melted_similarity, aes(Var1, Var2, fill = value)) +
  geom_tile() +
  scale_fill_gradient2(low = "blue", high = "red", mid = "white",
                       limit = c(-1, 1), name = "Similarity") +
  labs(title = "Clustering Result Similarity", x = "Clustering Method", y = "Clustering Method") +
  theme_minimal()
write.table(melted_similarity, "PAAD/pam/cluster_similarity.tsv", sep='\t',
            quote = FALSE, row.names = FALSE, col.names = TRUE)