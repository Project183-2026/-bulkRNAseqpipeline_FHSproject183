getwd()
list.files()
file.exists("raw_counts_with_2148_4.csv")

# load libraries 
library(DESeq2)
library(tidyverse)
library(pheatmap)
library(RColorBrewer)
library(ggrepel)
library(dplyr)


#### PART 1: INPUT AND CLEAN UP OF COUNTS ####
# 1) read the counts file 
counts_df <- read.csv("raw_counts_with_2148_4.csv", header = TRUE, stringsAsFactors = FALSE)

# first column is Ensembl IDs; set as rownames and remove column
rownames(counts_df) <- counts_df$ensembl_id
counts_df$ensembl_id <- NULL

# ensure integer matrix for DESeq2
count_mat <- as.matrix(counts_df)
mode(count_mat) <- "integer"

# --- handling of versioned Ensembl IDs by summing the versions ---
ensembl_versioned <- rownames(count_mat)
ensembl_simple  <- sub("\\..*$", "", ensembl_versioned)

# Report number of version-collisions
dup_counts <- sum(duplicated(ensembl_simple) | duplicated(ensembl_simple, fromLast = TRUE))
message("Ensembl version collisions (rows that will merge): ", dup_counts)

if (dup_counts > 0) {
  # Sum counts for identical versionless Ensembl IDs
  tmp_df <- as.data.frame(count_mat)
  tmp_df$ensembl_simple <- ensembl_simple
  collapsed <- tmp_df %>%
    dplyr::group_by(ensembl_simple) %>%
    dplyr::summarise(across(-ensembl_simple, sum)) %>%
    tibble::column_to_rownames("ensembl_simple")
  count_mat <- as.matrix(collapsed)
  mode(count_mat) <- "integer"
  message("Collapsed rows by summing counts. New gene count: ", nrow(count_mat))
} else {
  # No collisions: safe to replace rownames with versionless IDs
  rownames(count_mat) <- ensembl_simple
}

# check column names
colnames(count_mat)

#### PART 2: CREATING SAMPLE METADATA ####
samples <- colnames(count_mat)

# extract condition and patient from names: e.g. SF2148 -> condition SF, patient 2148
condition <- sub("([A-Z]+)[0-9]+$", "\\1", samples) # SF, SFC, SFE
patient <- sub("^[A-Z]+", "", samples)               # 2148, 2159, ...

# patient-level metadata
patient_ids <- c("2148","2159","2174","2175")
age_map  <- c("2148"=82,   "2159"=52,  "2174"=34,  "2175"=62)
sex_map  <- c("2148"="F",  "2159"="M", "2174"="M", "2175"="F")
side_map <- c("2148"="R",  "2159"="L", "2174"="R", "2175"="L")

# build a colData data.frame aligned to sample order
coldata <- data.frame(
  sample = samples,
  condition = factor(condition, levels = c("SF","SFC","SFE")),  
  patient = factor(patient),
  age = as.numeric(age_map[patient]),
  sex = factor(sex_map[patient]),
  side = factor(side_map[patient]),
  stringsAsFactors = FALSE,
  row.names = samples
)

coldata

# exlcuding SF2148 for next analyses - creating 2 versions of the count matrix and metadata
exclude_sample <- "SF2148"

# keep full copies for QC
count_mat_qc <- count_mat
coldata_qc   <- coldata

# remove from data used for modeling
count_mat_model <- count_mat[, setdiff(colnames(count_mat), exclude_sample), drop = FALSE]
coldata_model   <- coldata[setdiff(rownames(coldata), exclude_sample), , drop = FALSE]

stopifnot(ncol(count_mat_model) == nrow(coldata_model))

table(coldata_model$patient)


#### PART 3: CREATING THE DESEQ OBJECT, NORMALISATION ####

### 3.1 pre-filtering low count genes - 'group-aware CPM' ###

if (!requireNamespace("edgeR", quietly = TRUE)) {
  stop("Please install edgeR (BiocManager::install('edgeR'))")
}
library(edgeR)

# assemble group vector from metadata
group_vec <- factor(coldata_model$condition)

# EdgeR's filterByExpr 
keep_filter <- edgeR::filterByExpr(count_mat_model, group = group_vec, min.count = 5) 

message(sprintf("filterByExpr kept %d / %d genes (%.1f%%)",
                sum(keep_filter), nrow(count_mat_model),
                100 * sum(keep_filter) / nrow(count_mat_model)))

# Subset counts for downstream DESeq2
count_mat_model_filtered <- count_mat_model[keep_filter, , drop = FALSE]

# save how many genes removed for reporting
write.csv(data.frame(total_genes = nrow(count_mat_model),
                     kept_genes = sum(keep_filter)),
          file = "prefilter_summary_filterByExpr.csv", row.names = FALSE)


### 3.2 creating the paired DESeq object ###
dds <- DESeqDataSetFromMatrix(countData = count_mat_model_filtered, 
                              colData = coldata_model, 
                              design = ~ patient + condition)

# run DESeq
dds <- DESeq(dds)

# quick inspect
dds

#normalisation
normalised_counts <- counts(dds, normalized = TRUE)
head(normalised_counts)
norm_df <- as.data.frame(normalised_counts) %>%
  tibble::rownames_to_column("ensembl_id")
write.csv(norm_df, "normalised_counts_ensembl_ID.csv", row.names = FALSE)


#### PART 4: GENE ANNOTATION USING BIOMART ####

library(biomaRt)
library(dplyr)
library(tibble)

#1. Ensure normalized counts table exists
if (!exists("norm_df")) {
  norm_df <- as.data.frame(normalised_counts) %>%
    tibble::rownames_to_column("ensembl_id")
}

#2. Add versionless Ensembl IDs
norm_df <- norm_df %>%
  dplyr::mutate(ensembl_id_simple = sub("\\..*$", "", ensembl_id))

# 3, Reproducible Ensembl selection 
ensembl_release <- 115   # set to nearest release 
archive_host     <- "https://sep2025.archive.ensembl.org"  # fallback archive host

# Cached annotation filename 
annotation_file <- sprintf("annotation_ensembl_release_%s.rds", ensembl_release)

if (file.exists(annotation_file)) {
  annotation <- readRDS(annotation_file)
  message("Loaded cached annotation: ", annotation_file)
} else {
  # Try to connect to Ensembl release via useEnsembl(); if it fails, fallback to archive host
  mart <- NULL
  try({
    mart <- useEnsembl(
      biomart = "genes",
      dataset = "hsapiens_gene_ensembl",
      version = ensembl_release,
      mirror  = "useast"
    )
  }, silent = TRUE)
  
  if (is.null(mart)) {
    message("useEnsembl(version=", ensembl_release, ") failed or not available on this mirror; trying archive host: ", archive_host)
    try({
      mart <- useMart(
        biomart = "ENSEMBL_MART_ENSEMBL",
        dataset = "hsapiens_gene_ensembl",
        host = archive_host
      )
    }, silent = TRUE)
  }
  
  if (is.null(mart)) {
    stop("Failed to connect to Ensembl (tried useEnsembl and archive host). Check network/biomaRt or choose a different archive/release.")
  }
  
  # Query gene annotation
  attrs <- c("ensembl_gene_id", "external_gene_name", "gene_biotype", "description")
  ids_to_query <- unique(norm_df$ensembl_id_simple)
  
  annotation <- getBM(
    attributes = attrs,
    filters = "ensembl_gene_id",
    values = ids_to_query,
    mart = mart
  ) %>% dplyr::distinct()
  
  #  sanity checks
  if (nrow(annotation) == 0) {
    stop("getBM returned zero rows. Check that attribute names and IDs are correct for the chosen Ensembl release/archive.")
  }
  
  # Save cached RDS for reproducibility
  saveRDS(annotation, annotation_file)
  message("Saved annotation to: ", annotation_file)
}

# 4. Join annotation back to normalised counts
annotated_norm <- norm_df %>%
  dplyr::left_join(annotation, by = c("ensembl_id_simple" = "ensembl_gene_id")) %>%
  dplyr::select(
    ensembl_id,
    ensembl_id_simple,
    external_gene_name,
    gene_biotype,
    description,
    dplyr::everything()
  )

# 5. Save CSVs
write.csv(annotated_norm, "annotated_normalised_counts_full.csv", row.names = FALSE)

# 6. Simplified CSV (samples + symbol)
sample_cols <- setdiff(
  colnames(annotated_norm),
  c("ensembl_id", "ensembl_id_simple", "external_gene_name", "gene_biotype", "description")
)

annotated_simple <- annotated_norm %>%
  dplyr::select(
    ensembl_id,
    external_gene_name,
    gene_biotype,
    dplyr::all_of(sample_cols)
  )

write.csv(annotated_simple, "annotated_normalised_counts_simple.csv", row.names = FALSE)

# Helper to annotate DESeq2 results 
annotate_results <- function(res_object, annotation_table = annotation) {
  res_df <- as.data.frame(res_object) %>%
    tibble::rownames_to_column("ensembl_id") %>%
    dplyr::mutate(ensembl_id_simple = sub("\\..*$", "", ensembl_id))
  
  res_annot <- res_df %>%
    dplyr::left_join(
      annotation_table %>%
        dplyr::select(ensembl_gene_id, external_gene_name, gene_biotype, description),
      by = c("ensembl_id_simple" = "ensembl_gene_id")
    )
  
  return(res_annot)
}

message("Annotation complete.")

# Report mapping summary / inspect unmapped IDs
mapped_count <- sum(norm_df$ensembl_id_simple %in% annotation$ensembl_gene_id)
total_count  <- length(norm_df$ensembl_id_simple)
message(sprintf("Mapped %d / %d Ensembl IDs (%.1f%%)", mapped_count, total_count, 100 * mapped_count / total_count))

if (mapped_count < total_count * 0.95) {
  unmapped <- setdiff(norm_df$ensembl_id_simple, annotation$ensembl_gene_id)
  message("Warning: more than 5% IDs unmapped. Showing up to 20 unmapped examples:")
  print(head(unmapped, 20))
}


#### PART 5: VISUALISATIONS OF SAMPLE VARIABILITY ####

library(DESeq2)

# compute VST 
vsd <- vst(dds, blind = TRUE)

## 1. Sample distance plot 
plotDists <- function(vsd.obj, order_by = c("patient_then_condition", "condition_then_patient")) {
  
  order_by <- match.arg(order_by)
  
  # Get sample metadata
  cd <- as.data.frame(colData(vsd.obj))
  
  # Build nicer labels 
  sample_labels <- paste0(cd$condition, "_", cd$patient)
  
  # Compute distances on VST matrix 
  sampleDists <- dist(t(assay(vsd.obj)))
  sampleDistMatrix <- as.matrix(sampleDists)
  
  # Apply labels
  rownames(sampleDistMatrix) <- sample_labels
  colnames(sampleDistMatrix) <- sample_labels
  
  # Choose ordering (NOT clustering-dependent)
  if (order_by == "patient_then_condition") {
    ord <- order(cd$patient, cd$condition)
  } else {
    ord <- order(cd$condition, cd$patient)
  }
  
  sampleDistMatrix <- sampleDistMatrix[ord, ord, drop = FALSE]
  
  # Colour palette
  colors <- colorRampPalette(rev(RColorBrewer::brewer.pal(9, "Blues")))(255)
  
  # Plot heatmap without tree hierarchy
  pheatmap::pheatmap(
    sampleDistMatrix,
    cluster_rows = FALSE,
    cluster_cols = FALSE,
    col = colors,
    main = "Sample distance plot",
  )
}

# Running it 
plotDists(vsd, order_by = "patient_then_condition")
plotDists(vsd, order_by = "condition_then_patient")



## 2. variable genes heatmap
library(pheatmap); library(RColorBrewer); library(matrixStats); library(dplyr); library(stringr)

# Heatmap: top variable genes, with only a single 'condition' annotation bar
variable_heatmap_condition_only <- function(vsd.obj, annotation_table, num_genes = 40, title = "Top variable genes (condition only)", name_width = 18) {
  # 1) VST matrix and top variable genes
  mat <- assay(vsd.obj)
  rv <- rowVars(mat)
  num_genes <- min(num_genes, nrow(mat))
  top_idx <- order(rv, decreasing = TRUE)[1:num_genes]
  top_mat <- mat[top_idx, , drop = FALSE]
  top_mat <- top_mat - rowMeans(top_mat)               # center rows
  
  # 2) map Ensembl -> gene symbol using provided annotation_table
  ann_map <- annotation_table %>%
    dplyr::select(ensembl_gene_id, external_gene_name) %>%
    dplyr::distinct()
  name_map <- setNames(ann_map$external_gene_name, ann_map$ensembl_gene_id)
  
  row_ids     <- rownames(top_mat)
  row_simple  <- sub("\\..*$", "", row_ids)
  gene_names  <- name_map[row_simple]
  # fallback to Ensembl id (versionless) if name missing
  gene_names[is.na(gene_names) | gene_names == ""] <- row_simple[is.na(gene_names) | gene_names == ""]
  # truncate for readability and ensure uniqueness
  gene_names <- stringr::str_trunc(gene_names, width = name_width, side = "right", ellipsis = "…")
  rownames(top_mat) <- make.unique(gene_names)
  
  # 3) create single-column annotation (condition) and order samples by patient then condition if available
  cd <- as.data.frame(colData(vsd.obj))
  if (!("condition" %in% colnames(cd))) stop("colData must contain a 'condition' column")
  # Order samples: patient then condition when possible
  if (all(c("patient", "condition") %in% colnames(cd))) {
    ord <- with(cd, order(patient, condition))
    top_mat <- top_mat[, ord, drop = FALSE]
    ann <- cd[ord, "condition", drop = FALSE]
  } else {
    ann <- cd[, "condition", drop = FALSE]
    rownames(ann) <- rownames(cd)
  }
  colnames(ann) <- "condition"
  
  # 4) plotting
  cols <- colorRampPalette(rev(brewer.pal(11, "RdBu")))(256)
  fontsize_row <- ifelse(num_genes <= 40, 8, max(2, floor(300 / num_genes)))
  
  pheatmap(
    top_mat,
    color = cols,
    annotation_col = ann,
    show_rownames = TRUE,
    show_colnames = TRUE,
    fontsize_row = fontsize_row,
    fontsize_col = 8,
    border_color = NA,
    main = "Top Variable Genes"
  )
}

variable_heatmap_condition_only(vsd, annotation_table = annotation, num_genes = 40)


## 3. PCA plot 

library(ggplot2)
library(ggrepel)
library(DESeq2)

plot_PCA <- function(vsd.obj) {
  pcaData <- plotPCA(vsd.obj, intgroup = c("condition","patient"), returnData = TRUE)
  percentVar <- round(100 * attr(pcaData, "percentVar"))
  
  ggplot(pcaData, aes(x = PC1, y = PC2, color = condition, shape = patient)) +
    geom_point(size = 5) +
    ggrepel::geom_text_repel(aes(label = name), color = "black", size = 5, max.overlaps = 20) +
    labs(
      x = paste0("PC1: ", percentVar[1], "% variance"),
      y = paste0("PC2: ", percentVar[2], "% variance"),
      title = "PCA plot (PC1 vs PC2)"
    ) +
    theme_minimal(base_size = 13) +
    theme(plot.title = element_text(hjust = 0.5))
}

# Run it:
plot_PCA(vsd)

## 3.1 PCA variance plotting
plot_PCA_variance <- function(vsd.obj, max_pc = 30, ntop = 500) {
  library(matrixStats)
  library(ggplot2)
  
  mat <- assay(vsd.obj)  # genes x samples
  rv <- matrixStats::rowVars(mat)
  top <- order(rv, decreasing = TRUE)[seq_len(min(ntop, length(rv)))]
  mat_top <- t(mat[top, , drop = FALSE])  # samples x genes
  
  pca <- prcomp(mat_top, center = TRUE, scale. = FALSE)
  
  percentVar <- (pca$sdev^2 / sum(pca$sdev^2)) * 100
  df <- data.frame(PC = seq_along(percentVar), Variance = percentVar)
  
  ggplot(df[1:max_pc, ], aes(PC, Variance)) +
    geom_line() +
    geom_point() +
    geom_hline(yintercept = 1, linetype = "dashed", color = "red") +
    labs(
      x = "Principal Component",
      y = "Percent variance explained",
      title = paste0("Scree plot (top ", ntop, " genes; first ", max_pc, " PCs)")
    ) +
    theme_minimal()
}

plot_PCA_variance(vsd, max_pc = 30, ntop = 500)



# 3.2 Plotting various combinations of PCs
library(matrixStats); library(ggplot2); library(ggrepel)

# ensure vsd exists and colData alignment
stopifnot(exists("vsd"))
cd <- as.data.frame(colData(vsd))
stopifnot(all(colnames(assay(vsd)) == rownames(cd)))

# create PCA object on top variable genes (ntop = 500 by default)
get_pca <- function(vsd.obj, ntop = 500) {
  mat <- assay(vsd.obj)
  rv  <- matrixStats::rowVars(mat)
  nt  <- min(ntop, length(rv))
  idx <- order(rv, decreasing = TRUE)[seq_len(nt)]
  mat_top <- t(mat[idx, , drop = FALSE])   # samples x genes
  pca <- prcomp(mat_top, center = TRUE, scale. = FALSE)
  list(pca = pca, top_idx = idx)
}

pca_res <- get_pca(vsd, ntop = 500)
pca_scores <- as.data.frame(pca_res$pca$x)
pca_scores$sample <- rownames(pca_scores)
meta <- as.data.frame(colData(vsd)); meta$sample <- rownames(meta)
pca_df <- merge(pca_scores, meta, by = "sample", sort = FALSE)

# percent variance helper
pctVar <- round(100 * (pca_res$pca$sdev^2 / sum(pca_res$pca$sdev^2)), 1)

# pairs to plot
pairs_to_plot <- list(c("PC1","PC2"), c("PC1","PC3"), c("PC2","PC3"), c("PC3","PC4"))

# ensure ragg
if (!requireNamespace("ragg", quietly = TRUE)) install.packages("ragg")

for (pr in pairs_to_plot) {
  x <- pr[1]; y <- pr[2]
  xlabel <- ifelse(grepl("PC", x), paste0(x, " (", pctVar[as.integer(sub("PC","",x))], "%)"), x)
  ylabel <- ifelse(grepl("PC", y), paste0(y, " (", pctVar[as.integer(sub("PC","",y))], "%)"), y)
  p <- ggplot(pca_df, aes_string(x = x, y = y, color = "condition", shape = "patient")) +
    geom_point(size = 7) +
    ggrepel::geom_text_repel(
      aes(label = sample),
      size = 6,
      max.overlaps = 20
    ) +
    labs(x = xlabel, y = ylabel, title = paste0(x, " vs ", y)) +
    theme_minimal(base_size = 12)
  # save as pdf
  outfn <- paste0("PCA_", x, "_vs_", y, ".pdf")
  ggsave(outfn, plot = p, width = 10, height = 7, units = "in")
  message("Saved: ", outfn)
}


# 3.3 PCA plots coloured by covariates - age, sex
# PCA plots coloured by age (gradient) and by sex (discrete)
library(scales)

plot_pca_covariate <- function(df, x, y, covariate, outfile) {
  xlabel <- paste0(x, " (", pctVar[as.integer(sub("PC","",x))], "%)")
  ylabel <- paste0(y, " (", pctVar[as.integer(sub("PC","",y))], "%)")
  p <- NULL
  if (is.numeric(df[[covariate]])) {
    p <- ggplot(df, aes_string(x=x, y=y, color = covariate)) +
      geom_point(size=7) +
      scale_color_gradient(low = "lightblue", high = "darkblue", name = covariate) +
      labs(x = xlabel, y = ylabel, title = paste(x, "vs", y, "coloured by", covariate)) +
      theme_minimal(base_size=12)
  } else {
    p <- ggplot(df, aes_string(x=x, y=y, color = covariate, shape = "patient")) +
      geom_point(size=7) +
      labs(x = xlabel, y = ylabel, title = paste(x, "vs", y, "coloured by", covariate)) +
      theme_minimal(base_size=12)
  }
  pdf(outfile, width = 10, height = 7)
  print(p)
  dev.off()
}

pcs_to_try <- list(c("PC1","PC2"), c("PC1","PC3"), c("PC2","PC3"), c("PC3","PC4"))
for (pr in pcs_to_try) {
  x <- pr[1]; y <- pr[2]
  # by age
  plot_pca_covariate(pca_df, x, y, "age", paste0("PCA_", x, "_", y, "_by_age.pdf"))
  # by sex
  plot_pca_covariate(pca_df, x, y, "sex", paste0("PCA_", x, "_", y, "_by_sex.pdf"))
}


# 3.4 Variance Partitioning 
library(variancePartition); library(BiocParallel); library(dplyr); library(ggplot2)

# use vst matrix (genes x samples) from current vsd
vst_mat <- assay(vsd)   # genes x samples
meta <- as.data.frame(colData(vsd))   # should match columns of vst_mat

# factors
meta$condition <- factor(meta$condition)
meta$patient   <- factor(meta$patient)
meta$side <- factor(meta$side)
meta$sex <- factor(meta$sex)
#centre age
if (!is.numeric(meta$age)) meta$age <- as.numeric(meta$age)
meta$age_c <- as.numeric(scale(meta$age, center = TRUE, scale = FALSE))


# formula: including fixed and random effects
form <- ~ (1|condition) + age_c + (1|sex) + (1|side)

# run var partition 
varPart <- fitExtractVarPartModel(vst_mat, formula = form, data = meta, BPPARAM = BiocParallel::SerialParam())

# Save per-gene table and summary
varPart_df <- as.data.frame(varPart) %>% tibble::rownames_to_column("Gene")
write.csv(varPart_df, "variancePartition_per_gene_2.csv", row.names = FALSE)

# compute mean percent variance per factor
col_means <- colMeans(varPart_df %>% dplyr::select(-Gene), na.rm = TRUE)
col_perc  <- 100 * col_means
col_df <- data.frame(Factor = names(col_perc), MeanPctVariance = as.numeric(col_perc)) %>% arrange(desc(MeanPctVariance))
write.csv(col_df, "variancePartition_summary_mean_pct_2.csv", row.names = FALSE)

# plot
p <- ggplot(col_df, aes(x = reorder(Factor, MeanPctVariance), y = MeanPctVariance)) +
  geom_col(fill = "#2C7BB6") + coord_flip() +
  labs(x = "", y = "Mean % variance explained", title = "Variance partitioning: mean % variance per factor") +
  theme_minimal(base_size = 14)
print (p)
message("Saved variance partition CSVs.")


# 3.5 Compute which PCs are associated with which metadata variables
library(stats)
# compute PCs from top variable genes 
mat <- assay(vsd)
library(matrixStats)
rv <- matrixStats::rowVars(mat)
top <- order(rv, decreasing=TRUE)[1:min(500, length(rv))]
mat_top <- t(mat[top, , drop = FALSE])  # samples x genes
pca <- prcomp(mat_top, center = TRUE, scale. = FALSE)
pc_scores <- pca$x  # samples x PCs

# function to test association of metadata column with PCs (ANOVA for categorical, cor.test for numeric)
test_pc_assoc <- function(meta_col) {
  res <- sapply(1:ncol(pc_scores), function(i) {
    pc <- pc_scores[, i]
    if (is.numeric(meta_col)) {
      summary(lm(pc ~ meta_col))$coefficients[2,4]  # p-value of slope
    } else {
      # factor -> use ANOVA p-value
      a <- summary(aov(pc ~ factor(meta_col)))
      a[[1]][["Pr(>F)"]][1]
    }
  })
  return(res)
}

vars_to_test <- c("condition", "patient", "age", "sex") 
assoc_list <- lapply(vars_to_test, function(v) test_pc_assoc(meta[[v]]))
names(assoc_list) <- vars_to_test

# How many PCs per variable are significant at p<0.05
sapply(assoc_list, function(pvec) sum(pvec < 0.05, na.rm = TRUE))
# Also show a table of which PCs
lapply(assoc_list, function(pvec) which(pvec < 0.05))


## 3.6 PC Loadings for PC1 to PC5
library(dplyr)
library(tibble)
library(matrixStats)

# Generalized function to get annotated loadings for requested PCs
get_PC_loadings_annotated <- function(vsd.obj, pcs = 1:5, n = 30, ntop = 500, annotation_table = annotation) {
  # vsd.obj : VST object (assay(vsd.obj) -> genes x samples)
  # pcs     : integer vector of PCs to extract (e.g. 1:5)
  # n       : number of top positive/negative genes to return per PC
  # ntop    : number of most variable genes to use when computing PCA 
  
  # 0) basic checks
  if (!exists("annotation_table") && missing(annotation_table)) stop("annotation_table not provided and no 'annotation' in scope.")
  if (!is(vsd.obj, "DESeqTransform") && !is.matrix(vsd.obj) && !is.data.frame(vsd.obj)) {
    # Accept either VST object, or matrix/data.frame (genes x samples)
    if (!("assay" %in% methods::getGenericFunctions())) {
      # fallback; proceed anyway
    }
  }
  
  # 1) get expression matrix (genes x samples)
  mat <- if (is(vsd.obj, "DESeqTransform") || inherits(vsd.obj, "SummarizedExperiment")) {
    assay(vsd.obj)
  } else if (is.matrix(vsd.obj) || is.data.frame(vsd.obj)) {
    as.matrix(vsd.obj)
  } else {
    stop("vsd.obj not recognized. Supply your VST object (vsd) or a genes x samples matrix.")
  }
  
  # 2) choose most variable genes for PCA
  rv <- matrixStats::rowVars(mat)
  ntop <- min(ntop, length(rv))
  top_idx <- order(rv, decreasing = TRUE)[seq_len(ntop)]
  
  # 3) build samples x genes matrix for prcomp (rows = samples, cols = genes)
  mat_top <- t(mat[top_idx, , drop = FALSE])
  
  # 4) run PCA
  pca <- stats::prcomp(mat_top, center = TRUE, scale. = FALSE)
  # rotation: columns = PCs, rows = variables (genes)
  
  # 5) prepare an annotation table keyed by versionless Ensembl ID
  ann <- annotation_table %>%
    dplyr::distinct(ensembl_gene_id, external_gene_name, gene_biotype, description) %>%
    dplyr::rename(ensembl_id = ensembl_gene_id)
  
  # 6) build a data.frame of loadings for all genes used in PCA
  load_df <- data.frame(
    gene_versioned = rownames(pca$rotation),
    stringsAsFactors = FALSE
  )
  # remove version if present
  load_df$ensembl_id <- sub("\\..*$", "", load_df$gene_versioned)
  
  # attach loadings for requested PCs
  for (pc in pcs) {
    pcname <- paste0("PC", pc)
    if (pc > ncol(pca$rotation)) {
      stop("Requested PC ", pc, " exceeds available PCs (", ncol(pca$rotation), ").")
    }
    load_df[[paste0("loading_", pcname)]] <- pca$rotation[, pc]
  }
  
  # 7) join annotation and add display name
  load_annot <- load_df %>%
    left_join(ann, by = "ensembl_id") %>%
    mutate(display_name = ifelse(!is.na(external_gene_name) & external_gene_name != "",
                                 external_gene_name,
                                 ensembl_id))
  
  # 8) for each PC, get top positive and negative genes
  out_list <- list(all = load_annot, pca_object = pca)
  for (pc in pcs) {
    colname <- paste0("loading_PC", pc)
    # order by loading
    pos_df <- load_annot %>% arrange(desc(.data[[colname]])) %>% head(n)
    neg_df <- load_annot %>% arrange(.data[[colname]]) %>% head(n)
    out_list[[paste0("PC", pc, "_positive")]] <- pos_df
    out_list[[paste0("PC", pc, "_negative")]] <- neg_df
  }
  
  return(out_list)
}

# --- Run the function for PCs 1 to 5  ---
pc_loadings <- get_PC_loadings_annotated(vsd, pcs = 1:5, n = 10, ntop = 500, annotation_table = annotation)

#  view the top positive genes for PC1
pc_loadings$PC1_positive %>% dplyr::select(display_name, ensembl_id, loading_PC1 = loading_PC1, gene_biotype, description) %>% head(20)

# Save CSVs for each PC side
for (pc in 1:5) {
  write.csv(pc_loadings[[paste0("PC", pc, "_positive")]],
            file = paste0("PC", pc, "_top_positive_loadings.csv"),
            row.names = FALSE)
  write.csv(pc_loadings[[paste0("PC", pc, "_negative")]],
            file = paste0("PC", pc, "_top_negative_loadings.csv"),
            row.names = FALSE)
}

# Save full annotated loadings table and the PCA object too
write.csv(pc_loadings$all, "all_annotated_pc_loadings_ntop500.csv", row.names = FALSE)
saveRDS(pc_loadings$pca_object, "pca_object_ntop500.rds")

message("Saved per-PC CSVs and combined tables. Done.")




#### PART 6: DIFFERENTIAL GENE EXPRESSION TESTING ####
# Running results function to get contrasts on full dds - not used for downstream analysis
res_SFC_vs_SF <- results(dds, contrast = c("condition", "SFC", "SF"))
res_SFE_vs_SF <- results(dds, contrast = c("condition", "SFE", "SF"))
res_SFC_vs_SFE <- results(dds, contrast = c("condition", "SFC", "SFE"))

# quick summaries
summary(res_SFC_vs_SF)
summary(res_SFE_vs_SF)
summary(res_SFC_vs_SFE)


#Extracting DE results: creating the generate_DE_results function
library(dplyr)
library(tibble)
library(stringr)

if (!requireNamespace("edgeR", quietly = TRUE)) {
  stop("Please install edgeR: BiocManager::install('edgeR')")
}


generate_DE_results <- function(dds,
                                comparisons,
                                padjcutoff = 0.05,
                                log2cutoff = 0.5,
                                min_cpm = 1,
                                min_samples_in_group = 2,
                                protein_coding_only = FALSE) {
  
  if (length(comparisons) != 2) stop("comparisons must be length 2, e.g. c('SFC','SF')")
  comp_a <- comparisons[1]
  comp_b <- comparisons[2]
  pref <- paste0(comp_a, "_vs_", comp_b)
  
  # 0) sample info for groups (use only samples present in dds)
  colinfo <- as.data.frame(colData(dds))
  if (!("condition" %in% colnames(colinfo))) stop("colData(dds) must contain a 'condition' column")
  
  # sample names in this dds
  all_samples <- rownames(colinfo)
  samples_a <- all_samples[colinfo$condition == comp_a]
  samples_b <- all_samples[colinfo$condition == comp_b]
  if (length(samples_a) == 0 || length(samples_b) == 0) {
    stop("Could not find samples for one of the conditions in this dds: ", comp_a, " or ", comp_b)
  }
  
  # 1) group-aware CPM summary + expressed flag (computed on the same filtered counts used to build dds)
  raw_counts <- counts(dds, normalized = FALSE)
  # edgeR::cpm expects genes x samples matrix; this matches raw_counts
  cpm_mat <- edgeR::cpm(raw_counts, log = FALSE)
  
  expressed_a <- rowSums(cpm_mat[, samples_a, drop = FALSE] >= min_cpm) >= min_samples_in_group
  expressed_b <- rowSums(cpm_mat[, samples_b, drop = FALSE] >= min_cpm) >= min_samples_in_group
  expressed_in_either <- expressed_a | expressed_b
  
  avg_cpm_a <- rowMeans(cpm_mat[, samples_a, drop = FALSE])
  avg_cpm_b <- rowMeans(cpm_mat[, samples_b, drop = FALSE])
  
  cpm_df <- tibble::tibble(
    ensembl_id_versioned = rownames(raw_counts),
    ensembl_id = sub("\\..*$", "", ensembl_id_versioned),
    avg_cpm_groupA = avg_cpm_a,
    avg_cpm_groupB = avg_cpm_b,
    expressed_in_either = expressed_in_either
  ) %>%
    dplyr::distinct(ensembl_id_versioned, .keep_all = TRUE)
  
  # 2) get DESeq2 results (uses the design in dds)
  res <- results(dds, contrast = c("condition", comp_a, comp_b))
  res_df <- as.data.frame(res) %>%
    tibble::rownames_to_column("ensembl_id_versioned") %>%
    dplyr::mutate(ensembl_id = sub("\\..*$", "", ensembl_id_versioned))
  
  # 3) attach annotation (prefer annotated_norm if present, else annotation)
  if (exists("annotated_norm")) {
    my_annotation <- annotated_norm %>%
      dplyr::select(ensembl_id_simple, external_gene_name, gene_biotype, description) %>%
      dplyr::distinct() %>%
      dplyr::rename(ensembl_id = ensembl_id_simple)
    res_annot <- res_df %>% dplyr::left_join(my_annotation, by = "ensembl_id")
  } else if (exists("annotation")) {
    my_annotation <- annotation %>%
      dplyr::select(ensembl_gene_id, external_gene_name, gene_biotype, description) %>%
      dplyr::distinct() %>%
      dplyr::rename(ensembl_id = ensembl_gene_id)
    res_annot <- res_df %>% dplyr::left_join(my_annotation, by = "ensembl_id")
  } else {
    res_annot <- res_df
    warning("No annotation object found (annotated_norm or annotation). Results will lack gene names.")
  }
  
  # 4) attach CPM info
  res_annot <- res_annot %>% dplyr::left_join(cpm_df, by = c("ensembl_id_versioned", "ensembl_id"))
  
  # 5) combine with DESeq2 normalized counts (for reporting) 
  normalized_counts <- counts(dds, normalized = TRUE)
  norm_df <- as.data.frame(normalized_counts) %>% tibble::rownames_to_column("ensembl_id_versioned")
  
  # ensure we pick exactly the samples in dds (columns in normalized_counts)
  sample_cols_present <- intersect(colnames(norm_df), c("ensembl_id_versioned", all_samples))
  norm_sub <- norm_df %>% dplyr::select(ensembl_id_versioned, dplyr::all_of(setdiff(colnames(normalized_counts), NULL)))
  # safer subset of only the columns we need (samples_a + samples_b)
  norm_sub <- norm_df %>% dplyr::select(ensembl_id_versioned, dplyr::all_of(c(samples_a, samples_b)))
  
  combined_data <- res_annot %>% dplyr::left_join(norm_sub, by = "ensembl_id_versioned")
  
  # 6) ranked lists for GSEA
  res_for_ranking <- combined_data
  
  if (protein_coding_only) {
    if ("gene_biotype" %in% colnames(res_for_ranking)) {
      res_for_ranking <- res_for_ranking %>% dplyr::filter(gene_biotype == "protein_coding")
    } else {
      warning("protein_coding_only = TRUE but 'gene_biotype' not found in annotation. Continuing without filtering.")
    }
  }
  
  res_for_ranking <- res_for_ranking %>%
    dplyr::mutate(Gene.name = dplyr::if_else(!is.na(external_gene_name) & external_gene_name != "",
                                             external_gene_name,
                                             ensembl_id)) 
  
  # 6a) Rank by Wald stat 
  rank_stat <- res_for_ranking %>%
    dplyr::filter(!is.na(stat)) %>%
    dplyr::group_by(Gene.name) %>%
    dplyr::summarise(score = mean(stat, na.rm = TRUE), .groups = "drop") %>%
    dplyr::arrange(desc(score))
  
  write.table(rank_stat, file = paste0(pref, "_rank_stat.rnk"),
              sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)
  
  # 6b) Rank by log2FoldChange
  rank_lfc <- res_for_ranking %>%
    dplyr::filter(!is.na(log2FoldChange)) %>%
    dplyr::group_by(Gene.name) %>%
    dplyr::summarise(score = mean(log2FoldChange, na.rm = TRUE), .groups = "drop") %>%
    dplyr::arrange(desc(score))
  
  write.table(rank_lfc, file = paste0(pref, "_rank_log2fc.rnk"),
              sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)
  
  # 7) filtered gene lists (using padj and group-aware expression)
  res_sorted <- res_annot %>% dplyr::arrange(desc(log2FoldChange))
  
  de_genes_padj <- res_sorted %>% dplyr::filter(!is.na(padj) & padj < padjcutoff)
  de_genes_log2f <- res_sorted %>% dplyr::filter(!is.na(padj) & padj < padjcutoff & abs(log2FoldChange) > log2cutoff)
  de_genes_expressed <- res_sorted %>% dplyr::filter(!is.na(padj) & padj < padjcutoff & expressed_in_either)
  
  # 8) write outputs
  write.csv(de_genes_padj, file = paste0(pref, "_padj_cutoff.csv"), row.names = FALSE)
  write.csv(de_genes_log2f, file = paste0(pref, "_log2f_cutoff.csv"), row.names = FALSE)
  write.csv(de_genes_expressed, file = paste0(pref, "_expressed_padj_cutoff.csv"), row.names = FALSE)
  write.csv(combined_data, file = paste0(pref, "_allgenes.csv"), row.names = FALSE)
  
  # 9) console summary
  writeLines(paste0(
    "For the comparison: ", pref, "\n",
    "Total genes in allgenes table: ", nrow(combined_data), "\n",
    nrow(de_genes_padj), " genes with padj < ", padjcutoff, "\n",
    nrow(de_genes_log2f), " genes with padj < ", padjcutoff, " and |log2FC| > ", log2cutoff, "\n",
    nrow(de_genes_expressed), " genes with padj < ", padjcutoff, " and expressed (CPM>=", min_cpm,
    " in >=", min_samples_in_group, " samples in either group)\n",
    "Rank files written: ", pref, "_rank_stat.rnk (recommended), ", pref, "_rank_log2fc.rnk (alternative)\n"
  ))
  
  gene_count <- tibble::tibble(
    cutoff_parameter = c("padj", "log2fc", "expressed_filter"),
    cutoff_value = c(padjcutoff, log2cutoff, paste0("CPM>=", min_cpm, " in >=", min_samples_in_group, " samples")),
    signif_genes = c(nrow(de_genes_padj), nrow(de_genes_log2f), nrow(de_genes_expressed))
  )
  invisible(gene_count)
}


## Running the function for each comparison ##
# run SFC vs SF
generate_DE_results(
  dds,
  c("SFC","SF"),
  padjcutoff = 0.05,
  log2cutoff = 0.5,
  min_cpm = 1,
  min_samples_in_group = 2
)

# run SFE vs SF
generate_DE_results(
  dds,
  c("SFE","SF"),
  padjcutoff = 0.05,
  log2cutoff = 0.5,
  min_cpm = 1,
  min_samples_in_group = 2
)

# run SFC vs SFE
generate_DE_results(
  dds,
  c("SFC","SFE"),
  padjcutoff = 0.05,
  log2cutoff = 0.5,
  min_cpm = 1,
  min_samples_in_group = 2
)

# sanity check for one output
res_all <- read.csv("SFC_vs_SF_allgenes.csv", stringsAsFactors = FALSE)
head(res_all)
str(res_all)



library(tidyr)
BiocManager::install("fgsea"); install.packages("msigdbr")
library(fgsea)
library(msigdbr)

## 1. Volcano Plots ##
# Helper to guarantee a gene-name column
ensure_Gene_name <- function(df) {
  if ("Gene.name" %in% colnames(df)) return(df)
  if ("external_gene_name" %in% colnames(df)) {
    df$Gene.name <- df$external_gene_name
  } else if ("ensembl_id_versioned" %in% colnames(df)) {
    df$Gene.name <- sub("\\..*$", "", df$ensembl_id_versioned)
  } else if ("ensembl_id" %in% colnames(df)) {
    df$Gene.name <- df$ensembl_id
  } else {
    df$Gene.name <- NA
  }
  df
}

plot_volcano <- function(df,
                         padj_cutoff = 0.05,
                         log2_cutoff = 0.5,
                         nlabel = 10,
                         title = "", 
                         save_width = 10,
                         save_height = 6) {
  
  library(dplyr)
  library(ggplot2)
  library(ggrepel)
  
  df <- ensure_Gene_name(df)
  
  # Remove rows that cannot be plotted
  df <- df %>% 
    filter(!is.na(log2FoldChange), !is.na(padj))
  
  # Define significance categories
  df <- df %>%
    mutate(
      pass_fdr = padj < padj_cutoff,
      pass_lfc = abs(log2FoldChange) >= log2_cutoff,
      category = case_when(
        pass_fdr & pass_lfc ~ "FDR + LFC",
        pass_fdr & !pass_lfc ~ "FDR only",
        !pass_fdr & pass_lfc ~ "LFC only",
        TRUE ~ "Not significant"
      )
    )
  
  # Pick genes to label (top FDR+LFC)
  label_genes <- df %>%
    filter(category == "FDR + LFC") %>%
    arrange(padj) %>%
    head(nlabel)
  
  ggplot(df, aes(x = log2FoldChange, y = -log10(padj))) +
    geom_point(aes(color = category), alpha = 0.7, size = 1.6) +
    scale_color_manual(values = c(
      "FDR + LFC" = "red",
      "FDR only" = "blue",
      "LFC only" = "green3",
      "Not significant" = "grey70"
    )) +
    geom_vline(xintercept = c(-log2_cutoff, log2_cutoff),
               linetype = "dashed", color = "black") +
    geom_hline(yintercept = -log10(padj_cutoff),
               linetype = "dashed", color = "black") +
    geom_text_repel(data = label_genes,
                    aes(label = Gene.name),
                    size = 3,
                    max.overlaps = 20) +
    labs(
      x = "Log2 fold change",
      y = "-Log10 adjusted p-value",
      color = "Significance"
    ) +
    ggtitle(title) +
    theme_minimal() +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold")
    )
}


# ---- Plot the three volcanoes using the fixed function ----
res_sfc_vs_sf_1 <- read.csv("SFC_vs_SF_allgenes.csv", stringsAsFactors = FALSE)
res_sfe_vs_sf_1 <- read.csv("SFE_vs_SF_allgenes.csv", stringsAsFactors = FALSE)
res_sfc_vs_sfe_1 <- read.csv("SFC_vs_SFE_allgenes.csv", stringsAsFactors = FALSE)

plot_volcano(res_sfc_vs_sf_1, title = "SFC vs SF")
plot_volcano(res_sfe_vs_sf_1, title = "SFE vs SF")
plot_volcano(res_sfc_vs_sfe_1, title = "SFC vs SFE")


## 2. Differentially expressed genes graphs

library(dplyr)
library(pheatmap)
library(RColorBrewer)

DE_gene_heatmap <- function(res,
                            padj_cutoff = 0.05,
                            ngenes = 30,
                            scale_rows = TRUE,
                            show_colnames = TRUE,
                            title = "Differentially expressed genes") {
  
  # 1) Identify sample columns automatically
  # (sample columns start with condition names like SF, SFC, SFE)
  sample_cols <- grep("^(SF|SFC|SFE)", colnames(res), value = TRUE)
  
  if (length(sample_cols) == 0) {
    stop("No sample columns found. Check column names in your *_allgenes.csv file.")
  }
  
  # 2) Filter significant genes and order by log2FC
  sig_genes <- res %>%
    filter(!is.na(padj), padj < padj_cutoff) %>%
    arrange(desc(log2FoldChange)) %>%
    head(ngenes)
  
  if (nrow(sig_genes) == 0) {
    stop("No genes pass the padj cutoff.")
  }
  
  # 3) Extract expression matrix
  heatmap_mat <- as.matrix(sig_genes[, sample_cols])
  
  # 4) Set gene names as rownames
  # prefer external symbol; fallback to Gene.name or ensembl_id
  gene_names <- if ("external_gene_name" %in% colnames(sig_genes)) {
    sig_genes$external_gene_name
  } else if ("Gene.name" %in% colnames(sig_genes)) {
    sig_genes$Gene.name
  } else if ("ensembl_id" %in% colnames(sig_genes)) {
    sig_genes$ensembl_id
  } else if ("ensembl_id_versioned" %in% colnames(sig_genes)) {
    sub("\\..*$","", sig_genes$ensembl_id_versioned)
  } else {
    rep(NA_character_, nrow(sig_genes))
  }
  
  # fallback: if empty/NA, replace with versionless ensembl id from any available column
  ensembl_fallback <- NULL
  if ("ensembl_id" %in% colnames(sig_genes)) ensembl_fallback <- sig_genes$ensembl_id
  else if ("ensembl_id_versioned" %in% colnames(sig_genes)) ensembl_fallback <- sub("\\..*$","", sig_genes$ensembl_id_versioned)
  
  if (!is.null(ensembl_fallback)) {
    missing_idx <- which(is.na(gene_names) | gene_names == "")
    if (length(missing_idx) > 0) {
      gene_names[missing_idx] <- ensembl_fallback[missing_idx]
    }
  }
  
  # Replace any remaining NA or "" with a safe placeholder (should be none)
  gene_names[is.na(gene_names) | gene_names == ""] <- paste0("unknown_gene_", seq_len(sum(is.na(gene_names) | gene_names == "")))
  
  # Clean names: remove newlines/tabs/control chars and trim
  gene_names <- stringr::str_replace_all(gene_names, "[\\r\\n\\t]", " ")
  gene_names <- stringr::str_trim(gene_names)
  
  # Make unique using "_" as separator to avoid weird dot-only names like ".1"
  gene_names_unique <- make.unique(gene_names, sep = "_")
  
  # If any names are only punctuation after cleaning, replace with ensembl_fallback
  bad_idx <- grep("^[_\\.]+$", gene_names_unique)
  if (length(bad_idx) > 0 && !is.null(ensembl_fallback)) {
    gene_names_unique[bad_idx] <- ensembl_fallback[bad_idx]
  }
  
  # Final safeguard: ensure uniqueness again
  gene_names_unique <- make.unique(gene_names_unique, sep = "_")
  
  # Set rownames
  rownames(heatmap_mat) <- gene_names_unique
  
  # Diagnostic printing / saving mapping for inspection (only if issues found)
  dup_original <- gene_names[duplicated(gene_names) | duplicated(gene_names, fromLast = TRUE)]
  if (length(dup_original) > 0) {
    message("Note: duplicate gene names detected among top DE genes — make.unique suffixes applied.")
    print(table(dup_original))
  }
  
  odd_count <- sum(grepl("^[_\\.]+$", gene_names_unique))
  if (odd_count > 0) message("Found ", odd_count, " names that are punctuation-only after cleaning; they were replaced by Ensembl fallback.")
  
  # Save mapping for manual checking
  mapping_df <- data.frame(
    ensembl_id_versioned = if ("ensembl_id_versioned" %in% colnames(sig_genes)) sig_genes$ensembl_id_versioned else NA,
    ensembl_id = if ("ensembl_id" %in% colnames(sig_genes)) sig_genes$ensembl_id else NA,
    external_gene_name = if ("external_gene_name" %in% colnames(sig_genes)) sig_genes$external_gene_name else NA,
    final_label = gene_names_unique,
    stringsAsFactors = FALSE
  )
  write.csv(mapping_df, file = "heatmap_top_genes_label_mapping.csv", row.names = FALSE)
  
  # 5) Colour palette 
  ramp <- colorRampPalette(rev(brewer.pal(11, "RdBu")))(256)
  
  # 6) column annotation (condition)
  col_annotation <- data.frame(
    condition = gsub("[0-9]+", "", sample_cols)
  )
  rownames(col_annotation) <- sample_cols
  
  # 7) Plot heatmap
  pheatmap::pheatmap(
    heatmap_mat,
    color = ramp,
    scale = ifelse(scale_rows, "row", "none"),
    annotation_col = col_annotation,
    show_colnames = show_colnames,
    fontsize_col = 10,
    fontsize_row = max(6, 200 / ngenes),
    border_color = NA,
    main = title
  )
}

# running the functions
res_sfc_vs_sf_1 <- read.csv("SFC_vs_SF_allgenes.csv", stringsAsFactors = FALSE)
res_sfe_vs_sf_1 <- read.csv("SFE_vs_SF_allgenes.csv", stringsAsFactors = FALSE)
res_sfc_vs_sfe_1 <- read.csv("SFC_vs_SFE_allgenes.csv", stringsAsFactors = FALSE)


DE_gene_heatmap(res_sfc_vs_sf_1, 0.05, 30, title = "Top DE genes: SFC vs SF")
DE_gene_heatmap(res_sfe_vs_sf_1, 0.05, 30, title = "Top DE genes: SFE vs SF")
DE_gene_heatmap(res_sfc_vs_sfe_1, 0.05, 30, title = "Top DE genes: SFC vs SFE")


## 3. Venn diagrams ##
library(dplyr)
library(readr)

padj_cutoff <- 0.05
lfc_cutoff  <- 1

read_res <- function(prefix) {
  f_padj <- paste0(prefix, "_padj_cutoff.csv")
  f_all  <- paste0(prefix, "_allgenes.csv")
  
  if (file.exists(f_padj)) {
    df <- read_csv(f_padj, show_col_types = FALSE)
    message("Using: ", f_padj)
  } else if (file.exists(f_all)) {
    df <- read_csv(f_all, show_col_types = FALSE)
    message("Using: ", f_all)
  } else {
    stop("Missing both: ", f_padj, " and ", f_all)
  }
  
  df <- as.data.frame(df)
  
  # choose gene id column (prefer Ensembl IDs to avoid symbol collisions)
  if ("ensembl_id" %in% names(df)) idcol <- "ensembl_id"
  else if ("ensembl_id_versioned" %in% names(df)) idcol <- "ensembl_id_versioned"
  else if ("external_gene_name" %in% names(df)) idcol <- "external_gene_name"
  else if ("Gene.name" %in% names(df)) idcol <- "Gene.name"
  else stop(prefix, ": no recognized gene id column")
  
  out <- df %>%
    transmute(
      Gene = as.character(.data[[idcol]]),
      log2FoldChange = if ("log2FoldChange" %in% names(df)) as.numeric(log2FoldChange) else NA_real_,
      padj = if ("padj" %in% names(df)) as.numeric(padj) else NA_real_
    )
  
  # de-version Ensembl IDs if needed
  out$Gene <- sub("\\..*$", "", out$Gene)
  out$Gene <- trimws(out$Gene)
  
  out %>%
    filter(!is.na(Gene), Gene != "") %>%
    group_by(Gene) %>%
    summarise(
      padj = suppressWarnings(min(padj, na.rm = TRUE)),
      log2FoldChange = log2FoldChange[which.min(replace(padj, is.na(padj), Inf))][1],
      .groups = "drop"
    )
}

is_sig <- function(p, lfc, padj_cutoff, lfc_cutoff) {
  !is.na(p) & p < padj_cutoff & !is.na(lfc) & abs(lfc) >= lfc_cutoff
}

m1 <- read_res("SFC_vs_SF")   # lfc >0 => SFC higher; lfc <0 => SF higher
m2 <- read_res("SFE_vs_SF")   # lfc >0 => SFE higher; lfc <0 => SF higher
m3 <- read_res("SFC_vs_SFE")  # lfc >0 => SFC higher; lfc <0 => SFE higher

genes_all <- sort(unique(c(m1$Gene, m2$Gene, m3$Gene)))

tbl <- tibble(Gene = genes_all) %>%
  left_join(m1, by="Gene", suffix=c("", "_m1")) %>%
  rename(lfc_m1 = log2FoldChange, padj_m1 = padj) %>%
  left_join(m2, by="Gene") %>%
  rename(lfc_m2 = log2FoldChange, padj_m2 = padj) %>%
  left_join(m3, by="Gene") %>%
  rename(lfc_m3 = log2FoldChange, padj_m3 = padj)

sf_gt_sfc  <- with(tbl, is_sig(padj_m1, lfc_m1, padj_cutoff, lfc_cutoff) & lfc_m1 < 0)
sfc_gt_sf  <- with(tbl, is_sig(padj_m1, lfc_m1, padj_cutoff, lfc_cutoff) & lfc_m1 > 0)

sf_gt_sfe  <- with(tbl, is_sig(padj_m2, lfc_m2, padj_cutoff, lfc_cutoff) & lfc_m2 < 0)
sfe_gt_sf  <- with(tbl, is_sig(padj_m2, lfc_m2, padj_cutoff, lfc_cutoff) & lfc_m2 > 0)

sfc_gt_sfe <- with(tbl, is_sig(padj_m3, lfc_m3, padj_cutoff, lfc_cutoff) & lfc_m3 > 0)
sfe_gt_sfc <- with(tbl, is_sig(padj_m3, lfc_m3, padj_cutoff, lfc_cutoff) & lfc_m3 < 0)

# “belongs to SF circle” = SF differs vs BOTH other conditions in same direction
in_SF  <- (sf_gt_sfc & sf_gt_sfe) | (sfc_gt_sf & sfe_gt_sf)
in_SFC <- (sfc_gt_sf & sfc_gt_sfe) | (sf_gt_sfc & sfe_gt_sfc)
in_SFE <- (sfe_gt_sf & sfe_gt_sfc) | (sf_gt_sfe & sfc_gt_sfe)

set_SF  <- tbl$Gene[in_SF]
set_SFC <- tbl$Gene[in_SFC]
set_SFE <- tbl$Gene[in_SFE]

regions <- list(
  SF_only        = setdiff(set_SF,  union(set_SFC, set_SFE)),
  SFC_only       = setdiff(set_SFC, union(set_SF,  set_SFE)),
  SFE_only       = setdiff(set_SFE, union(set_SF,  set_SFC)),
  SF_SFE_overlap = setdiff(intersect(set_SF,  set_SFE), set_SFC),
  SF_SFC_overlap = setdiff(intersect(set_SF,  set_SFC), set_SFE),
  SFE_SFC_overlap= setdiff(intersect(set_SFE, set_SFC), set_SF),
  All3           = Reduce(intersect, list(set_SF, set_SFC, set_SFE))
)

all3_contrasts <- tbl$Gene[
  is_sig(tbl$padj_m1, tbl$lfc_m1, padj_cutoff, lfc_cutoff) &
    is_sig(tbl$padj_m2, tbl$lfc_m2, padj_cutoff, lfc_cutoff) &
    is_sig(tbl$padj_m3, tbl$lfc_m3, padj_cutoff, lfc_cutoff)
]

membership_df <- tibble(
  Gene = tbl$Gene,
  in_SF  = in_SF,
  in_SFC = in_SFC,
  in_SFE = in_SFE,
  region = case_when(
    tbl$Gene %in% regions$SF_only         ~ "SF_only",
    tbl$Gene %in% regions$SFC_only        ~ "SFC_only",
    tbl$Gene %in% regions$SFE_only        ~ "SFE_only",
    tbl$Gene %in% regions$SF_SFE_overlap  ~ "SF_SFE_overlap",
    tbl$Gene %in% regions$SF_SFC_overlap  ~ "SF_SFC_overlap",
    tbl$Gene %in% regions$SFE_SFC_overlap ~ "SFE_SFC_overlap",
    tbl$Gene %in% regions$All3            ~ "All3",
    TRUE ~ "none"
  ),
  lfc_SFC_vs_SF  = tbl$lfc_m1,
  lfc_SFE_vs_SF  = tbl$lfc_m2,
  lfc_SFC_vs_SFE = tbl$lfc_m3
)

write_csv(membership_df, "condition_membership_regions.csv")

for (nm in names(regions)) {
  writeLines(regions[[nm]], paste0("genes_", nm, ".txt"))
}

writeLines(all3_contrasts, "genes_DE_in_all_3_contrasts.txt")

counts <- sapply(regions, length)
print(counts)

library(ggvenn)

venn_input <- list(
  SF  = set_SF,
  SFC = set_SFC,
  SFE = set_SFE
)


pdf("Venn_condition_centric.pdf", width = 9.333333, height = 6.666667)
ggvenn(
  venn_input,
  fill_color = c("#1b9e77", "#d35f8dff", "#7570b3ff"),
  stroke_size = 0.6,
  set_name_size = 6,
  text_size = 8,
  show_percentage = FALSE
)
dev.off()

## 3.1 Behavioural changes of genes in various conditions 
library(dplyr)
library(readr)
library(ggplot2)

padj_cutoff <- 0.05
lfc_cutoff  <- 1

read_contrast <- function(prefix) {
  f_padj <- paste0(prefix, "_padj_cutoff.csv")
  f_all  <- paste0(prefix, "_allgenes.csv")
  
  if (file.exists(f_padj)) {
    message("Using: ", f_padj)
    df <- read_csv(f_padj, show_col_types = FALSE)
  } else if (file.exists(f_all)) {
    message("Using: ", f_all)
    df <- read_csv(f_all, show_col_types = FALSE)
  } else {
    stop("Missing both: ", f_padj, " and ", f_all)
  }
  
  df <- as.data.frame(df)
  
  if ("ensembl_id" %in% names(df)) idcol <- "ensembl_id"
  else if ("ensembl_id_versioned" %in% names(df)) idcol <- "ensembl_id_versioned"
  else if ("external_gene_name" %in% names(df)) idcol <- "external_gene_name"
  else if ("Gene.name" %in% names(df)) idcol <- "Gene.name"
  else stop(prefix, ": No recognized gene id column")
  
  out <- df %>%
    transmute(
      Gene = as.character(.data[[idcol]]),
      log2FoldChange = if ("log2FoldChange" %in% names(df)) as.numeric(log2FoldChange) else NA_real_,
      padj = if ("padj" %in% names(df)) as.numeric(padj) else NA_real_
    )
  
  out$Gene <- sub("\\..*$", "", out$Gene)
  out$Gene <- trimws(out$Gene)
  
  out %>%
    filter(!is.na(Gene), Gene != "") %>%
    group_by(Gene) %>%
    summarise(
      padj = suppressWarnings(min(padj, na.rm = TRUE)),
      log2FoldChange = log2FoldChange[which.min(replace(padj, is.na(padj), Inf))][1],
      .groups = "drop"
    )
}

filter_DE <- function(df, padj_cutoff, lfc_cutoff) {
  df %>%
    filter(!is.na(padj), padj < padj_cutoff,
           !is.na(log2FoldChange), abs(log2FoldChange) >= lfc_cutoff)
}

m1 <- read_contrast("SFC_vs_SF")    # + => SFC higher, - => SF higher
m2 <- read_contrast("SFE_vs_SF")    # + => SFE higher, - => SF higher
m3 <- read_contrast("SFC_vs_SFE")   # + => SFC higher, - => SFE higher

m1_de <- filter_DE(m1, padj_cutoff, lfc_cutoff)
m2_de <- filter_DE(m2, padj_cutoff, lfc_cutoff)
m3_de <- filter_DE(m3, padj_cutoff, lfc_cutoff)

genes_all <- sort(unique(c(m1_de$Gene, m2_de$Gene, m3_de$Gene)))

tbl <- tibble(Gene = genes_all) %>%
  left_join(m1_de, by = "Gene") %>% rename(lfc_m1 = log2FoldChange, padj_m1 = padj) %>%
  left_join(m2_de, by = "Gene") %>% rename(lfc_m2 = log2FoldChange, padj_m2 = padj) %>%
  left_join(m3_de, by = "Gene") %>% rename(lfc_m3 = log2FoldChange, padj_m3 = padj)

# create direction flags inside tbl (per-row) rather than as external vectors
tbl <- tbl %>%
  mutate(
    # comparisons (TRUE when that contrast has a valid LFC and meets sign)
    SF_gt_SFC  = !is.na(lfc_m1) & (lfc_m1 < 0),
    SFC_gt_SF  = !is.na(lfc_m1) & (lfc_m1 > 0),
    SF_gt_SFE  = !is.na(lfc_m2) & (lfc_m2 < 0),
    SFE_gt_SF  = !is.na(lfc_m2) & (lfc_m2 > 0),
    SFC_gt_SFE = !is.na(lfc_m3) & (lfc_m3 > 0),
    SFE_gt_SFC = !is.na(lfc_m3) & (lfc_m3 < 0)
  )

# Now define UP/DOWN membership per treatment *as columns* 
tbl <- tbl %>%
  mutate(
    UP_SF    = SF_gt_SFC  & SF_gt_SFE,
    DOWN_SF  = SFC_gt_SF  & SFE_gt_SF,
    UP_SFC   = SFC_gt_SF  & SFC_gt_SFE,
    DOWN_SFC = SF_gt_SFC  & SFE_gt_SFC,
    UP_SFE   = SFE_gt_SF  & SFE_gt_SFC,
    DOWN_SFE = SF_gt_SFE  & SFC_gt_SFE
  )

# Build the named lists (same outputs as before) from tbl columns
cats <- list(
  up_SF_down_SFC_or_SFE  = tbl$Gene[ tbl$UP_SF  & (tbl$DOWN_SFC | tbl$DOWN_SFE) ],
  up_SFC_down_SF_or_SFE  = tbl$Gene[ tbl$UP_SFC & (tbl$DOWN_SF  | tbl$DOWN_SFE) ],
  up_SFE_down_SF_or_SFC  = tbl$Gene[ tbl$UP_SFE & (tbl$DOWN_SF  | tbl$DOWN_SFC) ],
  down_SF_up_SFC_or_SFE  = tbl$Gene[ tbl$DOWN_SF & (tbl$UP_SFC  | tbl$UP_SFE) ],
  down_SFC_up_SF_or_SFE  = tbl$Gene[ tbl$DOWN_SFC & (tbl$UP_SF  | tbl$UP_SFE) ],
  down_SFE_up_SF_or_SFC  = tbl$Gene[ tbl$DOWN_SFE & (tbl$UP_SF  | tbl$UP_SFC) ]
)

cats_pairs <- list(
  up_SF_down_SFC  = tbl$Gene[ tbl$UP_SF  & tbl$DOWN_SFC],
  up_SF_down_SFE  = tbl$Gene[ tbl$UP_SF  & tbl$DOWN_SFE],
  up_SFC_down_SF  = tbl$Gene[ tbl$UP_SFC & tbl$DOWN_SF],
  up_SFC_down_SFE = tbl$Gene[ tbl$UP_SFC & tbl$DOWN_SFE],
  up_SFE_down_SF  = tbl$Gene[ tbl$UP_SFE & tbl$DOWN_SF],
  up_SFE_down_SFC = tbl$Gene[ tbl$UP_SFE & tbl$DOWN_SFC]
)

# write behavior flags table
behaviour_df <- tbl %>%
  dplyr::select(Gene, UP_SF, DOWN_SF, UP_SFC, DOWN_SFC, UP_SFE, DOWN_SFE)

write_csv(behaviour_df, "behaviour_flags_strict_from_DE_lists.csv")

# write lists
dir.create("behaviour_gene_lists", showWarnings = FALSE)
for (nm in names(cats)) {
  writeLines(cats[[nm]], file.path("behaviour_gene_lists", paste0(nm, ".txt")))
}
for (nm in names(cats_pairs)) {
  writeLines(cats_pairs[[nm]], file.path("behaviour_gene_lists", paste0(nm, ".txt")))
}

counts <- sort(sapply(cats, length), decreasing = TRUE)
print(counts)

message("Wrote: behaviour_flags_strict_from_DE_lists.csv and behaviour_gene_lists/*.txt")

# barplot counts (unchanged)
count_df <- tibble(category = names(cats), n = as.integer(sapply(cats, length)))
p_counts <- ggplot(count_df, aes(x = reorder(category, n), y = n)) +
  geom_col() +
  coord_flip() +
  labs(title = "Behaviour-changing DE genes (strict extremes)",
       x = NULL, y = "Gene count")

ggsave("behaviour_change_category_counts.pdf", p_counts, width = 9, height = 5, units = "in")

# scatter: keep only rows that have both lfc_m1 and lfc_m2
scatter_df <- tbl %>%
  filter(!is.na(lfc_m1), !is.na(lfc_m2)) %>%
  mutate(flag_any_change = UP_SF | DOWN_SF | UP_SFC | DOWN_SFC | UP_SFE | DOWN_SFE)

p_scatter <- ggplot(scatter_df, aes(x = lfc_m1, y = lfc_m2)) +
  geom_hline(yintercept = 0) +
  geom_vline(xintercept = 0) +
  geom_point(aes(alpha = flag_any_change)) +
  labs(title = "log2FC direction across contrasts (SFC_vs_SF vs SFE_vs_SF)",
       x = "log2FC (SFC vs SF)",
       y = "log2FC (SFE vs SF)")

ggsave("behaviour_scatter_m1_vs_m2.pdf", p_scatter, width = 6.5, height = 6, units = "in")





#### PART 7: INVESTIGATING SFC2148 CLUSTERING AWAY FROM OTHER SFC SAMPLES ####  
## 1A. library sizes (raw counts)
libs <- colSums(counts(dds, normalized = FALSE))
print(libs)
barplot(libs, las=2, main="Library sizes (raw counts)", ylab="Total counts")

## 1B. normalized library size (DESeq2 sizeFactors)
sf <- sizeFactors(dds)
if (!is.null(sf)) {
  print(sf)
  barplot(sf, las=2, main="DESeq2 size factors", ylab="sizeFactor")
}

## 1C. per-sample number of detected genes (CPM>=1)
library(edgeR)
cpm_mat <- edgeR::cpm(counts(dds, normalized = FALSE), log = FALSE)
detected <- colSums(cpm_mat >= 1)
print(detected)
barplot(detected, las=2, main="Number of genes with CPM>=1 per sample", ylab="n genes")

#-----
## 2. Top genes by sample: fraction of library from top 10 genes
raw <- counts(dds, normalized = FALSE)
topN_frac <- function(sample_col, N = 10) {
  samp_counts <- raw[, sample_col]
  topN <- sort(samp_counts, decreasing = TRUE)[1:N]
  sum(topN) / sum(samp_counts)
}
samples <- colnames(raw)
top10_frac <- sapply(samples, topN_frac, N = 10)
print(top10_frac)
barplot(top10_frac, las=2, main="Fraction of total counts from top 10 genes", ylab="fraction (0-1)")

## Inspect which genes are top in SFC2148
samp <- "SFC2148"
top_genes_samp <- sort(raw[, samp], decreasing = TRUE)[1:30]
head(data.frame(
  gene = names(top_genes_samp),
  count = as.numeric(top_genes_samp)
), 30)

## map annotations for readability
if (exists("annotated_norm")) {
  top_df <- data.frame(ensembl_versioned = names(top_genes_samp), count = as.numeric(top_genes_samp))
  top_df$ensembl <- sub("\\..*$", "", top_df$ensembl_versioned)
  top_df <- top_df %>% left_join(annotated_norm %>% dplyr::select(ensembl_id_simple, external_gene_name) %>% distinct(), by = c("ensembl"="ensembl_id_simple"))
  print(top_df)
}
write.csv(top_df, file = "SFC2148_top_genes_raw_counts.csv", row.names = FALSE)

## 4A. compute PCA from top variable genes (reproducible)
library(matrixStats)
mat <- assay(vsd)    # genes x samples
rv <- matrixStats::rowVars(mat)
ntop <- min(500, length(rv))
top_idx <- order(rv, decreasing = TRUE)[1:ntop]
mat_top <- t(mat[top_idx, , drop = FALSE])  # samples x genes
pca <- prcomp(mat_top, center = TRUE, scale. = FALSE)
scores <- pca$x    # samples x PCs

## 4B. show which PCs have SFC2148 as an outlier (zscore)
sname <- "SFC2148"
if (!sname %in% rownames(scores)) stop("Sample name not found in PCA scores: ", sname)
z_scores <- scale(scores)    # per-PC zscores across samples
outlier_pcs <- which(abs(z_scores[sname, ]) > 2)  # 2 SD threshold
print("PCs where SFC2148 >2 SD from mean:")
print(outlier_pcs)
print(round(scores[sname, outlier_pcs],3))


#### PART 8: GENE SET ENRICHMENT ANALYSIS ####
# GSEA + dotplots + Venns 
library(msigdbr)
library(fgsea)
library(dplyr)
library(ggplot2)
library(tibble)
library(stringr)
library(ggVennDiagram)

# -------------------------
# Helper: rank list reader
# -------------------------
prepare_ranked_list <- function(rnk_file, id_col = 1, score_col = 2, strip_ensembl_version = TRUE) {
  if (!file.exists(rnk_file)) stop("Rank file not found: ", rnk_file)
  df <- read.table(rnk_file, header = FALSE, sep = "\t",
                   stringsAsFactors = FALSE, quote = "", comment.char = "")
  colnames(df)[c(id_col, score_col)] <- c("Gene.name", "score")
  # remove accidental header row if present
  df <- df[!(df$Gene.name == "Gene.name" & df$score == "score"), ]
  df$Gene.name <- trimws(as.character(df$Gene.name))
  if (strip_ensembl_version) df$Gene.name <- sub("\\..*$", "", df$Gene.name) # remove .1 etc
  df$score <- as.numeric(as.character(df$score))
  df <- df[!is.na(df$Gene.name) & !is.na(df$score) & df$Gene.name != "", ]
  # collapse duplicates by mean
  df <- df %>%
    group_by(Gene.name) %>%
    summarise(score = mean(score), .groups = "drop") %>%
    arrange(desc(score))
  vec <- df$score; names(vec) <- df$Gene.name
  vec
}

# convert ENSG -> SYMBOL using annotation object if needed
# annotation must be a data.frame with ensembl_gene_id (no version) and external_gene_name
convert_ensg_to_symbol_vec_keepcase <- function(rank_vec, annotation) {
  if (missing(annotation) ||
      !all(c("ensembl_gene_id", "external_gene_name") %in% colnames(annotation))) {
    stop("annotation must contain ensembl_gene_id and external_gene_name")
  }
  
  nm <- names(rank_vec)
  nm_simple <- sub("\\..*$", "", nm)
  
  map_df <- annotation %>%
    dplyr::distinct(ensembl_gene_id, external_gene_name)
  
  sym <- map_df$external_gene_name[
    match(nm_simple, map_df$ensembl_gene_id)
  ]
  
  # KEEP SYMBOL CASE — DO NOT toupper()
  final_names <- ifelse(is.na(sym) | sym == "", nm_simple, sym)
  names(rank_vec) <- final_names
  
  # collapse duplicates created by mapping
  df <- tibble::tibble(Gene.name = names(rank_vec),
                       score = as.numeric(rank_vec)) %>%
    dplyr::group_by(Gene.name) %>%
    dplyr::summarise(score = mean(score), .groups = "drop") %>%
    dplyr::arrange(desc(score))
  
  vec <- df$score
  names(vec) <- df$Gene.name
  vec
}

# -------------------------
# Build msigdbr pathway collections (including GO:BP and GO:MF)
# -------------------------
msig_all <- msigdbr(species = "Homo sapiens")

# what KEGG-related gs_subcollection values exist?
kegg_subs <- msig_all %>%
  filter(grepl("KEGG", gs_subcollection, ignore.case = TRUE) |
           grepl("KEGG", gs_name, ignore.case = TRUE)) %>%
  distinct(gs_subcollection) %>%
  arrange(gs_subcollection)

message("KEGG-related gs_subcollection values found (if any):")
print(kegg_subs)

# Also show counts for subcollections that mention KEGG
kegg_sub_counts <- msig_all %>%
  filter(grepl("KEGG", gs_subcollection, ignore.case = TRUE) |
           grepl("KEGG", gs_name, ignore.case = TRUE)) %>%
  count(gs_subcollection) %>%
  arrange(desc(n))

message("Counts by KEGG-related gs_subcollection (if present):")
print(kegg_sub_counts)

# -------------------------
# ---- Building collections----
# Choose KEGG subcollection sensibly: prefer CP:KEGG_LEGACY, else CP:KEGG_MEDICUS, else warn
available_kegg_subs <- msig_all %>%
  filter(grepl("KEGG", gs_subcollection, ignore.case = TRUE) | grepl("KEGG", gs_name, ignore.case = TRUE)) %>%
  distinct(gs_subcollection) %>%
  pull(gs_subcollection)

message("KEGG-related subcollections detected: ", paste(available_kegg_subs, collapse = "; "))

# Preferred order
preferred_kegg <- c("CP:KEGG_LEGACY", "CP:KEGG_MEDICUS")

chosen_kegg_subs <- intersect(preferred_kegg, available_kegg_subs)
if (length(chosen_kegg_subs) == 0 && length(available_kegg_subs) > 0) {
  # fallback: use the first KEGG-like subcollection found (but warn)
  chosen_kegg_subs <- available_kegg_subs[1]
  warning("Preferred KEGG subcollections not found; using fallback: ", chosen_kegg_subs)
} else if (length(chosen_kegg_subs) >= 2) {
  message("Using both KEGG subcollections: ", paste(chosen_kegg_subs, collapse = "; "))
} else {
  message("Using KEGG subcollection(s): ", paste(chosen_kegg_subs, collapse = "; "))
}

# Build dfs for other collections
hallmark_df  <- msig_all %>% filter(gs_collection == "H")
reactome_df  <- msig_all %>% filter(gs_collection == "C2", gs_subcollection == "CP:REACTOME")
go_bp_df     <- msig_all %>% filter(gs_collection == "C5", gs_subcollection == "GO:BP")
go_mf_df     <- msig_all %>% filter(gs_collection == "C5", gs_subcollection == "GO:MF")

# Build KEGG df by combining chosen subcollections (if any)
if (length(chosen_kegg_subs) == 0) {
  kegg_df <- msig_all[0, ]
} else {
  kegg_df <- msig_all %>% filter(gs_collection == "C2", gs_subcollection %in% chosen_kegg_subs)
}

# split into lists: pathway -> gene symbol
hallmark_sets <- if (nrow(hallmark_df) > 0) split(hallmark_df$gene_symbol, hallmark_df$gs_name) else list()
reactome_sets <- if (nrow(reactome_df) > 0) split(reactome_df$gene_symbol, reactome_df$gs_name) else list()
kegg_sets     <- if (nrow(kegg_df) > 0) split(kegg_df$gene_symbol, kegg_df$gs_name) else list()
go_bp_sets    <- if (nrow(go_bp_df) > 0) split(go_bp_df$gene_symbol, go_bp_df$gs_name) else list()
go_mf_sets    <- if (nrow(go_mf_df) > 0) split(go_mf_df$gene_symbol, go_mf_df$gs_name) else list()

# deduplicate genes per pathway and uppercase (ensures consistent matching to ranked gene names)
clean_sets <- function(sets_list) {
  lapply(sets_list, function(gs) {
    gs2 <- unique(gs)
    toupper(gs2)
  })
}
hallmark_sets <- clean_sets(hallmark_sets)
reactome_sets <- clean_sets(reactome_sets)
kegg_sets     <- clean_sets(kegg_sets)
go_bp_sets    <- clean_sets(go_bp_sets)
go_mf_sets    <- clean_sets(go_mf_sets)

pathway_collections <- list(
  Hallmark = hallmark_sets,
  Reactome = reactome_sets,
  KEGG = kegg_sets,
  GO_BP = go_bp_sets,
  GO_MF = go_mf_sets
)

message("Prepared CLEAN pathway collections: ",
        paste0(names(pathway_collections), "=", sapply(pathway_collections, length), collapse = "; "))
# ---- end collection-building block ----

# -------------------------
# Plot helpers 
# -------------------------
make_top_table <- function(fg_tbl, top_n = 10) {
  top_df <- fg_tbl %>% filter(!is.na(padj)) %>% arrange(padj) %>% slice_head(n = top_n)
  if (nrow(top_df) == 0) top_df <- fg_tbl %>% arrange(desc(abs(NES))) %>% slice_head(n = top_n)
  top_df
}

plot_waterfall <- function(top_df, title) {
  top_df <- top_df %>%
    mutate(short = str_trunc(pathway, width = 55, side = "right")) %>%
    mutate(short = factor(short, levels = short[order(NES)]))
  ggplot(top_df, aes(x = short, y = NES, fill = padj < 0.05)) +
    geom_col() + coord_flip() +
    labs(title = title, x = "", y = "NES") +
    scale_fill_manual(values = c("TRUE" = "#D95F02", "FALSE" = "grey70"), guide = "none") +
    theme_minimal(base_size = 13) + theme(axis.text.y = element_text(size = 9))
}

plot_dotplot <- function(top_df, title) {
  top_df <- top_df %>%
    mutate(short = str_trunc(pathway, width = 55, side = "right")) %>%
    mutate(short = factor(short, levels = short[order(NES)])) %>%
    mutate(minuslog10padj = -log10(padj + 1e-300))
  ggplot(top_df, aes(x = NES, y = short)) +
    geom_point(aes(size = minuslog10padj, color = padj < 0.05)) +
    labs(title = title, x = "NES", y = "") +
    scale_color_manual(values = c("TRUE" = "#D95F02", "FALSE" = "grey50"), guide = "none") +
    theme_minimal(base_size = 13) + theme(axis.text.y = element_text(size = 9))
}

# -------------------------
# Run fgsea safely and save outputs (waterfall + dotplot + enrichment curve + CSV)
# -------------------------

run_one_collection_checked <- function(ranked_vec, sets, prefix, coll_name,
                                       minSize = 15, maxSize = 500, top_n = 10, save_plots = TRUE) {
  if (length(sets) == 0) { message("Skipping ", coll_name, " (no sets)."); return(NULL) }
  
  # 1) standardise ranked names to uppercase and ensure numeric vector
  if (!is.numeric(ranked_vec)) stop("ranked_vec must be a named numeric vector")
  names(ranked_vec) <- toupper(names(ranked_vec))
  stats_genes <- names(ranked_vec)
  
  # 2) standardise & unique pathway genes to uppercase
  sets_up <- lapply(sets, function(gs) unique(toupper(gs)))
  
  # 3) effective sizes and diagnostics
  eff_sizes <- vapply(sets_up, function(gs) sum(gs %in% stats_genes), integer(1))
  message("Effective set sizes after overlap for ", coll_name, ": min=", min(eff_sizes), " median=", median(eff_sizes), " max=", max(eff_sizes))
  message("How many pass size filters? ", sum(eff_sizes >= minSize & eff_sizes <= maxSize), " / ", length(eff_sizes))
  
  if (sum(eff_sizes >= minSize & eff_sizes <= maxSize) == 0) {
    message("No pathways pass size filters for ", coll_name, ". Skipping fgsea for this collection.")
    print(summary(eff_sizes))
    return(NULL)
  }
  
  # 4) subset to good sets and intersect to stats_genes (keeps only relevant genes in each set)
  keep_names <- names(eff_sizes)[(eff_sizes >= minSize & eff_sizes <= maxSize)]
  sets_filtered <- lapply(keep_names, function(nm) intersect(sets_up[[nm]], stats_genes))
  names(sets_filtered) <- keep_names
  
  message(sprintf("Running fgsea: %s / %s (ranked=%d, sets_before=%d, sets_after=%d)",
                  prefix, coll_name, length(ranked_vec), length(sets), length(sets_filtered)))
  
  # 5) run fgsea
  fg_res <- tryCatch({
    fgsea::fgseaMultilevel(pathways = sets_filtered, stats = ranked_vec, minSize = minSize, maxSize = maxSize)
  }, error = function(e) {
    message("fgsea error: ", e$message)
    return(NULL)
  })
  
  if (is.null(fg_res) || nrow(fg_res) == 0) {
    message("No fgsea results for ", prefix, " / ", coll_name)
    return(NULL)
  }
  
  fg_tbl <- as_tibble(fg_res) %>% arrange(padj)
  
  # convert list-columns to string for CSV
  listcols <- names(which(sapply(fg_tbl, is.list)))
  for (lc in listcols) fg_tbl[[lc]] <- sapply(fg_tbl[[lc]], function(x) if (is.null(x) || length(x) == 0) NA_character_ else paste0(x, collapse=";"))
  
  out_csv <- paste0(prefix, "_", coll_name, "_fgsea.csv")
  write.csv(fg_tbl, out_csv, row.names = FALSE)
  message("Saved CSV: ", out_csv, " (rows: ", nrow(fg_tbl), ")")
  
  # plotting: use top_n
  top_df <- make_top_table(fg_tbl, top_n = top_n)
  if (save_plots && nrow(top_df) > 0) {
    p1 <- plot_waterfall(top_df, title = paste0(prefix, " — ", coll_name, " (top pathways)"))
    ggsave(paste0(prefix, "_", coll_name, "_waterfall_top.pdf"), p1, width = 9, height = 4 + 0.25 * nrow(top_df), units = "in")
    p2 <- plot_dotplot(top_df, title = paste0(prefix, " — ", coll_name, " (dot plot)"))
    ggsave(paste0(prefix, "_", coll_name, "_dotplot_top.pdf"), p2, width = 9, height = 4 + 0.25 * nrow(top_df), units = "in")
    # enrichment curve for top pathway
    candidate <- fg_tbl %>% filter(!is.na(padj)) %>% arrange(padj) %>% slice_head(n = 1)
    if (nrow(candidate) == 0) candidate <- fg_tbl %>% arrange(desc(abs(NES))) %>% slice_head(n = 1)
    if (nrow(candidate) == 1) {
      pname <- candidate$pathway[1]
      # for plotEnrichment, the pathway must be in sets_filtered
      if (pname %in% names(sets_filtered)) {
        p_enr <- fgsea::plotEnrichment(sets_filtered[[pname]], ranked_vec) + labs(title = paste0(prefix, " — ", coll_name, " — ", pname))
        ggsave(paste0(prefix, "_", coll_name, "_", gsub('[^A-Za-z0-9]','_', pname), "_enrichment.pdf"), p_enr, width = 8, height = 4.5, units = "in")
        le <- fg_tbl %>% filter(pathway == pname) %>% dplyr::select(pathway, NES, pval, padj, leadingEdge)
        write.csv(le, paste0(prefix, "_", coll_name, "_leadingEdge_topPathway.csv"), row.names = FALSE)
      }
    }
  }
  
  fg_tbl
}


# -------------------------
# Wrapper to run for a list of comparisons
# -------------------------
run_gsea_for_list <- function(comparisons, pathway_collections, top_n = 10, minSize = 15, maxSize = 500, convert_ensg = FALSE, annotation = NULL) {
  all_results <- list()
  for (cmp in comparisons) {
    rf <- cmp$rank_file; pref <- cmp$prefix
    if (!file.exists(rf)) { message("Missing rank file: ", rf); next }
    ranked_vec <- prepare_ranked_list(rf)
    # optional ENSG -> SYMBOL conversion if user requests and annotation present
    if (convert_ensg) {
      if (is.null(annotation)) stop("annotation must be provided to convert ENSG -> SYMBOL")
      ranked_vec <- convert_ensg_to_symbol_vec_keepcase(ranked_vec, annotation)
    }
    message("Prepared ranked vector for ", pref, " (len=", length(ranked_vec), ")")
    all_results[[pref]] <- list()
    for (coll in names(pathway_collections)) {
      fg <- run_one_collection_checked(ranked_vec, pathway_collections[[coll]], pref, coll, minSize = minSize, maxSize = maxSize, top_n = top_n, save_plots = TRUE)
      all_results[[pref]][[coll]] <- fg
    }
  }
  all_results
}

# -------------------------
# Prepare comparisons: original 3 + reversed 3 
# -------------------------
# the original rank files produced by generate_DE_results
orig <- c("SFC_vs_SF_rank_stat.rnk", "SFE_vs_SF_rank_stat.rnk", "SFC_vs_SFE_rank_stat.rnk")
stopifnot(all(file.exists(orig)))

# create negated versions on disk for the reverse contrasts
negate_rank_file <- function(infile, outfile) {
  v <- prepare_ranked_list(infile)
  v2 <- -v
  df <- data.frame(Gene.name = names(v2), score = as.numeric(v2), stringsAsFactors = FALSE)
  write.table(df, file = outfile, sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE)
  message("Wrote negated rank file: ", outfile)
}
negate_rank_file("SFC_vs_SF_rank_stat.rnk", "SF_vs_SFC_rank_stat.rnk")
negate_rank_file("SFE_vs_SF_rank_stat.rnk", "SF_vs_SFE_rank_stat.rnk")
negate_rank_file("SFC_vs_SFE_rank_stat.rnk", "SFE_vs_SFC_rank_stat.rnk")

comparisons <- list(
  list(rank_file = "SFC_vs_SF_rank_stat.rnk",  prefix = "SFC_vs_SF"),
  list(rank_file = "SFE_vs_SF_rank_stat.rnk",  prefix = "SFE_vs_SF"),
  list(rank_file = "SFC_vs_SFE_rank_stat.rnk", prefix = "SFC_vs_SFE"),
  list(rank_file = "SF_vs_SFE_rank_stat.rnk",  prefix = "SF_vs_SFE"),
  list(rank_file = "SFE_vs_SFC_rank_stat.rnk", prefix = "SFE_vs_SFC"),
  list(rank_file = "SF_vs_SFC_rank_stat.rnk",  prefix = "SF_vs_SFC")
)

# -------------------------
# Run GSEA for all comparisons 
# -------------------------
gsea_results <- run_gsea_for_list(
  comparisons, 
  pathway_collections, 
  top_n = 20,
  convert_ensg = TRUE,
  annotation = annotation)

# -------------------------
# Build lists of significant pathways (padj < 0.05) per comparison & collection
# -------------------------
sig_pathways <- list()
for (cmp in names(gsea_results)) {
  sig_pathways[[cmp]] <- list()
  for (coll in names(pathway_collections)) {
    tbl <- gsea_results[[cmp]][[coll]]
    sig_pathways[[cmp]][[coll]] <- if (is.null(tbl) || nrow(tbl) == 0) character(0) else tbl %>% filter(!is.na(padj) & padj < 0.05) %>% pull(pathway) %>% unique()
    # save simple CSV lists only if non-empty
    if (length(sig_pathways[[cmp]][[coll]]) > 0) {
      write.csv(data.frame(pathway = sig_pathways[[cmp]][[coll]]), file = paste0(cmp, "_", coll, "_sig_pathways.csv"), row.names = FALSE)
    }
  }
}

# -------------------------
# --- Venn plotting with up/mixed/down counts per region (paste in place of your previous Venn loop) ---
library(dplyr)
library(ggVennDiagram)
library(ggplot2)

# Comparisons to include
three_way <- c("SFC_vs_SF", "SFE_vs_SF", "SFC_vs_SFE")

# Choose one collection to test first (IMPORTANT)
coll <- "Reactome"   # change later to Hallmark, Reactome, etc.

# Helper to read significant pathways from fgsea CSV
read_sig_pathways <- function(prefix, coll, padj_cutoff = 0.05) {
  fn <- paste0(prefix, "_", coll, "_fgsea.csv")
  if (!file.exists(fn)) return(character(0))
  df <- read.csv(fn, stringsAsFactors = FALSE)
  df %>%
    filter(!is.na(padj), padj < padj_cutoff) %>%
    pull(pathway) %>%
    unique()
}

# Build sets for the Venn
sets_for_venn <- lapply(three_way, function(pref) {
  read_sig_pathways(pref, coll)
})
names(sets_for_venn) <- three_way

# Skip if nothing to plot
if (all(sapply(sets_for_venn, length) == 0)) {
  message("No significant pathways for ", coll)
} else {
  p <- ggVennDiagram(
    sets_for_venn,
    category.names = three_way,
    label_alpha = 0
  ) +
    scale_fill_gradientn(
      colours = c("#F7F7F7", "#FDB863", "#E66101")
    ) +
    theme_void() +
    ggtitle(paste("GSEA pathway overlap:", coll)) +
    theme(
      plot.title = element_text(hjust = 0.5, size = 14, face = "bold")
    )
  
  ggsave(
    paste0("Venn_", coll, "_", paste(three_way, collapse = "_"), ".png"),
    p,
    width = 8,
    height = 6,
    dpi = 300
  )
}



#### 9. OVERREPRESENTATION ANALYSIS of condition specific genes ####

library(msigdbr)
library(dplyr)
library(tibble)
library(ggplot2)
library(stringr)
library(readr)

# ---------- Parameters ----------
padj_cutoff <- 0.05
minPathwaySize <- 5
maxPathwaySize <- 2000
top_n_plots <- 20

# ---------- 1) Read ENSG lists ----------
cond_files <- list(
  SF  = "genes_SF_only.txt",
  SFC = "genes_SFC_only.txt",
  SFE = "genes_SFE_only.txt"
)

cond_ensg <- list()
for (nm in names(cond_files)) {
  f <- cond_files[[nm]]
  if (!file.exists(f)) {
    message("Missing file: ", f); cond_ensg[[nm]] <- character(0); next
  }
  g <- readLines(f)
  g <- trimws(g)
  g <- g[g != ""]
  # strip ensembl versions (ENSG00000.1 -> ENSG00000)
  g_simple <- sub("\\..*$", "", g)
  cond_ensg[[nm]] <- unique(g_simple)
  message(nm, ": read ", length(cond_ensg[[nm]]), " ENSG IDs from ", f)
}

# ---------- 2) Create mapping ENSG -> SYMBOL ----------
# Prefer to use 'annotation' object if present 
map_df <- NULL
if (exists("annotation")) {
  ann <- annotation
  possible_cols <- colnames(ann)
  if (all(c("ensembl_gene_id","external_gene_name") %in% possible_cols)) {
    map_df <- ann %>%
      dplyr::select(ensembl_gene_id, external_gene_name) %>%
      dplyr::rename(ENSG = ensembl_gene_id, SYMBOL = external_gene_name) %>%
      dplyr::distinct()
    message("Using in-memory 'annotation' object for ENSG -> SYMBOL mapping (", nrow(map_df), " rows).")
  } else {
    message("Found 'annotation' but expected columns not present. Will try biomaRt fallback.")
  }
}

# If no annotation, try biomaRt (internet required)
if (is.null(map_df)) {
  if (!requireNamespace("biomaRt", quietly = TRUE)) {
    message("biomaRt not installed. Install with BiocManager::install('biomaRt') or provide 'annotation' object.")
  } else {
    message("Attempting to query Ensembl via biomaRt to map ENSG -> SYMBOL. This requires internet.")
    library(biomaRt)
    # try default ensembl mart; if it fails, use tryCatch
    try({
      mart <- useEnsembl(biomart = "genes", dataset = "hsapiens_gene_ensembl")
      res <- biomaRt::getBM(
        attributes = c("ensembl_gene_id", "external_gene_name"),
        filters = "ensembl_gene_id",
        values = unique(unlist(cond_ensg)),
        mart = mart
      )
      if (nrow(res) > 0) {
        map_df <- res %>% dplyr::rename(ENSG = ensembl_gene_id, SYMBOL = external_gene_name) %>% distinct()
        message("biomaRt mapping returned ", nrow(map_df), " mappings.")
      } else {
        message("biomaRt returned zero rows. Check internet or ENSG ids.")
      }
    }, silent = TRUE)
  }
}

# If still NULL, as a last resort attempt to use msigdbr ensembl column (if present)
if (is.null(map_df)) {
  msig_all <- msigdbr(species = "Homo sapiens")
  # msigdbr sometimes contains ensembl column named 'ensembl_gene' or 'ensembl_gene_id'
  ensembl_col <- intersect(c("ensembl_gene", "ensembl_gene_id", "ensembl_gene_symbol"), colnames(msig_all))[1]
  if (!is.null(ensembl_col)) {
    map_df <- msig_all %>% dplyr::select(!!sym(ensembl_col), gene_symbol) %>% distinct() %>%
      dplyr::rename(ENSG = !!sym(ensembl_col), SYMBOL = gene_symbol)
    message("Used msigdbr ensembl column '", ensembl_col, "' to build a mapping (", nrow(map_df), " rows).")
  } else {
    stop("Failed to build ENSG->SYMBOL mapping. Provide 'annotation' object or enable biomaRt.")
  }
}

# uppercase SYMBOLs (msigdbr uses proper case; we will uppercase later for matching)
map_df$SYMBOL <- ifelse(is.na(map_df$SYMBOL) | map_df$SYMBOL == "", NA, map_df$SYMBOL)

# ---------- 3) Map each condition list to SYMBOL and report diagnostics ----------
cond_symbols <- list()
for (nm in names(cond_ensg)) {
  ens <- cond_ensg[[nm]]
  if (length(ens) == 0) { cond_symbols[[nm]] <- character(0); next }
  mapped <- map_df$SYMBOL[match(ens, map_df$ENSG)]
  # produce a small summary
  n_mapped <- sum(!is.na(mapped) & mapped != "")
  n_unmapped <- sum(is.na(mapped) | mapped == "")
  message(sprintf("%s: %d ENSG -> %d mapped symbols; %d unmapped", nm, length(ens), n_mapped, n_unmapped))
  sym_clean <- unique(na.omit(mapped))
  cond_symbols[[nm]] <- sym_clean
}

# ---------- 4) Build msigdbr pathway collections ----------
msig_all <- msigdbr(species = "Homo sapiens")
# Build collections you want
hallmark_sets  <- if (nrow(msig_all %>% filter(gs_collection == "H"))>0) split(msig_all$gene_symbol[msig_all$gs_collection=="H"], msig_all$gs_name[msig_all$gs_collection=="H"]) else list()
reactome_sets  <- if (nrow(msig_all %>% filter(gs_collection == "C2", gs_subcollection=="CP:REACTOME"))>0) split((msig_all %>% filter(gs_collection=="C2", gs_subcollection=="CP:REACTOME"))$gene_symbol, (msig_all %>% filter(gs_collection=="C2", gs_subcollection=="CP:REACTOME"))$gs_name) else list()
go_bp_sets     <- if (nrow(msig_all %>% filter(gs_collection == "C5", gs_subcollection=="GO:BP"))>0) split((msig_all %>% filter(gs_collection=="C5", gs_subcollection=="GO:BP"))$gene_symbol, (msig_all %>% filter(gs_collection=="C5", gs_subcollection=="GO:BP"))$gs_name) else list()
go_mf_sets     <- if (nrow(msig_all %>% filter(gs_collection == "C5", gs_subcollection=="GO:MF"))>0) split((msig_all %>% filter(gs_collection=="C5", gs_subcollection=="GO:MF"))$gene_symbol, (msig_all %>% filter(gs_collection=="C5", gs_subcollection=="GO:MF"))$gs_name) else list()

# KEGG: choose available subcollections
available_kegg_subs <- msig_all %>% filter(grepl("KEGG", gs_subcollection, ignore.case = TRUE) | grepl("KEGG", gs_name, ignore.case = TRUE)) %>% distinct(gs_subcollection) %>% pull(gs_subcollection)
preferred_kegg <- c("CP:KEGG_LEGACY", "CP:KEGG_MEDICUS")
chosen_kegg_subs <- intersect(preferred_kegg, available_kegg_subs)
if (length(chosen_kegg_subs)==0 && length(available_kegg_subs)>0) chosen_kegg_subs <- available_kegg_subs[1]
kegg_sets <- if (length(chosen_kegg_subs)>0) split((msig_all %>% filter(gs_collection=="C2", gs_subcollection %in% chosen_kegg_subs))$gene_symbol, (msig_all %>% filter(gs_collection=="C2", gs_subcollection %in% chosen_kegg_subs))$gs_name) else list()

clean_sets <- function(sets_list) lapply(sets_list, function(x) unique(toupper(x)))
pathway_collections <- list(
  Hallmark = clean_sets(hallmark_sets),
  Reactome = clean_sets(reactome_sets),
  KEGG     = clean_sets(kegg_sets),
  GO_BP    = clean_sets(go_bp_sets),
  GO_MF    = clean_sets(go_mf_sets)
)
message("Pathway collections prepared: ", paste0(names(pathway_collections),"=", sapply(pathway_collections,length), collapse="; "))

# ---------- 5) Build universe in SYMBOL space (recommended: use your DE-tested universe mapped to SYMBOL) ----------
# Try to detect *_allgenes.csv as before
universe_genes <- NULL
universe_file_candidates <- c("SFC_vs_SF_allgenes.csv","SFE_vs_SF_allgenes.csv","SFC_vs_SFE_allgenes.csv","annotated_normalised_counts_simple.csv")
for (f in universe_file_candidates) {
  if (file.exists(f)) {
    dfu <- read.csv(f, stringsAsFactors = FALSE)
    idcol <- intersect(c("external_gene_name","ensembl_id","ensembl_id_versioned","Gene.name"), colnames(dfu))[1]
    if (!is.null(idcol)) {
      uni <- as.character(dfu[[idcol]])
      # if these are ENSG, map to SYMBOL using map_df; else treat as symbols
      if (all(grepl("^ENSG", uni[1: min(50,length(uni))]))) {
        uni_simple <- sub("\\..*$", "", uni)
        uni_sym <- map_df$SYMBOL[match(uni_simple, map_df$ENSG)]
        universe_genes <- unique(na.omit(toupper(uni_sym)))
        message("Universe built by mapping Ensembl IDs from ", f, " -> ", length(universe_genes), " symbols.")
      } else {
        universe_genes <- unique(toupper(na.omit(uni)))
        message("Universe built from symbols in ", f, " (", length(universe_genes), " genes).")
      }
      break
    }
  }
}
# fallback to msigdbr union if needed
if (is.null(universe_genes)) {
  universe_genes <- unique(toupper(msig_all$gene_symbol))
  message("No universe file found; falling back to msigdbr gene symbols (", length(universe_genes), " genes).")
}

# ---------- 6) Map cond_symbols to uppercase and restrict to universe; report overlaps with pathways ----------
cond_symbols_up <- lapply(cond_symbols, function(x) unique(toupper(x)))
for (nm in names(cond_symbols_up)) {
  mapped <- cond_symbols_up[[nm]]
  mapped_in_universe <- intersect(mapped, universe_genes)
  message(sprintf("%s: %d symbols after mapping, %d present in universe", nm, length(mapped), length(mapped_in_universe)))
}

# Quick diagnostic: how many of your mapped symbols appear in at least one pathway (msigdbr)
for (nm in names(cond_symbols_up)) {
  mapped <- cond_symbols_up[[nm]]
  in_pathways <- sum(sapply(mapped, function(g) any(sapply(pathway_collections, function(coll) any(sapply(coll, function(gs) g %in% gs)))) ))
  message(nm, ": ", in_pathways, " mapped symbols appear in at least one pathway (msigdbr).")
}

# ---------- 7) ORA function (hypergeometric) ----------
run_ORA <- function(gene_list, pathway_sets, universe, minSize = minPathwaySize, maxSize = maxPathwaySize) {
  gene_list <- unique(toupper(gene_list))
  universe <- unique(toupper(universe))
  gene_list <- intersect(gene_list, universe)
  res <- lapply(names(pathway_sets), function(pn) {
    geneset <- unique(toupper(pathway_sets[[pn]]))
    geneset_u <- intersect(geneset, universe)
    m <- length(intersect(gene_list, geneset_u))
    K <- length(geneset_u)
    n <- length(gene_list)
    N <- length(universe)
    if (K < minSize || K > maxSize) return(NULL)
    pval <- phyper(q = m-1, m = K, n = N - K, k = n, lower.tail = FALSE)
    tibble(
      pathway = pn, pathway_size = K, overlap = m, overlap_genes = paste(intersect(gene_list, geneset_u), collapse = ";"),
      pval = pval, n_query = n, universe_size = N, ratio = ifelse(K>0, m/K, 0)
    )
  })
  res <- bind_rows(res)
  if (nrow(res)==0) return(res)
  res <- res %>% mutate(padj = p.adjust(pval, method = "BH")) %>% arrange(padj, desc(overlap))
  res
}

# ---------- 8) Run ORA for each condition and collection and print top hits (diagnostics) ----------
dir.create("ORA_corrected_results", showWarnings = FALSE)
for (cond in names(cond_symbols_up)) {
  qgenes <- cond_symbols_up[[cond]]
  if (length(qgenes)==0) next
  message("=== Running ORA for: ", cond, " (mapped n=", length(qgenes), ") ===")
  outdir <- file.path("ORA_corrected_results", cond); dir.create(outdir, showWarnings = FALSE)
  for (coll in names(pathway_collections)) {
    sets <- pathway_collections[[coll]]
    if (length(sets)==0) next
    ora_tbl <- run_ORA(qgenes, sets, universe_genes, minSize = minPathwaySize, maxSize = maxPathwaySize)
    if (nrow(ora_tbl)==0) { message("No pathways after size filter for ", cond, "/", coll); next }
    write.csv(ora_tbl, file = file.path(outdir, paste0(cond, "_", coll, "_ORA_full.csv")), row.names = FALSE)
    sig <- ora_tbl %>% filter(!is.na(padj) & padj < padj_cutoff) %>% arrange(padj)
    if (nrow(sig) > 0) write.csv(sig, file = file.path(outdir, paste0(cond, "_", coll, "_ORA_sig.csv")), row.names = FALSE)
    # Diagnostic prints: how many non-zero overlaps total, and top hit
    n_nonzero <- sum(ora_tbl$overlap > 0)
    top1 <- ora_tbl %>% arrange(pval) %>% slice_head(n=1)
    message(sprintf("Saved ORA results for: %s/%s (rows: %d, non-zero overlaps: %d, significant: %d)", cond, coll, nrow(ora_tbl), n_nonzero, nrow(sig)))
    if (n_nonzero > 0) {
      message("Top hit (by pval): ", top1$pathway, " overlap=", top1$overlap, " padj=", signif(top1$padj,3))
    }
    # Save a small debug file with counts of how many pathways had each overlap size
    debug_counts <- ora_tbl %>% group_by(overlap) %>% summarise(n = n()) %>% arrange(desc(overlap))
    write.csv(debug_counts, file = file.path(outdir, paste0(cond, "_", coll, "_overlap_counts_debug.csv")), row.names = FALSE)
  }
}
message("ORA corrected run complete. Results in ORA_corrected_results/<condition>/")


### 9.1 DOTPLOTS AND WATERFALL PLOTS OF ORA ###
# Visualisation: ORA dotplots + waterfall; optional: convert top pathways to fgsea enrichment plots (NES)
library(dplyr)
library(ggplot2)
library(stringr)
library(readr)
library(tibble)
library(forcats)
library(gridExtra)

# ---------- PARAMETERS ----------
results_root <- "ORA_corrected_results"  # folder created by corrected ORA script
out_root <- "ORA_plots"
dir.create(out_root, showWarnings = FALSE, recursive = TRUE)

top_n <- 20         # how many top pathways to plot (dotplot / waterfall)
padj_plot_cutoff <- 0.1  # used to highlight stronger hits in color
text_size <- 10

# ---------- plotting functions ----------
plot_dotplot_from_ora <- function(ora_tbl, title = "", top_n = 20) {
  if (nrow(ora_tbl) == 0) return(NULL)
  df <- ora_tbl %>%
    filter(!is.na(padj)) %>%
    arrange(padj) %>%
    slice_head(n = top_n) %>%
    mutate(
      pathway_short = stringr::str_trunc(pathway, width = 80),
      minuslog10padj = -log10(padj + 1e-300),
      overlap = as.numeric(overlap),
      pathway_size = as.numeric(pathway_size)
    ) %>%
    mutate(pathway_short = fct_reorder(pathway_short, minuslog10padj))
  
  p <- ggplot(df, aes(x = minuslog10padj, y = pathway_short)) +
    geom_point(aes(size = overlap, color = padj < 0.05), alpha = 0.9) +
    scale_size_continuous(name = "Overlap\ncount") +
    scale_color_manual(
      values = c("TRUE" = "#D95F02", "FALSE" = "grey70"),
      name = "FDR < 0.05"
    ) +
    labs(title = title, x = "-log10(adj. p-value)", y = "") +
    theme_minimal(base_size = 12) +
    theme(plot.title = element_text(hjust = 0.5))

  p
}

plot_waterfall_from_ora <- function(ora_tbl, title = "", top_n = 20) {
  if (nrow(ora_tbl) == 0) return(NULL)
  df <- ora_tbl %>%
    filter(!is.na(padj)) %>%
    arrange(padj) %>%
    slice_head(n = top_n) %>%
    mutate(
      pathway_short = stringr::str_trunc(pathway, width = 80),
      minuslog10padj = -log10(padj + 1e-300),
      overlap = as.numeric(overlap)
    ) %>%
    mutate(pathway_short = fct_reorder(pathway_short, minuslog10padj))
  
  p <- ggplot(df, aes(x = pathway_short, y = minuslog10padj, fill = overlap)) +
    geom_col() + coord_flip() +
    labs(title = title, x = "", y = "-log10(adj. p-value)", fill = "Overlap") +
    theme_minimal(base_size = 12) +
    theme(plot.title = element_text(hjust = 0.5))
  p
}

# ---------- Loop over conditions and collections ----------
conds <- list.dirs(results_root, recursive = FALSE, full.names = FALSE)
if (length(conds) == 0) stop("No condition subfolders found in ", results_root)

for (cond in conds) {
  cond_dir <- file.path(results_root, cond)
  coll_files <- list.files(cond_dir, pattern = "_ORA_full.csv$", full.names = TRUE)
  if (length(coll_files) == 0) next
  for (f in coll_files) {
    coll_name <- sub(paste0("^", cond, "_(.*)_ORA_full.csv$"), "\\1", basename(f))
    ora_tbl <- read.csv(f, stringsAsFactors = FALSE)
    # if padj missing, try pval -> compute padj
    if (!"padj" %in% colnames(ora_tbl)) ora_tbl$padj <- p.adjust(ora_tbl$pval, method = "BH")
    # Create output dir
    odir <- file.path(out_root, cond, coll_name)
    dir.create(odir, recursive = TRUE, showWarnings = FALSE)
    
    # Dotplot
    p_dot <- plot_dotplot_from_ora(ora_tbl, title = paste0(cond, " — ", coll_name, " (top ", top_n, ")"), top_n = top_n)
    if (!is.null(p_dot)) {
      ggsave(filename = file.path(odir, paste0(cond, "_", coll_name, "_dotplot_top", top_n, ".pdf")), plot = p_dot, width = 10, height = 6, units = "in")
    }
    # Waterfall
    p_wf <- plot_waterfall_from_ora(ora_tbl, title = paste0(cond, " — ", coll_name, " (top ", top_n, ")"), top_n = top_n)
    if (!is.null(p_wf)) {
      ggsave(filename = file.path(odir, paste0(cond, "_", coll_name, "_waterfall_top", top_n, ".pdf")), plot = p_wf, width = 10, height = 6, units = "in")
    }
    
    # Save top table (for inspection)
    topn_tbl <- ora_tbl %>% arrange(padj) %>% slice_head(n = top_n)
    write.csv(topn_tbl, file = file.path(odir, paste0(cond, "_", coll_name, "_top", top_n, ".csv")), row.names = FALSE)
    
    message("Saved plots/tables for: ", cond, "/", coll_name, " -> ", odir)
  }
}

message("All ORA plots saved under: ", out_root)


