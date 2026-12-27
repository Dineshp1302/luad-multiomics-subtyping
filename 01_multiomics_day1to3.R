
# 01_multiomics_day1to3.R
# Download TCGA data, preprocess 4 omics layers, and integrate with MOFA+.
# Clustering, k selection and survival are in 02_ and 03_ scripts.
# Change CANCER to "COAD" (or another TCGA code) to switch cancer type.

suppressPackageStartupMessages({
  library(curatedTCGAData); library(MultiAssayExperiment); library(TCGAutils)
  library(MOFA2); library(matrixStats)
})

CANCER   <- "LUAD"
user     <- Sys.getenv("USER")
proj_dir <- file.path("/scratch", user, "multiomics", CANCER)
dir.create(proj_dir, recursive = TRUE, showWarnings = FALSE)
set.seed(42)
ExperimentHub::setExperimentHubOption("CACHE", file.path("/scratch", user, "ehub_cache"))
Sys.setenv(BASILISK_EXTERNAL_DIR = file.path("/scratch", user, "basilisk"))

# ---------------------------------------------------------------- DAY 1: DATA
assays_wanted <- c("RNASeq2GeneNorm", "Methylation_methyl450",
                   "GISTIC_AllByGene", "RPPAArray", "Mutation")

mae <- curatedTCGAData(CANCER, assays = assays_wanted,
                       version = "2.1.1", dry.run = FALSE)
mae <- TCGAprimaryTumors(mae)            # keep primary tumour samples only
print(mae)

# Keep mutations aside for annotation (not an integration input)
mut_name <- grep("Mutation", names(mae), value = TRUE)
saveRDS(mae[[mut_name]], file.path(proj_dir, "mutations_raw.rds"))
saveRDS(as.data.frame(colData(mae)), file.path(proj_dir, "clinical_raw.rds"))

# Helper: extract an assay as a numeric matrix, one column per patient (12-char ID)
get_mat <- function(mae, pattern) {
  nm  <- grep(pattern, names(mae), value = TRUE)[1]
  m   <- as.matrix(assay(mae[[nm]]))
  storage.mode(m) <- "numeric"
  pid <- substr(colnames(m), 1, 12)
  m   <- m[, !duplicated(pid), drop = FALSE]
  colnames(m) <- pid[!duplicated(pid)]
  m
}

# ------------------------------------------------------ DAY 2: PREPROCESSING
# Copy number: continuous gene-level GISTIC scores; names and cytobands in rowData
cnv    <- get_mat(mae, "GISTIC_AllByGene")
cnv_rd <- rowData(mae[[grep("GISTIC", names(mae), value = TRUE)]])
rownames(cnv) <- make.unique(as.character(cnv_rd$Gene.Symbol))
on_sex_chr    <- grepl("^[XY]", as.character(cnv_rd$Cytoband))
sex_chr_genes <- unique(c(as.character(cnv_rd$Gene.Symbol[on_sex_chr]), "XIST", "TSIX"))
cnv <- cnv[!on_sex_chr, ]
cat("CNV: removed", sum(on_sex_chr), "X/Y genes\n")

# mRNA: curatedTCGAData values are already log2-scale; filter missing and X/Y genes
rna <- get_mat(mae, "RNASeq2GeneNorm")
rna <- rna[rowMeans(is.na(rna)) < 0.1, ]
n_before <- nrow(rna)
rna <- rna[!(rownames(rna) %in% sex_chr_genes), ]
cat("mRNA: removed", n_before - nrow(rna), "X/Y genes\n")

# Methylation: drop sex-chromosome probes, NA-heavy probes, convert to M-values
meth_name <- grep("methyl450", names(mae), value = TRUE)
meth_rd   <- rowData(mae[[meth_name]])
meth      <- get_mat(mae, "methyl450")
if ("Chromosome" %in% colnames(meth_rd)) {
  meth <- meth[!(as.character(meth_rd$Chromosome) %in% c("X", "Y", "chrX", "chrY")), ]
}
meth <- meth[rowMeans(is.na(meth)) < 0.1, ]
meth <- pmin(pmax(meth, 0.001), 0.999)
meth <- log2(meth / (1 - meth))

# Protein: RPPA (already normalised); drop antibodies with >20% missing
rppa <- get_mat(mae, "RPPAArray")
rppa <- rppa[rowMeans(is.na(rppa)) < 0.2, ]

# Patients present in all four layers
common <- Reduce(intersect, list(colnames(rna), colnames(meth),
                                 colnames(cnv), colnames(rppa)))
cat("Patients with all 4 layers:", length(common), "\n")

top_var <- function(m, n) {
  v <- rowVars(m, na.rm = TRUE)
  m[order(v, decreasing = TRUE)[seq_len(min(n, nrow(m)))], , drop = FALSE]
}

data_list <- list(
  mRNA        = top_var(rna[,  common], 3000),
  Methylation = top_var(meth[, common], 5000),
  CNV         = top_var(cnv[,  common], 3000),
  Protein     = rppa[, common]
)
# MOFA needs unique feature names across views (genes appear in mRNA and CNV)
for (v in names(data_list)) {
  rownames(data_list[[v]]) <- paste0(rownames(data_list[[v]]), "_", v)
}
print(sapply(data_list, dim))
saveRDS(data_list, file.path(proj_dir, "data_list_preprocessed.rds"))

# Quick QC: PCA per layer
pdf(file.path(proj_dir, "QC_PCA_per_layer.pdf"), width = 10, height = 8)
par(mfrow = c(2, 2))
for (v in names(data_list)) {
  m <- data_list[[v]]
  m[is.na(m)] <- rowMeans(m, na.rm = TRUE)[row(m)[is.na(m)]]
  pc <- prcomp(t(m), scale. = TRUE)
  plot(pc$x[, 1:2], pch = 19, cex = 0.6, main = paste("PCA -", v))
}
dev.off()

# -------------------------------------------------------- DAY 3: MOFA+ MODEL
mofa <- create_mofa(data_list)

data_opts  <- get_default_data_options(mofa);     data_opts$scale_views <- TRUE
model_opts <- get_default_model_options(mofa);    model_opts$num_factors <- 15
train_opts <- get_default_training_options(mofa)
train_opts$convergence_mode <- "medium"
train_opts$seed <- 42

mofa <- prepare_mofa(mofa, data_options = data_opts,
                     model_options = model_opts, training_options = train_opts)
mofa <- run_mofa(mofa, outfile = file.path(proj_dir, "mofa_model.hdf5"),
                 use_basilisk = TRUE)

pdf(file.path(proj_dir, "MOFA_variance_explained.pdf"), width = 9, height = 6)
print(plot_variance_explained(mofa, plot_total = TRUE)[[1]])
print(plot_variance_explained(mofa))
dev.off()

vexp <- get_variance_explained(mofa)
cat("\nTotal variance explained (%) per layer:\n"); print(round(vexp$r2_total[[1]], 1))
cat("\nVariance explained (%) per factor:\n");     print(round(vexp$r2_per_factor[[1]], 1))
cat("\nDone. MOFA model saved in:", proj_dir, "\n")
