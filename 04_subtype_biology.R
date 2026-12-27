# 04_subtype_biology.R
# Day 5: biological characterization of the MOFA+ subtypes.
# Needs objects from 01_multiomics_day1to3.R in this session: rna, rppa, mofa.

suppressPackageStartupMessages({
  library(MOFA2); library(limma); library(ggplot2)
  library(clusterProfiler); library(msigdbr)
})

CANCER   <- "LUAD"
proj_dir <- file.path("/scratch", Sys.getenv("USER"), "multiomics", CANCER)
out_dir  <- file.path(proj_dir, "biology"); dir.create(out_dir, showWarnings = FALSE)
set.seed(42)

if (!exists("rna") || !exists("rppa"))
  stop("Run 01_multiomics_day1to3.R in this session first (needs rna and rppa).")
if (!exists("mofa")) mofa <- load_model(file.path(proj_dir, "mofa_model.hdf5"))

st  <- read.csv(file.path(proj_dir, "final_subtypes_k4.csv"))
sub <- setNames(factor(st$subtype), st$patient)
lv  <- levels(sub)

# =========================================================== 1. MUTATIONS
cat("\n================ 1. MUTATIONS ================\n")
mut <- readRDS(file.path(proj_dir, "mutations_raw.rds"))
gr  <- unlist(as(mut, "GRangesList"))
mc  <- as.data.frame(mcols(gr))
if (!all(c("Hugo_Symbol", "Variant_Classification") %in% names(mc))) {
  print(names(mc)); stop("Mutation column names differ: send this list to Claude.")
}
nonsilent <- c("Missense_Mutation", "Nonsense_Mutation", "Frame_Shift_Del",
               "Frame_Shift_Ins", "Splice_Site", "In_Frame_Del", "In_Frame_Ins",
               "Nonstop_Mutation", "Translation_Start_Site")
ml <- data.frame(patient = substr(names(gr), 1, 12),
                 gene = mc$Hugo_Symbol, cls = mc$Variant_Classification)
ml <- ml[ml$cls %in% nonsilent, ]

mut_pts <- unique(substr(colnames(mut), 1, 12))
mp <- intersect(names(sub), mut_pts)
cat("Patients with subtype AND mutation data:", length(mp), "\n")
print(table(sub[mp]))

key_genes <- c("TP53", "KRAS", "EGFR", "STK11", "KEAP1", "NF1", "BRAF", "SMARCA4",
               "RBM10", "PIK3CA", "CDKN2A", "SETD2", "ARID1A", "MET", "U2AF1", "ERBB2")
M <- sapply(key_genes, function(g) mp %in% ml$patient[ml$gene == g])
rownames(M) <- mp

mut_tab <- do.call(rbind, lapply(key_genes, function(g) {
  pct <- round(100 * tapply(M[, g], sub[mp], mean), 1)
  p   <- if (sum(M[, g]) >= 3)
    fisher.test(table(sub[mp], M[, g]), simulate.p.value = TRUE, B = 1e4)$p.value else NA
  data.frame(gene = g, t(pct), overall_pct = round(100 * mean(M[, g]), 1), p = p)
}))
mut_tab$p_BH <- p.adjust(mut_tab$p, "BH")
mut_tab <- mut_tab[order(mut_tab$p), ]
cat("\n% of patients mutated per subtype (Fisher test, BH-adjusted):\n")
print(transform(mut_tab, p = signif(p, 2), p_BH = signif(p_BH, 2)), row.names = FALSE)
write.csv(mut_tab, file.path(out_dir, "mutation_frequencies.csv"), row.names = FALSE)

tmb <- as.numeric(table(factor(ml$patient, levels = mp)))
cat("\nNon-silent mutation count (TMB proxy), median per subtype:\n")
print(tapply(tmb, sub[mp], median))
cat("Kruskal-Wallis p =", signif(kruskal.test(tmb ~ sub[mp])$p.value, 3), "\n")

# Oncoplot (tile plot) of the top genes
top_g <- head(mut_tab$gene[order(-mut_tab$overall_pct)], 12)
onc <- expand.grid(patient = mp, gene = top_g, stringsAsFactors = FALSE)
onc$mutated  <- M[cbind(onc$patient, onc$gene)]
onc$subtype  <- sub[onc$patient]
ord <- mp[order(sub[mp], -rowSums(M[, top_g]))]
onc$patient  <- factor(onc$patient, levels = ord)
onc$gene     <- factor(onc$gene, levels = rev(top_g))
p_onc <- ggplot(onc, aes(patient, gene, fill = mutated)) + geom_tile() +
  facet_grid(~ subtype, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = c(`FALSE` = "grey92", `TRUE` = "firebrick")) +
  theme_minimal() + labs(x = "Patients", y = NULL, fill = "Mutated",
                         title = "Driver mutations by MOFA+ subtype") +
  theme(axis.text.x = element_blank(), panel.grid = element_blank())
ggsave(file.path(out_dir, "oncoplot_subtypes.pdf"), p_onc, width = 11, height = 5)

# =========================================================== 2. DIFFERENTIAL EXPRESSION
cat("\n================ 2. DIFFERENTIAL EXPRESSION ================\n")
design <- model.matrix(~ 0 + sub); colnames(design) <- lv
cons <- sapply(lv, function(s) paste0(s, " - (", paste(setdiff(lv, s), collapse = " + "),
                                      ")/", length(lv) - 1))
cm <- makeContrasts(contrasts = cons, levels = design); colnames(cm) <- lv

run_limma <- function(mat, label, n_show) {
  fit <- eBayes(contrasts.fit(lmFit(mat[, names(sub)], design), cm))
  res <- lapply(lv, function(s) {
    tt <- topTable(fit, coef = s, number = Inf, sort.by = "t")
    write.csv(tt, file.path(out_dir, paste0("DE_", label, "_", s, "_vs_rest.csv")))
    cat("\n", label, "-", s, "vs rest: top up-regulated\n")
    print(head(round(tt[tt$adj.P.Val < 0.05, c("logFC", "t", "adj.P.Val")], 3), n_show))
    tt
  })
  setNames(res, lv)
}
de_rna  <- run_limma(rna,  "mRNA",    10)
de_prot <- run_limma(rppa, "protein", 6)

# =========================================================== 3. PATHWAYS (Hallmark GSEA)
cat("\n================ 3. HALLMARK PATHWAYS ================\n")
hs <- tryCatch(msigdbr(species = "Homo sapiens", collection = "H"),
               error = function(e) msigdbr(species = "Homo sapiens", category = "H"))
t2g <- unique(as.data.frame(hs[, c("gs_name", "gene_symbol")]))

gsea_res <- lapply(lv, function(s) {
  tt <- de_rna[[s]]; r <- tt$t; names(r) <- rownames(tt)
  r <- sort(r[!is.na(r) & !duplicated(names(r))], decreasing = TRUE)
  g <- GSEA(r, TERM2GENE = t2g, pvalueCutoff = 1, minGSSize = 15, maxGSSize = 500,
            seed = TRUE, verbose = FALSE)
  df <- as.data.frame(g)[, c("ID", "NES", "p.adjust")]
  df$subtype <- s
  cat("\n", s, ": top enriched (FDR < 0.05)\n")
  sig <- df[df$p.adjust < 0.05, ]
  print(head(sig[order(-sig$NES), c("ID", "NES", "p.adjust")], 5), row.names = FALSE)
  print(head(sig[order(sig$NES),  c("ID", "NES", "p.adjust")], 5), row.names = FALSE)
  df
})
gsea_all <- do.call(rbind, gsea_res)
write.csv(gsea_all, file.path(out_dir, "hallmark_gsea_by_subtype.csv"), row.names = FALSE)

sig_paths <- unique(gsea_all$ID[gsea_all$p.adjust < 0.05])
hm <- gsea_all[gsea_all$ID %in% sig_paths, ]
hm$ID  <- sub("^HALLMARK_", "", hm$ID)
hm$sig <- ifelse(hm$p.adjust < 0.05, "*", "")
p_hm <- ggplot(hm, aes(subtype, ID, fill = NES)) + geom_tile(colour = "white") +
  geom_text(aes(label = sig)) +
  scale_fill_gradient2(low = "steelblue", mid = "white", high = "firebrick") +
  theme_minimal() + labs(x = NULL, y = NULL, title = "Hallmark pathways by subtype (* FDR < 0.05)")
ggsave(file.path(out_dir, "hallmark_heatmap.pdf"), p_hm,
       width = 7, height = max(4, 0.25 * length(sig_paths) + 1.5))

# =========================================================== 4. FACTOR WEIGHTS
cat("\n================ 4. TOP FEATURES OF FACTORS 3 AND 4 ================\n")
for (f in c("Factor3", "Factor4")) for (v in c("mRNA", "Protein")) {
  w <- get_weights(mofa, views = v, factors = f)[[1]][, 1]
  names(w) <- sub(paste0("_", v, "$"), "", names(w))
  w <- sort(w)
  cat("\n", f, "-", v, "\n  negative:", paste(names(head(w, 8)), collapse = ", "),
      "\n  positive:", paste(names(rev(tail(w, 8))), collapse = ", "), "\n")
}

# =========================================================== 5. MARKER PANEL
cat("\n================ 5. MARKER PANEL (mean z-score per subtype) ================\n")
markers <- c("NKX2-1", "SFTPC", "SFTPB", "NAPSA",          # terminal respiratory unit
             "MKI67", "TOP2A", "CCNB1",                     # proliferation
             "PTPRC", "CD8A", "CD274",                      # immune
             "NQO1", "AKR1C1", "TXNRD1",                    # NRF2 / KEAP1 pathway
             "EGFR", "KRT5")
markers <- intersect(markers, rownames(rna))
zm <- t(scale(t(rna[markers, names(sub)])))
mk <- sapply(lv, function(s) rowMeans(zm[, sub == s, drop = FALSE], na.rm = TRUE))
print(round(mk, 2))
write.csv(round(mk, 3), file.path(out_dir, "marker_panel_zscores.csv"))

cat("\nDone. Outputs in:", out_dir, "\n")
