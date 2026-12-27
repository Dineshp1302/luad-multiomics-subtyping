
# 05_figures.R
# Day 6: final figures (PDF + 300-dpi PNG) from saved results.
# Standalone: reads outputs of scripts 01-04 from disk.

# survminer is not used here: on Explorer it mixes system and personal library
# versions (ggpubr needs a newer dplyr than the system one). The KM plot is
# drawn with survival + ggplot2 directly instead.
suppressPackageStartupMessages({
  library(survival); library(ggplot2)
  library(RaggedExperiment); library(GenomicRanges)
  library(MOFA2)
})

CANCER   <- "LUAD"
user     <- Sys.getenv("USER")
proj_dir <- file.path("/scratch", user, "multiomics", CANCER)
bio_dir  <- file.path(proj_dir, "biology")
fig_dir  <- file.path(proj_dir, "figures"); dir.create(fig_dir, showWarnings = FALSE)

labs_sub <- c(S1 = "S1 Differentiated", S2 = "S2 Immune-inflamed",
              S3 = "S3 Proliferative",  S4 = "S4 KRAS/STK11")
cols_lab <- setNames(c("#4C9F70", "#3A78B5", "#D1495B", "#E3A33B"), labs_sub)
theme_set(theme_minimal(base_size = 12) +
            theme(panel.grid.minor = element_blank(),
                  plot.title = element_text(face = "bold")))

save_fig <- function(p, name, w, h) {
  ggsave(file.path(fig_dir, paste0(name, ".pdf")), p, width = w, height = h)
  tryCatch(ggsave(file.path(fig_dir, paste0(name, ".png")), p, width = w, height = h, dpi = 300),
           error = function(e) message("PNG skipped for ", name, ": ", e$message))
  cat("Saved", name, "\n")
}

st <- read.csv(file.path(proj_dir, "final_subtypes_k4.csv"))
st$subtype_lab <- factor(labs_sub[st$subtype], levels = labs_sub)
mofa  <- load_model(file.path(proj_dir, "mofa_model.hdf5"))
vexp  <- get_variance_explained(mofa)
r2    <- vexp$r2_per_factor[[1]]
r2tot <- vexp$r2_total[[1]]
keep  <- rownames(r2)[rowSums(r2 >= 2) >= 2 | apply(r2, 1, max) >= 5]

# ------------------------------------------------ Fig 1: workflow
wf <- data.frame(x = 1:6, label = c(
  "TCGA-LUAD\n317 primary\ntumours",
  "4 omics layers\nRNA-seq, methylation,\ncopy number, RPPA",
  "Preprocessing\ntop-variance features,\nX/Y genes removed",
  "MOFA+\n15 factors,\n7 informative",
  "Clustering\nk-means, k = 4\n(blind to outcome)",
  "Characterisation\nsurvival, mutations,\nexpression, pathways"))
p1 <- ggplot(wf, aes(x, 1)) +
  geom_tile(width = 0.85, height = 0.7, fill = "#EEF3F8", colour = "#2C5F8A", linewidth = 0.6) +
  geom_text(aes(label = label), size = 3.4, lineheight = 0.95) +
  geom_segment(data = data.frame(x = 1:5 + 0.43, xend = 2:6 - 0.43),
               aes(x = x, xend = xend, y = 1, yend = 1),
               arrow = arrow(length = unit(0.15, "cm")), colour = "#2C5F8A") +
  theme_void() + labs(title = "Study workflow") +
  theme(plot.title = element_text(face = "bold", hjust = 0.02))
save_fig(p1, "Fig1_workflow", 14, 2.6)

# ------------------------------------------------ Fig 2: variance explained
vd <- as.data.frame(as.table(r2)); names(vd) <- c("factor", "view", "r2")
flab <- setNames(ifelse(rownames(r2) %in% keep, paste0(rownames(r2), " *"), rownames(r2)), rownames(r2))
vd$factor <- factor(flab[as.character(vd$factor)], levels = rev(flab))
p2a <- ggplot(vd, aes(view, factor, fill = r2)) + geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.1f", r2)), size = 3) +
  scale_fill_gradient(low = "white", high = "#2C5F8A", name = "% variance") +
  labs(x = NULL, y = NULL, title = "Variance explained by each MOFA+ factor",
       caption = "* factors used for clustering")
save_fig(p2a, "Fig2a_variance_per_factor", 6.5, 6.5)
p2b <- ggplot(data.frame(view = names(r2tot), r2 = as.numeric(r2tot)),
              aes(reorder(view, -r2), r2)) +
  geom_col(fill = "#2C5F8A", width = 0.6) +
  geom_text(aes(label = sprintf("%.1f%%", r2)), vjust = -0.4, size = 3.5) +
  labs(x = NULL, y = "% variance explained", title = "Total variance explained per layer") +
  ylim(0, max(r2tot) * 1.15)
save_fig(p2b, "Fig2b_variance_total", 5, 4)

# ------------------------------------------------ Fig 3: factor space
p3a <- ggplot(st, aes(Factor1, Factor2, colour = subtype_lab)) + geom_point(size = 2, alpha = 0.8) +
  scale_colour_manual(values = cols_lab, name = NULL) +
  labs(x = "Factor 1 (global methylation; high = hypomethylated)",
       y = "Factor 2 (copy-number burden)", title = "Patients in MOFA+ factor space")
save_fig(p3a, "Fig3a_factor1_vs_factor2", 7.5, 5.5)
p3b <- ggplot(st, aes(Factor3, Factor4, colour = subtype_lab)) + geom_point(size = 2, alpha = 0.8) +
  scale_colour_manual(values = cols_lab, name = NULL) +
  labs(x = "Factor 3", y = "Factor 4", title = "Patients in MOFA+ factor space")
save_fig(p3b, "Fig3b_factor3_vs_factor4", 7.5, 5.5)

# ------------------------------------------------ Fig 4: top up-regulated genes per subtype
rna <- readRDS(file.path(proj_dir, "rna_all_genes_noXY.rds"))
top_genes <- unique(unlist(lapply(names(labs_sub), function(s) {
  tt <- read.csv(file.path(bio_dir, paste0("DE_mRNA_", s, "_vs_rest.csv")), row.names = 1)
  tt <- tt[tt$adj.P.Val < 0.05 & tt$logFC > 0, ]
  head(rownames(tt)[order(-tt$t)], 10)
})))
pts <- st$patient[order(st$subtype)]
z <- t(scale(t(rna[top_genes, pts]))); z[z > 2.5] <- 2.5; z[z < -2.5] <- -2.5
hd <- data.frame(gene = rep(top_genes, times = length(pts)),
                 patient = rep(pts, each = length(top_genes)), z = as.vector(z))
hd$subtype_lab <- st$subtype_lab[match(hd$patient, st$patient)]
hd$gene    <- factor(hd$gene, levels = rev(top_genes))
hd$patient <- factor(hd$patient, levels = pts)
p4 <- ggplot(hd, aes(patient, gene, fill = z)) + geom_raster() +
  facet_grid(~ subtype_lab, scales = "free_x", space = "free_x") +
  scale_fill_gradient2(low = "#3A78B5", mid = "white", high = "#D1495B", name = "z-score",
                       na.value = "grey85") +
  labs(x = "Patients", y = NULL, title = "Top up-regulated genes per subtype (vs all others)") +
  theme(axis.text.x = element_blank(), panel.grid = element_blank(),
        axis.text.y = element_text(size = 7), strip.text = element_text(face = "bold"))
save_fig(p4, "Fig4_top_genes_heatmap", 11, 8)

# ------------------------------------------------ Fig 5: Kaplan-Meier
ds  <- st[!is.na(st$os_time) & st$os_time > 0 & !is.na(st$os_event), ]
fit <- survfit(Surv(os_time, os_event) ~ subtype_lab, data = ds)
strata_lab <- sub("^subtype_lab=", "", names(fit$strata))
km_df <- data.frame(time = fit$time, surv = fit$surv, n.censor = fit$n.censor,
                    group = rep(strata_lab, fit$strata))
km_df <- rbind(data.frame(time = 0, surv = 1, n.censor = 0, group = strata_lab), km_df)
km_df$group <- factor(km_df$group, levels = labs_sub)
km_df <- km_df[order(km_df$group, km_df$time), ]

lr   <- survdiff(Surv(os_time, os_event) ~ subtype_lab, data = ds)
p_lr <- pchisq(lr$chisq, df = length(lr$n) - 1, lower.tail = FALSE)

times <- seq(0, 120, 24)
sr    <- summary(fit, times = times, extend = TRUE)
risk  <- data.frame(time = sr$time, n = sr$n.risk,
                    group = factor(sub("^subtype_lab=", "", sr$strata), levels = labs_sub))
risk$y <- -0.13 - 0.07 * (as.integer(risk$group) - 1)

p5 <- ggplot(km_df, aes(time, surv, colour = group)) +
  geom_step(linewidth = 0.8) +
  geom_point(data = km_df[km_df$n.censor > 0, ], shape = 3, size = 1.4) +
  annotate("segment", x = 0, xend = 120, y = -0.04, yend = -0.04, colour = "grey70") +
  annotate("text", x = 0, y = -0.07, label = "Number at risk", hjust = 0, size = 3.2,
           fontface = "bold") +
  geom_text(data = risk, aes(x = time, y = y, label = n), size = 3.2, show.legend = FALSE) +
  annotate("text", x = 3, y = 0.06, hjust = 0, size = 3.8,
           label = sprintf("Log-rank p = %.2f", p_lr)) +
  scale_colour_manual(values = cols_lab, name = NULL) +
  scale_x_continuous(breaks = times) +
  scale_y_continuous(breaks = seq(0, 1, 0.25)) +
  coord_cartesian(xlim = c(0, 120), ylim = c(-0.36, 1), clip = "off") +
  labs(x = "Months", y = "Overall survival probability",
       title = "Overall survival by MOFA+ subtype") +
  theme(legend.position = "top")
save_fig(p5, "Fig5_KM_overall_survival", 8, 6.5)

# ------------------------------------------------ Fig 6: Cox forest plot
hr <- read.csv(file.path(proj_dir, "cox_adjusted_k4.csv"))
term_names <- c(subtypeS2 = "S2 Immune-inflamed vs S1", subtypeS3 = "S3 Proliferative vs S1",
                subtypeS4 = "S4 KRAS/STK11 vs S1", stageII = "Stage II vs I",
                `stageIII-IV` = "Stage III-IV vs I", age = "Age (per year)", sexmale = "Male vs female")
hr$term_lab <- ifelse(hr$term %in% names(term_names), term_names[hr$term], hr$term)
hr$term_lab <- factor(hr$term_lab, levels = rev(hr$term_lab))
hr$txt <- sprintf("%.2f (%.2f-%.2f)  p = %s", hr$HR, hr$lower95, hr$upper95, signif(hr$p, 2))
xmax <- max(hr$upper95)
p6 <- ggplot(hr, aes(HR, term_lab)) + geom_vline(xintercept = 1, linetype = 2, colour = "grey50") +
  geom_errorbar(aes(xmin = lower95, xmax = upper95), width = 0.2, orientation = "y") +
  geom_point(size = 2.5, colour = "#2C5F8A") +
  geom_text(aes(x = xmax * 1.3, label = txt), hjust = 0, size = 3.3) +
  scale_x_log10(limits = c(min(hr$lower95) * 0.9, xmax * 6)) +
  labs(x = "Hazard ratio (log scale, 95% CI)", y = NULL,
       title = "Adjusted Cox model for overall survival")
save_fig(p6, "Fig6_cox_forest", 9, 4.5)

# ------------------------------------------------ Fig 7: oncoplot
mut <- readRDS(file.path(proj_dir, "mutations_raw.rds"))
gr  <- unlist(as(mut, "GRangesList")); mc <- as.data.frame(mcols(gr))
nonsilent <- c("Missense_Mutation", "Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins",
               "Splice_Site", "In_Frame_Del", "In_Frame_Ins", "Nonstop_Mutation",
               "Translation_Start_Site")
ml <- data.frame(patient = substr(names(gr), 1, 12), gene = mc$Hugo_Symbol)[mc$Variant_Classification %in% nonsilent, ]
mp <- intersect(st$patient, unique(substr(colnames(mut), 1, 12)))
mf <- read.csv(file.path(bio_dir, "mutation_frequencies.csv"))
genes_show <- c("TP53", "KRAS", "STK11", "KEAP1", "EGFR", "NF1", "SMARCA4", "MET", "BRAF")
genes_show <- genes_show[order(-mf$overall_pct[match(genes_show, mf$gene)])]
glab <- setNames(sprintf("%s (FDR %s)", genes_show,
                         formatC(mf$p_BH[match(genes_show, mf$gene)], format = "g", digits = 2)), genes_show)
M <- sapply(genes_show, function(g) mp %in% ml$patient[ml$gene == g]); rownames(M) <- mp
sub_mp <- st$subtype[match(mp, st$patient)]
ord <- mp[order(sub_mp, -rowSums(M))]
onc <- expand.grid(patient = mp, gene = genes_show, stringsAsFactors = FALSE)
onc$mutated <- M[cbind(onc$patient, onc$gene)]
n_by <- table(sub_mp)
onc$facet <- factor(sprintf("%s\n(n = %d)", labs_sub[sub_mp[match(onc$patient, mp)]],
                            n_by[sub_mp[match(onc$patient, mp)]]),
                    levels = sprintf("%s\n(n = %d)", labs_sub, n_by[names(labs_sub)]))
onc$patient <- factor(onc$patient, levels = ord)
onc$gene    <- factor(glab[onc$gene], levels = rev(glab))
p7 <- ggplot(onc, aes(patient, gene, fill = mutated)) + geom_tile(colour = "white", linewidth = 0.1) +
  facet_grid(~ facet, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = c(`FALSE` = "grey92", `TRUE` = "grey20"), labels = c("No", "Yes"),
                    name = "Non-silent\nmutation") +
  labs(x = "Patients with mutation data", y = NULL, title = "Driver mutations by subtype") +
  theme(axis.text.x = element_blank(), panel.grid = element_blank(),
        strip.text = element_text(face = "bold"))
save_fig(p7, "Fig7_oncoplot", 11, 4.5)

# ------------------------------------------------ Fig 8: Hallmark pathways
gs <- read.csv(file.path(bio_dir, "hallmark_gsea_by_subtype.csv"))
gs$pathway <- gsub("_", " ", sub("^HALLMARK_", "", gs$ID))
sigp <- unique(gs$pathway[gs$p.adjust < 0.05])
m <- with(gs[gs$pathway %in% sigp, ], tapply(NES, list(pathway, subtype), mean))
m[is.na(m)] <- 0
top <- names(sort(apply(abs(m), 1, max), decreasing = TRUE))[seq_len(min(25, nrow(m)))]
ordp <- top[hclust(dist(m[top, ]))$order]
gd <- gs[gs$pathway %in% top, ]
gd$pathway <- factor(gd$pathway, levels = ordp)
gd$subtype_lab <- factor(labs_sub[gd$subtype], levels = labs_sub)
gd$star <- ifelse(gd$p.adjust < 0.05, "*", "")
lim <- max(abs(gd$NES))
p8 <- ggplot(gd, aes(subtype_lab, pathway, fill = NES)) + geom_tile(colour = "white") +
  geom_text(aes(label = star), vjust = 0.75) +
  scale_fill_gradient2(low = "#3A78B5", mid = "white", high = "#D1495B", limits = c(-lim, lim)) +
  labs(x = NULL, y = NULL, title = "Hallmark pathway enrichment (GSEA)",
       caption = "* FDR < 0.05; subtype vs all others") +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
save_fig(p8, "Fig8_hallmark_heatmap", 7.5, 8)

# ------------------------------------------------ Fig 9: marker panel
mk <- read.csv(file.path(bio_dir, "marker_panel_zscores.csv"), row.names = 1, check.names = FALSE)
cat_map <- c(`NKX2-1` = "Lung lineage", SFTPC = "Lung lineage", SFTPB = "Lung lineage",
             NAPSA = "Lung lineage", MKI67 = "Proliferation", TOP2A = "Proliferation",
             CCNB1 = "Proliferation", PTPRC = "Immune", CD8A = "Immune", CD274 = "Immune",
             NQO1 = "NRF2 pathway", AKR1C1 = "NRF2 pathway", TXNRD1 = "NRF2 pathway",
             EGFR = "Other", KRT5 = "Other")
md <- data.frame(gene = rep(rownames(mk), ncol(mk)), subtype = rep(colnames(mk), each = nrow(mk)),
                 z = as.vector(as.matrix(mk)))
md$category <- factor(cat_map[md$gene], levels = unique(cat_map))
md$gene <- factor(md$gene, levels = rev(rownames(mk)))
md$subtype_lab <- factor(labs_sub[md$subtype], levels = labs_sub)
p9 <- ggplot(md, aes(subtype_lab, gene, fill = z)) + geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.2f", z)), size = 3) +
  facet_grid(category ~ ., scales = "free_y", space = "free_y") +
  scale_fill_gradient2(low = "#3A78B5", mid = "white", high = "#D1495B", name = "Mean z") +
  labs(x = NULL, y = NULL, title = "Marker genes by subtype") +
  theme(axis.text.x = element_text(angle = 30, hjust = 1),
        strip.text.y = element_text(angle = 0, face = "bold"))
save_fig(p9, "Fig9_marker_panel", 7.5, 7)

# ------------------------------------------------ Supplementary: k selection
ksel <- read.csv(file.path(proj_dir, "k_selection.csv"))
kl <- rbind(data.frame(k = ksel$k, metric = "Silhouette width", value = ksel$silhouette),
            data.frame(k = ksel$k, metric = "Stability (mean ARI)", value = ksel$stability_ARI),
            data.frame(k = ksel$k, metric = "Smallest cluster (n)", value = ksel$smallest_cluster))
pS1 <- ggplot(kl, aes(k, value)) + geom_vline(xintercept = 4, linetype = 2, colour = "#D1495B") +
  geom_line(colour = "#2C5F8A") + geom_point(size = 2.5, colour = "#2C5F8A") +
  facet_wrap(~ metric, scales = "free_y") +
  labs(x = "Number of clusters (k)", y = NULL, title = "Choice of k (chosen k = 4, dashed)")
save_fig(pS1, "FigS1_k_selection", 10, 3.5)

cat("\nAll figures saved in:", fig_dir, "\n")
