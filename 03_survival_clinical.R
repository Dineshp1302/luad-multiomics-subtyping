
# 03_survival_clinical.R
# Day 4: assign final subtypes (k chosen in 02 without using survival),
# then Kaplan-Meier, adjusted Cox regression, clinical associations,
# and a k = 2 sensitivity analysis.

suppressPackageStartupMessages({
  library(MOFA2); library(survival); library(survminer); library(ggplot2)
})

CANCER   <- "LUAD"
proj_dir <- file.path("/scratch", Sys.getenv("USER"), "multiomics", CANCER)
FINAL_K  <- 4
set.seed(42)

# ---------------------------------------------------------- final subtypes
if (!exists("mofa")) mofa <- load_model(file.path(proj_dir, "mofa_model.hdf5"))
Z    <- get_factors(mofa, factors = "all")[[1]]
r2   <- get_variance_explained(mofa)$r2_per_factor[[1]]
keep <- rownames(r2)[rowSums(r2 >= 2) >= 2 | apply(r2, 1, max) >= 5]
Zs   <- Z[, keep, drop = FALSE]

make_subtypes <- function(Zs, k) {
  cl  <- kmeans(Zs, k, nstart = 100)$cluster
  ord <- names(sort(table(cl), decreasing = TRUE))      # S1 = largest
  s   <- factor(paste0("S", match(cl, ord)), levels = paste0("S", seq_len(k)))
  names(s) <- rownames(Zs); s
}
subtype <- make_subtypes(Zs, FINAL_K)
print(table(subtype))
cat("\nMean factor scores per subtype:\n")
agg <- aggregate(Zs, by = list(subtype = subtype), FUN = mean)
agg[-1] <- round(agg[-1], 2)
print(agg, row.names = FALSE)

# ---------------------------------------------------------- clinical data
clin <- readRDS(file.path(proj_dir, "clinical_raw.rds"))
clin <- clin[match(names(subtype), rownames(clin)), ]
num    <- function(x) suppressWarnings(as.numeric(as.character(x)))
getcol <- function(df, nm) if (nm %in% colnames(df)) df[[nm]] else rep(NA, nrow(df))

death <- num(getcol(clin, "days_to_death"))
fup   <- num(getcol(clin, "days_to_last_followup"))
d <- data.frame(
  patient  = names(subtype),
  subtype  = subtype,
  os_time  = ifelse(!is.na(death), death, fup) / 30.44,          # months
  os_event = num(getcol(clin, "vital_status")),
  age      = num(getcol(clin, "years_to_birth")),
  sex      = factor(getcol(clin, "gender")),
  stage_raw = as.character(getcol(clin, "pathologic_stage"))
)
st <- toupper(gsub("^stage\\s*|[ab]$", "", tolower(d$stage_raw)))
d$stage <- factor(ifelse(st %in% c("III", "IV"), "III-IV",
                         ifelse(st %in% c("I", "II"), st, NA)),
                  levels = c("I", "II", "III-IV"))

smoke_cols <- grep("pack|tobacco|smok", colnames(clin), value = TRUE, ignore.case = TRUE)
cat("\nSmoking-related columns available:", paste(smoke_cols, collapse = ", "), "\n")
if ("number_pack_years_smoked" %in% smoke_cols)
  d$pack_years <- num(clin$number_pack_years_smoked)

cat("\nMissing values per variable:\n")
print(colSums(is.na(d[, c("os_time", "os_event", "age", "sex", "stage")])))

write.csv(cbind(d, Zs), file.path(proj_dir, "final_subtypes_k4.csv"), row.names = FALSE)

# ---------------------------------------------------------- Kaplan-Meier
ds  <- d[!is.na(d$os_time) & d$os_time > 0 & !is.na(d$os_event), ]
fit <- survfit(Surv(os_time, os_event) ~ subtype, data = ds)
cat("\nPatients in survival analysis:", nrow(ds), " Deaths:", sum(ds$os_event), "\n")
print(survdiff(Surv(os_time, os_event) ~ subtype, data = ds))

cat("\nPairwise log-rank p-values (BH-adjusted):\n")
print(pairwise_survdiff(Surv(os_time, os_event) ~ subtype, data = ds,
                        p.adjust.method = "BH")$p.value)

pdf(file.path(proj_dir, "KM_subtypes_k4.pdf"), width = 8, height = 7)
print(ggsurvplot(fit, data = ds, pval = TRUE, risk.table = TRUE,
                 xlab = "Months", legend.title = "Subtype",
                 title = paste(CANCER, "MOFA+ integrative subtypes (k = 4)")))
dev.off()

# ---------------------------------------------------------- Cox models
dc <- ds[complete.cases(ds[, c("stage", "age", "sex")]), ]
cat("\nPatients with complete covariates for Cox:", nrow(dc), "\n")
cox_uni <- coxph(Surv(os_time, os_event) ~ subtype, data = dc)
cox_adj <- coxph(Surv(os_time, os_event) ~ subtype + stage + age + sex, data = dc)
cat("\n--- Adjusted Cox model ---\n"); print(summary(cox_adj))
cat("\nDoes subtype add information beyond stage, age, sex? (likelihood-ratio test)\n")
print(drop1(cox_adj, test = "Chisq"))

s  <- summary(cox_adj)
hr <- data.frame(term = rownames(s$conf.int), HR = s$conf.int[, 1],
                 lower95 = s$conf.int[, 3], upper95 = s$conf.int[, 4],
                 p = s$coefficients[, 5])
write.csv(hr, file.path(proj_dir, "cox_adjusted_k4.csv"), row.names = FALSE)

tryCatch({
  pdf(file.path(proj_dir, "Cox_forest_k4.pdf"), width = 9, height = 6)
  print(ggforest(cox_adj, data = dc)); dev.off()
}, error = function(e) { dev.off(); message("Forest plot skipped: ", e$message) })

# ---------------------------------------------------------- clinical associations
cat("\n--- Subtype vs stage ---\n"); tb <- table(d$subtype, d$stage); print(tb)
cat("Fisher p =", signif(fisher.test(tb, simulate.p.value = TRUE, B = 1e4)$p.value, 3), "\n")
cat("\n--- Subtype vs sex ---\n");   tb <- table(d$subtype, d$sex); print(tb)
cat("Fisher p =", signif(fisher.test(tb)$p.value, 3), "\n")
cat("\n--- Age by subtype ---\n")
print(round(tapply(d$age, d$subtype, median, na.rm = TRUE), 1))
cat("Kruskal-Wallis p =", signif(kruskal.test(age ~ subtype, data = d)$p.value, 3), "\n")
if (!is.null(d$pack_years)) {
  cat("\n--- Pack-years by subtype ---\n")
  print(round(tapply(d$pack_years, d$subtype, median, na.rm = TRUE), 1))
  cat("Kruskal-Wallis p =", signif(kruskal.test(pack_years ~ subtype, data = d)$p.value, 3), "\n")
}

# ---------------------------------------------------------- k = 2 sensitivity
sub2 <- make_subtypes(Zs, 2)
ds$subtype_k2 <- sub2[ds$patient]
cat("\n--- Sensitivity: k = 2 ---\n")
print(survdiff(Surv(os_time, os_event) ~ subtype_k2, data = ds))
pdf(file.path(proj_dir, "KM_subtypes_k2_sensitivity.pdf"), width = 8, height = 7)
print(ggsurvplot(survfit(Surv(os_time, os_event) ~ subtype_k2, data = ds),
                 data = ds, pval = TRUE, risk.table = TRUE, xlab = "Months",
                 legend.title = "Subtype", title = "Sensitivity analysis (k = 2)"))
dev.off()

cat("\nDone. Outputs in:", proj_dir, "\n")
