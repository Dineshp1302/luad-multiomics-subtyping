# 02_select_factors_and_k.R
# Select informative MOFA+ factors, then compare k = 2..5 using silhouette,
# subsampling stability (adjusted Rand index) and cluster sizes.
# Survival is NOT used here, so the choice of k is made blind to outcome.

suppressPackageStartupMessages({ library(MOFA2); library(cluster) })

CANCER   <- "LUAD"
proj_dir <- file.path("/scratch", Sys.getenv("USER"), "multiomics", CANCER)
set.seed(42)

if (!exists("mofa")) {
  mofa <- load_model(file.path(proj_dir, "mofa_model.hdf5"))
}
Z  <- get_factors(mofa, factors = "all")[[1]]
r2 <- get_variance_explained(mofa)$r2_per_factor[[1]]

# 1. Keep factors with >=2% variance in >=2 layers, or >=5% in any one layer
keep <- rownames(r2)[rowSums(r2 >= 2) >= 2 | apply(r2, 1, max) >= 5]
cat("Factors kept:", paste(keep, collapse = ", "), "\n\n")
Zs <- Z[, keep, drop = FALSE]

# 2. Adjusted Rand index (no extra packages needed)
ari <- function(a, b) {
  tab <- table(a, b); n <- sum(tab); s <- function(x) sum(choose(x, 2))
  idx <- s(tab); ai <- s(rowSums(tab)); bj <- s(colSums(tab))
  expct <- ai * bj / choose(n, 2); mx <- (ai + bj) / 2
  (idx - expct) / (mx - expct)
}

# 3. Compare k = 2..5
ks  <- 2:5
res <- lapply(ks, function(k) {
  full <- kmeans(Zs, k, nstart = 50)$cluster
  sil  <- mean(silhouette(full, dist(Zs))[, 3])
  stab <- replicate(50, {
    idx <- sample(nrow(Zs), round(0.8 * nrow(Zs)))
    ari(full[idx], kmeans(Zs[idx, ], k, nstart = 20)$cluster)
  })
  data.frame(k = k, silhouette = round(sil, 3),
             stability_ARI = round(mean(stab), 3),
             smallest_cluster = min(table(full)),
             sizes = paste(sort(table(full), decreasing = TRUE), collapse = "/"))
})
res <- do.call(rbind, res)
print(res, row.names = FALSE)
write.csv(res, file.path(proj_dir, "k_selection.csv"), row.names = FALSE)

# 4. Factor profiles for k = 2, 3, 4 (mean factor score per cluster)
for (k in 2:4) {
  cl <- kmeans(Zs, k, nstart = 50)$cluster
  cat("\n--- k =", k, ": mean factor scores per cluster ---\n")
  print(round(aggregate(Zs, by = list(cluster = cl), FUN = mean), 2), row.names = FALSE)
}
