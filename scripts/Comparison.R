# ============================================================
# WT vs Mutant SC spacing comparison (STED)
# Outputs:
#  1) summary_stats.txt
#  2) domain_table.txt
#  3) pvalues.txt
#  4) plots.pdf
#
# What it computes:
#  • % compressed SC length
#  • number of compression domains
#  • mean domain size
#  • p-values (distance shift + compressed fraction + domain metrics)
# ============================================================

# -----------------------
# USER SETTINGS
# -----------------------
# Choose input files (the output from the two-Gaussian fit script)
wt_file  <- file.choose()   # choose WT "twoGauss_peak_metrics.txt"
mut_file <- file.choose()   # choose MUT "twoGauss_peak_metrics.txt"

# Geometry / scaling
y_step_nm <- 20             # nm per pixel along Y (set to your acquisition; use 20 if same as x)
min_domain_len_profiles <- 3 # minimum consecutive profiles to call a domain (reduce false positives)

# Threshold definition:
# Option A (recommended): WT mean - 2*SD  (about 2.5% tail if normal)
threshold_method <- "mean_minus_2sd"
# Option B: WT percentile, e.g. 2.5th percentile
wt_percentile <- 0.025

# P-value settings (permutation tests)
n_perm <- 20000             # increase if you want (20k is usually plenty)
set.seed(1)

# -----------------------
# HELPERS
# -----------------------
read_metrics <- function(path) {
  df <- read.table(path, header = TRUE, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)
  # keep only successful fits
  df <- df[df$fit_ok == TRUE, ]
  if (!("peak_position_diff_nm" %in% colnames(df))) {
    stop("File does not contain peak_position_diff_nm. Make sure you used the updated fitting code.")
  }
  df
}

# Find runs of TRUE in a logical vector, return domains (start/end indices)
find_domains <- function(is_compressed, min_len = 1) {
  r <- rle(is_compressed)
  ends <- cumsum(r$lengths)
  starts <- ends - r$lengths + 1
  dom <- data.frame(start = integer(), end = integer(), length_profiles = integer())
  for (i in seq_along(r$values)) {
    if (isTRUE(r$values[i]) && r$lengths[i] >= min_len) {
      dom <- rbind(dom, data.frame(
        start = starts[i],
        end = ends[i],
        length_profiles = r$lengths[i]
      ))
    }
  }
  dom
}

domain_metrics <- function(dist_nm, threshold, min_len, y_step_nm) {
  is_comp <- dist_nm < threshold
  dom <- find_domains(is_comp, min_len = min_len)
  if (nrow(dom) == 0) {
    return(list(
      is_compressed = is_comp,
      domains = dom,
      n_domains = 0,
      mean_domain_size_profiles = 0,
      mean_domain_size_nm = 0,
      compressed_fraction = mean(is_comp),
      compressed_length_nm = sum(is_comp) * y_step_nm
    ))
  }
  dom$length_nm <- dom$length_profiles * y_step_nm
  list(
    is_compressed = is_comp,
    domains = dom,
    n_domains = nrow(dom),
    mean_domain_size_profiles = mean(dom$length_profiles),
    mean_domain_size_nm = mean(dom$length_nm),
    compressed_fraction = mean(is_comp),
    compressed_length_nm = sum(is_comp) * y_step_nm
  )
}

# Permutation test for difference in means (two-sided)
perm_test_mean <- function(x, y, n_perm) {
  obs <- mean(y) - mean(x)
  pool <- c(x, y)
  nx <- length(x); ny <- length(y)
  cnt <- 0L
  for (i in seq_len(n_perm)) {
    idx <- sample.int(nx + ny, nx, replace = FALSE)
    x2 <- pool[idx]
    y2 <- pool[-idx]
    if (abs(mean(y2) - mean(x2)) >= abs(obs)) cnt <- cnt + 1L
  }
  (cnt + 1) / (n_perm + 1)
}

# Permutation test for difference in compressed fraction (two-sided)
perm_test_frac <- function(x, y, thr, n_perm) {
  fx <- mean(x < thr)
  fy <- mean(y < thr)
  obs <- fy - fx
  pool <- c(x, y)
  nx <- length(x); ny <- length(y)
  cnt <- 0L
  for (i in seq_len(n_perm)) {
    idx <- sample.int(nx + ny, nx, replace = FALSE)
    x2 <- pool[idx]
    y2 <- pool[-idx]
    if (abs(mean(y2 < thr) - mean(x2 < thr)) >= abs(obs)) cnt <- cnt + 1L
  }
  (cnt + 1) / (n_perm + 1)
}

# For domain counts and mean domain size, we do a conservative permutation:
# Shuffle labels, recompute domains within each label group.
perm_test_domains <- function(x, y, thr, min_len, y_step_nm, n_perm, metric = c("n_domains", "mean_domain_size_nm")) {
  metric <- match.arg(metric)
  pool <- c(x, y)
  nx <- length(x); ny <- length(y)
  
  mx <- domain_metrics(x, thr, min_len, y_step_nm)
  my <- domain_metrics(y, thr, min_len, y_step_nm)
  
  obs <- switch(metric,
                n_domains = my$n_domains - mx$n_domains,
                mean_domain_size_nm = my$mean_domain_size_nm - mx$mean_domain_size_nm
  )
  
  cnt <- 0L
  for (i in seq_len(n_perm)) {
    idx <- sample.int(nx + ny, nx, replace = FALSE)
    x2 <- pool[idx]
    y2 <- pool[-idx]
    mx2 <- domain_metrics(x2, thr, min_len, y_step_nm)
    my2 <- domain_metrics(y2, thr, min_len, y_step_nm)
    stat <- switch(metric,
                   n_domains = my2$n_domains - mx2$n_domains,
                   mean_domain_size_nm = my2$mean_domain_size_nm - mx2$mean_domain_size_nm
    )
    if (abs(stat) >= abs(obs)) cnt <- cnt + 1L
  }
  (cnt + 1) / (n_perm + 1)
}

# -----------------------
# LOAD DATA
# -----------------------
wt  <- read_metrics(wt_file)
mut <- read_metrics(mut_file)

wt_dist  <- wt$peak_position_diff_nm
mut_dist <- mut$peak_position_diff_nm

# -----------------------
# DEFINE COMPRESSION THRESHOLD FROM WT
# -----------------------
if (threshold_method == "mean_minus_2sd") {
  thr <- mean(wt_dist) - 2 * sd(wt_dist)
} else if (threshold_method == "percentile") {
  thr <- as.numeric(quantile(wt_dist, probs = wt_percentile, na.rm = TRUE))
} else {
  stop("threshold_method must be 'mean_minus_2sd' or 'percentile'")
}

# -----------------------
# DOMAIN METRICS
# -----------------------
wt_m  <- domain_metrics(wt_dist,  thr, min_domain_len_profiles, y_step_nm)
mut_m <- domain_metrics(mut_dist, thr, min_domain_len_profiles, y_step_nm)

# -----------------------
# BASIC STATS + P-VALUES
# -----------------------
# Distance shift (mean/median)
p_perm_mean <- perm_test_mean(wt_dist, mut_dist, n_perm)
p_wilcox <- wilcox.test(mut_dist, wt_dist)$p.value

# Compressed fraction difference
p_perm_frac <- perm_test_frac(wt_dist, mut_dist, thr, n_perm)

# Domain metrics
p_perm_ndom <- perm_test_domains(wt_dist, mut_dist, thr, min_domain_len_profiles, y_step_nm, n_perm, metric = "n_domains")
p_perm_msize <- perm_test_domains(wt_dist, mut_dist, thr, min_domain_len_profiles, y_step_nm, n_perm, metric = "mean_domain_size_nm")

# -----------------------
# WRITE OUTPUT FILES
# -----------------------
summary_tbl <- data.frame(
  group = c("WT", "MUT"),
  n_profiles = c(length(wt_dist), length(mut_dist)),
  mean_distance_nm = c(mean(wt_dist), mean(mut_dist)),
  sd_distance_nm = c(sd(wt_dist), sd(mut_dist)),
  median_distance_nm = c(median(wt_dist), median(mut_dist)),
  threshold_compressed_nm = c(thr, thr),
  
  compressed_fraction = c(wt_m$compressed_fraction, mut_m$compressed_fraction),
  compressed_length_nm = c(wt_m$compressed_length_nm, mut_m$compressed_length_nm),
  
  n_domains = c(wt_m$n_domains, mut_m$n_domains),
  mean_domain_size_profiles = c(wt_m$mean_domain_size_profiles, mut_m$mean_domain_size_profiles),
  mean_domain_size_nm = c(wt_m$mean_domain_size_nm, mut_m$mean_domain_size_nm)
)

write.table(summary_tbl, "summary_stats.txt", sep = "\t", quote = FALSE, row.names = FALSE)

domain_tbl <- rbind(
  cbind(group = "WT",  wt_m$domains),
  cbind(group = "MUT", mut_m$domains)
)
if (nrow(domain_tbl) == 0) {
  domain_tbl <- data.frame(group=character(), start=integer(), end=integer(), length_profiles=integer(), length_nm=numeric())
}
write.table(domain_tbl, "domain_table.txt", sep = "\t", quote = FALSE, row.names = FALSE)

p_tbl <- data.frame(
  test = c(
    "Permutation: mean(MUT)-mean(WT)",
    "Wilcoxon rank-sum (MUT vs WT)",
    "Permutation: compressed_fraction(MUT)-compressed_fraction(WT)",
    "Permutation: n_domains(MUT)-n_domains(WT)",
    "Permutation: mean_domain_size_nm(MUT)-mean_domain_size_nm(WT)"
  ),
  p_value = c(p_perm_mean, p_wilcox, p_perm_frac, p_perm_ndom, p_perm_msize)
)
write.table(p_tbl, "pvalues.txt", sep = "\t", quote = FALSE, row.names = FALSE)

# -----------------------
# PLOTS
# -----------------------
pdf("plots.pdf", width = 7, height = 5)

# (1) Distance vs profile index
plot(wt_dist, type="l", lwd=2,
     xlab="Profile (Y index)", ylab="Peak distance (nm)",
     main="WT distance trace")
abline(h=thr, lty=2)
plot(mut_dist, type="l", lwd=2,
     xlab="Profile (Y index)", ylab="Peak distance (nm)",
     main="Mutant distance trace")
abline(h=thr, lty=2)

# (2) Density / hist overlay
hist(wt_dist, breaks=20, freq=FALSE,
     xlab="Peak distance (nm)", main="Distance distributions (WT vs MUT)")
lines(density(wt_dist), lwd=2)
lines(density(mut_dist), lwd=2)
abline(v=thr, lty=2)

# (3) Compressed mask visualization
plot(as.integer(wt_m$is_compressed), type="s", ylim=c(-0.2,1.2),
     xlab="Profile (Y index)", ylab=paste0("Compressed (< ", signif(thr,4)," nm)"),
     main="WT compressed segments")
plot(as.integer(mut_m$is_compressed), type="s", ylim=c(-0.2,1.2),
     xlab="Profile (Y index)", ylab=paste0("Compressed (< ", signif(thr,4)," nm)"),
     main="Mutant compressed segments")

# (4) Summary boxplot
boxplot(list(WT=wt_dist, MUT=mut_dist),
        ylab="Peak distance (nm)",
        main="WT vs Mutant")
abline(h=thr, lty=2)

dev.off()

# -----------------------
# PRINT KEY RESULTS
# -----------------------
cat("\n=== Threshold (compressed) ===\n")
cat("thr =", thr, "nm\n")

cat("\n=== Summary ===\n")
print(summary_tbl)

cat("\n=== P-values ===\n")
print(p_tbl)

cat("\nWrote: summary_stats.txt, domain_table.txt, pvalues.txt, plots.pdf\n")