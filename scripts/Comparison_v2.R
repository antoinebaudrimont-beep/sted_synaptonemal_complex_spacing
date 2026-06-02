# ============================================================
# Comparison_v2.R  —  WT vs Mutant SC spacing comparison (STED)
# ============================================================
#
# This version includes:
#  - Colored plots (WT blue, MUT red)
#  - Domain/run detection with WT-derived threshold
#  - Correct BLOCK-LABEL permutation tests for run/domain metrics
#    (preserves local contiguity within blocks, but allows WT/MUT labels to swap)
#  - Console progress bars for permutation tests
#
# ============================================================

# -----------------------
# USER SETTINGS
# -----------------------
wt_file  <- file.choose()   # choose WT metrics: twoGauss_peak_metrics__<image>.txt
mut_file <- file.choose()   # choose MUT metrics: twoGauss_peak_metrics__<image>.txt

# Geometry / scaling along Y (edit to your acquisition)
y_step_nm <- 20

# Domain detection parameters
min_domain_len_profiles <- 3

# Threshold definition:
threshold_method <- "mean_minus_2sd"  # or "percentile"
wt_percentile <- 0.025

# Permutation test settings
n_perm <- 20000
set.seed(1)

# Block size for domain/run permutation tests (5 profiles = 100 nm if y_step_nm=20)
block_size <- 5

# Show progress bars (TRUE/FALSE)
show_progress <- TRUE

# -----------------------
# PROGRESS BAR HELPER
# -----------------------
make_progress_bar <- function(n, label = "Progress", enabled = TRUE) {
  if (!enabled) {
    return(list(update = function(i) invisible(NULL),
                close  = function() invisible(NULL)))
  }
  cat(paste0(label, "\n"))
  pb <- txtProgressBar(min = 0, max = n, style = 3)
  list(
    update = function(i) setTxtProgressBar(pb, i),
    close  = function() { close(pb); cat("\n") }
  )
}

# -----------------------
# HELPERS
# -----------------------
read_metrics <- function(path) {
  df <- read.table(path, header = TRUE, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)
  df <- df[df$fit_ok == TRUE, ]
  if (!("peak_position_diff_nm" %in% colnames(df))) {
    stop("File does not contain peak_position_diff_nm. Use Fitting_v2.R outputs.")
  }
  df
}

extract_tag_from_metrics_filename <- function(path) {
  b <- basename(path)
  # Expect: twoGauss_peak_metrics__<tag>.txt
  tag <- sub("^twoGauss_peak_metrics__", "", b)
  tag <- sub("\\.txt$", "", tag)
  tag
}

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
      max_domain_size_nm = 0,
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
    max_domain_size_nm = max(dom$length_nm),
    compressed_fraction = mean(is_comp),
    compressed_length_nm = sum(is_comp) * y_step_nm
  )
}

# -----------------------
# PERMUTATION TESTS (mean & fraction)
# -----------------------
perm_test_mean <- function(x, y, n_perm, show_progress = TRUE) {
  obs <- mean(y) - mean(x)
  pool <- c(x, y)
  nx <- length(x); ny <- length(y)
  cnt <- 0L
  
  pb <- make_progress_bar(n_perm, label = "Permutation test: mean shift", enabled = show_progress)
  for (i in seq_len(n_perm)) {
    idx <- sample.int(nx + ny, nx, replace = FALSE)
    x2 <- pool[idx]
    y2 <- pool[-idx]
    if (abs(mean(y2) - mean(x2)) >= abs(obs)) cnt <- cnt + 1L
    pb$update(i)
  }
  pb$close()
  (cnt + 1) / (n_perm + 1)
}

perm_test_frac <- function(x, y, thr, n_perm, show_progress = TRUE) {
  obs <- mean(y < thr) - mean(x < thr)
  pool <- c(x, y)
  nx <- length(x); ny <- length(y)
  cnt <- 0L
  
  pb <- make_progress_bar(n_perm, label = "Permutation test: compressed fraction", enabled = show_progress)
  for (i in seq_len(n_perm)) {
    idx <- sample.int(nx + ny, nx, replace = FALSE)
    x2 <- pool[idx]
    y2 <- pool[-idx]
    if (abs(mean(y2 < thr) - mean(x2 < thr)) >= abs(obs)) cnt <- cnt + 1L
    pb$update(i)
  }
  pb$close()
  (cnt + 1) / (n_perm + 1)
}

# -----------------------
# BLOCK-LABEL PERMUTATION FOR DOMAIN/RUN METRICS
# -----------------------
make_blocks <- function(v, block_size = 5) {
  split(v, ceiling(seq_along(v) / block_size))
}

fill_to_length <- function(blocks, target_len) {
  out <- numeric(0)
  i <- 1
  while (length(out) < target_len && i <= length(blocks)) {
    out <- c(out, blocks[[i]])
    i <- i + 1
  }
  out <- out[seq_len(target_len)]
  list(vec = out, next_index = i)
}

perm_test_domains_label_block <- function(x, y, thr, min_len, y_step_nm, n_perm,
                                          block_size = 5,
                                          metric = c("n_domains", "mean_domain_size_nm", "max_domain_size_nm"),
                                          show_progress = TRUE) {
  metric <- match.arg(metric)
  
  mx <- domain_metrics(x, thr, min_len, y_step_nm)
  my <- domain_metrics(y, thr, min_len, y_step_nm)
  obs <- switch(metric,
                n_domains = my$n_domains - mx$n_domains,
                mean_domain_size_nm = my$mean_domain_size_nm - mx$mean_domain_size_nm,
                max_domain_size_nm = my$max_domain_size_nm - mx$max_domain_size_nm
  )
  
  blocks_all <- c(make_blocks(x, block_size), make_blocks(y, block_size))
  nx <- length(x); ny <- length(y)
  
  pb <- make_progress_bar(
    n_perm,
    label = paste0("BLOCK-LABEL permutation: ", metric, "  (block_size=", block_size, ")"),
    enabled = show_progress
  )
  
  cnt <- 0L
  for (i in seq_len(n_perm)) {
    blocks_shuf <- sample(blocks_all, size = length(blocks_all), replace = FALSE)
    
    wt_fill <- fill_to_length(blocks_shuf, nx)
    x2 <- wt_fill$vec
    
    remaining <- blocks_shuf[wt_fill$next_index:length(blocks_shuf)]
    mut_fill <- fill_to_length(remaining, ny)
    y2 <- mut_fill$vec
    
    mx2 <- domain_metrics(x2, thr, min_len, y_step_nm)
    my2 <- domain_metrics(y2, thr, min_len, y_step_nm)
    
    stat <- switch(metric,
                   n_domains = my2$n_domains - mx2$n_domains,
                   mean_domain_size_nm = my2$mean_domain_size_nm - mx2$mean_domain_size_nm,
                   max_domain_size_nm = my2$max_domain_size_nm - mx2$max_domain_size_nm
    )
    
    if (abs(stat) >= abs(obs)) cnt <- cnt + 1L
    pb$update(i)
  }
  
  pb$close()
  (cnt + 1) / (n_perm + 1)
}

# -----------------------
# LOAD DATA
# -----------------------
wt  <- read_metrics(wt_file)
mut <- read_metrics(mut_file)

wt_dist  <- wt$peak_position_diff_nm
mut_dist <- mut$peak_position_diff_nm

wt_tag <- extract_tag_from_metrics_filename(wt_file)
mut_tag <- extract_tag_from_metrics_filename(mut_file)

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
cat("Threshold (compressed) =", thr, "nm\n")
cat("WT fraction below threshold =", mean(wt_dist < thr), "\n")

# -----------------------
# DOMAIN METRICS
# -----------------------
wt_m  <- domain_metrics(wt_dist,  thr, min_domain_len_profiles, y_step_nm)
mut_m <- domain_metrics(mut_dist, thr, min_domain_len_profiles, y_step_nm)

# -----------------------
# P-VALUES
# -----------------------
p_perm_mean  <- perm_test_mean(wt_dist, mut_dist, n_perm, show_progress = show_progress)
p_wilcox     <- wilcox.test(mut_dist, wt_dist)$p.value
p_perm_frac  <- perm_test_frac(wt_dist, mut_dist, thr, n_perm, show_progress = show_progress)

p_perm_ndom   <- perm_test_domains_label_block(wt_dist, mut_dist, thr, min_domain_len_profiles, y_step_nm, n_perm,
                                               block_size = block_size, metric = "n_domains",
                                               show_progress = show_progress)
p_perm_msize  <- perm_test_domains_label_block(wt_dist, mut_dist, thr, min_domain_len_profiles, y_step_nm, n_perm,
                                               block_size = block_size, metric = "mean_domain_size_nm",
                                               show_progress = show_progress)
p_perm_maxdom <- perm_test_domains_label_block(wt_dist, mut_dist, thr, min_domain_len_profiles, y_step_nm, n_perm,
                                               block_size = block_size, metric = "max_domain_size_nm",
                                               show_progress = show_progress)

# -----------------------
# OUTPUT FILENAMES
# -----------------------
prefix <- paste0("WT-", wt_tag, "__MUT-", mut_tag)

out_summary <- paste0("summary_stats__", prefix, ".txt")
out_domains <- paste0("domain_table__", prefix, ".txt")
out_pvals   <- paste0("pvalues__", prefix, ".txt")
out_plots   <- paste0("plots__", prefix, ".pdf")

# -----------------------
# WRITE TABLES
# -----------------------
wt_domains_per_100  <- wt_m$n_domains  / length(wt_dist)  * 100
mut_domains_per_100 <- mut_m$n_domains / length(mut_dist) * 100

wt_len_um  <- length(wt_dist)  * y_step_nm / 1000
mut_len_um <- length(mut_dist) * y_step_nm / 1000
wt_domains_per_um  <- if (wt_len_um  > 0) wt_m$n_domains  / wt_len_um  else NA_real_
mut_domains_per_um <- if (mut_len_um > 0) mut_m$n_domains / mut_len_um else NA_real_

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
  domains_per_100_profiles = c(wt_domains_per_100, mut_domains_per_100),
  domains_per_um = c(wt_domains_per_um, mut_domains_per_um),
  
  mean_domain_size_profiles = c(wt_m$mean_domain_size_profiles, mut_m$mean_domain_size_profiles),
  mean_domain_size_nm = c(wt_m$mean_domain_size_nm, mut_m$mean_domain_size_nm),
  
  max_domain_size_nm = c(wt_m$max_domain_size_nm, mut_m$max_domain_size_nm)
)
write.table(summary_tbl, out_summary, sep = "\t", quote = FALSE, row.names = FALSE)

# Domain table
if (nrow(wt_m$domains) == 0 && nrow(mut_m$domains) == 0) {
  domain_tbl <- data.frame(group=character(), start=integer(), end=integer(),
                           length_profiles=integer(), length_nm=numeric())
} else {
  domain_tbl <- rbind(
    cbind(group = "WT",  wt_m$domains),
    cbind(group = "MUT", mut_m$domains)
  )
}
write.table(domain_tbl, out_domains, sep = "\t", quote = FALSE, row.names = FALSE)

# P-values table
p_tbl <- data.frame(
  test = c(
    "Permutation: mean(MUT)-mean(WT)",
    "Wilcoxon rank-sum (MUT vs WT)",
    "Permutation: compressed_fraction(MUT)-compressed_fraction(WT)",
    paste0("BLOCK-LABEL perm: n_domains(MUT)-n_domains(WT) [block_size=", block_size, "]"),
    paste0("BLOCK-LABEL perm: mean_domain_size_nm(MUT)-mean_domain_size_nm(WT) [block_size=", block_size, "]"),
    paste0("BLOCK-LABEL perm: max_domain_size_nm(MUT)-max_domain_size_nm(WT) [block_size=", block_size, "]")
  ),
  p_value = c(p_perm_mean, p_wilcox, p_perm_frac, p_perm_ndom, p_perm_msize, p_perm_maxdom)
)
write.table(p_tbl, out_pvals, sep = "\t", quote = FALSE, row.names = FALSE)

# -----------------------
# PLOTS
# -----------------------
pdf(out_plots, width = 7, height = 5)

# (1) WT trace (blue)
plot(wt_dist, type="l", lwd=2, col="blue",
     xlab="Profile (index along SC segment)", ylab="SC spacing (nm) = mu2 - mu1",
     main=paste0("WT distance trace (", wt_tag, ")"))
abline(h=thr, lty=2, col="black")

# (2) MUT trace (red)
plot(mut_dist, type="l", lwd=2, col="red",
     xlab="Profile (index along SC segment)", ylab="SC spacing (nm) = mu2 - mu1",
     main=paste0("Mutant distance trace (", mut_tag, ")"))
abline(h=thr, lty=2, col="black")

# (3) Distribution overlay with colors
hist(wt_dist, breaks=20, freq=FALSE,
     col=rgb(0,0,1,0.25), border=NA,
     xlab="SC spacing (nm)", main="Distance distributions (WT vs MUT)")
hist(mut_dist, breaks=20, freq=FALSE,
     col=rgb(1,0,0,0.25), border=NA, add=TRUE)
lines(density(wt_dist), lwd=3, col="blue")
lines(density(mut_dist), lwd=3, col="red")
abline(v=thr, lty=2, lwd=2, col="black")
legend("topright",
       legend=c("WT", "Mutant", "Threshold"),
       col=c("blue","red","black"),
       lwd=c(3,3,2),
       lty=c(1,1,2),
       bty="n")

# (4) Compressed masks
plot(as.integer(wt_m$is_compressed), type="s", ylim=c(-0.2,1.2),
     xlab="Profile (index along SC segment)", ylab=paste0("Compressed (< ", signif(thr,4)," nm)"),
     main=paste0("WT compressed segments (min len = ", min_domain_len_profiles, ")"))
plot(as.integer(mut_m$is_compressed), type="s", ylim=c(-0.2,1.2),
     xlab="Profile (index along SC segment)", ylab=paste0("Compressed (< ", signif(thr,4)," nm)"),
     main=paste0("MUT compressed segments (min len = ", min_domain_len_profiles, ")"))

# (5) Boxplot
boxplot(list(WT=wt_dist, MUT=mut_dist),
        ylab="SC spacing (nm)",
        main="WT vs Mutant")
abline(h=thr, lty=2, col="black")

dev.off()

# -----------------------
# CONSOLE SUMMARY
# -----------------------
cat("\n=== WT tag ===\n", wt_tag, "\n", sep="")
cat("=== MUT tag ===\n", mut_tag, "\n", sep="")
cat("\n=== Compression threshold ===\n")
cat("thr =", thr, "nm\n")

cat("\n=== Summary table ===\n")
print(summary_tbl)

cat("\n=== P-values ===\n")
print(p_tbl)

cat("\nWrote outputs:\n")
cat("  ", out_summary, "\n")
cat("  ", out_domains, "\n")
cat("  ", out_pvals, "\n")
cat("  ", out_plots, "\n")