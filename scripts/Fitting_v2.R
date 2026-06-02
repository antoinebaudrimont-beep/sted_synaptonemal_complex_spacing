# ============================================================
# Fitting_v2.R  —  Two-Gaussian peak fitting per Y-profile (STED)
# ============================================================
#
# Biological goal
# --------------
# For each y-profile (a line scan across the SC width), fit two Gaussians:
#   - left peak  : one lateral element
#   - right peak : the other lateral element
#
# The distance between lateral elements for that profile is:
#     peak_position_diff_nm = mu2_nm - mu1_nm
# where mu1 and mu2 are the Gaussian peak centers (in nm).
#
# What this script does
# ---------------------
# 1) Load a TIFF image and extract profiles along x for every y-row.
# 2) Convert x pixels to nm (default 20 nm/pixel; edit if needed).
# 3) Fit Gaussian #1 on the left half (x_pix 0..12)
# 4) Fit Gaussian #2 on the right half (x_pix 13..25)
# 5) Build a combined fitted curve (sum of both Gaussians) for the full x-range.
# 6) Write:
#     - profiles_twoGauss_fits__<image>.txt     (combined fits; x_pix, x_nm + one column per profile)
#     - twoGauss_peak_metrics__<image>.txt      (A, mu, sigma for both peaks + peak distance)
#     - twoGauss_fit_check__<image>.pdf         (QC plot for first N successful profiles)
#
# Interpretation
# --------------
# - peak_position_diff_nm is your SC lateral element spacing for each y position.
# - A1/A2 and sigma1/sigma2 can be used as QC (SNR, broadening).
#
# ============================================================

# install.packages("tiff")  # run once if needed
library(tiff)

# ---- Choose input TIFF ----
img_path <- file.choose()
img_tag  <- tools::file_path_sans_ext(basename(img_path))

# ---- Load TIFF ----
im <- readTIFF(img_path)

if (length(dim(im)) == 3) {
  im_gray <- 0.299*im[,,1] + 0.587*im[,,2] + 0.114*im[,,3]
} else {
  im_gray <- im
}

# scale only if looks like 0..1
if (max(im_gray, na.rm = TRUE) <= 1) im_gray <- im_gray * 255

# profiles: [x, y]
profiles <- t(im_gray)

nx <- nrow(profiles)          # x pixels
nProfiles <- ncol(profiles)   # y profiles

cat("Loaded image:", img_path, "\n")
cat("Profiles matrix dimensions [x, y]:", nx, "x", nProfiles, "\n")

# ---- X scale (EDIT HERE if your calibration differs) ----
nm_per_pixel_x <- 20
x_pix <- 0:(nx - 1)
x_nm  <- x_pix * nm_per_pixel_x

# Fit ranges in pixel coordinates
left_idx  <- which(x_pix >= 0  & x_pix <= 12)
right_idx <- which(x_pix >= 13 & x_pix <= 25)
right_idx <- right_idx[right_idx <= nx]

# Gaussian model
# (No baseline here; if you see systematic offsets, we can add a baseline term.)
gauss <- function(x, A, mu, sigma) A * exp(-0.5 * ((x - mu) / sigma)^2)

# Fitted curves [x, profile]
fits_mat <- matrix(NA_real_, nrow = nx, ncol = nProfiles)
colnames(fits_mat) <- paste0("profile_", 1:nProfiles)

# Results (peak POSITION = mu)
results <- data.frame(
  profile = 1:nProfiles,
  A1 = NA_real_, mu1_nm = NA_real_, sigma1_nm = NA_real_,
  A2 = NA_real_, mu2_nm = NA_real_, sigma2_nm = NA_real_,
  peak_position_diff_nm = NA_real_,   # mu2 - mu1
  peak_intensity_diff = NA_real_,     # A2 - A1 (optional)
  fit_ok = FALSE
)

# ---- Fit loop ----
for (j in 1:nProfiles) {
  y <- profiles[, j]
  if (anyNA(y)) next

  xl <- x_nm[left_idx]
  yl <- y[left_idx]

  xr <- x_nm[right_idx]
  yr <- y[right_idx]

  start_left <- list(A = max(yl), mu = xl[which.max(yl)], sigma = 40)
  start_right <- list(A = max(yr), mu = xr[which.max(yr)], sigma = 40)

  fitL <- try(
    nls(
      yl ~ A * exp(-0.5 * ((xl - mu) / sigma)^2),
      start = start_left,
      algorithm = "port",
      lower = c(A = 0, mu = min(xl), sigma = 1),
      upper = c(A = Inf, mu = max(xl), sigma = Inf)
    ),
    silent = TRUE
  )

  fitR <- try(
    nls(
      yr ~ A * exp(-0.5 * ((xr - mu) / sigma)^2),
      start = start_right,
      algorithm = "port",
      lower = c(A = 0, mu = min(xr), sigma = 1),
      upper = c(A = Inf, mu = max(xr), sigma = Inf)
    ),
    silent = TRUE
  )

  if (inherits(fitL, "try-error") || inherits(fitR, "try-error")) next

  pL <- coef(fitL)
  pR <- coef(fitR)

  yfit <- gauss(x_nm, pL["A"], pL["mu"], pL["sigma"]) +
    gauss(x_nm, pR["A"], pR["mu"], pR["sigma"])

  fits_mat[, j] <- yfit

  results$A1[j] <- as.numeric(pL["A"])
  results$mu1_nm[j] <- as.numeric(pL["mu"])
  results$sigma1_nm[j] <- as.numeric(pL["sigma"])

  results$A2[j] <- as.numeric(pR["A"])
  results$mu2_nm[j] <- as.numeric(pR["mu"])
  results$sigma2_nm[j] <- as.numeric(pR["sigma"])

  results$peak_position_diff_nm[j] <- as.numeric(pR["mu"] - pL["mu"])
  results$peak_intensity_diff[j] <- as.numeric(pR["A"] - pL["A"])
  results$fit_ok[j] <- TRUE
}

# ---- Write outputs (append image tag) ----
fits_out <- data.frame(x_pix = x_pix, x_nm = x_nm, fits_mat)

out_fits <- paste0("profiles_twoGauss_fits__", img_tag, ".txt")
out_metrics <- paste0("twoGauss_peak_metrics__", img_tag, ".txt")
out_qc <- paste0("twoGauss_fit_check__", img_tag, ".pdf")

write.table(fits_out, out_fits, sep = "\t", quote = FALSE, row.names = FALSE)
write.table(results, out_metrics, sep = "\t", quote = FALSE, row.names = FALSE)

# QC plot (first N good profiles)
good <- which(results$fit_ok)
to_plot <- good

pdf(out_qc, width = 7, height = 5)
for (j in to_plot) {
  plot(
    x_nm, profiles[, j],
    type = "l",
    xlab = "Position across SC (nm)",
    ylab = "Intensity",
    main = paste0(
      "Profile ", j,
      " | (mu2-mu1) = ", signif(results$peak_position_diff_nm[j], 4), " nm"
    )
  )
  lines(x_nm, fits_mat[, j], lwd = 2)
}
dev.off()

cat("\nWrote outputs:\n")
cat("  ", out_fits, "\n")
cat("  ", out_metrics, "\n")
cat("  ", out_qc, "\n")
