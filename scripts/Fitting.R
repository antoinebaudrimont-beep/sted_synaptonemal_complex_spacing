# ----------------------------
# Two-Gaussian fits per profile
# (left peak: x_pix 0..12, right peak: x_pix 13..25)
# Outputs:
#  - profiles_twoGauss_fits.txt         (combined fitted curves)
#  - twoGauss_peak_metrics.txt          (mu positions, distance, amplitudes, etc.)
#  - twoGauss_fit_check.pdf             (QC plots for first N good fits)
# ----------------------------

# install.packages("tiff")  # run once if needed
library(tiff)

# ---- Load TIFF and build profiles (x rows, profile columns) ----
img_path <- file.choose()     # pick your .tif
im <- readTIFF(img_path)

# Convert RGB to grayscale if needed
if (length(dim(im)) == 3) {
  im_gray <- 0.299*im[,,1] + 0.587*im[,,2] + 0.114*im[,,3]
} else {
  im_gray <- im
}

# Scale to 0..255 if image is 0..1
if (max(im_gray, na.rm = TRUE) <= 1) im_gray <- im_gray * 255

# readTIFF returns [y, x] for grayscale -> transpose to [x, y]
profiles <- t(im_gray)

nx <- nrow(profiles)          # x pixels (expected 25)
nProfiles <- ncol(profiles)   # number of profiles (expected 123)

# ---- X scale: 20 nm per pixel ----
x_pix <- 0:(nx - 1)           # pixel coordinate starting at 0
x_nm  <- x_pix * 20           # 20 nm per pixel

# Fit ranges (by pixel coordinate)
left_idx  <- which(x_pix >= 0  & x_pix <= 12)
right_idx <- which(x_pix >= 13 & x_pix <= 25)

# If nx ends at 24 (25 pixels), truncate safely
right_idx <- right_idx[right_idx <= nx]

# ---- Gaussian function ----
gauss <- function(x, A, mu, sigma) A * exp(-0.5 * ((x - mu) / sigma)^2)

# Storage for fitted curves: [x, profile]
fits_mat <- matrix(NA_real_, nrow = nx, ncol = nProfiles)
colnames(fits_mat) <- paste0("profile_", 1:nProfiles)

# Results table (IMPORTANT: peak POSITION = mu, not A)
results <- data.frame(
  profile = 1:nProfiles,
  
  # Left Gaussian
  A1 = NA_real_,
  mu1_nm = NA_real_,
  sigma1_nm = NA_real_,
  
  # Right Gaussian
  A2 = NA_real_,
  mu2_nm = NA_real_,
  sigma2_nm = NA_real_,
  
  # Requested metrics
  peak_position_diff_nm = NA_real_,   # mu2 - mu1 (distance between peaks)
  peak_intensity_diff = NA_real_,     # A2 - A1 (optional but often useful)
  
  fit_ok = FALSE
)

# ---- Fitting loop ----
for (j in 1:nProfiles) {
  y <- profiles[, j]
  if (anyNA(y)) next
  
  # Left segment
  xl <- x_nm[left_idx]
  yl <- y[left_idx]
  
  # Right segment
  xr <- x_nm[right_idx]
  yr <- y[right_idx]
  
  # Start guesses (robust enough for most cases)
  start_left <- list(
    A = max(yl),
    mu = xl[which.max(yl)],
    sigma = 40
  )
  start_right <- list(
    A = max(yr),
    mu = xr[which.max(yr)],
    sigma = 40
  )
  
  # Fit left Gaussian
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
  
  # Fit right Gaussian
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
  
  pL <- coef(fitL)  # A, mu, sigma
  pR <- coef(fitR)
  
  # Combined fitted curve across full x-range (single line)
  yfit <- gauss(x_nm, pL["A"], pL["mu"], pL["sigma"]) +
    gauss(x_nm, pR["A"], pR["mu"], pR["sigma"])
  
  fits_mat[, j] <- yfit
  
  # Record parameters + requested peak position metrics
  results$A1[j] <- as.numeric(pL["A"])
  results$mu1_nm[j] <- as.numeric(pL["mu"])
  results$sigma1_nm[j] <- as.numeric(pL["sigma"])
  
  results$A2[j] <- as.numeric(pR["A"])
  results$mu2_nm[j] <- as.numeric(pR["mu"])
  results$sigma2_nm[j] <- as.numeric(pR["sigma"])
  
  # ✅ Peak position difference (what you asked for)
  results$peak_position_diff_nm[j] <- as.numeric(pR["mu"] - pL["mu"])
  
  # Optional amplitude difference
  results$peak_intensity_diff[j] <- as.numeric(pR["A"] - pL["A"])
  
  results$fit_ok[j] <- TRUE
}

# ---- Write outputs ----

# 1) Fitted curves (x rows × profiles columns), include x coordinates for plotting
fits_out <- data.frame(x_pix = x_pix, x_nm = x_nm, fits_mat)
write.table(
  fits_out,
  file = "profiles_twoGauss_fits.txt",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# 2) Peak metrics per profile (includes peak distance mu2-mu1)
write.table(
  results,
  file = "twoGauss_peak_metrics.txt",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# ---- QC plots (optional) ----
good <- which(results$fit_ok)
to_plot <- head(good, 30)  # change number if you want more/less

pdf("twoGauss_fit_check.pdf", width = 7, height = 5)
for (j in to_plot) {
  plot(
    x_nm, profiles[, j],
    type = "l",
    xlab = "Position (nm)",
    ylab = "Intensity",
    main = paste0(
      "Profile ", j,
      " | (mu2-mu1) = ", signif(results$peak_position_diff_nm[j], 4), " nm"
    )
  )
  lines(x_nm, fits_mat[, j], lwd = 2)
}
dev.off()