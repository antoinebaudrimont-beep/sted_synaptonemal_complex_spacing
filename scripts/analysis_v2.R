# ============================================================
# analysis_v2.R  —  Extract X-intensity profiles from a TIFF
# ============================================================
#
# What this script does
# ---------------------
# Given a 2D TIFF image containing an intensity map of the synaptonemal
# complex (SC) across a short segment, this script:
#
#   1) Loads the TIFF image (grayscale or RGB; RGB is converted to grayscale).
#   2) Treats the image as a matrix [y, x] (rows = y, columns = x).
#   3) For every y-row (each "profile"), exports the intensity values along x.
#      With an image of size (y_px × x_px), this yields y_px profiles, each of
#      length x_px.
#   4) Writes ONE text file containing all profiles as columns:
#         rows   = x positions
#         columns= y profiles
#   5) Computes and writes the average profile across all y profiles.
#   6) Generates a PDF plot showing all individual profiles plus their mean.
#
# Output naming
# -------------
# All outputs automatically append the processed image base name, e.g.:
#   profiles_25rows_123cols__sc_01.txt
#   average_profile_over_y__sc_01.txt
#   profiles_plot__sc_01.pdf
#
# Notes
# -----
# - This script is a *pre-processing* step. It exports raw intensity profiles.
# - The Gaussian peak-fitting and WT-vs-MUT comparison are done in Fitting.R and
#   Comparison.R, respectively.
#
# ============================================================

rm(list = ls())

# install.packages("tiff")  # run once if needed
library(tiff)

# ---- Choose input TIFF ----
img_path <- file.choose()   # pick your .tif
img_tag  <- tools::file_path_sans_ext(basename(img_path))

# ---- Read image ----
im <- readTIFF(img_path)

# Convert RGB to grayscale if needed
if (length(dim(im)) == 3) {
  im_gray <- 0.299*im[,,1] + 0.587*im[,,2] + 0.114*im[,,3]
} else {
  im_gray <- im
}

cat("Loaded image:", img_path, "\n")
cat("Image dimensions (y, x):", paste(dim(im_gray), collapse = " x "), "\n")

# Convert to 0..255 if values look like 0..1
if (max(im_gray, na.rm = TRUE) <= 1) im_gray <- im_gray * 255

# ---- Build profile matrix: [x, y] ----
# readTIFF returns [y, x], so transpose to get [x, y]
profiles <- t(im_gray)

nx <- nrow(profiles)          # number of x pixels
ny <- ncol(profiles)          # number of y profiles

colnames(profiles) <- paste0("y", 1:ny)
rownames(profiles) <- paste0("x", 1:nx)

# ---- Save all profiles ----
out_profiles <- paste0("profiles_", nx, "rows_", ny, "cols__", img_tag, ".txt")
write.table(
  profiles,
  file = out_profiles,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  col.names = TRUE
)

# ---- Average profile across all y ----
avg_profile <- rowMeans(profiles)

avg_df <- data.frame(
  x_pix = 1:length(avg_profile),
  mean_intensity = avg_profile
)

out_avg <- paste0("average_profile_over_y__", img_tag, ".txt")
write.table(
  avg_df,
  file = out_avg,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  col.names = TRUE
)

# ---- Plot profiles + mean ----
# (This plot is purely a QC check to see if the signal contains two peaks.)
out_plot <- paste0("profiles_plot__", img_tag, ".pdf")

pdf(out_plot, width = 7, height = 5)
matplot(
  x = 1:nx,
  y = profiles,
  type = "l",
  lty = 1,
  xlab = "x pixel index (1..nx)",
  ylab = "Intensity"
)
lines(1:nx, avg_profile, lwd = 3)
dev.off()

cat("\nWrote outputs:\n")
cat("  ", out_profiles, "\n")
cat("  ", out_avg, "\n")
cat("  ", out_plot, "\n")
