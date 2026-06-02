# --- Setup ---
# install.packages("jpeg")  # run once if needed
library(tiff)
rm(list = ls())

# Path to the image
img_path <- "sc_01.tif"   # <- change if needed

# --- Read image ---
im <- readTIFF(img_path)

# readJPEG returns:
# - grayscale: matrix [y, x]
# - RGB: array [y, x, channel]
if (length(dim(im)) == 3) {
  # Convert RGB to grayscale (luminance)
  im_gray <- 0.299*im[,,1] + 0.587*im[,,2] + 0.114*im[,,3]
} else {
  im_gray <- im
}

# Sanity check: should be 123 x 25 (y x x)
print(dim(im_gray))

# Optional: convert to 0..255 instead of 0..1
im_gray <- im_gray * 255

# --- Build profile matrix: 25 rows (x) × 123 cols (y) ---
# Each column is a profile along x for one y row
profiles <- t(im_gray)  # now [x, y] = 25 x 123

stopifnot(nrow(profiles) == 25, ncol(profiles) == 123)

colnames(profiles) <- paste0("y", 1:ncol(profiles))
rownames(profiles) <- paste0("x", 1:nrow(profiles))

# --- Save the 123 profiles in ONE txt file (123 columns) ---
write.table(
  profiles,
  file = "profiles_25rows_123cols.txt",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  col.names = TRUE
)

# --- Average profile across all y (mean of the 123 profiles at each x) ---
avg_profile <- rowMeans(profiles)  # length 25

avg_df <- data.frame(
  x = 1:length(avg_profile),
  mean_intensity = avg_profile
)

write.table(
  avg_df,
  file = "average_profile_over_y.txt",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  col.names = TRUE
)

# --- Plot: 123 profiles + average ---
pdf("profiles_plot.pdf", width = 7, height = 5)
matplot(
  x = 1:nrow(profiles),
  y = profiles,
  type = "l",
  lty = 1,
  xlab = "x pixel (1..25)",
  ylab = "Intensity"
)
lines(1:nrow(profiles), avg_profile, lwd = 3)  # average profile thicker
dev.off()