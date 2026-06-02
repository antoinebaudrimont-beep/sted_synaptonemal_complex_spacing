# ============================================================
# various_check_commented.R — quick, local sanity checks
# ============================================================
#
# This file is a scratchpad for quickly exploring a single spacing trace:
#   dist = vector of SC spacings (nm) across consecutive y profiles.
#
# Typical use
# -----------
# 1) Paste your vector as dist <- c(...)
# 2) Run the blocks below to:
#    - get mean / SD
#    - compare early vs later profiles (simple t-test; not spatially aware)
#    - plot the trace
#    - run change-point detection (find segments with different mean/variance)
#    - compute a sliding-window mean
#
# Notes
# -----
# - For publication-grade WT vs MUT comparisons, use Comparison_v2.R.
# - Avoid calling install.packages() inside analysis scripts. Install once,
#   then library() thereafter.
# ============================================================

# --- INPUT ---
# dist has to be imported as e.g.:
# dist <- c(
#   197.9040746, 196.8853363, 199.9456661, ...
# )

# --- Basic summary ---
mean(dist)
sd(dist)

# --- Naive group comparison (only as a quick check) ---
# WARNING: profiles are spatially correlated, so this test violates independence.
# Use Comparison_v2.R domain metrics + permutation tests for the real analysis.

group1 <- dist[1:5]
group2 <- dist[6:length(dist)]

mean(group1); sd(group1)
mean(group2); sd(group2)

t.test(group1, group2)

# --- Trace plot ---
plot(dist, type="l", lwd=2,
     xlab="Profile index (y position)",
     ylab="SC spacing (nm)")
abline(h=mean(dist), col="red", lty=2)

# --- Change-point detection (segments with different mean/variance) ---
# install.packages("changepoint")  # install once, then comment out
library(changepoint)

cp <- cpt.meanvar(dist, method="PELT")
plot(cp)
cpts(cp)

# --- Sliding-window mean (local smoothing) ---
# install.packages("zoo")  # install once, then comment out
library(zoo)

roll_mean <- rollmean(dist, k=10, fill=NA)
plot(dist, type="l", xlab="Profile index", ylab="SC spacing (nm)")
lines(roll_mean, lwd=3)

# --- WT-style threshold sanity check (mean - 2SD) ---
mean_wt <- mean(dist)
sd_wt   <- sd(dist)

hist(dist, breaks=20,
     main="WT SC lateral element distance",
     xlab="SC spacing (nm)")
abline(v=mean_wt, lwd=2)
abline(v=mean_wt - 2*sd_wt, lty=2)
