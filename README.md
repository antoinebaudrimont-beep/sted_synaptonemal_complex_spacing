# Scripts

## 1) analysis.R

### Purpose
- Import a TIFF image and export intensity profiles suitable for fitting.

### Input
- A TIFF image, typically a small cropped region where:
  - x dimension is across SC (e.g., 25 px)
  - y dimension is along SC (e.g., 123 px)

### Outputs (typical)
- `profiles_...txt`: matrix (x rows × profiles columns)
- `average_profile_...txt`: average intensity vs x
- optional plot PDF for quick inspection

### Notes
- Ensure the script converts RGB→grayscale if needed.
- Ensure output file names append the image tag if enabled (see "File naming").

---

## 2) Fitting.R

### Purpose
- For each profile, fit two Gaussians in two x-ranges:
  - left peak range (e.g., x_pix 0–12)
  - right peak range (e.g., x_pix 13–25)

### Core outputs
- `twoGauss_peak_metrics__<imageTag>.txt` containing at least:
  - `mu1_nm`, `mu2_nm`, `peak_position_diff_nm` = mu2_nm - mu1_nm
  - fit parameters (A1, sigma1_nm, A2, sigma2_nm)
  - fit_ok boolean
- `profiles_twoGauss_fits__<imageTag>.txt`
  - fitted curves (x rows × profiles columns)
  - includes x coordinates (x_pix, x_nm)
- `twoGauss_fit_check__<imageTag>.pdf`
  - QC plots of data + combined fit for a subset of profiles

### Interpretation
- The distance you want is **mu2_nm - mu1_nm**, not A2 - A1.

---

## 3) Comparison.R

### Purpose
- Compare WT vs mutant distance vectors (from Fitting.R metrics tables)

### Key metrics reported
- % compressed SC length
- fraction of profiles with distance < threshold (×100 for %)
- number of compression domains
- count of runs of consecutive compressed points
- mean domain size
- average run length (profiles) and optionally nm

### Statistics
- A distribution shift test (e.g., Wilcoxon)
- Permutation tests for:
  - mean distance difference
  - compressed fraction difference
  - domain count difference
  - domain size difference

### Plots typically generated
- WT distance trace + threshold
- mutant distance trace + threshold
- WT vs mutant distributions
- compressed masks
- boxplot / summary view

---

## 4) various_check.R

### Purpose
- Miscellaneous checks and diagnostic plots:
  - dimensions check
  - quick distance trace plot
  - threshold sensitivity
  - rolling mean / smoothing views
  - quick domain highlighting

### Recommended use
- Use for exploration, but keep your main analysis in the other scripts for reproducibility.

---

## File naming (image tag appended)

To avoid overwriting results when analyzing multiple images, the scripts can append the image base name (without extension) to outputs.

**Example:**
- input: `sc_01.tif`
- tag: `sc_01`
- output: `twoGauss_peak_metrics__sc_01.txt`

If comparing two datasets, a useful convention is:
- `summary__WT_sc_01__MUT_sc_02.txt`

*Implementation detail: in R you typically build `imageTag <- tools::file_path_sans_ext(basename(img_path))` and then paste it into output names.*

---

## Dependencies

**Typical packages:**
- `tiff` (readTIFF)
- `zoo` (optional rolling windows)
- `changepoint` (optional change-point detection)

**Base R functions:**
- `nls()` for Gaussian fitting
- `wilcox.test()`, etc.

---

## Recommended QC checklist

Before trusting mutant calls:

1. Confirm WT mean distance is near ~200 nm (expected order of magnitude).
2. Inspect QC fit plots to ensure Gaussians lock onto the correct peaks.
3. Verify threshold gives a small WT compressed fraction (e.g., ~2–5% depending on threshold).
4. Confirm mutant "compressed domains" are:
   - longer than single points
   - not obviously driven by low SNR or peak loss
   - consistent across replicates (ideally)
