# Rosette Radial Gradient Analysis Pipeline

Radial gradient analysis of metabolite distributions within neural rosettes from MALDI mass spectrometry imaging data.

## Overview

This pipeline quantifies radial metabolite gradients in neural rosette structures by:
1. Preprocessing cell-level MALDI data with rosette annotations
2. Computing radial binning (lumen → periphery)
3. Calculating fold-change profiles relative to the lumen
4. Statistical testing via Spearman correlation and permutation analysis

## Installation

```bash
pip install -r requirements.txt
```

## Usage

### Step 1: Preprocessing

Merge rosette cell coordinates with MALDI metrics:

```bash
python radial_gradient_preprocessing.py \
  --folder "data/" \
  --master "master_metrics.csv" \
  --target_mz "mz 885.724, mz 911.724"
```

**Arguments:**
- `--folder`: Directory containing per-rosette CSV files and master metrics
- `--master`: Filename of master MALDI metrics CSV (must contain X, Y, m/z columns)
- `--target_mz`: Comma-separated list of m/z features to include

**Output:** `merged_multi_rosette_data_v2.csv`

### Step 2: Radial Gradient Analysis

```bash
python radial_gradient_analysis.py \
  --input "data/merged_rosette_data.csv" \
  --master "data/master_metrics.csv" \
  --outdir "results/" \
  --good_mz "mz 917.739, mz 885.724, mz 888.74, mz 911.724" \
  --bad_mz "" \
  --n_perm 200 \
  --normalization log2 \
  --n_bins 8
```

**Arguments:**
- `--input`: Path to preprocessed merged rosette CSV
- `--master`: Path to master metrics CSV (full m/z pool for permutation)
- `--outdir`: Output directory for results
- `--good_mz`: Comma-separated list of hypothesis-driven m/z features (lumen-enriched)
- `--bad_mz`: Comparison m/z features (leave empty for auto-sampling)
- `--n_perm`: Number of permutation draws (default: 200)
- `--normalization`: `log2` (recommended), `tic`, or `none`
- `--n_bins`: Number of radial bins (default: 8)
- `--spearman_level`: `bin` (default) or `cell` for correlation computation
- `--exclude_rosettes`: Comma-separated rosette IDs to exclude

## Input Data Format

### Per-Rosette CSV
Required columns:
- `x`, `y`: Spatial coordinates
- `rosette_id`: Rosette identifier
- `distance`: Distance to rosette centroid (for lumen labeling)

### Master Metrics CSV
Required columns:
- `X`, `Y`: Spatial coordinates (will be normalized to lowercase)
- `mz *`: m/z intensity columns (prefix "mz ")

## Output Files

### CSV Results
- `*_processed.csv`: Full processed dataset with radial bins
- `*_rosette_stats.csv`: Per-rosette summary (n_cells, aspect_ratio, n_bins)
- `*_feature_direction_stats.csv`: Aggregate Spearman ρ per m/z feature
- `*_per_rosette_direction_stats.csv`: Per-rosette Spearman ρ
- `*_perm_random_scores.csv`: Permutation null distribution scores

### Figures
- `*_binning_fixed8.png`: Spatial heatmap of 8-bin radial binning
- `*_good_vs_bad_overlay.png`: GOOD vs BAD subset intensity profiles
- `*_perm_null_distribution.png`: Permutation test histogram
- `*_slope_by_mz_aggregate.png`: Bar plot of per-feature Spearman ρ
- `*_decay_mz_*.png`: Individual m/z radial trend plots

## Methods

### Radial Binning
Cells are assigned to radial bins based on normalized distance to the nearest lumen cell:
1. **Lumen identification**: Cells within the 20th percentile of distance to rosette centroid
2. **Distance calculation**: KDTree query to nearest lumen cell
3. **Binning**: Fixed quantile binning (default 8 bins) on normalized radial distance

### Gradient Quantification
- **Delta**: `log2(intensity + 1)` or TIC-normalized fold-change relative to lumen bin mean
- **Spearman ρ**: Correlation between delta and radial position (negative = lumen-enriched)

### Permutation Testing
Random draws of m/z features from the full pool are compared against the hypothesis-driven "GOOD" subset to assess statistical significance.

## Citation

If you use this pipeline, please cite:

> [Citation TBD - Kemp Lab, Georgia Tech]

## License

MIT License - see [LICENSE](LICENSE)
