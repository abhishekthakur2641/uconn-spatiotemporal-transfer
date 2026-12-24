# Transfer Learning for Spatio-Temporal Ocean Current Forecasting

**Abhishek Thakur · STAT 5845 Applied Spatio-Temporal Statistics · University of Connecticut · Fall 2026**

This course project tests whether observations from better-sampled locations improve hourly ocean surface-current forecasts at locations with substantial missingness. It uses winter 2025 high-frequency radar observations from the U.S. Mid-Atlantic and forecasts both velocity components at horizons of 1–12 hours.

[Final report](Project_Report_Abhishek.pdf) · [Presentation slides](Project_Presentation_Abhishek.pdf) · [LaTeX source](main.tex)

## Methods and findings

The analysis ranks auxiliary locations using geographic, coastal, tidal, temporal, and distributional features. It compares Target-only LASSO, Pooled LASSO, and Transfer LASSO under equal and temporal-dominant feature weighting, using chronological training, validation, and test splits.

Validation selected 48-hour lags and one auxiliary location. Across 636 primary targets, temporal-dominant Pooled LASSO reduced mean RMSE by 1.75% and mean MAE by 2.24% relative to Target-only LASSO. About one-third of individual forecasting specifications showed negative transfer, and the target-specific correction did not improve aggregate performance over pooling.

## Reproducing the analysis

1. Obtain the project-specific `hf_radar_winter_NA100.csv` and place it in the repository root. The ZIP did not include this input. The upstream source is the [NOAA IOOS HF radar dataset](https://doi.org/10.25921/2rkz-8443). For the original run, the CSV needs the study's 6 km Mid-Atlantic subset from January 25 through March 31, 2025, on the 1,583-hour UTC calendar used in the scripts. Required columns are `lat`, `lon`, `time`, `u`, `v`, and `imputation`. See Section 2 of the report for the data definition.
   Keep the CSV in your local checkout or in private storage. The repository’s `.gitignore` excludes the expected CSV and the numbered output folders. To share the input with collaborators, grant them access through private storage and have each collaborator place a local copy in the repository root.
2. Install the R packages used by the scripts.

   ```r
   install.packages(c("data.table", "ggplot2", "maps", "lubridate",
                      "xtable", "tseries", "glmnet", "sf",
                      "rnaturalearth", "rnaturalearthdata", "patchwork"))
   ```

3. Run scripts `01_*.R` through `13_*.R` in numerical order from the repository root. Each stage writes outputs into a numbered directory that later stages can read.

   | Scripts | Purpose |
   |---|---|
   | 01–03 | Missingness, exploratory analysis, and chronological data splits |
   | 04–06 | Predictor imputation, usable ARX windows, and lag selection |
   | 07–08 | Location characteristics and auxiliary-source ranking |
   | 09–11 | Target-only, pooled, and transfer LASSO forecasts |
   | 12–13 | Forecast evaluation, spatial analysis, and figures |

The final report and figures can be viewed without running R. To rebuild the report, run `latexmk -pdf main.tex` with a LaTeX distribution that provides the packages listed in `main.tex`.
