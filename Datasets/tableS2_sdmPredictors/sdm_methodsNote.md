# SDM predictor variables: QUAC, YUBR, QULO, PICO, MIGU

Prepared 2026-10-21 by Dan Carver for the supplement (Table S2).

## Files
- `tableS2_sdmPredictorVariables.csv`: Table S2 layout. One row per candidate variable (26), one column per species, "X" where the variable was retained in the final model.
- `tableS2_sdmPredictorImportance_long.csv`: every candidate variable for every species with its VSURF rank and importance score, whether it was retained, number of presence points, mean cross-validated test AUC, and mean training threshold.
- `sdm_runSummary.csv`: one row per species with presence-point count, candidate and retained variable counts, AUC, and threshold.

## Methods (draft text)
For Q. acerifolia, Q. lobata, P. contorta, M. guttatus, and Y. brevifolia, candidate predictors were 26 layers at 2.5 arc-minute resolution: the 19 WorldClim bioclimatic variables plus solar radiation, water vapor pressure, wind speed, elevation, north-south aspect, east-west aspect, and slope. Variables were ranked with the VSURF random-forest thresholding step and highly correlated variables were removed, yielding 12 to 20 predictors per species (Table S2). Background points were sampled within a natural area defined by the TNC terrestrial ecoregions containing occurrences, models were fit with maxnet using 10-fold cross-validation, and the median prediction was converted to a binary distribution using the mean cross-validated training threshold.

Note: the candidate set is 26 variables, not 24 as in the earlier draft paragraph. The union of variables retained across the five species happens to be 24 (bio_14 and bio_17 were never retained), so the table lists all 26 candidates to avoid confusion.

## Provenance
Models were run in the cwr_wildgrapes maxnet pipeline (Q. acerifolia December 2023; the other four species March 2024). The archived binary threshold rasters are byte-identical to the rasters used in this repository (Datasets/<species>/Geographic/*_rast_Carver.tif and QUAC_91inds_rast.tif). P. contorta was modelled from all 2,880 occurrence points supplied; the resampling analyses used the 929 western North American individuals.
