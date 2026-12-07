# Poverty in Niger from Survey and Satellite Data

Can free satellite imagery make department-level poverty estimates from a household survey
precise enough to use?

**Short answer: a little, and mostly not because of the satellite.** A Fay-Herriot small area
model cuts the median coefficient of variation (CV) of the poverty rate from 16.5% to 14.7%
and brings 27 of 52 departments under the 15% reliability threshold, against 21 with the
survey alone. The urban share alone gets the same 27. A satellite model explains 48% of
household wealth across survey clusters under spatial cross-validation, but adds almost
nothing once the urban share is in the model.

> **Corrected in December 2026.** Earlier versions of this repository reported a CV of 11.9%
> (11.1% in a later draft) and a satellite R² of 0.69. Both were wrong. What changed and why
> is in [Corrections](#corrections-december-2026).

![Poverty rate by department, Fay-Herriot estimates](outputs/figures/carte_poverty_eblup.png)

*Fay-Herriot estimate of the poverty rate by department, DHS 2012. Grey: no survey cluster,
or not modelled (one cluster, or zero sampling variance). Survey-only estimates:
[`carte_poverty_direct.png`](outputs/figures/carte_poverty_direct.png).*

## The answer in numbers

Poverty rate: share of households in the two poorest national wealth quintiles of the 2012
Demographic and Health Survey (DHS). Precision is the median CV over the 52 departments that
can be modelled.

| Estimate | Median CV | Departments under 15% CV |
|---|---|---|
| Survey alone (direct estimate) | 16.5% | 21 of 52 |
| Fay-Herriot, urban share | 14.8% | 27 of 52 |
| Fay-Herriot, urban share and satellite score | **14.7%** (95% bootstrap interval 12.3% to 16.5%) | **27 of 52** |

The mean squared error of the model estimate is 16% lower than the survey's own variance for
the median department.

| Satellite model (ResNet-18 on Landsat 7) | R² |
|---|---|
| Out-of-fold, whole departments held out (476 clusters) | **0.48** |
| Mean over the five folds | 0.32 (standard deviation 0.16) |

## Corrections (December 2026)

| | Reported before | Corrected | Why |
|---|---|---|---|
| Satellite model R² | 0.69 on 96 held-out clusters | 0.48 out-of-fold, cross-validation by department | The 96 test clusters were drawn at random, so clusters of the same department sat in training and in test. Neighbouring places look alike, which inflates the score. |
| CV after Fay-Herriot | 11.9% (11.1% in a later draft), from 17.8% with the urban share alone | 14.7%, from 16.5% for the survey alone | The CV was computed on the DHS wealth index, which is centred on zero. A standard error divided by a mean near zero changes when the index is shifted, so it measured nothing. The target is now a poverty rate, which has a real zero. |
| Satellite covariate | Predictions of a model retrained on all clusters, made on those same clusters | Out-of-fold predictions | The covariate partly contained the outcome. On the new target this moves the CV little (14.8% with the old covariate, 14.7% with the new one), but it was wrong. |

An earlier version of this repository also contained files derived from the restricted DHS
GPS and household data. They were removed, and the repository was recreated without that
history. The data are available from the DHS Program on request.

## Method

1. **Direct estimates** (`scripts/preparer_donnees.R`). DHS 2012: 10,750 households in 476
   clusters, joined to Niger's 67 departments (64 have at least one cluster). Survey-weighted
   poverty rate and its sampling variance per department, clusters as primary sampling units.
2. **Landsat 7 patches** (`scripts/telecharger_patches_gee.js` or
   `gee_export_patches.ipynb`, alternative `scripts/telecharger_landsat.py`). For each cluster,
   a median composite of 2011 to 2012 scenes with under 30% cloud, 224 by 224 pixels at 30 m,
   RGB bands.
3. **Satellite score** (`scripts/entrainer_resnet.py`). A pretrained ResNet-18, early layers
   frozen, predicts the DHS wealth index of each cluster. Five folds by department: every
   cluster is predicted by a model that never saw its department. The department mean of
   these out-of-fold predictions is the covariate.
4. **Fay-Herriot** (`scripts/fay_herriot.R`). Five specifications fitted by REML with the
   `sae` package: intercept only, urban share, urban share with NDVI, urban share with the
   satellite score, all three. Departments with a single cluster, or where every sampled
   household is poor or none is, have a sampling variance of zero; the model would treat
   them as exact, so these 12 are reported apart (`outputs/tables/fh_not_estimable.csv`).
   A bootstrap over departments gives the interval of the median CV.
5. **Maps and diagnostics**: direct and model maps, Q-Q plot and residuals.

| Model | Covariates | AIC | Median CV |
|---|---|---|---|
| FH-0 | none | -32.0 | 15.1% |
| FH-1 | urban share | **-38.9** | 14.8% |
| FH-1b | urban share, NDVI | -37.0 | 14.9% |
| FH-1c | urban share, satellite score | -38.2 | **14.7%** |
| FH-2 | urban share, NDVI, satellite score | -36.2 | 14.8% |

The urban share alone has the best AIC and brings as many departments under 15% (27). The
satellite score lowers the median CV by a tenth of a point, well within the bootstrap interval.

## Limitations

1. **The data are from 2011 and 2012.** Niger's population has grown from about 17 to about 27
   million since. The estimates describe 2012.
2. **Relative poverty.** Wealth quintiles rank households by assets, not by consumption, so
   this is not the national poverty line.
3. **Covariates exist only where the survey went.** The urban share and the satellite score
   are measured at survey clusters, so the model cannot estimate a department the survey
   missed. A real map needs covariates computed over the whole territory.
4. **Twelve departments are not modelled**: nine with a single cluster, and Niamey, Maradi and
   Tahoua cities, where no sampled household is in the two poorest quintiles.
5. **476 images for a ResNet-18.** Cross-validation by department exposes overfitting but does
   not remove it; the fold-to-fold spread of R² (0.16) shows how unstable it is.
6. **DHS cluster positions are displaced** by up to 2 km in towns and 5 km in rural areas (10 km
   for 1% of rural clusters), so a patch is centred near, not on, the cluster.
7. **No spatial correlation** in the Fay-Herriot model; neighbouring departments share
   conditions, so the intervals may be too narrow.

## Data

| Source | Use | Access |
|---|---|---|
| DHS Niger 2012, household recode (NIHR61FL) | Wealth quintile and index, survey design | Restricted, request at dhsprogram.com |
| DHS Niger 2012, GPS (NIGE61FL) | Cluster positions | Restricted, separate request |
| Landsat 7 Collection 2, surface reflectance (Google Earth Engine) | Image patches | Public (USGS) |
| MODIS MOD13A3 | NDVI per department | Public (NASA) |
| Niger admin level 2 (COD-AB) | Department boundaries | Public (HDX, OCHA) |

No DHS data, raw or processed, is distributed here. Published outputs are department-level
results only.

## Reproduce

```bash
# 1. Put the DHS files you were granted in data/raw/: NIHR61FL.DTA and NIGE61FL.shp (with .dbf, .shx, .prj)
Rscript scripts/preparer_donnees.R      # direct estimates, cluster table (kept local)

# 2. Landsat patches: telecharger_landsat.py, or the Earth Engine script after uploading
#    your own cluster table (cluster, longitude, latitude) as a private asset
python scripts/telecharger_landsat.py

# 3. Satellite score, GPU recommended (pipeline_colab.ipynb or pipeline_kaggle.ipynb, about 2 h)
python scripts/entrainer_resnet.py

# 4. Fay-Herriot, tables and maps
Rscript scripts/fay_herriot.R
```

Everything under `data/processed/` and anything with cluster positions stays on your machine;
`.gitignore` keeps it out of the repository.

## Next

A second version moves to communes with the EHCVM 2021/22 survey and asks a programme
question: when communes are chosen for support, does a satellite-based map do better than the
regional average, and in which communes should it not be trusted?

## References

- Fay, R. E. and Herriot, R. A. (1979). Estimates of income for small places. *Journal of the
  American Statistical Association*, 74(366), 269-277.
- Rao, J. N. K. and Molina, I. (2015). *Small Area Estimation*, 2nd edition. Wiley.
- Jean, N. et al. (2016). Combining satellite imagery and machine learning to predict poverty.
  *Science*, 353(6301), 790-794.
- Yeh, C. et al. (2020). Using publicly available satellite imagery and deep learning to
  understand economic well-being in Africa. *Nature Communications*, 11, 2583.
