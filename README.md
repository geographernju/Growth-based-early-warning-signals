# Tree growth and water deficit in the Helan Mountains

This project combines tree-ring records, stem-radius measurements, and climate data to examine how tree growth varies with drought in the Helan Mountains, China.

The tree-ring study compares live and dead Qinghai spruce (*Picea crassifolia*). The daily monitoring study follows two groups of Chinese pine (*Pinus tabuliformis*) and one group of Qinghai spruce. Species and survival status coincide in the monitoring study, so differences between monitoring groups cannot be attributed to mortality alone.

## Project layout

| Location | Contents |
|---|---|
| [Code](../code/) | Eight Python plotting scripts and the Photoshop project for Figure 1 |
| [Data](../data/) | Nine numbered folders containing source data, processed records, photographs, and processing scripts |
| [Results](./) | Figures 0–8 in PNG format and [figure captions in Chinese](fig.docx) |
| [Site locations](../data/S1.kml) | Coordinates of the low-, middle-, and high-elevation sites |

## External data sources

The precipitation contours, land cover, soil conditions, and drought indices come from the four datasets below. The local paths identify the files used on the study workstation.

| Data | Source | Use in this study | Local input |
|---|---|---|---|
| Precipitation | [CRU TS gridded climate data](https://crudata.uea.ac.uk/cru/data/hrg/), Climatic Research Unit, University of East Anglia | The 200, 400, and 600 mm contours show mean annual precipitation over 1991–2020. | `H:\Climatic data\month\climate14.nc` |
| Land cover | [Satellite-derived land cover classification](https://cds.climate.copernicus.eu/datasets/satellite-land-cover), Copernicus Climate Data Store | The 2022 land cover map has a spatial resolution of 300 m. | `H:\Land use\C3S-LC-L4-LCCS-Map-300m-P1Y-2022-v2.1.1.nc` |
| Soil temperature and volumetric soil water content | [ERA5-Land monthly averaged data](https://cds.climate.copernicus.eu/datasets/reanalysis-era5-land-monthly-means), Copernicus Climate Data Store | Monthly soil temperature and water content at depths of 0–7 cm and 28–100 cm provide the long-term soil records for Figure 4. | `H:\Climatic data\ERA5\soil.nc` |
| Drought indices | [Monthly drought indices derived from ERA5 reanalysis](https://cds.climate.copernicus.eu/datasets/derived-drought-historical-monthly), Copernicus Climate Data Store | The Standardized Precipitation Evapotranspiration Index (SPEI) describes moisture conditions over 1, 6, and 12 months. Figure 2 uses the summer mean of SPEI1. Figure 4 uses all three timescales. | `H:\Climatic data\SPEI\SPEI2025month\SPEI_0.5deg.nc` |

The soil water content series in Figure 2B comes from the local weather station. Figure 4 uses the gridded ERA5-Land series. The climate processing script also reads `mixed.nc`, `mixed2.nc`, `radiation.nc`, and `RH-VPD.nc` from `H:\Climatic data\ERA5`.

## Figures and input files

Folder numbers refer to the [data directory](../data/). Each figure number links to the image, and each filename links to the corresponding script or design file.

| Figure | Subject | Code or design file | Main inputs |
|---|---|---|---|
| [0](<Fig. 0.png>) | Study area, land cover, precipitation contours, and monsoon boundary | [Fig. 0.py](<../code/Fig. 0.py>) | Map layers in 01 and the 2022 land cover dataset |
| [1](<Fig. 1.png>) | Study area, forest mortality, and monitoring equipment | [Fig. 1.psd](<../code/Fig. 1.psd>) | Figure 0 and field photographs in 02 |
| [2](<Fig. 2.png>) | Summer drought and observed soil water content | [Fig. 2.py](<../code/Fig. 2.py>) | SPEI1 and `M.csv` in 03 |
| [3](<Fig. 3.png>) | Tree-ring width, latewood blue intensity, variability, and chronology quality | [Fig. 3.py](<../code/Fig. 3.py>) | Four ring series in 04 and the corresponding chronologies in 05 |
| [4](<Fig. 4.png>) | Climate responses of live and dead Qinghai spruce | [Fig. 4.py](<../code/Fig. 4.py>) | Chronologies in 05 and `1.5climate.csv` in 06 |
| [5](<Fig. 5.png>) | Seasonal changes in the daily growth index, 2019–2023 | [Fig. 5.py](<../code/Fig. 5.py>) | Individual-tree records in 08 |
| [6](<Fig. 6.png>) | Seasonal changes in tree water deficit (TWD), 2019–2023 | [Fig. 6.py](<../code/Fig. 6.py>) | Individual-tree records in 09 |
| [7](<Fig. 7.png>) | Changes in cumulative growth index and TWD, 2021–2023 | [Fig. 7.py](<../code/Fig. 7.py>) | The same daily records as Figures 5 and 6 |
| [8](<Fig. 8.png>) | Concentration of growth and frequency of high-growth days by rainfall class | [Fig. 8.py](<../code/Fig. 8.py>) | Standardized group series in `08 Growth\standardized` and `M1.csv` in 03 |

## Data dictionary

| Folder | Contents and processing |
|---|---|
| [01 Map](<../data/01 Map/>) | `monsoon_boundary_smooth` contains the monsoon boundary. `Precipitation boundary` contains the precipitation contours. `natural_earth` supplies land, ocean, lake, and coastline layers. Each shapefile and its sidecar files belong together. |
| [02 Picture](<../data/02 Picture/>) | `Tree death.jpg`, `Dendrometer.jpg`, and `Dendrometer2.jpg` document the study site and monitoring equipment. |
| [03 Meteorological data](<../data/03 Meteorological data/>) | `M.csv` contains weather station observations. `M1.py` shifts dates in 2016 back by one day and writes `M1.csv`. The figures do not use the alternative adjustment in `M2.py`. |
| [04 Tree rings](<../data/04 Tree rings/>) | `HDY1.rwl` and `HDY2.rwl` contain tree-ring width (TRW). `HDY_BLW1.rwl` and `HDY_BLW2.rwl` contain latewood blue intensity (LWBI). Suffixes 1 and 2 identify live and dead trees, respectively. |
| [05 Detrending](<../data/05 Detrending/>) | Four CSV files contain ModNegExp, Spline, AgeDepSpline, RCS, and SFRCS chronologies. Figures 3 and 4 use the `Spline` column. The input list in `RCS+SFRCS.R` currently specifies only `HDY2.rwl`. |
| [06 Climate](<../data/06 Climate/>) | `1.5.py` extracts monthly climate variables at the study site. `1.5climate.csv` contains the resulting series. |
| [07 Dendrometer](<../data/07 Dendrometer/>) | `Dendrometer.csv` contains the raw measurements. `dendrometer_diff.py` calculates the difference between consecutive daily maxima, sets negative differences to zero, and stores the daily growth index in `dendrometer_diff.csv`. |
| [08 Growth](<../data/08 Growth/>) | `split.py` separates the daily growth index into `SPH.csv`, `SPL.csv`, and `SSL.csv`. The `standardized` subfolder contains the group chronologies used in Figure 8 and their processing script. |
| [09 TWD](<../data/09 TWD/>) | `4.R` derives daily TWD from the raw dendrometer records in 07. Figures 6 and 7 use `daily_twd_SPH.csv`, `daily_twd_SPL.csv`, and `daily_twd_SSL.csv` directly. |

## Interpretation of the figures

### Tree-ring analysis

**Figure 3A.** Raw TRW is expressed in millimetres. The Pettitt test identifies a change point in the annual difference between mean TRW of live and dead trees (live minus dead). The estimated boundary year is 1968. The table averages annual core means over 1937–1967 and 1969–2022, excluding the boundary year.

The script fits a linear mixed-effects model to raw TRW in the shared years after the Pettitt change point (1969–2022). It averages cores within each tree and year. Survival status and calendar year are fixed effects, with year treated as a categorical variable. A random intercept for each tree accounts for repeated observations, and an AR(1) structure models residual autocorrelation within trees.

The console reports the estimated difference in TRW (dead minus live, in mm), its 95% confidence interval, and a two-sided P value conditional on the selected year. A Bonferroni sensitivity check accounts for the 85 candidate splits. The model tests the average difference over the selected period and does not identify the first year of significant divergence.

**Figures 3B–G.** The ring-width index (RWI) and LWBI chronologies use a 30-year spline. Panels D–G use centred 21-year windows to show variability, mean interseries correlation (Rbar), and the expressed population signal (EPS). Dead/Live is the mean of the within-window ratios of standard deviations.

**Figure 4.** The analysis uses first differences of annual chronologies and monthly climate series over 1970–2022. Panels A–D show monthly Pearson correlations. Panels E and F show the mean May–August difference in climate response (dead minus live) estimated from linear mixed-effects models. Horizontal bars show 95% confidence intervals. Asterisks indicate two-sided *P* < 0.05.

### Daily monitoring

| Group | Species | Trees | Survival status |
|---|---|---:|---|
| SPH | Chinese pine | 7 | Survived |
| SPL | Chinese pine | 8 | Survived |
| SSL | Qinghai spruce | 8 | Subsequently died |

**Figures 5 and 6.** Each tree’s reference value is its mean daily growth index or TWD over 14 June–21 August in 2019 and 2020. The curves show group medians of percentage changes in centred seven-day means relative to each tree’s reference. Vertical markers compare SSL with SPH separately for growth and TWD. Positive stem-radius changes can include rehydration.

**Figure 7.** Each tree’s cumulative value for 14 June–21 August is compared with its mean total for the same period in 2019 and 2020. Percentage change equals 100 × (current total / reference total − 1). Circles represent individual trees and diamonds represent group medians.

**Figure 8.** Positive daily deviations from the annual group median are ranked from largest to smallest to calculate cumulative contributions. High-growth days have a within-group annual percentile rank above 90%. Rainfall classes include only days with measurable precipitation.

## Software and file paths

The study workstation uses Windows, Python 3.12.6, R 4.4.1, and Times New Roman. The scripts use absolute paths under `D:\code`, `D:\data`, `D:\results`, and the external locations listed above.

| Component | Packages or software |
|---|---|
| Numerical analysis and plotting | NumPy 2.1.2, pandas 2.2.3, SciPy 1.14.1, Matplotlib 3.9.2 |
| Maps and NetCDF files | xarray 2025.11.0, netCDF4 1.7.3, GeoPandas 1.0.1, Cartopy 0.24.1, Shapely |
| Tree-ring analysis and climate models | dplR 1.7.8 and nlme 3.1-164 for Figure 3 and lme4 1.1.37 for Figure 4 |
| TWD processing | treenetproc 0.1.4 and dplyr 1.1.4 |
| Figure 1 layout | Adobe Photoshop |

Figures 3 and 4 call R from Python. Both scripts check `C:\Program Files\R\R-4.4.1\bin\Rscript.exe` first, then search the system `PATH`. The plotting scripts write to the corresponding PNG files in `D:\results`. The Photoshop project and Word captions are maintained separately.
