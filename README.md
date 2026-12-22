# Going NUTS: robustness of the regional effects of extreme climate events

This repository contains the code for a comment on

> Usman, S., González-Torres Fernández, G. and Parker, M. (2025), "Going NUTS: The regional impact of extreme climate events over the medium term", *European Economic Review*, 105081, https://doi.org/10.1016/j.euroecorev.2025.105081

The authors' original replication package (code, data, README) is kept unchanged in the main folder and comes from https://github.com/MilesIParker/GoingNUTS. All new code is in `robustness/`.

Author of the robustness code: Antonia Vogel (Kiel Institute for the World Economy), antonia.vogel@kielinstitut.de

## What the robustness code does

| File | Content |
|---|---|
| `00_master.do` | sets the paths and runs everything in order |
| `01_prepare_data.do` | the authors' data preparation; adds a region-specific SPI (1991-2020 reference period); all changes marked "AV" |
| `02a_authors_main_analysis.do` | the paper's main analysis on the corrected data (full event history, no regions without climate data, coding fixes) |
| `02b_authors_sample.do` | checks on the authors' own data: clean events, pre-trend, sample, inference, income groups |
| `03_setup.do` | shared setup and helper programs, loaded by 04-07 with `include` |
| `04_descriptives.do` | serial and spatial correlation of events and residuals |
| `05_alternative_estimation.do` | alternative standard errors and specifications |
| `06a_spi_comparison.do` | pooled SPI (authors) vs region-specific SPI |
| `06b_maps.do` | maps of event frequencies and of the events used |
| `07_hazard_specific.do` | LP-DiD with hazard-specific clean controls; drought diagnostics |
| `08_corrected_figure.do` | figures: paper vs corrected estimates |
| `build_centroids.do` | NUTS 2021 centroids and polygons (run once; output included) |

Each do-file starts with a header that lists its inputs, outputs and sections.

## How to run

1. Stata 19.5. All user-written packages are included in `robustness/ado` at the tested versions; `00_master.do` points Stata to that folder.
2. In Stata, set the folder that contains this repository, e.g.
   `global github_folder "C:/Users/<name>/Documents/GitHub"`
3. Run `robustness/00_master.do`. A full run takes about 15 minutes; 01 reads `Macrodata_NUTS3.dta` from the authors' GitHub repository, so it needs internet access.

Results are written to `robustness/output/` (not tracked by git): logs in `output/`, figures and tables in its subfolders.

## Data

Weather, macro and sectoral data: the authors' replication package (see below). NUTS 2021 boundaries: © EuroGeographics for the administrative boundaries, Eurostat GISCO.

---
