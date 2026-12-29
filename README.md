# Climate, distance and lost ranges in endemic plants: code and data

Code, result tables and figure data for the paper **"Climate alone rarely explains narrow plant ranges: evidence from distance, measured tolerance and fossils"** by Pritish Ali, Ashif Ali and Mahasin Ali Khan. The paper is a manuscript prepared for the *Journal of Biogeography*; its DOI will be added here when it is published.

The study maps the climates of 59,759 narrow-range plant species, measures suitable land beyond their present ranges, compares natural spread with spread by people, tests measured heat and frost tolerance, and uses fossils to ask where restricted genera once lived.

## What is here

| Folder | Contents |
|---|---|
| `code/fig1_…` to `fig7_…` | One script for each figure of the paper; `common.py` holds the shared style and map projection |
| `code/analysis_record/` | The full log of the analysis code, the log of the tolerance tests, and the script that read the GBIF snapshot |
| `data/results/` | Result tables behind the numbers in the paper |
| `data/figure_inputs/` | Map counts, fossil sites and other data that the figure scripts read |
| `figures/` | The seven figures as PNG files |

## Redraw the figures

Python 3.13 was used.

```
pip install -r requirements.txt
cd code
python fig1_world_maps.py
```

Figures 1, 2, 3, 6 and 7 need nothing more. Figure 5 also needs the WorldClim 2.1 bioclimatic variables at 5 minutes ([download](https://geodata.ucdavis.edu/climate/worldclim/2_1/base/wc2.1_5m_bio.zip)), because WorldClim does not allow its files to be passed on. Unzip them and give the folder:

```
python fig5_two_genera.py path/to/wc2.1_5m_bio
```

Figure 4 needs the Excel file of the plant thermal tolerance dataset ([download](https://doi.org/10.6084/m9.figshare.31456846)), which states no license and is therefore not copied here:

```
python fig4_tolerance.py path/to/the_file.xlsx
```

## The full analysis

`code/analysis_record/analysis_record.py` lists every step in the order in which it ran. It is a log, not a program to run from start to finish. Some cells need the memory left by earlier ones, five failed and were redone, and cells 8 to 24 mostly test earlier questions that the paper does not use (cell 18 prepares the soil layers, which are used later). Some cells also call a plotting helper that is not included; it changes only how figures look. The main steps are:

| Cells | Step |
|---|---|
| 1 to 7 | Checklist, GBIF records and climate grids |
| 25 to 29 | Endemics by country, the soil check, and where introduced endemics settled |
| 31 to 37 | Species ages, seeds and dispersal types |
| 38, 39 | Narrow-range species without country borders, climate classes, ecoregions |
| 40 to 43 | Models of distance and sea in 500 km blocks, and ice-age climate |
| 46 to 51 | Fossils and the share of empty places once occupied |
| 52 to 58 | Restricted genera, *Davidia*, *Ancistrocladus* and naturalization |
| 60 to 64 | Climate definitions, held-out records, world maps and random ranges |
| 71 | Final tables for Figure 2 |
| 90 | Real and random ranges by continent |

This log uses an earlier numbering: its figures 4, 5 and 6 are figures 5, 6 and 7 of the paper. `code/analysis_record/tolerance_record.py` lists the later steps T1 to T6 in the same way: heat tolerance (T1 to T3, T6), frost tolerance (T4 to T6) and introduced records against native climate limits (T5, T6).

The complete run reads about 659 million plant records straight from the GBIF snapshot and needs about 2 GB of other source files.

## Source data

Please cite the sources as well as this archive. Their own terms apply.

| Source | Version used |
|---|---|
| GBIF occurrence snapshot | 1 December 2026, https://doi.org/10.15468/dl.kbnnz3 |
| World Checklist of Vascular Plants | June 2026, https://sftp.kew.org/pub/data-repositories/WCVP/ and https://doi.org/10.1038/s41597-021-00997-6 |
| WorldClim 2.1; WorldClim 1.4 for the last ice age | https://worldclim.org and https://doi.org/10.1002/joc.5086 |
| Ecoregions 2017 | https://doi.org/10.1093/biosci/bix014 |
| SoilGrids 2.0 | https://doi.org/10.5194/soil-7-217-2021 |
| Paleobiology Database | downloaded 28 December 2026, https://paleobiodb.org |
| Dated seed plant tree (Smith & Brown 2018) | https://doi.org/10.1002/ajb2.1019 |
| AusTraits | 8.0, https://zenodo.org/records/24543275 |
| Plant thermal tolerance dataset (heat) | version 6, https://doi.org/10.6084/m9.figshare.31456846.v6 |
| GlobTherm (frost) | https://doi.org/10.1038/sdata.2018.22, data https://doi.org/10.5061/dryad.1cv08 |
| EuDiS | https://doi.org/10.3897/BDJ.11.e104079 |

## Main tables

**`data/results/narrow_range_species.csv.gz`** has one row for each of the 59,759 species.

| Column | Meaning |
|---|---|
| `wcvp_id`, `species`, `authors`, `family` | Name in the World Checklist of Vascular Plants |
| `main_region_code`, `main_region`, `main_continent` | Botanical region (level 3) with most native cells, and its continent |
| `native_cells` | Occupied native map cells of 5 arc minutes |
| `radius_95_km` | Distance from the most central cell that holds 95% of native cells |
| `suitable_within_200km_km2` | Suitable land within 200 km of a native cell |
| `suitable_connected_200_1000km_km2` | Suitable land on the same landmass, 200 to 1,000 km away |
| `suitable_connected_beyond_1000km_km2` | Suitable land on the same landmass, more than 1,000 km away |
| `suitable_across_sea_km2` | Suitable land across sea, more than 200 km away |
| `class` | First class with at least 10,000 km²: connected within 1,000 km, across sea, distant connected land, or almost none elsewhere |

These values use the main climate definition. They describe climate only and do not show that a species could live there.

| Other tables in `data/results/` | Used for |
|---|---|
| `climate_classes_by_continent.csv` | Fig. 2a |
| `climate_bound_by_records.csv` | Fig. 2b |
| `real_vs_random_ranges.csv`, `real_vs_random_by_continent.csv` | Fig. 2c |
| `climate_definition_checks.csv` | Checks on the climate definition |
| `occupancy_by_distance_blocks.csv`, `barrier_models_blocks.csv` | Fig. 3 |
| `tolerance_tests.csv` | Heat and frost tolerance of narrow-range against wider-ranged species, all checks |
| `introduced_vs_native_climate.csv` | Fig. 4c: share of records inside native climate limits, one row per species |
| `davidia_fossil_sites_climate.csv` | Fig. 5 (sites other than Gurha are approximate) |
| `restricted_genera_past_ranges.csv` | Fig. 6 |
| `share_once_occupied.csv`, `genera_lost_from_suitable_regions.csv` | Fig. 7a,b |
| `reestablishment_tests.csv` | Fig. 7c |
| `age_and_seed_effects.csv` | Age and seed results |

`data/figure_inputs/heat_species_ranges.csv` and `frost_species_ranges.csv` give the native range size and climate limits of the species with measured tolerance. The first covers all matched species; the tests use the 826 that were measured beside another species.

In all tables, `bound` means almost no suitable climate elsewhere, `near` connected land within 1,000 km, `far` distant connected land, and `sea` land across sea. `lo` and `hi` are the ends of 95% intervals. In `share_once_occupied.csv` these come from resampling genera; for all regions together, the paper reports the wider interval from resampling regions, in the last two columns.

## Licenses

Code: MIT (`LICENSE`). Tables and figures: CC BY 4.0 (`LICENSE-DATA.md`).

## Authors

- Pritish Ali, National Institute of Technical Teachers’ Training and Research, Kolkata 700106, India ([ORCID](https://orcid.org/0009-0006-6147-1203))
- Ashif Ali, Palaeobotany, Palynology and Plant Evolution Laboratory, Department of Botany, Sidho-Kanho-Birsha University, Purulia 723104, India ([ORCID](https://orcid.org/0000-0003-0236-7060))
- Mahasin Ali Khan, same laboratory as Ashif Ali ([ORCID](https://orcid.org/0000-0003-4060-5584))

To ask a question or report a problem, open an issue in this repository.
