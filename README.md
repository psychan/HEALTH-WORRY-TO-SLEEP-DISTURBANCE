# From Health Worry to Sleep Disturbance — analysis code

Reproducible R code for the manuscript *“From Health Worry to Sleep Disturbance:
Uncovering the Temporal Pathways of Mental Health During the Pandemic.”*

The pipeline rebuilds the weekly analysis sample from the raw app export, fits a
ten-node multilevel vector autoregression, derives the temporal, contemporaneous
and between-person networks, and writes every table, figure and sensitivity
analysis reported in the paper.

## Repository layout

```
.
├── run_all.R                 entry point; sources the files below in order
├── R/
│   ├── 00_setup.R            configuration, packages, helper functions
│   ├── 01_data.R             sample construction, estimability gate, lag spacing
│   ├── 02_descriptives_cfa.R descriptives/ICC and the confirmatory model
│   ├── 03_mlvar.R            multilevel VAR, singular-fit audit, stability
│   ├── 04_temporal_edges.R   temporal edge table, centring check
│   ├── 05_contemporaneous_bridge.R  contemporaneous network, bridge strength
│   ├── 06_figures.R          Figures 1–2 and the shared node layout
│   ├── 07_direction.R        direction-difference bootstrap
│   ├── 08_sensitivity.R      six sensitivity analyses
│   ├── 09_ar_between.R       AR coefficients, between-person network (Table 7, Figure 3)
│   └── 99_provenance.R       seed, input checksum, sessionInfo, package versions
├── data/                     place the app export here (not distributed)
├── output/                   all generated tables and figures (git-ignored)
├── install_packages.R        installs the required CRAN packages
├── LICENSE                   MIT licence for the code
└── .gitignore
```

## Data

The individual-level Corona Health data are **not** included in this repository;
they remain under the terms of the Corona Health data-use agreement (Winter et
al., 2026). Request access through the Corona Health project and place the export
at `data/EMA1.csv`.

Required columns (one row per questionnaire submission):

| Column | Meaning | Coding |
|---|---|---|
| `user_id` | participant identifier | integer |
| `collected_at` | submission timestamp | `d/m/Y H:M`, parsed with `lubridate::dmy_hm()` |
| `covid1` | current COVID-19 infection | 0/1 (2 = recovered recoded to 0) |
| `mhem1` | general self-rated health | 1 (very good) – 5 (very bad) |
| `phqd_a` | health worry / pandemic stressor | 0–2 |
| `phq9_d` | depressive symptoms | 0–3 |
| `phq9_i` | self-harm / suicidal ideation | 0–3 |
| `gad7_c` | anxiety symptoms | 0–3 |
| `qol17` | quality of life | 1–5 (higher = better) |
| `schlaf_5` | sleep-related functional interference | 0–4 |
| `sport2` | physical activity | 1–5 |
| `alk_1` | alcohol use days | 0–4 |

Rows are collapsed to one entry per person-day (earliest) and then to one entry
per consecutive seven-day block; participants contribute at least three blocks.
The common sample used by all ten equations requires complete data on all ten
nodes and an available within-person lag.

## Requirements

- R 4.3.3 (tested version)
- CRAN packages: `dplyr`, `tidyr`, `lubridate`, `lavaan`, `lme4`,
  `idiographic`, `qgraph`; `networktools` is optional (used for the bridge
  cross-check and skipped with a message if absent).

```r
source("install_packages.R")
```

Exact versions of every package used in a run are written to
`output/package_versions.csv`; `output/sessionInfo.txt` records the full session.

## Running the pipeline

From the repository root:

```bash
Rscript run_all.R                 # full run, 1000 person-level resamples
Rscript run_all.R --fast          # smoke test: skips sensitivity/direction blocks
```

Optional environment variables:

| Variable | Default | Purpose |
|---|---|---|
| `EMA_DATA` | `data/EMA1.csv` | path to the app export |
| `OUT_DIR` | `output` | where tables and figures are written |
| `N_RESAMPLES` | `1000` | bootstrap resamples (use 100 for a quick check) |
| `FAST` | unset | `1` equals `--fast` |

The full run refits the multilevel VAR repeatedly (stability screening,
direction bootstrap, six sensitivity analyses), so it is substantially slower
than the smoke test; use `--fast` while checking the setup.

## Outputs

Main-text tables

| File | Content |
|---|---|
| `Table1_node_coding.csv` | node codes, labels and the direction of higher values |
| `Table2_descriptives.csv` | means, SDs, ICCs, ranges, floor percentages |
| `Table3_temporal_retained.csv` | retained temporal edges |
| `Table4_contemporaneous.csv` | contemporaneous partial correlations |
| `TableS7_bridge_strength.csv` | bridge strength by node (Table 5 in the manuscript) |
| `Table6_AR.csv` | autoregressive coefficients |
| `Table7_between_person.csv` | long format: between-person covariance and partial r |
| `Table7_between_person_pcor.csv` | wide partial-correlation matrix |
| `Table7_manuscript_matrix.csv` | manuscript layout: SD diagonal, covariance below, partial r above |

Supplementary and diagnostic outputs include `TableS0_sample_flow.csv`,
`TableS1_lag_spacing_*.csv`, `TableS2*_cfa_*`, `TableS3*_item_selection.csv`,
`TableS4_per_node_n.csv`, `TableS5_stability_audit.csv`,
`TableS6_temporal_full.csv`, `TableS8_direction_difference.csv`,
`TableS9_standardized_edges.csv`, `TableS10_sensitivity_summary.csv`,
`TableS11*`, `TableS12_node_estimability.csv`,
`TableS13_lagged_covariates.csv`, `TableS15_between_conditional.csv`,
plus `Results_AR_between.txt` and `Figure_notes.txt`.

Figures are written as PDF: `Figure1_temporal.pdf`,
`Figure2_contemporaneous.pdf`, `Figure3_between_person.pdf`. Figure 3 reuses the
node layout exported by `06_figures.R`, so Figures 1–3 share coordinates.

## Reproducibility notes

- The seed is fixed in `R/00_setup.R` (`seed = 1`) and applied before fitting.
- `99_provenance.R` records the run timestamp, seed, number of resamples, input
  path and MD5 checksum, `sessionInfo()`, and package versions.
- Each analysis block writes its own CSV, so intermediate results can be
  inspected without refitting the model.
- `data/` and `output/` are git-ignored; only code and documentation are tracked.

## Licence and citation

Code: MIT (see `LICENSE`). The Corona Health data remain governed by their own
data-use terms and are not relicensed here.

If you use this code, please cite the accompanying manuscript. Author list,
journal and DOI will be added at publication.
