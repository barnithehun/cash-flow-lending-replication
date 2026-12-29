# Replication package

*Bankruptcy Resolution and the Macroeconomics of Cash Flow-Based Lending*, Barnabás Székely

The package has two parts. `Data/` (R) builds the datasets and produces the empirical tables, figures and calibration targets. `Model/` (Julia) solves the structural model and produces its tables and figures. The model part only needs two files from the data part, `calib_targets.csv` and `liquidation_by_size.csv`, which are included in `Data/output/`.

## Data sources

| Source | Content | Access | Place in the package |
|---|---|---|---|
| Compustat North America (S&P Global) | Quarterly firm data, 2000-2024 | WRDS subscription | `Data/raw/wrds/`, downloaded by `1_download_wrds.R` |
| Capital IQ, Capital Structure (S&P Global) | Debt contracts and exchange rates, 2000-2024 | WRDS subscription | `Data/raw/wrds/`, downloaded by `1_download_wrds.R` |
| Integrated Database (Federal Judicial Center) | Bankruptcy cases | Public, <https://www.fjc.gov/research/idb> | `Data/raw/idb/`, see below |
| Treasury rates, H.15 (Federal Reserve Board) | Monthly treasury yields by maturity | Public | `Data/raw/treasury_rates.csv`, included |

Compustat and Capital IQ are licensed and cannot be shared, so the package does not contain these data or files derived from them at the firm or contract level.

The IDB files of the bankruptcy cases are published in SAS format. Convert the snapshot files used in `3_clean_bankruptcies.R` with `haven::read_sas()` and save them with `saveRDS()` in `Data/raw/idb/`. The cleaned cases (`Data/processed/idb_cases.RDS`) are included, so the bankruptcy results can be reproduced without this step.

## How to run

**Data** (R 4.5.2). Packages: tidyverse 2.0.0, RPostgres 1.4.10, estimatr 2.0.1, cowplot 1.2.0. Set the environment variables `WRDS_USER` and `WRDS_PASSWORD`, then run in `Data/`:

```
Rscript run_all.R
```

The download takes several hours, the cleaning about an hour and the results less than a minute. The cleaning steps need 32 GB of memory.

**Model** (Julia 1.12.7, package versions in `Manifest.toml`). In `Model/`:

```
julia --project=. -e "using Pkg; Pkg.instantiate()"
julia --project=. -p 5 run_all.jl
```

This takes about 15 minutes with five processes and needs 8 GB of memory. The solutions are saved in `output/equilibria/` and are only solved again if these files are deleted. `calibration.jl` finds the calibrated parameters; it takes several hours, and `run_all.jl` does not need it because the values are stored in `model.jl` and `equilibria.jl`.

## Tables and figures

| Result | Script | Output |
|---|---|---|
| Figure 1 | `Data/code/4_results.R`, part 1 | `Figure_1.pdf` |
| Table 1 | `Model/tables.jl` | `Table_1.csv` |
| Table 2 | Data: `Data/code/4_results.R`, part 6. Model: `Model/tables.jl` | `calib_targets.csv`, `Table_2.csv` |
| Tables 3-7 | `Model/tables.jl` | `Table_3.csv` to `Table_7.csv` |
| Figure 2 | Data: `Data/code/4_results.R`, part 1. Model: `Model/figures.jl` | `liquidation_by_size.csv`, `Figure_2.pdf` |
| Figures 3 and 4 | `Model/figures.jl` | `Figure_3.pdf`, `Figure_4.pdf` |
| Table C.3 | `Data/code/4_results.R`, part 3 | `Table_C3.csv` |
| Figure C.1 | `Data/code/4_results.R`, part 1 | `Figure_C1.pdf` |
| Table D.1 | `Data/code/4_results.R`, parts 1 and 4 | `Table_D1.csv` |
| Table E.1 | `Data/code/4_results.R`, part 5 | `Table_E1.csv` |
| Tables F.1-F.3 | `Model/tables.jl` | `Table_F1.csv`, `Table_F2.csv`, `Table_F3_*.csv` |
| Figures F.1 and F.2 | `Model/figures.jl` | `Figure_F1.pdf`, `Figure_F2.pdf` |
| Numbers in the text | `Data/code/4_results.R`, `Model/tables.jl`, `Model/figures.jl` | `numbers_in_text.csv` in both output folders, `identification.csv` |

Figure A.1 is a diagram, and Tables C.1 and C.2 list variable definitions.

## Structure

```
Data/
  run_all.R                       runs the four steps
  code/1_download_wrds.R          downloads Compustat and Capital IQ
  code/2_clean_compustat_capiq.R  cleans and classifies debt contracts, builds the firm-level panel
  code/3_clean_bankruptcies.R     builds the bankruptcy cases
  code/4_results.R                tables, figures, calibration targets
  raw/  processed/  output/
Model/
  run_all.jl                      solves the model and makes the tables and figures
  model.jl                        parameters, the firm's problem and the debt schedule (Section 3, Appendix B)
  equilibria.jl                   the list of solutions, with the values of the alternative models
  tables.jl, figures.jl           results
  calibration.jl                  internal calibration (Section 4)
  functions/equilibrium.jl        entry, stationary distribution, moments, equilibrium wage
  functions/accounting.jl         defaults, the resource constraint and flows between states
  output/
```

## Notation in the model code

| Paper | Code | | Paper | Code |
|---|---|---|---|---|
| c | `pc` | | σ_υ | `sigma_v` |
| 1 − φ_c | `phi_c_hh` | | σ_τ | `sigma_tau` |
| ζ | `zeta` | | γ | `gam` |
| θ | `theta` | | Π_l, Π_r | `Pi_liq`, `Pi_reo` |
| P_x | `P_x` | | q_0, q_f, β | `beta` |
