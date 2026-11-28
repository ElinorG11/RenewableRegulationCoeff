[README.md](https://github.com/user-attachments/files/35547089/README.md)
# Renewable Regulation Coefficient Identification

Code and data for the paper

> E. Ginzburg Ganz, J. Belikov, D. Baimel, A. Orda, and Y. Levron,
> "Quantifying Macro-Market Frequency Regulation Capacity of Renewable Fleets Using
> Topology-Agnostic Global Data," submitted to the International Conference on Power
> Systems Transients (IPST 2027), Bologna, Italy, June 6-10, 2027.

The repository estimates the regulation coefficients of the conventional, storage, wind
and solar fleets of a power system from public aggregate data only: generation by fuel
type, actual demand, and the day-ahead demand forecast. No system frequency, market
schedule or asset measurement is used.

## Method in brief

Each fleet absorbs a share `s_i = R_i / beta` of the mismatch between the demand and its
forecast, where `R_i` is the regulation coefficient of the fleet and `beta` is the
composite response of the system. The estimator has three stages:

1. **First stage.** RANSAC regression of the fleet output increments on the load forecast
   error increments, on intervals where the fleet schedule is held. It gives the
   conventional and storage shares at night and the storage share during the day.
2. **Second stage.** The wind share at night is the remainder, `1 - s_T - s_B`.
3. **Third stage.** The solar coefficient follows from the change of the storage share
   between night and day, `r_S = s_B(night) / s_B(day) - 1`.

The results are the normalised coefficients `r_i = R_i / beta_N`, where `beta_N` is the
night-time composite response. Confidence intervals come from a bootstrap over whole days.
Equation numbers in the code comments refer to Section II of the paper.

## Requirements

- MATLAB R2020a or later.
- No toolboxes.
- About 100 MB of free memory; the first run reads four Excel files and takes about a
  minute, later runs use a cache.

## Installation

Clone the repository and keep the data files in one folder:

```
git clone https://github.com/ElinorG11/RenewableRegulationCoeff.git
```

No further installation is needed. `regcap_noga.m` is a single self-contained file.

## Data files

The data are public 5-minute series of the Israeli system operator, NOGA
(https://www.noga-iso.co.il/systemoperationunit/piechartspage/), downloaded on
28 September 2026. Values are in MW. The files are found by name pattern, so any prefix
in the file name is allowed.

| File | Used | Content taken |
|---|---|---|
| `SystemDemand_01_04_2023-28_09_2026_he-IL.xlsx` | Yes | Day-ahead demand forecast (column 3), actual demand (column 5) |
| `Energy_01_04_2023-28_09_2026_he-IL_part3.xlsx` | Yes | Coal, gas, diesel, fuel oil, other, solar thermal, biogas, demand response (conventional fleet); photovoltaic (solar fleet); wind |
| `Renewable_01_04_2023-28_09_2026_he-IL.xlsx` | Yes | Photovoltaic combined with storage (column 7) |
| `Storage_01_04_2023-28_09_2026_he-IL.xlsx` | Yes | Pumped storage and batteries, signed: discharging positive, charging negative |
| `Energy_..._part1.xlsx`, `Energy_..._part2.xlsx` | No | They end on 31 July 2025; the signed storage series starts on 16 July 2025, so part 3 covers the usable period |
| `CO2_emmisions_01_06_2023-28_09_2026_he-IL.xlsx` | No | Not part of the method |
| `weather_tel_aviv_hourly.csv` | No | Not part of the method |

File layout: row 1 is the download stamp, row 2 holds the Hebrew headers, and the data
start in row 3. Column 1 is the date, column 2 the time of day. The text `-` marks a
missing value.

Fleet definitions:

- **Conventional:** coal, gas, diesel, fuel oil, other, biogas, solar thermal, demand response.
- **Storage:** pumped storage, batteries, photovoltaic combined with storage.
- **Wind:** wind.
- **Solar:** photovoltaic.

## How to run

In MATLAB, from the folder that contains `regcap_noga.m`:

```matlab
results = regcap_noga('path/to/data/folder');
```

or, when the data files are in the current folder:

```matlab
results = regcap_noga;
```

The first run stores `regcap_noga_cache.mat` in the data folder. Delete it after
replacing the data files.

### Modes

Set `P.mode` in the `USER SETTINGS` block at the top of the file.

- `'hybrid'` (default). Proof of concept with known coefficients, as in the paper. The
  demand, its forecast and the shapes of all schedules come from the published series.
  The fleet outputs are calculated from the model with the prescribed coefficients
  `P.R = [600 80 10 -40]` MW s/rad, and the estimates are compared with them.
- `'real'`. The estimator is applied to the published fleet outputs as they are.

### Main settings

| Setting | Default | Meaning |
|---|---|---|
| `P.nDays` | 90 | Number of most recent valid days in the estimation window |
| `P.tau` | 15 | Market interval in minutes |
| `P.balThr` | 50 | Balance threshold in MW |
| `P.K` | 1000 | RANSAC trials |
| `P.piMin` | 0.2 | Minimum supporting fraction |
| `P.nBoot` | 200 | Bootstrap resamples of whole days |
| `P.windows` | 15:15:90 | Window lengths of the convergence figure, in days |
| `P.seed` | 1 | Random seed |
| `P.saveOutput` | true | Write figures and tables to disk |

## Output

Printed in the command window, returned in `results`, and written to the folder
`regcap_results` inside the data folder:

| File | Content |
|---|---|
| `table1_coefficients.csv` | Prescribed and estimated normalised coefficients, 95 % intervals, errors, absolute values |
| `table2_stage1.csv` | First stage: number of intervals, supporting fraction, tolerance, shares |
| `fig1_day_timeseries.pdf` | One day: fleet outputs, demand against forecast, load forecast error |
| `fig2_stage1_ransac.pdf` | First stage: increments, supporting set, fit and tolerance band |
| `fig3_excitation_sets.pdf` | Daily profile of the regressor, and when the night and day sets occur |
| `fig4_coefficient_errors.pdf` | Estimation errors of the four coefficients with 95 % intervals |
| `fig5_window_convergence.pdf` | Estimates against the length of the estimation window |

## Results of the paper

Hybrid mode, 90 days from 30 June to 27 September 2026:

| Fleet | Prescribed | Estimate | 95 % interval |
|---|---|---|---|
| Conventional | 0.8696 | 0.8528 | [0.8469, 0.8588] |
| Storage | 0.1159 | 0.1148 | [0.1135, 0.1166] |
| Wind | 0.0145 | 0.0324 | [0.0260, 0.0380] |
| Solar | -0.0580 | -0.0689 | [-0.0838, -0.0397] |

The random numbers depend on the MATLAB release, so small differences are expected.

## Limitations

- The coefficients are identified relative to `beta_N`. Absolute values in MW s/rad need
  `beta_N` from another source.
- The case study is a simulation-based proof of concept: the fleet outputs are calculated
  from the model that the estimator assumes. Secondary control is not modelled.
- The first stage assumes that the conventional and storage schedules are held in blocks.
- The wind coefficient is a remainder and inherits the first-stage errors in full.
- The solar coefficient requires the storage fleet to discharge while the solar fleet
  produces.

## Contact

Elinor Ginzburg Ganz, Technion - Israel Institute of Technology, elinor.g@campus.technion.ac.il
