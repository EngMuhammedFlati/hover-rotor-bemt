# Hover rotor performance: momentum theory and BEMT with verification and validation

[![Code DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24723137.svg)](https://doi.org/10.5281/zenodo.24723137)
[![Report DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24726190.svg)](https://doi.org/10.5281/zenodo.24726190)

MATLAB code for the hover performance of a helicopter rotor, using simple momentum theory and
blade element momentum theory (BEMT) with Prandtl tip loss. The code is checked in two ways:

- **Verification**: 28 tests against exact answers (standard atmosphere table, hand calculation,
  ideal-twist rotor, exact inflow for linear twist, grid convergence with GCI, tip-loss limits).
  All 28 pass.
- **Validation**: comparison with the four rotor tests of Knight and Hefner (NACA TN-626, 1937),
  using airfoil inputs from their separate airfoil tests, with no tuning.

The full write-up is in [`report/Hover_Rotor_VnV_Report.pdf`](report/Hover_Rotor_VnV_Report.pdf), also published
as a technical report on Zenodo: https://doi.org/10.5281/zenodo.24726190

## Main results

| Model | Mean thrust error | Mean power error at the measured thrust |
|---|---|---|
| BEMT + Prandtl tip loss | 7.6 % | 8.0 % |
| BEMT, no tip loss | 10.6 % | 10.1 % |
| Modified momentum theory (kappa = 1.15) | n/a | 13.3 % |

29 test points, pitch 2 to 12 deg. At 10 deg pitch and above the thrust error is at most 4.7 %.
Power is under-predicted by up to 10 % because the model blades have more drag than the 2D airfoil
tests show.

A parametric study with realistic inputs gives about 5.9 MW (6.3 MW with the validation correction)
to hover 27,500 kg with an 11 m, 5-blade rotor at sea level.

## Folder layout

| Folder | Content |
|---|---|
| `src/` | `isa_atmosphere.m`, `momentum_hover.m`, `bemt_hover.m` |
| `tests/` | `verify_all.m` (28 tests) and its plot script |
| `validation/` | Knight and Hefner data (typed from Tables I to VI), `validate_knight_hefner.m`, plot script |
| `studies/` | `chapter4_redo.m`: parametric study with realistic inputs, and its plot script |
| `results/` | CSV results and figures written by the scripts |
| `report/` | LaTeX source and PDF of the report |

## How to run

MATLAB (tested with R2025b, no toolboxes needed). From the repository folder:

```matlab
run_all
```

or one study at a time:

```matlab
addpath('src','tests','validation','studies');
verify_all              % verification, prints a pass/fail table
validate_knight_hefner  % validation against NACA TN-626
chapter4_redo           % parametric study
```

In desktop MATLAB, `verify_all` also draws its plot. All figures can be drawn from the CSV results
with Python 3 (`pip install -r requirements.txt`):

```
python tests/plot_verification.py
python validation/plot_validation.py
python studies/plot_chapter4.py
```

## Test data

M. Knight and R. A. Hefner, *Static Thrust Analysis of the Lifting Airscrew*, NACA TN-626, 1937.
Free PDF: https://ntrs.nasa.gov/citations/19930081433

Note: Knight and Hefner define `T = (rho/2) pi R^2 (Omega R)^2 C_T` and
`Q = (rho/2) pi R^2 (Omega R)^2 R C_Q`. Their `C_T` and `C_Q` are twice the modern `C_T` and `C_P`;
the validation script divides them by 2. The script also checks every typed value against the
`C_T/sigma^2` and `C_Q/sigma^3` columns of the same tables.

## Background

This work rebuilds and extends the author's B.Sc. graduation project at Karary University (2025),
a team project with Ahmed Ammar Osman and Jassam Altaj Omer. The original code was lost; this is a
new implementation with verification and validation added.

## Citation

Report:
M. A. K. Flati, *Hover Performance of a Helicopter Rotor: A Rebuilt Momentum and Blade Element Code
with Verification and Validation*, technical report, Zenodo, 2026. https://doi.org/10.5281/zenodo.24726190

Code:
M. A. K. Flati, *Hover rotor performance: momentum theory and BEMT with verification and validation*,
software, Zenodo, 2026. https://doi.org/10.5281/zenodo.24723137 (all versions;
v1.0.0 is https://doi.org/10.5281/zenodo.24723138). See also `CITATION.cff`.

## License

Code: MIT License (see `LICENSE`). Report text and figures: CC BY 4.0.
The NACA test data are a U.S. government work.
