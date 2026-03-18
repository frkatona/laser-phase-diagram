# Laser/PDC Statistical Exploration

This file was generated from `laser_pdc_processing_master.csv`.

## Assumptions for derived groups

- `interaction_time_s`: raster dwell (`spot_diameter / scan_speed`) when available, otherwise pulse duration.
- `fourier_green = alpha_ref * interaction_time / green_thickness^2` using `alpha_ref = 1.0e-06 m^2/s`.
- `dose_number = areal_fluence / (rho_cp_ref * delta_T_ref * green_thickness)` using `rho_cp_ref = 2.50e+06 J/m^3/K` and `delta_T_ref = 1200 K`.
- `overlap_number`: pulses per nominal spot transit, only defined when both repetition rate and scan speed are reported.

These are exploratory, order-of-magnitude collapses rather than calibrated material-property models.

## Strongest relationships in this table

- `peak_irradiance_W_cm2` vs `pulse_duration_fs`: n=9, log10(y) = 13.982 + -1.029 log10(x), R^2=0.898, OLS p=0.000104, Spearman rho=-0.749 (p=0.0203)
- `ceramic_thickness_um` vs `fluence_per_pass_J_cm2`: n=8, log10(y) = 1.015 + 0.505 log10(x), R^2=0.546, OLS p=0.0362, Spearman rho=0.790 (p=0.0195)
- `ceramic_thickness_um` vs `line_energy_J_mm`: n=6, log10(y) = 2.028 + 0.055 log10(x), R^2=0.003, OLS p=0.914, Spearman rho=-0.377 (p=0.461)

## Regime-separation observation

- Comparing only positive-ceramic entries, `partial` rows have a much higher median peak irradiance than `full_or_more` rows: 3.10e+11 vs 9.15e+03 W/cm^2.
- Mann-Whitney on log10 peak irradiance gives `U = 16.0`, `p = 0.0286` with `n_partial = 4` and `n_full = 4`.
- Interpreting this cautiously: the rows that fully convert or densify through thickness do not require the highest peak intensity; the highest intensities cluster in localized or partial-conversion regimes.

## Dimensionless takeaways

- The only `crosslink_only` row has `dose_number = 0.0033`.
- Every row with nonzero ceramic output has `dose_number >= 0.667` in this table.
- Among scan-based thermal rows, `fourier_green > 1` appears in Tangermann 2016, Horcher 2024, and Peters 2023, which is consistent with more through-thickness thermal diffusion during the interaction time.
- `overlap_number` spans five orders of magnitude in the few pulsed-scan rows where it can be estimated, from isolated UV pulses up to extreme oversampling in the two-photon case.

## Derived metrics snapshot

```text
            paper conversion_regime  dose_number  fourier_green  overlap_number  ceramic_fraction  ceramic_per_fluence
       Ligon 2019    crosslink_only     0.003333       0.000500             5.0          0.000000             0.000000
        Anas 2022      full_or_more     0.666667       0.300000             NaN          4.000000            20.000000
Konstantinou 2020           partial     1.666667       0.250000        800000.0          0.750000             1.500000
  Tangermann 2016           partial     1.666667       3.174603             NaN          0.666667             1.333333
     Horcher 2024           partial     1.666667       2.604167             NaN          0.625000             1.250000
      Peters 2023      full_or_more     2.500000      11.029412             NaN          1.000000             1.333333
      Kimura 2023      full_or_more     3.333333       0.000060             NaN          1.000000             1.000000
Okoroanyanwu 2021      full_or_more     3.404167       0.015625             NaN          1.000000             0.979192
    Nakajima 2018           partial    20.000000       0.000800         50400.0          0.300000             0.050000
```

## Overlap-only rows

```text
            paper  overlap_number conversion_regime
Konstantinou 2020        800000.0           partial
    Nakajima 2018         50400.0           partial
       Ligon 2019             5.0    crosslink_only
```
