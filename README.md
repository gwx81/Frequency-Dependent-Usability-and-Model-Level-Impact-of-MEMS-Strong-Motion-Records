# Sichuan EAS ground-motion models

Model resources for *Frequency-Dependent Usability and Model-Level Impact of MEMS Strong-Motion Records for EAS-Based Ground-Motion Modeling in Sichuan, China*.

## Model coefficients

The `coefficients` directory contains the FBA-only reference model (`FBA.csv`) and the expanded FBA + MEMS model (`FBA_MEMS.csv`). Both tables cover 193 frequencies. Use the coefficients with the equations in the paper, with moment magnitude, rupture distance and source depth in kilometres, and effective amplitude spectrum (EAS) in g·s.

- `Hz` and `log10_f` give frequency in hertz and its base-10 logarithm.
- `c1` is the intercept, `c2` and `c3` are the magnitude coefficients, `c4` is the geometric-spreading coefficient, `c7` is the anelastic-attenuation coefficient, and `c8` is the depth coefficient. These are the final smoothed values used for prediction. `cN` and `cM` control the magnitude hinge.
- `c1_sd`, `c2_sd`, `c3_sd`, `c4_sd`, `c7_sd`, and `c8_sd` are posterior standard deviations of the unsmoothed estimates from the corresponding regression stages.
- `tau`, `phi_s2s`, and `phi_ws` are the between-event, site-to-site, and within-site standard deviations in natural-log units. The corresponding columns with the `_sd` suffix give the posterior standard deviations of these three estimates.

## Stan models and spatial grids

The `stan` directory contains the eight UTF-8 source files. Prefixes 01–07 identify successive regression stages. File 08 fits the spatial station model.

The `grids` directory contains the spatial station terms for the reference model (`FBAgrid`) and the expanded model (`ALLgrid`) at approximately 0.5, 1, and 10 Hz. The first row gives longitude in degrees east and the first column gives latitude in degrees north. Grid values are spatial terms in natural-log units.

Raw waveforms and record-level flatfiles are subject to data-sharing restrictions.
