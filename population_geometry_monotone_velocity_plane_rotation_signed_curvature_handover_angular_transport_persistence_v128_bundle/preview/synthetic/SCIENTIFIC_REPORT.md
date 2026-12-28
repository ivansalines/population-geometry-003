# Population Geometry v128 | Synthetic controls

## Rotation at 128 panels

|Source|Model|Min rate|Max rate|Net degrees|Nonpositive steps|Second derivative zeros in f order|
|---|---|---:|---:|---:|---:|---|
|1|demo|7.44875|127.066|176.944|0|km 2.5000000|
|1|control|-3.60787|229.183|141.393|102|km 1.0000000|

## Diagnostics

- Uniform pairs 1830
- Nonpositive original rates 306
- Fixed-scale and increasing-clock disagreements 0
- Nonpositive rates for the two moving scales 255 and 990
- Nonpositive rates from height differences across all steps 504
- Maximum absolute grid_delta 0 over 22 values
- Maximum absolute offset 1.65793e-10 over 18 values
- Maximum absolute max_identity 2.27374e-13 over 90 values
- Maximum absolute max_height_error 8.49164e-09 over 18 values
- Maximum absolute max_angle_error 0.652042 over 18 values

Rates are degrees per unit weight or clock. Compare finite differences across step sizes. Clock-specific second derivative zeros can move. Sign preservation for fixed positive scales follows analytically. Finite samples cannot certify continuous monotonicity.

Analytic fixtures repeat under three grid labels. The reversal control must show negative rates.
