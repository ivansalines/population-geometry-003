# Population Geometry v128 | VM measurements

## Rotation at 4096 panels

|Source|Model|Min rate|Max rate|Net degrees|Nonpositive steps|Second derivative zeros in f order|
|---|---|---:|---:|---:|---:|---|
|14977|reference|9.15374|75.4354|157.71|0|km 3.4070353|
|14977|half_slope|9.15356|75.4371|157.711|0|km 3.4070338|
|14977|back|9.18075|75.2398|157.64|0|km 3.4101014|
|14979|reference|1.37062|209.365|168.893|0|km 2.4380504, W2 3.5388423, kp 3.6932781, Ch2 3.8932893|
|14979|half_slope|1.37056|209.368|168.893|0|km 2.4380527, W2 3.5388260, kp 3.6932569, Ch2 3.8932614|
|14979|back|1.38644|208.948|168.906|0|km 2.4409949, W2 3.5466971, kp 3.7022161, Ch2 3.9036446|
|16001|reference|3.60521|140.878|167.951|0|km 2.6488988|
|16001|half_slope|3.60511|140.882|167.951|0|km 2.6488993|
|16001|back|3.61919|140.533|167.93|0|km 2.6508022|

## Diagnostics

- Uniform pairs 65691
- Nonpositive original rates 0
- Fixed-scale and increasing-clock disagreements 0
- Nonpositive rates for the two moving scales 1587 and 32676
- Nonpositive rates from height differences across all steps 0
- Maximum absolute parent_delta 8.86757e-12 over 108 values
- Maximum absolute grid_delta 2.43333e-07 over 108 values
- Maximum absolute offset 0.0042851 over 162 values
- Maximum absolute max_replay 0 over 27 values
- Maximum absolute arc_error 3.93463e-13 over 1053 values
- Maximum absolute max_identity 5.68434e-13 over 405 values
- Maximum absolute max_height_error 0.0681165 over 81 values
- Maximum absolute max_angle_error 0.000110575 over 81 values

Rates are degrees per unit weight or clock. Compare finite differences across step sizes. Clock-specific second derivative zeros can move. Sign preservation for fixed positive scales follows analytically. Finite samples cannot certify continuous monotonicity.
