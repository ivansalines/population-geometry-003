# Population Geometry v129 | VM measurements

## Critical levels and near-threshold powers at 4096 panels

|Source|Model|Fold f|Negative λ|Right λ|Width power|Loss power|Edge power|Lag / width at 1e−7|
|---|---|---:|---:|---:|---:|---:|---:|---:|
|14977|reference|0.68136274|-1.936309692|0.38869602|0.499983|1.499967|0.999956|0.554810|
|14977|half_slope|0.68136238|-1.936312751|0.38869448|0.499986|1.499976|0.999957|0.184336|
|14977|back|0.68264523|-1.934995611|0.38904199|0.499995|1.499979|0.999957|0.557119|
|14979|reference|0.21367680|-2.282241687|0.11276306|0.499998|1.499985|0.999956|0.531265|
|14979|half_slope|0.21367966|-2.282234799|0.11275876|0.499997|1.499984|0.999956|0.506182|
|14979|back|0.21448978|-2.284463541|0.11410037|0.499998|1.499986|0.999957|0.574219|
|16001|reference|0.24711433|-2.635242884|0.24696433|0.500001|1.499995|0.999961|0.527627|
|16001|half_slope|0.24711657|-2.635240904|0.24696139|0.500000|1.499992|0.999962|0.433592|
|16001|back|0.24766572|-2.635220668|0.24745622|0.499999|1.499990|0.999961|0.498038|

## Diagnostics

- Uniform pairs 65691
- Interior windows 351
- Resolved returns 345
- Maximum absolute grid_level 8.803e-09 over 18 values
- Maximum absolute grid_f 5.06914e-09 over 18 values
- Maximum absolute golden_gap 1.98164e-06 over 27 values
- Maximum absolute golden_level 2.2031e-11 over 27 values
- Maximum absolute max_replay 0 over 27 values
- Maximum absolute max_residual 9.43579e-12 over 351 values
- Maximum absolute area_diff 1.14448e-06 over 351 values
- Maximum absolute angle_diff 1.60784e-06 over 351 values

The reported fit uses 1e−7 through 1e−4 relative to each case’s own threshold. Compare the other bands and grid shifts before interpreting the finest excesses. The positive onset is tied to the chosen domain. Signs on finite grids are numerical evidence only.
