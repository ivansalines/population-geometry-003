# Population Geometry v122 | Synthetic control

## Implicit normal profile

|Bridge|Arc panels|Mirror wins|Median positive curvature|Max adjacent curvature change|Max stationary residual|Median absolute Hermite relative error|Verdict agreement|
|---|---:|---:|---:|---:|---:|---:|---:|
|1|32|16/17|0.7968113|—|4.49e-14|0.003257|105/170|
|1|64|16/17|0.7968113|3.091300115887208e-08|2.26e-14|0.0007274|104/170|
|1|128|16/17|0.7968113|4.31633617736793e-11|1.13e-14|0.0002211|105/170|

## Validation

Smallest sampled speed 0.31771. Maximum normalized inverse residual 2e-15.

- Panels 32, step 0.0005, maximum relative stencil difference 8.2017e-06
- Panels 32, step 0.001, maximum relative stencil difference 8.2009e-06
- Panels 32, step 0.002, maximum relative stencil difference 8.2005e-06
- Panels 64, step 0.0005, maximum relative stencil difference 2.3657e-06
- Panels 64, step 0.001, maximum relative stencil difference 2.3712e-06
- Panels 64, step 0.002, maximum relative stencil difference 2.3489e-06
- Panels 128, step 0.0005, maximum relative stencil difference 2.538e-07
- Panels 128, step 0.001, maximum relative stencil difference 2.5209e-07
- Panels 128, step 0.002, maximum relative stencil difference 2.1715e-07

Inspect checks and grid deltas before inferring stability. Tiny inversion residuals concern the numerical arc map. Signs are strict comparisons and rows are correlated.
