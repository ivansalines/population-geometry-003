# Population Geometry v122 | VM measurements

## Implicit normal profile

|Bridge|Arc panels|Mirror wins|Median positive curvature|Max adjacent curvature change|Max stationary residual|Median absolute Hermite relative error|Verdict agreement|
|---|---:|---:|---:|---:|---:|---:|---:|
|14977|1024|0/51|0.5418275|—|1.36e-14|0.07|510/510|
|14977|2048|0/51|0.5418275|1.3259182640723566e-10|1.03e-14|0.08097|510/510|
|14977|4096|0/51|0.5418275|9.378386955916085e-12|1.34e-14|0.07738|510/510|
|14979|1024|51/51|0.9695244|—|1.47e-14|0.07013|510/510|
|14979|2048|51/51|0.9695244|3.737273823745113e-10|1.63e-14|0.06539|510/510|
|14979|4096|51/51|0.9695244|2.3203772236968234e-11|1.94e-14|0.07356|510/510|
|16001|1024|51/51|0.6548172|—|1.38e-14|0.04772|510/510|
|16001|2048|51/51|0.6548172|1.9607482304451196e-10|1.34e-14|0.07836|510/510|
|16001|4096|51/51|0.6548172|1.1456280368804528e-11|9.74e-15|0.05855|510/510|

## Validation

Smallest sampled speed 0.17562. Maximum normalized inverse residual 2e-15.

- Panels 1024, step 0.0005, maximum relative stencil difference 1.5702e-06
- Panels 1024, step 0.001, maximum relative stencil difference 1.4539e-06
- Panels 1024, step 0.002, maximum relative stencil difference 1.0152e-06
- Panels 2048, step 0.0005, maximum relative stencil difference 3.1381e-07
- Panels 2048, step 0.001, maximum relative stencil difference 1.965e-07
- Panels 2048, step 0.002, maximum relative stencil difference 4.0869e-08
- Panels 4096, step 0.0005, maximum relative stencil difference 8.1927e-08
- Panels 4096, step 0.001, maximum relative stencil difference 2.3965e-08
- Panels 4096, step 0.002, maximum relative stencil difference 2.8839e-08

Inspect checks and grid deltas before inferring stability. Tiny inversion residuals concern the numerical arc map. Signs are strict comparisons and rows are correlated.
