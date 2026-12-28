# Population Geometry v132 | Analytic controls

## Parity and half-width shift

|Source|Model|Panels|K Q U V|ρ|Min midpoint slope|Max midpoint slope|Prior flag|New flag|
|---|---|---:|---|---:|---:|---:|---:|---:|
|1|central|0|+ − − +|0.500303479|7.29279026e-06|7.29282935e-06|—|0|
|1|mirror|0|− − + +|—|—|—|—|0|
|1|flipped|0|+ − + +|0.499195944|-1.92361139e-05|-1.92360466e-05|—|0|
|1|symmetric|0|? − ? +|—|—|—|—|0|
|1|positive_even|0|− + + +|—|—|—|—|0|

## Error cancellation at order 32 and step 0.003

|Source|Model|Panels|Degree|Peak term|Cross term|Net ρ error|Cancellation|
|---|---|---:|---:|---:|---:|---:|---:|
|1|central|0|2|-0.000974711185|0.00127819033|0.000303479146|0.865294091|
|1|central|0|3|2.73141677e-05|-5.61067961e-05|-2.87926283e-05|0.654851406|
|1|central|0|4|-1.77430235e-07|-1.2602892e-06|-1.43771944e-06|0|
|1|flipped|0|2|0.00234696717|-0.00315102364|-0.00080405647|0.85375449|
|1|flipped|0|3|3.17901091e-05|-5.43636752e-05|-2.25735661e-05|0.737985205|
|1|flipped|0|4|-9.59172981e-06|2.89394939e-05|1.93477641e-05|0.497867905|

## Interpretation

0 configurations flagged among 5. All four fitted signs agree with the prior in 4 cases.

Signs summarize 12 overlapping numerical fits per configuration. A question mark indicates a range containing zero. See signs.csv for disagreements with prior signs. A positive midpoint slope means recovery is locally increasing at half the measured crossing width. Compare the stencil range before attributing the shift to an expansion order. The reverse side is a geometric continuation at the same drift.

The examples are analytic controls. No population data were used.
