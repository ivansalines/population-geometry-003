# Population Geometry v135 — Interleaved Crest Resolution, Matched-Window Phase Sensitivity & Sub-Grid Peak Localization Audit

VM measurements. All decisions use the full set of required checks.

Evaluated 37,908 paired grid observations, 432 refined events and 1,080 extra direct checks.

## Across model and arc settings

| Source | Partner | Above | Below | Mixed | Unresolved | Matched sign | Fine corroboration |
|---|---|---|---|---|---|---|---|
| 14977 | 16513 | 2 | 0 | 0 | 7 | unresolved | unresolved |
| 14979 | 16515 | 9 | 0 | 0 | 0 | above | unresolved |
| 16001 | 17537 | 0 | 0 | 0 | 9 | unresolved | unresolved |

## Diagnostics by target

| Target | Settings | Individual crest calls | Missed stops | Four primary estimates span both sides | Pair span smaller |
|---|---|---|---|---|---|
| 2e-14 | 27 | 25,721,624 | 0 | 7 | 27 of 27 |
| 5e-14 | 27 | 25,812,722 | 0 | 8 | 27 of 27 |

## 16001 near w = 0.008

Depth is the lower neighboring return minus the center return. Ordered arc resolutions are 1,024 / 2,048 / 4,096. A positive depth indicates a sampled depression.

| Model | Coarse neighbors | Fine neighbors | Both scales |
|---|---|---|---|
| back | negative / negative / negative | negative / negative / negative | not_persistent |
| half_slope | positive / negative / negative | mixed / negative / positive | not_persistent |
| reference | negative / negative / negative | mixed / negative / negative | not_persistent |

## Localized estimates

Pooled order 32, middle-radius cubic. Low and high include all available matched fits and omissions across both targets for VM runs. A displayed estimate can be unresolved.

| Source | Model | Panels | Side | Primary ρ | Low | High | Matched sign | Fine check |
|---|---|---|---|---|---|---|---|---|
| 14977 | back | 1024 | backward | 0.500376084 | 0.500311906 | 0.500525153 | unresolved | unresolved |
| 14977 | back | 2048 | backward | 0.500391421 | 0.500321164 | 0.500624017 | above | above |
| 14977 | back | 4096 | backward | 0.500357987 | 0.500301354 | 0.500534893 | above | mixed |
| 14977 | half_slope | 1024 | backward | 0.500376533 | 0.500178917 | 0.500469397 | unresolved | unresolved |
| 14977 | half_slope | 2048 | backward | 0.500410534 | 0.500252455 | 0.500593214 | unresolved | unresolved |
| 14977 | half_slope | 4096 | backward | 0.500394813 | 0.500262482 | 0.500531379 | unresolved | unresolved |
| 14977 | reference | 1024 | backward | 0.500427324 | 0.500247614 | 0.500556652 | unresolved | unresolved |
| 14977 | reference | 2048 | backward | 0.500375679 | 0.500234159 | 0.500530973 | unresolved | unresolved |
| 14977 | reference | 4096 | backward | 0.500376801 | 0.500212972 | 0.500534041 | unresolved | unresolved |
| 14979 | back | 1024 | forward | 0.500364255 | 0.500323396 | 0.500433461 | above | above |
| 14979 | back | 2048 | forward | 0.500362677 | 0.500336744 | 0.500403013 | above | mixed |
| 14979 | back | 4096 | forward | 0.50035576 | 0.500323964 | 0.500403694 | above | unresolved |
| 14979 | half_slope | 1024 | forward | 0.500367871 | 0.500322857 | 0.50039838 | above | unresolved |
| 14979 | half_slope | 2048 | forward | 0.500368713 | 0.500334402 | 0.500406491 | above | above |
| 14979 | half_slope | 4096 | forward | 0.500379335 | 0.500348187 | 0.500416699 | above | unresolved |
| 14979 | reference | 1024 | forward | 0.500387357 | 0.500355349 | 0.500431668 | above | unresolved |
| 14979 | reference | 2048 | forward | 0.500371366 | 0.500318714 | 0.500440125 | above | unresolved |
| 14979 | reference | 4096 | forward | 0.500366831 | 0.500316248 | 0.500404321 | above | unresolved |
| 16001 | back | 1024 | backward | 0.500806461 | 0.497946631 | 0.502839086 | unresolved | unresolved |
| 16001 | back | 2048 | backward | 0.499754214 | 0.497613136 | 0.501953812 | unresolved | unresolved |
| 16001 | back | 4096 | backward | 0.500900663 | 0.498518966 | 0.503045362 | unresolved | unresolved |
| 16001 | half_slope | 1024 | backward | 0.499581286 | 0.496179712 | 0.502553942 | unresolved | unresolved |
| 16001 | half_slope | 2048 | backward | 0.499783806 | 0.497224041 | 0.505088275 | unresolved | unresolved |
| 16001 | half_slope | 4096 | backward | 0.500453454 | 0.497672952 | 0.503403651 | unresolved | unresolved |
| 16001 | reference | 1024 | backward | 0.500481937 | 0.498384298 | 0.503192566 | unresolved | unresolved |
| 16001 | reference | 2048 | backward | 0.498510287 | 0.496033202 | 0.501144563 | unresolved | unresolved |
| 16001 | reference | 4096 | backward | 0.500643074 | 0.497611975 | 0.502353709 | unresolved | unresolved |

Use sensitivity.csv for flags, matched.csv for every fit, holdout.csv for excluded-phase errors, probes.csv and flanks.csv for the independent sample checks. See README for the decision rules. Shared data and crossing brackets do not yield a statistical confidence interval.
