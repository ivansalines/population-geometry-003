# Local validation record

This source release includes a historical preview and small integration probes. Full v135 measurement is pending.

- Historical design replay covered 54 settings and 108 matched v134 fits with a largest absolute ratio difference of 3.441 × 10⁻¹³ or less. The archived source and output manifests were checked before assembly.
- A 9-width local probe used 18 backward evaluations at two orders, with zero missed stationary targets. Additional quarter-phase integration tests checked 12 paired rows, 13,482 individual crest calls and zero misses.
- A separate 20-point integration check using the historical 16001 half_slope peak returned an outer-flank flag at each order, with 12,562 crest calls and zero misses. The historical peak failed to exceed both outer flanks locally. This checks sensitivity across runs. Its widths were chosen from v134 and it supplies no new v135 verdict.
- Five analytic controls cover positive and negative signs, reflection, rescaling and a null. Cache recovery, deliberate corruption of a temporary cache file, shape persistence and missing-probe vetoes were tested.
- The offline preview passed simulated interactions in 432 views. The analytic board passed 40. Representative SVG plots were rendered separately. Full browser layout remains unverified.
