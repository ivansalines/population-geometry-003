# Population Geometry v127
## Sequential Turning Hierarchy, Center-Drift Reversal & Persistent Arc Contraction Audit

### Execute on the VM

Use a fresh directory, Bash, GNU core utilities, zip, unzip and Python 3.10 or later. Python uses the standard library. Run from the directory containing the source ZIP.

```bash
B=population_geometry_sequential_turning_hierarchy_center_drift_reversal_persistent_arc_contraction_v127_bundle
unzip "$B.zip"
PYTHON_BIN=python3.13 bash "$B/scripts/run_verified.sh"
```

Append `--self-test` to generate the separate analytic control run. The launcher checks source hashes, protects existing outputs and logs each completed resolution. The measured scan uses four workers. Return the resulting *v127_sendback.zip and population_geometry_v127.log. Keep the original ZIP for replay. The compact sendback includes code, catalog, report, data and hashes, leaving the verified parent inputs in the source ZIP.

### Scientific question

On the continued signed extrema of the CF and EF root trajectories, test whether the minimum of the signed height span is followed first by the peak turn and then by a reversal of mean height drift. Also resolve the preceding turn of the signed trough. Check if arc contraction persists through these events and to the extended boundary.

The v126 data suggest a later center reversal for bridges 14979 and 16001. For 14977 the mean height slope was still negative at f = 1.75. Its local linear extrapolation f − Ch′/Ch″ at that boundary places a candidate near 2.82 for the reference model. This motivates an upper limit of 4 for all scans. The extrapolation is recorded separately and never used to seed or filter roots.

### Coordinates and tests

At common normalized arclength s let u be the normalized blend of the CF and EF tangents with weights 1−f and f. The signed normal height is N = det(u, CF − EF). The root trajectories keep their original domains and endpoints. External weights continue the reference geometrically. All derivatives below are per unit f. There is no physical time interpretation.

Track the positive maximum H+ and negative minimum H− of N in s, located at s+ and s−. Define W = H+ − H−, Ch = (H+ + H−)/2, G = s+ − s− and Cs = (s+ + s−)/2. Ch is the vertical center. G compares positions in the chosen normalized arc convention. Check min_G > 0 before interpreting a negative G′ as contraction.

|Event|Zero condition|Expected sign change|
|---|---|---|
|Signed trough maximum|H−′ = 0|positive to negative|
|Aperture minimum|H+′ − H−′ = 0|negative to positive|
|Signed peak minimum|H+′ = 0|negative to positive|
|Height center minimum|H+′ + H−′ = 0|negative to positive|
|Arc gap turn|G′ = 0|either direction|

Aperture stationarity gives equal slopes. Center stationarity gives opposite slopes. These conditions follow algebraically. Their realization, order and separation on each continued branch are the numerical questions. The flag ordered requires one detected event of each of the first four types in the specified direction with strictly increasing f. Inspect the event times and grid differences before interpreting small delays. A missing center remains unlocalized on this interval. If H+″ > 0 and H−″ < 0 throughout, W″ > 0 follows. Increasing Ch′ additionally requires H+″ + H−″ > 0. Check min_Ch2 separately.

### Numerical procedure and safeguards

- The v119 loader verifies v110 shape4 and v118 manifests. The v126 output manifest checks paired.csv, turns.csv and run_report.json. design119.json supplies three mask pairs (14977 → 16513, 14979 → 16515, 16001 → 17537), three models (reference, half_slope, back) and three Simpson panel counts (1024, 2048, 4096). Earlier modules supply numerical kernels. Use the v127 launcher as the entry point.
- Use the v122 ordered implicit roots and first three jets along the quadratic timing paths, with DE advanced and CF or EF delayed. Invert each Simpson arc map. On each of n+1 arc nodes minimize blended tangent speed analytically over the full weight interval by projecting zero onto the tangent segment. A sampled minimum at or below 1e−9 aborts the run.
- Sweep −0.75 to 4 inclusive in steps of 1/256. Expect 1,217 pairs per scan and 32,859 uniform pairs overall. Recompute the 641 parent frames per case from their v126 coordinates. Check 18 fields within absolute 1e−8 over 17,307 paired replays. Beyond the boundary predict the next locations with the preceding arc drift. At off-grid evaluations extrapolate from the nearest uniform sample. Require a signed stationary bracket of radius 0.001 inside (0,1), expected height and curvature signs, absolute Nss above 1e−8, stationary residual below 1e−9 and speed above 1e−9. A numerical failure stops the run and preserves the log.
- Every 1/8 in f, scan the full arc mesh again and bisect the spatial derivative brackets 32 times. Count signed extrema and require exactly one position match per branch within 1e−7. Inspect competing extrema in mesh.csv. These 39 checkpoints per case can miss unresolved or transient branches. The audit follows the original branches and makes no global dominance claim.
- Use the v124 stationary derivatives s′ = −Nsf/Nss, H′ = Nf and H″ = Nff − Nsf²/Nss. Refine each sampled sign bracket by 32 bisections. Classify from slopes on both sides at 1/8 frame step or closer near a boundary. A stationary endpoint is unresolved. Tangential zeros and multiple changes within a step can be missed.
- Independently seed three successive five-point Newton steps from sampled extrema of the observable alone. Require two available neighbors on each side, absolute curvature above 1e−13 and iterates within one original step. Halve the step twice. Match one final estimate of the same direction within a step. Both methods share the branch solver. Check centered five-point derivatives at spacings 2/256, 1/256 and 1/512. A unique coarser-grid event of the same type and direction within 0.01 supplies grid_delta. These diagnostics are consistency checks, not rigorous error bounds.

### Output guide

Open population_geometry_v127_hierarchy.html offline. Select a bridge, model and panel count. Each event button selects a refined point. Start returns to the left edge and Play follows the samples. The blue strip marks the original blend and the sand strip marks the new extension. The gold marker follows the first detected center event. Read actual values because the vertical scales differ.

- summary.csv contains event times, delays, sign and step counts. For persistent sampled contraction require min_G > 0, max_G1 < 0 and nondecreasing = 0. Inspect gap_events, after_center, post_max_G1 and post_delta_G for the late interval. The post-event sample count must be positive for a late test.
- path.csv contains uniform measurements. events.csv includes every refined bracket, including extra turns. Use checks.csv and fits.csv to assess numerical sensitivity. guards.csv covers replay, speed, prediction, stationarity and the v124 rotation identity. mesh.csv records independent spatial matches.
- csv_dictionary.json specifies keys, signs, source, filters and missing fields. Regenerate it with scripts/report127.py from this source tree. SCIENTIFIC_REPORT.md summarizes the finest grid and aggregate diagnostics. run_report.json records runtime and row counts. Repeated grids and model variants are correlated. Interpret all signs within their sampled coverage.

### Preview and validation

The analytic demo uses quadratic heights. Its known center minimum is (0.0009 × 0.91 + 0.00048 × 0.44) / (0.0009 − 0.00048). The negative control uses equal opposite height curvatures, constant negative mean slope and a gap minimum at 0.017 / 0.007. It must fail the hierarchy and contraction hypotheses. Both fixtures repeat 305 samples at three panel labels for interface checks. They use no parent rows, spatial mesh or measured solver. The empty mesh and guard tables are intentional.

preview/preflight.csv is a separate, low-cost reference-only endpoint check at 64 panels. Its columns use the corresponding summary, path, mesh and guard definitions. It does not follow a branch between endpoints. The optional Node test checks event callbacks and SVG coordinates with a mock DOM. From the extracted root run

```bash
python3 scripts/preflight127.py > /tmp/pg127_preflight.csv
node scripts/test_board.cjs preview/synthetic/population_geometry_v127_hierarchy.html
```

The measured scan is generated on the VM.
