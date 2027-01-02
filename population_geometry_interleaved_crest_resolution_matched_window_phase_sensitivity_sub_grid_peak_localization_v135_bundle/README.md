# Population Geometry v135

## Interleaved Crest Resolution, Matched-Window Phase Sensitivity & Sub-Grid Peak Localization Audit

This is a runnable experiment for Ivan Salines’s VM. It asks whether the fitted peak stays on the same side of halfway as the width mesh is shifted. The separate shape test asks whether the small depression at 0.008 on bridge 16001 survives smaller neighbor spacing and finer arc grids. Full v135 results require the VM run.

### Run

On Linux, use Bash, Python 3.10 or later, GNU core utilities, flock, zip and unzip. The solver, report, verification and preview use the standard library. The following commands assume Python 3.13 and a new working directory containing the ZIP.

```bash
B=population_geometry_interleaved_crest_resolution_matched_window_phase_sensitivity_sub_grid_peak_localization_v135_bundle
unzip -q "$B.zip"
PYTHON_BIN=python3.13 bash "$B/scripts/run_verified.sh" --self-test
V135_WORKERS=4 PYTHON_BIN=python3.13 bash "$B/scripts/run_verified.sh"
```

The optional self-test uses exact integrated polynomial controls, including reflected, rescaled, negative-shift and no-crossing cases. It writes independent files with selftest in their names. The main command launches 54 jobs. Each worker handles one job at a time. Progress is reported by phase and by job. A quiet interval during a phase is normal.

After the main V135 VERIFIED line, return these two files from the launch directory.

- population_geometry_interleaved_crest_resolution_matched_window_phase_sensitivity_sub_grid_peak_localization_v135_sendback.zip
- population_geometry_v135.log

The output directory is population_geometry_v135. Retain the source bundle, which includes the original inputs. The sendback includes the executed scripts, measurements, checks, board, report, log, schema and manifests. The computed CSV files and summary remain available when a scientific decision is unresolved. A verification failure stops packaging.

### Restart

After an interruption, return to the same working directory. Keep the unpacked source tree and .v135-cache intact. Rerun the main command with the same Python environment. You can set B again without unpacking the ZIP. Each finished phase is separately cached. The independent probe block also depends on the four phase digests. Source manifest, protocol, Python, OS, machine architecture and libc identify the cache namespace. An incomplete or corrupt phase is recomputed. The wrapper protects completed outputs, prevents two concurrent runs in this directory and keeps the previous partial log in a hidden stage folder. Use a fresh directory for a separate experiment. The wrapper writes in the launch directory. Running inside the source folder is unnecessary.

### Preview and local evidence

Open preview/population_geometry_v135_interleaved_v134_preview.html offline. The upper panels use genuine v134 VM returns at 54 settings with a fixed-center reanalysis. Empty rows mark pending phases. The separate lower plot has a fixed input case and follows only the quadrature selector. The newly generated VM board will replace it with direct checks at the fitted peak and C/2.

The local preflight uses 16001 → 17537, half_slope, 1,024 arc panels, threshold 2e−14, backward, 9 widths from 0.0075 to 0.0085 by 0.000125 and Gauss orders 16 and 32. The local and historical runs differ in Python and execution environment. For depth D(h) = min(R(0.008−h), R(0.008+h)) − R(0.008), positive values mark a sampled depression.

| Order | v134 VM D(0.00025) | Local D(0.00025) |
|---|---:|---:|
| 16 | +1.14474e−8 | −7.01534e−8 |
| 32 | +1.81231e−8 | −6.86230e−8 |

The maximum absolute discrepancy over the ten shared observations is 5.33726e−8. All 11,286 local individual crest refinements met the requested tolerance. This comparison does not isolate a cause of the disagreement. No local value enters a production fit. For this reason all four meshes are measured again on the VM. The archived and local sampled widths are compared in preview/preflight.csv. The runtime and stationarity accounting are in preview/preflight.json. Separate short integration tests cover the added mesh phases and direct probes.

### Geometry and scope

The entry point is scripts/inspect_population_geometry_v135.py. It verifies the measured v134 reference digest and loads the inherited v110–v133 data. Inputs for v134 are under inputs/v134. Its SHA256SUMS indexes the original measured archive. Only the relevant reference files are copied here. Verify this complete source tree against the root SOURCE_SHA256.txt. The v134 README and report document the earlier solver and decisions. The new report uses scripts/report135.py and scripts/template135.html.

For the CF and EF trajectories on each bridge, the normalized arc coordinate s parametrizes a signed height. At each frame f the inherited solver follows both stationary crests. It uses v128 anchors, a safeguarded Newton step and the v134 trace of actual derivative residuals. Write a, b for the stationary height slopes, k, j for their derivatives and t = exp(λ(f − 1.625)). The angular rate is

    ω = (180/π) t (a j − b k + λ a b) / (a² + t² b²).

The equal-level equation uses Λ = k/a − j/b. The window endpoints l and r = l+w have the same Λ, and the drift λ is their mean level. With m = (l+r)/2, the inherited area evaluator solves the zero integral of ω(m+σwu,λ)/w² over u from −½ to ½+Rσ. The sign σ gives the forward or backward return. The two orientations use one drift. C is the positive width where the selected return crosses ½. P denotes a fitted width of maximum return, with ρ = P/C. These are geometric measurements. A statement about physical time or dynamical feedback would require a separate model.

### Sampling plan

- Three bridges 14977 → 16513, 14979 → 16515 and 16001 → 17537. Three coefficient models reference, half_slope and back. Three arc resolutions 1,024, 2,048 and 4,096. The back model is a coefficient choice independent of return orientation.
- At each of these 27 configurations use the two successful v134 comparison targets 2e−14 and 5e−14. The looser baseline and the stalled 2e−15 stress pass are excluded. Both Gauss orders 16 and 32 are evaluated in each direction.
- The 87 native widths extend from 0.003 through 0.019 by 0.0005, then from 0.020 through 0.073 by 0.001. Insert one point at ¼, ½ or ¾ of every native interval for the other three meshes. Each has 86 interior points and the original two endpoints. The shift is a fraction of each local interval.
- The plan covers 216 phase settings, 432 scans, 37,908 paired grid rows and 75,816 directional observations before refinement. The phase endpoints are equality checks, retained once when merging. There are 345 unique widths per setting and order. The interleaved step near 0.008 is 0.000125. The native and half-step rows have 18,900 direct comparisons against v134. Replayed differences appear in replay.csv.
- For each phase independently, scan both directions for sign changes in the area balance at R = ½ and refine to a bracket of width at most 8e−9. The inherited moving-seed workflow is retained in summary.csv, vertices.csv and omissions.csv. A sampled sign count cannot exclude unresolved events between samples.

### Fixed-window design

Freeze the window center at half the archived v134 native order-32 crossing at 2e−14 for the same bridge, model and panel count. Both new tolerances, both quadrature orders and all phases use this same center. The analytic controls use half their own native crossing. For scaling within each job, use one C from the new native order-32 crossing. This choice removes denominator movement from the phase contrast. The extreme lower and upper endpoints of all eight new brackets enter the sensitivity envelope. Coincident bisection nodes and repeated slope stencils are dependent.

For each order evaluate seven sets of samples, the four individual phases, the interleaved native plus half-step pair, the quarter plus three-quarter pair and the four-phase union. Fit degrees 3 and 4 with radii 0.003, 0.004 and 0.005 on 16001, and 0.005, 0.007 and 0.009 on the other bridges. This gives 84 possible fixed fits per job. Samples must lie in the same fixed interval. The actual first and last included widths can differ and are exported. No synthetic points or smoothing are added. Scaled, reorthogonalized least squares is followed by bisection on the fitted derivative. Concavity is checked at the sample bounds and the possible interior vertex of the quartic's second derivative. The fit must bracket an interior maximum and cover C/2.

The displayed P uses the pooled middle-radius cubic at order 32. Repeat every primary fit on each of the seven sets after each single-point deletion with fixed center. Separately, fit three phases and predict the withheld fourth phase at both orders. These eight checks retain fitted ratios, test counts, RMS and maximum prediction errors. The intervals exclude repeated endpoints. A smaller two-pair spread is a sensitivity observation. It is not a convergence rate.

### Peak support and decisions

1. The shape check for 16001 measures the smallest of 12 increments in the old band [d − 0.001, d + 0.0005], with d = 0.007 for back and 0.006 otherwise. The new notch check at 0.008 uses D(0.00025) and D(0.000125) separately. It requires positive depths at both spacings, both orders, both tolerances and all three panel counts to report persistence for one model. Missing orientation, shape rows or missed stationarity make the affected depth assessment unresolved. Shape signs describe sampled features only. Consult numerical flags as well. A moving depression can escape this fixed-location test. All sampled local maxima remain in pooled_crests.csv.
2. The direct five-point stencils from v134 use steps 0.045C, 0.075C and 0.105C relative to each phase and order's own crossing. The extra probe uses both orders at C/2 and the pooled P, at offsets −2h, −h, 0, h, 2h. Here h = 0.000125 on the narrow bridge and 0.00025 otherwise. These 20 evaluations per eligible job are held outside the fit. They share the same model. Probe values can coincide with earlier widths.
3. For each job, form an envelope from all 84 fixed estimates, single deletions and phase holdouts, using extreme bracket endpoints for the denominator. The matched sign requires the full envelope and all usable fixed-fit and broad direct midpoint slopes to agree strictly above or below halfway. Conflicts or exact ties are mixed. A veto overrides any apparent sign. The moving-seed fit flags for fit quality, peak spread and deletion are retained for comparison and replaced by fixed-design checks in this decision.
4. Vetoes include failed orientation or event topology, an event outside its archived native bracket, a nonnegative crossing slope, crossing residual above 1e−6, crossing spread above 5e−6, multiple or absent sampled active maxima on a phase or the union, missed stationarity, inconsistent balance signs, nonnegative broad-stencil curvature, missing fits or cuts, invalid probes, or a peak spread over 5e−5 in width units. The peak must precede the crossing. Direct values at P must exceed ½ and both outer flanks at each order. The inherited order-gap, area and historical replay limits are 1e−6, and the edge limit is 1e−4. Nonnegative even offsets and incorrect sign probes are also flagged. See sensitivity.csv for reasons.
5. The stricter fine check requires the matched sign, fine midpoint slopes with the same sign at both orders, negative fine curvature at both origins, positive direct gain R(P) − R(C/2) and a positive drop to both immediate neighbors at P. Mixed slope evidence stays mixed. Invalid fine-shape checks give unresolved. The fine test cannot upgrade an unresolved matched decision.
6. Combine both tolerances without majority voting. A bridge-level sign requires all nine model and grid cases to agree. Estimates can be displayed even where a decision fails. Numerical envelopes are empirical sensitivity ranges without a confidence level or a bound on total error. A stationary derivative tolerance does not directly bound the position of P. The quartic prediction is a comparison scale only.

### Files to inspect

- SCIENTIFIC_REPORT.md, bridges.csv, resolution.csv and sensitivity.csv contain bridge, configuration and tolerance decisions. The HTML is self-contained.
- matched.csv, holdout.csv and point_cuts.csv contain the fixed fits and sensitivity tests. shape.csv, pooled_crests.csv and persistence.csv describe the two local shape tests. probes.csv and flanks.csv cover direct off-grid returns. The new input and output field definitions are in csv_dictionary.json.
- paired.csv, directions.csv, crossings.csv, features.csv, crests.csv, midpoint.csv, summary.csv, vertices.csv and omissions.csv preserve the per-phase v134 diagnostics. The stops, guards and evaluations tables count actual refinements. For total accounting use stops.csv or add evaluations.csv and probes.csv. Geometry cache hits can generate zero fresh solves.
- run_report.json records runtime and versions. The wrapper verifies generated tables against their schema and produces output_sha256.txt. Verify a returned archive from its extracted population_geometry_v135 directory with `sha256sum --quiet -c output_sha256.txt`.

### Optional local checks

Run these in a working copy of the source directory. The preview regeneration commands rewrite preview files and the dictionary. Keep the original hashed source intact for VM runs.

```bash
python3 scripts/test_design135.py
python3 scripts/test_pipeline135.py
python3 scripts/check_real135.py
python3 scripts/check_probe135.py
python3 scripts/preflight135.py
python3 scripts/report135.py
node scripts/test_board135.cjs preview/*preview.html
```

The first two tests cover archived refits, design coverage, curvature, cache replay and invalidation, guard behavior, CSV export and synthetic rollups. The next two test truncated real meshes and direct returns at a historical peak. Neither assigns a production sign. The Node test exercises control logic with a mock DOM. An optional Playwright test for installations with a browser is supplied in scripts/test_board135.py. Node and Playwright are unnecessary on the VM.
