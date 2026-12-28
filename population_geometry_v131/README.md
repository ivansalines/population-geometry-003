# Population Geometry v131
## Quadratic Recovery Curvature, Half-Width Recurrence & Finite-Distance Crossing Localization Audit

Does the maximum of the relative recovery delay occur halfway to its positive crossing of 1/2? v130 showed a sign change between two finite widths in the 14979 → 16515 family. A quadratic approximation predicts a simple relation between the two events. This experiment locates them using different conditions on the full angular rate. The quadratic coefficients never determine the search brackets.

## Run on a Linux VM

Use a fresh directory, Python 3.10+ (standard library), Bash, GNU coreutils, zip and unzip. The scan uses four worker processes. No additional downloads are required.

```bash
B=population_geometry_quadratic_recovery_curvature_half_width_recurrence_finite_distance_crossing_localization_v131_bundle
unzip "$B.zip"
PYTHON_BIN=python3.13 bash "$B/scripts/run_verified.sh" --self-test
PYTHON_BIN=python3.13 bash "$B/scripts/run_verified.sh"
```

The optional self-test uses separate filenames. Set PYTHON_BIN to another compatible interpreter if needed. The wrapper checks all source hashes before running and rejects conflicting output paths. At V131 VERIFIED return the file ending in _v131_sendback.zip and population_geometry_v131.log. On failure retain the log. The sendback includes code, measurements, documentation and hashes. Keep the original bundle to rerun from the input data.

## Two distinct ratios

Let l and r bound the interval of negative angular rate at a specified observer drift λ. The geometric EF frame weight is f, the width is w = r−l and the return is the first point beyond r at which the entry angle is recovered. Define

    R(w) = (f_return − r) / w
    ρ = w_peak / w_cross

A regular quadratic fold gives R → 1/2 near onset. The second ratio ρ compares widths at finite distance. Its denominator is the positive width at which R crosses 1/2, and its numerator is the width maximizing R locally. Neither width measures physical elapsed time.

At critical drift expand the rate in x = f−fc as A x² + B x³ + E x⁴ + higher orders. Under the smooth fold assumptions in v130, integration between the roots and the return yields

    R = 1/2 + K w + Q w² + O(w³)
    K = −3B/(16A)
    Q = 4K² − 3E/(20A).

Here Q denotes a local coefficient. For K positive and Q negative the quadratic truncation gives w_peak = −K/(2Q) and w_cross = −K/Q. Thus ρ = 1/2 is built into that truncation. Higher-order terms can shift the ratio. In particular a cubic coefficient U shifts ρ to first order by −U K/(8 Q²) around the quadratic curve for small U. The controls deliberately exercise both signs.

## Direct continuation in width

The inputs preserve the v110 and v118 model data, v128 branch anchors, v129 critical thresholds and v130 recovery samples and local predictions. The archived review_v130.py records how the previous coefficients were computed in its original measured bundle. It is not executed during this audit. The v130 review manifest and earlier hashes are checked by the loader. The nine bridge/model pairs use three arc resolutions each (1024, 2048 and 4096 panels). The v130 measurements only inform the preview and single-point preflight. K and Q enter comparisons after sample locations are chosen.

Every configuration uses the same 27 widths, 0.012 through 0.064 in steps of 0.002. At a given f let a,b be the two stationary height derivatives, k,j their f derivatives, and t = exp(λ(f−1.625)). The angular rate in degrees per f is

    ω = (180/π) t (a j − b k + λ a b) / (a² + t² b²).

The two stationary crests are re-solved from nearby v128 predictors with the inherited sign, speed and curvature guards. In the equal-sign sector ab > 0, the zero-rate level is Λ(f) = k/a − j/b. Solve Λ(l) = Λ(l+w) by bisection on [fc−w,fc]. Average the two endpoint levels for λ, record their discrepancy and evaluate δ = λc−λ. This avoids converting drift to width through a leading-order approximation. Endpoint arithmetic uses Decimal on binary64 derivatives. It cannot restore information already lost in those derivatives.

Use z = (f−r)/w, U(z) = ω(r+wz)/w² and C = −∫ from −1 to 0 U. Solve ∫ from −1 to R U = 0 by Newton iteration starting at 0.45. Require the return in (0,1), retain the best of up to eight iterates, and check rate signs on five interior and five post-exit probes. Run Gauss–Legendre orders 12 and 24 independently. The final events also use the v130 order-36 split integral as a comparison. The angular rate, crest solver and arc grid are shared across the two integral formulations.

## Independent localization

1. Locate each sampled interior maximum of R. Fit a separate quartic through five local ordinates for each step h = 0.003, 0.002 and 0.001 around the sampled maximum. Solve its derivative in the central ±1.5h interval. Evaluate the full rate integral again at the estimated vertex and check the drop one step to either side. Record the second derivative in width units. The scalar extremum estimate depends on local sampling. It is not an exact derivative of the continuum trajectory.
2. Locate sign changes in the net area from z = −1 to 1/2, normalized by C. A negative sign means recovery occurs later than half. Bisect each bracket to width ≤ 1e−8 and recompute R at its midpoint. The bracket tolerance concerns the numerical balance only. Estimate the local slope by centered differences at ±0.00025.
3. Form ρ only if exactly one event of each kind is detected at both orders. The primary pair uses order 24 and h = 0.002. Compare each peak estimate with both ends of all crossing brackets. Combine the extrema across arc resolutions for each model and bridge. Compare to 1/2 only after both searches.

The empirical sensitivity interval can lie above or below 1/2, or overlap it. It is neither a statistical confidence interval nor a rigorous error bound. Common biases can move every estimate. A missing pair applies only to the sampled interval and mesh. Unresolved additional turns, roots or narrow windows remain possible. A failed geometry or derivative bracket stops the run and preserves the log.

## Diagnostics and outputs

Start with SCIENTIFIC_REPORT.md, sensitivity.csv and population_geometry_v131_recurrence.html. The viewer shows order-24 samples, event positions, the quadratic prediction and the residual in millionths. Select any point or play the sweep. The interactive preview shipped separately shows selected historical v130 samples only.

- scan.csv records 1,458 sampled width-order combinations in a complete VM run. peaks.csv and crossings.csv contain the independent event refinements. The event index starts at zero per type and order.
- summary.csv contains the primary ratios and the range on each grid. sensitivity.csv collects the range across grids. no_pair means no sampled event of either kind on all three grids. review includes mixed topology, incomplete pairs or diagnostic flags.
- guards.csv tracks real branch solves. csv_dictionary.json specifies keys, signs, units, missing values, filters and generators. run_report.json records interpreter and row counts. Use sha256sum -c output_sha256.txt in the returned directory.

A configuration is flagged for mismatched order topology, more than one event per type, any wrong rate sign, largest normalized endpoint rate above 1e−5, relative area imbalance above 1e−6, scan order change above 1e−7, event split discrepancy above 1e−7, split imbalance above 1e−6, nonnegative peak curvature or a failed neighbor drop. For paired events the peak span must be ≤ 5e−5, crossing midpoint span ≤ 5e−6, crossing slope negative and peak before crossing. All flagged rows remain visible.

## Evidence before the VM run

The synthetic generator uses ω = (f² + λ)(1 + α f/w) with λ = −w²/4 and α chosen by the exact antiderivative to realize a known R. The quadratic control gives ρ = 0.499999962 and a sensitivity interval containing 0.5. Cubic perturbations of +0.4 and −0.4 give 0.486728761 and 0.508655814. The decreasing control has no pair. All four pass. Their outputs live in preview/synthetic.

One real-width preflight reused the 14979 → 16515 reference case at 1024 panels, w = 0.03190147350043518. The reconstructed drift excess differs from 0.001 by 4.34e−13. Order 24 gives R = 0.50013672268, differing from the v130 value by 9.31e−10. This verifies a single window and does not determine ρ. Reproduce from the bundle root with python3 scripts/preflight131.py. The columns in preview/preflight.csv follow scan and event definitions with delta_diff and ratio_diff measured against v130.

The board generator and table dictionary are in scripts/report131.py. Running it directly regenerates the preview and dictionary. The optional Node command node scripts/test_board.cjs preview/*preview.html checks chart data and control transitions in a mock DOM. Use a copy when regenerating source files so that the original manifest stays verifiable.
