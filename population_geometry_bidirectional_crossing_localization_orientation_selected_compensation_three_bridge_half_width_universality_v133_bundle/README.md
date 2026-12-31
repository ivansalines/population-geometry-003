# Population Geometry v133
## Bidirectional Crossing Localization, Orientation-Selected Compensation & Three-Bridge Half-Width Universality Audit

The v132 review found one sampled crossing per configuration, backward on 14977 and 16001 and forward on 14979. Only the forward event was refined. The largest sampled backward return on 16001 was at the old lower boundary w = 0.013. This audit extends the search down to 0.003, detects both directions independently and separates three questions.

1. Does one orientation cross half while the other stays below?
2. Does the maximum occur before, at or after half the positive crossing width?
3. Can the three measured width ratios be distinguished within the tested numerical settings?

## Run on a Linux VM

Use a fresh directory, Bash, GNU coreutils, zip, unzip and Python 3.10+ (standard library). The main run uses four worker processes. Each configuration may take appreciable time between V133 BOTH SIDES and V133 DONE. The optional self-test uses separate output names.

```bash
B=population_geometry_bidirectional_crossing_localization_orientation_selected_compensation_three_bridge_half_width_universality_v133_bundle
unzip "$B.zip"
PYTHON_BIN=python3.13 bash "$B/scripts/run_verified.sh" --self-test
PYTHON_BIN=python3.13 bash "$B/scripts/run_verified.sh"
```

Change PYTHON_BIN if needed. The wrapper validates source hashes and refuses conflicting output paths. At V133 VERIFIED for the main run return the file ending in _v133_sendback.zip and population_geometry_v133.log. Keep this bundle as the input archive. The return archive includes executed code, report, board, dictionary and output manifest. On failure retain the log.

## Inputs and measurement

The v110 and v118 model data, v128 branch anchors, v129 thresholds and historical v130 through v132 tables are included. Historical review programs in inputs document how earlier tables were computed in their own directory layouts. Only the current scripts directory is executed. The source manifest covers all inputs, and the loader checks the parent manifests. v132 widths, ratios and orientation brackets are comparison data only.

For three bridges, three coefficient models and three Simpson grids (1024, 2048, 4096), solve the two stationary crests on the CF and EF trajectories at common normalized arclength. The v128 position and slope anchors serve as predictors. Geometry and regularity guards are inherited from v131. The external EF frame weight f is geometric. If a and b are the stationary height slopes, k and j their derivatives, and t = exp(λ(f−1.625)), the angular rate in degrees per f is

    ω = (180/π) t (a j − b k + λ a b) / (a² + t² b²).

On the equal-sign sector, the zero-rate drift is Λ(f) = k/a − j/b. For each requested width solve Λ(l) = Λ(l+w) on [fc−w,fc]. Use r = l+w, midpoint m = (l+r)/2, the mean endpoint drift λ and δ = λc−λ. The inherited Decimal operations preserve small differences between supplied binary64 values. The underlying trajectories, brackets and quadrature retain finite precision.

There are 87 sampled widths. The first 33 run from 0.003 through 0.019 by 0.0005. The remaining 54 run from 0.020 through 0.073 by 0.001. Both Gauss–Legendre orders 16 and 32 are used in each direction. This gives 4,698 paired rows, or 9,396 directional samples before refinements.

## Orientation and compensation

For σ = +1 and −1, form gσ(t) = ω(m+σwt, λ)/w². Solve the integral of gσ from −1/2 to 1/2+Rσ equal to zero. The same drift is used in each direction. Forward return extends beyond r and backward return extends before l. This geometric comparison makes no claim about time reversibility. The return solver starts at 0.46, checks its bracket, and uses up to eight Newton steps. The estimator retains the smallest relative residual. Rate signs are sampled inside and outside the window.

    O = (R+ − R−)/2
    E = (R+ + R− − 1)/2
    max(R+, R−) − 1/2 = E + |O|.

When E is negative and O keeps its sign, the candidate orientation is sign(O). The last identity is algebraic. The code scans the net area at half on each side for sign changes before comparing the observed direction with O or any historical labels. Each bracket is refined separately by bisection to width ≤ 8e−9. At the midpoint evaluate both returns, the rate balance, the inactive offset and an active slope using spacing 0.0002. A numerical bracket tolerance is not a bound on total root error. An absent event applies only to the sampled interval and mesh.

## Peak and half-width tests

The measured ratio is ρ = p/c, where p is the active peak width and c the positive crossing width. Each side is scanned independently. The peak seed is the largest sampled active ratio. Its fit is independent of c. Local fits use centered and scaled cubic and quartic regressions by reorthogonalized least squares. For seeds below 0.015 the three fit radii are 0.003, 0.004 and 0.005. For other seeds they are 0.005, 0.007 and 0.009. A fitted derivative must turn from positive to negative in the fit band. Curvature must be negative on 41 test points. Fits lacking a vertex or midpoint coverage are retained with empty fields. The primary estimate uses order 32, the middle radius and degree 3. Its height is recomputed by direct area balance.

For a separate slope test evaluate the full return at four neighbors around c/2 using five-point centered differences with spacings 0.045c, 0.075c and 0.105c. Also record the estimate ρ_Newton = 1/2 − R′(c/2)/(c R″(c/2)). These differences use direct evaluations and share the same underlying geometry. They do not use the fitted peak or a polynomial prediction of the crossing.

Use the frozen v131 local coefficients at radius 0.125. The orientation changes K and U to σK and σU, leaving Q and V unchanged. The predicted offset is σK w + Q w² + σU w³ + V w⁴. The quadratic truncation gives ρ = 1/2 for σK positive and Q negative. The first correction from U alone is −U K/(8 Q²). Quartic predictions use separate in-band brackets for the zero and derivative. They do not seed, restrict or replace the measured events. V was sensitive to the regression choice in ten v132 cases. Treat this prediction as exploratory.

## Sensitivity, review and deliverables

The ratio envelope uses the smallest fitted peak divided by the largest crossing bracket end and the largest fitted peak divided by the smallest crossing bracket start. The above or below classification requires the entire envelope and both slope methods to agree. Otherwise the result is mixed or unresolved. Ranges span numerical choices and share inputs. They are not statistical intervals.

- Start with SCIENTIFIC_REPORT.md, sensitivity.csv and comparison.csv. The comparison groups three bridges by coefficient model. A common intersection exists if the maximum lower bound does not exceed the minimum upper bound. Any flagged or unresolved bridge suppresses the common comparison. Overlap alone cannot establish equality. The largest departure from half is reported without imposing a tolerance for approximate universality.
- paired.csv contains the sampled returns. directions.csv includes both sides, even when no event occurs. crossings.csv records every detected bracket. vertices.csv reports the separate peak fits. midpoint.csv contains the direct derivative checks.
- summary.csv contains the primary result and per-case diagnostics. guards.csv records branch checks. csv_dictionary.json specifies keys, signs, units, filters and missing values. run_report.json records interpreter and row counts. Verify the return archive after extraction with sha256sum --quiet -c output_sha256.txt from the output directory.
- population_geometry_v133_bidirectional.html is the offline VM board. The preview outside the results combines v132 samples with a labelled three-width v133 preflight only. Its signed vertical scale is asinh(offset in millionths / 5). Only the preflight uses duplicate source values at 0.013. The separate comparison view uses linear width coordinates.

Flags preserve all cases. topology means a missing or nonunique crossing or inconsistent side between orders. prior indicates a disagreement with v132 direction or bracket. cross marks a midpoint change over 5e−6, missing or nonnegative crossing slope, or absolute ratio residual over 1e−6. orientation checks E < 0, σO > 0 and the inactive return below half. maxima checks for one sampled active peak. fit requires twelve usable fits. peak checks the ordering, a positive peak excess and a width span ≤ 5e−5. numerics marks an order change above 1e−6, relative area error above 1e−6, endpoint error above 1e−4, failed sign probes or a shared-sample difference above 1e−6 versus v132. The tighter v132 scan-order threshold of 1e−7 was relaxed for the extended small-width domain because w² normalization amplifies errors. The preflight difference at 0.003 was already 5.03e−7 in the forward direction. Inspect the continuous diagnostics even when no flag fires. Severe geometry or invalid return brackets abort the run.

## Before the VM run

Analytic controls use a polynomial rate with known primitive. The central curve and its mirror should swap sides while preserving ρ. A rescaled mirror places the peak near 0.00834. A flipped control has a ratio below half. The symmetric null should have no crossing and is deliberately marked unresolved with a topology flag. All five tests passed, including analytic primitive checks at each evaluation. The self-test outputs are in preview/synthetic.

Three diagnostic widths were evaluated on 16001 → 17537, reference, 1024 panels. At order 32 the backward ratios were 0.500011833, 0.500019265 and 0.500012717 at widths 0.003, 0.008 and 0.013. Both orders place the middle sample above its neighbors. This brackets an interior maximum under continuity without locating it. Reproduce from the bundle root with python3 scripts/preflight133.py. The preflight columns follow paired.csv. The extra edge value is the normalized endpoint error.

The board and dictionary generator is scripts/report133.py. The optional Node command node scripts/test_board.cjs preview/*preview.html checks SVG data, selections and playback with a mock DOM. Browser layout is unverified. Run regenerations in a copy to preserve source hashes.
