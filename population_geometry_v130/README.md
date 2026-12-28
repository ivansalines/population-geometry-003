# Population Geometry v130
## Half-Recovery Law, Cubic Angular Deficit & Cancellation-Free Continuation Audit

How far beyond the exit of a clockwise window must the observer move to regain the entry angle? A smooth quadratic birth predicts a universal leading ratio. Its first correction can still distinguish different trajectories. This audit measures both, with a separate prediction for the lost angle.

## Run on a Linux VM

Use a fresh working directory with Bash, GNU coreutils, zip, unzip and Python 3.10+ (standard library only). The full run uses four worker processes. No additional downloads or parent directories are required.

```bash
B=population_geometry_half_recovery_law_cubic_angular_deficit_cancellation_free_continuation_v130_bundle
unzip "$B.zip"
PYTHON_BIN=python3.13 bash "$B/scripts/run_verified.sh" --self-test
PYTHON_BIN=python3.13 bash "$B/scripts/run_verified.sh"
```

The self-test is optional. It writes separate files with a selftest suffix. Change PYTHON_BIN if needed. The wrapper validates source hashes and refuses to overwrite an existing report directory, log or return archive. When the main run prints V130 VERIFIED, return the file ending in _v130_sendback.zip and population_geometry_v130.log. On failure retain the log. The sendback includes code, reports and a result manifest. Keep this bundle for the full input data.

## Data lineage and scope

The experiment uses the v110 and v118 inputs checked by the v119 loader, the three bridge pairs and coefficient models in design119.json, and normalized arc grids with 1024, 2048 and 4096 Simpson panels. The v128 path gives 2433 predictors per case. v129 supplies the critical point, drift, entry and exit. Historical angle differences and the interpolation-based v129 review serve as comparisons. The archived inputs/review_v129.py documents that previous analysis and is outside the runtime dependency chain. Source and parent manifests identify the inputs actually used.

There are 27 paths and 13 excesses per path, from 0.1 to 1e-7 in half decades. The audit conditions on the inherited critical thresholds and roots. It does not independently establish their accuracy. All distances below refer to the EF frame weight f. A ratio in this coordinate has no direct interpretation as elapsed physical time.

## Observable and continuation

The CF and EF trajectories are evaluated at equal normalized arclength. The external frame uses weights 1−f and f. Let a and b denote the f derivatives of the positive and negative stationary heights of the signed normal separation. Primes denote derivatives with respect to f. Set λ = λc − δ, t = exp(λ(f−1.625)) and D = ab′ − ba′. The velocity-plane vector (−a,−tb) has angular rate in degrees per unit f

    ω = (180/π) t (D + λab) / (a² + t²b²).

At each distinct off-grid f the code predicts both stationary positions from the nearest v128 anchor and its derivative, brackets each within ±0.001 and solves again. It checks orientation, nonzero baseline speed, stationary curvature, tangent speed and stationarity. There is no interpolation of the angular rate. The numerator uses 50-digit Decimal arithmetic on the supplied binary64 values. The crests, thresholds, coordinates and quadrature retain finite precision. Cancellation-free refers specifically to avoiding the subtraction of almost equal endpoint angles.

With entry l, exit r, width w = r−l and scaled coordinate z = (f−r)/w, form U(z) = ω(r+wz)/w². Compute the positive clockwise deficit L and the post-exit delay ratio R by

    C = −∫ from −1 to 0 U(z) dz,     L = w³ C,
    ∫ from 0 to R U(z) dz = C,       f_return = r + w R.

The area solver checks the upper bracket at 1.5, starts at 0.8, takes up to 12 bounded Newton steps and retains the smallest relative residual. Thus a return ratio of one half is a prediction to test. Sampled sign checks support the first-return interpretation but cannot exclude all additional zeros between probes.

## Independent local prediction

Assume a smooth nondegenerate fold with A = ω_ff(fc,λc)/2 > 0, B = ω_fff(fc,λc)/6, a transverse drift and midpoint displacement O(w²). Factoring out the two simple roots for δ > 0 gives, uniformly on bounded z intervals,

    U(z) = z(z+1) [A + B w (z+1/2) + O(w²)].

The linear term integrates to zero inside the window by reflection. The leading area balance is R³/3 + R²/2 = 1/6. Its unique positive solution is 1/2. For the first correction, the integral of z(z+1)(z+1/2) from −1 to 1/2 is 9/64 and the leading endpoint factor is 3/4. Hence

    L = (A/6) w³ + O(w⁵),
    R = 1/2 − (3B/16A) w + O(w²).

A and B are estimated independently at fixed critical drift using five-point centered differences and Richardson extrapolation. Each base step from 1/32 through 1/256 is paired with its half step. The prespecified comparison uses 1/64. Check step sensitivity in local.csv before interpreting the sign of B. The normalized shape U/C tends to 6z(z+1). The coefficient and exponent checks share the scaled integral, so a fitted exponent near three alone is insufficient evidence.

## Numerical decisions

Gauss–Legendre orders 12, 24 and 36 are recorded. An absolute ratio change, relative C change between 24 and 36, or relative balance residual above 1e-6 triggers both 60 and 96. The final row uses the highest order. A review flag records any of the following.

- Relative balance residual or last absolute ratio change above 1e-6.
- Relative change of the last two C estimates above 1e-5.
- Maximum absolute endpoint U divided by C above 1e-3.
- Any unexpected sign at 31 interior or 48 post-exit probes.

These are consistency diagnostics, not error bounds. Compare the correction to quadrature changes, arc-grid discrepancies and the variation between fit bands. Dividing R−1/2 by w amplifies residual errors. A stable leading limit can coexist with an unresolved correction.

## Reading the outputs

Start with SCIENTIFIC_REPORT.md and population_geometry_v130_half_recovery.html. The self-contained viewer scans the excess toward onset. The preview uses v129 reference data only. The VM viewer adds the directly sampled normalized rate curves. The tables are defined in csv_dictionary.json with keys, units, signs and missing-value handling.

- recovery.csv holds all 351 windows, comparisons and flags. quadrature.csv contains each order.
- fits.csv gives free log-log slopes of L versus w and free intercepts and slopes of R versus w. The four inclusive δ bands are [1e-4,0.1], [1e-5,1e-3], [1e-6,1e-4] and [1e-7,1e-4]. The report spotlights the third band. All flagged rows remain included.
- local.csv records the derivative estimates. guards.csv summarizes branch checks. shape.csv contains 65 samples per window for display, separate from the integration nodes.
- run_report.json records interpreter, data mode and counts. Check the returned files with sha256sum -c output_sha256.txt from the result directory.

## Evidence shipped before the VM run

The three analytic fixtures use ω = (f²−δ)(1+βf) with β equal to 0 or ±0.4. They check C = 1/6, the antiderivative at return, symmetry and opposite first corrections ∓0.075. All 39 windows passed with zero flags. See preview/synthetic.

The single real preflight in preview/preflight.csv uses 16001 → 17537, reference, 1024 panels, δ = 1e-7. It gives R ≈ 0.500003119 and L ≈ 8.3832e-11 degrees. The 60 to 96 ratio change is 4.67e-6, larger than the apparent departure from half. This row requires review. It does not establish a signed correction. Reproduce it from the bundle root with python3 scripts/preflight130.py. Regenerate the historical preview with python3 scripts/preview129.py in a working copy. The optional Node test scripts/test_board.cjs takes an HTML filename and exercises the controls using a mock DOM.
