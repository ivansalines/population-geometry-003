# Population Geometry v129
## Critical Observer-Drift Envelope, Reversal-Window Birth & Angular Recovery Geometry Audit

### Launch on the VM

Use a fresh Linux directory with Bash, GNU core utilities, zip, unzip and Python 3.10+ (standard library). From the folder containing the source ZIP run

```bash
B=population_geometry_critical_observer_drift_envelope_reversal_window_birth_angular_recovery_geometry_v129_bundle
unzip "$B.zip"
PYTHON_BIN=python3.13 bash "$B/scripts/run_verified.sh"
```

Append --self-test for synthetic data in a separate directory. The launcher checks source hashes, protects existing outputs and logs each resolution. Four workers run the measured cases. Return the resulting *v129_sendback.zip and population_geometry_v129.log. Keep the source ZIP for the parent data. The compact sendback contains the scripts, outputs, report, dictionary, log and hashes.

### Question

The v128 results give a strictly advancing baseline angle on the sampled interval. A vertical display scale exp[λ(f−1.625)] acting on the signed slope pair can introduce an observed reversal. At λ = −2, only bridge 14977 had an interior reversal window. At positive drift, reversal entered at the right boundary first. This run distinguishes a pair of interior roots from an onset at a fixed endpoint. It also separates the resumption of positive rotation from the later recovery of the original entry angle.

The blend of CF and EF tangents uses EF weight f in [−0.75,4]. At common normalized arc s, project the path difference onto the oriented normal of that blend. H+ and H− are its positive maximum and negative minimum in s. Their arc positions define the gap G. Outside [0,1] the frame is geometrically extrapolated. Playback has no physical time calibration.

### Regular envelope

Let a=H+′, b=H−′ and D=a b′−b a′. The displayed vector is (−a,−R b) with R=exp[λ(f−1.625)]. All calculations use unit base aspect and f as the clock. Scale acts directly on the second velocity component. Where D>0 define E=−a b/D. Then

    dθ/df = (180/π) R D (1−λE) / (a²+R²b²).

E remains regular at a zero of either slope. The open interval of drift values preserving strictly positive rotation is bounded by the reciprocal minimum and reciprocal maximum of E when these have opposite signs. The v128 samples in each case have one interior negative minimum, with positive endpoints and the larger value at f=4. The code checks this topology on replay and stops if it fails. Smoothness between samples and absence of additional off-grid extrema remain assumptions. Thresholds depend on the weight, observer law and chosen domain.

### Interior and edge laws

Let f* minimize E, μ=−1/E(f*)>0, K=E″(f*)>0. For the interior experiment λ=−μ−δ. At each positive excess δ the code checks the subcritical sign at −μ+δ and solves for the entry and exit roots of 1−λE on opposite sides of f*. The Taylor model predicts

    width ≈ C sqrt(δ),   C = 2 sqrt(2/(μ² K)).
    angular loss ≈ (2/3) C M δ^(3/2),
    M = (180/π) R* D* / [μ (a*²+R*² b*²)].

Here R* uses λ=−μ. Integrating a quadratic rate between its zeros gives the loss law. In rescaled coordinates the rate is proportional to z²−1. Its integrated value from −1 back to zero accumulated change vanishes at z=2. Consequently the delay from exit to recovery divided by the entire negative width tends to 1/2 for a regular quadratic fold. This is a prediction to test. No exponents are imposed during fitting.

For the right edge use λ=λR+δ where λR=1/E(4). The clipped interval has predicted width δ / [λR² E′(4)] when E′(4)>0. The left edge threshold 1/E(−0.75) is recorded separately. An endpoint limit can move if the interval is extended.

### Numerical procedure

- The v119 loader checks the v110 shape4 and v118 manifests. The v128 output manifest checks path.csv, summary.csv and run_report.json. design119.json supplies three mask pairs (14977 → 16513, 14979 → 16515, 16001 → 17537), three coefficient sets (reference, half_slope, back) and three Simpson panel counts (1024, 2048, 4096). Earlier modules supply kernels. Use the v129 entry point.
- Rebuild ordered root jets and the Simpson arc inverse using v122. Use v123 refinement, v124 stationary derivatives and v127 local continuation. Recompute all 65,691 uniform pairs, 2,433 per scan at step h=1/512. Require absolute replay mismatch below 1e−8 over seven fields. For off-grid evaluations extrapolate arc positions from the nearest parent frame and its drift. Require a signed bracket of radius 0.001 inside (0,1), expected height and curvature signs, absolute spatial second derivative above 1e−8, stationary residual below 1e−9 and blended speed above 1e−9. Minimize blended speed over f at each spatial mesh node. This follows the tracked branch locally. New competing extrema away from the predictor could escape detection.
- At the sample minimum, run two Newton steps per centered five-point stencil with spacings 4h, 2h, h and h/2. Keep the 2h result to limit cancellation, record all four and compare a separate 40-step golden-section search in the same one-step neighborhood. E′(4) uses a five-point backward derivative. Report changes between adjacent panel counts separately. These comparisons share a solver and are not rigorous bounds.
- Evaluate 13 half-decade excesses from 1e−1 to 1e−7 relative to each case’s own threshold. Use 44 bisections per boundary or an exact floating-point zero. Off-grid root evaluations reconstruct both crests. Test λ=±2 independently and check the number of negative samples against v128. Boundary-clipped intervals have an endpoint in place of one root.
- Angular loss is minus the integral of angular rate over the interior window. Compare composite Simpson with 32 and 16 panels against the wrapped endpoint difference. Search forward from exit for the return to entry angle, using a local principal difference with magnitude below 180°. Recovery is left empty if the return cannot be bracketed. For this single-fold geometry the post-exit direction advances toward the next axis crossing. Inspect quadrature and endpoint errors against the loss itself, especially near onset where subtracting angles is ill-conditioned.
- Fit unweighted log-log slopes in three overlapping δ bands. Compare fitted exponents, predicted coefficients, scaled ratios and grid shifts. If δ is comparable to the panel shift or golden-section level discrepancy, interpret it only relative to the numerical fold for that specific grid. Repeated resolutions and coefficient variants are correlated.

### Reading results

Start with SCIENTIFIC_REPORT.md, critical.csv, fits.csv and stress.csv. Use jets.csv and guards.csv to assess stability. profile.csv contains the regular envelope. birth.csv contains the two roots, angular loss, recovery and positive-edge width. A stress count repeats on both clipped rows at the same drift, so aggregate once per case and drift. csv_dictionary.json maps all fields, keys, units and missing values. Run scripts/report129.py to regenerate the catalog.

Open population_geometry_v129_recovery.html offline. Select λ = −2 for the reference 14977 reversal, or “Just past onset” for an interior window on any bridge. “Right edge” tests positive drift. Orange bands and local return markers are sample-based for interactive use. The VM tables use refined roots and quadrature. Near threshold a window can fit between neighboring frames and appear absent in the board.

### Preview and checks

preview/population_geometry_v129_recovery_v128_preview.html uses only the reference v128 slopes at 4096 panels. It makes no new continuous solves. Its displayed thresholds and return are sampled values. The VM report will provide v129 estimates.

The analytic fixture has a=0.001(f−1), b=−0.001(f+0.4) and E=[(f−0.3)²−0.49]/1.4. The minimum occurs at f=0.3 and λc=−4/1.4. The exact window width is 2 sqrt(0.49−1.4/|λ|). The control checks the threshold, width and fitted powers. Three panel labels repeat the same analytic data. The empty guard table is intentional. The optional Node check tests the callbacks and chart coordinates with a mock DOM.

From the extracted root

```bash
python3 scripts/preview128.py
node scripts/test_board.cjs preview/population_geometry_v129_recovery_v128_preview.html
node scripts/test_board.cjs preview/synthetic/population_geometry_v129_recovery.html
```
