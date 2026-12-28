# Population Geometry v132
## Odd–Even Recovery Hierarchy, Cubic Half-Width Displacement & Quartic Crossing Compensation Audit

The v131 forward scan suggested that the middle bridge has the opposite odd-order orientation to the other two, while both even coefficients are negative. It also suggested a small positive shift of the peak beyond half the crossing width. v132 checks these observations on a shifted width grid with a second, reflected integral. It tests agreement with frozen predictions, the slope at half the measured crossing width and the cancellation of errors in a ratio.

## Linux VM run

Use an empty working directory with Bash, GNU coreutils, zip, unzip and Python 3.10+ (standard library). Four worker processes run the full experiment. The optional controls run in a separate directory. If necessary, change PYTHON_BIN to a compatible interpreter.

```bash
B=population_geometry_odd_even_recovery_hierarchy_cubic_half_width_displacement_quartic_crossing_compensation_v132_bundle
unzip "$B.zip"
PYTHON_BIN=python3.13 bash "$B/scripts/run_verified.sh" --self-test
PYTHON_BIN=python3.13 bash "$B/scripts/run_verified.sh"
```

The wrapper validates the source manifest, refuses to overwrite results and reports progress per configuration. When V132 VERIFIED appears for the full run, return the archive ending in _v132_sendback.zip and population_geometry_v132.log. Keep the original ZIP as the input archive. The sendback includes the executed scripts, reports, dictionaries and output hashes. If a guard fails retain the log.

## Matched windows

For each of three bridges, three coefficient models and three Simpson grids (1024, 2048, 4096) use 31 widths from 0.013 to 0.073 in steps of 0.002. These are shifted by 0.001 from v131, with five additional points above its upper bound. The weight f is geometric. Values are dimensionless unless specified. The two orientations use one drift and the same stationary branches.

Use the inherited CF and EF trajectories at equal normalized arclength. For each new frame weight solve both stationary crests using v128 position and slope predictors. Write a and b for their height derivatives, k and j for the next derivatives and t = exp(λ(f−1.625)). The angular rate in degrees per f is

    ω = (180/π) t (a j − b k + λ a b) / (a² + t² b²).

The zero-rate level is Λ(f) = k/a − j/b in the sector ab > 0. Find l in [fc−w,fc] with Λ(l) = Λ(l+w), set r = l+w, use the mean endpoint level for λ and record the discrepancy. The solver uses Decimal for the level and the rate numerator on binary64 inputs. Underlying trajectory and branch errors remain.

## 1 | Odd and even components

Let m = (l+r)/2. For σ = +1 and −1 integrate the scaled rate gσ(t) = ω(m+σwt,λ)/w². Find the positive return distance Rσ solving

    integral of gσ from −1/2 to 1/2 + Rσ = 0.

The forward experiment starts at l and returns beyond r. The reflected experiment starts at r and returns before l. Reversing the integration direction changes the overall sign of the physical angle integral without changing its zero. This is a geometric continuation and gives no evidence of dynamical reversibility. Gauss–Legendre orders 16 and 32 each use a fresh area balance with Newton start 0.46. Require the candidate inside (0,0.8), check a positive return rate and probe angular signs at ten exterior and five interior points.

    O = (R+ − R−) / 2
    E = (R+ + R− − 1) / 2
    R+ − 1/2 = O + E

This last identity is algebraic. With a smooth nondegenerate fold and a unique smooth exchange of the roots, the midpoint and drift are even under signed width reversal. Then R−(w) is the continued R+(−w). The testable predictions concern the coefficients of

    O / w  = K + U w² + O(w⁴)
    E / w² = Q + V w² + O(w⁴).

For each order, fit both quantities against w² on [0.013,0.061], [0.021,0.069] and [0.029,0.073]. Use both degree 1 and degree 2 with unrestricted coefficients, via centered reorthogonalized least squares. The second version absorbs a higher-order term. The 12 fits overlap. Their range describes sensitivity to numerical choices and is not a statistical confidence interval. A sign is marked agree or opposite only if all estimates lie strictly on the same side of zero. A range including zero is mixed. Inspect small magnitudes and quadrature differences even when a sign is stable. Signs estimate behavior near zero from finite widths.

Predictions K,Q,U,V are frozen from v131 at local radius 0.125 and degree 12, before this VM run. The v131 predictions for the outside bridges were (−,−,+,−) and those for 14979 were (+,−,−,−). The code does not enforce that pattern. The v131 and v132 observations share trajectories and thresholds. The comparison tests changed widths and measurement method within the same model family.

## 2 | Half-width displacement

Use the forward side for event localization. Independently search for an interior sample maximum of R+ and a sign change of its integral evaluated at R = 1/2. Bisect the crossing in w to a numerical bracket of at most 8e−9. A unique sampled pair per integration order allows event analysis. For each spacing h = 0.002, 0.003, 0.004 estimate a vertex p from the derivative of a free five-point quartic around the sampled maximum. Denote the crossing midpoint by c. Recompute the area balance at both events.

    ρ = p/c
    displacement = p − c/2
    slope = R+'(c/2)
    ρ_Newton = 1/2 − slope / [c R+''(c/2)]

The slope uses a separate five-point stencil centered on the measured c/2. A positive slope there supports a later peak if the curve is locally concave and unimodal. Require consistency across stencils before interpreting the sign. Neither ratio equality nor the measured peak is inserted in the slope stencil. Order 32 and h = 0.003 are primary. Sensitivity ranges include the crossing bracket endpoints paired with each corresponding peak.

For the quadratic truncation 1/2 + K w + Q w², K > 0 and Q < 0 give ρ = 1/2 exactly. Adding U w³ predicts a leading shift −U K/(8 Q²) to first order in U. Compare this with the measured shift and with the exact positive in-band roots of the truncated curves at orders 2, 3 and 4. No inference about unscanned events or exact continuum equality follows from these widths.

## 3 | Cancellation in the quotient

For each prediction (p₀,c₀), define ρ₀ = p₀/c₀. The exact signed decomposition is

    ρ − ρ₀ = (p − p₀)/c − ρ₀(c − c₀)/c = A + B
    cancellation = 1 − |A+B|/(|A|+|B|).

The script checks this identity on each row. A value near 1 means opposing contributions strongly cancel. An improved crossing width can coexist with a worse ratio when cancellation changes. The cancellation fraction is left empty if the denominator is ≤ 1e−15. Quartic-versus-cubic improvement is a comparison of absolute errors on matched rows.

## Outputs and interpretation

Start with SCIENTIFIC_REPORT.md and population_geometry_v132_parity.html. The offline viewer shows measured parity components and the selected error decomposition. The preview outside the results uses v131 measurements with dashed predictions and one labelled v132 sample at 14979 reference, 1024 panels.

- paired.csv contains 1,674 width-order rows, each holding both directions. fits.csv has 324 fits and signs.csv has 108 coefficient checks.
- events.csv contains the two width estimates, the midpoint derivative and displacement. compensation.csv records the two signed error contributions for each available truncation. Missing event rows are expected when no pair is found.
- summary.csv contains the primary result and both historical and new flags. guards.csv records branch diagnostics. csv_dictionary.json specifies keys, signs, units, missing values and filters. run_report.json records interpreter and row counts. Validate the returned archive inside its root with sha256sum --quiet -c output_sha256.txt.

The new flag covers direction-ratio changes between orders above 1e−7, relative balance residual above 1e−6, normalized endpoint rate above 1e−5, unexpected rate signs, differing sampled topology between orders, or a topology other than zero or one matched pair. Paired events also require negative peak curvature and crossing slope, p < c, peak span ≤ 5e−5 and crossing span ≤ 5e−6. Flags and sign disagreements are separate. No rows are removed. A failed geometry or root bracket guard stops the computation.

## Reproducibility and limits

The v110 and v118 model data, v128 branch anchors, v129 thresholds and v130–v131 history are included with provenance hashes. The historical review scripts in inputs document prior calculations in their original bundle layouts. Their optional scientific packages are outside the v132 runtime. The active scripts import the inherited numerical functions from scripts/. The central code runs on Python standard library alone.

The five analytic controls use (f²+λ)(1+Bf+Ef²+Ff³+Gf⁴). Their exact primitive checks both area roots. The mirror swaps the two returns. The symmetric example suppresses both odd terms. A separate example has positive Q. The central and flipped controls give opposite ρ shifts. All five passed without diagnostic flags. Their output is in preview/synthetic.

The single real-width preflight at w = 0.05, 14979 → 16515, reference, n = 1024 reproduces the v131 forward sample within 2.1e−9 at both orders. At order 32 the measured odd and even parts are +0.00058588019 and −0.00058394840. This is a consistency check at one historical width outside the shifted sample lattice. Reproduce with python3 scripts/preflight132.py. In preview/preflight.csv, prior is the v131 forward ratio, gap is new minus prior, predictions use the inherited polynomial, and both errors are normalized area residuals.

The board generator scripts/report132.py also regenerates the dictionary and preview when run directly. Run in a copy to preserve the original source manifest. The optional command node scripts/test_board.cjs preview/*preview.html checks SVG data, selectors and playback with a mock DOM. Browser layout is unverified.
