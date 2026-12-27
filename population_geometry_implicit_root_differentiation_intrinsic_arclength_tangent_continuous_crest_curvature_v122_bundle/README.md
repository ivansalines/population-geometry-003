# Population Geometry v122
## Implicit Root Differentiation, Intrinsic Arclength Tangent & Continuous Crest Curvature Audit

Run on a Linux VM with Python 3.10 or later, GNU core utilities, zip and unzip. Python uses the standard library only. Start in a clean working directory. Retain the source archive for replay.

```bash
B=population_geometry_implicit_root_differentiation_intrinsic_arclength_tangent_continuous_crest_curvature_v122_bundle
unzip "$B.zip"
PYTHON_BIN=python3.13 bash "$B/scripts/run_verified.sh"
```

Append --self-test for synthetic data. Existing output paths are protected. Four worker processes return one bridge and reconstruction at a time in submission order. Expect a wait before the first progress line. Return the v122_sendback.zip and population_geometry_v122.log. Open population_geometry_v122/population_geometry_v122_curvature.html offline. The standalone driver requires this hierarchy.

## Purpose and provenance

v121 found one positive peak in the unfiltered Hermite records but substantial variability of its fitted curvature. Estimate the signed normal profile on equal normalized arc directly from implicit root derivatives, then compare the raw Hermite values including their phase spread. No smoothing. This is a curvature audit at 17 frame weights, not a 129-frame exchange search.

The v119 module verifies the v110 shape4 and v118 manifests. design119.json supplies three bridges and three coefficient models. The v121 VM output manifest authenticates the envelope CSV against the supplied checksum. Older modules supply numerical functions and synthetic comparison code only. Their historical command-line entry points are unused. SOURCE_SHA256.txt covers inputs, code and documentation. The sendback includes output_sha256.txt. The source archive is required for full replay.

## Equations and conditioning

For bit i set w=t+h t(1−t), where h is +1 on DE, −1 on the chosen partner CF or EF, zero elsewhere. Interpolate source to destination membership by w. Multiply the resulting coefficient by the v110 product. F(p,t) is the sum of those coefficients times exp(q_i p). Isolate two ordered simple interior roots and check the initial sign at evaluated points. Derivatives include zero-weight terms at endpoints. Let primes denote time derivatives and subscripts partials.

    p' = −Ft/Fp
    p'' = −(Ftt + 2 Fpt p' + Fpp p'²)/Fp
    p''' = −(3 Fptt p' + 3 Fppt p'² + Fppp p'³ + 3 (Fpt + Fpp p') p'')/Fp

Fttt vanishes because coefficients are quadratic. Reject normalized slope ratios at or below 1e−12 and normalized residuals at or above 1e−9. A near-zero speed or blended tangent at or below 1e−13 also stops the run. These are numerical guards. Unsampled roots and extrema are not certified.

## Intrinsic arc and rotating normal

For each root pair P(t), v=|P'|, L=integral v dt, s=integral from 0 to t of v dt divided by L. Use 1024, 2048 and 4096 Simpson panels with half-step speed samples. Integrate the quadratic speed interpolant within each panel, check positivity and invert with safeguarded Newton steps. Re-evaluate the roots at the recovered time. The residual measures inversion of this approximate map. Assess quadrature error separately by refinement.

With T=P'/v, the first three normalized arc derivatives are L T, L² T'/v and L³ (T''−T' v'/v)/v². For EF weight f let U be the unit vector parallel to (1−f) P_CF,s + f P_EF,s. Length factors preserve the v121 normalized-arc tangent blend. With D=P_CF−P_EF and cross the oriented planar determinant,

    N = cross(U,D)
    Nss = cross(Uss,D) + 2 cross(Us,Ds) + cross(U,Dss)

The principal positive peak statistic is −Nss at Ns=0. At a negative minimum it is +Nss. This is the second derivative of the normal displacement profile in normalized arc coordinates, distinct from the planar curvature of either root path. The orientation terms require the third root derivative. Derivatives use the continuous chain rule evaluated at numerical inverse times. The independent stencil differentiates values on the same numerical arc map, so both share root and quadrature errors.

## Tables and checks

- arcs.csv records lengths, speed and conditioning. Root extrema in this table are diagnostics accumulated through that grid, including off-grid evaluations.
- crests.csv brackets derivative sign changes on each grid, bisects 38 times, retains the strongest positive and negative extrema, and reports adjacent-resolution changes. Narrow features can escape a finite scan.
- checks.csv compares −Nss to centered five-point estimates at 0.002, 0.001 and 0.0005. Inspect grid changes and step dependence jointly. Smaller steps can amplify roundoff.
- shapes.csv records 101 finest-grid samples at offsets ±0.02 about each crest, normalized by each signed peak. Mirror reverses the positive offsets. A strict win requires lower RMS than both direct alignment and constant one relative to the normalized negative profile. Tiny margins may be numerically unresolved.
- comparison.csv joins each implicit row to the ten unfiltered v121 Hermite phases with identical bridge, model, nominal grid and frame. The 459 implicit profiles yield 4590 correlated comparisons. Grid labels denote different discretizations across methods. Paired errors include arc reconstruction and peak localization as well as differentiation. The implicit result is a numerical reference, not exact ground truth.
- csv_dictionary.json specifies keys, signs, units, filters and missing values. Run scripts/schema122.py to regenerate. The scientific report summarizes the current run.

## Controls

Each run checks a known logarithmic implicit root and a unit circle with variable speed through third order. The preview uses explicit sinusoidal root-pair trajectories at 32, 64 and 128 panels. Its mirror error must be below 1e−10 and finest-grid stencil discrepancy below 1e−5. Test plot callbacks with Node using scripts/test_board.js followed by the HTML path. The test mocks Plotly and the DOM. scripts/preflight122.py produces preview/preflight.csv for reference coefficients, midpoint frame, 32 sign-search intervals, 32 and 128 quadrature panels and stencil spacing 0.002. These are limited sanity checks.
