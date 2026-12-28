# Population Geometry v125
## External Frame Continuation, Parallel-Tangent Turning Law & Moving-Crest Curvature Factorization Audit

Use a fresh Linux directory, Python 3.10+, GNU core utilities, zip and unzip. Python uses its standard library. Keep the original ZIP and root directory name for replay. From the directory containing the source ZIP run

```bash
B=population_geometry_external_frame_continuation_parallel_tangent_turning_law_moving_crest_curvature_factorization_v125_bundle
unzip "$B.zip"
PYTHON_BIN=python3.13 bash "$B/scripts/run_verified.sh"
```

Append --self-test for synthetic data in a separate output directory. Four VM workers log each completed resolution. Existing paths are protected. Return the resulting v125_sendback.zip and population_geometry_v125.log. Open population_geometry_v125/population_geometry_v125_continuation.html offline. The standalone driver requires the surrounding bundle. Parent modules supply numerical functions only.

## Scope and calibration

Test whether the 45 external and 9 internal v124 algebraic predictions are reached on the same regular signed extremum. Only the frame coordinate f extends to [−0.75,1.75]. The two original trajectories, their endpoint masks and the domain of normalized arc s in [0,1] stay fixed. This is a geometric extrapolation of the reference. It does not extend physical time or the input trajectories. The chosen interval contains every recorded prediction with room on both sides.

SOURCE_SHA256.txt covers inputs, documentation and scripts. The v119 loader checks the v110 shape4 and v118 manifests. The v124 output manifest verifies alignment.csv and law.csv. Reconstruct three bridges, three coefficient models and three Simpson grids (1024, 2048, 4096 panels). For each pair, the original v122 code isolates two ordered implicit roots along each quadratic timing path (DE advanced, CF or EF delayed). Integrate speed and invert each normalized arc map. Re-evaluate the root jets through third order. Numerical controls are inherited from v122 and v124.

## Tracking and safeguards

At every arc sample minimize the blended tangent speed analytically over the full frame interval by projecting the origin onto its segment. A sampled minimum below 1e-9 blocks that case. An off-grid singularity may escape this test. The underlying root and tangent guards remain active. Hard numerical guard failures invalidate the run.

Scan 321 frame weights with step 1/128. Start at f=0.5 with the strongest positive peak and negative trough. Search their spatial derivatives for brackets, then use safeguarded Newton refinement. Track by reciprocal nearest position from the midpoint in both directions. Require a jump of at most 0.02 and a nearest-neighbor margin above 1e-9. Stop on a missing peak, ambiguity, reciprocal mismatch, distance to a boundary below one arc cell or |Nss| below 1e-8. Preserve rank changes. Inspect coverage before interpreting missing events. On internal frames check the v124 positions, heights, derivatives, drift and curvature within absolute 1e-8. Full coverage yields 17334 rows, including 6966 replay rows.

## Turning law

Let D=A−B, V=(1−f)A_s+f B_s, L=|V|, U=V/L, P=dot(U,D), N=det(U,D). At a smooth extremum s*(f) with N_s=0 and Nss nonzero the signed height H obeys

    H' = omega P²/L,    omega = det(U,U_s)
    s*' = −Nsf/Nss
    H'' = Nff − Nsf²/Nss.

At a co-directed tangent alignment where the rotation vanishes, let T be the common unit tangent, ca=det(T,A_ss) and cb=det(T,B_ss). The v124 forecast is ca/(ca−cb). At fixed aligned arc, U is constant with f wherever the blend stays co-directed. Thus Nff vanishes, and Nsf=−P(cb−ca)/L at the rotation zero. Two equivalent predictions are

    H'' = −Nss (s*')² = −[P(cb−ca)/L]² / Nss.

These are identities for regular branches in the continuous model. They share inputs. Compare numerical discrepancies and independent position and height stencils. A nonzero drift gives a minimum of the signed height for a spatial maximum, and a maximum for a spatial minimum. The magnitude of a negative trough has the opposite convention.

## Outputs and interpretation

- path.csv tracks signed displacement, rank, arc location, rotation and derivative budget. guards.csv records the sampled minimum speed. stops.csv records continuation or refinement issues. A header alone indicates no recorded stops.
- events.csv refines sampled omega sign brackets with 32 bisections. Classify using H' on either side at offsets of 1e-5. A repeated zero without sign change can be missed. Unique reciprocal same-sign grid matches require frame and arc differences below 0.01 and 0.005. Compare fixed, factorized and geometric columns at co-directed events only.
- predictions.csv matches a forecast only after the scan. Use the same frame and arc tolerances within the corresponding bridge, model, grid and sign. Matched requires a unique candidate, co-direction and a classified turn. Check the actual gaps. Review marks a unique but inconclusive event. Blocked means incomplete tracking. The guard table covers any fully skipped grid.
- height_turns.csv starts from strict sampled height turns at least two frame steps inside the traced interval. It uses three five-point Newton estimates, halving the step each time. It does not use a rotation seed. The last estimate must stay within one original step of the initial sample. A unique final estimate of the same kind within one step supplies height_gap. Smaller steps can amplify cancellation.
- checks.csv compares independent finite differences at three spacings centered on each refined event. height_frame is a local correction only. The underlying geometry and solver are shared.
- csv_dictionary.json specifies keys, signs and missing data. scripts/report125.py regenerates it. The report summarizes finest-grid results and coverage. run_report.json and output_sha256.txt record the actual run.

Finite sampling does not prove continuity between observations or exclude additional folds. A first-rank change is distinct from a break in local continuation. Model and grid repetitions are correlated.

## Controls

The demo uses sinusoidal paths with different amplitudes, 81 frames and 32, 64 and 128 panels. It checks both signs, factorization and prediction recovery for a designed external turn. The singular-blend control uses opposite tangents. scripts/preflight125.py regenerates preview/preflight.csv for reference coefficients on 64 panels only. It checks minimum sampled blend speed and midpoint stationarity without searching external turns. The optional Node check runs scripts/test_board.js with the HTML path and exercises the data callbacks with a mock DOM and plotting API. No full v125 measurements are included.
