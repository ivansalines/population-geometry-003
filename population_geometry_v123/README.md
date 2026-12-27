# Population Geometry v123
## Rotating-Frame Curvature Decomposition, Mixed-Coupling Zero-Locus & Compensation Orientation Audit

Use a fresh Linux directory, Python 3.10+, GNU core utilities, zip and unzip. No third-party Python packages. Retain the source archive for replay.

```bash
B=population_geometry_rotating_frame_curvature_decomposition_mixed_coupling_zero_locus_compensation_orientation_v123_bundle
unzip "$B.zip"
PYTHON_BIN=python3.13 bash "$B/scripts/run_verified.sh"
```

Append --self-test for synthetic data. Existing output paths are protected. Four VM workers log completed resolutions. Return *_v123_sendback.zip and population_geometry_v123.log. Open population_geometry_v123/population_geometry_v123_orientation.html offline. The main Python driver requires the bundle hierarchy. Earlier modules are numerical imports only.

## Question

Does the small mixed term reverse because the blended tangent stops turning along the arc, or because relative motion loses its tangential component? Compare both signed extrema, track contributions separately and cross-check mirror classification at shared frames.

## Calibration

The source hash list covers scripts, inputs and documentation. Verify v110 and v118 via the v119 loader and the v122 crest table against its VM manifest. Use three bridges, three shape4 models, 1024, 2048 and 4096 Simpson panels per path and 129 EF weights from zero through one. Replay the 459 v122 frames shared with this design. Require absolute deviations below 1e-8 for each signed position, height and oriented curvature. In this audit only the v122 crest table is needed from its sendback.

For each bridge, blend endpoint bit membership by t+h t(1−t) with DE advanced and CF or EF delayed. The v122 module isolates the two roots of the exponential sum and differentiates the implicit equation through third order. Each ordered root path is parametrized by its own normalized Euclidean arc s. Integrate the speed by composite Simpson and invert its integrated local quadratic interpolant. Re-evaluate the roots at the recovered time. Reject ill-conditioned roots or singular tangent blends using the v122 guards. Use no smoothing.

## Geometry

Let A and B be CF and EF paths, D=A−B, V=(1−f)A_s+f B_s and U=V/|V|. The frame coordinate f is a reference weight. All derivatives below are with respect to normalized arc, at fixed f. N=det(U,D). At a positive maximum set sigma=+1 and at a negative minimum sigma=−1. Use K=−sigma Nss so both curvatures are positive.

    R = −sigma det(Uss,D)
    M = −2 sigma det(Us,Ds)
    C = −sigma det(U,Dss)
    K = R + M + C

With omega=det(U,Us) and slip=dot(U,Ds), Us is omega times the left normal to U. Hence

    M = 2 sigma omega slip
    slip = (|A_s|² − |B_s|² + (1−2f)|Ds|²) / (2 |V|).

The code checks closure and both identities within 1e-10. Omega is rotation per normalized arc, not rotation per frame weight. Opposes means M and R have opposite signs. Reinforces means equal signs. Magnitudes at or below 1e-12 are marked uncertain. A positive offset ratio −M/R below one indicates partial cancellation. The decomposition depends on the specified frame convention.

## Detection and limits

Scan Ns on each arc grid. Locate sign-consistent extrema by safeguarded Newton steps and retain the strongest of each sign. At every trial f, relocate the crest before evaluating either factor. Search each factor separately for sampled zeros and sign brackets. Skip a bracket if peak counts differ from one or the endpoint arc displacement exceeds 0.02. Abort if continuation fails during refinement. Apply 24 bisections. Evaluate the mixed term on both sides at f ± 1e-5 clipped to the domain. Require opposite signs and both magnitudes above 1e-12 for crossing=1. The slope follows the moving extremum with f. Require mutually unique same-factor matches within 0.02 in f for adjacent grid differences. Factor roots may coincide. Counts refer to brackets, not necessarily distinct physical events. Absence of a bracket cannot exclude unsampled touches, paired crossings, extrema or endpoint behavior. Grid differences and residuals are numerical diagnostics, not error bounds.

## Evidence

- components.csv contains 6966 rows with both extrema, orientation, factors and residuals.
- frontier.csv summarizes the end values, nearest sampled approach to zero and orientation counts.
- zeros.csv contains candidate brackets and local signs. warnings.csv lists skipped ambiguous intervals. Either may have only a header.
- affinity.csv pairs 17 common frames with v122 mirror margins. Positive margin means reflection beats direct and flat controls at normalized half-width 0.02. The opposite indicator compares the two oriented contributions. The relation is descriptive and cannot establish causality. Rows share inputs.
- csv_dictionary.json specifies units, keys and missing values. Run scripts/report123.py to regenerate it. The VM also emits SCIENTIFIC_REPORT.md, run_report.json and output_sha256.txt.

## Controls

Run the inherited logarithmic implicit-root and variable-speed circular-arc tests plus a known scalar zero. The dashboard fixture uses two explicit sinusoidal paths with different amplitudes and a common linear drift. It checks rotation-driven reversals near f=0.36964 on both signs at 32, 64 and 128 panels and 33 frames. These are regression values, not predictions. Optional node scripts/test_board.js followed by the HTML path exercises data callbacks with mocked plotting and DOM interfaces.

scripts/preflight123.py generates preview/preflight.csv for the real reference model at 32 and 128 panels, three frames and fixed search brackets. This preliminary table uses the same component definitions as the main study. It does not localize zeros. No full VM measurements are included.
