# Population Geometry v119 — Signed Crest Continuation, Mirror-Shape Affinity & Frame-Covariant Dominance Discrimination Audit

## Run on a Linux VM

Use Python 3.10+ and GNU utilities with zip and unzip. Python uses the standard library only. Keep the extracted directory name and run from a fresh directory.

```bash
B=population_geometry_signed_crest_continuation_mirror_shape_affinity_frame_covariant_dominance_discrimination_v119_bundle
unzip "$B.zip"
PYTHON_BIN=python3.13 bash "$B/scripts/run_verified.sh"
```

Append --self-test for synthetic data only. Existing output paths are protected. Return the resulting *_v119_sendback.zip and population_geometry_v119.log. Four processes handle independent jobs. Open population_geometry_v119/population_geometry_v119_affinity.html offline and read SCIENTIFIC_REPORT.md. The sendback includes code, design, dictionary, log and hashes. Retain the source archive for the verified inputs and Plotly asset. The standalone driver requires the bundle hierarchy.

## Calibration

The VM verifies the v118 and v110 manifests. For each of three bridges and three models, recompute ordered roots under full DE advance and CF or EF delay. AB through EF occupy bits 0 through 14. Binary weights interpolate with progress t+h t(1-t), h=1 for DE, -1 for the chosen partner and zero elsewhere. Use v110 exponential terms, initial sign and two simple interior roots at sampled points. No new continuous path certification is claimed. Compare equal progress and equal normalized Euclidean arc in ordered root space. The 1024, 2048 and 4096 grids subsample the same finest trace. Every 2048 midpoint profile must reproduce v118 within 1e-9.

## Frame rotation and signed continuation

For frame weight f from 0 to 1 in steps of 1/16, take the normalized secant of (1-f) CF + f EF. Use centered differences and one-sided ends. Project CF minus EF on the forward tangent and left normal. If the tangent rotates by theta from the midpoint frame, the new normal component is cos(theta) N minus sin(theta) T. Check both rotated coordinates against direct projections with absolute tolerance 1e-11. A singular secant aborts the run. This identity verifies coordinate handling. A sign of dominance can still vary by frame.

Search the entire profile for each sign, excluding endpoints. Locate interior maxima of sign times normal above 1e-12 and refine them by a three-sample quadratic vertex. Start at the strongest extremum of each sign at f=0.5. Follow the closest same-sign position in both frame directions. Flag a missing peak, a position step above 0.04 or an amplitude rank other than one. A missing sign restarts strongest selection when available. Rank and count columns preserve competition information. Nearest-position matching is a heuristic.

Balance = (positive magnitude - negative magnitude) / sum. The words positive and negative identify signs, independent of order. An envelope spanning zero is sensitive to the tested frame set. Any tracking warning takes priority and gives review. A constant sign is restricted to this sample of frames.

## Local affinity

At the three anchor frames 0, 0.5 and 1 center on signed peaks and divide each trace by its own signed amplitude. Use 101 offsets. Compare direct and mirrored positive profiles to the normalized negative profile by RMS. A flat control uses constant one. Compare at requested half-widths 0.02, 0.05 and 0.10. To avoid endpoint extrapolation or overlap, clip both neighborhoods to the same physical half-width below the nearest endpoint and half the crest separation. Skip fewer than four grid steps per side. Inspect used and clipped before comparing. Several requests may reduce to the same window. The descriptive counts are correlated. No optimized horizontal rescaling is applied. A closer reflection is not evidence by itself for a shared cause.

## Supplemental handover experiment

On 14979 to 16515, linearly interpolate the reference and back exponents and signed products. This artificial coefficient coordinate is distinct from the frame weight. At each mix sample recompute arc traces and follow the two extrema through frame weights. Reject adjacent mix intervals with sampled root failure, tracking warnings or either position changing by more than 0.04. Begin with 17 mix levels. Refine observed sign changes for the three anchor frames for seven rounds, giving local spacing down to 1/2048. Other frames share the accumulated samples and can have coarser brackets. Check left, right and breaks. A missing bracket cannot exclude hidden crossings. The sampled data do not establish uniqueness.

## Reproduction

csv_dictionary.json covers seven CSV files. scripts/schema119.py rebuilds it from preview headers. The artificial example puts both signs beyond halfway and switches amplitude dominance near mix 0.5. Additional checks exercise clipping and the tracking of a weaker extremum. The preview uses fewer mix levels. Use node scripts/check_board.js preview/synthetic/population_geometry_v119_affinity.html for optional callback tests with mocked plotting. Source and VM output manifests are separate.
