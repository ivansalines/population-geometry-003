# Population Geometry v121
## Mesh-Locked Crest Competition, Shifted-Grid Persistence & Continuous Envelope Discrimination Audit

Run on a Linux VM with Python 3.10+, GNU core utilities, zip and unzip. Python uses the standard library. Start from a clean working directory. Retain the source archive for replay.

```bash
B=population_geometry_mesh_locked_crest_competition_shifted_grid_persistence_continuous_envelope_discrimination_v121_bundle
unzip "$B.zip"
PYTHON_BIN=python3.13 bash "$B/scripts/run_verified.sh"
```

Append --self-test for synthetic data in a separate directory. Four VM workers each complete one bridge and model before the main process reports ordered progress. The first progress line may take time. Output names are protected. Return the v121_sendback.zip and population_geometry_v121.log. Open population_geometry_v121/population_geometry_v121_mesh.html offline and read SCIENTIFIC_REPORT.md. The optional Node script tests the dashboard data callbacks with a mock DOM and Plotly API.

## Question and calibration

The 70 v120 leader changes occurred in normalized arc. Test that alignment alone. Import the original v119 numerical routines and v120 reciprocal tracker. Their older CLI entry points are unused. design119.json supplies three bridges, three shape4 models and three grids. Verify v110 and v118 manifests and the selected v120 leaders and exchanges against the VM output manifest. The v120 zero-shift, linear2, unfiltered replay checks every arc leader height and position within absolute 1e-9 and 1e-7, the 70 changes and their first new sampled frame and refined lower bound within 2e-5. A replay failure invalidates the run.

Advance DE and delay CF or EF via t ± t(1−t), isolate two signed-model roots at each master node using v110 terms and form ordered root pairs. Sample the source curves directly on the 16384-interval master lattice. This covers all requested quarter nodes exactly. For each n in 1024, 2048, 4096 retain endpoints and move interior nodes j to (j+source)/n. Recompute each polygonal normalized arc. Evaluate on a second grid (j+observer)/n with endpoints pinned. Use zero shifts, then source alone, observer alone and both together by 0.25, 0.5 or 0.75 cell. This is a ten-setting design, not a full factorial. Endpoint spacings change. Shared master samples induce correlation.

## Reconstruction and scale

Project CF minus EF on the left unit normal to the tangent blend at 129 uniformly spaced EF weights from 0 to 1. EF weight is a reference coordinate. linear2 uses linear resampling and a centered secant. linear4 keeps linear resampling with a five-point derivative on uniform interiors and secants near boundaries. Its formal order requires smooth input. hermite uses piecewise cubic Hermite values and analytic derivatives with local quadratic slopes and endpoint secants. All use polygonal arc. No exact continuous solution is assumed.

Keep raw profiles and two scale controls. At each normalized radius 1/256 and 1/128 apply three centered moving averages with mirrored ends, radius n times that fraction in cells per pass. These are signed smooth profiles, not upper bounds. Filtering can erase genuine narrow features. Curvature is minus the second derivative of the three-point peak fit, estimated in normalized arc. A fixed filter scale is a separate observable. Inspect resolution changes for each scale.

## Interpretation and output

- runs.csv records all 2430 combinations. events.csv follows the global positive maximum. Refine local extrema above 1e-12 by a three-point quadratic on the actual coordinates. Track reciprocal nearest positive peaks to distance 0.04, refusing ties within 1e-12. For a change, require both peaks to persist, bisect the height difference ten times and reject ambiguous paths or a third leader. Empty center marks an unresolved interval. Even switches inside one frame step can be missed.
- persistence.csv uses only refined zero-shift anchors. Require equal travel direction of the leadership jump, bracket midpoint distance at most 1/64 and peak-pair center distance at most 0.005. Require unique matches both ways. Test nine phase variants at the same n and two other zero-shift grids with method and radius fixed. This is a neighborhood test, not branch identity across grids.
- envelope.csv stores global signed peak diagnostics at 17 shared frames. Compare 101 points in a fixed ±0.02 normalized arc window about each signed leader after division by signed peak heights. Mirror reverses the positive offsets. A strict win requires lower RMS than direct comparison and the negative profile against constant one. Reject windows touching endpoints or overlapping, with 1e-6 guard. This tests arc only.
- stability.csv gives phase medians, max-minus-min spans and absolute changes of medians from the preceding resolution. Inspect large position jumps alongside competing peaks. Convergence of broad shape and lack of persistence of individual swaps can coexist. Counts share trajectories. No significance level or physical interpretation follows automatically.
- csv_dictionary.json specifies keys and units. SOURCE_SHA256.txt covers the code, inputs and documentation. output_sha256.txt covers VM outputs. scripts/schema121.py regenerates the dictionary.

## Synthetic calibration

The preview uses a smooth two-lobe fixture on 256, 512 and 1024 intervals, 17 frames and an injected four-cell oscillation of relative amplitude 4/n on the positive lobe. It is designed to expose sensitivity to the observer and filter. Additional controls use an off-grid exchange at 0.5125 (absolute tolerance 0.0005) and a corrugated parabola. The synthetic crossing is separate from the dashboard fixture. No preview counts are VM findings.
