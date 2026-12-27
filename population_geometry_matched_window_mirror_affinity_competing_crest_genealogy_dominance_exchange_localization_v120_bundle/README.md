# Population Geometry v120
## Matched-Window Mirror Affinity, Competing Crest Genealogy & Dominance Exchange Localization Audit

Run on Linux with Python 3.10 or later, GNU core tools and zip. Extract the source archive, start in a clean working directory and retain the original bundle name.

```bash
B=population_geometry_matched_window_mirror_affinity_competing_crest_genealogy_dominance_exchange_localization_v120_bundle
unzip "$B.zip"
PYTHON_BIN=python3.13 bash "$B/scripts/run_verified.sh"
```

Four worker processes. Existing targets are protected. Append --self-test for synthetic data in a separate directory. Run python3 "$B/scripts/test120.py" for off-grid and ambiguity controls. The optional Node test uses a mock DOM and Plotly API on the synthetic HTML only. Return the v120_sendback.zip and population_geometry_v120.log. The full source archive remains necessary for replay. Open the measured HTML inside population_geometry_v120 offline.

## Calibration and provenance

The v119 driver is imported for its numerical functions. Its standalone report entry is unused. design119.json supplies bridges, models and parent checksums. The v110 shape4 exponential terms and v118 evidence are verified before replay. As before, advance DE and delay CF or EF via t ± t(1−t), evaluate ordered simple roots and compare the CF minus EF displacement along the left normal to the blended forward tangent. Time means normalized path progress. Arc means independent normalized Euclidean length in ordered root space. Coarser grids subsample the same 4096 trace before realignment. No continuous root certification is implied. Reproduce v119 signed peak positions, heights and balance within absolute 1e-8 and match flags at all 918 original rows. Verify 173 legacy positive ranks above one. The module checks projection rotation to 1e-11.

## Reading the four tables

- branches.csv records every positive interior local maximum above 1e-12 after three-point quadratic refinement. Follow 129 frames from CF to EF at steps of 1/128. Match only reciprocal nearest positions within 0.04, breaking ties within 1e-12. Starts and ends can reflect sampling, mergers or ambiguous links. IDs are local. This increasing-frame genealogy differs from v119 midpoint-outward tracking.
- leaders.csv compares top and second positive heights, cell separation and valley depth. Legacy columns locate the v119 tracked branch at the original 17 frames. A shallow saddle spanning few cells deserves special scrutiny. The sampled valley may cross zero, yielding depth above one.
- exchanges.csv lists changes in leader ID. When both extrema persist, bisect the signed height gap ten times requiring consistent two-sided links and continued leadership by the pair. Otherwise retain an unresolved coarse interval. Distances before and after the coarse step show approach or separation. Neighborhood matching uses right sample tolerance 1/64 and refined separation tolerance 0.01 across grids. A unique neighbor per grid permits a spread estimate. Nearby unrelated events can coincide. Narrow brackets describe discrete profiles only. Even numbers of switches between samples may be missed.
- windows.csv uses global signed leaders for each alignment at 17 shared frames. For each requested half-width 0.01, 0.02, 0.05, 0.10 take the minimum of that width and 0.999 times the smallest endpoint distance or half peak separation across both alignments. Require four grid intervals per side. Compare 101 linearly interpolated samples divided by signed peak heights. Reflect the positive profile around its peak and compare with the negative shape. A strict win requires lower RMS than both the direct shape and a constant one. Matching normalized fractions does not equate physical distances or guarantee the same branch. Full windows are reported separately. For clipped comparisons deduplicate by used width within a case. Grid, model and frame repetitions are correlated.

The panel shows the selected alignment above and both alignments below. Its margin is min(direct,flat) minus mirror. SCIENTIFIC_REPORT.md summarizes the run. csv_dictionary.json specifies keys and units. output_sha256.txt covers the sendback. SOURCE_SHA256.txt covers source and input files. No third-party Python packages are used.

## Controls

The preview uses two designed positive peaks at 0.625 and 0.9375 with a known height crossing at frame 0.5125, a negative peak and 33 frames. The separate off-grid test shifts the peaks to 0.64 and 0.94 and allows discretization error. These are software controls only.
