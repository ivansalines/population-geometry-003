# Population Geometry v133 | Measured review
## Bidirectional Crossing Localization, Orientation-Selected Compensation & Three-Bridge Half-Width Universality Audit

Open population_geometry_v133_bidirectional_measured.html offline. The initial selection is 16001 → 17537, reference, 4096 panels. Use the selector for all 27 configurations. Select a bridge in the second chart or an omitted width in the third. The last panel holds a fixed local experiment at 1024 panels. All sections except that experiment use the returned VM results or fit diagnostics derived from them.

### Two distinct halves

The first half concerns the return distance divided by the full geometric window width w. A forward return R+ extends beyond the exit, a backward return R− extends before the entry at the same drift. In the sampled domain, C is the refined positive width where the selected return equals ½. The second half concerns ρ = P/C, with P the width of the return maximum. A parabola proportional to w(C − w) places P exactly at C/2. A small departure can depend strongly on how the peak is estimated. The orientation refers to geometry at fixed drift. These scans do not test physical time reversal.

### What survives all settings

For each of three bridges, three coefficient models, three arc resolutions and two quadrature orders give 18 paired scans. They share inputs. Each scan samples both directions at 87 widths from 0.003 through 0.073. All 54 contain one downward crossing in one direction. The opposite return stays below ½ throughout the sampled grid. The normalized area sign and the sampled return give identical brackets. The 54 refined roots all lie in the corresponding v132 intervals. Extra zeros between samples cannot be excluded.

|Bridge|Active direction|C, full range over 18 scans|Largest sampled return occurs at w|Positive direct slopes at C/2|Positive fitted slopes at C/2|
|---|---|---|---|---|---|
|14977 → 16513|Backward|0.06515013 – 0.06530729|0.033 in all 18|50/54|107/108|
|14979 → 16515|Forward|0.04928348 – 0.05016792|0.025 in all 18|54/54|108/108|
|16001 → 17537|Backward|0.01642273 – 0.01655371|0.008 in 14, 0.0085 in 3, 0.009 in 1|20/54|83/92 valid|

O = (R+ − R−)/2 has a fixed sign on each bridge, respectively −, +, −. The higher return exceeds ½ by E + |O|, where E = (R+ + R− − 1)/2. This is an identity. The selection of the same direction throughout each bridge is empirical. E is negative in 4,692 of 4,698 pairs. All six positive E values are at w = 0.003 on 14977 in coefficient model back. The two orientations remain separated there. These six exceptions trigger three orientation flags.

### How far is P from C/2?

|Source|Reference C at 4096 panels, order 32|Primary fitted P|Primary ρ|Full VM sensitivity range for ρ|Cases flagged|
|---|---:|---:|---:|---:|---:|
|14977|0.0651511574|0.0326066257|0.50047654|0.49999616 – 0.50062085|3/9|
|14979|0.0501645164|0.0250957378|0.50026871|0.50022377 – 0.50045114|0/9|
|16001|0.0164249229|0.0083814074|0.51028595|0.49650905 – 0.51795158|9/9|

The ranges combine the smallest lower and largest upper envelope across models and grids. They describe sensitivity to tested choices. There is no statistical confidence level or rigorous error bound. A bisection bracket of at most 8e−9 only localizes the computed zero at one setting. Four 16001 configurations differ by more than 5e−6 in C across the two orders, up to 9.11e−6.

Only 14979 has all nine configurations above half with no flags. On 14977 all four negative direct slopes occur at the shortest stencil spacing 0.045C. Each of the two larger spacings yields 18/18 positive signs. On 16001 every scan contains two or three sampled local maxima. Sixteen of the 108 local fits fail the vertex checks, all nine peak spans exceed 5e−5, and the direct slopes disagree in sign. The three-way comparison remains withheld in every model. A shared exact ratio and a common positive correction are both unresolved.

### Which sample controls the fitted peak?

This post-hoc check keeps the original order 32 seed, radius, degree and crossing fixed. Each fit drops one sample inside the original band. The full cubic fit was reproduced using an independent polynomial least-squares implementation to within 3.2e−15 in P. All 432 single deletions yielded an interior maximum with negative curvature across the retained band. The full VM fit remains the primary estimate.

On 16001, the most influential width is 0.006 for reference and half_slope at all three grids, and 0.007 for back at all three grids. For reference at 4096 panels, omitting 0.006 moves ρ from 0.51028595 to 0.50102584 (rounded). At 1024 panels the same deletion moves ρ from 0.50723818 to 0.49748630. Seven of the nine 16001 deletion ranges straddle half. All 135 single deletions on 14977 and 144 on 14979 stay above half for this fixed cubic estimator. This check covers a narrower family of choices than the VM envelope and slope tests.

### A controlled local check

Selected after seeing the VM results, this small experiment uses 1024 panels and Gauss order 32. It changes only the absolute stopping threshold on the crest stationarity derivative in the inherited v123 refinement routine. It leaves the step cap, geometric guards, predictor, quadrature and area solver intact. The original source files are unmodified. The table shows signed changes in millionths.

|Diagnostic × 10⁶|VM 2e−13|Local 2e−13|Local 2e−14|Local 2e−15|
|---|---:|---:|---:|---:|
|16001 reference, R−(0.006) − R−(0.0055)|−0.2773|−0.3412|+0.7026|+0.6898|
|16001 back, R−(0.007) − R−(0.0065)|−0.2519|−0.2383|+0.4723|+0.4273|
|14977 back, E(0.003)|+0.5224|+1.0168|−0.4205|−1.2133|

The baseline signs recur locally. Tightening the stopping test by a factor of ten removes both sampled dips and reverses the exceptional even sign in these cases. A shared crest solver can transmit a systematic effect to several arc grids. Stability across those grids alone gives limited evidence about the small features. The probe does not establish a unique peak, the sign of the true shift or a converged replacement for ρ.

The local baseline differs numerically from the VM. Local Python was 3.12.16 and VM Python was 3.13.18. Other platform differences are possible. Even at identical settings the maximum absolute difference in backward return among the twelve checked widths is 9.51e−7 or less. Compare changes within the local columns. At the tightest requested threshold the worst observed stationarity residual was 1.28e−14. The solver can stop at its iteration cap, and the residual is checked again by the geometry routine. The 2e−15 setting describes a requested tolerance only. The 2e−14 pass already shows both effects and achieves a worst residual below 2e−14. The local probes have no role in the VM event counts or envelopes.

A next VM test could cross stationarity tolerance with a half-step shift of the width grid, record the achieved residual and stop reason for each crest, and repeat the direct midpoint-slope test without deleting any points. Prioritize 16001 near w = 0.006, 0.007 and C/2, plus the 14977 lower endpoint. Use 14979 as the stable control. Hold the arc grid and quadrature fixed within each comparison before repeating on other grids.

### Reproduce this review

The inner population_geometry_v133 directory contains all original VM files. Its inputs and preview directories are restored from the matching source bundle. The VM log matched the separately submitted log byte for byte. Original output and source manifests were checked. The preflight and synthetic tables are retained solely for provenance. Both returns match the v132 archive exactly on all 1,674 shared pairs.

Use the measured archive root as the working directory. Check the original hashes before regeneration. Use a copy when regenerating outputs. The saved probe CSV is sufficient for the lightweight review.

```bash
sha256sum --quiet -c SHA256SUMS
python3 -m pip install -r review_requirements.txt
python3 review_v133.py
node test_board.cjs population_geometry_v133_bidirectional_measured.html
```

The optional probe uses only the Python standard library and local model inputs. Running it replaces tolerance_probe.csv and can yield platform-dependent values. Refresh the board in the same copy. The written interpretation describes the archived run.

```bash
python3 tolerance_probe.py >probe.log
python3 review_v133.py >review.log
```

To repeat the full VM experiment, execute the original wrapper from a fresh working directory with a fresh copy of the input tree. This command reconstructs the original source bundle name. The wrapper writes into the current directory and refuses existing output names.

```bash
base="$PWD"
src="$(basename "$base" _measured_bundle)_bundle"
work="$(mktemp -d)"
mkdir "$work/$src"
(cd population_geometry_v133 && { echo SOURCE_SHA256.txt && cut -c67- SOURCE_SHA256.txt; } | tar -cf - -T -) | tar -xf - -C "$work/$src"
cd "$work"
(cd "$src" && sha256sum --quiet -c SOURCE_SHA256.txt)
PYTHON_BIN=python3.13 bash "$src/scripts/run_verified.sh" --self-test
PYTHON_BIN=python3.13 bash "$src/scripts/run_verified.sh"
```

The Node check exercises the selectors, playback, 2,349 sample positions and 432 omission buttons in a mock DOM. Representative chart SVGs were rendered separately. Full browser layout was not tested. See review_dictionary.json for new columns, review.log for fits, and population_geometry_v133/README.md for the original protocol.
