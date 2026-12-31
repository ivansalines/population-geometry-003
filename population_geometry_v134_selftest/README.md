# Population Geometry v134
## Stationarity-Tolerance Continuation, Spurious Crest Discrimination & Intrinsic Half-Width Shift Resolution Audit

Can the small backward dip on 16001 survive both tighter crest stationarity and a shift in the sampled widths? Does a positive displacement of the peak beyond half the crossing width survive these tests? The two decisions are separate. A third check tracks the even component at the smallest width on 14977. Bridge 14979 provides the control that passed the v133 shift test.

### Run on the VM

Use a fresh working directory on Linux with Bash, Python 3.10 or later, GNU core utilities, flock, zip and unzip. Python requires only its standard library. The commands below assume Python 3.13 on the VM. Leave the input bundle intact. Results and restart files go in the directory from which you run the wrapper.

```bash
B=population_geometry_stationarity_tolerance_continuation_spurious_crest_discrimination_intrinsic_half_width_shift_resolution_v134_bundle
unzip "$B.zip"
PYTHON_BIN=python3.13 bash "$B/scripts/run_verified.sh" --self-test
V134_WORKERS=4 PYTHON_BIN=python3.13 bash "$B/scripts/run_verified.sh"
```

The self-test is optional and has a different output name. After the main V134 VERIFIED message, return both files below.

- population_geometry_stationarity_tolerance_continuation_spurious_crest_discrimination_intrinsic_half_width_shift_resolution_v134_sendback.zip
- population_geometry_v134.log

The input bundle includes the full working input tree, source code, tests, preflight and previews. The sendback includes the executed scripts, log, report, data, HTML, schema and the source and output manifests. Keep this bundle to repeat the run. The wrapper verifies the source manifest before solving. To check a returned archive, extract it separately and run `sha256sum --quiet -c output_sha256.txt` inside population_geometry_v134.

### Workload and resumption

The full plan has 108 jobs, each covering two phases. This is roughly eight v133 scan sets before accounting for extra refinement effort at small tolerances. Four worker processes are the default. V134 START announces an individual job. V134 PROGRESS counts completed jobs. Long intervals without a new line are possible. There is no timer cutoff. Parallel execution is by job, never by individual crest.

After an interruption run the same main command from the same directory. The hidden .v134-cache tree contains JSON records and digests for completed jobs. Namespaces include the source manifest digest, protocol revision, Python version, system, architecture and libc. Each cached job is checked before reuse. An incomplete job is repeated. The wrapper keeps an earlier log in a hidden stage folder. Its lock prevents simultaneous main runs in one directory. Completed results are protected against overwrite. Use a fresh directory for an independent repetition. A self-test never populates the production cache.

### Evidence going in

The original v133 measured archive was verified against its SHA256SUMS. The matching v133 tables, review and solver are retained. Historical scripts in inputs document previous layouts. The current entry point is scripts/inspect_population_geometry_v134.py. It checks v133 identities and calls the inherited loader for v110 through v132. The complete comparison includes all three models (reference, half_slope, back) and all three grids (1024, 2048, 4096) for the bridges 14977 → 16513, 14979 → 16515 and 16001 → 17537. The back model is a coefficient choice. Either orientation is measured independently of that choice.

The v133 data recorded a single crossing in each of 54 paired scans. The 16001 backward branch had extra sampled maxima. A single deletion at 0.006 for reference and half_slope, or 0.007 for back, moved the primary peak estimate most. Six nonnegative even values were confined to 14977, model back, at 0.003. These observations informed the v134 design. They are historical evidence and receive no extra statistical weight.

Open preview/population_geometry_v134_stationarity_v133_preview.html offline. The fixed upper plot shows a small v134 local experiment at 1024 panels and order 32 on 16001 reference. The lower plots show the archived v133 scan. The full VM run creates a new board with all 216 v134 settings. Each main plot shows order 32. Both orders are present in the tables.

### Local preflight

The table shows 10⁶(R− − ½) at five widths on one local grid. The two off-grid samples are the half-step widths 0.00575 and 0.00625. The two meshes are interleaved here only for visualization.

|Requested threshold|0.00550|0.00575|0.00600|0.00625|0.00650|Missed / fresh crest solves|
|---|---:|---:|---:|---:|---:|---:|
|2e−13|17.15955|17.39647|16.81834|18.15514|18.45998|0 / 4450|
|2e−14|17.13264|17.46690|17.83521|18.15849|18.45451|0 / 4450|
|2e−15|17.17203|17.53279|17.84074|18.18383|18.41884|365 / 4450|

The signed step R−(0.006) − R−(0.0055) changes from −0.34121 to +0.70257 millionths between the first two rows. All four adjacent steps in the combined five-point trace are positive at 2e−14. Its largest stationary residual was 1.99602e−14. The last row contains 365 stalled solves. It cannot certify the requested accuracy. No peak or full crossing estimate is inferred from this preflight. The archived runs use different machines and may differ in the last digits or in tolerance-sensitive features. All matched comparisons are repeated on the VM.

### Geometry and numerical design

At each frame f the v128 anchors predict two signed stationary crests on matched CF and EF trajectories. The function N is their signed height along normalized arclength s. Each refinement uses the sign-bracketed Newton iteration inherited from v123. Its stop test is |∂N/∂s| < τ. The solver tries up to 44 evaluations. An unchanged next abscissa triggers stalled. Reaching the loop cap triggers limit. On failure it returns the best evaluated point and recomputes geometric guards there. The v133 final iteration could otherwise return a new coordinate paired with the previous derivative. The baseline uses the original successful path. The earlier failed-iteration convention is not reproduced. A target miss remains visible and invalidates that setting for the shift decision. Invalid geometric or area brackets and failed hard regularity checks stop the job.

The sequence of τ is 2e−13, 5e−14, 2e−14, 2e−15. The first is a v133 replay. The middle pair is the main comparison. The last probes attainable precision. Changing τ can affect both the endpoint solution and the subsequent integration. This test cannot by itself isolate those two error sources.

Using a and b for the two stationary height slopes, k and j for their derivatives and t = exp(λ(f − 1.625)), the angular rate in degrees per unit frame weight is

    ω = (180/π) t (a j − b k + λ a b) / (a² + t² b²).

The zero-rate drift Λ = k/a − j/b gives the equal-level window Λ(l) = Λ(l+w). Set r = l+w, m = (l+r)/2 and λ to the mean endpoint drift. For each sign σ, integrate ω(m + σwu,λ)/w² from −½ to ½+Rσ and solve for zero area. Gauss–Legendre orders 16 and 32 are used. The return is forward beyond r or backward before l at the same drift. The geometric frame variable is not physical time. The audit has no independent oscillator or feedback term. It cannot identify a vibrating manifold, a causal backreaction or time reversibility.

Each scan evaluates both directions on one width grid. Native uses 87 widths, from 0.003 to 0.019 by 0.0005 and 0.020 to 0.073 by 0.001. Shifted uses the 86 interval midpoints and the original endpoints, totaling 88. The endpoints are repeated controls. Interior measurements are recomputed. The plan totals 216 settings, 432 paired scans, 37,800 paired samples and 75,600 directional samples before refinements. Solves share inputs and are dependent.

### Predeclared discrimination

1. **Crossing.** Scan both signs of the normalized area at R=½ independently. Refine each sign bracket to width ≤ 8e−9. A numerical bracket size does not bound total error. Both quadrature orders must find a single crossing on the same side. Compare that root to the v133 native event bracket for the matching order. Extra events between samples cannot be excluded. Even and odd offsets are E = (R+ + R− − 1)/2 and O = (R+ − R−)/2. The larger excess over half is E + |O|.

2. **Dip.** For 16001 choose d = 0.006 for reference and half_slope, 0.007 for back. Require a negative native R−(d) − R−(d − 0.0005) under the baseline at both orders. Otherwise report baseline_not_repeated. In [d − 0.001, d + 0.0005] compare the minimum successive backward increment on each mesh under each middle target at each order. Four native samples and three shifted samples cover this band. All eight minima strictly positive gives removed, all eight strictly negative gives persistent, and other outcomes give mixed. A baseline or middle setting with a missed stationarity target gives unresolved. This is a sampled shape diagnostic. Persistent can include different local decreases in the same band. Removed is evidence of sensitivity to the stopping choice. Neither label proves a physical mechanism or a unique smooth maximum.

3. **Boundary.** Record E(0.003) for both orders and each setting. The two middle tolerances and both meshes determine the boundary sign. Positive E alone raises an orientation flag. A fixed sign of O and a strictly sub-half inactive return still allow the independent shift test to proceed. Endpoints in the two meshes are repeated evaluations of the same width.

4. **Half-width shift.** For each phase independently fit the selected peak P around its largest sample using degrees 3 and 4, three radii and both orders. Radii are 0.003, 0.004, 0.005 for seeds below 0.015 and 0.005, 0.007, 0.009 otherwise. Require an interior maximum, negative curvature at 41 points and coverage of C/2. The reference estimate uses order 32 and the middle-radius cubic. The envelope uses extreme usable peak positions and both crossing brackets. At C/2 compute direct five-point slopes and curvatures with spacings 0.045C, 0.075C, 0.105C. For the primary cubic repeat the fit after each single deletion with a fixed seed, radius and crossing. The original points remain in every primary estimate. The v131 predictions are diagnostic only.

5. **Decision.** Above and below require the entire fit envelope, all twelve fitted slopes, all six direct slopes and every valid single-deletion ratio to agree strictly with the sign of ρ − ½, where ρ = P/C. Contradictions give mixed. Unusable fits, missed tolerances and vetoes give unresolved. The v133 review flags are retained. Review thresholds include crossing spread above 5e−6, crossing residual above 1e−6, nonnegative crossing slope, active sampled peak count different from one, peak spread above 5e−5, order gap above 1e−6, area residual above 1e−6, endpoint error above 1e−4, failed sign probes or baseline replay gap above 1e−6. Extra vetoes include inconsistent area signs, nonnegative direct curvature and failed deletions. The pure E exception is described in step 3.

6. **Combined verdict.** Require the same selected side and compatible shifts across both middle tolerances and meshes. Any unresolved middle setting blocks a claim. A usable conflicting stress verdict downgrades a signed result to mixed. The stress check is reported separately when its threshold is missed. A bridge-level sign requires all nine model and arc combinations to agree. Empirical envelopes and shared samples provide sensitivity information without a statistical confidence level or a proof of exact universality. The display estimate in resolution.csv uses the native 2e−14 setting even when the verdict is unresolved.

### Outputs and checks

- Start with SCIENTIFIC_REPORT.md, bridges.csv, resolution.csv and summary.csv. continuation.csv contains adjacent differences in target order, independent of job scheduling.
- Consult features.csv, crests.csv, paired.csv, directions.csv, crossings.csv, vertices.csv, midpoint.csv and omissions.csv for local structure, events, slopes and influence.
- stops.csv counts target, stalled and limit exits by crest sign. guards.csv records branch diagnostics. evaluations.csv attributes counts to the first uncached evaluation that triggered a fresh solve. Reused geometry can contribute zero fresh calls. Inspect setting totals for certification. Neither the largest residual nor the count is a bound on the error in ρ.
- csv_dictionary.json gives each table key, fields and missing-value conventions. run_report.json records runtime and counts. Each result manifest covers the returned files, except the manifest itself.

The analytic self-test uses exact integrated polynomial controls, including reflected and scaled cases, a negative displacement and a null. It also checks solver stops and each dip label. The optional test_pipeline134.py uses temporary analytic stand-ins to test aggregation and cache corruption recovery. The small check_real134.py integration test exercises both orientations and quadrature orders on four actual widths without attempting a full event scan.

To regenerate locally, use a copy so the delivered hashes remain intact. preflight134.py writes under preview. report134.py rebuilds the preview and dictionary. The Node test uses a mock DOM. Representative chart SVGs were rendered separately. Browser layout has not been tested.

```bash
cd "$B"
python3 scripts/test_pipeline134.py
python3 scripts/check_real134.py
python3 scripts/preflight134.py
python3 scripts/report134.py
node scripts/test_board.cjs preview/*preview.html
```
