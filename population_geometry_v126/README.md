# Population Geometry v126
## Collective Aperture Minimum, Monotone Arc Contraction & Dual-Crest Breathing Geometry Audit

### Run on the VM

Use a fresh working directory on Linux with Python 3.10 or later, Bash, GNU core utilities, zip and unzip. Python requires only the standard library. Run from the directory containing the ZIP.

```bash
B=population_geometry_collective_aperture_minimum_monotone_arc_contraction_dual_crest_breathing_geometry_v126_bundle
unzip "$B.zip"
PYTHON_BIN=python3.13 bash "$B/scripts/run_verified.sh"
```

Append `--self-test` for the analytic control in a separate directory. The launcher checks source hashes, uses four workers for the measured run, logs completed resolutions and refuses to overwrite results. A failed guard stops the run. Send back the generated *v126_sendback.zip and population_geometry_v126.log. The sendback includes code, the report, a data dictionary and output checksums. Retain the source archive for the verified inputs.

### What changes at minimum aperture?

Compare the CF and EF root trajectories at equal normalized arclength s. Each has DE advanced and one partner delayed. Let u be the unit tangent of the blend with EF weight f. The signed normal height N is det(u, CF − EF). Continue the positive maximum and negative minimum of N in s, retaining the sign of each height. Write their locations as s+ and s− and their heights as H+ and H−. Primes denote derivatives with respect to f. External weights continue the reference geometry. They have no physical time interpretation.

- W = H+ − H− is the full aperture. G = s+ − s− is the gap in normalized arc coordinates. It is dimensionless and depends on the arc convention. The two midpoints Ch and Cs are the corresponding arithmetic means.
- W′ = 0 means equal height derivatives. Their common value equals Ch′. It can be nonzero. A positive W″ classifies a simple minimum. Test whether it falls strictly between the two v125 individual turns, and separately whether it lies in [0,1].
- Joint observation of W′ > 0 and G′ < 0 detects reopening during arc contraction. A decreasing G makes G a local parameter wherever G′ is nonzero. The turning curvature d²W/dG² = W″/(G′)² there measures sensitivity to the horizontal scale. This is a geometric reparameterization of the same observations.
- At each stationary signed extremum, s′ = −Nsf/Nss and H″ = Nff − Nsf²/Nss. Take the positive branch minus the negative branch for both terms. The motion contribution to W″ is nonnegative for this pair of simple extrema. The fixed contribution can have either sign. Check their sum and the signed motion_share, which may exceed one.

### Resolution and provenance

The v119 loader checks the v110 shape4 and v118 manifests. The v125 output manifest authenticates the two selected parent tables path.csv and events.csv by hash. Earlier numerical modules are included as imported kernels. Use the v126 launcher. Rebuild the ordered implicit roots and their jets up to third order with the v122 solver and Simpson arc inversion. Apply v123 stationary refinement and v124 derivative formulas. The input design retains its historical v119 name. The v126 frame grid is defined in the v126 entry point.

Three bridges (14977 → 16513, 14979 → 16515, 16001 → 17537), three coefficient models (reference, half_slope, back) and three panel counts (1024, 2048, 4096) yield 27 cases. Sweep f from −0.75 to 1.75 at 1/256 spacing. Expect 641 paired frames per case, 17,307 pairs overall and 17,334 signed v125 anchor replays. Use the nearest parent frame and linear drift prediction with a local bracket of radius 0.001. Require a unique rank-one parent, a signed derivative bracket, the expected signs of height and curvature, speed above 1e−9, absolute curvature above 1e−8 and stationarity error below 1e−9. Check each shared state against seven parent fields to absolute tolerance 1e−8.

This tracks a local continuation. New, competing extrema away from the predictor could escape detection. All-grid agreement supports numerical persistence over this interval only. The grids share the same underlying trajectories. The model variants are correlated.

### Reading the results

1. Inspect guards.csv for replay and tracking residuals. Use coverage.csv to test max G′ < 0, min G > 0, min W″ > 0, zero nondecreasing G steps, a single W′ bracket and positive reopening_while_contracting. Check individual cases in paired.csv, including the endpoints. Strict inequalities on a sampled grid do not prove global monotonicity or convexity.
2. turns.csv refines W′ sign brackets with up to 32 bisections. Inspect kind, between, inside, Ch1, Cs1, W1, plane_second and motion_share. The interior scan can miss unresolved tangencies or a pair of closely spaced zeros. A unique same-kind match on the next coarser grid within 0.01 in f supplies grid_delta.
3. height_fits.csv starts from sampled minima of W at least two frame steps inside the grid. Three successive five-point Newton steps halve the stencil spacing and stay within one original grid step of the seed. A unique final match within one step gives the signed height_gap. This cross-check uses only heights for the outer fit and shares the stationary-branch solver.
4. checks.csv recomputes derivatives on centered five-point stencils of size 2/256, 1/256 and 1/512 at refined events. Compare plane_fd with plane_second as well as the errors in G′ and W″. Small differences of heights can amplify rounding at fine steps. Empty fields denote unavailable comparisons or guarded divisions. Consult csv_dictionary.json for keys, columns, signs and units. Regenerate it with scripts/report126.py.
5. SCIENTIFIC_REPORT.md and run_report.json summarize the run. Open population_geometry_v126_breathing.html offline. Select a bridge, model and panel count, press Start and Play, or jump to Minimum. Each plot uses a separate scale. The playback includes refined events and advances by sample index. If several minima appear, the dashboard marks the lowest detected local minimum. Review all candidates in turns.csv.

### Controls and preview

The synthetic preview uses signed quadratic heights with individual turns at −0.44 and 0.91. The exact minimum is (0.0009 × 0.91 − 0.00048 × 0.44) / 0.00138. The known-value test checks the slope root, height-only estimate, ordering and contraction. The same 161 analytic samples repeat at three panel labels for interface testing. No grid convergence can be inferred from this fixture. The guard table is empty by design. Optional Node check with a mock DOM from the extracted root

```bash
node scripts/test_board.cjs preview/synthetic/population_geometry_v126_breathing.html
python3 scripts/preflight126.py > /tmp/pg126_preflight.csv
python3 scripts/parent_scan126.py > /tmp/pg126_baseline.csv
```

preview/preflight.csv gives a local check on the three reference bridges at only 64 panels and f = 0.5. Columns W, G, G1, W2 and center_height_slope are the aperture, gap, gap derivative, aperture curvature and Ch′. preview/v125_baseline.csv records the minimum sampled W and its f on the parent grid, the largest G′, smallest W″ and count of steps with ΔG ≥ 0. Both use the same dimensionless conventions. The parent comparison uses 321 paired frames per case. Full v126 measurements are generated on the VM.
