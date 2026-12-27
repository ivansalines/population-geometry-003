# Population Geometry v124
## Moving-Crest Stationarity Law, Rotation–Height Turning Coincidence & Tangential Projection Degeneracy Audit

Use a fresh Linux directory, Python 3.10+, GNU core utilities, zip and unzip. Python uses only its standard library.

```bash
B=population_geometry_moving_crest_stationarity_law_rotation_height_turning_coincidence_tangential_projection_degeneracy_v124_bundle
unzip "$B.zip"
PYTHON_BIN=python3.13 bash "$B/scripts/run_verified.sh"
```

Append --self-test to run the synthetic control in a separate directory. Four VM workers log completed resolutions. Output paths are protected. Return the v124_sendback.zip and population_geometry_v124.log. Open population_geometry_v124/population_geometry_v124_stationarity.html offline. Keep the source archive for replay. The driver requires the surrounding bundle. Parent modules are numerical imports only.

## Provenance and scope

The source checksum file covers inputs, documentation and scripts. The v119 loader checks the v110 shape4 and v118 manifests. The v123 VM manifest checks components.csv and zeros.csv. design119.json supplies three bridges, three coefficient models and three Simpson grids. No new physical assumptions are fitted. EF weight f is a frame coordinate. Time t controls interpolation between endpoint masks with DE advanced and CF or EF delayed using quadratic timing laws. The v122 module isolates the ordered pair of implicit roots and differentiates through third order. Each path is evaluated at equal fractions s of its own Euclidean length by integrating speed and inverting a panelwise quadratic speed approximation.

At the 129 legacy weights, re-evaluate both extrema at the v123 positions and check height, omega, curvature, branch count and stationarity. Off-grid trials independently search derivative sign brackets on the s grid, require unique extrema and refine using safeguarded Newton steps. The methods share root and arc data. A small residual tests implementation consistency and does not by itself establish an exact continuum limit.

## Moving height law

Let A and B be the CF and EF paths, D=A−B, V=(1−f)A_s+f B_s, L=|V|, U=V/L. J is a positive quarter turn. Set N=det(U,D), P=dot(U,D), omega=det(U,U_s), alpha=det(U,U_f). Along a regular isolated extremum, H(f)=N(s*(f),f) is signed, including at a negative trough.

    N_s = det(U,D_s) − omega P
    alpha = −det(U,D_s)/L
    H' = N_f = −alpha P = omega P²/L
    s*' = −N_sf/N_ss
    H'' = N_ff − N_sf²/N_ss
    H'' at omega=0 = (omega_f + omega_s s*') P²/L

The first two H' expressions agree up to the stationarity residual times P/L. The fixed-arc and motion contributions to H'' are saved separately. At omega=0, compare Hff to zero_second. The derivative formulas use continuous differential geometry at numerical inverse times. The independent sampled-height stencil includes the effects of arc inversion error, localization and roundoff.

## Three localization routes

1. Scan signed extrema in f for zeros of omega, projection and direct N_f. Bisect sign brackets 32 times with crest relocation. A direct zero and omega zero can represent the same event. Do not count as separate physical changes.
2. Detect strict local turns in sampled H alone. Start a Newton estimate from each interior turn, with centered five-point derivatives at frame spacings 1/128, 1/256 and 1/512 (demo starts at 1/32). Limit estimates to one original interval around the seed. Compare all steps. The smallest step can suffer cancellation. Turns closer than two samples to a boundary may have no estimate.
3. At stationarity, omega=0 implies det(U,D_s)=0. Since det(V,D_s)=−det(A_s,B_s), the two path tangents must be parallel. Search the full normalized arc for sign changes of det(A_s,B_s) independent of any frame scan. For co-directed tangents let T be their common unit direction. Define ca=det(T,A_ss) and cb=det(T,B_ss). Provided ca differs from cb, the rotation-free blend is f=ca/(ca−cb). A prediction outside [0,1] is algebraic only. Within the interval verify stationarity and seek a unique crest match within 0.01 in s. A prediction alone cannot identify a global leader.

## Degeneracy

P=0 at a stationary point also forces parallel tangents. For co-directed tangents, U is then fixed at that s for every f. Thus N_s vanishes at this same s for every frame and its signed height is constant. Local uniqueness follows while N_ss is nonzero. A global branch switch or lost regularity can invalidate continuation. Check all aligned points for |P|≤1e−9 and monitor sampled |P|, |N_ss| and L. The synthetic common-normal control exercises this case using unit-speed circular jets with different curvatures at one stationary location. A 129-frame scan checks zero height derivatives, nonzero rotation and negative N_ss.

## Evidence and limits

- law.csv provides the signed derivatives and vector diagnostics for 6966 measured rows. bounds.csv gives the nearest sampled projection and guards by branch. These are sampled extrema, not rigorous bounds.
- differences.csv contains centered five-point checks on interior sampled heights. turns.csv gives local turning estimates from height alone. A blank comparison is not a zero.
- alignment.csv records tangent alignments, including algebraic external weights. events.csv stores frame roots and signed gaps from omega to the other routes. Legacy matching requires one prior omega center of the same sign within 0.01 in frame. Height matching requires one last-step estimate within one original frame interval.
- csv_dictionary.json specifies keys, missing data, units and conventions. scripts/report124.py regenerates it. The VM also emits a scientific report, run metadata, an offline board and output checksums.
- Finite scans may miss tangencies, near-degenerate points, multiple events inside a grid cell or higher-order contacts. Numerical agreement within a common discretization need not represent uncertainty in the physical model.

## Controls

The dashboard demo uses the v123 asymmetric sinusoidal fixture on 32, 64 and 128 panels. The two signed branches turn at the same frame but with opposite H'' signs. The inherited analytic tests check an implicit logarithmic root and a nonuniform circular path. The optional Node test uses a mock DOM and Plotly API. Pass the HTML path to scripts/test_board.js. scripts/preflight124.py generates preview/preflight.csv for reference coefficients only and 32 or 128 panels. It reports parallel tangents and their algebraic predictions without extending the frame domain. Its x, n, s and predicted_frame correspond to source, panels, arc and formal weight. tangent_dot is the dot product of the two arc velocities. No full v124 measurements are included.
