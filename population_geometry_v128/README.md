# Population Geometry v128
## Monotone Velocity-Plane Rotation, Signed Curvature Handover & Angular Transport Persistence Audit

### Launch

Run from a fresh Linux directory containing the ZIP. Use Python 3.10+ with its standard library, Bash, GNU core utilities, zip and unzip.

```bash
B=population_geometry_monotone_velocity_plane_rotation_signed_curvature_handover_angular_transport_persistence_v128_bundle
unzip "$B.zip"
PYTHON_BIN=python3.13 bash "$B/scripts/run_verified.sh"
```

Append --self-test for synthetic data in a separate directory. Four workers process measured cases. The launcher checks source hashes, protects existing outputs and logs each resolution. A failed numerical guard stops the run. Return the resulting *v128_sendback.zip and population_geometry_v128.log. Keep the original ZIP for the parent data. The compact sendback contains the scripts, outputs, report, dictionary, log and hashes.

### Question and prior evidence

In v127 the direction of the signed height slopes advanced on all 32,859 uniform pairs. In bridge 14979 the aperture and center second derivatives changed sign late. This run doubles the number of frame intervals, refines the detected zero locations, tests the angular sign independently from sampled heights and distinguishes fixed coordinates, clock changes and moving scales.

The root trajectories keep their endpoints. At common normalized arc s blend the CF and EF tangents with weights 1−f and f, then normalize to u. Track the positive maximum H+ and negative minimum H− of det(u, CF−EF) in s. Use W=H+−H−, Ch=(H++H−)/2 and G=s+−s−. The reference weight f ranges from −0.75 to 4. External weights continue the reference geometrically. Playback has no physical time calibration.

### Orientation and curvature

Set a=H+′, b=H−′, u₁=H+″ and u₂=H−″ with primes denoting f derivatives. The plotted vector is (−a,−b). Its angular numerator is D=a u₂−b u₁. Its angular derivative in radians per f is D/(a²+b²). Tables and plots multiply angular quantities by 180/π. The signed curvature of the plane curve (H+,H−) is D/(a²+b²)^(3/2). Component second derivatives depend on the clock and are distinct from this signed curvature.

For the signs observed in v127, b=0, a=b, a=0 and a=−b select the rays 0°, 45°, 90° and 135° in equal units. The ray spacing follows from these equations. Test the direction of travel between them. The original signed heights and their event definitions remain fixed when a display axis changes.

For a fixed positive vertical scale r and increasing clock dt/df=g=exp(k(f−1.625)), the transformed velocity components before the common minus sign are (a,rb)/g. Their t derivatives are (u₁−ka,r(u₂−kb))/g². Thus the angular rate in radians per t is

    r D / [g (a² + r² b²)].

Its sign is preserved algebraically for regular vectors. The code compares a direct calculation using both transformed derivatives with this formula. For a general constant invertible matrix A the numerator gains the factor det(A) before clock conversion. A reflection reverses orientation. The numerical tests use only diagonal positive scales r in {0.25, 0.5, 1, 2, 4} and k in {−0.5, 0, 0.5}. For any original observable F, the new second derivative is (F″−kF′)/g². The four clock-specific sign counts use original heights, independent of r. These counts repeat for each r.

For a time-varying display scale R=r exp(λ(f−1.625)), the angular rate gains a term and becomes

    R (D + λ a b) / [g (a² + R² b²)].

This action scales the velocity component directly. Differentiating a scaled height would be a different experiment. The summary records λ=−2 and +2 with r=1 and k=0. These are deliberate stress tests. An observed reversal under a moving scale does not establish a reversal of the original direction.

### Protocol and validation

- The v119 loader checks the v110 and v118 manifests. The measured v127 manifest checks path.csv, events.csv and run_report.json. design119.json supplies three bridges, three coefficient models and three Simpson grids of 1024, 2048 and 4096 panels. Earlier modules are imported numerical kernels. Use the v128 entry point.
- Use the v122 implicit ordered-root jets, Simpson arc inversion, v123 stationary refinement, v124 envelope derivatives and v127 local continuation checks. The fixed grid has 2,433 frames at 1/512 spacing, 65,691 uniform pairs over 27 scans. Recompute the 32,859 v127 pairs and require an absolute discrepancy below 1e−8 over 18 fields. At new samples predict positions by prior drift. Use the nearest uniform sample for subsequent off-grid evaluations.
- Require a signed bracket of radius 0.001 inside (0,1), expected height and curvature signs, absolute spatial second derivative above 1e−8, stationary residual below 1e−9 and blended speed above 1e−9. Minimize blended speed analytically over f at each spatial mesh node. Re-identify both extrema by full spatial scans every 1/8 in f with an arc tolerance of 1e−7. Inspect competing extrema. Narrow or transient branches may escape the checks.
- Require slope norm above 1e−12 and absolute adjacent principal rotation below 90°. Sum oriented atan2 increments for angle unwrapping. Check the derivative sign, increment sign, smallest vector norm, arc ordering and G′ separately. No finite grid excludes unresolved excursions.
- Independently estimate the slope pair and its derivative from signed heights using centered five-point stencils at steps 4/512, 2/512 and 1/512. Also differentiate the unwrapped angle. All methods share the branch solver. Small steps can amplify cancellation. A negative numerical rate requires inspection of the original path and step dependence.
- Refine original-frame sampled sign brackets by 32 bisections. Include the four v127 slope fields, four second derivatives, D and G′. Test direction at offsets of one eighth of a frame step or closer near the boundary. An endpoint gives unresolved direction. Tangencies and multiple changes within an interval may escape detection. Match a unique coarser event of the same field and direction within 0.01 in f. For second derivative zeros compare the derivative of the sampled slope with a second derivative from heights at three spacings. The offset is a local Newton correction and can be ill-conditioned near flat crossings. It is not an error bound.

### Files and controls

Open population_geometry_v128_rotation.html offline. Select a bridge and panel count, press Start and Play, and change Axis ratio, Clock k or Scale drift λ without losing the current sample. Original resets the three transformations. The upper direction and rate panels show the transformed velocity. The bottom two panels show the second derivatives of the original heights under the selected clock. Buttons give refined event weights and select the nearest sample. Read the displayed offset.

- summary.csv and path.csv give base signs, angle, signed curvature and gap diagnostics. checks.csv covers the three finite-difference tests. transport.csv compares fixed scales and clocks. events.csv and zeros.csv report the original-frame roots and their checks. guards.csv and mesh.csv cover stationarity, speed and branch tracking.
- csv_dictionary.json maps keys, units, columns, sources, filters and missing fields. Regenerate with scripts/report128.py. SCIENTIFIC_REPORT.md and run_report.json summarize the run. Grids and model variants are correlated.
- preview/population_geometry_v128_rotation_v127_preview.html uses only the three reference bridges at 4096 panels from v127. Its four buttons show the original v127 events. This preview contains no new v128 measurements.
- preview/preflight.csv checks only f=1.75 and 4 on the 64-panel reference cases. Names use the corresponding path, mesh and guard definitions. This is a local check only.
- preview/synthetic contains two analytic fixtures repeated at three panel labels. The forward fixture has H−″=0 at 2.5. The reversal fixture has determinant zeros at 1±√2.5. Each uses 305 samples. Empty mesh and guard tables are intentional. The optional Node checks cover callbacks and SVG coordinates with a mock DOM.

From the extracted root

```bash
python3 scripts/preflight128.py > /tmp/pg128_preflight.csv
python3 scripts/preview127.py
node scripts/test_board.cjs preview/population_geometry_v128_rotation_v127_preview.html
node scripts/test_board.cjs preview/synthetic/population_geometry_v128_rotation.html
```
