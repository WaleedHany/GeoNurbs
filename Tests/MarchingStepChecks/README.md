# Marching step control checks

The default controller starts at `InitialStep`, allows ordinary intersections to
grow toward `MaximumStep`, estimates bending from the preceding segment and its
tangents, and checks corrected midpoints except for eligible small segments as
described below. Step growth is limited to 30% after easy corrections. Failed corrections, excessive turning
and midpoint deviation cause a smaller retry. Near-tangency entry and UV boundary
limits remain active.

`ChordTolerance` (default 0.01 model units) controls the midpoint test;
`MaximumTangentTurn` (default 0.3 radians) limits tangent changes. A midpoint test
is a local safeguard, not a certified deviation bound over an arbitrary curve.
The controller also validates the actual closing chord and bases minimum loop
travel on the first accepted segment, allowing small loops to close on their
first lap.

For rollback or comparison, pass `UseCurvatureStepControl = false` in
`MarchingSettings`. This selects the previous step and closure logic. A commented
snapshot of the original `TraceMarch` is preserved in
`Geometry/Surfaces/SurfaceMarchingStepLegacy.cs`. Existing call arguments remain
valid; optional `marchingSettings` arguments allow the same settings to be used
with grid, adaptive and adaptive Bezier solves.

```powershell
dotnet run --project Tests/MarchingStepChecks -c Release -- --robustness
dotnet run --project Tests/MarchingStepChecks -c Release -- --compare
dotnet run --project Tests/MarchingStepChecks -c Release -- --full
```

For reproducible warmed native-code timing, build once and disable tiered JIT for
the benchmark process (not in the application configuration):

```powershell
$env:DOTNET_TieredCompilation = '0'
dotnet Tests/MarchingStepChecks/bin/Release/net8.0/MarchingStepChecks.dll --compare
dotnet Tests/MarchingStepChecks/bin/Release/net8.0/MarchingStepChecks.dll --full
```

The trace benchmark reports the median of nine batches of fifty runs after
warmup. It includes point counts, residuals, analytic/dense-sampled chord errors,
travel length, prediction attempts, correction failures, midpoint checks,
geometric rejections and Newton iterations. Both modes use the same settings;
the legacy mode does not enforce the newly introduced chord tolerance.

Full-solve timings alternate old/new order over seven batches of three runs of the same scene.
They include grid sampling (for the uniform approach), initial-point search,
duplicate checks, marching and NURBS fitting. Geometry construction and rendering
are excluded. Every run checks curve counts, terminations, positional residuals
and 201 samples per fitted NURBS against the known analytic surfaces. Results and
the local performance report are in `Results`.

Robustness cases cover small/large circles, first-lap closure, boundary arcs,
oversized initial steps, crossings, higher-order contact, coincident and
separated surfaces, invalid settings/parameters and explicit correction/point
limits. The separate `TangencyComparison` and `EditorChecks` projects exercise
parameterization invariance, fixed-grid recovery and editor workflows.

Expect different performance trade-offs: smooth ordinary traces use fewer
points; tangential traces already allowed growth, so added validation can cost
more. Tight/wavy traces may also be slower because the legacy path did not meet
the requested chord tolerance.

Midpoint evaluation reuse is checked with `--midpoint-reuse`. It counts one
normal/frame evaluation per surface for an already-correct contact midpoint,
exercises correction of an off-curve midpoint, and rejects reuse at changed UVs.
Point/frame/curvature data is local to the segment or correction; no persistent
geometry cache is introduced. Second derivatives are deferred until needed.

The default `MinimumStep` is now `1e-5`. Position and chord tolerances are
unchanged. Use `--minimum-step 1e-6 --output-dir <directory>` to hold the cutoff
constant when comparing evaluation-reuse timings. Results from this comparison
are in `Results/MidpointReuse`.

Small-step midpoint skipping is enabled by `MidpointCheckStepThreshold` (default
0.01 model units). Its effective cutoff is the smaller of this setting and
`ChordTolerance`. Both the projected step and actual endpoint chord must fit
within that cutoff, and endpoint tangent continuity must still pass. First
segments, retries, entry into near tangency, inconclusive initial classifications
and closing segments always retain midpoint validation. This shortcut is a
heuristic and does not certify the shape between the endpoints.

Set `MidpointCheckStepThreshold = 0` to restore checking every midpoint.
`SmallStepMidpointsSkipped` counts the shortcut separately from `MidpointChecks`.
Run `--small-step-checks` for targeted coverage, or compare `--midpoint-cutoff 0`
with `--midpoint-cutoff 0.01` using separate `--output-dir` directories. Results
are in `Results/SmallStepMidpoints`.

`--tangent-ring` is an exploratory curved-contact loop fixture. With full
midpoint validation it has a known continuation/closure point-limit issue;
it is separate from the passing closed-loop regression cases.
