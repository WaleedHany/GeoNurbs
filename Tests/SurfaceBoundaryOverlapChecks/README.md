# SSI boundary overlaps

## Shared surface-region boxes

Each SSI target-boundary pass always owns one dictionary of surface-region boxes, keyed by its
four grid indices. The four searches share this dictionary because their target,
sample grid, prepared cell boxes and padding are identical. Curve interval boxes
remain private to each query. The dictionary is discarded after the pass; a new
solve or edited geometry receives a fresh cache. Ordinary curve-surface calls
omit it and keep their previous per-query setup. No new classes or local functions
were added, and no bound, tolerance or search order changed.

There is no region-sharing setting. Tests preserve exact raw hits,
overlap controls/knots/weights, all revolution points and UVs, and existing branch,
tangency and loop cases. Separate tests check that region entries are retained,
curve caches are distinct, and fresh bounds reflect edited geometry.

Historical comparison before removing the switch: two warm-up rounds, nine alternating measured
solves per mode. Separate region caches averaged 567.14 ms (median 565.99 ms);
shared caches averaged 564.89 ms (median 568.46 ms). This is no meaningful total
speed change. Allocations fell slightly, 182.13 to 181.89 MiB. Both paths returned
two curves, zero contacts and identical 663 stored samples/UVs/termination states.
The 106 boundary, 100 curve-surface, 54 filtering and 40 endpoint-recovery checks
passed (300 total); desktop build: zero errors, 13 existing warnings.

An independent temporary timing probe found about 0.3 ms of region-box construction
with sharing versus 0.9 ms without (914 versus 1938 box builds). By comparison,
distance minimization took about 341-356 ms across 1814 calls in the three measured
shared solves, out of totals 567-581 ms. These fallback calls are included in
refinement and discovery times, not additional work to add to those totals. Probe
wrappers exist only under tmp/shared-region-bounds-performance, not production.

## Shared target evaluations

`MarchingSettings.ShareBoundarySurfaceEvaluations` defaults to true. The SSI
boundary pass creates one existing CachedSurfaceForCurveIntersectionRefinement
instance for its target surface. Known-candidate preparation and all four
boundary refinements use that same evaluator. The opposite boundary pass has
its own target evaluator. Both are local variables discarded after their pass;
later solves and edits cannot reuse their entries.

Only numerical evaluations are shared. Bounds, overlap extraction, returned
geometry and stored surface references still use the original objects. Curve
caches remain separate. The existing exact UV keys, 32768-entry limit per
quantity and full-cache fallback are unchanged. There is no UV rounding,
tolerance change, skipped candidate, sampling change or new class/local function.
Before each subsequent boundary query, quantities that reached the limit are
cleared while retaining their allocated dictionary storage. Smaller caches keep
their entries. This prevents an earlier query from leaving the cache permanently
full for all remaining boundaries. Saturation within a query still uses normal
evaluation without inserting more entries.
Set ShareBoundarySurfaceEvaluations=false to restore the previous separate
surface caches; endpoint recovery preserves that setting. The ordinary public
curve-surface path retains its existing per-query cache.

The counted-surface fixture runs four boundary queries against one target.
Positions and U/V first derivatives each fall from 20 underlying calls to 5;
raw hits and geometry results are unchanged. Tests also cover the cache limit,
normal evaluation after saturation, fresh values after an edit, shared preparation
entries and exact revolution sample/UV equivalence with sharing disabled.

The revolution comparison retained 50 boundary intervals and both interior
verification samples. Release, tiered compilation disabled, two warm-up rounds
and nine alternating measured rounds per mode, repeated with starting order
reversed. First medians were 1294.49 ms separate versus 1304.59 ms shared; repeat
medians were 1308.72 ms versus 1299.73 ms. Thus no consistent elapsed-time gain
was measured (differences under 1%). Median allocated memory fell from 203.26 to
182.14 MiB per solve, about 10.4%. Both returned two curves with identical 663
stored positions, UVs and termination metadata. All 286 relevant checks passed;
the desktop build had zero errors and 13 existing warnings. Raw measurements
and reproduction are in tmp/shared-boundary-evaluation-performance.

## SSI boundary sampling

SSI boundary discovery now temporarily uses 50 uniform intervals (51 points),
instead of the boundary curves' usual 100 intervals. The first/last parameters
remain exactly 0 and 1. Each boundary's original Points list is restored in a
finally block, including when its search throws. Controls, knots, weights and
the surface sampling grid are unchanged. Ordinary curve-surface calls retain
their own sampling. The existing one-third and two-thirds overlap checks still
run; no small-gap shortcut has been introduced.

The rollback is the single constant SsiBoundarySamplingIntervals in
SurfaceBase.Intersections.cs: set it from 50 back to 100. No new setting, class,
or local function was added.

Checks retain crossing and partial-overlap branches, exact rational boundary
geometry, disconnected interior loops, and the full revolution result. Added
fixtures put two shallow roots (.403 and .415) in the same 50-interval curve cell
and tangential contact at .407 between sample points. Both shallow branches and
the full tangential line are found. Original boundary sample list identities
are preserved. Disabling boundary reuse now returns nine duplicate curves and
two contacts in the revolution case at this density; the historical ten-curve
rollback count applies to 100 boundary intervals. The filtered result remains
two curves and zero contacts.

The same-process Release comparison (tiered compilation off, two warm-up rounds
and nine alternating measured rounds per variant) measured 2088.93 ms median
with 100 intervals and 1334.50 ms with 50, a 36.1% reduction. Median allocation
fell from 242.67 to 203.26 MiB (about 16.2%). All timing includes temporary
resampling, candidate preparation, discovery, overlap verification, marching
and fitting; initial surface construction and sampling are excluded.

Both variants returned the same two curve shapes: 201 parameter samples per
returned curve (402 total) matched within 1e-7. Stored marching/overlap samples
changed from 713 to 663 because the exact boundary trace uses 51 instead of
101 points; the other spatial branch's stored samples remain unchanged. Maximum
surface positional gap was 5.57881e-8. These measured fixtures do not guarantee
that coarser sampling will find every branch of arbitrary surfaces.

Reproduction and raw timings are in tmp/boundary-sampling-performance. The 92
boundary checks, 54 trace-filter checks and 40 endpoint-recovery checks passed.

## Reusing previously found boundary curves

`MarchingSettings.ReuseKnownBoundaryCandidates` enables reuse before SSI boundary
refinement. Set it to `false` to restore the previous search while retaining the
later duplicate filters. It also turns off when `ReuseBoundaryIntersectionCurves`
is false. The ordinary curve-surface API supplies no known-candidate table and
retains its original path.

`FindVerifiedBoundaryCandidatesOnKnownCurves` checks the existing leaf midpoint,
quarter and three-quarter parameter guesses against curves found by earlier
boundary searches. The checks are prepared once per parameter, avoiding repeated
inversion for every paired surface cell. A positive-weight NURBS control hull
rejects distant points. Matching points and tangents are projected to the target
surface from a nearby known trace UV, then checked against the owner surface and
the SSI direction classification.

`TryAddKnownBoundaryCandidate` replaces refinement only when a verified point's
target UV belongs to the current leaf. It reevaluates the positional gap and
retains the hit for normal overlap extraction. Other guesses and all sibling
regions are still visited. No whole interval is skipped based on a matching
point. First/last curve intervals, known-curve endpoints, target corners,
collapsed frames, crossings and uncertain tangencies keep ordinary refinement.
No new classes or local functions were added.

Additional tests exercise a crossing with the same local tangent, retained
parameters for overlap extraction, different target UV regions, untouched end
intervals and an uncovered arch with matching endpoints. The exact revolution
case is compared with early reuse disabled: both curves and all stored samples
match. Endpoint recovery preserves the rollback setting.

The isolated Release comparison used 40-by-40 grids, tiered compilation disabled,
two warm-up rounds and seven alternating measured rounds. Both paths kept the
later boundary and trace filters enabled. Median total solve time was 2834.44 ms
with early reuse off and 2510.88 ms on, an 11.4% reduction. Preparation of the
known-candidate table is included in this timer. Median allocated memory rose
from 227.26 to 242.67 MiB (about 6.8%). All solves returned two curves and zero
contacts, with maximum surface disagreement 5.5788e-8 units. Timings varied
substantially; these are local example measurements, not general speed guarantees.
A reversed-order repeat also improved (2929.79 to 2356.91 ms), but regression
checks overlapped part of that repeat, so the first comparison is the primary
timing result. Candidate preparation is outside each individual curve-surface
result's existing Timings, but inside the overall SSI solve timer.

Reproduce from the project root:

```powershell
$env:DOTNET_TieredCompilation='0'
dotnet run --project tmp/revolution-performance/Bench.csproj -c Release --no-restore -- --early-boundary
```

`MarchingSettings.ReuseBoundaryIntersectionCurves` defaults to `true`; set it to `false` to restore the previous boundary handling. Discovery checks candidates against already verified curves using cached point inversion. A candidate is skipped only inside a known curve, with one matching regular or tangential direction. Endpoints, surface corners, crossing directions, ambiguous classifications and collapsed parameter directions remain eligible for marching. No surface-type or U/V seam conditions are used.

Repeated boundary curves are checked with the existing overlap verifier over their full parameter interval. Partially covered curves are retained. After marching, a trace is omitted only if its accepted points and directions follow one known boundary curve in parameter order; any unique portion retains the trace. A represented single point is omitted only after marching has been attempted. Interior subdivision remains unchanged. No new classes or nested methods were added.

The supplied full-revolution example changes from ten curves and two redundant contact points to two curves and no contact points. The other spatial branch retains every original marching sample. Checks also retain a perpendicular branch crossing a known boundary, partially covered curves and disconnected interior loops. The spatial branch's existing seam endpoint gap (about 0.00815 units) is unchanged; this change does not alter closure behavior.

Run from the THREE.CAD.Editor project root:

```powershell
dotnet run --project Tests/SurfaceBoundaryOverlapChecks/SurfaceBoundaryOverlapChecks.csproj
```

The fixed-grid SSI boundary pass uses the existing curve-surface candidate search and overlap extraction. `FindBoundaryCurveSurfaceIntersections` retains the original parameter hits, so discovery is performed once per boundary. The ordinary curve-surface entry point is unchanged.

Before testing the four edges against a target, `FindSurfaceBoundariesIntersections` prepares that target's control-bound grid once. The existing bounds constructor accepts these read-only boxes; each edge still has separate curve bounds, region caches and evaluation caches. Thus SSI prepares two grids instead of eight. Grid dimensions are checked, the padding is unchanged, and nothing is cached across solves or geometry edits. Unsupported surfaces retain the existing estimated bounds.

`CreateBoundaryOverlapTrace` maps the boundary parameter into its owning surface's UVs and projects fixed curve points onto the other surface. Failed verification leaves the raw hits available for ordinary marching. `ContinueBoundaryOverlapFromEndpoints` continues outward using the known overlap as the accepted prefix. Closed overlaps need no endpoint continuation.

Known overlaps enter the existing coverage filter before other initial points. `DoesBoundaryOverlapCoverCandidate` checks the exact curve, both UV correspondences and every classified tangent line. Only completed overlap traces suppress new starts; failed continuation remains eligible for recovery. Unextended overlaps keep their exact NURBS, while extended traces use the existing intersection fit. `SurfaceIntersection.Curve` therefore accepts `NURBSCurveBase`.

The interior subdivision call remains in place even when boundary overlaps exist. Marching can now follow a stationary boundary coordinate; a domain-limited prediction that corrects back into the interior is allowed to continue. The existing minimum-step and correction limits still apply.

Checks cover reversed surface order, clipped and tangential overlaps, exact rational quarter-circle and closed-circle boundaries, uncovered boundary point starts, boundary-to-interior continuation, an interior closed loop, and a boundary overlap alongside a disconnected interior loop. Stored points are checked against both surfaces using their UVs.

Reuse checks compare all four boundaries with the ordinary curve-surface path on rectangular grids: raw parameter hits, isolated points, overlap ranges, controls, knots and weights must match exactly. They also verify that the shared boxes are not mutated and that mismatched grid dimensions are rejected.

Local before/after measurements used Release builds, 40-by-40 grids, two warm-up solves and seven measured solves, with tiered compilation disabled. Construction, sampling and border creation were outside the solve timer in both versions. A repeat ran the versions in reverse order; its median times were:

| Case | Before reuse | After reuse |
| --- | ---: | ---: |
| Straight boundary | 11.2 ms | 7.6 ms |
| Boundary inside a nonplanar surface | 34.2 ms | 27.0 ms |
| Rational quarter-circle boundary | 12.9 ms | 8.3 ms |
| Boundary plus interior loop | 88.1 ms | 78.7 ms |
| Interior loop only | 39.5 ms | 34.1 ms |

Instrumented copies counted eight grid builds before and two afterward. All five fixtures had identical serialized results, including UV points, tangents, termination statuses, curve controls, knots and weights. In the inside-surface fixture, measured per-solve allocations fell from 12,671,992 to 7,035,832 bytes. These are synthetic local measurements, not timing guarantees for other scenes. Only the bounds constructor and SSI boundary setup/search changed executable behavior; the normal curve-surface entry points and recursive candidate search remain unchanged.

## Local continuation coverage and rollback

`MarchingSettings.VerifyLocalTraceContinuation` is enabled by default. Set it to `false` to restore the previous endpoint UV-range rejection and chord-fraction behavior. The old unfiltered dispatcher is not needed for this rollback.

`TryConfirmIntersectionTraceSegment` still requires correction onto both surfaces, candidate UV agreement, positional agreement and tangent agreement. When the corrected UVs fall outside the endpoints' range, `TryConfirmLocalIntersectionContinuation` follows the local portion through the candidate's plane and reaches the expected end. It uses the existing correctors and forced midpoint/turn validation. The temporary points never enter the output curve. The resulting travelled-length fraction supplies trace ordering; ordinary successful matches refresh their chord fraction from the corrected point.

`MaximumLocalCoverageStepAttempts` defaults to 32 and counts accepted and rejected prediction/correction attempts per local check. Failed, reversed, crossing, inconclusive or exhausted local checks return uncovered, so the candidate remains eligible for marching. Endpoint recovery copies both settings, including the rollback value. No new classes or nested methods were added.

Diagnostics expose `LocalCoverageAttempts`, `LocalCoverageStepAttempts`, `LocalCoverageMatches` and `LocalCoverageTime`. Local time is already included in duplicate-check time.

The combined boundary-and-small-loop fixture now returns two results: the exact boundary and one closed loop. Disabling local continuation restores five results, including four copies of the loop. The interior-loop-only fixture is also returned once. Tests retain nearby distinct branches, both crossing directions, different UV sheets, unique failed portions and incomplete-trace retries. A curved tangency fixture whose corrected points classify ambiguously is deliberately left uncovered, preserving retries; some ambiguous cases can therefore still produce duplicates. This is numerical local verification, not a proof of global topology or a solution for coincident surface areas.

An initial local Release comparison used alternating enabled/disabled solves, 40-by-40 grids, two warm-up rounds and seven measured rounds. The combined fixture measured about 55.5 ms disabled and 55.7 ms enabled: no meaningful total speedup, despite removing three repeated loops. Interior discovery dominates that case. Every disabled-path point in the four measured fixtures remained represented by enabled results (491 points). In the combined adaptive example, fresh marches fell from five to two; three local checks used nine local steps and about 0.07 ms. These timings describe the measured fixtures only.
