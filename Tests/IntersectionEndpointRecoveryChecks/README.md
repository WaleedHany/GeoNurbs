# Endpoint recovery for surface intersections

Run `dotnet run --project Tests/IntersectionEndpointRecoveryChecks -c Release`.

The recovery stage runs only when duplicate filtering is enabled and an initial
point is already covered by an incomplete regular or tangential trace. It keeps
the accepted prefix and continues outward from failed ends. Boundary and closed
ends are not extended. Crossing and inconclusive candidates still use fresh
marching so that a known branch cannot hide another branch.

The first endpoint attempt halves the initial step. The second uses a quarter
step and twice the Newton iteration limit. Distance, angle and chord acceptance
tolerances remain unchanged. Attempts are recorded per endpoint, tangent and
attempt number within the solve. No-progress attempts leave the trace unchanged.

Defaults allow 16 endpoint attempts per solve, 256 additional points per attempt
and 2 distinct fresh starts on a still-incomplete covered branch. Candidates
outside its coverage are not subject to that branch's fresh-start limit.
These are work budgets, not completeness guarantees. When exhausted, the trace
remains marked incomplete; further covered candidates are counted as deferred.
Increase the budgets when investigating a difficult case, or disable recovery.

## Rollback

Set `MarchingSettings.RecoverIncompleteIntersectionTraces` to `false` to use the
previous filtering-only workflow. Change its default in `MarchingSettings.cs`
for a global rollback, or pass a setting for a single solve:

```csharp
var settings = new MarchingSettings
{
    RecoverIncompleteIntersectionTraces = false
};
var result = SurfaceBase.FindSurfaceIntersections(first, second, settings);
```

Adaptive and Bezier adaptive methods accept the same `marchingSettings` argument.
Setting `FilterDuplicateIntersectionTraces = false` restores the original
dispatcher and bypasses both filtering and recovery.

The termination reasons for both ends are stored separately. The existing
overall termination is unchanged until continuation actually adds accepted
points. Ordinary marching, with no prefix, uses the same step and closure logic
as before. Recovery reuses that closure check with the full accepted path.
