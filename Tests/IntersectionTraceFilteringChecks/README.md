# Surface intersection trace filtering

Run `dotnet run --project Tests/IntersectionTraceFilteringChecks -c Release`.

The checks exercise successful replacement of failed traces, retrying initial
points on failed traces, skipping points on completed traces, reversed and closed
duplicates, crossing branches, distinct UV locations, partially overlapping
failures, and the user's two 4 x 5 surface grids. The example is checked through
both fixed-grid and adaptive subdivision. Every old result's sampled extent
must remain covered by the retained results. Timings compare warmed, alternating
runs on the same geometry; they are local measurements, not general benchmarks.

## Rollback

The current dispatcher always uses coverage filtering. The two lookup
optimizations have independent rollback settings; to restore full segment
lookups for a solve, pass:

```csharp
var settings = new MarchingSettings
{
    UseTraceBoundsRejection = false,
    ReusePreviousTraceSegment = false
};
var result = SurfaceBase.FindSurfaceIntersections(first, second, settings);
```

The adaptive and adaptive Bezier APIs accept the same value through their
`marchingSettings` argument. No geometry, marching step or loop-closure changes
are needed for this rollback. Endpoint recovery preserves both settings.

## Lookup optimizations

`AdaptiveTraceInversion` stores the union of segment boxes and their expanded
boxes when the search is created. A query combines those bounds with its current
chord and distance padding. Outside points cannot pass any original segment box;
rounding is outward. Single-point traces keep their original direct check.

During `DoesIntersectionTraceCoverTrace`, the previous matched position supplies
the next lookup's hint. The search tries that segment and its two neighbours,
wrapping only for closed traces. It uses the original projection and surface
correction checks. Equally close, distinct local positions are ambiguous and use
the full search; shared segment endpoints are allowed. Failed local confirmation
or a result conflicting with traversal order or length also falls back. The first
point always uses the full search. Hints never persist across curve comparisons.

Tests compare forward, reverse and seam lookups against the full search, retain
large-jump fallback, exercise ambiguous local matches, compare different padding
values and run all four combinations of the rollback settings. Existing branch,
tangency, failed-trace and UV-sheet checks run with both optimizations enabled.
No new classes or nested methods were added.

Local Release measurements (tiered compilation disabled) compared both lookup
switches off against both on, retaining boundary-curve reuse in both cases. The
degree-two full-revolution example used 40-by-40 grids, two warm-up rounds and
seven alternating measured rounds. Median total solve times were 5288.79 ms off
and 5298.19 ms on: no meaningful overall improvement. Both returned two curves,
and every output sample matched within 1e-7. Per-solve allocations were about
227.25 MiB in both cases. Absolute times differed from earlier runs on this
machine; compare the paired runs, not separate sessions.

An isolated 1000-segment straight-trace comparison measured 36.583 ms with the
old lookup and 6.420 ms with both switches enabled. The box alone took 37.711 ms;
the previous-segment hint alone took 6.195 ms. An unrelated point lookup measured
29.039 microseconds before and 0.623 microseconds with both enabled. These
synthetic measurements isolate lookup work, include reflection overhead, and
used two warm-up rounds and seven measured batches per mode. They are not
whole-solve speedups. The reproduction is in `tmp/trace-lookup-performance`.

## Scope

Coverage checks confirm nearby samples on the actual surfaces, check all four
normalized UV parameters and tangent lines, and require consistent traversal
order. They allow reversed traversal and a different starting point on a closed
curve. Partial overlaps are retained; the filter does not trim or concatenate
curves. This is a tolerance-based test on marching samples, relying on the
existing segment validation. Failed traces remain eligible for retries.
