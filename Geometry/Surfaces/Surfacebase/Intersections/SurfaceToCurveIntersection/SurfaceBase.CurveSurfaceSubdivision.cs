using GeoNurbs.Geometry.Curves;
using GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections.SurfaceToCurveIntersection;
using GeoNurbs.Geometry.Vectors;
namespace GeoNurbs.Geometry.Surfaces;
public abstract partial class SurfaceBase
{
  /// <summary>Finds isolated curve/surface intersections by cached interval bounds and bounded numerical refinement.</summary>
  /// <param name="surface">Surface to intersect.</param>
  /// <param name="curve">Curve to intersect.</param>
  /// <param name="intersections">Verified point and parameter triples; U is the curve parameter, U1/V1 are surface parameters.</param>
  /// <param name="settings">Explicit refinement, duplicate filtering and bound-padding settings.</param>
  /// <param name="surfaceStartIndexU">First surface U sample index.</param>
  /// <param name="surfaceStartIndexV">First surface V sample index.</param>
  /// <param name="surfaceEndIndexU">Last surface U sample index.</param>
  /// <param name="surfaceEndIndexV">Last surface V sample index.</param>
  /// <param name="curveStartIndex">First curve sample index.</param>
  /// <param name="curveEndIndex">Last curve sample index.</param>
  /// <param name="points">Optional surface sample grid; otherwise surface.Points is used.</param>
  /// <returns>
  /// True when a verified result is found, including one already present in the output.
  /// </returns>
  public static bool FindSurfaceToCurveIntersectionBySubDivision(SurfaceBase surface, CurveBase curve,
      List<(Vector3D Point, double U, double U1, double V1)> intersections, CurveSurfaceIntersectionSettings settings,
      int surfaceStartIndexU, int surfaceStartIndexV, int surfaceEndIndexU, int surfaceEndIndexV,
      int curveStartIndex, int curveEndIndex, List<List<Vector3D>>? points = null)
  {
    ValidateCurveSurfaceSettings(settings);
    var sampleGrid = points ?? surface.Points;
    CreateCurveSurfaceParameterRegion(surface, curve, sampleGrid, surfaceStartIndexU, surfaceStartIndexV,
        surfaceEndIndexU, surfaceEndIndexV, curveStartIndex, curveEndIndex);
    var bounds = new CurveSurfaceSubdivisionBounds(surface, curve, sampleGrid, settings.BoundsPadding);
    // Bounds retain the original NURBS types. Only numerical evaluations use
    // proxies; exact parameter keys preserve all tolerances and search decisions.
    var evaluationSurface = new CachedSurfaceForCurveIntersectionRefinement(surface);
    var evaluationCurve = CurveBase.CacheIntersectionRefinementEvaluations(curve);
    return SearchCurveSurfaceCandidateRegions(evaluationSurface, evaluationCurve, intersections, settings, sampleGrid, bounds,
        surfaceStartIndexU, surfaceStartIndexV, surfaceEndIndexU, surfaceEndIndexV, curveStartIndex, curveEndIndex);
  }

  /// <summary>
  /// Visits every overlapping child region until both the surface patch and curve interval are sampled leaves.
  /// </summary>
  private static bool SearchCurveSurfaceCandidateRegions(SurfaceBase surface, CurveBase curve,
      List<(Vector3D Point, double U, double U1, double V1)> intersections, CurveSurfaceIntersectionSettings settings,
      List<List<Vector3D>> sampleGrid, CurveSurfaceSubdivisionBounds bounds,
      int startU, int startV, int endU, int endV, int curveStart, int curveEnd,
      IReadOnlyDictionary<double, CurveSurfaceParameters>? knownBoundaryCandidates = null)
  {
    if (startU >= endU || startV >= endV || curveStart >= curveEnd) return false;
    if (!bounds.SurfaceRegion(startU, startV, endU, endV).Overlaps(bounds.CurveInterval(curveStart, curveEnd))) return false;
    bool surfaceLeaf = endU - startU == 1 && endV - startV == 1;
    bool curveLeaf = curveEnd - curveStart == 1;
    if (surfaceLeaf && curveLeaf)
    {
      var region = CreateCurveSurfaceParameterRegion(surface, curve, sampleGrid, startU, startV, endU, endV, curveStart, curveEnd);
      var initial = region.Midpoint;
      bool reused = TryAddKnownBoundaryCandidate(surface, curve, intersections, region, initial.CurveParameter, knownBoundaryCandidates, settings);
      if (reused && bounds.ControlNetsAreCoplanar) return true; // Preserve the existing fixed-point projection shortcut.
      // For coplanar control nets, t is a free overlap parameter. Solve the
      // two UV unknowns instead of repeatedly attempting a rank-deficient 3x3 system.
      // A failed projection still uses the original general-purpose recovery below.
      if (!reused && bounds.ControlNetsAreCoplanar)
      {
        var projected = ProjectCurvePointOntoBoundedSurface(surface, curve, region, initial, settings);
        if (projected.Evaluation.GapSquared <= settings.TangencyPositionTolerance * settings.TangencyPositionTolerance
            && AddVerifiedCurveSurfaceResult(surface, curve, intersections, projected.Parameters, settings)) return true;
      }
      var initialEvaluation = EvaluateCurveSurfacePositionsAndFirstDerivatives(surface, curve, initial);
      bool found = reused || AddVerifiedCurveSurfaceResult(surface, curve, intersections,
          RefineCurveSurfaceIntersection(surface, curve, region, initial, settings, initialEvaluation), settings);
      // Quarter and three-quarter starts help separate two close roots in one
      // sampled interval. Only difficult nearly tangent regions pay this cost.
      if (initialEvaluation.HasUsableDerivatives && Math.Abs(initialEvaluation.TangentNormalDot) <= settings.NearTangencyDotTolerance)
        for (int quarterIndex = 1; quarterIndex <= 3; quarterIndex += 2)
        {
          var additionalStart = initial with { CurveParameter = region.Lower.CurveParameter + region.CurveWidth * quarterIndex / 4 };
          found |= TryAddKnownBoundaryCandidate(surface, curve, intersections, region, additionalStart.CurveParameter, knownBoundaryCandidates, settings) ||
              AddVerifiedCurveSurfaceResult(surface, curve, intersections,
              RefineCurveSurfaceIntersection(surface, curve, region, additionalStart, settings), settings);
        }
      return found;
    }
    var surfaceRegions = surfaceLeaf ? new[] { (SU: startU, SV: startV, EU: endU, EV: endV) } : Quadrants(startU, startV, endU, endV);
    int curveMiddle = (curveStart + curveEnd) / 2;
    var curveRegions = curveLeaf ? new[] { (Start: curveStart, End: curveEnd) }
        : new[] { (Start: curveStart, End: curveMiddle), (Start: curveMiddle, End: curveEnd) };
    bool intersectionFound = false;
    foreach (var patch in surfaceRegions)
      foreach (var interval in curveRegions)
        intersectionFound |= SearchCurveSurfaceCandidateRegions(surface, curve, intersections, settings, sampleGrid, bounds,
            patch.SU, patch.SV, patch.EU, patch.EV, interval.Start, interval.End, knownBoundaryCandidates);
    return intersectionFound;
  }

  /// <summary>
  /// Reuses only a verified SSI boundary guess whose target UVs belong to this leaf.
  /// Reevaluates its positional gap and retains the hit for normal overlap extraction.
  /// Other guesses and surface cells still run the original search.
  /// </summary>
  private static bool TryAddKnownBoundaryCandidate(SurfaceBase surface, CurveBase curve,
      List<(Vector3D Point, double U, double U1, double V1)> intersections, CurveSurfaceParameterRegion region,
      double parameter, IReadOnlyDictionary<double, CurveSurfaceParameters>? knownCandidates, CurveSurfaceIntersectionSettings settings)
  {
    return knownCandidates is not null && knownCandidates.TryGetValue(parameter, out var verified) &&
        verified.SurfaceU >= region.Lower.SurfaceU && verified.SurfaceU <= region.Upper.SurfaceU &&
        verified.SurfaceV >= region.Lower.SurfaceV && verified.SurfaceV <= region.Upper.SurfaceV &&
        AddVerifiedCurveSurfaceResult(surface, curve, intersections, verified, settings);
  }

  /// <summary>
  /// Independently verifies the returned gap and adds only spatially distinct results.
  /// </summary>
  /// <remarks>
  /// Different parameter triples at the same position are displayed once by this point-output API.
  /// </remarks>
  private static bool AddVerifiedCurveSurfaceResult(SurfaceBase surface, CurveBase curve,
      List<(Vector3D Point, double U, double U1, double V1)> intersections, CurveSurfaceParameters? result,
      CurveSurfaceIntersectionSettings settings)
  {
    if (result is not { } parameters) return false;
    var curvePoint = curve.Evaluate(parameters.CurveParameter);
    var surfacePoint = surface.Evaluate(parameters.SurfaceU, parameters.SurfaceV);
    double gapSquared = curvePoint.Subtract(surfacePoint).DistanceSquared();
    if (!double.IsFinite(gapSquared) || gapSquared > settings.PositionTolerance * settings.PositionTolerance) return false;
    var point = curvePoint.Add(surfacePoint).Multiply(.5);
    if (!intersections.Exists(existing => existing.Point.Subtract(point).DistanceSquared() <= settings.DuplicatePointTolerance * settings.DuplicatePointTolerance))
      intersections.Add((point, parameters.CurveParameter, parameters.SurfaceU, parameters.SurfaceV));
    return true;
  }

  /// <summary>
  /// Recognizes an exactly shared control-net plane for the fixed-curve-parameter projection shortcut.
  /// </summary>
  /// <remarks>
  /// Rational B-spline points are affine combinations of their Cartesian controls.
  /// Thus a shared control plane implies planar geometry wherever evaluation is defined.
  /// Require exact zero signed control distances; near-coplanar crossings retain the
  /// ordinary corrector. This test alone never establishes membership in the surface:
  /// every projected point must independently pass the positional tolerance.
  /// </remarks>
  private static bool HaveExactlyCoplanarNurbsControlNets(SurfaceBase surface, CurveBase curve)
  {
    if (surface is not NURBSSurfaceBase || curve is not GeoNurbs.Geometry.Curves.SplineCurves.NURBSCurveBase) return false;
    var controls = surface.ControlPoints.SelectMany(row => row).ToArray();
    if (controls.Length < 3 || curve.ControlPoints.Count < 2) return false;
    var origin = controls[0];
    var edge = Vector3D.Zero;
    foreach (var point in controls)
      if (point.Subtract(origin).DistanceSquared() > 0) { edge = point.Subtract(origin); break; }
    var normal = Vector3D.Zero;
    foreach (var point in controls)
    {
      normal = edge.CrossProduct(point.Subtract(origin));
      if (normal.DistanceSquared() > 0) break;
    }
    if (!(normal.Norm() > 0) || !double.IsFinite(normal.Norm())) return false;
    return controls.Concat(curve.ControlPoints).All(point => point.Subtract(origin).DotProduct(normal) == 0);
  }

  /// <summary>
  /// Per-solve cache of curve interval and surface region bounds; never retained across geometry edits.
  /// </summary>
  private sealed class CurveSurfaceSubdivisionBounds
  {
    public bool ControlNetsAreCoplanar { get; }
    private readonly CurveBase curve;
    private readonly List<List<Vector3D>> sampleGrid;
    private readonly double padding;
    private readonly SampleBounds[,]? surfaceCellControlBounds;
    private readonly Dictionary<(int Start, int End), SampleBounds> curveIntervals = new();
    private readonly Dictionary<(int StartU, int StartV, int EndU, int EndV), SampleBounds> surfaceRegions;

    /// <summary>
    /// Prepares supported positive-weight NURBS surface cell bounds without modifying the input surface.
    /// SSI may supply boxes for the same surface, sample grid and padding to reuse
    /// them across boundary searches, plus cached unions of those cells. Shared region
    /// entries are valid only for that unchanged target/grid/padding during this pass.
    /// Curve interval caches stay separate. Other callers omit these optional caches.
    /// </summary>
    public CurveSurfaceSubdivisionBounds(SurfaceBase surface, CurveBase curve, List<List<Vector3D>> sampleGrid, double padding,
        SampleBounds[,]? preparedSurfaceCellBounds = null,
        Dictionary<(int StartU, int StartV, int EndU, int EndV), SampleBounds>? preparedSurfaceRegions = null)
    {
      this.curve = curve; this.sampleGrid = sampleGrid; this.padding = padding;
      surfaceRegions = preparedSurfaceRegions ?? new();
      ControlNetsAreCoplanar = HaveExactlyCoplanarNurbsControlNets(surface, curve);
      if (preparedSurfaceCellBounds is not null)
      {
        if (preparedSurfaceCellBounds.GetLength(0) != sampleGrid.Count - 1 ||
            preparedSurfaceCellBounds.GetLength(1) != sampleGrid[0].Count - 1)
          throw new ArgumentException("Prepared surface bounds must match the sample grid.", nameof(preparedSurfaceCellBounds));
        surfaceCellControlBounds = preparedSurfaceCellBounds;
      }
      else if (surface is NURBSSurfaceBase nurbs && TryGetGridContactHull(nurbs, out _))
        surfaceCellControlBounds = BuildGridContactBounds(nurbs, padding, sampleGrid, curve: curve);
    }

    /// <summary>Returns cached restricted control or estimated bounds over a curve parameter interval.</summary>
    public SampleBounds CurveInterval(int start, int end)
    {
      if (curveIntervals.TryGetValue((start, end), out var bounds)) return bounds;
      var box = CurveBase.GetCurveIntervalBoundsForIntersection(curve,
          (double)start / (curve.Points.Count - 1), (double)end / (curve.Points.Count - 1), padding);
      bounds = new(box.Min, box.Max); curveIntervals.Add((start, end), bounds); return bounds;
    }

    /// <summary>Unions conservative NURBS cell boxes, or sampled positions for unsupported surfaces.</summary>
    public SampleBounds SurfaceRegion(int startU, int startV, int endU, int endV)
    {
      var key = (startU, startV, endU, endV);
      if (surfaceRegions.TryGetValue(key, out var bounds)) return bounds;
      var first = sampleGrid[startU][startV]; bounds = new(first, first);
      if (surfaceCellControlBounds is not null)
      {
        for (int row = startU; row < endU; row++)
          for (int column = startV; column < endV; column++)
            bounds = bounds.Include(surfaceCellControlBounds[row, column].Min).Include(surfaceCellControlBounds[row, column].Max);
      }
      else
      {
        for (int row = startU; row <= endU; row++)
          for (int column = startV; column <= endV; column++) 
            bounds = bounds.Include(sampleGrid[row][column]);
        var margin = new Vector3D(padding, padding, padding);
        bounds = new(bounds.Min.Subtract(margin), bounds.Max.Add(margin));
      }
      surfaceRegions.Add(key, bounds); return bounds;
    }
  }
}
