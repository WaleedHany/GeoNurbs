using System.Diagnostics;
using GeoNurbs.Geometry.Curves;
using GeoNurbs.Geometry.Curves.SplineCurves;
using GeoNurbs.Geometry.Lines;
using GeoNurbs.Geometry.Vectors;
using Math = System.Math;
using GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections;
using GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections.Marching;
using GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections.SurfaceToCurveIntersection;

namespace GeoNurbs.Geometry.Surfaces;

public abstract partial class SurfaceBase
{
  // SSI-only boundary discovery sampling. Set back to 100 to restore the previous density.
  private const int SsiBoundarySamplingIntervals = 50;
  private static double GridMidpoint(List<List<Vector3D>> points, int start, int end, bool inU)
  {
    if (points is IntersectionGrid grid)
    {
      var axis = inU ? grid.U : grid.V;
      return (axis[start] + axis[end]) / 2;
    }
    return ((start + end) / 2.0) / ((inU ? points.Count : points[0].Count) - 1);
  }

  // Match PreciseIntersection's existing 1e-8 positional acceptance distance.
  private static readonly MarchingSettings GridIntersectionCorrectionSettings = new() { DistanceTolerance = 1e-8 };
  /// <summary>
  /// Searches the boundaries of both surfaces, searches their interiors using recursive subdivision,
  /// retains verified boundary overlaps, continues their endpoints, passes
  /// uncovered initial points to the shared tracing method and
  /// attempts full contact recovery when no trace completes. Otherwise retry only
  /// stalled cells away from existing traces and retain newly closed loops.
  /// </summary>
  /// <param name="surface1">First surface</param>
  /// <param name="surface2">Second surface</param>
  /// <param name="marchingSettings">Settings</param>
  /// <returns>A list of surface intersections</returns>
  public static List<SurfaceIntersection> FindSurfaceIntersections(SurfaceBase surface1, SurfaceBase surface2,
      MarchingSettings? marchingSettings = null)
  {
    if (marchingSettings is not null) ValidateMarchSettings(marchingSettings);
    var settings = marchingSettings ?? new MarchingSettings();
    var bounds = new SurfaceToCurveSubdivisionCashe();
    var boundaryOverlaps = new List<(MarchingCurvePoints Trace, NURBSCurveBase Curve, int ParameterIndex)>();
    var edges1 = new List<SurfaceIntersectionPoint>();
    var edges2 = new List<SurfaceIntersectionPoint>();
    FindSurfaceBoundariesIntersections(bounds, surface1, surface2, edges1, boundaryOverlaps, false, settings);
    FindSurfaceBoundariesIntersections(bounds, surface2, surface1, edges2, boundaryOverlaps, true, settings);
    var edges = edges1.ToList();
    foreach (var e in edges2)
      edges.Add(new SurfaceIntersectionPoint(e.U2, e.V2, e.U1, e.V1, e.Point));
    var intersections = edges.ToList();
    // This set belongs to this surface pair and this solve only. Contact recovery uses no set.
    var visitedCorrections = new HashSet<(double U1, double V1, double U2, double V2)>();
    FindIntersectionBySubDivision(bounds, surface1, surface2, intersections, 1.0e-6,
        0, 0, surface1.Points.Count - 1, surface1.Points[0].Count - 1,
        0, 0, surface2.Points.Count - 1, surface2.Points[0].Count - 1, 0, visitedCorrections);
    // Keep interior discovery: a closed loop need not meet any surface boundary.
    var traces = boundaryOverlaps.Count > 0
        ? TraceSurfaceIntersectionsWithCoverageFiltering(surface1, surface2, intersections, null, settings, boundaryOverlaps)
        : TraceSurfaceIntersectionsFromInitialPoints(surface1, surface2, intersections, marchingSettings: settings);
    if (!traces.Any(trace => CanSkipInitialPointsOnTrace(trace.Termination)) &&
        surface1 is NURBSSurfaceBase n1 && surface2 is NURBSSurfaceBase n2)
    {
      var initialContactPoints = FindFixedGridContactPoints(n1, n2, bounds.CellBounds);
      if (initialContactPoints.Count > 0)
        return TraceSurfaceIntersectionsFromInitialPoints(surface1, surface2, initialContactPoints, new(), marchingSettings);
    }
    else if (bounds.ShallowCells is { } cells && bounds.CellBounds.TryGetValue(surface1, out var firstCells) &&
        bounds.CellBounds.TryGetValue(surface2, out var secondCells))
    {
      // A completed branch suppresses full contact recovery. Retry only unresolved
      // cells that the existing traces do not visit, including across periodic seams.
      var recovered = new List<SurfaceIntersectionPoint>();
      foreach (var (u, v, r, t) in cells)
      {
        var first = firstCells[u, v];
        var second = secondCells[r, t];
        if (TraceVisitsBothCells(traces, first, second)) continue;
        var point = FindFixedGridRegularIntersectionPoint(surface1, surface2, u, v, r, t);
        if (point != null && !traces.Any(trace => trace.IsClosedLoop &&
            IsInitialPointOnIntersectionCurve(surface1, surface2, point, trace.Points)))
          recovered.Add(point);
      }
      if (recovered.Count > 0)
        foreach (var loop in TraceSurfaceIntersectionsFromInitialPoints(surface1, surface2, recovered, marchingSettings: settings))
          if (loop.IsClosedLoop && loop.Curve != null) traces.Add(loop);
    }
    return traces;
  }

  private static SampleBounds CellCornerBounds(List<List<Vector3D>> samples, int u, int v)
  {
    var p = samples[u][v];
    return new SampleBounds(p, p).Include(samples[u + 1][v]).Include(samples[u][v + 1]).Include(samples[u + 1][v + 1]);
  }

  /// <summary>Check trace segments in model space so a common seam with different UVs is recognized.</summary>
  private static bool TraceVisitsBothCells(List<SurfaceIntersection> traces, SampleBounds first, SampleBounds second)
  {
    var min = new Vector3D(Math.Max(first.Min.X, second.Min.X),
        Math.Max(first.Min.Y, second.Min.Y), Math.Max(first.Min.Z, second.Min.Z));
    var max = new Vector3D(Math.Min(first.Max.X, second.Max.X),
        Math.Min(first.Max.Y, second.Max.Y), Math.Min(first.Max.Z, second.Max.Z));
    foreach (var trace in traces)
    {
      if (!CanSkipInitialPointsOnTrace(trace.Termination) || trace.Points.Count == 0) continue;
      var previous = trace.Points[0].Point;
      foreach (var sample in trace.Points)
      {
        var p = sample.Point;
        if (Math.Max(previous.X, p.X) >= min.X && Math.Min(previous.X, p.X) <= max.X &&
            Math.Max(previous.Y, p.Y) >= min.Y && Math.Min(previous.Y, p.Y) <= max.Y &&
            Math.Max(previous.Z, p.Z) >= min.Z && Math.Min(previous.Z, p.Z) <= max.Z) return true;
        previous = p;
      }
    }
    return false;
  }

  /// <summary>
  /// 
  /// </summary>
  /// <param name="surface1"></param>
  /// <param name="surface2"></param>
  /// <param name="intersections"></param>
  /// <param name="diagnostics"></param>
  /// <param name="marchingSettings"></param>
  /// <returns></returns>
  private static List<SurfaceIntersection> TraceSurfaceIntersectionsFromInitialPoints(SurfaceBase surface1, SurfaceBase surface2,
    IEnumerable<SurfaceIntersectionPoint> intersections, AdaptiveIntersectionDiagnostics? diagnostics = null,
    MarchingSettings? marchingSettings = null)
  {
    var settings = marchingSettings ?? new MarchingSettings();
    return TraceSurfaceIntersectionsWithCoverageFiltering(surface1, surface2, intersections, diagnostics, settings);
  }

  private static bool CanSkipInitialPointsOnTrace(MarchingTermination? termination)
    => termination is MarchingTermination.Closed or MarchingTermination.Boundary or
    MarchingTermination.IsolatedContact;

  /// <summary>
  /// Check if a found intersection point already falls on a traced curve
  /// </summary>
  /// <param name="s1">First surface</param>
  /// <param name="s2">Second surface</param>
  /// <param name="initialIntersectionPoint">Found intersection point</param>
  /// <param name="points">Already traced curves</param>
  /// <returns></returns>
  private static bool IsInitialPointOnIntersectionCurve(SurfaceBase s1, SurfaceBase s2,
    SurfaceIntersectionPoint initialIntersectionPoint, List<MarchingPoint> points)
  {
    if (points.Count == 1) return initialIntersectionPoint.Point.Subtract(points[0].Point).Norm() <= 1e-6;
    for (int i = 1; i < points.Count; i++)
    {
      var a = points[i - 1].Point; var edge = points[i].Point.Subtract(a);
      double squaredLength = edge.DistanceSquared();
      double t = squaredLength == 0 ? 0 : Math.Clamp(initialIntersectionPoint.Point.Subtract(a).DotProduct(edge) / squaredLength, 0, 1);
      if (initialIntersectionPoint.Point.Subtract(a.Add(edge.Multiply(t))).Norm() > Math.Max(1e-6, Math.Sqrt(squaredLength) * .1)) continue;
      if (squaredLength == 0) return true;
      var first = points[i - 1]; var last = points[i];
      var q = new[] { first.U1+t*(last.U1-first.U1), first.V1+t*(last.V1-first.V1),
                first.U2+t*(last.U2-first.U2), first.V2+t*(last.V2-first.V2) };
      // Correct the candidate on the actual surfaces. A curved trace's
      // straight display chords are not accurate enough to identify duplicate initial intersection points.
      if (CorrectMarch(s1, s2, q, initialIntersectionPoint.Point, edge.Normalize(), 0,
          new MarchingSettings { DistanceTolerance = 1e-9 }, out _)
          && s1.Evaluate(q[0], q[1]).Subtract(initialIntersectionPoint.Point).Norm() <= 1e-6) return true;
    }
    return false;
  }

  private static (int SU, int SV, int EU, int EV)[] Quadrants(int su, int sv, int eu, int ev)
  {
    int mu = (int)Math.Floor((su + eu) / 2.0);
    int mv = (int)Math.Floor((sv + ev) / 2.0);
    return new[] { (su, sv, mu, mv), (su, mv, mu, ev), (mu, sv, eu, mv), (mu, mv, eu, ev) };
  }

  private static bool FindIntersectionBySubDivision(SurfaceToCurveSubdivisionCashe bounds, SurfaceBase surface1, SurfaceBase surface2,
      List<SurfaceIntersectionPoint> intersections, double tolerance,
      int surface1StartIndexU, int surface1StartIndexV, int surface1EndIndexU, int surface1EndIndexV,
      int surface2StartIndexU, int surface2StartIndexV, int surface2EndIndexU, int surface2EndIndexV, int i,
      HashSet<(double, double, double, double)>? visitedCorrections = null)
  {
    if (surface1StartIndexU >= surface1EndIndexU || surface1StartIndexV >= surface1EndIndexV ||
        surface2StartIndexU >= surface2EndIndexU || surface2StartIndexV >= surface2EndIndexV) return false;
    var bb1 = bounds.SurfacePatch(surface1.Points, surface1StartIndexU, surface1StartIndexV,
        surface1EndIndexU, surface1EndIndexV, surface1);
    var bb2 = bounds.SurfacePatch(surface2.Points, surface2StartIndexU, surface2StartIndexV,
        surface2EndIndexU, surface2EndIndexV, surface2);
    if (!bb1.Overlaps(bb2)) return false;
    // Both patches must reach a sample cell before seeking an initial intersection point. Stopping
    // when only one is small can hide several components in the other.
    bool leaf1 = surface1StartIndexU == surface1EndIndexU - 1 && surface1StartIndexV == surface1EndIndexV - 1;
    bool leaf2 = surface2StartIndexU == surface2EndIndexU - 1 && surface2StartIndexV == surface2EndIndexV - 1;
    if (leaf1 && leaf2)
    {
      foreach (var p in intersections)
        if (p.U1 >= GridU(surface1.Points, surface1StartIndexU)
            && p.U1 <= GridU(surface1.Points, surface1EndIndexU)
            && p.V1 >= GridV(surface1.Points, surface1StartIndexV)
            && p.V1 <= GridV(surface1.Points, surface1EndIndexV)
            && p.U2 >= GridU(surface2.Points, surface2StartIndexU)
            && p.U2 <= GridU(surface2.Points, surface2EndIndexU)
            && p.V2 >= GridV(surface2.Points, surface2StartIndexV)
            && p.V2 <= GridV(surface2.Points, surface2EndIndexV)) return true;
      var intersection = bounds.IsContactRecovery
        ? FindFixedGridContactPoint(surface1, surface2, surface1StartIndexU, surface1StartIndexV,
            surface2StartIndexU, surface2StartIndexV)
        : RefinePatchPair(surface1, surface1StartIndexU, surface1StartIndexV,
            surface1EndIndexU, surface1EndIndexV, surface2, surface2StartIndexU, surface2StartIndexV,
            surface2EndIndexU, surface2EndIndexV, visitedCorrections, bounds);
      if (intersection is null) return false;
      if (!intersections.Any(p => Math.Abs(p.U1 - intersection.U1) < tolerance
          && Math.Abs(p.V1 - intersection.V1) < tolerance && Math.Abs(p.U2 - intersection.U2) < tolerance
          && Math.Abs(p.V2 - intersection.V2) < tolerance)) intersections.Add(intersection);
      return true;
    }
    var quadrants1 = leaf1 ? new[] { (SU: surface1StartIndexU, SV: surface1StartIndexV, EU: surface1EndIndexU, EV: surface1EndIndexV) }
        : Quadrants(surface1StartIndexU, surface1StartIndexV, surface1EndIndexU, surface1EndIndexV);
    var quadrants2 = leaf2 ? new[] { (SU: surface2StartIndexU, SV: surface2StartIndexV, EU: surface2EndIndexU, EV: surface2EndIndexV) }
        : Quadrants(surface2StartIndexU, surface2StartIndexV, surface2EndIndexU, surface2EndIndexV);
    bool intersectionFound = false;
    // Visit every overlapping child patch pair, even after finding an intersection.
    // Another pair may contain a different intersection branch.
    foreach (var a in quadrants1)
      foreach (var b in quadrants2)
        intersectionFound |= FindIntersectionBySubDivision(bounds, surface1, surface2, intersections, tolerance,
        a.SU, a.SV, a.EU, a.EV, b.SU, b.SV, b.EU, b.EV, i + 1, visitedCorrections);
    return intersectionFound;
  }

  /// <summary>Refines a surface intersection estimate inside the existing parameter domain.</summary>
  /// <remarks>Shares position/normal evaluations when their UVs match. Boundary-clamped and other deferred
  /// normals use their existing one-sided domain clamp. At shallow regular crossings, a small gap alone
  /// does not locate the intersection: use the marching-plane corrector to verify a small spatial correction.
  /// Try the full tangent-plane correction first. If the squared gap does not decrease,
  /// halve the correction from the last accepted UVs, down to 1/1024 of the full step.
  /// Exact tangencies retain the existing contact-recovery path.</remarks>
  public static SurfaceIntersectionPoint? PreciseIntersection(SurfaceBase surface1,
      int surface1StartU, int surface1StartV, int surface1EndU, int surface1EndV,
      SurfaceBase surface2, int surface2StartU, int surface2StartV, int surface2EndU, int surface2EndV)
    => RefinePatchPair(surface1, surface1StartU, surface1StartV, surface1EndU, surface1EndV,
        surface2, surface2StartU, surface2StartV, surface2EndU, surface2EndV, null);

  private static SurfaceIntersectionPoint? RefinePatchPair(SurfaceBase surface1,
      int surface1StartU, int surface1StartV, int surface1EndU, int surface1EndV,
      SurfaceBase surface2, int surface2StartU, int surface2StartV, int surface2EndU, int surface2EndV,
      HashSet<(double, double, double, double)>? visitedCorrections, SurfaceToCurveSubdivisionCashe? bounds = null)
  {
    double u1 = GridMidpoint(surface1.Points, surface1StartU, surface1EndU, inU: true);
    double v1 = GridMidpoint(surface1.Points, surface1StartV, surface1EndV, inU: false);
    double u2 = GridMidpoint(surface2.Points, surface2StartU, surface2EndU, inU: true);
    double v2 = GridMidpoint(surface2.Points, surface2StartV, surface2EndV, inU: false);
    const double minimumScale = 1.0 / 1024;
    double previousDistance = double.PositiveInfinity;
    double scale = 1;
    (double U1, double V1, double U2, double V2) origin = default, correction = default;
    for (int iteration = 0; iteration < 100; iteration++)
    {
      // Preserve position-only work at boundaries and for implementations whose normal override must run separately.
      bool reuseFirstFrame = surface1 is NURBSSurfaceBase &&
          BitConverter.DoubleToInt64Bits(u1) == BitConverter.DoubleToInt64Bits(Math.Min(Math.Max(u1, surface1.MinDomain), surface1.MaxDomain)) &&
          BitConverter.DoubleToInt64Bits(v1) == BitConverter.DoubleToInt64Bits(Math.Min(Math.Max(v1, surface1.MinDomain), surface1.MaxDomain));
      bool reuseSecondFrame = surface2 is NURBSSurfaceBase &&
          BitConverter.DoubleToInt64Bits(u2) == BitConverter.DoubleToInt64Bits(Math.Min(Math.Max(u2, surface2.MinDomain), surface2.MaxDomain)) &&
          BitConverter.DoubleToInt64Bits(v2) == BitConverter.DoubleToInt64Bits(Math.Min(Math.Max(v2, surface2.MinDomain), surface2.MaxDomain));
      // Retain only the small frame needed below, not two full second-order result structs.
      (Vector3D Normal, Vector3D TangentU, Vector3D TangentV)? firstFrame = null, secondFrame = null;
      Vector3D point1, point2;
      if (reuseFirstFrame)
      {
        var sample = ((NURBSSurfaceBase)surface1).EvaluateSpline(u1, v1, (int)SurfaceDerivativeOrder.First);
        point1 = sample.Point;
        firstFrame = (sample.Normal, sample.TangentU, sample.TangentV);
      }
      else point1 = surface1.Evaluate(u1, v1);
      if (reuseSecondFrame)
      {
        var sample = ((NURBSSurfaceBase)surface2).EvaluateSpline(u2, v2, (int)SurfaceDerivativeOrder.First);
        point2 = sample.Point;
        secondFrame = (sample.Normal, sample.TangentU, sample.TangentV);
      }
      else point2 = surface2.Evaluate(u2, v2);
      // Evaluate a trial once. If accepted, its points and frames are already available below.
      double distance = point1.Subtract(point2).DistanceSquared();
      if (!double.IsFinite(distance) || distance >= previousDistance)
      {
        if (iteration == 0 || scale <= minimumScale) break;
        scale *= .5;
        u1 = Math.Clamp(origin.U1 + scale * correction.U1, 0, 1);
        v1 = Math.Clamp(origin.V1 + scale * correction.V1, 0, 1);
        u2 = Math.Clamp(origin.U2 + scale * correction.U2, 0, 1);
        v2 = Math.Clamp(origin.V2 + scale * correction.V2, 0, 1);
        continue;
      }
      // Neighboring cells can converge to exactly the same first trial, even outside the
      // original patch. After acceptance the remaining solve depends only on these four UVs.
      // Never merge close UVs or skip a trial that still needs backtracking.
      if (iteration == 1 && visitedCorrections is not null && !visitedCorrections.Add((u1, v1, u2, v2)))
        return null;
      // Marching accepts only initial intersection points within 1e-7 model units. The legacy
      // 1e-6 initial intersection point tolerance produced results that marching then rejected.
      if (distance == 0) return new SurfaceIntersectionPoint(u1, v1, u2, v2, point1);

      // A shared frame has N=Su cross Sv. A deferred frame preserves CalculateNormal's boundary clamp.
      var n1 = firstFrame ?? surface1.CalculateNormal(u1, v1);
      var n2 = secondFrame ?? surface2.CalculateNormal(u2, v2);
      // A singular parameter location cannot define a tangent plane. Reject
      // this candidate and let subdivision continue with the other patch pairs.
      double normalLength1 = n1.Normal.Norm(), normalLength2 = n2.Normal.Norm();
      if (!(normalLength1 > 0) || !double.IsFinite(normalLength1) ||
          !(normalLength2 > 0) || !double.IsFinite(normalLength2)) return null;
      var unitNormal1 = n1.Normal.Normalize();
      var unitNormal2 = n2.Normal.Normalize();
      var cross = unitNormal1.CrossProduct(unitNormal2);
      double sine = cross.Norm();
      if (distance <= 1.0e-16 && sine > GridIntersectionCorrectionSettings.ExactTangencyThreshold &&
          sine < GridIntersectionCorrectionSettings.NearTangencyThreshold)
      {
        // Solve S1-S2=0 on the plane t.(S1-origin)=0, with t along n1 cross n2.
        // For a shallow crossing, gap/sin(angle) can be large even when the gap is tiny.
        // CorrectMarch checks the model-space Newton correction before accepting this point.
        var parameters = new[] { u1, v1, u2, v2 };
        if (CorrectMarchOnConstraintPlane(surface1, surface2, parameters, point1, cross.Normalize(), 0,
            GridIntersectionCorrectionSettings, out _, true))
          return new(parameters[0], parameters[1], parameters[2], parameters[3],
              surface1.Evaluate(parameters[0], parameters[1]));
        break; // Other patch pairs and the existing contact-recovery pass remain available.
      }
      if (distance <= 1.0e-16) return new SurfaceIntersectionPoint(u1, v1, u2, v2, point1);
      double dot = Math.Abs(unitNormal1.DotProduct(unitNormal2));
      if (Math.Abs(dot - 1) < 1.0e-4)
      {
        // A shallow loop may stall before the position test passes. Save only a
        // local candidate. Never queue a correction that jumped into another cell.
        if (bounds is null || bounds.CellBounds.Count == 0) break;
        if (iteration == 0)
        {
          // At a loop centre the normals can already be parallel. Skip planar cells
          // cheaply. Retry only when a surface bends away from its tangent plane
          // and the control boxes overlap despite the sampled corners being apart.
          var a = surface1.Points[surface1StartU][surface1StartV];
          var b = surface2.Points[surface2StartU][surface2StartV];
          double tolerance = GridIntersectionCorrectionSettings.DistanceTolerance;
          if (Math.Abs((a - point1).DotProduct(unitNormal1)) <= tolerance &&
              Math.Abs((b - point2).DotProduct(unitNormal2)) <= tolerance) break;
          if (CellCornerBounds(surface1.Points, surface1StartU, surface1StartV)
              .Overlaps(CellCornerBounds(surface2.Points, surface2StartU, surface2StartV))) break;
        }
        else if (u1 < GridU(surface1.Points, surface1StartU) || u1 > GridU(surface1.Points, surface1EndU) ||
            v1 < GridV(surface1.Points, surface1StartV) || v1 > GridV(surface1.Points, surface1EndV) ||
            u2 < GridU(surface2.Points, surface2StartU) || u2 > GridU(surface2.Points, surface2EndU) ||
            v2 < GridV(surface2.Points, surface2StartV) || v2 > GridV(surface2.Points, surface2EndV)) break;
        (bounds.ShallowCells ??= new()).Add((surface1StartU, surface1StartV, surface2StartU, surface2StartV));
        break;
      }

      var target = PlaneEquation.CalculateTangentPlanesIntersectionTarget(point1, unitNormal1, point2, unitNormal2);
      if (target is null) return null;
      var p = target.Value;
      // Source orders by signed determinant here, unlike Marching's absolute determinant.
      if (CalculateSurfacesParametersDelta(n1.TangentU, n1.TangentV, p.Subtract(point1), false) is not { } first ||
          CalculateSurfacesParametersDelta(n2.TangentU, n2.TangentV, p.Subtract(point2), false) is not { } second) return null;
      origin = (u1, v1, u2, v2);
      correction = (first.DeltaU, first.DeltaV, second.DeltaU, second.DeltaV);
      scale = 1;
      u1 = Math.Clamp(u1 + first.DeltaU, 0, 1);
      v1 = Math.Clamp(v1 + first.DeltaV, 0, 1);
      u2 = Math.Clamp(u2 + second.DeltaU, 0, 1);
      v2 = Math.Clamp(v2 + second.DeltaV, 0, 1);
      previousDistance = distance;
    }
    return null;
  }

  /// <summary>
  /// Converts a tangent-plane displacement to UV corrections using the selected two coordinate equations.
  /// </summary>
  /// <param name="tu">Surface derivative Su at the current (u,v).</param>
  /// <param name="tv">Surface derivative Sv at the current (u,v).</param>
  /// <param name="displacement">Target point minus the current surface point.</param>
  /// <param name="absoluteDeterminant">True selects the largest |D|; false selects the largest signed D, matching the current caller.</param>
  /// <returns>The two UV corrections, or null when none of the coordinate pairs passes the determinant threshold.</returns>
  /// <remarks>
  /// Linearize the surface: 
  /// S(u + deltaU, v + deltaV) approximately equals S(u,v) + Su * deltaU + Sv * deltaV.
  /// Thus we solve Su * deltaU + Sv * deltaV = displacement using two of the three coordinate equations.
  /// For the selected coordinate pair (i,j):
  ///   Su_1 * deltaU + Sv_1 * deltaV = ri,  
  ///   Su_2 * deltaU + Sv_2 * deltaV = rj,
  /// set: a = Su_1, b = Sv_1, c = Su_2, d = Sv_2 and r=displacement.
  /// then, determinant is D = a * d - b * c and its inverse is (1/D)*[[d,-b],[-c,a]].
  /// Therefore deltaU=(d * ri - b * rj)/D and deltaV=(a * rj - c * ri)/D.
  ///
  /// Implementation: calculate D for XY, XZ and YZ; accept only |D| greater than 1e-10.
  /// Compare the signed or absolute determinants directly. Strict comparisons preserve XY/XZ/YZ tie order.
  /// Use f=1/D and accumulate ri*(f*d) + rj*(-f*b), and ri*(-f*c) + rj*(f*a), from zero.
  /// This keeps the previous inverse-then-multiply arithmetic order while removing temporary equation objects,
  /// LINQ sorting and inverse matrices. The value tuple avoids allocating three arrays per correction.
  /// The caller applies step damping and clamps the updated UV parameters to the surface domain.
  /// </remarks>
  private static (double DeltaU, double DeltaV)? CalculateSurfacesParametersDelta(Vector3D tu, Vector3D tv, Vector3D displacement, bool absoluteDeterminant)
  {
    const double determinantTolerance = 1.0e-10;
    double determinantXy = tu.X * tv.Y - tv.X * tu.Y;
    double determinantXz = tu.X * tv.Z - tv.X * tu.Z;
    double determinantYz = tu.Y * tv.Z - tv.Y * tu.Z;
    // Select the first valid pair in XY/XZ/YZ order; replace it only for a strictly larger score.
    int selectedPlane = -1;
    double determinant = 0, 
      selectedOrder = 0;
    if (Math.Abs(determinantXy) > determinantTolerance)
    {
      selectedPlane = 0; 
      determinant = determinantXy;
      selectedOrder = absoluteDeterminant ? Math.Abs(determinantXy) : determinantXy;
    }
    double orderXz = absoluteDeterminant ? Math.Abs(determinantXz) : determinantXz;
    if (Math.Abs(determinantXz) > determinantTolerance && (selectedPlane < 0 || orderXz > selectedOrder))
    {
      selectedPlane = 1; 
      determinant = determinantXz; 
      selectedOrder = orderXz;
    }
    double orderYz = absoluteDeterminant ? Math.Abs(determinantYz) : determinantYz;
    if (Math.Abs(determinantYz) > determinantTolerance && (selectedPlane < 0 || orderYz > selectedOrder))
    {
      selectedPlane = 2; 
      determinant = determinantYz;
    }
    if (selectedPlane < 0) return null;

    double a, b, c, d, firstDisplacement, secondDisplacement;
    if (selectedPlane == 0)
    {
      a = tu.X; 
      b = tv.X; 
      c = tu.Y; 
      d = tv.Y;
      firstDisplacement = displacement.X; 
      secondDisplacement = displacement.Y;
    }
    else if (selectedPlane == 1)
    {
      a = tu.X; 
      b = tv.X; 
      c = tu.Z; 
      d = tv.Z;
      firstDisplacement = displacement.X; 
      secondDisplacement = displacement.Z;
    }
    else
    {
      a = tu.Y; 
      b = tv.Y; 
      c = tu.Z; 
      d = tv.Z;
      firstDisplacement = displacement.Y; 
      secondDisplacement = displacement.Z;
    }
    // [deltaU,deltaV]^T = (1/D)*[[d,-b],[-c,a]]*[ri,rj]^T.
    // Preserve the original inverse coefficients and zero-initialized multiply/add order.
    double inverseDeterminant = 1.0 / determinant;
    double deltaU = 0, 
      deltaV = 0;
    deltaU += firstDisplacement * (inverseDeterminant * d);
    deltaU += secondDisplacement * (-inverseDeterminant * b);
    deltaV += firstDisplacement * (-inverseDeterminant * c);
    deltaV += secondDisplacement * (inverseDeterminant * a);
    return (deltaU, deltaV);
  }

  public static void FindSurfaceBoundariesIntersections(SurfaceBase surface1, SurfaceBase surface2,
      List<SurfaceIntersectionPoint> intersections)
      => FindSurfaceBoundariesIntersections(new SurfaceToCurveSubdivisionCashe(), surface1, surface2, intersections);
  
  /// <summary>
  /// Finds boundary points and, for SSI, verified overlap curves on the other surface.
  /// Uncovered hits keep both UV pairs. Known curves suppress only verified single-direction interior points.
  /// Full overlap verification avoids adding repeated boundary curves. Overlaps enter tracing before uncovered points;
  /// their endpoints may continue into the surfaces. Interior search remains separate.
  /// SSI prepares the target surface's cell bounds once for its four boundary tests.
  /// The boxes are local to this call and use the same grid and padding as a normal search.
  /// </summary>
  /// <param name="bounds">Cashed bounding boxes of a curve and surface</param>
  /// <param name="surface1">First surface</param>
  /// <param name="surface2">Second surface</param>
  /// <param name="intersections">Intersection results</param>
  /// <param name="boundaryOverlaps">Optional SSI traces and exact curves; ParameterIndex identifies the source boundary's varying UV coordinate.</param>
  /// <param name="reverseSurfaces">Store overlap UVs in the original SSI surface order when searching the second surface's edges.</param>
  /// <param name="settings">Marching tolerances for overlap UV verification.</param>
  private static void FindSurfaceBoundariesIntersections(SurfaceToCurveSubdivisionCashe bounds, SurfaceBase surface1,
      SurfaceBase surface2, List<SurfaceIntersectionPoint> intersections,
      List<(MarchingCurvePoints Trace, NURBSCurveBase Curve, int ParameterIndex)>? boundaryOverlaps = null,
      bool reverseSurfaces = false, MarchingSettings? settings = null)
  {
    surface1.GetBorderCurves();
    var curves = new[] { surface1.StartEdgeCurveU!, surface1.EndEdgeCurveU!, surface1.StartEdgeCurveV!, surface1.EndEdgeCurveV! };
    var curveSearches = new Dictionary<NURBSCurveBase, CurveBase>();
    // Build each supported surface's Bezier boxes once for boundary searches,
    // interior subdivision and any contact recovery in this solve.
    SampleBounds[,]? surfaceCellBounds = null;
    if (boundaryOverlaps is not null && surface2 is NURBSSurfaceBase nurbs && TryGetGridContactHull(nurbs, out _) &&
        !bounds.CellBounds.TryGetValue(surface2, out surfaceCellBounds))
    {
      surfaceCellBounds = BuildGridContactBounds(nurbs, DefaultCurveSurfaceSettings.BoundsPadding, surface2.Points, other: surface1);
      bounds.CellBounds[surface2] = surfaceCellBounds;
    }
    // One target cache for these four boundary searches, discarded when this pass ends.
    var sharedEvaluations = boundaryOverlaps is not null && settings!.ShareBoundarySurfaceEvaluations
        ? new CachedSurfaceForCurveIntersectionRefinement(surface2) : null;
    // The target, grid, cell boxes and padding are identical for all four queries.
    var sharedSurfaceRegions = boundaryOverlaps is not null
        ? new Dictionary<(int StartU, int StartV, int EndU, int EndV), SampleBounds>() : null;
    for (int edge = 0; edge < 4; edge++)
    {
      if (boundaryOverlaps is not null)
      {
        sharedEvaluations?.PrepareForNextBoundary();
        var originalSamples = curves[edge].Points;
        try
        {
          // Use fewer search intervals without changing the cached boundary's public samples.
          if (originalSamples.Count != SsiBoundarySamplingIntervals+1)
            curves[edge].Points = Enumerable.Range(0,SsiBoundarySamplingIntervals+1)
                .Select(index=>curves[edge].Evaluate((double)index/SsiBoundarySamplingIntervals)).ToList();
          var knownCandidates = settings!.ReuseBoundaryIntersectionCurves && settings.ReuseKnownBoundaryCandidates && boundaryOverlaps.Count > 0
              ? FindVerifiedBoundaryCandidatesOnKnownCurves(surface1, surface2, curves[edge], edge, boundaryOverlaps, curveSearches, settings, sharedEvaluations)
              : null;
          var result = FindBoundaryCurveSurfaceIntersections(surface2, curves[edge], surfaceCellBounds, out var hits, knownCandidates, sharedEvaluations, sharedSurfaceRegions);
          foreach (var overlap in result.Overlaps)
          {
            if (settings!.ReuseBoundaryIntersectionCurves &&
                IsBoundaryCurveAlreadyRepresented(overlap.Curve, boundaryOverlaps, curveSearches, settings)) continue;
            var trace = CreateBoundaryOverlapTrace(surface1, surface2, curves[edge], edge,
                overlap, hits, reverseSurfaces, settings!);
            if (trace is not null) boundaryOverlaps.Add((trace, overlap.Curve, (reverseSurfaces ? 2 : 0) + (edge < 2 ? 0 : 1)));
            // Failed UV verification leaves the raw hits eligible for marching.
          }
          foreach (var hit in hits)
          {
            var mapped = MapBoundaryIntersectionPoint(edge, hit);
            var parameters = new[] { mapped.U1, mapped.V1, mapped.U2, mapped.V2 };
            bool atEnd = hit.CurveParameter <= settings!.DuplicateTraceParameterTolerance ||
                hit.CurveParameter >= 1 - settings.DuplicateTraceParameterTolerance || result.Overlaps.Any(overlap =>
                    Math.Abs(hit.CurveParameter - overlap.StartParameter) <= settings.DuplicateTraceParameterTolerance ||
                    Math.Abs(hit.CurveParameter - overlap.EndParameter) <= settings.DuplicateTraceParameterTolerance);
            bool covered = !atEnd && settings.ReuseBoundaryIntersectionCurves && boundaryOverlaps.Any(known =>
                DoesKnownBoundaryCurveCoverCandidate(surface1, surface2, parameters, null,
                    GetCachedBoundaryCurve(known.Curve, curveSearches), settings));
            // Keep endpoints and uncertain directions; another branch may leave here.
            if (!covered) intersections.Add(mapped);
          }
        }
        finally { curves[edge].Points = originalSamples; }
        continue;
      }
      var points = new List<(Vector3D Point, double U, double U1, double V1)>();
      FindSurfaceToCurveIntersectionBySubDivision(bounds, surface2, curves[edge], points, .02,
          0, 0, surface2.Points.Count - 1, surface2.Points[0].Count - 1, 0, curves[edge].Points.Count - 1, 0, surface2.Points);
      foreach (var p in points)
        intersections.Add(edge switch
        {
          0 => new SurfaceIntersectionPoint(p.U, 0, p.U1, p.V1, p.Point),
          1 => new SurfaceIntersectionPoint(p.U, 1, p.U1, p.V1, p.Point),
          2 => new SurfaceIntersectionPoint(0, p.U, p.U1, p.V1, p.Point),
          _ => new SurfaceIntersectionPoint(1, p.U, p.U1, p.V1, p.Point)
        });
    }
  }

  /// <summary>
  /// Finds SSI boundary hits and overlaps using the target's already prepared cell boxes.
  /// Uses the existing traversal and overlap extraction. Optional verified known points
  /// replace individual refinements; other guesses retain the original search.
  /// Bounds and output extraction use the original geometry. Numerical refinement
  /// can reuse a target cache from the enclosing SSI boundary pass; curve caches stay separate.
  /// The main curve-surface entry point is unchanged.
  /// </summary>
  private static CurveIntersectionResult FindBoundaryCurveSurfaceIntersections(SurfaceBase surface, CurveBase curve,
      SampleBounds[,]? surfaceCellBounds, out IReadOnlyList<CurveIntersectionParameterPoint> parameterPoints,
      IReadOnlyDictionary<double, CurveSurfaceParameters>? knownCandidates = null,
      CachedSurfaceForCurveIntersectionRefinement? sharedEvaluations = null,
      Dictionary<(int StartU, int StartV, int EndU, int EndV), SampleBounds>? sharedSurfaceRegions = null)
  {
    var settings = DefaultCurveSurfaceSettings;
    var sampleGrid = surface.Points;
    int endU = sampleGrid.Count - 1, endV = sampleGrid.Count == 0 ? -1 : sampleGrid[0].Count - 1;
    ValidateCurveSurfaceSettings(settings);
    CreateCurveSurfaceParameterRegion(surface, curve, sampleGrid, 0, 0, endU, endV, 0, curve.Points.Count - 1);
    var timer = Stopwatch.StartNew();
    var bounds = new CurveSurfaceSubdivisionBounds(surface, curve, sampleGrid, settings.BoundsPadding, surfaceCellBounds, sharedSurfaceRegions);
    var hits = new List<(Vector3D Point, double U, double U1, double V1)>();
    SearchCurveSurfaceCandidateRegions(sharedEvaluations ?? new CachedSurfaceForCurveIntersectionRefinement(surface),
        CurveBase.CacheIntersectionRefinementEvaluations(curve), hits, settings, sampleGrid, bounds,
        0, 0, endU, endV, 0, curve.Points.Count - 1, knownCandidates);
    var discoveryTime = timer.Elapsed;
    timer.Restart();
    parameterPoints = hits.Select(hit => new CurveIntersectionParameterPoint(hit.Point, hit.U, hit.U1, hit.V1)).ToArray();
    var verified = CurveBase.ExtractVerifiedOverlapCurves(curve, surface, parameterPoints);
    return new(
      verified.Overlaps.Select(overlap => overlap.Curve).ToArray(), verified.RemainingPoints, verified.Overlaps)
    { IsolatedPoints = verified.IsolatedPoints, Timings = new(discoveryTime, timer.Elapsed) };
  }

  /// <summary>
  /// Verifies the boundary search's midpoint and quarter-point guesses on known SSI curves.
  /// Stores their target UVs so a leaf can reuse the point instead of refining it again.
  /// End intervals, known-curve ends, crossings, uncertain tangencies and singular frames
  /// keep normal refinement. This skips no interval, sibling region or interior search.
  /// </summary>
  /// <remarks>
  /// Verification runs once per curve parameter, not once for every paired surface cell.
  /// A positive-weight control hull rejects distant points before inversion. Fixed-point
  /// projection starts at a nearby known trace sample; position and tangent checks follow.
  /// The returned candidates live only for this boundary query. Ordinary curve-surface
  /// calls do not supply this optional table and retain their existing behavior.
  /// An optional target evaluator shares exact-UV values with this pass's other
  /// preparations and boundary refinements; geometry references stay original.
  /// </remarks>
  private static Dictionary<double, CurveSurfaceParameters> FindVerifiedBoundaryCandidatesOnKnownCurves(
      SurfaceBase owner, SurfaceBase target, CurveBase boundary, int edge,
      IReadOnlyList<(MarchingCurvePoints Trace, NURBSCurveBase Curve, int ParameterIndex)> knownCurves,
      Dictionary<NURBSCurveBase, CurveBase> searches, MarchingSettings settings,
      CachedSurfaceForCurveIntersectionRefinement? sharedEvaluations = null)
  {
    var candidates = new Dictionary<double, CurveSurfaceParameters>();
    var fullRegion = new CurveSurfaceParameterRegion(new(0,0,0), new(1,1,1));
    var projectionSettings = DefaultCurveSurfaceSettings with { PositionTolerance = Math.Min(DefaultCurveSurfaceSettings.PositionTolerance, settings.DistanceTolerance) };
    var evaluationBoundary = CurveBase.CacheIntersectionRefinementEvaluations(boundary);
    var evaluationTarget = sharedEvaluations ?? new CachedSurfaceForCurveIntersectionRefinement(target);
    foreach (var known in knownCurves)
    {
      if (known.Trace.Points.Count < 2) continue;
      bool targetIsFirst = ReferenceEquals(known.Trace.Points[0].Surface1, target);
      if (!targetIsFirst && !ReferenceEquals(known.Trace.Points[0].Surface2, target)) continue;
      var search = GetCachedBoundaryCurve(known.Curve, searches);
      bool hasHull = known.Curve.ControlPoints.Count > 0 && known.Curve.ControlPoints.All(IsVectorFinite) &&
          (known.Curve.Weights.Count == 0 || known.Curve.Weights.All(weight => double.IsFinite(weight) && weight > 0));
      var minimum = hasHull ? new Vector3D(known.Curve.ControlPoints.Min(p=>p.X), known.Curve.ControlPoints.Min(p=>p.Y), known.Curve.ControlPoints.Min(p=>p.Z)) : Vector3D.Zero;
      var maximum = hasHull ? new Vector3D(known.Curve.ControlPoints.Max(p=>p.X), known.Curve.ControlPoints.Max(p=>p.Y), known.Curve.ControlPoints.Max(p=>p.Z)) : Vector3D.Zero;
      // Leave the first and last curve intervals untouched for endpoint continuations.
      for (int interval = 1; interval < boundary.Points.Count-2; interval++)
      {
        double lower = (double)interval/(boundary.Points.Count-1), upper = (double)(interval+1)/(boundary.Points.Count-1);
        foreach (double parameter in new[] { (lower+upper)/2, lower+(upper-lower)/4, lower+(upper-lower)*3/4 })
        {
          if (candidates.ContainsKey(parameter)) continue;
          var point = evaluationBoundary.Evaluate(parameter);
          double tolerance = settings.DistanceTolerance;
          if (hasHull && (point.X < Numeric.BitDecrement(minimum.X-tolerance) || point.X > Numeric.BitIncrement(maximum.X+tolerance) ||
              point.Y < Numeric.BitDecrement(minimum.Y-tolerance) || point.Y > Numeric.BitIncrement(maximum.Y+tolerance) ||
              point.Z < Numeric.BitDecrement(minimum.Z-tolerance) || point.Z > Numeric.BitIncrement(maximum.Z+tolerance))) continue;
          var boundaryTangent = evaluationBoundary.CalculateTangent(parameter);
          if (!IsVectorFinite(boundaryTangent) || !(boundaryTangent.Norm() > 0) ||
              !TryFindPointOnBoundaryCurve(search, point, settings, out double knownParameter, out var knownTangent) ||
              knownParameter <= settings.DuplicateTraceParameterTolerance || knownParameter >= 1-settings.DuplicateTraceParameterTolerance ||
              !IsVectorFinite(knownTangent) || !(knownTangent.Norm() > 0) ||
              !DoIntersectionTangentsMatch(boundaryTangent, knownTangent, settings)) continue;
          int sampleIndex = Math.Clamp((int)Math.Round(knownParameter*(known.Trace.Points.Count-1)), 0, known.Trace.Points.Count-1);
          var sample = known.Trace.Points[sampleIndex];
          var projected = ProjectCurvePointOntoBoundedSurface(evaluationTarget, evaluationBoundary, fullRegion,
              new(parameter, targetIsFirst ? sample.U1 : sample.U2, targetIsFirst ? sample.V1 : sample.V2), projectionSettings);
          var verified = projected.Parameters;
          if (!double.IsFinite(projected.Evaluation.GapSquared) || projected.Evaluation.GapSquared > tolerance*tolerance) continue;
          // Keep target corners and collapsed parameter directions available for other branches.
          if ((verified.SurfaceU <= settings.DuplicateTraceParameterTolerance || verified.SurfaceU >= 1-settings.DuplicateTraceParameterTolerance) &&
              (verified.SurfaceV <= settings.DuplicateTraceParameterTolerance || verified.SurfaceV >= 1-settings.DuplicateTraceParameterTolerance)) continue;
          var mapped = MapBoundaryIntersectionPoint(edge, new(point, parameter, verified.SurfaceU, verified.SurfaceV));
          var ownerSample = owner.EvaluatePointAndDerivatives(mapped.U1,mapped.V1);
          var targetSample = evaluationTarget.EvaluatePointAndDerivatives(verified.SurfaceU,verified.SurfaceV);
          var ownerU = ownerSample.TangentU; var ownerV = ownerSample.TangentV;
          var targetU = targetSample.TangentU; var targetV = targetSample.TangentV;
          var ownerNormal = ownerSample.Normal;
          var targetNormal = targetSample.Normal;
          if (!(ownerU.Norm() > tolerance && ownerV.Norm() > tolerance && targetU.Norm() > tolerance && targetV.Norm() > tolerance) ||
              !(ownerNormal.Norm() > 0 && targetNormal.Norm() > 0) ||
              ownerSample.Point.GetDistance(point) > tolerance) continue;
          // CalculateNormal clamps its UVs. Reuse this sample's normal only when
          // the clamp leaves both UVs unchanged; keep the owner's boundary normal deferred.
          Vector3D? reusableTargetNormal = null;
          if (BitConverter.DoubleToInt64Bits(verified.SurfaceU) == BitConverter.DoubleToInt64Bits(Math.Min(Math.Max(verified.SurfaceU, evaluationTarget.MinDomain), evaluationTarget.MaxDomain)) &&
              BitConverter.DoubleToInt64Bits(verified.SurfaceV) == BitConverter.DoubleToInt64Bits(Math.Min(Math.Max(verified.SurfaceV, evaluationTarget.MinDomain), evaluationTarget.MaxDomain)))
            reusableTargetNormal = targetNormal.Normalize();
          var analysis = ClassifyTangency(owner, evaluationTarget, mapped.U1,mapped.V1,verified.SurfaceU,verified.SurfaceV,
              settings.ExactTangencyThreshold, null, reusableTargetNormal);
          if ((analysis.Kind is TangencyClassification.Regular or TangencyClassification.RepeatedDirection) &&
              analysis.Directions.Count == 1 && DoIntersectionTangentsMatch(analysis.Directions[0], knownTangent, settings))
            candidates.Add(parameter, verified);
        }
      }
    }
    return candidates;
  }

  /// <summary>Maps a boundary curve parameter to its owning surface's UV pair.</summary>
  private static SurfaceIntersectionPoint MapBoundaryIntersectionPoint(int edge, CurveIntersectionParameterPoint hit)
    => edge switch
    {
      0 => new(hit.CurveParameter, 0, hit.SecondGeometryParameterU, hit.SecondGeometryParameterV, hit.Point),
      1 => new(hit.CurveParameter, 1, hit.SecondGeometryParameterU, hit.SecondGeometryParameterV, hit.Point),
      2 => new(0, hit.CurveParameter, hit.SecondGeometryParameterU, hit.SecondGeometryParameterV, hit.Point),
      _ => new(1, hit.CurveParameter, hit.SecondGeometryParameterU, hit.SecondGeometryParameterV, hit.Point)
    };

  /// <summary>
  /// Builds UV samples for an already verified boundary overlap. Uses the existing
  /// fixed-curve-point projection to recover the other surface's UVs, starting at
  /// nearby discovery hits. Returns null on failed verification; raw hits are retained.
  /// The exact extracted curve is kept separately, so these samples are not fitted.
  /// </summary>
  private static MarchingCurvePoints? CreateBoundaryOverlapTrace(SurfaceBase owner, SurfaceBase other,
      CurveBase boundary, int edge, CurveOverlapSegment overlap,
      IReadOnlyList<CurveIntersectionParameterPoint> hits, bool reverseSurfaces, MarchingSettings settings)
  {
    if (hits.Count == 0 || overlap.EndParameter <= overlap.StartParameter) return null;
    var samples = new List<MarchingPoint>();
    int intervals = Math.Max(2, boundary.Points.Count - 1);
    var region = new CurveSurfaceParameterRegion(new(overlap.StartParameter, 0, 0), new(overlap.EndParameter, 1, 1));
    var projectionSettings = DefaultCurveSurfaceSettings with { PositionTolerance = settings.DistanceTolerance };
    for (int index = 0; index <= intervals; index++)
    {
      double parameter = index == intervals ? overlap.EndParameter
          : overlap.StartParameter + (overlap.EndParameter - overlap.StartParameter) * index / intervals;
      var nearest = hits.MinBy(hit => Math.Abs(hit.CurveParameter - parameter));
      var projected = ProjectCurvePointOntoBoundedSurface(other, boundary, region,
          new(parameter, nearest.SecondGeometryParameterU, nearest.SecondGeometryParameterV), projectionSettings);
      if (!double.IsFinite(projected.Evaluation.GapSquared) ||
          projected.Evaluation.GapSquared > settings.DistanceTolerance * settings.DistanceTolerance) return null;
      var mapped = MapBoundaryIntersectionPoint(edge, new(boundary.Evaluate(parameter), parameter,
          projected.Parameters.SurfaceU, projected.Parameters.SurfaceV));
      double[] parameters = reverseSurfaces
          ? new[] { mapped.U2, mapped.V2, mapped.U1, mapped.V1 }
          : new[] { mapped.U1, mapped.V1, mapped.U2, mapped.V2 };
      var first = reverseSurfaces ? other : owner;
      var second = reverseSurfaces ? owner : other;
      var tangent = boundary.CalculateTangent(parameter).Normalize();
      if (!IsVectorFinite(tangent) || tangent.Norm() == 0 ||
          first.Evaluate(parameters[0], parameters[1]).GetDistance(second.Evaluate(parameters[2], parameters[3]))
              > settings.DistanceTolerance) return null;
      samples.Add(MarchPoint(first, second, parameters, tangent));
    }
    // A closed overlap has no outward endpoints to continue. Otherwise Boundary
    // is provisional: continuation replaces it with the actual stop reason.
    bool closed = samples[0].Point.GetDistance(samples[^1].Point) <= settings.DistanceTolerance &&
        samples[0].Tangent.DotProduct(samples[^1].Tangent) >= Math.Cos(settings.DuplicateTraceTangentAngle);
    return new(samples, closed ? MarchingTermination.Closed : MarchingTermination.Boundary);
  }

  /// <summary>
  /// Continues each end outward, keeping the known overlap as the accepted prefix.
  /// Domain checks stop outward motion at an edge; remaining on an edge is allowed.
  /// Crossing endpoints also remain in the initial-point list for other branches.
  /// Failed continuation stays incomplete; it is not reported as a completed boundary.
  /// </summary>
  private static MarchingCurvePoints ContinueBoundaryOverlapFromEndpoints(SurfaceBase first, SurfaceBase second,
      MarchingCurvePoints original, MarchingSettings settings)
  {
    if (original.Termination == MarchingTermination.Closed) return original;
    var current = original;
    foreach (bool atStart in new[] { false, true })
    {
      var prefix = atStart ? ReverseIntersectionTracePoints(current.Points) : new List<MarchingPoint>(current.Points);
      var endpoint = prefix[^1];
      var parameters = new[] { endpoint.U1, endpoint.V1, endpoint.U2, endpoint.V2 };
      var analysis = ClassifyTangency(first, second, parameters[0], parameters[1], parameters[2], parameters[3],
          settings.ExactTangencyThreshold);
      var continuation = TraceMarch(first, second, parameters, 1, endpoint.Tangent, settings, analysis, prefix);
      if (continuation.Termination == MarchingTermination.Closed) return continuation;
      var startTermination = atStart ? continuation.Termination : current.StartTermination;
      var endTermination = atStart ? current.EndTermination : continuation.Termination;
      var points = atStart ? ReverseIntersectionTracePoints(continuation.Points) : continuation.Points;
      var termination = CanRecoverIntersectionEndpoint(startTermination) ? startTermination : endTermination;
      // Preserve identity when neither the samples nor endpoint statuses changed.
      if (points.Count != current.Points.Count || startTermination != current.StartTermination || endTermination != current.EndTermination)
        current = new(points, termination) { StartTermination = startTermination, EndTermination = endTermination };
    }
    return current;
  }

  /// <summary>
  /// Searches curve/surface sample regions using the default named curve/surface intersection settings.
  /// </summary>
  /// <param name="surface">Surface of type <see cref="SurfaceBase"/></param>
  /// <param name="curve">Curve of type <see cref="CurveBase"/></param>
  /// <param name="intersections">List of intersection points</param>
  /// <param name="points"></param>
  /// <returns>True if an intersection is found</returns>
  /// <remarks>
  /// Positional accuracy is controlled by CurveSurfaceIntersectionSettings.
  /// </remarks>
  public static bool FindSurfaceToCurveIntersectionBySubDivision(SurfaceBase surface, CurveBase curve,
    List<(Vector3D Point, double U, double U1, double V1)> intersections,
    int surfaceStartIndexU, int surfaceStartIndexV, int surfaceEndIndexU, int surfaceEndIndexV,
    int curveStartIndex, int curveEndIndex, int i = 0, List<List<Vector3D>>? points = null)
    => FindSurfaceToCurveIntersectionBySubDivision(surface, curve, intersections, DefaultCurveSurfaceSettings,
        surfaceStartIndexU, surfaceStartIndexV, surfaceEndIndexU, surfaceEndIndexV,
        curveStartIndex, curveEndIndex, points ?? surface.Points);

  /// <summary>
  /// Finds curve-surface intersection points by recursively subdividing sampled
  /// surface patches and curve intervals. Rejects pairs with non-overlapping
  /// bounding boxes, refines the remaining leaf pairs, and stores distinct
  /// intersection points with their curve and surface parameters.
  /// </summary>
  /// <param name="bounds">Caches bounding boxes for surface patches and curve intervals.</param>
  /// <param name="surface">Surface to intersect.</param>
  /// <param name="curve">Curve to intersect.</param>
  /// <param name="intersections">Output points: U is the curve parameter; U1 and V1 are the surface parameters.</param>
  /// <param name="tolerance">Forwarded recursively; currently not used by the leaf refinement.</param>
  /// <param name="surfaceStartIndexU">First U sample index, inclusive.</param>
  /// <param name="surfaceStartIndexV">First V sample index, inclusive.</param>
  /// <param name="surfaceEndIndexU">Last U sample index, inclusive.</param>
  /// <param name="surfaceEndIndexV">Last V sample index, inclusive.</param>
  /// <param name="curveStartIndex">First curve sample index, inclusive.</param>
  /// <param name="curveEndIndex">Last curve sample index, inclusive.</param>
  /// <param name="i">Current recursion depth, incremented with each subdivision.</param>
  /// <param name="points">Sampled surface grid, indexed as points[uIndex][vIndex].</param>
  /// <returns>True if an intersection is found within the searched region.</returns>
  private static bool FindSurfaceToCurveIntersectionBySubDivision(SurfaceToCurveSubdivisionCashe bounds, SurfaceBase surface, CurveBase curve,
      List<(Vector3D Point, double U, double U1, double V1)> intersections, double tolerance,
      int surfaceStartIndexU, int surfaceStartIndexV, int surfaceEndIndexU, int surfaceEndIndexV,
      int curveStartIndex, int curveEndIndex, int i, List<List<Vector3D>> points)
  {
    if (surfaceStartIndexU >= surfaceEndIndexU || surfaceStartIndexV >= surfaceEndIndexV || curveStartIndex >= curveEndIndex)
      return false;
    var bb1 = bounds.SurfacePatch(points, surfaceStartIndexU, surfaceStartIndexV, surfaceEndIndexU, surfaceEndIndexV);
    var bb2 = bounds.CurveSpan(curve.Points, curveStartIndex, curveEndIndex);
    if (!bb1.Overlaps(bb2)) return false;
    bool surfaceLeaf = surfaceStartIndexU == surfaceEndIndexU - 1 && surfaceStartIndexV == surfaceEndIndexV - 1;
    bool curveLeaf = curveStartIndex == curveEndIndex - 1;
    if (surfaceLeaf && curveLeaf)
    {
      var intersection = PreciseIntersectionWithCurve(surface, surfaceStartIndexU, surfaceStartIndexV,
          surfaceEndIndexU, surfaceEndIndexV, curve, curveStartIndex, curveEndIndex, points);
      if (!intersection.HasValue) return false;
      var value = intersection.Value;
      // Prevent duplicate points
      foreach (var p in intersections)
        if (Math.Abs(p.U - value.U) < 1.0e-6 &&
            Math.Abs(p.U1 - value.U1) < 1.0e-6 &&
            Math.Abs(p.V1 - value.V1) < 1.0e-6) return true;
      // Add new points to the list of intersections
      intersections.Add((curve.Evaluate(value.U), value.U, value.U1, value.V1));
      return true;
    }
    var quadrants = surfaceLeaf ? new[] { (SU: surfaceStartIndexU, SV: surfaceStartIndexV, EU: surfaceEndIndexU, EV: surfaceEndIndexV) }
        : Quadrants(surfaceStartIndexU, surfaceStartIndexV, surfaceEndIndexU, surfaceEndIndexV);
    int midpoint = (int)Math.Floor((curveStartIndex + curveEndIndex) / 2.0);
    var ranges = curveLeaf ? new[] { (Start: curveStartIndex, End: curveEndIndex) }
        : new[] { (Start: curveStartIndex, End: midpoint), (Start: midpoint, End: curveEndIndex) };
    bool intersectionFound = false;
    // Search every child surface-patch/curve-interval pair, even after one pair intersects.
    // Other pairs may contain additional intersections; always runs the recursive call.
    foreach (var a in quadrants)
      foreach (var range in ranges)
        intersectionFound |= FindSurfaceToCurveIntersectionBySubDivision(bounds, surface, curve, intersections, tolerance,
            a.SU, a.SV, a.EU, a.EV, range.Start, range.End, i + 1, points);
    return intersectionFound;
  }

  /// <summary>
  /// Refines a curve/surface intersection inside the supplied uniform sample intervals.
  /// </summary>
  /// <remarks>Uses the documented curve/surface settings, preserves the existing public signature and tuple order.
  /// </remarks>
  public static (double U1, double V1, double U)? PreciseIntersectionWithCurve(SurfaceBase surface,
      int surfaceStartU, int surfaceStartV, int surfaceEndU, int surfaceEndV,
      CurveBase curve, int curveStart, int curveEnd, List<List<Vector3D>> points)
      => PreciseIntersectionWithCurve(surface, surfaceStartU, surfaceStartV, surfaceEndU, surfaceEndV,
          curve, curveStart, curveEnd, points, DefaultCurveSurfaceSettings);
}
