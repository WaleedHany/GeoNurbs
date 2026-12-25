using System.Diagnostics;
using GeoNurbs.Geometry.Curves;
using GeoNurbs.Geometry.Curves.SplineCurves;
using GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections;
using GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections.Marching;
using GeoNurbs.Geometry.Vectors;

namespace GeoNurbs.Geometry.Surfaces;

public abstract partial class SurfaceBase   
{
  /// <summary>
  /// Retries initial points on failed traces, removes covered results, then fits the retained curves.
  /// Verified boundary overlaps enter as known portions and are continued before other points.
  /// Unextended overlaps keep their exact geometry; extended traces use the existing fit.
  /// ReuseBoundaryIntersectionCurves=false disables the geometric boundary-curve reuse path.
  /// </summary>
  private static List<SurfaceIntersection> TraceSurfaceIntersectionsWithCoverageFiltering(
      SurfaceBase first, SurfaceBase second, IEnumerable<SurfaceIntersectionPoint> initialPoints,
      AdaptiveIntersectionDiagnostics? diagnostics, MarchingSettings settings,
      IReadOnlyList<(MarchingCurvePoints Trace, NURBSCurveBase Curve, int ParameterIndex)>? boundaryOverlaps = null)
  {
    ValidateMarchSettings(settings);
    var retainedCurves = new List<MarchingCurvePoints>();
    var searches = new Dictionary<MarchingCurvePoints, AdaptiveTraceInversion>();
    var exactBoundaryCurves = new Dictionary<MarchingCurvePoints, NURBSCurveBase>();
    var completedBoundaryOverlaps = new HashSet<MarchingCurvePoints>();
    var boundaryCurveSearches = new Dictionary<NURBSCurveBase, CurveBase>();
    // Known boundary portions participate in the same coverage checks as marching.
    // Only extended traces are refitted; unextended overlaps retain their exact curve.
    if (boundaryOverlaps is not null)
      foreach (var overlap in boundaryOverlaps)
      {
        var continued = ContinueBoundaryOverlapFromEndpoints(first, second, overlap.Trace, settings);
        RetainNonDuplicateIntersectionTraces(first, second, retainedCurves, searches, continued, settings, diagnostics);
        if (CanSkipInitialPointsOnTrace(continued.Termination)) completedBoundaryOverlaps.Add(overlap.Trace);
        if (continued.Points.Count == overlap.Trace.Points.Count)
          exactBoundaryCurves[continued] = overlap.Curve;
      }
    var curvesRecoveryAttempts = new HashSet<(double U1, double V1, double U2, double V2,
        double Tx, double Ty, double Tz, int Attempt)>();
    var freshRecoveryStarts = new List<MarchingPoint>();
    foreach (var initial in initialPoints)
    {
      var parameters = new[] { initial.U1, initial.V1, initial.U2, initial.V2 };
      long started = Stopwatch.GetTimestamp();
      TangencyAnalysis? analysis = null;
      Vector3D? direction = null;
      if (InsideMarchDomain(parameters))
        direction = TryRefineTangentialIntersection(first, second, parameters, settings, out analysis);

      bool covered = false;
      // Exact boundary geometry avoids false negatives from its display chords.
      // Keep checking all tangent lines so a crossing can still start another branch.
      if (analysis is not null && boundaryOverlaps is not null)
        foreach (var overlap in boundaryOverlaps)
          if (completedBoundaryOverlaps.Contains(overlap.Trace) &&
              (BoundaryOverlapCoverCandidate(first, second, parameters, analysis,
                  overlap.Trace, overlap.Curve, overlap.ParameterIndex, settings) ||
               (settings.ReuseBoundaryIntersectionCurves && DoesKnownBoundaryCurveCoverCandidate(first, second,
                   parameters, analysis, GetCachedBoundaryCurve(overlap.Curve, boundaryCurveSearches), settings))))
          {
            covered = true;
            break;
          }
      if (!covered && analysis is not null)
        foreach (var trace in retainedCurves)
          if (CanSkipInitialPointsOnTrace(trace.Termination) &&
              DoesIntersectionTraceCoverCandidate(first, second, parameters, analysis, searches[trace], settings, diagnostics))
          {
            covered = true;
            break;
          }
      if (diagnostics is not null)
      {
        diagnostics.InitialIntersectionPointsChecked++;
        diagnostics.DuplicateCheckTicks += Stopwatch.GetTimestamp() - started;
        if (covered) diagnostics.InitialIntersectionPointsSkipped++;
      }
      if (covered) continue;
      if (settings.RecoverIncompleteIntersectionTraces && analysis is not null &&
          TryHandleCandidateOnIncompleteTrace(first, second, parameters, analysis, retainedCurves, searches,
              curvesRecoveryAttempts, freshRecoveryStarts, settings, diagnostics))
      {
        if (diagnostics is not null) diagnostics.InitialIntersectionPointsSkipped++;
        continue;
      }

      started = Stopwatch.GetTimestamp();
      var traces = Marching(first, second, parameters, settings, prepareContact: false, direction, analysis);
      if (diagnostics is not null)
      {
        diagnostics.MarchesStarted++;
        diagnostics.MarchingTicks += Stopwatch.GetTimestamp() - started;
      }
      foreach (var trace in traces)
      {
        if (diagnostics is not null)
        {
          diagnostics.Terminations.TryGetValue(trace.Termination, out int count);
          diagnostics.Terminations[trace.Termination] = count + 1;
        }
        if (trace.Points.Count == 0) continue;
        // March first so uncovered directions can produce a real branch. A failed
        // one-point result already on a known curve adds no new output geometry.
        if (settings.ReuseBoundaryIntersectionCurves && boundaryOverlaps is not null &&
            boundaryOverlaps.Any(known => DoesBoundaryCurveCoverTrace(
                GetCachedBoundaryCurve(known.Curve, boundaryCurveSearches), trace.Points, settings))) continue;
        started = Stopwatch.GetTimestamp();
        RetainNonDuplicateIntersectionTraces(first, second, retainedCurves, searches, trace, settings, diagnostics);
        if (diagnostics is not null) diagnostics.DuplicateCheckTicks += Stopwatch.GetTimestamp() - started;
      }
    }

    long fittingStarted = Stopwatch.GetTimestamp();
    var result = new List<SurfaceIntersection>(retainedCurves.Count);
    foreach (var trace in retainedCurves)
    {
      var exactCurve = exactBoundaryCurves.GetValueOrDefault(trace);
      var termination = trace.Points.Count == 1 ? MarchingTermination.IsolatedContact : trace.Termination;
      if (exactCurve is null && termination == MarchingTermination.Boundary &&
          TryCloseMatchingBoundaryEnds(trace, settings))
        termination = MarchingTermination.Closed;

      result.Add(new SurfaceIntersection(trace.Points, termination == MarchingTermination.Closed, exactCurve)
      {
        Termination = termination,
        StartTermination = trace.StartTermination,
        EndTermination = trace.EndTermination
      });
    }
    if (diagnostics is not null) diagnostics.ResultFittingTicks += Stopwatch.GetTimestamp() - fittingStarted;
    return result;
  }

  /// <summary>Join a trace across matching U or V boundaries. Keep both UV addresses
  /// and verify the common 3D position on both surfaces before fitting.</summary>
  private static bool TryCloseMatchingBoundaryEnds(MarchingCurvePoints trace, MarchingSettings settings)
  {
    double tolerance = settings.ClosureTolerance;
    if (tolerance == 0 || trace.Points.Count < 3 ||
        trace.StartTermination != MarchingTermination.Boundary ||
        trace.EndTermination != MarchingTermination.Boundary) return false;

    var start = trace.Points[0];
    var end = trace.Points[^1];
    if (start.Point.GetDistance(end.Point) > tolerance) return false;

    // At least one coordinate must span an entire domain. The remaining
    // coordinates must agree locally or cross another seam at the same point.
    bool crossesSeam = false;
    foreach (double difference in new[] { start.U1 - end.U1, start.V1 - end.V1, start.U2 - end.U2, start.V2 - end.V2 })
    {
      if (Math.Abs(difference) >= 1 - 1e-12) crossesSeam = true;
      else if (Math.Abs(difference) > settings.DuplicateTraceParameterTolerance) return false;
    }
    if (!crossesSeam) return false;
    // A very short open trace can lie entirely inside the tolerance ball.
    bool leftStart = false;
    foreach (var sample in trace.Points)
      if (sample.Point.GetDistance(start.Point) > tolerance)
      {
        leftStart = true;
        break;
      }
    if (!leftStart) return false;

    var common = (start.Point + end.Point) * .5;
    if (!(common.GetDistance(start.Surface1.Evaluate(start.U1, start.V1)) <= tolerance &&
          common.GetDistance(start.Surface2.Evaluate(start.U2, start.V2)) <= tolerance &&
          common.GetDistance(end.Surface1.Evaluate(end.U1, end.V1)) <= tolerance &&
          common.GetDistance(end.Surface2.Evaluate(end.U2, end.V2)) <= tolerance)) return false;

    start.Point = common;
    end.Point = common;
    return true;
  }

  /// <summary>Reuses exact-parameter evaluations while inverting many points on a boundary curve in this solve.</summary>
  private static CurveBase GetCachedBoundaryCurve(NURBSCurveBase curve, Dictionary<NURBSCurveBase, CurveBase> searches)
  {
    if (!searches.TryGetValue(curve, out var search))
      searches.Add(curve, search = CurveBase.CacheIntersectionRefinementEvaluations(curve));
    return search;
  }

  /// <summary>Verifies a point by inversion and reevaluation, without comparing surface UV representations.</summary>
  private static bool TryFindPointOnBoundaryCurve(CurveBase curve, Vector3D point, MarchingSettings settings,
      out double parameter, out Vector3D tangent)
  {
    var inversion = curve.GetPointInversion(point, tolerance: Math.Min(1e-9, settings.DistanceTolerance));
    parameter = inversion.U;
    tangent = curve.CalculateTangent(parameter).Normalize();
    return double.IsFinite(parameter) && parameter >= 0 && parameter <= 1 &&
        curve.Evaluate(parameter).GetDistance(point) <= settings.DistanceTolerance;
  }

  /// <summary>
  /// Skips only an interior point with one verified direction already represented by
  /// a known curve. Endpoints, crossings, uncertain classifications and near-zero
  /// surface derivatives remain eligible. No curve/surface type or closure test is used.
  /// </summary>
  private static bool DoesKnownBoundaryCurveCoverCandidate(SurfaceBase first, SurfaceBase second,
      double[] parameters, TangencyAnalysis? analysis, CurveBase curve, MarchingSettings settings)
  {
    // A corner is an endpoint of a boundary curve in this representation. Keep
    // it available even when another parameterization represents the same point.
    for (int offset = 0; offset < 4; offset += 2)
      if ((parameters[offset] <= settings.DuplicateTraceParameterTolerance || parameters[offset] >= 1 - settings.DuplicateTraceParameterTolerance) &&
          (parameters[offset + 1] <= settings.DuplicateTraceParameterTolerance || parameters[offset + 1] >= 1 - settings.DuplicateTraceParameterTolerance))
        return false;
    if (!TryFindPointOnBoundaryCurve(curve, first.Evaluate(parameters[0], parameters[1]), settings,
        out double parameter, out var tangent) || parameter <= settings.DuplicateTraceParameterTolerance ||
        parameter >= 1 - settings.DuplicateTraceParameterTolerance || !IsVectorFinite(tangent) || tangent.Norm() == 0) return false;
    var a = first.CalculateNormal(parameters[0], parameters[1]);
    var b = second.CalculateNormal(parameters[2], parameters[3]);
    if (!(a.TangentU.Norm() > settings.DistanceTolerance && a.TangentV.Norm() > settings.DistanceTolerance &&
          b.TangentU.Norm() > settings.DistanceTolerance && b.TangentV.Norm() > settings.DistanceTolerance)) return false;
    analysis ??= ClassifyTangency(first, second, parameters[0], parameters[1], parameters[2], parameters[3], settings.ExactTangencyThreshold);
    return (analysis.Kind is TangencyClassification.Regular or TangencyClassification.RepeatedDirection) &&
        analysis.Directions.Count == 1 && DoIntersectionTangentsMatch(analysis.Directions[0], tangent, settings);
  }

  /// <summary>
  /// Rejects an added boundary overlap only when the existing curve-overlap verifier
  /// covers its entire [0,1] interval. End and midpoint inversions provide starting
  /// correspondences; the verifier checks between them. Partial coverage is retained.
  /// </summary>
  private static bool IsBoundaryCurveAlreadyRepresented(NURBSCurveBase candidate,
      IReadOnlyList<(MarchingCurvePoints Trace, NURBSCurveBase Curve, int ParameterIndex)> knownCurves,
      Dictionary<NURBSCurveBase, CurveBase> searches, MarchingSettings settings)
  {
    var verification = new CurveOverlapSettings { PositionTolerance = settings.DistanceTolerance,
        TangentAlignmentTolerance = Math.Min(1e-5, Math.Sin(settings.DuplicateTraceTangentAngle)) };
    foreach (var known in knownCurves)
    {
      var search = GetCachedBoundaryCurve(known.Curve, searches);
      var correspondences = new List<CurveIntersectionParameterPoint>();
      foreach (double parameter in new[] { 0d, .5, 1d })
      {
        var point = candidate.Evaluate(parameter);
        if (!TryFindPointOnBoundaryCurve(search, point, settings, out double other, out var tangent) ||
            !DoIntersectionTangentsMatch(candidate.CalculateTangent(parameter), tangent, settings)) break;
        correspondences.Add(new(point, parameter, other));
      }
      if (correspondences.Count != 3) continue;
      var verified = CurveBase.ExtractVerifiedOverlapCurves(candidate, known.Curve, correspondences, verification);
      if (verified.Overlaps.Any(overlap => overlap.StartParameter <= verification.ParameterTolerance &&
          overlap.EndParameter >= 1 - verification.ParameterTolerance)) return true;
    }
    return false;
  }

  /// <summary>
  /// Verifies every accepted trace point and tangent on the known curve, in parameter
  /// order, allowing reversed traversal and one closed-curve wrap. A unique portion
  /// keeps the entire trace. A represented single point is removed only after marching
  /// has been attempted. As with normal trace filtering, accepted samples describe the extent.
  /// </summary>
  private static bool DoesBoundaryCurveCoverTrace(CurveBase curve, IReadOnlyList<MarchingPoint> points, MarchingSettings settings)
  {
    bool closed = curve.Evaluate(0).GetDistance(curve.Evaluate(1)) <= settings.DistanceTolerance;
    double previous = 0, travelled = 0;
    int orientation = 0;
    for (int index = 0; index < points.Count; index++)
    {
      if (!TryFindPointOnBoundaryCurve(curve, points[index].Point, settings, out double parameter, out var tangent) ||
          (points.Count > 1 && !DoIntersectionTangentsMatch(points[index].Tangent, tangent, settings))) return false;
      if (index > 0)
      {
        double change = parameter - previous;
        if (closed && Math.Abs(change) > .5) change -= Math.Sign(change);
        if (Math.Abs(change) > settings.DuplicateTraceParameterTolerance)
        {
          if (orientation != 0 && Math.Sign(change) != orientation) return false;
          orientation = Math.Sign(change); travelled += Math.Abs(change);
          if (travelled > 1 + settings.DuplicateTraceParameterTolerance) return false;
        }
      }
      previous = parameter;
    }
    return points.Count > 0;
  }

  /// <summary>
  /// Checks an initial point against an exact boundary subcurve, its owner UVs,
  /// projected UVs on the other surface, and every classified tangent line.
  /// The extracted curve's [0,1] parameter maps linearly to its source interval.
  /// Inconclusive cases remain eligible for marching. This does not classify area overlaps.
  /// </summary>
  private static bool BoundaryOverlapCoverCandidate(SurfaceBase first, SurfaceBase second, double[] parameters,
      TangencyAnalysis analysis, MarchingCurvePoints trace, NURBSCurveBase curve, int parameterIndex, MarchingSettings settings)
  {
    if (analysis.Kind is not (TangencyClassification.Regular or TangencyClassification.RepeatedDirection or TangencyClassification.Crossing))
      return false;
    var start = trace.Points[0];
    var end = trace.Points[^1];
    double[] startUv = { start.U1, start.V1, start.U2, start.V2 };
    double[] endUv = { end.U1, end.V1, end.U2, end.V2 };
    double width = endUv[parameterIndex] - startUv[parameterIndex];
    if (width <= 0 || Math.Abs(parameters[parameterIndex ^ 1] - startUv[parameterIndex ^ 1]) > settings.DuplicateTraceParameterTolerance)
      return false;
    double parameter = (parameters[parameterIndex] - startUv[parameterIndex]) / width;
    if (parameter < 0 || parameter > 1) return false;
    var point = curve.Evaluate(parameter);
    if (point.GetDistance(first.Evaluate(parameters[0], parameters[1])) > settings.DuplicateTraceDistanceTolerance) return false;
    var tangent = curve.CalculateTangent(parameter).Normalize();
    if (!IsVectorFinite(tangent) || tangent.Norm() == 0 || analysis.Directions.Count == 0 ||
        analysis.Directions.Any(direction => !DoIntersectionTangentsMatch(direction, tangent, settings))) return false;
    // Start local projection at the matching sampled interval, not at the candidate's
    // other UVs: coincident positions on different sheets must not count as coverage.
    double samplePosition = parameter * (trace.Points.Count - 1);
    int index = Math.Min((int)samplePosition, trace.Points.Count - 2);
    double fraction = samplePosition - index;
    var left = trace.Points[index]; var right = trace.Points[index + 1];
    bool otherIsSecond = parameterIndex < 2;
    double initialU = otherIsSecond ? left.U2 + fraction * (right.U2 - left.U2) : left.U1 + fraction * (right.U1 - left.U1);
    double initialV = otherIsSecond ? left.V2 + fraction * (right.V2 - left.V2) : left.V1 + fraction * (right.V1 - left.V1);
    var region = new CurveSurfaceParameterRegion(new(0, 0, 0), new(1, 1, 1));
    var projected = ProjectCurvePointOntoBoundedSurface(otherIsSecond ? second : first, curve, region,
        new(parameter, initialU, initialV), DefaultCurveSurfaceSettings);
    int otherIndex = otherIsSecond ? 2 : 0;
    return double.IsFinite(projected.Evaluation.GapSquared) &&
        projected.Evaluation.GapSquared <= settings.DistanceTolerance * settings.DistanceTolerance &&
        Math.Abs(parameters[otherIndex] - projected.Parameters.SurfaceU) <= settings.DuplicateTraceParameterTolerance &&
        Math.Abs(parameters[otherIndex + 1] - projected.Parameters.SurfaceV) <= settings.DuplicateTraceParameterTolerance;
  }

  /// <summary>
  /// Checks all classified tangent directions at an initial point against a completed trace.
  /// A crossing point is skipped only when every outgoing tangent line is already covered.
  /// Inconclusive classifications are retried rather than suppressing a possible branch.
  /// </summary>
  private static bool DoesIntersectionTraceCoverCandidate(SurfaceBase first, SurfaceBase second,
      double[] parameters, TangencyAnalysis analysis, AdaptiveTraceInversion search, MarchingSettings settings,
      AdaptiveIntersectionDiagnostics? diagnostics = null)
  {
    if (analysis.Kind is TangencyClassification.Inconclusive or TangencyClassification.Degenerate) return false;
    if (analysis.Directions.Count == 0)
      return analysis.Kind == TangencyClassification.IsolatedContact && search.TryFindCoveredTracePosition(first, second,
          MarchPoint(first, second, parameters, Vector3D.Zero), settings, out _, diagnostics);
    foreach (var tangent in analysis.Directions)
      if (!search.TryFindCoveredTracePosition(first, second,
          MarchPoint(first, second, parameters, tangent), settings, out _, diagnostics)) return false;
    return true;
  }

  /// <summary>
  /// Retains unique portions and prefers a completed trace over a fully covered failed trace.
  /// A failed trace never replaces a completed one. Partial overlaps remain separate results.
  /// Coverage is checked before allocating or fitting a NURBS result.
  /// </summary>
  private static void RetainNonDuplicateIntersectionTraces(SurfaceBase first, SurfaceBase second,
      List<MarchingCurvePoints> retained, Dictionary<MarchingCurvePoints, AdaptiveTraceInversion> searches,
      MarchingCurvePoints candidate, MarchingSettings settings, AdaptiveIntersectionDiagnostics? diagnostics = null)
  {
    bool candidateCompleted = CanSkipInitialPointsOnTrace(candidate.Termination);
    var middle = candidate.Points[candidate.Points.Count / 2];
    var normalCross = middle.Du1.CrossProduct(middle.Dv1).Normalize()
        .CrossProduct(middle.Du2.CrossProduct(middle.Dv2).Normalize());
    bool tangential = normalCross.Norm() <= settings.ExactTangencyThreshold &&
        ClassifyTangency(first, second, middle.U1, middle.V1, middle.U2, middle.V2,
            settings.ExactTangencyThreshold).Kind == TangencyClassification.RepeatedDirection;
    var candidateSearch = new AdaptiveTraceInversion(candidate.Points, tangential);
    // Decide whether to discard first. Do not remove older results if this candidate is discarded.
    foreach (var existing in retained)
      if ((!candidateCompleted || CanSkipInitialPointsOnTrace(existing.Termination)) &&
          DoesIntersectionTraceCoverTrace(first, second, searches[existing], existing, candidate, settings, diagnostics))
      {
        if (diagnostics is not null) diagnostics.DuplicateTracesDiscarded++;
        return;
      }

    for (int index = retained.Count - 1; index >= 0; index--)
    {
      var existing = retained[index];
      if ((candidateCompleted || !CanSkipInitialPointsOnTrace(existing.Termination)) &&
          DoesIntersectionTraceCoverTrace(first, second, candidateSearch, candidate, existing, settings, diagnostics))
      {
        retained.RemoveAt(index);
        searches.Remove(existing);
        if (diagnostics is not null) diagnostics.DuplicateTracesDiscarded++;
      }
    }
    retained.Add(candidate);
    searches.Add(candidate, candidateSearch);
  }

  /// <summary>
  /// Checks every marching point, in order, against the other trace on the actual surfaces.
  /// Position, both UV pairs and tangent lines must match. Reverse traversal and one wrap around
  /// a closed trace are allowed. This is a tolerance-based sampled coverage test, not a proof
  /// for arbitrary geometry between samples; it relies on the marcher's segment validation.
  /// </summary>
  private static bool DoesIntersectionTraceCoverTrace(SurfaceBase first, SurfaceBase second,
      AdaptiveTraceInversion search, MarchingCurvePoints covering, MarchingCurvePoints candidate,
      MarchingSettings settings, AdaptiveIntersectionDiagnostics? diagnostics = null)
  {
    if (diagnostics is not null) diagnostics.TraceCoverageChecks++;
    if (candidate.Points.Count == 0 || covering.Points.Count == 0) return false;
    if (covering.Points.Count == 1 && candidate.Points.Count > 1) return false;
    double previous = 0, travelled = 0;
    int orientation = 0;
    const double segmentPositionTolerance = 1e-3;
    for (int index = 0; index < candidate.Points.Count; index++)
    {
      double position = 0;
      bool nearbyMatch = index > 0 && settings.ReusePreviousTraceSegment &&
          search.TryFindNearbyCoveredTracePosition(first, second, candidate.Points[index], previous,
              covering.Termination == MarchingTermination.Closed, settings, out position, diagnostics);
      if (nearbyMatch)
      {
        double change = position-previous, segmentCount = covering.Points.Count-1;
        if (covering.Termination == MarchingTermination.Closed && Math.Abs(change) > segmentCount*.5)
          change -= Math.Sign(change)*segmentCount;
        // An out-of-order local match may be another visit to the same region.
        // Let the original full search choose before rejecting the comparison.
        if (Math.Abs(change) > segmentPositionTolerance &&
            ((orientation != 0 && Math.Sign(change) != orientation) || travelled+Math.Abs(change) > segmentCount+segmentPositionTolerance))
          nearbyMatch = false;
      }
      if (!nearbyMatch && !search.TryFindCoveredTracePosition(first, second, candidate.Points[index], settings, out position, diagnostics))
        return false;
      if (index > 0)
      {
        double change = position - previous;
        double segmentCount = covering.Points.Count - 1;
        if (covering.Termination == MarchingTermination.Closed && Math.Abs(change) > segmentCount * .5)
          change -= Math.Sign(change) * segmentCount;
        if (Math.Abs(change) > segmentPositionTolerance)
        {
          if (orientation != 0 && Math.Sign(change) != orientation) return false;
          orientation = Math.Sign(change);
          travelled += Math.Abs(change);
          if (travelled > segmentCount + segmentPositionTolerance) return false;
        }
      }
      previous = position;
    }
    return true;
  }

  /// <summary>
  /// Checks model-space distance, normalized parameters and tangent-line agreement.
  /// </summary>
  private static bool DoIntersectionPointsMatch(MarchingPoint candidate, MarchingPoint other,
      MarchingSettings settings)
    => candidate.Point.GetDistance(other.Point) <= settings.DuplicateTraceDistanceTolerance &&
       DoIntersectionParametersMatch(candidate, other.U1, other.V1, other.U2, other.V2, settings) &&
       DoIntersectionTangentsMatch(candidate.Tangent, other.Tangent, settings);

  /// <summary>
  /// Requires the same location in both surfaces' normalized parameter domains.
  /// </summary>
  private static bool DoIntersectionParametersMatch(MarchingPoint candidate,
      double u1, double v1, double u2, double v2, MarchingSettings settings)
    => Math.Abs(candidate.U1 - u1) <= settings.DuplicateTraceParameterTolerance &&
       Math.Abs(candidate.V1 - v1) <= settings.DuplicateTraceParameterTolerance &&
       Math.Abs(candidate.U2 - u2) <= settings.DuplicateTraceParameterTolerance &&
       Math.Abs(candidate.V2 - v2) <= settings.DuplicateTraceParameterTolerance;

  /// <summary>
  /// Compares tangent lines independently of traversal sign; a contact point has no required tangent.
  /// </summary>
  private static bool DoIntersectionTangentsMatch(Vector3D candidate, Vector3D other, MarchingSettings settings)
    => candidate.Norm() == 0 || (other.Norm() > 0 &&
       Math.Abs(candidate.Normalize().DotProduct(other.Normalize())) >= Math.Cos(settings.DuplicateTraceTangentAngle));

  /// <summary>
  /// Refines a nearby chord projection onto both surfaces and verifies the candidate's
  /// position, UVs and tangent. At UV extrema, local continuation can replace the
  /// endpoint-range rejection. Disable VerifyLocalTraceContinuation for rollback.
  /// Chord proximity alone never establishes duplication.
  /// </summary>
  private static bool TryConfirmIntersectionTraceSegment(SurfaceBase first, SurfaceBase second,
      MarchingPoint candidate, MarchingPoint start, MarchingPoint end, double fraction,
      bool repeatedContact, MarchingSettings settings, out double confirmedFraction,
      AdaptiveIntersectionDiagnostics? diagnostics = null)
  {
    confirmedFraction = fraction;
    if (DoIntersectionPointsMatch(candidate, start, settings)) { confirmedFraction = 0; return true; }
    if (DoIntersectionPointsMatch(candidate, end, settings)) { confirmedFraction = 1; return true; }
    var parameters = new[] { start.U1 + fraction * (end.U1 - start.U1),
        start.V1 + fraction * (end.V1 - start.V1), start.U2 + fraction * (end.U2 - start.U2),
        start.V2 + fraction * (end.V2 - start.V2) };
    var tangent = (end.Point - start.Point).Normalize();
    var correctionSettings = new MarchingSettings { DistanceTolerance = Math.Min(1e-9, settings.DistanceTolerance) };
    if (diagnostics is not null) diagnostics.DuplicateCorrectionsAttempted++;
    bool corrected = repeatedContact
        ? TryFindTangentialIntersection(first, second, parameters, candidate.Point, tangent, 0,
            correctionSettings, out _)
        : CorrectMarch(first, second, parameters, candidate.Point, tangent, 0, correctionSettings, out _);
    if (!corrected || !DoIntersectionParametersMatch(candidate, parameters[0], parameters[1], parameters[2], parameters[3], settings))
      return false;
    var starts = new[] { start.U1, start.V1, start.U2, start.V2 };
    var ends = new[] { end.U1, end.V1, end.U2, end.V2 };
    bool outsideEndpointRange = false;
    for (int index = 0; index < parameters.Length; index++)
      if (parameters[index] < Math.Min(starts[index], ends[index]) - settings.DuplicateTraceParameterTolerance ||
          parameters[index] > Math.Max(starts[index], ends[index]) + settings.DuplicateTraceParameterTolerance) 
        outsideEndpointRange = true;
    // Keep the previous range rejection and chord fraction available for rollback.
    if (outsideEndpointRange && !settings.VerifyLocalTraceContinuation) return false;
    var point = MarchPoint(first, second, parameters, tangent);
    var cross = point.Du1.CrossProduct(point.Dv1).Normalize().CrossProduct(point.Du2.CrossProduct(point.Dv2).Normalize());
    point.Tangent = cross.Norm() > settings.ExactTangencyThreshold ? cross.Normalize()
        : (start.Tangent * (1 - fraction) + end.Tangent * fraction).Normalize();
    if (!DoIntersectionPointsMatch(candidate, point, settings)) return false;
    if (outsideEndpointRange)
    {
      long started = Stopwatch.GetTimestamp();
      if (diagnostics is not null) diagnostics.LocalCoverageAttempts++;
      bool matched = TryConfirmLocalIntersectionContinuation(first, second, start, end, point,
          repeatedContact, settings, out confirmedFraction, diagnostics);
      if (diagnostics is not null)
      {
        diagnostics.LocalCoverageTicks += Stopwatch.GetTimestamp() - started;
        if (matched) diagnostics.LocalCoverageMatches++;
      }
      return matched;
    }
    if (settings.VerifyLocalTraceContinuation)
    {
      var edge = end.Point - start.Point;
      confirmedFraction = Math.Clamp((point.Point - start.Point).DotProduct(edge) / edge.DistanceSquared(), 0, 1);
    }
    return true;
  }

  /// <summary>
  /// Follows a short intersection portion from start to end, visiting the candidate's
  /// plane on the way. Both the candidate and end must match in position, all four
  /// UVs and tangent. Temporary points are never added to the returned curve.
  /// </summary>
  /// <remarks>
  /// Uses existing predictors, correctors and forced midpoint/turn validation.
  /// Planes perpendicular to the original chord give monotone local progress.
  /// Start with at most half the chord; halve rejected steps within the attempt budget.
  /// Crossing, inconclusive, reversed or non-progressing continuations are not accepted.
  /// Returns a travelled-chord-length fraction for trace ordering. This is a local
  /// numerical verification, not a proof of topology between arbitrary samples.
  /// </remarks>
  private static bool TryConfirmLocalIntersectionContinuation(SurfaceBase first, SurfaceBase second,
      MarchingPoint start, MarchingPoint end, MarchingPoint candidate, bool repeatedContact,
      MarchingSettings settings, out double confirmedFraction, AdaptiveIntersectionDiagnostics? diagnostics = null)
  {
    confirmedFraction = 0;
    var chord = end.Point - start.Point;
    double length = chord.Norm();
    if (!(length > 0) || !double.IsFinite(length)) return false;
    var planeNormal = chord.Multiply(1 / length);
    double candidateSlice = (candidate.Point - start.Point).DotProduct(planeNormal);
    if (!(candidateSlice > 0 && candidateSlice < length)) return false;
    var localSettings = new MarchingSettings
    {
      DistanceTolerance = Math.Min(1e-9, settings.DistanceTolerance), MinimumStep = settings.MinimumStep,
      InitialStep = settings.InitialStep, MaximumStep = settings.MaximumStep,
      MaximumNewtonIterations = settings.MaximumNewtonIterations,
      ChordTolerance = settings.ChordTolerance, MaximumTangentTurn = settings.MaximumTangentTurn,
      ExactTangencyThreshold = settings.ExactTangencyThreshold, NearTangencyThreshold = settings.NearTangencyThreshold,
      VerifyLocalTraceContinuation = false
    };
    var parameters = new[] { start.U1, start.V1, start.U2, start.V2 };
    bool correctedStart = repeatedContact
        ? TryFindTangentialIntersection(first, second, parameters, start.Point, planeNormal, 0, localSettings, out _)
        : CorrectMarch(first, second, parameters, start.Point, planeNormal, 0, localSettings, out _);
    if (!correctedStart) return false;
    var tangent = start.Tangent.Normalize();
    if (tangent.DotProduct(planeNormal) < 0) tangent = -tangent;
    var current = MarchPoint(first, second, parameters, tangent);
    if (!DoIntersectionPointsMatch(start, current, settings)) return false;
    double slice = 0, travelled = 0, candidateTravel = -1;
    double proposedStep = Math.Min(settings.InitialStep, length * .5);
    for (int attempt = 0; attempt < settings.MaximumLocalCoverageStepAttempts; attempt++)
    {
      double projection = current.Tangent.DotProduct(planeNormal);
      if (!(projection > 0)) return false;
      double nextSlice = Math.Min(length, slice + proposedStep);
      bool visitCandidate = candidateTravel < 0 && candidateSlice <= nextSlice;
      if (visitCandidate) nextSlice = candidateSlice;
      if (!(nextSlice > slice)) return false;
      if (!GetSurfaceLocalUvDirection(current.Du1, current.Dv1, current.Tangent, out var firstRate) ||
          !GetSurfaceLocalUvDirection(current.Du2, current.Dv2, current.Tangent, out var secondRate)) return false;
      double predictorDistance = (nextSlice - slice) / projection;
      var trial = new[]
      {
        Math.Clamp(parameters[0] + predictorDistance * firstRate.X, 0, 1),
        Math.Clamp(parameters[1] + predictorDistance * firstRate.Y, 0, 1),
        Math.Clamp(parameters[2] + predictorDistance * secondRate.X, 0, 1),
        Math.Clamp(parameters[3] + predictorDistance * secondRate.Y, 0, 1)
      };
      if (diagnostics is not null) { diagnostics.LocalCoverageStepAttempts++; diagnostics.DuplicateCorrectionsAttempted++; }
      bool corrected = repeatedContact
          ? TryFindTangentialIntersection(first, second, trial, start.Point, planeNormal, nextSlice, localSettings, out _)
          : CorrectMarch(first, second, trial, start.Point, planeNormal, nextSlice, localSettings, out _);
      MarchingPoint? next = null;
      if (corrected)
      {
        var analysis = ClassifyTangency(first, second, trial[0], trial[1], trial[2], trial[3], settings.ExactTangencyThreshold);
        if (analysis.Kind != (repeatedContact ? TangencyClassification.RepeatedDirection : TangencyClassification.Regular) ||
            analysis.Directions.Count != 1) return false;
        var direction = analysis.Directions[0];
        if (direction.DotProduct(current.Tangent) < 0) direction = -direction;
        next = MarchPoint(first, second, trial, direction);
        double forward = (next.Point - current.Point).DotProduct(current.Tangent);
        corrected = direction.DotProduct(planeNormal) > 0 && forward > 0 &&
            ValidateMarchSegment(first, second, parameters, trial, current.Point, current.Tangent, forward,
                next, repeatedContact, localSettings, out _, forceMidpointCheck: true);
      }
      if (!corrected || next is null)
      {
        proposedStep *= .5;
        if (proposedStep < settings.MinimumStep) return false;
        continue;
      }
      travelled += current.Point.GetDistance(next.Point);
      if (visitCandidate)
      {
        if (!DoIntersectionPointsMatch(candidate, next, settings)) return false;
        candidateTravel = travelled;
      }
      if (nextSlice == length)
      {
        if (candidateTravel < 0 || !DoIntersectionPointsMatch(end, next, settings) || !(travelled > 0)) return false;
        confirmedFraction = Math.Clamp(candidateTravel / travelled, 0, 1);
        return true;
      }
      current = next; parameters = trial; slice = nextSlice;
    }
    return false;
  }
}
