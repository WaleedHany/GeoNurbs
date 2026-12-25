using System.Diagnostics;
using GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections;
using GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections.Marching;

namespace GeoNurbs.Geometry.Surfaces;

public abstract partial class SurfaceBase
{
  /// <summary>
  /// Tries failed end points before restarting a covered branch. Completed traces, crossing points
  /// and candidates outside current coverage keep their existing handling. Fresh starts are bounded
  /// per covered branch, exhausted branches remain explicitly incomplete rather than being marked as solved.
  /// </summary>
  private static bool TryHandleCandidateOnIncompleteTrace(SurfaceBase first, SurfaceBase second,
      double[] parameters, TangencyAnalysis analysis, List<MarchingCurvePoints> retained,
      Dictionary<MarchingCurvePoints, AdaptiveTraceInversion> searches,
      HashSet<(double U1, double V1, double U2, double V2, double Tx, double Ty, double Tz, int Attempt)> attempts,
      List<MarchingPoint> freshStarts, MarchingSettings settings, AdaptiveIntersectionDiagnostics? diagnostics)
  {
    // A single direction cannot stand in for all branches at a crossing or an unresolved contact.
    if (analysis.Kind is not (TangencyClassification.Regular or TangencyClassification.RepeatedDirection)) return false;
    foreach (var existing in retained.ToArray())
    {
      if (CanSkipInitialPointsOnTrace(existing.Termination) || existing.Points.Count < 2 ||
          !DoesIntersectionTraceCoverCandidate(first, second, parameters, analysis, searches[existing], settings, diagnostics))
        continue;

      var recovered = RecoverIncompleteIntersectionTrace(first, second, existing, attempts, settings, diagnostics);
      if (!ReferenceEquals(existing, recovered))
      {
        retained.Remove(existing);
        searches.Remove(existing);
        RetainNonDuplicateIntersectionTraces(first, second, retained, searches, recovered, settings, diagnostics);
      }

      // Replacement can also be covered by a different, already completed trace.
      foreach (var trace in retained)
        if (CanSkipInitialPointsOnTrace(trace.Termination) &&
            DoesIntersectionTraceCoverCandidate(first, second, parameters, analysis, searches[trace], settings, diagnostics))
          return true;

      var incomplete = retained.FirstOrDefault(trace => !CanSkipInitialPointsOnTrace(trace.Termination) &&
          DoesIntersectionTraceCoverCandidate(first, second, parameters, analysis, searches[trace], settings, diagnostics));
      if (incomplete is null) return false;
      int priorStarts = 0;
      var candidate = MarchPoint(first, second, parameters, analysis.Directions[0]);
      foreach (var prior in freshStarts)
        if (searches[incomplete].TryFindCoveredTracePosition(first, second, prior, settings, out _, diagnostics))
        {
          priorStarts++;
          if (DoIntersectionPointsMatch(candidate, prior, settings))
          {
            if (diagnostics is not null) diagnostics.RecoveryCandidatesDeferred++;
            return true;
          }
        }
      if (priorStarts >= settings.MaximumFreshStartsPerIncompleteTrace)
      {
        if (diagnostics is not null) diagnostics.RecoveryCandidatesDeferred++;
        return true;
      }
      freshStarts.Add(candidate);
      if (diagnostics is not null) diagnostics.FreshRecoveryMarches++;
      return false;
    }
    return false;
  }

  /// <summary>
  /// Continues only failed ends. Each unchanged endpoint gets at most two attempts: a half-size
  /// initial step, then a quarter size step with twice the Newton iterations. Acceptance tolerances
  /// stay unchanged. The solve wide attempt and additional point limits bound recovery work.
  /// </summary>
  private static MarchingCurvePoints RecoverIncompleteIntersectionTrace(SurfaceBase first, SurfaceBase second,
      MarchingCurvePoints original,
      HashSet<(double U1, double V1, double U2, double V2, double Tx, double Ty, double Tz, int Attempt)> attempts,
      MarchingSettings settings, AdaptiveIntersectionDiagnostics? diagnostics)
  {
    var current = original;
    foreach (bool atStart in new[] { false, true })
      for (int attempt = 0; attempt < 2; attempt++)
      {
        var termination = atStart ? current.StartTermination : current.EndTermination;
        if (!CanRecoverIntersectionEndpoint(termination) || current.Termination == MarchingTermination.Closed)
          break;
        if (attempts.Count >= settings.MaximumEndpointRecoveryAttempts) return current;
        var endpoint = atStart ? current.Points[0] : current.Points[^1];
        var tangent = atStart ? endpoint.Tangent.Negate() : endpoint.Tangent;
        tangent = tangent.Normalize();
        if (!IsVectorFinite(tangent) || tangent.Norm() == 0) break;
        var key = (endpoint.U1, endpoint.V1, endpoint.U2, endpoint.V2,
            tangent.X, tangent.Y, tangent.Z, attempt);
        if (!attempts.Add(key)) continue;
        var extended = ContinueIntersectionTraceFromEndpoint(first, second, current, atStart, attempt, settings, diagnostics);
        if (!ReferenceEquals(current, extended)) current = extended;
      }
    return current;
  }

  /// <summary>Only correction failures, unresolved contacts and point limits are eligible for continuation.</summary>
  private static bool CanRecoverIntersectionEndpoint(MarchingTermination termination)
    => termination is MarchingTermination.CorrectionFailed or MarchingTermination.UnresolvedTangency or MarchingTermination.PointLimit;

  /// <summary>
  /// Keeps the accepted path as the marching prefix and extends it from one endpoint's UVs and
  /// outward tangent. Reversing the prefix permits start-end recovery without modifying old points.
  /// Closure uses the opposite end of the full prefix, never the recovery endpoint itself.
  /// Returns the original trace when no new verified point was accepted.
  /// </summary>
  private static MarchingCurvePoints ContinueIntersectionTraceFromEndpoint(SurfaceBase first, SurfaceBase second,
      MarchingCurvePoints original, bool atStart, int attempt, MarchingSettings settings,
      AdaptiveIntersectionDiagnostics? diagnostics)
  {
    var prefix = atStart ? ReverseIntersectionTracePoints(original.Points) : new List<MarchingPoint>(original.Points);
    var endpoint = prefix[^1];
    var parameters = new[] { endpoint.U1, endpoint.V1, endpoint.U2, endpoint.V2 };
    var analysis = ClassifyTangency(first, second, parameters[0], parameters[1], parameters[2], parameters[3],
        settings.ExactTangencyThreshold);
    if (analysis.Kind is not (TangencyClassification.Regular or TangencyClassification.RepeatedDirection)) return original;
    var recoverySettings = CreateEndpointRecoverySettings(settings, prefix.Count, attempt);
    long started = Stopwatch.GetTimestamp();
    var continuation = TraceMarch(first, second, parameters, 1, endpoint.Tangent, recoverySettings, analysis, prefix);
    if (diagnostics is not null)
    {
      long elapsed = Stopwatch.GetTimestamp() - started;
      diagnostics.EndpointRecoveryTicks += elapsed;
      diagnostics.MarchingTicks += elapsed;
      diagnostics.EndpointRecoveryAttempts++;
    }
    if (continuation.Points.Count <= prefix.Count) return original;
    if (diagnostics is not null)
    {
      diagnostics.EndpointRecoveryPointsAdded += continuation.Points.Count - prefix.Count;
      if (continuation.Termination is MarchingTermination.Boundary or MarchingTermination.Closed)
        diagnostics.RecoveredTraceEnds++;
    }
    var points = atStart ? ReverseIntersectionTracePoints(continuation.Points) : continuation.Points;
    if (continuation.Termination == MarchingTermination.Closed)
      return new(points, MarchingTermination.Closed);
    var startTermination = atStart ? continuation.Termination : original.StartTermination;
    var endTermination = atStart ? original.EndTermination : continuation.Termination;
    var combined = CanRecoverIntersectionEndpoint(startTermination) ? startTermination : endTermination;
    return new(points, combined) { StartTermination = startTermination, EndTermination = endTermination };
  }

  /// <summary>Copies a trace in reverse order with reversed tangents, leaving its stored samples untouched.</summary>
  private static List<MarchingPoint> ReverseIntersectionTracePoints(List<MarchingPoint> points)
    => points.AsEnumerable().Reverse().Select(point => new MarchingPoint(point.Surface1, point.Surface2,
        point.U1, point.V1, point.U2, point.V2, point.Du1, point.Dv1, point.Du2, point.Dv2,
        point.Point, point.Tangent.Negate()) { IsSharpKnot = point.IsSharpKnot }).ToList();

  /// <summary>Copies all acceptance settings; changes only the initial step and the recovery work limits.</summary>
  private static MarchingSettings CreateEndpointRecoverySettings(MarchingSettings source, int prefixCount, int attempt)
    => new()
    {
      ClosureTolerance = source.ClosureTolerance,
      DistanceTolerance = source.DistanceTolerance, MinimumStep = source.MinimumStep, MaximumStep = source.MaximumStep,
      InitialStep = Math.Max(source.MinimumStep, source.InitialStep * (attempt == 0 ? .5 : .25)),
      MaximumPoints = (int)Math.Min(int.MaxValue, (long)prefixCount + source.MaximumAdditionalRecoveryPoints),
      MaximumNewtonIterations = (int)Math.Min(int.MaxValue, (long)source.MaximumNewtonIterations * (attempt == 0 ? 1 : 2)),
      MaximumMarchStepAdjustmentAttempts = source.MaximumMarchStepAdjustmentAttempts,
      UseBoundaryFinishingCorrection = source.UseBoundaryFinishingCorrection,
      FilterDuplicateIntersectionTraces = source.FilterDuplicateIntersectionTraces,
      RecoverIncompleteIntersectionTraces = false,
      MaximumEndpointRecoveryAttempts = source.MaximumEndpointRecoveryAttempts,
      MaximumAdditionalRecoveryPoints = source.MaximumAdditionalRecoveryPoints,
      MaximumFreshStartsPerIncompleteTrace = source.MaximumFreshStartsPerIncompleteTrace,
      DuplicateTraceDistanceTolerance = source.DuplicateTraceDistanceTolerance,
      DuplicateTraceParameterTolerance = source.DuplicateTraceParameterTolerance,
      DuplicateTraceTangentAngle = source.DuplicateTraceTangentAngle,
      VerifyLocalTraceContinuation = source.VerifyLocalTraceContinuation,
      ReuseBoundaryIntersectionCurves = source.ReuseBoundaryIntersectionCurves,
      ReuseKnownBoundaryCandidates = source.ReuseKnownBoundaryCandidates,
      ShareBoundarySurfaceEvaluations = source.ShareBoundarySurfaceEvaluations,
      UseTraceBoundsRejection = source.UseTraceBoundsRejection,
      ReusePreviousTraceSegment = source.ReusePreviousTraceSegment,
      MaximumLocalCoverageStepAttempts = source.MaximumLocalCoverageStepAttempts,
      UseCurvatureStepControl = source.UseCurvatureStepControl, ChordTolerance = source.ChordTolerance,
      MidpointCheckStepThreshold = source.MidpointCheckStepThreshold, MaximumTangentTurn = source.MaximumTangentTurn,
      StepDiagnostics = source.StepDiagnostics,
      NearTangencyThreshold = source.NearTangencyThreshold, ExactTangencyThreshold = source.ExactTangencyThreshold
    };
}
