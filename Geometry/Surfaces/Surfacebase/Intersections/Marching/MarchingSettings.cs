namespace GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections.Marching;
/// <summary>Distances are in model units; parameter domains are [0,1].</summary>
public sealed class MarchingSettings
{
  public double DistanceTolerance { get; init; } = 1e-7;
  /// <summary>Maximum gap in model units for joining matching boundary ends. Zero disables this check.</summary>
  public double ClosureTolerance { get; init; } = 1e-5;
  public double InitialStep { get; init; } = .05;
  public double MinimumStep { get; init; } = 1e-5;
  public double MaximumStep { get; init; } = .2;
  /// <summary>Finish regular intersections at a verified domain boundary after a limited step fails. False restores the previous marching behavior.</summary>
  public bool UseBoundaryFinishingCorrection { get; init; } = true;
  /// <summary>Filter repeated traces before fitting. Set false to use the previous intersection dispatch unchanged.</summary>
  public bool FilterDuplicateIntersectionTraces { get; init; } = true;
  /// <summary>Recover failed ends before repeating a covered march. False restores the filtering-only workflow.</summary>
  public bool RecoverIncompleteIntersectionTraces { get; init; } = true;
  /// <summary>Maximum endpoint-continuation attempts across one surface intersection solve.</summary>
  public int MaximumEndpointRecoveryAttempts { get; init; } = 16;
  /// <summary>Additional accepted points allowed in each endpoint-continuation attempt.</summary>
  public int MaximumAdditionalRecoveryPoints { get; init; } = 256;
  /// <summary>Distinct fresh starts allowed on a still-incomplete covered branch after endpoint recovery.</summary>
  public int MaximumFreshStartsPerIncompleteTrace { get; init; } = 2;
  /// <summary>Maximum model-space distance when confirming trace coverage.</summary>
  public double DuplicateTraceDistanceTolerance { get; init; } = 1e-5;
  /// <summary>Maximum difference in each normalized surface parameter when confirming trace coverage.</summary>
  public double DuplicateTraceParameterTolerance { get; init; } = 1e-4;
  /// <summary>Maximum angle in radians between matching tangent lines; opposite traversal is allowed.</summary>
  public double DuplicateTraceTangentAngle { get; init; } = .05;
  /// <summary>Verify local continuation when UV extrema defeat the endpoint-range check. False restores the previous coverage test.</summary>
  public bool VerifyLocalTraceContinuation { get; init; } = true;
  /// <summary>Reuse verified boundary curves geometrically across parameter representations. False restores the previous boundary handling.</summary>
  public bool ReuseBoundaryIntersectionCurves { get; init; } = true;
  /// <summary>Reuse verified known-curve points before SSI boundary refinement. False restores the previous boundary search.</summary>
  public bool ReuseKnownBoundaryCandidates { get; init; } = true;
  /// <summary>Share a bounded target evaluation cache across SSI boundary preparation and searches. False restores separate caches.</summary>
  public bool ShareBoundarySurfaceEvaluations { get; init; } = true;
  /// <summary>Reject points outside all expanded trace segment boxes. False restores the full segment scan.</summary>
  public bool UseTraceBoundsRejection { get; init; } = true;
  /// <summary>Try the previous matching segment and its neighbours during whole-trace checks. False restores full lookups.</summary>
  public bool ReusePreviousTraceSegment { get; init; } = true;
  /// <summary>Maximum local prediction/correction attempts per ambiguous segment match, including rejected steps.</summary>
  public int MaximumLocalCoverageStepAttempts { get; init; } = 32;
  /// <summary>Enable curvature-guided growth and corrected-midpoint validation; false preserves the previous step logic.</summary>
  public bool UseCurvatureStepControl { get; init; } = true;
  /// <summary>Allowed corrected-midpoint deviation from a segment chord, in model units.</summary>
  public double ChordTolerance { get; init; } = .01;
  /// <summary>Keep a verified midpoint when its estimated cubic deviation exceeds this distance.
  /// Zero disables extra samples. This is a local estimate, not a global fitting guarantee.</summary>
  public double InterpolationTolerance { get; init; } = 5e-6;
  /// <summary>
  /// Skip eligible small-segment midpoint checks below this model-space length,
  /// capped by ChordTolerance. Zero checks every segment. This is a heuristic.
  /// </summary>
  public double MidpointCheckStepThreshold { get; init; } = .03;
  /// <summary>Maximum accepted tangent change per segment, in radians (strictly between zero and pi/2).</summary>
  public double MaximumTangentTurn { get; init; } = .3;
  /// <summary>Optional counters owned by this solve; do not share between concurrent solves.</summary>
  public MarchingStepDiagnostics? StepDiagnostics { get; init; }
  public double NearTangencyThreshold { get; init; } = .05;
  public double ExactTangencyThreshold { get; init; } = 1e-10;
  public int MaximumPoints { get; init; } = 2000;
  public int MaximumNewtonIterations { get; init; } = 30;
  public int MaximumMarchStepAdjustmentAttempts { get; init; } = 40;
}
