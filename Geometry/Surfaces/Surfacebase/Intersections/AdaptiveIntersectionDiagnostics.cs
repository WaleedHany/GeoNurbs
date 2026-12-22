using GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections.Marching;
using System.Diagnostics;

namespace GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections;

public sealed class AdaptiveIntersectionDiagnostics
{
  internal long InitialIntersectionSearchTicks, SampleOrderingTicks, InitialEstimateSetupTicks, DuplicateCheckTicks, MarchingTicks, ResultFittingTicks;
  internal long BezierBoundsTicks;
  internal long EndpointRecoveryTicks;
  public int EndpointRecoveryAttempts { get; internal set; }
  public int EndpointRecoveryPointsAdded { get; internal set; }
  public int RecoveredTraceEnds { get; internal set; }
  public int FreshRecoveryMarches { get; internal set; }
  public int RecoveryCandidatesDeferred { get; internal set; }
  /// <summary>Time in endpoint continuation, also included in MarchingTime.</summary>
  public TimeSpan EndpointRecoveryTime => FromTicks(EndpointRecoveryTicks);
  internal readonly Dictionary<MarchingTermination, int> Terminations = new();

  public int ControlBoxRejections { get; internal set; }
  public int PaddedBoxRejections { get; internal set; }
  public int BezierBoxTests { get; internal set; }
  public int BezierBoxRejections { get; internal set; }
  public double? FlatnessTolerance { get; internal set; }
  public int PairsDeferredForFlatness { get; internal set; }
  public int USplits { get; internal set; }
  public int VSplits { get; internal set; }
  public int PairsQueuedAtLimit { get; internal set; }
  public int PairsUnresolvedAtDepthLimit { get; internal set; }
  public int InitialIntersectionPointsChecked { get; internal set; }
  public int InitialIntersectionPointsSkipped { get; internal set; }
  public int MarchesStarted { get; internal set; }
  public int RepeatedTrialsSkipped { get; internal set; }
  public int RefinementPointEvaluationsReused { get; internal set; }
  public int DuplicateCorrectionsAttempted { get; internal set; }
  /// <summary>Local continuation checks attempted after an endpoint UV-range rejection.</summary>
  public int LocalCoverageAttempts { get; internal set; }
  public int LocalCoverageStepAttempts { get; internal set; }
  public int LocalCoverageMatches { get; internal set; }
  internal long LocalCoverageTicks;
  /// <summary>Time in local continuation verification, included in DuplicateCheckTime.</summary>
  public TimeSpan LocalCoverageTime => FromTicks(LocalCoverageTicks);
  /// <summary>Whole-trace coverage comparisons performed before NURBS fitting.</summary>
  public int TraceCoverageChecks { get; internal set; }
  /// <summary>Covered traces discarded or replaced before NURBS fitting.</summary>
  public int DuplicateTracesDiscarded { get; internal set; }
  public IReadOnlyDictionary<MarchingTermination, int> TraceTerminations => Terminations;

  public IntersectionRefinementDiagnostics SuccessfulRefinements { get; } = new();
  public IntersectionRefinementDiagnostics FailedRefinements { get; } = new();

  public TimeSpan InitialIntersectionSearchTime => FromTicks(InitialIntersectionSearchTicks);
  public TimeSpan SampleOrderingTime => FromTicks(SampleOrderingTicks);
  public TimeSpan InitialEstimateSetupTime => FromTicks(InitialEstimateSetupTicks);
  public TimeSpan BezierBoundsTime => FromTicks(BezierBoundsTicks);
  public TimeSpan TraversalTime => FromTicks(InitialIntersectionSearchTicks - SampleOrderingTicks - InitialEstimateSetupTicks
      - BezierBoundsTicks - SuccessfulRefinements.ElapsedTicks - FailedRefinements.ElapsedTicks);
  public TimeSpan DuplicateCheckTime => FromTicks(DuplicateCheckTicks);
  public TimeSpan MarchingTime => FromTicks(MarchingTicks);
  public TimeSpan ResultFittingTime => FromTicks(ResultFittingTicks);

  internal static TimeSpan FromTicks(long ticks) => TimeSpan.FromSeconds((double)ticks / Stopwatch.Frequency);
}

public sealed class IntersectionRefinementDiagnostics
{
  internal long ElapsedTicks;
  public int Attempts { get; private set; }
  public int NewtonIterations { get; private set; }
  public int TrialSteps { get; private set; }
  public TimeSpan Time => AdaptiveIntersectionDiagnostics.FromTicks(ElapsedTicks);

  internal void Record(long ticks, int iterations, int trialSteps)
  {
    ElapsedTicks += ticks;
    Attempts++;
    NewtonIterations += iterations;
    TrialSteps += trialSteps;
  }
}
