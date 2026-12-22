namespace GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections.Marching;
public sealed record MarchingCurvePoints(List<MarchingPoint> Points, MarchingTermination Termination)
{
  /// <summary>
  /// Reason tracing stopped at Points[0], after merging the two orientations.
  /// </summary>
  public MarchingTermination StartTermination { get; init; } = Termination;
  /// <summary>
  /// Reason tracing stopped at Points[^1], after merging the two orientations.
  /// </summary>
  public MarchingTermination EndTermination { get; init; } = Termination;
}
public enum MarchingTermination
{
  Closed,
  Boundary,
  IsolatedContact,
  UnresolvedTangency,
  CorrectionFailed,
  PointLimit,
  InvalidInitialIntersectionPoint
}