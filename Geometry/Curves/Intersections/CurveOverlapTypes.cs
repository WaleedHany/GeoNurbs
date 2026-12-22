using GeoNurbs.Geometry.Vectors;
using GeoNurbs.Geometry.Curves.SplineCurves;

namespace GeoNurbs.Geometry.Curves;

/// <summary>A 3D intersection with the source curve parameter and the second curve parameter or surface UV.</summary>
public readonly record struct CurveIntersectionParameterPoint(Vector3D Point, double CurveParameter,
    double SecondGeometryParameterU, double SecondGeometryParameterV = 0)
{
  /// <summary>Parameter on the second curve, for a curve/curve intersection.</summary>
  public double SecondCurveParameter => SecondGeometryParameterU;
  /// <summary>U on the surface, for a curve/surface intersection.</summary>
  public double SurfaceU => SecondGeometryParameterU;
  /// <summary>V on the surface, for a curve/surface intersection.</summary>
  public double SurfaceV => SecondGeometryParameterV;
}

/// <summary>An independent extracted curve and its original source parameter interval.</summary>
public sealed record CurveOverlapSegment(double StartParameter, double EndParameter, NURBSCurveBase Curve)
{
  /// <summary>Verified correspondences ordered by the original source curve parameter, including both extracted endpoints.</summary>
  /// <remarks>These are samples, not controls or a continuous parameter mapping. A closed curve keeps both endpoint parameters.</remarks>
  public IReadOnlyList<CurveIntersectionParameterPoint> ParameterPoints { get; init; } = Array.Empty<CurveIntersectionParameterPoint>();
}

/// <summary>Extracted overlap segments plus the original intersection points not covered by those segments.</summary>
public sealed record CurveOverlapPostProcessingResult(IReadOnlyList<CurveOverlapSegment> Overlaps,
    IReadOnlyList<Vector3D> RemainingPoints, bool SourceSupportsExactExtraction)
{
  /// <summary>Uncovered discovered correspondences in source parameter order, separate from overlap samples.</summary>
  public IReadOnlyList<CurveIntersectionParameterPoint> IsolatedPoints { get; init; } = Array.Empty<CurveIntersectionParameterPoint>();
}

/// <summary>Complete geometry output of a curve/curve or curve/surface solve: independent overlap curves and remaining point intersections.</summary>
/// <remarks>Contains geometric curves, not display tessellation. Overlaps retain their parameter ranges on the source curve.</remarks>
public sealed record CurveIntersectionResult(IReadOnlyList<NURBSCurveBase> Curves,
    IReadOnlyList<Vector3D> Points, IReadOnlyList<CurveOverlapSegment> Overlaps)
{
  /// <summary>Isolated point intersections with parameters on both input geometries, ordered by source curve parameter.</summary>
  /// <remarks>Points remains the spatially deduplicated geometry list. Different parameter pairs at one position may occur here.</remarks>
  public IReadOnlyList<CurveIntersectionParameterPoint> IsolatedPoints { get; init; } = Array.Empty<CurveIntersectionParameterPoint>();
  /// <summary>Optional per-stage durations; neither sampling nor display preparation is included.</summary>
  public CurveIntersectionTimings? Timings { get; init; }
}

/// <summary>Wall-clock durations for candidate discovery and overlap verification/extraction in one solve.</summary>
public sealed record CurveIntersectionTimings(TimeSpan Discovery, TimeSpan OverlapVerificationAndExtraction);

/// <summary>Explicit numerical verification settings; intermediate samples never become output geometry.</summary>
public sealed record CurveOverlapSettings
{
  /// <summary>Maximum verified positional separation in model units.</summary>
  public double PositionTolerance { get; init; } = 1e-7;
  /// <summary>Maximum cross-product magnitude for unit curve tangents, or tangent/normal dot magnitude.</summary>
  public double TangentAlignmentTolerance { get; init; } = 1e-5;
  /// <summary>Parameter tolerance for endpoint refinement, duplicate parameters and convergence.</summary>
  public double ParameterTolerance { get; init; } = 1e-10;
  /// <summary>Maximum new verification points in one post-processing call.</summary>
  public int MaximumVerificationPoints { get; init; } = 20000;
  /// <summary>Maximum local curve or surface inversion iterations.</summary>
  public int MaximumInversionIterations { get; init; } = 30;
  /// <summary>Maximum full/halved local correction trials.</summary>
  public int MaximumBacktrackingAttempts { get; init; } = 11;
  /// <summary>Dimensionless rank tolerance for local least-squares surface inversion.</summary>
  public double RelativeRankTolerance { get; init; } = 1e-12;
  /// <summary>Source parameter step when extending an overlap toward its boundaries.</summary>
  public double EndpointSearchStep { get; init; } = .05;
  /// <summary>Maximum extension and bisection steps per endpoint.</summary>
  public int MaximumEndpointSearchIterations { get; init; } = 64;
}
