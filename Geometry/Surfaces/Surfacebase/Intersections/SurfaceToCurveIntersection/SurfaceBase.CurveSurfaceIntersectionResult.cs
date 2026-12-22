using System.Diagnostics;
using GeoNurbs.Geometry.Curves;
using GeoNurbs.Geometry.Vectors;

namespace GeoNurbs.Geometry.Surfaces;

public abstract partial class SurfaceBase
{
  /// <summary>Computes surface/curve intersections and returns both verified overlap curves and remaining point intersections.</summary>
  /// <param name="surface">Intersecting surface with a uniform or knot-distributed [0,1] Points grid, U as rows.</param>
  /// <param name="curve">Source curve with uniform [0,1] Points samples, including endpoints.</param>
  /// <param name="intersectionSettings">Optional positional, tangency and subdivision settings.</param>
  /// <param name="overlapSettings">Optional overlap verification and exact-extraction settings.</param>
  /// <returns>Complete geometry result. Overlap ranges refer to the input curve parameter.</returns>
  /// <remarks>
  /// Runs the existing curve/surface candidate search, retains each curve t and
  /// surface UV, and executes overlap verification once after the search completes.
  /// The input geometry is not split or mutated. Returned curves are independent
  /// exact subcurves; intermediate verification samples are not fitted or output.
  /// The internal overload also returns raw parameter correspondences. SSI uses
  /// a separate boundary helper to reuse prepared bounds with the same search.
  /// </remarks>
  public static CurveIntersectionResult FindSurfaceToCurveIntersections(SurfaceBase surface, CurveBase curve,
      CurveSurfaceIntersectionSettings? intersectionSettings = null, CurveOverlapSettings? overlapSettings = null)
    => FindSurfaceToCurveIntersections(surface, curve, out _, intersectionSettings, overlapSettings);

  /// <summary>Also returns raw curve-t and surface-UV hits for SSI, without repeating discovery.</summary>
  internal static CurveIntersectionResult FindSurfaceToCurveIntersections(SurfaceBase surface, CurveBase curve,
      out IReadOnlyList<CurveIntersectionParameterPoint> parameterPoints,
      CurveSurfaceIntersectionSettings? intersectionSettings = null, CurveOverlapSettings? overlapSettings = null)
  {
    if (surface is null) throw new ArgumentNullException(nameof(surface));
    if (curve is null) throw new ArgumentNullException(nameof(curve));
    var stageTimer = Stopwatch.StartNew();
    var hits = new List<(Vector3D Point, double U, double U1, double V1)>();
    FindSurfaceToCurveIntersectionBySubDivision(surface, curve, hits, intersectionSettings ?? DefaultCurveSurfaceSettings,
        0, 0, surface.Points.Count - 1, surface.Points.Count == 0 ? -1 : surface.Points[0].Count - 1,
        0, curve.Points.Count - 1);
    var discoveryTime = stageTimer.Elapsed;
    stageTimer.Restart();
    parameterPoints = hits.Select(hit => new CurveIntersectionParameterPoint(hit.Point, hit.U, hit.U1, hit.V1)).ToArray();
    var verified = CurveBase.ExtractVerifiedOverlapCurves(curve, surface, parameterPoints, overlapSettings);
    return new(verified.Overlaps.Select(overlap => overlap.Curve).ToArray(), verified.RemainingPoints, verified.Overlaps)
    { IsolatedPoints = verified.IsolatedPoints, Timings = new(discoveryTime, stageTimer.Elapsed) };
  }
}
