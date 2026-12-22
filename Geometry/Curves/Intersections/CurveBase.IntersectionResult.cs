using GeoNurbs.Geometry.Vectors;
namespace GeoNurbs.Geometry.Curves;

public abstract partial class CurveBase
{
  /// <summary>
  /// Computes curve/curve intersections and returns both verified overlap curves and remaining point intersections.
  /// </summary>
  /// <param name="firstCurve">Source curve whose parameter defines the returned overlap ranges.</param>
  /// <param name="secondCurve">Other intersecting curve.</param>
  /// <param name="pointTolerance">Positional and duplicate tolerance for the existing subdivision search.</param>
  /// <param name="overlapSettings">Optional explicit overlap verification and extraction settings.</param>
  /// <returns>
  /// Complete geometry result, including independent extracted curves and unmerged point intersections.
  /// </returns>
  /// <remarks>
  /// Both Points lists must contain uniform [0,1] samples, including endpoints.
  /// Runs the existing subdivision/refinement search, retaining parameter pairs,
  /// then executes overlap verification and extraction exactly once after discovery.
  /// Verification samples remain temporary; returned curves preserve the original
  /// geometry by nonmutating splitting, with no fitting or graphics dependencies.
  /// Existing point-only subdivision methods remain available for low-level callers.
  /// </remarks>
  public static CurveIntersectionResult FindCurveIntersections(CurveBase firstCurve, CurveBase secondCurve,
      double pointTolerance = 1e-6, CurveOverlapSettings? overlapSettings = null)
  {
    if (firstCurve is null) throw new ArgumentNullException(nameof(firstCurve));
    if (secondCurve is null) throw new ArgumentNullException(nameof(secondCurve));
    var points = new List<Vector3D>();
    var parameterPoints = new List<CurveIntersectionParameterPoint>();
    var intervals = new List<(int Curve1StartIndex, int Curve1EndIndex, int Curve2StartIndex, int Curve2EndIndex)>();
    FindIntersectionBySubDivision(firstCurve, secondCurve, points, pointTolerance,
        0, firstCurve.Points.Count - 1, 0, secondCurve.Points.Count - 1, intervals, parameterPoints);

    var verified = ExtractVerifiedOverlapCurves(firstCurve, secondCurve, parameterPoints, overlapSettings);
    return new(verified.Overlaps.Select(overlap => overlap.Curve).ToArray(), verified.RemainingPoints, verified.Overlaps)
    { IsolatedPoints = verified.IsolatedPoints };
  }
}
