using GeoNurbs.Geometry.Vectors;
using Math = System.Math;
namespace GeoNurbs.Geometry.Curves.BezierCurves;

/// <summary>
/// Uniform parameterization Catmull-Rom interpolation construction
/// </summary>
public class CatmullRomInterpolationCurve : BezierInterpolationBase
{
  public CatmullRomInterpolationCurve(List<Vector3D> controlPoints)
  {
    if (controlPoints.Count < 4) 
      throw new ArgumentException("Invalid number of control points");
    ControlPoints = controlPoints;
    Curves = new List<GeneralBezierCurve>();
    int n = ControlPoints.Count - 1;
    // Keep the source's final segment and endpoint indexing (i == n).
    for (int i = 0; i <= n; i++)
      Curves.Add(new GeneralBezierCurve(GetSegmentPoints((double)i / n).Points));
    EvaluatePoints();
  }

  protected override (double SegmentStamp, List<Vector3D> Points) GetSegmentPoints(double timeStamp)
  {
    int n = ControlPoints.Count - 1;
    int segmentIndex = (int)Math.Floor(timeStamp * n);
    double segmentStamp = timeStamp * n - segmentIndex;
    var p0 = ControlPoints[Math.Max(segmentIndex - 1, 0)];
    var p1 = ControlPoints[segmentIndex];
    var p2 = ControlPoints[Math.Min(segmentIndex + 1, n)];
    var p3 = ControlPoints[Math.Min(segmentIndex + 2, n)];
    return (segmentStamp, CalculateExtraControlPoints(p0, p1, p2, p3));
  }

  protected override (int SegmentIndex, double SegmentStamp) GetCurveIndex(double timeStamp)
  {
    int n = ControlPoints.Count - 1;
    int segmentIndex = (int)Math.Floor(timeStamp * n);
    return (segmentIndex, timeStamp * n - segmentIndex);
  }

  protected override double GetGlobalTimeStamp(double u, int curveIndex)
  {
    int n = ControlPoints.Count - 1;
    return (u + curveIndex) / n;
  }

  private List<Vector3D> CalculateExtraControlPoints(Vector3D p0, Vector3D p1, Vector3D p2, Vector3D p3)
  {
    var p1plus = p1.Add(p2.Subtract(p0).Multiply(1.0 / 6));
    var p2minus = p2.Subtract(p3.Subtract(p1).Multiply(1.0 / 6));
    return new List<Vector3D> { p1, p1plus, p2minus, p2 };
  }
}