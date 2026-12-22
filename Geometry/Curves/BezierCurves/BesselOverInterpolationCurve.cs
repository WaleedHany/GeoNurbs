using GeoNurbs.Geometry.Vectors;
using GeoNurbs.Geometry.Curves.CurvesHelpers;
using Math = System.Math;

namespace GeoNurbs.Geometry.Curves.BezierCurves;

public class BesselOverInterpolationCurve : BezierInterpolationBase
{
  public Parameterization Parameterization { get; set; }

  /// <summary>
  /// Curve interpolation with Bezier model using Bessel-Overhauser method.
  /// This method uses the Bessel-Overhauser method to calculate the interior derivatives of
  /// the curve at the control points, which are then used to construct cubic Bezier segments that
  /// interpolate the given control points.
  /// </summary>
  /// <param name="controlPoints">Control points of the curve that the curve will interpolate</param>
  /// <param name="parameterization">Parameterization type</param>
  /// <remarks>
  /// Use chord-length parameterization or centripital parameterization.
  /// For chord-length parameterization, the knots ui are chosen so that ui+1 − ui
  /// is equal to ||pi+1 − pi ||. The idea is that the arclength of the curve between
  /// pi and pi+1 will be approximately proportional to the distance from pi
  /// to pi+1 and therefore approximately proportional to ui+1 − ui. If one views
  /// the parameter u as time, then, as u varies, the curve q(u) will be traversed at roughly a constant rate of speed.
  /// This implementation follows the book: 
  /// 3-D Computer Graphics - A Mathematical Introduction with OpenGL. 
  /// Chapter: VIII.15.2 Bessel-Overhauser splines
  /// </remarks>
  /// <exception cref="ArgumentException"></exception>
  public BesselOverInterpolationCurve(List<Vector3D> controlPoints,
      Parameterization parameterization = Parameterization.Centripetal)
  {
    if (controlPoints.Count < 4) throw new ArgumentException("Invalid number of control points");
    ControlPoints = controlPoints;
    Parameterization = parameterization;
    Knots = KnotsHelpers.SetKnots(ControlPoints, parameterization);
    Curves = new List<GeneralBezierCurve>();
    int n = ControlPoints.Count - 1;
    for (int i = 0; i <= n; i++)
      Curves.Add(new GeneralBezierCurve(GetSegmentPoints(Knots[i] + 1.0e-12).Points));
    EvaluatePoints();
  }

  private List<Vector3D> CalculateExtraControlPoints(Vector3D p0, Vector3D p1,
      Vector3D p2, Vector3D p3, double u0, double u1, double u2, double u3)
  {
    var v1Plus = p2.Subtract(p1).Multiply(1 / (u2 - u1)).CheckNotANumber();
    var v1Minus = p1.Subtract(p0).Multiply(1 / (u1 - u0)).CheckNotANumber();
    var v2Plus = p3.Subtract(p2).Multiply(1 / (u3 - u2)).CheckNotANumber();
    var v2Minus = p2.Subtract(p1).Multiply(1 / (u2 - u1)).CheckNotANumber();
    var velocity1 = v1Minus.Multiply(u2 - u1).Add(v1Plus.Multiply(u1 - u0)).Multiply(1 / (u2 - u0));
    var velocity2 = v2Minus.Multiply(u3 - u2).Add(v2Plus.Multiply(u2 - u1)).Multiply(1 / (u3 - u1));
    // TODO: CheckNotANumber does not cover subsequent divisions or Infinity.
    var p1plus = p1.Add(velocity1.Multiply((u2 - u1) / 3));
    var p2minus = p2.Subtract(velocity2.Multiply((u2 - u1) / 3));
    return new List<Vector3D> { p1, p1plus, p2minus, p2 };
  }

  protected override (double SegmentStamp, List<Vector3D> Points) GetSegmentPoints(double timeStamp)
  {
    int n = ControlPoints.Count - 1;
    var index = GetCurveIndex(timeStamp);
    var p0 = ControlPoints[Math.Max(index.SegmentIndex - 1, 0)];
    var p1 = ControlPoints[index.SegmentIndex];
    var p2 = ControlPoints[Math.Min(index.SegmentIndex + 1, n)];
    var p3 = ControlPoints[Math.Min(index.SegmentIndex + 2, n)];
    double u0 = Knots[Math.Max(index.SegmentIndex - 1, 0)];
    double u1 = Knots[index.SegmentIndex];
    double u2 = Knots[Math.Min(index.SegmentIndex + 1, n)];
    double u3 = Knots[Math.Min(index.SegmentIndex + 2, n)];
    return (index.SegmentStamp, CalculateExtraControlPoints(p0, p1, p2, p3, u0, u1, u2, u3));
  }

  protected override (int SegmentIndex, double SegmentStamp) GetCurveIndex(double timeStamp)
  {
    int n = ControlPoints.Count - 1;
    var knots = Knots.Select(k => k * n).ToList();
    double maxNumber = -1;
    int segmentIndex = 0;
    for (int i = 0; i < Knots.Count; i++)
      if (Knots[i] < timeStamp && Knots[i] > maxNumber)
      {
        maxNumber = Knots[i];
        segmentIndex = i;
      }
    int maxKnot = segmentIndex + 1 < Knots.Count - 1 ? segmentIndex + 1 : Knots.Count - 1;
    double segmentRatio = knots[maxKnot] - knots[segmentIndex];
    double segmentStamp = segmentRatio > 0 ? (timeStamp * n - knots[segmentIndex]) / segmentRatio : 0;
    return (segmentIndex, segmentStamp);
  }

  protected override double GetGlobalTimeStamp(double u, int curveIndex)
  {
    int n = ControlPoints.Count - 1;
    var knots = Knots.Select(k => k * n).ToList();
    int maxKnot = curveIndex + 1 < Knots.Count - 1 ? curveIndex + 1 : Knots.Count - 1;
    return (u * (knots[maxKnot] - knots[curveIndex]) + knots[curveIndex]) / n;
  }
}