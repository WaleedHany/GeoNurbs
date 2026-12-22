using GeoNurbs.Geometry.Vectors;
using GeoNurbs.Geometry.Curves.CurvesHelpers;
namespace GeoNurbs.Geometry.Curves.BezierCurves;

public class CubicBezierCurve : CurveBase
{
  public CubicBezierCurve(List<Vector3D> points)
  {
    ControlPoints = points;
    EvaluatePoints();
  }

  public override Vector3D Evaluate(double timeStamp)
  {
    if (ControlPoints.Count < 4)
      throw new InvalidOperationException("Insufficient control points to calculate a cubic Bezier curve.");

    double u = 1 - timeStamp;
    double tt = timeStamp * timeStamp;
    double uu = u * u;
    double uuu = uu * u;
    double ttt = tt * timeStamp;
    return ControlPoints[0].Multiply(uuu)
        .Add(ControlPoints[1].Multiply(3 * uu * timeStamp))
        .Add(ControlPoints[2].Multiply(3 * u * tt))
        .Add(ControlPoints[3].Multiply(ttt));
  }

  public override Vector3D CalculateTangent(double timeStamp)
  {
    if (ControlPoints.Count < 4)
      throw new InvalidOperationException("Insufficient control points to calculate tangent vector for a cubic Bezier curve.");
    double u = 1 - timeStamp;
    double tt = timeStamp * timeStamp;
    double uu = u * u;
    return ControlPoints[0].Multiply(-3 * uu)
        .Add(ControlPoints[1].Multiply(3 * uu - 6 * u * timeStamp))
        .Add(ControlPoints[2].Multiply(6 * u * timeStamp - 3 * tt))
        .Add(ControlPoints[3].Multiply(3 * tt));
  }

  public override Vector3D CalculateSecondDerivative(double timeStamp)
  {
    int n = ControlPoints.Count - 2;
    var derivative = new Vector3D(0, 0, 0);
    for (int i = 0; i < n; i++)
    {
      double factor = BlendingFunctions.BernsteinBasis(i, n - 2, timeStamp) * n * (n - 1);
      derivative = derivative.Add(ControlPoints[i + 2].Subtract(ControlPoints[i + 1].Multiply(2))
          .Add(ControlPoints[i]).Multiply(factor));
    }
    return derivative;
  }

  internal override bool SupportsCombinedEvaluation => GetType() == typeof(CubicBezierCurve);

  /// <summary>Shares the cubic powers for position and tangent; keeps the existing second-derivative formula.</summary>
  public override CurvePointEvaluation EvaluatePointAndDerivatives(double timeStamp,
      CurveDerivativeOrder order = CurveDerivativeOrder.First)
  {
    if (!SupportsCombinedEvaluation) return base.EvaluatePointAndDerivatives(timeStamp, order);
    if (order is not (CurveDerivativeOrder.First or CurveDerivativeOrder.Second))
      throw new ArgumentOutOfRangeException(nameof(order));
    if (ControlPoints.Count < 4)
      throw new InvalidOperationException("Insufficient control points to calculate a cubic Bezier curve.");
    double u = 1 - timeStamp, tt = timeStamp * timeStamp, uu = u * u;
    double uuu = uu * u, ttt = tt * timeStamp;
    var point = ControlPoints[0].Multiply(uuu)
        .Add(ControlPoints[1].Multiply(3 * uu * timeStamp))
        .Add(ControlPoints[2].Multiply(3 * u * tt))
        .Add(ControlPoints[3].Multiply(ttt));
    var tangent = ControlPoints[0].Multiply(-3 * uu)
        .Add(ControlPoints[1].Multiply(3 * uu - 6 * u * timeStamp))
        .Add(ControlPoints[2].Multiply(6 * u * timeStamp - 3 * tt))
        .Add(ControlPoints[3].Multiply(3 * tt));
    // Preserve the original method's coefficients, including its current second-derivative convention.
    return new(point, tangent, order == CurveDerivativeOrder.Second ? CalculateSecondDerivative(timeStamp) : Vector3D.Zero);
  }
}
