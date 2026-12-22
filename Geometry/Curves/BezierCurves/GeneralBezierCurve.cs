using GeoNurbs.Geometry.Vectors;
using GeoNurbs.Geometry.Curves.CurvesHelpers;

namespace GeoNurbs.Geometry.Curves.BezierCurves;

public class GeneralBezierCurve : CurveBase
{
  public GeneralBezierCurve(List<Vector3D> controlPoints)
  {
    if (controlPoints.Count < 2)
      throw new ArgumentException("At least two control points are required for a Bezier curve.");
    ControlPoints = controlPoints;
    EvaluatePoints();
  }

  public override Vector3D Evaluate(double timeStamp)
  {
    int n = ControlPoints.Count - 1;
    var result = new Vector3D(0, 0, 0);
    for (int i = 0; i <= n; i++)
    {
      double blend = BlendingFunctions.BernsteinBasis(i, n, timeStamp);
      result = result.Add(ControlPoints[i].Multiply(blend));
    }
    return result;
  }

  public override Vector3D CalculateTangent(double timeStamp)
  {
    int n = ControlPoints.Count - 1;
    var derivative = new Vector3D(0, 0, 0);
    for (int i = 0; i <= n - 1; i++)
    {
      double factor = BlendingFunctions.BernsteinBasis(i, n - 1, timeStamp) * n;
      derivative = derivative.Add(ControlPoints[i + 1].Subtract(ControlPoints[i]).Multiply(factor));
    }
    return derivative;
  }

  public override Vector3D CalculateSecondDerivative(double timeStamp)
  {
    int n = ControlPoints.Count - 1;
    var derivative = new Vector3D(0, 0, 0);
    for (int i = 0; i <= n - 2; i++)
    {
      double factor = BlendingFunctions.BernsteinBasis(i, n - 2, timeStamp) * n * (n - 1);
      derivative = derivative.Add(ControlPoints[i + 2].Subtract(ControlPoints[i + 1].Multiply(2))
          .Add(ControlPoints[i]).Multiply(factor));
    }
    return derivative;
  }

  internal override bool SupportsCombinedEvaluation => GetType() == typeof(GeneralBezierCurve);

  /// <summary>Returns position and requested derivatives in one control-point loop, using the existing Bernstein formulas.</summary>
  public override CurvePointEvaluation EvaluatePointAndDerivatives(double timeStamp,
      CurveDerivativeOrder order = CurveDerivativeOrder.First)
  {
    if (!SupportsCombinedEvaluation) return base.EvaluatePointAndDerivatives(timeStamp, order);
    if (order is not (CurveDerivativeOrder.First or CurveDerivativeOrder.Second))
      throw new ArgumentOutOfRangeException(nameof(order));
    int n = ControlPoints.Count - 1;
    Vector3D point = Vector3D.Zero, tangent = Vector3D.Zero, second = Vector3D.Zero;
    for (int i = 0; i <= n; i++)
    {
      double blend = BlendingFunctions.BernsteinBasis(i, n, timeStamp);
      point = point.Add(ControlPoints[i].Multiply(blend));
      if (i < n)
      {
        double factor = BlendingFunctions.BernsteinBasis(i, n - 1, timeStamp) * n;
        tangent = tangent.Add(ControlPoints[i + 1].Subtract(ControlPoints[i]).Multiply(factor));
      }
      if (order == CurveDerivativeOrder.Second && i < n - 1)
      {
        double factor = BlendingFunctions.BernsteinBasis(i, n - 2, timeStamp) * n * (n - 1);
        second = second.Add(ControlPoints[i + 2].Subtract(ControlPoints[i + 1].Multiply(2))
            .Add(ControlPoints[i]).Multiply(factor));
      }
    }
    return new(point, tangent, second);
  }
}
