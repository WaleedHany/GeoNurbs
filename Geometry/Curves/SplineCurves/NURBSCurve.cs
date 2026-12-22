using GeoNurbs.Geometry.Vectors;
using GeoNurbs.Geometry.Curves.CurvesHelpers;

namespace GeoNurbs.Geometry.Curves.SplineCurves;

public class NURBSCurve : NURBSCurveBase
{
  internal override bool SupportsCombinedEvaluation => GetType() == typeof(NURBSCurve);

  /// <summary>Shares spline basis and control-point work while retaining the original position and derivative domain rules.</summary>
  public override CurvePointEvaluation EvaluatePointAndDerivatives(double timeStamp,
      CurveDerivativeOrder order = CurveDerivativeOrder.First)
      => SupportsCombinedEvaluation ? EvaluateSplinePointAndDerivatives(timeStamp, order)
          : base.EvaluatePointAndDerivatives(timeStamp, order);

  /// <summary>
  /// Creates a rational B-spline using the selected automatic knot distribution, unless explicit knots are supplied.
  /// </summary>
  public NURBSCurve(List<Vector3D> controlPoints, int degree = 3,
      List<double>? weights = null, List<double>? knots = null, bool calculateDerivatives = true,
      Parameterization parameterization = Parameterization.Centripetal)
      : this(controlPoints, degree, weights, knots, calculateDerivatives, true, parameterization)
  {
  }

  /// <summary>
  /// Builds temporary exact geometry without evaluating an unused sample cache.
  /// </summary>
  /// <remarks>
  /// The public constructor keeps its existing eager-sampling behavior. 
  /// Internal split/clone callers initialize only retained output caches.
  /// </remarks>
  internal NURBSCurve(List<Vector3D> controlPoints, int degree, List<double>? weights,
      List<double>? knots, bool calculateDerivatives, bool initializeSampleCache)
      : this(controlPoints, degree, weights, knots, calculateDerivatives, initializeSampleCache, Parameterization.Centripetal)
  {}

  private NURBSCurve(List<Vector3D> controlPoints, int degree, List<double>? weights,
      List<double>? knots, bool calculateDerivatives, bool initializeSampleCache, Parameterization parameterization)
  {
    Parameterization = parameterization;
    ControlPoints = controlPoints;
    Weights = weights ?? new List<double>();
    if (Weights.Count == 0 || Weights.Count != ControlPoints.Count)
      Weights = ControlPoints.Select(_ => 1.0).ToList();
    Degree = degree;
    if (knots is null || knots.Count == 0)
    {
      Knots = KnotsHelpers.CreateClampedKnots(KnotsHelpers.SetKnots(ControlPoints, parameterization), Degree);
    }
    else Knots = knots;
    if (calculateDerivatives)
    {
      DerivativeControlPoints = CalculateDerivativeControlPoints(1);
      SecondDerivativeControlPoints = CalculateDerivativeControlPoints(2);
      SetNormalsToCurve();
    }
    if (initializeSampleCache) EvaluatePoints();
  }

  public override Vector3D CalculateTangent(double timeStamp) => base.CalculateTangent(timeStamp);

  public override Vector3D CalculateSecondDerivative(double timeStamp) => base.CalculateSecondDerivative(timeStamp);
}