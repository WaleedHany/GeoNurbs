using GeoNurbs.Geometry.Vectors;
using GeoNurbs.Geometry.Curves.CurvesHelpers;
using Math = System.Math;
namespace GeoNurbs.Geometry.Curves.SplineCurves;
public class CubicBspLineInterpolationCurve : NURBSCurveBase
{
  // The constructor initializes frames before assigning weights; retain its derivative-only path.
  internal override bool SupportsCombinedEvaluation => GetType() == typeof(CubicBspLineInterpolationCurve) && Weights.Count == ControlPoints.Count;

  /// <summary>Shares spline basis and control-point work while retaining the original position and derivative domain rules.</summary>
  public override CurvePointEvaluation EvaluatePointAndDerivatives(double timeStamp,
      CurveDerivativeOrder order = CurveDerivativeOrder.First)
      => SupportsCombinedEvaluation ? EvaluateSplinePointAndDerivatives(timeStamp, order, rational: false, rationalPosition: true)
          : base.EvaluatePointAndDerivatives(timeStamp, order);

  public List<Vector3D> GivenPoints { get; set; }
  public double Domain { get; set; }
  /// <summary>
  /// Interpolation curve using 3rd degree Bspline cuve.
  /// </summary>
  /// <param name="givenPoints">Points to interpolate</param>
  /// <param name="parameterization">Parameterization Type</param>
  /// <remarks>
  /// Reference:
  /// 3-D Computer Graphics - A Mathematical Introduction with OpenGL. 
  /// Chapter: IX.12 Interpolating with B-splines
  /// </remarks>
  public CubicBspLineInterpolationCurve(List<Vector3D> givenPoints, Parameterization parameterization)
  {
    GivenPoints = givenPoints;
    Parameterization = parameterization;
    Degree = 3;
    Init();
    SetNormalsToCurve();
    Weights = ControlPoints.Select(_ => 1.0).ToList();
    EvaluatePoints();
  }

  private void Init()
  {
    Knots = Enumerable.Repeat(0.0, Degree).ToList();
    var parameters = KnotsHelpers.SetKnots(GivenPoints, Parameterization);
    if (parameters.Zip(parameters.Skip(1)).Any(pair => !(pair.Second > pair.First)))
      throw new ArgumentException("Curve interpolation requires positive parameter intervals; remove repeated adjacent points.", nameof(GivenPoints));
    Knots.AddRange(parameters);
    Knots.AddRange(Enumerable.Repeat(1.0, Degree));
    ControlPoints = SolveLinearSystem();
    DerivativeControlPoints = CalculateDerivativeControlPoints(1);
    SecondDerivativeControlPoints = CalculateDerivativeControlPoints(2);
    Domain = 1;
  }

  public override Vector3D CalculateTangent(double timeStamp) => EvaluateSpline(Math.Clamp(timeStamp, Knots[Degree], Knots[^(Degree + 1)]), 1, rational: false);

  public override Vector3D CalculateSecondDerivative(double timeStamp) => EvaluateSpline(Math.Clamp(timeStamp, Knots[Degree], Knots[^(Degree + 1)]), 2, rational: false);

  /// <summary>
  /// Get interpolated curve control points.
  /// </summary>
  /// <returns>
  /// List of control points for the interpolated curve
  /// </returns>
  /// <remarks>
  /// Reference:
  /// 3-D Computer Graphics - A Mathematical Introduction with OpenGL. 
  /// Chapter: IX.12 Interpolating with B-splines
  /// </remarks>
  private List<Vector3D> SolveLinearSystem()
  {
    int n = GivenPoints.Count - 1;
    var systemMatrix = new List<List<double>>();
    var firstRow = new List<double> { 1 };
    firstRow.AddRange(Enumerable.Repeat(0.0, n));
    systemMatrix.Add(firstRow);
    for (int i = 1; i <= n - 1; i++)
    {
      var row = new List<double>();
      for (int j = 0; j <= n; j++)
        row.Add(BlendingFunctions.CoxDeBoorBasisFunction(j + 1, Degree, Knots[i + Degree], Knots));
      systemMatrix.Add(row);
    }
    var lastRow = Enumerable.Repeat(0.0, n).ToList();
    lastRow.Add(1);
    systemMatrix.Add(lastRow);
    double betaPrimePrev = 1;
    double gammaPrev = 0;
    var qPrimePrev = GivenPoints[0];
    var upperDiagonalMatrix = new List<(double BetaPrime, double Gamma)>();
    var newQ = new List<Vector3D> { GivenPoints[0] };
    for (int i = 1; i <= n - 1; i++)
    {
      double alpha = systemMatrix[i][i - 1];
      double beta = systemMatrix[i][i];
      double gamma = systemMatrix[i][i + 1];
      double mi = alpha / betaPrimePrev;
      double betaPrime = beta - mi * gammaPrev;
      var qPrime = GivenPoints[i].Subtract(qPrimePrev.Multiply(mi));
      betaPrimePrev = betaPrime;
      gammaPrev = gamma;
      qPrimePrev = qPrime;
      newQ.Add(qPrime);
      upperDiagonalMatrix.Add((betaPrime, gamma));
    }

    var controlPoints = new Vector3D[n + 1];
    controlPoints[n] = GivenPoints[n];
    newQ.Add(GivenPoints[n]);

    for (int i = n - 1; i >= 1; i--)
      controlPoints[i] = newQ[i].Subtract(controlPoints[i + 1].Multiply(upperDiagonalMatrix[i - 1].Gamma))
          .Multiply(1 / upperDiagonalMatrix[i - 1].BetaPrime);
    controlPoints[0] = GivenPoints[0];
    var result = new List<Vector3D> { controlPoints[0] };
    result.AddRange(controlPoints);
    result.Add(controlPoints[^1]);
    return result;
  }
}