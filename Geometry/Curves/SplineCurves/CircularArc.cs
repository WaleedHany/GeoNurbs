using GeoNurbs.Geometry.Vectors;
using GeoNurbs.Geometry.Lines;
using Math = System.Math;

namespace GeoNurbs.Geometry.Curves.SplineCurves;

public class CircularArc : NURBSCurveBase
{
  internal override bool SupportsCombinedEvaluation => GetType() == typeof(CircularArc);

  /// <summary>Shares spline basis and control-point work while retaining the original position and derivative domain rules.</summary>
  public override CurvePointEvaluation EvaluatePointAndDerivatives(double timeStamp,
      CurveDerivativeOrder order = CurveDerivativeOrder.First)
      => SupportsCombinedEvaluation ? EvaluateSplinePointAndDerivatives(timeStamp, order)
          : base.EvaluatePointAndDerivatives(timeStamp, order);

  public double Angle { get; set; }
  public int NumberOfArcs { get; set; }
  public double DeltaAngle { get; set; }
  public Vector3D VectorX { get; set; }
  public Vector3D VectorY { get; set; }
  public Vector3D Origin { get; set; }
  public double RadiusX { get; set; }
  public double RadiusY { get; set; }
  public double StartAngle { get; set; }
  public double EndAngle { get; set; }

  public CircularArc(Vector3D origin, Vector3D xDirectionPoint, Vector3D yDirectionPoint,
      double startAngle, double endAngle)
  {
    Origin = origin;
    VectorX = xDirectionPoint.Subtract(origin);
    var yVector = yDirectionPoint.Subtract(origin);
    VectorY = VectorX.CrossProduct(yVector).Normalize().CrossProduct(VectorX).Normalize().Multiply(yVector.Norm());
    RadiusX = VectorX.Norm();
    RadiusY = VectorY.Norm();
    StartAngle = startAngle;
    EndAngle = endAngle;
    if (EndAngle < StartAngle) EndAngle = 360 * Math.PI / 180 + EndAngle;

    Angle = EndAngle - startAngle;
    if (Angle <= 90 * Math.PI / 180) NumberOfArcs = 1;
    else if (Angle <= 180 * Math.PI / 180) NumberOfArcs = 2;
    else if (Angle <= 270 * Math.PI / 180) NumberOfArcs = 3;
    else NumberOfArcs = 4;
    DeltaAngle = Angle / NumberOfArcs;
    var startPoint = Origin.Add(VectorX.Normalize().Multiply(RadiusX * Math.Cos(startAngle)))
        .Add(VectorY.Normalize().Multiply(RadiusY * Math.Sin(startAngle)));

    var startTangent = VectorX.Normalize().Multiply(-Math.Sin(startAngle))
        .Add(VectorY.Normalize().Multiply(Math.Cos(startAngle)));
    ControlPoints.Add(startPoint);
    int index = 0;
    double angle = StartAngle;
    var firstTangentPlaneNormal = origin.Subtract(startPoint).CrossProduct(startTangent).CrossProduct(startTangent);
    var firstTangentPlane = new PlaneEquation(startPoint, firstTangentPlaneNormal.Normalize());
    for (int i = 1; i <= NumberOfArcs; i++)
    {
      angle += DeltaAngle;
      var point2 = Origin.Add(VectorX.Normalize().Multiply(RadiusX * Math.Cos(angle)))
          .Add(VectorY.Normalize().Multiply(RadiusY * Math.Sin(angle)));
      var tangent2 = VectorX.Normalize().Multiply(-Math.Sin(angle))
          .Add(VectorY.Normalize().Multiply(Math.Cos(angle)));
      var intersectionPoint = PlaneEquation.GetPointOfIntersectionBetweenVectorAndPlane(
          new Line(point2, point2.Add(tangent2.Normalize())), firstTangentPlane);
      if (intersectionPoint.HasValue)
      {
        ControlPoints.Add(intersectionPoint.Value);
        ControlPoints.Add(point2);
      }
      // TODO: A missing intersection leaves inconsistent knot/weight/control-point counts.
      if (i <= NumberOfArcs)
      {
        startPoint = point2;
        startTangent = tangent2;
        var tangentPlaneNormal = origin.Subtract(startPoint).CrossProduct(startTangent).CrossProduct(startTangent);
        firstTangentPlane = new PlaneEquation(startPoint, tangentPlaneNormal.Normalize());
      }
      index += 2;
    }
    int numberOfKnots = 2 * NumberOfArcs + 1;
    Knots = Enumerable.Repeat(0.0, 3).ToList();
    if (NumberOfArcs == 2) Knots.AddRange(new[] { 1.0 / 2, 1.0 / 2 });
    if (NumberOfArcs == 3) Knots.AddRange(new[] { 1.0 / 3, 1.0 / 3, 2.0 / 3, 2.0 / 3 });
    if (NumberOfArcs == 4) Knots.AddRange(new[] { 1.0 / 4, 1.0 / 4, 1.0 / 2, 1.0 / 2, 3.0 / 4, 3.0 / 4 });
    Knots.AddRange(Enumerable.Repeat(1.0, 3));
    for (int i = 0; i < numberOfKnots; i++)
      Weights.Add(i % 2 == 0 ? 1 : Math.Cos(DeltaAngle / 2));
    DerivativeControlPoints = CalculateDerivativeControlPoints(1);
    SecondDerivativeControlPoints = CalculateDerivativeControlPoints(2);
    SetNormalsToCurve();
    EvaluatePoints();
  }

  public override Vector3D CalculateTangent(double timeStamp) => base.CalculateTangent(timeStamp);

  public override Vector3D CalculateSecondDerivative(double timeStamp) => base.CalculateSecondDerivative(timeStamp);
}