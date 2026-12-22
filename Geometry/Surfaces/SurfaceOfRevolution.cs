using GeoNurbs.Geometry.Curves.SplineCurves;
using GeoNurbs.Geometry.Lines;
using GeoNurbs.Geometry.Vectors;
using Math = System.Math;
namespace GeoNurbs.Geometry.Surfaces;
public class SurfaceOfRevolution : NURBSSurfaceBase
{
  public double StartAngle { get; set; }
  public double EndAngle { get; set; }
  public double Angle { get; set; }
  public int NumberOfArcs { get; set; }
  public double DeltaAngle { get; set; }
  public Vector3D Origin { get; set; }
  public Line Line { get; set; }
  public NURBSCurveBase CurveV { get; set; }

  public SurfaceOfRevolution(double startAngle, double endAngle, Line line, NURBSCurveBase curve)
  {
    if (line is null) throw new ArgumentNullException(nameof(line));
    if (curve is null) throw new ArgumentNullException(nameof(curve));
    if (!(line.Length > 0) || !double.IsFinite(line.Length))
      throw new ArgumentException("The revolution axis must have a finite, nonzero length.", nameof(line));
    StartAngle = startAngle;
    EndAngle = endAngle;
    if (EndAngle < StartAngle) EndAngle = 360 * Math.PI / 180 + EndAngle;
    // TODO: Original uses the unadjusted endAngle argument after changing EndAngle.
    Angle = endAngle - startAngle;
    if (Angle <= 90 * Math.PI / 180) NumberOfArcs = 1;
    else if (Angle <= 180 * Math.PI / 180) NumberOfArcs = 2;
    else if (Angle <= 270 * Math.PI / 180) NumberOfArcs = 3;
    else NumberOfArcs = 4;
    DeltaAngle = Angle / NumberOfArcs;
    Line = line;
    Origin = line.StartPoint;
    CurveV = curve;
    Parameterization = curve.Parameterization;
    GetCurveProperties(curve);
    foreach (var point in curve.ControlPoints) ControlPoints.Add(CalculateCircleControlPoints(point));
    CalculateKnotsInU();
    CalculateWeights();
    CalculateControlPoints4D();
    PartialDerivativeControlPointsInU = CalculateDerivativeControlPointsInU(1);
    SecondPartialDerivativeControlPointsInU = CalculateDerivativeControlPointsInU(2);
    PartialDerivativeControlPointsInV = CalculateDerivativeControlPointsInV(1);
    SecondPartialDerivativeControlPointsInV = CalculateDerivativeControlPointsInV(2);
    PartialDerivativeControlPointsInUV = CalculateDerivativeControlPointsInUV(1, 1);
    PartialDerivativeControlPointsInVU = CalculateDerivativeControlPointsInVU(1, 1);
    Points = EvaluatePoints();
    PrecisePoints = EvaluatePoints(100);
  }

  private void GetCurveProperties(NURBSCurveBase curve)
  {
    DegreeV = curve.Degree;
    KnotsV = curve.Knots;
    WeightsV = curve.Weights;
    if (WeightsV.Count == 0 || WeightsV.Count != curve.ControlPoints.Count)
      WeightsV = curve.ControlPoints.Select(_ => 1.0).ToList();
  }

  /// <summary>
  /// Builds the quadratic arc control row for one profile control, including a zero-radius pole.
  /// </summary>
  /// <remarks>
  /// Let O be the projection onto the axis, X=P-O and Y=X cross axisUnit,
  /// retaining the existing revolution orientation. A rotated endpoint is
  /// O+X*cos(angle)+Y*sin(angle). The intermediate control at the half-arc
  /// angle is O+(X*cos(midAngle)+Y*sin(midAngle))/cos(DeltaAngle/2),
  /// the intersection of the two endpoint tangents for a nonzero radius.
  /// Using radial vectors directly avoids tangent-plane construction and
  /// radius normalization. When P is on the axis, X=Y=0 and every control
  /// in the row is O; the required 2*NumberOfArcs+1 row size is preserved.
  /// A pole has a singular surface parameterization, but is valid geometry.
  /// </remarks>
  private List<Vector3D> CalculateCircleControlPoints(Vector3D point)
  {
    var projectedOrigin = GeoNurbs.Geometry.Lines.Line.ProjectPointOntoLine(point, Line);
    var radialX = point.Subtract(projectedOrigin);
    var radialY = radialX.CrossProduct(Line.Vector.Normalize());
    double halfArcCosine = Math.Cos(DeltaAngle / 2);
    var controlPoints = new List<Vector3D>(2 * NumberOfArcs + 1)
        {
            projectedOrigin.Add(radialX.Multiply(Math.Cos(StartAngle)))
                .Add(radialY.Multiply(Math.Sin(StartAngle)))
        };
    for (int arc = 0; arc < NumberOfArcs; arc++)
    {
      double middleAngle = StartAngle + (arc + .5) * DeltaAngle;
      double endAngle = StartAngle + (arc + 1) * DeltaAngle;
      controlPoints.Add(projectedOrigin
          .Add(radialX.Multiply(Math.Cos(middleAngle) / halfArcCosine))
          .Add(radialY.Multiply(Math.Sin(middleAngle) / halfArcCosine)));
      controlPoints.Add(projectedOrigin.Add(radialX.Multiply(Math.Cos(endAngle)))
          .Add(radialY.Multiply(Math.Sin(endAngle))));
    }
    return controlPoints;
  }

  /* Previous tangent-plane construction retained for comparison/reverting.
  private List<Vector3D> CalculateCircleControlPoints(Vector3D point)
  {
      var controlPoints = new List<Vector3D>();
      var projectedOrigin = GeoNurbs.Geometry.Lines.Line.ProjectPointOntoLine(point, Line);
      var vectorX = point.Subtract(projectedOrigin);
      double radius = vectorX.Norm();
      var vectorY = vectorX.Normalize().CrossProduct(Line.Vector).Normalize().Multiply(radius);
      // TODO: Points on the axis or a zero-length axis create degenerate tangent planes.
      var startPoint = projectedOrigin.Add(vectorX.Normalize().Multiply(radius * Math.Cos(StartAngle)))
          .Add(vectorY.Normalize().Multiply(radius * Math.Sin(StartAngle)));
      var startTangent = vectorX.Normalize().Multiply(-Math.Sin(StartAngle))
          .Add(vectorY.Normalize().Multiply(Math.Cos(StartAngle)));
      controlPoints.Add(startPoint);
      int index = 0;
      double angle = StartAngle;
      var planeNormal = projectedOrigin.Subtract(startPoint).CrossProduct(startTangent).CrossProduct(startTangent);
      var firstPlane = new PlaneEquation(startPoint, planeNormal.Normalize());
      for (int i = 1; i <= NumberOfArcs; i++)
      {
          angle += DeltaAngle;
          var point2 = projectedOrigin.Add(vectorX.Normalize().Multiply(radius * Math.Cos(angle)))
              .Add(vectorY.Normalize().Multiply(radius * Math.Sin(angle)));
          var tangent2 = vectorX.Normalize().Multiply(-Math.Sin(angle))
              .Add(vectorY.Normalize().Multiply(Math.Cos(angle)));
          var intersection = PlaneEquation.GetPointOfIntersectionBetweenVectorAndPlane(
              new Line(point2, point2.Add(tangent2.Normalize())), firstPlane);
          if (intersection.HasValue) { controlPoints.Add(intersection.Value); controlPoints.Add(point2); }
          if (i <= NumberOfArcs)
          {
              startPoint = point2;
              startTangent = tangent2;
              planeNormal = projectedOrigin.Subtract(startPoint).CrossProduct(startTangent).CrossProduct(startTangent);
              firstPlane = new PlaneEquation(startPoint, planeNormal.Normalize());
          }
          index += 2;
      }
      return controlPoints;
  }

  */

  private void CalculateKnotsInU()
  {
    int count = 2 * NumberOfArcs + 1;
    KnotsU = Enumerable.Repeat(0.0, 3).ToList();
    if (NumberOfArcs == 2) KnotsU.AddRange(new[] { .5, .5 });
    if (NumberOfArcs == 3) KnotsU.AddRange(new[] { 1.0 / 3, 1.0 / 3, 2.0 / 3, 2.0 / 3 });
    if (NumberOfArcs == 4) KnotsU.AddRange(new[] { .25, .25, .5, .5, .75, .75 });
    KnotsU.AddRange(Enumerable.Repeat(1.0, 3));
    // TODO: General subarcs require cos(DeltaAngle/2), not a fixed 90-degree weight.
    for (int i = 0; i < count; i++) WeightsU.Add(i % 2 == 0 ? 1 : Math.Sqrt(2) / 2);
  }

  private void CalculateWeights()
  {
    foreach (double weight in WeightsV) Weights.Add(WeightsU.Select(u => u * weight).ToList());
  }
}
