using GeoNurbs.Geometry.Vectors;
using GeoNurbs.Geometry.Lines;
using GeoNurbs.Geometry.Curves.CurvesHelpers;
using Math = System.Math;

namespace GeoNurbs.Geometry.Curves;

public abstract partial class CurveBase
{
  public List<Vector3D> Points { get; set; } = new();
  public List<Vector3D> ControlPoints { get; set; } = new();
  public List<double> Knots { get; set; } = new();
  public List<Vector3D> DerivativeControlPoints { get; set; } = new();
  public List<Vector3D> SecondDerivativeControlPoints { get; set; } = new();
  public List<(Vector3D Tangent, Vector3D Normal, Vector3D BNormal)> BaseNormals { get; set; } = new();

  public abstract Vector3D Evaluate(double timeStamp);
  public abstract Vector3D CalculateTangent(double timeStamp);
  public abstract Vector3D CalculateSecondDerivative(double timeStamp);

  /// <summary>Returns C(u), C'(u), and optionally C''(u), without caching the result.</summary>
  /// <param name="timeStamp">Curve parameter, using the same domain rules as the existing methods.</param>
  /// <param name="order">First includes position and tangent; Second also includes the second derivative.</param>
  /// <remarks>Custom curves retain their existing virtual methods. Spline and Bezier implementations share work where possible.</remarks>
  public virtual CurvePointEvaluation EvaluatePointAndDerivatives(double timeStamp,
      CurveDerivativeOrder order = CurveDerivativeOrder.First)
  {
    if (order is not (CurveDerivativeOrder.First or CurveDerivativeOrder.Second))
      throw new ArgumentOutOfRangeException(nameof(order));
    return new(Evaluate(timeStamp), CalculateTangent(timeStamp),
        order == CurveDerivativeOrder.Second ? CalculateSecondDerivative(timeStamp) : Vector3D.Zero);
  }

  // Lets the existing refinement proxy combine missing quantities without repeating
  // calls to custom curves that implement only the original single-quantity methods.
  internal virtual bool SupportsCombinedEvaluation => false;

  // NURBS already computes lower orders while evaluating a higher derivative.
  // Polynomial Bezier derivatives do not require position, so do not force it when it is already known.
  internal virtual bool CanShareDerivativeOrders => false;


  protected void EvaluatePoints(int numberOfPoints = 100, double startU = 0, double endU = 1)
  {
    if (numberOfPoints <= 0) throw new ArgumentOutOfRangeException(nameof(numberOfPoints));
    if (!double.IsFinite(startU) || !double.IsFinite(endU) || startU < 0 || endU > 1 || startU > endU)
      throw new ArgumentOutOfRangeException(nameof(startU));
    Points = new List<Vector3D>();
    // Keep 1/numberOfPoints spacing, but never sample beyond endU.
    for (int index = 0; ; index++)
    {
      double u = startU + (double)index / numberOfPoints;
      if (u >= endU) break;
      Points.Add(Evaluate(u));
    }
    Points.Add(Evaluate(endU));
  }

  protected List<double> GetIntermidiateKnots(int n, int degree, List<Vector3D> controlPoints,
      Parameterization parameterization = Parameterization.Centripetal, int startIndex = 1, int aditional = 0)
  {
    var initialKnots = KnotsHelpers.SetKnots(controlPoints, parameterization);
    var knots = new List<double>();
    for (int i = startIndex; i <= n - degree + aditional; i++)
    {
      double knot = 0;
      for (int j = i; j <= i + degree - 1; j++) knot += initialKnots[j];
      knots.Add(knot / degree);
    }
    return knots;
  }

  protected void SetNormalsToCurve()
  {
    BaseNormals.Clear();
    bool useCombinedEvaluation = CanShareDerivativeOrders;
    // Built-in fused evaluators can share the two derivative orders. Custom overrides
    // retain the original lazy calls, including the zero-tangent early return.
    var initial = useCombinedEvaluation ? EvaluatePointAndDerivatives(0, CurveDerivativeOrder.Second) : default;
    var tangentAtZero = useCombinedEvaluation ? initial.Tangent : CalculateTangent(0);
    if (!(tangentAtZero.Norm() > 0) || !double.IsFinite(tangentAtZero.Norm())) return;
    var secondDerivativeAtZero = useCombinedEvaluation ? initial.SecondDerivative : CalculateSecondDerivative(0);
    Vector3D bNormal;
    Vector3D normal;
    // Collinear first and second derivatives cannot define a curvature frame.
    if (secondDerivativeAtZero.IsAlmostEqualTo(new Vector3D(0, 0, 0)) ||
        !double.IsFinite(secondDerivativeAtZero.Norm()) ||
        tangentAtZero.Normalize().CrossProduct(secondDerivativeAtZero.Normalize()).Norm() <= 1e-12)
    {
      var zRef = tangentAtZero.Normalize().CrossProduct(Vector3D.ZDirection).Norm() <= 1e-12
          ? Vector3D.XDirection : Vector3D.ZDirection;
      bNormal = zRef.CrossProduct(tangentAtZero).Normalize();
      normal = bNormal.CrossProduct(tangentAtZero).Normalize();
    }
    else
    {
      bNormal = tangentAtZero.CrossProduct(secondDerivativeAtZero).Normalize();
      normal = bNormal.CrossProduct(tangentAtZero).Normalize();
    }
    // Match the Normal cross Tangent convention already used by GetNormal and later frames.
    BaseNormals.Add((tangentAtZero.Normalize(), normal, normal.CrossProduct(tangentAtZero.Normalize()).Normalize()));
    for (int i = 1; i <= 20; i++)
    {
      double u = i / 20.0;
      var tangent = CalculateTangent(u).Normalize();
      if (!(tangent.Norm() > 0) || !double.IsFinite(tangent.Norm())) { BaseNormals.Clear(); return; }
      normal = BaseNormals[i - 1].Normal.Subtract(
          tangent.Multiply(BaseNormals[i - 1].Normal.DotProduct(tangent))).Normalize();
      if (!(normal.Norm() > 0) || !double.IsFinite(normal.Norm()))
      {
        var reference = tangent.CrossProduct(Vector3D.ZDirection).Norm() <= 1e-12
            ? Vector3D.XDirection : Vector3D.ZDirection;
        normal = reference.CrossProduct(tangent).CrossProduct(tangent).Normalize();
      }
      BaseNormals.Add((tangent, normal, normal.CrossProduct(tangent).Normalize()));
    }
  }

  public (Vector3D Tangent, Vector3D Normal, Vector3D BNormal) GetNormal(double u)
  {
    if (!double.IsFinite(u) || u < 0 || u > 1) throw new ArgumentOutOfRangeException(nameof(u));
    if (BaseNormals.Count == 0) throw new InvalidOperationException("Curve frames must be initialized before calling GetNormal.");
    int i = (int)Math.Floor(u * (BaseNormals.Count - 1));
    var t = CalculateTangent(u).Normalize();
    if (!(t.Norm() > 0) || !double.IsFinite(t.Norm()))
      throw new InvalidOperationException("The tangent cannot define a regular curve frame.");
    var normal = BaseNormals[i].Normal.Subtract(t.Multiply(BaseNormals[i].Normal.DotProduct(t))).Normalize();
    if (!(normal.Norm() > 0) || !double.IsFinite(normal.Norm()))
    {
      var reference = t.CrossProduct(Vector3D.ZDirection).Norm() <= 1e-12 ? Vector3D.XDirection : Vector3D.ZDirection;
      normal = reference.CrossProduct(t).CrossProduct(t).Normalize();
    }
    return (t, normal, normal.CrossProduct(t).Normalize());
  }

  /// <summary>
  /// Point projection on a curve if the given point is not on the curve, 
  /// getting the closest point on the curve to the given point with its parameter.
  /// If the given point is on the curve, the corresponding parameters will be returned.
  /// </summary>
  /// <param name="point">Point to locate or project onto the curve.</param>
  /// <param name="startU">Start of the parameter search interval.</param>
  /// <param name="endU">End of the parameter search interval.</param>
  /// <param name="tolerance">
  /// Positional tolerance in model units.
  /// </param>
  /// <returns>
  /// The resulting curve point, its parameter U, and the squared distance
  /// to the supplied point.
  /// </returns>
  /// <remarks>
  /// Reference: Piegl and Tiller, The NURBS Book, second edition,
  /// Section 6.1, pp. 230–232, Equations (6.3)–(6.4).
  /// Newton refinement solves C'(u) dot (C(u) - point) = 0.
  /// Parameters are clamped to the search interval, and both endpoints
  /// are checked. A single starting estimate is refined, so the result
  /// is not guaranteed to be the global closest point.
  /// </remarks>
  public virtual (Vector3D PointOnCurve, double U, double Distance) GetPointInversion(
      Vector3D point, double startU = 0, double endU = 1, double tolerance = 1.0e-6)
  {
    const double derivativeTolerance = 1.0e-6;
    const double denominatorTolerance = 1.0e-12;
    if (!double.IsFinite(startU) || !double.IsFinite(endU) || startU < 0 || endU > 1 || startU > endU)
      throw new ArgumentOutOfRangeException(nameof(startU));
    if (!double.IsFinite(tolerance) || tolerance <= 0) throw new ArgumentOutOfRangeException(nameof(tolerance));
    if (!double.IsFinite(point.X) || !double.IsFinite(point.Y) || !double.IsFinite(point.Z))
      throw new ArgumentException("The point must be finite.", nameof(point));
    double toleranceSquared = tolerance * tolerance;
    int lengthU = Points.Count > 1 ? Points.Count - 1 : 100;
    var pointsListed = new List<(Vector3D Point, double U)>();

    for (int index = 0; index <= lengthU; index++)
    {
      double parameter = index == lengthU ? endU : startU + (endU - startU) * index / lengthU;
      pointsListed.Add((Evaluate(parameter), parameter));
    }
    var points = pointsListed.OrderBy(p => p.Point.Subtract(point).DistanceSquared()).ToList();
    double u = points[0].U;
    int i = 0;
    double uPrev = 1;
    var pointOnCurve = new Vector3D(0, 0, 0);
    double distance = 0;
    while (i <= 100)
    {
      pointOnCurve = Evaluate(u);
      var difference = pointOnCurve.Subtract(point);
      distance = difference.DistanceSquared();
      if (Math.Abs(distance) <= toleranceSquared) break;
      var derivative = CalculateTangent(u);
      double derivativeNorm = derivative.Norm();
      if (!(derivativeNorm > 0) || !double.IsFinite(derivativeNorm) || !double.IsFinite(distance)) break;
      if (i != 0 && derivative.Multiply(u - uPrev).Norm() <= derivativeTolerance) break;
      var secondDerivative = CalculateSecondDerivative(u);
      double derivativeNormSquared = derivative.DistanceSquared();
      double funcU = derivative.DotProduct(difference);
      double secondTerm = secondDerivative.DotProduct(difference);
      double funcUprime = secondTerm + derivativeNormSquared;
      if (!double.IsFinite(funcU) || !double.IsFinite(funcUprime) ||
          Math.Abs(funcUprime) <= denominatorTolerance * (Math.Abs(secondTerm) + derivativeNormSquared)) break;

      if (Math.Abs(funcU / derivativeNorm / Math.Sqrt(distance)) <= derivativeTolerance) break;
      uPrev = u;
      double next = uPrev - funcU / funcUprime;
      if (!double.IsFinite(next)) break;
      u = Math.Clamp(next, startU, endU);
      i++;
    }
    pointOnCurve = Evaluate(u);
    distance = pointOnCurve.Subtract(point).DistanceSquared();
    // A constrained closest point may be at either exact interval endpoint.
    foreach (double endpoint in new[] { startU, endU })
    {
      var candidate = Evaluate(endpoint);
      double squared = candidate.Subtract(point).DistanceSquared();
      if (squared < distance) { u = endpoint; pointOnCurve = candidate; distance = squared; }
    }
    if (!double.IsFinite(distance)) throw new InvalidOperationException("Point inversion did not produce a finite result.");
    return (pointOnCurve, u, distance);
  }

  public List<(Vector3D Point, double U, double DistanceToPrevious)> GetPointsOnCurve(double step)
  {
    if (!double.IsFinite(step) || step <= 0 || step > 1 || 1 / step >= int.MaxValue)
      throw new ArgumentOutOfRangeException(nameof(step));
    var points = new List<(Vector3D Point, double U, double DistanceToPrevious)> { 
      (Evaluate(0), 0, 0) 
    };

    for (int index = 1; ; index++)
    {
      double i = index * step;
      if (i >= 1) break;
      var p = Evaluate(i);
      points.Add((p, i, Math.Abs(p.Subtract(points[^1].Point).Norm())));
    }
    var endPoint = Evaluate(1);
    points.Add((endPoint, 1, endPoint.GetDistance(points[^1].Point)));
    return points;
  }

  public List<(Vector3D Point, double U, double DistanceToPlane)> GetPlaneIntersection(
      PlaneEquation plane, List<(Vector3D Point, double U, double DistanceToPrevious)>? curvePoints = null, int maxItterations = 500)
  {
    if (plane is null) throw new ArgumentNullException(nameof(plane));
    bool useCombinedEvaluation = CanShareDerivativeOrders;
    const double tolerance = 1.0e-10;
    const double denominatorTolerance = 1.0e-12;
    double step = 0.04;
    var pointsTemp = curvePoints ?? new List<(Vector3D Point, double U, double DistanceToPrevious)>();
    if (pointsTemp.Count == 0) pointsTemp = GetPointsOnCurve(step);
    var lengths = new List<double>();
    var points = new List<(Vector3D Point, double U, double DistanceToPlane)>();
    foreach (var point in pointsTemp)
    {
      lengths.Add(point.DistanceToPrevious);
      points.Add((point.Point, point.U,
          Math.Abs(PlaneEquation.GetDistanceBetweenPointAndPlane(point.Point, plane))));
    }
    double maxLength = lengths.Max() / 2;
    var pointsOnCurve = points.Where(p => Math.Abs(p.DistanceToPlane) <= tolerance).ToList();
    points = points.Where(p => p.DistanceToPlane <= maxLength && p.DistanceToPlane > tolerance).ToList();
    foreach (var p in points)
    {
      double u = p.U;
      int i = 0;
      double uPrev = 1;
      var pointOnCurve = p.Point;
      while (i <= maxItterations)
      {
        if (u <= 0) u = 0;
        else if (u >= 1) u = 1;
        var p1 = PlaneEquation.GetPointOfIntersectionBetweenLineAndPlane(
            new Line(pointOnCurve, Evaluate(Math.Clamp(u + step, 0, 1))), plane);
        var p2 = PlaneEquation.GetPointOfIntersectionBetweenLineAndPlane(
            new Line(pointOnCurve, Evaluate(Math.Clamp(u - step, 0, 1))), plane);
        var p3 = PlaneEquation.GetPointProjectionOnPlane(pointOnCurve, plane);
        var pointOnPlane = p1 ?? p2 ?? p3;
        var difference = pointOnCurve.Subtract(pointOnPlane);
        double distance = difference.Norm();
        if (Math.Abs(distance) <= tolerance)
        {
          pointsOnCurve.Add((pointOnCurve, u, distance));
          break;
        }
        var derivatives = useCombinedEvaluation ? EvaluatePointAndDerivatives(u, CurveDerivativeOrder.Second) : default;
        var derivative = useCombinedEvaluation ? derivatives.Tangent : CalculateTangent(u);
        var secondDerivative = useCombinedEvaluation ? derivatives.SecondDerivative : CalculateSecondDerivative(u);
        double derivativeNormSquared = derivative.DistanceSquared();
        double funcU = derivative.DotProduct(difference);
        double secondTerm = secondDerivative.DotProduct(difference);
        double funcUprime = secondTerm + derivativeNormSquared;
        if (!double.IsFinite(funcU) || !double.IsFinite(funcUprime) ||
            Math.Abs(funcUprime) <= denominatorTolerance * (Math.Abs(secondTerm) + derivativeNormSquared)) break;
        uPrev = u;
        double next = uPrev - funcU / funcUprime;
        if (!double.IsFinite(next)) break;
        u = Math.Clamp(next, 0, 1);
        pointOnCurve = Evaluate(u);
        i++;
      }
    }
    var distinct = new List<(Vector3D Point, double U, double DistanceToPlane)>();
    foreach (var intersection in pointsOnCurve)
      if (!distinct.Exists(existing => existing.Point.GetDistance(intersection.Point) <= tolerance))
        distinct.Add(intersection);
    return distinct;
  }

  public List<(Vector3D Point, double U, double DistanceToLine)> CurveLineIntersection(
      Line line, List<(Vector3D Point, double U, double DistanceToPrevious)>? curvePoints = null,
      Vector3D? normal = null)
  {
    if (line is null) throw new ArgumentNullException(nameof(line));
    if (line.Length == 0) throw new ArgumentException("The line must have distinct endpoints.", nameof(line));
    var addingVector = normal ?? Vector3D.XDirection;
    if (line.Vector.Normalize().CrossProduct(addingVector.Normalize()).Norm() <= 1e-12)
      addingVector = line.Vector.Normalize().CrossProduct(Vector3D.ZDirection).Norm() <= 1e-12
          ? Vector3D.XDirection : Vector3D.ZDirection;
    var plane = PlaneEquation.CreateEquationFromThreePointsOnPlane(
        line.StartPoint, line.EndPoint, line.StartPoint.Add(addingVector));
    return GetPlaneIntersection(plane, curvePoints)
        .Where(p => line.IsPointOnLine(p.Point))
        .Select(p => (Point: p.Point, U: p.U, DistanceToLine: p.Point.GetDistance(line.StartPoint + line.Vector *
            Math.Clamp((p.Point - line.StartPoint).DotProduct(line.Vector) / line.Vector.DistanceSquared(), 0, 1)))).ToList();
  }
}