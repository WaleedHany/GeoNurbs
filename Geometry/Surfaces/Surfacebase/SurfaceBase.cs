using GeoNurbs.Geometry.Curves;
using GeoNurbs.Geometry.Lines;
using GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections;
using GeoNurbs.Geometry.Vectors;
using Math = System.Math;

namespace GeoNurbs.Geometry.Surfaces;

public abstract partial class SurfaceBase
{
  /// <summary>
  /// Converts a 3D tangent direction into the corresponding surface parameter
  /// rates (du, dv), satisfying tangentDirection = Su * du + Sv * dv.
  /// </summary>
  /// <param name="su">Surface partial derivative Su.</param>
  /// <param name="sv">Surface partial derivative Sv.</param>
  /// <param name="tangentDirection">A 3D direction in the surface tangent plane.</param>
  /// <param name="parameterDirection">
  /// The resulting parameter rates (du, dv), rather than a UV position.
  /// </param>
  /// <returns>
  /// True if finite parameter rates can be computed; otherwise false when
  /// the surface derivatives are degenerate or nearly linearly dependent.
  /// </returns>
  /// <remarks>
  /// Reference: Patrikalakis, Maekawa and Cho, Shape Interrogation for
  /// Computer Aided Design and Manufacturing, Section 6.3.2,
  /// Equations (6.30)–(6.32).
  /// https://web.mit.edu/hyperbook/Patrikalakis-Maekawa-Cho/node119.html
  /// </remarks>
  internal static bool GetSurfaceLocalUvDirection(
    Vector3D su, Vector3D sv, Vector3D tangentDirection, out Vector2D parameterDirection)
  {
    // Dot T = Su * du/dt + Sv * dv/dt with Su and Sv to get two equations.
    // The determinant is zero when the two surface directions are dependent.
    double uu = su.DotProduct(su);
    double uv = su.DotProduct(sv);
    double vv = sv.DotProduct(sv);
    double determinant = uu * vv - uv * uv;
    parameterDirection = new(0, 0);
    if (!double.IsFinite(determinant) || uu <= 0 || vv <= 0 || determinant <= uu * vv * 1e-14) return false;
    double tangentU = su.DotProduct(tangentDirection);
    double tangentV = sv.DotProduct(tangentDirection);
    parameterDirection = new((vv * tangentU - uv * tangentV) / determinant,
        (uu * tangentV - uv * tangentU) / determinant);
    return double.IsFinite(parameterDirection.X) && double.IsFinite(parameterDirection.Y);
  }

  /// <summary>Samples a grid for fixed-grid intersections. Keep the returned list intact when assigning Points.</summary>
  /// <remarks>Each nonempty knot span gets at least one cell. Set the AppContext switch
  /// Geometry.UseUniformIntersectionGrid to true before sampling to restore uniform grids and full extraction.</remarks>
  public List<List<Vector3D>> EvaluateIntersectionGrid(int subdivisionsU, int subdivisionsV)
  {
    if (this is NURBSSurfaceBase spline &&
        !(AppContext.TryGetSwitch("Geometry.UseUniformIntersectionGrid", out bool uniform) && uniform) &&
        TryGetGridContactHull(spline, out _))
      return spline.EvaluateKnotGrid(subdivisionsU, subdivisionsV);

    return EvaluateUniformGrid(subdivisionsU, subdivisionsV);
  }

  private static double GridU(List<List<Vector3D>> points, int i) =>
      points is IntersectionGrid grid ? grid.U[i] : (double)i / (points.Count - 1);

  private static double GridV(List<List<Vector3D>> points, int j) =>
      points is IntersectionGrid grid ? grid.V[j] : (double)j / (points[0].Count - 1);

  public double MaxDomain { get; set; } = 1 - 1.0e-15;
  public double MinDomain { get; set; } = 1.0e-15;
  public List<List<Vector3D>> ControlPoints { get; set; } = new();
  public List<List<Vector3D>> Points { get; set; } = new();
  public List<List<Vector3D>> PrecisePoints { get; set; } = new();

  public List<List<Vector3D>> PartialDerivativeControlPointsInU { get; set; } = new();
  public List<List<Vector3D>> PartialDerivativeControlPointsInV { get; set; } = new();
  public List<List<Vector3D>> PartialDerivativeControlPointsInUV { get; set; } = new();
  public List<List<Vector3D>> SecondPartialDerivativeControlPointsInU { get; set; } = new();
  public List<List<Vector3D>> SecondPartialDerivativeControlPointsInV { get; set; } = new();
  public List<List<Vector3D>> PartialDerivativeControlPointsInVU { get; set; } = new();
  public CurveBase? StartEdgeCurveU { get; set; }
  public CurveBase? EndEdgeCurveU { get; set; }
  public CurveBase? StartEdgeCurveV { get; set; }
  public CurveBase? EndEdgeCurveV { get; set; }

  public abstract Vector3D Evaluate(double u, double v);
  /// <summary>Returns the position and first derivatives; includes second derivatives when requested.</summary>
  /// <remarks>Uses the supplied UV pair and the evaluator's existing domain rules. CalculateNormal applies its own boundary clamp.</remarks>
  public abstract SurfacePointEvaluation EvaluatePointAndDerivatives(double u, double v,
      SurfaceDerivativeOrder order = SurfaceDerivativeOrder.First);
  public abstract void GetBorderCurves();
  // char represents the source's 'u' | 'v' literal union.
  public abstract List<Vector4D> GetIsoparametricCurveControlPoints(double fixedParam, char direction);
  public abstract CurveBase GetIsoParametricCurveInU(double v);
  public abstract CurveBase GetIsoParametricCurveInV(double u);

  /// <summary>Sample [0,1] in both directions, including endpoints, with U as rows.</summary>
  public virtual List<List<Vector3D>> EvaluateUniformGrid(int subdivisionsU, int subdivisionsV)
  {
    if (subdivisionsU <= 0) throw new ArgumentOutOfRangeException(nameof(subdivisionsU));
    if (subdivisionsV <= 0) throw new ArgumentOutOfRangeException(nameof(subdivisionsV));
    var grid = new List<List<Vector3D>>(subdivisionsU + 1);
    for (int i = 0; i <= subdivisionsU; i++)
    {
      var row = new List<Vector3D>(subdivisionsV + 1);
      double u = (double)i / subdivisionsU;
      for (int j = 0; j <= subdivisionsV; j++)
        row.Add(Evaluate(u, (double)j / subdivisionsV));
      grid.Add(row);
    }
    return grid;
  }

  protected List<List<Vector3D>> EvaluatePoints(int numberOfPoints = 100)
  {
    var points = new List<List<Vector3D>>();
    double increment = 1.0 / numberOfPoints;
    for (double i = 0; i <= 1.01; i += increment)
    {
      var row = new List<Vector3D>();
      for (double j = 0; j <= 1.01; j += increment) row.Add(Evaluate(i, j));
      points.Add(row);
    }
    return points;
  }

  public virtual (Vector3D Normal, Vector3D TangentU, Vector3D TangentV) CalculateNormal(double u, double v)
  {
    u = Math.Min(Math.Max(u, MinDomain), MaxDomain);
    v = Math.Min(Math.Max(v, MinDomain), MaxDomain);
    var sample = EvaluatePointAndDerivatives(u, v);
    return (sample.Normal, sample.TangentU, sample.TangentV);
  }

  /// <summary>
  /// 
  /// </summary>
  /// <param name="point"></param>
  /// <param name="startU"></param>
  /// <param name="startV"></param>
  /// <param name="endU"></param>
  /// <param name="endV"></param>
  /// <returns></returns>
  public (double U, double V) GetPointInversion(Vector3D point,
      double startU = 0, double startV = 0, double endU = 1, double endV = 1)
  {
    const double tolerance = 1.0e-8;
    int lengthU = Points.Count - 1;
    int lengthV = Points[0].Count - 1;
    int startIndexU = IntersectionGrid.LowerIndex((Points as IntersectionGrid)?.U, startU, lengthU);
    int startIndexV = IntersectionGrid.LowerIndex((Points as IntersectionGrid)?.V, startV, lengthV);
    int endIndexU = IntersectionGrid.LowerIndex((Points as IntersectionGrid)?.U, endU, lengthU);
    int endIndexV = IntersectionGrid.LowerIndex((Points as IntersectionGrid)?.V, endV, lengthV);
    var candidates = new List<(Vector3D Point, double U, double V)>();
    for (int row = startIndexU; row < endIndexU + .01; row++)
      for (int col = startIndexV; col < endIndexV + .01; col++)
        candidates.Add((Points[row][col], GridU(Points, row), GridV(Points, col)));
    candidates = candidates.OrderBy(p => p.Point.Subtract(point).DistanceSquared()).ToList();
    double u = candidates[0].U;
    double v = candidates[0].V;
    int i = 0;
    double uPrev = u;
    double vPrev = v;
    while (i <= 50)
    {
      (u, v) = CheckDomain(u, v);
      var difference = Evaluate(u, v).Subtract(point);
      double distance = difference.Norm();
      if (Math.Abs(distance) <= tolerance) break;
      var derivatives = EvaluatePointAndDerivatives(u, v);
      var su = derivatives.TangentU;
      var sv = derivatives.TangentV;
      double f = difference.DotProduct(su);
      double g = difference.DotProduct(sv);
      if (Math.Abs(f) / (su.Norm() * difference.Norm()) <= tolerance &&
          Math.Abs(g) / (sv.Norm() * difference.Norm()) <= tolerance) break;
      var secondDerivatives = EvaluatePointAndDerivatives(u, v, SurfaceDerivativeOrder.Second);
      var suu = secondDerivatives.DerivativeUU;
      var svv = secondDerivatives.DerivativeVV;
      var suv = secondDerivatives.DerivativeUV;
      double partialU = Math.Pow(su.Norm(), 2) + difference.DotProduct(suu);
      double partialV = Math.Pow(sv.Norm(), 2) + difference.DotProduct(svv);
      double partialUV = su.DotProduct(sv) + difference.DotProduct(suv);
      double partialVU = su.DotProduct(sv) + difference.DotProduct(suv);
      double res1 = -f + u * partialU + v * partialUV;
      double res2 = -g + u * partialVU + v * partialV;
      // TODO: Original elimination divides by partialUV and partialV;
      // a zero mixed term can fail even when the Hessian is invertible.
      uPrev = u;
      u = (res1 * partialV / partialUV - res2) / (partialU * partialV / partialUV - partialVU);
      vPrev = v;
      v = (-u * partialVU + res2) / partialV;
      if (su.Multiply(u - uPrev).Add(sv.Multiply(v - vPrev)).Norm() <= tolerance) break;
      i++;
    }
    // TODO: Supplied range bounds only select initial estimates; Newton updates use [0,1].
    return (u, v);
  }

  public List<(Vector3D Point, double U, double V, double Distance, bool Correct)> GetPlaneIntersection(PlaneEquation plane)
  {
    const double tolerance = 1.0e-6;
    double step = 0.015;
    var lengths = new List<double>();
    var points = new List<List<(Vector3D Point, double U, double V, double Distance, bool Correct)>>();
    for (int i = 0; i < Points.Count; i++)
    {
      var row = new List<(Vector3D Point, double U, double V, double Distance, bool Correct)>();
      for (int j = 0; j < Points[i].Count; j++)
      {
        var p = Points[i][j];
        // TODO: Original divides by Count rather than Count-1 here.
        row.Add((p, Points is IntersectionGrid ? GridU(Points, i) : (double)i / Points.Count,
            Points is IntersectionGrid ? GridV(Points, j) : (double)j / Points[i].Count,
            Math.Abs(PlaneEquation.GetDistanceBetweenPointAndPlane(p, plane)), true));
      }
      points.Add(row);
    }
    for (int i = 1; i < points.Count; i++)
      for (int j = 1; j < points[i].Count; j++)
      {
        lengths.Add(points[i][j].Point.Subtract(points[i][j - 1].Point).Norm());
        lengths.Add(points[i][j].Point.Subtract(points[i - 1][j].Point).Norm());
        lengths.Add(points[i][j].Point.Subtract(points[i - 1][j - 1].Point).Norm());
      }
    double maxLength = lengths.Count == 0 ? double.NegativeInfinity : lengths.Max();
    var allPoints = points.SelectMany(row => row).ToList();
    var pointsOnSurface = allPoints.Where(p => Math.Abs(p.Distance) <= tolerance).ToList();
    allPoints = allPoints.Where(p => p.Distance <= maxLength && p.Distance > tolerance).ToList();
    foreach (var p in allPoints)
    {
      double u = p.U;
      double v = p.V;
      int i = 0;
      var pointOnSurface = p.Point;
      while (i <= 50)
      {
        (u, v) = CheckDomain(u, v);
        var normal = CalculateNormal(u, v);
        var projectionPoint = PlaneEquation.GetPointProjectionOnPlane(pointOnSurface, plane);
        int signU = 1;
        int signV = 1;
        var projectionVector = projectionPoint.Subtract(pointOnSurface);
        if (projectionVector.DotProduct(normal.TangentU) < 0) signU = -1;
        if (projectionVector.DotProduct(normal.TangentV) < 0) signV = -1;
        var intersectionU = PlaneEquation.GetPointOfIntersectionBetweenLineAndPlane(
            new Line(pointOnSurface, Evaluate(u + step * signU, v)), plane);
        var intersectionV = PlaneEquation.GetPointOfIntersectionBetweenLineAndPlane(
            new Line(pointOnSurface, Evaluate(u, v + step * signV)), plane);
        var intersectionUV = PlaneEquation.GetPointOfIntersectionBetweenLineAndPlane(
            new Line(pointOnSurface, Evaluate(u + step * signU, v + step * signV)), plane);
        Vector3D? vectorU = intersectionU.HasValue ? pointOnSurface.Subtract(intersectionU.Value) : null;
        Vector3D? vectorV = intersectionV.HasValue ? pointOnSurface.Subtract(intersectionV.Value) : null;
        Vector3D? vectorUV = intersectionUV.HasValue ? pointOnSurface.Subtract(intersectionUV.Value) : null;
        if (!vectorU.HasValue && !vectorV.HasValue && !intersectionUV.HasValue)
        {
          // TODO: Source subtracts a position from projectionVector, which
          // is already a displacement, rather than checking its norm.
          if (projectionVector.Subtract(pointOnSurface).Norm() <= 1.0e-4)
            pointsOnSurface.Add((pointOnSurface, Round6(u), Round6(v), 1.0e-4, true));
          break;
        }
        var distances = new List<PointDistance>
                {
                    new(intersectionU, vectorU), new(intersectionV, vectorV), new(intersectionUV, vectorUV)
                }.Where(item => item.Point is not null && item.Vector.HasValue).OrderBy(item => item.Distance).ToList();
        var difference = distances[0].Vector!.Value;
        double distance = distances[0].Distance;
        if (distance <= tolerance)
        {
          pointsOnSurface.Add((pointOnSurface, Round6(u), Round6(v), distance, true));
          break;
        }
        var derivatives = EvaluatePointAndDerivatives(u, v);
        var su = derivatives.TangentU;
        var sv = derivatives.TangentV;
        double f = difference.DotProduct(su);
        double g = difference.DotProduct(sv);
        var secondDerivatives = EvaluatePointAndDerivatives(u, v, SurfaceDerivativeOrder.Second);
        var suu = secondDerivatives.DerivativeUU;
        var svv = secondDerivatives.DerivativeVV;
        var suv = secondDerivatives.DerivativeUV;
        double partialU = Math.Pow(su.Norm(), 2) + difference.DotProduct(suu);
        double partialV = Math.Pow(sv.Norm(), 2) + difference.DotProduct(svv);
        double partialUV = su.DotProduct(sv) + difference.DotProduct(suv);
        double res1 = -f + u * partialU + v * partialUV;
        double res2 = -g + u * partialUV + v * partialV;
        u = (res1 * partialV / partialUV - res2) / (partialU * partialV / partialUV - partialUV);
        v = (-u * partialUV + res2) / partialV;
        pointOnSurface = Evaluate(u, v);
        i++;
      }
    }
    // TS indexOf compares object identity. Its original filter does not remove
    // equal-valued results created separately, so no value-based Distinct is added.
    return pointsOnSurface.ToList();
  }

  private (double U, double V) CheckDomain(double u, double v)
  {
    if (u <= 0) u = MinDomain;
    else if (u >= 1) u = MaxDomain;
    if (v <= 0) v = MinDomain;
    else if (v >= 1) v = MaxDomain;
    return (u, v);
  }


  // List adaptation of Matrix.TransposeMatrix, preserving its rectangular-grid assumption.
  protected static List<List<T>> TransposeGrid<T>(List<List<T>> matrix)
  {
    var result = new List<List<T>>();
    for (int column = 0; column < matrix[0].Count; column++)
      result.Add(matrix.Select(row => row[column]).ToList());
    return result;
  }

  private static double Round6(double value) => Math.Round(value, 6, MidpointRounding.AwayFromZero);

  public (double U, double V, Vector3D Point, double Distance) ClosestPoint(Vector3D point, int candidateCount = 5)
  {
    int lengthU = Points.Count - 1;
    int lengthV = Points[0].Count - 1;
    var candidates = new List<(double U, double V, double Distance)>();
    for (int i = 0; i <= lengthU; i++)
      for (int j = 0; j <= lengthV; j++)
        candidates.Add((GridU(Points, i), GridV(Points, j), Points[i][j].Subtract(point).DistanceSquared()));
    candidates = candidates.OrderBy(p => p.Distance).ToList();
    double bestDistance = double.MaxValue;
    double bestU = 0;
    double bestV = 0;
    int count = Math.Min(candidateCount, candidates.Count);
    for (int i = 0; i < count; i++)
    {
      var candidate = candidates[i];
      var inversion = GetPointInversion(point, Math.Max(0, candidate.U - .1), Math.Max(0, candidate.V - .1),
          Math.Min(1, candidate.U + .1), Math.Min(1, candidate.V + .1));
      double distance = Evaluate(inversion.U, inversion.V).Subtract(point).Norm();
      if (distance < bestDistance) { bestDistance = distance; bestU = inversion.U; bestV = inversion.V; }
    }
    // TODO: Nonpositive candidateCount returns the origin parameter with MaxValue distance.
    return (bestU, bestV, Evaluate(bestU, bestV), bestDistance);
  }
}
