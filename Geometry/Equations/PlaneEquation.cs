using GeoNurbs.Geometry.Lines;
using GeoNurbs.Geometry.Vectors;
/// <summary>
/// Plane equation: A*x + B*y + C*z = D.
/// </summary>
public sealed class PlaneEquation
{
  // Plane equation: A*x + B*y + C*z = D.
  public double A { get; private set; }
  public double B { get; private set; }
  public double C { get; private set; }
  public double D { get; private set; }

  public Vector3D Origin { get; private set; }
  public Vector3D Normal { get; }
  public Vector3D U { get; }
  public Vector3D V { get; }

  public const double Tolerance = 1.0e-8;

  public PlaneEquation(Vector3D origin, Vector3D normal)
  {
    double length = normal.Norm();

    if (length == 0 || double.IsNaN(length) || double.IsInfinity(length))
      throw new ArgumentException(
          "The normal must be finite and nonzero.", nameof(normal));

    Origin = origin;
    Normal = normal;

    A = normal.X;
    B = normal.Y;
    C = normal.Z;
    D = origin.DotProduct(normal);

    AdjustComponents();

    Vector3D unitNormal = normal.Normalize();

    // Choose the axis least aligned with the normal.
    double x = Math.Abs(unitNormal.X);
    double y = Math.Abs(unitNormal.Y);
    double z = Math.Abs(unitNormal.Z);

    Vector3D helper = x <= y && x <= z
        ? Vector3D.XDirection
        : y <= z
            ? Vector3D.YDirection
            : Vector3D.ZDirection;

    U = unitNormal.CrossProduct(helper).Normalize();
    V = unitNormal.CrossProduct(U).Normalize();
  }

  public void AdjustComponents()
  {
    double commonFactor = 0;

    foreach (double component in new[] { A, B, C })
    {
      if (Math.Abs(component) >= Tolerance && (commonFactor == 0 || Math.Abs(component) < Math.Abs(commonFactor)))
        commonFactor = component;
    }
    if (commonFactor == 0)
      commonFactor = Math.Abs(A) >= Math.Abs(B) && Math.Abs(A) >= Math.Abs(C) ?
        A : Math.Abs(B) >= Math.Abs(C) ? B : C;

    A /= commonFactor;
    B /= commonFactor;
    C /= commonFactor;
    D /= commonFactor;
  }

  public static PlaneEquation CreateEquationFromThreePointsOnPlane(
      Vector3D p1,
      Vector3D p2,
      Vector3D p3,
      Vector3D? refNormal = null)
  {
    Vector3D normal = (p1 - p2).Normalize()
        .CrossProduct((p1 - p3).Normalize());

    if (normal.Norm() <= Tolerance)
      throw new ArgumentException(
          "The points must be distinct and noncollinear.");

    if (refNormal.HasValue &&
        refNormal.Value.DotProduct(normal) < 0)
    {
      normal = normal.Negate();
    }

    return new PlaneEquation(p1, normal);
  }

  /// <summary>
  /// Offset along the direction of the adjusted equation coefficients.
  /// </summary>
  /// <param name="plane">Reference plane</param>
  /// <param name="distance">Offset distance</param>
  /// <returns></returns>
  public static PlaneEquation CreatePlaneFromDistanceAddedFromPlane(
      PlaneEquation plane,
      double distance)
  {
    Vector3D direction =
        new Vector3D(plane.A, plane.B, plane.C).Normalize();

    return new PlaneEquation(
        plane.Origin + direction * distance,
        plane.Normal);
  }
  /// <summary>
  /// Offset along the direction of the adjusted equation coefficients.
  /// </summary>
  /// <param name="plane">Reference plane</param>
  /// <param name="distance">Offset distance</param>
  /// <returns></returns>
  public static PlaneEquation CreatePlaneFromDistanceSubtractedFromPlane(
      PlaneEquation plane,
      double distance)
  => CreatePlaneFromDistanceAddedFromPlane(plane, -distance);

  // Offset along the supplied normal's direction.
  public static PlaneEquation CreatePlaneFromDistanceAddedToPlaneNormal(
      PlaneEquation plane,
      double distance)
  {
    return new PlaneEquation(
        plane.Origin + plane.Normal.Normalize() * distance,
        plane.Normal);
  }

  public static PlaneEquation CreatePlaneFromDistanceSubtractedFromPlaneNormal(
      PlaneEquation plane,
      double distance)
  {
    return CreatePlaneFromDistanceAddedToPlaneNormal(plane, -distance);
  }

  public static bool FaceOnPlane(
      PlaneEquation face,
      PlaneEquation planeEquation)
  {
    return TwoPlanesAreParallel(face, planeEquation) &&
           PointOnPlane(face.Origin, planeEquation);
  }

  public static bool PointOnPlane(
      Vector3D point,
      PlaneEquation planeEquation,
      double tolerance = Tolerance)
  {
    return GetDistanceBetweenPointAndPlane(point, planeEquation)
        <= tolerance;
  }

  public static bool LinePointsOnPlane(
      Vector3D point1,
      Vector3D point2,
      PlaneEquation planeEquation)
  {
    return PointOnPlane(point1, planeEquation) &&
           PointOnPlane(point2, planeEquation);
  }

  public static bool LineOnPlane(
      Line line,
      PlaneEquation planeEquation)
  {
    return LinePointsOnPlane(
        line.StartPoint, line.EndPoint, planeEquation);
  }

  public static bool PlanesAreCoPlanar(
      PlaneEquation plane1,
      PlaneEquation plane2)
  {
    return TwoPlanesAreParallel(plane1, plane2) &&
           GetDistanceBetweenTwoPlanes(plane1, plane2)
               <= Tolerance * 10;
  }

  public static bool TwoPlanesAreParallel(
      PlaneEquation plane1,
      PlaneEquation plane2)
  {
    Vector3D a = plane1.Normal.Normalize();
    Vector3D b = plane2.Normal.Normalize();

    return a.CrossProduct(b).Norm() <= Tolerance;
  }

  public static double GetDistanceBetweenTwoPlanes(
      PlaneEquation plane1,
      PlaneEquation plane2)
  {
    // Nonparallel infinite planes intersect, so their distance is zero.
    return TwoPlanesAreParallel(plane1, plane2)
        ? GetDistanceBetweenPointAndPlane(plane2.Origin, plane1)
        : 0;
  }

  public static Vector3D GetAPointOnPlane(PlaneEquation plane)
  {
    return plane.Origin;
  }

  public static Line? GetLineOfIntersectionOfTwoNonParallelPlanes(
      PlaneEquation plane1,
      PlaneEquation plane2)
  {
    if (TwoPlanesAreParallel(plane1, plane2))
      return null;

    Vector3D n1 = plane1.Normal.Normalize();
    Vector3D n2 = plane2.Normal.Normalize();

    double d1 = n1.DotProduct(plane1.Origin);
    double d2 = n2.DotProduct(plane2.Origin);

    Vector3D direction = n1.CrossProduct(n2);

    Vector3D point = (n2 * d1 - n1 * d2)
        .CrossProduct(direction)
        .Multiply(1.0 / direction.DistanceSquared());

    // Endpoints represent an infinite line's position and direction.
    return new Line(point, point + direction.Normalize());
  }

  /// <summary>Returns the average projection of two points onto their tangent planes' intersection line.</summary>
  /// <param name="point1">Point on the first plane.</param>
  /// <param name="unitNormal1">First normal, already validated and normalized by the caller.</param>
  /// <param name="point2">Point on the second plane.</param>
  /// <param name="unitNormal2">Second normal, already validated and normalized by the caller.</param>
  /// <returns>The average projected point, or null when the normals are parallel within Tolerance.</returns>
  /// <remarks>
  /// For n1*x=d1 and n2*x=d2, let h=n1 cross n2.
  /// A point on their intersection is L=((d1*n2-d2*n1) cross h)/|h|^2.
  /// Retains the existing reciprocal multiplication, rounded line vector and projection/average order.
  /// Local values replace the temporary PlaneEquation/Line objects and unused plane basis calculations.
  /// </remarks>
  public static Vector3D? CalculateTangentPlanesIntersectionTarget(
      Vector3D point1, Vector3D unitNormal1, Vector3D point2, Vector3D unitNormal2)
  {
    var cross = unitNormal1.CrossProduct(unitNormal2);
    if (cross.Norm() <= Tolerance) return null;

    double d1 = unitNormal1.DotProduct(point1);
    double d2 = unitNormal2.DotProduct(point2);
    var linePoint = (unitNormal2 * d1 - unitNormal1 * d2)
        .CrossProduct(cross)
        .Multiply(1.0 / cross.DistanceSquared());

    // Match Line's endpoint subtraction, which can round the original unit direction.
    var lineEnd = linePoint.Add(cross.Normalize());
    var lineVector = lineEnd.Subtract(linePoint);
    double lineLength = lineVector.Norm();
    // Each original projection returns linePoint here; preserve their final averaging too.
    if (lineLength == 0) return linePoint.Add(linePoint).Multiply(.5);

    var direction = lineVector.Normalize();
    var projection1 = linePoint.Add(direction.Multiply(point1.Subtract(linePoint).DotProduct(direction)));
    var projection2 = linePoint.Add(direction.Multiply(point2.Subtract(linePoint).DotProduct(direction)));
    return projection1.Add(projection2).Multiply(.5);
  }

  /// <summary>
  /// Intersects the infinite line represented by the Line endpoints.
  /// </summary>
  /// <param name="line">Given line of type <see cref="Line"/></param>
  /// <param name="planeEquation">Given Plane Equation</param>
  /// <returns>Point of intersection if exists</returns>
  public static Vector3D? GetPointOfIntersectionBetweenVectorAndPlane(Line line, PlaneEquation planeEquation) 
    => GetIntersectionBetweenVectorAndPlane(line.Vector, line.StartPoint, planeEquation);

  public static Vector3D? GetIntersectionBetweenVectorAndPlane(
    Vector3D vector, Vector3D vectorStartPoint, PlaneEquation planeEquation)
  {
    Vector3D unitNormal = planeEquation.Normal.Normalize();
    double length = vector.Norm();

    if (length == 0)
    {
      return PointOnPlane(vectorStartPoint, planeEquation)
          ? vectorStartPoint
          : (Vector3D?)null;
    }

    Vector3D direction = vector.Normalize();
    double denominator = direction.DotProduct(unitNormal);

    double numerator = (planeEquation.Origin - vectorStartPoint).DotProduct(unitNormal);

    if (Math.Abs(denominator) <= Tolerance)
    {
      // A coplanar line has infinitely many intersections.
      // Preserve the original convention of returning its start.
      return Math.Abs(numerator) <= Tolerance ? vectorStartPoint : (Vector3D?)null;
    }

    return vectorStartPoint +
           direction * (numerator / denominator);
  }

  /// <summary>
  /// Intersects the finite segment.
  /// </summary>
  /// <param name="line"></param>
  /// <param name="planeEquation"></param>
  /// <returns>Point of intersection if exists</returns>
  public static Vector3D? GetPointOfIntersectionBetweenLineAndPlane(Line line, PlaneEquation planeEquation)
  {
    Vector3D? intersection = GetPointOfIntersectionBetweenVectorAndPlane(line, planeEquation);
    if (intersection.HasValue && line.IsPointOnLine(intersection.Value)) 
      return intersection.Value; 
    return null;
  }

  public static bool IsLineIntersectingPlane(Line line, PlaneEquation planeEquation)
    => GetPointOfIntersectionBetweenLineAndPlane(line, planeEquation).HasValue;

  public static Vector3D? GetPointOnIntersectionLineOfTwoNonParallelPlanes(
      PlaneEquation plane1,
      PlaneEquation plane2)
  {
    Line? line = GetLineOfIntersectionOfTwoNonParallelPlanes(
        plane1, plane2);

    return line is null ? (Vector3D?)null : line.StartPoint;
  }

  /// <summary>
  /// Returns a point only when the three planes have a unique intersection.
  /// </summary>
  /// <returns>Point of intersection if exists</returns>
  public static Vector3D? GetPointOnIntersectionLineOfThreeNonParallelPlanes(
      PlaneEquation plane1,
      PlaneEquation plane2,
      PlaneEquation plane3)
  {
    Vector3D n1 = plane1.Normal.Normalize();
    Vector3D n2 = plane2.Normal.Normalize();
    Vector3D n3 = plane3.Normal.Normalize();

    Vector3D cross23 = n2.CrossProduct(n3);
    double determinant = n1.DotProduct(cross23);

    if (Math.Abs(determinant) <= Tolerance)
      return null;

    double d1 = n1.DotProduct(plane1.Origin);
    double d2 = n2.DotProduct(plane2.Origin);
    double d3 = n3.DotProduct(plane3.Origin);

    return (
        cross23 * d1 +
        n3.CrossProduct(n1) * d2 +
        n1.CrossProduct(n2) * d3
    ) * (1.0 / determinant);
  }

  // Retained to match the original method name, including its typo.
  public static Vector3D? GetPointOnIntersectiOfThreeNonParallelPlanes(
      PlaneEquation plane1,
      PlaneEquation plane2,
      PlaneEquation plane3)
  {
    return GetPointOnIntersectionLineOfThreeNonParallelPlanes(
        plane1, plane2, plane3);
  }

  public static Line? GetIntersectionLineOfTwoNonParallelPlanes(
      PlaneEquation plane1,
      PlaneEquation plane2)
  {
    return GetLineOfIntersectionOfTwoNonParallelPlanes(plane1, plane2);
  }

  public static double GetDistanceBetweenPointAndPlane(
      Vector3D point,
      PlaneEquation planeEquation)
  {
    return Math.Abs(
        (point - planeEquation.Origin)
        .DotProduct(planeEquation.Normal.Normalize()));
  }

  public static Vector3D GetPointProjectionOnPlane(
      Vector3D point,
      PlaneEquation planeEquation)
  {
    Vector3D unitNormal = planeEquation.Normal.Normalize();

    double signedDistance =
        (point - planeEquation.Origin).DotProduct(unitNormal);

    return point - unitNormal * signedDistance;
  }

  public static Vector3D? GetVectorOnPlaneInDirectionOfNonParallelPlane(
      PlaneEquation plane1,
      PlaneEquation plane2)
  {
    if (TwoPlanesAreParallel(plane1, plane2))
      return null;

    Vector3D lineVector =
        plane1.Normal.CrossProduct(plane2.Normal);

    Vector3D vector = plane1.Normal.CrossProduct(lineVector);

    return (plane2.Origin - plane1.Origin).DotProduct(vector) >= 0
        ? vector
        : vector.Negate();
  }

  public static Vector3D?
      GetVectorOnPlaneInDirectionOfIntersectionPointOfTwoPlanes(
          PlaneEquation plane1,
          PlaneEquation plane2,
          PlaneEquation plane3)
  {
    Vector3D? point =
        GetPointOnIntersectionLineOfThreeNonParallelPlanes(
            plane1, plane2, plane3);

    return point.HasValue
        ? (point.Value - plane1.Origin).Normalize()
        : (Vector3D?)null;
  }

  public static List<PlaneEquation> GetDistinct(
      IEnumerable<PlaneEquation> planes)
  {
    var result = new List<PlaneEquation>();

    foreach (PlaneEquation plane in planes)
    {
      bool alreadyExists = result.Exists(
          existing => PlanesAreCoPlanar(plane, existing));

      if (!alreadyExists)
        result.Add(plane);
    }

    return result;
  }

  public Vector2D? GetUVCoordinates(Vector3D point)
  {
    if (!PointOnPlane(point, this))
      return null;

    Vector3D relativePoint = point - Origin;

    return new Vector2D(
        U.DotProduct(relativePoint),
        V.DotProduct(relativePoint));
  }

  public static Vector2D? GetUVCoordinates(
      Vector3D point,
      PlaneEquation plane)
  {
    return plane.GetUVCoordinates(point);
  }

  public Vector3D GetXYZFromUVCoordinates(Vector2D point)
  {
    return Origin + U * point.X + V * point.Y;
  }

  public static Vector3D GetXYZFromUVCoordinates(
      Vector2D point,
      PlaneEquation plane)
  {
    return plane.GetXYZFromUVCoordinates(point);
  }

  public PlaneEquation Shift(double distance)
  {
    Origin += Normal.Normalize() * distance;

    // D must use the same scaling as A, B, and C.
    D = A * Origin.X + B * Origin.Y + C * Origin.Z;

    return this;
  }
}
