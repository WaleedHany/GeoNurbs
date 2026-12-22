using GeoNurbs.Geometry.Vectors;
namespace GeoNurbs.Geometry.Lines;
public sealed class Line
{
  public Vector3D StartPoint { get; }
  public Vector3D EndPoint { get; }
  public Vector3D Vector { get; }
  public double Length { get; }

  public const double Tolerance = 1.0e-8;

  public Line(Vector3D start, Vector3D end)
  {
    StartPoint = start;
    EndPoint = end;
    Vector = end - start;
    Length = Vector.Norm();
  }

  // Checks whether the point lies on the finite segment.
  public bool IsPointOnLine(Vector3D point)
  {
    if (Length == 0) return point.GetDistance(StartPoint) <= Tolerance;

    Vector3D direction = Vector.Normalize();
    Vector3D offset = point - StartPoint;

    double distanceAlongLine = offset.DotProduct(direction);

    if (distanceAlongLine < -Tolerance ||
        distanceAlongLine > Length + Tolerance)
    {
      return false;
    }

    Vector3D closestPoint =
        StartPoint + direction * Math.Max(0, Math.Min(Length, distanceAlongLine));

    return point.GetDistance(closestPoint) <= Tolerance;
  }

  public static bool IsPointOnLine(Vector3D point, Line line) => line.IsPointOnLine(point);

  // Distance to the infinite line through the endpoints.
  // A zero-length line is treated as a point.
  public static double DistancePointToLine(Vector3D point, Line line)
  {
    if (line.Length == 0)
      return point.GetDistance(line.StartPoint);

    return (point - line.StartPoint)
        .CrossProduct(line.Vector.Normalize())
        .Norm();
  }

  // Projection onto the infinite line, without segment clamping.
  public static Vector3D ProjectPointOntoLine(Vector3D point, Line line)
  {
    if (line.Length == 0)
      return line.StartPoint;

    Vector3D direction = line.Vector.Normalize();

    double distanceAlongLine =
        (point - line.StartPoint).DotProduct(direction);

    return line.StartPoint + direction * distanceAlongLine;
  }

  // Finds an intersection of the finite segments.
  // Parallel or collinear nonzero segments return null.
  public static Vector3D? TwoLineIntersection(Line line1, Line line2)
  {
    if (line1.Length == 0) return line2.IsPointOnLine(line1.StartPoint) ? line1.StartPoint : (Vector3D?)null;

    if (line2.Length == 0)
    {
      return line1.IsPointOnLine(line2.StartPoint)
          ? line2.StartPoint
          : (Vector3D?)null;
    }

    Vector3D direction1 = line1.Vector.Normalize();
    Vector3D direction2 = line2.Vector.Normalize();

    Vector3D cross = direction1.CrossProduct(direction2);
    double denominator = cross.DistanceSquared();

    // Dimensionless angular tolerance, separate from distance tolerance.
    const double parallelTolerance = 1.0e-12;

    if (denominator <= parallelTolerance * parallelTolerance) return null;

    Vector3D offset = line2.StartPoint - line1.StartPoint;

    double distance1 = offset.CrossProduct(direction2).DotProduct(cross) / denominator;

    double distance2 = offset.CrossProduct(direction1).DotProduct(cross) / denominator;

    if (distance1 < -Tolerance ||
        distance1 > line1.Length + Tolerance ||
        distance2 < -Tolerance ||
        distance2 > line2.Length + Tolerance)
    {
      return null;
    }

    Vector3D point1 = line1.StartPoint + direction1 * distance1;

    Vector3D point2 = line2.StartPoint + direction2 * distance2;

    // Skew lines in 3D do not intersect.
    if (point1.GetDistance(point2) > Tolerance)
      return null;

    return (point1 + point2) * 0.5;
  }
}