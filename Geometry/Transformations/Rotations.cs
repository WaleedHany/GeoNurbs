using GeoNurbs.Geometry.Mathematics;
using GeoNurbs.Geometry.Vectors;
using Math = System.Math;
namespace GeoNurbs.Geometry.Transformations;
public static class Rotations
{
  public static Vector3D TwoDimensionRotationAboutArbitraryPointInXYPlane(
      Vector3D point, double angle, Vector3D referencePoint)
  {
    var result = RotationAboutArbitraryPointInXYPlane(
        point.X, point.Y, referencePoint.X, referencePoint.Y, angle);
    return new Vector3D(result[0][0], result[0][1], point.Z);
  }

  public static double[][] RotationAboutArbitraryPointInXYPlane(
      double x, double y, double refX, double refY, double angle)
  {
    ValidateAngle(angle);
    double c = Math.Cos(angle);
    double s = Math.Sin(angle);
    double dx = x - refX;
    double dy = y - refY;
    return new[] { new[] { refX + dx * c - dy * s, refY + dx * s + dy * c, 1.0 } };
  }

  public static Vector3D RotationAboutAxisPassingThroughPoint3D(
      Vector3D point, double angle, Vector3D axis, Vector3D refPoint)
  {
    var result = ThreeDimensionRotationAboutAxisPassingThroughPoint(
        new[] { point.X, point.Y, point.Z }, angle,
        new[] { axis.X, axis.Y, axis.Z }, new[] { refPoint.X, refPoint.Y, refPoint.Z });
    return new Vector3D(result[0][0], result[0][1], result[0][2]);
  }

  public static double[][] ThreeDimensionRotationAboutAxisPassingThroughPoint(
      double[] point, double angle, double[] axis, double[] refPoint)
  {
    ValidateVectorArray(point, nameof(point));
    ValidateVectorArray(axis, nameof(axis));
    ValidateVectorArray(refPoint, nameof(refPoint));
    var relative = new[] { point[0] - refPoint[0], point[1] - refPoint[1], point[2] - refPoint[2] };
    var result = ThreeDimensionRotationAboutArbitraryAxis(relative, angle, axis);
    for (int i = 0; i < 3; i++) result[0][i] += refPoint[i];
    return result;
  }

  public static Vector3D ThreeDimensionRotationAboutArbitraryVectorAxis(
      Vector3D point, double angle, Vector3D axis)
  {
    var result = ThreeDimensionRotationAboutArbitraryAxis(
        new[] { point.X, point.Y, point.Z }, angle, new[] { axis.X, axis.Y, axis.Z });
    return new Vector3D(result[0][0], result[0][1], result[0][2]);
  }

  public static double[][] ThreeDimensionRotationAboutArbitraryAxis(
      double[] point, double angle, double[] axis)
  {
    ValidateVectorArray(point, nameof(point));
    ValidateVectorArray(axis, nameof(axis));
    ValidateAngle(angle);
    Vector3D unitAxis = NormalizeAxis(new Vector3D(axis[0], axis[1], axis[2]));
    double a = unitAxis.X;
    double b = unitAxis.Y;
    double c = unitAxis.Z;
    double cos = Math.Cos(angle);
    double sin = Math.Sin(angle);
    double k = 1 - cos;

    // Transposed Rodrigues matrix for multiplication by a row vector.
    double[][] rotation =
    {
        new[] { a * a * k + cos, a * b * k + c * sin, a * c * k - b * sin },
        new[] { a * b * k - c * sin, b * b * k + cos, b * c * k + a * sin },
        new[] { a * c * k + b * sin, b * c * k - a * sin, c * c * k + cos }
    };
    return Matrix.MultiplyMatrices(new[] { new[] { point[0], point[1], point[2] } }, rotation);
  }

  /// <summary>
  /// Rotation of a point or vector about an Z axis passing through a given point 'refPoint'.
  /// Result = R - refPoint.
  /// Using quaternions, following R = q*p*q^-1, 
  /// where q is a rotation quaterion, and p is a quaterion = point (or vector) - refPoint
  /// </summary>
  /// <param name="point">Point vector to be rotated</param>
  /// <param name="angle">Rotation angle in rads</param>
  /// <param name="refPoint">Reference point vector where rotation will revolve arround.</param>
  /// <returns>Rotated point/vector.</returns>
  public static Vector3D RotatePointAboutArbitraryPointInXYPlane(
      Vector3D point, double angle, Vector3D refPoint)
      => RotatePointAboutArbitraryAxisPassingThroughAPoint(point, angle, Vector3D.ZDirection, refPoint);

  /// <summary>
  /// Rotation of a point or vector about an arbitrary axis passing through a given point 'refPoint'.
  /// Result = R - refPoint.
  /// Using quaternions, following R = q*p*q^-1, 
  /// where q is a rotation quaterion, and p is a quaterion = point (or vector) - refPoint
  /// </summary>
  /// <param name="point">Point vector to be rotated</param>
  /// <param name="angle">Rotation angle in rads</param>
  /// <param name="axis">Vector representing rotation axis</param>
  /// <param name="refPoint">Reference point vector where rotation will revolve arround.</param>
  /// <returns>Rotated point/vector.</returns>
  public static Vector3D RotatePointAboutArbitraryAxisPassingThroughAPoint(
      Vector3D point, double angle, Vector3D axis, Vector3D refPoint)
      => RotatePointAboutArbitraryVectorIn3D(point.Subtract(refPoint), angle, axis).Add(refPoint);

  /// <summary>
  /// Rotation of a point or vector about an arbitrary axis.
  /// Using quaternions, following R = q*p*q^-1, 
  /// where q is a rotation quaterion and p is a quaterion representing the point (or vector)
  /// </summary>
  /// <param name="point">Point vector to be rotated</param>
  /// <param name="angle">Rotation angle in rads</param>
  /// <param name="rotationAxis">Vector representing rotation axis</param>
  /// <returns>Rotated point/vector.</returns>
  public static Vector3D RotatePointAboutArbitraryVectorIn3D(Vector3D point, double angle, Vector3D rotationAxis)
  {
    Quaternion q = Quaternion.CreateRotationQuaternion(angle, rotationAxis);
    Quaternion p = Quaternion.CreateQuaternion(0, point);
    return q.Multiply(p).Multiply(q.Inverse).Vector;
  }
  private static Vector3D NormalizeAxis(Vector3D axis)
  {
    if (!double.IsFinite(axis.X) || !double.IsFinite(axis.Y) || !double.IsFinite(axis.Z))
      throw new ArgumentException("The rotation axis must be finite.", nameof(axis));
    double scale = Math.Max(Math.Abs(axis.X), Math.Max(Math.Abs(axis.Y), Math.Abs(axis.Z)));
    if (scale == 0)
      throw new ArgumentException("The rotation axis must be nonzero.", nameof(axis));

    // Dividing components directly avoids overflow in the norm and 1/scale.
    var scaled = new Vector3D(axis.X / scale, axis.Y / scale, axis.Z / scale);
    return scaled.Normalize();
  }

  private static void ValidateAngle(double angle)
  {
    if (!double.IsFinite(angle))
      throw new ArgumentOutOfRangeException(nameof(angle), "The angle must be finite.");
  }

  private static void ValidateVectorArray(double[] values, string name)
  {
    if (values is null) throw new ArgumentNullException(name);
    if (values.Length != 3)
      throw new ArgumentException("Exactly three coordinates are required.", name);
    foreach (double value in values)
      if (!double.IsFinite(value)) throw new ArgumentException("Coordinates must be finite.", name);
  }
}