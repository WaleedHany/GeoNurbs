using GeoNurbs.Geometry.Vectors;
using Math = System.Math;
namespace GeoNurbs.Geometry.Transformations;

/// <summary>
/// A quaternion q is a quadruple of real numbers and is defined as
/// q=[s,v]
/// where s is a scalar and v is a 3D vector. If we express the vector in terms of its
/// components, we have in an algebraic form:
/// q = [s + xi + yj + zk]
/// wheres, x, y and z are real numbers.
/// This class is an immutable quaternion using double-precision components.
/// </summary>
/// <remarks>
/// Reference: Vince, J. (2025) Mathematics for Computer Graphics. 7th edn.
/// Equations (7.84), (7.85)
/// </remarks>
public sealed class Quaternion
{
  /// <summary>
  /// Scalar component of the quaterion
  /// </summary>
  public double RealValue { get; }
  /// <summary>
  /// Vector component V of the quaterion
  /// </summary>
  public Vector3D Vector { get; }

  /// <summary>
  /// Scalar value of the quared quaterion: |q|^2
  /// </summary>
  /// <param name="scale">
  /// Scale first to avoid overflow/underflow in the squared magnitude.
  /// </param>
  /// <returns></returns>
  public double Quadrance(double scale = 1)
  {
    double s = RealValue / scale;
    double x = Vector.X / scale;
    double y = Vector.Y / scale;
    double z = Vector.Z / scale;
    return s * s + x * x + y * y + z * z;
  }

  public double Magnitude
  {
    get
    {
      double scale = ComponentScale();
      if (scale == 0) return 0;
      return scale * Math.Sqrt(Quadrance(scale));
    }
  }

  public Quaternion Conjugate => new(RealValue, Vector.Negate());

  public Quaternion Inverse
  {
    get
    {
      double scale = ComponentScale();
      if (scale == 0)
        throw new InvalidOperationException("The zero quaternion has no inverse.");

      double sum = Quadrance(scale);
      return new Quaternion(
        (RealValue / scale / sum) / scale,
        new Vector3D(
          (-Vector.X / scale / sum) / scale,
          (-Vector.Y / scale / sum) / scale,
          (-Vector.Z / scale / sum) / scale));
    }
  }

  private Quaternion(double realValue, Vector3D vector)
  {
    if (!double.IsFinite(realValue) || !double.IsFinite(vector.X) ||
        !double.IsFinite(vector.Y)  || !double.IsFinite(vector.Z))
      throw new ArgumentException("Quaternion components must be finite.");

    RealValue = realValue;
    Vector = vector;
  }

  public static Quaternion CreateQuaternion(double s, Vector3D vector) => new(s, vector);

  /// <summary>
  /// Creates a rotation quaternion. The angle is in radians.
  /// </summary>
  public static Quaternion CreateRotationQuaternion(double angle, Vector3D axisOfRotation)
  {
    if (!double.IsFinite(angle))
      throw new ArgumentOutOfRangeException(nameof(angle), "The angle must be finite.");

    Vector3D axis = NormalizeAxis(axisOfRotation);
    return new Quaternion(Math.Cos(angle / 2), axis.Multiply(Math.Sin(angle / 2)));
  }

  public Quaternion Multiply(Quaternion quaternion) => MultiplyQuaternions(this, quaternion);

  public static Quaternion MultiplyQuaternions(Quaternion quaternion1, Quaternion quaternion2)
  {
    if (quaternion1 is null) throw new ArgumentNullException(nameof(quaternion1));
    if (quaternion2 is null) throw new ArgumentNullException(nameof(quaternion2));

    double scalar = (quaternion1.RealValue * quaternion2.RealValue) -
        Vector3D.DotProduct(quaternion1.Vector, quaternion2.Vector);

    Vector3D vector = quaternion2.Vector.Multiply(quaternion1.RealValue)
        .Add(quaternion1.Vector.Multiply(quaternion2.RealValue))
        .Add(Vector3D.CrossProduct(quaternion1.Vector, quaternion2.Vector));

    return new Quaternion(scalar, vector);
  }

  private double ComponentScale() => 
    Math.Max(Math.Abs(RealValue),
      Math.Max(Math.Abs(Vector.X), Math.Max(Math.Abs(Vector.Y), Math.Abs(Vector.Z))));

  internal static Vector3D NormalizeAxis(Vector3D axis)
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
}