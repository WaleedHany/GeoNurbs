namespace GeoNurbs.Geometry.Vectors;
public readonly struct Vector3D
{
  public double X { get; }
  public double Y { get; }
  public double Z { get; }
  public const double Tolerance = 1.0e-6;
  public static readonly Vector3D Zero = new Vector3D(0, 0, 0);
  public static readonly Vector3D XDirection = new Vector3D(1, 0, 0);
  public static readonly Vector3D YDirection = new Vector3D(0, 1, 0);
  public static readonly Vector3D ZDirection = new Vector3D(0, 0, 1);
  public Vector3D(double x, double y, double z)
  {
    X = x;
    Y = y;
    Z = z;
  }
  public Vector3D CheckNotANumber()
  {
    return new Vector3D(
        double.IsNaN(X) ? 0 : X,
        double.IsNaN(Y) ? 0 : Y,
        double.IsNaN(Z) ? 0 : Z);
  }
  public Vector4D ToVector4D(double w = 1) => new Vector4D(X * w, Y * w, Z * w, w);
  public Vector3D Add(Vector3D vector) => this + vector;
  public Vector3D Subtract(Vector3D vector) => this - vector;
  public static Vector3D Subtract(Vector3D vector1, Vector3D vector2) => vector1 - vector2;
  public Vector3D Multiply(double scalar) => this * scalar;
  public double Norm() => Math.Sqrt(DistanceSquared());
  // Squared length from the origin, matching the original method.
  public double DistanceSquared() => X * X + Y * Y + Z * Z;
  public Vector3D Normalize()
  {
    double length = Norm();

    return length == 0
        ? Zero
        : new Vector3D(X / length, Y / length, Z / length);
  }
  public Vector3D Negate() => -this;
  public Vector3D CrossProduct(Vector3D vector) => CrossProduct(this, vector);
  public static Vector3D CrossProduct(Vector3D a, Vector3D b)
  {
    return new Vector3D(
        a.Y * b.Z - a.Z * b.Y,
        a.Z * b.X - a.X * b.Z,
        a.X * b.Y - a.Y * b.X);
  }
  public double DotProduct(Vector3D vector) => DotProduct(this, vector);
  public static double DotProduct(Vector3D a, Vector3D b) => a.X * b.X + a.Y * b.Y + a.Z * b.Z;
  public double GetDistance(Vector3D vector) => (this - vector).Norm();
  // Returns radians in [0, π].
  public static double GetAngle(Vector3D a, Vector3D b)
  {
    double lengthA = a.Norm();
    double lengthB = b.Norm();
    if (lengthA == 0 || lengthB == 0) return double.NaN;
    double cosine = DotProduct(a.Normalize(), b.Normalize());
    // Protect Acos against floating-point rounding outside [-1, 1].
    cosine = Math.Max(-1.0, Math.Min(1.0, cosine));
    return Math.Acos(cosine);
  }
  public static double GetAngleOnPlane(
      Vector3D a,
      Vector3D b,
      Vector3D normal)
  {
    if (a.Norm() == 0 || b.Norm() == 0 || normal.Norm() == 0)
      return double.NaN;
    Vector3D unitA = a.Normalize();
    Vector3D unitB = b.Normalize();
    Vector3D unitNormal = normal.Normalize();
    double determinant = unitNormal.DotProduct(
        unitA.CrossProduct(unitB));
    double dot = unitA.DotProduct(unitB);
    double angle = Math.Atan2(determinant, dot);
    return angle < 0 ? angle + 2 * Math.PI : angle;
  }
  public bool IsAlmostEqualTo(Vector3D vector)
  {
    Vector3D a = Normalize();
    Vector3D b = vector.Normalize();

    return Math.Abs(a.X - b.X) <= Tolerance
        && Math.Abs(a.Y - b.Y) <= Tolerance
        && Math.Abs(a.Z - b.Z) <= Tolerance
        && Math.Abs(Norm() - vector.Norm()) <= Tolerance;
  }
  public static Vector3D operator +(Vector3D a, Vector3D b) => new Vector3D(a.X + b.X, a.Y + b.Y, a.Z + b.Z);
  public static Vector3D operator -(Vector3D a, Vector3D b) => new Vector3D(a.X - b.X, a.Y - b.Y, a.Z - b.Z);
  public static Vector3D operator -(Vector3D vector) => new Vector3D(-vector.X, -vector.Y, -vector.Z);
  public static Vector3D operator *(Vector3D vector, double scalar)
  {
    return new Vector3D(
        vector.X * scalar,
        vector.Y * scalar,
        vector.Z * scalar);
  }
  public static Vector3D operator *(double scalar, Vector3D vector) => vector * scalar;
  public override string ToString() => $"({X}, {Y}, {Z})";
}