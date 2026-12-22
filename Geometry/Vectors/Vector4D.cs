namespace GeoNurbs.Geometry.Vectors;
public readonly struct Vector4D
{
  public double X { get; }
  public double Y { get; }
  public double Z { get; }
  public double W { get; }
  public const double Tolerance = 1.0e-6;
  public Vector4D(double x, double y, double z, double w)
  {
    X = x;
    Y = y;
    Z = z;
    W = w;
  }
  public Vector3D ToVector3D()
  {
    double scale = W == 0 ? 1 : W;
    return new Vector3D(
        X / scale,
        Y / scale,
        Z / scale);
  }
  public Vector4D Add(Vector4D vector) => this + vector;
  public Vector4D Subtract(Vector4D vector) => this - vector;
  public double Norm() => Math.Sqrt(X * X + Y * Y + Z * Z + W * W);
  public Vector4D Multiply(double scalar) => this * scalar;
  public static Vector4D operator +(Vector4D a, Vector4D b)
  =>  new Vector4D(
        a.X + b.X,
        a.Y + b.Y,
        a.Z + b.Z,
        a.W + b.W);
  public static Vector4D operator -(Vector4D a, Vector4D b)
    => new Vector4D(
        a.X - b.X,
        a.Y - b.Y,
        a.Z - b.Z,
        a.W - b.W);
  public static Vector4D operator *(Vector4D vector, double scalar)
    => new Vector4D(
        vector.X * scalar,
        vector.Y * scalar,
        vector.Z * scalar,
        vector.W * scalar);
  public static Vector4D operator *(double scalar, Vector4D vector) => vector * scalar;
  public override string ToString() => $"({X}, {Y}, {Z}, {W})";
}