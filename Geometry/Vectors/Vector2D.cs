namespace GeoNurbs.Geometry.Vectors;
using System;
public readonly struct Vector2D
{
  public double X { get; }
  public double Y { get; }
  public const double Tolerance = 1.0e-4;
  public static readonly Vector2D Zero = new Vector2D(0, 0);
  public Vector2D(double x, double y)
  {
    X = x;
    Y = y;
  }
  // System.Numerics uses float, so this conversion loses precision.
  public System.Numerics.Vector2 ToVector2() => new System.Numerics.Vector2((float)X, (float)Y);
  public Vector2D Add(Vector2D vector) => this + vector;
  public Vector2D Subtract(Vector2D vector) => this - vector;
  public Vector2D Multiply(double scalar) => this * scalar;
  public double Norm() =>  Math.Sqrt(X * X + Y * Y);
  public Vector2D Normalize()
  {
    double length = Norm();

    return length == 0
        ? Zero
        : new Vector2D(X / length, Y / length);
  }
  public Vector2D Negate() => -this;
  public double DotProduct(Vector2D vector) => X * vector.X + Y * vector.Y;
  // Preserves the original direction-and-length comparison.
  public bool IsAlmostEqualTo(Vector2D vector)
  {
    Vector2D a = Normalize();
    Vector2D b = vector.Normalize();
    return Math.Abs(a.X - b.X) <= Tolerance
        && Math.Abs(a.Y - b.Y) <= Tolerance
        && Math.Abs(Norm() - vector.Norm()) <= Tolerance;
  }
  public static Vector2D operator +(Vector2D a, Vector2D b) => new Vector2D(a.X + b.X, a.Y + b.Y);
  public static Vector2D operator -(Vector2D a, Vector2D b) => new Vector2D(a.X - b.X, a.Y - b.Y);
  public static Vector2D operator -(Vector2D vector) => new Vector2D(-vector.X, -vector.Y);
  public static Vector2D operator *(Vector2D vector, double scalar)
    => new Vector2D(vector.X * scalar, vector.Y * scalar);
  public static Vector2D operator *(double scalar, Vector2D vector) => vector * scalar;
  public override string ToString() => $"({X}, {Y})";
}