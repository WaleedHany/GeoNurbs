using GeoNurbs.Geometry.Lines;
using GeoNurbs.Geometry.Vectors;
using Math = System.Math;

namespace GeoNurbs.Geometry.BoundingBoxes;

public class BoundingBox
{
  public Vector3D MinCorner { get; set; }
  public Vector3D MaxCorner { get; set; }

  public List<Vector3D> Points { get; set; } = new();
  public List<Vector3D> LinesPoints { get; set; } = new();
  public List<Line> Lines { get; set; } = new();

  public BoundingBox(IReadOnlyList<Vector3D> points)
  {
    if (points.Count == 0)
      throw new ArgumentException(
          "Array of points cannot be empty.", nameof(points));

    double minX = points[0].X;
    double minY = points[0].Y;
    double minZ = points[0].Z;

    double maxX = points[0].X;
    double maxY = points[0].Y;
    double maxZ = points[0].Z;

    for (int i = 1; i < points.Count; i++)
    {
      Vector3D point = points[i];

      minX = Math.Min(minX, point.X);
      minY = Math.Min(minY, point.Y);
      minZ = Math.Min(minZ, point.Z);

      maxX = Math.Max(maxX, point.X);
      maxY = Math.Max(maxY, point.Y);
      maxZ = Math.Max(maxZ, point.Z);
    }

    MinCorner = new Vector3D(minX, minY, minZ);
    MaxCorner = new Vector3D(maxX, maxY, maxZ);

    // GetBoundingBoxLines();
  }

  public bool IsPointInsideBoundingBox(Vector3D point)
  {
    return
        point.X >= MinCorner.X && point.X <= MaxCorner.X &&
        point.Y >= MinCorner.Y && point.Y <= MaxCorner.Y &&
        point.Z >= MinCorner.Z && point.Z <= MaxCorner.Z;
  }

  public BoundingBox? GetOverlap(BoundingBox other)
  {
    double overlapMinX = Math.Max(MinCorner.X, other.MinCorner.X);
    double overlapMinY = Math.Max(MinCorner.Y, other.MinCorner.Y);
    double overlapMinZ = Math.Max(MinCorner.Z, other.MinCorner.Z);

    double overlapMaxX = Math.Min(MaxCorner.X, other.MaxCorner.X);
    double overlapMaxY = Math.Min(MaxCorner.Y, other.MaxCorner.Y);
    double overlapMaxZ = Math.Min(MaxCorner.Z, other.MaxCorner.Z);

    if (overlapMinX <= overlapMaxX &&
        overlapMinY <= overlapMaxY &&
        overlapMinZ <= overlapMaxZ)
    {
      var overlapMinCorner = new Vector3D(
          overlapMinX, overlapMinY, overlapMinZ);

      var overlapMaxCorner = new Vector3D(
          overlapMaxX, overlapMaxY, overlapMaxZ);

      return new BoundingBox(
          new[] { overlapMinCorner, overlapMaxCorner });
    }

    return null;
  }

  public void GetBoundingBoxLines()
  {
    var p1 = new Vector3D(MinCorner.X, MinCorner.Y, MinCorner.Z);
    var p2 = new Vector3D(MinCorner.X, MaxCorner.Y, MinCorner.Z);
    var p3 = new Vector3D(MinCorner.X, MinCorner.Y, MaxCorner.Z);
    var p4 = new Vector3D(MinCorner.X, MaxCorner.Y, MaxCorner.Z);

    var p5 = new Vector3D(MaxCorner.X, MinCorner.Y, MinCorner.Z);
    var p6 = new Vector3D(MaxCorner.X, MaxCorner.Y, MinCorner.Z);
    var p7 = new Vector3D(MaxCorner.X, MinCorner.Y, MaxCorner.Z);
    var p8 = new Vector3D(MaxCorner.X, MaxCorner.Y, MaxCorner.Z);

    Points = new List<Vector3D>
    {
      p1, p2, p3, p4, p5, p6, p7, p8
    };

    Lines = new List<Line>
    {
      new Line(p1, p2),
      new Line(p1, p3),
      new Line(p4, p3),
      new Line(p4, p2),

      new Line(p5, p6),
      new Line(p5, p7),
      new Line(p8, p7),
      new Line(p8, p6),

      new Line(p5, p1),
      new Line(p3, p7),

      new Line(p4, p8),

      new Line(p2, p6)
    };

    LinesPoints = new List<Vector3D>
    {
        p1, p2, p3, p4, p4, p8, p7,
        p5, p6, p2, p1, p5, p7, p3
    };
  }

  public static bool Overlaps(
      BoundingBox boundingBox1,
      BoundingBox boundingBox2)
  {
    return
        boundingBox1.MinCorner.X <= boundingBox2.MaxCorner.X &&
        boundingBox1.MaxCorner.X >= boundingBox2.MinCorner.X &&

        boundingBox1.MinCorner.Y <= boundingBox2.MaxCorner.Y &&
        boundingBox1.MaxCorner.Y >= boundingBox2.MinCorner.Y &&

        boundingBox1.MinCorner.Z <= boundingBox2.MaxCorner.Z &&
        boundingBox1.MaxCorner.Z >= boundingBox2.MinCorner.Z;
  }

  public static bool GetOverlapOfTwoBoundingBoxes(
      BoundingBox boundingBox1,
      BoundingBox boundingBox2)
  {
    return
        NumbersOverlap(
            boundingBox1.MinCorner.X,
            boundingBox2.MinCorner.X,
            boundingBox1.MaxCorner.X,
            boundingBox2.MaxCorner.X) &&

        NumbersOverlap(
            boundingBox1.MinCorner.Y,
            boundingBox2.MinCorner.Y,
            boundingBox1.MaxCorner.Y,
            boundingBox2.MaxCorner.Y) &&

        NumbersOverlap(
            boundingBox1.MinCorner.Z,
            boundingBox2.MinCorner.Z,
            boundingBox1.MaxCorner.Z,
            boundingBox2.MaxCorner.Z);
  }

  public static bool NumbersOverlap(
      double min1,
      double min2,
      double max1,
      double max2)
  {
    min1 = Round(min1, 6);
    min2 = Round(min2, 6);
    max1 = Round(max1, 6);
    max2 = Round(max2, 6);

    return
        min1 <= min2 && min2 <= max1 ||
        min1 <= max2 && max2 <= max1 ||
        min2 <= min1 && min1 <= max2 ||
        min2 <= max1 && max1 <= max2;
  }

  public static double Round(double number, int roundTo)
  {
    double factor = Math.Pow(10, roundTo);
    double scaled = number * factor;

    if (double.IsNaN(scaled) || double.IsInfinity(scaled))
      return scaled / factor;

    double lower = Math.Floor(scaled);
    double rounded = scaled - lower < 0.5 ? lower : lower + 1;

    return rounded / factor;
  }
}