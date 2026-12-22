using GeoNurbs.Geometry.BoundingBoxes;
using GeoNurbs.Geometry.Vectors;

namespace GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections.SurfaceToCurveIntersection
{
  internal readonly record struct SampleBounds(Vector3D Min, Vector3D Max)
  {
    public SampleBounds Include(Vector3D point) => new(
        new Vector3D(Math.Min(Min.X, point.X), Math.Min(Min.Y, point.Y), Math.Min(Min.Z, point.Z)),
        new Vector3D(Math.Max(Max.X, point.X), Math.Max(Max.Y, point.Y), Math.Max(Max.Z, point.Z)));

    public bool Overlaps(SampleBounds other)
        // Keep the original rounded interval test, including touching boxes.
        => BoundingBox.NumbersOverlap(Min.X, other.Min.X, Max.X, other.Max.X)
        && BoundingBox.NumbersOverlap(Min.Y, other.Min.Y, Max.Y, other.Max.Y)
        && BoundingBox.NumbersOverlap(Min.Z, other.Min.Z, Max.Z, other.Max.Z);
  }
}