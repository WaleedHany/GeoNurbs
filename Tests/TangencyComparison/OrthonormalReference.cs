using MarchingTrace = GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections.Marching.MarchingCurvePoints;
using SurfacrOfRevolution = GeoNurbs.Geometry.Surfaces.SurfaceOfRevolution;
using GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections;
using GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections.Marching;
using TangencyKind = GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections.TangencyClassification;
// Frozen pre-change classifier for numerical and timing comparisons only.
using GeoNurbs.Geometry.Vectors;
namespace GeoNurbs.Geometry.Surfaces;
public abstract partial class SurfaceBase
{
  public static TangencyAnalysis ClassifyTangencyOrthonormalReference(SurfaceBase s1, SurfaceBase s2,
      double u1, double v1, double u2, double v2, double angularTolerance = 1e-10)
  {
    var empty = Array.Empty<Vector3D>();
    if (!CreateOrthonormalSurfaceFrame(s1.CalculateNormal(u1, v1), out var tangentU, out var biNormal, out var normal) ||
        !CreateOrthonormalSurfaceFrame(s2.CalculateNormal(u2, v2), out _, out _, out var normal2)) 
      return new(TangencyKind.Degenerate, empty);
    var cross = normal.CrossProduct(normal2);

    if (cross.Norm() > angularTolerance) 
      return new(TangencyKind.Regular, new[] { cross.Normalize() });

    if (!ComputeSurfaceCurvatureInTangentFrame(s1, u1, v1, tangentU, biNormal, normal, out double a1, out double b1, out double c1) ||
        !ComputeSurfaceCurvatureInTangentFrame(s2, u2, v2, tangentU, biNormal, normal, out double a2, out double b2, out double c2))
      return new(TangencyKind.Degenerate, empty);

    double a = a1 - a2, b = b1 - b2, c = c1 - c2;
    double originalScale = Math.Max(Math.Max(Math.Abs(a1), Math.Abs(c1)), Math.Max(Math.Abs(a2), Math.Abs(c2)));

    double scale = Math.Max(Math.Abs(a), Math.Max(Math.Abs(b), Math.Abs(c)));

    if (scale <= 1e-10 * Math.Max(1, originalScale)) 
      return new(TangencyKind.Inconclusive, empty);
    a /= scale; 
    b /= scale; 
    c /= scale;

    double angle = 0.5 * Math.Atan2(2 * b, a - c);
    double spread = Math.Sqrt((a - c) * (a - c) + 4 * b * b);
    double hi = (a + c + spread) / 2, lo = (a + c - spread) / 2;

    var e1 = tangentU.Multiply(Math.Cos(angle)).Add(biNormal.Multiply(Math.Sin(angle)));
    var e2 = tangentU.Multiply(-Math.Sin(angle)).Add(biNormal.Multiply(Math.Cos(angle)));

    if (hi * lo > 1e-12) return new(TangencyKind.IsolatedContact, empty);

    if (Math.Abs(hi) < 1e-10 || Math.Abs(lo) < 1e-10)
      return new(TangencyKind.RepeatedDirection, new[] { Math.Abs(hi) < Math.Abs(lo) ? e1 : e2 });

    double ratio = Math.Sqrt(Math.Abs(hi / lo));

    return new(TangencyKind.Crossing, new[] {
      e1.Add(e2.Multiply(ratio)).Normalize(), 
      e1.Subtract(e2.Multiply(ratio)).Normalize() 
    });
  }
}
