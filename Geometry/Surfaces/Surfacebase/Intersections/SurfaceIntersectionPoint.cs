using GeoNurbs.Geometry.Curves.CurvesHelpers;
using GeoNurbs.Geometry.Curves.SplineCurves;
using GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections.Marching;
using GeoNurbs.Geometry.Vectors;

namespace GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections;

// These supporting types were declared inside SurfaceBase.ts.
public readonly record struct SurfaceFrame(Vector3D Point, Vector3D Su, Vector3D Sv, Vector3D Normal);
public enum GradientType { Q1, Q2, Q3, Q4, CRITICAL }
public readonly record struct GradientSample(double Gx, double Gy, GradientType Type);
public readonly record struct GradientGridPoint(double U, double V, double Gx, double Gy, GradientType Type);
public readonly record struct CriticalCell(GradientGridPoint P00, GradientGridPoint P10,
    GradientGridPoint P11, GradientGridPoint P01);
public readonly record struct CriticalPoint(double U, double V, Vector3D Point);

public class SurfaceIntersectionPoint
{
  public double U1 { get; set; }
  public double V1 { get; set; }
  public double U2 { get; set; }
  public double V2 { get; set; }
  public Vector3D Point { get; set; }
  public SurfaceIntersectionPoint(double u1, double v1, double u2, double v2, Vector3D point)
  { U1 = u1; V1 = v1; U2 = u2; V2 = v2; Point = point; }
}

public class MarchingPoint
{
  public double U1 { get; set; }
  public double V1 { get; set; }
  public double U2 { get; set; }
  public double V2 { get; set; }
  public Vector3D Du1 { get; set; }
  public Vector3D Dv1 { get; set; }
  public Vector3D Du2 { get; set; }
  public Vector3D Dv2 { get; set; }
  public SurfaceBase Surface1 { get; set; }
  public SurfaceBase Surface2 { get; set; }
  public Vector3D Point { get; set; }
  public Vector3D Tangent { get; set; }
  internal bool IsSharpKnot { get; set; }
  public MarchingPoint(SurfaceBase surface1, SurfaceBase surface2, double u1, double v1, double u2, double v2,
      Vector3D du1, Vector3D dv1, Vector3D du2, Vector3D dv2, Vector3D point, Vector3D tangent)
  {
    Surface1 = surface1; Surface2 = surface2;
    U1 = u1; V1 = v1; U2 = u2; V2 = v2;
    Du1 = du1; Dv1 = dv1; Du2 = du2; Dv2 = dv2;
    Point = point; Tangent = tangent;
  }
}

public class SurfaceIntersection
{
  // Populated by the branch-aware dispatcher; callers can distinguish a
  // confirmed isolated contact from an unresolved region or a failed trace.
  public MarchingTermination? Termination { get; set; }
  /// <summary>
  /// Termination at the first point, when supplied by the trace dispatcher.
  /// </summary>
  public MarchingTermination? StartTermination { get; set; }
  /// <summary>
  /// Termination at the last point, when supplied by the trace dispatcher.
  /// </summary>
  public MarchingTermination? EndTermination { get; set; }
  /// <summary>Samples with both surfaces' UVs, in marching order for this curve; one sample for an isolated contact.</summary>
  public List<MarchingPoint> Points { get; set; }
  /// <summary>The existing UV samples, without sorting by U or V or allocating another list.</summary>
  public IReadOnlyList<MarchingPoint> ParameterPoints => Points;
  /// <summary>Exact extracted boundary overlap, or an interpolated marching result.</summary>
  public NURBSCurveBase? Curve { get; set; }
  /// <summary>First surface (U,V,0) at the same parameter as Curve. Null for contacts or unavailable UV fits.</summary>
  public NURBSCurveBase? Surface1ParameterCurve { get; private set; }
  /// <summary>Second surface (U,V,0) at the same parameter as Curve. Null for contacts or unavailable UV fits.</summary>
  public NURBSCurveBase? Surface2ParameterCurve { get; private set; }
  /// <summary>Isolated point geometry when Curve is null; its UVs are retained in ParameterPoints.</summary>
  public Vector3D? Point { get; set; }
  public bool IsClosedLoop { get; set; }
  public SurfaceIntersection(List<MarchingPoint> points, bool isClosedLoop, NURBSCurveBase? exactCurve = null)
  {
    IsClosedLoop = isClosedLoop;
    Points = points.Where(p => double.IsFinite(p.Point.X) && double.IsFinite(p.Point.Y) && double.IsFinite(p.Point.Z)).ToList();
    if (exactCurve is not null)
    {
      Curve = exactCurve;
      (Surface1ParameterCurve, Surface2ParameterCurve) =
          IntersectionCurveInterpolation.FitBoundaryParameters(Points, exactCurve);
      return;
    }
    if (Points.Count == 0) return;

    // Skip adjacent duplicates only for fitting. Keep every original UV sample.
    var positions = new List<Vector3D>(Points.Count) { Points[0].Point };
    var fittingSamples = new List<MarchingPoint>(Points.Count) { Points[0] };
    double length = 0;
    for (int i = 1; i < Points.Count; i++)
    {
      double chord = positions[^1].GetDistance(Points[i].Point);
      if (chord == 0) continue;
      length += chord;
      positions.Add(Points[i].Point);
      fittingSamples.Add(Points[i]);
    }
    if (positions.Count == 1) Point = positions[0];
    else (Curve, Surface1ParameterCurve, Surface2ParameterCurve) =
        IntersectionCurveInterpolation.Fit(fittingSamples, positions, length);
  }

}

internal class PointDistance
{
  public object? Point { get; set; }
  public Vector3D? Vector { get; set; }
  public double Distance { get; set; }
  public PointDistance(object? point, Vector3D? vector)
  { 
    Point = point; 
    Vector = vector; 
    Distance = point is not null && vector.HasValue ? vector.Value.Norm() : 0; 
  }
}

internal class Point
{
  public double U { get; set; }
  public double V { get; set; }
  public Vector3D Position { get; set; }
  public SurfaceBase Surface { get; set; }
  public Point(double u, double v, Vector3D point, SurfaceBase surface)
  { 
    U = u; 
    V = v; 
    Position = point; 
    Surface = surface; 
  }
}

internal class SurfaceDeltaUvEquation
{
  public double N11 { get; }
  public double N12 { get; }
  public double N21 { get; }
  public double N22 { get; }
  public double Determinant { get; }
  public double[][] Matrix { get; }
  public double[][] Result { get; }
  public bool Inversable { get; }
  public SurfaceDeltaUvEquation(double n11, double n12, double n21, double n22, double[][] result)
  {
    N11 = n11; N12 = n12; N21 = n21; N22 = n22; Result = result;
    Matrix = new[] { new[] { n11, n12 }, new[] { n21, n22 } };
    Determinant = n11 * n22 - n12 * n21;
    Inversable = Math.Abs(Determinant) > 1.0e-10;
  }
  public double[][]? GetInverse()
  {
    if (!Inversable) return null;
    double f = 1 / Determinant;
    return new[] { new[] { f * N22, -f * N12 }, new[] { -f * N21, f * N11 } };
  }
}
