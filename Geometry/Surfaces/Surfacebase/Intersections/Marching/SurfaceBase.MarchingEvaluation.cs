using GeoNurbs.Geometry.Vectors;
using CachedMarchFrameData = (GeoNurbs.Geometry.Vectors.Vector3D Normal, GeoNurbs.Geometry.Vectors.Vector3D TangentU, GeoNurbs.Geometry.Vectors.Vector3D TangentV);
using CachedMarchDerivativeData = (GeoNurbs.Geometry.Vectors.Vector3D du, GeoNurbs.Geometry.Vectors.Vector3D dv, GeoNurbs.Geometry.Vectors.Vector3D n,
    GeoNurbs.Geometry.Vectors.Vector3D duu, GeoNurbs.Geometry.Vectors.Vector3D duv, GeoNurbs.Geometry.Vectors.Vector3D dvv);
namespace GeoNurbs.Geometry.Surfaces;
public abstract partial class SurfaceBase
{
  /// <summary>
  /// Holds one surface and fixed (u, v) coordinates. 
  /// It computes and caches the position, tangent derivatives, unit normal and second derivatives only when needed.
  /// </summary>
  /// <param name="surface">Surface of type <see cref="SurfaceBase"/></param>
  /// <param name="u">U parameter</param>
  /// <param name="v">V parameter</param>
  private struct MarchingSurfaceEvaluation(SurfaceBase surface, double u, double v)
  {
    public SurfaceBase Surface { get; } = surface;
    public double U { get; } = u;
    public double V { get; } = v;
    private Vector3D? point, normal;
    private CachedMarchFrameData? frame;
    // The first derivatives/normal already live in frame; cache only second partials.
    private (Vector3D duu, Vector3D duv, Vector3D dvv)? secondDerivatives;
    public Vector3D Point => point ??= Surface.Evaluate(U, V);
    public CachedMarchFrameData Frame => frame ??= Surface.CalculateNormal(U, V);
    public Vector3D UnitNormal => normal ??= Frame.Normal.Normalize();
    public void Prime(Vector3D evaluatedPoint, CachedMarchFrameData evaluatedFrame, Vector3D evaluatedNormal)
    {
      point = evaluatedPoint;
      frame = evaluatedFrame;
      normal = evaluatedNormal;
    }
    public CachedMarchDerivativeData Derivatives
    {
      get
      {
        var f = Frame;
        if (!secondDerivatives.HasValue)
        {
          // Keep the cached boundary-clamped frame, but evaluate second partials at the original UV.
          var d = Surface.EvaluatePointAndDerivatives(U, V, SurfaceDerivativeOrder.Second);
          secondDerivatives = (d.DerivativeUU, d.DerivativeUV, d.DerivativeVV);
        }
        var second = secondDerivatives.Value;
        return (f.TangentU, f.TangentV, f.Normal, second.duu, second.duv, second.dvv);
      }
    }
  }
  /// <summary>
  /// Holds those evaluations for both intersection surfaces at[u1, v1, u2, v2]. 
  /// It computes and caches the position, tangent derivatives, unit normal and second derivatives only when needed.
  /// Its Matches methods verify that the surfaces and coordinates match before
  /// </summary>
  /// <param name="first">First surface of type <see cref="SurfaceBase"/></param>
  /// <param name="second">Second surface of type <see cref="SurfaceBase"/></param>
  /// <param name="uv">Array of uv values of the two surfaces: [u1, v1, u2, v2]</param>
  private sealed class MarchingEvaluationPair(SurfaceBase first, SurfaceBase second, double[] uv)
  {
    public MarchingSurfaceEvaluation First = new(first, uv[0], uv[1]);
    public MarchingSurfaceEvaluation Second = new(second, uv[2], uv[3]);
    public bool Matches(SurfaceBase first, SurfaceBase second, double u1, double v1, double u2, double v2) =>
        ReferenceEquals(First.Surface, first) && ReferenceEquals(Second.Surface, second) &&
        First.U == u1 && First.V == v1 && Second.U == u2 && Second.V == v2;
    public bool Matches(SurfaceBase first, SurfaceBase second, double[] uv) =>
        Matches(first, second, uv[0], uv[1], uv[2], uv[3]);
  }
}