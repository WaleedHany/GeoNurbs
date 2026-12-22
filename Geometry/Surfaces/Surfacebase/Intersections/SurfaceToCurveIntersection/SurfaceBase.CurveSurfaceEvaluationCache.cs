using GeoNurbs.Geometry.Curves;
using GeoNurbs.Geometry.Vectors;

namespace GeoNurbs.Geometry.Surfaces;

public abstract partial class SurfaceBase
{
  /// <summary>
  /// Reuses exact-UV surface evaluations during a curve/surface search or one SSI target-boundary pass.
  /// </summary>
  /// <remarks>
  /// Neighboring curve intervals and multiple starting guesses repeatedly evaluate
  /// identical surface points and derivatives, particularly at patch boundaries.
  /// Positions are evaluated lazily; first and second partials are cached in their respective bundles using exact (u,v)
  /// double keys. There is no rounding, tolerance change or skipped candidate.
  /// Bounds and output extraction receive the original geometry, not this proxy.
  /// SSI can share the same proxy across known-candidate preparation and the four
  /// boundary searches against this target. Storage remains bounded per quantity;
  /// full caches bypass insertion and still evaluate normally. Discard the proxy
  /// after this pass; edits and later solves must never reuse its stored values.
  /// </remarks>
  private sealed class CachedSurfaceForCurveIntersectionRefinement : SurfaceBase
  {
    // Memory budget per quantity; this is not an accuracy or iteration limit.
    private const int MaximumCachedUvPairsPerQuantity = 32768;
    private readonly SurfaceBase source;
    private readonly Dictionary<(double U, double V), Vector3D> positions = new();
    // The unified API always caches first partials together and second partials together.
    // Each bundle therefore has exactly the old per-component UV capacity, with one hash lookup per bundle.
    private readonly Dictionary<(double U, double V), (Vector3D U, Vector3D V)> firstDerivatives = new();
    private readonly Dictionary<(double U, double V), (Vector3D UU, Vector3D UV, Vector3D VV)> secondDerivatives = new();

    /// <summary>
    /// Shares only read-only references used by candidate index mapping.
    /// </summary>
    public CachedSurfaceForCurveIntersectionRefinement(SurfaceBase source)
    { this.source = source; Points = source.Points; ControlPoints = source.ControlPoints; }

    /// <summary>
    /// Starts another boundary query without keeping a full cache permanently saturated.
    /// Only full quantities are cleared; their allocated storage is reused. Other entries
    /// remain available across boundaries. Within a query, full caches still evaluate normally.
    /// </summary>
    public void PrepareForNextBoundary()
    {
      if (positions.Count >= MaximumCachedUvPairsPerQuantity) positions.Clear();
      if (firstDerivatives.Count >= MaximumCachedUvPairsPerQuantity) firstDerivatives.Clear();
      if (secondDerivatives.Count >= MaximumCachedUvPairsPerQuantity) secondDerivatives.Clear();
    }

    /// <summary>
    /// Returns the original Evaluate value, reusing exact UV matches in this solve.
    /// </summary>
    public override Vector3D Evaluate(double u, double v)
    {
      if (positions.TryGetValue((u, v), out var value)) return value;
      value = source.Evaluate(u, v);
      if (positions.Count < MaximumCachedUvPairsPerQuantity) positions.Add((u, v), value);
      return value;
    }

    /// <summary>Reuses exact-UV values, requesting one combined source evaluation when any required value is missing.</summary>
    /// <remarks>Position-only trials remain lazy through Evaluate. Each quantity retains its original bounded cache.</remarks>
    public override SurfacePointEvaluation EvaluatePointAndDerivatives(double u, double v,
        SurfaceDerivativeOrder order = SurfaceDerivativeOrder.First)
    {
      if (order is not (SurfaceDerivativeOrder.First or SurfaceDerivativeOrder.Second))
        throw new ArgumentOutOfRangeException(nameof(order));
      var key = (u, v);
      bool hasPoint = positions.TryGetValue(key, out var point);
      bool hasFirst = firstDerivatives.TryGetValue(key, out var first);
      (Vector3D UU, Vector3D UV, Vector3D VV) second = default;
      bool hasSecond = order == SurfaceDerivativeOrder.First || secondDerivatives.TryGetValue(key, out second);
      if (!hasFirst || !hasSecond)
      {
        var requestedOrder = hasSecond ? SurfaceDerivativeOrder.First : SurfaceDerivativeOrder.Second;
        var sample = source.EvaluatePointAndDerivatives(u, v, requestedOrder);
        if (!hasPoint)
        {
          point = sample.Point;
          if (positions.Count < MaximumCachedUvPairsPerQuantity) positions.Add(key, point);
        }
        if (!hasFirst)
        {
          first = (sample.TangentU, sample.TangentV);
          if (firstDerivatives.Count < MaximumCachedUvPairsPerQuantity) firstDerivatives.Add(key, first);
        }
        if (!hasSecond)
        {
          second = (sample.DerivativeUU, sample.DerivativeUV, sample.DerivativeVV);
          if (secondDerivatives.Count < MaximumCachedUvPairsPerQuantity) secondDerivatives.Add(key, second);
        }
      }
      else if (!hasPoint) point = Evaluate(u, v); // Existing derivatives need no recomputation.
      return new(point, first.U, first.V, second.UU, second.UV, second.VV);
    }

    // These geometry operations are not used by refinement. Delegate without
    // introducing alternate geometry or modifying the original control nets.
    public override void GetBorderCurves() => source.GetBorderCurves();
    public override List<Vector4D> GetIsoparametricCurveControlPoints(double parameter, char direction)
        => source.GetIsoparametricCurveControlPoints(parameter, direction);
    public override CurveBase GetIsoParametricCurveInU(double v) => source.GetIsoParametricCurveInU(v);
    public override CurveBase GetIsoParametricCurveInV(double u) => source.GetIsoParametricCurveInV(u);
  }
}
