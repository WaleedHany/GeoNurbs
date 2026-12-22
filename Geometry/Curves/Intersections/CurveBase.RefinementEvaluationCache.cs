using GeoNurbs.Geometry.Vectors;
namespace GeoNurbs.Geometry.Curves;

public abstract partial class CurveBase
{
  /// <summary>
  /// Creates a per-solve numerical evaluation cache; keep the original curve for bounds and extraction.
  /// </summary>
  internal static CurveBase CacheIntersectionRefinementEvaluations(CurveBase source)
      => new CachedCurveForIntersectionRefinement(source);

  /// <summary>
  /// Read-only per-solve curve proxy that memoizes exact-parameter evaluations shared by refinement starting guesses.
  /// </summary>
  /// <remarks>
  /// Used only by numerical refinement. Bounding and extraction still receive the
  /// original curve, preserving NURBS type-specific bounds and geometry behavior.
  /// Position, tangent and second derivative have separate caches; an evaluation
  /// is computed only when requested. Exact double keys introduce no parameter
  /// quantization or tolerance changes. The proxy is discarded after each solve,
  /// so subsequent edits never reuse stale geometry. Memory limits bypass insertion
  /// when full; they never change an evaluation or terminate refinement.
  /// </remarks>
  private sealed class CachedCurveForIntersectionRefinement : CurveBase
  {
    // Storage budget per evaluated quantity, not a geometric/precision threshold.
    private const double MaximumCachedParametersPerQuantity = 2e15;
    private readonly CurveBase source;
    private readonly Dictionary<double, Vector3D> positions = new();
    private readonly Dictionary<double, Vector3D> tangents = new();
    private readonly Dictionary<double, Vector3D> secondDerivatives = new();

    /// <summary>
    /// Shares the read-only sample reference used to map candidate indices to parameters.
    /// </summary>
    public CachedCurveForIntersectionRefinement(CurveBase source)
    { this.source = source; Points = source.Points; }

    /// <summary>
    /// Returns the curve position, reusing an exact parameter match from this solve.
    /// </summary>
    public override Vector3D Evaluate(double parameter)
    {
      if (positions.TryGetValue(parameter, out var point)) return point;
      point = source.Evaluate(parameter);
      if (positions.Count < MaximumCachedParametersPerQuantity) positions.Add(parameter, point);
      return point;
    }

    /// <summary>
    /// Returns the curve tangent, computed once per cached parameter.
    /// </summary>
    public override Vector3D CalculateTangent(double parameter)
    {
      if (tangents.TryGetValue(parameter, out var tangent)) return tangent;
      tangent = source.CalculateTangent(parameter);
      if (tangents.Count < MaximumCachedParametersPerQuantity) tangents.Add(parameter, tangent);
      return tangent;
    }

    /// <summary>
    /// Returns the curve second derivative, evaluated only when recovery requires it.
    /// </summary>
    public override Vector3D CalculateSecondDerivative(double parameter)
    {
      if (secondDerivatives.TryGetValue(parameter, out var derivative)) return derivative;
      derivative = source.CalculateSecondDerivative(parameter);
      if (secondDerivatives.Count < MaximumCachedParametersPerQuantity) secondDerivatives.Add(parameter, derivative);
      return derivative;
    }

    internal override bool SupportsCombinedEvaluation => source.SupportsCombinedEvaluation;
    internal override bool CanShareDerivativeOrders => source.CanShareDerivativeOrders;

    /// <summary>Shares missing point/derivative work while keeping the existing per-solve cache limits and exact keys.</summary>
    public override CurvePointEvaluation EvaluatePointAndDerivatives(double parameter,
        CurveDerivativeOrder order = CurveDerivativeOrder.First)
    {
      if (order is not (CurveDerivativeOrder.First or CurveDerivativeOrder.Second))
        throw new ArgumentOutOfRangeException(nameof(order));
      bool hasPoint = positions.TryGetValue(parameter, out var point);
      bool hasTangent = tangents.TryGetValue(parameter, out var tangent);
      Vector3D second = default;
      bool hasSecond = order == CurveDerivativeOrder.First || secondDerivatives.TryGetValue(parameter, out second);
      int missing = (hasPoint ? 0 : 1) + (hasTangent ? 0 : 1) + (hasSecond ? 0 : 1);
      // Custom single-quantity overrides must not be called twice for an already cached value.
      bool allMissing = !hasPoint && !hasTangent && (order == CurveDerivativeOrder.First || !hasSecond);
      if (missing > 1 && (allMissing || source.CanShareDerivativeOrders ||
          (!hasPoint && !hasTangent && source.SupportsCombinedEvaluation)))
      {
        var requestedOrder = hasSecond ? CurveDerivativeOrder.First : CurveDerivativeOrder.Second;
        var sample = source.EvaluatePointAndDerivatives(parameter, requestedOrder);
        if (!hasPoint)
        {
          point = sample.Point;
          if (positions.Count < MaximumCachedParametersPerQuantity) positions.Add(parameter, point);
        }
        if (!hasTangent)
        {
          tangent = sample.Tangent;
          if (tangents.Count < MaximumCachedParametersPerQuantity) tangents.Add(parameter, tangent);
        }
        if (!hasSecond)
        {
          second = sample.SecondDerivative;
          if (secondDerivatives.Count < MaximumCachedParametersPerQuantity) secondDerivatives.Add(parameter, second);
        }
      }
      else
      {
        // These keys were checked above; do not perform the same dictionary lookup again.
        if (!hasPoint)
        {
          point = source.Evaluate(parameter);
          if (positions.Count < MaximumCachedParametersPerQuantity) positions.Add(parameter, point);
        }
        if (!hasTangent)
        {
          tangent = source.CalculateTangent(parameter);
          if (tangents.Count < MaximumCachedParametersPerQuantity) tangents.Add(parameter, tangent);
        }
        if (!hasSecond)
        {
          second = source.CalculateSecondDerivative(parameter);
          if (secondDerivatives.Count < MaximumCachedParametersPerQuantity) secondDerivatives.Add(parameter, second);
        }
      }
      return new(point, tangent, second);
    }
  }
}