using GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections;
using GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections.Marching;
using GeoNurbs.Geometry.Vectors;
using Math = System.Math;

namespace GeoNurbs.Geometry.Surfaces;

public abstract partial class SurfaceBase
{
  /// <summary>
  /// Refines an initial intersection estimate near tangency and obtains
  /// the 3D marching direction at the updatedParameters point.
  /// </summary>
  /// <param name="s1">First surface of type <see cref="SurfaceBase"/></param>
  /// <param name="s2">Second surface of type <see cref="SurfaceBase"/></param>
  /// <param name="q">
  /// The initial UV parameters in the order [u1, v1, u2, v2].
  /// Updated in place after a verified shallow regular correction or tangential refinement.
  /// A null direction can therefore still accompany corrected regular UV parameters;
  /// exactAnalysis identifies that case. Failed corrections leave the array unchanged.
  /// </param>
  /// <param name="settings">The tolerances and iteration limits used to classify and refine the contact.</param>
  /// <returns>
  /// Marching direction if the updatedParameters surface points coincide within
  /// tolerance, their normals point in the same or opposite directions within
  /// tolerance, and the curvature test finds a single tangent line, otherwise returns null
  /// </returns>
  static Vector3D? TryRefineTangentialIntersection(SurfaceBase s1, SurfaceBase s2, double[] q,
      MarchingSettings settings, out TangencyAnalysis? exactAnalysis)
  {
    exactAnalysis = null;
    var n1 = s1.CalculateNormal(q[0], q[1]).Normal.Normalize();
    var n2 = s2.CalculateNormal(q[2], q[3]).Normal.Normalize();
    var cross = n1.CrossProduct(n2);
    double sine = cross.Norm();
    // Reguar tangency case
    if (sine >= settings.NearTangencyThreshold)
    {
      if (double.IsFinite(sine) && sine > settings.ExactTangencyThreshold)
        exactAnalysis = new(TangencyClassification.Regular, new[] { cross.Normalize() });
      return null;
    }
    var origin = s1.Evaluate(q[0], q[1]);
    if (!((origin - s2.Evaluate(q[2], q[3])).Norm() <= settings.DistanceTolerance)) return null;
    var candidateTangent = ClassifyTangency(s1, s2, q[0], q[1], q[2], q[3], settings.NearTangencyThreshold);

    // The curvature calculation is identical for both thresholds when the
    // normals also satisfy the exact threshold. Otherwise exact classification
    // takes the Regular path, whose cross product is already available here.
    exactAnalysis = sine > settings.ExactTangencyThreshold ? new(TangencyClassification.Regular, new[] { cross.Normalize() }) : candidateTangent;

    // Nearly parallel normals can still describe two distinct regular branches.
    // First localize a regular crossing with S1-S2=0 and a fixed marching plane.
    // Only the contact path below enforces aligned normals; applying that first
    // could move both nearby branches onto the same approximate contact line.
    // Keep established repeated-contact recovery unless gap/sin(angle) is already
    // small; that ratio only selects a check, and CorrectMarch still verifies it.
    if (exactAnalysis.Kind == TangencyClassification.Regular &&
        (candidateTangent.Kind != TangencyClassification.RepeatedDirection ||
         origin.Subtract(s2.Evaluate(q[2], q[3])).Norm() <= settings.DistanceTolerance * sine))
    {
      var regularParameters = (double[])q.Clone();
      if (CorrectMarchOnConstraintPlane(s1, s2, regularParameters, origin, cross.Normalize(), 0, settings, out _, true))
      {
        if (regularParameters.AsSpan().SequenceEqual(q)) return null;
        var regularAnalysis = ClassifyTangency(s1, s2, regularParameters[0], regularParameters[1],
            regularParameters[2], regularParameters[3], settings.ExactTangencyThreshold);
        if (regularAnalysis.Kind == TangencyClassification.Regular)
        {
          Array.Copy(regularParameters, q, q.Length);
          exactAnalysis = regularAnalysis;
          return null;
        }
      }
    }

    if (candidateTangent.Kind != TangencyClassification.RepeatedDirection) return null;

    var updatedParameters = (double[])q.Clone();
    if (!TryFindTangentialIntersection(s1, s2, updatedParameters, origin, candidateTangent.Directions[0], 0, settings, out _))
      return null;

    var updatedTangent = exactAnalysis is { } originalAnalysis && updatedParameters.AsSpan().SequenceEqual(q)
        ? originalAnalysis
        : ClassifyTangency(s1, s2, updatedParameters[0], updatedParameters[1], updatedParameters[2], updatedParameters[3],
            settings.ExactTangencyThreshold);

    if (updatedTangent.Kind != TangencyClassification.RepeatedDirection) return null;
    Array.Copy(updatedParameters, q, q.Length);
    exactAnalysis = updatedTangent;
    return updatedTangent.Directions[0];
  }

  private readonly record struct RepeatedContactResidual(Vector3D Gap, Vector3D NormalGap, double Station)
  {
    public double SquaredError(double normalScale) =>
        Gap.DistanceSquared() + Station * Station + NormalGap.DistanceSquared() * normalScale * normalScale;
  }

  /// <summary>
  /// Finds the UV parameters of a tangential intersection estimate
  /// to the requested position along a supplied marching direction.
  /// </summary>
  /// <param name="s1">The first surface.</param>
  /// <param name="s2">The second surface.</param>
  /// <param name="q">
  /// Parameters [u1, v1, u2, v2], updated in place during correction.
  /// May contain partial updates if correction fails.
  /// </param>
  /// <param name="origin">The initial point for the marching step.</param>
  /// <param name="tangent">The unit vector representing marching direction.</param>
  /// <param name="step">The requested displacement from origin along tangent.</param>
  /// <param name="settings">Correction tolerances and iteration limits.</param>
  /// <returns>
  /// True if the surface points coincide, their normals are parallel or
  /// antiparallel, and the requested displacement is reached within
  /// tolerance. Otherwise, false.
  /// q is updated in place with the last attempted correction, which may be partial.
  /// </returns>
  static bool TryFindTangentialIntersection(SurfaceBase s1, SurfaceBase s2, double[] q, Vector3D origin,
     Vector3D tangent, double step, MarchingSettings settings, out int iterations)
  {
    // Straight tangential predictors are often already correct. Check them
    // without allocating evaluation storage or computing second derivatives.
    iterations = 0;
    var f1 = s1.CalculateNormal(q[0], q[1]);
    var f2 = s2.CalculateNormal(q[2], q[3]);
    var n1 = f1.Normal.Normalize();
    var n2 = f2.Normal.Normalize();
    if (!(n1.CrossProduct(tangent).Normalize().Norm() > 0 && n2.Norm() > 0)) return false;
    var p1 = s1.Evaluate(q[0], q[1]);
    var p2 = s2.Evaluate(q[2], q[3]);
    double orientation = n1.DotProduct(n2) < 0 ? -1 : 1;
    double tolerance = Math.Min(settings.DistanceTolerance, 1e-9);
    if ((p1 - p2).Norm() <= tolerance && Math.Abs((p1 - origin).DotProduct(tangent) - step) <= tolerance &&
        (n1 - orientation * n2).Norm() <= settings.ExactTangencyThreshold)
      return true;
    var evaluation = new MarchingEvaluationPair(s1, s2, q);
    evaluation.First.Prime(p1, f1, n1);
    evaluation.Second.Prime(p2, f2, n2);
    return TryFindTangentialIntersection(s1, s2, q, origin, tangent, step, settings,
        out iterations, evaluation, out _);
  }

  // Carries accepted point evaluations back to midpoint validation. Trial data
  // is attached to immutable UV coordinates, so rejected trials cannot poison it.
  private static bool TryFindTangentialIntersection(SurfaceBase s1, SurfaceBase s2, double[] q, Vector3D origin,
      Vector3D tangent, double step, MarchingSettings settings, out int iterations,
      MarchingEvaluationPair? initialEvaluation, out MarchingEvaluationPair evaluation)
  {
    iterations = 0;
    var current = initialEvaluation is not null && initialEvaluation.Matches(s1, s2, q)
        ? initialEvaluation : new MarchingEvaluationPair(s1, s2, q);
    evaluation = current;
    var initial = current;
    var normal1 = current.First.UnitNormal;
    var normal2 = current.Second.UnitNormal;
    var transverse = normal1.CrossProduct(tangent).Normalize();
    // The tangent and transverse directions must be well-defined to solve the linear system.
    if (!(transverse.Norm() > 0 && normal2.Norm() > 0)) return false;
    double orientation = normal1.DotProduct(normal2) < 0 ? -1 : 1;
    double distanceTolerance = Math.Min(settings.DistanceTolerance, 1e-9);
    var residual = Residual(current);
    var trial = new double[4];

    for (int i = 0; i <= settings.MaximumNewtonIterations; i++)
    {
      if (residual.Gap.Norm() <= distanceTolerance && Math.Abs(residual.Station) <= distanceTolerance &&
          residual.NormalGap.Norm() <= settings.ExactTangencyThreshold)
        return true;

      if (iterations == settings.MaximumNewtonIterations) return false;
      iterations++; // Report actual correction effort to the step controller.


      // Preserve the existing fixed linearization, but evaluate its derivatives
      // only if a Newton update is needed. Already-correct points need none.
      var a = initial.First.Derivatives;
      var b = initial.Second.Derivatives;
      // Get the derivatives of the unit normals with respect to the UV parameters.
      if (!CalculateSurfaceNormalDerivatives(a.du, a.dv, a.duu, a.duv, a.dvv, out var au, out var av) ||
          !CalculateSurfaceNormalDerivatives(b.du, b.dv, b.duu, b.duv, b.dvv, out var bu, out var bv))
        return false;

      // we want to get Δu1, Δv1, Δu2, Δv2 representing the new direction for u and v parameters for both surfaces
      // F1 = (p1 - p2). tangent = 0
      //    If F1 is nonzero, the two points are displaced from each other along the marching direction.
      // F2 = (p1 - p2). transverse = 0, // where transverse is the bi-normal = n1.cross(tangent).normalize(), => (2)
      //    If F2 is nonzero, the two points have a sideways displacement in the tangent plane.
      // F3 = (n1 - σ * n2). transverse = 0, // where σ is orientyation direction +1 or -1
      //    This checks the transverse component of the normal mismatch.
      //    On the tangent cylinders, moving sideways away from contact turns their normals differently.
      //    Reducing this residual helps move the estimate back onto the contact line.
      // F4 = (p1 - origin). tangent - step = 0, // where step is the marching step along the tangent direction, and origin is the previous point
      //    This selects the next point along the contact line.For example;
      //    if (h = 0.05), the updatedParameters point must be 0.05 model units ahead along tangent.
      //    It can also move sideways as required by the surface curvature.
      // =================================================================================== //
      // A Jacobian matrix is a grid of all first-order partial derivatives
      // of a vector-valued function with multiple inputs and multiple outputs
      // The Jacobian tells us how each residual changes when we change each UV parameter.
      // Since; q = [u1, v1, u2, v2]
      // Jij = ∂Fi/∂qj
      // for example: J11 = ∂F1/∂u1 = ∂((p1 - p2).tangent)/∂u1 = (∂p1/∂u1).tangent = Su1.tangent
      // =================================================================================== //
      // Giving us these equations:
      // J = |t.S1u  t.Siv  -t.S2u    -t.S2v  |
      //     |b.S1u  b.S1v  -b.S2u    -b.S2v  |
      //     |b.n1u  b.n1v  -σ*b.n2u  -σ*b.n2v|
      //     |t.S1u  t.S1v  0         0       |
      // The last two entries in row 4 are zero because that equation measures the position of
      // surface 1’s point relative to Origin (previous point).
      double[,] jacobian =
      {
        { tangent.DotProduct(a.du), tangent.DotProduct(a.dv), -tangent.DotProduct(b.du), -tangent.DotProduct(b.dv) },
        { transverse.DotProduct(a.du), transverse.DotProduct(a.dv), -transverse.DotProduct(b.du), -transverse.DotProduct(b.dv) },
        { transverse.DotProduct(au), transverse.DotProduct(av), -orientation * transverse.DotProduct(bu), -orientation * transverse.DotProduct(bv) },
        { tangent.DotProduct(a.du), tangent.DotProduct(a.dv), 0, 0 }
      };
      // The right-hand side of the linear system is the negative of the residuals,
      // which represent how far off we are from satisfying the four conditions.
      double[] rhs = { 
        -residual.Gap.DotProduct(tangent),
        -residual.Gap.DotProduct(transverse),
        -residual.NormalGap.DotProduct(transverse),
        -residual.Station 
      };

      // Near the current estimate, Newton uses the linear approximation
      // J * Δq = -F(q) to predict how to update the UV parameters.
      if (!SolveLinearSystem(jacobian, rhs, out var delta)) return false;

      // Save the error at the current UV parameters.
      // In this method, the error combines: E = |position gap| ^2 + station error ^2 + InitialStep ^2 |normal mismatch| ^2.
      // E = ||p1 - p2||^2 + ||n1 - σ * n2||^2 + (p1 - origin).tangent^2
      double previous = residual.SquaredError(settings.InitialStep);
      bool improved = false;
      // Backtracking line search:
      // chooses how much of the calculated Newton correction to apply.
      // A full correction can overshoot, so it tries progressively smaller fractions until the error decreases.
      // We want to find a step size (damping factor) that reduces the residual error.
      for (double damping = 1; damping >= 1.0 / 1024; damping *= .5) // correction fractions 1, ½, ¼, …, 1/1024.
      {
        // q_new = q_old + damping * Δq
        for (int k = 0; k < q.Length; k++) 
          trial[k] = Math.Clamp(q[k] + damping * delta[k], 0, 1);
        // Check new UV parameters for reduced error. If the error is smaller, accept the new parameters.
        var trialEvaluation = current.Matches(s1, s2, trial)
            ? current : new MarchingEvaluationPair(s1, s2, trial);
        var next = Residual(trialEvaluation);
        if (!(next.SquaredError(settings.InitialStep) < previous)) continue;
        Array.Copy(trial, q, q.Length);
        residual = next;
        current = trialEvaluation;
        evaluation = current;
        improved = true;
        break;
      }
      if (!improved) return false;
    }
    return false;

    RepeatedContactResidual Residual(MarchingEvaluationPair values)
    {
      var p1 = values.First.Point;
      var p2 = values.Second.Point;
      var n1 = values.First.UnitNormal;
      var n2 = values.Second.UnitNormal;
      var normalGap = n1.Norm() > 0 && n2.Norm() > 0
          ? n1 - (orientation * n2)
          : new Vector3D(double.NaN, double.NaN, double.NaN);
      return new(p1 - p2, normalGap, (p1 - origin).DotProduct(tangent) - step);
    }
  }

  /// <summary>
  /// Computes the partial derivatives of the unit surface normal with
  /// respect to the U and V parameters.
  /// </summary>
  /// <param name="du">The first surface derivative in U.</param>
  /// <param name="dv">The first surface derivative in V.</param>
  /// <param name="duu">The second surface derivative in U.</param>
  /// <param name="duv">The mixed second surface derivative in U and V.</param>
  /// <param name="dvv">The second surface derivative in V.</param>
  /// <param name="nu">
  /// On success, the derivative of the unit normal with respect to U,
  /// holding V fixed.
  /// </param>
  /// <param name="nv">
  /// On success, the derivative of the unit normal with respect to V,
  /// holding U fixed.
  /// </param>
  /// <returns>
  /// <see langword="true"/> if the cross product of the first derivatives
  /// has finite, nonzero length and both normal derivatives are finite.
  /// Otherwise, <see langword="false"/>.
  /// </returns>
  /// <remarks>
  /// Let C = Su × Sv and n = C / |C|. For either parameter p (U or V),
  /// compute Cp using the cross-product rule, then differentiate the
  /// normalization:
  /// np = (Cp - n * Dot(n, Cp)) / |C|.
  /// The tangency corrector uses these derivatives in the Newton Jacobian
  /// to predict how a UV update changes the normal mismatch across the
  /// contact line. This supplies a first-order correction where the
  /// positional gap opens quadratically.
  ///
  /// See <see href="https://www.allisone.co.jp/note/mathematics/derivative/matrix-calculus/proofs-ch12_en.html">
  /// Derivative of Normalized Vector, §12.2, Eq. (12-2-10)</see>
  /// for the normalization Jacobian.
  /// </remarks>
  static bool CalculateSurfaceNormalDerivatives(Vector3D du, Vector3D dv, Vector3D duu, Vector3D duv,
      Vector3D dvv, out Vector3D nu, out Vector3D nv)
  {
    nu = nv = default;
    var cross = du.CrossProduct(dv);
    double length = cross.Norm();
    if (!(length > 0) || !double.IsFinite(length)) return false;
    var n = cross * (1 / length);
    // Derivatives of the unnormalized normal vector w.r.t. a direction:
    // ex. d/du (Su x Sv) = Suu x Sv + Su x Suv
    var u = duu.CrossProduct(dv) + du.CrossProduct(duv);
    var v = duv.CrossProduct(dv) + du.CrossProduct(dvv);
    nu = (u - n * n.DotProduct(u)) * (1 / length);
    nv = (v - n * n.DotProduct(v)) * (1 / length);
    return IsVectorFinite(nu) && IsVectorFinite(nv);
  }
}
