using GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections;
using GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections.Marching;
using GeoNurbs.Geometry.Vectors;
namespace GeoNurbs.Geometry.Surfaces;

/// <summary>
/// Optional per-solve counters. Use a separate instance for each concurrent solve.
/// </summary>
public sealed class MarchingStepDiagnostics
{
  public int PredictionAttempts { get; internal set; }
  public int CorrectionFailures { get; internal set; }
  public int GeometricRejections { get; internal set; }
  public int MidpointChecks { get; internal set; }
  public int SmallStepMidpointsSkipped { get; internal set; }
  public int MidpointCorrections { get; internal set; }
  public int NewtonIterations { get; internal set; }
  public int AcceptedSegments { get; internal set; }
}

public abstract partial class SurfaceBase
{
  /// <summary>
  /// Limits the proposed tangent projected step using curvature estimated
  /// from the preceding segment and its change in unit tangent.
  /// </summary>
  /// <remarks>
  /// For a circle with curvature k and tolerance e, let r = e * k.
  /// Its allowed chord has tangent projection 2*(1-r)*sqrt(r*(2-r))/k.
  /// Also limit turning to MaximumTangentTurn. This is a local estimate,
  /// not a geometric guarantee, eligible small steps may skip midpoint validation.
  /// Straight or invalid estimates keep the proposed step, whose growth is
  /// already limited by the acceptance logic in TraceMarch.
  /// Related reference: Huang and Zhu, A Practical Algorithm for Surface/Surface
  /// Intersection, Section 2.4 (curvature/chord-tolerance step selection).
  /// https://www.linghuang.org/research/paper/intersection.htm
  /// </remarks>
  private static double ChooseCurvatureLimitedMarchStep(List<MarchingPoint> points,
      Vector3D tangent, double proposed, MarchingSettings settings)
  {
    double result = Math.Clamp(proposed, settings.MinimumStep, settings.MaximumStep);
    if (points.Count < 2) return result;
    var previous = points[^2];
    double length = (points[^1].Point - previous.Point).Norm();
    double angle = Math.Atan2(previous.Tangent.CrossProduct(tangent).Norm(),
        Math.Clamp(previous.Tangent.DotProduct(tangent), -1, 1));

    if (!(length > 0) || !double.IsFinite(length) || !double.IsFinite(angle) || angle <= 1e-8)
      return result;
    double curvature = angle / length;
    // 2*sin(angle/4)^2 avoids cancellation in 1-cos(angle/2).
    double ratio = Math.Min(settings.ChordTolerance * curvature, 
      2 * Math.Pow(Math.Sin(settings.MaximumTangentTurn / 4), 2));

    double limit = 2 * (1 - ratio) * Math.Sqrt(ratio * (2 - ratio)) / curvature;
    return double.IsFinite(limit) && limit > 0
        ? Math.Max(settings.MinimumStep, Math.Min(result, limit)) : result;
  }

  /// <summary>
  /// Verifies a corrected segment's tangent continuity and a corrected
  /// midpoint's distance to its chord before allowing a larger marching step.
  /// </summary>
  /// <remarks>
  /// The midpoint is constrained to half the tangent-projected step. A UV
  /// midpoint already satisfying the position/plane constraints is reused;
  /// otherwise the same corrector as the endpoint is applied. Normal alignment
  /// is additionally required for tangential contact. These local tests reduce
  /// branch jumps and missed bending but do not certify global topology or
  /// bound the deviation everywhere along an arbitrary intersection curve.
  /// Eligible small steps may bypass the midpoint after endpoint/tangent checks,
  /// using a length cutoff capped by ChordTolerance. This is a heuristic:
  /// a small endpoint distance does not certify the intervening curve's shape.
  /// The caller forces midpoint checks for first/retried/closing segments and
  /// when entering near tangency or tracing from an inconclusive classification.
  /// </remarks>
  private static bool ValidateMarchSegment(SurfaceBase s1, SurfaceBase s2,
      double[] from, double[] to, Vector3D origin, Vector3D tangent, double step,
      MarchingPoint endpoint, bool repeatedContact, MarchingSettings settings, out int iterations,
      bool forceMidpointCheck = false)
    => ValidateMarchSegment(s1, s2, from, to, origin, tangent, step, endpoint, repeatedContact,
          settings, out iterations, out _, forceMidpointCheck);

  /// <summary>Validate the step and optionally retain a corrected midpoint for interpolation.</summary>
  private static bool ValidateMarchSegment(SurfaceBase s1, SurfaceBase s2,
      double[] from, double[] to, Vector3D origin, Vector3D tangent, double step,
      MarchingPoint endpoint, bool repeatedContact, MarchingSettings settings, out int iterations,
      out MarchingPoint? fitPoint, bool forceMidpointCheck, MarchingPoint? segmentStart = null)
  {
    fitPoint = null;
    iterations = 0;
    double minimumDot = Math.Cos(settings.MaximumTangentTurn);
    if (!IsVectorFinite(endpoint.Tangent) || !IsVectorFinite(tangent) ||
        endpoint.Tangent.DotProduct(tangent) < minimumDot) return false;
    var chord = endpoint.Point - origin;
    double chordSquared = chord.DistanceSquared();
    if (!(chordSquared > 0) || !double.IsFinite(chordSquared) || !double.IsFinite(step) || step <= 0) return false;

    // Compare the actual chord as well as the projected predictor distance:
    // correction can move sideways, making the segment longer than its step.
    double cutoff = settings.MidpointCheckStepThreshold; // Math.Min(settings.MidpointCheckStepThreshold, settings.ChordTolerance);
    if (!forceMidpointCheck && cutoff > 0 && step <= cutoff && chordSquared <= cutoff * cutoff)
    {
      if (settings.StepDiagnostics is { } skipped) skipped.SmallStepMidpointsSkipped++;
      return true;
    }

    if (settings.StepDiagnostics is { } diagnostics) diagnostics.MidpointChecks++;
    var middle = new double[4];
    for (int k = 0; k < 4; k++) middle[k] = .5 * (from[k] + to[k]);
    // The tangential path reuses point, frame and derivative data throughout
    // normal checking, correction and final curvature classification.
    MarchingEvaluationPair? evaluation = repeatedContact ? new(s1, s2, middle) : null;
    var p1 = evaluation?.First.Point ?? s1.Evaluate(middle[0], middle[1]);
    var p2 = evaluation?.Second.Point ?? s2.Evaluate(middle[2], middle[3]);
    double tolerance = repeatedContact ? Math.Min(settings.DistanceTolerance, 1e-9) : settings.DistanceTolerance;
    bool alreadyCorrected = IsVectorFinite(p1) && IsVectorFinite(p2) &&
        (p1 - p2).Norm() <= tolerance && Math.Abs((p1 - origin).DotProduct(tangent) - step * .5) <= tolerance;
    double endpointSine = repeatedContact ? 0 : endpoint.Du1.CrossProduct(endpoint.Dv1).Normalize()
        .CrossProduct(endpoint.Du2.CrossProduct(endpoint.Dv2).Normalize()).Norm();
    bool shallowRegular = endpointSine > settings.ExactTangencyThreshold && endpointSine < settings.NearTangencyThreshold;
    // A small midpoint gap does not locate a shallow crossing. Verify the spatial correction too.
    if (shallowRegular && (p1 - p2).DistanceSquared() != 0) alreadyCorrected = false;
    if (alreadyCorrected && repeatedContact)
    {
      var n1 = evaluation!.First.UnitNormal;
      var n2 = evaluation!.Second.UnitNormal;
      alreadyCorrected = IsVectorFinite(n1) && IsVectorFinite(n2) && n1.Norm() > 0 && n2.Norm() > 0 &&
          Math.Min((n1 - n2).Norm(), (n1 + n2).Norm()) <= settings.ExactTangencyThreshold;
    }
    if (!alreadyCorrected)
    {
      if (settings.StepDiagnostics is { } counters) counters.MidpointCorrections++;
      bool corrected = repeatedContact
          ? TryFindTangentialIntersection(s1, s2, middle, origin, tangent, step * .5, settings, out iterations, evaluation, out evaluation)
          : CorrectMarchOnConstraintPlane(s1, s2, middle, origin, tangent, step * .5, settings, out iterations, shallowRegular);

      if (settings.StepDiagnostics is { } stats) stats.NewtonIterations += iterations;
      if (!corrected) return false;
      p1 = evaluation?.First.Point ?? s1.Evaluate(middle[0], middle[1]);
    }

    if (!IsVectorFinite(p1)) return false;
    double fraction = Math.Clamp((p1 - origin).DotProduct(chord) / chordSquared, 0, 1);
    if ((p1 - (origin + fraction * chord)).Norm() > settings.ChordTolerance) return false;

    // Check midpoint direction as well: compatible end points alone can hide a turn.
    var frame1 = evaluation is null ? s1.CalculateNormal(middle[0], middle[1]) : default;
    var normal1 = evaluation?.First.UnitNormal ?? frame1.Normal.Normalize();
    var frame2 = evaluation is null ? s2.CalculateNormal(middle[2], middle[3]) : default;
    var normal2 = evaluation?.Second.UnitNormal ?? frame2.Normal.Normalize();
    if (!IsVectorFinite(normal1) || !IsVectorFinite(normal2) || normal1.Norm() == 0 || normal2.Norm() == 0) return false;
    var cross = normal1.CrossProduct(normal2);
    Vector3D direction;
    if (!repeatedContact && cross.Norm() > settings.ExactTangencyThreshold)
      direction = cross.Normalize();
    else
    {
      var analysis = ClassifyTangency(s1, s2, middle[0], middle[1], middle[2], middle[3], settings.ExactTangencyThreshold, evaluation);
      if (repeatedContact && analysis.Kind != TangencyClassification.RepeatedDirection) return false;
      if (analysis.Directions.Count == 0) return false;
      direction = analysis.Directions[0];
      for (int i = 1; i < analysis.Directions.Count; i++)
        if (Math.Abs(analysis.Directions[i].DotProduct(tangent)) > Math.Abs(direction.DotProduct(tangent)))
          direction = analysis.Directions[i];
    }
    if (direction.DotProduct(tangent) < 0) direction = -direction;
    if (!(direction.DotProduct(tangent) >= minimumDot && direction.DotProduct(endpoint.Tangent) >= minimumDot)) return false;

    // Estimate the cubic fit between the endpoints using the verified midpoint we already have.
    // At half chord length Hermite gives H = (P0+P1)/2 + |chord|*(T0-T1)/8.
    // Ignore displacement along the middle tangent since the correction plane fixes projected travel.
    if (settings.InterpolationTolerance > 0 && !repeatedContact && !shallowRegular && fraction > .25 && fraction < .75)
    {
      double fitTolerance = settings.InterpolationTolerance;
      var error = (p1 - origin) - .5 * chord - (Math.Sqrt(chordSquared) / 8) * (tangent - endpoint.Tangent);
      // A smooth 3D segment can still change speed rapidly in UV. Keep the
      // corrected midpoint for fitting only, without changing the next march step.
      if (error.CrossProduct(direction).DistanceSquared() > fitTolerance * fitTolerance ||
          (segmentStart != null &&
           (DerivativeMagnitudeChangedByMoreThanTwofold(segmentStart.Du1, endpoint.Du1) ||
            DerivativeMagnitudeChangedByMoreThanTwofold(segmentStart.Dv1, endpoint.Dv1) ||
            DerivativeMagnitudeChangedByMoreThanTwofold(segmentStart.Du2, endpoint.Du2) ||
            DerivativeMagnitudeChangedByMoreThanTwofold(segmentStart.Dv2, endpoint.Dv2))))
        fitPoint = new(s1, s2, middle[0], middle[1], middle[2], middle[3],
            frame1.TangentU, frame1.TangentV, frame2.TangentU, frame2.TangentV, p1, direction);
    }
    return true;
  }

  /// <summary>Compare squared lengths so a factor of two needs no division or square root.</summary>
  private static bool DerivativeMagnitudeChangedByMoreThanTwofold(Vector3D start, Vector3D end)
  {
    const double ratio = 2;
    double startSquared = start.DistanceSquared();
    double endSquared = end.DistanceSquared();
    return Math.Max(startSquared, endSquared) > ratio * ratio * Math.Min(startSquared, endSquared);
  }
}
