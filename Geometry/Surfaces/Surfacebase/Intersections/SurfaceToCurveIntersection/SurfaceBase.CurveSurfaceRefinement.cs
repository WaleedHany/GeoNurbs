using GeoNurbs.Geometry.Curves;
using GeoNurbs.Geometry.Vectors;

namespace GeoNurbs.Geometry.Surfaces;

public abstract partial class SurfaceBase
{
  private static readonly CurveSurfaceIntersectionSettings DefaultCurveSurfaceSettings = new();

  /// <summary>Refines an isolated curve/surface intersection using explicit accuracy settings.</summary>
  /// <param name="surface">Surface S(u,v).</param>
  /// <param name="surfaceStartU">First candidate U sample index.</param>
  /// <param name="surfaceStartV">First candidate V sample index.</param>
  /// <param name="surfaceEndU">Last candidate U sample index.</param>
  /// <param name="surfaceEndV">Last candidate V sample index.</param>
  /// <param name="curve">Curve C(t).</param>
  /// <param name="curveStart">First candidate curve sample index.</param>
  /// <param name="curveEnd">Last candidate curve sample index.</param>
  /// <param name="points">Uniform [0,1] surface grid, with U as rows.</param>
  /// <param name="settings">Named accuracy, convergence and iteration settings.</param>
  /// <returns>Verified (surface U, surface V, curve t), or null if refinement fails.</returns>
  /// <remarks>Null is not a proof of exclusion. Overlap intervals require a separate result representation.</remarks>
  public static (double U1, double V1, double U)? PreciseIntersectionWithCurve(SurfaceBase surface,
      int surfaceStartU, int surfaceStartV, int surfaceEndU, int surfaceEndV,
      CurveBase curve, int curveStart, int curveEnd, List<List<Vector3D>> points, CurveSurfaceIntersectionSettings settings)
  {
    ValidateCurveSurfaceSettings(settings);
    var region = CreateCurveSurfaceParameterRegion(surface, curve, points,
        surfaceStartU, surfaceStartV, surfaceEndU, surfaceEndV, curveStart, curveEnd);
    var result = RefineCurveSurfaceIntersection(surface, curve, region, region.Midpoint, settings);
    return result is { } parameters ? (parameters.SurfaceU, parameters.SurfaceV, parameters.CurveParameter) : null;
  }

  /// <summary>
  /// Finds coincident curve/surface points by bounded positional correction, with recovery near tangency.
  /// </summary>
  private static CurveSurfaceParameters? RefineCurveSurfaceIntersection(SurfaceBase surface, CurveBase curve,
      CurveSurfaceParameterRegion region, CurveSurfaceParameters parameters, CurveSurfaceIntersectionSettings settings,
      CurveSurfaceEvaluation? initialEvaluation = null)
  {
    var evaluation = initialEvaluation ?? EvaluateCurveSurfacePositionsAndFirstDerivatives(surface, curve, parameters);
    Span<double> matrix = stackalloc double[12];
    Span<double> rightHandSide = stackalloc double[4];
    Span<double> correction = stackalloc double[3];
    Span<double> originalCorrection = stackalloc double[3];
    Span<double> parameterValues = stackalloc double[3];
    ReadOnlySpan<double> lowerBounds = stackalloc double[] { region.Lower.CurveParameter, region.Lower.SurfaceU, region.Lower.SurfaceV };
    ReadOnlySpan<double> upperBounds = stackalloc double[] { region.Upper.CurveParameter, region.Upper.SurfaceU, region.Upper.SurfaceV };
    for (int iteration = 0; iteration < settings.MaximumPositionIterations; iteration++)
    {
      if (!double.IsFinite(evaluation.GapSquared)) return null;
      evaluation = EvaluateCurveSurfaceFirstDerivatives(surface, curve, parameters, evaluation);
      if (!evaluation.HasUsableDerivatives) return null;
      bool gapVerified = evaluation.GapSquared <= settings.PositionTolerance * settings.PositionTolerance;
      bool nearTangency = Math.Abs(evaluation.TangentNormalDot) <= settings.NearTangencyDotTolerance;
      if (gapVerified && !nearTangency) return parameters;
      // Correction at shallow crossings. Tangential recovery is attempted only if this solve loses rank or stops improving.
      FillCurveSurfacePositionJacobian(evaluation, region, matrix, rightHandSide);

      if (!TrySolveColumnScaledLeastSquares(matrix, rightHandSide, 3, 3, settings.RelativeRankTolerance, correction))
        return RecoverCurveSurfaceContactAfterPositionFailure(surface, curve, region, parameters, evaluation, settings);
      
      if (gapVerified && LargestAbsoluteCorrection(correction) <= settings.ParameterCorrectionTolerance) return parameters;

      // Keep convergence based on the original system; fixing a bound must not turn a small gap into a verified root.
      correction.CopyTo(originalCorrection);
      parameterValues[0] = parameters.CurveParameter; parameterValues[1] = parameters.SurfaceU; parameterValues[2] = parameters.SurfaceV;
      bool adjusted = settings.UseBoundAwareCorrection && TryRecomputeCorrectionAtParameterBounds(matrix, rightHandSide, 3,
          parameterValues, lowerBounds, upperBounds, settings.RelativeRankTolerance, correction);
      bool improved = false;
      // Try the original correction if the reduced step cannot improve the positional gap.
      for (int correctionAttempt = 0; correctionAttempt < (adjusted ? 2 : 1) && !improved; correctionAttempt++)
      {
        if (correctionAttempt == 1) originalCorrection.CopyTo(correction);
        if (adjusted && correctionAttempt == 0 && LargestAbsoluteCorrection(correction) == 0) continue;
        double damping = 1;
        for (int attempt = 0; attempt < settings.MaximumBacktrackingAttempts; attempt++, damping *= .5)
        {
          var newParameters = ApplyBoundedCurveSurfaceCorrection(parameters, region, correction, damping);
          if (newParameters == parameters) continue;
          var surfaceCurveValuesAtNewParameters = EvaluateCurveSurfacePositions(surface, curve, newParameters);
          if (!double.IsFinite(surfaceCurveValuesAtNewParameters.GapSquared) || 
              surfaceCurveValuesAtNewParameters.GapSquared >= evaluation.GapSquared) 
            continue;
          parameters = newParameters; 
          evaluation = surfaceCurveValuesAtNewParameters;
          improved = true; 
          break; // Accepted positions are reused next iteration.
        }
      }
      if (!improved) return RecoverCurveSurfaceContactAfterPositionFailure(surface, curve, region, parameters, evaluation, settings);
    }
    // The final allowed correction may itself have reached a regular intersection.
    evaluation = EvaluateCurveSurfaceFirstDerivatives(surface, curve, parameters, evaluation);
    if (evaluation.HasUsableDerivatives && evaluation.GapSquared <= settings.PositionTolerance * settings.PositionTolerance
        && Math.Abs(evaluation.TangentNormalDot) > settings.NearTangencyDotTolerance) 
      return parameters;
    return RecoverCurveSurfaceContactAfterPositionFailure(surface, curve, region, parameters, evaluation, settings);
  }

  /// <summary>
  /// Tries tangential correction, then optional endpoint, bracketed and distance recovery after positional correction fails.
  /// </summary>
  /// <remarks>
  /// Reuses the initial points and tangents. Each recovery branch verifies the positional gap.
  /// </remarks>
  private static CurveSurfaceParameters? RecoverCurveSurfaceContactAfterPositionFailure(
    SurfaceBase surface, CurveBase curve, CurveSurfaceParameterRegion region, CurveSurfaceParameters parameters, 
    CurveSurfaceEvaluation evaluation, CurveSurfaceIntersectionSettings settings)
  {
    evaluation = EvaluateCurveSurfaceFirstDerivatives(surface, curve, parameters, evaluation);
    if (!evaluation.HasUsableDerivatives || Math.Abs(evaluation.TangentNormalDot) > settings.NearTangencyDotTolerance) 
      return null;
    
    var tangentialContact = RefineCurveSurfaceTangentialContact(surface, curve, region, parameters, evaluation, settings);
    if (tangentialContact.HasValue) return tangentialContact;
    if (settings.UseEndpointProjectionRecovery || settings.UseBracketedContactRecovery)
    {
      // A true endpoint root can be numerically singular at a very shallow angle.
      // Require exact positional agreement here, rather than accepting every
      // endpoint inside the distance-tolerance tube of an almost parallel curve.
      var lowerEndpoint = ProjectCurvePointOntoBoundedSurface(surface, curve, region,
          parameters with { CurveParameter = region.Lower.CurveParameter }, settings);
      if (settings.UseEndpointProjectionRecovery && lowerEndpoint.Evaluation.GapSquared == 0) return lowerEndpoint.Parameters;
      var upperEndpoint = ProjectCurvePointOntoBoundedSurface(surface, curve, region,
          parameters with { CurveParameter = region.Upper.CurveParameter }, settings);
      if (settings.UseEndpointProjectionRecovery && upperEndpoint.Evaluation.GapSquared == 0) return upperEndpoint.Parameters;
      if (settings.UseBracketedContactRecovery)
      {
        var bracketedContact = TryRefineBracketedCurveSurfaceContact(surface, curve, region,
            lowerEndpoint, upperEndpoint, settings);
        if (bracketedContact.HasValue) return bracketedContact;
      }
    }
    // Skip the iterative distance search when disabled, independently of endpoint recovery.
    // Set UseDistanceMinimizationFallback=true to restore the distance search.
    return settings.UseDistanceMinimizationFallback
        ? MinimizeCurveSurfaceDistanceInParameterRegion(surface, curve, region, parameters, settings)
        : null;
  }

  /// <summary>Recovers a failed contact by finding a bracketed zero of signed gap or tangent-plane alignment.</summary>
  /// <remarks>
  /// At fixed curve parameter t, project C(t) onto the bounded surface patch.
  /// Use g(t)=(C-S) dot n for a shallow crossing. If g has no sign change,
  /// use h(t)=unit(C') dot n to locate a possible higher-order tangency.
  /// For an interior normal projection, g'=C' dot n, so h=0 locates a stationary gap.
  /// A zero of h alone is not contact: the full positional gap is checked afterward.
  /// Secant steps stay in the middle half of the bracket; every other step bisects it.
  /// Convergence uses interval width, not a small gap, to localize very shallow roots.
  /// This is local recovery, not a proof of all roots or a global surface projection.
  /// </remarks>
  /// <returns>Verified curve/surface parameters, or null for an unusable bracket, failed projection or unverified contact.</returns>
  private static CurveSurfaceParameters? TryRefineBracketedCurveSurfaceContact(SurfaceBase surface, CurveBase curve,
      CurveSurfaceParameterRegion region,
      (CurveSurfaceParameters Parameters, CurveSurfaceEvaluation Evaluation) lower,
      (CurveSurfaceParameters Parameters, CurveSurfaceEvaluation Evaluation) upper,
      CurveSurfaceIntersectionSettings settings)
  {
    var lowerEvaluation = EvaluateCurveSurfaceFirstDerivatives(surface, curve, lower.Parameters, lower.Evaluation);
    var upperEvaluation = EvaluateCurveSurfaceFirstDerivatives(surface, curve, upper.Parameters, upper.Evaluation);
    var referenceNormal = lowerEvaluation.UnitSurfaceNormal;
    if (!TryGetCurveSurfaceContactBracketValues(lowerEvaluation, referenceNormal, settings, out double lowerGap, out double lowerAlignment)
        || !TryGetCurveSurfaceContactBracketValues(upperEvaluation, referenceNormal, settings, out double upperGap, out double upperAlignment))
      return null;

    // Preserve the actual signs even when both distances are below the positional tolerance.
    bool useSignedGap = lowerGap != 0 && upperGap != 0 && Math.Sign(lowerGap) != Math.Sign(upperGap);
    if (!useSignedGap && !(lowerAlignment != 0 && upperAlignment != 0
        && Math.Sign(lowerAlignment) != Math.Sign(upperAlignment))) return null;
    double lowerValue = useSignedGap ? lowerGap : lowerAlignment;
    double upperValue = useSignedGap ? upperGap : upperAlignment;
    for (int iteration = 0; iteration < settings.MaximumBracketedContactIterations; iteration++)
    {
      double scale = Math.Max(Math.Abs(lowerValue), Math.Abs(upperValue));
      double fraction = (Math.Abs(lowerValue) / scale) / (Math.Abs(lowerValue) / scale + Math.Abs(upperValue) / scale);
      // These fractions safeguard bracket contraction; they are not accuracy tolerances.
      if ((iteration & 1) != 0 || fraction < .25 || fraction > .75) fraction = .5;
      double parameter = lower.Parameters.CurveParameter + fraction * (upper.Parameters.CurveParameter - lower.Parameters.CurveParameter);
      if (!(parameter > lower.Parameters.CurveParameter && parameter < upper.Parameters.CurveParameter)) return null;
      var start = new CurveSurfaceParameters(parameter,
          lower.Parameters.SurfaceU + fraction * (upper.Parameters.SurfaceU - lower.Parameters.SurfaceU),
          lower.Parameters.SurfaceV + fraction * (upper.Parameters.SurfaceV - lower.Parameters.SurfaceV));
      var trial = ProjectCurvePointOntoBoundedSurface(surface, curve, region, start, settings);
      var trialEvaluation = EvaluateCurveSurfaceFirstDerivatives(surface, curve, trial.Parameters, trial.Evaluation);
      if (!TryGetCurveSurfaceContactBracketValues(trialEvaluation, referenceNormal, settings, out double gap, out double alignment)) return null;
      double value = useSignedGap ? gap : alignment;
      bool converged = value == 0 || (upper.Parameters.CurveParameter - lower.Parameters.CurveParameter)
          / region.CurveWidth <= settings.ParameterCorrectionTolerance;
      if (converged)
        return trialEvaluation.GapSquared <= settings.TangencyPositionTolerance * settings.TangencyPositionTolerance
            && Math.Abs(alignment) <= settings.NearTangencyDotTolerance ? trial.Parameters : null;
      if (Math.Sign(value) == Math.Sign(lowerValue)) { lower = trial; lowerValue = value; }
      else { upper = trial; upperValue = value; }
    }
    return null;
  }

  /// <summary>Checks a local projection and returns g=(C-S) dot n and h=unit(C') dot n.</summary>
  /// <remarks>Rejects unusable normals, reversed normal orientation and a remaining tangential projection error.</remarks>
  /// <returns>True when the projection can be used for a local sign-change test.</returns>
  private static bool TryGetCurveSurfaceContactBracketValues(CurveSurfaceEvaluation evaluation, Vector3D referenceNormal,
      CurveSurfaceIntersectionSettings settings, out double signedGap, out double alignment)
  {
    signedGap = alignment = 0;
    if (!evaluation.HasUsableDerivatives || !double.IsFinite(evaluation.GapSquared)
        || evaluation.UnitSurfaceNormal.DotProduct(referenceNormal) <= 0) return false;
    signedGap = evaluation.Gap.DotProduct(evaluation.UnitSurfaceNormal);
    alignment = evaluation.TangentNormalDot;
    var tangentialGap = evaluation.Gap.Subtract(evaluation.UnitSurfaceNormal.Multiply(signedGap));
    return double.IsFinite(signedGap) && double.IsFinite(alignment)
        && tangentialGap.DistanceSquared() <= settings.PositionTolerance * settings.PositionTolerance;
  }

  /// <summary>
  /// Refines tangential contact using positional agreement and tangent-plane alignment.
  /// </summary>
  /// <remarks>
  /// Define:
  /// T = C'/|C'|, 
  /// n = (Su cross Sv)/|Su cross Sv|, 
  /// r = C-S, and 
  /// g = T dot n.
  /// r=0 means coincident positions, g=0 means the curve tangent lies in the
  /// surface tangent plane. Neither condition alone establishes tangential contact.
  /// The residual F=[r.X, r.Y, r.Z, lengthScale  *g]^T ... has model-length units.
  /// lengthScale is the initial curve speed times its interval width, bounded
  /// below by PositionTolerance and fixed throughout this correction.
  /// In parameter order [t,u,v], the 4x3 Jacobian is:
  /// [ C'.X, -Su.X, -Sv.X ]
  /// [ C'.Y, -Su.Y, -Sv.Y ]
  /// [ C'.Z, -Su.Z, -Sv.Z ]
  /// [ lengthScale*(T' dot n), lengthScale*(T dot n_u), lengthScale*(T dot n_v) ].
  /// Solve J * delta = -F ... in least squares, bound and damp updates to reduce |F|^2.
  ///
  /// Differentiating normalization gives T'=(C''-T*(T dot C''))/|C'|.
  /// For A = Su cross Sv, the product rule gives:
  /// A_u = Suu cross Sv + Su cross Suv,
  /// A_v = Suv cross Sv + Su cross Svv, and 
  /// n_p = (A_p - n * (n dot A_p)) / |A|.
  /// Position and angular tolerances are verified separately.
  ///
  /// Tangent-plane geometry: Patrikalakis, Maekawa and Cho, Shape Interrogation,
  /// section 3.1, equations (3.1)-(3.3):
  /// https://web.mit.edu/hyperbook/Patrikalakis-Maekawa-Cho/node27.html
  /// This augmented corrector is derived from the stated conditions, not a
  /// literal algorithm from that section. Higher-order contact and overlap
  /// can leave this augmented system rank deficient as well.
  /// </remarks>
  private static CurveSurfaceParameters? RefineCurveSurfaceTangentialContact(SurfaceBase surface, CurveBase curve,
      CurveSurfaceParameterRegion region, CurveSurfaceParameters parameters, CurveSurfaceEvaluation evaluation,
      CurveSurfaceIntersectionSettings settings)
  {
    if (!evaluation.HasUsableDerivatives || Math.Abs(evaluation.TangentNormalDot) > settings.NearTangencyDotTolerance) return null;
    double lengthScale = Math.Max(settings.PositionTolerance, evaluation.CurveSpeed * region.CurveWidth);
    Span<double> matrix = stackalloc double[12];
    Span<double> rightHandSide = stackalloc double[4];
    Span<double> correction = stackalloc double[3];
    for (int iteration = 0; iteration < settings.MaximumTangencyIterations; iteration++)
    {
      if (!evaluation.HasUsableDerivatives) return null;
      // First derivatives are cached. Only the additional second derivatives are evaluated here.
      var curveSecondDerivative = curve.CalculateSecondDerivative(parameters.CurveParameter);
      var tangentDerivative = curveSecondDerivative.Subtract(evaluation.UnitCurveTangent.Multiply(
          evaluation.UnitCurveTangent.DotProduct(curveSecondDerivative))).Multiply(1 / evaluation.CurveSpeed);

      var secondDerivatives = surface.EvaluatePointAndDerivatives(parameters.SurfaceU, parameters.SurfaceV, SurfaceDerivativeOrder.Second);
      if (!CalculateSurfaceNormalDerivatives(evaluation.SurfaceDerivativeU, evaluation.SurfaceDerivativeV,
          secondDerivatives.DerivativeUU, secondDerivatives.DerivativeUV, secondDerivatives.DerivativeVV,
          out var normalDerivativeU, out var normalDerivativeV))
        return null;

      FillCurveSurfacePositionJacobian(evaluation, region, matrix, rightHandSide);
      // Last row differentiates g=T dot n, interval widths scale the unknowns.
      matrix[9] = lengthScale * tangentDerivative.DotProduct(evaluation.UnitSurfaceNormal) * region.CurveWidth;
      matrix[10] = lengthScale * evaluation.UnitCurveTangent.DotProduct(normalDerivativeU) * region.SurfaceWidthU;
      matrix[11] = lengthScale * evaluation.UnitCurveTangent.DotProduct(normalDerivativeV) * region.SurfaceWidthV;
      rightHandSide[3] = -lengthScale * evaluation.TangentNormalDot;

      if (!TrySolveColumnScaledLeastSquares(matrix, rightHandSide, 4, 3, settings.RelativeRankTolerance, correction)) 
        return null;

      if (evaluation.GapSquared <= settings.TangencyPositionTolerance * settings.TangencyPositionTolerance
          && Math.Abs(evaluation.TangentNormalDot) <= settings.TangencyDotTolerance
          && LargestAbsoluteCorrection(correction) <= settings.ParameterCorrectionTolerance) return parameters;

      double previousObjective = evaluation.GapSquared + Math.Pow(lengthScale * evaluation.TangentNormalDot, 2);
      bool improved = false;
      double damping = 1;
      for (int attempt = 0; attempt < settings.MaximumBacktrackingAttempts; attempt++, damping *= 0.5)
      {
        var trialParameters = ApplyBoundedCurveSurfaceCorrection(parameters, region, correction, damping);
        if (trialParameters == parameters) continue;
        var trialEvaluation = EvaluateCurveSurfacePositionsAndFirstDerivatives(surface, curve, trialParameters);
        if (!trialEvaluation.HasUsableDerivatives) continue;
        double trialObjective = trialEvaluation.GapSquared + Math.Pow(lengthScale * trialEvaluation.TangentNormalDot, 2);
        if (!double.IsFinite(trialObjective) || trialObjective >= previousObjective) continue;
        parameters = trialParameters; evaluation = trialEvaluation; improved = true; break;
      }
      if (!improved) return null;
    }
    return null;
  }

  /// <summary>Minimizes distance along the curve while projecting each trial onto the bounded surface patch.</summary>
  /// <remarks>
  /// Golden-section minimization is a local fallback, not a proof of one minimum.
  /// Multiple starts or subdivision remain necessary. A constrained minimum at a
  /// curve-interval boundary is rejected unless the positional gap is exactly zero.
  /// Both the final gap and tangent-plane alignment are verified.
  /// </remarks>
  private static CurveSurfaceParameters? MinimizeCurveSurfaceDistanceInParameterRegion(SurfaceBase surface, CurveBase curve,
      CurveSurfaceParameterRegion region, CurveSurfaceParameters initialParameters, CurveSurfaceIntersectionSettings settings)
  {
    double goldenFraction = (Math.Sqrt(5) - 1) / 2; // Geometric golden-section reuse ratio, not an accuracy setting.
    double lower = region.Lower.CurveParameter, upper = region.Upper.CurveParameter;
    double firstTrial = upper - goldenFraction * (upper - lower), secondTrial = lower + goldenFraction * (upper - lower);
    var firstProjection = ProjectCurvePointOntoBoundedSurface(surface, curve, region, initialParameters with { CurveParameter = firstTrial }, settings);
    var secondProjection = ProjectCurvePointOntoBoundedSurface(surface, curve, region, initialParameters with { CurveParameter = secondTrial }, settings);
    for (int iteration = 0; iteration < settings.MaximumDistanceSearchIterations
        && (upper - lower) / region.CurveWidth > settings.ParameterCorrectionTolerance; iteration++)
    {
      if (firstProjection.Evaluation.GapSquared <= secondProjection.Evaluation.GapSquared)
      {
        upper = secondTrial; secondTrial = firstTrial; secondProjection = firstProjection;
        firstTrial = upper - goldenFraction * (upper - lower);
        firstProjection = ProjectCurvePointOntoBoundedSurface(surface, curve, region, initialParameters with { CurveParameter = firstTrial }, settings);
      }
      else
      {
        lower = firstTrial; firstTrial = secondTrial; firstProjection = secondProjection;
        secondTrial = lower + goldenFraction * (upper - lower);
        secondProjection = ProjectCurvePointOntoBoundedSurface(surface, curve, region, initialParameters with { CurveParameter = secondTrial }, settings);
      }
    }
    var best = firstProjection.Evaluation.GapSquared <= secondProjection.Evaluation.GapSquared ? firstProjection : secondProjection;
    var evaluation = EvaluateCurveSurfaceFirstDerivatives(surface, curve, best.Parameters, best.Evaluation);
    if (!evaluation.HasUsableDerivatives || evaluation.GapSquared > settings.TangencyPositionTolerance * settings.TangencyPositionTolerance
        || Math.Abs(evaluation.TangentNormalDot) > settings.NearTangencyDotTolerance) return null;
    double boundaryMargin = region.CurveWidth * settings.ParameterCorrectionTolerance;
    if (evaluation.GapSquared > 0 && (best.Parameters.CurveParameter <= region.Lower.CurveParameter + boundaryMargin
        || best.Parameters.CurveParameter >= region.Upper.CurveParameter - boundaryMargin)) return null;
    return best.Parameters;
  }

  /// <summary>
  /// Projects a fixed curve point onto a bounded surface patch by local least-squares correction.
  /// </summary>
  /// <remarks>
  /// Solves [Su,Sv]*[deltaU,deltaV]^T approximately equal to C-S; accepts only decreasing positional gap.
  /// </remarks>
  private static (CurveSurfaceParameters Parameters, CurveSurfaceEvaluation Evaluation) ProjectCurvePointOntoBoundedSurface(
      SurfaceBase surface, CurveBase curve, CurveSurfaceParameterRegion region, CurveSurfaceParameters parameters,
      CurveSurfaceIntersectionSettings settings)
  {
    var curvePoint = curve.Evaluate(parameters.CurveParameter);
    var sample = surface.EvaluatePointAndDerivatives(parameters.SurfaceU, parameters.SurfaceV);
    var evaluation = new CurveSurfaceEvaluation(curvePoint, sample.Point);
    Span<double> matrix = stackalloc double[6];
    Span<double> rightHandSide = stackalloc double[3];
    Span<double> correction = stackalloc double[2];
    Span<double> originalCorrection = stackalloc double[2];
    Span<double> parameterValues = stackalloc double[2];
    ReadOnlySpan<double> lowerBounds = stackalloc double[] { region.Lower.SurfaceU, region.Lower.SurfaceV };
    ReadOnlySpan<double> upperBounds = stackalloc double[] { region.Upper.SurfaceU, region.Upper.SurfaceV };
    for (int iteration = 0; iteration < settings.MaximumProjectionIterations; iteration++)
    {
      // Reuse the initial spline sample. Later accepted trials still use position-only checks.
      var derivatives = iteration == 0 ? sample : surface.EvaluatePointAndDerivatives(parameters.SurfaceU, parameters.SurfaceV);
      var surfaceU = derivatives.TangentU; var surfaceV = derivatives.TangentV;
      var gap = evaluation.Gap;
      matrix[0] = surfaceU.X * region.SurfaceWidthU; matrix[1] = surfaceV.X * region.SurfaceWidthV;
      matrix[2] = surfaceU.Y * region.SurfaceWidthU; matrix[3] = surfaceV.Y * region.SurfaceWidthV;
      matrix[4] = surfaceU.Z * region.SurfaceWidthU; matrix[5] = surfaceV.Z * region.SurfaceWidthV;
      rightHandSide[0] = gap.X; rightHandSide[1] = gap.Y; rightHandSide[2] = gap.Z;
      if (!TrySolveColumnScaledLeastSquares(matrix, rightHandSide, 3, 2, settings.RelativeRankTolerance, correction)
          || LargestAbsoluteCorrection(correction) <= settings.ParameterCorrectionTolerance) break;
      correction.CopyTo(originalCorrection);
      parameterValues[0] = parameters.SurfaceU; parameterValues[1] = parameters.SurfaceV;
      bool adjusted = settings.UseBoundAwareCorrection && TryRecomputeCorrectionAtParameterBounds(matrix, rightHandSide, 3,
          parameterValues, lowerBounds, upperBounds, settings.RelativeRankTolerance, correction);
      bool improved = false;
      for (int correctionAttempt = 0; correctionAttempt < (adjusted ? 2 : 1) && !improved; correctionAttempt++)
      {
        if (correctionAttempt == 1) originalCorrection.CopyTo(correction);
        if (adjusted && correctionAttempt == 0 && LargestAbsoluteCorrection(correction) == 0) continue;
        double damping = 1;
        for (int attempt = 0; attempt < settings.MaximumBacktrackingAttempts; attempt++, damping *= .5)
        {
          var trial = parameters with
          {
            SurfaceU = Math.Clamp(parameters.SurfaceU + damping * correction[0] * region.SurfaceWidthU, region.Lower.SurfaceU, region.Upper.SurfaceU),
            SurfaceV = Math.Clamp(parameters.SurfaceV + damping * correction[1] * region.SurfaceWidthV, region.Lower.SurfaceV, region.Upper.SurfaceV)
          };
          // Clamping or rounding can leave UV unchanged; it cannot reduce the gap.
          if (trial.SurfaceU == parameters.SurfaceU && trial.SurfaceV == parameters.SurfaceV) continue;
          var trialEvaluation = new CurveSurfaceEvaluation(curvePoint, surface.Evaluate(trial.SurfaceU, trial.SurfaceV));
          if (!double.IsFinite(trialEvaluation.GapSquared) || trialEvaluation.GapSquared >= evaluation.GapSquared) continue;
          parameters = trial; evaluation = trialEvaluation; improved = true; break;
        }
      }
      if (!improved) break;
    }
    return (parameters, evaluation);
  }

  /// <summary>
  /// Fills the positional Jacobian and right-hand side, solving for
  /// corrections measured as fractions of the candidate parameter intervals.
  /// </summary>
  /// <remarks>
  /// The candidate curve portion is defined by t in [tMin, tMax].
  /// The candidate surface patch is defined by u in [uMin, uMax]
  /// and v in [vMin, vMax].
  ///
  /// Each interval width is its upper limit minus its lower limit:
  /// ht = tMax - tMin, hu = uMax - uMin, hv = vMax - vMin.
  /// These are parameter differences, not physical distances.
  ///
  /// For the positional residual r = C(t) - S(u,v), the ordinary
  /// correction equation is:
  /// [C', -Su, -Sv] * [deltaT, deltaU, deltaV]^T = -r.
  ///
  /// Introduce fractional corrections ft, fu and fv:
  /// deltaT = ht*ft, deltaU = hu*fu, deltaV = hv*fv.
  /// Substituting gives:
  /// [ht*C', -hu*Su, -hv*Sv] * [ft, fu, fv]^T = -r.
  ///
  /// Therefore, each Jacobian column is multiplied by the corresponding interval width. 
  /// A fractional correction of 0.1 represents a movement of 10% of that interval's width. 
  /// This preserves the original equation and allows convergence checks relative to each interval's size.
  /// Bounds and damping are applied separately.
  /// </remarks>
  private static void FillCurveSurfacePositionJacobian(CurveSurfaceEvaluation evaluation, CurveSurfaceParameterRegion region,
      Span<double> matrix, Span<double> rightHandSide)
  {
    var t = evaluation.CurveTangent.Multiply(region.CurveWidth);
    var surfaceColumnU = evaluation.SurfaceDerivativeU.Multiply(-region.SurfaceWidthU);
    var surfaceColumnV = evaluation.SurfaceDerivativeV.Multiply(-region.SurfaceWidthV);
    matrix[0] = t.X; matrix[1] = surfaceColumnU.X; matrix[2] = surfaceColumnV.X;
    matrix[3] = t.Y; matrix[4] = surfaceColumnU.Y; matrix[5] = surfaceColumnV.Y;
    matrix[6] = t.Z; matrix[7] = surfaceColumnU.Z; matrix[8] = surfaceColumnV.Z;
    rightHandSide[0] = -evaluation.Gap.X; rightHandSide[1] = -evaluation.Gap.Y; rightHandSide[2] = -evaluation.Gap.Z;
  }

  /// <summary>Recomputes a correction with outward-moving parameters held fixed at their current bounds.</summary>
  /// <remarks>
  /// For J*d=b, a parameter already at its lower bound cannot move downward;
  /// one at its upper bound cannot move upward. Set those components of d to zero
  /// and solve J_free*d_free approximately equal to b with the existing scaled QR solver.
  /// Repeat if the reduced solution points another bound parameter outward.
  /// Bounds use the actual parameters; d still contains interval-fraction corrections.
  /// Interior steps retain their existing clipping. This is a local correction,
  /// not an exclusion test or a proof of a constrained minimum. Callers retain
  /// the original correction and recovery when the reduced step cannot improve.
  /// </remarks>
  /// <returns>True when a finite reduced correction replaces the input; false leaves it unchanged.</returns>
  internal static bool TryRecomputeCorrectionAtParameterBounds(ReadOnlySpan<double> matrix, ReadOnlySpan<double> rightHandSide,
      int rowCount, ReadOnlySpan<double> parameters, ReadOnlySpan<double> lowerBounds, ReadOnlySpan<double> upperBounds,
      double rankTolerance, Span<double> correction)
  {
    int columnCount = parameters.Length;
    Span<bool> fixedColumns = stackalloc bool[3]; fixedColumns.Clear();
    Span<double> candidate = stackalloc double[3];
    correction.CopyTo(candidate);
    Span<double> reducedMatrix = stackalloc double[12];
    Span<double> reducedCorrection = stackalloc double[3];
    Span<int> freeColumns = stackalloc int[3];
    bool changed = false;
    for (int pass = 0; pass <= columnCount; pass++)
    {
      bool fixedAnother = false;
      for (int column = 0; column < columnCount; column++)
      {
        if (fixedColumns[column]) continue;
        if ((parameters[column] == lowerBounds[column] && candidate[column] < 0) ||
            (parameters[column] == upperBounds[column] && candidate[column] > 0))
        {
          fixedColumns[column] = true;
          candidate[column] = 0;
          fixedAnother = changed = true;
        }
      }
      if (!fixedAnother)
      {
        if (changed) candidate[..columnCount].CopyTo(correction);
        return changed;
      }
      int freeCount = 0;
      for (int column = 0; column < columnCount; column++)
        if (!fixedColumns[column]) freeColumns[freeCount++] = column;
      if (freeCount == 0) { correction.Clear(); return true; }
      for (int row = 0; row < rowCount; row++)
        for (int column = 0; column < freeCount; column++)
          reducedMatrix[row * freeCount + column] = matrix[row * columnCount + freeColumns[column]];
      if (!TrySolveColumnScaledLeastSquares(reducedMatrix, rightHandSide, rowCount, freeCount, rankTolerance, reducedCorrection)) return false;
      for (int column = 0; column < freeCount; column++) candidate[freeColumns[column]] = reducedCorrection[column];
    }
    return false;
  }

  /// <summary>
  /// Solves a small full-column-rank least-squares system using scaled QR without a matrix inverse.
  /// </summary>
  /// <remarks>
  /// Normalize columns: A = B*diag(columnLengths). Reorthogonalized Gram-Schmidt
  /// gives B = Q*R. Solve R*y = Q^T*b, 
  /// then x = diag(1/columnLengths)*y.
  /// The remaining perpendicular column length is tested against RelativeRankTolerance.
  /// </remarks>
  internal static bool TrySolveColumnScaledLeastSquares(ReadOnlySpan<double> matrix, ReadOnlySpan<double> rightHandSide,
      int rowCount, int columnCount, double rankTolerance, Span<double> solution)
  {
    Span<double> orthogonalColumns = stackalloc double[12];
    Span<double> triangular = stackalloc double[9]; triangular.Clear();
    Span<double> columnLengths = stackalloc double[3];
    Span<double> projectedRightHandSide = stackalloc double[3];
    for (int column = 0; column < columnCount; column++)
    {
      double lengthSquared = 0;
      for (int row = 0; row < rowCount; row++) 
        lengthSquared += matrix[row * columnCount + column] * matrix[row * columnCount + column];

      double length = Math.Sqrt(lengthSquared);
      if (!(length > 0) || !double.IsFinite(length)) return false;
      columnLengths[column] = length;
      for (int row = 0; row < rowCount; row++) 
        orthogonalColumns[column * rowCount + row] = matrix[row * columnCount + column] / length;

      for (int pass = 0; pass < 2; pass++)
        for (int previousColumn = 0; previousColumn < column; previousColumn++)
        {
          double projection = 0;
          for (int row = 0; row < rowCount; row++) 
            projection += orthogonalColumns[previousColumn * rowCount + row] * orthogonalColumns[column * rowCount + row];
          triangular[previousColumn * columnCount + column] += projection;
          for (int row = 0; row < rowCount; row++) 
            orthogonalColumns[column * rowCount + row] -= projection * orthogonalColumns[previousColumn * rowCount + row];
        }

      double remainingSquared = 0;
      for (int row = 0; row < rowCount; row++) 
        remainingSquared += Math.Pow(orthogonalColumns[column * rowCount + row], 2);
      double diagonal = Math.Sqrt(remainingSquared);

      if (!double.IsFinite(diagonal) || diagonal <= rankTolerance) return false;
      triangular[column * columnCount + column] = diagonal;
      double projected = 0;
      for (int row = 0; row < rowCount; row++)
      {
        orthogonalColumns[column * rowCount + row] /= diagonal;
        projected += orthogonalColumns[column * rowCount + row] * rightHandSide[row];
      }
      projectedRightHandSide[column] = projected;
    }
    for (int column = columnCount - 1; column >= 0; column--)
    {
      double value = projectedRightHandSide[column];
      for (int next = column + 1; next < columnCount; next++) 
        value -= triangular[column * columnCount + next] * solution[next];
      solution[column] = value / triangular[column * columnCount + column];
    }
    for (int column = 0; column < columnCount; column++)
    {
      solution[column] /= columnLengths[column];
      if (!double.IsFinite(solution[column])) return false;
    }
    return true;
  }

  /// <summary>
  /// Evaluates positions only; derivative evaluation is delayed until needed.
  /// </summary>
  private static CurveSurfaceEvaluation EvaluateCurveSurfacePositions(SurfaceBase surface, CurveBase curve, CurveSurfaceParameters parameters)
      => new(curve.Evaluate(parameters.CurveParameter), surface.Evaluate(parameters.SurfaceU, parameters.SurfaceV));

  /// <summary>Evaluates positions and first derivatives together when the caller needs both.</summary>
  /// <remarks>The spline point is reused; position-only backtracking trials keep their separate, cheaper evaluation.</remarks>
  private static CurveSurfaceEvaluation EvaluateCurveSurfacePositionsAndFirstDerivatives(SurfaceBase surface, CurveBase curve,
      CurveSurfaceParameters parameters)
  {
    var sample = surface.EvaluatePointAndDerivatives(parameters.SurfaceU, parameters.SurfaceV);
    var curveSample = curve.EvaluatePointAndDerivatives(parameters.CurveParameter);
    // Build the same derivative data as AddCurveSurfaceFirstDerivatives directly:
    // do not request a custom curve's tangent twice or forward a large evaluation struct.
    var curveTangent = curveSample.Tangent;
    var normal = sample.TangentU.CrossProduct(sample.TangentV);
    double curveSpeed = curveTangent.Norm(), normalLength = normal.Norm();
    bool usable = curveSpeed > 0 && normalLength > 0 && double.IsFinite(curveSpeed) && double.IsFinite(normalLength);
    var unitTangent = usable ? curveTangent.Multiply(1 / curveSpeed) : Vector3D.Zero;
    var unitNormal = usable ? normal.Multiply(1 / normalLength) : Vector3D.Zero;
    return new CurveSurfaceEvaluation(curveSample.Point, sample.Point)
    {
      CurveTangent = curveTangent,
      SurfaceDerivativeU = sample.TangentU,
      SurfaceDerivativeV = sample.TangentV,
      CurveSpeed = curveSpeed,
      UnitCurveTangent = unitTangent,
      UnitSurfaceNormal = unitNormal,
      TangentNormalDot = unitTangent.DotProduct(unitNormal),
      DerivativesEvaluated = true,
      HasUsableDerivatives = usable
    };
  }

  /// <summary>
  /// Adds first derivatives and unit directions once, without reevaluating positions.
  /// </summary>
  private static CurveSurfaceEvaluation EvaluateCurveSurfaceFirstDerivatives(SurfaceBase surface, CurveBase curve,
      CurveSurfaceParameters parameters, CurveSurfaceEvaluation evaluation)
  {
    if (evaluation.DerivativesEvaluated) return evaluation;
    var sample = surface.EvaluatePointAndDerivatives(parameters.SurfaceU, parameters.SurfaceV);
    var derivativeU = sample.TangentU; var derivativeV = sample.TangentV;
    return AddCurveSurfaceFirstDerivatives(curve, parameters, evaluation, derivativeU, derivativeV);
  }

  /// <summary>Adds the supplied surface derivatives and the curve tangent without evaluating surface positions again.</summary>
  private static CurveSurfaceEvaluation AddCurveSurfaceFirstDerivatives(CurveBase curve,
      CurveSurfaceParameters parameters, CurveSurfaceEvaluation evaluation, Vector3D derivativeU, Vector3D derivativeV)
  {
    var curveTangent = curve.CalculateTangent(parameters.CurveParameter);
    var normal = derivativeU.CrossProduct(derivativeV);
    double curveSpeed = curveTangent.Norm(), 
         normalLength = normal.Norm();
    bool usable = curveSpeed > 0 && normalLength > 0 && double.IsFinite(curveSpeed) && double.IsFinite(normalLength);
    var unitTangent = usable ? curveTangent.Multiply(1 / curveSpeed) : Vector3D.Zero;
    var unitNormal = usable ? normal.Multiply(1 / normalLength) : Vector3D.Zero;
    return evaluation with
    {
      CurveTangent = curveTangent,
      SurfaceDerivativeU = derivativeU,
      SurfaceDerivativeV = derivativeV,
      CurveSpeed = curveSpeed,
      UnitCurveTangent = unitTangent,
      UnitSurfaceNormal = unitNormal,
      TangentNormalDot = unitTangent.DotProduct(unitNormal),
      DerivativesEvaluated = true,
      HasUsableDerivatives = usable
    };
  }

  /// <summary>
  /// Applies damped interval-fraction corrections and clamps all three parameters to their own candidate intervals.
  /// </summary>
  private static CurveSurfaceParameters ApplyBoundedCurveSurfaceCorrection(CurveSurfaceParameters parameters,
      CurveSurfaceParameterRegion region, ReadOnlySpan<double> correction, double damping)
      => new(
        Math.Clamp(parameters.CurveParameter + damping * correction[0] * region.CurveWidth, 
          region.Lower.CurveParameter, region.Upper.CurveParameter),
        Math.Clamp(parameters.SurfaceU + damping * correction[1] * region.SurfaceWidthU, 
          region.Lower.SurfaceU, region.Upper.SurfaceU),
        Math.Clamp(parameters.SurfaceV + damping * correction[2] * region.SurfaceWidthV, 
          region.Lower.SurfaceV, region.Upper.SurfaceV));

  /// <summary>
  /// Returns the largest component magnitude of an interval-fraction correction.
  /// </summary>
  private static double LargestAbsoluteCorrection(ReadOnlySpan<double> correction)
  {
    double largest = 0;
    foreach (double component in correction) largest = Math.Max(largest, Math.Abs(component));
    return largest;
  }

  /// <summary>
  /// Validates sample intervals and maps a [0,1] grid to closed parameter bounds.
  /// </summary>
  private static CurveSurfaceParameterRegion CreateCurveSurfaceParameterRegion(SurfaceBase surface, CurveBase curve,
      List<List<Vector3D>> points, int startU, int startV, int endU, int endV, int curveStart, int curveEnd)
  {
    if (surface is null) throw new ArgumentNullException(nameof(surface));
    if (curve is null) throw new ArgumentNullException(nameof(curve));
    if (points is null) throw new ArgumentNullException(nameof(points));
    if (points.Count < 2 || points[0].Count < 2 || curve.Points.Count < 2 || startU < 0 || startV < 0 || curveStart < 0
        || endU <= startU || endV <= startV || curveEnd <= curveStart || endU >= points.Count || endV >= points[0].Count || curveEnd >= curve.Points.Count
        || points.Any(row => row.Count != points[0].Count)) throw new ArgumentException("Rectangular [0,1] samples and nonempty candidate intervals are required.");
    return new(new((double)curveStart / (curve.Points.Count - 1), GridU(points, startU), GridV(points, startV)),
        new((double)curveEnd / (curve.Points.Count - 1), GridU(points, endU), GridV(points, endV)));
  }

  /// <summary>
  /// Rejects invalid tolerances, angular thresholds and iteration limits.
  /// </summary>
  private static void ValidateCurveSurfaceSettings(CurveSurfaceIntersectionSettings settings)
  {
    if (settings is null) throw new ArgumentNullException(nameof(settings));
    if (!(settings.PositionTolerance > 0) || !double.IsFinite(settings.PositionTolerance)
        || !(settings.TangencyPositionTolerance > 0 && settings.TangencyPositionTolerance <= settings.PositionTolerance)
        || !(settings.DuplicatePointTolerance > 0) || !double.IsFinite(settings.DuplicatePointTolerance)
        || settings.BoundsPadding < 0 || !double.IsFinite(settings.BoundsPadding)
        || !(settings.NearTangencyDotTolerance > 0 && settings.NearTangencyDotTolerance <= 1)
        || !(settings.TangencyDotTolerance > 0 && settings.TangencyDotTolerance <= settings.NearTangencyDotTolerance)
        || !(settings.ParameterCorrectionTolerance > 0 && settings.ParameterCorrectionTolerance < 1)
        || !(settings.RelativeRankTolerance > 0 && settings.RelativeRankTolerance < 1)
        || settings.MaximumPositionIterations <= 0 || settings.MaximumTangencyIterations <= 0
        || settings.MaximumBracketedContactIterations <= 0
        || settings.MaximumBacktrackingAttempts <= 0 || settings.MaximumDistanceSearchIterations <= 0 || settings.MaximumProjectionIterations <= 0)
      throw new ArgumentOutOfRangeException(nameof(settings), "Finite usable tolerances and positive iteration limits are required.");
  }

  /// <summary>
  /// Curve t and surface u,v, kept explicitly named to distinguish their independent parameter domains.
  /// </summary>
  private readonly record struct CurveSurfaceParameters(double CurveParameter, double SurfaceU, double SurfaceV);
  /// <summary>
  /// Closed candidate parameter bounds; each correction is a fraction of its corresponding interval width.
  /// </summary>
  private readonly record struct CurveSurfaceParameterRegion(CurveSurfaceParameters Lower, CurveSurfaceParameters Upper)
  {
    public double CurveWidth => Upper.CurveParameter - Lower.CurveParameter;
    public double SurfaceWidthU => Upper.SurfaceU - Lower.SurfaceU;
    public double SurfaceWidthV => Upper.SurfaceV - Lower.SurfaceV;
    public CurveSurfaceParameters Midpoint => new((Lower.CurveParameter + Upper.CurveParameter) / 2,
        (Lower.SurfaceU + Upper.SurfaceU) / 2, (Lower.SurfaceV + Upper.SurfaceV) / 2);
  }
  /// <summary>
  /// Immutable evaluations for one parameter triple; accepted trials are carried forward without reevaluation.
  /// </summary>
  private readonly record struct CurveSurfaceEvaluation(Vector3D CurvePoint, Vector3D SurfacePoint)
  {
    public Vector3D Gap => CurvePoint.Subtract(SurfacePoint);
    public double GapSquared => Gap.DistanceSquared();
    public Vector3D CurveTangent { get; init; }
    public Vector3D SurfaceDerivativeU { get; init; }
    public Vector3D SurfaceDerivativeV { get; init; }
    public Vector3D UnitCurveTangent { get; init; }
    public Vector3D UnitSurfaceNormal { get; init; }
    public double CurveSpeed { get; init; }
    public double TangentNormalDot { get; init; }
    public bool DerivativesEvaluated { get; init; }
    public bool HasUsableDerivatives { get; init; }
  }
}
