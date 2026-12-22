using GeoNurbs.Geometry.Curves.SplineCurves;
using GeoNurbs.Geometry.Curves.BezierCurves;
using GeoNurbs.Geometry.Surfaces;
using GeoNurbs.Geometry.Vectors;

namespace GeoNurbs.Geometry.Curves;

public abstract partial class CurveBase
{
  /// <summary>
  /// Converts numerically verified overlap intervals into independent subcurves after intersection discovery finishes.
  /// </summary>
  /// <param name="sourceCurve">
  /// Curve whose parameter orders the intersection points and whose geometry is extracted.
  /// </param>
  /// <param name="otherGeometry">The other CurveBase or SurfaceBase.</param>
  /// <param name="intersectionPoints">Discovered points with source t and corresponding other-curve parameter or surface UV.</param>
  /// <param name="settings">Explicit positional, tangent, inversion, verification and endpoint-search settings.</param>
  /// <returns>Extracted source-curve intervals and the original point results not covered by those intervals.</returns>
  /// <remarks>
  /// Execute once at the end of a curve/curve or curve/surface solve. Sort by source t,
  /// verify endpoint tangent compatibility, then invert intermediate source points
  /// locally on the other geometry. For curves require |T1 cross T2| within angular
  /// tolerance (parallel or anti-parallel); for surfaces require |T dot n| within tolerance.
  /// In both cases the independently evaluated positional gap must also pass.
  ///
  /// Verify each interval at one-third and two-thirds of its parameter range, merge adjacent accepted intervals,
  /// and extend/refine their endpoints while contact continues. Temporary verification
  /// points are never appended to the output, never become controls, and are never fitted.
  /// Extract the original geometry with nonmutating NURBS splits. Returned curves use
  /// local s in [0,1]: extracted(s)=source(start+(end-start)*s).
  ///
  /// This is tolerance-based numerical verification, not a certified proof of continuous
  /// overlap for arbitrary oscillatory geometry. Failed/budget-limited intervals remain
  /// point results. Periodic seams may produce separate parameter intervals. NURBS,
  /// single Bezier curves and the existing piecewise Bezier interpolation types support
  /// exact extraction; unsupported procedural curves retain their point results.
  /// No input controls, weights, knots, samples or intersection lists are modified.
  /// </remarks>
  public static CurveOverlapPostProcessingResult ExtractVerifiedOverlapCurves(CurveBase sourceCurve,
      object otherGeometry, IReadOnlyList<CurveIntersectionParameterPoint> intersectionPoints,
      CurveOverlapSettings? settings = null)
  {
    if (sourceCurve is null) throw new ArgumentNullException(nameof(sourceCurve));
    if (intersectionPoints is null) throw new ArgumentNullException(nameof(intersectionPoints));
    if (otherGeometry is not CurveBase && otherGeometry is not SurfaceBase)
      throw new ArgumentException("The other geometry must be a curve or surface.", nameof(otherGeometry));
    settings ??= new(); ValidateOverlapSettings(settings);
    bool supportedSource = sourceCurve is NURBSCurveBase or GeneralBezierCurve or CubicBezierCurve
        or CatmullRomInterpolationCurve or BesselOverInterpolationCurve;
    if (!supportedSource || intersectionPoints.Count < 2)
      return CreatePointOnlyCurveIntersectionResult(intersectionPoints, settings.PositionTolerance, supportedSource);
    var context = new OverlapVerificationContext(sourceCurve, otherGeometry, settings);
    var samples = new List<VerifiedOverlapSample?>();
    foreach (var point in intersectionPoints.OrderBy(point => point.CurveParameter))
    {
      if (!IsUnitParameter(point.CurveParameter) || !IsUnitParameter(point.SecondGeometryParameterU)
          || otherGeometry is SurfaceBase && !IsUnitParameter(point.SecondGeometryParameterV)) { samples.Add(null); continue; }
      if (TryVerifyDiscoveredOverlapCorrespondence(context, point, out var sample))
      {
        if (samples.Count == 0 || samples[^1] is not { } previous || sample.CurveParameter - previous.CurveParameter > settings.ParameterTolerance)
          samples.Add(sample);
      }
      else { samples.Add(null); context.RejectedParameters.Add(point.CurveParameter); }
    }
    var accepted = new List<VerifiedOverlapRange>();
    for (int index = 1; index < samples.Count; index++)
      if (samples[index - 1] is { } start && samples[index] is { } end && VerifyOverlapInterval(context, start, end))
        MergeVerifiedOverlapRange(accepted, new(start, end), settings.ParameterTolerance);
    // Ordinary isolated intersections pay no cloning/extraction cost.
    if (accepted.Count == 0) return CreatePointOnlyCurveIntersectionResult(intersectionPoints, settings.PositionTolerance, true);
    if (!TryCreateExactNurbsRepresentation(sourceCurve, out var extractionTemplate))
      return CreatePointOnlyCurveIntersectionResult(intersectionPoints, settings.PositionTolerance, false);
    var extended = new List<VerifiedOverlapRange>();
    foreach (var range in accepted)
    {
      // A preceding extension may already cover this entire candidate group.
      // Keep its verified endpoints instead of repeating inversions and bisection.
      if (extended.Count > 0 && range.End.CurveParameter <= extended[^1].End.CurveParameter) continue;
      var start = extended.Count > 0 && range.Start.CurveParameter <= extended[^1].End.CurveParameter
          ? extended[^1].Start : ExtendVerifiedOverlapEndpoint(context, range.Start, -1);
      var end = ExtendVerifiedOverlapEndpoint(context, range.End, 1);
      MergeVerifiedOverlapRange(extended, new(start, end), settings.ParameterTolerance);
    }
    var overlaps = new List<CurveOverlapSegment>();
    foreach (var range in extended)
      if (range.End.CurveParameter - range.Start.CurveParameter > settings.ParameterTolerance)
      {
        // Keep verified discovery and accepted extension samples as metadata only.
        // Final endpoint samples replace earlier estimates at those parameters.
        var parameterPoints = new List<CurveIntersectionParameterPoint>
        {
          new(range.Start.Point, range.Start.CurveParameter, range.Start.OtherU, range.Start.OtherV)
        };
        foreach (var sample in samples.Concat(context.AcceptedEndpointSamples))
          if (sample is { } verified && verified.CurveParameter > range.Start.CurveParameter
              && verified.CurveParameter < range.End.CurveParameter)
            parameterPoints.Add(new(verified.Point, verified.CurveParameter, verified.OtherU, verified.OtherV));
        parameterPoints.Add(new(range.End.Point, range.End.CurveParameter, range.End.OtherU, range.End.OtherV));
        overlaps.Add(new(range.Start.CurveParameter, range.End.CurveParameter,
            NURBSCurveBase.ExtractSubcurveWithoutModifyingOriginal(extractionTemplate!, range.Start.CurveParameter, range.End.CurveParameter))
        { ParameterPoints = parameterPoints.Distinct().OrderBy(point => point.CurveParameter).ToArray() });
      }
    var remainingPoints = new List<Vector3D>();
    var isolatedPoints = new List<CurveIntersectionParameterPoint>();
    foreach (var point in intersectionPoints)
    {
      if (!double.IsFinite(point.Point.X) || !double.IsFinite(point.Point.Y) || !double.IsFinite(point.Point.Z)) continue;
      bool covered = overlaps.Any(overlap => point.CurveParameter >= overlap.StartParameter - settings.ParameterTolerance
          && point.CurveParameter <= overlap.EndParameter + settings.ParameterTolerance);
      if (!covered)
      {
        isolatedPoints.Add(point);
        if (!remainingPoints.Exists(existing => existing.GetDistance(point.Point) <= settings.PositionTolerance))
          remainingPoints.Add(point.Point);
      }
    }
    return new(overlaps, remainingPoints, true)
    { IsolatedPoints = isolatedPoints.Distinct().OrderBy(point => point.CurveParameter).ToArray() };
  }

  /// <summary>
  /// Checks a discovered correspondence, correcting only positional inaccuracy before classifying tangent compatibility.
  /// </summary>
  /// <remarks>
  /// Discovery may use a looser tolerance. Reuse its evaluated points,
  /// an ordinary crossing does not need redundant inversion after its gap already passes.
  /// </remarks>
  private static bool TryVerifyDiscoveredOverlapCorrespondence(OverlapVerificationContext context,
      CurveIntersectionParameterPoint point, out VerifiedOverlapSample sample)
  {
    var sourcePoint = context.Source.Evaluate(point.CurveParameter);
    var otherPoint = context.Other is CurveBase otherCurve ? otherCurve.Evaluate(point.SecondGeometryParameterU)
        : ((SurfaceBase)context.Other).Evaluate(point.SecondGeometryParameterU, point.SecondGeometryParameterV);
    if (sourcePoint.GetDistance(otherPoint) <= context.Settings.PositionTolerance)
      return TryCreateVerifiedOverlapSample(context, point.CurveParameter, point.SecondGeometryParameterU, point.SecondGeometryParameterV,
          sourcePoint, out sample, otherPoint);
    return TryProjectOverlapSample(context, point.CurveParameter, point.SecondGeometryParameterU, point.SecondGeometryParameterV,
        0, 1, out sample, sourcePoint);
  }

  /// <summary>
  /// Verifies one-third and two-thirds of the parameter interval, without adding output points.
  /// </summary>
  /// <remarks>
  /// For source interval [start,end], sample t=start+(end-start)*i/3 for i=1,2.
  /// Interpolate other-geometry parameters to initialize each local inversion.
  /// Both samples must pass the positional and tangent-alignment tests.
  /// This is a bounded sampling heuristic, not a proof that no crest exists between samples.
  /// </remarks>
  private static bool VerifyOverlapInterval(OverlapVerificationContext context, VerifiedOverlapSample start,
      VerifiedOverlapSample end)
  {
    double width = end.CurveParameter - start.CurveParameter;
    if (width <= context.Settings.ParameterTolerance) return false;
    for (int index = 1; index <= 2; index++)
    {
      double fraction = index / 3.0;
      double parameter = start.CurveParameter + width * fraction;
      double otherU = start.OtherU + (end.OtherU - start.OtherU) * fraction;
      double otherV = start.OtherV + (end.OtherV - start.OtherV) * fraction;
      if (!TryProjectOverlapSample(context, parameter, otherU, otherV,
          Math.Min(start.OtherU, end.OtherU), Math.Max(start.OtherU, end.OtherU), out _)) return false;
    }
    return true;
  }

  /// <summary>
  /// Continues a verified interval toward a domain end, then bisects the first failed-contact bracket.
  /// </summary>
  private static VerifiedOverlapSample ExtendVerifiedOverlapEndpoint(OverlapVerificationContext context,
      VerifiedOverlapSample endpoint, int direction)
  {
    // Previously every failed correspondence capped extension, even when a
    // local UV inversion merely started at a singular or unsuitable estimate:
    // double domainEnd = direction < 0
    //     ? context.RejectedParameters.Where(p => p < endpoint.CurveParameter).DefaultIfEmpty(0).Max()
    //     : context.RejectedParameters.Where(p => p > endpoint.CurveParameter).DefaultIfEmpty(1).Min();
    // For surfaces, re-verify forward contact instead. Each step still checks
    // its endpoint and both interior samples; no gap is filled blindly.
    double domainEnd = context.Other is SurfaceBase ? (direction < 0 ? 0 : 1) : direction < 0
        ? context.RejectedParameters.Where(parameter => parameter < endpoint.CurveParameter).DefaultIfEmpty(0).Max()
        : context.RejectedParameters.Where(parameter => parameter > endpoint.CurveParameter).DefaultIfEmpty(1).Min();
    double failedParameter = endpoint.CurveParameter;
    bool bracketFound = false;
    for (int step = 0; step < context.Settings.MaximumEndpointSearchIterations; step++)
    {
      double next = Math.Clamp(endpoint.CurveParameter + direction * context.Settings.EndpointSearchStep,
          direction < 0 ? domainEnd : 0, direction > 0 ? domainEnd : 1);
      // Avoid leaving a roundoff-sized remainder after repeated parameter steps.
      if (Math.Abs(next - domainEnd) <= context.Settings.ParameterTolerance) next = domainEnd;
      if (next == endpoint.CurveParameter) return endpoint;
      if (!TryProjectOverlapSample(context, next, endpoint.OtherU, endpoint.OtherV, 0, 1, out var candidate)
          || !VerifyOverlapInterval(context, direction < 0 ? candidate : endpoint, direction < 0 ? endpoint : candidate))
      { failedParameter = next; bracketFound = true; break; }
      context.AcceptedEndpointSamples.Add(candidate);
      endpoint = candidate;
      if (next == domainEnd) return endpoint;
    }
    if (!bracketFound) return endpoint;
    for (int step = 0; step < context.Settings.MaximumEndpointSearchIterations
        && Math.Abs(failedParameter - endpoint.CurveParameter) > context.Settings.ParameterTolerance; step++)
    {
      double middle = (endpoint.CurveParameter + failedParameter) / 2;
      if (TryProjectOverlapSample(context, middle, endpoint.OtherU, endpoint.OtherV, 0, 1, out var candidate)
          && VerifyOverlapInterval(context, direction < 0 ? candidate : endpoint, direction < 0 ? endpoint : candidate))
      { context.AcceptedEndpointSamples.Add(candidate); endpoint = candidate; }
      else failedParameter = middle;
    }
    return endpoint;
  }

  /// <summary>
  /// Evaluates a source point once and locally inverts it on the other curve or surface 
  /// from an interpolated parameter estimate.
  /// </summary>
  private static bool TryProjectOverlapSample(OverlapVerificationContext context, double parameter, double initialU,
      double initialV, double otherCurveLower, double otherCurveUpper,
      out VerifiedOverlapSample sample, Vector3D? knownSourcePoint = null)
  {
    sample = default;
    if (++context.VerificationPoints > context.Settings.MaximumVerificationPoints) return false;
    var sourcePoint = knownSourcePoint ?? context.Source.Evaluate(parameter);
    Vector3D projectedPoint;
    if (context.Other is CurveBase curve)
    {
      // An open-curve correspondence can run forward or backward. Restrict
      // it to endpoint parameters, closed curves need the full domain at seams.
      double lower = context.OtherCurveIsClosed ? 0 : Math.Max(0, otherCurveLower - context.Settings.ParameterTolerance);
      double upper = context.OtherCurveIsClosed ? 1 : Math.Min(1, otherCurveUpper + context.Settings.ParameterTolerance);
      double originalEstimate = initialU;
      if (!TryInvertOverlapPointOnCurve(curve, sourcePoint, initialU, lower, upper, context.Settings, out initialU, out projectedPoint))
      {
        if (!context.OtherCurveIsClosed) return false;
        // Across a periodic seam, averaging endpoints can point halfway
        // around the closed curve. Try the alternative circular midpoint.
        double circularEstimate = originalEstimate < 0.5 ? originalEstimate + 0.5 : originalEstimate - 0.5;
        if (!TryInvertOverlapPointOnCurve(curve, sourcePoint, circularEstimate, 0, 1, context.Settings,
            out initialU, out projectedPoint)) return false;
      }
    }
    else if (!TryInvertOverlapPointOnSurfaceWithSampleFallback(context, sourcePoint, initialU, initialV,
        out initialU, out initialV, out projectedPoint)) return false;
    return TryCreateVerifiedOverlapSample(context, parameter, initialU, initialV, sourcePoint, out sample, projectedPoint);
  }

  /// <summary>
  /// Checks the actual gap and the appropriate unit-tangent relationship at one parameter correspondence.
  /// </summary>
  /// <remarks>
  /// Curve/curve: |T1 cross T2| small. Curve/surface: |T dot n| small. 
  /// Zero or nonfinite tangent frames cannot establish overlap.
  /// </remarks>
  private static bool TryCreateVerifiedOverlapSample(OverlapVerificationContext context, double parameter, double otherU,
      double otherV, Vector3D sourcePoint, out VerifiedOverlapSample sample, Vector3D? projectedPoint = null)
  {
    sample = default;
    var sourceTangent = context.Source.CalculateTangent(parameter);
    double sourceSpeed = sourceTangent.Norm();
    if (!(sourceSpeed > 0) || !double.IsFinite(sourceSpeed)) return false;
    var sourceUnit = sourceTangent.Multiply(1 / sourceSpeed);
    Vector3D otherPoint, otherDirection;
    if (context.Other is CurveBase curve)
    { otherPoint = projectedPoint ?? curve.Evaluate(otherU); otherDirection = curve.CalculateTangent(otherU); }
    else
    {
      var surface = (SurfaceBase)context.Other;
      otherPoint = projectedPoint ?? surface.Evaluate(otherU, otherV);
      otherDirection = surface.EvaluatePointAndDerivatives(otherU, otherV).Normal;
    }
    double otherLength = otherDirection.Norm(), gap = sourcePoint.GetDistance(otherPoint);
    if (!double.IsFinite(gap) || gap > context.Settings.PositionTolerance || !(otherLength > 0) || !double.IsFinite(otherLength)) return false;
    var otherUnit = otherDirection.Multiply(1 / otherLength);
    double misalignment = context.Other is CurveBase ? sourceUnit.CrossProduct(otherUnit).Norm() : Math.Abs(sourceUnit.DotProduct(otherUnit));
    if (misalignment > context.Settings.TangentAlignmentTolerance) return false;
    sample = new(parameter, otherU, otherV, sourcePoint); return true;
  }

  /// <summary>Locally inverts a curve point, retrying the opposite parameter endpoint only when a closed seam blocks the first correction.</summary>
  private static bool TryInvertOverlapPointOnCurve(CurveBase curve, Vector3D point, double initial, double lower, double upper,
      CurveOverlapSettings settings, out double parameter, out Vector3D curvePoint)
  {
    if (TryInvertOverlapPointOnCurveFromEstimate(curve, point, initial, lower, upper, settings, out parameter, out curvePoint)) return true;
    if (lower > 0 || upper < 1 || parameter > settings.ParameterTolerance && parameter < 1 - settings.ParameterTolerance
        || curve.Evaluate(0).GetDistance(curve.Evaluate(1)) > settings.PositionTolerance) return false;
    // The same seam point has parameters 0 and 1. A clamped Newton update
    // cannot cross that seam; restart locally from its equivalent endpoint.
    double equivalentEndpoint = parameter <= settings.ParameterTolerance ? 1 : 0;
    return TryInvertOverlapPointOnCurveFromEstimate(curve, point, equivalentEndpoint, lower, upper, settings, out parameter, out curvePoint);
  }

  /// <summary>
  /// Locally inverts a point on a bounded curve interval using damped distance correction.
  /// </summary>
  /// <remarks>
  /// For D = B(v) - P, use deltaV = -(D dot B')/(B' dot B'). 
  /// This Gauss-Newton step avoids relying on legacy second-derivative implementations.
  /// </remarks>
  private static bool TryInvertOverlapPointOnCurveFromEstimate(CurveBase curve, Vector3D point, double initial, double lower, double upper,
      CurveOverlapSettings settings, out double parameter, out Vector3D curvePoint)
  {
    parameter = Math.Clamp(initial, lower, upper); curvePoint = curve.Evaluate(parameter);
    for (int iteration = 0; iteration < settings.MaximumInversionIterations; iteration++)
    {
      var difference = curvePoint.Subtract(point);
      double squaredGap = difference.DistanceSquared();
      if (!double.IsFinite(squaredGap)) return false;
      if (squaredGap <= settings.PositionTolerance * settings.PositionTolerance) return true;
      var tangent = curve.CalculateTangent(parameter);
      double denominator = tangent.DistanceSquared();
      if (!(denominator > 0) || !double.IsFinite(denominator)) return false;
      double correction = -difference.DotProduct(tangent) / denominator;
      bool improved = false; double damping = 1;
      for (int trial = 0; trial < settings.MaximumBacktrackingAttempts; trial++, damping *= 0.5)
      {
        double next = Math.Clamp(parameter + damping * correction, lower, upper);
        var nextPoint = curve.Evaluate(next);
        double nextGap = nextPoint.Subtract(point).DistanceSquared();
        if (!double.IsFinite(nextGap) || nextGap >= squaredGap) continue;
        parameter = next; curvePoint = nextPoint; improved = true; break;
      }
      if (!improved) break;
    }
    return curvePoint.GetDistance(point) <= settings.PositionTolerance;
  }

  /// <summary>
  /// Retries a failed local surface inversion from the nearest existing surface sample.
  /// </summary>
  /// <remarks>
  /// A singular or distant initial UV is a numerical failure, not evidence that P
  /// lies outside S. Keep the fast warm start; only on failure scan the per-solve
  /// sample grid for the smallest |S(u,v)-P| squared and retry the same damped
  /// [Su,Sv] correction. Grid points initialize inversion; they do not establish
  /// overlap. The actual positional and tangent tests remain mandatory.
  /// At a singular boundary sample, also try its adjacent cell center.
  /// No new surface grid is evaluated and nothing is cached across geometry edits.
  /// </remarks>
  private static bool TryInvertOverlapPointOnSurfaceWithSampleFallback(OverlapVerificationContext context,
      Vector3D point, double initialU, double initialV, out double parameterU, out double parameterV,
      out Vector3D surfacePoint)
  {
    var surface = (SurfaceBase)context.Other;
    if (TryInvertOverlapPointOnSurface(surface, point, initialU, initialV, context.Settings,
        out parameterU, out parameterV, out surfacePoint)) return true;
    var grid = surface.Points;
    if (grid.Count < 2 || grid[0].Count < 2) return false;
    double nearestDistance = double.PositiveInfinity;
    int nearestU = 0, nearestV = 0;
    for (int row = 0; row < grid.Count; row++)
      for (int column = 0; column < grid[row].Count; column++)
      {
        double distance = grid[row][column].Subtract(point).DistanceSquared();
        if (distance < nearestDistance) { nearestDistance = distance; nearestU = row; nearestV = column; }
      }
    double sampleU = (double)nearestU / (grid.Count - 1);
    double sampleV = (double)nearestV / (grid[nearestU].Count - 1);
    if (TryInvertOverlapPointOnSurface(surface, point, sampleU, sampleV, context.Settings,
        out parameterU, out parameterV, out surfacePoint)) return true;
    double cellU = (Math.Min(nearestU, grid.Count - 2) + .5) / (grid.Count - 1);
    double cellV = (Math.Min(nearestV, grid[nearestU].Count - 2) + .5) / (grid[nearestU].Count - 1);
    return TryInvertOverlapPointOnSurface(surface, point, cellU, cellV, context.Settings,
        out parameterU, out parameterV, out surfacePoint);
  }

  /// <summary>
  /// Locally inverts a point on a surface from interpolated UV, using bounded QR least-squares correction.
  /// </summary>
  /// <remarks>
  /// For D=S(u,v)-P solve [Su,Sv]*[deltaU,deltaV]^T approximately -D, then damp and clamp to [0,1]. 
  /// No global sample search or singular mixed-Hessian division is used.
  /// </remarks>
  private static bool TryInvertOverlapPointOnSurface(SurfaceBase surface, Vector3D point, double initialU, double initialV,
      CurveOverlapSettings settings, out double parameterU, out double parameterV, out Vector3D surfacePoint)
  {
    parameterU = Math.Clamp(initialU, 0, 1); parameterV = Math.Clamp(initialV, 0, 1);
    surfacePoint = surface.Evaluate(parameterU, parameterV);
    Span<double> matrix = stackalloc double[6];
    Span<double> rhs = stackalloc double[3];
    Span<double> correction = stackalloc double[2];
    for (int iteration = 0; iteration < settings.MaximumInversionIterations; iteration++)
    {
      var difference = surfacePoint.Subtract(point); double squaredGap = difference.DistanceSquared();
      if (!double.IsFinite(squaredGap)) return false;
      if (squaredGap <= settings.PositionTolerance * settings.PositionTolerance) return true;
      var sample = surface.EvaluatePointAndDerivatives(parameterU, parameterV);
      var derivativeU = sample.TangentU;
      var derivativeV = sample.TangentV;
      matrix[0] = derivativeU.X; matrix[1] = derivativeV.X;
      matrix[2] = derivativeU.Y; matrix[3] = derivativeV.Y;
      matrix[4] = derivativeU.Z; matrix[5] = derivativeV.Z;
      rhs[0] = -difference.X; rhs[1] = -difference.Y; rhs[2] = -difference.Z;
      if (!SurfaceBase.TrySolveColumnScaledLeastSquares(matrix, rhs, 3, 2, settings.RelativeRankTolerance, correction)) return false;
      bool improved = false; double damping = 1;
      for (int trial = 0; trial < settings.MaximumBacktrackingAttempts; trial++, damping *= .5)
      {
        double nextU = Math.Clamp(parameterU + damping * correction[0], 0, 1);
        double nextV = Math.Clamp(parameterV + damping * correction[1], 0, 1);
        var nextPoint = surface.Evaluate(nextU, nextV); double nextGap = nextPoint.Subtract(point).DistanceSquared();
        if (!double.IsFinite(nextGap) || nextGap >= squaredGap) continue;
        parameterU = nextU; parameterV = nextV; surfacePoint = nextPoint; improved = true; break;
      }
      if (!improved) break;
    }
    return surfacePoint.GetDistance(point) <= settings.PositionTolerance;
  }

  /// <summary>
  /// Merges touching verified source intervals; it never fills an unverified gap.
  /// </summary>
  private static void MergeVerifiedOverlapRange(List<VerifiedOverlapRange> ranges, VerifiedOverlapRange next, double tolerance)
  {
    if (ranges.Count == 0 || next.Start.CurveParameter > ranges[^1].End.CurveParameter + tolerance) { ranges.Add(next); return; }
    var previous = ranges[^1];
    ranges[^1] = new(next.Start.CurveParameter < previous.Start.CurveParameter ? next.Start : previous.Start,
        next.End.CurveParameter > previous.End.CurveParameter ? next.End : previous.End);
  }

  /// <summary>
  /// Creates an independent exact NURBS representation of supported source geometry, never fitting verification points.
  /// </summary>
  private static bool TryCreateExactNurbsRepresentation(CurveBase source, out NURBSCurveBase? representation)
  {
    representation = null;
    if (source is NURBSCurveBase spline)
    {
      if (spline.Degree < 1) return false;
      return NURBSCurveBase.TryCloneCurveForExactSplitting(spline, out representation);
    }
    if (source is GeneralBezierCurve || source is CubicBezierCurve)
    {
      var controls = source is CubicBezierCurve ? source.ControlPoints.Take(4).ToList() : source.ControlPoints.ToList();
      if (controls.Count < 2) return false;
      int degree = controls.Count - 1;
      representation = new NURBSCurve(controls, degree, weights: null, knots: Enumerable.Repeat(0.0, degree + 1)
          .Concat(Enumerable.Repeat(1.0, degree + 1)).ToList(), calculateDerivatives: false, initializeSampleCache: false);
      return true;
    }
    if (source is BezierInterpolationBase piecewise && source is CatmullRomInterpolationCurve or BesselOverInterpolationCurve)
    {
      int segmentCount = source.ControlPoints.Count - 1;
      var controls = new List<Vector3D>(); var knots = new List<double>();
      const int degree = 3;
      for (int segment = 0; segment < segmentCount; segment++)
      {
        // The original Catmull-Rom class uses implicit uniform intervals, not a knot list.
        double lower = source is CatmullRomInterpolationCurve ? (double)segment / segmentCount : source.Knots[segment];
        double upper = source is CatmullRomInterpolationCurve ? (double)(segment + 1) / segmentCount : source.Knots[segment + 1];
        if (upper <= lower) continue;
        if (piecewise.Curves[segment].ControlPoints.Count != degree + 1) return false;
        // Full internal knot multiplicity preserves each existing Bezier net
        // independently, including its original parameter span and one-sided derivatives.
        knots.AddRange(Enumerable.Repeat(lower, degree + 1));
        controls.AddRange(piecewise.Curves[segment].ControlPoints);
      }
      if (controls.Count == 0) return false;
      knots.AddRange(Enumerable.Repeat(1.0, degree + 1));
      if (controls.Any(point => !double.IsFinite(point.X) || !double.IsFinite(point.Y) || !double.IsFinite(point.Z))) return false;
      representation = new NURBSCurve(controls, degree, weights: null, knots: knots, calculateDerivatives: false, initializeSampleCache: false); return true;
    }
    return false;
  }

  /// <summary>
  /// Retains distinct finite original point results when no supported verified interval covers them.
  /// </summary>
  private static List<Vector3D> GetDistinctOriginalIntersectionPoints(IReadOnlyList<CurveIntersectionParameterPoint> points, double tolerance)
  {
    var result = new List<Vector3D>();
    foreach (var point in points)
      if (double.IsFinite(point.Point.X) && double.IsFinite(point.Point.Y) && double.IsFinite(point.Point.Z)
          && !result.Exists(existing => existing.GetDistance(point.Point) <= tolerance)) result.Add(point.Point);
    return result;
  }

  /// <summary>Retains uncovered parameter pairs without changing spatial deduplication or repeating evaluation.</summary>
  /// <remarks>Coincident positions with distinct parameters remain separate correspondences.</remarks>
  private static CurveOverlapPostProcessingResult CreatePointOnlyCurveIntersectionResult(
      IReadOnlyList<CurveIntersectionParameterPoint> points, double tolerance, bool supportsExtraction)
    => new(Array.Empty<CurveOverlapSegment>(), GetDistinctOriginalIntersectionPoints(points, tolerance), supportsExtraction)
    {
      IsolatedPoints = points.Where(point => double.IsFinite(point.Point.X) && double.IsFinite(point.Point.Y)
          && double.IsFinite(point.Point.Z)).Distinct().OrderBy(point => point.CurveParameter).ToArray()
    };

  /// <summary>
  /// Checks a finite normalized curve or surface parameter.
  /// </summary>
  private static bool IsUnitParameter(double parameter) => double.IsFinite(parameter) && parameter >= 0 && parameter <= 1;

  /// <summary>
  /// Validates explicit tolerances and finite verification budgets before any geometry is extracted.
  /// </summary>
  private static void ValidateOverlapSettings(CurveOverlapSettings settings)
  {
    if (!(settings.PositionTolerance > 0) || !double.IsFinite(settings.PositionTolerance)
        || !(settings.ParameterTolerance > 0 && settings.ParameterTolerance < 1)
        || !(settings.TangentAlignmentTolerance > 0 && settings.TangentAlignmentTolerance < 1)
        || !(settings.RelativeRankTolerance > 0 && settings.RelativeRankTolerance < 1)
        || !(settings.EndpointSearchStep > 0 && settings.EndpointSearchStep <= 1)
        || settings.MaximumVerificationPoints <= 0
        || settings.MaximumInversionIterations <= 0 || settings.MaximumBacktrackingAttempts <= 0 || settings.MaximumEndpointSearchIterations <= 0)
      throw new ArgumentOutOfRangeException(nameof(settings), "Finite positive tolerances and usable verification limits are required.");
  }

  /// <summary>
  /// Per-call immutable geometry/settings references plus a bounded verification counter.
  /// </summary>
  private sealed class OverlapVerificationContext
  {
    public CurveBase Source { get; }
    public object Other { get; }
    public CurveOverlapSettings Settings { get; }
    public bool OtherCurveIsClosed { get; }
    public int VerificationPoints { get; set; }
    public List<double> RejectedParameters { get; } = new();
    // Only accepted extension endpoints; failed trials and interior probes are not retained.
    public List<VerifiedOverlapSample?> AcceptedEndpointSamples { get; } = new();
    public OverlapVerificationContext(CurveBase source, object other, CurveOverlapSettings settings)
    {
      Source = source; Settings = settings;
      // Use the exact piecewise NURBS representation for consistent
      // interval inversion and extraction across all selected parameterizations.
      Other = other is BezierInterpolationBase piecewise && TryCreateExactNurbsRepresentation(piecewise, out var exactOther)
          ? exactOther! : other;
      OtherCurveIsClosed = Other is CurveBase curve && curve.Evaluate(0).GetDistance(curve.Evaluate(1)) <= settings.PositionTolerance;
    }
  }
  /// <summary>
  /// A verified correspondence; it is temporary verification data, never an output control/interpolation point.
  /// </summary>
  private readonly record struct VerifiedOverlapSample(double CurveParameter, double OtherU, double OtherV, Vector3D Point);
  /// <summary>
  /// A continuous numerically verified source parameter range, represented only by its endpoints.
  /// </summary>
  private readonly record struct VerifiedOverlapRange(VerifiedOverlapSample Start, VerifiedOverlapSample End);
}
