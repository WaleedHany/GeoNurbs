using GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections;
using GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections.Marching;
using GeoNurbs.Geometry.Vectors;
using Math = System.Math;
namespace GeoNurbs.Geometry.Surfaces;

public abstract partial class SurfaceBase
{
  /// <summary>Traces both directions of each intersection branch from the supplied UV estimate.</summary>
  public static List<MarchingCurvePoints> MarchingBranches(SurfaceBase s1, SurfaceBase s2,
      double u1, double v1, double u2, double v2, MarchingSettings? settings = null)
    => Marching(s1, s2, new[] { u1, v1, u2, v2 }, settings ?? new(), prepareContact: true);

  /// <summary>
  /// Traces candidate intersection branches through an initial intersection
  /// estimate in both orientations and returns their accepted points and termination statuses.
  /// </summary>
  /// <param name="s1">The first surface.</param>
  /// <param name="s2">The second surface.</param>
  /// <param name="q">
  /// Four initial parameters [u1, v1, u2, v2], each in [0,1]. The evaluated
  /// surface positions must coincide within DistanceTolerance. May be updated
  /// in place when initial tangential-contact refinement succeeds.
  /// </param>
  /// <param name="settings">Marching tolerances, step controls and iteration/attempt limits.</param>
  /// <param name="prepareContact">
  /// True to attempt tangential-contact refinement before tracing; false when
  /// the caller has already performed that preparation.
  /// </param>
  /// <param name="contactDirection">
  /// Optional verified tangential-contact direction at q, normally supplied
  /// by a caller that has already refined the initial point.
  /// </param>
  /// <param name="preparedAnalysis">
  /// Optional classification for these surfaces at the current q using
  /// settings.ExactTangencyThreshold. Reused instead of classifying again;
  /// initial contact preparation may replace it with a matching result.
  /// </param>
  /// <returns>
  /// Branch traces containing points, UV parameters, tangents and termination
  /// statuses. A trace may contain a single contact point, a partial branch,
  /// or no points when the initial estimate is invalid. Does not fit NURBS
  /// curves or find disconnected branches elsewhere on the surfaces.
  /// </returns>
  /// <exception cref="ArgumentOutOfRangeException">The marching settings are invalid.</exception>
  private static List<MarchingCurvePoints> Marching(SurfaceBase s1, SurfaceBase s2, double[] q,
      MarchingSettings settings, bool prepareContact, Vector3D? contactDirection = null,
      TangencyAnalysis? preparedAnalysis = null)
  {
    ValidateMarchSettings(settings);
    if (!InsideMarchDomain(q))
      return new List<MarchingCurvePoints>
      {
        new(new(), MarchingTermination.InvalidInitialIntersectionPoint)
      };

    var firstPoint = s1.Evaluate(q[0], q[1]);
    var secondPoint = s2.Evaluate(q[2], q[3]);
    if (!IsVectorFinite(firstPoint) || !IsVectorFinite(secondPoint) ||
      (firstPoint - secondPoint).Norm() > settings.DistanceTolerance)
      return new() { new(new(), MarchingTermination.InvalidInitialIntersectionPoint) };

    // Reuse only a result for this q and the exact threshold.
    if (prepareContact)
      contactDirection = TryRefineTangentialIntersection(s1, s2, q, settings, out preparedAnalysis);

    var analysis = preparedAnalysis ?? (contactDirection is { } contact
        ? new TangencyAnalysis(TangencyClassification.RepeatedDirection, new[] { contact })
        : ClassifyTangency(s1, s2, q[0], q[1], q[2], q[3], settings.ExactTangencyThreshold));

    var directions = new List<Vector3D>(analysis.Directions);

    // Searche for possible intersection directions when the curvature test is inconclusive.
    if (analysis.Kind == TangencyClassification.Inconclusive)
      FindCandidateIntersectionDirectionsBySampling(s1, s2, q, settings, directions);

    if (directions.Count == 0)
      return new()
      {
        TraceMarch(s1, s2, q, 1, null, settings, analysis)
      };
    var traces = new List<MarchingCurvePoints>();

    // Start marching in both directions along each candidate tangent. Merge the two traces into a single branch.
    for (int i = 0; i < directions.Count; i++)
    {
      var d = directions[i];
      var forward = TraceMarch(s1, s2, q, 1, d, settings, analysis);
      if (forward.Termination == MarchingTermination.Closed)
      {
        if (!DuplicateMarchBranch(traces, forward)) traces.Add(forward);
        continue;
      }
      var backward = TraceMarch(s1, s2, q, -1, d, settings, analysis);
      if (forward.Points.Count <= 1 && backward.Points.Count <= 1)
        continue;
      backward.Points.Reverse();
      // A merged curve has a consistent tangent orientation.
      foreach (var p in backward.Points) p.Tangent = p.Tangent.Negate();
      if (backward.Points.Count > 0) backward.Points.RemoveAt(backward.Points.Count - 1);
      backward.Points.AddRange(forward.Points);
      var merged = new MarchingCurvePoints(backward.Points,
          forward.Termination == MarchingTermination.Boundary ? backward.Termination : forward.Termination)
      { StartTermination = backward.Termination, EndTermination = forward.Termination };
      if (!DuplicateMarchBranch(traces, merged)) traces.Add(merged);
    }
    if (traces.Count == 0) traces.Add(new(new() { MarchPoint(s1, s2, q, Vector3D.Zero) },
        analysis.Kind == TangencyClassification.Regular ? MarchingTermination.CorrectionFailed : MarchingTermination.UnresolvedTangency));
    return traces;
  }

  /// <summary>
  /// Searches for i intersection directions when the curvature classification is inconclusive.
  /// </summary>
  /// <remarks>
  /// Samples signed surface separation around a small ring in the shared
  /// tangent plane, refines sign changes by angular bisection, and adds
  /// distinct tangent lines to directions.
  /// Candidates require verification by marching. Contacts without a
  /// separation sign change may be missed.
  /// </remarks>
  private static void FindCandidateIntersectionDirectionsBySampling(SurfaceBase s1, SurfaceBase s2, double[] q,
      MarchingSettings settings, List<Vector3D> directions)
  {
    var f1 = s1.CalculateNormal(q[0], q[1]);
    if (!CreateOrthonormalSurfaceFrame(f1, out var x, out var y, out var normal)) return;
    var f2 = s2.CalculateNormal(q[2], q[3]);

    // try 8, then 16, then 32 intervals to look for directions that coarser sampling might miss.
    for (int count = 8; count <= 32; count *= 2)
      for (int k = 0; k < count; k++)
      {
        // Get the starting and ending angles of this interval.
        double left = k * 2 * Math.PI / count,
               right = (k + 1) * 2 * Math.PI / count;
        // Estimate the signed surface separation at both angles.
        double leftgap = Gap(left),
               rightgap = Gap(right);
        if (!double.IsFinite(leftgap) || !double.IsFinite(rightgap)) continue;

        if (leftgap == 0)
        {
          // The starting angle already has zero gap.
          // Sample half an interval before and after it.
          double before = Gap(left - Math.PI / count),
                 after = Gap(left + Math.PI / count);
          // Accept this zero only if the gap changes sign across it.
          // A zero without a sign change does not establish a crossing.
          if (!double.IsFinite(before) || !double.IsFinite(after) || Math.Sign(before) * Math.Sign(after) >= 0) continue;
          right = left;
        }
        else
        {
          // Opposite endpoint signs bracket a possible zero-gap direction.
          // Skip intervals without that sign change.
          if (Math.Sign(leftgap) * Math.Sign(rightgap) >= 0) continue;
          // Refine the bracket by bisection, for at most 32 iterations.
          for (int iteration = 0; iteration < 32; iteration++)
          {
            // Evaluate the gap halfway through the current interval.
            double mid = (left + right) / 2,
                    middleGap = Gap(mid);
            if (!double.IsFinite(middleGap)) break;
            // An exact zero gives the i angle immediately.
            if (middleGap == 0)
            {
              left = right = mid;
              break;
            }
            // Keep the half-interval containing the sign change.
            if (Math.Sign(middleGap) == Math.Sign(leftgap))
            {
              left = mid;
              leftgap = middleGap;
            }
            else right = mid;
          }
        }
        // Convert the final bracket's midpoint angle into a 3D tangent direction.
        var candidate = Direction((left + right) / 2);
        // Add only a new tangent line. Absolute dot product treats opposite
        // directions as the same line; values above .999 are nearly parallel.
        // Marching must subsequently verify this i on both surfaces.
        if (!directions.Exists(d => Math.Abs(d.DotProduct(candidate)) > .999)) directions.Add(candidate);
      }

    Vector3D Direction(double angle) => x.Multiply(Math.Cos(angle)).Add(y.Multiply(Math.Sin(angle)));

    /// <summary>
    /// Estimates the signed separation between the surfaces along that direction. 
    /// A positive value means one surface is above the other relative to the chosen normal; 
    /// A negative value means the order is reversed.
    /// </summary>
    double Gap(double angle)
    {
      var d = Direction(angle);
      if (!GetSurfaceLocalUvDirection(f1.TangentU, f1.TangentV, d, out var a) ||
          !GetSurfaceLocalUvDirection(f2.TangentU, f2.TangentV, d, out var b)) return double.NaN;
      var velocity = new[] { a.X, a.Y, b.X, b.Y };
      double radius = settings.InitialStep * .25;
      if (GetMaximumStepWithinParameterDomain(q, velocity) < radius) return double.NaN;
      var p1 = s1.Evaluate(q[0] + radius * a.X, q[1] + radius * a.Y);
      var p2 = s2.Evaluate(q[2] + radius * b.X, q[3] + radius * b.Y);
      return p1.Subtract(p2).DotProduct(normal);
    }
  }

  /// <summary>
  /// Check if a brach is duplicated
  /// </summary>
  /// <param name="existing">List of existing branches</param>
  /// <param name="candidate">New branch candidate</param>
  /// <returns></returns>
  private static bool DuplicateMarchBranch(List<MarchingCurvePoints> existing, MarchingCurvePoints candidate)
  {
    // Compare tangent lines at the initial uv parameters, rather than merging all branches
    // merely because they share a contact point.
    var p = candidate.Points[candidate.Points.Count / 2];
    foreach (var trace in existing)
      foreach (var other in trace.Points)
        if (other.Point.Subtract(p.Point).Norm() < 1e-5 && Math.Abs(other.Tangent.DotProduct(p.Tangent)) > .999)
          return true;
    return false;
  }

  /// <summary>
  /// Traces one orientation of an intersection branch using adaptive steps and the supplied initial tangency classification.
  /// </summary>
  /// <param name="s1">The first surface.</param>
  /// <param name="s2">The second surface.</param>
  /// <param name="initialUvparameters">
  /// Initial parameters [u1, v1, u2, v2]. Copied internally and left unchanged.
  /// </param>
  /// <param name="sign">Negative reverses the initial direction, otherwise follows it.</param>
  /// <param name="givenTangent">
  /// Optional initial 3D tangent. If null, uses the classification's first direction.
  /// </param>
  /// <param name="settings">Distance tolerances, step bounds and iteration limits.</param>
  /// <param name="analysis">
  /// If classification already computed for the initial UV parameters using settings.ExactTangencyThreshold. 
  /// it will be reused without classifying that point again.
  /// </param>
  /// <param name="acceptedPrefix">
  /// Optional verified path ending at initialUvparameters. Continuation retains these points
  /// and uses their first point and travelled length for the existing closure checks.
  /// </param>
  /// <returns>
  /// Accepted intersection points and the reason tracing ended: loop closure,
  /// domain boundary, isolated contact, unresolved tangency, correction failure,
  /// invalid initial parameters or positions, or the point limit.
  /// </returns>
  /// <remarks>
  /// Predicts UV parameters along the current tangent, corrects onto both
  /// surfaces, and retries rejected steps at smaller lengths. Tangential-contact
  /// traces use the normal-alignment corrector and verify curvature directions
  /// at newly corrected points. The caller traces the opposite orientation
  /// separately and combines the results into a complete branch.
  /// </remarks>
  /// <exception cref="ArgumentOutOfRangeException">The marching settings are invalid.</exception>
  private static MarchingCurvePoints TraceMarch(SurfaceBase s1, SurfaceBase s2, double[] initialUvparameters,
      int sign, Vector3D? givenTangent, MarchingSettings settings, TangencyAnalysis analysis,
      List<MarchingPoint>? acceptedPrefix = null)
  {
    ValidateMarchSettings(settings);
    var points = acceptedPrefix is null ? new List<MarchingPoint>() : new List<MarchingPoint>(acceptedPrefix);
    if (!InsideMarchDomain(initialUvparameters)) return new(points, MarchingTermination.InvalidInitialIntersectionPoint);

    var q = (double[])initialUvparameters.Clone();
    var start = s1.Evaluate(q[0], q[1]);
    if (!IsVectorFinite(start) || !IsVectorFinite(s2.Evaluate(q[2], q[3])) ||
        start.Subtract(s2.Evaluate(q[2], q[3])).Norm() > settings.DistanceTolerance)
      return new(points, MarchingTermination.InvalidInitialIntersectionPoint);

    bool repeatedContact = analysis.Kind == TangencyClassification.RepeatedDirection;
    var tangent = givenTangent ?? (analysis.Directions.Count > 0 ? analysis.Directions[0] : Vector3D.Zero);
    tangent = tangent.Normalize().Multiply(sign < 0 ? -1 : 1);

    if (acceptedPrefix is null || acceptedPrefix.Count == 0)
      points.Add(MarchPoint(s1, s2, q, tangent));
    // Continuation keeps the whole verified path. Close against its first point,
    // not against the recovery endpoint, and include its already travelled length.
    var closureParameters = acceptedPrefix is { Count: > 0 }
        ? new[] { points[0].U1, points[0].V1, points[0].U2, points[0].V2 } : initialUvparameters;
    start = points[0].Point;

    if (tangent.Norm() == 0) 
      return new(points, analysis.Kind == TangencyClassification.IsolatedContact
        ? MarchingTermination.IsolatedContact : MarchingTermination.UnresolvedTangency);

    // Delay extra fit samples until the trace is complete so they cannot affect
    // the predictor, closure test, or how far the marching budget reaches.
    List<(int Index, MarchingPoint Point)>? fitSamples = null;
    double step = settings.InitialStep, arc = 0;
    if (acceptedPrefix is not null)
      for (int index = 1; index < points.Count; index++) arc += points[index].Point.GetDistance(points[index - 1].Point);
    bool wasNearTangency = false;
    // Advance one accepted point at a time, subject to the point budget.
    while (points.Count < settings.MaximumPoints)
    {
      // MarchPoint already stored the NURBS derivatives (including one-sided
      // boundary values). A supplied prefix or another surface can override the frame.
      var current = points[^1];
      bool reuseFrame = acceptedPrefix is null || points.Count > acceptedPrefix.Count;
      var f1 = reuseFrame && s1 is NURBSSurfaceBase
          ? (Normal: current.Du1.CrossProduct(current.Dv1), TangentU: current.Du1, TangentV: current.Dv1)
          : s1.CalculateNormal(q[0], q[1]);
      var f2 = reuseFrame && s2 is NURBSSurfaceBase
          ? (Normal: current.Du2.CrossProduct(current.Dv2), TangentU: current.Du2, TangentV: current.Dv2)
          : s2.CalculateNormal(q[2], q[3]);
      var cross = f1.Normal.Normalize().CrossProduct(f2.Normal.Normalize());
      // For unit normals, this is the sine of their angle; near zero means
      // parallel or antiparallel normals and an unreliable cross-product tangent.
      double sine = cross.Norm();
      if (!double.IsFinite(sine) || f1.Normal.Norm() == 0 || f2.Normal.Norm() == 0)
        return new(points, MarchingTermination.UnresolvedTangency);
      // Ordinary intersections follow the normals' cross product.
      // Tangential contact retains its curvature-based direction instead.
      if (!repeatedContact && sine > settings.ExactTangencyThreshold)
      {
        var nextTangent = cross.Normalize();
        // Choose the sign that continues forward rather than reversing the trace.
        if (nextTangent.DotProduct(tangent) < 0) nextTangent = nextTangent.Negate();
        tangent = nextTangent;
      }
      // Start conservatively when entering a near-tangent region. Once
      // corrections succeed, let the step grow even if the angle stays small:
      // nearly parallel normals alone don't imply a sharp turn.
      bool nearTangency = sine < settings.NearTangencyThreshold;
      bool enteringNearTangency = nearTangency && !wasNearTangency;
      // The new controller permits ordinary regions to grow beyond InitialStep.
      // The old InitialStep cap remains available for direct A/B comparison.
      double requestedStep = settings.UseCurvatureStepControl
          ? ChooseCurvatureLimitedMarchStep(points, tangent, step, settings)
          : nearTangency ? step : Math.Min(step, settings.InitialStep);

      if (nearTangency && (!wasNearTangency || (!repeatedContact && sine <= settings.ExactTangencyThreshold)))
        requestedStep = Math.Max(settings.MinimumStep,
            Math.Min(settings.UseCurvatureStepControl ? requestedStep : step,
                settings.InitialStep * Math.Max(.1, sine / settings.NearTangencyThreshold)));
      wasNearTangency = nearTangency;
      // Measure every retry from the same last accepted intersection point.
      var origin = points[^1].Point;
      bool accepted = false, boundary = false;
      // Keep trial parameters separate so rejected attempts cannot change q.
      double[]? acceptedQ = null;
      Vector3D acceptedTangent = tangent;
      MarchingPoint? acceptedPoint = null, fitPoint = null;
      int iterations = 0;
      // Retry prediction and correction with shorter steps when an attempt fails.
      for (int retry = 0; retry < settings.MaximumMarchStepAdjustmentAttempts && requestedStep >= settings.MinimumStep; retry++)
      {
        if (settings.StepDiagnostics is { } attemptStats) attemptStats.PredictionAttempts++;
        // Convert the 3D unit tangent into UV rates on each surface.
        if (!GetSurfaceLocalUvDirection(f1.TangentU, f1.TangentV, tangent, out var a) ||
            !GetSurfaceLocalUvDirection(f2.TangentU, f2.TangentV, tangent, out var b)) break;
        // Rates are ordered [du1, dv1, du2, dv2] per unit predictor step.
        var velocity = new[] { a.X, a.Y, b.X, b.Y };
        // Any intersection can follow an edge. Ignore round-off in a
        // stationary boundary parameter, while preserving outward motion.
        for (int k = 0; k < q.Length; k++)
          if ((q[k] <= 1e-12 || q[k] >= 1 - 1e-12) && Math.Abs(velocity[k]) * requestedStep <= 1e-12)
            velocity[k] = 0;
        // Shorten the predictor to stay inside both surfaces' [0,1] UV domains.
        double boundedStep = Math.Min(requestedStep, GetMaximumStepWithinParameterDomain(q, velocity));
        if (boundedStep < settings.MinimumStep)
        {
          if (settings.UseBoundaryFinishingCorrection && !repeatedContact && boundedStep > 0
              && TryFinishMarchWithMidpoint(s1, s2, q, velocity, origin, tangent, boundedStep, settings, out fitPoint, out var boundaryPoint, current))
          {
            if (fitPoint != null) (fitSamples ??= new()).Add((points.Count, fitPoint));
            if (boundaryPoint.Point.GetDistance(origin) > settings.DistanceTolerance) points.Add(boundaryPoint);
            else points[^1] = boundaryPoint;
          }
          return CompleteMarch(points, MarchingTermination.Boundary, fitSamples, settings.MaximumPoints);
        }
        // Record whether a domain boundary shortened this attempt.
        boundary = boundedStep < requestedStep * (1 - 1e-10);
        // Make sure new u and v values are in the domain of the surface 
        var trial = new double[4];
        for (int k = 0; k < 4; k++) trial[k] = Math.Clamp(q[k] + boundedStep * velocity[k], 0, 1);
        // Correct the prediction: contact tracing also enforces normal alignment;
        // ordinary correction enforces position coincidence and the marching plane.
        bool corrected = repeatedContact
            ? TryFindTangentialIntersection(s1, s2, trial, origin, tangent, boundedStep, settings, out iterations)
            : CorrectMarchOnConstraintPlane(s1, s2, trial, origin, tangent, boundedStep, settings, out iterations, nearTangency);
        if (settings.StepDiagnostics is { } correctionStats)
        {
          correctionStats.NewtonIterations += iterations;
          if (!corrected) correctionStats.CorrectionFailures++;
        }
        // A domain event replaces the marching plane with an exact edge constraint.
        // Only this verified final segment may be shorter than MinimumStep.
        if (!corrected && boundary && settings.UseBoundaryFinishingCorrection && !repeatedContact
            && TryFinishMarchWithMidpoint(s1, s2, q, velocity, origin, tangent, boundedStep, settings, out fitPoint, out var finishedPoint, current))
        {
          if (fitPoint != null) (fitSamples ??= new()).Add((points.Count, fitPoint));
          if (finishedPoint.Point.GetDistance(origin) > settings.DistanceTolerance) points.Add(finishedPoint);
          else points[^1] = finishedPoint;
          return CompleteMarch(points, MarchingTermination.Boundary, fitSamples, settings.MaximumPoints);
        }
        if (corrected)
        {
          if (repeatedContact)
          {
            // The UVs changed, so verify the contact type and obtain its new direction.
            var next = ClassifyTangency(s1, s2, trial[0], trial[1], trial[2], trial[3],
                settings.ExactTangencyThreshold);
            if (next.Kind != TangencyClassification.RepeatedDirection)
            {
              // This step left the expected contact type, retry closer to origin.
              requestedStep *= .5;
              continue;
            }
            var direction = next.Directions[0];
            // Preserve the direction sign along the contact line.
            acceptedTangent = direction.DotProduct(tangent) < 0 ? -direction : direction;
          }
          // A direction found by local sampling must escape the initially
          // inconclusive curvature case, otherwise continuation remains unresolved.
          if (analysis.Kind == TangencyClassification.Inconclusive &&
              ClassifyTangency(s1, s2, trial[0], trial[1], trial[2], trial[3], settings.ExactTangencyThreshold).Kind == TangencyClassification.Inconclusive)
            return new(points, MarchingTermination.UnresolvedTangency);
          // Require forward progress and reject corrections that jump too far
          // from the requested local step (the factor 3 is a safeguard).
          var displacement = s1.Evaluate(trial[0], trial[1]).Subtract(origin);
          if (displacement.DotProduct(tangent) > settings.MinimumStep * .5 &&
              displacement.Norm() <= boundedStep * 3)
          {
            if (settings.UseCurvatureStepControl)
            {
              var endpoint = MarchPoint(s1, s2, trial, acceptedTangent);
              var endpointCross = endpoint.Du1.CrossProduct(endpoint.Dv1).Normalize()
                  .CrossProduct(endpoint.Du2.CrossProduct(endpoint.Dv2).Normalize());
              if (!repeatedContact && endpointCross.Norm() > settings.ExactTangencyThreshold)
              {
                var direction = endpointCross.Normalize();
                endpoint.Tangent = direction.DotProduct(tangent) < 0 ? -direction : direction;
              }
              // A converged endpoint alone does not bound the intervening curve.
              if (!ValidateMarchSegment(s1, s2, q, trial, origin, tangent, boundedStep,
                  endpoint, repeatedContact, settings, out int midpointIterations, out fitPoint,
                  forceMidpointCheck: points.Count == 1 || retry > 0 || enteringNearTangency ||
                      analysis.Kind == TangencyClassification.Inconclusive, segmentStart: current))
              {
                if (settings.StepDiagnostics is { } rejectionStats) rejectionStats.GeometricRejections++;
                requestedStep *= .5;
                continue;
              }
              iterations = Math.Max(iterations, midpointIterations);
              acceptedPoint = endpoint;
            }
            accepted = true; acceptedQ = trial; requestedStep = boundedStep; break;
          }
        }
        // Correction or progress validation failed; halve the step and retry.
        requestedStep *= .5;
      }
      if (!accepted && !repeatedContact && !nearTangency && points.Count + 2 <= settings.MaximumPoints &&
          TryCrossSharpKnot(s1, s2, q, current, tangent, settings, out var beyond, out var corner, out var outgoing))
      {
        arc += origin.GetDistance(corner.Point) + corner.Point.GetDistance(outgoing.Point);
        points.Add(corner);
        points.Add(outgoing);
        q = beyond;
        tangent = outgoing.Tangent;
        step = settings.MinimumStep;
        continue;
      }
      // No acceptable step survived the retry/minimum step limits.
      if (!accepted || acceptedQ == null) return new(points, repeatedContact
          ? MarchingTermination.UnresolvedTangency : MarchingTermination.CorrectionFailed);
      // Commit only the accepted UVs, then record the corrected intersection point.
      var previousQ = q;
      q = acceptedQ;
      if (settings.StepDiagnostics is { } acceptedStats) acceptedStats.AcceptedSegments++;
      var point = acceptedPoint ?? MarchPoint(s1, s2, q, acceptedTangent);
      // Refresh the ordinary tangent at the new point using its stored derivatives.
      var newCross = point.Du1.CrossProduct(point.Dv1).Normalize().CrossProduct(point.Du2.CrossProduct(point.Dv2).Normalize());
      if (!repeatedContact && newCross.Norm() > settings.ExactTangencyThreshold)
      {
        var t = newCross.Normalize();
        point.Tangent = t.DotProduct(tangent) < 0 ? t.Negate() : t;
      }
      double segment = point.Point.Subtract(origin).Norm();
      // Accumulate chord lengths for the loop-closure travel check.
      arc += segment;
      // Estimate closure by projecting the starting 3D point onto the new
      // line segment, clamping the projection to its endpoints.
      var edge = point.Point.Subtract(origin);
      double fraction = Math.Clamp(start.Subtract(origin).DotProduct(edge) / edge.DistanceSquared(), 0, 1);
      double closingDistance = origin.Add(edge.Multiply(fraction)).Subtract(start).Norm();
      // Require sufficient travel, proximity to the start and a compatible
      // tangent before declaring a closed loop. Thresholds are heuristics.
      double closureTravel = settings.UseCurvatureStepControl && points.Count > 1
          ? Math.Min(settings.InitialStep, (points[1].Point - start).Norm()) * 6
          : settings.InitialStep * 6;
      double closureDistance = Math.Max(settings.DistanceTolerance * 10, segment * .08);
      if (settings.UseCurvatureStepControl) closureDistance = Math.Min(closureDistance, settings.ChordTolerance);
      bool canClose = points.Count >= 8 && arc > closureTravel &&
          closingDistance <= closureDistance && point.Tangent.DotProduct(points[0].Tangent) > .8;
      if (canClose && settings.UseCurvatureStepControl)
      {
        // The closing segment ends at the original point, not at this trial.
        // Validate that actual segment too, so closure cannot bypass the tolerance.
        double closingStep = (start - origin).DotProduct(tangent);
        var closingPoint = MarchPoint(s1, s2, closureParameters, points[0].Tangent);
        MarchingPoint? closingFitPoint = null;
        canClose = closingStep > settings.MinimumStep * .5 &&
            ValidateMarchSegment(s1, s2, previousQ, closureParameters, origin, tangent, closingStep,
                closingPoint, repeatedContact, settings, out _, out closingFitPoint, forceMidpointCheck: true, segmentStart: current);
        if (canClose) fitPoint = closingFitPoint;
      }
      if (fitPoint != null) (fitSamples ??= new()).Add((points.Count, fitPoint));
      if (canClose)
      {
        // Close exactly at the original UVs rather than keeping a small endpoint gap.
        points.Add(MarchPoint(s1, s2, closureParameters, points[0].Tangent));
        return CompleteMarch(points, MarchingTermination.Closed, fitSamples, settings.MaximumPoints);
      }
      // Measure the change in tangent direction, in radians.
      double turn = Math.Acos(Math.Clamp(point.Tangent.DotProduct(tangent), -1, 1));
      points.Add(point);
      tangent = point.Tangent;
      // A stationary UV coordinate may remain on an edge for the whole curve.
      // Stop when a domain-limited step actually ends on an edge. Correction
      // can move a shortened prediction back inside; in that case keep going.
      // The next predictor also rejects directions moving outward.
      if (boundary && Array.Exists(q, value => value <= 1e-12 || value >= 1 - 1e-12))
        return CompleteMarch(points, MarchingTermination.Boundary, fitSamples, settings.MaximumPoints);
      // Propose at most 30% growth after easy corrections and acceptable turning.
      // The curvature estimate limits this proposal on the next iteration.
      // The legacy comparison path retains its original 0.1-radian growth test.
      // Always enforce the configured minimum and maximum step sizes.
      double growthTurn = settings.UseCurvatureStepControl ? settings.MaximumTangentTurn : .1;
      step = Math.Clamp(requestedStep * (iterations <= 4 && turn < growthTurn ? 1.3 : turn > .3 ? .5 : 1),
          settings.MinimumStep, settings.MaximumStep);
    }
    return new(points, MarchingTermination.PointLimit);
  }

  /// <summary>Interleave verified midpoints in trace order before the single interpolation solve.</summary>
  private static MarchingCurvePoints CompleteMarch(List<MarchingPoint> points, MarchingTermination termination,
      List<(int Index, MarchingPoint Point)>? extra, int maximumPoints)
  {
    if (extra is null || points.Count >= maximumPoints) return new(points, termination);
    var result = new List<MarchingPoint>(Math.Min(maximumPoints, points.Count + extra.Count));
    int next = 0;
    for (int i = 0; i < points.Count; i++)
    {
      if (next < extra.Count && extra[next].Index == i && next < maximumPoints - points.Count)
        result.Add(extra[next++].Point);
      result.Add(points[i]);
    }
    return new(result, termination);
  }

  /// <summary>Solves a nearby boundary intersection without using the vanishing boundary derivative as an unknown.</summary>
  /// <remarks>
  /// Replace the marching-plane equation by q[k]=0 or 1 at the first predicted edge.
  /// Holding q[k] fixed leaves three unknowns in S1(u1,v1)-S2(u2,v2)=0.
  /// Its 3x3 Jacobian contains the other columns of [S1u,S1v,-S2u,-S2v].
  /// Damped updates stay in both parameter domains. Verify position, forward progress,
  /// distance and tangent continuity; larger segments also need midpoint validation.
  /// Singular or ambiguous boundary contacts return false for the existing retry path.
  /// Boundary constraint reference: Huang and Zhu, A Practical Algorithm for Surface/Surface
  /// Intersection, Equation (4). Eliminating its fixed parameter gives the 3x3 system used here.
  /// https://www.linghuang.org/research/paper/intersection.htm
  /// </remarks>
  private static bool TryFinishMarchAtBoundary(SurfaceBase s1, SurfaceBase s2, double[] from, double[] velocity,
      Vector3D origin, Vector3D tangent, double predictedStep, MarchingSettings settings, out MarchingPoint endpoint)
  {
    return TryFinishMarchWithMidpoint(s1, s2, from, velocity, origin, tangent, predictedStep, settings, out _, out endpoint);
  }

  /// <summary>Finish at the boundary and return the verified midpoint if the fit needs it.</summary>
  private static bool TryFinishMarchWithMidpoint(SurfaceBase s1, SurfaceBase s2, double[] from, double[] velocity,
      Vector3D origin, Vector3D tangent, double predictedStep, MarchingSettings settings, out MarchingPoint? fitPoint, out MarchingPoint endpoint,
      MarchingPoint? segmentStart = null)
  {
    fitPoint = null;
    endpoint = null!;
    int fixedIndex = -1;
    double boundaryStep = double.PositiveInfinity;
    for (int k = 0; k < 4; k++)
    {
      if (velocity[k] == 0) continue;
      double candidate = ((velocity[k] > 0 ? 1 : 0) - from[k]) / velocity[k];
      if (candidate >= 0 && candidate < boundaryStep) { boundaryStep = candidate; fixedIndex = k; }
    }
    if (fixedIndex < 0 || !(boundaryStep > 0) || !double.IsFinite(boundaryStep)
        || boundaryStep > predictedStep * (1 + 1e-10)) return false;
    var q = new double[4];
    for (int k = 0; k < 4; k++) q[k] = Math.Clamp(from[k] + boundaryStep * velocity[k], 0, 1);
    q[fixedIndex] = velocity[fixedIndex] > 0 ? 1 : 0;
    if (!CorrectWithFixedSurfaceParameter(s1, s2, ref q, fixedIndex, settings)) return false;
    var frame1 = s1.CalculateNormal(q[0], q[1]); var frame2 = s2.CalculateNormal(q[2], q[3]);
    var cross = frame1.Normal.Normalize().CrossProduct(frame2.Normal.Normalize());
    if (!IsVectorFinite(cross) || cross.Norm() <= settings.ExactTangencyThreshold) return false;
    var direction = cross.Normalize();
    if (direction.DotProduct(tangent) < 0) direction = -direction;
    if (direction.DotProduct(tangent) < Math.Cos(settings.MaximumTangentTurn)) return false;
    var point = MarchPoint(s1, s2, q, direction);
    var displacement = point.Point - origin;
    double length = displacement.Norm(), forward = displacement.DotProduct(tangent);
    if (!double.IsFinite(length) || forward < 0 || length > predictedStep * 3 + settings.DistanceTolerance
        || (length > settings.DistanceTolerance && forward < length * Math.Cos(settings.MaximumTangentTurn))) return false;
    double smallSegmentLimit = Math.Min(settings.MidpointCheckStepThreshold, settings.ChordTolerance);
    if (settings.UseCurvatureStepControl && length > Math.Max(smallSegmentLimit, settings.DistanceTolerance)
        && !ValidateMarchSegment(s1, s2, from, q, origin, tangent, forward, point, false, settings, out _, out fitPoint, forceMidpointCheck: true, segmentStart: segmentStart)) return false;
    endpoint = point;
    return true;
  }

  /// <summary>
  /// After an ordinary step fails, check for a nearby internal knot where a surface
  /// derivative nearly vanishes. Solve at the knot and just beyond it, keeping the
  /// same UV travel direction even when the 3D tangent turns through a sharp angle.
  /// </summary>
  private static bool TryCrossSharpKnot(SurfaceBase s1, SurfaceBase s2, double[] from,
      MarchingPoint current, Vector3D tangent, MarchingSettings settings,
      out double[] next, out MarchingPoint corner, out MarchingPoint outgoing)
  {
    next = null!;
    corner = null!;
    outgoing = null!;
    if (!GetSurfaceLocalUvDirection(current.Du1, current.Dv1, tangent, out var first) ||
        !GetSurfaceLocalUvDirection(current.Du2, current.Dv2, tangent, out var second)) return false;

    var rates = new[] { first.X, first.Y, second.X, second.Y };
    var derivatives = new[] { current.Du1, current.Dv1, current.Du2, current.Dv2 };
    // Allow the same three-step displacement as an ordinary corrected step,
    // but only at the minimum step size and within the chord tolerance.
    double limit = Math.Min(3 * settings.MinimumStep, settings.ChordTolerance);
    for (int index = 0; index < 4; index++)
    {
      if ((index < 2 ? s1 : s2) is not NURBSSurfaceBase surface || rates[index] == 0) continue;
      var knots = index % 2 == 0 ? surface.KnotsU : surface.KnotsV;
      // Use the first knot ahead. Never step over another span or a domain edge.
      double knot = rates[index] > 0 ? 1 : 0;
      foreach (double value in knots)
        if (rates[index] > 0 ? value > from[index] && value < knot : value < from[index] && value > knot)
          knot = value;
      double offset = knot - from[index];
      if (knot <= 0 || knot >= 1 || offset / rates[index] > limit) continue;
      double beyond = knot + offset;
      bool crossesAnotherKnot = false;
      foreach (double value in knots)
        if (offset > 0 ? value > knot && value <= beyond : value < knot && value >= beyond)
        {
          crossesAnotherKnot = true;
          break;
        }
      if (crossesAnotherKnot) continue;

      var atKnot = (double[])from.Clone();
      atKnot[index] = knot;
      if (!CorrectWithFixedSurfaceParameter(s1, s2, ref atKnot, index, settings)) continue;
      corner = MarchPoint(s1, s2, atKnot, tangent);
      var derivative = index switch { 0 => corner.Du1, 1 => corner.Dv1, 2 => corner.Du2, _ => corner.Dv2 };
      // A normal knot with no sharp drop in speed is not a corner.
      const double maximumSpeedRatio = .01;
      if (derivative.Norm() > derivatives[index].Norm() * maximumSpeedRatio) continue;
      var incoming = corner.Point - current.Point;
      if (incoming.Norm() > limit || incoming.Norm() <= settings.DistanceTolerance ||
          incoming.DotProduct(tangent) < incoming.Norm() * Math.Cos(settings.MaximumTangentTurn)) continue;

      next = (double[])atKnot.Clone();
      next[index] = beyond;
      if (!CorrectWithFixedSurfaceParameter(s1, s2, ref next, index, settings)) continue;
      outgoing = MarchPoint(s1, s2, next, tangent);
      var chord = outgoing.Point - corner.Point;
      var cross = outgoing.Du1.CrossProduct(outgoing.Dv1).Normalize()
          .CrossProduct(outgoing.Du2.CrossProduct(outgoing.Dv2).Normalize());
      if (!IsVectorFinite(cross) || cross.Norm() <= settings.NearTangencyThreshold ||
          chord.Norm() <= settings.DistanceTolerance || chord.Norm() > limit) continue;
      outgoing.Tangent = cross.Normalize();
      if (outgoing.Tangent.DotProduct(chord) < 0) outgoing.Tangent = -outgoing.Tangent;
      if (outgoing.Tangent.DotProduct(chord) < chord.Norm() * Math.Cos(settings.MaximumTangentTurn)) continue;
      // Store the same one-sided tangent regardless of tracing direction.
      if (rates[index] < 0) corner.Tangent = outgoing.Tangent;
      corner.IsSharpKnot = true;
      return true;
    }
    return false;
  }

  /// <summary>Hold one U or V at a boundary or internal knot and solve S1 - S2 = 0
  /// for the other three parameters using the three remaining Jacobian columns.</summary>
  private static bool CorrectWithFixedSurfaceParameter(SurfaceBase s1, SurfaceBase s2,
      ref double[] q, int fixedIndex, MarchingSettings settings)
  {
    var unknowns = new int[3];
    for (int k = 0, column = 0; k < 4; k++) if (k != fixedIndex) unknowns[column++] = k;
    bool converged = false;
    for (int iteration = 0; iteration <= settings.MaximumNewtonIterations; iteration++)
    {
      var error = s1.Evaluate(q[0], q[1]) - s2.Evaluate(q[2], q[3]);
      if (!IsVectorFinite(error)) return false;
      if (error.Norm() <= settings.DistanceTolerance) { converged = true; break; }
      if (iteration == settings.MaximumNewtonIterations) break;
      if (settings.StepDiagnostics is { } statistics) statistics.NewtonIterations++;
      var a = s1.CalculateNormal(q[0], q[1]); var b = s2.CalculateNormal(q[2], q[3]);
      var columns = new[] { a.TangentU, a.TangentV, -b.TangentU, -b.TangentV };
      var matrix = new double[3, 3];
      for (int column = 0; column < 3; column++)
      {
        var derivative = columns[unknowns[column]];
        matrix[0, column] = derivative.X; matrix[1, column] = derivative.Y; matrix[2, column] = derivative.Z;
      }
      if (!SolveLinearSystem(matrix, new[] { -error.X, -error.Y, -error.Z }, out var delta)) return false;
      bool improved = false;
      for (double damping = 1; damping >= 1.0 / 1024; damping *= .5)
      {
        var trial = (double[])q.Clone();
        for (int column = 0; column < 3; column++) trial[unknowns[column]] += damping * delta[column];
        if (!InsideMarchDomain(trial)) continue;
        var nextError = s1.Evaluate(trial[0], trial[1]) - s2.Evaluate(trial[2], trial[3]);
        if (!IsVectorFinite(nextError) || nextError.DistanceSquared() >= error.DistanceSquared()) continue;
        q = trial; improved = true; break;
      }
      if (!improved) return false;
    }
    return converged;
  }

  /// <summary>Creates a marching point, reusing the first NURBS position and tangents when its normal uses the same UV.</summary>
  private static MarchingPoint MarchPoint(SurfaceBase s1, SurfaceBase s2, double[] q, Vector3D tangent)
  {
    Vector3D point, firstU, firstV;
    if (s1 is NURBSSurfaceBase &&
        BitConverter.DoubleToInt64Bits(q[0]) == BitConverter.DoubleToInt64Bits(Math.Min(Math.Max(q[0], s1.MinDomain), s1.MaxDomain)) &&
        BitConverter.DoubleToInt64Bits(q[1]) == BitConverter.DoubleToInt64Bits(Math.Min(Math.Max(q[1], s1.MinDomain), s1.MaxDomain)))
    {
      var sample = ((NURBSSurfaceBase)s1).EvaluateSpline(q[0], q[1], (int)SurfaceDerivativeOrder.First);
      point = sample.Point;
      firstU = sample.TangentU;
      firstV = sample.TangentV;
    }
    else
    {
      // Keep exact positions separate from one-sided boundary normals and other surface overrides.
      var frame = s1.CalculateNormal(q[0], q[1]);
      firstU = frame.TangentU;
      firstV = frame.TangentV;
      point = s1.Evaluate(q[0], q[1]);
    }
    var second = s2.CalculateNormal(q[2], q[3]);
    return new(s1, s2, q[0], q[1], q[2], q[3], firstU, firstV,
        second.TangentU, second.TangentV, point, tangent);
  }

  /// <summary>
  /// Corrects a predicted intersection point using damped Newton iteration
  /// so both surface positions coincide in the requested marching plane.
  /// </summary>
  /// <param name="s1">The first surface.</param>
  /// <param name="s2">The second surface.</param>
  /// <param name="q">
  /// Predicted parameters [u1, v1, u2, v2], updated in place with accepted
  /// corrections. On failure, may retain partial corrections.
  /// </param>
  /// <param name="origin">The previous marching point, or the correction reference point.</param>
  /// <param name="tangent">The unit tangent defining the marching direction and plane normal.</param>
  /// <param name="step">
  /// Requested displacement from origin projected onto tangent, in model units;
  /// this is not the exact arc length along the intersection. May be zero.
  /// </param>
  /// <param name="settings">Position tolerance and maximum correction count.</param>
  /// <param name="iterations">The number of completed Newton updates.</param>
  /// <returns>
  /// True when both the surface-position gap and marching-plane residual meet
  /// DistanceTolerance. Otherwise false if residuals are nonfinite, the linear
  /// system cannot be solved, no improving in-domain update is found, or the
  /// correction limit is reached.
  /// </returns>
  /// <remarks>
  /// Solves four equations for the four UV parameters:
  /// 
  /// S1(u1,v1) - S2(u2,v2) = 0 (three components), and
  /// Dot(S1(u1,v1) - origin, tangent) - step = 0.
  /// 
  /// Each iteration solves J*delta = -residual and tries decreasing fractions
  /// of delta, accepting only parameters inside [0,1] with a smaller combined
  /// squared residual. The final plane is perpendicular to tangent and passes
  /// through origin + step*tangent.
  /// Related reference: Ling Huang and Xinxiong Zhu, A Practical Algorithm
  /// for Surface/Surface Intersection, Section 2.3 (Point Refinement), Eq. (3).
  ///
  /// The Jacobian has the same structure. That equation uses a plane through
  /// the current surface-point midpoint.
  /// this method instead fixes the plane through origin + step*tangent throughout correction. Backtracking and
  /// parameter-domain checks are implementation safeguards.
  /// https://www.linghuang.org/research/paper/intersection.htm
  /// </remarks>
  private static bool CorrectMarch(SurfaceBase s1, SurfaceBase s2, double[] q, Vector3D origin,
      Vector3D tangent, double step, MarchingSettings settings, out int iterations)
  {
    iterations = 0;
    if (settings.MaximumNewtonIterations <= 0) return false;
    var p1 = s1.Evaluate(q[0], q[1]);
    var p2 = s2.Evaluate(q[2], q[3]);
    for (; iterations < settings.MaximumNewtonIterations; iterations++)
    {
      var error = p1.Subtract(p2);
      double planeError = p1.Subtract(origin).DotProduct(tangent) - step;
      if (!IsVectorFinite(error) || !double.IsFinite(planeError)) return false;
      if (error.Norm() <= settings.DistanceTolerance && Math.Abs(planeError) <= settings.DistanceTolerance) return true;
      var a = s1.CalculateNormal(q[0], q[1]); var b = s2.CalculateNormal(q[2], q[3]);

      // J.Δq = -F(q)
      //     |S1ux   S1vx  -S2ux  -S2vx|
      // J = |S1uy   S1vy  -S2uy  -S2vy|
      //     |S1uz   S1vz  -S2uz  -S2vz|
      //     |t.S1u  t.S1v   0      0  |

      double[,] j = {
                {a.TangentU.X,a.TangentV.X,-b.TangentU.X,-b.TangentV.X},
                {a.TangentU.Y,a.TangentV.Y,-b.TangentU.Y,-b.TangentV.Y},
                {a.TangentU.Z,a.TangentV.Z,-b.TangentU.Z,-b.TangentV.Z},
                {tangent.DotProduct(a.TangentU),tangent.DotProduct(a.TangentV),0,0} };

      // Solve for deltas
      //     | Δu1 |   | S1x - S2x         | | u1 |
      // J . | Δv1 | = | S1y - S2y         | | v1 |
      //     | Δu2 |   | S1z - S2z         | | u2 |
      //     | Δv2 |   | (S1 - O).t - step | | v2 |
      if (!SolveLinearSystem(j, new[] { -error.X, -error.Y, -error.Z, -planeError }, out var delta)) return false;

      double oldResidual = error.DistanceSquared() + planeError * planeError;
      bool improved = false;
      for (double damping = 1; damping >= 1.0 / 1024; damping *= .5)
      {
        var trial = new double[4];
        for (int k = 0; k < 4; k++) trial[k] = q[k] + damping * delta[k];
        if (!InsideMarchDomain(trial)) continue;
        var trialP1 = s1.Evaluate(trial[0], trial[1]);
        double trialPlane = trialP1.Subtract(origin).DotProduct(tangent) - step;
        var trialP2 = s2.Evaluate(trial[2], trial[3]);
        double residual = trialP1.Subtract(trialP2).DistanceSquared() + trialPlane * trialPlane;
        if (double.IsFinite(residual) && residual < oldResidual)
        {
          Array.Copy(trial, q, 4);
          p1 = trialP1;
          p2 = trialP2;
          improved = true;
          break;
        }
      }
      if (!improved) return false;
    }
    return false;
  }

  /// <summary>Selects the ordinary or strict shallow-crossing corrector for a fixed marching plane.</summary>
  /// <remarks>Separate iteration loops keep shallow checks out of the ordinary compiled path. Existing callers and equations are unchanged.</remarks>
  private static bool CorrectMarchOnConstraintPlane(SurfaceBase s1, SurfaceBase s2, double[] q, Vector3D origin,
      Vector3D tangent, double step, MarchingSettings settings, out int iterations, bool verifyShallowConvergence)
    => verifyShallowConvergence
        ? CorrectShallowMarch(s1, s2, q, origin, tangent, step, settings, out iterations)
        : CorrectMarch(s1, s2, q, origin, tangent, step, settings, out iterations);

  /// <summary>Corrects a shallow crossing, checking both residuals and the remaining spatial correction.</summary>
  /// <remarks>
  /// Uses the same J*delta=-residual equations, Gaussian solver, damping and domain checks as CorrectMarch.
  /// A shallow regular crossing also requires |Su*deltaU+Sv*deltaV| <= DistanceTolerance on both surfaces.
  /// This keeps a tiny positional gap from accepting an offset curve. Exact tangential contact retains its separate corrector.
  /// </remarks>
  private static bool CorrectShallowMarch(SurfaceBase s1, SurfaceBase s2, double[] q, Vector3D origin,
      Vector3D tangent, double step, MarchingSettings settings, out int iterations)
  {
    iterations = 0;
    if (settings.MaximumNewtonIterations <= 0) return false;
    var p1 = s1.Evaluate(q[0], q[1]);
    var p2 = s2.Evaluate(q[2], q[3]);
    for (; iterations < settings.MaximumNewtonIterations; iterations++)
    {
      var error = p1.Subtract(p2);
      double planeError = p1.Subtract(origin).DotProduct(tangent) - step;
      if (!IsVectorFinite(error) || !double.IsFinite(planeError)) return false;
      bool residualConverged = error.Norm() <= settings.DistanceTolerance && Math.Abs(planeError) <= settings.DistanceTolerance;
      if (residualConverged && error.DistanceSquared() == 0) return true;
      var a = s1.CalculateNormal(q[0], q[1]); var b = s2.CalculateNormal(q[2], q[3]);
      if (residualConverged)
      {
        double sine = a.Normal.Normalize().CrossProduct(b.Normal.Normalize()).Norm();
        if (!(sine > settings.ExactTangencyThreshold && sine < settings.NearTangencyThreshold)) return true;
      }

      // J.Δq = -F(q)
      //     |S1ux   S1vx  -S2ux  -S2vx|
      // J = |S1uy   S1vy  -S2uy  -S2vy|
      //     |S1uz   S1vz  -S2uz  -S2vz|
      //     |t.S1u  t.S1v   0      0  |

      double[,] j = {
                {a.TangentU.X,a.TangentV.X,-b.TangentU.X,-b.TangentV.X},
                {a.TangentU.Y,a.TangentV.Y,-b.TangentU.Y,-b.TangentV.Y},
                {a.TangentU.Z,a.TangentV.Z,-b.TangentU.Z,-b.TangentV.Z},
                {tangent.DotProduct(a.TangentU),tangent.DotProduct(a.TangentV),0,0} };

      // Solve for deltas
      //     | Δu1 |   | S1x - S2x         | | u1 |
      // J . | Δv1 | = | S1y - S2y         | | v1 |
      //     | Δu2 |   | S1z - S2z         | | u2 |
      //     | Δv2 |   | (S1 - O).t - step | | v2 |
      if (!SolveLinearSystem(j, new[] { -error.X, -error.Y, -error.Z, -planeError }, out var delta)) return false;

      // At shallow crossings, a small residual can describe a wide band around the curve.
      // Also require |Su*deltaU + Sv*deltaV| <= DistanceTolerance on BOTH surfaces.
      // These are model-space corrections; raw UV sizes depend on parameterization.
      // Exact tangencies keep their separate normal/curvature-based corrector.
      if (residualConverged &&
          (a.TangentU * delta[0] + a.TangentV * delta[1]).DistanceSquared() <= settings.DistanceTolerance * settings.DistanceTolerance &&
          (b.TangentU * delta[2] + b.TangentV * delta[3]).DistanceSquared() <= settings.DistanceTolerance * settings.DistanceTolerance)
        return true;

      double oldResidual = error.DistanceSquared() + planeError * planeError;
      bool improved = false;
      for (double damping = 1; damping >= 1.0 / 1024; damping *= .5)
      {
        var trial = new double[4];
        for (int k = 0; k < 4; k++) trial[k] = q[k] + damping * delta[k];
        if (!InsideMarchDomain(trial)) continue;
        var trialP1 = s1.Evaluate(trial[0], trial[1]);
        double trialPlane = trialP1.Subtract(origin).DotProduct(tangent) - step;
        var trialP2 = s2.Evaluate(trial[2], trial[3]);
        double residual = trialP1.Subtract(trialP2).DistanceSquared() + trialPlane * trialPlane;
        if (double.IsFinite(residual) && residual < oldResidual)
        {
          Array.Copy(trial, q, 4);
          p1 = trialP1;
          p2 = trialP2;
          improved = true;
          break;
        }
      }
      if (!improved) return false;
    }
    return false;
  }

  private static bool SolveLinearSystem(double[,] matrix, double[] rhs, out double[] solution)
  {
    solution = new double[rhs.Length];
    return TrySolveLinearSystemByGaussianElimination((double[,])matrix.Clone(), (double[])rhs.Clone(), solution, new double[rhs.Length]);
  }

  /// <summary>
  /// Solves A * x = b using Gaussian elimination with row and column
  /// scaling, partial pivoting, and back-substitution.
  /// </summary>
  /// <param name="a">The square coefficient matrix, overwritten during solving.</param>
  /// <param name="b">The right-hand-side vector, overwritten during solving.</param>
  /// <param name="solution">Receives the calculated unknown values.</param>
  /// <param name="columnScale">Scratch buffer for column scaling factors.</param>
  /// <returns>
  /// True if a finite solution is obtained; otherwise, false.
  /// The matrix is overwritten with its upper-triangular form, and the right-hand side is overwritten with the modified values.
  /// </returns>
  private static bool TrySolveLinearSystemByGaussianElimination(double[,] a, double[] b, double[] solution, double[] columnScale)
  {
    // Scale the rows. Divide each equation by its largest coefficient. This reduces differences in magnitude between
    int n = b.Length;
    for (int i = 0; i < n; i++)
    {
      double scale = 0;
      for (int j = 0; j < n; j++) scale = Math.Max(scale, Math.Abs(a[i, j]));
      if (!double.IsFinite(scale) || scale == 0) return false;
      for (int j = 0; j < n; j++) a[i, j] /= scale;
      b[i] /= scale;
    }
    // Scale the columns. Scale each unknown’s coefficients, storing the factors in columnScale.
    for (int j = 0; j < n; j++)
    {
      double scale = 0;
      for (int i = 0; i < n; i++) scale = Math.Max(scale, Math.Abs(a[i, j]));
      if (scale == 0) return false;
      columnScale[j] = scale;
      for (int i = 0; i < n; i++) a[i, j] /= scale;
    }
    // Select pivots and eliminate. For each column, move the row with the largest available pivot into position.
    // Subtract multiples of that row from the rows below it, making their entries in that column zero.
    for (int k = 0; k < n; k++)
    {
      int pivot = k;
      for (int i = k + 1; i < n; i++) if (Math.Abs(a[i, k]) > Math.Abs(a[pivot, k])) pivot = i;
      if (Math.Abs(a[pivot, k]) < 1e-13) return false;
      if (pivot != k)
      {
        for (int j = k; j < n; j++) (a[k, j], a[pivot, j]) = (a[pivot, j], a[k, j]);
        (b[k], b[pivot]) = (b[pivot], b[k]);
      }
      for (int i = k + 1; i < n; i++)
      {
        double factor = a[i, k] / a[k, k];
        for (int j = k; j < n; j++) a[i, j] -= factor * a[k, j];
        b[i] -= factor * b[k];
      }
    }
    // Back-substitute. The resulting matrix is upper triangular.
    // Solve the last equation first, then work upward to calculate every unknown.
    for (int i = n - 1; i >= 0; i--)
    {
      double value = b[i];
      for (int j = i + 1; j < n; j++) value -= a[i, j] * solution[j];
      solution[i] = value / a[i, i];
    }
    // Rescale the solution. Divide each unknown by its column scale factor to recover the original system’s solution.
    for (int i = 0; i < n; i++)
    {
      solution[i] /= columnScale[i];
      if (!double.IsFinite(solution[i]))
        return false;
    }
    return true;
  }

  /// <summary>
  /// Constructs and validates a right-handed orthonormal frame at the specified surface parameters.
  /// </summary>
  /// <param name="surface">The surface to evaluate.</param>
  /// <param name="u">The U parameter.</param>
  /// <param name="v">The V parameter.</param>
  /// <param name="x">The unit tangent along the U direction.</param>
  /// <param name="y">
  /// The unit tangent perpendicular to x, computed as normal × x.
  /// This generally differs from the surface's V tangent.
  /// </param>
  /// <param name="normal">The unit surface normal.</param>
  /// <returns>
  /// True if the frame vectors are finite and the tangent directions have nonzero length; otherwise false.
  /// x and y lie in the surface’s tangent plane at u, v point on the surface, while normal is perpendicular to it
  /// </returns>
  /// <remarks>
  /// Reference: Patrikalakis, Maekawa and Cho,
  /// Shape Interrogation for Computer Aided Design and Manufacturing,
  /// Section 3.1, Equations (3.1)–(3.3), describing surface tangents,
  /// the tangent plane, and the unit surface normal.
  /// The construction y = normalize(normal × x) completes the orthonormal frame.
  /// https://web.mit.edu/hyperbook/Patrikalakis-Maekawa-Cho/node27.html
  /// </remarks>
  private static bool CreateOrthonormalSurfaceFrame(
      (Vector3D Normal, Vector3D TangentU, Vector3D TangentV) frame,
      out Vector3D x, out Vector3D y, out Vector3D normal)
  {
    x = frame.TangentU.Normalize();
    normal = frame.Normal.Normalize();
    y = normal.CrossProduct(x).Normalize();
    return IsVectorFinite(x) && IsVectorFinite(y) && IsVectorFinite(normal) && x.Norm() > 0 && y.Norm() > 0;
  }

  /// <summary>
  /// Returns the largest nonnegative step along the supplied parameter
  /// velocity that keeps the linear prediction inside [0, 1] for both surfaces.
  /// </summary>
  /// <param name="q">Current parameters [u1, v1, u2, v2], each within [0, 1].</param>
  /// <param name="velocity">Finite parameter rates [du1, dv1, du2, dv2] per unit step.</param>
  /// <returns>
  /// The step at which the first parameter reaches a domain boundary.
  /// Returns zero if a parameter is already on a boundary and moving outward,
  /// or positive infinity if all parameter velocities are zero.
  /// </returns>
  private static double GetMaximumStepWithinParameterDomain(double[] q, double[] velocity)
  {
    double step = double.PositiveInfinity;
    for (int k = 0; k < 4; k++)
      if (velocity[k] > 0) step = Math.Min(step, (1 - q[k]) / velocity[k]);
      else if (velocity[k] < 0) step = Math.Min(step, -q[k] / velocity[k]);
    return step;
  }

  private static bool InsideMarchDomain(double[] q) => Array.TrueForAll(q, x => double.IsFinite(x) && x >= 0 && x <= 1);
  private static bool IsVectorFinite(Vector3D v) => double.IsFinite(v.X) && double.IsFinite(v.Y) && double.IsFinite(v.Z);
  private static void ValidateMarchSettings(MarchingSettings s)
  {
    if (!double.IsFinite(s.DistanceTolerance) || s.DistanceTolerance <= 0 ||
        !double.IsFinite(s.ClosureTolerance) || s.ClosureTolerance < 0 ||
        !double.IsFinite(s.MinimumStep) || s.MinimumStep <= 0 ||
        !double.IsFinite(s.MaximumStep) || !double.IsFinite(s.InitialStep) ||
        s.InitialStep < s.MinimumStep || s.MaximumStep < s.InitialStep ||
        !double.IsFinite(s.ExactTangencyThreshold) || s.ExactTangencyThreshold <= 0 ||
        !double.IsFinite(s.NearTangencyThreshold) || s.NearTangencyThreshold <= s.ExactTangencyThreshold ||
        !double.IsFinite(s.InterpolationTolerance) || s.InterpolationTolerance < 0 ||
        !double.IsFinite(s.ChordTolerance) || s.ChordTolerance <= 0 ||
        !double.IsFinite(s.MidpointCheckStepThreshold) || s.MidpointCheckStepThreshold < 0 ||
        !double.IsFinite(s.MaximumTangentTurn) || s.MaximumTangentTurn <= 0 || s.MaximumTangentTurn >= Math.PI / 2 ||
        s.MaximumPoints < 2 || s.MaximumNewtonIterations < 1 || s.MaximumMarchStepAdjustmentAttempts < 1 ||
        (s.VerifyLocalTraceContinuation && s.MaximumLocalCoverageStepAttempts < 1) ||
        (s.FilterDuplicateIntersectionTraces && s.RecoverIncompleteIntersectionTraces &&
         (s.MaximumEndpointRecoveryAttempts < 1 || s.MaximumAdditionalRecoveryPoints < 1 ||
          s.MaximumFreshStartsPerIncompleteTrace < 0)) ||
        (s.FilterDuplicateIntersectionTraces &&
         (!double.IsFinite(s.DuplicateTraceDistanceTolerance) || s.DuplicateTraceDistanceTolerance <= 0 ||
          !double.IsFinite(s.DuplicateTraceParameterTolerance) || s.DuplicateTraceParameterTolerance <= 0 ||
          !double.IsFinite(s.DuplicateTraceTangentAngle) || s.DuplicateTraceTangentAngle <= 0 ||
          s.DuplicateTraceTangentAngle >= Math.PI / 2)))
      throw new ArgumentOutOfRangeException(nameof(s), "Invalid marching tolerances or limits.");
  }

  /// <summary>
  /// Computes the surface's second fundamental form in the supplied
  /// orthonormal tangent frame (x, y), using the supplied unit normal.
  /// </summary>
  /// <param name="s">The surface to evaluate.</param>
  /// <param name="u">The U parameter.</param>
  /// <param name="v">The V parameter.</param>
  /// <param name="x">The first unit tangent direction.</param>
  /// <param name="y">The perpendicular second unit tangent direction.</param>
  /// <param name="normal">The unit normal defining the curvature sign.</param>
  /// <param name="a">Normal curvature along x.</param>
  /// <param name="b">The mixed curvature coefficient between x and y.</param>
  /// <param name="c">Normal curvature along y.</param>
  /// <returns>
  /// True if finite coefficients can be computed, otherwise false.
  /// </returns>
  /// <remarks>
  /// These coefficients describe one surface's bending.
  /// To compare two tangential surfaces, evaluate both using the same
  /// tangent frame and normal, then subtract their corresponding
  /// coefficients. That subsequent subtraction supplies the final
  /// subtraction terms appearing in Equation (6.65).
  ///
  /// Reference: Patrikalakis, Maekawa and Cho,
  /// Shape Interrogation for Computer Aided Design and Manufacturing,
  /// Section 3.3 for the second fundamental form, and Section 6.4.1,
  /// Equation (6.65), for comparing the two surfaces' curvature forms.
  /// This method performs the coordinate transformation part;
  /// it does not perform the subtraction between surfaces.
  /// https://web.mit.edu/hyperbook/Patrikalakis-Maekawa-Cho/node123.html
  /// </remarks>
  private static bool ComputeSurfaceCurvatureInTangentFrame(SurfaceBase s, double u, double v, Vector3D x, Vector3D y,
      Vector3D normal, out double a, out double b, out double c)
  {
    a = b = c = 0;
    var d = s.EvaluatePointAndDerivatives(u, v, SurfaceDerivativeOrder.Second);
    // NURBS previously used exact-UV first partials here; the general fallback used its normal's clamp.
    var frame = s is NURBSSurfaceBase
        ? (Normal: d.Normal, TangentU: d.TangentU, TangentV: d.TangentV)
        : s.CalculateNormal(u, v);
    if (!GetSurfaceLocalUvDirection(frame.TangentU, frame.TangentV, x, out var px) ||
        !GetSurfaceLocalUvDirection(frame.TangentU, frame.TangentV, y, out var py)) return false;
    // Equations 3.28
    double l = d.DerivativeUU.DotProduct(normal);
    double m = d.DerivativeUV.DotProduct(normal);
    double n = d.DerivativeVV.DotProduct(normal);
    // Equations 6.65
    // normal curvature along x, b11 in the book equation
    a = l * px.X * px.X + 2 * m * px.X * px.Y + n * px.Y * px.Y;
    // the mixed bending term, which controls curvature in directions combining x and y, b12 in the book equation
    b = l * px.X * py.X + m * (px.X * py.Y + px.Y * py.X) + n * px.Y * py.Y;
    // normal curvature along y, b22 in the book equation
    c = l * py.X * py.X + 2 * m * py.X * py.Y + n * py.Y * py.Y;
    return double.IsFinite(a) && double.IsFinite(b) && double.IsFinite(c);
  }

  /// <summary>
  /// Computes the difference of two surfaces' second fundamental forms
  /// in surface A's UV basis, following the book's tangency equations.
  /// </summary>
  /// <param name="surfaceA">Surface whose UV basis is used for the comparison.</param>
  /// <param name="surfaceB">Surface whose curvature coefficients are transformed.</param>
  /// <param name="uA">U parameter on surface A.</param>
  /// <param name="vA">V parameter on surface A.</param>
  /// <param name="uB">U parameter on surface B.</param>
  /// <param name="vB">V parameter on surface B.</param>
  /// <param name="normal">Common unit normal used for both surfaces' curvature signs.</param>
  /// <param name="tangentU">Surface A's unnormalized U derivative.</param>
  /// <param name="tangentV">Surface A's unnormalized V derivative.</param>
  /// <param name="b11">Transformed L of B minus L of A.</param>
  /// <param name="b12">Transformed M of B minus M of A.</param>
  /// <param name="b22">Transformed N of B minus N of A.</param>
  /// <param name="originalScale">Coefficient magnitude before subtraction, used for numerical tolerance.</param>
  /// <returns>True if the parameter transformation and coefficients are finite and nondegenerate.</returns>
  /// <remarks>
  /// Reference: Patrikalakis, Maekawa and Cho, Shape Interrogation for
  /// Computer Aided Design and Manufacturing, Section 6.4.1,
  /// Equations (6.58)-(6.63) for uB' = a11*uA' + a12*vA' and
  /// vB' = a21*uA' + a22*vA', and Equation (6.65) for b11, b12, b22.
  /// Equation (6.64) is b11*uA'^2 + 2*b12*uA'*vA' + b22*vA'^2 = 0.
  /// A solution maps to 3D as tangentU*uA' + tangentV*vA'; normalize
  /// only after this mapping because the UV basis is generally not orthonormal.
  /// Finite-value checks and conditioning tolerances are implementation safeguards.
  /// https://web.mit.edu/hyperbook/Patrikalakis-Maekawa-Cho/node123.html
  /// </remarks>
  private static bool TryComputeTangencyCurvatureInSurfaceUvBasis(
      SurfaceBase surfaceA, SurfaceBase surfaceB, double uA, double vA, double uB, double vB,
      Vector3D normal, out Vector3D tangentU, out Vector3D tangentV,
      out double b11, out double b12, out double b22, out double originalScale,
      MarchingEvaluationPair? evaluation = null)
  {
    b11 = b12 = b22 = originalScale = 0;
    var a = (evaluation?.First ?? new MarchingSurfaceEvaluation(surfaceA, uA, vA)).Derivatives;
    var b = (evaluation?.Second ?? new MarchingSurfaceEvaluation(surfaceB, uB, vB)).Derivatives;
    tangentU = a.du;
    tangentV = a.dv;

    var crossA = a.n;
    var crossB = b.n;
    double areaSquaredA = crossA.DotProduct(crossA);
    double areaSquaredB = crossB.DotProduct(crossB);
    double metricScaleA = a.du.DotProduct(a.du) * a.dv.DotProduct(a.dv);
    double metricScaleB = b.du.DotProduct(b.du) * b.dv.DotProduct(b.dv);
    double denominator = normal.DotProduct(crossB);
    if (!double.IsFinite(metricScaleA) || !double.IsFinite(metricScaleB) ||
        !double.IsFinite(areaSquaredA) || !double.IsFinite(areaSquaredB) ||
        !(areaSquaredA > metricScaleA * 1e-14) || !(areaSquaredB > metricScaleB * 1e-14) ||
        !double.IsFinite(denominator) || !(denominator * denominator > areaSquaredB * 1e-14))
      return false;

    // Equations (6.60)-(6.63): express A's parameter directions in B's UV basis.
    double a11 = normal.DotProduct(a.du.CrossProduct(b.dv)) / denominator;
    double a12 = normal.DotProduct(a.dv.CrossProduct(b.dv)) / denominator;
    double a21 = normal.DotProduct(b.du.CrossProduct(a.du)) / denominator;
    double a22 = normal.DotProduct(b.du.CrossProduct(a.dv)) / denominator;

    // Use one normal orientation even when the native surface normals oppose each other.
    double lA = a.duu.DotProduct(normal),
      mA = a.duv.DotProduct(normal),
      nA = a.dvv.DotProduct(normal);
    double lB = b.duu.DotProduct(normal),
      mB = b.duv.DotProduct(normal),
      nB = b.dvv.DotProduct(normal);
    double transformedL = a11 * a11 * lB + 2 * a11 * a21 * mB + a21 * a21 * nB;
    double transformedM = a11 * a12 * lB + (a11 * a22 + a21 * a12) * mB + a21 * a22 * nB;
    double transformedN = a12 * a12 * lB + 2 * a12 * a22 * mB + a22 * a22 * nB;

    // Equation (6.65)
    b11 = transformedL - lA;
    b12 = transformedM - mA;
    b22 = transformedN - nA;
    originalScale = Math.Max(Math.Max(Math.Abs(lA), Math.Abs(nA)),
        Math.Max(Math.Abs(transformedL), Math.Abs(transformedN)));
    return double.IsFinite(b11) && double.IsFinite(b12) && double.IsFinite(b22) && double.IsFinite(originalScale);
  }

  public static TangencyAnalysis ClassifyTangency(SurfaceBase s1, SurfaceBase s2,
      double u1, double v1, double u2, double v2, double angularTolerance = 1e-10)
    => ClassifyTangency(s1, s2, u1, v1, u2, v2, angularTolerance, null);

  /// <summary>
  /// Classifies the local intersection behavior of two surfaces and returns
  /// candidate unit tangent directions using their normals and curvature.
  /// </summary>
  /// <param name="s1">Surface A, whose UV basis is used for curvature comparison.</param>
  /// <param name="s2">Surface B.</param>
  /// <param name="u1">U parameter on surface A.</param>
  /// <param name="v1">V parameter on surface A.</param>
  /// <param name="u2">U parameter on surface B.</param>
  /// <param name="v2">V parameter on surface B.</param>
  /// <param name="angularTolerance">
  /// Threshold on the magnitude of the cross product of the unit normals.
  /// Values above it indicate a regular intersection; otherwise the curvature
  /// classification is used. This is a sine threshold, not an angle in radians.
  /// </param>
  /// <returns>
  /// The classification and candidate unit directions in 3D:
  /// Regular or RepeatedDirection provides one tangent line;
  /// Crossing provides two distinct tangent lines;
  /// IsolatedContact, Inconclusive and Degenerate provide no directions.
  /// Each vector represents a tangent line, allowing marching in either sign.
  /// </returns>
  /// <remarks>
  /// Classification reference: Patrikalakis, Maekawa and Cho,
  /// Shape Interrogation for Computer Aided Design and Manufacturing,
  /// Section 6.4.1, Equations (6.64)-(6.65) and the four cases following
  /// Equations (6.66)-(6.67): isolated tangential contact, a tangential curve
  /// with a repeated direction, a branch point with two crossing directions,
  /// and higher-order contact where the quadratic vanishes.
  /// These correspond to IsolatedContact, RepeatedDirection, Crossing and
  /// the higher-order case included in Inconclusive. Numerical tolerances
  /// may also make a curvature comparison inconclusive.
  /// https://web.mit.edu/hyperbook/Patrikalakis-Maekawa-Cho/node123.html
  ///
  /// The Regular direction follows the normals' cross product in
  /// Section 6.3.1, Equation (6.23).
  /// https://web.mit.edu/hyperbook/Patrikalakis-Maekawa-Cho/node118.html
  /// Degenerate is an implementation status for unusable normals or
  /// parameter/curvature calculations.
  /// </remarks>
  private static TangencyAnalysis ClassifyTangency(SurfaceBase s1, SurfaceBase s2,
      double u1, double v1, double u2, double v2, double angularTolerance, MarchingEvaluationPair? evaluation,
      Vector3D? reusableSecondUnitNormal = null)
  {
    if (evaluation is not null && !evaluation.Matches(s1, s2, u1, v1, u2, v2)) evaluation = null;
    var empty = Array.Empty<Vector3D>();

    // The book path needs unit normals here, not normalized tangent axes.
    var normal = evaluation?.First.UnitNormal ?? s1.CalculateNormal(u1, v1).Normal.Normalize();
    // Boundary discovery may already have this normal at the exact UV used by CalculateNormal.
    // Passing only the unit normal avoids allocating another evaluation holder; curvature keeps its existing path.
    var normal2 = reusableSecondUnitNormal ?? evaluation?.Second.UnitNormal ?? s2.CalculateNormal(u2, v2).Normal.Normalize();
    if (!IsVectorFinite(normal) || !IsVectorFinite(normal2) ||
        !(normal.DotProduct(normal) > 0) || !(normal2.DotProduct(normal2) > 0))
      return new(TangencyClassification.Degenerate, empty);
    var cross = normal.CrossProduct(normal2);

    if (cross.Norm() > angularTolerance)
      return new(TangencyClassification.Regular, new[] { cross.Normalize() });

    // Coefficients are in A's UV basis, not the orthonormal frame.
    if (!TryComputeTangencyCurvatureInSurfaceUvBasis(s1, s2, u1, v1, u2, v2, normal,
        out var basisU, out var basisV, out double a, out double b, out double c, out double originalScale, evaluation))
      return new(TangencyClassification.Degenerate, empty);
    double scale = Math.Max(Math.Abs(a), Math.Max(Math.Abs(b), Math.Abs(c)));

    if (scale <= 1e-10 * Math.Max(1, originalScale))
      return new(TangencyClassification.Inconclusive, empty);
    a /= scale;
    b /= scale;
    c /= scale;

    double angle = 0.5 * Math.Atan2(2 * b, a - c);
    double spread = Math.Sqrt((a - c) * (a - c) + 4 * b * b);
    double hi = (a + c + spread) / 2, lo = (a + c - spread) / 2;

    // Map the quadratic solutions to 3D using Equation (6.56). Keep these
    // vectors unnormalized until the full UV direction has been assembled.
    var e1 = basisU.Multiply(Math.Cos(angle)).Add(basisV.Multiply(Math.Sin(angle)));
    var e2 = basisU.Multiply(-Math.Sin(angle)).Add(basisV.Multiply(Math.Cos(angle)));

    if (hi * lo > 1e-12) return new(TangencyClassification.IsolatedContact, empty);

    if (Math.Abs(hi) < 1e-10 || Math.Abs(lo) < 1e-10)
      return new(TangencyClassification.RepeatedDirection,
             new[] {
               (Math.Abs(hi) < Math.Abs(lo) ? e1 : e2).Normalize()
             });

    double ratio = Math.Sqrt(Math.Abs(hi / lo));

    return new(TangencyClassification.Crossing, new[] {
      e1.Add(e2.Multiply(ratio)).Normalize(),
      e1.Subtract(e2.Multiply(ratio)).Normalize()
    });
  }
}
