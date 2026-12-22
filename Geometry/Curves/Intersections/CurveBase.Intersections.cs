using GeoNurbs.Geometry.Vectors;
namespace GeoNurbs.Geometry.Curves;

public abstract partial class CurveBase
{
  private const double CurveIntersectionDistanceTolerance = 1e-8;

  /// <summary>
  /// Finds verified intersection points in uniformly sampled curve intervals.
  /// </summary>
  /// <remarks>
  /// Visits every overlapping leaf pair and caches interval bounds for this call only.
  /// Positive-weight clamped NURBS curves use restricted control-hull bounds.
  /// Other curves use sampled, curvature-padded bounds.
  /// This low-level API returns point candidates. Use FindCurveIntersections for the
  /// complete output containing verified overlap curves and remaining point intersections.
  /// The tolerance argument is the maximum geometric acceptance and duplicate tolerance;
  /// refinement uses a tighter root target to localize tangential contacts.
  /// </remarks>
  public static bool FindIntersectionBySubDivision(CurveBase curve1, CurveBase curve2, List<Vector3D> intersections, 
    double tolerance, int curve1StartIndex, int curve1EndIndex, int curve2StartIndex, int curve2EndIndex,
    List<(int Curve1StartIndex, int Curve1EndIndex, int Curve2StartIndex, int Curve2EndIndex)> intervals, int i = 0)
      => FindIntersectionBySubDivision(curve1, curve2, intersections, tolerance,
          curve1StartIndex, curve1EndIndex, curve2StartIndex, curve2EndIndex, intervals, null, i);

  /// <summary>
  /// Finds curve intersections and additionally retains actual parameter pairs for overlap post-processing.
  /// </summary>
  /// <remarks>
  /// Parameter results retain distinct source parameters even when spatial point output is deduplicated, 
  /// such as at a closed seam.
  /// </remarks>
  public static bool FindIntersectionBySubDivision(CurveBase curve1, CurveBase curve2, List<Vector3D> intersections, 
    double tolerance, int curve1StartIndex, int curve1EndIndex, int curve2StartIndex, int curve2EndIndex,
    List<(int Curve1StartIndex, int Curve1EndIndex, int Curve2StartIndex, int Curve2EndIndex)> intervals, List<CurveIntersectionParameterPoint>? parameterIntersections, int i = 0)
  {
    if (!double.IsFinite(tolerance) || tolerance <= 0) throw new ArgumentOutOfRangeException(nameof(tolerance));
    ValidateCurveInterval(curve1, curve1StartIndex, curve1EndIndex);
    ValidateCurveInterval(curve2, curve2StartIndex, curve2EndIndex);
    var boxes = new Dictionary<(CurveBase Curve, int Start, int End), CurveIntervalBounds>();
    var firstRefinementCurve = new CachedCurveForIntersectionRefinement(curve1);
    var secondRefinementCurve = ReferenceEquals(curve1, curve2) ? firstRefinementCurve : new CachedCurveForIntersectionRefinement(curve2);

    var parameterPairs = parameterIntersections is null ? null
        : new HashSet<(double First, double Second)>(parameterIntersections.Select(point => (point.CurveParameter, point.SecondGeometryParameterU)));
    return CheckSegmentsBoundingBoxIntersection(curve1StartIndex, curve1EndIndex, curve2StartIndex, curve2EndIndex);

    CurveIntervalBounds Bounds(CurveBase curve, int start, int end)
    {
      var key = (curve, start, end);
      if (boxes.TryGetValue(key, out var box)) return box;
      box = GetCurveIntersectionBounds(curve,
          (double)start / (curve.Points.Count - 1), (double)end / (curve.Points.Count - 1), tolerance);
      boxes.Add(key, box);
      return box;
    }

    bool CheckSegmentsBoundingBoxIntersection(int a, int b, int c, int d)
    {
      if (a >= b || c >= d || !Bounds(curve1, a, b).Overlaps(Bounds(curve2, c, d), tolerance)) return false;
      bool leaf1 = b - a == 1, leaf2 = d - c == 1;
      if (leaf1 && leaf2)
      {
        bool found = false;
        void Add((double U1, double U2)? result)
        {
          if (result is not { } uv) return;
          found = true;
          var point = firstRefinementCurve.Evaluate(uv.U1).Add(secondRefinementCurve.Evaluate(uv.U2)).Multiply(.5);
          if (parameterIntersections is not null && parameterPairs!.Add((uv.U1, uv.U2)))
            parameterIntersections.Add(new(point, uv.U1, uv.U2));
          if (!intersections.Exists(existing => existing.Subtract(point).DistanceSquared() <= tolerance * tolerance))
          {
            intersections.Add(point);
            intervals.Add((a, b, c, d));
          }
        }
        Add(RefineCurveIntersection(firstRefinementCurve, a, b, secondRefinementCurve, c, d, tolerance));
        double u = (a + b) * .5 / (curve1.Points.Count - 1);
        double v = (c + d) * .5 / (curve2.Points.Count - 1);
        // A single midpoint can converge to only one of two close crossings,
        // or lie at a stationary non-intersection between them.
        bool nearTangency = CurveTangentsNearlyParallel(firstRefinementCurve.CalculateTangent(u), secondRefinementCurve.CalculateTangent(v));
        // A tangency can be at a cell edge even when its midpoint is regular.
        if (!nearTangency)
          for (int side1 = 0; side1 < 2 && !nearTangency; side1++)
            for (int side2 = 0; side2 < 2 && !nearTangency; side2++)
              nearTangency = CurveTangentsNearlyParallel(
                  firstRefinementCurve.CalculateTangent((double)(side1 == 0 ? a : b) / (curve1.Points.Count - 1)),
                  secondRefinementCurve.CalculateTangent((double)(side2 == 0 ? c : d) / (curve2.Points.Count - 1)));
        if (nearTangency)
          foreach (double fu in new[] { .15, .85 })
            foreach (double fv in new[] { .15, .85 })
              Add(RefineCurveIntersection(firstRefinementCurve, a, b, secondRefinementCurve, c, d, tolerance, fu, fv));
        return found;
      }
      // Split only non-leaf intervals; never stop visiting siblings after a hit.
      int m1 = (a + b) / 2, m2 = (c + d) / 2;
      if (leaf1) return CheckSegmentsBoundingBoxIntersection(a, b, c, m2) | CheckSegmentsBoundingBoxIntersection(a, b, m2, d);
      if (leaf2) return CheckSegmentsBoundingBoxIntersection(a, m1, c, d) | CheckSegmentsBoundingBoxIntersection(m1, b, c, d);
      return CheckSegmentsBoundingBoxIntersection(a, m1, c, m2) | CheckSegmentsBoundingBoxIntersection(a, m1, m2, d)
           | CheckSegmentsBoundingBoxIntersection(m1, b, c, m2) | CheckSegmentsBoundingBoxIntersection(m1, b, m2, d);
    }
  }

  /// <summary>
  /// Refines two curve parameters within their sampled intervals, verifying the positional gap.
  /// </summary>
  /// <remarks>
  /// Solves [C1'(u), -C2'(v)] delta = C2(v)-C1(u) by two-column QR,
  /// followed by bounded backtracking. A stalled update is not accepted as an intersection.
  /// Near parallel tangents additionally use a Δu2-derivative contact corrector.
  /// Every result must satisfy the positional test; parallel tangents alone are insufficient.
  /// </remarks>
  public static (double U1, double U2)? PreciseIntersection(CurveBase curve1, int curve1Start, int curve1End,
      CurveBase curve2, int curve2Start, int curve2End)
  {
    ValidateCurveInterval(curve1, curve1Start, curve1End);
    ValidateCurveInterval(curve2, curve2Start, curve2End);
    var firstRefinementCurve = new CachedCurveForIntersectionRefinement(curve1);
    var secondRefinementCurve = ReferenceEquals(curve1, curve2) ? firstRefinementCurve : new CachedCurveForIntersectionRefinement(curve2);
    return RefineCurveIntersection(firstRefinementCurve, curve1Start, curve1End,
      secondRefinementCurve, curve2Start, curve2End, CurveIntersectionDistanceTolerance);
  }

  /// <summary>
  /// Finds a verified intersection within two curve parameter intervals using bounded correction and tangency recovery.
  /// </summary>
  /// <remarks>
  /// Sample indices are mapped to uniform [0,1] parameters. Fractions select the starting
  /// estimate inside each interval. Returns null if refinement cannot verify a result;
  /// this does not prove that the intervals contain no intersection.
  /// </remarks>
  private static (double U1, double U2)? RefineCurveIntersection(CurveBase first, int start1, int end1,
      CurveBase second, int start2, int end2, double tolerance, double fraction1 = .5, double fraction2 = .5)
  {
    double lo1 = (double)start1 / (first .Points.Count - 1), 
           hi1 = (double)end1   / (first .Points.Count - 1);
    double lo2 = (double)start2 / (second.Points.Count - 1), 
           hi2 = (double)end2   / (second.Points.Count - 1);
    // Prefer an already coincident sampled endpoint. At tangency, a small
    // positional gap alone can otherwise stop noticeably away from the contact.
    if (fraction1 == .5 && fraction2 == .5)
    {
      for (int endpointIndex1 = 0; endpointIndex1 < 2; endpointIndex1++)
        for (int endpointIndex2 = 0; endpointIndex2 < 2; endpointIndex2++)
        {
          int index1 = endpointIndex1 == 0 ? start1 : end1;
          int index2 = endpointIndex2 == 0 ? start2 : end2;
          if (first.Points[index1].Subtract(second.Points[index2]).DistanceSquared() == 0)
          {
            double endpoint1 = (double)index1 / (first.Points.Count - 1);
            double endpoint2 = (double)index2 / (second.Points.Count - 1);
            if (first.Evaluate(endpoint1).Subtract(second.Evaluate(endpoint2)).DistanceSquared() == 0)
              return (endpoint1, endpoint2);
          }
        }
    }
    double u = lo1 + (hi1 - lo1) * fraction1, v = lo2 + (hi2 - lo2) * fraction2;
    // Known fused evaluators also fill the refinement proxy's first-derivative entry.
    // Custom curves retain the previous position-first path and its early finite check.
    var p1 = first.SupportsCombinedEvaluation ? first.EvaluatePointAndDerivatives(u).Point : first.Evaluate(u);
    var p2 = second.SupportsCombinedEvaluation ? second.EvaluatePointAndDerivatives(v).Point : second.Evaluate(v);
    // Use the supplied positional tolerance directly. Contact recovery additionally
    // checks tangent alignment to improve localization near tangency.
    double toleranceSquared = tolerance * tolerance;
    for (int iteration = 0; iteration < 80; iteration++)
    {
      var residual = p2.Subtract(p1);
      double error = residual.DistanceSquared();
      if (!double.IsFinite(error)) return null;
      // One pair of tangents per parameter pair, shared by classification,
      // the ordinary correction, and either tangency recovery method.
      var evaluation = CreateCurveContactEvaluation(p1, p2, first.CalculateTangent(u), second.CalculateTangent(v));
      if (error <= toleranceSquared)
      {
        if (!evaluation.NearlyParallel) return (u, v);
        var contact = RecoverContact(first, second, u, v, lo1, hi1, lo2, hi2, tolerance, evaluation);
        if (contact.HasValue) return contact;
        // At extremely shallow angles the entire cell may satisfy the
        // distance tolerance. Require a localized contact, not that tube.
        if (error > 0 && evaluation.Valid && evaluation.TangentSine <= 1e-7) return null;
        return (u, v);
      }
      if (!TrySolveCurveParameterCorrection(evaluation.FirstTangent, evaluation.SecondTangent.Negate(),
          residual, out double du, out double dv))
        return RecoverContact(first, second, u, v, lo1, hi1, lo2, hi2, tolerance, evaluation);
      bool accepted = false;
      for (double damping = 1; damping >= 1.0 / 1024; damping *= .5)
      {
        double nextU = Math.Clamp(u + damping * du, lo1, hi1);
        double nextV = Math.Clamp(v + damping * dv, lo2, hi2);
        if (nextU == u && nextV == v) continue;
        var next1 = first.Evaluate(nextU);
        var next2 = second.Evaluate(nextV);
        double nextError = next2.Subtract(next1).DistanceSquared();
        if (!double.IsFinite(nextError) || nextError >= error) continue;
        u = nextU; 
        v = nextV; 
        p1 = next1; 
        p2 = next2;
        accepted = true;
        break;
      }
      if (!accepted)
        return RecoverContact(first, second, u, v, lo1, hi1, lo2, hi2, tolerance, evaluation);
    }
    return null;
  }

  /// <summary>
  /// Tries tangent-alignment correction, then bounded distance minimization, 
  /// to recover a verified tangential intersection.
  /// </summary>
  /// <remarks>
  /// Returns refined parameters or null if neither method verifies contact. 
  /// The caller's parameters are not modified.
  /// </remarks>
  private static (double U1, double U2)? RecoverContact(CurveBase first, CurveBase second,
      double u, double v, double lo1, double hi1, double lo2, double hi2, double tolerance,
      in CurveContactEvaluation evaluation)
  {
    if (!evaluation.NearlyParallel) return null;
    if (TryRefineCurveTangentialContact(first, second, u, v, lo1, hi1, lo2, hi2, tolerance, evaluation, out var contact)
        || TryMinimizeTangentialCurveDistance(first, second, u, v, lo1, hi1, lo2, hi2, tolerance, evaluation, out contact))
      return contact;
    return null;
  }

  /// <summary>
  /// Computes parameter corrections that reduce the linearized gap between two curves.
  /// </summary>
  /// <param name="a">First curve derivative C1'(u).</param>
  /// <param name="b">Negated second curve derivative -C2'(v).</param>
  /// <param name="rhs">Current positional gap C2(v) - C1(u).</param>
  /// <param name="Δu1">Correction deltaU to the first curve parameter.</param>
  /// <param name="Δu2">Correction deltaV to the second curve parameter.</param>
  /// <returns>
  /// True if finite corrections can be computed, 
  /// otherwise false, including for nearly parallel tangents.</returns>
  /// <remarks>
  /// Solves min ||a*deltaU + b*deltaV - rhs||^2 using a scaled two-column QR
  /// factorization, without forming a matrix inverse. With La=|a|, Lb=|b|,
  /// q1=a/La and bHat=b/Lb, write [q1,bHat]=Q*R, where Q=[q1,q2] and
  /// R=[1,r12; 0,r22]. 
  /// Solve R*y=Q^T*rhs, then deltaU=y1/La and deltaV=y2/Lb.
  /// The caller applies interval bounds and damping and verifies the actual gap.
  /// </remarks>
  private static bool TrySolveCurveParameterCorrection(Vector3D a, Vector3D b, Vector3D rhs,
      out double Δu1, out double Δu2)
  {
    Δu1 = Δu2 = 0;
    // Scale the columns: y1=|a|*deltaU, y2=|b|*deltaV. Reject unusable derivatives.
    double lengthA = a.Norm(), lengthB = b.Norm();
    if (!double.IsFinite(lengthA) || !double.IsFinite(lengthB) || lengthA <= 0 || lengthB <= 0) return false;
    var q1 = a.Multiply(1 / lengthA);
    var unitB = b.Multiply(1 / lengthB);
    // Split bHat into its component along q1 and its perpendicular remainder:
    // r12=q1 dot bHat, w=bHat-r12*q1.
    double r12 = q1.DotProduct(unitB);
    var perpendicular = unitB.Subtract(q1.Multiply(r12));
    // Reorthogonalize to remove residual projection caused by floating-point error.
    // In exact arithmetic, correction=q1 dot w would be zero.
    double correction = q1.DotProduct(perpendicular);
    perpendicular = perpendicular.Subtract(q1.Multiply(correction));
    r12 += correction;
    // r22=|w| and q2=w/r22. A small r22 indicates nearly dependent tangent columns;
    // 1e-12 is a dimensionless rank threshold, not a positional tolerance.
    double r22 = perpendicular.Norm();
    if (!double.IsFinite(r22) || r22 <= 1e-12) return false;
    // Back-substitute in R*y=Q^T*rhs: y2=(q2 dot rhs)/r22,
    // y1=(q1 dot rhs)-r12*y2. Undo column scaling to obtain deltaU and deltaV.
    double y2 = perpendicular.Multiply(1 / r22).DotProduct(rhs) / r22;
    Δu1 = (q1.DotProduct(rhs) - r12 * y2) / lengthA;
    Δu2 = y2 / lengthB;
    return double.IsFinite(Δu1) && double.IsFinite(Δu2);
  }

  private static void ValidateCurveInterval(CurveBase curve, int start, int end)
  {
    if (curve is null) throw new ArgumentNullException(nameof(curve));
    if (curve.Points.Count < 2 || start < 0 || end >= curve.Points.Count || end < start)
      throw new ArgumentOutOfRangeException(nameof(start), "A valid interval in a uniform [0,1] sample list is required.");
  }

  private readonly record struct CurveIntervalBounds(Vector3D Min, Vector3D Max)
  {
    public bool Overlaps(CurveIntervalBounds other, double tolerance) =>
        Min.X <= other.Max.X + tolerance && Max.X + tolerance >= other.Min.X &&
        Min.Y <= other.Max.Y + tolerance && Max.Y + tolerance >= other.Min.Y &&
        Min.Z <= other.Max.Z + tolerance && Max.Z + tolerance >= other.Min.Z;
  }
}