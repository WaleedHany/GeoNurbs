using GeoNurbs.Geometry.Vectors;
using GeoNurbs.Geometry.Curves.SplineCurves;
namespace GeoNurbs.Geometry.Curves;

public abstract partial class CurveBase
{
  private static bool CurveTangentsNearlyParallel(Vector3D first, Vector3D second)
  {
    double a = first.Norm(), b = second.Norm();
    return a > 0 && b > 0 && double.IsFinite(a) && double.IsFinite(b)
        && first.Multiply(1 / a).CrossProduct(second.Multiply(1 / b)).Norm() < .02;
  }

  /// <summary>
  /// Store the evaluated geometry of two curves at one parameter pair(u, v).
  /// </summary>
  private readonly record struct CurveContactEvaluation(Vector3D FirstPoint, Vector3D SecondPoint,
      Vector3D FirstTangent, Vector3D SecondTangent, double FirstSpeed, double SecondSpeed,
      Vector3D FirstUnitTangent, Vector3D SecondUnitTangent, Vector3D Gap, Vector3D Angular,
      double TangentSine, bool Valid)
  {
    public bool NearlyParallel => Valid && TangentSine < .02;
  }

  private static CurveContactEvaluation CreateCurveContactEvaluation(Vector3D point1, Vector3D point2,
      Vector3D tangent1, Vector3D tangent2)
  {
    double speed1 = tangent1.Norm(), speed2 = tangent2.Norm();
    bool usable = speed1 > 0 && speed2 > 0 && double.IsFinite(speed1) && double.IsFinite(speed2);
    var unit1 = usable ? tangent1.Multiply(1 / speed1) : Vector3D.Zero;
    var unit2 = usable ? tangent2.Multiply(1 / speed2) : Vector3D.Zero;
    var gap = point1.Subtract(point2);
    var angular = unit1.CrossProduct(unit2);
    return new(point1, point2, tangent1, tangent2, speed1, speed2, unit1, unit2, gap, angular, angular.Norm(),
        usable && double.IsFinite(gap.DistanceSquared()) && double.IsFinite(angular.DistanceSquared()));
  }

  private static CurveContactEvaluation EvaluateCurveContact(CurveBase first, CurveBase second, double u, double v)
  {
    var firstSample = first.EvaluatePointAndDerivatives(u);
    var secondSample = second.EvaluatePointAndDerivatives(v);
    return CreateCurveContactEvaluation(firstSample.Point, secondSample.Point, firstSample.Tangent, secondSample.Tangent);
  }

  /// <summary>Refines a tangential contact by reducing both positional gap and tangent misalignment.</summary>
  /// <remarks>
  /// This implementation-specific least-squares corrector uses residuals
  /// C1(u)-C2(v) and lengthScale*(T1(u) cross T2(v)), where T denotes a unit tangent.
  /// Unit-tangent derivatives follow by differentiating C'/|C'|:
  /// T' = (C'' - T*(T dot C''))/|C'|. Oppositely oriented tangents are supported.
  /// The returned point must pass an independent positional AND angular check.
  /// A close minimum or parallel tangents alone do not establish an intersection.
  /// Bounding/subdivision followed by minimization is discussed in Shape Interrogation,
  /// Patrikalakis, Maekawa and Cho, section 5.6.2; this augmented corrector is not
  /// a literal algorithm from that section. It is not an overlap classifier.
  /// https://web.mit.edu/hyperbook/Patrikalakis-Maekawa-Cho/node82.html
  /// </remarks>
  private static bool TryRefineCurveTangentialContact(CurveBase first, CurveBase second,
      double u, double v, double lo1, double hi1, double lo2, double hi2,
      double tolerance, in CurveContactEvaluation initial, out (double U1, double U2) contact)
  {
    contact = default;
    // RecoverContact has already classified the initial tangents.
    double lengthScale = Math.Max(1e-12, Math.Min(
        initial.FirstSpeed * (hi1 - lo1), initial.SecondSpeed * (hi2 - lo2)));
    var evaluation = initial;
    for (int iteration = 0; iteration < 30; iteration++)
    {
      if (!evaluation.Valid) return false;
      var gap = evaluation.Gap; var angular = evaluation.Angular;
      var a = evaluation.FirstTangent; var b = evaluation.SecondTangent;
      double speed1 = evaluation.FirstSpeed, speed2 = evaluation.SecondSpeed;
      var t1 = evaluation.FirstUnitTangent; var t2 = evaluation.SecondUnitTangent;
      var dd1 = first.CalculateSecondDerivative(u); var dd2 = second.CalculateSecondDerivative(v);
      var dt1 = dd1.Subtract(t1.Multiply(t1.DotProduct(dd1))).Multiply(1 / speed1);
      var dt2 = dd2.Subtract(t2.Multiply(t2.DotProduct(dd2))).Multiply(1 / speed2);
      // Scale columns to parameter-interval fractions before solving the 6x2 system.
      var j1 = a.Multiply(hi1 - lo1); var j2 = b.Multiply(-(hi2 - lo2));
      var k1 = dt1.CrossProduct(t2).Multiply(lengthScale * (hi1 - lo1));
      var k2 = t1.CrossProduct(dt2).Multiply(lengthScale * (hi2 - lo2));
      var weightedAngular = angular.Multiply(lengthScale);
      double h11 = j1.DotProduct(j1) + k1.DotProduct(k1);
      double h12 = j1.DotProduct(j2) + k1.DotProduct(k2);
      double h22 = j2.DotProduct(j2) + k2.DotProduct(k2);
      double rhs1 = -j1.DotProduct(gap) - k1.DotProduct(weightedAngular);
      double rhs2 = -j2.DotProduct(gap) - k2.DotProduct(weightedAngular);
      double determinant = h11 * h22 - h12 * h12;
      if (!double.IsFinite(determinant) || determinant <= 1e-14 * h11 * h22) return false;
      if (gap.Norm() <= tolerance && evaluation.TangentSine <= 1e-12) { contact = (u, v); return true; }
      double du = (h22 * rhs1 - h12 * rhs2) / determinant * (hi1 - lo1);
      double dv = (h11 * rhs2 - h12 * rhs1) / determinant * (hi2 - lo2);
      double previous = gap.DistanceSquared() + weightedAngular.DistanceSquared();
      bool improved = false;
      for (double damping = 1; damping >= 1.0 / 1024; damping *= .5)
      {
        double nextU = Math.Clamp(u + damping * du, lo1, hi1);
        double nextV = Math.Clamp(v + damping * dv, lo2, hi2);
        var next = EvaluateCurveContact(first, second, nextU, nextV);
        if (!next.Valid) continue;
        if (next.Gap.DistanceSquared() + lengthScale * lengthScale * next.Angular.DistanceSquared() >= previous) continue;
        // Carry accepted positions and tangents into the next correction iteration.
        u = nextU; v = nextV; evaluation = next; improved = true; break;
      }
      if (!improved) return false;
    }
    return false;
  }

  /// <summary>
  /// Locates a flat tangential distance minimum when the derivative corrector loses rank.
  /// </summary>
  /// <remarks>
  /// Uses bounded golden section minimization in the first parameter with a local,
  /// bounded closest-point projection onto the second curve. This local search is
  /// not a proof that an interval contains only one minimum; multiple starting
  /// estimates and interval subdivision are still required. A verified positional
  /// gap and nearly parallel tangents are required before returning a contact.
  /// </remarks>
  private static bool TryMinimizeTangentialCurveDistance(CurveBase first, CurveBase second,
      double u, double v, double lo1, double hi1, double lo2, double hi2, double tolerance,
      in CurveContactEvaluation initial, out (double U1, double U2) contact)
  {
    contact = default;
    var a = initial.FirstTangent;
    var b = initial.SecondTangent;
    double speed2 = initial.SecondSpeed;
    if (!initial.Valid || initial.TangentSine > 1e-7) return false;
    const double ratio = .6180339887498948482;
    double left = lo1, 
           right = hi1;
    double x1 = right - ratio * (right - left), 
           x2 = left + ratio * (right - left);
    var f1 = EvaluateTangentialCurveDistance(first, second, x1, u, v, a, b, speed2, lo2, hi2); 
    var f2 = EvaluateTangentialCurveDistance(first, second, x2, u, v, a, b, speed2, lo2, hi2);
    for (int iteration = 0; iteration < 80 && right - left > 1e-14; iteration++)
    {
      if (f1.Error <= f2.Error)
      {
        right = x2; x2 = x1; f2 = f1;
        x1 = right - ratio * (right - left); 
        f1 = EvaluateTangentialCurveDistance(first, second, x1, u, v, a, b, speed2, lo2, hi2);
      }
      else
      {
        left = x1; x1 = x2; f1 = f2;
        x2 = left + ratio * (right - left); f2 = EvaluateTangentialCurveDistance(first, second, x2, u, v, a, b, speed2, lo2, hi2);
      }
    }
    double bestU = f1.Error <= f2.Error ? x1 : x2;
    var best = f1.Error <= f2.Error ? f1 : f2;
    if (best.Error > tolerance * tolerance) return false;
    // A constrained minimum at a cell edge need not be a root. Otherwise an
    // almost parallel near miss could produce one apparent contact per cell.
    double edgeMargin = Math.Max(1e-14, (hi1 - lo1) * 1e-9);
    if (bestU <= lo1 + edgeMargin || bestU >= hi1 - edgeMargin) return false;
    if (!CurveTangentsNearlyParallel(first.CalculateTangent(bestU), second.CalculateTangent(best.V))) return false;
    contact = (bestU, best.V);
    return true;
  }

  /// <summary>
  /// Evaluates distance to the second curve using bounded closest-point correction.
  /// </summary>
  private static (double Error, double V) EvaluateTangentialCurveDistance(CurveBase first, CurveBase second,
    double parameter, double u, double v, Vector3D a, Vector3D b, double speed2, double lo2, double hi2)
  {
    var point = first.Evaluate(parameter);
    double t = Math.Clamp(v + (parameter - u) * a.DotProduct(b) / (speed2 * speed2), lo2, hi2);
    var curvePoint = second.Evaluate(t);
    double error = curvePoint.Subtract(point).DistanceSquared();
    for (int iteration = 0; iteration < 20; iteration++)
    {
      var difference = curvePoint.Subtract(point);
      var derivatives = second.EvaluatePointAndDerivatives(t, CurveDerivativeOrder.Second);
      var derivative = derivatives.Tangent;
      double gradient = difference.DotProduct(derivative);
      double hessian = derivative.DotProduct(derivative) + difference.DotProduct(derivatives.SecondDerivative);
      if (!double.IsFinite(hessian) || hessian <= 0 || gradient == 0) break;
      bool improved = false;
      for (double damping = 1; damping >= 1.0 / 128; damping *= .5)
      {
        double next = Math.Clamp(t - damping * gradient / hessian, lo2, hi2);
        var nextPoint = second.Evaluate(next);
        double nextError = nextPoint.Subtract(point).DistanceSquared();
        if (!double.IsFinite(nextError) || nextError >= error) continue;
        t = next; error = nextError; curvePoint = nextPoint; improved = true; break;
      }
      if (!improved) break;
    }
    return (double.IsFinite(error) ? error : double.PositiveInfinity, t);
  }

  /// <summary>
  /// Shares the existing restricted-control interval bounds with surface/curve searches in this assembly.
  /// </summary>
  /// <remarks>
  /// Positive-weight NURBS use control bounds; other curves retain the documented estimated bounds.
  /// </remarks>
  internal static (Vector3D Min, Vector3D Max) GetCurveIntervalBoundsForIntersection(
      CurveBase curve, double lowerParameter, double upperParameter, double boundsPadding)
  {
    var bounds = GetCurveIntersectionBounds(curve, lowerParameter, upperParameter, boundsPadding);
    return (bounds.Min, bounds.Max);
  }

  /// <summary>
  /// Bounds a parameter interval without altering the input curve.
  /// </summary>
  /// <remarks>
  /// For clamped, positive-weight NURBS, inserts the two interval boundaries in a
  /// private homogeneous control net, then bounds the controls with support inside
  /// that interval. Knot insertion and the rational convex-hull property follow
  /// The NURBS Book, second edition, sections 5.2 (Algorithm A5.1) and 4.2.
  /// boundsPadding is the caller's intersection tolerance, in model units.
  /// Other CurveBase implementations use five evaluations and curvature padding;
  /// those estimated boxes are not certified for arbitrary procedural curves.
  /// </remarks>
  private static CurveIntervalBounds GetCurveIntersectionBounds(CurveBase curve, double lo, double hi, double boundsPadding)
  {
    if (TryGetRestrictedCurveControlBounds(curve, lo, hi, out var bounds, boundsPadding)) return bounds;
    var point = curve.Evaluate(lo);
    var min = point; var max = point;
    double curvatureBound = 0;
    for (int k = 0; k <= 4; k++)
    {
      double t = lo + (hi - lo) * k / 4;
      point = curve.Evaluate(t);
      min = new(Math.Min(min.X, point.X), Math.Min(min.Y, point.Y), Math.Min(min.Z, point.Z));
      max = new(Math.Max(max.X, point.X), Math.Max(max.Y, point.Y), Math.Max(max.Z, point.Z));
      curvatureBound = Math.Max(curvatureBound, curve.CalculateSecondDerivative(t).Norm());
    }
    // Twice the observed second-derivative maximum is a heuristic, not a proof.
    double padding = curvatureBound * (hi - lo) * (hi - lo) / 64;
    if (!double.IsFinite(padding)) padding = double.PositiveInfinity;
    var pad = new Vector3D(padding, padding, padding);
    return new(min.Subtract(pad), max.Add(pad));
  }

  /// <summary>Only a certified whole-curve box may exclude a surface span before extraction.</summary>
  internal static bool TryGetCurveControlHull(CurveBase curve, double padding, out Vector3D min, out Vector3D max)
  {
    bool valid = TryGetRestrictedCurveControlBounds(curve, 0, 1, out var bounds, padding);
    (min, max) = (bounds.Min, bounds.Max);
    return valid;
  }

  private static bool TryGetRestrictedCurveControlBounds(CurveBase curve, double lo, double hi,
      out CurveIntervalBounds bounds, double boundsPadding)
  {
    bounds = default;
    if (curve is not NURBSCurveBase spline) return false;
    int degree = spline.Degree, count = spline.ControlPoints.Count;
    if (degree < 1 || count <= degree || spline.Knots.Count != count + degree + 1
        || spline.Weights.Count != count || spline.Weights.Any(w => !double.IsFinite(w) || w <= 0)
        || spline.Knots.Any(k => !double.IsFinite(k)) || spline.Knots[degree] != 0 || spline.Knots[count] != 1)
      return false;
    for (int k = 1; k < spline.Knots.Count; k++) if (spline.Knots[k] < spline.Knots[k - 1]) return false;
    if (spline.Knots.Where(k => k > 0 && k < 1).GroupBy(k => k).Any(group => group.Count() > degree))
      return false; // Discontinuous curves need one-sided interval handling.
    for (int k = 0; k <= degree; k++)
      if (spline.Knots[k] != 0 || spline.Knots[^(k + 1)] != 1) return false;
    var knots = spline.Knots.ToList();
    var controls = spline.ControlPoints.Select((p, k) => p.ToVector4D(spline.Weights[k])).ToList();
    InsertBoundary(lo); InsertBoundary(hi);
    Vector3D min = new(double.PositiveInfinity, double.PositiveInfinity, double.PositiveInfinity);
    Vector3D max = new(double.NegativeInfinity, double.NegativeInfinity, double.NegativeInfinity);
    for (int k = 0; k < controls.Count; k++)
    {
      if (knots[k] >= hi || knots[k + degree + 1] <= lo) continue;
      var p = controls[k].ToVector3D();
      if (!double.IsFinite(p.DistanceSquared())) return false;
      min = new(Math.Min(min.X, p.X), Math.Min(min.Y, p.Y), Math.Min(min.Z, p.Z));
      max = new(Math.Max(max.X, p.X), Math.Max(max.Y, p.Y), Math.Max(max.Z, p.Z));
    }
    if (!double.IsFinite(min.DistanceSquared()) || !double.IsFinite(max.DistanceSquared())) return false;
    // Explicit model-unit padding supplied by the intersection caller, rather
    // than a hidden multiple of machine precision and distance from the origin.
    var pad = new Vector3D(boundsPadding, boundsPadding, boundsPadding);
    bounds = new(min.Subtract(pad), max.Add(pad));
    return true;

    void InsertBoundary(double value)
    {
      if (value <= 0 || value >= 1) return;
      int multiplicity = knots.Count(k => k == value);
      while (multiplicity < degree)
      {
        int n = controls.Count - 1, span = degree;
        while (span < n && knots[span + 1] <= value) span++;
        var next = new Vector4D[controls.Count + 1];
        for (int k = 0; k <= span - degree; k++) next[k] = controls[k];
        for (int k = span - multiplicity; k <= n; k++) next[k + 1] = controls[k];
        for (int k = span - degree + 1; k <= span - multiplicity; k++)
        {
          double alpha = (value - knots[k]) / (knots[k + degree] - knots[k]);
          next[k] = controls[k - 1].Multiply(1 - alpha).Add(controls[k].Multiply(alpha));
        }
        controls = next.ToList(); knots.Insert(span + 1, value); multiplicity++;
      }
    }
  }
}