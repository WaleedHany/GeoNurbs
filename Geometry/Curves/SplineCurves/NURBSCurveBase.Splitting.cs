using GeoNurbs.Geometry.Vectors;
namespace GeoNurbs.Geometry.Curves.SplineCurves;

public abstract partial class NURBSCurveBase
{
  /// <summary>Splits a clamped [0,1] NURBS curve without changing it or sharing its mutable lists.</summary>
  /// <param name="curve">Source curve; control points, knots, weights and cached samples remain unchanged.</param>
  /// <param name="u">Split parameter in [0,1].</param>
  /// <param name="calculateDerivatives">Whether to initialize derivative/frame caches of the new curves.</param>
  /// <returns>Independent left and right curves, each parameterized over [0,1]. Endpoint splits include a constant point curve.</returns>
  /// <remarks>
  /// Inserts the split knot in a private homogeneous control net until its multiplicity
  /// equals the degree, then separates the two nets at their shared control point.
  /// Existing degree+1 multiplicity represents a discontinuity and needs no shared control.
  /// Left(s)=source(u*s), right(s)=source(u+(1-u)*s). No parameter perturbation is used.
  /// Reference: Piegl and Tiller, The NURBS Book, second edition, section 5.2,
  /// Algorithm A5.1 (knot insertion); knot insertion preserves the curve geometry.
  /// </remarks>
  public static (NURBSCurveBase FirstCurve, NURBSCurveBase SecondCurve) SplitCurve(
      NURBSCurveBase curve, double u, bool calculateDerivatives = true)
      => SplitCurveWithoutChangingSource(curve, u, calculateDerivatives, initializeSampleCaches: true);

  /// <summary>
  /// Performs the same exact split while optionally omitting sample generation on temporary halves.
  /// </summary>
  private static (NURBSCurveBase FirstCurve, NURBSCurveBase SecondCurve) SplitCurveWithoutChangingSource(
      NURBSCurveBase curve, double u, bool calculateDerivatives, bool initializeSampleCaches)
  {
    ValidateCurveForExactSplitting(curve);
    if (!double.IsFinite(u) || u < 0 || u > 1) throw new ArgumentOutOfRangeException(nameof(u));
    int degree = curve.Degree;
    if (u == 0) return (CreateConstantSplitCurve(curve.Evaluate(0), degree, calculateDerivatives, initializeSampleCaches), CloneCurveForSplitting(curve, calculateDerivatives, initializeSampleCaches));
    if (u == 1) return (CloneCurveForSplitting(curve, calculateDerivatives, initializeSampleCaches), CreateConstantSplitCurve(curve.Evaluate(1), degree, calculateDerivatives, initializeSampleCaches));
    var knots = curve.Knots.ToList();
    var effectiveWeights = curve is GeneralBspLineInterpolationCurve
        ? curve.ControlPoints.Select(_ => 1.0).ToList() : curve.Weights;
    var controls = curve.ControlPoints.Select((point, index) => point.ToVector4D(effectiveWeights[index])).ToList();
    int multiplicity = knots.Count(knot => knot == u);
    while (multiplicity < degree)
    {
      InsertSplitKnotOnce(controls, knots, degree, u, multiplicity);
      multiplicity++;
    }
    int lastSplitKnot = knots.FindLastIndex(knot => knot == u);
    int sharedControl = lastSplitKnot - degree;
    bool discontinuous = multiplicity == degree + 1;
    var leftControls = controls.Take(sharedControl + (discontinuous ? 0 : 1)).ToList();
    var rightControls = controls.Skip(sharedControl).ToList();
    var leftKnots = knots.Take(lastSplitKnot + 1).ToList();
    if (!discontinuous) leftKnots.Add(u);
    var rightKnots = Enumerable.Repeat(u, degree + 1).Concat(knots.Skip(lastSplitKnot + 1)).ToList();
    leftKnots = leftKnots.Select(knot => knot / u).ToList();
    rightKnots = rightKnots.Select(knot => (knot - u) / (1 - u)).ToList();
    return (CreateCurveFromSplitData(leftControls, leftKnots, degree, curve.Parameterization, calculateDerivatives, initializeSampleCaches),
        CreateCurveFromSplitData(rightControls, rightKnots, degree, curve.Parameterization, calculateDerivatives, initializeSampleCaches));
  }

  /// <summary>
  /// Extracts source([start,end]) as an independent curve: result(s)=source(start+(end-start)*s).
  /// </summary>
  /// <remarks>
  /// Uses the nonmutating split twice, remapping the second split to the retained right-hand curve. 
  /// Temporary halves skip sampling; only the retained curve initializes its caches.
  /// </remarks>
  public static NURBSCurveBase ExtractSubcurveWithoutModifyingOriginal(NURBSCurveBase curve, double start, double end,
      bool calculateDerivatives = false)
  {
    ValidateCurveForExactSplitting(curve);
    if (!double.IsFinite(start) || !double.IsFinite(end) || start < 0 || end > 1 || start >= end)
      throw new ArgumentOutOfRangeException(nameof(start));
    if (start == 0 && end == 1) return CloneCurveForSplitting(curve, calculateDerivatives);
    var retained = start == 0 ? CloneCurveForSplitting(curve, false, false)
        : SplitCurveWithoutChangingSource(curve, start, false, false).SecondCurve;
    if (end < 1)
    {
      double splitInRetainedDomain = (end - start) / (1 - start);
      retained = SplitCurveWithoutChangingSource(retained, splitInRetainedDomain, false, false).FirstCurve;
    }
    if (calculateDerivatives)
    {
      retained.DerivativeControlPoints = retained.CalculateDerivativeControlPoints(1);
      retained.SecondDerivativeControlPoints = retained.CalculateDerivativeControlPoints(2);
      retained.SetNormalsToCurve();
    }
    retained.EvaluatePoints();
    return retained;
  }

  /// <summary>
  /// Creates a NURBS copy with independent mutable data; nonrational interpolation curves use unit weights.
  /// </summary>
  internal static NURBSCurveBase CloneCurveForSplitting(NURBSCurveBase curve, bool calculateDerivatives = false, bool initializeSampleCache = true)
  {
    var weights = curve is GeneralBspLineInterpolationCurve ? curve.ControlPoints.Select(_ => 1.0).ToList() : curve.Weights.ToList();
    return new NURBSCurve(curve.ControlPoints.ToList(), curve.Degree, weights, curve.Knots.ToList(), calculateDerivatives, initializeSampleCache)
    { Parameterization = curve.Parameterization };
  }

  /// <summary>
  /// Attempts an independent exact-splitting copy; 
  /// unsupported knot domains retain point results in overlap post-processing.
  /// </summary>
  internal static bool TryCloneCurveForExactSplitting(NURBSCurveBase curve, out NURBSCurveBase? clone)
  {
    clone = null;
    try
    {
      ValidateCurveForExactSplitting(curve);
      clone = CloneCurveForSplitting(curve, false, false); return true;
    }
    catch (ArgumentException) { return false; }
  }

  /// <summary>
  /// Performs one exact homogeneous knot insertion on private lists (The NURBS Book, A5.1).
  /// </summary>
  private static void InsertSplitKnotOnce(List<Vector4D> controls, List<double> knots, int degree, double parameter, int multiplicity)
  {
    int lastControl = controls.Count - 1, span = degree;
    while (span < lastControl && knots[span + 1] <= parameter) span++;
    var inserted = new Vector4D[controls.Count + 1];
    for (int index = 0; index <= span - degree; index++) inserted[index] = controls[index];
    for (int index = span - multiplicity; index <= lastControl; index++) inserted[index + 1] = controls[index];
    for (int index = span - degree + 1; index <= span - multiplicity; index++)
    {
      double fraction = (parameter - knots[index]) / (knots[index + degree] - knots[index]);
      inserted[index] = controls[index - 1].Multiply(1 - fraction).Add(controls[index].Multiply(fraction));
    }
    controls.Clear(); controls.AddRange(inserted); knots.Insert(span + 1, parameter);
  }

  /// <summary>
  /// Builds an independent rational curve from homogeneous controls and normalized knots.
  /// </summary>
  private static NURBSCurveBase CreateCurveFromSplitData(List<Vector4D> controls, List<double> knots, int degree,
      GeoNurbs.Geometry.Curves.CurvesHelpers.Parameterization parameterization, bool calculateDerivatives, bool initializeSampleCache)
      => new NURBSCurve(controls.Select(control => control.ToVector3D()).ToList(), degree,
          controls.Select(control => control.W).ToList(), knots, calculateDerivatives, initializeSampleCache)
      { Parameterization = parameterization };

  /// <summary>
  /// Represents an endpoint-only split with repeated identical controls and a valid clamped knot vector.
  /// </summary>
  private static NURBSCurveBase CreateConstantSplitCurve(Vector3D point, int degree, bool calculateDerivatives, bool initializeSampleCache)
      => new NURBSCurve(Enumerable.Repeat(point, degree + 1).ToList(), degree,
          Enumerable.Repeat(1.0, degree + 1).ToList(),
          Enumerable.Repeat(0.0, degree + 1).Concat(Enumerable.Repeat(1.0, degree + 1)).ToList(), calculateDerivatives, initializeSampleCache);

  /// <summary>
  /// Rejects invalid or unsupported knot/weight data before exact normalized splitting.
  /// </summary>
  private static void ValidateCurveForExactSplitting(NURBSCurveBase curve)
  {
    if (curve is null) throw new ArgumentNullException(nameof(curve));
    int degree = curve.Degree, count = curve.ControlPoints.Count;
    if (degree < 1 || count <= degree || curve.Knots.Count != count + degree + 1 || curve.Weights.Count != count
        || curve.Weights.Any(weight => !double.IsFinite(weight) || weight <= 0)
        || curve.ControlPoints.Any(point => !double.IsFinite(point.X) || !double.IsFinite(point.Y) || !double.IsFinite(point.Z))
        || curve.Knots.Any(knot => !double.IsFinite(knot))
        || curve.Knots.Take(degree + 1).Any(knot => knot != 0) || curve.Knots.TakeLast(degree + 1).Any(knot => knot != 1)
        || curve.Knots.Zip(curve.Knots.Skip(1)).Any(pair => pair.First > pair.Second)
        || curve.Knots.GroupBy(knot => knot).Any(group => group.Count() > degree + 1))
      throw new ArgumentException("Exact extraction requires finite, positive-weight clamped [0,1] NURBS data.", nameof(curve));
  }
}