using GeoNurbs.Geometry.Vectors;
using GeoNurbs.Geometry.Curves.CurvesHelpers;
using Math = System.Math;

namespace GeoNurbs.Geometry.Curves.SplineCurves;

/// <summary>Provides rational B-spline evaluation, derivatives and knot operations shared by NURBS curves.</summary>
/// <remarks>
/// References: Piegl and Tiller, The NURBS Book, second edition, Chapters 2-5.
/// Valid data has controlCount+degree+1 nondecreasing knots and one weight per control point.
/// References describe the mathematical basis; the existing source adaptations and TODOs remain unchanged.
/// All cited page numbers are printed book pages, not PDF page numbers.
/// </remarks>
public abstract partial class NURBSCurveBase : CurveBase
{
  internal override bool CanShareDerivativeOrders => SupportsCombinedEvaluation;

  public int Degree { get; set; } = 2;
  public List<double> Weights { get; set; } = new();
  public Parameterization Parameterization { get; set; } = Parameterization.Uniform;
  public override Vector3D Evaluate(double timeStamp) => EvaluateSpline(timeStamp, 0);
  /// <summary>
  /// Returns dC/du, including its magnitude; Section 4.3, Algorithm A4.2, p. 127.
  /// </summary>
  /// <remarks>
  /// The parameter is clamped to the active knot domain. This is not a unit tangent.
  /// </remarks>
  public override Vector3D CalculateTangent(double timeStamp)
      => EvaluateSpline(Math.Clamp(timeStamp, Knots[Degree], Knots[^(Degree + 1)]), 1);
  /// <summary>
  /// Returns d2C/du2 at a parameter clamped to the active knot domain; 
  /// Section 4.3, Algorithm A4.2, p. 127.
  /// </summary>
  public override Vector3D CalculateSecondDerivative(double timeStamp)
      => EvaluateSpline(Math.Clamp(timeStamp, Knots[Degree], Knots[^(Degree + 1)]), 2);

  /// <summary>
  /// Evaluates a position or its first or second parameter derivative using only the active controls.
  /// </summary>
  /// <param name="parameter">Parameter u in the active knot domain; not clamped here.</param>
  /// <param name="order">0 for C(u), 1 for dC/du, or 2 for d2C/du2.</param>
  /// <param name="rational">True uses Weights; false uses unit weights.</param>
  /// <returns>The requested vector; an invalid evaluated homogeneous weight produces NaN components.</returns>
  /// <remarks>
  /// The NURBS Book: A3.1, p. 82, and A3.2, p. 93, evaluated in homogeneous coordinates;
  /// A4.1, p. 124, and A4.2, p. 127, project back using the rational derivative recurrence,
  /// Eq. (4.8), p. 125. This implementation computes orders 0-2, not arbitrary derivative orders.
  /// </remarks>
  protected Vector3D EvaluateSpline(double parameter, int order, bool rational = true)
  {
    int width = Degree + 1;
    int span = FindKnotSpan(parameter);
    int size = width * (order + 1);
    Span<double> basis = size <= 96 ? stackalloc double[size] : new double[size];
    SplineBasis.Evaluate(span, parameter, Knots, Degree, order, basis);
    Span<Vector4D> h = stackalloc Vector4D[3];
    h.Clear();
    for (int j = 0; j < width; j++)
    {
      int index = span - Degree + j;
      var control = ControlPoints[index].ToVector4D(rational ? Weights[index] : 1);
      for (int k = 0; k <= order; k++) h[k] += control * basis[k * width + j];
    }
    if (h[0].W == 0 || !double.IsFinite(h[0].W)) return new(double.NaN, double.NaN, double.NaN);
    var point = h[0].ToVector3D();
    if (order == 0) return point;
    var tangent = (new Vector3D(h[1].X, h[1].Y, h[1].Z) - point * h[1].W).Multiply(1 / h[0].W);
    if (order == 1) return tangent;
    return (new Vector3D(h[2].X, h[2].Y, h[2].Z) - point * h[2].W - tangent * (2 * h[1].W)).Multiply(1 / h[0].W);
  }


  /// <summary>Evaluates position and requested derivatives in one active-control traversal.</summary>
  /// <remarks>
  /// Uses the same arithmetic as EvaluateSpline: The NURBS Book, Sections 3.2-3.3 and 4.3,
  /// Algorithms A3.1, A3.2 and A4.2. Rational derivatives use Equation (4.8).
  /// Position keeps the original parameter; derivatives retain their existing knot-domain clamp.
  /// rationalPosition preserves the cubic interpolation class's weighted position and unweighted derivatives.
  /// </remarks>
  protected CurvePointEvaluation EvaluateSplinePointAndDerivatives(double parameter, CurveDerivativeOrder order,
      bool rational = true, bool rationalPosition = false)
  {
    if (order is not (CurveDerivativeOrder.First or CurveDerivativeOrder.Second))
      throw new ArgumentOutOfRangeException(nameof(order));
    double derivativeParameter = Math.Clamp(parameter, Knots[Degree], Knots[^(Degree + 1)]);
    Vector3D? originalPoint = null;
    if (BitConverter.DoubleToInt64Bits(parameter) != BitConverter.DoubleToInt64Bits(derivativeParameter))
      originalPoint = Evaluate(parameter);
    parameter = derivativeParameter;
    int derivativeOrder = (int)order;
    int width = Degree + 1;
    int span = FindKnotSpan(parameter);
    int size = width * (derivativeOrder + 1);
    Span<double> basis = size <= 96 ? stackalloc double[size] : new double[size];
    SplineBasis.Evaluate(span, parameter, Knots, Degree, derivativeOrder, basis);
    Span<Vector4D> h = stackalloc Vector4D[3];
    h.Clear();
    Vector4D weightedPosition = default;
    for (int j = 0; j < width; j++)
    {
      int index = span - Degree + j;
      var control = ControlPoints[index].ToVector4D(rational ? Weights[index] : 1);
      for (int k = 0; k <= derivativeOrder; k++) h[k] += control * basis[k * width + j];
      if (rationalPosition) weightedPosition += ControlPoints[index].ToVector4D(Weights[index]) * basis[j];
    }
    var invalid = new Vector3D(double.NaN, double.NaN, double.NaN);
    var point = h[0].W == 0 || !double.IsFinite(h[0].W) ? invalid : h[0].ToVector3D();
    var resultPoint = originalPoint ?? (rationalPosition
        ? weightedPosition.W == 0 || !double.IsFinite(weightedPosition.W) ? invalid : weightedPosition.ToVector3D()
        : point);
    if (h[0].W == 0 || !double.IsFinite(h[0].W))
      return new(resultPoint, invalid, order == CurveDerivativeOrder.Second ? invalid : Vector3D.Zero);
    var tangent = (new Vector3D(h[1].X, h[1].Y, h[1].Z) - point * h[1].W).Multiply(1 / h[0].W);
    var second = order == CurveDerivativeOrder.First ? Vector3D.Zero
        : (new Vector3D(h[2].X, h[2].Y, h[2].Z) - point * h[2].W - tangent * (2 * h[1].W)).Multiply(1 / h[0].W);
    return new(resultPoint, tangent, second);
  }

  /// <summary>
  /// Recursively computes polynomial B-spline derivative controls, without applying rational weights.
  /// </summary>
  /// <param name="derivativeDegree">Nonnegative derivative order. Zero returns the original control-point list.</param>
  /// <returns>
  /// The derivative control polygon, or an empty list for a degree-zero curve's derivatives.
  /// Above-degree orders on positive-degree curves currently clamp.
  /// </returns>
  /// <remarks>
  /// Section 3.3, Eq. (3.8), p. 97. The related Algorithm A3.3, pp. 98-99, is iterative;
  /// this implementation uses the same recurrence recursively. Rational derivatives use EvaluateSpline instead.
  /// </remarks>
  protected List<Vector3D> CalculateDerivativeControlPoints(int derivativeDegree)
  {
    if (derivativeDegree == 0) return ControlPoints;
    if (Degree == 0) return new();
    var points = new List<Vector3D>();
    int k = Math.Min(Degree, derivativeDegree);
    int n = ControlPoints.Count - 1;
    var higherDerivativePoints = CalculateDerivativeControlPoints(k - 1);
    for (int i = 0; i <= n - k; i++)
    {
      if (Knots[i + Degree + 1] == Knots[i + k])
      {
        // This control has empty support at this order.
        points.Add(Vector3D.Zero);
        continue;
      }
      double basis = (Degree - k + 1.0) / (Knots[i + Degree + 1] - Knots[i + k]);
      var delta = higherDerivativePoints[i + 1].Subtract(higherDerivativePoints[i]);
      points.Add(delta.Multiply(basis));
    }
    // TODO: Orders above Degree are clamped instead of returning zero, as in TS.
    return points;
  }

  /// <summary>
  /// Applies knot insertion to this curve and refreshes derivative/frame caches, but not Points.
  /// </summary>
  /// <param name="u">Interior knot parameter to insert; no new geometric interpolation point is supplied.</param>
  /// <param name="repititions">Requested count; callers must respect the degree and existing multiplicity limits.</param>
  /// <remarks>
  /// Adaptation of Section 5.2, Algorithm A5.1, p. 151.
  /// </remarks>
  public void InsertAPoint(double u, int repititions = 1)
  {
    var parameters = PointInsertion(u, repititions);
    ControlPoints = parameters.NewControlPoints;
    Knots = parameters.NewKnots;
    Weights = parameters.NewWeights;
    DerivativeControlPoints = CalculateDerivativeControlPoints(1);
    SecondDerivativeControlPoints = CalculateDerivativeControlPoints(2);
    BaseNormals = new();
    SetNormalsToCurve();
    // TODO: Source does not refresh Points after insertion.
  }

  /// <summary>
  /// Requests insertion up to degree multiplicity, updating this curve and its derivative/frame caches.
  /// </summary>
  /// <param name="u">Knot parameter; the retained quadratic special case perturbs it by 1e-6.</param>
  /// <returns>
  /// The insertion routine's original span index, or zero when no insertion is requested.
  /// </returns>
  /// <remarks>
  /// Based on Section 5.2, Algorithm A5.1, p. 151.
  /// </remarks>
  public int InsertAPointOnCurve(double u)
  {
    int initialMultiplicity = Knots.Count(e => e == u);
    int repititions = Degree - initialMultiplicity;
    if (repititions <= 0) return 0;
    // TODO: Source perturbs quadratic insertion parameters; retained verbatim in effect.
    if (Degree == 2 && repititions == 1) u += 1.0e-6;
    var parameters = PointInsertion(u, repititions);
    int k = parameters.K;
    ControlPoints = parameters.NewControlPoints;
    Knots = parameters.NewKnots;
    Weights = parameters.NewWeights;
    DerivativeControlPoints = CalculateDerivativeControlPoints(1);
    SecondDerivativeControlPoints = CalculateDerivativeControlPoints(2);
    BaseNormals = new();
    SetNormalsToCurve();
    return k;
  }

  /// <summary>
  /// Returns knot-inserted data without assigning it to this curve; Section 5.2, Algorithm A5.1, p. 151.
  /// </summary>
  /// <param name="u">Interior insertion parameter.</param>
  /// <param name="repititions">Number of insertions; callers must respect the multiplicity limit.</param>
  /// <returns>
  /// New controls, knots and weights, plus the original span index K.
  /// </returns>
  public (List<Vector3D> NewControlPoints, List<double> NewKnots, List<double> NewWeights, int K)
      PointInsertion(double u, int repititions = 1)
    => PointInsertion(u, repititions, ControlPoints, Degree, Knots, Weights);

  /// <summary>
  /// Performs homogeneous knot insertion on supplied data without modifying its input lists.
  /// </summary>
  /// <param name="u">Interior parameter inside the active knot domain.</param>
  /// <param name="repititions">Insertion count r; valid input requires 1 &lt;= r &lt;= degree minus existing multiplicity.</param>
  /// <param name="controlPoints">Original Euclidean control points.</param>
  /// <param name="degree">Curve degree p.</param>
  /// <param name="knots">Original nondecreasing knot vector.</param>
  /// <param name="weights">One rational weight per control point.</param>
  /// <returns>
  /// Inserted controls, knots and weights, with the source routine's original span index K.
  /// </returns>
  /// <remarks>
  /// Section 5.2, Algorithm A5.1, p. 151. Uses weighted 4D controls and projects the result to 3D.
  /// Source span lookup, array-growth emulation and unchecked cases remain as documented in the comments.
  /// </remarks>
  public static (List<Vector3D> NewControlPoints, List<double> NewKnots, List<double> NewWeights, int K)
      PointInsertion(double u, int repititions, List<Vector3D> controlPoints, int degree,
          List<double> knots, List<double> weights)
  {
    int newPointsNumber = controlPoints.Count + degree;
    var newPoints4D = Enumerable.Range(0, controlPoints.Count)
        .Select(_ => (Vector4D?)new Vector4D(0, 0, 0, 1)).ToList();
    var reservePoints = Enumerable.Range(0, degree).Select(_ => new Vector4D(0, 0, 0, 1)).ToList();
    var newKnots = Enumerable.Repeat(0.0, newPointsNumber).ToList();
    int k = GetKnotSpan(u, knots);
    int initialMultiplicity = knots.Count(e => e == u);
    if (initialMultiplicity > degree) initialMultiplicity = degree;

    for (int i = 0; i <= k; i++) SetAt(newKnots, i, knots[i], double.NaN);
    for (int i = 1; i <= repititions; i++) SetAt(newKnots, k + i, u, double.NaN);
    for (int i = k + 1; i <= newPointsNumber; i++) SetAt(newKnots, i + repititions, knots[i], double.NaN);
    for (int i = 0; i <= k - degree && i <= controlPoints.Count - 1; i++)
      SetAt(newPoints4D, i, (Vector4D?)controlPoints[i].ToVector4D(weights[i]), null);
    for (int i = k - initialMultiplicity; i <= controlPoints.Count - 1 && i >= 0; i++)
      SetAt(newPoints4D, i + repititions, (Vector4D?)controlPoints[i].ToVector4D(weights[i]), null);
    for (int i = 0; i <= degree - initialMultiplicity && i < controlPoints.Count - k + degree && i >= 0; i++)
      SetAt(reservePoints, i, controlPoints[k - degree + i].ToVector4D(weights[k - degree + i]), default);
    int l = k - degree + 1;
    for (int j = 1; j <= repititions; j++)
    {
      l = k - degree + j;
      for (int i = 0; i <= degree - j - initialMultiplicity && i < reservePoints.Count - 1; i++)
      {
        double alpha = (u - knots[l + i]) / (knots[i + k + 1] - knots[l + i]);
        reservePoints[i] = reservePoints[i + 1].Multiply(alpha).Add(reservePoints[i].Multiply(1 - alpha));
      }
      SetAt(newPoints4D, l, (Vector4D?)reservePoints[0], null);
      SetAt(newPoints4D, k + repititions - j - initialMultiplicity,
          (Vector4D?)reservePoints[degree - j - initialMultiplicity], null);
      for (int i = l + 1; i < k - initialMultiplicity; i++)
        SetAt(newPoints4D, i, (Vector4D?)reservePoints[i - l], null);
    }
    var definedPoints = newPoints4D.Where(p => p.HasValue).Select(p => p!.Value).ToList();
    return (definedPoints.Select(p => p.ToVector3D()).ToList(), newKnots,
        definedPoints.Select(p => p.W).ToList(), k);
  }

  /// <summary>
  /// Refines this curve's data without assigning the result; Section 5.3, Algorithm A5.4, pp. 164-165.
  /// </summary>
  /// <param name="additionalKnots">Values to insert; the routine sorts them and keeps only values strictly inside (0,1).</param>
  /// <returns>
  /// Refined data and the final working index K. With no retained insertions, 
  /// the lists alias the originals.
  /// </returns>
  public (List<Vector3D> NewControlPoints, List<double> NewKnots, List<double> NewWeights, int K)
      KnotRefinement(List<double> additionalKnots)
  {
    return KnotRefinement(additionalKnots, ControlPoints, Degree, Knots, Weights);
  }

  /// <summary>I
  /// nserts several knots in one backward pass using homogeneous control points.
  /// </summary>
  /// <param name="additionalKnots">Requested insertions, sorted internally and filtered to (0,1).</param>
  /// <param name="controlPoints">Original Euclidean control points; not modified.</param>
  /// <param name="degree">Curve degree p.</param>
  /// <param name="knots">Original knot vector; not modified.</param>
  /// <param name="weights">Original rational weights; not modified.</param>
  /// <returns>
  /// Refined data, or the original lists when no insertion remains. K is an implementation-specific working index.
  /// </returns>
  /// <remarks>
  /// Section 5.3, Algorithm A5.4 (RefineKnotVectCurve), pp. 164-165.
  /// The (0,1) filtering and extra K output belong to this implementation.
  /// </remarks>
  public static (List<Vector3D> NewControlPoints, List<double> NewKnots, List<double> NewWeights, int K)
      KnotRefinement(List<double> additionalKnots, List<Vector3D> controlPoints, int degree,
          List<double> knots, List<double> weights)
  {
    additionalKnots = additionalKnots.Where(k => k > 0 && k < 1).OrderBy(k => k).ToList();
    if (additionalKnots.Count == 0) return (controlPoints, knots, weights, 0);
    int r = additionalKnots.Count - 1;
    int n = controlPoints.Count - 1;
    int m = n + degree + 1;
    int a = GetKnotSpan(additionalKnots[0], knots);
    int b = GetKnotSpan(additionalKnots[r], knots) + 1;
    var newPoints4D = Enumerable.Range(0, n + r + 2).Select(_ => new Vector4D(0, 0, 0, 1)).ToList();
    var newKnots = Enumerable.Repeat(0.0, m + r + 2).ToList();
    for (int index = 0; index <= a - degree; index++)
      newPoints4D[index] = controlPoints[index].ToVector4D(weights[index]);
    for (int index = b - 1; index <= n; index++)
      newPoints4D[index + r + 1] = controlPoints[index].ToVector4D(weights[index]);
    for (int index = 0; index <= a; index++) newKnots[index] = knots[index];
    for (int index = b + degree; index <= m; index++) newKnots[index + r + 1] = knots[index];
    int i = b + degree - 1;
    int k = b + degree + r;
    for (int j = r; j >= 0; j--)
    {
      while (additionalKnots[j] <= knots[i] && i > a)
      {
        newPoints4D[k - degree - 1] = controlPoints[i - degree - 1].ToVector4D(weights[i - degree - 1]);
        newKnots[k] = knots[i];
        k--;
        i--;
      }
      newPoints4D[k - degree - 1] = newPoints4D[k - degree];
      for (int l = 1; l <= degree; l++)
      {
        int index = k - degree + l;
        double alpha = newKnots[k + l] - additionalKnots[j];
        if (alpha == 0 || double.IsNaN(alpha)) newPoints4D[index - 1] = newPoints4D[index];
        else
        {
          alpha /= newKnots[k + l] - knots[i - degree + l];
          newPoints4D[index - 1] = newPoints4D[index - 1].Multiply(alpha)
              .Add(newPoints4D[index].Multiply(1 - alpha));
        }
      }
      newKnots[k] = additionalKnots[j];
      k--;
    }
    return (newPoints4D.Select(p => p.ToVector3D()).ToList(), newKnots,
        newPoints4D.Select(p => p.W).ToList(), k);
  }

  /// <summary>
  /// Attempts knot removal and returns candidate data without assigning it to this curve.
  /// </summary>
  /// <param name="u">Existing interior knot value.</param>
  /// <param name="times">Requested removal count.</param>
  /// <returns>
  /// The retained source routine's arrays and status; known TODOs mean KnotsRemoved does not prove success.
  /// </returns>
  /// <remarks>
  /// Based on Section 5.4, Algorithm A5.8 (RemoveCurveKnot), pp. 185-186.
  /// Sparse/fractional indexing and result-preservation issues are source adaptations, not book behaviour.
  /// </remarks>
  public (List<Vector3D> NewControlPoints, List<double> NewKnots, List<double> Weights, int K, bool KnotsRemoved)
      RemoveKnot(double u, int times)
  {
    int n = ControlPoints.Count - 1;
    int m = n + Degree + 1;
    int order = Degree + 1;
    int r = GetKnotSpan(u, Knots) + 1;
    int multiplicity = Knots.Count(e => e == u);
    double firstControlPointOut = (2 * r - multiplicity - Degree) / 2.0;
    double tolerance = ComputeCurveTolerance();
    var controlPoints4D = ControlPoints.Select((p, index) => p.ToVector4D(Weights[index])).ToList();

    var newPoints4D = new Dictionary<double, Vector4D>();
    var newKnots = Enumerable.Repeat(0.0, m - 1).ToList();
    int last = r - multiplicity;
    int first = r - Degree;
    int t = 0;
    var temp = new Dictionary<int, Vector4D>();
    for (t = 0; t < times; t++)
    {
      int off = first - 1;
      temp[0] = controlPoints4D[off];
      temp[last + 1 - off] = controlPoints4D[last + 1];
      int i = first;
      int j = last;
      int ii = 1;
      int jj = last - off;
      bool remFlag = false;
      while (j - i >= t)
      {
        double alphaI = (u - Knots[i]) / (Knots[i + order + t] - Knots[i]);
        double alphaJ = (u - Knots[j - t]) / (Knots[j + order] - Knots[j - t]);
        temp[ii] = controlPoints4D[i].Subtract(temp[ii - 1].Multiply(1 - alphaI)).Multiply(1 / alphaI);
        temp[jj] = controlPoints4D[j].Subtract(temp[jj + 1].Multiply(alphaJ)).Multiply(1 / (1 - alphaJ));
        i++; ii++; j--; jj--;
      }
      if (j - i < t)
      {
        if (temp[ii - 1].Subtract(temp[jj + 1]).Norm() <= tolerance) remFlag = true;
      }
      else
      {
        double alphaI = (u - Knots[i]) / (Knots[i + order + t] - Knots[i]);
        var point = temp[ii + t + 1].Multiply(alphaI).Add(temp[ii - 1].Multiply(1 - alphaI));
        if (controlPoints4D[i].Subtract(point).Norm() <= tolerance) remFlag = true;
      }
      if (!remFlag) break;
      i = first;
      j = last;
      while (j - i > t)
      {
        newPoints4D[i] = temp[i - off];
        newPoints4D[j] = temp[j - off];
        i++;
        j--;
      }
      first--;
      last++;
    }
    if (t == 0) return MapRemovalResult(newPoints4D, newKnots, r);
    for (int k = r + 1; k <= m; k++) SetAt(newKnots, k - t, Knots[k], double.NaN);
    double outJ = firstControlPointOut;
    double outI = outJ;
    for (int k = 1; k < t; k++)
      if (k % 2 == 1) outI++;
      else outJ--;
    for (double k = outI + 1; k <= n; k++)
    {
      if (k != Math.Floor(k))
        throw new InvalidOperationException("Original knot-removal logic accesses a fractional control-point index.");
      newPoints4D[outJ] = controlPoints4D[(int)k];
      outJ++;
    }
    return MapRemovalResult(newPoints4D, newKnots, r);
  }

  /// <summary>
  /// Maps the source routine's sparse control data to lists; its success flag is currently always true.
  /// </summary>
  /// <remarks>
  /// TypeScript compatibility helper, not an algorithm from the book.
  /// </remarks>
  private static (List<Vector3D>, List<double>, List<double>, int, bool) MapRemovalResult(
      Dictionary<double, Vector4D> points, List<double> knots, int k)
  {
    var mapped = points.Where(p => p.Key >= 0 && p.Key == Math.Floor(p.Key))
        .OrderBy(p => p.Key).Select(p => p.Value).ToList();
    return (mapped.Select(p => p.ToVector3D()).ToList(), knots, mapped.Select(p => p.W).ToList(), k, true);
  }

  /// <summary>
  /// Computes the homogeneous knot-removal tolerance using minimum weight and maximum control-point norm.
  /// </summary>
  /// <returns>
  /// 10*minWeight/(1+maxControlNorm); empty or invalid input may produce a nonfinite value.
  /// </returns>
  /// <remarks>
  /// Section 5.4, Eq. (5.34), p. 185, with the desired geometric deviation d fixed to 10 here.
  /// That fixed value is an implementation choice; the book treats d as the desired error bound.
  /// </remarks>
  public double ComputeCurveTolerance()
  {
    // TODO: Empty collections differ from JS Math.min/max, which return infinities.
    double minWeight = Weights.Count == 0 ? double.PositiveInfinity : Weights.Min();
    double maxDistance = ControlPoints.Count == 0 ? double.NegativeInfinity : ControlPoints.Max(p => p.Norm());
    return 10 * minWeight / (1 + maxDistance);
  }

  /// <summary>
  /// Returns the index of the last knot strictly below u using the retained linear search.
  /// </summary>
  /// <remarks>
  /// At an exact knot this selects the left side and may return -1 at the start.
  /// This is not Algorithm A2.1; use FindSpan for the book's evaluation-span convention.
  /// </remarks>
  public static int GetKnotSpan(double u, IReadOnlyList<double> knots)
  {
    int a = 0;
    while (a < knots.Count && knots[a] < u) a++;
    // TODO: Returns -1 at the first knot; unlike FindSpan, this finds the left span.
    return a - 1;
  }

  /// <summary>
  /// Finds this curve's evaluation span; The NURBS Book, Section 2.5, Algorithm A2.1, p. 68.
  /// </summary>
  public int FindKnotSpan(double u) => FindSpan(u, Knots, Degree);

  /// <summary>
  /// Finds the right-hand interior span, with the upper endpoint assigned to the final span.
  /// </summary>
  /// <remarks>
  /// Section 2.5, Algorithm A2.1, p. 68; delegates to the shared SplineBasis adaptation.
  /// </remarks>
  public static int FindSpan(double u, IReadOnlyList<double> knots, int degree)
      => SplineBasis.FindSpan(u, knots, degree);

  /// <summary>
  /// Returns this curve's degree+1 local basis values; i is the span index, not a basis index.
  /// </summary>
  /// <remarks>
  /// Section 2.5, Algorithm A2.2 (BasisFuns), p. 70.
  /// </remarks>
  public double[] ComputeBasisFunction(int i, double u)
      => BasisFunction(i, u, Knots, Degree);

  /// <summary>
  /// Returns N[i-degree,degree](u) through N[i,degree](u) for the supplied knot span i.
  /// </summary>
  /// <remarks>
  /// Section 2.5, Algorithm A2.2 (BasisFuns), p. 70.
  /// </remarks>
  public static double[] BasisFunction(int i, double u, IReadOnlyList<double> knots, int degree)
  {
    var basis = new double[degree + 1];
    SplineBasis.Evaluate(i, u, knots, degree, 0, basis);
    return basis;
  }

  /// <summary>
  /// Returns local basis values in row zero and parameter derivatives in subsequent rows.
  /// </summary>
  /// <param name="i">Knot span index from FindSpan.</param>
  /// <param name="u">Evaluation parameter in that span.</param>
  /// <param name="derivativeDegree">Highest requested derivative order, at least zero.</param>
  /// <returns>
  /// max(Degree,derivativeDegree)+1 rows, each with Degree+1 entries; unrequested or above-degree rows are zero.
  /// </returns>
  /// <remarks>
  /// Section 2.5, Algorithm A2.3 (DersBasisFuns), pp. 72-73. Column j belongs to N[i-Degree+j,Degree].
  /// The extra zero rows preserve this class's existing output shape.
  /// </remarks>
  public double[][] ComputeDerivativesBasisFunction(int i, double u, int derivativeDegree)
  {
    if (derivativeDegree < 0) throw new ArgumentOutOfRangeException(nameof(derivativeDegree));
    int width = Degree + 1, rows = Math.Max(Degree, derivativeDegree) + 1;
    var buffer = new double[rows * width];
    SplineBasis.Evaluate(i, u, Knots, Degree, derivativeDegree, buffer);
    var derivatives = new double[rows][];
    for (int k = 0; k < rows; k++)
      derivatives[k] = buffer.AsSpan(k * width, width).ToArray();
    return derivatives;
  }

  /// <summary>
  /// Emulates TypeScript array growth by filling missing entries before indexed assignment.
  /// </summary>
  /// <remarks>
  /// Compatibility helper, not a spline algorithm from the book.
  /// </remarks>
  private static void SetAt<T>(List<T> values, int index, T value, T hole)
  {
    while (values.Count <= index) values.Add(hole);
    values[index] = value;
  }
}