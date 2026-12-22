using GeoNurbs.Geometry.Vectors;
using GeoNurbs.Geometry.Curves.CurvesHelpers;
using Matrix = GeoNurbs.Geometry.Mathematics.Matrix;
using Math = System.Math;

namespace GeoNurbs.Geometry.Curves.SplineCurves;

public enum InterpolationDerivativeDefinition
{
  NotDefined = 0,
  AtEnds = 1,
  AtAllPoints = 2,
  AtSelectedPoints = 3
}

/// <summary>
/// Builds a nonrational B-spline through given positions, optionally constrained by first derivatives.
/// </summary>
/// <remarks>
/// Reference: Piegl and Tiller, The NURBS Book, second edition, Sections 9.2.1 (positions),
/// 9.2.2 (endpoint derivatives) and 9.2.4 (derivatives at every point).
/// Derivatives mean dC/du for normalized u in [0,1], including their magnitudes.
/// The estimated-derivative second solve, numerical checks and fallback are implementation choices.
/// Higher-degree derivative knots extend the book's averaging rule; they are not a separate book algorithm.
/// </remarks>
public class GeneralBspLineInterpolationCurve : NURBSCurveBase
{
  internal override bool SupportsCombinedEvaluation => GetType() == typeof(GeneralBspLineInterpolationCurve);

  /// <summary>Shares spline basis and control-point work while retaining the original position and derivative domain rules.</summary>
  public override CurvePointEvaluation EvaluatePointAndDerivatives(double timeStamp,
      CurveDerivativeOrder order = CurveDerivativeOrder.First)
      => SupportsCombinedEvaluation ? EvaluateSplinePointAndDerivatives(timeStamp, order, rational: false)
          : base.EvaluatePointAndDerivatives(timeStamp, order);

  private readonly List<Vector3D> givenPoints;
  public InterpolationDerivativeDefinition InterpolationDerivativeDefinition { get; set; }
      = InterpolationDerivativeDefinition.NotDefined;
  public List<Vector3D> DefinedDerivatives { get; set; } = new();
  /// <summary>For selected constraints, maps each point to DefinedDerivatives. -1 means free.</summary>
  public IReadOnlyList<int>? DerivativeIndexByPoint { get; }
  public List<double> PointsKnots { get; set; } = new();
  public double Domain { get; set; }

  private GeneralBspLineInterpolationCurve(List<Vector3D> givenPoints, int degree,
      Parameterization parameterization, InterpolationDerivativeDefinition interpolationDerivativeDefinition,
      List<Vector3D>? derivatives = null, bool positionsOnly = false, int[]? derivativeIndexByPoint = null)
  {
    if (givenPoints is null) throw new ArgumentNullException(nameof(givenPoints));
    if (givenPoints.Count < 2 || givenPoints.Any(point => !Finite(point)))
      throw new ArgumentException("Interpolation needs at least two finite positions.", nameof(givenPoints));
    if (!Enum.IsDefined(typeof(Parameterization), parameterization)) throw new ArgumentOutOfRangeException(nameof(parameterization));
    DerivativeIndexByPoint = derivativeIndexByPoint;
    long constraintCount = (long)givenPoints.Count + (derivatives?.Count ?? 0);
    if (degree < (positionsOnly ? 1 : 2) || degree >= constraintCount)
      throw new ArgumentOutOfRangeException(nameof(degree),
          "Degree must be below the number of position/derivative constraints; derivative interpolation requires degree 2 or higher.");
    if (interpolationDerivativeDefinition == InterpolationDerivativeDefinition.AtAllPoints &&
        (derivatives is null || derivatives.Count != givenPoints.Count))
      throw new ArgumentException("Supply exactly one derivative per given point.", nameof(derivatives));
    if (derivatives is not null && derivatives.Any(derivative => !Finite(derivative)))
      throw new ArgumentException("Derivatives must be finite. A zero vector is a specified zero derivative.", nameof(derivatives));
    this.givenPoints = givenPoints;
    Parameterization = parameterization;
    Degree = degree;
    InterpolationDerivativeDefinition = interpolationDerivativeDefinition;
    DefinedDerivatives = derivatives ?? new List<Vector3D>();
    Domain = 1;
    if (positionsOnly)
    {
      PointsKnots = KnotsHelpers.SetKnots(givenPoints, Parameterization);
      if (PointsKnots.Zip(PointsKnots.Skip(1)).Any(pair => !(pair.Second > pair.First)))
        PointsKnots = KnotsHelpers.UniformParameterization(givenPoints);
      Knots = GetKnots(givenPoints);
      if (Degree == 1) ControlPoints = givenPoints.ToList();
      else if (!TryInterpolatePositions(out var controls))
      {
        // The exact polygon through the samples is itself a degree-one
        // NURBS. Keep it if the higher-degree equations are ill-conditioned.
        Degree = 1;
        Knots = GetKnots(givenPoints);
        ControlPoints = givenPoints.ToList();
      }
      else ControlPoints = controls;
      DerivativeControlPoints = CalculateDerivativeControlPoints(1);
      SecondDerivativeControlPoints = Degree > 1 ? CalculateDerivativeControlPoints(2) : new();
    }
    else Init();
    Weights = ControlPoints.Select(_ => 1.0).ToList();
    SetNormalsToCurve();
    EvaluatePoints();
  }

  /// <summary>
  /// Interpolate ordered positions without a second solve for tangent constraints.
  /// </summary>
  /// <param name="points">Finite, consecutively distinct positions in curve order.</param>
  /// <param name="maxDegree">Maximum degree, capped at pointCount-1. An unstable solve falls back to degree 1.</param>
  /// <param name="parameterization">How the data parameters are spaced.</param>
  /// <returns>
  /// An interpolating curve with unit weights.
  /// </returns>
  /// <remarks>
  /// The NURBS Book, Section 9.2.1, Eqs. (9.2), (9.8), and Algorithm A9.1, p. 369.
  /// The bounded band storage and degree-one fallback are adaptations of the position-interpolation workflow.
  /// </remarks>
  public static GeneralBspLineInterpolationCurve InterpolatePositions(
      List<Vector3D> points, int maxDegree = 3, Parameterization parameterization = Parameterization.Centripetal)
  {
    if (points is null) throw new ArgumentNullException(nameof(points));
    if (maxDegree < 1) throw new ArgumentOutOfRangeException(nameof(maxDegree));
    if (points.Count < 2 || points.Any(p => !Finite(p)) ||
        points.Zip(points.Skip(1)).Any(pair => pair.First.Subtract(pair.Second).Norm() == 0))
      throw new ArgumentException("Interpolation needs at least two finite, consecutively distinct positions.", nameof(points));
    return new GeneralBspLineInterpolationCurve(points.ToList(), Math.Min(maxDegree, points.Count - 1),
        parameterization, InterpolationDerivativeDefinition.NotDefined, positionsOnly: true);
  }

  private static bool Finite(Vector3D p) => double.IsFinite(p.X) && double.IsFinite(p.Y) && double.IsFinite(p.Z);

  private bool TryInterpolatePositions(out List<Vector3D> controls)
  {
    int count = givenPoints.Count, p = Degree;
    var band = new double[count, 2 * p + 1];
    var origin = givenPoints[0];
    var rhs = givenPoints.Select(point => point.Subtract(origin)).ToArray();
    controls = new();
    for (int i = 0; i < count; i++)
    {
      int span = FindKnotSpan(PointsKnots[i]);
      var basis = ComputeBasisFunction(span, PointsKnots[i]);
      for (int j = 0; j <= p; j++)
      {
        int slot = span + j - i;
        if (slot >= 0 && slot <= 2 * p) band[i, slot] = basis[j];
        else if (basis[j] != 0) return false;
      }
    }
    // The ordered B-spline collocation rows are banded. Solve with bounded
    // storage and reject weak pivots instead of dividing by a near-zero value.
    for (int i = 0; i < count; i++)
    {
      double pivot = band[i, p];
      if (!double.IsFinite(pivot) || Math.Abs(pivot) < 1e-12) return false;
      for (int j = i + 1; j <= Math.Min(count - 1, i + p); j++)
      {
        double factor = band[j, i - j + p] / pivot;
        for (int k = i + 1; k <= Math.Min(count - 1, i + p); k++)
          band[j, k - j + p] -= factor * band[i, k - i + p];
        rhs[j] = rhs[j].Subtract(rhs[i].Multiply(factor));
      }
    }
    for (int i = count - 1; i >= 0; i--)
    {
      for (int j = i + 1; j <= Math.Min(count - 1, i + p); j++)
        rhs[i] = rhs[i].Subtract(rhs[j].Multiply(band[i, j - i + p]));
      rhs[i] = rhs[i].Multiply(1 / band[i, p]);
      if (!Finite(rhs[i])) return false;
    }
    double scale = Math.Max(1, givenPoints.Max(point => point.Subtract(origin).Norm()));
    for (int i = 0; i < count; i++)
    {
      int span = FindKnotSpan(PointsKnots[i]);
      var basis = ComputeBasisFunction(span, PointsKnots[i]);
      var value = Vector3D.Zero;
      for (int j = 0; j <= p; j++) value = value.Add(rhs[span - p + j].Multiply(basis[j]));
      if (!(value.Subtract(givenPoints[i].Subtract(origin)).Norm() <= 1e-9 * scale)) return false;
    }
    controls = rhs.Select(point => point.Add(origin)).ToList();
    return controls.All(Finite);
  }

  /// <summary>
  /// Interpolates positions, then retains their estimated derivatives using the existing second solve.
  /// </summary>
  /// <param name="givenPoints">Positions to interpolate, in curve order.</param>
  /// <param name="degree">Degree at least 2 and below pointCount.</param>
  /// <param name="parameterization">How the data parameters are spaced.</param>
  /// <returns>
  /// The position interpolant refitted with its estimated first derivatives.
  /// </returns>
  /// <remarks>
  /// Uses the position and derivative systems of The NURBS Book, Sections 9.2.1 and 9.2.4.
  /// Combining them into this two-stage workflow is an implementation choice.
  /// </remarks>
  public static GeneralBspLineInterpolationCurve CreateGeneralInterpolationCurve(
      List<Vector3D> givenPoints, int degree, Parameterization parameterization)
  {
    return new GeneralBspLineInterpolationCurve(givenPoints, degree, parameterization,
        InterpolationDerivativeDefinition.NotDefined);
  }

  /// <summary>
  /// Interpolates positions with both endpoint derivatives, or estimates both when neither is supplied.
  /// </summary>
  /// <param name="givenPoints">Positions to interpolate, in curve order.</param>
  /// <param name="degree">Degree at least 2 and below the number of constraints.</param>
  /// <param name="parameterization">How the data parameters are spaced.</param>
  /// <param name="startDerivative">Required dC/du at u=0; supply both endpoint derivatives or neither.</param>
  /// <param name="endDerivative">Required dC/du at u=1.</param>
  /// <returns>
  /// A curve matching the positions and any supplied endpoint derivatives.
  /// </returns>
  /// <remarks>
  /// Degree must be at least 2 and below pointCount+2. Derivatives are dC/du for normalized u, not unit tangent directions.
  /// A single supplied endpoint derivative is rejected rather than ignored. Estimating both requires more points than the degree.
  /// Endpoint-system reference: The NURBS Book, Section 9.2.2, Eqs. (9.9)-(9.12), pp. 370-371.
  /// </remarks>
  public static GeneralBspLineInterpolationCurve CreateEndDerivativesDefinedCurve(
      List<Vector3D> givenPoints, int degree, Parameterization parameterization,
      Vector3D? startDerivative = null, Vector3D? endDerivative = null)
  {
    var derivatives = new List<Vector3D>();
    if (startDerivative.HasValue != endDerivative.HasValue)
      throw new ArgumentException("Supply both endpoint derivatives, or neither.");
    if (startDerivative.HasValue && endDerivative.HasValue)
      derivatives.AddRange(new[] { startDerivative.Value, endDerivative.Value });
    return new GeneralBspLineInterpolationCurve(givenPoints, degree, parameterization,
        InterpolationDerivativeDefinition.AtEnds, derivatives);
  }

  /// <summary>Interpolates positions and their first derivatives with a B-spline of the requested degree.</summary>
  /// <param name="givenPoints">Positions to interpolate, in curve order.</param>
  /// <param name="degree">Degree at least 2 and below 2*pointCount.</param>
  /// <param name="parameterization">How the data parameters are spaced.</param>
  /// <param name="derivatives">One dC/du vector per position; a zero vector is a specified zero derivative.</param>
  /// <returns>
  /// A curve matching all supplied positions and first derivatives.
  /// </returns>
  /// <remarks>
  /// Degree must be at least 2 and below 2*pointCount. Derivatives use normalized u.
  /// Use the nullable overload to leave individual derivatives free.
  /// The NURBS Book, Section 9.2.4, Eqs. (9.19)-(9.21), p. 374; Eq. (9.24), p. 375, 
  /// illustrates the cubic system.
  /// </remarks>
  public static GeneralBspLineInterpolationCurve CreateDerivativesDefinedCurve(
      List<Vector3D> givenPoints, int degree, Parameterization parameterization,
      List<Vector3D> derivatives)
  {
    if (derivatives is null) throw new ArgumentNullException(nameof(derivatives));
    return new GeneralBspLineInterpolationCurve(givenPoints, degree, parameterization,
        InterpolationDerivativeDefinition.AtAllPoints, derivatives);
  }

  /// <summary>Interpolates every position and only the supplied first derivatives.</summary>
  /// <param name="givenPoints">Ordered positions on the curve.</param>
  /// <param name="degree">At least two and below the total number of constraints.</param>
  /// <param name="parameterization">Spacing of the position parameters.</param>
  /// <param name="derivatives">One entry per point. Null leaves dC/du free. Zero fixes it to zero.</param>
  /// <remarks>Extends The NURBS Book, §9.2.4, Eqs. (9.19) and (9.20).
  /// Each supplied derivative adds one equation and one control point.</remarks>
  public static GeneralBspLineInterpolationCurve CreateDerivativesDefinedCurve(
      List<Vector3D> givenPoints, int degree, Parameterization parameterization,
      IReadOnlyList<Vector3D?> derivatives)
      => CreateDerivativesDefinedCurve(givenPoints, degree, parameterization, derivatives, singleSolve: false);

  /// <summary>Marching uses the indexed, single-solve path even when every derivative is supplied.</summary>
  internal static GeneralBspLineInterpolationCurve CreateDerivativesDefinedCurve(
      List<Vector3D> givenPoints, int degree, Parameterization parameterization,
      IReadOnlyList<Vector3D?> derivatives, bool singleSolve)
  {
    if (givenPoints is null) throw new ArgumentNullException(nameof(givenPoints));
    if (derivatives is null) throw new ArgumentNullException(nameof(derivatives));
    if (derivatives.Count != givenPoints.Count)
      throw new ArgumentException("Supply one entry per point, using null for a free derivative.", nameof(derivatives));

    var indices = new int[derivatives.Count];
    var supplied = new List<Vector3D>(derivatives.Count);
    for (int i = 0; i < derivatives.Count; i++)
    {
      indices[i] = -1;
      if (derivatives[i] is not { } derivative) continue;
      indices[i] = supplied.Count;
      supplied.Add(derivative);
    }
    bool all = supplied.Count == givenPoints.Count;
    if (all && !singleSolve)
      return CreateDerivativesDefinedCurve(givenPoints, degree, parameterization, supplied);
    return new GeneralBspLineInterpolationCurve(givenPoints, degree, parameterization,
        all ? InterpolationDerivativeDefinition.AtAllPoints : InterpolationDerivativeDefinition.AtSelectedPoints,
        supplied, derivativeIndexByPoint: indices);
  }

  private void Init()
  {
    PointsKnots = KnotsHelpers.SetKnots(givenPoints, Parameterization);
    if (PointsKnots.Zip(PointsKnots.Skip(1)).Any(pair => !(pair.Second > pair.First)))
      throw new ArgumentException("Interpolation parameters must increase; remove adjacent duplicate points or choose uniform parameterization.", nameof(givenPoints));
    if (InterpolationDerivativeDefinition == InterpolationDerivativeDefinition.AtAllPoints)
      Knots = GetKnotsForStartDerivativesDefinedCurve();
    else if (DerivativeIndexByPoint is not null)
    {
      // Average the ordered constraint parameters. Repeat u only where C'(u) is prescribed.
      var parameters = new List<double>(givenPoints.Count + DefinedDerivatives.Count);
      for (int i = 0; i < PointsKnots.Count; i++)
      {
        parameters.Add(PointsKnots[i]);
        if (DerivativeIndexByPoint[i] >= 0) parameters.Add(PointsKnots[i]);
      }
      Knots = KnotsHelpers.CreateClampedKnots(parameters, Degree);
      // Match Eq. (9.23) at an end when both data points of its first span are constrained.
      if (Degree == 3 && givenPoints.Count > 2)
      {
        if (DerivativeIndexByPoint[0] >= 0 && DerivativeIndexByPoint[1] >= 0)
          Knots[4] = PointsKnots[1] / 2;
        if (DerivativeIndexByPoint[^1] >= 0 && DerivativeIndexByPoint[^2] >= 0)
          Knots[^5] = (PointsKnots[^2] + 1) / 2;
      }
    }
    if (DerivativeIndexByPoint is not null)
    {
      if (!TrySolveDerivativeInterpolationBand(DefinedDerivatives, out var controls))
        throw new InvalidOperationException("Could not solve the selected derivative constraints.");
      ControlPoints = controls;
      VerifyInterpolationConstraints(DefinedDerivatives);
    }
    else if (InterpolationDerivativeDefinition == InterpolationDerivativeDefinition.AtAllPoints)
    {
      // Same book equations and knots, assembled directly into a narrow band.
      // Keep the existing dense solve if QR or the original constraint checks fail.
      if (TrySolveDerivativeInterpolationBand(DefinedDerivatives, out var controls))
      {
        ControlPoints = controls;
        try { VerifyInterpolationConstraints(DefinedDerivatives); }
        catch (InvalidOperationException)
        {
          ControlPoints = SolveDerivativesDefinedCurve(DefinedDerivatives);
          VerifyInterpolationConstraints(DefinedDerivatives);
        }
      }
      else
      {
        ControlPoints = SolveDerivativesDefinedCurve(DefinedDerivatives);
        VerifyInterpolationConstraints(DefinedDerivatives);
      }
    }
    else
    {
      Knots = GetKnots(givenPoints);
      if (InterpolationDerivativeDefinition == InterpolationDerivativeDefinition.AtEnds &&
          DefinedDerivatives.Count >= 2)
      {
        // Two extra constraints require two extra controls and the corresponding knot vector.
        var parameters = PointsKnots.ToList();
        parameters.Insert(0, parameters[0]);
        parameters.Add(parameters[^1]);
        Knots = KnotsHelpers.CreateClampedKnots(parameters, Degree);
        ControlPoints = SolveEndDerivativesDefinedCurve(DefinedDerivatives[0], DefinedDerivatives[^1]);
        VerifyInterpolationConstraints(new List<Vector3D> { DefinedDerivatives[0], DefinedDerivatives[^1] }, endpointsOnly: true);
      }
      else
      {
        ControlPoints = SolveGeneralInterpoilationCurve();
        VerifyInterpolationConstraints();
      }
    }
    DerivativeControlPoints = CalculateDerivativeControlPoints(1);
    SecondDerivativeControlPoints = CalculateDerivativeControlPoints(2);
    if (DerivativeIndexByPoint is null && InterpolationDerivativeDefinition != InterpolationDerivativeDefinition.AtAllPoints)
    {
      DefinedDerivatives = new List<Vector3D> { CalculateTangent(0) };
      for (int i = 1; i < givenPoints.Count - 1; i++)
      {
        // The verified position interpolant already passes through this point at PointsKnots[i].
        DefinedDerivatives.Add(CalculateTangent(PointsKnots[i]));
      }
      DefinedDerivatives.Add(CalculateTangent(1));
      Knots = GetKnotsForStartDerivativesDefinedCurve();
      ControlPoints = SolveDerivativesDefinedCurve(DefinedDerivatives);
      VerifyInterpolationConstraints(DefinedDerivatives);
      DerivativeControlPoints = CalculateDerivativeControlPoints(1);
      SecondDerivativeControlPoints = CalculateDerivativeControlPoints(2);
      InterpolationDerivativeDefinition = InterpolationDerivativeDefinition.AtAllPoints;
    }
  }

  /// <summary>
  /// Builds averaged, clamped position-interpolation knots: The NURBS Book, Section 9.2.1, Eq. (9.8), p. 365.
  /// </summary>
  private List<double> GetKnots(List<Vector3D> points)
  {
    int n = points.Count - 1;
    var knots = Enumerable.Repeat(0.0, Degree + 1).ToList();
    for (int i = 1; i <= n - Degree; i++)
    {
      double sum = 0;
      for (int j = i; j < i + Degree; j++) sum += PointsKnots[j];
      knots.Add(sum / Degree);
    }
    knots.AddRange(Enumerable.Repeat(1.0, Degree + 1));
    return knots;
  }

  /// <summary>
  /// Builds a clamped knot vector for two constraints at each data parameter.
  /// </summary>
  /// <remarks>
  /// The NURBS Book, second edition, Section 9.2.4, Eqs. (9.19)-(9.21), pp. 374-375,
  /// sets up position/first-derivative interpolation and its knot count. The existing quadratic
  /// and cubic choices follow Eqs. (9.22)-(9.23), p. 374. For higher degrees, this implementation
  /// extends the averaging rule in Section 9.2.1, Eq. (9.8), p. 365, by repeating each data parameter twice.
  /// That repeated-parameter extension is not a separate formula stated in Section 9.2.4.
  /// </remarks>
  private List<double> GetKnotsForStartDerivativesDefinedCurve()
  {
    if (Degree > 3)
    {
      var repeatedParameters = PointsKnots.SelectMany(parameter => new[] { parameter, parameter }).ToList();
      return KnotsHelpers.CreateClampedKnots(repeatedParameters, Degree);
    }
    var uk = PointsKnots;
    int n = uk.Count - 1;
    var knots = new List<double>();
    // Retain the existing quadratic/cubic knots so their curves do not change.
    if (Degree == 2)
    {
      knots.AddRange(new[] { 0.0, 0.0 });
      for (int i = 1; i <= n; i++)
      {
        knots.Add(uk[i - 1]);
        knots.Add((uk[i - 1] + uk[i]) / Degree);
      }
      knots.AddRange(new[] { 1.0, 1.0, 1.0 });
    }
    else
    {
      // Two points and their derivatives define a single cubic Bezier segment.
      if (n == 1)
        return Enumerable.Repeat(0.0, Degree + 1).Concat(Enumerable.Repeat(1.0, Degree + 1)).ToList();
      int n1 = Degree - 1;
      knots.AddRange(Enumerable.Repeat(0.0, Degree + 1));
      knots.Add(uk[1] / 2);
      for (int i = 1; i <= n - 2; i++)
      {
        knots.Add((n1 * uk[i] + uk[i + 1]) / Degree);
        knots.Add((uk[i] + n1 * uk[i + 1]) / Degree);
      }
      knots.Add((uk[n - 1] + 1) / 2);
      knots.AddRange(Enumerable.Repeat(1.0, Degree + 1));
    }
    return knots;
  }

  public override Vector3D Evaluate(double timeStamp) => EvaluateSpline(timeStamp, 0, rational: false);

  public override Vector3D CalculateTangent(double timeStamp) => EvaluateSpline(Math.Clamp(timeStamp, Knots[Degree], Knots[^(Degree + 1)]), 1, rational: false);

  public override Vector3D CalculateSecondDerivative(double timeStamp) => EvaluateSpline(Math.Clamp(timeStamp, Knots[Degree], Knots[^(Degree + 1)]), 2, rational: false);

  /// <summary>
  /// Solves C(u[i])=Q[i], following The NURBS Book, Section 9.2.1, Eq. (9.2) and Algorithm A9.1.
  /// </summary>
  private List<Vector3D> SolveGeneralInterpoilationCurve()
  {
    int n = givenPoints.Count - 1;
    var matrix = CreateMatrix(n + 1);
    for (int i = 0; i <= n; i++)
    {
      int span = FindSpan(PointsKnots[i], Knots, Degree);
      var basis = ComputeDerivativesBasisFunction(span, PointsKnots[i], 1);
      int k = Math.Max(span - Degree, 0);
      for (int j = 0; j < basis[0].Length; j++) matrix[i][k + j] = basis[0][j];
    }
    return SolveInterpolationSystem(matrix, givenPoints);
  }

  /// <summary>
  /// Solves position rows and the two clamped endpoint derivative rows; Section 9.2.2, Eqs. (9.10)-(9.12).
  /// </summary>
  private List<Vector3D> SolveEndDerivativesDefinedCurve(Vector3D startDerivative, Vector3D endDerivative)
  {
    int n = givenPoints.Count - 1;
    var d1 = startDerivative;
    var dn = endDerivative;
    var c1 = d1.Multiply(Knots[Degree + 1] / Degree);
    var c2 = dn.Multiply((1 - Knots[Knots.Count - Degree - 2]) / Degree);
    var points = givenPoints.ToList();
    points.Insert(n, c2);
    points.Insert(1, c1);
    var matrix = CreateMatrix(n + 3);
    matrix[0][0] = 1;
    matrix[1][0] = -1;
    matrix[1][1] = 1;
    matrix[n + 1][n + 1] = -1;
    matrix[n + 1][n + 2] = 1;
    matrix[n + 2][n + 2] = 1;
    for (int i = 2; i <= n; i++)
    {
      int span = FindSpan(PointsKnots[i - 1], Knots, Degree);
      var basis = ComputeDerivativesBasisFunction(span, PointsKnots[i - 1], 1);
      int k = Math.Max(span - Degree, 0);
      for (int j = 0; j < basis[0].Length; j++) matrix[i][k + j] = basis[0][j];
    }
    return SolveInterpolationSystem(matrix, points);
  }

  /// <summary>Assembles the existing position/derivative equations in compact row-band storage.</summary>
  /// <remarks>
  /// The NURBS Book, Section 9.2.4, Eqs. (9.19)-(9.20). Each interior row contains
  /// only degree+1 basis values, or their first derivatives. Endpoint difference
  /// rows and their scaled RHS are identical to SolveDerivativesDefinedCurve.
  /// A free derivative has no row. The dense fallback applies only to fully constrained fits.
  /// </remarks>
  private bool TrySolveDerivativeInterpolationBand(List<Vector3D> derivatives, out List<Vector3D> controls)
  {
    controls = new();
    int count = checked(givenPoints.Count + derivatives.Count);
    if (Knots.Count != count + Degree + 1 || Knots.Any(knot => !double.IsFinite(knot)) ||
        Knots.Zip(Knots.Skip(1)).Any(pair => pair.First > pair.Second)) return false;

    int bandwidth = 1;
    var spans = new int[givenPoints.Count];
    int start = DerivativeIndexByPoint?[0] ?? 0;
    int end = DerivativeIndexByPoint?[^1] ?? (derivatives.Count - 1);
    int row = start >= 0 ? 2 : 1;
    for (int i = 1; i < givenPoints.Count - 1; i++)
    {
      int span = spans[i] = FindSpan(PointsKnots[i], Knots, Degree);
      int first = Math.Max(span - Degree, 0), last = first + Degree;
      int lastRow = row + ((DerivativeIndexByPoint?[i] ?? i) >= 0 ? 1 : 0);
      bandwidth = Math.Max(bandwidth, Math.Max(Math.Abs(first - lastRow), Math.Abs(last - row)));
      row = lastRow + 1;
    }
    // The original dense fallback expects derivatives at every position.
    if (DerivativeIndexByPoint is null && 2 * bandwidth + 1 >= count) return false;
    var band = new double[count, 2 * bandwidth + 1];
    var rhs = new Vector3D[count];
    band[0, bandwidth] = 1; rhs[0] = givenPoints[0];
    if (start >= 0)
    {
      band[1, bandwidth - 1] = -1; band[1, bandwidth] = 1;
      rhs[1] = derivatives[start].Multiply(Knots[Degree + 1] / Degree);
    }
    if (end >= 0)
    {
      band[count - 2, bandwidth] = -1; band[count - 2, bandwidth + 1] = 1;
      rhs[count - 2] = derivatives[end].Multiply((1 - Knots[Knots.Count - Degree - 2]) / Degree);
    }
    band[count - 1, bandwidth] = 1; rhs[count - 1] = givenPoints[^1];
    row = start >= 0 ? 2 : 1;
    for (int i = 1; i < givenPoints.Count - 1; i++)
    {
      int derivative = DerivativeIndexByPoint?[i] ?? i;
      var basis = ComputeDerivativesBasisFunction(spans[i], PointsKnots[i], derivative >= 0 ? 1 : 0);
      int first = Math.Max(spans[i] - Degree, 0);
      for (int j = 0; j < basis[0].Length; j++)
      {
        band[row, first + j - row + bandwidth] = basis[0][j];
        if (derivative >= 0) band[row + 1, first + j - row - 1 + bandwidth] = basis[1][j];
      }
      rhs[row++] = givenPoints[i];
      if (derivative >= 0) rhs[row++] = derivatives[derivative];
    }
    return Matrix.SolveBandedVectorSystem(band, bandwidth, bandwidth, rhs, out controls);
  }

  /// <summary>
  /// Solves alternating position/first-derivative constraints; Section 9.2.4, Eqs. (9.19)-(9.20).
  /// </summary>
  private List<Vector3D> SolveDerivativesDefinedCurve(List<Vector3D> derivatives)
  {
    if (derivatives.Count != givenPoints.Count)
      throw new ArgumentException("Supply exactly one derivative per given point.", nameof(derivatives));
    int n = givenPoints.Count - 1;
    var d1 = derivatives[0];
    var dn = derivatives[^1];
    var c1 = d1.Multiply(Knots[Degree + 1] / Degree);
    var c2 = dn.Multiply((1 - Knots[Knots.Count - Degree - 2]) / Degree);
    var matrix = CreateMatrix(2 * (n + 1));
    matrix[0][0] = 1;
    matrix[1][0] = -1;
    matrix[1][1] = 1;
    matrix[2 * (n + 1) - 2][2 * (n + 1) - 2] = -1;
    matrix[2 * (n + 1) - 2][2 * (n + 1) - 1] = 1;
    matrix[2 * (n + 1) - 1][2 * (n + 1) - 1] = 1;
    for (int i = 1; i < n; i++)
    {
      int span = FindSpan(PointsKnots[i], Knots, Degree);
      var basis = ComputeDerivativesBasisFunction(span, PointsKnots[i], 1);
      int k = Math.Max(span - Degree, 0);
      for (int j = 0; j < basis[0].Length; j++)
      {
        matrix[2 * i][k + j] = basis[0][j];
        matrix[2 * i + 1][k + j] = basis[1][j];
      }
    }
    var rhs = new List<Vector3D> { givenPoints[0], c1 };
    for (int j = 1; j <= n - 1; j++)
    {
      rhs.Add(givenPoints[j]);
      rhs.Add(derivatives[j]);
    }
    rhs.Add(c2);
    rhs.Add(givenPoints[n]);
    return SolveInterpolationSystem(matrix, rhs);
  }

  /// <summary>
  /// Checks dimensions and uses the existing solver with the matrix's actual bandwidth.
  /// </summary>
  private List<Vector3D> SolveInterpolationSystem(double[][] matrix, IReadOnlyList<Vector3D> rhs)
  {
    int count = matrix.Length;
    if (rhs.Count != count || matrix.Any(row => row.Length != count) || Knots.Count != count + Degree + 1 ||
        Knots.Any(knot => !double.IsFinite(knot)) || Knots.Zip(Knots.Skip(1)).Any(pair => pair.First > pair.Second))
      throw new InvalidOperationException("Interpolation matrix, right-hand side and knot counts do not agree.");
    int bandwidth = 0;
    for (int row = 0; row < count; row++)
      for (int column = 0; column < count; column++)
        if (matrix[row][column] != 0) bandwidth = Math.Max(bandwidth, Math.Abs(row - column));
    var controls = Matrix.ForwardBackwardVector(matrix, count, bandwidth, rhs);
    if (controls.Count != count || controls.Any(point => !Finite(point)))
      throw new InvalidOperationException("The interpolation system could not be solved reliably.");
    return controls;
  }

  /// <summary>
  /// Verifies that solved positions and any supplied first derivatives satisfy the constraints.
  /// </summary>
  private void VerifyInterpolationConstraints(IReadOnlyList<Vector3D>? derivatives = null, bool endpointsOnly = false)
  {
    const double relativeTolerance = 1e-8;
    double scale = Math.Max(1, givenPoints.Max(point => point.Subtract(givenPoints[0]).Norm()));
    for (int index = 0; index < givenPoints.Count; index++)
    {
      var point = Evaluate(PointsKnots[index]);
      if (!Finite(point) || point.GetDistance(givenPoints[index]) > relativeTolerance * scale)
        throw new InvalidOperationException("The solved curve does not interpolate the given positions within tolerance.");
      if (derivatives is null || endpointsOnly && index != 0 && index != givenPoints.Count - 1) continue;
      int derivativeIndex = endpointsOnly ? (index == 0 ? 0 : 1) : DerivativeIndexByPoint?[index] ?? index;
      if (derivativeIndex < 0) continue;
      var expected = derivatives[derivativeIndex];
      var actual = CalculateTangent(PointsKnots[index]);
      if (!Finite(actual) || actual.GetDistance(expected) > relativeTolerance * Math.Max(1, expected.Norm()))
        throw new InvalidOperationException("The solved curve does not satisfy the given derivatives within tolerance.");
    }
  }

  private static double[][] CreateMatrix(int size)
  {
    return Enumerable.Range(0, size).Select(_ => new double[size]).ToArray();
  }
}
