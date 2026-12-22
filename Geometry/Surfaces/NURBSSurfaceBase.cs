using System;
using System.Collections.Generic;
using System.Linq;
using GeoNurbs.Geometry.Curves;
using GeoNurbs.Geometry.Curves.CurvesHelpers;
using GeoNurbs.Geometry.Curves.SplineCurves;
using GeoNurbs.Geometry.Vectors;
using Math = System.Math;

namespace GeoNurbs.Geometry.Surfaces;

public abstract partial class NURBSSurfaceBase : SurfaceBase
{
  public List<List<double>> Weights { get; set; } = new();
  public int DegreeU { get; set; } = 2;
  public int DegreeV { get; set; } = 2;
  public List<double> KnotsU { get; set; } = new();
  public List<double> KnotsV { get; set; } = new();
  public List<double> WeightsV { get; set; } = new();
  public List<double> WeightsU { get; set; } = new();
  public List<List<Vector4D>> ControlPoints4D { get; set; } = new();
  public Parameterization Parameterization { get; set; } = Parameterization.Uniform;

  protected void CalculateControlPoints4D()
  {
    // TODO: The source appends without clearing; repeated calls leave stale rows.
    for (int i = 0; i < ControlPoints.Count; i++)
    {
      var points = new List<Vector4D>();
      for (int j = 0; j < ControlPoints[0].Count; j++)
      {
        double weight = Weights[i][j];
        var point = ControlPoints[i][j].Multiply(weight);
        points.Add(new Vector4D(point.X, point.Y, point.Z, weight));
      }
      ControlPoints4D.Add(points);
    }
  }

  protected List<List<Vector3D>> CalculateDerivativeControlPointsInV(
      int derivativeDegree, List<List<Vector3D>>? controlPoints = null)
  {
    controlPoints ??= ControlPoints;
    if (derivativeDegree == 0) return controlPoints;
    var points = new List<List<Vector3D>>();
    int k = Math.Min(DegreeV, derivativeDegree);
    int n = controlPoints.Count - 1;
    int m = controlPoints[0].Count - 1;
    var higher = CalculateDerivativeControlPointsInV(k - 1, controlPoints);
    for (int i = 0; i <= n - k; i++)
    {
      var row = new List<Vector3D>();
      for (int j = 0; j <= m; j++)
      {
        // TODO: Source replaces a zero denominator with an unscaled factor.
        double basis = KnotsV[i + DegreeV + 1] == KnotsV[i + k]
            ? DegreeV - k + 1
            : (DegreeV - k + 1.0) / (KnotsV[i + DegreeV + 1] - KnotsV[i + k]);
        row.Add(higher[i + 1][j].Subtract(higher[i][j]).Multiply(basis));
      }
      points.Add(row);
    }
    // TODO: Orders above the degree are clamped rather than returning zero.
    return points;
  }

  protected List<List<Vector3D>> CalculateDerivativeControlPointsInU(
      int derivativeDegree, List<List<Vector3D>>? controlPoints = null)
  {
    controlPoints ??= ControlPoints;
    if (derivativeDegree == 0) return controlPoints;
    var points = new List<List<Vector3D>>();
    int k = Math.Min(DegreeU, derivativeDegree);
    int n = controlPoints.Count - 1;
    int m = controlPoints[0].Count - 1;
    var higher = CalculateDerivativeControlPointsInU(k - 1, controlPoints);
    for (int i = 0; i <= n; i++)
    {
      var row = new List<Vector3D>();
      for (int j = 0; j <= m - k; j++)
      {
        double basis = KnotsU[j + DegreeU + 1] == KnotsU[j + k]
            ? DegreeU - k + 1
            : (DegreeU - k + 1.0) / (KnotsU[j + DegreeU + 1] - KnotsU[j + k]);
        row.Add(higher[i][j + 1].Subtract(higher[i][j]).Multiply(basis));
      }
      points.Add(row);
    }
    return points;
  }

  protected List<List<Vector3D>> CalculateDerivativeControlPointsInUV(int k, int l)
      => CalculateDerivativeControlPointsInV(l, CalculateDerivativeControlPointsInU(k));

  protected List<List<Vector3D>> CalculateDerivativeControlPointsInVU(int k, int l)
      => CalculateDerivativeControlPointsInU(k, CalculateDerivativeControlPointsInV(l));

  // Position and derivative requests share one core, retaining the original first-use JIT behavior.
  public override Vector3D Evaluate(double u, double v) => EvaluateSpline(u, v, 0).Point;

  public override List<List<Vector3D>> EvaluateUniformGrid(int subdivisionsU, int subdivisionsV)
  {
    if (subdivisionsU <= 0) throw new ArgumentOutOfRangeException(nameof(subdivisionsU));
    if (subdivisionsV <= 0) throw new ArgumentOutOfRangeException(nameof(subdivisionsV));
    return EvaluateGrid(subdivisionsU, subdivisionsV, null);
  }

  internal List<List<Vector3D>> EvaluateKnotGrid(int subdivisionsU, int subdivisionsV)
  {
    var u = IntersectionGrid.Distribute(KnotsU, DegreeU, subdivisionsU);
    var v = IntersectionGrid.Distribute(KnotsV, DegreeV, subdivisionsV);
    // A discontinuity needs both one-sided limits. Keep full extraction in that case.
    if (u is null || v is null) return EvaluateUniformGrid(subdivisionsU, subdivisionsV);
    return EvaluateGrid(u.Length - 1, v.Length - 1, new IntersectionGrid(u, v));
  }

  private List<List<Vector3D>> EvaluateGrid(int subdivisionsU, int subdivisionsV, IntersectionGrid? samples)
  {
    int width = DegreeU + 1, height = DegreeV + 1;
    var (startsU, tableU) = BuildGridBasis(subdivisionsU, DegreeU, KnotsU, samples?.U);
    var (startsV, tableV) = BuildGridBasis(subdivisionsV, DegreeV, KnotsV, samples?.V);
    var grid = samples ?? new List<List<Vector3D>>(subdivisionsU + 1);
    // Sample rows are U; the control net still stores V rows.
    for (int i = 0; i <= subdivisionsU; i++)
    {
      var row = new List<Vector3D>(subdivisionsV + 1);
      var basisU = tableU.AsSpan(i * width, width);
      for (int j = 0; j <= subdivisionsV; j++)
        row.Add(EvaluatePoint(startsU[i], startsV[j], basisU, tableV.AsSpan(j * height, height)));
      grid.Add(row);
    }
    return grid;
  }

  private static (int[] Starts, double[] Values) BuildGridBasis(int subdivisions, int degree, List<double> knots, double[]? axis)
  {
    int width = degree + 1;
    var starts = new int[subdivisions + 1];
    var values = new double[checked(starts.Length * width)];
    for (int i = 0; i < starts.Length; i++)
    {
      double parameter = Math.Clamp(axis?[i] ?? (double)i / subdivisions, knots[degree], knots[^(degree + 1)]);
      int span = SplineBasis.FindSpan(parameter, knots, degree);
      starts[i] = span - degree;
      SplineBasis.Evaluate(span, parameter, knots, degree, 0, values.AsSpan(i * width, width));
    }
    return (starts, values);
  }

  public override (Vector3D Normal, Vector3D TangentU, Vector3D TangentV) CalculateNormal(double u, double v)
  {
    // Preserve the one-sided boundary derivatives; exact endpoint tangents can be zero.
    u = Math.Min(Math.Max(u, MinDomain), MaxDomain);
    v = Math.Min(Math.Max(v, MinDomain), MaxDomain);
    var sample = EvaluateSpline(u, v, 1);
    return (sample.Normal, sample.TangentU, sample.TangentV);
  }

  /// <summary>Evaluates position and first derivatives together; adds second partials only when requested.</summary>
  /// <remarks>
  /// The NURBS Book, Algorithms A3.6 and A4.4: local homogeneous derivatives and rational projection.
  /// Keeps the existing knot-domain clamp and arithmetic. It does not apply CalculateNormal's inward clamp.
  /// </remarks>
  public override SurfacePointEvaluation EvaluatePointAndDerivatives(double u, double v,
      SurfaceDerivativeOrder order = SurfaceDerivativeOrder.First)
  {
    if (order is not (SurfaceDerivativeOrder.First or SurfaceDerivativeOrder.Second))
      throw new ArgumentOutOfRangeException(nameof(order));
    return EvaluateSpline(u, v, (int)order);
  }

  // The NURBS Book, A3.6/A4.4. Keep position and derivative arithmetic in one shared core.
  // Trusted NURBS intersection paths call the shared core directly, avoiding another virtual result-copy layer.
  internal SurfacePointEvaluation EvaluateSpline(double u, double v, int order)
  {
    u = Math.Clamp(u, KnotsU[DegreeU], KnotsU[^(DegreeU + 1)]);
    v = Math.Clamp(v, KnotsV[DegreeV], KnotsV[^(DegreeV + 1)]);
    int spanU = SplineBasis.FindSpan(u, KnotsU, DegreeU);
    int spanV = SplineBasis.FindSpan(v, KnotsV, DegreeV);
    int width = DegreeU + 1, 
      height = DegreeV + 1;
    int sizeU = width * (order + 1),
      sizeV = height * (order + 1);
    Span<double> basisU = sizeU <= 96 ? stackalloc double[sizeU] : new double[sizeU];
    Span<double> basisV = sizeV <= 96 ? stackalloc double[sizeV] : new double[sizeV];

    SplineBasis.Evaluate(spanU, u, KnotsU, DegreeU, order, basisU);
    SplineBasis.Evaluate(spanV, v, KnotsV, DegreeV, order, basisV);
    Vector4D h = default, hu = default, hv = default, huu = default, huv = default, hvv = default;
    for (int i = 0; i < height; i++)
    {
      var row = ControlPoints4D[spanV - DegreeV + i]; // V rows, U columns.
      Vector4D alongU = default, du = default, duu = default;
      for (int j = 0; j < width; j++)
      {
        var control = row[spanU - DegreeU + j];
        alongU += control * basisU[j];
        if (order >= 1) du += control * basisU[width + j];
        if (order == 2) duu += control * basisU[2 * width + j];
      }
      h += alongU * basisV[i];
      if (order == 0) continue;
      hu += du * basisV[i];
      hv += alongU * basisV[height + i];
      if (order != 2) continue;
      huu += duu * basisV[i];
      huv += du * basisV[height + i];
      hvv += alongU * basisV[2 * height + i];
    }

    if (h.W == 0 || !double.IsFinite(h.W))
    {
      var invalid = new Vector3D(double.NaN, double.NaN, double.NaN);
      return new(invalid, invalid, invalid, invalid, invalid, invalid);
    }
    var point = h.ToVector3D();
    if (order == 0) return new(point, default, default, default, default, default);
    double inverseW = 1 / h.W;
    var tangentU = (XYZ(hu) - point * hu.W) * inverseW;
    var tangentV = (XYZ(hv) - point * hv.W) * inverseW;
    if (order == 1) return new(point, tangentU, tangentV, default, default, default);
    return new(point, tangentU, tangentV,
        (XYZ(huu) - point * huu.W - tangentU * (2 * hu.W)) * inverseW,
        (XYZ(huv) - point * huv.W - tangentU * hv.W - tangentV * hu.W) * inverseW,
        (XYZ(hvv) - point * hvv.W - tangentV * (2 * hv.W)) * inverseW);
  }

  private Vector3D EvaluatePoint(int startU, int startV, ReadOnlySpan<double> basisU, ReadOnlySpan<double> basisV)
  {
    Vector4D h = default;
    for (int i = 0; i < basisV.Length; i++)
    {
      var row = ControlPoints4D[startV + i];
      Vector4D alongU = default;
      for (int j = 0; j < basisU.Length; j++)
        alongU += row[startU + j] * basisU[j];
      h += alongU * basisV[i];
    }
    return h.W != 0 && double.IsFinite(h.W) ? h.ToVector3D() : new(double.NaN, double.NaN, double.NaN);
  }

  private static Vector3D XYZ(Vector4D h) => new(h.X, h.Y, h.Z);

  public override List<Vector4D> GetIsoparametricCurveControlPoints(double fixedParam, char direction)
  {
    var points = new List<Vector4D>();
    if (direction != 'v' && direction != 'u') return points;
    bool fixedV = direction == 'v';
    int degree = fixedV ? DegreeV : DegreeU;
    var knots = fixedV ? KnotsV : KnotsU;
    fixedParam = Math.Clamp(fixedParam, knots[degree], knots[^(degree + 1)]);
    int span = SplineBasis.FindSpan(fixedParam, knots, degree);
    var basis = NURBSCurveBase.BasisFunction(span, fixedParam, knots, degree);
    int controlCount = fixedV ? ControlPoints[0].Count : ControlPoints.Count;
    for (int i = 0; i < controlCount; i++)
    {
      Vector4D point = default;
      for (int j = 0; j <= degree; j++)
      {
        int index = span - degree + j;
        point += (fixedV ? ControlPoints4D[index][i] : ControlPoints4D[i][index]) * basis[j];
      }
      points.Add(point);
    }
    return points;
  }

  public override CurveBase GetIsoParametricCurveInU(double v)
  {
    var points = GetIsoparametricCurveControlPoints(v, 'v');
    return new NURBSCurve(points.Select(p => p.ToVector3D()).ToList(), DegreeU,
        points.Select(p => p.W).ToList(), KnotsU, true, parameterization: Parameterization);
  }

  public override CurveBase GetIsoParametricCurveInV(double u)
  {
    var points = GetIsoparametricCurveControlPoints(u, 'u');
    return new NURBSCurve(points.Select(p => p.ToVector3D()).ToList(), DegreeV,
        points.Select(p => p.W).ToList(), KnotsV, true, parameterization: Parameterization);
  }

  public (List<List<Vector3D>> NewControlPoints, List<double> NewKnots, List<List<double>> NewWeights, int K)
      InsertKnotsInU(double u, int repititions = 1)
      => KnotInsertion(u, repititions, ControlPoints, DegreeU, KnotsU, Weights);

  public (List<List<Vector3D>> NewControlPoints, List<double> NewKnots, List<List<double>> NewWeights, int K)
      InsertKnotsInV(double v, int repititions = 1, bool transpose = false)
  {
    var result = KnotInsertion(v, repititions, TransposeGrid(ControlPoints), DegreeV, KnotsV, TransposeGrid(Weights));
    return (transpose ? result.NewControlPoints : TransposeGrid(result.NewControlPoints), result.NewKnots,
        transpose ? result.NewWeights : TransposeGrid(result.NewWeights), result.K);
  }

  public (NURBSSurfaceBase FirstSurface, NURBSSurfaceBase SecondSurface) SplitSurface(double uv, bool uDirection)
  {
    int multiplicity = (uDirection ? KnotsU : KnotsV).Count(e => e == uv);
    int degree = uDirection ? DegreeU : DegreeV;
    int repititions = degree - multiplicity;
    var k = uDirection ? InsertKnotsInU(uv, repititions) : InsertKnotsInV(uv, repititions, true);
    var firstPoints = k.NewControlPoints.Select(row => row.Take(k.K + 1).ToList()).ToList();
    var secondPoints = k.NewControlPoints.Select(row => row.Skip(k.K).ToList()).ToList();
    var firstWeights = k.NewWeights.Select(row => row.Take(k.K + 1).ToList()).ToList();
    var secondWeights = k.NewWeights.Select(row => row.Skip(k.K).ToList()).ToList();
    var firstKnots = k.NewKnots.Take(firstPoints[0].Count + degree).ToList();
    double lastFirst = firstKnots[^1];
    firstKnots = firstKnots.Select(value => value / lastFirst).ToList();
    firstKnots.Add(1);
    var secondKnots = k.NewKnots.Skip(k.NewKnots.Count - degree - secondPoints[0].Count).ToList();
    double start = secondKnots[0];
    double length = secondKnots[^1] - start;
    secondKnots = secondKnots.Select(value => (value - start) / length).ToList();
    secondKnots.Insert(0, 0);
    // TODO: Endpoint splitting and nonpositive repetition counts are unchecked.
    var knotsU1 = uDirection ? firstKnots : KnotsU;
    var knotsV1 = uDirection ? KnotsV : firstKnots;
    var knotsU2 = uDirection ? secondKnots : KnotsU;
    var knotsV2 = uDirection ? KnotsV : secondKnots;
    if (!uDirection)
    {
      firstPoints = TransposeGrid(firstPoints);
      secondPoints = TransposeGrid(secondPoints);
      firstWeights = TransposeGrid(firstWeights);
      secondWeights = TransposeGrid(secondWeights);
    }
    return (new NURBSsurface(firstPoints, DegreeU, DegreeV, firstWeights, knotsU1, knotsV1, Parameterization),
        new NURBSsurface(secondPoints, DegreeU, DegreeV, secondWeights, knotsU2, knotsV2, Parameterization));
  }

  // C# requires repititions explicitly because required arguments follow it.
  public (List<List<Vector3D>> NewControlPoints, List<double> NewKnots, List<List<double>> NewWeights, int K)
      KnotInsertion(double u, int repititions, List<List<Vector3D>> controlPoints, int degree,
          List<double> knots, List<List<double>> weights)
  {
    int n = controlPoints.Count - 1;
    int m = controlPoints[0].Count - 1;
    int newPointsNumber = m + degree + 1;
    var newPoints4D = Create2DArray(controlPoints.Count, m + repititions)
        .Select(row => row.Select(_ => new Vector4D(0, 0, 0, 1)).ToList()).ToList();
    // TODO: Source sizes reservePoints with DegreeU even during V insertion.
    var reserve = Enumerable.Range(0, DegreeU).Select(_ => new Vector4D(0, 0, 0, 1)).ToList();
    var newKnots = Enumerable.Repeat(0.0, newPointsNumber).ToList();
    int k = GetKnotSpan(u, knots);
    int multiplicity = knots.Count(e => e == u);
    if (multiplicity > degree) multiplicity = degree;
    for (int i = 0; i <= k; i++) SetAt(newKnots, i, knots[i]);
    for (int i = 1; i <= repititions; i++) SetAt(newKnots, k + i, u);
    for (int i = k + 1; i <= newPointsNumber; i++) SetAt(newKnots, i + repititions, knots[i]);
    var alpha = Create2DArray(degree - multiplicity, repititions);
    int l = k - degree + 1;
    for (int j = 1; j <= repititions; j++)
    {
      l = k - degree + j;
      for (int i = 0; i <= degree - j - multiplicity; i++)
        SetAt(alpha[i], j, (u - knots[l + i]) / (knots[i + k + 1] - knots[l + i]));
    }
    for (int row = 0; row <= n; row++)
    {
      for (int i = 0; i <= k - degree; i++)
        SetAt(newPoints4D[row], i, controlPoints[row][i].ToVector4D(weights[row][i]));
      for (int i = k - multiplicity; i <= m; i++)
        SetAt(newPoints4D[row], i + repititions, controlPoints[row][i].ToVector4D(weights[row][i]));
      for (int i = 0; i <= degree - multiplicity && k - degree + i < controlPoints[row].Count; i++)
        // TODO: Source uses weights[row][i], not weights[row][k-degree+i].
        SetAt(reserve, i, controlPoints[row][k - degree + i].ToVector4D(weights[row][i]));
      for (int j = 1; j <= repititions; j++)
      {
        l = k - degree + j;
        for (int i = 0; i <= degree - j - multiplicity && i + 1 < reserve.Count; i++)
          reserve[i] = reserve[i + 1].Multiply(alpha[i][j]).Add(reserve[i].Multiply(1 - alpha[i][j]));
        SetAt(newPoints4D[row], l, reserve[0]);
        SetAt(newPoints4D[row], k + repititions - j - multiplicity, reserve[degree - j - multiplicity]);
      }
      for (int i = l + 1; i < k - multiplicity; i++) SetAt(newPoints4D[row], i, reserve[i - l]);
    }
    var points = Create2DArray(controlPoints.Count, m + repititions)
        .Select(row => row.Select(_ => new Vector3D(0, 0, 0)).ToList()).ToList();
    var newWeights = Create2DArray(controlPoints.Count, m + repititions);
    for (int i = 0; i < newPoints4D.Count; i++)
      for (int j = 0; j < newPoints4D[0].Count; j++)
      {
        SetAt(points[i], j, newPoints4D[i][j].ToVector3D());
        SetAt(newWeights[i], j, newPoints4D[i][j].W);
      }
    return (points, newKnots, newWeights, k);
  }

  public int GetKnotSpan(double u, List<double> knots)
  {
    int a = 0;
    while (a < knots.Count && knots[a] < u) a++;
    return a - 1;
  }

  protected List<List<double>> Create2DArray(int rows, int cols, double value = 0)
      => Enumerable.Range(0, rows).Select(_ => Enumerable.Repeat(value, cols).ToList()).ToList();

  // C# adaptation for JavaScript's growing indexed arrays. Valid source writes
  // are sequential or target preallocated slots; invalid reads still fail.
  private static void SetAt<T>(List<T> values, int index, T value)
  {
    while (values.Count <= index) values.Add(default!);
    values[index] = value;
  }

  public override void GetBorderCurves()
  {
    StartEdgeCurveU ??= new NURBSCurve(ControlPoints[0], DegreeU, Weights[0], KnotsU, true, parameterization: Parameterization);
    EndEdgeCurveU ??= new NURBSCurve(ControlPoints[^1], DegreeU, Weights[^1], KnotsU, true, parameterization: Parameterization);
    var points = TransposeGrid(ControlPoints);
    var weights = TransposeGrid(Weights);
    StartEdgeCurveV ??= new NURBSCurve(points[0], DegreeV, weights[0], KnotsV, true, parameterization: Parameterization);
    EndEdgeCurveV ??= new NURBSCurve(points[^1], DegreeV, weights[^1], KnotsV, true, parameterization: Parameterization);
  }
}
