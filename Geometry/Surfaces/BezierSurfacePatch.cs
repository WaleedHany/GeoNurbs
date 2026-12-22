using System;
using System.Collections.Generic;
using System.Linq;
using GeoNurbs.Geometry.Curves;
using GeoNurbs.Geometry.Curves.BezierCurves;
using GeoNurbs.Geometry.Curves.CurvesHelpers;
using GeoNurbs.Geometry.Vectors;
using Math = System.Math;

namespace GeoNurbs.Geometry.Surfaces;

public class BezierSurfacePatch : SurfaceBase
{
  public BezierSurfacePatch(List<List<Vector3D>> controlPoints)
  {
    MaxDomain = 1;
    MinDomain = 0;
    if (controlPoints.Count != 4 || controlPoints.Any(row => row.Count != 4))
      throw new ArgumentException("Invalid number of control points. Expected a 4x4 grid.");
    ControlPoints = controlPoints;
    Points = EvaluatePoints();
    PrecisePoints = EvaluatePoints(150);
  }

  /// <summary>Returns the position, tangents and requested second partials using the existing Bernstein calculations.</summary>
  /// <remarks>Preserves the original accumulation order, derivative factors and position-only clamp. Existing derivative TODOs are unchanged.</remarks>
  public override SurfacePointEvaluation EvaluatePointAndDerivatives(double u, double v,
      SurfaceDerivativeOrder order = SurfaceDerivativeOrder.First)
  {
    if (order is not (SurfaceDerivativeOrder.First or SurfaceDerivativeOrder.Second))
      throw new ArgumentOutOfRangeException(nameof(order));
    return EvaluateBernstein(u, v, order, includePosition: true);
  }

  // Shared bicubic basis values keep the original arithmetic in each derivative sum.
  private SurfacePointEvaluation EvaluateBernstein(double u, double v, SurfaceDerivativeOrder order, bool includePosition)
  {
    var point = includePosition ? Evaluate(u, v) : default;
    Span<double> uBasis = stackalloc double[9];
    Span<double> vBasis = stackalloc double[9];
    for (int index = 0; index < 4; index++)
    {
      uBasis[index] = BlendingFunctions.BernsteinBasis(index, 3, u);
      vBasis[index] = BlendingFunctions.BernsteinBasis(index, 3, v);
      if (index < 3)
      {
        uBasis[4 + index] = BlendingFunctions.BernsteinBasis(index, 2, u);
        vBasis[4 + index] = BlendingFunctions.BernsteinBasis(index, 2, v);
      }
      if (order == SurfaceDerivativeOrder.Second && index < 2)
      {
        uBasis[7 + index] = BlendingFunctions.BernsteinBasis(index, 1, u);
        vBasis[7 + index] = BlendingFunctions.BernsteinBasis(index, 1, v);
      }
    }
    Vector3D tangentU, tangentV;
    Vector3D derivativeUU = default, derivativeUV = default, derivativeVV = default;
    {
      var tangent = new Vector3D(0, 0, 0);
      int n = ControlPoints[0].Count - 1;
      int m = ControlPoints.Count - 1;
      for (int i = 0; i <= n - 1; i++)
      {
        double basisV = uBasis[4 + i] * n;
        for (int j = 0; j <= m; j++)
        {
          double basisU = vBasis[j];
          tangent = tangent.Add(ControlPoints[i + 1][j].Subtract(ControlPoints[i][j]).Multiply(basisU * basisV));
        }
      }
      tangentU = tangent;
    }
    {
      var tangent = new Vector3D(0, 0, 0);
      int n = ControlPoints[0].Count - 1;
      int m = ControlPoints.Count - 1;
      for (int i = 0; i <= n; i++)
      {
        double basisV = uBasis[i];
        for (int j = 0; j <= m - 1; j++)
        {
          double basisU = vBasis[4 + j] * m;
          tangent = tangent.Add(ControlPoints[i][j + 1].Subtract(ControlPoints[i][j]).Multiply(basisV * basisU));
        }
      }
      tangentV = tangent;
    }
    if (order == SurfaceDerivativeOrder.Second)
    {
      {
        var tangent = new Vector3D(0, 0, 0);
        int n = ControlPoints.Count - 1;
        int m = ControlPoints[0].Count - 1;
        for (int i = 0; i <= n; i++)
        {
          double basisV = uBasis[i];
          for (int j = 0; j <= m - 2; j++)
          {
            double basisU = vBasis[7 + j] * m * (m - 1);
            // TODO: Source differentiates v here despite the InU name,
            // and multiplies by 6 after already including m*(m-1).
            tangent = tangent.Add(ControlPoints[i][j + 2].Subtract(ControlPoints[i][j + 1].Multiply(2))
                .Add(ControlPoints[i][j]).Multiply(6 * basisV * basisU));
          }
        }
        derivativeUU = tangent;
      }
      {
        var tangent = new Vector3D(0, 0, 0);
        int n = ControlPoints.Count - 1;
        int m = ControlPoints[0].Count - 1;
        for (int i = 0; i <= n - 1; i++)
        {
          double basisV = uBasis[4 + i] * n;
          for (int j = 0; j <= m - 1; j++)
          {
            double basisU = vBasis[4 + j] * m;
            // TODO: n*m already contributes 9 for this bicubic patch;
            // the additional factor 9 duplicates it in the original.
            tangent = tangent.Add(ControlPoints[i + 1][j + 1].Subtract(ControlPoints[i + 1][j])
                .Subtract(ControlPoints[i][j + 1]).Add(ControlPoints[i][j]).Multiply(9 * basisV * basisU));
          }
        }
        derivativeUV = tangent;
      }
      {
        var tangent = new Vector3D(0, 0, 0);
        int n = ControlPoints[0].Count - 1;
        int m = ControlPoints.Count - 1;
        for (int i = 0; i <= n - 2; i++)
        {
          double basisV = uBasis[7 + i] * n * (n - 1);
          for (int j = 0; j <= m; j++)
          {
            double basisU = vBasis[j];
            // TODO: Source differentiates u here despite the InV name,
            // and duplicates the second-derivative factor with an extra 6.
            tangent = tangent.Add(ControlPoints[i + 2][j].Subtract(ControlPoints[i + 1][j].Multiply(2))
                .Add(ControlPoints[i][j]).Multiply(6 * basisV * basisU));
          }
        }
        derivativeVV = tangent;
      }
    }
    return new(point, tangentU, tangentV, derivativeUU, derivativeUV, derivativeVV);
  }

  public override Vector3D Evaluate(double u, double v)
  {
    u = Math.Min(Math.Max(u, 0), 1);
    v = Math.Min(Math.Max(v, 0), 1);
    int n = ControlPoints[0].Count - 1;
    int m = ControlPoints.Count - 1;
    var point = new Vector3D(0, 0, 0);
    for (int i = 0; i <= n; i++)
      for (int j = 0; j <= m; j++)
      {
        double basisU = BlendingFunctions.BernsteinBasis(i, n, u);
        double basisV = BlendingFunctions.BernsteinBasis(j, m, v);
        point = point.Add(ControlPoints[i][j].Multiply(basisU * basisV));
      }
    return point;
  }

  public override (Vector3D Normal, Vector3D TangentU, Vector3D TangentV) CalculateNormal(double u, double v)
  {
    u = Math.Min(Math.Max(u, 0), 1);
    v = Math.Min(Math.Max(v, 0), 1);
    var sample = EvaluateBernstein(u, v, SurfaceDerivativeOrder.First, includePosition: false);
    return (sample.Normal, sample.TangentU, sample.TangentV);
  }

  public override void GetBorderCurves()
  {
    StartEdgeCurveU ??= new GeneralBezierCurve(ControlPoints[0]);
    EndEdgeCurveU ??= new GeneralBezierCurve(ControlPoints[^1]);
    var transposed = TransposeGrid(ControlPoints);
    StartEdgeCurveV ??= new GeneralBezierCurve(transposed[0]);
    EndEdgeCurveV ??= new GeneralBezierCurve(transposed[^1]);
  }

  public override List<Vector4D> GetIsoparametricCurveControlPoints(double fixedParam, char direction)
  {
    fixedParam = Math.Min(Math.Max(fixedParam, 0), 1);
    int n = ControlPoints.Count - 1;
    int m = ControlPoints[0].Count - 1;
    var points = new List<Vector3D>();
    if (direction == 'v')
    {
      for (int i = 0; i <= n; i++)
      {
        var point = new Vector3D(0, 0, 0);
        for (int j = 0; j <= m; j++)
          point = point.Add(ControlPoints[i][j].Multiply(BlendingFunctions.BernsteinBasis(j, m, fixedParam)));
        points.Add(point);
      }
    }
    else if (direction == 'u')
    {
      for (int j = 0; j <= m; j++)
      {
        var point = new Vector3D(0, 0, 0);
        for (int i = 0; i <= n; i++)
          point = point.Add(ControlPoints[i][j].Multiply(BlendingFunctions.BernsteinBasis(i, n, fixedParam)));
        points.Add(point);
      }
    }
    return points.Select(p => p.ToVector4D(1)).ToList();
  }

  // TODO: Source passes 'u' when fixing v, and 'v' when fixing u.
  public override CurveBase GetIsoParametricCurveInU(double v)
      => new GeneralBezierCurve(GetIsoparametricCurveControlPoints(v, 'u').Select(p => p.ToVector3D()).ToList());
  public override CurveBase GetIsoParametricCurveInV(double u)
      => new GeneralBezierCurve(GetIsoparametricCurveControlPoints(u, 'v').Select(p => p.ToVector3D()).ToList());
}
