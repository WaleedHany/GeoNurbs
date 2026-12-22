using GeoNurbs.Geometry.Curves;
using GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections.SurfaceToCurveIntersection;
using GeoNurbs.Geometry.Vectors;
using RationalBezierPatch = GeoNurbs.Geometry.Surfaces.NURBSSurfaceBase.RationalBezierPatch;

namespace GeoNurbs.Geometry.Surfaces;

public abstract partial class SurfaceBase
{
  /// <summary>Extract only knot rectangles whose corners may miss an extremum and whose hull can meet the target.</summary>
  /// <remarks>Bounds are specific to this solve. Without a certified target hull, retain every ambiguous span.</remarks>
  private static IEnumerable<RationalBezierPatch> ExtractAmbiguousPatches(NURBSSurfaceBase surface,
      SurfaceBase? other, CurveBase? curve, double padding)
  {
    SampleBounds target = default;
    var second = other as NURBSSurfaceBase;
    bool bounded = second != null && TryGetGridContactHull(second, out target);
    if (curve != null && CurveBase.TryGetCurveControlHull(curve, padding, out var min, out var max))
    {
      target = new(min, max);
      bounded = true;
    }

    List<SampleBounds>? targetSpans = null;
    int p = surface.DegreeU, q = surface.DegreeV;
    var work = new Vector4D[1 + Math.Max(p, q)];
    var strip = new Vector4D[q + 1, p + 1];
    foreach (var (u, v) in NonemptyKnotSpans(surface))
    {
      if (HasMonotoneCoordinates(surface, u, v)) continue;
      if (bounded)
      {
        var hull = SpanControlBounds(surface, u, v);
        if (!target.Overlaps(hull)) continue;
        if (second != null)
        {
          if (targetSpans is null)
          {
            targetSpans = new();
            foreach (var (i, j) in NonemptyKnotSpans(second))
              targetSpans.Add(SpanControlBounds(second, i, j));
          }
          if (!OverlapsAnySpan(hull, targetSpans)) continue;
        }
      }

      // Extract in homogeneous coordinates, first along each U row, then each V column.
      for (int j = 0; j <= q; j++)
        for (int k = 0; k <= p; k++)
        {
          for (int i = 0; i <= p; i++) work[i] = surface.ControlPoints4D[v - q + j][u - p + i];
          strip[j, k] = BezierControlOnSpan(work, surface.KnotsU, u, p, k);
        }
      var net = new Vector4D[q + 1, p + 1];
      for (int i = 0; i <= p; i++)
        for (int k = 0; k <= q; k++)
        {
          for (int j = 0; j <= q; j++) work[j] = strip[j, i];
          net[k, i] = BezierControlOnSpan(work, surface.KnotsV, v, q, k);
        }
      yield return new(surface.KnotsU[u], surface.KnotsU[u + 1], surface.KnotsV[v], surface.KnotsV[v + 1], net);
    }
  }

  /// <summary>Control k is the spline blossom with degree-k left endpoints followed by k right endpoints.</summary>
  private static Vector4D BezierControlOnSpan(Vector4D[] work, List<double> knots, int span, int degree, int k)
  {
    for (int level = 1; level <= degree; level++)
    {
      double t = knots[level <= degree - k ? span : span + 1];
      for (int j = degree; j >= level; j--)
      {
        int i = span - degree + j;
        double alpha = (t - knots[i]) / (knots[i + degree - level + 1] - knots[i]);
        work[j] = (1 - alpha) * work[j - 1] + alpha * work[j];
      }
    }
    return work[degree];
  }

  private static IEnumerable<(int U, int V)> NonemptyKnotSpans(NURBSSurfaceBase surface)
  {
    for (int u = surface.DegreeU; u < surface.KnotsU.Count - surface.DegreeU - 1; u++)
      for (int v = surface.DegreeV; v < surface.KnotsV.Count - surface.DegreeV - 1; v++)
        if (surface.KnotsU[u] < surface.KnotsU[u + 1] && surface.KnotsV[v] < surface.KnotsV[v + 1])
          yield return (u, v);
  }

  private static SampleBounds SpanControlBounds(NURBSSurfaceBase surface, int u, int v)
  {
    var point = surface.ControlPoints4D[v][u].ToVector3D();
    var box = new SampleBounds(point, point);
    for (int j = v - surface.DegreeV; j <= v; j++)
      for (int i = u - surface.DegreeU; i <= u; i++)
        box = box.Include(surface.ControlPoints4D[j][i].ToVector3D());
    return PadGridContactBounds(box);
  }

  private static bool OverlapsAnySpan(SampleBounds box, List<SampleBounds> spans)
  {
    // Allow one unit of six-decimal rounding per box, as in the subdivision overlap test.
    const double slack = 2e-6;
    foreach (var span in spans)
      if (span.Max.X >= box.Min.X - slack && span.Min.X <= box.Max.X + slack &&
          span.Max.Y >= box.Min.Y - slack && span.Min.Y <= box.Max.Y + slack &&
          span.Max.Z >= box.Min.Z - slack && span.Min.Z <= box.Max.Z + slack) return true;
    return false;
  }

  /// <summary>With equal positive weights, each partial is a nonnegative blend of scaled control differences.
  /// If each coordinate keeps one sign per axis, its extrema on any cell in the span occur at corners.</summary>
  private static bool HasMonotoneCoordinates(NURBSSurfaceBase surface, int u, int v)
  {
    var net = surface.ControlPoints4D;
    int firstU = u - surface.DegreeU, firstV = v - surface.DegreeV;
    int signsU = 0, signsV = 0;
    double weight = net[v][u].W;
    for (int j = firstV; j <= v; j++)
      for (int i = firstU; i <= u; i++)
      {
        var point = net[j][i];
        if (point.W != weight) return false;
        if (i > firstU) signsU |= DifferenceSigns(point, net[j][i - 1]);
        if (j > firstV) signsV |= DifferenceSigns(point, net[j - 1][i]);
        // Align negative XYZ bits with positive XYZ bits to detect a sign reversal.
        if ((signsU & (signsU >> 3)) != 0 || (signsV & (signsV >> 3)) != 0) return false;
      }
    return true;
  }

  private static int DifferenceSigns(Vector4D a, Vector4D b) =>
      (a.X > b.X ? 1 : a.X < b.X ? 8 : 0) |
      (a.Y > b.Y ? 2 : a.Y < b.Y ? 16 : 0) |
      (a.Z > b.Z ? 4 : a.Z < b.Z ? 32 : 0);
}

