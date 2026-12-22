using GeoNurbs.Geometry.Curves;
using GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections;
using GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections.Marching;
using GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections.SurfaceToCurveIntersection;
using GeoNurbs.Geometry.Vectors;
using Math = System.Math;
using RationalBezierPatch = GeoNurbs.Geometry.Surfaces.NURBSSurfaceBase.RationalBezierPatch;

namespace GeoNurbs.Geometry.Surfaces;

public abstract partial class SurfaceBase
{
  private static readonly MarchingSettings GridContactSettings = new();

  // Keep the existing UV cells. A control box encloses the surface between
  // samples, so an off-grid tangent contact can survive the second search.
  private static List<SurfaceIntersectionPoint> FindFixedGridContactPoints(NURBSSurfaceBase first, NURBSSurfaceBase second,
      Dictionary<SurfaceBase, SampleBounds[,]>? sharedCells = null)
  {
    var initialIntersectionPoints = new List<SurfaceIntersectionPoint>();
    if (first.Points.Count < 2 || first.Points[0].Count < 2 ||
        second.Points.Count < 2 || second.Points[0].Count < 2 ||
        !TryGetGridContactHull(first, out var hull1) || !TryGetGridContactHull(second, out var hull2) ||
        !hull1.Overlaps(hull2))
      return initialIntersectionPoints;

    var cells = sharedCells ?? new Dictionary<SurfaceBase, SampleBounds[,]>();
    PrepareRecoveryBounds(first, cells);
    if (!ReferenceEquals(first, second)) PrepareRecoveryBounds(second, cells);
    // Start a fresh region cache because recovery uses slightly wider boxes.
    var bounds = new SurfaceToCurveSubdivisionCashe { CellBounds = cells, IsContactRecovery = true };
    FindIntersectionBySubDivision(bounds, first, second, initialIntersectionPoints, 1e-6,
        0, 0, first.Points.Count - 1, first.Points[0].Count - 1,
        0, 0, second.Points.Count - 1, second.Points[0].Count - 1, 0);
    return initialIntersectionPoints;
  }

  /// <summary>After the ordinary pass, widen its cells in place for contact recovery.</summary>
  private static void PrepareRecoveryBounds(NURBSSurfaceBase surface, Dictionary<SurfaceBase, SampleBounds[,]> cells)
  {
    if (!cells.TryGetValue(surface, out var grid))
    {
      cells[surface] = BuildGridContactBounds(surface);
      return;
    }

    // Boundary boxes already include absolute padding. The farthest box corner bounds
    // the scale of every Bezier piece, including cells that straddle a knot.
    for (int u = 0; u < grid.GetLength(0); u++)
      for (int v = 0; v < grid.GetLength(1); v++)
      {
        var (min, max) = grid[u, v];
        var extent = new Vector3D(Math.Max(Math.Abs(min.X), Math.Abs(max.X)),
            Math.Max(Math.Abs(min.Y), Math.Abs(max.Y)), Math.Max(Math.Abs(min.Z), Math.Abs(max.Z)));
        double extra = Math.Max(0, 1e-8 - DefaultCurveSurfaceSettings.BoundsPadding + 1e-12 * extent.Norm());
        var padding = new Vector3D(extra, extra, extra);
        grid[u, v] = new(min - padding, max + padding);
      }
  }

  private static bool TryGetGridContactHull(NURBSSurfaceBase surface, out SampleBounds hull)
  {
    hull = default;
    if (!IsClampedUnitVector(surface.KnotsU, surface.DegreeU) ||
        !IsClampedUnitVector(surface.KnotsV, surface.DegreeV) ||
        surface.ControlPoints4D.Count == 0 || surface.ControlPoints4D[0].Count == 0)
      return false;

    var first = surface.ControlPoints4D[0][0].ToVector3D();
    hull = new(first, first);
    foreach (var row in surface.ControlPoints4D)
      foreach (var control in row)
      {
        var point = control.ToVector3D();
        if (!(control.W > 0) || !double.IsFinite(control.W) || !IsVectorFinite(point)) return false;
        hull = hull.Include(point);
      }
    hull = PadGridContactBounds(hull);
    return true;

    static bool IsClampedUnitVector(List<double> knots, int degree) =>
        degree > 0 && knots.Count >= 2L * (degree + 1) &&
        knots.Take(degree + 1).All(knot => knot == 0) &&
        knots.Skip(knots.Count - degree - 1).All(knot => knot == 1);
  }

  /// <summary>
  /// Bounds each grid cell using certified corners or Bézier controls split at the grid lines.
  /// </summary>
  /// <remarks>
  /// Optional absolute padding is in model units; omitted padding preserves the existing SSI policy. 
  /// A custom grid supplies cell counts and corners without altering surface.Points.
  /// </remarks>
  private static SampleBounds[,] BuildGridContactBounds(NURBSSurfaceBase surface, double? absolutePadding = null, List<List<Vector3D>>? sampleGrid = null,
      SurfaceBase? other = null, CurveBase? curve = null)
  {
    var grid = sampleGrid ?? surface.Points;
    int countU = grid.Count - 1;
    int countV = grid[0].Count - 1;
    var samples = grid as IntersectionGrid;
    var boxes = new SampleBounds[countU, countV];
    for (int u = 0; u < countU; u++)
      for (int v = 0; v < countV; v++)
      {
        var corner = grid[u][v];
        boxes[u, v] = new(corner, corner);
        if (samples is not null)
        {
          var box = CellCornerBounds(grid, u, v);
          var margin = new Vector3D(absolutePadding ?? 0, absolutePadding ?? 0, absolutePadding ?? 0);
          boxes[u, v] = absolutePadding.HasValue ? new(box.Min - margin, box.Max + margin) : PadGridContactBounds(box);
        }
      }

    var patches = samples is null ? surface.DecomposeIntoBezierPatches()
        : ExtractAmbiguousPatches(surface, other, curve, absolutePadding ?? 0);
    foreach (var knotPatch in patches)
      foreach (var (u, strip) in CutAtGridLines(knotPatch, countU, true, samples?.U))
        foreach (var (v, cell) in CutAtGridLines(strip, countV, false, samples?.V))
        {
          var (min, max) = NURBSSurfaceBase.GetBezierPatchBounds(cell);
          // Existing SSI callers keep their policy; curve/surface searches supply
          // an explicit absolute padding in model units.
          var padding = new Vector3D(absolutePadding ?? 0, absolutePadding ?? 0, absolutePadding ?? 0);
          var box = absolutePadding.HasValue ? new SampleBounds(min - padding, max + padding) : PadGridContactBounds(new(min, max));
          boxes[u, v] = boxes[u, v].Include(box.Min).Include(box.Max);
        }
    return boxes;
  }

  private static IEnumerable<(int Index, RationalBezierPatch Patch)> 
    CutAtGridLines(RationalBezierPatch patch, int subdivisions, bool inU, double[]? axis)
  {
    double start = inU ? patch.U0 : patch.V0;
    double end = inU ? patch.U1 : patch.V1;
    for (int index = 0; index < subdivisions; index++)
    {
      double cut = axis?[index + 1] ?? (index + 1.0) / subdivisions;
      if (cut <= start) continue;
      if (cut >= end)
      {
        yield return (index, patch);
        yield break;
      }
      double fraction = (cut - start) / (end - start);
      double represented = start + fraction * (end - start);
      if (!(fraction > 0 && fraction < 1 && represented > start && represented < end))
      {
        // A knot and grid line can be indistinguishable under
        // reparameterization. Bound both cells with the remaining net.
        yield return (index, patch);
        continue;
      }
      var (lower, upper) = NURBSSurfaceBase.SplitBezierPatch(patch, inU, fraction);
      yield return (index, lower);
      patch = upper;
      start = inU ? upper.U0 : upper.V0;
    }
  }

  private static SampleBounds PadGridContactBounds(SampleBounds box)
  {
    double slack = 1e-8 + 1e-12 * Math.Max(box.Min.Norm(), box.Max.Norm());
    var padding = new Vector3D(slack, slack, slack);
    return new(box.Min - padding, box.Max + padding);
  }

  private static SurfaceIntersectionPoint? FindFixedGridContactPoint(SurfaceBase first, SurfaceBase second,
      int u1, int v1, int u2, int v2)
  {
    double[] q =
    {
            (GridU(first.Points, u1) + GridU(first.Points, u1 + 1)) / 2, (GridV(first.Points, v1) + GridV(first.Points, v1 + 1)) / 2,
            (GridU(second.Points, u2) + GridU(second.Points, u2 + 1)) / 2, (GridV(second.Points, v2) + GridV(second.Points, v2 + 1)) / 2
        };
    var candidate = ClassifyTangency(first, second, q[0], q[1], q[2], q[3], angularTolerance: .5);
    // Conservative cell boxes can retain an ordinary intersection missed by sampled boxes.
    if (candidate.Kind == TangencyClassification.Regular)
      return FindFixedGridRegularIntersectionPoint(first, second, u1, v1, u2, v2);
    if (candidate.Kind is TangencyClassification.Crossing or TangencyClassification.IsolatedContact)
    {
      double[] lower = { GridU(first.Points, u1), GridV(first.Points, v1),
                GridU(second.Points, u2), GridV(second.Points, v2) };
      double[] upper = { GridU(first.Points, u1 + 1), GridV(first.Points, v1 + 1),
                GridU(second.Points, u2 + 1), GridV(second.Points, v2 + 1) };
      if (!TryRefineFixedGridTangencyPoint(first, second, q, lower, upper, candidate.Kind))
        // A small loop has a normal match at its centre, but no positional intersection there.
        // Retry ordinary point correction before discarding this conservatively retained cell.
        return candidate.Kind == TangencyClassification.IsolatedContact
          ? FindFixedGridRegularIntersectionPoint(first, second, u1, v1, u2, v2) : null;
      // Marching traces verified crossing directions, or returns the verified isolated contact.
    }
    else if (candidate.Kind != TangencyClassification.RepeatedDirection ||
        !TryFindTangentialIntersection(first, second, q, first.Evaluate(q[0], q[1]), candidate.Directions[0],
            0, GridContactSettings, out _) ||
        ClassifyTangency(first, second, q[0], q[1], q[2], q[3]).Kind != TangencyClassification.RepeatedDirection)
      return null;
    return new(q[0], q[1], q[2], q[3], first.Evaluate(q[0], q[1]));
  }

  /// <summary>Finds a verified regular intersection inside a retained fixed-grid cell pair.</summary>
  /// <remarks>
  /// Reuses the strict shallow-crossing corrector: S1-S2=0 and t.(S1-origin)=0.
  /// Try the cell centre, then quarter offsets in U and V so a loop centre with
  /// parallel normals does not end discovery. Keep the existing tolerances and
  /// require both UV pairs to remain in their original cells before accepting.
  /// These starting guesses do not certify every component in a cell.
  /// </remarks>
  private static SurfaceIntersectionPoint? FindFixedGridRegularIntersectionPoint(SurfaceBase first, SurfaceBase second,
      int u1, int v1, int u2, int v2)
  {
    double[] lower = { GridU(first.Points, u1), GridV(first.Points, v1),
        GridU(second.Points, u2), GridV(second.Points, v2) };
    double[] upper = { GridU(first.Points, u1 + 1), GridV(first.Points, v1 + 1),
        GridU(second.Points, u2 + 1), GridV(second.Points, v2 + 1) };
    for (int attempt = 0; attempt < 5; attempt++)
    {
      double[] q = { (lower[0] + upper[0]) * .5, (lower[1] + upper[1]) * .5,
          (lower[2] + upper[2]) * .5, (lower[3] + upper[3]) * .5 };
      if (attempt > 0)
      {
        int axis = (attempt - 1) / 2;
        double offset = attempt % 2 == 1 ? -.25 : .25;
        q[axis] += offset * (upper[axis] - lower[axis]);
        q[axis + 2] += offset * (upper[axis + 2] - lower[axis + 2]);
      }
      var firstNormal = first.CalculateNormal(q[0], q[1]).Normal.Normalize();
      var secondNormal = second.CalculateNormal(q[2], q[3]).Normal.Normalize();
      var tangent = firstNormal.CrossProduct(secondNormal);
      if (!IsVectorFinite(tangent) || !(tangent.Norm() > GridIntersectionCorrectionSettings.ExactTangencyThreshold)) continue;
      var origin = first.Evaluate(q[0], q[1]);
      if (!CorrectMarchOnConstraintPlane(first, second, q, origin, tangent.Normalize(), 0,
          GridIntersectionCorrectionSettings, out _, verifyShallowConvergence: true)) continue;
      bool insideCells = true;
      for (int k = 0; k < q.Length; k++)
        if (q[k] < lower[k] || q[k] > upper[k]) { insideCells = false; break; }
      if (!insideCells || ClassifyTangency(first, second, q[0], q[1], q[2], q[3]).Kind != TangencyClassification.Regular) continue;
      var point = first.Evaluate(q[0], q[1]);
      var otherPoint = second.Evaluate(q[2], q[3]);
      if (IsVectorFinite(point) && IsVectorFinite(otherPoint)
          && point.GetDistance(otherPoint) <= GridIntersectionCorrectionSettings.DistanceTolerance)
        return new(q[0], q[1], q[2], q[3], point);
    }
    return null;
  }

  /// <summary>
  /// Refines a crossing or isolated-contact estimate inside a fixed-grid cell pair.
  /// Verifies coincident positions, aligned normals and the requested contact classification.
  /// </summary>
  /// <remarks>
  /// Both cases are single tangency locations, rather than a tangential contact line.
  /// Reuse the existing crossing corrector without changing its equations or tolerances.
  /// Solve four conditions: two components of the position gap in a fixed
  /// tangent frame and two components of the oriented unit-normal gap in that
  /// frame. The normal derivatives provide the Newton Jacobian. This corrector
  /// is an implementation construction; the final curvature classification
  /// follows Section 6.4.1 of Shape Interrogation, Equations (6.64)-(6.65).
  /// Always verify the full 3D position and normal gaps, including the omitted
  /// components, before accepting. A nearby normal match alone is insufficient.
  /// No marching direction or station constraint is imposed. The branch dispatcher
  /// traces crossing directions; an isolated contact is retained as one point.
  /// A normal match without the verified full positional gap is never accepted.
  /// </remarks>
  private static bool TryRefineFixedGridTangencyPoint(SurfaceBase first, SurfaceBase second,
      double[] q, double[] lower, double[] upper, TangencyClassification requiredKind)
  {
    var frame = first.CalculateNormal(q[0], q[1]);
    if (!CreateOrthonormalSurfaceFrame(frame, out var x, out var y, out var normal)) return false;
    var normal2 = second.CalculateNormal(q[2], q[3]).Normal.Normalize();
    if (!IsVectorFinite(normal2) || !(normal2.DotProduct(normal2) > 0)) return false;
    double orientation = normal.DotProduct(normal2) < 0 ? -1 : 1;
    double normalScale = Math.Max(1e-6, Math.Max(frame.TangentU.Norm() * (upper[0] - lower[0]),
        frame.TangentV.Norm() * (upper[1] - lower[1])));
    var trial = new double[4];
    var residual = Residual(q);
    for (int iteration = 0; iteration <= GridContactSettings.MaximumNewtonIterations; iteration++)
    {
      if (!IsVectorFinite(residual.Gap) || !IsVectorFinite(residual.NormalGap)) return false;
      if (residual.Gap.Norm() <= 1e-8 && residual.NormalGap.Norm() <= GridContactSettings.ExactTangencyThreshold)
        return ClassifyTangency(first, second, q[0], q[1], q[2], q[3]).Kind == requiredKind;
      if (iteration == GridContactSettings.MaximumNewtonIterations) return false;

      var a = first.EvaluatePointAndDerivatives(q[0], q[1], SurfaceDerivativeOrder.Second);
      var b = second.EvaluatePointAndDerivatives(q[2], q[3], SurfaceDerivativeOrder.Second);
      if (!CalculateSurfaceNormalDerivatives(a.TangentU, a.TangentV, a.DerivativeUU, a.DerivativeUV, a.DerivativeVV, out var au, out var av) ||
          !CalculateSurfaceNormalDerivatives(b.TangentU, b.TangentV, b.DerivativeUU, b.DerivativeUV, b.DerivativeVV, out var bu, out var bv)) return false;
      double[,] jacobian = {
                { x.DotProduct(a.TangentU), x.DotProduct(a.TangentV), -x.DotProduct(b.TangentU), -x.DotProduct(b.TangentV) },
                { y.DotProduct(a.TangentU), y.DotProduct(a.TangentV), -y.DotProduct(b.TangentU), -y.DotProduct(b.TangentV) },
                { x.DotProduct(au), x.DotProduct(av), -orientation*x.DotProduct(bu), -orientation*x.DotProduct(bv) },
                { y.DotProduct(au), y.DotProduct(av), -orientation*y.DotProduct(bu), -orientation*y.DotProduct(bv) }
            };
      double[] rhs = { -x.DotProduct(residual.Gap), -y.DotProduct(residual.Gap),
                -x.DotProduct(residual.NormalGap), -y.DotProduct(residual.NormalGap) };
      if (!SolveLinearSystem(jacobian, rhs, out var delta)) return false;
      double previous = Error(residual);
      bool improved = false;
      for (double damping = 1; damping >= 1.0 / 1024; damping *= .5)
      {
        for (int k = 0; k < 4; k++) trial[k] = Math.Clamp(q[k] + damping * delta[k], lower[k], upper[k]);
        var next = Residual(trial);
        if (!(Error(next) < previous)) continue;
        Array.Copy(trial, q, 4);
        residual = next;
        improved = true;
        break;
      }
      if (!improved) return false;
    }
    return false;

    (Vector3D Gap, Vector3D NormalGap) Residual(double[] uv)
    {
      var n1 = first.CalculateNormal(uv[0], uv[1]).Normal.Normalize();
      var n2 = second.CalculateNormal(uv[2], uv[3]).Normal.Normalize();
      var gap = IsVectorFinite(n1) && IsVectorFinite(n2) && n1.DotProduct(n1) > 0 && n2.DotProduct(n2) > 0
          ? n1 - orientation * n2 : new Vector3D(double.NaN, double.NaN, double.NaN);
      return (first.Evaluate(uv[0], uv[1]) - second.Evaluate(uv[2], uv[3]), gap);
    }

    double Error((Vector3D Gap, Vector3D NormalGap) value) =>
        value.Gap.DistanceSquared() + normalScale * normalScale * value.NormalGap.DistanceSquared();
  }
}