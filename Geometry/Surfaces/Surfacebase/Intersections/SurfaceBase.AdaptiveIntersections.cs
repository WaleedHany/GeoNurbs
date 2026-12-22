using System.Diagnostics;
using GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections;
using GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections.Marching;
using GeoNurbs.Geometry.Vectors;
using Math = System.Math;

namespace GeoNurbs.Geometry.Surfaces;

public sealed record AdaptiveSurfaceIntersectionResult(
    List<SurfaceIntersection> Intersections, int PatchPairsVisited, int IntersectionRefinementAttempts,
    int InitialIntersectionPointsFound, int IntersectionSearchSurfaceEvaluations, int UnresolvedPatchPairs)
{
  public AdaptiveIntersectionDiagnostics Diagnostics { get; init; } = new();
}

public abstract partial class SurfaceBase
{
  /// <summary>
  /// Experimental initial intersection point search for positive-weight NURBS on [0,1].
  /// Samples rank patch pairs; only conservative boxes prune.
  /// An initial intersection point in a terminal pair does not certify that every component was found.
  /// The refinement depth is per axis; pass bisect: true to compare one-direction splits.
  /// Pass a flatness tolerance to require flatter patches before refining an intersection estimate.
  /// </summary>
  public static AdaptiveSurfaceIntersectionResult FindSurfaceIntersectionsAdaptive(
      NURBSSurfaceBase surface1, NURBSSurfaceBase surface2, int samplesPerPatch = 6,
      double intersectionSearchBoxDiagonal = 1.0, int maxDepth = 7, int maxPatchPairs = 25000, bool fitCurves = true,
      bool bisect = false, double? flatnessTolerance = null, MarchingSettings? marchingSettings = null)
      => FindSurfaceIntersectionsAdaptiveCore(surface1, surface2, samplesPerPatch, intersectionSearchBoxDiagonal, maxDepth,
          maxPatchPairs, fitCurves, bisect, flatnessTolerance, useBezierBounds: false, marchingSettings);

  private static AdaptiveSurfaceIntersectionResult FindSurfaceIntersectionsAdaptiveCore(
      NURBSSurfaceBase surface1, NURBSSurfaceBase surface2, int samplesPerPatch, double intersectionSearchBoxDiagonal,
      int maxDepth, int maxPatchPairs, bool fitCurves, bool bisect, double? flatnessTolerance, bool useBezierBounds, MarchingSettings? marchingSettings = null)
  {
    if (marchingSettings is not null) ValidateMarchSettings(marchingSettings);
    if (samplesPerPatch < 4 || samplesPerPatch > 64) throw new ArgumentOutOfRangeException(nameof(samplesPerPatch));
    if (!double.IsFinite(intersectionSearchBoxDiagonal) || intersectionSearchBoxDiagonal <= 0) throw new ArgumentOutOfRangeException(nameof(intersectionSearchBoxDiagonal));
    if (flatnessTolerance is double limit && (!double.IsFinite(limit) || limit <= 0))
      throw new ArgumentOutOfRangeException(nameof(flatnessTolerance));
    if (maxDepth < 0 || maxDepth > 20) throw new ArgumentOutOfRangeException(nameof(maxDepth));
    if (maxPatchPairs <= 0) throw new ArgumentOutOfRangeException(nameof(maxPatchPairs));
    var diagnostics = new AdaptiveIntersectionDiagnostics { FlatnessTolerance = flatnessTolerance };
    long searchStart = Stopwatch.GetTimestamp();
    var bezierDiagnostics = useBezierBounds ? diagnostics : null;
    bool useDerivativeBounds = !useBezierBounds || bisect || flatnessTolerance.HasValue;
    var first = new AdaptivePatchSource(surface1, samplesPerPatch, bezierDiagnostics, useDerivativeBounds);
    var second = new AdaptivePatchSource(surface2, samplesPerPatch, bezierDiagnostics, useDerivativeBounds);
    var pending = new Stack<(AdaptivePatch A, AdaptivePatch B)>();
    pending.Push((first.Root(), second.Root()));
    var initialIntersectionPoints = new List<SurfaceIntersectionPoint>();
    var initialIntersectionPointKeys = new HashSet<(double, double, double, double)>();
    var refinement = new AdaptiveRefinementWorkspace();
    int visited = 0, attempts = 0, unresolved = 0;
    while (pending.Count > 0 && visited < maxPatchPairs)
    {
      var (a, b) = pending.Pop();
      visited++;
      if (!a.Hull.Overlaps(b.Hull)) { diagnostics.ControlBoxRejections++; continue; }
      if (!a.IsSingleSpan || !b.IsSingleSpan)
      {
        SplitPair(!a.IsSingleSpan && (b.IsSingleSpan || a.SpanCount >= b.SpanCount));
        continue;
      }
      var boxA = a.Box;
      var boxB = b.Box;
      if (useBezierBounds) diagnostics.BezierBoxTests++;
      if (!boxA.Overlaps(boxB))
      {
        if (useBezierBounds) diagnostics.BezierBoxRejections++;
        else diagnostics.PaddedBoxRejections++;
        continue;
      }
      bool canSplitA = a.CanSplit(maxDepth, bisect);
      bool canSplitB = b.CanSplit(maxDepth, bisect);
      double diagonalA = boxA.Diagonal;
      double diagonalB = boxB.Diagonal;
      bool smallA = diagonalA <= intersectionSearchBoxDiagonal;
      bool smallB = diagonalB <= intersectionSearchBoxDiagonal;
      bool atDepthLimit = !canSplitA && !canSplitB;
      // Flatness guides subdivision; it never rejects an overlapping pair.
      bool refineA = false, refineB = false;
      if (smallA && smallB && !atDepthLimit && flatnessTolerance is double tolerance)
      {
        refineA = a.FlatnessBound > tolerance;
        refineB = b.FlatnessBound > tolerance;
      }
      if (refineA || refineB) diagnostics.PairsDeferredForFlatness++;
      if ((smallA && smallB && !refineA && !refineB) || atDepthLimit)
      {
        bool found = initialIntersectionPoints.Any(initialIntersectionPoint => a.Contains(initialIntersectionPoint.U1, initialIntersectionPoint.V1) && b.Contains(initialIntersectionPoint.U2, initialIntersectionPoint.V2));
        if (!found)
        {
          attempts++;
          var initialIntersectionPoint = FindAdaptiveInitialIntersectionPoint(a, b, diagnostics, refinement);
          if (initialIntersectionPoint != null)
          {
            found = true;
            var key = (Math.Round(initialIntersectionPoint.U1, 8), Math.Round(initialIntersectionPoint.V1, 8),
                Math.Round(initialIntersectionPoint.U2, 8), Math.Round(initialIntersectionPoint.V2, 8));
            if (initialIntersectionPointKeys.Add(key)) initialIntersectionPoints.Add(initialIntersectionPoint);
          }
        }
        if (found) continue;
        if (atDepthLimit) { unresolved++; continue; }
      }
      bool splitFirst = canSplitA && (!canSplitB || diagonalA >= diagonalB);
      if (canSplitA && canSplitB && (refineA || refineB))
        splitFirst = refineA && (!refineB || a.FlatnessBound >= b.FlatnessBound);
      SplitPair(splitFirst);

      void SplitPair(bool splitFirst)
      {
        var patch = splitFirst ? a : b;
        var children = patch.Split(maxDepth, bisect);
        if (patch.IsSingleSpan)
        {
          if (children[0].DepthU > patch.DepthU) diagnostics.USplits++;
          if (children[0].DepthV > patch.DepthV) diagnostics.VSplits++;
        }
        var other = splitFirst ? b : a;
        int deferredChildren = 0;
        if (other.IsSingleSpan)
        {
          long orderingStart = Stopwatch.GetTimestamp();
          long previousBezierTicks = diagnostics.BezierBoundsTicks;
          // CheckSegmentsBoundingBoxIntersection sampled overlaps first, but leave all decisions to
          // the conservative boxes on the next pass through the loop.
          for (int i = 0; i < children.Length; i++)
          {
            var child = children[i];
            if (!child.IsSingleSpan || !child.Hull.Overlaps(other.Hull) ||
                !child.Box.Overlaps(other.Box) ||
                !child.SampledBox().Overlaps(other.SampledBox()))
              deferredChildren |= 1 << i;
          }
          diagnostics.SampleOrderingTicks += Stopwatch.GetTimestamp() - orderingStart
              - (diagnostics.BezierBoundsTicks - previousBezierTicks);
        }
        // Push deferred children first and reverse each group for stack traversal.
        if (deferredChildren != 0)
          for (int i = children.Length - 1; i >= 0; i--)
            if ((deferredChildren & (1 << i)) != 0)
              pending.Push(splitFirst ? (children[i], b) : (a, children[i]));
        for (int i = children.Length - 1; i >= 0; i--)
          if ((deferredChildren & (1 << i)) == 0)
            pending.Push(splitFirst ? (children[i], b) : (a, children[i]));
      }
    }
    diagnostics.PairsUnresolvedAtDepthLimit = unresolved;
    diagnostics.PairsQueuedAtLimit = pending.Count;
    diagnostics.InitialIntersectionSearchTicks = Stopwatch.GetTimestamp() - searchStart;
    var traces = TraceSurfaceIntersectionsFromInitialPoints(surface1, surface2, initialIntersectionPoints, diagnostics, marchingSettings);
    return new(traces, visited, attempts, initialIntersectionPoints.Count, first.Evaluations + second.Evaluations, unresolved + pending.Count)
    { Diagnostics = diagnostics };
  }

  private sealed class AdaptiveRefinementWorkspace
  {
    public readonly Dictionary<(double U, double V), Vector3D> FirstPoints = new();
    public readonly Dictionary<(double U, double V), Vector3D> SecondPoints = new();
    public readonly HashSet<(double U1, double V1, double U2, double V2)> Trials = new();
    public readonly double[,] Jacobian = new double[3, 3];
    public readonly double[] RightHandSide = new double[3];
    public readonly double[] NewtonStep = new double[3];
    public readonly double[] ColumnScale = new double[3];
  }

  /// <summary>Refines the patch-center UV estimate into a verified initial intersection point; returns null on failure.</summary>
  private static SurfaceIntersectionPoint? FindAdaptiveInitialIntersectionPoint(AdaptivePatch a, AdaptivePatch b,
      AdaptiveIntersectionDiagnostics diagnostics, AdaptiveRefinementWorkspace workspace)
  {
    long estimateSetupStart = Stopwatch.GetTimestamp();
    double[] initialEstimateParameters = { (a.U0 + a.U1) * .5, (a.V0 + a.V1) * .5, (b.U0 + b.U1) * .5, (b.V0 + b.V1) * .5 };
    diagnostics.InitialEstimateSetupTicks += Stopwatch.GetTimestamp() - estimateSetupStart;
    int iterations = 0, trialSteps = 0;
    long refinementStart = Stopwatch.GetTimestamp();
    // Reuse storage across attempts; evaluations are cached only for this refinement.
    workspace.FirstPoints.Clear();
    workspace.SecondPoints.Clear();
    var initialIntersectionPoint = Refine(initialEstimateParameters);
    (initialIntersectionPoint is null ? diagnostics.FailedRefinements : diagnostics.SuccessfulRefinements)
        .Record(Stopwatch.GetTimestamp() - refinementStart, iterations, trialSteps);
    return initialIntersectionPoint;

    Vector3D PointAt(AdaptivePatch patch, Dictionary<(double, double), Vector3D> cache, double u, double v)
    {
      var key = (u, v);
      if (cache.TryGetValue(key, out var point))
      {
        diagnostics.RefinementPointEvaluationsReused++;
        return point;
      }
      if (patch.Source.TryGetSample(key, out point))
        diagnostics.RefinementPointEvaluationsReused++;
      else
        point = patch.Source.Evaluate(u, v);
      cache.Add(key, point);
      return point;
    }

    SurfaceIntersectionPoint? Refine(double[] q)
    {
      double[] lower = { a.U0, a.V0, b.U0, b.V0 }, upper = { a.U1, a.V1, b.U1, b.V1 };
      var p1 = PointAt(a, workspace.FirstPoints, q[0], q[1]);
      var p2 = PointAt(b, workspace.SecondPoints, q[2], q[3]);
      for (int iteration = 0; iteration < 20; iteration++)
      {
        var error = p1 - p2;
        double squared = error.DistanceSquared();
        if (!double.IsFinite(squared)) return null;
        if (squared <= 1e-16) return new(q[0], q[1], q[2], q[3], p1);
        iterations++;
        // A rejected trial stays rejected while q and its error are unchanged.
        workspace.Trials.Clear();
        workspace.Trials.Add((q[0], q[1], q[2], q[3]));
        var f1 = a.Source.Surface.CalculateNormal(q[0], q[1]);
        var f2 = b.Source.Surface.CalculateNormal(q[2], q[3]);
        var columns = new[] { f1.TangentU, f1.TangentV, -f2.TangentU, -f2.TangentV };
        var units = columns.Select(column => column.Normalize()).ToArray();
        var candidates = new List<(int I, int J, int K, double Strength)>(4);
        for (int i = 0; i < 2; i++)
          for (int j = i + 1; j < 3; j++)
            for (int k = j + 1; k < 4; k++)
              candidates.Add((i, j, k, Math.Abs(units[i].DotProduct(units[j].CrossProduct(units[k])))));
        bool improved = false;
        // Fix one parameter and solve a 3x3 system. Change which
        // parameter stays fixed if the first step hits a patch edge.
        foreach (var (i, j, k, strength) in candidates.OrderByDescending(c => c.Strength))
        {
          if (strength < 1e-12) break;
          var x = columns[i]; var y = columns[j]; var z = columns[k];
          // To restore the original allocation path, replace the buffer setup
          // and in-place solve below with this call.
          // if (!SolveLinearSystem(new double[,] { { x.X, y.X, z.X }, { x.Y, y.Y, z.Y }, { x.Z, y.Z, z.Z } },
          //     new[] { -error.X, -error.Y, -error.Z }, out var delta)) continue;

          var jacobian = workspace.Jacobian;
          jacobian[0, 0] = x.X; jacobian[0, 1] = y.X; jacobian[0, 2] = z.X;
          jacobian[1, 0] = x.Y; jacobian[1, 1] = y.Y; jacobian[1, 2] = z.Y;
          jacobian[2, 0] = x.Z; jacobian[2, 1] = y.Z; jacobian[2, 2] = z.Z;
          var rhs = workspace.RightHandSide;
          rhs[0] = -error.X;
          rhs[1] = -error.Y;
          rhs[2] = -error.Z;
          var delta = workspace.NewtonStep;
          if (!TrySolveLinearSystemByGaussianElimination(jacobian, rhs, delta, workspace.ColumnScale)) continue;

          var trial = (double[])q.Clone();
          for (double scale = 1; scale >= 1.0 / 32; scale *= .5)
          {
            trial[i] = Math.Clamp(q[i] + scale * delta[0], lower[i], upper[i]);
            trial[j] = Math.Clamp(q[j] + scale * delta[1], lower[j], upper[j]);
            trial[k] = Math.Clamp(q[k] + scale * delta[2], lower[k], upper[k]);
            if (!workspace.Trials.Add((trial[0], trial[1], trial[2], trial[3])))
            {
              // Leave no-op steps out of the repeated-trial count,
              // since they were already skipped by the old solver.
              if (!trial.SequenceEqual(q)) diagnostics.RepeatedTrialsSkipped++;
              continue;
            }
            trialSteps++;
            var next1 = PointAt(a, workspace.FirstPoints, trial[0], trial[1]);
            var next2 = PointAt(b, workspace.SecondPoints, trial[2], trial[3]);
            if (!((next1 - next2).DistanceSquared() < squared)) continue;
            q = trial; p1 = next1; p2 = next2; improved = true; break;
          }
          if (improved) break;
        }
        if (!improved) return null;
      }
      return (p1 - p2).DistanceSquared() <= 1e-16 ? new(q[0], q[1], q[2], q[3], p1) : null;
    }
  }

  private readonly record struct AdaptiveBox(Vector3D Min, Vector3D Max)
  {
    public double Diagonal => (Max - Min).Norm();
    public AdaptiveBox Include(Vector3D p) => new(
        new(Math.Min(Min.X, p.X), Math.Min(Min.Y, p.Y), Math.Min(Min.Z, p.Z)),
        new(Math.Max(Max.X, p.X), Math.Max(Max.Y, p.Y), Math.Max(Max.Z, p.Z)));
    public AdaptiveBox Expand(Vector3D d) => new(Min - d, Max + d);
    public AdaptiveBox Intersect(AdaptiveBox other) => new(
        new(Math.Max(Min.X, other.Min.X), Math.Max(Min.Y, other.Min.Y), Math.Max(Min.Z, other.Min.Z)),
        new(Math.Min(Max.X, other.Max.X), Math.Min(Max.Y, other.Max.Y), Math.Min(Max.Z, other.Max.Z)));
    public bool Overlaps(AdaptiveBox other) =>
        Min.X <= other.Max.X && other.Min.X <= Max.X &&
        Min.Y <= other.Max.Y && other.Min.Y <= Max.Y &&
        Min.Z <= other.Max.Z && other.Min.Z <= Max.Z;
  }

  private readonly record struct AdaptiveSample(double U, double V, Vector3D Point);

  private sealed partial class AdaptivePatchSource
  {
    public readonly NURBSSurfaceBase Surface;
    public readonly int SamplesPerPatch;
    public readonly AdaptiveIntersectionDiagnostics? BezierDiagnostics;
    public bool UseBezierBounds => BezierDiagnostics is not null;
    public readonly int[] U, V;
    private readonly Dictionary<(double, double), Vector3D> points = new();
    private readonly bool useDerivativeBounds;
    public int Evaluations { get; private set; }

    public AdaptivePatchSource(NURBSSurfaceBase surface, int samplesPerPatch,
        AdaptiveIntersectionDiagnostics? bezierDiagnostics, bool useDerivativeBounds)
    {
      if (surface is null) throw new ArgumentNullException(nameof(surface));
      Surface = surface;
      SamplesPerPatch = samplesPerPatch;
      BezierDiagnostics = bezierDiagnostics;
      this.useDerivativeBounds = useDerivativeBounds;
      U = Spans(surface.KnotsU, surface.DegreeU);
      V = Spans(surface.KnotsV, surface.DegreeV);
      if (surface.ControlPoints4D.Count != surface.KnotsV.Count - surface.DegreeV - 1 ||
          surface.ControlPoints4D.Any(row => row.Count != surface.KnotsU.Count - surface.DegreeU - 1 ||
              row.Any(p => p.W <= 0 || !double.IsFinite(p.W) || !IsVectorFinite(p.ToVector3D()))))
        throw new ArgumentException("Adaptive search requires a finite homogeneous control net with positive weights.");
    }

    private static int[] Spans(List<double> knots, int degree)
    {
      if (degree < 1 || knots.Count < 2 * (degree + 1) ||
          knots[degree] != 0 || knots[^(degree + 1)] != 1 ||
          knots.Any(k => !double.IsFinite(k)) || knots.Zip(knots.Skip(1)).Any(pair => pair.First > pair.Second))
        throw new ArgumentException("Adaptive search requires sorted, normalized NURBS knot vectors and positive degrees.");
      return Enumerable.Range(degree, knots.Count - 2 * degree - 1).Where(i => knots[i] < knots[i + 1]).ToArray();
    }

    public AdaptivePatch Root() => Create(0, U.Length - 1, 0, V.Length - 1);
    public AdaptivePatch Create(int firstU, int lastU, int firstV, int lastV)
    {
      int su = U[firstU], eu = U[lastU], sv = V[firstV], ev = V[lastV];
      var net = Surface.ControlPoints4D;
      var origin = net[sv - Surface.DegreeV][su - Surface.DegreeU].ToVector3D();
      var hull = new AdaptiveBox(origin, origin);
      for (int i = sv - Surface.DegreeV; i <= ev; i++)
        for (int j = su - Surface.DegreeU; j <= eu; j++) hull = hull.Include(net[i][j].ToVector3D());
      double slack = 1e-8 + 1e-12 * Math.Max(hull.Min.Norm(), hull.Max.Norm());
      hull = hull.Expand(new(slack, slack, slack));
      Vector3D? muu = null, mvv = null;
      if (useDerivativeBounds && firstU == lastU && firstV == lastV &&
          CanUseCorners(Surface.KnotsU, Surface.DegreeU, su) && CanUseCorners(Surface.KnotsV, Surface.DegreeV, sv))
      {
        muu = AdaptiveSecondBound(Surface, su, sv, inU: true);
        mvv = AdaptiveSecondBound(Surface, su, sv, inU: false);
      }
      return new(this, firstU, lastU, firstV, lastV, Surface.KnotsU[su], Surface.KnotsU[eu + 1],
          Surface.KnotsV[sv], Surface.KnotsV[ev + 1], hull, muu, mvv, slack, 0, 0);
    }

    private static bool CanUseCorners(List<double> knots, int degree, int span)
        // At a discontinuous right endpoint Evaluate selects the next span.
        => knots[span + 1] == 1 || knots.Count(k => k == knots[span + 1]) <= degree;

    public Vector3D Evaluate(double u, double v) { Evaluations++; return Surface.Evaluate(u, v); }

    public bool TryGetSample((double, double) uv, out Vector3D point) => points.TryGetValue(uv, out point);

    public AdaptiveSample Sample(double u, double v)
    {
      if (!points.TryGetValue((u, v), out var point)) points.Add((u, v), point = Evaluate(u, v));
      return new(u, v, point);
    }
  }

  private sealed partial class AdaptivePatch
  {
    public readonly AdaptivePatchSource Source;
    public readonly double U0, U1, V0, V1;
    public AdaptiveBox Hull => hull;
    public AdaptiveBox Box => box ??= Source.UseBezierBounds ? CalculateBezierBox() : CalculateBox();
    public double FlatnessBound => flatness ??= CalculateFlatness();
    public readonly int DepthU, DepthV;
    private double MidU => U0 + (U1 - U0) * .5;
    private double MidV => V0 + (V1 - V0) * .5;
    private readonly int firstU, lastU, firstV, lastV;
    private readonly AdaptiveBox hull;
    private AdaptiveBox? box;
    private double? flatness;
    private readonly Vector3D? muu, mvv;
    private readonly double slack;
    private AdaptivePatch[]? children;
    private AdaptiveSample[]? samples;
    private AdaptiveBox? sampledBox;
    public bool IsSingleSpan => firstU == lastU && firstV == lastV;
    public long SpanCount => (long)(lastU - firstU + 1) * (lastV - firstV + 1);
    public bool Contains(double u, double v) => u >= U0 && u <= U1 && v >= V0 && v <= V1;

    public AdaptivePatch(AdaptivePatchSource source, int firstU, int lastU, int firstV, int lastV,
        double u0, double u1, double v0, double v1, AdaptiveBox hull, Vector3D? muu, Vector3D? mvv, double slack,
        int depthU, int depthV)
    {
      Source = source; this.firstU = firstU; this.lastU = lastU; this.firstV = firstV; this.lastV = lastV;
      U0 = u0; U1 = u1; V0 = v0; V1 = v1; this.hull = hull; this.muu = muu; this.mvv = mvv; this.slack = slack;
      DepthU = depthU; DepthV = depthV;
    }

    private AdaptiveBox CalculateBox()
    {
      if (muu is { } duu && mvv is { } dvv && IsVectorFinite(duu) && IsVectorFinite(dvv))
      {
        var corners = Source.SamplesPerPatch == 4
            ? (sampledBox ??= CalculateCornerBox())
            : CalculateCornerBox();
        var pad = CornerPadding(duu, dvv);
        var padded = corners.Expand(pad + new Vector3D(slack, slack, slack));
        if (IsVectorFinite(padded.Min) && IsVectorFinite(padded.Max) && padded.Overlaps(hull))
          return hull.Intersect(padded);
      }
      return hull;
    }

    private AdaptiveBox CalculateCornerBox()
    {
      var p = Source.Sample(U0, V0).Point;
      return new AdaptiveBox(p, p).Include(Source.Sample(U1, V0).Point)
          .Include(Source.Sample(U0, V1).Point).Include(Source.Sample(U1, V1).Point);
    }

    private Vector3D CornerPadding(Vector3D duu, Vector3D dvv)
        => duu * ((U1 - U0) * (U1 - U0) / 8) + dvv * ((V1 - V0) * (V1 - V0) / 8);

    private double CalculateFlatness()
    {
      if (muu is not { } duu || mvv is not { } dvv || !IsVectorFinite(duu) || !IsVectorFinite(dvv))
        return double.PositiveInfinity;

      var p = Source.Sample(U0, V0).Point;
      var u = Source.Sample(U1, V0).Point - p;
      var v = Source.Sample(U0, V1).Point - p;
      var diagonal = Source.Sample(U1, V1).Point - p;
      // Use the strongest corner triangle to avoid a nearly zero normal.
      var n = u.CrossProduct(v);
      var candidate = u.CrossProduct(diagonal);
      if (candidate.DistanceSquared() > n.DistanceSquared()) n = candidate;
      candidate = diagonal.CrossProduct(v);
      if (candidate.DistanceSquared() > n.DistanceSquared()) n = candidate;
      double length = n.Norm();
      if (length == 0 || !double.IsFinite(length)) return double.PositiveInfinity;
      n *= 1 / length;
      double cornerError = Math.Max(Math.Abs(n.DotProduct(u)),
          Math.Max(Math.Abs(n.DotProduct(v)), Math.Abs(n.DotProduct(diagonal))));
      // The corner interpolant stays inside the four signed corner
      // distances. Project the componentwise error bounds onto the plane
      // normal to also account for a bulge between those corners.
      var pad = CornerPadding(duu, dvv);
      double bound = cornerError + new Vector3D(Math.Abs(n.X), Math.Abs(n.Y), Math.Abs(n.Z)).DotProduct(pad) + slack;
      return double.IsFinite(bound) ? bound : double.PositiveInfinity;
    }

    private bool CanSplitU(int maxDepth) => DepthU < maxDepth && MidU > U0 && MidU < U1;
    private bool CanSplitV(int maxDepth) => DepthV < maxDepth && MidV > V0 && MidV < V1;
    public bool CanSplit(int maxDepth, bool bisect)
        => bisect ? CanSplitU(maxDepth) || CanSplitV(maxDepth) : CanSplitU(maxDepth) && CanSplitV(maxDepth);

    public AdaptivePatch[] Split(int maxDepth, bool bisect)
    {
      if (children != null) return children;
      if (!IsSingleSpan)
      {
        if (lastU - firstU >= lastV - firstV)
        {
          int mid = firstU + (lastU - firstU) / 2;
          return children = new[] { Source.Create(firstU, mid, firstV, lastV), Source.Create(mid + 1, lastU, firstV, lastV) };
        }
        else
        {
          int mid = firstV + (lastV - firstV) / 2;
          return children = new[] { Source.Create(firstU, lastU, firstV, mid), Source.Create(firstU, lastU, mid + 1, lastV) };
        }
      }
      double u = MidU, v = MidV;
      bool splitU = !bisect || (CanSplitU(maxDepth) && (!CanSplitV(maxDepth) || PreferUSplit()));
      bool splitV = !bisect || !splitU;
      AdaptivePatch Child(double u0, double u1, double v0, double v1)
          => new(Source, firstU, lastU, firstV, lastV, u0, u1, v0, v1, Box, muu, mvv, slack,
              DepthU + (splitU ? 1 : 0), DepthV + (splitV ? 1 : 0))
          { bezierParent = Source.UseBezierBounds ? this : null };
      if (!bisect)
        return children = new[] { Child(U0, u, V0, v), Child(u, U1, V0, v), Child(U0, u, v, V1), Child(u, U1, v, V1) };
      return children = splitU ? new[] { Child(U0, u, V0, V1), Child(u, U1, V0, V1) }
          : new[] { Child(U0, U1, V0, v), Child(U0, U1, v, V1) };
    }

    private bool PreferUSplit()
    {
      var p00 = Source.Sample(U0, V0).Point;
      var p10 = Source.Sample(U1, V0).Point;
      var p01 = Source.Sample(U0, V1).Point;
      var p11 = Source.Sample(U1, V1).Point;
      double extentU = Math.Max((p10 - p00).Norm(), (p11 - p01).Norm());
      double extentV = Math.Max((p01 - p00).Norm(), (p11 - p10).Norm());
      if (extentU > 1.05 * extentV) return true;
      if (extentV > 1.05 * extentU) return false;
      // For similar lengths, favor the axis that contributes more
      // to the current padding. These scores only choose the cut.
      double padU = (muu ?? Vector3D.Zero).Norm() * (U1 - U0) * (U1 - U0);
      double padV = (mvv ?? Vector3D.Zero).Norm() * (V1 - V0) * (V1 - V0);
      return padU > padV || (!(padU < padV) && DepthU <= DepthV);
    }

    public AdaptiveSample[] Samples(int count)
    {
      if (samples != null) return samples;
      samples = new AdaptiveSample[count];
      samples[0] = Source.Sample(U0, V0); samples[1] = Source.Sample(U1, V0);
      samples[2] = Source.Sample(U0, V1); samples[3] = Source.Sample(U1, V1);
      for (int i = 4; i < count; i++)
      {
        // Start at the center, then a staggered sequence of interior points.
        double u = i == 4 ? .5 : ((i - 4) * .6180339887498949) % 1;
        double v = i == 4 ? .5 : ((i - 4) * .4142135623730950) % 1;
        samples[i] = Source.Sample(U0 + (U1 - U0) * u, V0 + (V1 - V0) * v);
      }
      return samples;
    }

    public AdaptiveBox SampledBox()
    {
      if (sampledBox is { } bounds) return bounds;
      // A hull-only patch may reach ordering before a corner box has been built.
      if (Source.SamplesPerPatch == 4) return sampledBox ??= CalculateCornerBox();
      var vertices = Samples(Source.SamplesPerPatch);
      bounds = new(vertices[0].Point, vertices[0].Point);
      foreach (var vertex in vertices) bounds = bounds.Include(vertex.Point);
      sampledBox = bounds;
      return bounds;
    }
  }

  // Bound A, A', A'', W' and W'' in one span by the active homogeneous
  // control points and their derivative controls. Center A to avoid a
  // loose bound merely because the model is far from the origin.
  private static Vector3D AdaptiveSecondBound(NURBSSurfaceBase surface, int spanU, int spanV, bool inU)
  {
    int degree = inU ? surface.DegreeU : surface.DegreeV;
    int transverseDegree = inU ? surface.DegreeV : surface.DegreeU;
    int start = (inU ? spanU : spanV) - degree;
    var knots = inU ? surface.KnotsU : surface.KnotsV;
    int transverseStart = (inU ? spanV : spanU) - transverseDegree;
    Vector4D Control(int i, int j) => inU ? surface.ControlPoints4D[j][i] : surface.ControlPoints4D[i][j];
    var origin = Control(start, transverseStart).ToVector3D();
    Vector4D Centered(int i, int j)
    {
      var p = Control(i, j);
      return new(p.X - origin.X * p.W, p.Y - origin.Y * p.W, p.Z - origin.Z * p.W, p.W);
    }
    Vector4D First(int i, int j) => (Centered(i + 1, j) - Centered(i, j)) *
        (degree / (knots[i + degree + 1] - knots[i + 1]));
    static Vector4D MaxAbs(Vector4D a, Vector4D b) => new(Math.Max(a.X, Math.Abs(b.X)),
        Math.Max(a.Y, Math.Abs(b.Y)), Math.Max(a.Z, Math.Abs(b.Z)), Math.Max(a.W, Math.Abs(b.W)));
    double wMin = double.PositiveInfinity;
    Vector4D pMax = default, d1 = default, d2 = default;
    for (int j = transverseStart; j <= transverseStart + transverseDegree; j++)
    {
      for (int i = start; i <= start + degree; i++)
      {
        var p = Centered(i, j);
        pMax = MaxAbs(pMax, new(p.X / p.W, p.Y / p.W, p.Z / p.W, 0));
        wMin = Math.Min(wMin, p.W);
      }
      for (int i = start; i < start + degree; i++) d1 = MaxAbs(d1, First(i, j));
      for (int i = start; i < start + degree - 1; i++)
        d2 = MaxAbs(d2, (First(i + 1, j) - First(i, j)) *
            ((degree - 1) / (knots[i + degree + 1] - knots[i + 2])));
    }
    double Bound(double p, double first, double second)
        => (second + p * d2.W + 2 * (first + p * d1.W) / wMin * d1.W) / wMin;
    return new(Bound(pMax.X, d1.X, d2.X), Bound(pMax.Y, d1.Y, d2.Y), Bound(pMax.Z, d1.Z, d2.Z));
  }
}
