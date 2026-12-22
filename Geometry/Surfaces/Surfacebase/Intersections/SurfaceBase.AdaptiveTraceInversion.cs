using GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections;
using GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections.Marching;
using GeoNurbs.Geometry.Vectors;
using Math = System.Math;

namespace GeoNurbs.Geometry.Surfaces;

public abstract partial class SurfaceBase
{
  // Invert on the raw sampled curve first. Fitted NURBS can drift slightly
  // between samples, so confirm a candidate on the actual surfaces.
  private sealed class AdaptiveTraceInversion
  {
    private static readonly MarchingSettings CorrectionSettings = new() { DistanceTolerance = 1e-9 };
    private readonly List<MarchingPoint> points;
    private readonly bool repeatedContact;
    private readonly Segment[] segments;
    private readonly Vector3D traceMin, traceMax, expandedTraceMin, expandedTraceMax;
    private readonly List<(int Index, double Fraction, double Distance)> candidates = new();
    private readonly record struct Segment(Vector3D Edge, double LengthSquared, double Radius, Vector3D Min, Vector3D Max);

    public AdaptiveTraceInversion(List<MarchingPoint> points, bool repeatedContact)
    {
      this.points = points;
      this.repeatedContact = repeatedContact;
      segments = new Segment[points.Count - 1];
      traceMin = expandedTraceMin = new(double.PositiveInfinity, double.PositiveInfinity, double.PositiveInfinity);
      traceMax = expandedTraceMax = new(double.NegativeInfinity, double.NegativeInfinity, double.NegativeInfinity);
      for (int i = 0; i < segments.Length; i++)
      {
        var a = points[i].Point;
        var b = points[i + 1].Point;
        var edge = b - a;
        double squared = edge.DistanceSquared();
        double radius = Math.Max(1e-6, Math.Sqrt(squared) * .1);
        segments[i] = new(edge, squared, radius,
            new(Math.Min(a.X, b.X), Math.Min(a.Y, b.Y), Math.Min(a.Z, b.Z)),
            new(Math.Max(a.X, b.X), Math.Max(a.Y, b.Y), Math.Max(a.Z, b.Z)));
        var segment = segments[i];
        traceMin = new(Math.Min(traceMin.X, segment.Min.X), Math.Min(traceMin.Y, segment.Min.Y), Math.Min(traceMin.Z, segment.Min.Z));
        traceMax = new(Math.Max(traceMax.X, segment.Max.X), Math.Max(traceMax.Y, segment.Max.Y), Math.Max(traceMax.Z, segment.Max.Z));
        expandedTraceMin = new(Math.Min(expandedTraceMin.X, segment.Min.X-radius), Math.Min(expandedTraceMin.Y, segment.Min.Y-radius), Math.Min(expandedTraceMin.Z, segment.Min.Z-radius));
        expandedTraceMax = new(Math.Max(expandedTraceMax.X, segment.Max.X+radius), Math.Max(expandedTraceMax.Y, segment.Max.Y+radius), Math.Max(expandedTraceMax.Z, segment.Max.Z+radius));
      }
    }

    public bool ContainsInitialIntersectionPoint(SurfaceBase s1, SurfaceBase s2, SurfaceIntersectionPoint initialIntersectionPoint, bool initialPointHasRepeatedTangencyDirection,
        AdaptiveIntersectionDiagnostics diagnostics)
    {
      if (points.Count == 1) return (initialIntersectionPoint.Point - points[0].Point).Norm() <= 1e-6;
      candidates.Clear();
      var p = initialIntersectionPoint.Point;
      for (int i = 0; i < segments.Length; i++)
      {
        var segment = segments[i];
        var r = segment.Radius;
        // Axis rejection is cheaper than projecting onto every segment.
        if (segment.Min.X - p.X > r || p.X - segment.Max.X > r ||
            segment.Min.Y - p.Y > r || p.Y - segment.Max.Y > r ||
            segment.Min.Z - p.Z > r || p.Z - segment.Max.Z > r) continue;
        var a = points[i].Point;
        double t = segment.LengthSquared == 0 ? 0 :
            Math.Clamp((p - a).DotProduct(segment.Edge) / segment.LengthSquared, 0, 1);
        double distance = (p - (a + segment.Edge * t)).Norm();
        if (distance > r) continue;
        if (segment.LengthSquared == 0) return true;
        candidates.Add((i, t, distance));
      }

      candidates.Sort(static (a, b) => a.Distance.CompareTo(b.Distance));
      // Try the closest inversion first. Keep the other candidates in
      // case curvature makes the nearest straight chord a poor guess.
      foreach (var (i, t, _) in candidates)
      {
        var a = points[i];
        var b = points[i + 1];
        var q = new[] { a.U1+t*(b.U1-a.U1), a.V1+t*(b.V1-a.V1),
                    a.U2+t*(b.U2-a.U2), a.V2+t*(b.V2-a.V2) };
        diagnostics.DuplicateCorrectionsAttempted++;
        var tangent = segments[i].Edge.Normalize();
        bool corrected = repeatedContact && initialPointHasRepeatedTangencyDirection
            ? TryFindTangentialIntersection(s1, s2, q, p, tangent, 0, CorrectionSettings, out _)
            : CorrectMarch(s1, s2, q, p, tangent, 0, CorrectionSettings, out _);
        if (corrected && (s1.Evaluate(q[0], q[1]) - p).Norm() <= 1e-6) return true;
      }
      return false;
    }

    /// <summary>
    /// Uses cached segment bounds to locate a matching point for trace filtering.
    /// Confirms position, UV parameters and tangent line on the actual surfaces.
    /// The previous initial-point inversion remains unchanged for rollback.
    /// </summary>
    public bool TryFindCoveredTracePosition(SurfaceBase first, SurfaceBase second, MarchingPoint candidate,
        MarchingSettings settings, out double position, AdaptiveIntersectionDiagnostics? diagnostics = null)
    {
      position = 0;
      if (points.Count == 1) return DoIntersectionPointsMatch(candidate, points[0], settings);
      if (settings.UseTraceBoundsRejection && IsOutsideTraceBounds(candidate.Point, settings)) return false;
      candidates.Clear();
      for (int index = 0; index < segments.Length; index++)
      {
        if (TryProjectOntoTraceSegment(candidate.Point, index, settings, out double fraction, out double distance))
          candidates.Add((index, fraction, distance));
      }
      candidates.Sort(static (a, b) => a.Distance.CompareTo(b.Distance));
      foreach (var (index, fraction, _) in candidates)
        if (TryConfirmIntersectionTraceSegment(first, second, candidate, points[index], points[index + 1],
            fraction, repeatedContact, settings, out double confirmedFraction, diagnostics))
        {
          position = index + confirmedFraction;
          return true;
        }
      return false;
    }

    /// <summary>Encloses every segment using its original radius or the current settings' padding, whichever is larger.</summary>
    private bool IsOutsideTraceBounds(Vector3D point, MarchingSettings settings)
    {
      double padding = settings.ChordTolerance + settings.DuplicateTraceDistanceTolerance;
      // Round outward so a point on a padded edge is not lost to subtraction rounding.
      return point.X < Numeric.BitDecrement(Math.Min(expandedTraceMin.X, traceMin.X-padding)) || point.X > Numeric.BitIncrement(Math.Max(expandedTraceMax.X, traceMax.X+padding)) ||
          point.Y < Numeric.BitDecrement(Math.Min(expandedTraceMin.Y, traceMin.Y-padding)) || point.Y > Numeric.BitIncrement(Math.Max(expandedTraceMax.Y, traceMax.Y+padding)) ||
          point.Z < Numeric.BitDecrement(Math.Min(expandedTraceMin.Z, traceMin.Z-padding)) || point.Z > Numeric.BitIncrement(Math.Max(expandedTraceMax.Z, traceMax.Z+padding));
    }

    /// <summary>Applies the existing padded box and chord-distance tests before surface correction.</summary>
    private bool TryProjectOntoTraceSegment(Vector3D point, int index, MarchingSettings settings,
        out double fraction, out double distance)
    {
      fraction = 0; distance = double.PositiveInfinity;
      var segment = segments[index];
      double radius = Math.Max(segment.Radius, settings.ChordTolerance + settings.DuplicateTraceDistanceTolerance);
      if (segment.Min.X-point.X > radius || point.X-segment.Max.X > radius ||
          segment.Min.Y-point.Y > radius || point.Y-segment.Max.Y > radius ||
          segment.Min.Z-point.Z > radius || point.Z-segment.Max.Z > radius) return false;
      fraction = segment.LengthSquared == 0 ? 0 :
          Math.Clamp((point-points[index].Point).DotProduct(segment.Edge)/segment.LengthSquared, 0, 1);
      distance = point.GetDistance(points[index].Point+fraction*segment.Edge);
      return distance <= radius;
    }

    /// <summary>
    /// Tries the previous segment and its neighbours with the same surface verification.
    /// Closed traces wrap at the seam. Equally close but different positions are ambiguous;
    /// false asks the caller to run the full search. No hint is retained across comparisons.
    /// </summary>
    public bool TryFindNearbyCoveredTracePosition(SurfaceBase first, SurfaceBase second, MarchingPoint candidate,
        double previousPosition, bool closed, MarchingSettings settings, out double position,
        AdaptiveIntersectionDiagnostics? diagnostics = null)
    {
      position = 0;
      if (segments.Length < 3) return false;
      if (settings.UseTraceBoundsRejection && IsOutsideTraceBounds(candidate.Point, settings)) return false;
      int previousIndex = Math.Clamp((int)previousPosition, 0, segments.Length-1);
      candidates.Clear();
      for (int offset = -1; offset <= 1; offset++)
      {
        int index = previousIndex+offset;
        if (closed) index = (index+segments.Length)%segments.Length;
        else if (index < 0 || index >= segments.Length) continue;
        if (TryProjectOntoTraceSegment(candidate.Point, index, settings, out double fraction, out double distance))
          candidates.Add((index, fraction, distance));
      }
      if (candidates.Count == 0) return false;
      candidates.Sort(static (a,b) => a.Distance.CompareTo(b.Distance));
      var best = candidates[0];
      const double segmentPositionTolerance = 1e-3; // Same segment-coordinate tolerance as whole-trace ordering.
      for (int index = 1; index < candidates.Count; index++)
      {
        var other = candidates[index];
        if (other.Distance-best.Distance > settings.DuplicateTraceDistanceTolerance) break;
        double separation = Math.Abs(other.Index+other.Fraction-best.Index-best.Fraction);
        if (closed) separation = Math.Min(separation, segments.Length-separation);
        // Adjacent chords can describe the same shared endpoint; that is not ambiguous.
        if (separation > segmentPositionTolerance) return false;
      }
      if (!TryConfirmIntersectionTraceSegment(first, second, candidate, points[best.Index], points[best.Index+1],
          best.Fraction, repeatedContact, settings, out double confirmedFraction, diagnostics)) return false;
      position = best.Index+confirmedFraction;
      return true;
    }
  }
}
