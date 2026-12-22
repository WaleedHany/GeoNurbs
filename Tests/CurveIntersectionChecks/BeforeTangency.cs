using GeoNurbs.Geometry.Vectors;

namespace GeoNurbs.Geometry.Curves;

static class BeforeTangency
{
    private const double CurveIntersectionDistanceTolerance = 1e-6;

    /// <summary>Finds verified intersection points in uniformly sampled curve intervals.</summary>
    /// <remarks>
    /// Visits every overlapping leaf pair and caches sampled bounds for this call only.
    /// Sample bounds are not conservative bounds of the continuous curves. Tangencies
    /// outside sampled boxes and overlapping intervals require separate handling.
    /// The tolerance argument is the geometric acceptance and duplicate tolerance.
    /// </remarks>
    public static bool FindIntersectionBySubDivision(CurveBase curve1, CurveBase curve2,
        List<Vector3D> intersections, double tolerance,
        int curve1StartIndex, int curve1EndIndex, int curve2StartIndex, int curve2EndIndex,
        List<(int Curve1StartIndex, int Curve1EndIndex, int Curve2StartIndex, int Curve2EndIndex)> intervals,
        int i = 0)
    {
        if (!double.IsFinite(tolerance) || tolerance <= 0) throw new ArgumentOutOfRangeException(nameof(tolerance));
        ValidateCurveInterval(curve1, curve1StartIndex, curve1EndIndex);
        ValidateCurveInterval(curve2, curve2StartIndex, curve2EndIndex);
        var boxes = new Dictionary<(CurveBase Curve, int Start, int End), CurveIntervalBounds>();
        return Visit(curve1StartIndex, curve1EndIndex, curve2StartIndex, curve2EndIndex);

        CurveIntervalBounds Bounds(CurveBase curve, int start, int end)
        {
            var key = (curve, start, end);
            if (boxes.TryGetValue(key, out var box)) return box;
            var min = curve.Points[start];
            var max = min;
            for (int k = start + 1; k <= end; k++)
            {
                var point = curve.Points[k];
                min = new(Math.Min(min.X, point.X), Math.Min(min.Y, point.Y), Math.Min(min.Z, point.Z));
                max = new(Math.Max(max.X, point.X), Math.Max(max.Y, point.Y), Math.Max(max.Z, point.Z));
            }
            box = new(min, max);
            boxes.Add(key, box);
            return box;
        }

        bool Visit(int a, int b, int c, int d)
        {
            if (a >= b || c >= d || !Bounds(curve1, a, b).Overlaps(Bounds(curve2, c, d), tolerance)) return false;
            bool leaf1 = b - a == 1, leaf2 = d - c == 1;
            if (leaf1 && leaf2)
            {
                var result = RefineCurveIntersection(curve1, a, b, curve2, c, d, tolerance);
                if (result is not { } uv) return false;
                var point = curve1.Evaluate(uv.U1).Add(curve2.Evaluate(uv.U2)).Multiply(.5);
                if (!intersections.Exists(existing => existing.Subtract(point).DistanceSquared() <= tolerance * tolerance))
                {
                    intersections.Add(point);
                    intervals.Add((a, b, c, d));
                }
                return true;
            }
            // Split only non-leaf intervals; never stop visiting siblings after a hit.
            int m1 = (a + b) / 2, m2 = (c + d) / 2;
            if (leaf1) return Visit(a, b, c, m2) | Visit(a, b, m2, d);
            if (leaf2) return Visit(a, m1, c, d) | Visit(m1, b, c, d);
            return Visit(a, m1, c, m2) | Visit(a, m1, m2, d)
                | Visit(m1, b, c, m2) | Visit(m1, b, m2, d);
        }
    }

    /// <summary>Refines two curve parameters within their sampled intervals, verifying the positional gap.</summary>
    /// <remarks>
    /// Solves [C1'(u), -C2'(v)] delta = C2(v)-C1(u) by two-column QR,
    /// followed by bounded backtracking. A stalled update is not accepted as an intersection.
    /// Rank-deficient tangency and overlap recovery are not implemented by this corrector.
    /// </remarks>
    public static (double U1, double U2)? PreciseIntersection(CurveBase curve1, int curve1Start, int curve1End,
        CurveBase curve2, int curve2Start, int curve2End)
    {
        ValidateCurveInterval(curve1, curve1Start, curve1End);
        ValidateCurveInterval(curve2, curve2Start, curve2End);
        return RefineCurveIntersection(curve1, curve1Start, curve1End,
            curve2, curve2Start, curve2End, CurveIntersectionDistanceTolerance);
    }

    private static (double U1, double U2)? RefineCurveIntersection(CurveBase first, int start1, int end1,
        CurveBase second, int start2, int end2, double tolerance)
    {
        double lo1 = (double)start1 / (first.Points.Count - 1), hi1 = (double)end1 / (first.Points.Count - 1);
        double lo2 = (double)start2 / (second.Points.Count - 1), hi2 = (double)end2 / (second.Points.Count - 1);
        // Prefer an already coincident sampled endpoint. At tangency, a small
        // positional gap alone can otherwise stop noticeably away from the contact.
        for (int endpointIndex1 = 0; endpointIndex1 < 2; endpointIndex1++)
            for (int endpointIndex2 = 0; endpointIndex2 < 2; endpointIndex2++)
            {
                int index1 = endpointIndex1 == 0 ? start1 : end1;
                int index2 = endpointIndex2 == 0 ? start2 : end2;
                if (first.Points[index1].Subtract(second.Points[index2]).DistanceSquared() <= 1e-24)
                {
                    double endpoint1 = (double)index1 / (first.Points.Count - 1);
                    double endpoint2 = (double)index2 / (second.Points.Count - 1);
                    if (first.Evaluate(endpoint1).Subtract(second.Evaluate(endpoint2)).DistanceSquared() <= tolerance * tolerance)
                        return (endpoint1, endpoint2);
                }
            }
        double u = (lo1 + hi1) * .5, v = (lo2 + hi2) * .5;
        var p1 = first.Evaluate(u);
        var p2 = second.Evaluate(v);
        double toleranceSquared = tolerance * tolerance;
        for (int iteration = 0; iteration < 50; iteration++)
        {
            var residual = p2.Subtract(p1);
            double error = residual.DistanceSquared();
            if (!double.IsFinite(error)) return null;
            if (error <= toleranceSquared) return (u, v);
            if (!TrySolveCurveParameterCorrection(first.CalculateTangent(u), second.CalculateTangent(v).Negate(),
                residual, out double du, out double dv)) return null;
            bool accepted = false;
            for (double damping = 1; damping >= 1.0 / 1024; damping *= .5)
            {
                double nextU = Math.Clamp(u + damping * du, lo1, hi1);
                double nextV = Math.Clamp(v + damping * dv, lo2, hi2);
                if (nextU == u && nextV == v) continue;
                var next1 = first.Evaluate(nextU);
                var next2 = second.Evaluate(nextV);
                double nextError = next2.Subtract(next1).DistanceSquared();
                if (!double.IsFinite(nextError) || nextError >= error) continue;
                // Carry accepted positions forward rather than evaluating them again.
                u = nextU; v = nextV; p1 = next1; p2 = next2;
                if (nextError <= toleranceSquared) return (u, v);
                accepted = true;
                break;
            }
            if (!accepted) return null;
        }
        return null;
    }

    /// <summary>Solves a three-equation, two-unknown least-squares system without forming an inverse.</summary>
    private static bool TrySolveCurveParameterCorrection(Vector3D a, Vector3D b, Vector3D rhs,
        out double first, out double second)
    {
        first = second = 0;
        // Scale each column so the rank test is independent of parameter speed.
        double lengthA = a.Norm(), lengthB = b.Norm();
        if (!double.IsFinite(lengthA) || !double.IsFinite(lengthB) || lengthA <= 0 || lengthB <= 0) return false;
        var q1 = a.Multiply(1 / lengthA);
        var unitB = b.Multiply(1 / lengthB);
        double r12 = q1.DotProduct(unitB);
        var perpendicular = unitB.Subtract(q1.Multiply(r12));
        // Reorthogonalize to reduce cancellation for nearly parallel tangents.
        double correction = q1.DotProduct(perpendicular);
        perpendicular = perpendicular.Subtract(q1.Multiply(correction));
        r12 += correction;
        double r22 = perpendicular.Norm();
        if (!double.IsFinite(r22) || r22 <= 1e-12) return false;
        double y2 = perpendicular.Multiply(1 / r22).DotProduct(rhs) / r22;
        first = (q1.DotProduct(rhs) - r12 * y2) / lengthA;
        second = y2 / lengthB;
        return double.IsFinite(first) && double.IsFinite(second);
    }

    /// <summary>Checks the maximum sampled distance from the interval's endpoint chord.</summary>
    /// <remarks>This is a sampled flatness test, not a certified bound between samples.</remarks>
    public static bool IsFlatEnough(CurveBase curve, int startIndex, int endIndex, double threshold)
    {
        ValidateCurveInterval(curve, startIndex, endIndex);
        if (!double.IsFinite(threshold) || threshold < 0) throw new ArgumentOutOfRangeException(nameof(threshold));
        var start = curve.Points[startIndex];
        var chord = curve.Points[endIndex].Subtract(start);
        double lengthSquared = chord.DistanceSquared(), limit = threshold * threshold;
        for (int k = startIndex + 1; k < endIndex; k++)
        {
            var offset = curve.Points[k].Subtract(start);
            double t = lengthSquared > 0 ? Math.Clamp(offset.DotProduct(chord) / lengthSquared, 0, 1) : 0;
            double error = offset.Subtract(chord.Multiply(t)).DistanceSquared();
            if (!double.IsFinite(error) || error > limit) return false;
        }
        return true;
    }

    private static void ValidateCurveInterval(CurveBase curve, int start, int end)
    {
        ArgumentNullException.ThrowIfNull(curve);
        if (curve.Points.Count < 2 || start < 0 || end >= curve.Points.Count || end < start)
            throw new ArgumentOutOfRangeException(nameof(start), "A valid interval in a uniform [0,1] sample list is required.");
    }

    private readonly record struct CurveIntervalBounds(Vector3D Min, Vector3D Max)
    {
        public bool Overlaps(CurveIntervalBounds other, double tolerance) =>
            Min.X <= other.Max.X + tolerance && Max.X + tolerance >= other.Min.X &&
            Min.Y <= other.Max.Y + tolerance && Max.Y + tolerance >= other.Min.Y &&
            Min.Z <= other.Max.Z + tolerance && Max.Z + tolerance >= other.Min.Z;
    }
}
