using System;
using System.Collections.Generic;
using System.Linq;
using GeoNurbs.Geometry.Vectors;
using Math = System.Math;

namespace GeoNurbs.Geometry.Curves.BezierCurves;

public abstract class BezierInterpolationBase : CurveBase
{
    public List<GeneralBezierCurve> Curves { get; set; } = new();

    protected abstract (double SegmentStamp, List<Vector3D> Points) GetSegmentPoints(double timeStamp);
    protected abstract (int SegmentIndex, double SegmentStamp) GetCurveIndex(double timeStamp);
    protected abstract double GetGlobalTimeStamp(double u, int curveIndex);

    /// <summary>Finds the real segment on the selected parameter intervals; t=1 belongs to the last segment at local t=1.</summary>
    protected (int SegmentIndex, double SegmentStamp) FindParameterSegment(double timeStamp)
    {
        timeStamp=Math.Clamp(timeStamp,0,1);
        int index=Knots.BinarySearch(timeStamp);
        if(index<0)index=~index-1;
        index=Math.Clamp(index,0,ControlPoints.Count-2);
        return (index,(timeStamp-Knots[index])/(Knots[index+1]-Knots[index]));
    }

    /// <summary>Computes the Bessel-Overhauser interior derivative with respect to global t.</summary>
    /// <remarks>For neighboring intervals h0,h1 and secants d0,d1, T=(h1*d0+h0*d1)/(h0+h1).</remarks>
    protected Vector3D CalculateNonuniformInteriorTangent(int index)
    {
        double previousWidth=Knots[index]-Knots[index-1],nextWidth=Knots[index+1]-Knots[index];
        var previousSecant=ControlPoints[index].Subtract(ControlPoints[index-1]).Multiply(1/previousWidth);
        var nextSecant=ControlPoints[index+1].Subtract(ControlPoints[index]).Multiply(1/nextWidth);
        return previousSecant.Multiply(nextWidth).Add(nextSecant.Multiply(previousWidth)).Multiply(1/(previousWidth+nextWidth));
    }

    /// <summary>Rejects repeated interpolation points whose zero parameter interval cannot define a segment derivative.</summary>
    protected void ValidatePositiveParameterIntervals()
    {
        if(Knots.Zip(Knots.Skip(1)).Any(pair=>!(pair.Second>pair.First)))
            throw new ArgumentException("Distance-based interpolation requires consecutively distinct points; remove repeated adjacent points.","controlPoints");
    }

    public override Vector3D Evaluate(double timeStamp)
    {
        if (ControlPoints.Count < 4)
            throw new InvalidOperationException("Insufficient control points to calculate tangent vector for a cubic Bezier curve.");
        timeStamp = Math.Max(Math.Min(1, timeStamp), 0);
        var index = GetCurveIndex(timeStamp);
        return Curves[index.SegmentIndex].Evaluate(index.SegmentStamp);
    }

    public override Vector3D CalculateTangent(double timeStamp)
    {
        if (ControlPoints.Count < 4)
            throw new InvalidOperationException("Insufficient control points to calculate tangent vector for a cubic Bezier curve.");
        timeStamp = Math.Max(Math.Min(1, timeStamp), 0);
        var index = GetCurveIndex(timeStamp);
        double intervalWidth=GetGlobalTimeStamp(1,index.SegmentIndex)-GetGlobalTimeStamp(0,index.SegmentIndex);
        // Chain rule: local s=(t-t0)/h, so dC/dt=(dC/ds)/h.
        return Curves[index.SegmentIndex].CalculateTangent(index.SegmentStamp).Multiply(1/intervalWidth);
    }

    public override Vector3D CalculateSecondDerivative(double timeStamp)
    {
        if (ControlPoints.Count < 4)
            throw new InvalidOperationException("Insufficient control points to calculate tangent vector for a cubic Bezier curve.");
        timeStamp = Math.Max(Math.Min(1, timeStamp), 0);
        var index = GetCurveIndex(timeStamp);
        double intervalWidth=GetGlobalTimeStamp(1,index.SegmentIndex)-GetGlobalTimeStamp(0,index.SegmentIndex);
        return Curves[index.SegmentIndex].CalculateSecondDerivative(index.SegmentStamp).Multiply(1/(intervalWidth*intervalWidth));
    }

    /// <summary>Finds a closest point within the requested global parameter interval.</summary>
    /// <param name="point">Point to project onto the curve.</param>
    /// <param name="startU">Start of the search interval, in [0, 1].</param>
    /// <param name="endU">End of the search interval, in [startU, 1].</param>
    /// <param name="tolerance">Positive spatial search tolerance, in model units.</param>
    /// <returns>The evaluated curve point, its global parameter, and squared distance to point.</returns>
    /// <remarks>
    /// Searches every overlapping Bezier segment. A Bezier curve lies inside its control-point
    /// bounding box, so boxes farther away than the current best result can be discarded.
    /// Remaining boxes are bisected until their diagonal is within tolerance or their global
    /// parameters cannot be split further in double precision. No derivative division is needed.
    /// This does not modify the curve or depend on its cached display samples.
    /// </remarks>
    public override (Vector3D PointOnCurve, double U, double Distance) GetPointInversion(
        Vector3D point, double startU = 0, double endU = 1, double tolerance = 1.0e-6)
    {
        if (!IsFiniteInversionPoint(point)) throw new ArgumentException("The point must be finite.", nameof(point));
        if (!double.IsFinite(startU) || startU < 0 || startU > 1)
            throw new ArgumentOutOfRangeException(nameof(startU));
        if (!double.IsFinite(endU) || endU < startU || endU > 1)
            throw new ArgumentOutOfRangeException(nameof(endU));
        if (!double.IsFinite(tolerance) || tolerance <= 0)
            throw new ArgumentOutOfRangeException(nameof(tolerance));
        if (Curves.Count == 0) throw new InvalidOperationException("The curve has no Bezier segments.");

        // Explicit endpoints also cover a zero-width search interval and segment joins.
        double bestU = startU;
        double bestDistanceSquared = Evaluate(startU).Subtract(point).DistanceSquared();
        double endDistanceSquared = Evaluate(endU).Subtract(point).DistanceSquared();
        if (endDistanceSquared < bestDistanceSquared)
        {
            bestU = endU;
            bestDistanceSquared = endDistanceSquared;
        }
        double toleranceSquared = tolerance * tolerance;
        var pending = new Stack<(Vector3D[] Controls, double Start, double End)>();
        for (int segment = 0; segment < Curves.Count && startU < endU; segment++)
        {
            double segmentStart = GetGlobalTimeStamp(0, segment);
            double segmentEnd = GetGlobalTimeStamp(1, segment);
            if (!double.IsFinite(segmentStart) || !double.IsFinite(segmentEnd) || segmentEnd < segmentStart)
                throw new InvalidOperationException("Bezier segment parameter intervals must be finite and nondecreasing.");
            // Some source subclasses keep an extra endpoint-only segment at global U=1.
            if (segmentEnd == segmentStart) continue;
            double overlapStart = Math.Max(startU, segmentStart);
            double overlapEnd = Math.Min(endU, segmentEnd);
            if (overlapEnd <= overlapStart) continue;
            var controls = Curves[segment].ControlPoints.ToArray();
            if (controls.Length < 2 || controls.Any(control => !IsFiniteInversionPoint(control)))
                throw new InvalidOperationException("Bezier control points must be finite and define a segment.");
            double localStart = Math.Clamp((overlapStart - segmentStart) / (segmentEnd - segmentStart), 0, 1);
            double localEnd = Math.Clamp((overlapEnd - segmentStart) / (segmentEnd - segmentStart), 0, 1);
            controls = RestrictInversionControlPoints(controls, localStart, localEnd);
            // Keep segment endpoints as candidates before any bounding-box rejection.
            foreach (double parameter in new[] { overlapStart, overlapEnd })
            {
                double squared = Evaluate(parameter).Subtract(point).DistanceSquared();
                if (squared < bestDistanceSquared) { bestU = parameter; bestDistanceSquared = squared; }
            }
            pending.Push((controls, overlapStart, overlapEnd));
        }

        while (pending.Count > 0 && bestDistanceSquared > 0)
        {
            var interval = pending.Pop();
            var bounds = GetInversionControlBounds(interval.Controls, point);
            if (bounds.DistanceSquared >= bestDistanceSquared) continue;
            double middle = interval.Start + (interval.End - interval.Start) * .5;
            if (middle == interval.Start || middle == interval.End) continue;
            // Reevaluate through the public parameter mapping so the returned tuple stays consistent.
            double middleDistanceSquared = Evaluate(middle).Subtract(point).DistanceSquared();
            if (middleDistanceSquared < bestDistanceSquared)
            {
                bestU = middle;
                bestDistanceSquared = middleDistanceSquared;
            }
            if (bounds.DiagonalSquared <= toleranceSquared) continue;
            var halves = SplitInversionControlPoints(interval.Controls, .5);
            double leftDistance = GetInversionControlBounds(halves.Left, point).DistanceSquared;
            double rightDistance = GetInversionControlBounds(halves.Right, point).DistanceSquared;
            // Visit the nearer child first to improve the upper bound sooner.
            if (leftDistance <= rightDistance)
            {
                if (rightDistance < bestDistanceSquared) pending.Push((halves.Right, middle, interval.End));
                if (leftDistance < bestDistanceSquared) pending.Push((halves.Left, interval.Start, middle));
            }
            else
            {
                if (leftDistance < bestDistanceSquared) pending.Push((halves.Left, interval.Start, middle));
                if (rightDistance < bestDistanceSquared) pending.Push((halves.Right, middle, interval.End));
            }
        }
        var pointOnCurve = Evaluate(bestU);
        double distanceSquared = pointOnCurve.Subtract(point).DistanceSquared();
        if (!IsFiniteInversionPoint(pointOnCurve) || !double.IsFinite(distanceSquared))
            throw new InvalidOperationException("Point inversion did not produce a finite result.");
        return (pointOnCurve, bestU, distanceSquared);
    }

    /// <summary>Checks coordinates before using them in spatial bounds.</summary>
    private static bool IsFiniteInversionPoint(Vector3D point)
        => double.IsFinite(point.X) && double.IsFinite(point.Y) && double.IsFinite(point.Z);

    /// <summary>Extracts the control polygon for a local parameter interval without editing the source.</summary>
    private static Vector3D[] RestrictInversionControlPoints(Vector3D[] controls, double start, double end)
    {
        if (end < 1) controls = SplitInversionControlPoints(controls, end).Left;
        if (start > 0) controls = SplitInversionControlPoints(controls, start / end).Right;
        return controls;
    }

    /// <summary>Splits a polynomial Bezier control polygon using de Casteljau interpolation.</summary>
    private static (Vector3D[] Left, Vector3D[] Right) SplitInversionControlPoints(Vector3D[] controls, double parameter)
    {
        var work = (Vector3D[])controls.Clone();
        var left = new Vector3D[controls.Length];
        var right = new Vector3D[controls.Length];
        left[0] = work[0]; right[^1] = work[^1];
        for (int level = 1; level < controls.Length; level++)
        {
            for (int index = 0; index < controls.Length - level; index++)
                work[index] = work[index].Multiply(1 - parameter).Add(work[index + 1].Multiply(parameter));
            left[level] = work[0];
            right[controls.Length - level - 1] = work[controls.Length - level - 1];
        }
        return (left, right);
    }

    /// <summary>Returns a point-to-box lower bound and the control box's squared diagonal.</summary>
    private static (double DistanceSquared, double DiagonalSquared) GetInversionControlBounds(Vector3D[] controls, Vector3D point)
    {
        var min = controls[0]; var max = controls[0];
        foreach (var control in controls)
        {
            min = new(Math.Min(min.X, control.X), Math.Min(min.Y, control.Y), Math.Min(min.Z, control.Z));
            max = new(Math.Max(max.X, control.X), Math.Max(max.Y, control.Y), Math.Max(max.Z, control.Z));
        }
        double dx = Math.Max(0, Math.Max(min.X - point.X, point.X - max.X));
        double dy = Math.Max(0, Math.Max(min.Y - point.Y, point.Y - max.Y));
        double dz = Math.Max(0, Math.Max(min.Z - point.Z, point.Z - max.Z));
        return (dx * dx + dy * dy + dz * dz, max.Subtract(min).DistanceSquared());
    }

    internal override bool SupportsCombinedEvaluation => GetType() == typeof(CatmullRomInterpolationCurve)
        || GetType() == typeof(BesselOverInterpolationCurve);

    /// <summary>Maps the parameter once, then returns the segment's position and global-parameter derivatives.</summary>
    /// <remarks>The original [0,1] clamp and chain-rule factors 1/h and 1/h squared are retained.</remarks>
    public override CurvePointEvaluation EvaluatePointAndDerivatives(double timeStamp,
        CurveDerivativeOrder order = CurveDerivativeOrder.First)
    {
        if (!SupportsCombinedEvaluation) return base.EvaluatePointAndDerivatives(timeStamp, order);
        if (order is not (CurveDerivativeOrder.First or CurveDerivativeOrder.Second))
            throw new ArgumentOutOfRangeException(nameof(order));
        if (ControlPoints.Count < 4)
            throw new InvalidOperationException("Insufficient control points to calculate tangent vector for a cubic Bezier curve.");
        timeStamp = Math.Max(Math.Min(1, timeStamp), 0);
        var index = GetCurveIndex(timeStamp);
        var sample = Curves[index.SegmentIndex].EvaluatePointAndDerivatives(index.SegmentStamp, order);
        double intervalWidth = GetGlobalTimeStamp(1, index.SegmentIndex) - GetGlobalTimeStamp(0, index.SegmentIndex);
        return new(sample.Point, sample.Tangent.Multiply(1 / intervalWidth), order == CurveDerivativeOrder.Second
            ? sample.SecondDerivative.Multiply(1 / (intervalWidth * intervalWidth)) : Vector3D.Zero);
    }
}
