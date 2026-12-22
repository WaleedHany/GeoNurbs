using GeoNurbs.Geometry.Curves;
using GeoNurbs.Geometry.Vectors;
using GeoNurbs.Geometry.BoundingBoxes;
using Matrix = GeoNurbs.Geometry.Mathematics.Matrix;
static class Legacy {
    public static bool FindIntersectionBySubDivision(CurveBase curve1, CurveBase curve2,
        List<Vector3D> intersections, double tolerance,
        int curve1StartIndex, int curve1EndIndex, int curve2StartIndex, int curve2EndIndex,
        List<(int Curve1StartIndex, int Curve1EndIndex, int Curve2StartIndex, int Curve2EndIndex)> intervals,
        int i = 0)
    {
        if (curve1StartIndex >= curve1EndIndex || curve2StartIndex >= curve2EndIndex) return false;
        var bb1 = new BoundingBox(curve1.Points.Skip(curve1StartIndex).Take(curve1EndIndex - curve1StartIndex + 1).ToList());
        var bb2 = new BoundingBox(curve2.Points.Skip(curve2StartIndex).Take(curve2EndIndex - curve2StartIndex + 1).ToList());
        if (!BoundingBox.GetOverlapOfTwoBoundingBoxes(bb1, bb2)) return false;
        double distance1 = bb1.MaxCorner.Subtract(bb1.MinCorner).Norm();
        double distance2 = bb2.MaxCorner.Subtract(bb2.MinCorner).Norm();
        bool curve1Flat = IsFlatEnough(curve1, curve1StartIndex, curve1EndIndex, tolerance);
        bool curve2Flat = IsFlatEnough(curve2, curve2StartIndex, curve2EndIndex, tolerance);
        // TODO: Source discards small boxes, potentially missing intersections.
        if (distance1 < 1.0e-4 || distance2 < 1.0e-4) return false;
        if ((curve1Flat && curve2Flat) || curve1StartIndex == curve1EndIndex - 1 || curve2StartIndex == curve2EndIndex - 1)
        {
            var intersection = PreciseIntersection(curve1, curve1StartIndex, curve1EndIndex,
                curve2, curve2StartIndex, curve2EndIndex);
            if (intersection.HasValue)
            {
                intersections.Add(curve2.Evaluate(intersection.Value.U2));
                intervals.Add((curve1StartIndex, curve1EndIndex, curve2StartIndex, curve2EndIndex));
                return true;
            }
            return false;
        }
        int middle1 = (int)Math.Floor((curve1StartIndex + curve1EndIndex) / 2.0);
        int middle2 = (int)Math.Floor((curve2StartIndex + curve2EndIndex) / 2.0);
        bool intersectionFound = FindIntersectionBySubDivision(curve1, curve2, intersections, tolerance,
            curve1StartIndex, middle1, curve2StartIndex, middle2, intervals, i + 1);
        // TODO: The other three recursive return values are ignored in the source.
        if (!intersectionFound || i == 0)
            FindIntersectionBySubDivision(curve1, curve2, intersections, tolerance,
                curve1StartIndex, middle1, middle2, curve2EndIndex, intervals, i + 1);
        if (!intersectionFound || i == 0)
            FindIntersectionBySubDivision(curve1, curve2, intersections, tolerance,
                middle1, curve1EndIndex, curve2StartIndex, middle2, intervals, i + 1);
        if (!intersectionFound || i == 0)
            FindIntersectionBySubDivision(curve1, curve2, intersections, tolerance,
                middle1, curve1EndIndex, middle2, curve2EndIndex, intervals, i + 1);
        return intersectionFound;
    }

    public static (double U1, double U2)? PreciseIntersection(CurveBase curve1, int curve1Start, int curve1End,
        CurveBase curve2, int curve2Start, int curve2End)
    {
        double u1 = ((curve1Start + curve1End) / 2.0) / (curve1.Points.Count - 1);
        double u2 = ((curve2Start + curve2End) / 2.0) / (curve2.Points.Count - 1);
        const int maxIterations = 50;
        int iteration = 0;
        while (iteration < maxIterations)
        {
            iteration++;
            var difference = curve1.Evaluate(u1).Subtract(curve2.Evaluate(u2));
            double distance = difference.Norm();
            if (distance < 1.0e-6) return (u1, u2);
            var d1 = curve1.CalculateTangent(u1);
            var d2 = curve2.CalculateTangent(u2);
            double[][] jacobian = { new[] { d1.X, -d2.X }, new[] { d1.Y, -d2.Y }, new[] { d1.Z, -d2.Z } };
            var transpose = Matrix.TransposeMatrix(jacobian);
            var inverse = Matrix.InverseMatrix(Matrix.MultiplyMatrices(transpose, jacobian));
            if (inverse is null)
            {
                if (distance < 1.0e-4) return (u1, u2);
                continue;
            }
            var jt = Matrix.MultiplyMatrices(inverse, transpose);
            double[][] function = { new[] { difference.X }, new[] { difference.Y }, new[] { difference.Z } };
            var delta = Matrix.MultiplyMatrices(jt, function);
            double newU1 = u1 - delta[0][0];
            double newU2 = u2 - delta[1][0];
            // TODO: Small parameter changes do not guarantee geometric intersection;
            // updates are not constrained to the requested subintervals.
            if (Math.Abs(newU1 - u1) < 1.0e-8 && Math.Abs(newU2 - u2) < 1.0e-8) return (newU1, newU2);
            u1 = newU1;
            u2 = newU2;
        }
        return null;
    }

    public static bool IsFlatEnough(CurveBase curve, int startIndex, int endIndex, double threshold)
    {
        var start = curve.Points[startIndex];
        var end = curve.Points[endIndex];
        var points = new List<Vector3D> { start };
        // TODO: Source midpoint omits startIndex and can select a point outside the interval.
        if (endIndex - startIndex > 1)
        {
            points.Add(curve.Points[(int)Math.Floor((endIndex - startIndex) / 2.0)]);
            points.Add(end);
        }
        double startEndLength = start.GetDistance(end);
        double segmentLengths = 0;
        for (int i = 0; i < points.Count - 1; i++) segmentLengths += points[i].GetDistance(points[i + 1]);
        // TODO: Adjacent endpoints leave only start in points, so segmentLengths is zero.
        return Math.Abs(segmentLengths - startEndLength) <= threshold;
    }

}
