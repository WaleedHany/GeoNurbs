using System.Collections.Generic;
using System.Linq;
using GeoNurbs.Geometry.Curves.CurvesHelpers;
using GeoNurbs.Geometry.Vectors;

namespace GeoNurbs.Geometry.Surfaces;

public class BspLineInterpolationSurface : NURBSSurfaceBase
{
    public List<List<Vector3D>> GivenPoints { get; set; } = new();
    private List<List<Vector3D>> givenPointsTransposed = new();
    private List<List<Vector3D>> controlPointsInV = new();
    public int Degree { get; set; } = 3;

    private BspLineInterpolationSurface() { DegreeU = 3; DegreeV = 3; }

    public static BspLineInterpolationSurface SetSurfaceFromGivenPoints(
        List<List<Vector3D>> givenPoints, Parameterization parameterization)
    {
        var surface = new BspLineInterpolationSurface();
        surface.GivenPoints = givenPoints;
        surface.givenPointsTransposed = TransposeGrid(givenPoints);
        surface.Parameterization = parameterization;
        surface.Init();
        return surface;
    }

    public static NURBSSurfaceBase SetSurface(List<List<Vector3D>> controlPoints, List<List<double>> weights,
        List<double> knotsU, List<double> knotsV, Parameterization parameterization)
    {
        var surface = new BspLineInterpolationSurface
        {
            KnotsU = knotsU, KnotsV = knotsV, Parameterization = parameterization,
            ControlPoints = controlPoints, Weights = weights
        };
        surface.CalculateControlPoints4D();
        surface.CalculateDerivativeControlPoints();
        // TODO: Original ignores this return value and leaves Points empty.
        surface.EvaluatePoints();
        return surface;
    }

    private void Init()
    {
        int n = GivenPoints.Count - 1;
        int m = givenPointsTransposed.Count - 1;
        // Mesh parameterization averages normalized row/column parameters
        // before the interpolation-specific endpoint repetitions are added.
        var parametersU=KnotsHelpers.GetSurfaceParameters(GivenPoints,true,Parameterization);
        var parametersV=KnotsHelpers.GetSurfaceParameters(GivenPoints,false,Parameterization);
        if(parametersU.Zip(parametersU.Skip(1)).Any(pair=>!(pair.Second>pair.First))
            ||parametersV.Zip(parametersV.Skip(1)).Any(pair=>!(pair.Second>pair.First)))
            throw new ArgumentException("Surface interpolation needs positive averaged parameter intervals; remove repeated adjacent rows or columns.",nameof(GivenPoints));
        KnotsU=Enumerable.Repeat(0.0,Degree).Concat(parametersU).Concat(Enumerable.Repeat(1.0,Degree)).ToList();
        KnotsV=Enumerable.Repeat(0.0,Degree).Concat(parametersV).Concat(Enumerable.Repeat(1.0,Degree)).ToList();
        for (int i = 0; i <= givenPointsTransposed.Count - 1; i++)
            controlPointsInV.Add(SolveLinearSystem(givenPointsTransposed[i], Degree, KnotsV));
        var points = TransposeGrid(controlPointsInV);
        for (int i = 0; i <= points.Count - 1; i++) ControlPoints.Add(SolveLinearSystem(points[i], Degree, KnotsU));
        Weights = Create2DArray(ControlPoints.Count, ControlPoints[0].Count, 1);
        for (int i = 0; i < ControlPoints.Count; i++)
            for (int j = 0; j < ControlPoints[0].Count; j++)
            {
                double weight = Weights[i][j];
                var point = ControlPoints[i][j].Multiply(weight);
                // The source's assignment to ControlPoints4D here is commented out.
            }
        CalculateDerivativeControlPoints();
        CalculateControlPoints4D();
        Points = EvaluatePoints();
        PrecisePoints = EvaluatePoints(200);
    }

    private void CalculateDerivativeControlPoints()
    {
        PartialDerivativeControlPointsInU = CalculateDerivativeControlPointsInU(1);
        SecondPartialDerivativeControlPointsInU = CalculateDerivativeControlPointsInU(2);
        PartialDerivativeControlPointsInV = CalculateDerivativeControlPointsInV(1);
        SecondPartialDerivativeControlPointsInV = CalculateDerivativeControlPointsInV(2);
        PartialDerivativeControlPointsInUV = CalculateDerivativeControlPointsInUV(1, 1);
        PartialDerivativeControlPointsInVU = CalculateDerivativeControlPointsInVU(1, 1);
    }

    private List<double> GetKnots(List<Vector3D> points)
    {
        var knots = Enumerable.Repeat(0.0, Degree).ToList();
        knots.AddRange(KnotsHelpers.SetKnots(points, Parameterization));
        knots.AddRange(Enumerable.Repeat(1.0, Degree));
        return knots;
    }

    private List<Vector3D> SolveLinearSystem(List<Vector3D> points, int degree, List<double> knots)
    {
        int n = points.Count - 1;
        var matrix = new List<List<double>>();
        var first = new List<double> { 1 };
        first.AddRange(Enumerable.Repeat(0.0, n));
        matrix.Add(first);
        for (int i = 1; i <= n - 1; i++)
        {
            var row = new List<double>();
            for (int j = 0; j <= n; j++)
                row.Add(BlendingFunctions.CoxDeBoorBasisFunction(j + 1, degree, knots[i + degree], knots));
            matrix.Add(row);
        }
        var last = Enumerable.Repeat(0.0, n).ToList();
        last.Add(1);
        matrix.Add(last);
        double betaPrev = 1;
        double gammaPrev = 0;
        var qPrev = points[0];
        var upper = new List<(double Beta, double Gamma)>();
        var newQ = new List<Vector3D> { points[0] };
        for (int i = 1; i <= n - 1; i++)
        {
            double alpha = matrix[i][i - 1];
            double beta = matrix[i][i];
            double gamma = matrix[i][i + 1];
            double mi = alpha / betaPrev;
            double betaPrime = beta - mi * gammaPrev;
            var qPrime = points[i].Subtract(qPrev.Multiply(mi));
            betaPrev = betaPrime;
            gammaPrev = gamma;
            qPrev = qPrime;
            newQ.Add(qPrime);
            upper.Add((betaPrime, gamma));
        }
        var controlPoints = new Vector3D[n + 1];
        controlPoints[n] = points[n];
        newQ.Add(points[n]);
        // TODO: Original assumes a nonsingular tridiagonal system without pivot checks.
        for (int i = n - 1; i >= 1; i--)
            controlPoints[i] = newQ[i].Subtract(controlPoints[i + 1].Multiply(upper[i - 1].Gamma))
                .Multiply(1 / upper[i - 1].Beta);
        controlPoints[0] = points[0];
        var result = new List<Vector3D> { controlPoints[0] };
        result.AddRange(controlPoints);
        result.Add(controlPoints[^1]);
        return result;
    }
}
