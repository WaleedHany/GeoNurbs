using System.Collections.Generic;
using System.Linq;
using GeoNurbs.Geometry.Vectors;
using GeoNurbs.Geometry.Curves.CurvesHelpers;
using Math = System.Math;

namespace GeoNurbs.Geometry.Surfaces;

// Original class spelling retained for compatibility.
public class NURBSsurface : NURBSSurfaceBase
{
    public NURBSsurface(List<List<Vector3D>> controlPoints, int degreeU = 3, int degreeV = 3,
        List<List<double>>? weights = null, List<double>? knotsU = null, List<double>? knotsV = null,
        Parameterization parameterization = Parameterization.Uniform)
    {
        Parameterization = parameterization;
        ControlPoints = controlPoints;
        Weights = weights ?? new();
        // TODO: Source checks row count only, not row lengths or weight validity.
        if (Weights.Count == 0 || Weights.Count != ControlPoints.Count)
            Weights = ControlPoints.Select(row => row.Select(_ => 1.0).ToList()).ToList();
        DegreeU = degreeU;
        DegreeV = degreeV;
        KnotsU = knotsU ?? new();
        KnotsV = knotsV ?? new();
        GetKnots();
        CalculateControlPoints4D();
        PartialDerivativeControlPointsInU = CalculateDerivativeControlPointsInU(1);
        SecondPartialDerivativeControlPointsInU = CalculateDerivativeControlPointsInU(2);
        PartialDerivativeControlPointsInV = CalculateDerivativeControlPointsInV(1);
        SecondPartialDerivativeControlPointsInV = CalculateDerivativeControlPointsInV(2);
        PartialDerivativeControlPointsInUV = CalculateDerivativeControlPointsInUV(1, 1);
        PartialDerivativeControlPointsInVU = CalculateDerivativeControlPointsInVU(1, 1);
        Points = EvaluatePoints();
        PrecisePoints = EvaluatePoints(100);
    }

    /// <summary>Generates missing U/V knots from averaged row/column data parameters; explicit knot vectors take precedence independently.</summary>
    private void GetKnots()
    {
        if(KnotsU.Count==0)
            KnotsU=KnotsHelpers.CreateClampedKnots(KnotsHelpers.GetSurfaceParameters(ControlPoints,true,Parameterization),DegreeU);
        if(KnotsV.Count==0)
            KnotsV=KnotsHelpers.CreateClampedKnots(KnotsHelpers.GetSurfaceParameters(ControlPoints,false,Parameterization),DegreeV);
    }

    /* Previous uniform-only surface knot generation retained for comparison.
    private void GetKnots()
    {
        int zerosU = ControlPoints.Count > 3 ? Math.Max(DegreeU + 1, 2) : DegreeU + 1;
        int zerosV = ControlPoints.Count > 3 ? Math.Max(DegreeV + 1, 2) : DegreeV + 1;
        int m = ControlPoints[0].Count - 1;
        int n = ControlPoints.Count - 1;
        if (KnotsU.Count == 0)
        {
            KnotsU = Enumerable.Repeat(0.0, zerosU).ToList();
            KnotsU.AddRange(GetIntermidiateKnots(m, DegreeU));
            KnotsU.AddRange(Enumerable.Repeat(1.0, zerosU));
        }
        if (KnotsV.Count == 0)
        {
            KnotsV = Enumerable.Repeat(0.0, zerosV).ToList();
            KnotsV.AddRange(GetIntermidiateKnots(n, DegreeV));
            KnotsV.AddRange(Enumerable.Repeat(1.0, zerosV));
        }
    }

    private List<double> GetIntermidiateKnots(int n, int degree)
    {
        var initial = Enumerable.Range(0, n + 1).Select(i => (double)i / n).ToList();
        var knots = new List<double>();
        for (int i = 1; i <= n - degree; i++)
        {
            double knot = 0;
            for (int j = i; j <= i + degree - 1; j++) knot += initial[j];
            knots.Add(knot / degree);
        }
        return knots;
    }
    */
}
