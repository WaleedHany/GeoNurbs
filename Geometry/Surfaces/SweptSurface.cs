using GeoNurbs.Geometry.Curves.SplineCurves;
using GeoNurbs.Geometry.Vectors;

namespace GeoNurbs.Geometry.Surfaces;

public class SweptSurface : NURBSSurfaceBase
{
  public int MinSectionsNumber = 12;

  public SweptSurface(NURBSCurveBase sectionCurve, NURBSCurveBase pathCurve)
  {
    var additionalKnots = IncreaseArrayLength(pathCurve.Knots,
        Math.Max(pathCurve.ControlPoints.Count * 3, MinSectionsNumber), pathCurve.Degree);
    var newCurve = pathCurve.KnotRefinement(additionalKnots);
    pathCurve = new NURBSCurve(newCurve.NewControlPoints, pathCurve.Degree, newCurve.NewWeights, newCurve.NewKnots);
    var startPoint = pathCurve.Evaluate(0);
    var startNormal = pathCurve.GetNormal(0);
    var sectionCoordinates = sectionCurve.ControlPoints
        .Select(c => (Point: c,
            ZProj: c.Subtract(startPoint).DotProduct(startNormal.Tangent),
            XProj: c.Subtract(startPoint).DotProduct(startNormal.BNormal),
            YProj: c.Subtract(startPoint).DotProduct(startNormal.Normal)))
        .ToList();
    for (int i = 0; i < pathCurve.ControlPoints.Count; i++)
    {
      var controlPoints = new List<Vector3D>();
      var u = pathCurve.GetPointInversion(pathCurve.ControlPoints[i]);
      var normal = pathCurve.GetNormal(u.U);
      for (int j = 0; j < sectionCoordinates.Count; j++)
      {
        controlPoints.Add(pathCurve.ControlPoints[i]
            .Add(normal.Tangent.Normalize().Multiply(sectionCoordinates[j].ZProj))
            .Add(normal.BNormal.Normalize().Multiply(sectionCoordinates[j].XProj))
            .Add(normal.Normal.Normalize().Multiply(sectionCoordinates[j].YProj)));
      }
      ControlPoints.Add(controlPoints);
    }
    DegreeU = sectionCurve.Degree;
    DegreeV = pathCurve.Degree;
    KnotsU = sectionCurve.Knots;
    KnotsV = pathCurve.Knots;

    WeightsU = sectionCurve.Weights;
    if (WeightsU == null || WeightsU.Count == 0) WeightsU = ControlPoints[0].Select(_ => 1.0).ToList();
    WeightsV = pathCurve.Weights;
    if (WeightsV == null || WeightsV.Count == 0)
      WeightsV = ControlPoints.Select(_ => 1.0).ToList();
    CalculateWeights();
    CalculateControlPoints4D();

    PartialDerivativeControlPointsInU = CalculateDerivativeControlPointsInU(1);
    SecondPartialDerivativeControlPointsInU = CalculateDerivativeControlPointsInU(2);
    PartialDerivativeControlPointsInV = CalculateDerivativeControlPointsInV(1);
    SecondPartialDerivativeControlPointsInV = CalculateDerivativeControlPointsInV(2);
    PartialDerivativeControlPointsInUV = CalculateDerivativeControlPointsInUV(1, 1);
    PartialDerivativeControlPointsInVU = CalculateDerivativeControlPointsInVU(1, 1);
    // EvaluatePoints();
  }

  private List<double> IncreaseArrayLength(List<double> arr, int desiredLength, int degree)
  {
    int currentLength = arr.Count;
    if (currentLength >= desiredLength) return arr;
    var newArray = new List<double>(arr);
    int elementsNeeded = desiredLength - currentLength;
    int insertedElements = 0;
    while (insertedElements < elementsNeeded)
    {
      double maxGap = 0;
      int gapIndex = -1;
      for (int i = 1; i < newArray.Count; i++)
      {
        double gap = newArray[i] - newArray[i - 1];
        if (gap > maxGap)
        {
          maxGap = gap;
          gapIndex = i;
        }
      }
      if (maxGap == 0) break;
      double newNumber = (newArray[gapIndex] + newArray[gapIndex - 1]) / 2;

      newArray.InsertRange(gapIndex, Enumerable.Repeat(newNumber, degree));
      insertedElements++;
    }
    return newArray;
  }

  private void CalculateWeights()
  {
    WeightsV.ForEach(w => Weights.Add(WeightsU.Select(u => u * w).ToList()));
  }
}