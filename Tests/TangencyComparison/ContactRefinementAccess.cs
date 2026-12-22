using MarchingTrace = GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections.Marching.MarchingCurvePoints;
using SurfacrOfRevolution = GeoNurbs.Geometry.Surfaces.SurfaceOfRevolution;
using GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections;
using GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections.Marching;
using TangencyKind = GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections.TangencyClassification;
using GeoNurbs.Geometry.Vectors;

namespace GeoNurbs.Geometry.Surfaces;

public abstract partial class SurfaceBase
{
    internal static (Vector3D? Direction, TangencyAnalysis? Analysis) RefineContactForCheck(
        SurfaceBase a, SurfaceBase b, double[] q, MarchingSettings? settings = null)
    {
        var direction = TryRefineTangentialIntersection(a, b, q, settings ?? new(), out var analysis);
        return (direction, analysis);
    }
}
