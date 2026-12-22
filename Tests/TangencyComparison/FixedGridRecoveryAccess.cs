using MarchingTrace = GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections.Marching.MarchingCurvePoints;
using SurfacrOfRevolution = GeoNurbs.Geometry.Surfaces.SurfaceOfRevolution;
using GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections;
using GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections.Marching;
using TangencyKind = GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections.TangencyClassification;
namespace GeoNurbs.Geometry.Surfaces;

// Test-only access to the fixed-grid recovery stage and its production dispatcher.
public abstract partial class SurfaceBase
{
    internal static SurfaceIntersectionPoint? RecoverGridCellForCheck(SurfaceBase a, SurfaceBase b,
        int u1, int v1, int u2, int v2) => FindFixedGridContactPoint(a, b, u1, v1, u2, v2);

    internal static List<SurfaceIntersection> RecoverGridContactsForCheck(NURBSSurfaceBase a, NURBSSurfaceBase b)
        => TraceSurfaceIntersectionsFromInitialPoints(a, b, FindFixedGridContactPoints(a, b));
}
