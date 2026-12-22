using System.Diagnostics;
using GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections.Marching;
using GeoNurbs.Geometry.Vectors;
using RationalBezierPatch = GeoNurbs.Geometry.Surfaces.NURBSSurfaceBase.RationalBezierPatch;

namespace GeoNurbs.Geometry.Surfaces;

public abstract partial class SurfaceBase
{
  /// <summary>
  /// Finds intersections of two clamped, positive-weight NURBS surfaces on
  /// [0,1] with rational Bézier control boxes as the single-span adaptive bounds.
  /// </summary>
  /// <remarks>
  /// Extracts knot-cell patches using The NURBS Book (Piegl and Tiller, 2nd ed.),
  /// §5.3, Algorithm A5.7, and subdivides the local nets with de Casteljau
  /// interpolation (§§1.3–1.5). The adaptive search supplies the patch order,
  /// initial intersection point refinement, and marching on the original surface parameters.
  /// </remarks>
  public static AdaptiveSurfaceIntersectionResult FindSurfaceIntersectionsAdaptiveBezier(
      NURBSSurfaceBase surface1, NURBSSurfaceBase surface2, int samplesPerPatch = 6,
      double intersectionSearchBoxDiagonal = 1.0, int maxDepth = 7, int maxPatchPairs = 25000, bool fitCurves = true,
      bool bisect = false, double? flatnessTolerance = null, MarchingSettings? marchingSettings = null)
      => FindSurfaceIntersectionsAdaptiveCore(surface1, surface2, samplesPerPatch, intersectionSearchBoxDiagonal, maxDepth,
          maxPatchPairs, fitCurves, bisect, flatnessTolerance, useBezierBounds: true, marchingSettings);

  private sealed partial class AdaptivePatchSource
  {
    private IReadOnlyList<RationalBezierPatch>? bezierCells;

    public RationalBezierPatch GetBezierCell(int u, int v)
    {
      bezierCells ??= Surface.DecomposeIntoBezierPatches();
      return bezierCells[u * V.Length + v];
    }
  }

  private sealed partial class AdaptivePatch
  {
    private AdaptivePatch? bezierParent;
    private RationalBezierPatch? bezierPatch;
    private AdaptiveBox CalculateBezierBox()
    {
      long start = Stopwatch.GetTimestamp();
      var (min, max) = NURBSSurfaceBase.GetBezierPatchBounds(GetBezierPatch());
      var bounds = new AdaptiveBox(min, max).Expand(new Vector3D(slack, slack, slack));
      Source.BezierDiagnostics!.BezierBoundsTicks += Stopwatch.GetTimestamp() - start;
      return bounds;
    }

    private RationalBezierPatch GetBezierPatch()
    {
      if (bezierPatch is { } cached) return cached;
      if (bezierParent is null) return bezierPatch = Source.GetBezierCell(firstU, firstV);

      // Materialize the sibling nets together at the first bound request.
      bezierParent.SplitBezierChildren();
      return bezierPatch!;
    }

    private void SplitBezierChildren()
    {
      var patch = GetBezierPatch();
      var patches = children!;
      bool splitU = patches[0].DepthU > DepthU;
      if (patches.Length == 2)
      {
        (patches[0].bezierPatch, patches[1].bezierPatch) = NURBSSurfaceBase.SplitBezierPatch(patch, splitU);
        return;
      }

      var (left, right) = NURBSSurfaceBase.SplitBezierPatch(patch, inU: true);
      (patches[0].bezierPatch, patches[2].bezierPatch) = NURBSSurfaceBase.SplitBezierPatch(left, inU: false);
      (patches[1].bezierPatch, patches[3].bezierPatch) = NURBSSurfaceBase.SplitBezierPatch(right, inU: false);
    }
  }
}
