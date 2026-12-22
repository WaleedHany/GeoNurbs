using GeoNurbs.Geometry.Vectors;
namespace GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections.SurfaceToCurveIntersection;
internal class SurfaceToCurveSubdivisionCashe
{
  // One cache per solve, shared by the boundary and interior searches.
  // The sample lists themselves identify the grid (including custom grids).
  private readonly Dictionary<(object, int, int, int, int), SampleBounds> surfacePatches = new();
  private readonly Dictionary<(List<Vector3D>, int, int), SampleBounds> curveSpans = new();
  // Conservative boxes can serve either pass. Only recovery uses contact refinement.
  public Dictionary<SurfaceBase, SampleBounds[,]> CellBounds { get; init; } = new();
  // Lower grid indices for both surfaces. Allocate only after a near-parallel stall.
  internal List<(int U1, int V1, int U2, int V2)>? ShallowCells { get; set; }
  public bool IsContactRecovery { get; init; }

  public SampleBounds SurfacePatch(List<List<Vector3D>> points, int startU, int startV, int endU, int endV,
      SurfaceBase? surface = null)
  {
    var key = (surface is not null ? (object)surface : points, startU, startV, endU, endV);
    if (surfacePatches.TryGetValue(key, out var bounds)) return bounds;
    if (surface is not null && CellBounds.TryGetValue(surface, out var cells))
    {
      bounds = cells[startU, startV];
      for (int u = startU; u < endU; u++)
        for (int v = startV; v < endV; v++)
        {
          var cell = cells[u, v];
          bounds = bounds.Include(cell.Min).Include(cell.Max);
        }
      surfacePatches.Add(key, bounds);
      return bounds;
    }
    var first = points[startU][startV];
    bounds = new(first, first);
    for (int u = startU; u <= endU; u++)
    {
      var row = points[u];
      for (int v = startV; v <= endV; v++) bounds = bounds.Include(row[v]);
    }
    surfacePatches.Add(key, bounds);
    return bounds;
  }

  public SampleBounds CurveSpan(List<Vector3D> points, int start, int end)
  {
    var key = (points, start, end);
    if (curveSpans.TryGetValue(key, out var bounds)) return bounds;
    var first = points[start];
    bounds = new(first, first);
    for (int i = start + 1; i <= end; i++) bounds = bounds.Include(points[i]);
    curveSpans.Add(key, bounds);
    return bounds;
  }
}