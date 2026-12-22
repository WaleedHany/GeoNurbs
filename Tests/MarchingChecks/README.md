# Marching checks

Run `dotnet run --project Tests/MarchingChecks/MarchingChecks.csproj` from THREE.CAD.Editor.

This isolated console harness links the production marcher and vector files. Its
small SurfaceBase adapter mirrors the production derivative/normal contract so
the numerical checks can run while other Geometry dependencies are unresolved.
It does not verify the complete application or its initial intersection search.

Cases cover regular and shallow intersections, predictor direction, closed loops,
isolated and repeated contact, quadratic and quartic crossing branches, skew
parameter charts, degenerate frames, correction failure, invalid initial intersection points and limits.

Use `SurfaceBase.MarchingBranches` for all branches and their termination status.
The existing `Marching` signature remains a single-branch compatibility API.
`FindSurfaceIntersections` now dispatches to the branch-aware API and exposes
`SurfaceIntersection.Termination`. Unresolved tangencies are diagnostic initial intersection point
points, not confirmed isolated contacts. Local sampling is bounded and cannot
guarantee discovery of arbitrary higher-order or coincident intersections.

Distances in MarchingSettings use model units; both charts use [0,1]. Periodic
parameter seam traversal and general non-unit domains are not implemented.
Initial intersection points must already agree within DistanceTolerance. The existing subdivision
initial intersection search and spline fitting have not been rewritten.

## Rollback

The full original files are saved as line comments inside SurfaceMarchingLegacy
and SurfaceIntersectionsLegacy in Geometry/Surfaces. Restore each original file
by copying its commented contents (starting with the original `using` statements)
and removing exactly the leading `// ` from each line. Exclude the surrounding
legacy class declaration. The added SurfaceIntersection.Termination property is
optional and can remain after rollback.
