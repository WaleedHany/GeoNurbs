# GeoNurbs

GeoNurbs is a C# geometry library for building, evaluating, and intersecting parametric curves and surfaces.

**Development status** — The library supports curve and surface modeling. Solid modeling and topology are on the roadmap. Intersection algorithms use numerical tolerances, and some results can be incomplete.

## Supported features

| Area | Capabilities |
| --- | --- |
| Curves | NURBS, circular arcs, Bézier curves, Catmull–Rom and Bessel–Overhauser interpolation |
| Surfaces | NURBS surfaces, Bézier patches, B-spline interpolation surfaces, surfaces of revolution and swept surfaces |
| Interpolation | Uniform, chord-length and centripetal parameterization where supported. B-spline curves can use positions alone or include derivatives at selected points, endpoints or every point. |
| Evaluation | Positions, first and second derivatives, tangents, surface normals, point inversion and closest-point queries |
| Editing and extraction | Curve knot insertion and refinement, curve splitting, subcurve extraction, surface knot insertion in U or V, boundary and isoparametric curves |
| Intersections | Curve–curve, curve–surface and surface–surface intersections, including isolated contacts and overlap curves |

## Compatibility

[GeoNurbs.Geometry](Geometry/GeoNurbs.Geometry.csproj) builds for two targets. A project reference or NuGet package selects the closest compatible build automatically.

| Target | Typical consumers |
| --- | --- |
| `net8.0` | Applications on .NET 8 or later |
| `netstandard2.1` | .NET 6, .NET 7, .NET Core 3.x and other runtimes supporting .NET Standard 2.1 |

.NET Framework does not support .NET Standard 2.1. See [Microsoft's .NET Standard compatibility table](https://learn.microsoft.com/en-us/dotnet/standard/net-standard).

Building the library from source requires the .NET 8 SDK or later, even when the consuming application runs on an older framework.

## Quick start

Install the .NET 8 SDK. From the directory containing [GeoNurbs.sln](GeoNurbs.sln), build the geometry library or reference it from a console application. The library has no dependency on WPF or THREE.

```sh
dotnet build Geometry/GeoNurbs.Geometry.csproj -c Release
dotnet new console -n GeoNurbsDemo -f net8.0
dotnet add GeoNurbsDemo/GeoNurbsDemo.csproj reference Geometry/GeoNurbs.Geometry.csproj
```

### Intersect two surfaces

Replace `GeoNurbsDemo/Program.cs` with the code below. The first patch lies in the plane **Z = 0**. The second lies in **Y = 0.25**. Their intersection runs from **(0, 0.25, 0)** to **(1, 0.25, 0)**.

```csharp
using GeoNurbs.Geometry.Surfaces;

// Each row follows U. Moving between rows follows V.
var horizontal = new NURBSsurface(new()
{
    new() { new(0, 0, 0), new(1, 0, 0) },
    new() { new(0, 1, 0), new(1, 1, 0) }
}, degreeU: 1, degreeV: 1);

var vertical = new NURBSsurface(new()
{
    new() { new(0, 0.25, -1), new(1, 0.25, -1) },
    new() { new(0, 0.25,  1), new(1, 0.25,  1) }
}, degreeU: 1, degreeV: 1);

horizontal.Points = horizontal.EvaluateIntersectionGrid(40, 40);
vertical.Points = vertical.EvaluateIntersectionGrid(40, 40);

var results = SurfaceBase.FindSurfaceIntersections(horizontal, vertical);
foreach (var result in results)
{
    Console.WriteLine($"Termination = {result.Termination}");
    if (result.Curve is not { } curve) continue;

    var point = curve.Evaluate(0.5);
    Console.WriteLine($"XYZ = ({point.X:F3}, {point.Y:F3}, {point.Z:F3})");

    if (result.Surface1ParameterCurve is { } first &&
        result.Surface2ParameterCurve is { } second)
    {
        var uv1 = first.Evaluate(0.5);
        var uv2 = second.Evaluate(0.5);
        Console.WriteLine($"UV1 = ({uv1.X:F3}, {uv1.Y:F3})");
        Console.WriteLine($"UV2 = ({uv2.X:F3}, {uv2.Y:F3})");
    }
}
```

Run `dotnet run --project GeoNurbsDemo -c Release`. The midpoint has two different UV addresses because each patch has its own coordinate system.

```text
Termination = Boundary
XYZ = (0.500, 0.250, 0.000)
UV1 = (0.500, 0.250)
UV2 = (0.500, 0.500)
```

## Working with intersections

| Geometry pair | Entry point |
| --- | --- |
| Two curves | `CurveBase.FindCurveIntersections` |
| Surface and curve | `SurfaceBase.FindSurfaceToCurveIntersections` |
| Two surfaces | `SurfaceBase.FindSurfaceIntersections` |

For two surfaces, the default search checks the boundaries and subdivides the interior grid. It refines candidate points, traces branches in both directions and filters duplicate traces. The solver can look for disconnected loops, shallow crossings and tangential contacts. Alternative adaptive subdivision methods are experimental.

Each [surface intersection result](Geometry/Surfaces/Surfacebase/Intersections/SurfaceIntersectionPoint.cs) can contain a 3D curve or a single point. For a curve, inspect the following properties.

- **`Curve`** holds the fitted 3D NURBS curve or an exact extracted boundary overlap.
- **`Surface1ParameterCurve` and `Surface2ParameterCurve`** are the two p-curves. Each stores `(U, V, 0)` and uses the same parameter as the 3D curve.
- **`ParameterPoints`** retains the original samples in tracing order, including both UV pairs.
- **`IsClosedLoop`, `Termination`, `StartTermination` and `EndTermination`** describe how tracing ended.

At a shared parameter **t**, evaluating either surface at its p-curve coordinates should reproduce the 3D intersection point within the fitting error. Agreement at the samples does not guarantee the same accuracy between samples. A p-curve can be unavailable at a singularity or when the UV mapping cannot be verified. Check termination status and both surface distances before using results in tolerance-sensitive operations.

## Run selected checks

The check projects are console applications. Run them individually from the solution directory.

```sh
dotnet run --project Tests/MatrixChecks -c Release
dotnet run --project Tests/CurveIntersectionChecks -c Release
dotnet run --project Tests/CurveSurfaceIntersectionChecks -c Release
dotnet run --project Tests/IntersectionTraceFilteringChecks -c Release
```

### Known limitations

- The curve–curve checks include a failing case with two near-tangential crossings inside one sampling interval. For closely spaced intersections, verify the number of returned branches.
- The boundary overlap suite has a failing regression check for the older behavior with local trace continuation disabled.

## Proposed roadmap

These are development directions, with no committed release dates.

- **Intersection accuracy** — Measure deviation between samples and refine only the intervals that exceed a requested tolerance.
- **Parameter-space curves** — Improve handling of singular boundaries and curves that cross periodic seams.
- **Surface trimming** — Build oriented loops from p-curves and classify the regions they enclose.
- **Boundary representation (B-Rep)** — Connect vertices, edges, faces and shells, then validate their topology.
- **Solid modeling** — Add union, intersection and difference operations on closed solids.
- **Interoperability** — Explore STEP and IGES exchange for curves, surfaces and trimmed models.
- **Verification and performance** — Expand regression cases and track solve time, allocations and geometric error together.

## Mathematical references

- Les Piegl and Wayne Tiller, *The NURBS Book*, second edition. Basis functions, rational curves and surfaces, knot operations and interpolation.
- Nicholas M. Patrikalakis, Takashi Maekawa and Wonjoon Cho, *Shape Interrogation for Computer Aided Design and Manufacturing*. Surface intersection directions, curvature and tangential contact.
