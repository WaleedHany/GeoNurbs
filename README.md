# GeoNurbs

GeoNurbs is a C# library for creating, editing, and intersecting curves and surfaces in 3D. You can use it to draw a smooth path through a set of points, sweep a profile along that path, or find where two surfaces meet. You can run these calculations in a console app without a graphics engine.

GeoNurbs supports **Bézier curves and surfaces, B-splines, and NURBS** (Non-Uniform Rational B-Splines). These are ways to describe shapes using points and mathematical rules. They let you model anything from a circular arc to the curved body of a boat.

> **Development status** — GeoNurbs is under active development. Some intersections can be incomplete, especially when curves or surfaces barely touch. Solid modeling is planned.

## Example gallery

| [Create a NURBS curve](#create-and-split-a-curve) | [Split the curve](#create-and-split-a-curve) |
|:---:|:---:|
| ![Four control points guide a cubic curve that arches upward.](docs/images/nurbs-curve.png) | ![The two pieces meet at (4, 3, 0) when the curve is split at u = 0.5.](docs/images/split-curve.png) |
| **[Intersect two surfaces](#intersect-two-surfaces)** | **[View the same line in UV coordinates](#intersect-two-surfaces)** |
| ![The orange line shows where a horizontal sheet meets a vertical sheet.](docs/images/surface-intersection.png) | ![The orange line lies at V = 0.25 on the horizontal sheet and V = 0.5 on the vertical sheet.](docs/images/uv-curves.png) |

## What can you do with GeoNurbs?

| Task | What you can do |
| --- | --- |
| Create curves and surfaces | Use control points to guide a shape, or make it pass through the points you provide. This second approach is called *interpolation*. |
| Guide a curve | Set the tangent at the ends, at selected points, or at every point you supply. This controls how the curve passes through those points. |
| Build a surface from a curve | Rotate a profile around an axis to make a vase, or sweep a profile along a path to make a pipe. |
| Split a curve | Cut a curve into two pieces or extract just the section between two positions. |
| Refine a shape | Insert knots to add control points without changing the shape of a B-spline or NURBS curve or surface. You can then adjust smaller parts of the shape. |
| Project a point | Find the closest point on a curve or surface and its local coordinates. For example, snap a mouse click to a curve. |
| Inspect a shape | Find a point, the direction of a curve (its tangent), or a direction perpendicular to a surface (its normal). |
| Find intersections | Find where two curves, a curve and a surface, or two surfaces meet. Results can include individual points, overlapping sections, and closed loops. |

## Quick start

Install the .NET 8 SDK or later. From the folder containing [GeoNurbs.sln](GeoNurbs.sln), create a console app and add a reference to the library.

```sh
dotnet new console -n GeoNurbsDemo -f net8.0
dotnet add GeoNurbsDemo/GeoNurbsDemo.csproj reference Geometry/GeoNurbs.Geometry.csproj
```

### Create and split a curve

Replace `GeoNurbsDemo/Program.cs` with this example. The first and last points mark the ends of the curve. The two middle control points pull it upward.

```csharp
using GeoNurbs.Geometry.Curves.SplineCurves;
using GeoNurbs.Geometry.Vectors;

var controls = new List<Vector3D>
{
    new(0, 0, 0),
    new(2, 4, 0),
    new(6, 4, 0),
    new(8, 0, 0)
};

var curve = new NURBSCurve(controls, degree: 3);
var (left, right) = NURBSCurveBase.SplitCurve(curve, u: 0.5);

var endOfLeft = left.Evaluate(1);
var startOfRight = right.Evaluate(0);

Console.WriteLine($"Left ends at ({endOfLeft.X:F2}, {endOfLeft.Y:F2}, {endOfLeft.Z:F2})");
Console.WriteLine($"Right starts at ({startOfRight.X:F2}, {startOfRight.Y:F2}, {startOfRight.Z:F2})");
```

Run the example from the same folder.

```sh
dotnet run --project GeoNurbsDemo -c Release
```

```text
Left ends at (4.00, 3.00, 0.00)
Right starts at (4.00, 3.00, 0.00)
```

The number `u` tells you where to evaluate the curve. In this example, `0` is the start and `1` is the end. Splitting at `0.5` divides the parameter range in half. On an uneven curve, the two pieces can have different lengths. The original curve stays unchanged.

### Intersect two surfaces

Imagine a flat sheet lying on a table and a second sheet standing upright through it. The sheets meet along a straight line. In this example, that line runs from **(0, 0.25, 0)** to **(1, 0.25, 0)**.

Each sheet has its own coordinate grid. **U** measures position along a row and **V** measures position between rows. The same point in 3D can have different U and V values on each sheet.

Replace `Program.cs` with the following code and run the same command again.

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

// Sample each surface so the solver can look for places where they meet.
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

The middle of the line is a quarter of the way across the horizontal sheet in its V direction and halfway across the vertical sheet in its V direction.

```text
Termination = Boundary
XYZ = (0.500, 0.250, 0.000)
UV1 = (0.500, 0.250)
UV2 = (0.500, 0.500)
```

Here, `Boundary` means the solver reached the edge of a surface.

## Understanding intersection results

| What you want to intersect | Method |
| --- | --- |
| Two curves | `CurveBase.FindCurveIntersections` |
| A surface and a curve | `SurfaceBase.FindSurfaceToCurveIntersections` |
| Two surfaces | `SurfaceBase.FindSurfaceIntersections` |

Two surfaces can meet at a single point or along several separate curves. Check each [result](Geometry/Surfaces/Surfacebase/Intersections/SurfaceIntersectionPoint.cs) individually.

| Property | Meaning |
| --- | --- |
| `Point` | A single point of contact. |
| `Curve` | The intersection curve in 3D. |
| `Surface1ParameterCurve`, `Surface2ParameterCurve` | The path of the intersection on each surface’s UV grid. These paths are called *p-curves*. Each stores U and V in the X and Y coordinates, with Z set to zero. |
| `ParameterPoints` | The original samples in order, with coordinates on both surfaces. |
| `IsClosedLoop` | Whether the curve returns to its starting point. |
| `Termination`, `StartTermination`, `EndTermination` | Why the solver stopped tracing the curve. |

Use the same parameter value on the 3D curve and both p-curves to compare corresponding positions. A p-curve can be missing if the solver cannot verify its UV coordinates. The original samples are still available in `ParameterPoints`.

## Supported geometry and operations

| Feature | Details |
| --- | --- |
| Curves | Bézier curves<br>Catmull–Rom and Bessel–Overhauser interpolation<br>B-spline and NURBS curves<br>Circular arcs |
| Surfaces | Bézier patches<br>NURBS surfaces<br>B-spline interpolation surfaces<br>Surfaces of revolution<br>Swept surfaces |
| Interpolation | Uniform, chord-length, and centripetal spacing where supported<br>B-spline curves with optional derivatives at selected points |
| Evaluation | Positions, tangents, normals, and first and second derivatives<br>Point projection, closest-point queries, and point inversion (finding the local coordinates of a known point) |
| Editing and extraction | Curve splitting and subcurve extraction<br>Curve knot insertion and refinement<br>Surface knot insertion in U or V<br>Boundary curves and curves with a fixed U or V value |
| Intersections | Curve–curve, curve–surface, and surface–surface intersections<br>Isolated contacts, overlapping curve segments, and 3D and UV intersection curves |

## Compatibility

[GeoNurbs.Geometry](Geometry/GeoNurbs.Geometry.csproj) builds for two targets. Your project automatically selects the closest compatible build.

| Target | Typical applications |
| --- | --- |
| `net8.0` | .NET 8 and later |
| `netstandard2.1` | .NET 6, .NET 7, .NET Core 3.x, and other runtimes that support .NET Standard 2.1 |

Building from source requires the .NET 8 SDK or later. .NET Framework does not support .NET Standard 2.1. See [Microsoft’s compatibility table](https://learn.microsoft.com/en-us/dotnet/standard/net-standard).

## Known limitations

- Fitted curves can be less accurate between sample points. For precision work, check how closely the curve follows both surfaces.
- The curve–curve checks include a failing case where two curves cross twice within one sampling interval at very shallow angles.
- A boundary overlap regression check fails when local trace continuation is disabled. Local trace continuation is enabled by default.
- Adaptive surface subdivision is experimental.

## Proposed roadmap

- **Surface trimming** — Use curves on a surface to mark which areas to keep or remove.
- **Boundary representation (B-Rep)** — Connect points, edges, and faces and check whether they form a closed shell.
- **Solid modeling** — Combine solids, subtract one from another, or keep only the volume they share.
- **File exchange** — Explore importing and exporting STEP and IGES files.
- **Accuracy and performance** — Improve intersections near surface edges and seams, check errors between samples, and expand the tests that track accuracy and speed.

## Run selected checks

The check projects are console applications. Run them individually from the solution directory.

```sh
dotnet run --project Tests/MatrixChecks -c Release
dotnet run --project Tests/CurveIntersectionChecks -c Release
dotnet run --project Tests/CurveSurfaceIntersectionChecks -c Release
dotnet run --project Tests/IntersectionTraceFilteringChecks -c Release
```

## Mathematical references

- Les Piegl and Wayne Tiller, *The NURBS Book*, second edition. Basis functions, rational curves and surfaces, knot operations and interpolation.
- Nicholas M. Patrikalakis, Takashi Maekawa and Wonjoon Cho, *Shape Interrogation for Computer Aided Design and Manufacturing*. Surface intersection directions, curvature and tangential contact.
