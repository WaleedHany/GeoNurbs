# GeoNurbs

GeoNurbs is a C# library for creating, editing, and intersecting curves and surfaces in 3D.

GeoNurbs applies Parametric forms of curves and surfaces, the library supports **Bézier, B-splines, and NURBS curves and surfaces** (Non-Uniform Rational B-Splines) which are essential forms used in most CAD and moddeling applications. Parametric forms describe shapes using points and mathematical rules. And can be used in modeling anything from a circular arc to complex shapes.

> **Development status** — GeoNurbs is under active development. Some intersections can be incomplete, especially when curves or surfaces barely touch. Solid modeling is planned.

## What can you do with GeoNurbs?

| Feature | Description |
| --- | --- |
| Curve creation | Shapes can be drawn given control points, or by interpolation through the given points. Supported Shapes include:<br>Bézier curves.<br>Catmull–Rom and Bessel–Overhauser interpolation curves.<br>BSplines and NURBS curves.<br>General Interpolation B-Spline curves.<br>Circular and Eliptical curves.<br><br><a href="docs/images/nurbs-curve-control-points.png"><img src="docs/images/nurbs-curve-control-points.png" width="360" alt="NURBS curve"></a><br><em>Fig. 1. 2<sup>nd</sup> degree NURBS curve and its control points</em> |
| Surface creation | Shapes can be drawn given control points, or by interpolation through the given points. Supported Shapes include:<br>Bezier surface patches.<br>NURBS Surface.<br>B-Spline interpolation surface.<br>Surface of revolution.<br>Swept surfaces.<br><br><a href="docs/images/nurbs-surface.png"><img src="docs/images/nurbs-surface.png" width="360" alt="NURBS surface"></a><br><em>Fig. 2. 2<sup>nd</sup> degree NURBS surface</em> |
| Curve Shape Guidance | By setting/modifying tangents at the ends, selected points, or at every given point. This controls how the curve interpolates points. |
| Build a surface from a curve | Surface of Revolution: Rotate a profile around an axis to make a vase.<br>Swept Surface: sweep a profile along a path to make a pipe. |
| Shape Splitting | Cut a curve or surface into separate pieces or extract just the section between two positions.<br><br><a href="docs/images/curve-split-colored.png"><img src="docs/images/curve-split-colored.png" width="360" alt="Split curve"></a><br><em>Fig. 3. A 7<sup>th</sup> degree Bézier curve split into two pieces at t = 0.5</em> |
| Shape Refieining | Insert knots to add control points without changing the shape of a curve or surface. You can then adjust smaller parts of the shape. |
| Point Projection | Find the closest point on a curve or surface and its local coordinates. For example, snap a mouse click to a curve. |
| Shape Evaluation | Find a point, the direction of a curve (its tangent), or a direction perpendicular to a surface (its normal).<br>Finding iso-parametric curves on surfaces. |
| Find intersections | Curve–curve, curve–surface and surface–surface intersections. Including isolated contacts, tangential and near tangential intersections and overlaping curves.<br>Results can include individual points, overlapping sections, and closed loops.<br><br><a href="docs/images/revolution-intersection.png"><img src="docs/images/revolution-intersection.png" width="340" alt="Intersecting surfaces of revolution"></a><br><em>Fig. 4. Intersection of two surfaces of revolution with a shared profile curve</em><br><br><a href="docs/images/revolution-intersection-uv.png"><img src="docs/images/revolution-intersection-uv.png" width="420" alt="UV curves for the surfaces of revolution"></a><br><em>Fig. 5. UV curves for the two surfaces of revolution</em><br><br><a href="docs/images/cylinder-intersection.png"><img src="docs/images/cylinder-intersection.png" width="400" alt="Intersecting cylinders"></a><br><em>Fig. 6. Intersection of two surfaces of revolution (Cylendrical shapes) with intersection at tangency.</em><br><br><a href="docs/images/cylinder-intersection-uv.png"><img src="docs/images/cylinder-intersection-uv.png" width="420" alt="UV curves for the cylinders"></a><br><em>Fig. 7. UV curves for the two cylinders</em> |

## Quick start

Create a console app and add a reference to the library.

```sh
dotnet new console -n GeoNurbsDemo -f net8.0
dotnet add GeoNurbsDemo/GeoNurbsDemo.csproj reference Geometry/GeoNurbs.Geometry.csproj
```

### Example 1; Create and split a curve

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

### Example 2: Intersect two surfaces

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

#### Example 2 - cont: Understanding intersection results

| Shapes to be intersected | Method |
| --- | --- |
| Two curves | `CurveBase.FindCurveIntersections` |
| A surface and a curve | `SurfaceBase.FindSurfaceToCurveIntersections` |
| Two surfaces | `SurfaceBase.FindSurfaceIntersections` |

| Property | Meaning |
| --- | --- |
| `Point` | A single point of contact. |
| `Curve` | The intersection curve in 3D. |
| `Surface1ParameterCurve`, `Surface2ParameterCurve` | The path of the intersection on each surface’s UV grid. These paths are called *p-curves*. Each stores U and V in the X and Y coordinates, with Z set to zero. |
| `ParameterPoints` | The original samples in order, with coordinates on both surfaces. |
| `IsClosedLoop` | Whether the curve returns to its starting point. |
| `Termination`, `StartTermination`, `EndTermination` | Why the solver stopped tracing the curve. |

**- More information can be found in the documentation.**

## Compatibility

[GeoNurbs.Geometry](Geometry/GeoNurbs.Geometry.csproj) builds for two targets. Your project automatically selects the closest compatible build.

| Target | Typical applications |
| --- | --- |
| `net8.0` | .NET 8 and later |
| `netstandard2.1` | .NET 6, .NET 7, .NET Core 3.x, and other runtimes that support .NET Standard 2.1 |

Building from source requires the .NET 8 SDK or later. .NET Framework does not support .NET Standard 2.1. See [Microsoft’s compatibility table](https://learn.microsoft.com/en-us/dotnet/standard/net-standard).

## Future development

- **Surface trimming** — Use curves on a surface to mark which areas to keep or remove.
- **Boundary representation (B-Rep)** — Connect points, edges, and faces and check whether they form a closed shell.
- **Boolean Operations** — Combine solids, subtract one from another, or keep only the volume they share.
- **File exchange** — Explore importing and exporting STEP and IGES files.
- **Accuracy and performance** — Improve intersections near surface edges and seams, check errors between samples, and expand the tests that track accuracy and speed.


## References

GeoNurbs draws on established computational geometry,
computer graphics and numerical analysis literature.

### Geometric modeling

- Les Piegl and Wayne Tiller,
  *The NURBS Book*, 2nd Edition, 1997.
- Samuel R. Buss,
  *3-D Computer Graphics: A Mathematical Introduction with OpenGL*.
- John Vince,
  *Mathematics for Computer Graphics*, 7th Edition.

### Intersection algorithms

- Ling Huang and Xinxiong Zhu,
  [A Practical Algorithm for Surface/Surface Intersection](https://www.linghuang.org/research/paper/intersection.htm).
- Nicholas M. Patrikalakis, Takashi Maekawa and Wonjoon Cho,
  *Shape Interrogation for Computer Aided Design and Manufacturing*.
  
  ### Numerical methods

- Gene H. Golub and Charles F. Van Loan,
  *Matrix Computations*, 4th Edition, 2013.
- Nicholas J. Higham,
  *Accuracy and Stability of Numerical Algorithms*, 2002.

