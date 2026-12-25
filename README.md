# GeoNurbs

GeoNurbs is a C# library for creating, editing, and intersecting curves and surfaces in 3D.

GeoNurbs applies Parametric forms of curves and surfaces, the library supports **Bézier, B-splines, and NURBS curves and surfaces** (Non-Uniform Rational B-Splines) which are essential forms used in most CAD and moddeling applications. Parametric forms describe shapes using points and mathematical rules. And can be used in modeling anything from a circular arc to complex shapes.

> **Development status** — GeoNurbs is under active development. Some intersections can be incomplete, especially when curves or surfaces barely touch. Solid modeling is planned.

## Example gallery

| [Create a NURBS curve](#example-1-create-and-split-a-curve) | [Split the curve](#example-1-create-and-split-a-curve) |
|:---:|:---:|
| ![Four control points guide a cubic curve that arches upward.](docs/images/nurbs-curve.png) | ![The two pieces meet at (4, 3, 0) when the curve is split at u = 0.5.](docs/images/split-curve.png) |
| **[Intersect two surfaces](#example-2-intersect-two-surfaces)** | **[View the same line in UV coordinates](#example-2-intersect-two-surfaces)** |
| ![The orange line shows where a horizontal sheet meets a vertical sheet.](docs/images/surface-intersection.png) | ![The orange line lies at V = 0.25 on the horizontal sheet and V = 0.5 on the vertical sheet.](docs/images/uv-curves.png) |

More examples

- [NURBS curve and control points](#nurbs-curve)
- [NURBS surface](#nurbs-surface)
- [Two surfaces of revolution](#two-surfaces-of-revolution)
- [Two crossing cylinders](#two-crossing-cylinders)

## What can you do with GeoNurbs?

| Feature | Description |
| --- | --- |
| Curves and surfaces creation| Shapes can be drawn given control points, or by interpolation through the given points. Supported Shapes include:<br>***Curves***:<br>Bézier curves.<br>Catmull–Rom and Bessel–Overhauser interpolation curves.<br>BSplines and NURBS curves.<br>General Interpolation B-Spline curves.<br>Circular and Eliptical curves.<br>***Surfaces***:<br>Bezier surface patches.<br>NURBS Surface.<br>B-Spline interpolation surface.<br>Surface of revolution.<br>Swept surfaces.  |
| Curve Shape Guidance | By setting/modifying tangents at the ends, selected points, or at every given point. This controls how the curve interpolates points. |
| Build a surface from a curve | Surface of Revolution: Rotate a profile around an axis to make a vase.<br>Swept Surface: sweep a profile along a path to make a pipe. |
| Shape Splitting | Cut a curve or surface into separate pieces or extract just the section between two positions. |
| Shape Refieining | Insert knots to add control points without changing the shape of a curve or surface. You can then adjust smaller parts of the shape. |
| Point Projection | Find the closest point on a curve or surface and its local coordinates. For example, snap a mouse click to a curve. |
| Shape Evaluation | Find a point, the direction of a curve (its tangent), or a direction perpendicular to a surface (its normal).<br>Finding iso-parametric curves on surfaces. |
| Find intersections | Curve–curve, curve–surface and surface–surface intersections. Including isolated contacts, tangential and near tangential intersections and overlaping curves.<br>Results can include individual points, overlapping sections, and closed loops. |

### NURBS curve

The green squares are control points. The dashed lines connect them in order. Notice how the orange curve bends toward the middle control points without passing through them.

![Orange NURBS curve with green control points connected by dashed teal lines](docs/images/nurbs-curve-control-points.png)

### NURBS surface

A NURBS surface uses a grid of control points. Moving one can raise or lower part of the surface. The fine lines in this view follow the surface in two directions, called U and V.

![A turquoise NURBS surface with a grid following its ridges and valleys](docs/images/nurbs-surface.png)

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

### Two surfaces of revolution

**3D view.** The blue curve forms a closed loop. The red curve follows the profile shared by the two surfaces.

![Blue loop and red intersection curve on turquoise and orange surfaces of revolution](docs/images/revolution-intersection.png)

**UV view.** Each plot shows the same intersections on one surface’s flat coordinate grid. The blue loop runs from U = 0 to U = 1. Those edges meet when the grid wraps around the surface. The red curve lies along the left edge of both plots.

![Blue curve dipping in the left plot and rising in the right plot, with a red line at U = 0 in both](docs/images/revolution-intersection-uv.png)

### Two crossing cylinders

**3D view.** The cylinders meet along two ellipses. The red curve traces one ellipse. The green and blue curves together trace the other.

![Two crossing cylinders with a red ellipse and a second ellipse drawn in green and blue](docs/images/cylinder-intersection.png)

**UV view.** Why are there three curves for two ellipses? Each cylinder has a seam where its grid wraps around. In both plots, the green and blue pieces meet at U = 0.5. Their outer ends line up at the left and right edges, which meet along the seam in 3D.

![Two UV plots showing the red curve crossing the green and blue pieces, which meet at U = 0.5 in both plots](docs/images/cylinder-intersection-uv.png)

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

