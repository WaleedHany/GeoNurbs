using MarchingTrace = GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections.Marching.MarchingCurvePoints;
using SurfacrOfRevolution = GeoNurbs.Geometry.Surfaces.SurfaceOfRevolution;
using GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections;
using GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections.Marching;
using TangencyKind = GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections.TangencyClassification;
using System.Diagnostics;
using GeoNurbs.Geometry.Curves;
using GeoNurbs.Geometry.Surfaces;
using GeoNurbs.Geometry.Vectors;

int checks = 0;
void Check(bool condition, string message)
{
    checks++;
    if (!condition) throw new Exception(message);
}

var cases = new List<(SurfaceBase A, SurfaceBase B, TangencyKind Expected)>();
var random = new Random(8421);
foreach (var coefficients in new[] { (1.0, .3, -2.0, TangencyKind.Crossing),
    (1.0, .3, 2.0, TangencyKind.IsolatedContact),
    (1.0, .5, .25, TangencyKind.RepeatedDirection), (0.0, 0.0, 0.0, TangencyKind.Inconclusive) })
{
    for (int i = 0; i < 24; i++)
    {
        // Same physical graph, independent skewed/scaled/reversed parameter charts.
        var a = new Graph(coefficients.Item1, coefficients.Item2, coefficients.Item3,
            .5 + 9 * random.NextDouble(), 4 * random.NextDouble() - 2,
            (i % 2 == 0 ? 1 : -1) * (.5 + 9 * random.NextDouble()));
        var b = new Graph(0, 0, 0, .5 + 9 * random.NextDouble(),
            4 * random.NextDouble() - 2, (i % 3 == 0 ? -1 : 1) * (.5 + 9 * random.NextDouble()));
        cases.Add((a, b, coefficients.Item4));
        foreach (bool swap in new[] { false, true })
        {
            var first = swap ? b : a;
            var second = swap ? a : b;
            var actual = SurfaceBase.ClassifyTangency(first, second, .5, .5, .5, .5);
            var reference = SurfaceBase.ClassifyTangencyOrthonormalReference(first, second, .5, .5, .5, .5);
            Check(actual.Kind == coefficients.Item4 && actual.Kind == reference.Kind,
                $"Classification agrees for {coefficients.Item4}, chart {i}, swapped={swap}");
            Check(actual.Directions.Count == reference.Directions.Count, "Same branch count");
            foreach (var direction in actual.Directions)
            {
                Check(Math.Abs(direction.Norm() - 1) < 1e-12, "Unit 3D direction");
                Check(reference.Directions.Any(other => Math.Abs(direction.DotProduct(other)) > 1 - 1e-9),
                    "Same physical tangent line independent of sign/order");
                Check(Math.Abs(coefficients.Item1 * direction.X * direction.X +
                    2 * coefficients.Item2 * direction.X * direction.Y + coefficients.Item3 * direction.Y * direction.Y) < 1e-9,
                    "Direction satisfies the physical quadratic gap");
            }
        }
    }
}

var trough = new Graph(1, .5, .25, 4, 1, 3);
var plane = new Graph(0, 0, 0, 4, 0, 4);
Check(SurfaceBase.ClassifyTangency(new Graph(0, 0, 0, 0, 0, 4), plane, .5, .5, .5, .5).Kind == TangencyKind.Degenerate,
    "Normal-only setup rejects a zero surface normal");
Check(SurfaceBase.ClassifyTangency(plane, new Graph(0, 0, 0, double.NaN, 0, 4), .5, .5, .5, .5).Kind == TangencyKind.Degenerate,
    "Normal-only setup rejects a nonfinite surface normal");
var trace = SurfaceBase.MarchingBranches(trough, plane, .5, .5, .5, .5).Single();
Check(trace.Termination == MarchingTermination.Boundary && trace.Points.Count > 10, "Tangential line reaches boundary");
foreach (var point in trace.Points)
    Check((trough.Evaluate(point.U1, point.V1) - plane.Evaluate(point.U2, point.V2)).Norm() <= 1.01e-7,
        "Tangential march stays on both surfaces");
var saddle = new Graph(1, .3, -2, 4, 1, 3);
var branches = SurfaceBase.MarchingBranches(saddle, plane, .5, .5, .5, .5);
Check(branches.Count == 2 && branches.All(t => t.Termination == MarchingTermination.Boundary), "Both crossing branches reach boundaries");

var countedPlane = new Graph(0, 0, 0, 4, 0, 4);
var countedSaddle = new Graph(1, .3, -2, 4, 1, 3);
double[] root = { .5, .5, .5, .5 };
var crossingPreparation = SurfaceBase.RefineContactForCheck(countedSaddle, countedPlane, root);
Check(crossingPreparation.Direction is null && crossingPreparation.Analysis?.Kind == TangencyKind.Crossing &&
    countedSaddle.CurvatureEvaluations == 1 && countedPlane.CurvatureEvaluations == 1,
    "Crossing classification is exposed after one curvature evaluation per surface");
Check(root.All(p => p == .5), "Unrefined crossing parameters remain unchanged");

countedSaddle.CurvatureEvaluations = countedPlane.CurvatureEvaluations = 0;
var reusedCrossing = SurfaceBase.MarchingBranches(countedSaddle, countedPlane, .5, .5, .5, .5);
Check(reusedCrossing.Count == 2 && reusedCrossing.All(t => t.Termination == MarchingTermination.Boundary) &&
    countedSaddle.CurvatureEvaluations == 1 && countedPlane.CurvatureEvaluations == 1,
    "Both orientations of both crossing branches reuse one initial curvature classification");

var countedBowl = new Graph(1, 0, 1, 4, 0, 4);
countedPlane.CurvatureEvaluations = 0;
var reusedContact = SurfaceBase.MarchingBranches(countedBowl, countedPlane, .5, .5, .5, .5);
Check(reusedContact.Count == 1 && reusedContact[0].Termination == MarchingTermination.IsolatedContact &&
    reusedContact[0].Points.Count == 1 && countedBowl.CurvatureEvaluations == 1 && countedPlane.CurvatureEvaluations == 1,
    "No-direction fallback reuses the initial classification and preserves isolated-contact status");

var countedTrough = new Graph(1, 0, 0, 4, 0, 4);
countedPlane.CurvatureEvaluations = 0;
var exactPreparation = SurfaceBase.RefineContactForCheck(countedTrough, countedPlane, root);
Check(exactPreparation.Direction.HasValue && exactPreparation.Analysis?.Kind == TangencyKind.RepeatedDirection &&
    countedTrough.CurvatureEvaluations == 1 && countedPlane.CurvatureEvaluations == 1,
    "Already corrected contact reuses its exact classification for confirmation");

double[] near = { .500001, .5, .500001, .5 };
var nearPreparation = SurfaceBase.RefineContactForCheck(countedTrough, countedPlane, near);
Check(nearPreparation.Direction.HasValue && nearPreparation.Analysis?.Kind == TangencyKind.RepeatedDirection &&
    Math.Abs(near[0] - .5) < 1e-10 && Math.Abs(near[2] - .5) < 1e-10,
    "Changed UVs expose the corrected classification rather than the initial Regular result");

var offsetPlane = new NURBSsurface(new() { new() { new(-2, -2, 5e-8), new(2, -2, 5e-8) },
    new() { new(-2, 2, 5e-8), new(2, 2, 5e-8) } }, 1, 1);
double[] failed = { .5, .5, .5, .5 };
var failedPreparation = SurfaceBase.RefineContactForCheck(countedTrough, offsetPlane, failed);
Check(failedPreparation.Direction is null && failed.All(p => p == .5) &&
    failedPreparation.Analysis?.Kind == SurfaceBase.ClassifyTangency(countedTrough, offsetPlane, .5, .5, .5, .5).Kind,
    "Failed correction preserves the original UVs and their exact classification");

countedTrough.CurvatureEvaluations = countedPlane.CurvatureEvaluations = 0;
double[] regular = { .7, .5, .7, .5 };
var regularPreparation = SurfaceBase.RefineContactForCheck(countedTrough, countedPlane, regular);
Check(regularPreparation.Direction is null && regularPreparation.Analysis?.Kind == TangencyKind.Regular &&
    countedTrough.CurvatureEvaluations == 0 && countedPlane.CurvatureEvaluations == 0,
    "Clearly regular normals provide an exact classification without curvature evaluation");

double[] invalidGap = { .5001, .5, .6, .5 };
var noClassification = SurfaceBase.RefineContactForCheck(countedTrough, countedPlane, invalidGap);
Check(noClassification.Direction is null && noClassification.Analysis is null,
    "An exit before classification tells the caller to classify for itself");

// The singular point is off the 20x20 grid, inside the cell being recovered.
var crossingPatch = CrossingPatch();
var crossingPlane = CrossingPatch(flat: true);
crossingPatch.Points = crossingPatch.EvaluateUniformGrid(20, 20);
crossingPlane.Points = crossingPlane.EvaluateUniformGrid(20, 20);
foreach (bool swap in new[] { false, true })
{
    var first = swap ? crossingPlane : crossingPatch;
    var second = swap ? crossingPatch : crossingPlane;
    var initial = SurfaceBase.RecoverGridCellForCheck(first, second, 9, 10, 9, 10);
    Check(initial is not null, "Fixed-grid recovery accepts an off-grid crossing candidate");
    Check(initial!.Point.Norm() < 1e-8 &&
        (first.Evaluate(initial.U1, initial.V1) - second.Evaluate(initial.U2, initial.V2)).Norm() < 1e-8,
        "Crossing refinement locates the singular intersection, not just matching normals");
    var recovered = SurfaceBase.RecoverGridContactsForCheck(first, second);
    Check(recovered.Count == 2 && recovered.All(t => t.Termination == MarchingTermination.Boundary),
        "Fixed-grid control-bound recovery dispatches both crossing branches");
    foreach (var curve in recovered)
    {
        Check(curve.Points.Count > 10, "Recovered branch advances from the singularity");
        Check(curve.Points.All(p => (first.Evaluate(p.U1, p.V1) - second.Evaluate(p.U2, p.V2)).Norm() <= 1.01e-7),
            "Recovered crossing stays on both NURBS surfaces");
    }
    var fullGrid = SurfaceBase.FindSurfaceIntersections(first, second);
    Console.WriteLine($"Grid crossing, swapped={swap}: {fullGrid.Count} traces; " +
        string.Join(", ", fullGrid.Select(t => $"{t.Termination} ({t.Points.Count} points)")));
    Check(fullGrid.Count >= 2 && fullGrid.All(t => t.Termination == MarchingTermination.Boundary) &&
        new[] { new Vector3D(1, 1, 0), new Vector3D(-1, -1, 0),
            new Vector3D(1, -1, 0), new Vector3D(-1, 1, 0) }.All(direction =>
            fullGrid.Any(t => t.Points.Any(p => p.Point.DotProduct(direction.Normalize()) > 2 &&
                p.Point.CrossProduct(direction.Normalize()).Norm() < 1e-6))),
        "Complete non-adaptive grid solve covers all four arms of the crossing");
}
var reversedPlane = CrossingPatch(flat: true, reverseV: true);
reversedPlane.Points = reversedPlane.EvaluateUniformGrid(20, 20);
Check(SurfaceBase.RecoverGridCellForCheck(crossingPatch, reversedPlane, 9, 10, 9, 9) is not null,
    "Crossing recovery handles opposing native normals");
var shiftedPlane = CrossingPatch(flat: true, height: 1e-4);
shiftedPlane.Points = shiftedPlane.EvaluateUniformGrid(20, 20);
Check(SurfaceBase.RecoverGridCellForCheck(crossingPatch, shiftedPlane, 9, 10, 9, 10) is null,
    "Matching normals with a nonzero position gap do not fabricate a crossing point");
Check(SurfaceBase.RecoverGridCellForCheck(crossingPatch, crossingPlane, 10, 10, 10, 10) is null,
    "Crossing correction does not escape the selected grid cell pair");

// Warm both paths and alternate timing order to reduce JIT/order bias.
const int iterations = 50_000;
int checksum = 0;
double Time(bool book, int count)
{
    var timer = Stopwatch.StartNew();
    for (int i = 0; i < count; i++)
    {
        var pair = cases[i % cases.Count];
        var result = book
            ? SurfaceBase.ClassifyTangency(pair.A, pair.B, .5, .5, .5, .5)
            : SurfaceBase.ClassifyTangencyOrthonormalReference(pair.A, pair.B, .5, .5, .5, .5);
        checksum += (int)result.Kind + result.Directions.Count;
    }
    return timer.Elapsed.TotalMilliseconds;
}
Time(false, 20_000); Time(true, 20_000);
var oldTimes = new List<double>();
var bookTimes = new List<double>();
for (int run = 0; run < 9; run++)
{
    if (run % 2 == 0) { oldTimes.Add(Time(false, iterations)); bookTimes.Add(Time(true, iterations)); }
    else { bookTimes.Add(Time(true, iterations)); oldTimes.Add(Time(false, iterations)); }
}
oldTimes.Sort(); bookTimes.Sort();
Console.WriteLine($"Median classification time ({iterations:N0} analytic graph calls, 9 runs): orthonormal {oldTimes[4]:F2} ms; book UV {bookTimes[4]:F2} ms. Checksum {checksum}.");
Console.WriteLine("This compares classification only; use the editor's solve timer for the full scene.");

cases.Clear();
var lower = Cylinder(-1);
var upper = Cylinder(1);
cases.Add((lower, upper, TangencyKind.RepeatedDirection));
var nurbsBook = SurfaceBase.ClassifyTangency(lower, upper, .5, .5, .5, .5);
var nurbsOld = SurfaceBase.ClassifyTangencyOrthonormalReference(lower, upper, .5, .5, .5, .5);
Check(nurbsBook.Kind == TangencyKind.RepeatedDirection && nurbsOld.Kind == nurbsBook.Kind &&
    Math.Abs(nurbsBook.Directions[0].DotProduct(nurbsOld.Directions[0])) > 1 - 1e-10,
    "Rational tangent cylinders agree");
Console.WriteLine($"Passed {checks} tangency comparison checks.");
Time(false, 5_000); Time(true, 5_000);
oldTimes.Clear(); bookTimes.Clear();
for (int run = 0; run < 9; run++)
{
    if (run % 2 == 0) { oldTimes.Add(Time(false, 10_000)); bookTimes.Add(Time(true, 10_000)); }
    else { bookTimes.Add(Time(true, 10_000)); oldTimes.Add(Time(false, 10_000)); }
}
oldTimes.Sort(); bookTimes.Sort();
Console.WriteLine($"Median classification time (10,000 rational cylinder calls, 9 runs): orthonormal {oldTimes[4]:F2} ms; book UV {bookTimes[4]:F2} ms.");

static NURBSsurface Cylinder(int side)
{
    (double X, double Z)[] radial = { (-1, 0), (-1, -1), (0, -1), (1, -1), (1, 0) };
    var controls = new[] { -side * 2.0, side * 2.0 }.Select(y =>
        radial.Select(p => new Vector3D(p.X, y, side * (1 + p.Z))).ToList()).ToList();
    var weights = controls.Select(row => row.Select((_, i) => i % 2 == 0 ? 1 : Math.Sqrt(.5)).ToList()).ToList();
    return new NURBSsurface(controls, 2, 1, weights,
        new() { 0, 0, 0, .5, .5, 1, 1, 1 }, new() { 0, 0, 1, 1 });
}

static NURBSsurface CrossingPatch(bool flat = false, double height = 0, bool reverseV = false)
{
    double x0 = -4 * .47, y0 = -4 * .53;
    double[] xs = { x0, x0 + 2, x0 + 4 }, ys = { y0, y0 + 2, y0 + 4 };
    double[] xx = { x0*x0, x0*(x0+4), (x0+4)*(x0+4) };
    double[] yy = { y0*y0, y0*(y0+4), (y0+4)*(y0+4) };
    var controls = Enumerable.Range(0, 3).Select(v => Enumerable.Range(0, 3)
        .Select(u => new Vector3D(xs[u], ys[v], height + (flat ? 0 : xx[u] - yy[v]))).ToList()).ToList();
    if (reverseV) controls.Reverse();
    return new NURBSsurface(controls, 2, 2);
}

sealed class Graph(double a, double b, double c, double ux, double vx, double vy) : SurfaceBase
{
    public override SurfacePointEvaluation EvaluatePointAndDerivatives(double u, double v,
        SurfaceDerivativeOrder order = SurfaceDerivativeOrder.First)
    {
        if (order is not (SurfaceDerivativeOrder.First or SurfaceDerivativeOrder.Second)) throw new ArgumentOutOfRangeException(nameof(order));
        var point = Evaluate(u, v);
        var du = AnalyticTangentU(u, v); var dv = AnalyticTangentV(u, v);
        return order == SurfaceDerivativeOrder.Second
            ? new(point, du, dv, AnalyticDerivativeUU(u, v), AnalyticDerivativeUV(u, v), AnalyticDerivativeVV(u, v))
            : new(point, du, dv, default, default, default);
    }

    public int CurvatureEvaluations { get; set; }
    private (double X, double Y) Position(double u, double v) => (ux * (u - .5) + vx * (v - .5), vy * (v - .5));
    public override Vector3D Evaluate(double u, double v)
    { var p = Position(u, v); return new(p.X, p.Y, a*p.X*p.X + 2*b*p.X*p.Y + c*p.Y*p.Y); }
    private Vector3D AnalyticTangentU(double u, double v)
    { var p = Position(u, v); return new(ux, 0, ux * (2*a*p.X + 2*b*p.Y)); }
    private Vector3D AnalyticTangentV(double u, double v)
    { var p = Position(u, v); return new(vx, vy, vx*(2*a*p.X+2*b*p.Y)+vy*(2*b*p.X+2*c*p.Y)); }
    // Count a derivative bundle through its U-second-partial evaluation. Both
    // production curvature evaluators use this path, including the normal variant.
    private Vector3D AnalyticDerivativeUU(double u, double v)
    { CurvatureEvaluations++; return new(0, 0, 2*a*ux*ux); }
    private Vector3D AnalyticDerivativeUV(double u, double v) => new(0, 0, 2*ux*(a*vx+b*vy));
    private Vector3D AnalyticDerivativeVU(double u, double v) => AnalyticDerivativeUV(u, v);
    private Vector3D AnalyticDerivativeVV(double u, double v) => new(0, 0, 2*a*vx*vx+4*b*vx*vy+2*c*vy*vy);
    public override void GetBorderCurves() => throw new NotSupportedException();
    public override List<Vector4D> GetIsoparametricCurveControlPoints(double p, char direction) => throw new NotSupportedException();
    public override CurveBase GetIsoParametricCurveInU(double v) => throw new NotSupportedException();
    public override CurveBase GetIsoParametricCurveInV(double u) => throw new NotSupportedException();
}
