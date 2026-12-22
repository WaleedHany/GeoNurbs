using MarchingTrace = GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections.Marching.MarchingCurvePoints;
using SurfacrOfRevolution = GeoNurbs.Geometry.Surfaces.SurfaceOfRevolution;
using GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections;
using GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections.Marching;
using TangencyKind = GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections.TangencyClassification;
using System.Diagnostics;
using System.Text.Json;
using GeoNurbs.Geometry.Curves.SplineCurves;
using GeoNurbs.Geometry.Surfaces;
using GeoNurbs.Geometry.Vectors;

static class FullSolveChecks
{
    public static void Run(string? outputDirectory = null, double? minimumStep = null, double? midpointCutoff = null)
    {
        var rows = new List<object>();
        foreach (string name in new[] { "HalfCylindersGrid", "CircleGrid", "TangentCylindersAdaptive" })
        {
            var (a, b) = name switch {
                "HalfCylindersGrid" => HalfCylinders(),
                "CircleGrid" => Circle(),
                _ => (Cylinder(-1), Cylinder(1))
            };
            MarchingStepDiagnostics counters = new();
            List<SurfaceIntersection> Solve(bool legacy)
            {
                var settings = new MarchingSettings { UseCurvatureStepControl = !legacy,
                    MidpointCheckStepThreshold = midpointCutoff ?? new MarchingSettings().MidpointCheckStepThreshold,
                    MinimumStep = minimumStep ?? new MarchingSettings().MinimumStep, StepDiagnostics = counters = new() };
                if (name == "TangentCylindersAdaptive")
                    return SurfaceBase.FindSurfaceIntersectionsAdaptive(a, b, marchingSettings: settings).Intersections;
                a.Points = a.EvaluateUniformGrid(20, 20);
                b.Points = b.EvaluateUniformGrid(20, 20);
                return SurfaceBase.FindSurfaceIntersections(a, b, marchingSettings: settings);
            }
            Solve(true); Solve(false);
            var times = new[] { new List<double>(), new List<double>() };
            var points = new int[2];
            for (int run = 0; run < 7; run++)
            {
                // Alternate order within the same process and scene.
                foreach (int mode in run % 2 == 0 ? new[] { 0, 1 } : new[] { 1, 0 })
                {
                    var timer = Stopwatch.StartNew();
                    var result = Solve(mode == 0);
                    for (int repeat = 1; repeat < 3; repeat++) result = Solve(mode == 0);
                    times[mode].Add(timer.Elapsed.TotalMilliseconds / 3);
                    points[mode] = result.Sum(r => r.Points.Count);
                    int expected = name == "HalfCylindersGrid" ? 2 : 1;
                    var expectedStatus = name == "CircleGrid" ? MarchingTermination.Closed : MarchingTermination.Boundary;
                    if (result.Count != expected || result.Any(r => r.Termination != expectedStatus || r.Curve is null))
                        throw new Exception($"Full {name}, mode {mode}: {result.Count} results, {string.Join(',',result.Select(r=>r.Termination))}");
                    double gap = result.SelectMany(r => r.Points).Max(p =>
                        (a.Evaluate(p.U1,p.V1) - b.Evaluate(p.U2,p.V2)).Norm());
                    if (gap > 1.01e-7) throw new Exception($"{name}: residual {gap}");
                    double fittingError = 0;
                    foreach (var curve in result)
                        for (int i = 0; i <= 200; i++)
                        {
                            var p = curve.Curve!.Evaluate(i / 200.0);
                            double error = name switch {
                                "HalfCylindersGrid" => Math.Max(Math.Abs(Math.Sqrt(Math.Pow(p.Y-56,2)+p.Z*p.Z)-8),
                                    Math.Abs(Math.Sqrt(Math.Pow(p.X-64,2)+p.Z*p.Z)-8)),
                                "CircleGrid" => Math.Max(Math.Abs(Math.Sqrt(p.X*p.X+p.Y*p.Y)-1), Math.Abs(p.Z-1)),
                                _ => Math.Max(Math.Abs(p.X), Math.Abs(p.Z))
                            };
                            fittingError = Math.Max(fittingError, error);
                        }
                    if (fittingError > .01) throw new Exception($"{name}: fitted curve deviation {fittingError}");
                    if (run == 6)
                        Console.WriteLine(JsonSerializer.Serialize(new { Name=name, Mode=mode==0?"legacy":"new",
                            Points=points[mode], Residual=gap, FittingError=fittingError,
                            counters.PredictionAttempts, counters.CorrectionFailures, counters.GeometricRejections,
                            counters.MidpointCorrections, counters.SmallStepMidpointsSkipped, counters.NewtonIterations }));
                }
            }
            times[0].Sort(); times[1].Sort();
            var row = new { Name=name, LegacyMilliseconds=times[0][3], NewMilliseconds=times[1][3],
                LegacyPoints=points[0], NewPoints=points[1] };
            rows.Add(row);
            Console.WriteLine(JsonSerializer.Serialize(row));
        }
        var directory = outputDirectory ?? Path.Combine(AppContext.BaseDirectory,"..","..","..","Results");
        Directory.CreateDirectory(directory);
        File.WriteAllText(Path.Combine(directory,"full-solves.json"),JsonSerializer.Serialize(rows,new JsonSerializerOptions { WriteIndented=true }));
    }

    static (NURBSSurfaceBase, NURBSSurfaceBase) HalfCylinders() => (
        new SurfacrOfRevolution(0, Math.PI,
            new GeoNurbs.Geometry.Lines.Line(new(77.072916675898966,56,0),new(75.574033306353371,56,0)),
            new NURBSCurve(new() { new(78.955617627395867,64,0), new(28.137036932111783,64,0), new(3.0006483149961412,64,0) },2)),
        new SurfacrOfRevolution(Math.PI, 2*Math.PI,
            new GeoNurbs.Geometry.Lines.Line(new(64,69.542123263970581,0),new(64,66.478208432558091,0)),
            new NURBSCurve(new() { new(72,80.037459537472245,0), new(72,64.603702695128163,0), new(72,1.4011461429339249,0) },2)));

    static (NURBSSurfaceBase, NURBSSurfaceBase) Circle()
    {
        double[] x={-2,0,2}, square={4,-4,4};
        return (new NURBSsurface(Enumerable.Range(0,3).Select(v=>Enumerable.Range(0,3)
            .Select(u=>new Vector3D(x[u],x[v],square[u]+square[v])).ToList()).ToList(),2,2),
            new NURBSsurface(new() { new() { new(-2,-2,1),new(2,-2,1) },new() { new(-2,2,1),new(2,2,1) } },1,1));
    }

    static NURBSSurfaceBase Cylinder(int side)
    {
        (double X,double Z)[] radial={(-1,0),(-1,-1),(0,-1),(1,-1),(1,0)};
        var controls=new[]{-side*2.0,side*2.0}.Select(y=>radial.Select(p=>new Vector3D(p.X,y,side*(1+p.Z))).ToList()).ToList();
        return new NURBSsurface(controls,2,1, controls.Select(row=>row.Select((_,i)=>i%2==0?1:Math.Sqrt(.5)).ToList()).ToList(),
            new(){0,0,0,.5,.5,1,1,1},new(){0,0,1,1});
    }
}
