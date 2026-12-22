using MarchingTrace = GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections.Marching.MarchingCurvePoints;
using SurfacrOfRevolution = GeoNurbs.Geometry.Surfaces.SurfaceOfRevolution;
using GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections;
using GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections.Marching;
using TangencyKind = GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections.TangencyClassification;
using System.Diagnostics;
using System.Text.Json;
using GeoNurbs.Geometry.Curves;
using GeoNurbs.Geometry.Surfaces;
using GeoNurbs.Geometry.Vectors;

bool compare = args.Contains("--compare");
string? Option(string name) => Array.IndexOf(args, name) is int i && i >= 0 && i+1 < args.Length ? args[i+1] : null;
string outputDirectory = Option("--output-dir") ?? Path.Combine(AppContext.BaseDirectory,"..","..","..","Results");
double? minimumStep = Option("--minimum-step") is { } value
    ? double.Parse(value,System.Globalization.CultureInfo.InvariantCulture) : null;
double? midpointCutoff = Option("--midpoint-cutoff") is { } cutoff
    ? double.Parse(cutoff,System.Globalization.CultureInfo.InvariantCulture) : null;
if (args.Contains("--full")) { FullSolveChecks.Run(outputDirectory, minimumStep, midpointCutoff); return; }
if (args.Contains("--robustness")) { RobustnessChecks.Run(); return; }
if (args.Contains("--midpoint-reuse")) { MidpointReuseChecks.Run(); return; }
if (args.Contains("--small-step-checks")) { SmallStepMidpointChecks.Run(); return; }
if (args.Contains("--tangent-ring"))
{
    var result=SurfaceBase.MarchingBranches(new TangentialRing(),new Graph(0,0,0),.75,.5,.75,.5,
        new MarchingSettings { MaximumPoints=5000,
            MidpointCheckStepThreshold=midpointCutoff??new MarchingSettings().MidpointCheckStepThreshold });
    Console.WriteLine(string.Join(", ",result.Select(t=>$"{t.Termination}: {t.Points.Count} points")));
    return;
}
var scenarios = new[] {
    new Scenario("Straight40", new Graph(0, 0, 0, 0, 4, 40), new Graph(0, 0, 0, 1, 4, 40), .5, .5, 1, MarchingTermination.Boundary),
    new Scenario("Straight40Max1.5", new Graph(0, 0, 0, 0, 4, 40), new Graph(0, 0, 0, 1, 4, 40), .5, .5, 1, MarchingTermination.Boundary, MaximumStep: 1.5),
    new Scenario("CircleR1", new Graph(1, 0, 1), new Graph(0, 0, 0, height: 1), .75, .5, 1, MarchingTermination.Closed, 1),
    new Scenario("CircleR10Max1.5", new Graph(1, 0, 1, xSize: 40, ySize: 40), new Graph(0, 0, 0, xSize: 40, ySize: 40, height: 100), .75, .5, 1, MarchingTermination.Closed, 10, MaximumStep: 1.5),
    new Scenario("TightCircle", new Graph(1, 0, 1, xSize: .4, ySize: .4), new Graph(0, 0, 0, xSize: .4, ySize: .4, height: .0009), .575, .5, 1, MarchingTermination.Closed, .03, .0001),
    new Scenario("Tangent40", new Graph(1, 0, 0, xSize: 4, ySize: 40), new Graph(0, 0, 0, xSize: 4, ySize: 40), .5, .5, 1, MarchingTermination.Boundary),
    new Scenario("TangentSmallSteps",new Graph(1,0,0),new Graph(0,0,0),.5,.5,1,MarchingTermination.Boundary,MaximumStep:.005,InitialStep:.005),
    new Scenario("NearTangentCircle", new Graph(.001, 0, .001), new Graph(0, 0, 0, height: .001), .75, .5, 1, MarchingTermination.Closed, 1),
    new Scenario("Crossing", new Graph(1, .3, -2), new Graph(0, 0, 0), .5, .5, 2, MarchingTermination.Boundary),
    new Scenario("Wavy", new Graph(0, 0, 0, wave: .08, frequency: 12), new Graph(0, 0, 0), .5, .5, 1, MarchingTermination.Boundary, ChordTolerance: .001),
    new Scenario("NearbyBranches", new Graph(1, 0, 0, height: -.0001, ySize: 20), new Graph(0, 0, 0, ySize: 20), .5025, .5, 1, MarchingTermination.Boundary)
};
int checks = 0;
foreach (bool baseline in compare ? new[] { true, false } : new[] { args.Contains("--baseline") })
{
var rows = new List<object>();
foreach (var scenario in scenarios)
{
    MarchingStepDiagnostics counters = new();
    MarchingSettings Settings() => new() { MaximumPoints = 5000,
        UseCurvatureStepControl = !baseline, ChordTolerance = scenario.ChordTolerance,
        MaximumStep = scenario.MaximumStep, MinimumStep = minimumStep ?? new MarchingSettings().MinimumStep,
        InitialStep = scenario.InitialStep, MidpointCheckStepThreshold = midpointCutoff ?? new MarchingSettings().MidpointCheckStepThreshold,
        StepDiagnostics = counters = new() };
    List<MarchingTrace> Solve() => SurfaceBase.MarchingBranches(scenario.A, scenario.B,
        scenario.U, scenario.V, scenario.U, scenario.V, Settings());
    for (int i = 0; i < 10; i++) Solve();
    var times = new List<double>();
    List<MarchingTrace> result = new();
    for (int run = 0; run < 9; run++)
    {
        var timer = Stopwatch.StartNew();
        for (int i = 0; i < 50; i++) result = Solve();
        times.Add(timer.Elapsed.TotalMilliseconds / 50);
    }
    times.Sort();
    double residual = result.SelectMany(t => t.Points).Max(p =>
        (scenario.A.Evaluate(p.U1, p.V1) - scenario.B.Evaluate(p.U2, p.V2)).Norm());
    double error = 0, travel = 0;
    foreach (var trace in result)
    {
        for (int i = 1; i < trace.Points.Count; i++)
        {
            var p = trace.Points[i - 1].Point; var q = trace.Points[i].Point;
            travel += (q - p).Norm();
            if (scenario.Radius > 0)
                error = Math.Max(error, scenario.Radius - Math.Sqrt(Math.Pow((p.X + q.X) / 2, 2) + Math.Pow((p.Y + q.Y) / 2, 2)));
            if (scenario.Name == "Wavy")
                for (int j = 1; j < 16; j++)
                {
                    double x = p.X + (q.X - p.X) * j / 16;
                    var exact = new Vector3D(x, -.08 * Math.Sin(12 * x), 0);
                    var edge = q - p;
                    double f = Math.Clamp((exact-p).DotProduct(edge) / edge.DistanceSquared(), 0, 1);
                    error = Math.Max(error, (exact - (p + f * edge)).Norm());
                }
        }
    }
    bool valid = result.Count == scenario.Branches && result.All(t => t.Termination == scenario.Termination) && residual <= 1.01e-7;
    if (scenario.Name == "NearbyBranches") valid &= result.SelectMany(t => t.Points).All(p => Math.Abs(p.Point.X - .01) < 1e-6);
    checks++;
    if (!valid) throw new Exception($"{scenario.Name}: {result.Count} traces, {string.Join(',', result.Select(t => t.Termination))}, residual {residual:G5}");
    if (!baseline && error > scenario.ChordTolerance * 1.05)
        throw new Exception($"{scenario.Name}: chord error {error:G5} exceeds {scenario.ChordTolerance:G5}");
    rows.Add(new { scenario.Name, Mode = baseline ? "baseline" : "new", Milliseconds = times[4],
        Points = result.Sum(t => t.Points.Count), Residual = residual, ChordError = error, Travel = travel, scenario.ChordTolerance,
        counters.PredictionAttempts, counters.CorrectionFailures, counters.GeometricRejections,
        counters.MidpointChecks, counters.SmallStepMidpointsSkipped, counters.MidpointCorrections, counters.NewtonIterations });
    Console.WriteLine(JsonSerializer.Serialize(rows[^1]));
}
Console.WriteLine($"Passed {checks} scene checks.");
Directory.CreateDirectory(outputDirectory);
File.WriteAllText(Path.Combine(outputDirectory, baseline ? "baseline.json" : "new.json"), JsonSerializer.Serialize(rows, new JsonSerializerOptions { WriteIndented = true }));
}

sealed record Scenario(string Name, SurfaceBase A, SurfaceBase B, double U, double V, int Branches,
    MarchingTermination Termination, double Radius = 0, double ChordTolerance = .01, double MaximumStep = .2, double InitialStep = .05);

class Graph(double a, double b, double c, double slope = 0, double xSize = 4, double ySize = 4,
    double height = 0, double wave = 0, double frequency = 0, double xCenter = 0) : SurfaceBase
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

    private (double X, double Y) XY(double u, double v) => (xCenter+xSize*(u-.5), ySize*(v-.5));
    public override Vector3D Evaluate(double u, double v)
    { var (x,y)=XY(u,v); return new(x,y,a*x*x+2*b*x*y+c*y*y+slope*x+height+(wave == 0 ? 0 : y+wave*Math.Sin(frequency*x))); }
    protected virtual Vector3D AnalyticTangentU(double u,double v)
    { var (x,y)=XY(u,v); return new(xSize,0,xSize*(2*a*x+2*b*y+slope+wave*frequency*Math.Cos(frequency*x))); }
    protected virtual Vector3D AnalyticTangentV(double u,double v)
    { var (x,y)=XY(u,v); return new(0,ySize,ySize*(2*b*x+2*c*y+(wave==0?0:1))); }
    protected virtual Vector3D AnalyticDerivativeUU(double u,double v)
    { var (x,_)=XY(u,v); return new(0,0,xSize*xSize*(2*a-wave*frequency*frequency*Math.Sin(frequency*x))); }
    protected virtual Vector3D AnalyticDerivativeUV(double u,double v)=>new(0,0,2*b*xSize*ySize);
    protected virtual Vector3D AnalyticDerivativeVU(double u,double v)=>AnalyticDerivativeUV(u,v);
    protected virtual Vector3D AnalyticDerivativeVV(double u,double v)=>new(0,0,2*c*ySize*ySize);
    public override void GetBorderCurves()=>throw new NotSupportedException();
    public override List<Vector4D> GetIsoparametricCurveControlPoints(double p,char d)=>throw new NotSupportedException();
    public override CurveBase GetIsoParametricCurveInU(double v)=>throw new NotSupportedException();
    public override CurveBase GetIsoParametricCurveInV(double u)=>throw new NotSupportedException();
}

class TangentialRing() : Graph(0,0,0)
{
    public override Vector3D Evaluate(double u,double v)
    { double x=4*(u-.5),y=4*(v-.5),w=x*x+y*y-1; return new(x,y,w*w); }
    protected override Vector3D AnalyticTangentU(double u,double v)
    { double x=4*(u-.5),y=4*(v-.5); return new(4,0,16*x*(x*x+y*y-1)); }
    protected override Vector3D AnalyticTangentV(double u,double v)
    { double x=4*(u-.5),y=4*(v-.5); return new(0,4,16*y*(x*x+y*y-1)); }
    protected override Vector3D AnalyticDerivativeUU(double u,double v)
    { double x=4*(u-.5),y=4*(v-.5); return new(0,0,64*(3*x*x+y*y-1)); }
    protected override Vector3D AnalyticDerivativeUV(double u,double v)=>new(0,0,128*4*(u-.5)*4*(v-.5));
    protected override Vector3D AnalyticDerivativeVV(double u,double v)
    { double x=4*(u-.5),y=4*(v-.5); return new(0,0,64*(x*x+3*y*y-1)); }
}
