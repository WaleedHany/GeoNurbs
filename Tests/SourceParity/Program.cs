using System.Text.Json;
using GeoNurbs.Geometry.Vectors;
using GeoNurbs.Geometry.Curves.SplineCurves;
using GeoNurbs.Geometry.Surfaces;
using GeoNurbs.Geometry.Curves.BezierCurves;
var fixture = JsonDocument.Parse(File.ReadAllText(Path.Combine(AppContext.BaseDirectory, "original.json"))).RootElement;
var times = fixture.GetProperty("times").EnumerateArray().Select(v=>v.GetDouble()).ToArray();
int checks = 0;
double maximumError = 0;
Vector3D Vector(JsonElement p) => new(p[0].GetDouble(),p[1].GetDouble(),p[2].GetDouble());
void Check(Vector3D actual, JsonElement expected)
{
    checks++;
    var target=Vector(expected);
    maximumError = Math.Max(maximumError, actual.GetDistance(target));
    if (!double.IsFinite(actual.Norm()) || actual.Subtract(target).Norm() > 1e-8 * Math.Max(1,target.Norm()))
        throw new Exception($"Source parity mismatch at check {checks}: {actual.X}, {actual.Y}, {actual.Z}; expected {expected}");
}
foreach(var data in fixture.GetProperty("arcs").EnumerateArray())
{
    var input=data.GetProperty("input");
    var arc=new CircularArc(Vector(input[0]),Vector(input[1]),Vector(input[2]),input[3].GetDouble(),input[4].GetDouble());
    for(int i=0;i<arc.ControlPoints.Count;i++)Check(arc.ControlPoints[i],data.GetProperty("controlPoints")[i]);
    for(int i=0;i<times.Length;i++)Check(arc.Evaluate(times[i]),data.GetProperty("samples")[i]);
}
var sweepData=fixture.GetProperty("sweep");
var section=new NURBSCurve(sweepData.GetProperty("section").EnumerateArray().Select(Vector).ToList(),3);
var path=new NURBSCurve(sweepData.GetProperty("path").EnumerateArray().Select(Vector).ToList(),3);
var sweep=new SweptSurface(section,path);
var expectedControls=sweepData.GetProperty("controlPoints");
if(sweep.ControlPoints.Count!=expectedControls.GetArrayLength())throw new Exception("Sweep control-row count differs from TypeScript.");
for(int row=0;row<sweep.ControlPoints.Count;row++)
    for(int column=0;column<sweep.ControlPoints[row].Count;column++)Check(sweep.ControlPoints[row][column],expectedControls[row][column]);
for(int i=0;i<times.Length;i++)for(int j=0;j<times.Length;j++)Check(sweep.Evaluate(times[i],times[j]),sweepData.GetProperty("samples")[i][j]);
foreach(var pair in new[]{(sweep.KnotsU,"knotsU"),(sweep.KnotsV,"knotsV")})
{
    var expected=sweepData.GetProperty(pair.Item2).EnumerateArray().Select(v=>v.GetDouble()).ToArray();
    if(pair.Item1.Count!=expected.Length||pair.Item1.Zip(expected).Any(p=>Math.Abs(p.First-p.Second)>1e-12))throw new Exception("Sweep knot mismatch: "+pair.Item2);
}
var catmullData=fixture.GetProperty("catmull");
var catmull=new CatmullRomInterpolationCurve(catmullData.GetProperty("points").EnumerateArray().Select(Vector).ToList());
var segments=catmullData.GetProperty("segmentControls");
if(catmull.Curves.Count!=segments.GetArrayLength())throw new Exception("Catmull-Rom segment count differs from TypeScript.");
for(int i=0;i<catmull.Curves.Count;i++)
    for(int j=0;j<catmull.Curves[i].ControlPoints.Count;j++)Check(catmull.Curves[i].ControlPoints[j],segments[i][j]);
for(int i=0;i<times.Length;i++)Check(catmull.Evaluate(times[i]),catmullData.GetProperty("samples")[i]);
Console.WriteLine($"Passed {checks} arc, sweep and Catmull-Rom coordinates against the original TypeScript, plus both sweep knot vectors. Maximum coordinate deviation: {maximumError:G6}.");