using System.Diagnostics;
using GeoNurbs.Geometry.Curves.BezierCurves;
using GeoNurbs.Geometry.Curves.CurvesHelpers;
using GeoNurbs.Geometry.Vectors;

int checks=0;
void Check(bool condition,string message)
{
    if(!condition)throw new Exception(message);
    checks++;
}
void Verify(BezierInterpolationBase curve,Vector3D query,double start=0,double end=1,double tolerance=1e-6)
{
    var result=curve.GetPointInversion(query,start,end,tolerance);
    Check(result.U>=start&&result.U<=end,"parameter remains inside the interval");
    Check(double.IsFinite(result.Distance)&&double.IsFinite(result.PointOnCurve.Norm()),"result is finite");
    Check(result.PointOnCurve.GetDistance(curve.Evaluate(result.U))==0,"returned point matches returned parameter");
    Check(Math.Abs(result.Distance-result.PointOnCurve.Subtract(query).DistanceSquared())<1e-12,"Distance is squared distance");
    double sampledBest=Enumerable.Range(0,10001).Select(index=>curve.Evaluate(start+(end-start)*index/10000)
        .GetDistance(query)).Min();
    Check(Math.Sqrt(result.Distance)<=sampledBest+tolerance,"result is at least as close as dense reference samples within tolerance");
}

var linePoints=new List<Vector3D>{new(0,0,0),new(1,0,0),new(2,0,0),new(3,0,0)};
var line=new CatmullRomInterpolationCurve(linePoints);
Verify(line,new(.2,2,0));
Check(Math.Abs(line.GetPointInversion(new(.2,2,0)).Distance-4)<1e-10,"off-curve distance uses squared units");
Check(line.GetPointInversion(new(-1,0,0)).U==0,"left endpoint is retained exactly");
Check(line.GetPointInversion(new(4,0,0)).U==1,"right endpoint is retained exactly");
var restricted=line.GetPointInversion(line.Evaluate(.1),.4,.6);
Check(restricted.U==.4,"restricted search does not return the unrestricted solution");
Verify(line,new(8,1,0),.2,.3);
var single=line.GetPointInversion(new(1,2,3),.375,.375);
Check(single.U==.375&&single.PointOnCurve.GetDistance(line.Evaluate(.375))==0,"zero-width interval returns its exact point");

var constant=new CatmullRomInterpolationCurve(Enumerable.Repeat(new Vector3D(2,3,4),4).ToList());
Verify(constant,new(5,7,4));
Check(constant.GetPointInversion(new(5,7,4)).Distance==25,"zero-tangent curve returns a valid closest point");

var positions=new List<Vector3D>{new(0,0,0),new(3,7,1),new(-2,6,2),new(2,-4,-1),new(8,-1,3),new(5,8,0)};
var curves=new List<BezierInterpolationBase>{new CatmullRomInterpolationCurve(positions)};
curves.AddRange(Enum.GetValues<Parameterization>().Select(mode=>new BesselOverInterpolationCurve(positions,mode)));
var random=new Random(1234);
var clock=Stopwatch.StartNew();
foreach(var curve in curves)
{
    var original=curve.Curves.Select(segment=>segment.ControlPoints.ToArray()).ToArray();
    curve.Points.Clear(); // Inversion must not require cached display samples.
    foreach(double u in new[]{0.0,.003,.175,.499,.75,.999,1.0}) Verify(curve,curve.Evaluate(u));
    for(int query=0;query<8;query++)
        Verify(curve,new(random.NextDouble()*14-4,random.NextDouble()*16-6,random.NextDouble()*6-2),
            query%2==0?0:.23,query%2==0?1:.81);
    Verify(curve,new(2,1,4),.37,.37000001,1e-9);
    Check(curve.Curves.Select((segment,index)=>segment.ControlPoints.SequenceEqual(original[index])).All(value=>value),
        "inversion leaves source control points unchanged");
}
Console.WriteLine($"Reference-query batch: {clock.Elapsed.TotalMilliseconds:F1} ms (including dense reference sampling)");
foreach(var invalid in new[]{(-.1,1.0,1e-6),(.5,.4,1e-6),(0.0,1.1,1e-6),(double.NaN,1.0,1e-6),(0.0,1.0,0.0)})
{
    bool rejected=false;
    try{line.GetPointInversion(new(0,0,0),invalid.Item1,invalid.Item2,invalid.Item3);}
    catch(ArgumentOutOfRangeException){rejected=true;}
    Check(rejected,"invalid search argument rejected");
}
bool invalidPoint=false;
try{line.GetPointInversion(new(double.NaN,0,0));}catch(ArgumentException){invalidPoint=true;}
Check(invalidPoint,"nonfinite query rejected");
Console.WriteLine($"{checks} Bezier point inversion checks passed.");
