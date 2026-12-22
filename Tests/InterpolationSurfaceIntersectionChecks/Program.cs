using GeoNurbs.Geometry.Curves.CurvesHelpers;
using GeoNurbs.Geometry.Surfaces;
using GeoNurbs.Geometry.Vectors;

int checks=0;
void Check(bool value,string message){if(!value)throw new Exception(message);checks++;Console.WriteLine("PASS "+message);}
var points=Enumerable.Range(0,4).Select(v=>Enumerable.Range(0,4)
    .Select(u=>new Vector3D(3*u,3*v,Math.Sin(u)*Math.Cos(v)*3)).ToList()).ToList();
foreach(var mode in Enum.GetValues<Parameterization>())
{
    var surface=BspLineInterpolationSurface.SetSurfaceFromGivenPoints(points,mode);
    var controls=surface.ControlPoints.Select(row=>row.ToArray()).ToArray();
    foreach(var uv in new[]{(0.0,.5),(1.0,.5),(.5,0.0),(.5,1.0)})
    {
        var frame=surface.CalculateNormal(uv.Item1,uv.Item2);
        Check(frame.Normal.Norm()>0&&double.IsFinite(frame.Normal.Norm()),"finite one-sided interpolation boundary normal "+mode+" "+uv);
    }
    Check(surface.EvaluatePointAndDerivatives(0,.5).TangentU.Norm()==0&&surface.EvaluatePointAndDerivatives(.5,0).TangentV.Norm()==0,
        "exact endpoint derivatives remain unchanged "+mode);
    surface.MinDomain=1e-5;surface.MaxDomain=1-1e-5;
    var clamped=surface.CalculateNormal(0,1);
    Check(clamped.TangentU.GetDistance(surface.EvaluatePointAndDerivatives(surface.MinDomain,surface.MaxDomain).TangentU)<1e-12
        &&clamped.TangentV.GetDistance(surface.EvaluatePointAndDerivatives(surface.MinDomain,surface.MaxDomain).TangentV)<1e-12,
        "normal override follows the configured base-class domain bounds "+mode);
    Check(Enumerable.Range(0,controls.Length).All(row=>surface.ControlPoints[row].SequenceEqual(controls[row])),
        "boundary normal evaluation does not modify the interpolation surface "+mode);
}
var curved=BspLineInterpolationSurface.SetSurfaceFromGivenPoints(points,Parameterization.Centripetal);
curved.Points=curved.EvaluateUniformGrid(40,40);
foreach(double height in new[]{-2.0,1.0})
{
    var plane=new NURBSsurface(new(){new(){new(-1,-1,height),new(10,-1,height)},new(){new(-1,10,height),new(10,10,height)}},1,1);
    plane.Points=plane.EvaluateUniformGrid(40,40);
    foreach(bool reverse in new[]{false,true})
    {
        // Before the fix, the -2 case throws while constructing a tangent plane.
        var traces=reverse?SurfaceBase.FindSurfaceIntersections(plane,curved):SurfaceBase.FindSurfaceIntersections(curved,plane);
        var found=traces.SelectMany(trace=>trace.Points).ToArray();
        Check(traces.Any(trace=>trace.Points.Count>2),"fixed-grid intersection returns a curve at Z="+height+", reverse="+reverse);
        Check(found.All(point=>double.IsFinite(point.Point.Norm())&&Math.Abs(point.Point.Z-height)<1e-6),
            "intersection points satisfy the cutting plane at Z="+height+", reverse="+reverse);
    }
}
var flatData=Enumerable.Range(0,4).Select(v=>Enumerable.Range(0,4)
    .Select(u=>new Vector3D(-1+11*u/3.0,-1+11*v/3.0,-2)).ToList()).ToList();
var flatInterpolation=BspLineInterpolationSurface.SetSurfaceFromGivenPoints(flatData,Parameterization.Centripetal);
flatInterpolation.Points=flatInterpolation.EvaluateUniformGrid(40,40);
Check(SurfaceBase.FindSurfaceIntersections(curved,flatInterpolation).Any(trace=>trace.Points.Count>2),
    "two interpolation surfaces can intersect through fixed-grid subdivision");
var flat=new NURBSsurface(new(){new(){new(-1,-1,0),new(1,-1,0)},new(){new(-1,1,0),new(1,1,0)}},1,1);
var collapsed=new NURBSsurface(new(){new(){new(0,0,1),new(0,0,1)},new(){new(0,0,1),new(0,0,1)}},1,1);
flat.Points=flat.EvaluateUniformGrid(2,2);collapsed.Points=collapsed.EvaluateUniformGrid(2,2);
Check(SurfaceBase.PreciseIntersection(collapsed,0,0,1,1,flat,0,0,1,1) is null,
    "a genuinely zero normal rejects only the refinement candidate");
flat.ControlPoints4D[0][0]=new(double.NaN,0,0,1);
Check(SurfaceBase.PreciseIntersection(flat,0,0,1,1,collapsed,0,0,1,1) is null,
    "a nonfinite refinement point is rejected before constructing a plane");
Console.WriteLine($"{checks} interpolation-surface intersection checks passed.");
