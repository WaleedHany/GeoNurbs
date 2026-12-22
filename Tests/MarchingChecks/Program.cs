using GeoNurbs.Geometry.Surfaces;
using GeoNurbs.Geometry.Vectors;

int checks=0;
void Check(bool value,string message) { checks++;if(!value)throw new Exception(message); }
void Verify(MarchingTrace trace,SurfaceBase a,SurfaceBase b)
{
    foreach(var p in trace.Points)
    {
        Check(a.Evaluate(p.U1,p.V1).Subtract(b.Evaluate(p.U2,p.V2)).Norm()<=1.01e-7,"Surface residual");
        Check(new[]{p.U1,p.V1,p.U2,p.V2}.All(x=>x>=0&&x<=1&&double.IsFinite(x)),"Domain bounds");
        Check(double.IsFinite(p.Tangent.Norm()),"Finite tangent");
    }
}
var plane=new Graph(0,0,0,0,0);
foreach(double slope in new[]{1.0,1e-3,1e-7})
{
    var tilted=new Graph(0,0,0,slope,0);
    var traces=SurfaceBase.MarchingBranches(plane,tilted,.5,.5,.5,.5);
    Check(traces.Count==1,"One regular branch");
    Check(traces[0].Termination==MarchingTermination.Boundary,"Plane reaches boundary");
    Check(traces[0].Points.Count>10,"Plane advances");Verify(traces[0],plane,tilted);
}
// This 40-unit branch exceeded the 2,000-point budget in each direction
// when the angular step cap was reapplied even after exact corrections.
var longPlane=new Graph(0,0,0,0,0,yLength:40);
var nearlyParallel=new Graph(0,0,0,1e-3,0,yLength:40);
var longTrace=SurfaceBase.MarchingBranches(longPlane,nearlyParallel,.5,.5,.5,.5).Single();
Console.WriteLine($"Long near-tangent trace: {longTrace.Termination}, {longTrace.Points.Count} points.");
Check(longTrace.Termination==MarchingTermination.Boundary,"Long near-tangent trace reaches both boundaries");
Check(longTrace.Points.Min(p=>p.Point.Y)<-19.999&&longTrace.Points.Max(p=>p.Point.Y)>19.999,"Trace spans the full intersection");
Check(longTrace.Points.Count<300,"Successful near-tangent steps grow instead of exhausting the point budget");
Verify(longTrace,longPlane,nearlyParallel);
var positive=SurfaceBase.Marching(plane,new Graph(0,0,0,1,0),.5,.5,.5,.5);
var negative=SurfaceBase.Marching(plane,new Graph(0,0,0,1,0),.5,.5,.5,.5,direction:-1);
Check(positive[1].Point.Subtract(positive[0].Point).DotProduct(positive[0].Tangent)>0,"Positive predictor sign");
Check(negative[1].Point.Subtract(negative[0].Point).DotProduct(negative[0].Tangent)>0,"Negative predictor sign");
Check(positive[1].Point.Subtract(positive[0].Point).DotProduct(negative[1].Point.Subtract(negative[0].Point))<0,"Opposite directions");
var bowl=new Graph(1,0,1,0,0);
Check(SurfaceBase.ClassifyTangency(bowl,plane,.5,.5,.5,.5).Kind==TangencyKind.IsolatedContact,"Bowl contact");
var contact=SurfaceBase.MarchingBranches(bowl,plane,.5,.5,.5,.5);
Check(contact[0].Termination==MarchingTermination.IsolatedContact&&contact[0].Points.Count==1,"Contact does not fabricate curve");
var saddle=new Graph(1,0,-1,0,0);
var classification=SurfaceBase.ClassifyTangency(saddle,plane,.5,.5,.5,.5);
Check(classification.Kind==TangencyKind.Crossing&&classification.Directions.Count==2,"Saddle two directions");
var branches=SurfaceBase.MarchingBranches(saddle,plane,.5,.5,.5,.5);
Check(branches.Count==2,"Saddle traces both branches");
foreach(var trace in branches){Check(trace.Points.Count>10,"Saddle advances");Verify(trace,saddle,plane);}
var ellipse=new Graph(1,0,2,0,0);
var curvature=SurfaceBase.ComputePrincipalCurvatureDirections(ellipse,.5,.5)!.Value;
Check(Math.Abs(curvature.Curvatures[0]-4)<1e-10&&Math.Abs(curvature.Curvatures[1]-2)<1e-10,"Unit normal curvature");
Check(Math.Abs(curvature.Directions[0].DotProduct(curvature.Directions[1]))<1e-10,"Distinct diagonal directions");
var elevated=new Graph(0,0,0,0,0,1);
var circle=SurfaceBase.MarchingBranches(bowl,elevated,.75,.5,.75,.5);
Check(circle.Count==1&&circle[0].Termination==MarchingTermination.Closed,"Closed circle");
Check(circle[0].Points[0].Point.Subtract(circle[0].Points[^1].Point).Norm()<1e-12,"Exact loop endpoint");Verify(circle[0],bowl,elevated);
var shallowBowl=new Graph(.001,0,.001,0,0);
var shallowPlane=new Graph(0,0,0,0,0,.001);
var shallowCircle=SurfaceBase.MarchingBranches(shallowBowl,shallowPlane,.75,.5,.75,.5).Single();
Check(shallowCircle.Termination==MarchingTermination.Closed,"Near-tangent curved branch closes");
Check(shallowCircle.Points.All(p=>Math.Abs(Math.Sqrt(p.Point.X*p.Point.X+p.Point.Y*p.Point.Y)-1)<.0001),
    "Adaptive steps follow the near-tangent circle");
Verify(shallowCircle,shallowBowl,shallowPlane);
var coincident=SurfaceBase.MarchingBranches(plane,plane,.5,.5,.5,.5);
Check(coincident.Count==1&&coincident[0].Termination==MarchingTermination.UnresolvedTangency,"Coincident surfaces unresolved");
Check(SurfaceBase.MarchingBranches(plane,elevated,.5,.5,.5,.5)[0].Termination==MarchingTermination.InvalidInitialIntersectionPoint,"Reject nonintersection initial intersection point");
var invalid=SurfaceBase.MarchingBranches(plane,plane,double.NaN,.5,.5,.5);
Check(invalid[0].Termination==MarchingTermination.InvalidInitialIntersectionPoint,"Reject NaN parameters");
Check(SurfaceBase.ClassifyTangency(new Graph(1,0,0,0,0),plane,.5,.5,.5,.5).Kind==TangencyKind.RepeatedDirection,"Repeated contact direction");
var trough=new Graph(1,0,0,0,0);
var repeated=SurfaceBase.MarchingBranches(trough,plane,.5,.5,.5,.5);
Check(repeated.Count==1,"One repeated contact branch");
Check(repeated[0].Points.Count>10,"Repeated contact advances");Verify(repeated[0],trough,plane);
var mixed=new Graph(1,.4,-2,0,0);
var rotated=SurfaceBase.MarchingBranches(mixed,plane,.5,.5,.5,.5);
Check(rotated.Count==2,"Nondiagonal saddle two branches");
foreach(var trace in rotated) Verify(trace,mixed,plane);
var failed=SurfaceBase.MarchingBranches(bowl,elevated,.75,.5,.75,.5,
    new MarchingSettings{MaximumCorrections=1,MaximumRetries=1});
Check(failed[0].Termination==MarchingTermination.CorrectionFailed,"Failed branch has explicit status");
Check(failed[0].Points.Count==1,"Failed corrections do not append points");
var limited=SurfaceBase.MarchingBranches(bowl,elevated,.75,.5,.75,.5,new MarchingSettings{MaximumPoints=3});
Check(limited[0].Termination==MarchingTermination.PointLimit,"Point limit reported");
foreach(var trace in limited) Verify(trace,bowl,elevated);
var skew=new SkewGraph();
var skewCurvature=SurfaceBase.ComputePrincipalCurvatureDirections(skew,.5,.5)!.Value;
Check(Math.Abs(skewCurvature.Curvatures[0]-4)<1e-10&&Math.Abs(skewCurvature.Curvatures[1]-2)<1e-10,"Curvature invariant under skew chart");
var world1=skewCurvature.Su.Multiply(skewCurvature.Directions[0].X).Add(skewCurvature.Sv.Multiply(skewCurvature.Directions[0].Y)).Normalize();
var world2=skewCurvature.Su.Multiply(skewCurvature.Directions[1].X).Add(skewCurvature.Sv.Multiply(skewCurvature.Directions[1].Y)).Normalize();
Check(Math.Abs(world1.DotProduct(world2))<1e-10,"Skew principal directions orthogonal in world space");
var degenerate=new FlatDegenerate();
Check(SurfaceBase.ClassifyTangency(degenerate,plane,.5,.5,.5,.5).Kind==TangencyKind.Degenerate,"Degenerate frame classified");
var quarticContact=new Quartic(1);
var unresolved=SurfaceBase.MarchingBranches(quarticContact,plane,.5,.5,.5,.5);
Check(unresolved[0].Termination==MarchingTermination.UnresolvedTangency&&unresolved[0].Points.Count==1,"Quartic isolated contact does not fabricate a curve");
var quarticCrossing=new Quartic(-1);
var sampled=SurfaceBase.MarchingBranches(quarticCrossing,plane,.5,.5,.5,.5);
Check(sampled.Count==2,"Local subdivision recovers higher-order crossing");
foreach(var trace in sampled){Check(trace.Points.Count>10,"Sampled branch advances");Verify(trace,quarticCrossing,plane);}
Console.WriteLine($"Passed {checks} checks.");

// Quadratic graph in model space x=4(u-.5), y=4(v-.5).
sealed class Graph(double a,double b,double c,double d,double e,double height=0,double yLength=4):SurfaceBase
{
    public override Vector3D Evaluate(double u,double v){double x=4*(u-.5),y=yLength*(v-.5);return new(x,y,a*x*x+2*b*x*y+c*y*y+d*x+e*y+height);}
    public override Vector3D PartialDerivativeInU(double u,double v)=>new(4,0,4*(2*a*4*(u-.5)+2*b*yLength*(v-.5)+d));
    public override Vector3D PartialDerivativeInV(double u,double v)=>new(0,yLength,yLength*(2*b*4*(u-.5)+2*c*yLength*(v-.5)+e));
    public override Vector3D PartialDerivativeInUV(double u,double v)=>new(0,0,8*yLength*b);
    public override Vector3D SecondPartialDerivativeInU(double u,double v)=>new(0,0,32*a);
    public override Vector3D SecondPartialDerivativeInV(double u,double v)=>new(0,0,2*yLength*yLength*c);
}
sealed class SkewGraph:SurfaceBase
{
    public override Vector3D Evaluate(double u,double v){double x=4*(u-.5)+2*(v-.5),y=3*(v-.5);return new(x,y,x*x+2*y*y);}
    public override Vector3D PartialDerivativeInU(double u,double v)=>new(4,0,8*(4*(u-.5)+2*(v-.5)));
    public override Vector3D PartialDerivativeInV(double u,double v)=>new(2,3,4*(4*(u-.5)+2*(v-.5))+36*(v-.5));
    public override Vector3D PartialDerivativeInUV(double u,double v)=>new(0,0,16);
    public override Vector3D SecondPartialDerivativeInU(double u,double v)=>new(0,0,32);
    public override Vector3D SecondPartialDerivativeInV(double u,double v)=>new(0,0,44);
}
sealed class FlatDegenerate:SurfaceBase
{
    public override Vector3D Evaluate(double u,double v)=>Vector3D.Zero;
    public override Vector3D PartialDerivativeInU(double u,double v)=>Vector3D.Zero;
    public override Vector3D PartialDerivativeInV(double u,double v)=>Vector3D.Zero;
    public override Vector3D PartialDerivativeInUV(double u,double v)=>Vector3D.Zero;
    public override Vector3D SecondPartialDerivativeInU(double u,double v)=>Vector3D.Zero;
    public override Vector3D SecondPartialDerivativeInV(double u,double v)=>Vector3D.Zero;
}
sealed class Quartic(double sign):SurfaceBase
{
    public override Vector3D Evaluate(double u,double v){double x=4*(u-.5),y=4*(v-.5);return new(x,y,Math.Pow(x,4)+sign*Math.Pow(y,4));}
    public override Vector3D PartialDerivativeInU(double u,double v)=>new(4,0,16*Math.Pow(4*(u-.5),3));
    public override Vector3D PartialDerivativeInV(double u,double v)=>new(0,4,16*sign*Math.Pow(4*(v-.5),3));
    public override Vector3D PartialDerivativeInUV(double u,double v)=>Vector3D.Zero;
    public override Vector3D SecondPartialDerivativeInU(double u,double v)=>new(0,0,192*Math.Pow(4*(u-.5),2));
    public override Vector3D SecondPartialDerivativeInV(double u,double v)=>new(0,0,192*sign*Math.Pow(4*(v-.5),2));
}
