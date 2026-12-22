using MarchingTrace = GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections.Marching.MarchingCurvePoints;
using SurfacrOfRevolution = GeoNurbs.Geometry.Surfaces.SurfaceOfRevolution;
using GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections;
using GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections.Marching;
using TangencyKind = GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections.TangencyClassification;
using GeoNurbs.Geometry.Surfaces;
using GeoNurbs.Geometry.Vectors;

static class RobustnessChecks
{
    public static void Run()
    {
        int checks = 0;
        void Check(bool condition,string name) { checks++; if(!condition) throw new Exception(name); }
        var plane = new Graph(0,0,0);
        var bowl = new Graph(1,0,1);
        var contact = SurfaceBase.MarchingBranches(bowl,plane,.5,.5,.5,.5);
        Check(contact.Count==1 && contact[0].Termination==MarchingTermination.IsolatedContact && contact[0].Points.Count==1,"Isolated contact remains a point");
        var coincident=SurfaceBase.MarchingBranches(plane,plane,.5,.5,.5,.5);
        Check(coincident.Count==1 && coincident[0].Termination==MarchingTermination.UnresolvedTangency && coincident[0].Points.Count==1,"Coincident surfaces remain unresolved");
        var quartic=SurfaceBase.MarchingBranches(new Quartic(1),plane,.5,.5,.5,.5);
        Check(quartic.Count==1 && quartic[0].Points.Count==1 && quartic[0].Termination==MarchingTermination.UnresolvedTangency,"Higher-order isolated contact does not fabricate a curve");
        var quarticCrossing=SurfaceBase.MarchingBranches(new Quartic(-1),plane,.5,.5,.5,.5);
        Check(quarticCrossing.Count==2 && quarticCrossing.All(t=>t.Termination==MarchingTermination.Boundary),"Higher-order crossing keeps both branches");
        var invalid=SurfaceBase.MarchingBranches(plane,plane,double.NaN,.5,.5,.5);
        Check(invalid[0].Termination==MarchingTermination.InvalidInitialIntersectionPoint && invalid[0].Points.Count==0,"Invalid parameters rejected");
        var separated=SurfaceBase.MarchingBranches(plane,new Graph(0,0,0,height:1),.5,.5,.5,.5);
        Check(separated[0].Termination==MarchingTermination.InvalidInitialIntersectionPoint,"Nonintersection rejected");
        try { SurfaceBase.MarchingBranches(plane,plane,.5,.5,.5,.5,new(){ChordTolerance=0}); Check(false,"Invalid chord tolerance accepted"); }
        catch(ArgumentOutOfRangeException) { Check(true,"Invalid chord tolerance rejected"); }
        var level = new Graph(0,0,0,height:1);
        var failure=SurfaceBase.MarchingBranches(bowl,level,.75,.5,.75,.5,new(){MaximumNewtonIterations=1,MaximumMarchStepAdjustmentAttempts=1});
        Check(failure[0].Termination==MarchingTermination.CorrectionFailed && failure[0].Points.Count==1,"Failed correction does not append a point");
        var limited=SurfaceBase.MarchingBranches(bowl,level,.75,.5,.75,.5,new(){MaximumPoints=3});
        Check(limited[0].Termination==MarchingTermination.PointLimit,"Point budget remains explicit");

        var halfBowl=new Graph(1,0,1,xSize:2,xCenter:1);
        var halfPlane=new Graph(0,0,0,xSize:2,xCenter:1,height:1);
        var half=SurfaceBase.MarchingBranches(halfBowl,halfPlane,.5,.5,.5,.5,new(){MaximumStep=1.5});
        Check(half.Count==1 && half[0].Termination==MarchingTermination.Boundary &&
            half[0].Points.Min(p=>p.Point.Y)<-.99999 && half[0].Points.Max(p=>p.Point.Y)>.99999,
            "Half-circle reaches both surface boundaries");

        foreach(double radius in new[]{.001,1.0,1000.0})
        {
            var graph=new Graph(1,0,1,xSize:4*radius,ySize:4*radius);
            var flat=new Graph(0,0,0,xSize:4*radius,ySize:4*radius,height:radius*radius);
            double tolerance=radius==.001?1e-7:.01;
            var counters=new MarchingStepDiagnostics();
            var settings=new MarchingSettings { InitialStep=radius==1?1.5:.05,
                MaximumStep=radius==1000?100:1.5,ChordTolerance=tolerance,
                DistanceTolerance=radius==.001?1e-12:1e-7,StepDiagnostics=counters,MaximumPoints=5000 };
            var traces=SurfaceBase.MarchingBranches(graph,flat,.75,.5,.75,.5,settings);
            Check(traces.Count==1 && traces[0].Termination==MarchingTermination.Closed,$"Circle radius {radius} closes");
            var points=traces[0].Points;
            Check(points.All(p=>(graph.Evaluate(p.U1,p.V1)-flat.Evaluate(p.U2,p.V2)).Norm()<=settings.DistanceTolerance*1.01),$"Circle radius {radius} stays on both surfaces");
            double deviation=0,travel=0;
            for(int i=1;i<points.Count;i++)
            {
                var middle=.5*(points[i].Point+points[i-1].Point);
                deviation=Math.Max(deviation,radius-Math.Sqrt(middle.X*middle.X+middle.Y*middle.Y));
                travel+=(points[i].Point-points[i-1].Point).Norm();
            }
            Check(deviation<=tolerance*1.05,$"Circle radius {radius} chord tolerance");
            Check(travel<2*Math.PI*radius*1.1,$"Circle radius {radius} closes on the first lap");
            if(radius==1) Check(counters.CorrectionFailures+counters.GeometricRejections>0,"Oversized initial step triggers rejection and recovery");
        }
        Console.WriteLine($"Passed {checks} additional robustness checks.");
    }
}

sealed class Quartic(double sign):Graph(0,0,0)
{
    public override Vector3D Evaluate(double u,double v)=>new(4*(u-.5),4*(v-.5),Math.Pow(4*(u-.5),4)+sign*Math.Pow(4*(v-.5),4));
    protected override Vector3D AnalyticTangentU(double u,double v)=>new(4,0,16*Math.Pow(4*(u-.5),3));
    protected override Vector3D AnalyticTangentV(double u,double v)=>new(0,4,16*sign*Math.Pow(4*(v-.5),3));
    protected override Vector3D AnalyticDerivativeUU(double u,double v)=>new(0,0,192*Math.Pow(4*(u-.5),2));
    protected override Vector3D AnalyticDerivativeUV(double u,double v)=>Vector3D.Zero;
    protected override Vector3D AnalyticDerivativeVV(double u,double v)=>new(0,0,192*sign*Math.Pow(4*(v-.5),2));
}
