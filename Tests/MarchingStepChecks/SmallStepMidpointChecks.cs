using MarchingTrace = GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections.Marching.MarchingCurvePoints;
using SurfacrOfRevolution = GeoNurbs.Geometry.Surfaces.SurfaceOfRevolution;
using GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections;
using GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections.Marching;
using TangencyKind = GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections.TangencyClassification;
using GeoNurbs.Geometry.Surfaces;
using GeoNurbs.Geometry.Vectors;

static class SmallStepMidpointChecks
{
    public static void Run()
    {
        int checks=0;
        void Check(bool condition,string message) { checks++;if(!condition)throw new Exception(message); }
        var first=new CountedGraph(1);
        var second=new CountedGraph(0);
        bool Validate(double step,double length,MarchingSettings settings,bool force=false,Vector3D? tangent=null)
            => SurfaceBase.ValidateMidpointForReuseCheck(first,second,
                new[]{.5,.5,.5,.5},new[]{.5,.5+length/4,.5,.5+length/4},
                new(0,0,0),tangent??new(0,1,0),step,settings,
                ()=>{first.Reset();second.Reset();},out _,force);
        var stats=new MarchingStepDiagnostics();
        Check(Validate(.005,.005,new(){StepDiagnostics=stats}),"Small corrected segment accepted");
        Check(stats.SmallStepMidpointsSkipped==1&&stats.MidpointChecks==0,"Small segment bypasses midpoint validation");
        Check(first.NormalCalls==0&&second.NormalCalls==0&&first.PointCalls==0&&second.PointCalls==0,
            "Skipped midpoint performs no surface evaluations after endpoint validation");

        stats=new();
        Check(Validate(.005,.005,new(){MidpointCheckStepThreshold=0,StepDiagnostics=stats})&&
            stats.SmallStepMidpointsSkipped==0&&stats.MidpointChecks==1,"Zero cutoff restores full validation");
        stats=new();
        Check(Validate(.005,.005,new(){StepDiagnostics=stats},force:true)&&
            stats.SmallStepMidpointsSkipped==0&&stats.MidpointChecks==1,"Mandatory checks override the small-step shortcut");
        stats=new();
        Check(Validate(.02,.02,new(){StepDiagnostics=stats})&&stats.MidpointChecks==1&&stats.SmallStepMidpointsSkipped==0,
            "Steps above the cutoff retain midpoint validation");
        stats=new();
        Check(Validate(.005,.005,new(){MidpointCheckStepThreshold=.001,StepDiagnostics=stats})&&stats.MidpointChecks==1,
            "Configured cutoff controls eligibility");
        stats=new();
        Check(Validate(.001,.001,new(){MidpointCheckStepThreshold=1,ChordTolerance=.0001,StepDiagnostics=stats})&&stats.MidpointChecks==1,
            "Chord tolerance caps the skip cutoff for small geometry");
        stats=new();
        Check(Validate(.005,.02,new(){StepDiagnostics=stats})&&stats.SmallStepMidpointsSkipped==0&&stats.MidpointChecks==1,
            "A small projected step with a long actual chord is still checked");
        stats=new();
        Check(!Validate(.005,.005,new(){StepDiagnostics=stats},tangent:new(Math.Sin(.4),Math.Cos(.4),0))&&
            stats.SmallStepMidpointsSkipped==0,"Endpoint tangent continuity is enforced before skipping");

        var tracingStats=new MarchingStepDiagnostics();
        var traces=SurfaceBase.MarchingBranches(first,second,.5,.5,.5,.5,
            new(){InitialStep=.005,MaximumStep=.005,StepDiagnostics=tracingStats});
        Check(traces.Count==1&&traces[0].Termination==MarchingTermination.Boundary,
            "Small-step tangential tracing reaches both boundaries");
        Check(tracingStats.SmallStepMidpointsSkipped>100&&tracingStats.MidpointChecks>=2,
            "Tracing skips eligible steps while checking the first segment of each orientation");
        foreach(double invalid in new[]{-1.0,double.NaN,double.PositiveInfinity})
        {
            try { SurfaceBase.MarchingBranches(first,second,.5,.5,.5,.5,new(){MidpointCheckStepThreshold=invalid});
                Check(false,"Invalid midpoint cutoff accepted"); }
            catch(ArgumentOutOfRangeException) { Check(true,"Invalid midpoint cutoff rejected"); }
        }
        Console.WriteLine($"Passed {checks} small-step midpoint checks.");
    }
}
