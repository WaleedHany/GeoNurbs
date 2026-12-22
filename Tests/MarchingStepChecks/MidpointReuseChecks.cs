using MarchingTrace = GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections.Marching.MarchingCurvePoints;
using SurfacrOfRevolution = GeoNurbs.Geometry.Surfaces.SurfaceOfRevolution;
using GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections;
using GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections.Marching;
using TangencyKind = GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections.TangencyClassification;
using GeoNurbs.Geometry.Surfaces;
using GeoNurbs.Geometry.Vectors;

static class MidpointReuseChecks
{
    public static void Run()
    {
        int checks=0;
        void Check(bool condition,string message) { checks++; if(!condition) throw new Exception(message); }
        var first=new CountedGraph(1);
        var second=new CountedGraph(0);
        var settings=new MarchingSettings { MidpointCheckStepThreshold=0 };
        var from=new[]{.5,.5,.5,.5};
        var to=new[]{.5,.55,.5,.55};
        bool straight=SurfaceBase.ValidateMidpointForReuseCheck(first,second,from,to,
            new(0,0,0),new(0,1,0),.2,settings,
            ()=>{first.Reset();second.Reset();},out int updates);
        Check(straight&&updates==0,"Already-correct tangential midpoint passes without Newton updates");
        Check(first.NormalCalls==1&&second.NormalCalls==1,"One normal/frame evaluation per surface is reused through validation and classification");
        Check(first.PointCalls==3&&second.PointCalls==3,"Analytic midpoint uses one frame sample, one position request and one second-order sample");
        Check(first.SecondUCalls==1&&second.SecondUCalls==1,"Curvature bundle evaluated once at the verified midpoint");
        var ring=new CountedRing();
        double angle=.01;
        var ringStart=new[]{.75,.5,.75,.5};
        var ringEnd=new[]{.5+Math.Cos(angle)/4,.5+Math.Sin(angle)/4,.5+Math.Cos(angle)/4,.5+Math.Sin(angle)/4};
        bool curved=SurfaceBase.ValidateMidpointForReuseCheck(ring,second,ringStart,ringEnd,
            new(1,0,0),new(0,1,0),Math.Sin(angle),settings,
            ()=>{ring.Reset();second.Reset();},out updates);
        Check(curved&&updates>0,"Off-curve UV midpoint is corrected and revalidated on a tangential ring");
        Check(ring.NormalKeys.Values.All(count=>count==1),"Accepted corrected midpoint reuses its trial normal rather than evaluating it again");
        var classified=SurfaceBase.ClassifyWithWrongEvaluationForReuseCheck(first,second,
            from,new[]{.55,.5,.55,.5});
        Check(classified.Kind==TangencyKind.Regular,"A cache at different UVs cannot supply the classification");
        Check(settings.MinimumStep==1e-5,"Default minimum step is 1e-5");
        Console.WriteLine($"Passed {checks} midpoint-reuse checks.");
    }
}

sealed class CountedGraph(double curvature):Graph(curvature,0,0)
{
    public int NormalCalls,PointCalls,SecondUCalls;
    public void Reset()=>NormalCalls=PointCalls=SecondUCalls=0;
    public override (Vector3D Normal,Vector3D TangentU,Vector3D TangentV) CalculateNormal(double u,double v)
    {NormalCalls++;return base.CalculateNormal(u,v);}
    public override Vector3D Evaluate(double u,double v){PointCalls++;return base.Evaluate(u,v);}
    protected override Vector3D AnalyticDerivativeUU(double u,double v){SecondUCalls++;return base.AnalyticDerivativeUU(u,v);}
}

sealed class CountedRing:TangentialRing
{
    public readonly Dictionary<(double,double),int> NormalKeys=new();
    public void Reset()=>NormalKeys.Clear();
    public override (Vector3D Normal,Vector3D TangentU,Vector3D TangentV) CalculateNormal(double u,double v)
    {NormalKeys.TryGetValue((u,v),out int count);NormalKeys[(u,v)]=count+1;return base.CalculateNormal(u,v);}
}

namespace GeoNurbs.Geometry.Surfaces
{
    public abstract partial class SurfaceBase
    {
        internal static bool ValidateMidpointForReuseCheck(SurfaceBase first,SurfaceBase second,double[] from,double[] to,
            Vector3D origin,Vector3D tangent,double step,MarchingSettings settings,Action reset,out int iterations,
            bool forceMidpointCheck=false)
        {
            var direction=ClassifyTangency(first,second,to[0],to[1],to[2],to[3]).Directions[0];
            if(direction.DotProduct(tangent)<0)direction=-direction;
            var endpoint=MarchPoint(first,second,to,direction);
            reset();
            return ValidateMarchSegment(first,second,from,to,origin,tangent,step,endpoint,true,settings,out iterations,forceMidpointCheck);
        }
        internal static TangencyAnalysis ClassifyWithWrongEvaluationForReuseCheck(SurfaceBase first,SurfaceBase second,
            double[] cached,double[] actual)
        {
            var evaluation=new MarchingEvaluationPair(first,second,cached);
            _=evaluation.First.UnitNormal;_=evaluation.Second.UnitNormal;
            return ClassifyTangency(first,second,actual[0],actual[1],actual[2],actual[3],1e-10,evaluation);
        }
    }
}
