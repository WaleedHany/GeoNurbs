using System.Diagnostics;
using System.Reflection;
using GeoNurbs.Geometry.Surfaces;
using GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections;
using GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections.Marching;
using GeoNurbs.Geometry.Vectors;
using GeoNurbs.Geometry.Curves.CurvesHelpers;

int checks=0;
void Check(bool condition,string message)
{
  if(!condition) throw new Exception(message);
  checks++;Console.WriteLine("PASS "+message);
}
var first=new NURBSsurface(new(){new(){new(0,0,0),new(1,0,0)},new(){new(0,1,0),new(1,1,0)}},1,1);
var second=new NURBSsurface(new(){new(){new(0,.5,-.5),new(1,.5,-.5)},new(){new(0,.5,.5),new(1,.5,.5)}},1,1);
var shortSettings=new MarchingSettings { MaximumPoints=3,RecoverIncompleteIntersectionTraces=false };
var right=SurfaceBase.MarchingBranches(first,second,.05,.5,.05,.5,shortSettings).Single();
Check(right.StartTermination==MarchingTermination.Boundary&&right.EndTermination==MarchingTermination.PointLimit,
    "merged trace records independent boundary and point-limit ends");
var continueMethod=typeof(SurfaceBase).GetMethod("ContinueIntersectionTraceFromEndpoint",BindingFlags.NonPublic|BindingFlags.Static)!;
MarchingCurvePoints Continue(SurfaceBase a,SurfaceBase b,MarchingCurvePoints trace,bool atStart,MarchingSettings settings)
  => (MarchingCurvePoints)continueMethod.Invoke(null,new object?[]{a,b,trace,atStart,0,settings,null})!;
var originals=right.Points.Select(point=>(point.Point,point.Tangent)).ToArray();
var recovered=Continue(first,second,right,false,new MarchingSettings{MaximumAdditionalRecoveryPoints=32});
Check(recovered.Points.Count>right.Points.Count&&recovered.Termination==MarchingTermination.Boundary,
    "failed end continues to the boundary");
Check(recovered.StartTermination==MarchingTermination.Boundary&&recovered.EndTermination==MarchingTermination.Boundary,
    "completed end status is preserved while failed end is updated");
Check(recovered.Points.Take(right.Points.Count).SequenceEqual(right.Points),"end recovery keeps the accepted prefix");
Check(right.Points.Select(point=>(point.Point,point.Tangent)).SequenceEqual(originals),"recovery does not mutate original points or tangents");
Check(recovered.Points.Zip(recovered.Points.Skip(1)).All(pair=>pair.First.Point.GetDistance(pair.Second.Point)>0),
    "joining endpoint is not duplicated");
var left=SurfaceBase.MarchingBranches(first,second,.95,.5,.95,.5,shortSettings).Single();
Check(left.StartTermination==MarchingTermination.PointLimit&&left.EndTermination==MarchingTermination.Boundary,
    "opposite trace has the failure at its first end");
var leftCopy=left.Points.Select(point=>(point.Point,point.Tangent)).ToArray();
var leftRecovered=Continue(first,second,left,true,new MarchingSettings{MaximumAdditionalRecoveryPoints=32});
Check(leftRecovered.Termination==MarchingTermination.Boundary&&leftRecovered.Points[0].U1<1e-10,
    "start-end recovery extends in the outward direction");
Check(leftRecovered.Points.TakeLast(left.Points.Count).Select(point=>point.Point).SequenceEqual(left.Points.Select(point=>point.Point)),
    "start recovery preserves the accepted suffix");
Check(left.Points.Select(point=>(point.Point,point.Tangent)).SequenceEqual(leftCopy),"start recovery leaves original tangents untouched");
var limited=Continue(first,second,right,false,new MarchingSettings{MaximumAdditionalRecoveryPoints=2});
Check(limited.Points.Count==right.Points.Count+2&&limited.EndTermination==MarchingTermination.PointLimit,
    "additional point budget is enforced without claiming completion");

// A one-shot partial trace on a circle must close against its full original path.
double[] coefficients={.25,-.25,.25};
var bowl=new NURBSsurface(Enumerable.Range(0,3).Select(v=>Enumerable.Range(0,3)
    .Select(u=>new Vector3D(u*.5,v*.5,coefficients[u]+coefficients[v]-.09)).ToList()).ToList(),2,2);
var circle=SurfaceBase.MarchingBranches(first,bowl,.8,.5,.8,.5,new MarchingSettings{MaximumPoints=5}).Single();
Check(circle.StartTermination==MarchingTermination.PointLimit&&circle.EndTermination==MarchingTermination.PointLimit,
    "circle test begins with two incomplete ends");
var closed=Continue(first,bowl,circle,false,new MarchingSettings{MaximumAdditionalRecoveryPoints=128});
Check(closed.Termination==MarchingTermination.Closed&&closed.Points[0].Point.GetDistance(closed.Points[^1].Point)==0,
    "continuation closes against the full prefix start");
Check(closed.Points.Count>circle.Points.Count+8,"continuation does not close immediately at its recovery endpoint");

var dispatch=typeof(SurfaceBase).GetMethod("TraceSurfaceIntersectionsFromInitialPoints",BindingFlags.Static|BindingFlags.NonPublic)!;
var initialPoints=new[]{.05,.1,.12,.14,.16}.Select(u=>new SurfaceIntersectionPoint(u,.5,u,.5,new(u,.5,0))).ToArray();
List<SurfaceIntersection> Dispatch(MarchingSettings settings,AdaptiveIntersectionDiagnostics diagnostics)
  => (List<SurfaceIntersection>)dispatch.Invoke(null,new object[]{first,second,initialPoints,diagnostics,settings})!;
var offDiagnostics=new AdaptiveIntersectionDiagnostics();
var off=Dispatch(shortSettings,offDiagnostics);
var onDiagnostics=new AdaptiveIntersectionDiagnostics();
var on=Dispatch(new MarchingSettings{MaximumPoints=3},onDiagnostics);
Check(onDiagnostics.EndpointRecoveryAttempts>0&&onDiagnostics.EndpointRecoveryPointsAdded>0,"covered candidate triggers endpoint continuation");
Check(onDiagnostics.MarchesStarted<offDiagnostics.MarchesStarted,"endpoint recovery reduces fresh marching calls");
Check(on.Any(trace=>trace.StartTermination==MarchingTermination.Boundary&&trace.EndTermination==MarchingTermination.Boundary),
    "recovered solve reports both boundary endpoints");
Check(offDiagnostics.EndpointRecoveryAttempts==0,"rollback switch disables all endpoint recovery");
var boundedDiagnostics=new AdaptiveIntersectionDiagnostics();
var bounded=Dispatch(new MarchingSettings{MaximumPoints=3,MaximumEndpointRecoveryAttempts=1,
    MaximumAdditionalRecoveryPoints=1,MaximumFreshStartsPerIncompleteTrace=0},boundedDiagnostics);
Check(boundedDiagnostics.EndpointRecoveryAttempts==1&&boundedDiagnostics.RecoveryCandidatesDeferred>0,
    "solve-wide attempt budget prevents repeated recovery at covered candidates");
Check(bounded.Any(trace=>trace.Termination==MarchingTermination.PointLimit),"exhausted recovery stays explicitly incomplete");
var outsidePoints=initialPoints.Append(new SurfaceIntersectionPoint(.8,.5,.8,.5,new(.8,.5,0))).ToArray();
var outsideDiagnostics=new AdaptiveIntersectionDiagnostics();
var outside=(List<SurfaceIntersection>)dispatch.Invoke(null,new object[]{first,second,outsidePoints,outsideDiagnostics,
    new MarchingSettings{MaximumPoints=3,MaximumEndpointRecoveryAttempts=1,MaximumAdditionalRecoveryPoints=1,
        MaximumFreshStartsPerIncompleteTrace=0}})!;
Check(outsideDiagnostics.MarchesStarted>=2&&outside.SelectMany(trace=>trace.Points).Any(point=>Math.Abs(point.U1-.8)<1e-10),
    "candidate outside current coverage can still start a new march after budgets are exhausted");

var recoveryMethod=typeof(SurfaceBase).GetMethod("RecoverIncompleteIntersectionTrace",BindingFlags.NonPublic|BindingFlags.Static)!;
var attempts=new HashSet<(double,double,double,double,double,double,double,int)>();
var noProgress=recovered with { Termination=MarchingTermination.CorrectionFailed,EndTermination=MarchingTermination.CorrectionFailed };
var noProgressDiagnostics=new AdaptiveIntersectionDiagnostics();
var unchanged=(MarchingCurvePoints)recoveryMethod.Invoke(null,new object[]{first,second,noProgress,attempts,new MarchingSettings(),noProgressDiagnostics})!;
int attemptCount=noProgressDiagnostics.EndpointRecoveryAttempts;
recoveryMethod.Invoke(null,new object[]{first,second,unchanged,attempts,new MarchingSettings(),noProgressDiagnostics});
Check(ReferenceEquals(unchanged,noProgress),"no-progress recovery returns the original trace");
Check(attemptCount>0&&noProgressDiagnostics.EndpointRecoveryAttempts==attemptCount,
    "an unchanged endpoint is not retried with identical recovery settings");
foreach(var completed in new[]{recovered,closed})
{
  var completeAttempts=new HashSet<(double,double,double,double,double,double,double,int)>();
  var same=(MarchingCurvePoints)recoveryMethod.Invoke(null,new object[]{first,second,completed,completeAttempts,
      new MarchingSettings(),new AdaptiveIntersectionDiagnostics()})!;
  Check(ReferenceEquals(same,completed)&&completeAttempts.Count==0,"completed boundary or closed ends are never retried");
}

var sourceSettings=new MarchingSettings{DistanceTolerance=2e-8,MinimumStep=2e-5,InitialStep=.06,MaximumStep=.3,
    ChordTolerance=.003,MaximumTangentTurn=.2,NearTangencyThreshold=.1,ExactTangencyThreshold=1e-8,
    MidpointCheckStepThreshold=.02,StepDiagnostics=new MarchingStepDiagnostics(),UseCurvatureStepControl=false,
    VerifyLocalTraceContinuation=false,MaximumLocalCoverageStepAttempts=7,ReuseBoundaryIntersectionCurves=false,
    UseTraceBoundsRejection=false,ReusePreviousTraceSegment=false,ReuseKnownBoundaryCandidates=false,ShareBoundarySurfaceEvaluations=false,
    UseBoundaryFinishingCorrection=false};
var factory=typeof(SurfaceBase).GetMethod("CreateEndpointRecoverySettings",BindingFlags.NonPublic|BindingFlags.Static)!;
var copied=(MarchingSettings)factory.Invoke(null,new object[]{sourceSettings,10,1})!;
var changedProperties=new HashSet<string>{"InitialStep","MaximumPoints","MaximumNewtonIterations","RecoverIncompleteIntersectionTraces"};
Check(typeof(MarchingSettings).GetProperties().Where(property=>!changedProperties.Contains(property.Name))
    .All(property=>Equals(property.GetValue(sourceSettings),property.GetValue(copied))),
    "recovery settings preserve all other acceptance and diagnostic settings");

double[] parabola={.25,-.25,.25};
var cylinder=new NURBSsurface(Enumerable.Range(0,3).Select(v=>Enumerable.Range(0,2)
    .Select(u=>new Vector3D(u,v*.5,parabola[v])).ToList()).ToList(),1,2);
var tangential=SurfaceBase.MarchingBranches(first,cylinder,.05,.5,.05,.5,shortSettings).Single();
var tangentialRecovered=Continue(first,cylinder,tangential,false,new MarchingSettings{MaximumAdditionalRecoveryPoints=64});
Check(tangentialRecovered.Points.Count>tangential.Points.Count&&tangentialRecovered.EndTermination==MarchingTermination.Boundary,
    "repeated tangential contact can continue from a failed endpoint");
Check(tangentialRecovered.Points.All(point=>point.Point.GetDistance(cylinder.Evaluate(point.U2,point.V2))<1e-7),
    "tangential recovery points stay on both surfaces");

var crossingSurface=new NURBSsurface(new(){new(){new(0,0,.25),new(1,0,-.25)},new(){new(0,1,-.25),new(1,1,.25)}},1,1);
var crossingAnalysis=SurfaceBase.ClassifyTangency(first,crossingSurface,.5,.5,.5,.5);
var handle=typeof(SurfaceBase).GetMethod("TryHandleCandidateOnIncompleteTrace",BindingFlags.NonPublic|BindingFlags.Static)!;
var cacheType=typeof(SurfaceBase).GetNestedType("AdaptiveTraceInversion",BindingFlags.NonPublic)!;
var caches=Activator.CreateInstance(typeof(Dictionary<,>).MakeGenericType(typeof(MarchingCurvePoints),cacheType))!;
bool crossingSkipped=(bool)handle.Invoke(null,new object[]{first,crossingSurface,new[]{.5,.5,.5,.5},crossingAnalysis,
    new List<MarchingCurvePoints>(),caches,new HashSet<(double,double,double,double,double,double,double,int)>(),
    new List<MarchingPoint>(),new MarchingSettings{MaximumFreshStartsPerIncompleteTrace=0},new AdaptiveIntersectionDiagnostics()})!;
Check(!crossingSkipped,"crossing candidates bypass recovery suppression even with no fresh-start budget");

var example=ExampleSurfaces.Create();
var without=new MarchingSettings{RecoverIncompleteIntersectionTraces=false};
var with=new MarchingSettings();
var before=SurfaceBase.FindSurfaceIntersections(example.First,example.Second,without);
var after=SurfaceBase.FindSurfaceIntersections(example.First,example.Second,with);
Check(after.Count==before.Count&&after.Count==3,"reported fixed-grid example retains all three components");
foreach(var trace in before)
  Check(after.Any(other=>Covers(other,trace,with)),"fixed-grid endpoint recovery preserves original sample coverage");
var adaptiveBefore=SurfaceBase.FindSurfaceIntersectionsAdaptive(example.First,example.Second,marchingSettings:without);
var adaptiveAfter=SurfaceBase.FindSurfaceIntersectionsAdaptive(example.First,example.Second,marchingSettings:with);
foreach(var trace in adaptiveBefore.Intersections)
  Check(adaptiveAfter.Intersections.Any(other=>Covers(other,trace,with)),"adaptive endpoint recovery preserves original sample coverage");
var bezierBefore=SurfaceBase.FindSurfaceIntersectionsAdaptiveBezier(example.First,example.Second,marchingSettings:without);
var bezierAfter=SurfaceBase.FindSurfaceIntersectionsAdaptiveBezier(example.First,example.Second,marchingSettings:with);
foreach(var trace in bezierBefore.Intersections)
  Check(bezierAfter.Intersections.Any(other=>Covers(other,trace,with)),"Bezier endpoint recovery preserves original sample coverage");

var offTimes=new List<double>();var onTimes=new List<double>();
for(int round=0;round<7;round++)
  foreach(bool recover in round%2==0?new[]{false,true}:new[]{true,false})
  {
    var watch=Stopwatch.StartNew();
    SurfaceBase.FindSurfaceIntersections(example.First,example.Second,recover?with:without);
    (recover?onTimes:offTimes).Add(watch.Elapsed.TotalMilliseconds);
  }
Console.WriteLine($"Reported example fixed-grid median: filtering only={offTimes.Order().ElementAt(3):F2} ms; endpoint recovery={onTimes.Order().ElementAt(3):F2} ms");
Console.WriteLine($"Adaptive: fresh marches {adaptiveBefore.Diagnostics.MarchesStarted} -> {adaptiveAfter.Diagnostics.MarchesStarted}; recovery attempts {adaptiveAfter.Diagnostics.EndpointRecoveryAttempts}; points added {adaptiveAfter.Diagnostics.EndpointRecoveryPointsAdded}");
foreach(var invalid in new[]{new MarchingSettings{MaximumEndpointRecoveryAttempts=0},
    new MarchingSettings{MaximumAdditionalRecoveryPoints=0},new MarchingSettings{MaximumFreshStartsPerIncompleteTrace=-1}})
{
  bool rejected=false;
  try { SurfaceBase.FindSurfaceIntersections(example.First,example.Second,invalid); }
  catch(ArgumentOutOfRangeException) { rejected=true; }
  Check(rejected,"invalid endpoint recovery budget is rejected");
}
Check(new MarchingSettings().MinimumStep==1e-5,"boundary finishing does not lower the global minimum step");
Check(after.Count==3 && after.All(t=>t.StartTermination==MarchingTermination.Boundary && t.EndTermination==MarchingTermination.Boundary),
    "4x5 interpolation example finishes all three curves at their boundaries");
var boundaryRollback=SurfaceBase.FindSurfaceIntersections(example.First,example.Second,new MarchingSettings{UseBoundaryFinishingCorrection=false});
Check(boundaryRollback.Any(t=>t.Termination==MarchingTermination.CorrectionFailed),"boundary-finishing rollback restores the original incomplete trace");
foreach(var trace in boundaryRollback)
    Check(after.Any(other=>Covers(other,trace,with)),"boundary finishing preserves every original fixed-grid component");
var adaptiveBoundaryRollback=SurfaceBase.FindSurfaceIntersectionsAdaptive(example.First,example.Second,
    marchingSettings:new MarchingSettings{UseBoundaryFinishingCorrection=false});
foreach(var trace in adaptiveBoundaryRollback.Intersections)
    Check(adaptiveAfter.Intersections.Any(other=>Covers(other,trace,with)),"boundary finishing preserves every original adaptive component");
var bezierBoundaryRollback=SurfaceBase.FindSurfaceIntersectionsAdaptiveBezier(example.First,example.Second,
    marchingSettings:new MarchingSettings{UseBoundaryFinishingCorrection=false});
foreach(var trace in bezierBoundaryRollback.Intersections)
    Check(bezierAfter.Intersections.Any(other=>Covers(other,trace,with)),"boundary finishing preserves every original Bezier-adaptive component");
Check(after.SelectMany(t=>t.Points).Any(p=>p.V2==0 && p.Point.GetDistance(new(61.09738023934598,.9673314556954725,7.652682761552894))<1e-5),
    "the failed 4x5 tail reaches an exactly constrained boundary point");
Check(after.SelectMany(t=>t.Points).All(p=>example.First.Evaluate(p.U1,p.V1).GetDistance(example.Second.Evaluate(p.U2,p.V2))<=1e-7),
    "4x5 boundary finishing retains positional accuracy");
var interpolationCut=BspLineInterpolationSurface.SetSurfaceFromGivenPoints(Enumerable.Range(0,4).Select(v=>Enumerable.Range(0,4)
    .Select(u=>new Vector3D(3*u,3*v,Math.Sin(u)*Math.Cos(v)*3)).ToList()).ToList(),Parameterization.Centripetal);
var cutPlane=new NURBSsurface(new(){new(){new(-1,-1,1),new(10,-1,1)},new(){new(-1,10,1),new(10,10,1)}},1,1);
interpolationCut.Points=interpolationCut.EvaluateUniformGrid(40,40);cutPlane.Points=cutPlane.EvaluateUniformGrid(40,40);
var finishedCut=SurfaceBase.FindSurfaceIntersections(interpolationCut,cutPlane);
Check(finishedCut.Count==1 && finishedCut[0].Curve is not null && finishedCut[0].Point is null &&
    finishedCut[0].StartTermination==MarchingTermination.Boundary && finishedCut[0].EndTermination==MarchingTermination.Boundary,
    "Z=1 cut finishes as one complete curve without duplicate traces or a separate contact");
Check(finishedCut[0].Points[0].V1==0 && finishedCut[0].Points[^1].V1==0,
    "both Z=1 endpoints lie exactly on the interpolation boundary");
Check(finishedCut[0].Points.All(p=>interpolationCut.Evaluate(p.U1,p.V1).GetDistance(cutPlane.Evaluate(p.U2,p.V2))<=1e-7),
    "Z=1 finished curve satisfies both surfaces");
// Replay the two original interior starts so this rollback check depends only on
// boundary finishing. Full-step grid refinement now reaches different starting points.
var rollbackStarts = new[]
{
    new SurfaceIntersectionPoint(0.1782467388027084, 0.01197530459115424, 0.19090309853735954, 0.09156427098539051,
        interpolationCut.Evaluate(0.1782467388027084, 0.01197530459115424)),
    new SurfaceIntersectionPoint(0.17840783154097034, 0.020542171412617626, 0.1910578650504309, 0.09281382728828323,
        interpolationCut.Evaluate(0.17840783154097034, 0.020542171412617626))
};
var unfinishedCut=(List<SurfaceIntersection>)dispatch.Invoke(null,new object?[]{interpolationCut,cutPlane,
    rollbackStarts,null,new MarchingSettings{UseBoundaryFinishingCorrection=false}})!;
Check(unfinishedCut.Count(t=>t.Curve is not null)==2 && unfinishedCut.Any(t=>t.Termination==MarchingTermination.CorrectionFailed),
    "Z=1 rollback reproduces the incomplete duplicate curves");
var finishMethod=typeof(SurfaceBase).GetMethod("TryFinishMarchAtBoundary",BindingFlags.Static|BindingFlags.NonPublic)!;
var finishFrom=new[]{.5,.5,.5,.5};var finishVelocity=new[]{1d,0d,1d,0d};
foreach(var test in new[]{(new Vector3D(1,0,0),.5,true),(new Vector3D(-1,0,0),.5,false),(new Vector3D(1,0,0),.01,false)})
{
    object?[] call={first,second,finishFrom,finishVelocity,new Vector3D(.5,.5,0),test.Item1,test.Item2,new MarchingSettings(),null};
    bool accepted=(bool)finishMethod.Invoke(null,call)!;
    Check(accepted==test.Item3,"boundary corrector accepts only a nearby forward endpoint");
    if(accepted){var endpoint=(MarchingPoint)call[^1]!;Check(endpoint.U1==1 && endpoint.Point.GetDistance(new(1,.5,0))<1e-7,
        "boundary corrector also supports a U=1 edge");}
}
Check(finishFrom.SequenceEqual(new[]{.5,.5,.5,.5}) && finishVelocity.SequenceEqual(new[]{1d,0d,1d,0d}),
    "boundary correction leaves its input parameters and rates unchanged");
Console.WriteLine($"{checks} endpoint recovery checks passed.");

static bool Covers(SurfaceIntersection covering,SurfaceIntersection candidate,MarchingSettings settings)
{
  var cacheType=typeof(SurfaceBase).GetNestedType("AdaptiveTraceInversion",BindingFlags.NonPublic)!;
  var search=Activator.CreateInstance(cacheType,new object[]{covering.Points,false})!;
  var method=typeof(SurfaceBase).GetMethod("DoesIntersectionTraceCoverTrace",BindingFlags.Static|BindingFlags.NonPublic)!;
  return (bool)method.Invoke(null,new object?[]{covering.Points[0].Surface1,covering.Points[0].Surface2,search,
      new MarchingCurvePoints(covering.Points,covering.Termination!.Value),
      new MarchingCurvePoints(candidate.Points,candidate.Termination!.Value),settings,null})!;
}
