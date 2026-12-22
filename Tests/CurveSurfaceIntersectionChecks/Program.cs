using GeoNurbs.Geometry.Curves;
using GeoNurbs.Geometry.Curves.SplineCurves;
using GeoNurbs.Geometry.Curves.CurvesHelpers;
using GeoNurbs.Geometry.Surfaces;
using GeoNurbs.Geometry.Vectors;
using System.Diagnostics;
using System.Reflection;

// Compare the experiment with the original recovery flow without changing production defaults.
if (args.Contains("--distance-fallback"))
  typeof(CurveSurfaceIntersectionSettings).GetProperty(nameof(CurveSurfaceIntersectionSettings.UseDistanceMinimizationFallback))!
      .SetValue(typeof(SurfaceBase).GetField("DefaultCurveSurfaceSettings", BindingFlags.NonPublic | BindingFlags.Static)!.GetValue(null), true);

if (args.Contains("--endpoint-recovery"))
  typeof(CurveSurfaceIntersectionSettings).GetProperty(nameof(CurveSurfaceIntersectionSettings.UseEndpointProjectionRecovery))!
      .SetValue(typeof(SurfaceBase).GetField("DefaultCurveSurfaceSettings", BindingFlags.NonPublic | BindingFlags.Static)!.GetValue(null), true);

int checks=0;
void Check(bool condition,string name){if(!condition)throw new Exception(name);checks++;Console.WriteLine("PASS "+name);}
const double contact=.3737;
var plane=new GraphSurface((u,v)=>0,(u,v)=>0,(u,v)=>0,(u,v)=>0,(u,v)=>0,(u,v)=>0);
bool useBoundAwareCorrection = !args.Contains("--without-bound-aware-correction");
typeof(CurveSurfaceIntersectionSettings).GetProperty(nameof(CurveSurfaceIntersectionSettings.UseBoundAwareCorrection))!
    .SetValue(typeof(SurfaceBase).GetField("DefaultCurveSurfaceSettings",BindingFlags.NonPublic|BindingFlags.Static)!.GetValue(null),useBoundAwareCorrection);
var settings=new CurveSurfaceIntersectionSettings { UseDistanceMinimizationFallback = args.Contains("--distance-fallback"), UseBoundAwareCorrection = useBoundAwareCorrection };
AnalyticCurve Curve(Func<double,double> z,Func<double,double> dz,Func<double,double> ddz) => new(t=>new(t,.47,z(t)),t=>new(1,0,dz(t)),t=>new(0,0,ddz(t)));
(double U1,double V1,double U)? Refine(SurfaceBase surface,CurveBase curve,CurveSurfaceIntersectionSettings? options=null)
    => SurfaceBase.PreciseIntersectionWithCurve(surface,0,0,surface.Points.Count-1,surface.Points[0].Count-1,curve,0,curve.Points.Count-1,surface.Points,options??settings);
void Verify((double U1,double V1,double U)? hit,SurfaceBase surface,CurveBase curve,string name,double? expected=null){
    Check(hit.HasValue,name+" found");var value=hit!.Value;
    Check(surface.Evaluate(value.U1,value.V1).GetDistance(curve.Evaluate(value.U))<=settings.PositionTolerance,name+" verified gap");
    Check(value.U>=0&&value.U<=1&&value.U1>=0&&value.U1<=1&&value.V1>=0&&value.V1<=1,name+" bounded parameters");
    if(expected is {} t)Check(Math.Abs(value.U-t)<1e-6,name+" parameter accuracy");
}
var ordinary=Curve(t=>t-contact,t=>1,t=>0);Verify(Refine(plane,ordinary),plane,ordinary,"ordinary crossing",contact);
var tangent=Curve(t=>Math.Pow(t-contact,2),t=>2*(t-contact),t=>2);
Verify(Refine(plane,tangent),plane,tangent,"off-grid tangency",contact);
foreach(double slope in new[]{1e-3,1e-7,1e-13}){
    var shallow=Curve(t=>slope*(t-contact),t=>slope,t=>0);
    Verify(Refine(plane,shallow),plane,shallow,"shallow crossing "+slope,contact);
}
var miss=Curve(t=>Math.Pow(t-contact,2)+1e-5,t=>2*(t-contact),t=>2);
Check(Refine(plane,miss)==null,"tangential near miss rejected");
var parallel=Curve(t=>1e-4,t=>0,t=>0);Check(Refine(plane,parallel)==null,"parallel separated curve rejected");
var endpoint=Curve(t=>t,t=>1,t=>0);Verify(Refine(plane,endpoint),plane,endpoint,"endpoint crossing",0);
var quartic=Curve(t=>Math.Pow(t-contact,4),t=>4*Math.Pow(t-contact,3),t=>12*Math.Pow(t-contact,2));
Verify(Refine(plane,quartic),plane,quartic,"higher-order contact",contact);
var curved=new GraphSurface((u,v)=>u*u+v*v,(u,v)=>2*u,(u,v)=>2*v,(u,v)=>2,(u,v)=>0,(u,v)=>2);
var onCurved=new AnalyticCurve(t=>new(t,.47,t*t+.47*.47+Math.Pow(t-contact,2)),t=>new(1,0,2*t+2*(t-contact)),t=>new(0,0,4));
Verify(Refine(curved,onCurved),curved,onCurved,"curved surface normal derivative",contact);
Check(SurfaceBase.PreciseIntersectionWithCurve(plane,0,0,2,2,ordinary,0,2,plane.Points)==null,"correction cannot leave requested candidate intervals");
List<(Vector3D Point,double U,double U1,double V1)> Find(SurfaceBase surface,CurveBase curve){
    var hits=new List<(Vector3D,double,double,double)>();
    bool found=SurfaceBase.FindSurfaceToCurveIntersectionBySubDivision(surface,curve,hits,settings,
        0,0,surface.Points.Count-1,surface.Points[0].Count-1,0,curve.Points.Count-1);
    Check(found==(hits.Count>0),"recursive result agrees with output");return hits;
}
Check(Find(plane,tangent).Count==1,"subdivision retains off-grid tangent contact");
Check(Find(plane,miss).Count==0,"subdivision rejects off-grid near miss");
var twoRoots=Curve(t=>Math.Pow(t-contact,2)-1e-8,t=>2*(t-contact),t=>2);
var twoHits=Find(plane,twoRoots);
Check(twoHits.Count==2 && twoHits.Any(p=>Math.Abs(p.U-(contact-.0001))<1e-6)
    && twoHits.Any(p=>Math.Abs(p.U-(contact+.0001))<1e-6),"two near-tangent crossings in one sampled interval");
var legacyOutput=new List<(Vector3D Point,double U,double U1,double V1)>();
SurfaceBase.FindSurfaceToCurveIntersectionBySubDivision(plane,ordinary,legacyOutput,0,0,20,20,0,20);
Check(legacyOutput.Count==1 && legacyOutput.All(p=>plane.Evaluate(p.U1,p.V1).GetDistance(ordinary.Evaluate(p.U))<=settings.PositionTolerance),"default subdivision overload preserves positional accuracy");
var zeroDerivative=new AnalyticCurve(t=>new(.5,.5,.1),t=>Vector3D.Zero,t=>Vector3D.Zero);
Check(Refine(plane,zeroDerivative)==null,"unusable curve derivative fails safely");
bool invalid=false;try{Refine(plane,tangent,settings with{PositionTolerance=double.NaN});}catch(ArgumentOutOfRangeException){invalid=true;}
Check(invalid,"invalid settings rejected");
var nurbsCurve=new NURBSCurve(new(){new(0,.47,contact*contact),new(.5,.47,contact*contact-contact),new(1,.47,Math.Pow(1-contact,2))},2,calculateDerivatives:false);
nurbsCurve.Points=Enumerable.Range(0,21).Select(k=>nurbsCurve.Evaluate(k/20.0)).ToList();
Check(Find(plane,nurbsCurve).Count==1,"NURBS curve control bounds retain off-grid tangent");
var nurbsSurface=new NURBSsurface(new(){new(){new(0,0,contact*contact),new(.5,0,contact*contact-contact),new(1,0,Math.Pow(1-contact,2))},
    new(){new(0,1,contact*contact),new(.5,1,contact*contact-contact),new(1,1,Math.Pow(1-contact,2))}},2,1);
nurbsSurface.Points=nurbsSurface.EvaluateUniformGrid(20,20);
var tangentLine=Curve(t=>0,t=>0,t=>0);
var originalControls=nurbsSurface.ControlPoints4D.SelectMany(row=>row).ToArray();
var nurbsHits=Find(nurbsSurface,tangentLine);
Check(nurbsHits.Count==1 && Math.Abs(nurbsHits[0].U-contact)<1e-6,"NURBS surface control bounds retain contact outside sampled AABB");
Check(originalControls.SequenceEqual(nurbsSurface.ControlPoints4D.SelectMany(row=>row)),"surface control data unchanged");
// With an exact initial intersection, first derivatives and positions must be evaluated once.
var countedCurve=new AnalyticCurve(t=>new(t,.5,t-.5),t=>new(1,0,1),t=>Vector3D.Zero);var countedPlane=new GraphSurface((u,v)=>0,(u,v)=>0,(u,v)=>0,(u,v)=>0,(u,v)=>0,(u,v)=>0);
countedCurve.ResetCounts();countedPlane.ResetCounts();Refine(countedPlane,countedCurve);
Check(countedCurve.PointCalls==1&&countedCurve.TangentCalls==1&&countedPlane.PointCalls==1&&countedPlane.DerivativeUCalls==1&&countedPlane.DerivativeVCalls==1,"ordinary initial evaluation reused");
var shallowEndpoint=Curve(t=>1e-13*t,t=>1e-13,t=>0);
Verify(Refine(plane,shallowEndpoint),plane,shallowEndpoint,"rank-deficient endpoint crossing",0);
var tangentEndpoint=Curve(t=>t*t,t=>2*t,t=>2);
Verify(Refine(plane,tangentEndpoint),plane,tangentEndpoint,"endpoint tangency",0);
var reversed=new AnalyticCurve(t=>new(1-t,.47,Math.Pow(t-contact,2)),t=>new(-1,0,2*(t-contact)),t=>new(0,0,2));
Verify(Refine(plane,reversed),plane,reversed,"reversed curve tangent",contact);
var mixedSurface=new GraphSurface((u,v)=>u*u+u*v+.3*v*v,(u,v)=>2*u+v,(u,v)=>u+.6*v,(u,v)=>2,(u,v)=>1,(u,v)=>.6);
var mixedCurve=new AnalyticCurve(t=>{double v=.2+.3*t;return new(t,v,t*t+t*v+.3*v*v+Math.Pow(t-contact,2));},
    t=>{double v=.2+.3*t;return new(1,.3,2*t+v+.3*(t+.6*v)+2*(t-contact));},t=>new(0,0,4.654));
Verify(Refine(mixedSurface,mixedCurve),mixedSurface,mixedCurve,"mixed UV normal derivatives",contact);
var stretchedPlane=new GraphSurface((u,v)=>0,(u,v)=>0,(u,v)=>0,(u,v)=>0,(u,v)=>0,(u,v)=>0,1e4,1e-3);
var stretchedCurve=new AnalyticCurve(t=>new(1e4*t,.00047,Math.Pow(t-contact,2)),t=>new(1e4,0,2*(t-contact)),t=>new(0,0,2));
Verify(Refine(stretchedPlane,stretchedCurve),stretchedPlane,stretchedCurve,"unequal parameter speeds",contact);
var flippedPlane=new GraphSurface((u,v)=>0,(u,v)=>0,(u,v)=>0,(u,v)=>0,(u,v)=>0,(u,v)=>0,-1,1);
var flippedCurve=new AnalyticCurve(t=>new(-t,.47,Math.Pow(t-contact,2)),t=>new(-1,0,2*(t-contact)),t=>new(0,0,2));
Verify(Refine(flippedPlane,flippedCurve),flippedPlane,flippedCurve,"reversed surface normal",contact);
var exactContact=new AnalyticCurve(t=>new(t,.5,Math.Pow(t-.5,2)),t=>new(1,0,2*(t-.5)),t=>new(0,0,2));
countedPlane.ResetCounts();exactContact.ResetCounts();Refine(countedPlane,exactContact);
Check(exactContact.PointCalls==1&&exactContact.TangentCalls==1&&countedPlane.PointCalls==2&&countedPlane.DerivativeUCalls==2&&countedPlane.DerivativeVCalls==2&&countedPlane.SecondUCalls==1,
    "tangency recovery reuses the curve evaluation and requests one first-order sample plus one second-order upgrade");
// Independently verify the analytic normal derivatives used by the last Jacobian row.
const double derivativeStep=1e-6;double normalU=.43,normalV=.61;
var normalMethod=typeof(SurfaceBase).GetMethod("CalculateSurfaceNormalDerivatives",System.Reflection.BindingFlags.NonPublic|System.Reflection.BindingFlags.Static)!;
object?[] normalArguments={mixedSurface.EvaluatePointAndDerivatives(normalU,normalV).TangentU,mixedSurface.EvaluatePointAndDerivatives(normalU,normalV).TangentV,
    mixedSurface.EvaluatePointAndDerivatives(normalU,normalV,SurfaceDerivativeOrder.Second).DerivativeUU,mixedSurface.EvaluatePointAndDerivatives(normalU,normalV,SurfaceDerivativeOrder.Second).DerivativeUV,mixedSurface.EvaluatePointAndDerivatives(normalU,normalV,SurfaceDerivativeOrder.Second).DerivativeVV,null,null};
Check((bool)normalMethod.Invoke(null,normalArguments)!,"analytic normal derivatives available");
var numericNormalU=mixedSurface.CalculateNormal(normalU+derivativeStep,normalV).Normal.Normalize()
    .Subtract(mixedSurface.CalculateNormal(normalU-derivativeStep,normalV).Normal.Normalize()).Multiply(1/(2*derivativeStep));
var numericNormalV=mixedSurface.CalculateNormal(normalU,normalV+derivativeStep).Normal.Normalize()
    .Subtract(mixedSurface.CalculateNormal(normalU,normalV-derivativeStep).Normal.Normalize()).Multiply(1/(2*derivativeStep));
Check(numericNormalU.GetDistance((Vector3D)normalArguments[5]!)<1e-6,"normal U derivative agrees with independent difference");
Check(numericNormalV.GetDistance((Vector3D)normalArguments[6]!)<1e-6,"normal V derivative agrees with independent difference");
var customGrid=nurbsSurface.EvaluateUniformGrid(17,13);var customHits=new List<(Vector3D Point,double U,double U1,double V1)>();
SurfaceBase.FindSurfaceToCurveIntersectionBySubDivision(nurbsSurface,tangentLine,customHits,settings,0,0,17,13,0,20,customGrid);
Check(customHits.Count==1,"custom rectangular grid retains NURBS contact bounds");
exactContact.ResetCounts();
var forcedTangentialCorrection=SurfaceBase.PreciseIntersectionWithCurve(plane,0,0,16,20,exactContact,0,20,plane.Points,settings);
Verify(forcedTangentialCorrection,plane,exactContact,"augmented Jacobian corrects UV after positional rank loss",.5);
Check(exactContact.SecondDerivativeCalls>0,"augmented recovery actually uses the curve second derivative");
Verify(Refine(plane,ordinary,settings with{MaximumPositionIterations=1}),plane,ordinary,"last permitted positional update is checked",contact);
var veryCloseMiss=Curve(t=>Math.Pow(t-contact,2)+1e-9,t=>2*(t-contact),t=>2);
Check(Refine(plane,veryCloseMiss)==null,"tangency recovery uses its explicit tighter positional tolerance");
// Exercise the SSI helper with the same cache across four queries, using the existing counted surface.
var sharedCacheType=typeof(SurfaceBase).GetNestedType("CachedSurfaceForCurveIntersectionRefinement",BindingFlags.NonPublic)!;
var boundarySearch=typeof(SurfaceBase).GetMethod("FindBoundaryCurveSurfaceIntersections",BindingFlags.NonPublic|BindingFlags.Static)!;
var sharedTarget=new GraphSurface((u,v)=>0,(u,v)=>0,(u,v)=>0,(u,v)=>0,(u,v)=>0,(u,v)=>0);
var boundaryQueries=Enumerable.Range(1,4).Select(scale=>new NURBSCurve(new(){new(.5,.5,-scale),new(.5,.5,scale)},1)).ToArray();
foreach(var query in boundaryQueries)query.Points=Enumerable.Range(0,51).Select(index=>query.Evaluate(index/50d)).ToList();
sharedTarget.ResetCounts();
var separateResults=new List<CurveIntersectionResult>();
var separateParameters=new List<IReadOnlyList<CurveIntersectionParameterPoint>>();
foreach(var query in boundaryQueries)
{
    object?[] arguments={sharedTarget,query,null,null,null,null,null};
    separateResults.Add((CurveIntersectionResult)boundarySearch.Invoke(null,arguments)!);
    separateParameters.Add((IReadOnlyList<CurveIntersectionParameterPoint>)arguments[3]!);
}
var separateCounts=(sharedTarget.PointCalls,sharedTarget.DerivativeUCalls,sharedTarget.DerivativeVCalls);
sharedTarget.ResetCounts();
var sharedCache=Activator.CreateInstance(sharedCacheType,new object[]{sharedTarget})!;
for(int index=0;index<boundaryQueries.Length;index++)
{
    object?[] arguments={sharedTarget,boundaryQueries[index],null,null,null,sharedCache,null};
    var actual=(CurveIntersectionResult)boundarySearch.Invoke(null,arguments)!;
    Check(actual.Points.SequenceEqual(separateResults[index].Points) && actual.Overlaps.Count==separateResults[index].Overlaps.Count &&
        ((IReadOnlyList<CurveIntersectionParameterPoint>)arguments[3]!).SequenceEqual(separateParameters[index]),
        "shared SSI evaluation cache preserves raw hits and results for boundary query "+index);
}
Check(sharedTarget.PointCalls<separateCounts.Item1 && sharedTarget.DerivativeUCalls<separateCounts.Item2 &&
    sharedTarget.DerivativeVCalls<separateCounts.Item3,"four SSI boundary queries reuse target positions and first derivatives");
Console.WriteLine($"Boundary evaluator calls: separate={separateCounts}, shared=({sharedTarget.PointCalls},{sharedTarget.DerivativeUCalls},{sharedTarget.DerivativeVCalls})");
// Cache saturation must affect only storage, never the evaluated result.
int cacheLimit=(int)sharedCacheType.GetField("MaximumCachedUvPairsPerQuantity",BindingFlags.NonPublic|BindingFlags.Static)!.GetRawConstantValue()!;
var boundedCache=(SurfaceBase)Activator.CreateInstance(sharedCacheType,new object[]{sharedTarget})!;
for(int index=0;index<cacheLimit;index++)boundedCache.Evaluate(index/(double)cacheLimit,.5);
var storedPositions=(System.Collections.IDictionary)sharedCacheType.GetField("positions",BindingFlags.NonPublic|BindingFlags.Instance)!.GetValue(boundedCache)!;
sharedTarget.ResetCounts();
var uncachedFirst=boundedCache.Evaluate(.371,.123);
var uncachedSecond=boundedCache.Evaluate(.371,.123);
Check(storedPositions.Count==cacheLimit && sharedTarget.PointCalls==2 && uncachedFirst.GetDistance(uncachedSecond)==0,
    "a full shared cache stays bounded and evaluates uncached UVs normally");
var positionDictionary=(Dictionary<(double U,double V),Vector3D>)storedPositions;
int storedCapacity=positionDictionary.EnsureCapacity(0);
sharedCacheType.GetMethod("PrepareForNextBoundary")!.Invoke(boundedCache,null);
sharedTarget.ResetCounts();
boundedCache.Evaluate(.371,.123);boundedCache.Evaluate(.371,.123);
Check(storedPositions.Count==1 && positionDictionary.EnsureCapacity(0)==storedCapacity && sharedTarget.PointCalls==1,
    "a new boundary reuses saturated cache storage and can cache new UVs again");
double editedHeight=0;
var editableTarget=new GraphSurface((u,v)=>editedHeight,(u,v)=>0,(u,v)=>0,(u,v)=>0,(u,v)=>0,(u,v)=>0);
var oldPass=(SurfaceBase)Activator.CreateInstance(sharedCacheType,new object[]{editableTarget})!;
oldPass.Evaluate(.3,.4);editedHeight=2;
var nextPass=(SurfaceBase)Activator.CreateInstance(sharedCacheType,new object[]{editableTarget})!;
Check(nextPass.Evaluate(.3,.4).Z==2,"a new SSI boundary pass cannot reuse stale values after a surface edit");

var boundsType=typeof(SurfaceBase).GetNestedType("CurveSurfaceSubdivisionBounds",BindingFlags.NonPublic)!;
var regionsField=boundsType.GetField("surfaceRegions",BindingFlags.NonPublic|BindingFlags.Instance)!;
var regionMethod=boundsType.GetMethod("SurfaceRegion")!;
var sharedRegions=(System.Collections.IDictionary)Activator.CreateInstance(regionsField.FieldType)!;
editableTarget.Points=editableTarget.EvaluateUniformGrid(20,12);
var firstQueryBounds=Activator.CreateInstance(boundsType,new object?[]{editableTarget,boundaryQueries[0],editableTarget.Points,settings.BoundsPadding,null,sharedRegions})!;
var firstRegion=regionMethod.Invoke(firstQueryBounds,new object[]{0,0,20,12})!;
var secondQueryBounds=Activator.CreateInstance(boundsType,new object?[]{editableTarget,boundaryQueries[1],editableTarget.Points,settings.BoundsPadding,null,sharedRegions})!;
var secondRegion=regionMethod.Invoke(secondQueryBounds,new object[]{0,0,20,12})!;
Check(sharedRegions.Count==1 && firstRegion.Equals(secondRegion) && ReferenceEquals(regionsField.GetValue(firstQueryBounds),sharedRegions) &&
    ReferenceEquals(regionsField.GetValue(secondQueryBounds),sharedRegions),"two boundary bounds objects reuse one unchanged surface-region box");
var intervalsField=boundsType.GetField("curveIntervals",BindingFlags.NonPublic|BindingFlags.Instance)!;
Check(!ReferenceEquals(intervalsField.GetValue(firstQueryBounds),intervalsField.GetValue(secondQueryBounds)),
    "curve interval bounds remain separate when surface region boxes are shared");
editedHeight=3;editableTarget.Points=editableTarget.EvaluateUniformGrid(20,12);
var freshRegions=(System.Collections.IDictionary)Activator.CreateInstance(regionsField.FieldType)!;
var editedQueryBounds=Activator.CreateInstance(boundsType,new object?[]{editableTarget,boundaryQueries[0],editableTarget.Points,settings.BoundsPadding,null,freshRegions})!;
var editedRegion=regionMethod.Invoke(editedQueryBounds,new object[]{0,0,20,12})!;
var regionMinimum=firstRegion.GetType().GetProperty("Min")!;
Check(((Vector3D)regionMinimum.GetValue(editedRegion)!).Z-((Vector3D)regionMinimum.GetValue(firstRegion)!).Z>.99 &&
    sharedRegions.Count==1 && freshRegions.Count==1,"a new bounds cache reflects edited geometry without modifying the old pass");

// Bracketed recovery must repair the two previous misses without a distance search.
var bracketSettings = settings with { UseDistanceMinimizationFallback=false, UseBracketedContactRecovery=true };
var shallowBracketCurve=Curve(t=>1e-13*(t-contact),t=>1e-13,t=>0);
Verify(Refine(plane,shallowBracketCurve,bracketSettings),plane,shallowBracketCurve,"bracketed shallow crossing",contact);
Verify(Refine(plane,quartic,bracketSettings),plane,quartic,"bracketed higher-order contact",contact);
Check(Refine(plane,shallowBracketCurve,bracketSettings with {UseBracketedContactRecovery=false}) is null,
    "rollback restores the previous shallow crossing miss");
Check(Refine(plane,quartic,bracketSettings with {UseBracketedContactRecovery=false}) is null,
    "rollback restores the previous higher-order contact miss");
foreach(var recoveredCurve in new[]{shallowBracketCurve,quartic})
{
    var recoveredHits=Find(plane,recoveredCurve);
    Check(recoveredHits.Count==1 && Math.Abs(recoveredHits[0].U-contact)<1e-6,
        "full subdivision retains one accurate recovered contact");
}
var quarticMiss=Curve(t=>Math.Pow(t-contact,4)+1e-5,t=>4*Math.Pow(t-contact,3),t=>12*Math.Pow(t-contact,2));
Check(Refine(plane,quarticMiss,bracketSettings) is null,"alignment root with a nonzero gap is rejected");
var reversedQuartic=new AnalyticCurve(t=>new(-t,.47,Math.Pow(t-contact,4)),
    t=>new(-1,0,4*Math.Pow(t-contact,3)),t=>new(0,0,12*Math.Pow(t-contact,2)));
Verify(Refine(flippedPlane,reversedQuartic,bracketSettings),flippedPlane,reversedQuartic,
    "bracketed contact with reversed surface normal",contact);
Check(Refine(plane,quartic,bracketSettings with {MaximumBracketedContactIterations=1}) is null,
    "exhausted bracket search does not accept a loose contact");
bool invalidBracketLimit=false;
try{Refine(plane,quartic,bracketSettings with {MaximumBracketedContactIterations=0});}
catch(ArgumentOutOfRangeException){invalidBracketLimit=true;}
Check(invalidBracketLimit,"invalid bracket iteration limit rejected");
// Combined evaluation agrees across orders and keeps exact endpoint tangents separate from boundary normals.
var rationalPairs=new NURBSsurface(new(){new(){new(1,0,0),new(1,1,0),new(0,1,0)},
    new(){new(1,0,2),new(1,1,2),new(0,1,2)}},2,1,
    weights:new(){new(){1,Math.Sqrt(.5),1},new(){1,Math.Sqrt(.5),1}});
var interpolatedPairs=BspLineInterpolationSurface.SetSurfaceFromGivenPoints(Enumerable.Range(0,4).Select(v=>Enumerable.Range(0,4)
    .Select(u=>new Vector3D(u,v,Math.Sin(u)*Math.Cos(v))).ToList()).ToList(),Parameterization.Centripetal);
foreach(var pairSurface in new SurfaceBase[]{nurbsSurface,rationalPairs,interpolatedPairs,mixedSurface})
{
    var uvChecks=new List<(double U,double V)>{(0,0),(0,.37),(1,.63),(.41,0),(.31,1),(.3737,.47),(1,1),(-.01,.6),(1.01,.5)};
    if(pairSurface is NURBSSurfaceBase spline)
        foreach(double knot in spline.KnotsU.Distinct().Where(k=>k>0&&k<1))
            foreach(double offset in new[]{-1e-10,0,1e-10})uvChecks.Add((knot+offset,.43));
    foreach(var uv in uvChecks)
    {
        var first = pairSurface.EvaluatePointAndDerivatives(uv.U,uv.V);
        var second = pairSurface.EvaluatePointAndDerivatives(uv.U,uv.V,SurfaceDerivativeOrder.Second);
        Check(first.Point.Equals(pairSurface.Evaluate(uv.U,uv.V)) && first.Point.Equals(second.Point),
            "both derivative orders preserve position at boundary, knot and interior UV");
        Check(first.TangentU.Equals(second.TangentU)&&first.TangentV.Equals(second.TangentV),
            "requesting second derivatives preserves both first derivatives");
        Check(first.Normal.Equals(first.TangentU.CrossProduct(first.TangentV))&&
            first.DerivativeUU.Equals(Vector3D.Zero)&&first.DerivativeUV.Equals(Vector3D.Zero)&&first.DerivativeVV.Equals(Vector3D.Zero),
            "first order returns the raw normal and leaves unrequested second derivatives empty");
    }
    bool invalidOrder=false;try{pairSurface.EvaluatePointAndDerivatives(.4,.5,(SurfaceDerivativeOrder)3);}catch(ArgumentOutOfRangeException){invalidOrder=true;}
    Check(invalidOrder,"unsupported derivative order is rejected");
}
interpolatedPairs.MinDomain=.01;
var zeroEdge=interpolatedPairs.EvaluatePointAndDerivatives(.43,0,SurfaceDerivativeOrder.Second);
Check(zeroEdge.TangentV.Norm()==0&&zeroEdge.Point.Equals(interpolatedPairs.Evaluate(.43,0)),
    "exact boundary tangents remain zero despite a custom normal-clamp domain");
Check(interpolatedPairs.CalculateNormal(.43,0).TangentV.Norm()>0,
    "normal calculation retains the inward boundary clamp");
var pairedTarget=new GraphSurface((u,v)=>u*u+u*v,(u,v)=>2*u+v,(u,v)=>u,(u,v)=>2,(u,v)=>1,(u,v)=>0);
var combinedCache=(SurfaceBase)Activator.CreateInstance(sharedCacheType,new object[]{pairedTarget})!;
pairedTarget.ResetCounts();
var cachedFirst=combinedCache.EvaluatePointAndDerivatives(.29,.61);
Check(cachedFirst.Equals(combinedCache.EvaluatePointAndDerivatives(.29,.61))&&
    combinedCache.Evaluate(.29,.61).Equals(cachedFirst.Point)&&pairedTarget.PointCalls==1&&pairedTarget.DerivativeUCalls==1&&pairedTarget.DerivativeVCalls==1,
    "one combined sample fills all first-order caches and repeated requests reuse them");
Check(pairedTarget.SecondUCalls==0&&pairedTarget.SecondUvCalls==0&&pairedTarget.SecondVCalls==0,
    "first-order samples do not calculate second derivatives");
var upgraded=combinedCache.EvaluatePointAndDerivatives(.29,.61,SurfaceDerivativeOrder.Second);
pairedTarget.ResetCounts();
Check(upgraded.Equals(combinedCache.EvaluatePointAndDerivatives(.29,.61,SurfaceDerivativeOrder.Second))&&
    cachedFirst.Equals(combinedCache.EvaluatePointAndDerivatives(.29,.61))&&pairedTarget.PointCalls==0&&pairedTarget.SecondUCalls==0,
    "second-order cache upgrades retain first-order values and later requests do no source evaluation");
var positionFirstCache=(SurfaceBase)Activator.CreateInstance(sharedCacheType,new object[]{pairedTarget})!;
pairedTarget.ResetCounts();positionFirstCache.Evaluate(.32,.59);
Check(pairedTarget.DerivativeUCalls==0&&pairedTarget.DerivativeVCalls==0,"position-only trials remain lazy");
Check(positionFirstCache.EvaluatePointAndDerivatives(.32,.59).Point.Equals(pairedTarget.Evaluate(.32,.59)),
    "a position-cache hit is preserved when derivative data is added");
var boundedCombinedCache=(SurfaceBase)Activator.CreateInstance(sharedCacheType,new object[]{pairedTarget})!;
for(int index=0;index<cacheLimit;index++)
    boundedCombinedCache.EvaluatePointAndDerivatives(index/(double)cacheLimit,.25,SurfaceDerivativeOrder.Second);
pairedTarget.ResetCounts();
for(int repeat=0;repeat<2;repeat++)boundedCombinedCache.EvaluatePointAndDerivatives(.371,.123,SurfaceDerivativeOrder.Second);
Check(new[]{"positions","firstDerivatives","secondDerivatives"}.All(name=>
    ((System.Collections.IDictionary)sharedCacheType.GetField(name,BindingFlags.Instance|BindingFlags.NonPublic)!.GetValue(boundedCombinedCache)!).Count==cacheLimit),
    "combined evaluation keeps all existing per-quantity cache limits");
Check(pairedTarget.PointCalls==2&&pairedTarget.DerivativeUCalls==2&&pairedTarget.DerivativeVCalls==2&&
    pairedTarget.SecondUCalls==2&&pairedTarget.SecondUvCalls==2&&pairedTarget.SecondVCalls==2,
    "full caches continue exact source evaluation without inserting entries");
// A clipped two-variable projection must recompute its free coordinate, not retain the coupled unconstrained step.
var projectionMethod=typeof(SurfaceBase).GetMethod("ProjectCurvePointOntoBoundedSurface",BindingFlags.NonPublic|BindingFlags.Static)!;
var parameterType=typeof(SurfaceBase).GetNestedType("CurveSurfaceParameters",BindingFlags.NonPublic)!;
var regionType=typeof(SurfaceBase).GetNestedType("CurveSurfaceParameterRegion",BindingFlags.NonPublic)!;
var lowerParameters=Activator.CreateInstance(parameterType,new object[]{0d,0d,0d})!;
var upperParameters=Activator.CreateInstance(parameterType,new object[]{1d,1d,1d})!;
var projectionRegion=Activator.CreateInstance(regionType,new[]{lowerParameters,upperParameters})!;
var projectionStart=Activator.CreateInstance(parameterType,new object[]{.5,0d,.5})!;
var coupledPlane=new GraphSurface((u,v)=>u+v,(u,v)=>1,(u,v)=>1,(u,v)=>0,(u,v)=>0,(u,v)=>0);
var outsideCurve=new AnalyticCurve(t=>new(-.5,t,1),t=>new(0,1,0),t=>Vector3D.Zero);
var projectionParameters=new List<object>();
foreach(bool enabled in new[]{false,true})
{
    var projected=projectionMethod.Invoke(null,new object[]{coupledPlane,outsideCurve,projectionRegion,projectionStart,
        settings with {UseBoundAwareCorrection=enabled,MaximumProjectionIterations=1}})!;
    projectionParameters.Add(projected.GetType().GetField("Item1")!.GetValue(projected)!);
}
double clippedV=(double)parameterType.GetProperty("SurfaceV")!.GetValue(projectionParameters[0])!;
double boundedV=(double)parameterType.GetProperty("SurfaceV")!.GetValue(projectionParameters[1])!;
Check(Math.Abs(clippedV-5d/6)<1e-12&&Math.Abs(boundedV-.75)<1e-12,
    $"bound-aware projection recomputes the free coordinate; rollback retains the clipped step (clipped V={clippedV:G17}, bounded V={boundedV:G17})");
Check(coupledPlane.Evaluate(0,boundedV).GetDistance(outsideCurve.Evaluate(.5))<coupledPlane.Evaluate(0,clippedV).GetDistance(outsideCurve.Evaluate(.5)),
    "reduced projection improves the actual positional gap");
Check(Refine(coupledPlane,outsideCurve,settings with {UseBoundAwareCorrection=true}) is null&&
    Refine(coupledPlane,outsideCurve,settings with {UseBoundAwareCorrection=false}) is null,
    "a constrained closest point with a nonzero gap is never returned as an intersection");
Console.WriteLine($"{checks} curve/surface checks passed.");
for(int k=0;k<20;k++){Refine(plane,ordinary);Refine(plane,tangent);}
var timings=new List<double>();for(int batch=0;batch<9;batch++){var watch=Stopwatch.StartNew();for(int k=0;k<100;k++)Refine(plane,tangent);timings.Add(watch.Elapsed.TotalMilliseconds/100);}timings.Sort();
Console.WriteLine($"Direct tangency refinement median: {timings[4]:F4} ms (9 batches of 100).");

sealed class AnalyticCurve:CurveBase{
    readonly Func<double,Vector3D> point,tangent,second;
    public int PointCalls,TangentCalls,SecondDerivativeCalls;
    public AnalyticCurve(Func<double,Vector3D> point,Func<double,Vector3D> tangent,Func<double,Vector3D> second){this.point=point;this.tangent=tangent;this.second=second;Points=Enumerable.Range(0,21).Select(k=>point(k/20.0)).ToList();}
    public void ResetCounts(){PointCalls=0;TangentCalls=0;SecondDerivativeCalls=0;}
    public override Vector3D Evaluate(double t){PointCalls++;return point(t);}
    public override Vector3D CalculateTangent(double t){TangentCalls++;return tangent(t);}
    public override Vector3D CalculateSecondDerivative(double t){SecondDerivativeCalls++;return second(t);}
}
sealed class GraphSurface:SurfaceBase{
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

    readonly Func<double,double,double> height,du,dv,duu,duv,dvv;
    readonly double scaleU,scaleV;
    public int PointCalls,DerivativeUCalls,DerivativeVCalls,SecondUCalls,SecondUvCalls,SecondVCalls;
    public GraphSurface(Func<double,double,double> height,Func<double,double,double> du,Func<double,double,double> dv,Func<double,double,double> duu,Func<double,double,double> duv,Func<double,double,double> dvv,double scaleU=1,double scaleV=1){this.scaleU=scaleU;this.scaleV=scaleV;this.height=height;this.du=du;this.dv=dv;this.duu=duu;this.duv=duv;this.dvv=dvv;Points=EvaluateUniformGrid(20,20);}
    public void ResetCounts(){PointCalls=DerivativeUCalls=DerivativeVCalls=SecondUCalls=SecondUvCalls=SecondVCalls=0;}
    public override Vector3D Evaluate(double u,double v){PointCalls++;return new(u*scaleU,v*scaleV,height(u,v));}
    private Vector3D AnalyticTangentU(double u,double v){DerivativeUCalls++;return new(scaleU,0,du(u,v));}
    private Vector3D AnalyticTangentV(double u,double v){DerivativeVCalls++;return new(0,scaleV,dv(u,v));}
    private Vector3D AnalyticDerivativeUU(double u,double v){SecondUCalls++;return new(0,0,duu(u,v));}
    private Vector3D AnalyticDerivativeVV(double u,double v){SecondVCalls++;return new(0,0,dvv(u,v));}
    private Vector3D AnalyticDerivativeUV(double u,double v){SecondUvCalls++;return new(0,0,duv(u,v));}
    private Vector3D AnalyticDerivativeVU(double u,double v)=>AnalyticDerivativeUV(u,v);
    public override void GetBorderCurves()=>throw new NotSupportedException();
    public override List<Vector4D> GetIsoparametricCurveControlPoints(double parameter,char direction)=>throw new NotSupportedException();
    public override CurveBase GetIsoParametricCurveInU(double v)=>throw new NotSupportedException();
    public override CurveBase GetIsoParametricCurveInV(double u)=>throw new NotSupportedException();
}
