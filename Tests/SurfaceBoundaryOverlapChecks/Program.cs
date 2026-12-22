using GeoNurbs.Geometry.Curves.SplineCurves;
using GeoNurbs.Geometry.Curves;
using GeoNurbs.Geometry.Lines;
using System.Reflection;
using GeoNurbs.Geometry.Surfaces;
using GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections;
using GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections.Marching;
using GeoNurbs.Geometry.Vectors;

// Compare the experiment with the original recovery flow without changing production defaults.
if (args.Contains("--distance-fallback"))
  typeof(CurveSurfaceIntersectionSettings).GetProperty(nameof(CurveSurfaceIntersectionSettings.UseDistanceMinimizationFallback))!
      .SetValue(typeof(SurfaceBase).GetField("DefaultCurveSurfaceSettings", BindingFlags.NonPublic | BindingFlags.Static)!.GetValue(null), true);

if (args.Contains("--endpoint-recovery"))
  typeof(CurveSurfaceIntersectionSettings).GetProperty(nameof(CurveSurfaceIntersectionSettings.UseEndpointProjectionRecovery))!
      .SetValue(typeof(SurfaceBase).GetField("DefaultCurveSurfaceSettings", BindingFlags.NonPublic | BindingFlags.Static)!.GetValue(null), true);

int checks = 0;
void Check(bool value, string label)
{
  if (!value) throw new Exception(label);
  checks++;
  Console.WriteLine("PASS " + label);
}

NURBSsurface HorizontalPlane() => new(new()
{
  new() { new(-1, 0, 0), new(1, 0, 0) },
  new() { new(-1, 1, 0), new(1, 1, 0) }
}, 1, 1);

NURBSsurface VerticalPlane(double left, double right) => new(new()
{
  new() { new(left, 0, -1), new(right, 0, -1) },
  new() { new(left, 0, 1), new(right, 0, 1) }
}, 1, 1);

List<SurfaceIntersection> Solve(SurfaceBase first, SurfaceBase second, MarchingSettings? settings = null)
{
  first.Points = first.EvaluateUniformGrid(20, 20);
  second.Points = second.EvaluateUniformGrid(20, 20);
  return SurfaceBase.FindSurfaceIntersections(first, second, settings);
}

void VerifyPoints(List<SurfaceIntersection> results)
{
  Check(results.SelectMany(result => result.Points).All(point =>
      point.Surface1.Evaluate(point.U1, point.V1).GetDistance(point.Surface2.Evaluate(point.U2, point.V2)) <= 1.01e-7),
      "Every stored UV pair agrees on both surfaces");
}

void VerifyBoundaryParameterCurves(SurfaceIntersection trace)
{
  var firstCurve = trace.Surface1ParameterCurve ?? throw new Exception("Missing first boundary UV curve");
  var secondCurve = trace.Surface2ParameterCurve ?? throw new Exception("Missing second boundary UV curve");
  double maximumError = 0;
  for (int i = 0; i <= 200; i++)
  {
    double t = i / 200.0;
    var position = trace.Curve!.Evaluate(t);
    var firstUv = firstCurve.Evaluate(t);
    var secondUv = secondCurve.Evaluate(t);
    maximumError = Math.Max(maximumError, trace.Points[0].Surface1.Evaluate(firstUv.X, firstUv.Y).GetDistance(position));
    maximumError = Math.Max(maximumError, trace.Points[0].Surface2.Evaluate(secondUv.X, secondUv.Y).GetDistance(position));
  }
  Check(maximumError < 1e-6, $"Boundary UV curves follow exact 3D parameter, max error {maximumError:g3}");
}

foreach (bool reversed in new[] { false, true })
{
  var owner = HorizontalPlane();
  var other = VerticalPlane(-1, 1);
  owner.GetBorderCurves(); other.GetBorderCurves();
  var boundaries = new[] {owner.StartEdgeCurveU!,owner.EndEdgeCurveU!,owner.StartEdgeCurveV!,owner.EndEdgeCurveV!,
      other.StartEdgeCurveU!,other.EndEdgeCurveU!,other.StartEdgeCurveV!,other.EndEdgeCurveV!};
  var originalSamples = boundaries.Select(curve=>curve.Points).ToArray();
  var result = reversed ? Solve(other, owner) : Solve(owner, other);
  Console.WriteLine($"Complete boundary reversed={reversed}: {result.Count} results");
  Check(result.Count == 1 && result[0].Curve is not null, "Complete boundary returned once");
  Check(result[0].Points.Count==51,"SSI boundary trace uses 50 intervals including both endpoints");
  Check(boundaries.Select((curve,index)=>ReferenceEquals(curve.Points,originalSamples[index])).All(same=>same),
      "SSI restores the original boundary sample caches after each search");
  Check(result[0].Curve is not GeneralBspLineInterpolationCurve, "Unextended boundary keeps exact extracted NURBS");
  var endpoints = new[] { result[0].Curve!.Evaluate(0), result[0].Curve!.Evaluate(1) };
  Check(Math.Abs(endpoints.Min(p => p.X) + 1) < 1e-6 && Math.Abs(endpoints.Max(p => p.X) - 1) < 1e-6,
      "Complete boundary reaches both ends");
  Check(result[0].StartTermination == MarchingTermination.Boundary && result[0].EndTermination == MarchingTermination.Boundary,
      "Outward endpoint continuation stops at the domains");
  VerifyBoundaryParameterCurves(result[0]);
  VerifyPoints(result);
}

var partial = Solve(HorizontalPlane(), VerticalPlane(-.25, .75));
Check(partial.Count == 1 && partial[0].Curve is not null, "Partial boundary overlap returned once");
Check(Math.Abs(partial[0].Points.Min(p => p.Point.X) + .25) < 1e-6 &&
      Math.Abs(partial[0].Points.Max(p => p.Point.X) - .75) < 1e-6, "Partial overlap is clipped to the other surface");
VerifyPoints(partial);
VerifyBoundaryParameterCurves(partial[0]);

var unevenPlane = new NURBSsurface(new()
{
  new() { new(-1,0,-1), new(-.25,0,-1), new(1,0,-1) },
  new() { new(-1,0,1), new(-.25,0,1), new(1,0,1) }
}, 2, 1);
var unevenBoundary = Solve(HorizontalPlane(), unevenPlane).Single();
VerifyBoundaryParameterCurves(unevenBoundary);
Check(unevenBoundary.Surface1ParameterCurve!.Degree == 1 && unevenBoundary.Surface2ParameterCurve!.Degree == 3,
    "A straight boundary can have nonlinear UV speed on the other surface");

var tangential = new NURBSsurface(new()
{
  new() { new(-1,0,0), new(1,0,0) },
  new() { new(-1,.5,0), new(1,.5,0) },
  new() { new(-1,1,1), new(1,1,1) }
}, 1, 2);
var tangentBoundary = Solve(HorizontalPlane(), tangential);
Check(tangentBoundary.Count == 1 && tangentBoundary[0].Curve is not null,
    "Tangential boundary overlap is returned once");
VerifyPoints(tangentBoundary);

// Two shallow crossings share one 50-interval boundary cell, but different 100-interval cells.
double firstRoot=.403,secondRoot=.415;
double[] closeHeights={firstRoot*secondRoot,firstRoot*secondRoot-(firstRoot+secondRoot)/2,1-firstRoot-secondRoot+firstRoot*secondRoot};
var closeCrossingSurface=new NURBSsurface(new()
{
  new(){new(-1,0,closeHeights[0]),new(0,0,closeHeights[1]),new(1,0,closeHeights[2])},
  new(){new(-1,1,closeHeights[0]),new(0,1,closeHeights[1]),new(1,1,closeHeights[2])}
},2,1);
var closeCrossings=Solve(HorizontalPlane(),closeCrossingSurface);
Check(closeCrossings.Count(result=>result.Curve is not null)==2,"50 boundary intervals retain two shallow crossings in one curve cell");
Check(new[]{firstRoot,secondRoot}.All(root=>closeCrossings.Any(result=>result.Curve is not null &&
    result.Points.All(point=>Math.Abs(point.Point.X-(2*root-1))<1e-5) &&
    result.Points.Min(point=>point.Point.Y)<1e-5 && result.Points.Max(point=>point.Point.Y)>.999)),
    "Both close branches reach their expected positions and full extents");
VerifyPoints(closeCrossings);
double tangentRoot=.407;
double[] contactHeights={tangentRoot*tangentRoot,tangentRoot*tangentRoot-tangentRoot,(1-tangentRoot)*(1-tangentRoot)};
var offGridContactSurface=new NURBSsurface(new()
{
  new(){new(-1,0,contactHeights[0]),new(0,0,contactHeights[1]),new(1,0,contactHeights[2])},
  new(){new(-1,1,contactHeights[0]),new(0,1,contactHeights[1]),new(1,1,contactHeights[2])}
},2,1);
var offGridContact=Solve(HorizontalPlane(),offGridContactSurface);
Check(offGridContact.Count(result=>result.Curve is not null)==1 && offGridContact.Any(result=>result.Points.Count>1 &&
    result.Points.All(point=>Math.Abs(point.Point.X-(2*tangentRoot-1))<1e-5) &&
    result.Points.Min(point=>point.Point.Y)<1e-5 && result.Points.Max(point=>point.Point.Y)>.999),
    "50 boundary intervals retain the full off-grid tangential intersection");
VerifyPoints(offGridContact);

var quarterCylinder = new NURBSsurface(new()
{
  new() { new(1,0,0), new(1,1,0), new(0,1,0) },
  new() { new(1,0,1), new(1,1,1), new(0,1,1) }
}, 2, 1, weights: new() { new() { 1, Math.Sqrt(.5), 1 }, new() { 1, Math.Sqrt(.5), 1 } });
var widePlane = new NURBSsurface(new()
{
  new() { new(-2,-2,0), new(2,-2,0) }, new() { new(-2,2,0), new(2,2,0) }
}, 1, 1);
var rationalBoundary = Solve(quarterCylinder, widePlane);
foreach (var item in rationalBoundary)
  Console.WriteLine($"Quarter circle: {item.Curve?.GetType().Name}, {item.Points.Count}, U={item.Points.Min(p=>p.U1):G17}..{item.Points.Max(p=>p.U1):G17}, V={item.Points.Min(p=>p.V1):G17}..{item.Points.Max(p=>p.V1):G17}, {item.StartTermination}/{item.EndTermination}");
Check(rationalBoundary.Count == 1 && rationalBoundary[0].Curve is not GeneralBspLineInterpolationCurve,
    "Curved boundary retains its rational NURBS rather than a fitted approximation");
Check(Enumerable.Range(0, 31).All(index => Math.Abs(rationalBoundary[0].Curve!.Evaluate(index / 30d).Norm() - 1) < 1e-12),
    "Exact quarter-circle weights and shape are preserved");
VerifyPoints(rationalBoundary);

double[] circleX = { 1,1,0,-1,-1,-1,0,1,1 };
double[] circleY = { 0,1,1,1,0,-1,-1,-1,0 };
var cylinderControls = new List<List<Vector3D>>();
var cylinderWeights = new List<List<double>>();
for (int row = 0; row < 2; row++)
{
  cylinderControls.Add(Enumerable.Range(0, 9).Select(index => new Vector3D(circleX[index], circleY[index], row)).ToList());
  cylinderWeights.Add(Enumerable.Range(0, 9).Select(index => index % 2 == 0 ? 1d : Math.Sqrt(.5)).ToList());
}
var cylinder = new NURBSsurface(cylinderControls, 2, 1, weights: cylinderWeights,
    knotsU: new() { 0,0,0,.25,.25,.5,.5,.75,.75,1,1,1 });
var closedBoundary = Solve(cylinder, widePlane);
Check(closedBoundary.Count == 1 && closedBoundary[0].IsClosedLoop, "Closed boundary overlap stays one closed curve");
Check(closedBoundary[0].Curve is not GeneralBspLineInterpolationCurve, "Closed boundary also keeps its exact NURBS");
VerifyPoints(closedBoundary);

var crossingPlane = new NURBSsurface(new()
{
  new() { new(-1,.5,-1), new(1,.5,-1) }, new() { new(-1,.5,1), new(1,.5,1) }
}, 1, 1);
var boundaryPoints = Solve(HorizontalPlane(), crossingPlane);
Check(boundaryPoints.Any(result => result.Curve is not null &&
    result.Points.Min(p => p.Point.X) < -.999 && result.Points.Max(p => p.Point.X) > .999),
    "Uncovered isolated curve-surface boundary hits still start SSI marching");
VerifyPoints(boundaryPoints);

// A vertical ruled surface follows y=0 for x<=0, then bends into the plane's interior.
var bent = new NURBSsurface(new()
{
  new() { new(-1,0,-1), new(-.5,0,-1), new(0,0,-1), new(.5,0,-1), new(1,.5,-1) },
  new() { new(-1,0,1), new(-.5,0,1), new(0,0,1), new(.5,0,1), new(1,.5,1) }
}, 2, 1, knotsU: new() { 0,0,0,.5,.5,1,1,1 });
var continued = Solve(HorizontalPlane(), bent);
Console.WriteLine($"Continued boundary: {continued.Count} results");
foreach (var item in continued)
  Console.WriteLine($"  {item.Points.Count} points, X={item.Points.Min(p=>p.Point.X):G9}..{item.Points.Max(p=>p.Point.X):G9}, Y={item.Points.Min(p=>p.Point.Y):G9}..{item.Points.Max(p=>p.Point.Y):G9}, {item.StartTermination}/{item.EndTermination}, {item.Curve?.GetType().Name}");
Check(continued.Any(result => result.Points.Min(p => p.Point.X) < -.999 && result.Points.Max(p => p.Point.X) > .999),
    "Endpoint marching joins the boundary overlap to its interior extension");
Check(continued.Any(result => result.Points.Any(p => p.Point.Y > .49)), "Continuation reaches the bent portion");
VerifyPoints(continued);

// Exact quadratic paraboloid intersected by a plane: the circle meets no boundary.
var bowlControls = new List<List<Vector3D>>();
double[] square = { 1, -1, 1 };
for (int row = 0; row < 3; row++)
  bowlControls.Add(Enumerable.Range(0, 3).Select(column =>
      new Vector3D(column - 1, row - 1, square[column] + square[row] - .25)).ToList());
var bowl = new NURBSsurface(bowlControls, 2, 2);
var cuttingPlane = new NURBSsurface(new()
{
  new() { new(-1,-1,0), new(1,-1,0) }, new() { new(-1,1,0), new(1,1,0) }
}, 1, 1);
var loop = Solve(bowl, cuttingPlane);
Check(loop.Count == 1, "Interior loop is returned once");
Check(loop.Any(result => result.IsClosedLoop && result.Points.Count > 10), "Interior closed loop is still found");
Check(loop.Where(result => result.IsClosedLoop).All(result =>
    result.Points[0].Point.GetDistance(result.Points[^1].Point) < 1e-7), "Interior loop closes exactly");
VerifyPoints(loop);

// z=y*(x*x+(y-.5)^2-.04): a complete y=0 boundary AND a disconnected interior circle.
var combinedControls = new List<List<Vector3D>>();
double[] cubic = { 0, .07, -.19333333333333333, .21 };
for (int row = 0; row < 4; row++)
  combinedControls.Add(Enumerable.Range(0, 3).Select(column =>
      new Vector3D(column - 1, row / 3d, square[column] * row / 3d + cubic[row])).ToList());
var combinedSurface = new NURBSsurface(combinedControls, 2, 3);
var combined = Solve(HorizontalPlane(), combinedSurface);
Check(combined.Count == 2 && combined.Count(result => result.IsClosedLoop) == 1,
    "Boundary and interior loop are returned without repeated loop traces");
var rollback = Solve(HorizontalPlane(), combinedSurface, new MarchingSettings { VerifyLocalTraceContinuation = false });
Check(rollback.Count == 5 && rollback.Count(result => result.IsClosedLoop) == 4,
    "Local coverage rollback restores the previous four-loop result");
Console.WriteLine($"Boundary plus loop: {combined.Count} results");
foreach (var item in combined)
  Console.WriteLine($"  {item.Points.Count} points, Y={item.Points.Min(p=>p.Point.Y):G9}..{item.Points.Max(p=>p.Point.Y):G9}, {item.StartTermination}/{item.EndTermination}, closed={item.IsClosedLoop}");
Check(combined.Any(result => result.Points.All(p => Math.Abs(p.Point.Y) < 1e-7) && result.Curve is not null),
    "Known boundary curve is retained beside an interior loop");
Check(combined.Any(result => result.IsClosedLoop && result.Points.All(p => p.Point.Y > .1)),
    "Interior search still finds a disconnected loop when an overlap already exists");
VerifyPoints(combined);

// Compare the SSI-only reuse path with the unchanged curve-surface entry point.
// Reflection gives the test access to internal bounds without adding production APIs.
void CheckSharedBoundsParity(SurfaceBase owner, SurfaceBase target)
{
  owner.GetBorderCurves();
  target.Points = target.EvaluateUniformGrid(20, 12);
  var buildBounds = typeof(SurfaceBase).GetMethod("BuildGridContactBounds", BindingFlags.Static | BindingFlags.NonPublic)!;
  var boundarySearch = typeof(SurfaceBase).GetMethod("FindBoundaryCurveSurfaceIntersections", BindingFlags.Static | BindingFlags.NonPublic)!;
  var ordinarySearch = typeof(SurfaceBase).GetMethods(BindingFlags.Static | BindingFlags.NonPublic)
      .Single(method => method.Name == "FindSurfaceToCurveIntersections");
  var boxes = (Array)buildBounds.Invoke(null, new object[] { target, new CurveSurfaceIntersectionSettings().BoundsPadding, target.Points })!;
  var originalBoxes = boxes.Cast<object>().ToArray();
  var regionCacheType=typeof(Dictionary<,>).MakeGenericType(typeof(ValueTuple<int,int,int,int>),boxes.GetType().GetElementType()!);
  var regions=(System.Collections.IDictionary)Activator.CreateInstance(regionCacheType)!;
  foreach (var edge in new[] { owner.StartEdgeCurveU!, owner.EndEdgeCurveU!, owner.StartEdgeCurveV!, owner.EndEdgeCurveV! })
  {
    var priorEntries=regions.Keys.Cast<object>().ToDictionary(key=>key,key=>regions[key]);
    object?[] sharedArguments = { target, edge, boxes, null, null, null, regions };
    object?[] ordinaryArguments = { target, edge, null, null, null };
    var shared = (CurveIntersectionResult)boundarySearch.Invoke(null, sharedArguments)!;
    var ordinary = (CurveIntersectionResult)ordinarySearch.Invoke(null, ordinaryArguments)!;
    Check(((IReadOnlyList<CurveIntersectionParameterPoint>)sharedArguments[3]!).SequenceEqual(
        (IReadOnlyList<CurveIntersectionParameterPoint>)ordinaryArguments[2]!), "Shared bounds preserve every raw parameter hit");
    Check(shared.Points.SequenceEqual(ordinary.Points) && shared.Overlaps.Count == ordinary.Overlaps.Count,
        "Shared bounds preserve point and overlap result counts");
    Check(shared.Overlaps.Zip(ordinary.Overlaps).All(pair =>
        pair.First.StartParameter == pair.Second.StartParameter && pair.First.EndParameter == pair.Second.EndParameter &&
        pair.First.Curve.ControlPoints.SequenceEqual(pair.Second.Curve.ControlPoints) &&
        pair.First.Curve.Knots.SequenceEqual(pair.Second.Curve.Knots) && pair.First.Curve.Weights.SequenceEqual(pair.Second.Curve.Weights)),
        "Shared bounds preserve exact overlap ranges, controls, knots and weights");
    Check(regions.Count>=priorEntries.Count && priorEntries.All(entry=>Equals(regions[entry.Key],entry.Value)),
        "Region-box sharing retains previously computed unions unchanged");
  }
  Check(regions.Count>0,"Boundary searches populate one shared surface-region cache");
  Check(boxes.Cast<object>().SequenceEqual(originalBoxes), "Four boundary searches do not mutate the shared boxes");
  var wrongShape = Array.CreateInstance(boxes.GetType().GetElementType()!, 1, 1);
  bool rejected = false;
  try { boundarySearch.Invoke(null, new object?[] { target, owner.StartEdgeCurveU!, wrongShape, null, null, null, regions }); }
  catch (TargetInvocationException error) when (error.InnerException is ArgumentException) { rejected = true; }
  Check(rejected, "Shared bounds from a different grid size are rejected");
}
CheckSharedBoundsParity(HorizontalPlane(), VerticalPlane(-.25, .75));
CheckSharedBoundsParity(quarterCylinder, widePlane);

// A known boundary line must not suppress the perpendicular branch of z=x*y.
var crossingSurface = new NURBSsurface(new()
{
  new() { new(-1,-1,1), new(1,-1,-1) }, new() { new(-1,1,-1), new(1,1,1) }
}, 1, 1);
var crossingOwner = HorizontalPlane();
var crossingResults = Solve(crossingOwner, crossingSurface);
Check(crossingResults.Any(result => result.Curve is not null && result.Points.All(p => Math.Abs(p.Point.Y) < 1e-6)),
    "Boundary reuse retains the known branch at a crossing");
Check(crossingResults.Any(result => result.Curve is not null && result.Points.All(p => Math.Abs(p.Point.X) < 1e-6) &&
    result.Points.Min(p => p.Point.Y) < 1e-5 && result.Points.Max(p => p.Point.Y) > .999),
    "Boundary reuse does not suppress the perpendicular interior crossing branch");
VerifyPoints(crossingResults);
var candidateCheck = typeof(SurfaceBase).GetMethod("DoesKnownBoundaryCurveCoverCandidate", BindingFlags.NonPublic | BindingFlags.Static)!;
var knownLine = new NURBSCurve(new() { new(-1,0,0), new(1,0,0) }, 1);
var crossingAnalysis = SurfaceBase.ClassifyTangency(crossingOwner, crossingSurface, .5, 0, .5, .5);
Check(crossingAnalysis.Kind == TangencyClassification.Crossing && !(bool)candidateCheck.Invoke(null,
    new object?[] { crossingOwner, crossingSurface, new[] { .5,0,.5,.5 }, crossingAnalysis, knownLine, new MarchingSettings() })!,
    "A crossing candidate on a known curve remains eligible for other directions");
var coverTrace = typeof(SurfaceBase).GetMethod("DoesBoundaryCurveCoverTrace", BindingFlags.NonPublic | BindingFlags.Static)!;
var perpendicular = crossingResults.First(result => result.Curve is not null && result.Points.Any(p => p.Point.Y > .9));
Check(!(bool)coverTrace.Invoke(null, new object[] { knownLine, perpendicular.Points, new MarchingSettings() })!,
    "A trace that leaves the known curve is retained in full");
var coverCurve = typeof(SurfaceBase).GetMethod("IsBoundaryCurveAlreadyRepresented", BindingFlags.NonPublic | BindingFlags.Static)!;
var lineTrace = crossingResults.First(result => result.Points.All(p => Math.Abs(p.Point.Y) < 1e-6));
var knownCurves = new List<(MarchingCurvePoints Trace, NURBSCurveBase Curve, int ParameterIndex)>
    { (new(lineTrace.Points, MarchingTermination.Boundary), knownLine, 0) };
var curveSearches = new Dictionary<NURBSCurveBase, CurveBase>();
Check((bool)coverCurve.Invoke(null, new object[] { new NURBSCurve(new(){new(-.5,0,0),new(.5,0,0)},1),
    knownCurves,curveSearches,new MarchingSettings() })!, "An entirely covered boundary subcurve is recognized");
Check(!(bool)coverCurve.Invoke(null, new object[] { new NURBSCurve(new(){new(-2,0,0),new(0,0,0)},1),
    knownCurves,curveSearches,new MarchingSettings() })!, "A partially covered boundary retains its unique portion");
Check(!(bool)coverCurve.Invoke(null, new object[] { new NURBSCurve(new(){new(-1,0,0),new(0,.2,0),new(1,0,0)},2),
    knownCurves,curveSearches,new MarchingSettings() })!, "Matching boundary endpoints cannot hide a different curve between them");

// Candidate reuse happens before leaf refinement; it must preserve crossing starts and UV sheets.
var prepareCandidates = typeof(SurfaceBase).GetMethod("FindVerifiedBoundaryCandidatesOnKnownCurves",BindingFlags.NonPublic|BindingFlags.Static)!;
var testBoundary = new NURBSCurve(new(){new(-1,0,0),new(1,0,0)},1);
testBoundary.Points = Enumerable.Range(0,100).Select(index=>testBoundary.Evaluate(index/99d)).ToList();
var prepared = prepareCandidates.Invoke(null,new object?[]{crossingOwner,crossingSurface,testBoundary,0,knownCurves,curveSearches,new MarchingSettings(),null})!;
var candidateMap = (System.Collections.IDictionary)prepared;
Check(candidateMap.Count > 0,"Known boundary points are verified before repeated refinement");
var cacheType=typeof(SurfaceBase).GetNestedType("CachedSurfaceForCurveIntersectionRefinement",BindingFlags.NonPublic)!;
var preparationCache=Activator.CreateInstance(cacheType,new object[]{crossingSurface})!;
var sharedPrepared=(System.Collections.IDictionary)prepareCandidates.Invoke(null,new object?[]{crossingOwner,crossingSurface,testBoundary,0,knownCurves,curveSearches,new MarchingSettings(),preparationCache})!;
Check(sharedPrepared.Count==candidateMap.Count && candidateMap.Keys.Cast<double>().All(parameter=>Equals(candidateMap[parameter],sharedPrepared[parameter])),
    "Known-candidate preparation preserves exact parameters when using a shared surface cache");
var preparedPositions=(System.Collections.IDictionary)cacheType.GetField("positions",BindingFlags.NonPublic|BindingFlags.Instance)!.GetValue(preparationCache)!;
int previousPositions=preparedPositions.Count;
cacheType.GetMethod("PrepareForNextBoundary")!.Invoke(preparationCache,null);
prepareCandidates.Invoke(null,new object?[]{crossingOwner,crossingSurface,testBoundary,0,knownCurves,curveSearches,new MarchingSettings(),preparationCache});
Check(previousPositions>0 && preparedPositions.Count==previousPositions,"Repeated boundary preparation reuses the same exact-UV entries");
Check(!candidateMap.Contains(.5),"A crossing at the same point and tangent remains eligible for refinement");
Check(candidateMap.Keys.Cast<double>().All(parameter=>parameter>1d/99 && parameter<98d/99),
    "First and last boundary intervals keep the original search");
var parametersType = typeof(SurfaceBase).GetNestedType("CurveSurfaceParameters",BindingFlags.NonPublic)!;
var regionType = typeof(SurfaceBase).GetNestedType("CurveSurfaceParameterRegion",BindingFlags.NonPublic)!;
var addKnown = typeof(SurfaceBase).GetMethod("TryAddKnownBoundaryCandidate",BindingFlags.NonPublic|BindingFlags.Static)!;
double preparedParameter = candidateMap.Keys.Cast<double>().First();
var fullRegion = Activator.CreateInstance(regionType,new[]{Activator.CreateInstance(parametersType,new object[]{0d,0d,0d})!,Activator.CreateInstance(parametersType,new object[]{1d,1d,1d})!})!;
var ordinarySettings = typeof(SurfaceBase).GetField("DefaultCurveSurfaceSettings",BindingFlags.NonPublic|BindingFlags.Static)!.GetValue(null)!;
var reusedHits = new List<(Vector3D Point,double U,double U1,double V1)>();
Check((bool)addKnown.Invoke(null,new object[]{crossingSurface,testBoundary,reusedHits,fullRegion,preparedParameter,prepared,ordinarySettings})! && reusedHits.Count==1,
    "A reused candidate is retained with verified parameters for overlap extraction");
var unrelatedRegion = Activator.CreateInstance(regionType,new[]{Activator.CreateInstance(parametersType,new object[]{0d,0d,0d})!,Activator.CreateInstance(parametersType,new object[]{1d,1d,.1})!})!;
Check(!(bool)addKnown.Invoke(null,new object[]{crossingSurface,testBoundary,reusedHits,unrelatedRegion,preparedParameter,prepared,ordinarySettings})!,
    "A candidate on one UV sheet cannot skip a different surface cell");
var archBoundary = new NURBSCurve(new(){new(-1,0,0),new(0,.2,0),new(1,0,0)},2);
var archCandidates = (System.Collections.IDictionary)prepareCandidates.Invoke(null,new object?[]{crossingOwner,crossingSurface,archBoundary,0,knownCurves,curveSearches,new MarchingSettings(),null})!;
Check(archCandidates.Count==0,"Matching endpoints do not suppress an uncovered boundary interior");

// User's full-revolution case: four seam representations of the same profile.
var revolutionProfile = new List<Vector3D>
{
  new(80.855038889163097,54.847095553854501,0), new(44.502397964125521,55.058792543482667,0),
  new(.54344414085329618,54.174335242118332,0)
};
var profile = new NURBSCurve(revolutionProfile, 2);
var revolution1 = new SurfaceOfRevolution(0, 2*Math.PI,
    new Line(new(51.896584549941593,35.749322131237449,0),new(43.979215987582108,36.195698879209971,0)),profile);
var revolution2 = new SurfaceOfRevolution(0, 2*Math.PI,
    new Line(new(61.896584549941593,25.749322131237449,0),new(33.979215987582108,46.195698879209971,0)),
    new NURBSCurve(revolutionProfile.ToList(), 2));
revolution1.Points = revolution1.EvaluateUniformGrid(40,40);
revolution2.Points = revolution2.EvaluateUniformGrid(40,40);
var revolutionBefore = SurfaceBase.FindSurfaceIntersections(revolution1, revolution2,
    new MarchingSettings { ReuseBoundaryIntersectionCurves = false });
var revolutionAfter = SurfaceBase.FindSurfaceIntersections(revolution1, revolution2);
var repeatedRevolution=SurfaceBase.FindSurfaceIntersections(revolution1,revolution2);
Check(repeatedRevolution.Count==revolutionAfter.Count && repeatedRevolution.Zip(revolutionAfter).All(pair=>
    pair.First.Points.Count==pair.Second.Points.Count && pair.First.Points.Zip(pair.Second.Points).All(points=>
      points.First.Point.GetDistance(points.Second.Point)==0 && points.First.U1==points.Second.U1 && points.First.V1==points.Second.V1 &&
      points.First.U2==points.Second.U2 && points.First.V2==points.Second.V2)),
    "Repeated SSI solves with fresh region caches preserve every revolution sample and UV");
var revolutionWithoutSharedEvaluations=SurfaceBase.FindSurfaceIntersections(revolution1,revolution2,
    new MarchingSettings{ShareBoundarySurfaceEvaluations=false});
Check(revolutionWithoutSharedEvaluations.Count==revolutionAfter.Count && revolutionWithoutSharedEvaluations.Zip(revolutionAfter).All(pair=>
    pair.First.Points.Count==pair.Second.Points.Count && pair.First.Points.Zip(pair.Second.Points).All(points=>
      points.First.Point.GetDistance(points.Second.Point)<1e-12 && points.First.U1==points.Second.U1 && points.First.V1==points.Second.V1 &&
      points.First.U2==points.Second.U2 && points.First.V2==points.Second.V2)),
    "Sharing boundary evaluations preserves all revolution points and UVs compared with separate caches");
var revolutionWithoutEarlyReuse = SurfaceBase.FindSurfaceIntersections(revolution1,revolution2,
    new MarchingSettings{ReuseKnownBoundaryCandidates=false});
Console.WriteLine($"Revolution sampling comparison: reuse disabled={revolutionBefore.Count(r=>r.Curve is not null)} curves, {revolutionBefore.Count(r=>r.Point is not null)} points; enabled={revolutionAfter.Count(r=>r.Curve is not null)} curves, {revolutionAfter.Count(r=>r.Point is not null)} points");
Check(revolutionBefore.Count(r => r.Curve is not null) > revolutionAfter.Count(r => r.Curve is not null),
    "Disabling boundary reuse retains duplicate revolution curves at the current sampling density");
Check(revolutionAfter.Count == 2 && revolutionAfter.All(r => r.Curve is not null && r.Point is null),
    "Revolution example returns two curves and no separately represented pole points");
Check(revolutionAfter.Count(r => r.Curve is not GeneralBspLineInterpolationCurve) == 1,
    "Shared revolution profile is returned once as exact geometry");
var otherBefore = revolutionBefore.Single(r => r.Points.Any(p => Math.Abs(p.Point.Z) > 1));
var otherAfter = revolutionAfter.Single(r => r.Points.Any(p => Math.Abs(p.Point.Z) > 1));
Check(otherBefore.Points.Count == otherAfter.Points.Count && otherBefore.Points.Zip(otherAfter.Points)
    .All(pair => pair.First.Point.GetDistance(pair.Second.Point) < 1e-7), "Every sample of the other spatial branch is preserved");
VerifyPoints(revolutionAfter);
Check(revolutionWithoutEarlyReuse.Count==revolutionAfter.Count && revolutionWithoutEarlyReuse.Zip(revolutionAfter).All(pair=>
    pair.First.Points.Count==pair.Second.Points.Count && pair.First.Points.Zip(pair.Second.Points).All(points=>points.First.Point.GetDistance(points.Second.Point)<1e-7)),
    "Early boundary reuse and its rollback preserve both revolution curves and every stored sample");
// Isolated contacts must survive fixed-grid discovery, not only a direct marching start.
foreach (var center in new[] { (X: 0.0, Y: 0.0), (X: .013, Y: -.017) })
foreach (double scale in new[] { .1, 1.0, 1000.0 })
foreach (int subdivisions in new[] { 20, 21 })
foreach (bool swapped in new[] { false, true })
{
  double[] xSquared = { 1 + 2 * center.X + center.X * center.X, -1 + center.X * center.X, 1 - 2 * center.X + center.X * center.X };
  double[] ySquared = { 1 + 2 * center.Y + center.Y * center.Y, -1 + center.Y * center.Y, 1 - 2 * center.Y + center.Y * center.Y };
  var contactBowl = new NURBSsurface(Enumerable.Range(0, 3).Select(v => Enumerable.Range(0, 3)
      .Select(u => new Vector3D(scale * (u - 1), scale * (v - 1), scale * (xSquared[u] + ySquared[v]))).ToList()).ToList(), 2, 2);
  var contactPlane = new NURBSsurface(new() {
      new() { new(-scale,-scale,0), new(scale,-scale,0) },
      new() { new(-scale,scale,0), new(scale,scale,0) } }, 1, 1);
  contactBowl.Points = contactBowl.EvaluateUniformGrid(subdivisions, subdivisions);
  contactPlane.Points = contactPlane.EvaluateUniformGrid(subdivisions, subdivisions);
  var contacts = swapped ? SurfaceBase.FindSurfaceIntersections(contactPlane, contactBowl)
      : SurfaceBase.FindSurfaceIntersections(contactBowl, contactPlane);
  string label = $"Isolated contact ({center.X},{center.Y}), scale={scale}, grid={subdivisions}, swapped={swapped}";
  Check(contacts.Count == 1 && contacts[0].Point.HasValue && contacts[0].Curve is null
      && contacts[0].Termination == MarchingTermination.IsolatedContact, label + " returned once as a point");
  Check(contacts[0].Point!.Value.GetDistance(new(scale * center.X, scale * center.Y, 0)) <= 1e-6,
      label + " is localized at the known contact");
  VerifyPoints(contacts);
  Check(contacts[0].ParameterPoints.Count == 1 && ReferenceEquals(contacts[0].ParameterPoints, contacts[0].Points),
      label + " keeps isolated UV correspondence separate from curves");
}

// A positive normal gap must not be accepted just because the normals can align.
foreach (var center in new[] { (X: 0.0, Y: 0.0), (X: .013, Y: -.017) })
foreach (double gap in new[] { 1e-5, 1e-3 })
{
  double[] xSquared = { 1 + 2 * center.X + center.X * center.X, -1 + center.X * center.X, 1 - 2 * center.X + center.X * center.X };
  double[] ySquared = { 1 + 2 * center.Y + center.Y * center.Y, -1 + center.Y * center.Y, 1 - 2 * center.Y + center.Y * center.Y };
  var separatedBowl = new NURBSsurface(Enumerable.Range(0, 3).Select(v => Enumerable.Range(0, 3)
      .Select(u => new Vector3D(u - 1, v - 1, xSquared[u] + ySquared[v] + gap)).ToList()).ToList(), 2, 2);
  var separatedPlane = new NURBSsurface(new() {
      new() { new(-1,-1,0), new(1,-1,0) }, new() { new(-1,1,0), new(1,1,0) } }, 1, 1);
  Check(Solve(separatedBowl, separatedPlane).Count == 0, $"Separated bowl gap={gap} produces no contact");
}

// Positive nonuniform rational weights keep the exact numerator minimum at the origin.
foreach (bool reversedChart in new[] { false, true })
{
  double[] sq = { 1, -1, 1 }, wu = { 1, 2, 1 }, wv = { 1, .5, 1 };
  var weights = Enumerable.Range(0, 3).Select(v => Enumerable.Range(0, 3).Select(u => wu[u] * wv[v]).ToList()).ToList();
  var controls = Enumerable.Range(0, 3).Select(v => Enumerable.Range(0, 3)
      .Select(u => new Vector3D(u - 1, v - 1, (sq[u] + sq[v]) / weights[v][u])).ToList()).ToList();
  var rationalBowl = new NURBSsurface(controls, 2, 2, weights);
  var planeControls = new List<List<Vector3D>> {
      new() { new(-1,-1,0), new(1,-1,0) }, new() { new(-1,1,0), new(1,1,0) } };
  if (reversedChart) planeControls.Reverse();
  var rationalContacts = Solve(rationalBowl, new NURBSsurface(planeControls, 1, 1));
  Check(rationalContacts.Count == 1 && rationalContacts[0].Point.HasValue
      && rationalContacts[0].Termination == MarchingTermination.IsolatedContact,
      $"Rational isolated contact with reversed plane chart={reversedChart} returned once");
  Check(rationalContacts[0].Point!.Value.Norm() <= 1e-6, "Rational contact stays at the origin");
  VerifyPoints(rationalContacts);
}

// Two separate minima require two isolated contacts, not one global result.
{
  double a = .2737;
  double[] xFourth = { 1, -1, 1, -1, 1 }, xSquared = { 1, 0, -1.0 / 3, 0, 1 }, ySquared = { 1, -1, 1 };
  var twoContactSurface = new NURBSsurface(Enumerable.Range(0, 3).Select(v => Enumerable.Range(0, 5)
      .Select(u => new Vector3D(u / 2.0 - 1, v - 1,
          xFourth[u] - 2 * a * a * xSquared[u] + a * a * a * a + ySquared[v])).ToList()).ToList(), 4, 2);
  var twoContactPlane = new NURBSsurface(new() {
      new() { new(-1,-1,0), new(1,-1,0) }, new() { new(-1,1,0), new(1,1,0) } }, 1, 1);
  var twoContacts = Solve(twoContactSurface, twoContactPlane);
  Check(twoContacts.Count == 2 && twoContacts.All(hit => hit.Point.HasValue
      && hit.Termination == MarchingTermination.IsolatedContact), "Both isolated contacts are retained");
  Check(twoContacts.Any(hit => hit.Point!.Value.GetDistance(new(-a, 0, 0)) <= 1e-6)
      && twoContacts.Any(hit => hit.Point!.Value.GetDistance(new(a, 0, 0)) <= 1e-6), "Both isolated contacts are localized");
  VerifyPoints(twoContacts);
}

// A closed component can be smaller than a sampled cell and contain no grid point.
foreach (var center in new[] { (X: .013, Y: -.017), (X: 0.0, Y: 0.0) })
foreach (double radius in new[] { .008, .002, .0005 })
foreach (int subdivisions in new[] { 20, 21, 40 })
foreach (bool swapped in new[] { false, true })
{
  double[] a = { 1 + 2 * center.X + center.X * center.X, -1 + center.X * center.X, 1 - 2 * center.X + center.X * center.X };
  double[] b = { 1 + 2 * center.Y + center.Y * center.Y, -1 + center.Y * center.Y, 1 - 2 * center.Y + center.Y * center.Y };
  var loopSurface = new NURBSsurface(Enumerable.Range(0, 3).Select(v => Enumerable.Range(0, 3)
      .Select(u => new Vector3D(u - 1, v - 1, a[u] + b[v] - radius * radius)).ToList()).ToList(), 2, 2);
  var loopPlane = new NURBSsurface(new() {
      new() { new(-1,-1,0), new(1,-1,0) }, new() { new(-1,1,0), new(1,1,0) } }, 1, 1);
  loopSurface.Points = loopSurface.EvaluateUniformGrid(subdivisions, subdivisions);
  loopPlane.Points = loopPlane.EvaluateUniformGrid(subdivisions, subdivisions);
  var loops = swapped ? SurfaceBase.FindSurfaceIntersections(loopPlane, loopSurface)
      : SurfaceBase.FindSurfaceIntersections(loopSurface, loopPlane);
  string label = $"Small loop r={radius}, center=({center.X},{center.Y}), grid={subdivisions}, swapped={swapped}";
  Check(loops.Count == 1 && loops[0].Curve is not null && loops[0].Point is null
      && loops[0].IsClosedLoop && loops[0].Termination == MarchingTermination.Closed, label + " closes once");
  var points = loops[0].Points;
  Check(points.Min(point => point.Point.X) <= center.X - .94 * radius
      && points.Max(point => point.Point.X) >= center.X + .94 * radius
      && points.Min(point => point.Point.Y) <= center.Y - .94 * radius
      && points.Max(point => point.Point.Y) >= center.Y + .94 * radius, label + " covers all sides of the circle");
  Check(points.All(point => Math.Abs(Math.Sqrt(Math.Pow(point.Point.X - center.X, 2)
      + Math.Pow(point.Point.Y - center.Y, 2)) - radius) <= 2e-7), label + " follows the analytic circle");
  Check(loops[0].Curve!.Evaluate(0).GetDistance(loops[0].Curve!.Evaluate(1)) <= 1.01e-7,
      label + " has matching fitted endpoints");
  VerifyPoints(loops);
}

// Rigid rotation/translation, unequal parameter grids and reversed normals must not hide a loop.
foreach (bool reversedPlane in new[] { false, true })
foreach (bool swapped in new[] { false, true })
{
  const double cx = .013, cy = -.017, radius = .002;
  double[] a = { 1 + 2 * cx + cx * cx, -1 + cx * cx, 1 - 2 * cx + cx * cx };
  double[] b = { 1 + 2 * cy + cy * cy, -1 + cy * cy, 1 - 2 * cy + cy * cy };
  var graph = Enumerable.Range(0, 3).Select(v => Enumerable.Range(0, 3)
      .Select(u => new Vector3D(u - 1, v - 1, a[u] + b[v] - radius * radius)).ToList()).ToList();
  var transformed = graph.Select(row => row.Select(point => new Vector3D(point.X + 17,
      .6 * point.Y - .8 * point.Z - 31, .8 * point.Y + .6 * point.Z + 5)).ToList()).ToList();
  var planeNet = new List<List<Vector3D>> {
      new() { new(-2,-2,0), new(2,-2,0) }, new() { new(-2,2,0), new(2,2,0) } };
  if (reversedPlane) planeNet.Reverse();
  var transformedPlane = planeNet.Select(row => row.Select(point => new Vector3D(point.X + 17,
      .6 * point.Y - 31, .8 * point.Y + 5)).ToList()).ToList();
  var first = new NURBSsurface(transformed, 2, 2);
  var second = new NURBSsurface(transformedPlane, 1, 1);
  first.Points = first.EvaluateUniformGrid(21, 17); second.Points = second.EvaluateUniformGrid(23, 19);
  var loops = swapped ? SurfaceBase.FindSurfaceIntersections(second, first) : SurfaceBase.FindSurfaceIntersections(first, second);
  Check(loops.Count == 1 && loops[0].IsClosedLoop && loops[0].Curve is not null && loops[0].Point is null,
      $"Transformed small loop closes once; reversed={reversedPlane}, swapped={swapped}");
  Check(loops[0].Points.All(point => {
    double x = point.Point.X - 17, y = .6 * (point.Point.Y + 31) + .8 * (point.Point.Z - 5);
    double z = -.8 * (point.Point.Y + 31) + .6 * (point.Point.Z - 5);
    return Math.Abs(Math.Sqrt(Math.Pow(x - cx, 2) + Math.Pow(y - cy, 2)) - radius) <= 2e-7 && Math.Abs(z) <= 1e-7;
  }), "Transformed loop points agree with the analytic circle");
  VerifyPoints(loops);
}

foreach(var intersection in revolutionAfter)
{
  Check(ReferenceEquals(intersection.ParameterPoints,intersection.Points),"SSI exposes its existing sample order without copying");
  Check(intersection.ParameterPoints.All(point=>point.Surface1.Evaluate(point.U1,point.V1).GetDistance(point.Point)<1e-6
      && point.Surface2.Evaluate(point.U2,point.V2).GetDistance(point.Point)<1e-6),"SSI retains both surface UVs on boundary and marching samples");
}
Console.WriteLine($"{checks} boundary-overlap checks passed.");
