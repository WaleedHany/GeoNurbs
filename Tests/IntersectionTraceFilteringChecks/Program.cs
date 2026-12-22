using System.Collections;
using System.Diagnostics;
using System.Reflection;
using GeoNurbs.Geometry.Curves.CurvesHelpers;
using GeoNurbs.Geometry.Curves.SplineCurves;
using GeoNurbs.Geometry.Surfaces;
using GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections;
using GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections.Marching;
using GeoNurbs.Geometry.Vectors;

int checks = 0;
void Check(bool condition, string message)
{
  if (!condition) throw new Exception(message);
  checks++;
  Console.WriteLine("PASS " + message);
}

// Isolate filtering from both recovery stages so this fixture still produces partial duplicate traces.
var settings = new MarchingSettings { RecoverIncompleteIntersectionTraces = false, UseBoundaryFinishingCorrection = false };
var first = Plane(false);
var second = Plane(true);
var samples = new List<MarchingPoint>
{
  Point(first, second, 0, .5, new(-2,0,0)),
  Point(first, second, .2, .5, new(3,0,0)),
  Point(first, second, .2, .5, Vector3D.Zero),
  Point(first, second, .8, .5, new(-1,0,0))
};
var fitted = new SurfaceIntersection(samples, false);
var fitParameters = new[] { 0.0, .25, 1.0 };
Check(fitted.Curve is NURBSCurve { Degree: 3, Parameterization: Parameterization.ChordLength } fit
    && fit.ControlPoints.Count == 6
    && fitParameters.All(u => fit.CalculateTangent(u).GetDistance(new(.8,0,0)) < 1e-10)
    && fitParameters.All(u => fit.Evaluate(u).GetDistance(new(.8*u,.5,0)) < 1e-10),
    "Uneven chords use oriented unit tangents scaled by total length");
Check(fitted.ParameterPoints.Count == 4 && samples[0].Tangent.X == -2, "Fitting preserves duplicate UV samples and stored tangents");
Check(ReferenceEquals(new SurfaceIntersection(samples, false, fitted.Curve).Curve, fitted.Curve), "Exact boundary curve bypasses fitting");
// A small tangent change at a single sample gives twice that change in the
// curvature variation at the center and half the center variation next to it.
foreach (double tilt in new[] { .0009, .0011 })
{
  var run = Enumerable.Range(0, 33).Select(i =>
      Point(first, second, i / 32.0, .5, new(1, i == 16 ? tilt : 0, 0))).ToList();
  var result = new SurfaceIntersection(run, false);
  var expectedDerivatives = run.Select((sample, i) =>
      i < 7 || i >= run.Count - 7 || (tilt > .001 && Math.Abs(i - 16) <= 3)
          ? sample.Tangent.Normalize() : (Vector3D?)null).ToArray();
  var referenceFit = GeneralBspLineInterpolationCurve.CreateDerivativesDefinedCurve(
      run.Select(sample => sample.Point).ToList(), 3, Parameterization.ChordLength, expectedDerivatives);
  Check(result.Curve is NURBSCurve { Degree: 3 } spline
      && spline.Knots.SequenceEqual(referenceFit.Knots)
      && spline.ControlPoints.Count == referenceFit.ControlPoints.Count
      && spline.ControlPoints.Zip(referenceFit.ControlPoints).All(pair => pair.First.GetDistance(pair.Second) < 1e-10)
      && Enumerable.Range(0, run.Count).All(i => spline.Evaluate(i / 32.0).GetDistance(run[i].Point) < 1e-10),
      $"Curvature threshold and three protected neighbors preserve all positions at tilt {tilt}");
}
var reversedSamples = samples.Take(2).ToList();
var reversedSurface = new NURBSsurface(new()
{
  new() { new(1,.5,-.5), new(1,.5,.5) },
  new() { new(0,.5,-.5), new(0,.5,.5) }
}, 1, 1);
var reversedTrace = reversedSamples.Select(sample => new MarchingPoint(first, reversedSurface,
    sample.U1, .5, .5, 1 - sample.U1, sample.Du1, sample.Dv1, new(0,0,1), new(-1,0,0),
    sample.Point, sample.Tangent)).ToList();
var sharedFit = new SurfaceIntersection(reversedTrace, false);
Check(sharedFit.Surface1ParameterCurve is { } firstUv && sharedFit.Surface2ParameterCurve is { } secondUv
    && firstUv.Knots.SequenceEqual(sharedFit.Curve!.Knots) && secondUv.Knots.SequenceEqual(firstUv.Knots)
    && firstUv.Evaluate(.25).GetDistance(new(.05,.5,0)) < 1e-10
    && secondUv.Evaluate(.25).GetDistance(new(.5,.95,0)) < 1e-10
    && secondUv.CalculateTangent(.25).GetDistance(new(0,-.2,0)) < 1e-10,
    "One cubic solve follows both surface parameter directions");
reversedTrace[0].Dv2 = Vector3D.Zero;
var singularFit = new SurfaceIntersection(reversedTrace, false);
Check(singularFit.Curve is not null && singularFit.Surface1ParameterCurve is null && singularFit.Surface2ParameterCurve is null,
    "A singular surface frame keeps the 3D fit");
foreach (var invalid in new[] { Vector3D.Zero, new Vector3D(double.NaN,0,0) })
{
  samples[1].Tangent = invalid;
  Check(new SurfaceIntersection(samples, false).Curve is GeneralBspLineInterpolationCurve
      { Parameterization: Parameterization.Centripetal, Degree: 2 }, "Invalid tangent uses original position fitter");
}
var uneven = new List<MarchingPoint>
{
  Point(first, second, 0, 0, Vector3D.XDirection),
  Point(first, second, 1, 0, Vector3D.XDirection),
  Point(first, second, 1, 1e-17, Vector3D.YDirection)
};
Check(new SurfaceIntersection(uneven, false).Curve is GeneralBspLineInterpolationCurve
    { Parameterization: Parameterization.Centripetal }, "Collapsed chord parameter uses original position fitter");
var retention = typeof(SurfaceBase).GetMethod("RetainNonDuplicateIntersectionTraces", BindingFlags.Static | BindingFlags.NonPublic)!;
var cacheType = typeof(SurfaceBase).GetNestedType("AdaptiveTraceInversion", BindingFlags.NonPublic)!;
var retained = new List<MarchingCurvePoints>();
var searches = Activator.CreateInstance(typeof(Dictionary<,>).MakeGenericType(typeof(MarchingCurvePoints), cacheType))!;
void Reset() { retained.Clear(); ((IDictionary)searches).Clear(); }
void Add(MarchingCurvePoints trace) => retention.Invoke(null, new object[] { first, second, retained, searches, trace, settings, null! });
MarchingCurvePoints Line(double from, double to, MarchingTermination termination, bool reverseTangent = false)
  => new(Enumerable.Range(0, 9).Select(index => Point(first, second, from + (to - from) * index / 8,
      .5, new Vector3D(reverseTangent ? -1 : 1, 0, 0))).ToList(), termination);

var failed = Line(.2, .6, MarchingTermination.CorrectionFailed);
var complete = Line(.1, .9, MarchingTermination.Boundary);
Add(failed); Add(complete);
Check(retained.Count == 1 && ReferenceEquals(retained[0], complete), "completed trace replaces a fully covered failure");
Add(Line(.9, .1, MarchingTermination.Boundary, true));
Check(retained.Count == 1, "reversed completed duplicate is discarded");
Add(Line(.3, .7, MarchingTermination.CorrectionFailed));
Check(retained.Count == 1, "failed subset of completed trace is discarded");
Add(Line(0, 1, MarchingTermination.CorrectionFailed));
Check(retained.Count == 2 && retained.Contains(complete), "failed extension keeps unique portions and cannot replace completed trace");
Reset(); Add(Line(.1, .6, MarchingTermination.CorrectionFailed)); Add(Line(.4, .9, MarchingTermination.PointLimit));
Check(retained.Count == 2, "partially overlapping failures both retain their unique portions");
Reset(); Add(Line(.1, .9, MarchingTermination.CorrectionFailed)); Add(Line(.2, .8, MarchingTermination.UnresolvedTangency));
Check(retained.Count == 1, "fully covered failed duplicate is discarded");
Reset(); Add(Line(.2, .8, MarchingTermination.CorrectionFailed)); Add(Line(.1, .9, MarchingTermination.PointLimit));
Check(retained.Count == 1 && retained[0].Termination == MarchingTermination.PointLimit, "larger failed trace replaces covered failure");

Reset(); Add(complete);
var differentParameters = Line(.1, .9, MarchingTermination.CorrectionFailed);
foreach (var point in differentParameters.Points) point.V2 += .01;
Add(differentParameters);
Check(retained.Count == 2, "matching XYZ with different UV parameters is not discarded");

// The same initial point on z=0 and z=(u-.5)(v-.5) has two different branches.
second = new NURBSsurface(new()
{
  new() { new(0,0,.25), new(1,0,-.25) },
  new() { new(0,1,-.25), new(1,1,.25) }
}, 1, 1);
Reset();
var horizontal = Line(.1, .9, MarchingTermination.Boundary);
Add(horizontal);
var vertical = new MarchingCurvePoints(Enumerable.Range(0,9).Select(index =>
    Point(first, second, .5, .1 + .8 * index / 8, new(0,1,0))).ToList(), MarchingTermination.Boundary);
Add(vertical);
Check(retained.Count == 2, "two crossing branches are retained");
var crossing = SurfaceBase.ClassifyTangency(first,second,.5,.5,.5,.5,settings.ExactTangencyThreshold);
var candidateCheck = typeof(SurfaceBase).GetMethod("DoesIntersectionTraceCoverCandidate", BindingFlags.Static | BindingFlags.NonPublic)!;
Check(crossing.Kind == TangencyClassification.Crossing, "test pair has a classified crossing");
bool crossingCovered = (bool)candidateCheck.Invoke(null, new object[] { first,second,new[]{.5,.5,.5,.5},crossing,
    ((IDictionary)searches)[horizontal]!,settings,null! })!;
Check(!crossingCovered, "one existing branch does not skip a candidate with two crossing directions");

// A plane touching a parabolic cylinder along v=.5 needs the tangential corrector.
double[] parabolic = { .25, -.25, .25 };
second = new NURBSsurface(Enumerable.Range(0,3).Select(v => Enumerable.Range(0,2)
    .Select(u => new Vector3D(u,v*.5,parabolic[v])).ToList()).ToList(),1,2);
Reset(); Add(Line(.1,.9,MarchingTermination.Boundary));
Add(Line(.123,.823,MarchingTermination.CorrectionFailed));
Check(retained.Count == 1, "verified tangential trace covers differently sampled failed trace");

// Nearby parallel branches must not be confused just because their search radii overlap.
const double branchOffset = 2e-5;
second = new NURBSsurface(Enumerable.Range(0,3).Select(v => Enumerable.Range(0,2)
    .Select(u => new Vector3D(u,v*.5,parabolic[v]-branchOffset*branchOffset)).ToList()).ToList(),1,2);
Reset();
foreach(double v in new[]{.5-branchOffset,.5+branchOffset})
  Add(new MarchingCurvePoints(Enumerable.Range(0,9).Select(index =>
      Point(first,second,.1+.8*index/8,v,new(1,0,0))).ToList(),MarchingTermination.Boundary));
Check(retained.Count == 2, "nearby distinct parallel branches are retained");

// Circle at z=0 on a quadratic bowl, with two different starting positions and traversal signs.
double[] coefficients = { .25, -.25, .25 };
second = new NURBSsurface(Enumerable.Range(0,3).Select(v => Enumerable.Range(0,3)
    .Select(u => new Vector3D(u*.5,v*.5,coefficients[u]+coefficients[v]-.09)).ToList()).ToList(), 2, 2);
MarchingCurvePoints Circle(double phase, int sign)
  => new(Enumerable.Range(0,65).Select(index =>
  {
    double angle = phase + sign*index*2*Math.PI/64;
    return Point(first,second,.5+.3*Math.Cos(angle),.5+.3*Math.Sin(angle),
        new Vector3D(-Math.Sin(angle)*sign,Math.Cos(angle)*sign,0));
  }).ToList(),MarchingTermination.Closed);
Reset(); Add(Circle(0,1)); Add(Circle(.37,-1));
var ring = new SurfaceIntersection(Circle(0,1).Points, true).Curve!;
Check(ring.Evaluate(0).GetDistance(ring.Evaluate(1)) < 1e-10 &&
    ring.CalculateTangent(0).GetDistance(ring.CalculateTangent(1)) < 1e-9,
    "Closed circle preserves matching endpoint positions and derivatives");
Check(retained.Count == 1, "closed duplicate with a different starting point and reversed traversal is discarded");

// Compare the small-neighbour lookup with the original full lookup, including seam wrapping.
var nearbyLookup = cacheType.GetMethod("TryFindNearbyCoveredTracePosition")!;
var fullLookup = cacheType.GetMethod("TryFindCoveredTracePosition")!;
var circleSearch = Activator.CreateInstance(cacheType, new object[] { Circle(0,1).Points, false })!;
foreach (var test in new[] { (Previous:5.2, Next:5.4), (Previous:5.8, Next:4.5),
    (Previous:63.8, Next:.2), (Previous:.2, Next:63.8) })
{
  double angle = test.Next*2*Math.PI/64;
  var point = Point(first,second,.5+.3*Math.Cos(angle),.5+.3*Math.Sin(angle),new(-Math.Sin(angle),Math.Cos(angle),0));
  object?[] near = { first,second,point,test.Previous,true,settings,0d,null };
  object?[] full = { first,second,point,settings,0d,null };
  Check((bool)nearbyLookup.Invoke(circleSearch,near)! && (bool)fullLookup.Invoke(circleSearch,full)! &&
      Math.Abs((double)near[6]!-(double)full[4]!) < 1e-3,
      "Nearby lookup agrees with full lookup in forward, reverse or seam traversal");
}
var distantAngle = 35.4*2*Math.PI/64;
var distantCirclePoint = Point(first,second,.5+.3*Math.Cos(distantAngle),.5+.3*Math.Sin(distantAngle),
    new(-Math.Sin(distantAngle),Math.Cos(distantAngle),0));
object?[] distantNear = { first,second,distantCirclePoint,5.2,true,settings,0d,null };
object?[] distantFull = { first,second,distantCirclePoint,settings,0d,null };
Check(!(bool)nearbyLookup.Invoke(circleSearch,distantNear)! && (bool)fullLookup.Invoke(circleSearch,distantFull)!,
    "Large sample jumps remain available to the full-search fallback");
foreach(double padding in new[] { 1e-8,.01,.1 })
{
  var boxed = new MarchingSettings { ChordTolerance=padding };
  var unboxed = new MarchingSettings { ChordTolerance=padding,UseTraceBoundsRejection=false };
  bool same = true;
  foreach(var point in Circle(.17,1).Points.Append(Point(first,second,.95,.95,new(1,0,0))))
  {
    object?[] enabled = { first,second,point,boxed,0d,null };
    object?[] disabled = { first,second,point,unboxed,0d,null };
    bool a=(bool)fullLookup.Invoke(circleSearch,enabled)!,b=(bool)fullLookup.Invoke(circleSearch,disabled)!;
    same &= a==b && (!a || Math.Abs((double)enabled[4]!-(double)disabled[4]!)<1e-10);
  }
  Check(same,"Trace-wide bounds preserve full lookup results with different padding settings");
}
var straightFirst = Plane(false); var straightSecond = Plane(true);
var foldedPoints = new[] { .2,.6,.2,.6,.8 }.Select(u=>Point(straightFirst,straightSecond,u,.5,new(1,0,0))).ToList();
var foldedSearch = Activator.CreateInstance(cacheType,new object[] { foldedPoints,false })!;
object?[] ambiguousNear = { straightFirst,straightSecond,Point(straightFirst,straightSecond,.4,.5,new(1,0,0)),1.2,false,settings,0d,null };
object?[] ambiguousFull = { straightFirst,straightSecond,ambiguousNear[2],settings,0d,null };
Check(!(bool)nearbyLookup.Invoke(foldedSearch,ambiguousNear)! && (bool)fullLookup.Invoke(foldedSearch,ambiguousFull)!,
    "Different equally close local positions use the full search");
var wholeCoverage = typeof(SurfaceBase).GetMethod("DoesIntersectionTraceCoverTrace",BindingFlags.NonPublic|BindingFlags.Static)!;
foreach(bool box in new[] {false,true}) foreach(bool hint in new[] {false,true})
{
  var lookupSettings = new MarchingSettings {UseTraceBoundsRejection=box,ReusePreviousTraceSegment=hint};
  Check((bool)wholeCoverage.Invoke(null,new object[]{first,second,circleSearch,Circle(0,1),Circle(.37,-1),lookupSettings,null!})!,
      "Whole closed-curve coverage is preserved with each rollback combination");
}

// A real arc dips outside its endpoint V range. Verify its connection rather
// than treating that endpoint box as a bound on a curved intersection.
var confirmSegment = typeof(SurfaceBase).GetMethod("TryConfirmIntersectionTraceSegment", BindingFlags.Static | BindingFlags.NonPublic)!;
MarchingPoint CirclePoint(double angle) => Point(first, second, .5 + .3 * Math.Cos(angle), .5 + .3 * Math.Sin(angle),
    new Vector3D(-Math.Sin(angle), Math.Cos(angle), 0));
var arcStart = CirclePoint(-Math.PI / 2 - .2);
var arcEnd = CirclePoint(-Math.PI / 2 + .2);
var arcMiddle = CirclePoint(-Math.PI / 2);
var savedStart = new[] { arcStart.U1, arcStart.V1, arcStart.U2, arcStart.V2, arcStart.Tangent.X, arcStart.Tangent.Y };
var localDiagnostics = new AdaptiveIntersectionDiagnostics();
object?[] localArguments = { first, second, arcMiddle, arcStart, arcEnd, .5, false, settings, 0d, localDiagnostics };
Check((bool)confirmSegment.Invoke(null, localArguments)!, "Local continuation verifies a UV extremum outside endpoint bounds");
Check(Math.Abs((double)localArguments[8]! - .5) < .01 && localDiagnostics.LocalCoverageMatches == 1,
    "Local continuation supplies a verified ordered fraction and diagnostics");
object?[] reverseArguments = { first, second, arcMiddle, arcEnd, arcStart, .5, false, settings, 0d, null };
Check((bool)confirmSegment.Invoke(null, reverseArguments)!, "UV-extremum verification works in reverse traversal");
object?[] rollbackArguments = { first, second, arcMiddle, arcStart, arcEnd, .5, false,
    new MarchingSettings { VerifyLocalTraceContinuation = false }, 0d, null };
Check(!(bool)confirmSegment.Invoke(null, rollbackArguments)!, "Rollback restores the old UV-range rejection");
object?[] boundedArguments = { first, second, arcMiddle, arcStart, arcEnd, .5, false,
    new MarchingSettings { MaximumLocalCoverageStepAttempts = 1 }, 0d, null };
Check(!(bool)confirmSegment.Invoke(null, boundedArguments)!, "Exhausted local work budget leaves the candidate uncovered");
Check(savedStart.SequenceEqual(new[] { arcStart.U1, arcStart.V1, arcStart.U2, arcStart.V2, arcStart.Tangent.X, arcStart.Tangent.Y }),
    "Verification retains the original accepted endpoint data");
object?[] outsideArguments = { first, second, CirclePoint(-Math.PI / 2 + .8), arcStart, arcEnd, .5, false, settings, 0d, null };
Check(!(bool)confirmSegment.Invoke(null, outsideArguments)!, "A point beyond the local arc is not covered");

// Squaring the quadratic circle gap makes the entire circular intersection
// tangential. Build its degree-four tensor Bezier controls using Bernstein products.
double[] choose2 = { 1, 2, 1 }, choose4 = { 1, 4, 6, 4, 1 };
var squaredControls = new List<List<Vector3D>>();
for (int row = 0; row <= 4; row++)
{
  var controls = new List<Vector3D>();
  for (int column = 0; column <= 4; column++)
  {
    double height = 0;
    for (int a = 0; a <= 2; a++) for (int b = 0; b <= 2; b++)
    {
      int c = column - a, d = row - b;
      if (c < 0 || c > 2 || d < 0 || d > 2) continue;
      height += choose2[a] * choose2[c] / choose4[column] * choose2[b] * choose2[d] / choose4[row]
          * (coefficients[a] + coefficients[b] - .09) * (coefficients[c] + coefficients[d] - .09);
    }
    controls.Add(new(column / 4d, row / 4d, height));
  }
  squaredControls.Add(controls);
}
second = new NURBSsurface(squaredControls, 4, 4);
var tangentStart = CirclePoint(-Math.PI / 2 - .2);
var tangentEnd = CirclePoint(-Math.PI / 2 + .2);
var tangentMiddle = CirclePoint(-Math.PI / 2);
Check(SurfaceBase.ClassifyTangency(first, second, tangentMiddle.U1, tangentMiddle.V1, tangentMiddle.U2, tangentMiddle.V2).Kind
    == TangencyClassification.RepeatedDirection, "Curved tangency fixture has a repeated direction");
var tangentDiagnostics = new AdaptiveIntersectionDiagnostics();
object?[] tangentArguments = { first, second, tangentMiddle, tangentStart, tangentEnd, .5, true, settings, 0d, tangentDiagnostics };
bool tangentMatched = (bool)confirmSegment.Invoke(null, tangentArguments)!;
// Near the squared gap, an approximate corrected point can classify differently
// from the exact contact. This ambiguity must not suppress a new marching start.
Check(!tangentMatched && tangentDiagnostics.LocalCoverageAttempts == 1,
    "Ambiguous curved tangency remains uncovered and eligible for marching");

// Short failed traces must not suppress later initial points on the same component.
first = Plane(false); second = Plane(true);
var dispatch = typeof(SurfaceBase).GetMethod("TraceSurfaceIntersectionsFromInitialPoints", BindingFlags.Static | BindingFlags.NonPublic)!;
var diagnostics = new AdaptiveIntersectionDiagnostics();
var initialPoints = new[] { new SurfaceIntersectionPoint(.3,.5,.3,.5,new(.3,.5,0)),
    new SurfaceIntersectionPoint(.31,.5,.31,.5,new(.31,.5,0)) };
dispatch.Invoke(null,new object[]{first,second,initialPoints,diagnostics,new MarchingSettings{MaximumPoints=3,RecoverIncompleteIntersectionTraces=false}});
Check(diagnostics.MarchesStarted == 2, "initial point on an incomplete trace still starts another march");
diagnostics = new();
dispatch.Invoke(null,new object[]{first,second,initialPoints,diagnostics,settings});
Check(diagnostics.MarchesStarted == 1 && diagnostics.InitialIntersectionPointsSkipped == 1,
    "initial point on a completed trace is skipped");

var example = ExampleSurfaces.Create();
var oldSettings = new MarchingSettings { VerifyLocalTraceContinuation = false, RecoverIncompleteIntersectionTraces = false, UseBoundaryFinishingCorrection = false };
var before = SurfaceBase.FindSurfaceIntersections(example.First,example.Second,oldSettings);
var after = SurfaceBase.FindSurfaceIntersections(example.First,example.Second,settings);
Check(before.Count >= after.Count && after.Count == 3, "Local coverage verification retains the reported example's three components");
Check(after.All(trace => trace.Termination == MarchingTermination.Boundary && !trace.IsClosedLoop),
    "reported example keeps boundary termination and open endpoints");
// Use normal boundary recovery for the UV fit. The filtering fixture above deliberately disables it.
var fitExample = ExampleSurfaces.Create();
fitExample.First.Points = fitExample.First.EvaluateIntersectionGrid(40, 40);
fitExample.Second.Points = fitExample.Second.EvaluateIntersectionGrid(40, 40);
var fittedTraces = SurfaceBase.FindSurfaceIntersections(fitExample.First, fitExample.Second);
Check(fittedTraces.Count == 3, "The shared fit keeps three traces on the supplied pair");
foreach (var trace in fittedTraces)
{
  var firstParameterCurve = trace.Surface1ParameterCurve ?? throw new Exception("Missing first UV curve");
  var secondParameterCurve = trace.Surface2ParameterCurve ?? throw new Exception("Missing second UV curve");
  var parameters = KnotsHelpers.SetKnots(trace.Points.Select(sample => sample.Point).ToList(), Parameterization.ChordLength);
  double maxParameterError = 0;
  double maxPositionError = 0;
  for (int i = 0; i < parameters.Count; i++)
  {
    var sample = trace.Points[i];
    double t = parameters[i];
    maxParameterError = Math.Max(maxParameterError, firstParameterCurve.Evaluate(t).GetDistance(new(sample.U1, sample.V1, 0)));
    maxParameterError = Math.Max(maxParameterError, secondParameterCurve.Evaluate(t).GetDistance(new(sample.U2, sample.V2, 0)));
    if (i == 0) continue;
    double midpoint = (parameters[i - 1] + t) / 2;
    var firstParameters = firstParameterCurve.Evaluate(midpoint);
    var secondParameters = secondParameterCurve.Evaluate(midpoint);
    var position = trace.Curve!.Evaluate(midpoint);
    maxPositionError = Math.Max(maxPositionError, example.First.Evaluate(firstParameters.X, firstParameters.Y).GetDistance(position));
    maxPositionError = Math.Max(maxPositionError, example.Second.Evaluate(secondParameters.X, secondParameters.Y).GetDistance(position));
  }
  Check(maxParameterError < 1e-10 && maxPositionError < .01,
      "The reported UV curves preserve samples and stay close to the trace near singular boundaries");
}
foreach(var trace in before)
  Check(after.Any(other => Covers(other,trace,settings)), "every original sample remains represented after filtering");

var adaptiveBefore = SurfaceBase.FindSurfaceIntersectionsAdaptive(example.First,example.Second,marchingSettings:oldSettings);
var adaptiveAfter = SurfaceBase.FindSurfaceIntersectionsAdaptive(example.First,example.Second,marchingSettings:settings);
Check(adaptiveAfter.Intersections.Count <= adaptiveBefore.Intersections.Count, "adaptive dispatch applies the same filter");
Console.WriteLine($"Adaptive filtering diagnostics: discarded={adaptiveAfter.Diagnostics.DuplicateTracesDiscarded}, coverage={adaptiveAfter.Diagnostics.TraceCoverageChecks}, corrections={adaptiveAfter.Diagnostics.DuplicateCorrectionsAttempted}, skipped={adaptiveAfter.Diagnostics.InitialIntersectionPointsSkipped}");
Check(adaptiveAfter.Diagnostics.DuplicateTracesDiscarded > 0 && adaptiveAfter.Diagnostics.TraceCoverageChecks > 0 &&
    adaptiveAfter.Diagnostics.DuplicateCorrectionsAttempted > 0, "adaptive diagnostics count filtering and correction work");
foreach(var trace in adaptiveBefore.Intersections)
  Check(adaptiveAfter.Intersections.Any(other => Covers(other,trace,settings)), "adaptive filtering preserves original sample coverage");
var bezierBefore = SurfaceBase.FindSurfaceIntersectionsAdaptiveBezier(example.First,example.Second,marchingSettings:oldSettings);
var bezierAfter = SurfaceBase.FindSurfaceIntersectionsAdaptiveBezier(example.First,example.Second,marchingSettings:settings);
Check(bezierAfter.Intersections.Count <= bezierBefore.Intersections.Count, "Bezier adaptive dispatch applies the same filter");
foreach(var trace in bezierBefore.Intersections)
  Check(bezierAfter.Intersections.Any(other => Covers(other,trace,settings)), "Bezier filtering preserves original sample coverage");

// Warm both paths, then alternate order to reduce JIT and ordering bias.
var beforeTimes = new List<double>(); var afterTimes = new List<double>();
for(int round=0;round<7;round++)
  foreach(bool filter in round%2==0 ? new[]{false,true}:new[]{true,false})
  {
    var clock=Stopwatch.StartNew();
    SurfaceBase.FindSurfaceIntersections(example.First,example.Second,filter?settings:oldSettings);
    (filter?afterTimes:beforeTimes).Add(clock.Elapsed.TotalMilliseconds);
  }
Console.WriteLine($"Fixed-grid median: previous={beforeTimes.Order().ElementAt(3):F2} ms ({before.Count} results), filtered={afterTimes.Order().ElementAt(3):F2} ms ({after.Count} results)");
Console.WriteLine($"Adaptive results: previous={adaptiveBefore.Intersections.Count}, filtered={adaptiveAfter.Intersections.Count}");
Console.WriteLine($"Bezier adaptive results: previous={bezierBefore.Intersections.Count}, filtered={bezierAfter.Intersections.Count}");
foreach(var invalid in new[]{new MarchingSettings{DuplicateTraceDistanceTolerance=double.NaN},
    new MarchingSettings{DuplicateTraceParameterTolerance=0},new MarchingSettings{DuplicateTraceTangentAngle=Math.PI},
    new MarchingSettings{MaximumLocalCoverageStepAttempts=0}})
{
  bool rejected=false;
  try { SurfaceBase.FindSurfaceIntersections(example.First,example.Second,invalid); }
  catch(ArgumentOutOfRangeException) { rejected=true; }
  Check(rejected,"invalid duplicate-filter tolerance is rejected");
}
Console.WriteLine($"{checks} checks passed.");

static NURBSsurface Plane(bool vertical) => new(new()
{
  new() { vertical?new(0,.5,-.5):new(0,0,0), vertical?new(1,.5,-.5):new(1,0,0) },
  new() { vertical?new(0,.5,.5):new(0,1,0), vertical?new(1,.5,.5):new(1,1,0) }
},1,1);

static MarchingPoint Point(SurfaceBase first,SurfaceBase second,double u,double v,Vector3D tangent)
{
  var a=first.CalculateNormal(u,v);var b=second.CalculateNormal(u,v);
  return new(first,second,u,v,u,v,a.TangentU,a.TangentV,b.TangentU,b.TangentV,first.Evaluate(u,v),tangent);
}

static bool Covers(SurfaceIntersection covering,SurfaceIntersection candidate,MarchingSettings settings)
{
  var cacheType=typeof(SurfaceBase).GetNestedType("AdaptiveTraceInversion",BindingFlags.NonPublic)!;
  var search=Activator.CreateInstance(cacheType,new object[]{covering.Points,false})!;
  var method=typeof(SurfaceBase).GetMethod("DoesIntersectionTraceCoverTrace",BindingFlags.Static|BindingFlags.NonPublic)!;
  var a=new MarchingCurvePoints(covering.Points,covering.Termination!.Value);
  var b=new MarchingCurvePoints(candidate.Points,candidate.Termination!.Value);
  return (bool)method.Invoke(null,new object[]{covering.Points[0].Surface1,covering.Points[0].Surface2,search,a,b,settings,null!})!;
}

