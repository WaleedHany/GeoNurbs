using GeoNurbs.Geometry.Curves;
using GeoNurbs.Geometry.Curves.SplineCurves;
using GeoNurbs.Geometry.Vectors;
using System.Text.Json;
using System.Reflection;
using System.Runtime.CompilerServices;
int checks=0;
void Check(bool success,string name){if(!success)throw new Exception(name);checks++;}
foreach(var(name,curve) in CurveEvaluationCases.Create())foreach(double u in CurveEvaluationCases.Parameters(curve))foreach(int order in new[]{1,2}){
 var old=JsonSerializer.Serialize(CurveEvaluationCases.Capture(curve,u,order,false),CurveEvaluationCases.Json);
 var combined=JsonSerializer.Serialize(CurveEvaluationCases.Capture(curve,u,order,true),CurveEvaluationCases.Json);
 Check(old==combined,$"{name} at {u:R}, order {order}: {old} != {combined}");
}
var custom=new LazyDerivativeCurve();
Check(custom.EvaluatePointAndDerivatives(.3).SecondDerivative.Equals(Vector3D.Zero),"First order leaves second derivative unrequested");
Check(custom.SecondCalls==0,"No hidden second-derivative request");
custom.GetPointInversion(new(.123,1,0));Check(custom.SecondCalls==0,"Zero-tangent inversion keeps its early exit");
foreach(var invalid in new[]{(CurveDerivativeOrder)0,(CurveDerivativeOrder)3}){
 bool rejected=false;try{custom.EvaluatePointAndDerivatives(.3,invalid);}catch(ArgumentOutOfRangeException){rejected=true;}
 Check(rejected,"Invalid order rejected");
}
var source=new CountingCurve();
var proxyType=typeof(CurveBase).GetNestedType("CachedCurveForIntersectionRefinement",BindingFlags.NonPublic)!;
var proxy=(CurveBase)Activator.CreateInstance(proxyType,source)!;
proxy.EvaluatePointAndDerivatives(.31);proxy.EvaluatePointAndDerivatives(.31);proxy.EvaluatePointAndDerivatives(.31,CurveDerivativeOrder.Second);
Check(source.Positions==1&&source.First==1&&source.Second==1,"Existing cache computes each custom quantity once");
proxy.EvaluatePointAndDerivatives(.43,CurveDerivativeOrder.Second);proxy.EvaluatePointAndDerivatives(.43,CurveDerivativeOrder.Second);
Check(source.Positions==2&&source.First==2&&source.Second==2,"Cold combined request populates existing caches");
Check(Unsafe.SizeOf<CurvePointEvaluation>()==72,"Result holds only three vectors");
Check(typeof(CurvePointEvaluation).IsDefined(typeof(IsReadOnlyAttribute),false),"Result is readonly");
// Compare the compact derivative interpolation with the retained dense solver,
// including higher degrees, uneven parameters, endpoints and geometry scaling.
var denseMethod = typeof(GeoNurbs.Geometry.Curves.SplineCurves.GeneralBspLineInterpolationCurve)
    .GetMethod("SolveDerivativesDefinedCurve", BindingFlags.Instance | BindingFlags.NonPublic)!;
var bandMethod = typeof(GeoNurbs.Geometry.Curves.SplineCurves.GeneralBspLineInterpolationCurve)
    .GetMethod("TrySolveDerivativeInterpolationBand", BindingFlags.Instance | BindingFlags.NonPublic)!;
foreach (int degree in new[] { 2, 3, 4, 5 })
foreach (var parameterization in Enum.GetValues<GeoNurbs.Geometry.Curves.CurvesHelpers.Parameterization>())
foreach (bool clustered in new[] { false, true })
{
 var parameters = Enumerable.Range(0, 12).Select(i => clustered ? Math.Pow(i / 11.0, 2) : i / 11.0).ToArray();
 var positions = parameters.Select(t => new Vector3D(2+t, -3+t*t, .2+t*t*t)).ToList();
 var derivatives = parameters.Select(t => new Vector3D(1, 2*t, 3*t*t)).ToList();
 var curve = GeoNurbs.Geometry.Curves.SplineCurves.GeneralBspLineInterpolationCurve.CreateDerivativesDefinedCurve(
     positions, degree, parameterization, derivatives);
 object?[] bandArguments = { derivatives, null };
 Check((bool)bandMethod.Invoke(curve, bandArguments)!, "Compact derivative solve accepts the test system");
 Check(((List<Vector3D>)bandArguments[1]!).SequenceEqual(curve.ControlPoints),
     "Factory retains the compact solution without a dense retry");
 var denseControls = (List<Vector3D>)denseMethod.Invoke(curve, new object[] { derivatives })!;
 var denseCurve = new GeoNurbs.Geometry.Curves.SplineCurves.NURBSCurve(denseControls, degree,
     knots: curve.Knots.ToList(), calculateDerivatives: false);
 for (int i = 0; i < positions.Count; i++)
 {
  double u = curve.PointsKnots[i];
  Check(curve.Evaluate(u).GetDistance(positions[i])<1e-8,"Banded interpolation preserves positions");
  Check(curve.CalculateTangent(u).GetDistance(derivatives[i])<1e-7,"Banded interpolation preserves derivatives");
 }
 for (int sample=0;sample<=100;sample++)
  Check(curve.Evaluate(sample/100.0).GetDistance(denseCurve.Evaluate(sample/100.0))<1e-8,
      "Compact derivative interpolant agrees with retained dense solve");
 Check(curve.ControlPoints.Count==2*positions.Count,"Derivative constraint count unchanged");
}
foreach (double scale in new[] { 1e-6, 1d, 1e6 })
{
 var positions = new List<Vector3D> { new(0,0,0),new(scale,scale,0) };
 var derivatives = new List<Vector3D> { new(scale,0,0),new(0,scale,0) };
 var curve=GeoNurbs.Geometry.Curves.SplineCurves.GeneralBspLineInterpolationCurve.CreateDerivativesDefinedCurve(
     positions,3,GeoNurbs.Geometry.Curves.CurvesHelpers.Parameterization.ChordLength,derivatives);
 Check(curve.Evaluate(0).GetDistance(positions[0])<=1e-8*Math.Max(1,scale)
     && curve.Evaluate(1).GetDistance(positions[1])<=1e-8*Math.Max(1,scale),"Two-point cubic/scaling endpoints");
 Check(curve.CalculateTangent(0).GetDistance(derivatives[0])<=1e-8*Math.Max(1,scale)
     && curve.CalculateTangent(1).GetDistance(derivatives[1])<=1e-8*Math.Max(1,scale),"Two-point cubic/scaling tangents");
}
// Exercise every subset, including either endpoint alone, no tangents and explicit zero.
foreach (int degree in new[] { 2, 3, 4 })
{
 var positions = Enumerable.Range(0, 5).Select(i => new Vector3D(i, i*i, i%2)).ToList();
 for (int mask = 0; mask < 32; mask++)
 {
  var constraints = new Vector3D?[positions.Count];
  for (int i = 0; i < positions.Count; i++)
   if ((mask & (1 << i)) != 0) constraints[i] = i == 2 ? new(0,0,0) : new(4,8*i,0);
  var fit = GeneralBspLineInterpolationCurve.CreateDerivativesDefinedCurve(positions, degree,
      GeoNurbs.Geometry.Curves.CurvesHelpers.Parameterization.ChordLength, constraints);
  Check(fit.ControlPoints.Count == positions.Count + constraints.Count(d => d.HasValue), "One control per constraint");
  for (int i = 0; i < positions.Count; i++)
  {
   Check(fit.Evaluate(fit.PointsKnots[i]).GetDistance(positions[i]) < 1e-8, "Selected fit keeps every position");
   if (constraints[i] is { } expected)
    Check(fit.CalculateTangent(fit.PointsKnots[i]).GetDistance(expected) < 1e-7, "Selected fit keeps supplied derivatives");
  }
 }
}
var shortFit = GeneralBspLineInterpolationCurve.CreateDerivativesDefinedCurve(
    new() { new(0,0,0), new(1,1,0), new(2,0,0) }, 3,
    GeoNurbs.Geometry.Curves.CurvesHelpers.Parameterization.ChordLength,
    new Vector3D?[] { null, new(2,0,0), null });
Check(shortFit.ControlPoints.Count == 4 && shortFit.CalculateTangent(.5).GetDistance(new(2,0,0)) < 1e-8,
    "Three positions and one derivative determine a cubic");
Console.WriteLine($"{checks} combined curve evaluation checks passed.");
sealed class LazyDerivativeCurve:CurveBase
{
 public int SecondCalls;
 public override Vector3D Evaluate(double u)=>new(u,0,0);
 public override Vector3D CalculateTangent(double u)=>Vector3D.Zero;
 public override Vector3D CalculateSecondDerivative(double u){SecondCalls++;throw new InvalidOperationException("Not requested");}
}
sealed class CountingCurve:CurveBase
{
 public int Positions,First,Second;
 public override Vector3D Evaluate(double u){Positions++;return new(u,u*u,0);}
 public override Vector3D CalculateTangent(double u){First++;return new(1,2*u,0);}
 public override Vector3D CalculateSecondDerivative(double u){Second++;return new(0,2,0);}
}
