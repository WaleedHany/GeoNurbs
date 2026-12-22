using GeoNurbs.Geometry.Curves;
using GeoNurbs.Geometry.Curves.SplineCurves;
using GeoNurbs.Geometry.Curves.BezierCurves;
using GeoNurbs.Geometry.Curves.CurvesHelpers;
using GeoNurbs.Geometry.Vectors;
using System.Text.Json;
using System.Text.Json.Serialization;
public static class CurveEvaluationCases
{
 public static readonly JsonSerializerOptions Json = new(){NumberHandling=JsonNumberHandling.AllowNamedFloatingPointLiterals};
 public static List<(string Name,CurveBase Curve)> Create()
 {
  var cases=new List<(string,CurveBase)>();
  for(int degree=0;degree<=5;degree++){
   int count=degree==0?1:degree+3;
   var controls=Enumerable.Range(0,count).Select(i=>new Vector3D(i*.3,Math.Sin(i*.7),Math.Cos(i*.4))).ToList();
   var knots=Enumerable.Repeat(0d,degree+1).Concat(Enumerable.Range(1,count-degree-1).Select(i=>(double)i/(count-degree))).Concat(Enumerable.Repeat(1d,degree+1)).ToList();
   foreach(bool rational in new[]{false,true})cases.Add(($"NURBS-{degree}-{rational}",new NURBSCurve(controls,degree,controls.Select((_,i)=>rational?.7+.2*i:1d).ToList(),knots,false)));
  }
  cases.Add(("repeated-knot",new NURBSCurve(Enumerable.Range(0,6).Select(i=>new Vector3D(i,Math.Sin(i),0)).ToList(),2,knots:new(){0,0,0,.5,.5,.5,1,1,1},calculateDerivatives:false)));
  cases.Add(("nonunit-domain",new NURBSCurve(new(){new(0,0,0),new(1,3,1),new(3,1,0)},2,new(){1,.7,2},new(){2,2,2,5,5,5},false)));
  cases.Add(("zero-weights",new NURBSCurve(new(){new(0,0,0),new(1,2,0),new(2,0,0)},2,new(){0,0,0},new(){0,0,0,1,1,1},false)));
  var points=new List<Vector3D>{new(0,0,0),new(.2,2,1),new(1,1,0),new(2,3,-1),new(4,0,2),new(5,2,0)};
  cases.Add(("nurbs-frames",new NURBSCurve(points,3)));
  cases.Add(("weighted-nurbs-frames",new NURBSCurve(points,3,new(){1,.7,1.3,.8,2,1})));
  cases.Add(("general-bezier",new GeneralBezierCurve(points)));
  cases.Add(("linear-bezier",new GeneralBezierCurve(points.Take(2).ToList())));
  cases.Add(("cubic-bezier",new CubicBezierCurve(points.Take(4).ToList())));
  cases.Add(("catmull-rom",new CatmullRomInterpolationCurve(points)));
  foreach(var parameterization in Enum.GetValues<Parameterization>()){
   cases.Add(($"bessel-{parameterization}",new BesselOverInterpolationCurve(points,parameterization)));
   cases.Add(($"general-interpolation-{parameterization}",GeneralBspLineInterpolationCurve.InterpolatePositions(points,3,parameterization)));
   var cubic=new CubicBspLineInterpolationCurve(points,parameterization);
   cases.Add(($"cubic-interpolation-{parameterization}",cubic));
   var weightedCubic=new CubicBspLineInterpolationCurve(points,parameterization);
   weightedCubic.Weights=weightedCubic.Weights.Select((_,i)=>1+.1*i).ToList();
   cases.Add(($"mixed-cubic-{parameterization}",weightedCubic));
  }
  cases.Add(("circular-arc",new CircularArc(Vector3D.Zero,new(2,0,0),new(0,3,0),0,1.5*Math.PI)));
  cases.Add(("custom-nurbs",new CustomNurbsCurve()));
  cases.Add(("custom-bezier",new CustomBezierCurve()));
  return cases;
 }
 public static IEnumerable<double> Parameters(CurveBase curve)
 {
  var values=new List<double>{-.25,-0d,0,Math.BitIncrement(0),1e-15,.123,.5,.731,1-1e-15,Math.BitDecrement(1),1,1.25,double.NaN,double.NegativeInfinity,double.PositiveInfinity};
  if(curve is NURBSCurveBase n)values.AddRange(n.Knots.Distinct().SelectMany(u=>new[]{Math.BitDecrement(u),u,Math.BitIncrement(u)}));
  else if(curve.Knots.Count>0)values.AddRange(curve.Knots.SelectMany(u=>new[]{Math.BitDecrement(u),u,Math.BitIncrement(u)}));
  return values;
 }
 public static object Capture(CurveBase curve,double parameter,int order,bool combined)
 {
  try{
   Vector3D point,tangent,second;
#if AFTER
   if(combined){var value=curve.EvaluatePointAndDerivatives(parameter,(CurveDerivativeOrder)order);point=value.Point;tangent=value.Tangent;second=value.SecondDerivative;}
   else
#endif
   {point=curve.Evaluate(parameter);tangent=curve.CalculateTangent(parameter);second=order==2?curve.CalculateSecondDerivative(parameter):Vector3D.Zero;}
   return new {Error=(string?)null,Values=new[]{point,tangent,second}.Select(v=>new[]{v.X,v.Y,v.Z}).ToArray()};
  }catch(Exception ex){return new {Error=ex.GetType().FullName,Values=(double[][]?)null};}
 }
 public static string Golden()
 {
  var rows=new List<object>();
  foreach(var(name,curve) in Create())foreach(double u in Parameters(curve))foreach(int order in new[]{1,2}){
#if AFTER
   var value=Capture(curve,u,order,true);
#else
   var value=Capture(curve,u,order,false);
#endif
   object? frame=null;
   if(curve.BaseNormals.Count>0 && double.IsFinite(u) && u>=0 && u<=1){
    try{var f=curve.GetNormal(u);frame=new[]{f.Tangent,f.Normal,f.BNormal}.Select(v=>new[]{v.X,v.Y,v.Z}).ToArray();}
    catch(Exception e){frame=e.GetType().FullName;}
   }
   rows.Add(new{Name=name,U=u,Order=order,Value=value,Frame=frame});
  }
  return JsonSerializer.Serialize(rows,Json);
 }
}
sealed class CustomNurbsCurve:NURBSCurve
{
 public CustomNurbsCurve():base(new(){new(0,0,0),new(1,2,0),new(2,0,1)},2,calculateDerivatives:false){}
 public override Vector3D Evaluate(double u)=>base.Evaluate(u).Add(new(1,0,0));
 public override Vector3D CalculateTangent(double u)=>base.CalculateTangent(u).Multiply(2);
 public override Vector3D CalculateSecondDerivative(double u)=>base.CalculateSecondDerivative(u).Multiply(3);
}
sealed class CustomBezierCurve:GeneralBezierCurve
{
 public CustomBezierCurve():base(new(){new(0,0,0),new(1,2,0),new(2,0,1)}){}
 public override Vector3D Evaluate(double u)=>base.Evaluate(u).Add(new(1,0,0));
 public override Vector3D CalculateTangent(double u)=>base.CalculateTangent(u).Multiply(2);
 public override Vector3D CalculateSecondDerivative(double u)=>base.CalculateSecondDerivative(u).Multiply(3);
}
