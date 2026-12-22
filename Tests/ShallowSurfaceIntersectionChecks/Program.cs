using GeoNurbs.Geometry.Surfaces;
using GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections.Marching;
using GeoNurbs.Geometry.Vectors;
using System.Reflection;
int checks=0;
var plane=new NURBSsurface(new(){new(){new(-1,-1,0),new(1,-1,0)},new(){new(-1,1,0),new(1,1,0)}},1,1);
plane.Points=plane.EvaluateUniformGrid(40,40);
foreach(double slope in new[]{1e-3,1e-5,1e-7,1e-9})
{
 var tilted=new NURBSsurface(new(){new(){new(-1,-1,-slope),new(1,-1,-slope)},new(){new(-1,1,slope),new(1,1,slope)}},1,1);
 tilted.Points=tilted.EvaluateUniformGrid(40,40);
 var result=SurfaceBase.FindSurfaceIntersections(tilted,plane);
 if(result.Count!=1||result[0].Curve is null||result[0].Termination!=MarchingTermination.Boundary)throw new Exception($"Expected one complete shallow crossing, slope {slope:G}: {result.Count}");checks++;
 if(result[0].Points.Any(p=>Math.Abs(p.Point.Y)>1e-6||tilted.Evaluate(p.U1,p.V1).GetDistance(plane.Evaluate(p.U2,p.V2))>1e-7))throw new Exception("Offset shallow crossing");checks++;
 if(result[0].Points.Min(p=>p.Point.X)>-.999999||result[0].Points.Max(p=>p.Point.X)<.999999)throw new Exception("Shallow crossing missed an endpoint");checks++;
 // A tiny residual at y=.075 must not stop correction before reaching y=0.
 var corrector=typeof(SurfaceBase).GetMethod("CorrectMarchOnConstraintPlane",BindingFlags.NonPublic|BindingFlags.Static)!;
 var q=new[]{.5,.5375,.5,.5375};object?[] arguments={tilted,plane,q,new Vector3D(0,.075,0),Vector3D.XDirection,0d,new MarchingSettings(),0,true};
 if(!(bool)corrector.Invoke(null,arguments)!||Math.Abs(tilted.Evaluate(q[0],q[1]).Y)>1e-6)throw new Exception("Small residual bypassed transverse correction");checks++;
 Console.WriteLine($"PASS slope {slope:G}: one localized boundary-to-boundary curve");
}
// Two separate roots of y^2-offset^2 must not be merged by the convergence test.
foreach(double offset in new[]{.01,2e-5})
{
 double[] z={1-offset*offset,-1-offset*offset,1-offset*offset};
 var twoBranches=new NURBSsurface(Enumerable.Range(0,3).Select(v=>Enumerable.Range(0,2).Select(u=>new Vector3D(2*u-1,v-1,z[v])).ToList()).ToList(),1,2);
 var all=new List<MarchingCurvePoints>();
 foreach(double sign in new[]{-1d,1d}){
  var traces=SurfaceBase.MarchingBranches(twoBranches,plane,.5,(sign*offset+1)/2,.5,(sign*offset+1)/2);
  if(traces.Count!=1||traces[0].Termination!=MarchingTermination.Boundary||traces[0].Points.Any(p=>Math.Abs(p.Point.Y-sign*offset)>1e-6))throw new Exception("Nearby branch was lost or switched");checks++;all.AddRange(traces);
 }
 if(Math.Abs(all[0].Points[0].Point.Y-all[1].Points[0].Point.Y)<offset)throw new Exception("Nearby branches merged");checks++;
 if(offset==.01){twoBranches.Points=twoBranches.EvaluateUniformGrid(40,40);var found=SurfaceBase.FindSurfaceIntersections(twoBranches,plane);if(found.Count(r=>r.Curve is not null)!=2)throw new Exception("Discovery lost one of the two nearby branches");checks++;}
 Console.WriteLine($"PASS nearby branches at y=+/-{offset:G}");
}
// At y = +/-0.05 the first full Newton step for y^2 - 0.09 reaches +/-0.925.
// Both that step and its half increase the gap. Backtracking must stay on the same branch.
double[] levels = { .91, -1.09, .91 };
var bowl = new NURBSsurface(Enumerable.Range(0,3).Select(v =>
    Enumerable.Range(0,2).Select(u => new Vector3D(2*u-1,v-1,levels[v])).ToList()).ToList(),1,2);
bowl.Points = bowl.EvaluateUniformGrid(40,40);
foreach (int sign in new[] { -1, 1 })
{
  int startV = 19 + sign;
  var hit = SurfaceBase.PreciseIntersection(bowl, 19, startV, 21, startV + 2,
      plane, 19, startV, 21, startV + 2);
  if (hit is null || Math.Abs(hit.Point.Y - sign * .3) > 1e-7 ||
      bowl.Evaluate(hit.U1,hit.V1).GetDistance(plane.Evaluate(hit.U2,hit.V2)) > 1e-8)
    throw new Exception("Backtracking lost the expected crossing");
  checks++;
}
double[] coefficients={1d,-1d,1d};
var tangent=new NURBSsurface(Enumerable.Range(0,3).Select(v=>Enumerable.Range(0,2).Select(u=>new Vector3D(2*u-1,v-1,coefficients[v])).ToList()).ToList(),1,2);tangent.Points=tangent.EvaluateUniformGrid(40,40);
var tangentialResult=SurfaceBase.FindSurfaceIntersections(tangent,plane);
if(tangentialResult.Count!=1||tangentialResult[0].Curve is null||tangentialResult[0].Termination!=MarchingTermination.Boundary)throw new Exception("Tangential line changed");checks++;
if(SurfaceBase.ClassifyTangency(tangent,plane,.5,.5,.5,.5).Kind!=GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections.TangencyClassification.RepeatedDirection)throw new Exception("Tangency classification changed");checks++;
// A repeated knot with C0 continuity must be a grid line even with a two-cell budget.
var profileX = new[] { -1d, -.75, -.5, .25, 1 };
var sheet = new NURBSsurface(new[] { -1d, 1 }.Select(y =>
    profileX.Select(x => new Vector3D(x, y, x)).ToList()).ToList(), 2, 1,
    knotsU: new() { 0, 0, 0, .13, .13, 1, 1, 1 });
sheet.Points = sheet.EvaluateIntersectionGrid(2, 4);
if (sheet.Points[1][2].GetDistance(sheet.Evaluate(.13, .5)) > 1e-12)
  throw new Exception("Missing repeated knot in intersection grid");
var crossing = SurfaceBase.FindSurfaceIntersections(sheet, plane);
if (crossing.Count != 1 || crossing[0].Curve is null || crossing[0].Points.Any(p =>
    Math.Abs(p.Point.X) > 1e-7 || sheet.Evaluate(p.U1, p.V1).GetDistance(p.Point) > 1e-7))
  throw new Exception("Nonuniform grid lost the crossing or returned incorrect UV parameters");
checks += 2;
AppContext.SetSwitch("Geometry.UseUniformIntersectionGrid", true);
try
{
  var uniform = sheet.EvaluateIntersectionGrid(2, 4);
  if (uniform[1][2].GetDistance(sheet.Evaluate(.5, .5)) > 1e-12)
    throw new Exception("Uniform intersection grid rollback failed");
  checks++;
}
finally { AppContext.SetSwitch("Geometry.UseUniformIntersectionGrid", false); }
// z = (y - .5) * ((x - cx)^2 + (y - cy)^2 - r^2) intersects z=0 in a line
// and a circle smaller than one grid cell. Test both surface orders and a cell-centred loop.
plane.Points = plane.EvaluateIntersectionGrid(40, 40);
foreach (var (cx, cy) in new[] { (.013, -.017), (.025, -.025) })
{
  const double radius = .008;
  double[] xSquared = { 1 + 2*cx + cx*cx, -1 + cx*cx, 1 - 2*cx + cx*cx };
  double[] ySquared = { 1 + 2*cy + cy*cy, -1 + cy*cy, 1 - 2*cy + cy*cy };
  var net = new List<List<Vector3D>>();
  for (int j = 0; j < 4; j++)
  {
    var row = new List<Vector3D>();
    for (int i = 0; i < 3; i++)
    {
      double z = 0;
      if (j < 3) z -= (3 - j) / 3d * 1.5 * (xSquared[i] + ySquared[j] - radius * radius);
      if (j > 0) z += j / 3d * .5 * (xSquared[i] + ySquared[j - 1] - radius * radius);
      row.Add(new(i - 1, 2 * j / 3d - 1, z));
    }
    net.Add(row);
  }
  var mixed = new NURBSsurface(net, 2, 3);
  mixed.Points = mixed.EvaluateIntersectionGrid(40, 40);
  foreach (bool reverse in new[] { false, true })
  {
    var branches = SurfaceBase.FindSurfaceIntersections(reverse ? plane : mixed, reverse ? mixed : plane);
    if (branches.Count != 2 || branches.Count(t => t.Termination == MarchingTermination.Boundary) != 1 ||
        branches.Single(t => t.IsClosedLoop).Points.Any(p =>
            Math.Abs(p.Point.GetDistance(new Vector3D(cx, cy, 0)) - radius) > 1e-7))
      throw new Exception("Expected one boundary line and a disconnected closed circle");
    checks++;
  }
}

// Compare with the same predictor steps and no extra interpolating samples.
double[] squares = { 1, -1, 1 };
var circleSurface = new NURBSsurface(Enumerable.Range(0, 3).Select(j => Enumerable.Range(0, 3)
    .Select(i => new Vector3D(i - 1, j - 1, squares[i] + squares[j] - .25)).ToList()).ToList(), 2, 2);
circleSurface.Points = circleSurface.EvaluateIntersectionGrid(40, 40);
var errors = new List<double>();
foreach (double tolerance in new[] { 0d, new MarchingSettings().InterpolationTolerance })
{
  var circle = SurfaceBase.FindSurfaceIntersections(circleSurface, plane,
      new MarchingSettings { InterpolationTolerance = tolerance }).Single();
  if (!circle.IsClosedLoop || circle.Curve == null) throw new Exception("Expected a closed circle");
  errors.Add(Enumerable.Range(0, 2049).Max(i => Math.Abs(circle.Curve.Evaluate(i / 2048d).Norm() - .5)));
}
if (errors[1] >= errors[0] || errors[1] > 1e-5) throw new Exception($"Circle errors: {string.Join(", ", errors)}");
checks++;
Console.WriteLine($"{checks} shallow-crossing and nearby-branch checks passed.");
