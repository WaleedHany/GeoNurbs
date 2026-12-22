using GeoNurbs.Geometry.Curves.SplineCurves;
using GeoNurbs.Geometry.Surfaces;
using GeoNurbs.Geometry.Vectors;

int checks=0;
void Check(bool value,string message){if(!value)throw new Exception(message);checks++;Console.WriteLine("PASS "+message);}
var section=new NURBSCurve(new(){new(5,-2,0),new(5,-1,2),new(5,2,3),new(5,4,0)},3,new(){1,.7,1.3,1},calculateDerivatives:false);
var path=new NURBSCurve(new(){new(0,0,0),new(10,0,0),new(20,0,0),new(30,0,0)},3,calculateDerivatives:false);
var controls=path.ControlPoints.ToArray();var knots=path.Knots.ToArray();var weights=path.Weights.ToArray();
var sweep=new SweptSurface(section,path);
Check(sweep.MinSectionsNumber==12&&sweep.ControlPoints.Count==16&&sweep.ControlPoints.All(row=>row.Count==4),"source counter produces sixteen cubic path-control rows");
Check(new[]{.125,.25,.5,.75}.All(k=>sweep.KnotsV.Count(v=>v==k)==3)&&sweep.KnotsV.Count==20,"source inserts degree copies while advancing the counter once");
Check(ReferenceEquals(sweep.KnotsU,section.Knots)&&ReferenceEquals(sweep.WeightsU,section.Weights),"source knot and weight list assignments retain their references");
Check(sweep.DegreeU==section.Degree&&sweep.DegreeV==path.Degree,"source section and path degrees are inherited");
Check(Enumerable.Range(0,17).All(i=>Enumerable.Range(0,17).All(j=>sweep.Evaluate(i/16.0,j/16.0)
    .GetDistance(section.Evaluate(i/16.0).Add(new(30*j/16.0,0,0)))<1e-9)),"straight path preserves the entered profile and translates it");
Check(sweep.Weights.All(row=>row.SequenceEqual(section.Weights)),"source tensor-product weights retain rational section weights");
Check(path.ControlPoints.SequenceEqual(controls)&&path.Knots.SequenceEqual(knots)&&path.Weights.SequenceEqual(weights),"refining the path leaves the supplied input unchanged");
Check(sweep.Points.Count==0&&sweep.PrecisePoints.Count==0,"source ignores the returned evaluation grid without storing it");
Check(typeof(SweptSurface).GetConstructors().Single().GetParameters().Length==2,"constructor matches the source's two curve arguments");
Console.WriteLine($"{checks} TypeScript sweep checks passed.");