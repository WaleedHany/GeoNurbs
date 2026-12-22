using GeoNurbs.Geometry.Curves.SplineCurves;
using GeoNurbs.Geometry.Curves;
using GeoNurbs.Geometry.Vectors;
using System.Diagnostics;

static AnalyticCurve Line(Vector3D a, Vector3D b, int count = 100) =>
    new(t => a.Add(b.Subtract(a).Multiply(t)), t => b.Subtract(a), t => Vector3D.Zero, count);
static List<Vector3D> Find(CurveBase a, CurveBase b) {
    var points = new List<Vector3D>();
    var intervals = new List<(int,int,int,int)>();
    bool found = CurveBase.FindIntersectionBySubDivision(a,b,points,1e-6,0,a.Points.Count-1,0,b.Points.Count-1,intervals);
    if (found != (points.Count > 0)) throw new Exception("Incorrect recursive return value");
    if (points.Count != intervals.Count) throw new Exception("Result intervals mismatch");
    return points;
}
int passed = 0;
void Check(string name, bool condition) {
    if (!condition) throw new Exception(name);
    Console.WriteLine("PASS " + name); passed++;
}
var horizontal = Line(new(-1,0,0),new(1,0,0));
var vertical = Line(new(0,-1,0),new(0,1,0));
if (args.Contains("--evaluation-reuse"))
{
    var tangentParabola = new AnalyticCurve(t=>new(2*t-1,(2*t-1)*(2*t-1),0),
        t=>new(2,4*(2*t-1),0),t=>new(0,8,0),100);
// Count evaluations at the initial parameter pair, before any updated parameters.
var countedHorizontal = new CountingCurve(horizontal);
var countedVertical = new CountingCurve(vertical);
var countedCrossing = CurveBase.PreciseIntersection(countedHorizontal,0,100,countedVertical,0,100);
Check("ordinary crossing evaluates each initial point and tangent once",countedCrossing.HasValue
    && countedHorizontal.PointCalls.GetValueOrDefault(.5)==1 && countedVertical.PointCalls.GetValueOrDefault(.5)==1
    && countedHorizontal.TangentCalls.GetValueOrDefault(.5)==1 && countedVertical.TangentCalls.GetValueOrDefault(.5)==1);
var countedParabola = new CountingCurve(tangentParabola);
countedHorizontal = new CountingCurve(horizontal);
var countedContact = CurveBase.PreciseIntersection(countedParabola,0,100,countedHorizontal,0,100);
Check("contact recovery reuses initial points and tangents",countedContact.HasValue
    && countedParabola.PointCalls.GetValueOrDefault(.5)==1 && countedHorizontal.PointCalls.GetValueOrDefault(.5)==1
    && countedParabola.TangentCalls.GetValueOrDefault(.5)==1 && countedHorizontal.TangentCalls.GetValueOrDefault(.5)==1);
    Console.WriteLine($"{passed} evaluation-reuse checks passed.");
    return;
}
Check("crossing and shared-cell duplicate removal", Find(horizontal,vertical).Count==1);
Check("endpoint intersection", Find(horizontal,Line(new(1,0,0),new(1,1,0))).Count==1);
Check("skew near miss", Find(horizontal,Line(new(0,-1,1e-4),new(0,1,1e-4))).Count==0);
Check("parallel separated curves", Find(horizontal,Line(new(-1,.1,0),new(1,.1,0))).Count==0);
Check("tiny overlapping boxes are refined", Find(Line(new(-1e-5,0,0),new(1e-5,0,0)),vertical).Count==1);
var parabola = new AnalyticCurve(t=>new(2*t-1,(2*t-1)*(2*t-1),0),t=>new(2,4*(2*t-1),0),t=>new(0,8,0),100);
Check("multiple intersections in sibling pairs",Find(parabola,Line(new(-1,.25,0),new(1,.25,0))).Count==2);
Check("sampled tangential contact",Find(parabola,horizontal).Count==1);
var near = new AnalyticCurve(t=>new(2*t-1,(2*t-1)*(2*t-1)+1e-4,0),t=>new(2,4*(2*t-1),0),t=>new(0,8,0),100);
Check("tangential near miss rejected",Find(near,horizontal).Count==0);
var constant = new AnalyticCurve(t=>new(0,0,0),t=>Vector3D.Zero,t=>Vector3D.Zero,2);
Check("degenerate tangent terminates",CurveBase.PreciseIntersection(constant,0,2,Line(new(0,1,0),new(0,2,0)),0,100)==null);
Check("refinement remains inside requested intervals",CurveBase.PreciseIntersection(horizontal,0,10,vertical,0,100)==null);
var large1=Line(new(-1e9,0,0),new(1e9,0,0));
var large2=Line(new(0,-1e9,1e-4),new(0,1e9,1e-4));
Check("small parameter changes do not accept separated curves",CurveBase.PreciseIntersection(large1,49,50,large2,49,50)==null);
Check("identical point curves verify gap",Find(constant,constant).Count==1);
Check("swap curve order",Find(vertical,horizontal).Count==1);
// Contacts deliberately fall between the original uniform samples.
const double contactU = .3737;
AnalyticCurve ShiftedParabola(double height = 0) => new(
    t=>new(t,(t-contactU)*(t-contactU)+height,0),
    t=>new(1,2*(t-contactU),0),t=>new(0,2,0),20);
var unitLine = Line(new(0,0,0),new(1,0,0),20);
var offGrid = Find(ShiftedParabola(),unitLine);
Check("off-grid analytic tangency found once and located accurately",offGrid.Count==1 && offGrid[0].GetDistance(new(contactU,0,0))<1e-6);
Check("off-grid tangency is symmetric under curve order",Find(unitLine,ShiftedParabola()).Count==1);
Check("off-grid tangential near miss",Find(ShiftedParabola(1e-5),unitLine).Count==0);
var closeCrossings=Find(ShiftedParabola(-1e-8),unitLine);
Check("two near-tangential crossings inside one sample interval",closeCrossings.Count==2
    && closeCrossings.Any(p=>Math.Abs(p.X-(contactU-.0001))<1e-6)
    && closeCrossings.Any(p=>Math.Abs(p.X-(contactU+.0001))<1e-6));
var reversed = Line(new(1,0,0),new(0,0,0),23);
Check("oppositely oriented tangent contact",Find(ShiftedParabola(),reversed).Count==1);
NURBSCurve Quadratic(double height=0) => new(new(){new(0,contactU*contactU+height,0),
    new(.5,contactU*contactU-contactU+height,0),new(1,(1-contactU)*(1-contactU)+height,0)},2,calculateDerivatives:false);
void Sample(CurveBase curve,int count){curve.Points=Enumerable.Range(0,count+1).Select(k=>curve.Evaluate((double)k/count)).ToList();}
var nurbs=Quadratic();Sample(nurbs,20);
var savedControls=nurbs.ControlPoints.ToArray();var savedKnots=nurbs.Knots.ToArray();var savedWeights=nurbs.Weights.ToArray();
var nurbsContact=Find(nurbs,unitLine);
Check("NURBS control bounds retain contact outside sample AABB",nurbsContact.Count==1 && nurbsContact[0].GetDistance(new(contactU,0,0))<1e-6);
Check("restricted bounds do not mutate curve data",nurbs.ControlPoints.SequenceEqual(savedControls)
    && nurbs.Knots.SequenceEqual(savedKnots)&&nurbs.Weights.SequenceEqual(savedWeights));
var nurbsMiss=Quadratic(1e-5);Sample(nurbsMiss,20);
Check("NURBS tangential near miss",Find(nurbsMiss,unitLine).Count==0);
var circle=new NURBSCurve(new(){new(1,0,0),new(1,1,0),new(0,1,0)},2,new(){1,Math.Sqrt(.5),1},calculateDerivatives:false);
Sample(circle,20);var cp=circle.Evaluate(contactU);var ct=circle.CalculateTangent(contactU).Normalize();
var tangentLine=Line(cp.Subtract(ct.Multiply(.3)),cp.Add(ct.Multiply(.3)),23);
var circleContact=Find(circle,tangentLine);
Check("rational NURBS circle off-grid tangent",circleContact.Count==1 && circleContact[0].GetDistance(cp)<1e-6);
var normal=new Vector3D(cp.X,cp.Y,0).Normalize();
Check("rational circle separated tangent",Find(circle,Line(cp.Add(normal.Multiply(1e-5)).Subtract(ct.Multiply(.3)),
    cp.Add(normal.Multiply(1e-5)).Add(ct.Multiply(.3)),23)).Count==0);
var spatial=new AnalyticCurve(t=>new(t,t,t+(t-contactU)*(t-contactU)),t=>new(1,1,1+2*(t-contactU)),t=>new(0,0,2),20);
Check("spatial off-grid tangency",Find(spatial,Line(new(0,0,0),new(1,1,1),21)).Count==1);
var smallAngle=Line(new(0,-1e-8*contactU,0),new(1,1e-8*(1-contactU),0),20);
Check("nearly parallel straight-line crossing",Find(unitLine,smallAngle).Count==1);
var doubleContact=new AnalyticCurve(t=>{double f=(t-.2737)*(t-.7137);return new(t,f*f,0);},
    t=>{double f=(t-.2737)*(t-.7137);return new(1,2*f*(2*t-.9874),0);},
    t=>{double f=(t-.2737)*(t-.7137);return new(0,2*(Math.Pow(2*t-.9874,2)+2*f),0);},20);
Check("two separate off-grid tangencies",Find(doubleContact,unitLine).Count==2);
var fourthOrder=new AnalyticCurve(t=>new(t,Math.Pow(t-contactU,4),0),
    t=>new(1,4*Math.Pow(t-contactU,3),0),t=>new(0,12*Math.Pow(t-contactU,2),0),20);
var higherContact=Find(fourthOrder,unitLine);
Check("higher-order off-grid contact produces one point",higherContact.Count==1 && Math.Abs(higherContact[0].X-contactU)<1e-5);
var shiftedSpatial=new AnalyticCurve(t=>new(t,t,t+(t-contactU)*(t-contactU)+1e-5),
    t=>new(1,1,1+2*(t-contactU)),t=>new(0,0,2),20);
Check("spatial tangential near miss",Find(shiftedSpatial,Line(new(0,0,0),new(1,1,1),21)).Count==0);
var multiSpan=new NURBSCurve(new(){new(0,0,0),new(.1,.7,.2),new(.3,-.8,.3),new(.6,.9,-.4),new(.8,-.6,.2),new(1,0,0)},
    3,new(){1,.7,1.4,.8,1.1,1},new(){0,0,0,0,.3,.7,1,1,1,1},calculateDerivatives:false);
// Independently check enclosure against dense evaluations, including intervals crossing knots.
var boundMethod=typeof(CurveBase).GetMethod("TryGetRestrictedCurveControlBounds",System.Reflection.BindingFlags.NonPublic|System.Reflection.BindingFlags.Static)!;
bool Encloses(NURBSCurve curve){
    for(int k=0;k<17;k++){
        double lo=k/17.0,hi=(k+1)/17.0;
        object?[] args={curve,lo,hi,null,1e-6};
        if(!(bool)boundMethod.Invoke(null,args)!)return false;
        object box=args[3]!;var type=box.GetType();
        var min=(Vector3D)type.GetProperty("Min")!.GetValue(box)!;
        var max=(Vector3D)type.GetProperty("Max")!.GetValue(box)!;
        for(int j=0;j<=100;j++){
            var p=curve.Evaluate(lo+(hi-lo)*j/100);
            if(p.X<min.X-1e-12||p.Y<min.Y-1e-12||p.Z<min.Z-1e-12||p.X>max.X+1e-12||p.Y>max.Y+1e-12||p.Z>max.Z+1e-12)return false;
        }
    }return true;
}
Check("restricted rational bounds enclose dense circle evaluations",Encloses(circle));
Check("restricted multi-span weighted bounds enclose dense evaluations",Encloses(multiSpan));
var endpointPair=new AnalyticCurve(t=>new(t,(t-.35)*(t-.3502),0),
    t=>new(1,2*t-.7002,0),t=>new(0,2,0),20);
Check("endpoint root does not hide a nearby crossing",Find(endpointPair,unitLine).Count==2);
var knotCurve=Quadratic();var q=knotCurve.ControlPoints;double inserted=contactU;
knotCurve.ControlPoints=new(){q[0],q[0].Multiply(1-inserted).Add(q[1].Multiply(inserted)),
    q[1].Multiply(1-inserted).Add(q[2].Multiply(inserted)),q[2]};
knotCurve.Weights=new(){1,1,1,1};knotCurve.Knots=new(){0,0,0,inserted,1,1,1};Sample(knotCurve,21);
Check("off-grid NURBS contact on an internal knot",Find(knotCurve,unitLine).Count==1);
Check("sub-tolerance separated tangential curves are not accepted",Find(ShiftedParabola(1e-9),unitLine).Count==0);
var extremelyShallow=Line(new(0,-1e-13*contactU,0),new(1,1e-13*(1-contactU),0),20);
Check("rank-deficient shallow crossing is localized once",Find(unitLine,extremelyShallow).Count==1);
Console.WriteLine($"{passed} checks passed.");
// Measure both implementations on the same non-tangential, two-intersection fixture.
var other=Line(new(-1,.25,0),new(1,.25,0));
List<Vector3D> OldFind() {
    var result=new List<Vector3D>();
    Legacy.FindIntersectionBySubDivision(parabola,other,result,1e-6,0,100,0,100,new()); return result;
}
for(int i=0;i<20;i++){Find(parabola,other);OldFind();}
var oldTimes=new List<double>();var newTimes=new List<double>();
for(int batch=0;batch<9;batch++) {
    double Measure(Func<List<Vector3D>> action){var watch=Stopwatch.StartNew();for(int k=0;k<100;k++)action();return watch.Elapsed.TotalMilliseconds/100;}
    if(batch%2==0){oldTimes.Add(Measure(OldFind));newTimes.Add(Measure(()=>Find(parabola,other)));}
    else{newTimes.Add(Measure(()=>Find(parabola,other)));oldTimes.Add(Measure(OldFind));}
}
oldTimes.Sort();newTimes.Sort();
Console.WriteLine($"Two-crossing fixture: old {oldTimes[4]:F4} ms, new {newTimes[4]:F4} ms per call (median of 9 batches of 100). Results: old {OldFind().Count}, new {Find(parabola,other).Count}.");

List<Vector3D> Before(CurveBase a,CurveBase b){var result=new List<Vector3D>();
    BeforeTangency.FindIntersectionBySubDivision(a,b,result,1e-6,0,a.Points.Count-1,0,b.Points.Count-1,new());return result;}
void Compare(string name,CurveBase a,CurveBase b){
    for(int k=0;k<10;k++){Before(a,b);Find(a,b);}
    var previous=new List<double>();var current=new List<double>();
    double Time(Func<List<Vector3D>> action){var sw=Stopwatch.StartNew();for(int k=0;k<50;k++)action();return sw.Elapsed.TotalMilliseconds/50;}
    for(int k=0;k<9;k++){
        if(k%2==0){previous.Add(Time(()=>Before(a,b)));current.Add(Time(()=>Find(a,b)));}
        else{current.Add(Time(()=>Find(a,b)));previous.Add(Time(()=>Before(a,b)));}
    }previous.Sort();current.Sort();
    Console.WriteLine($"{name}: previous stage {previous[4]:F4} ms ({Before(a,b).Count} results), tangency recovery {current[4]:F4} ms ({Find(a,b).Count} results).");
}
Compare("Ordinary two crossings",parabola,other);
Compare("Off-grid NURBS contact",nurbs,unitLine);
Compare("Rational circle tangent",circle,tangentLine);
Compare("Two near-tangential crossings",ShiftedParabola(-1e-8),unitLine);

sealed class AnalyticCurve : CurveBase {
    readonly Func<double,Vector3D> point,tangent,second;
    public AnalyticCurve(Func<double,Vector3D> p,Func<double,Vector3D> d,Func<double,Vector3D> dd,int count){point=p;tangent=d;second=dd;for(int i=0;i<=count;i++)Points.Add(p((double)i/count));}
    public override Vector3D Evaluate(double t)=>point(t);
    public override Vector3D CalculateTangent(double t)=>tangent(t);
    public override Vector3D CalculateSecondDerivative(double t)=>second(t);
}

sealed class CountingCurve : CurveBase {
    readonly CurveBase curve;
    public Dictionary<double,int> PointCalls { get; } = new();
    public Dictionary<double,int> TangentCalls { get; } = new();
    public CountingCurve(CurveBase source){curve=source;Points=source.Points;}
    public override Vector3D Evaluate(double u){PointCalls[u]=PointCalls.GetValueOrDefault(u)+1;return curve.Evaluate(u);}
    public override Vector3D CalculateTangent(double u){TangentCalls[u]=TangentCalls.GetValueOrDefault(u)+1;return curve.CalculateTangent(u);}
    public override Vector3D CalculateSecondDerivative(double u)=>curve.CalculateSecondDerivative(u);
}
