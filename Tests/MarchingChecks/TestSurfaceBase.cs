// Isolated harness: the rest of Geometry currently has unresolved dependencies.
// The numerical implementation and vector types are linked from production.
using GeoNurbs.Geometry.Vectors;
namespace GeoNurbs.Geometry.Surfaces;
public abstract partial class SurfaceBase
{
    public abstract Vector3D Evaluate(double u,double v);
    public abstract Vector3D PartialDerivativeInU(double u,double v);
    public abstract Vector3D PartialDerivativeInV(double u,double v);
    public abstract Vector3D PartialDerivativeInUV(double u,double v);
    public abstract Vector3D SecondPartialDerivativeInU(double u,double v);
    public abstract Vector3D SecondPartialDerivativeInV(double u,double v);
    public virtual (Vector3D Normal,Vector3D TangentU,Vector3D TangentV) CalculateNormal(double u,double v)
    {
        u=System.Math.Clamp(u,1e-15,1-1e-15);v=System.Math.Clamp(v,1e-15,1-1e-15);
        var a=PartialDerivativeInU(u,v);var b=PartialDerivativeInV(u,v);
        return(a.CrossProduct(b),a,b);
    }
}
public sealed class MarchingOptions { public bool Value {get;set;}=true; }
public sealed class MarchingPoint
{
    public double U1,V1,U2,V2;
    public Vector3D Point,Tangent,Du1,Dv1,Du2,Dv2;
    public MarchingPoint(SurfaceBase s1,SurfaceBase s2,double u1,double v1,double u2,double v2,
        Vector3D du1,Vector3D dv1,Vector3D du2,Vector3D dv2,Vector3D point,Vector3D tangent)
    {U1=u1;V1=v1;U2=u2;V2=v2;Du1=du1;Dv1=dv1;Du2=du2;Dv2=dv2;Point=point;Tangent=tangent;}
}
