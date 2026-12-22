using GeoNurbs.Geometry.Vectors;

namespace GeoNurbs.Geometry.Surfaces;

/// <summary>Position and derivatives at one UV pair. Second partials are populated only for Second order.</summary>
/// <remarks>
/// Normal is the unnormalized TangentU cross TangentV, calculated when read.
/// It is not stored separately, so position/derivative-only callers avoid that work and an extra vector copy.
/// CalculateNormal remains responsible for each surface's existing inward boundary clamp.
/// </remarks>
public readonly record struct SurfacePointEvaluation(
    Vector3D Point,
    Vector3D TangentU,
    Vector3D TangentV,
    Vector3D DerivativeUU,
    Vector3D DerivativeUV,
    Vector3D DerivativeVV)
{
  public Vector3D Normal => TangentU.CrossProduct(TangentV);
}
