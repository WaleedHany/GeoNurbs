using GeoNurbs.Geometry.Vectors;

namespace GeoNurbs.Geometry.Curves;

/// <summary>Position and parameter derivatives at one curve parameter. Contains no cache.</summary>
/// <remarks>Tangent is C'(u), not a unit vector. SecondDerivative is zero when only First order is requested.</remarks>
public readonly record struct CurvePointEvaluation(
    Vector3D Point, Vector3D Tangent, Vector3D SecondDerivative);
