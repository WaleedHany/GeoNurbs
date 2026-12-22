using GeoNurbs.Geometry.Vectors;

namespace GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections;
public sealed record TangencyAnalysis(TangencyClassification Kind, IReadOnlyList<Vector3D> Directions);
/// <summary>
/// Describes the local intersection behavior of two surfaces.</summary>
/// <remarks>
/// Reference: Patrikalakis, Maekawa and Cho,
/// Shape Interrogation for Computer Aided Design and Manufacturing.
/// Section 6.3.1, Equation (6.23), gives the regular intersection tangent:
/// https://web.mit.edu/hyperbook/Patrikalakis-Maekawa-Cho/node118.html
/// Section 6.4.1, Equations (6.64) to (6.67) and the four cases following them,
/// describes isolated contact, a double-root direction, crossing branches
/// and higher-order contact:
/// https://web.mit.edu/hyperbook/Patrikalakis-Maekawa-Cho/node123.html
/// These enum names are implementation choices, not names of an enum in the book.
/// Inconclusive also covers numerical uncertainty; Degenerate is an implementation status.
/// Classification is local and does not establish the complete intersection topology.
/// </remarks>
public enum TangencyClassification
{
  /// <summary>
  /// Nonparallel surface normals give a tangent along their cross product.
  /// </summary>
  Regular,
  /// <summary>
  /// At tangential contact, two distinct roots give two tangent lines for crossing branches.
  /// Ordinary transversal intersections are classified as Regular.
  /// </summary>
  Crossing,
  /// <summary>
  /// The curvature equation has no real tangent direction, indicating isolated contact.
  /// </summary>
  IsolatedContact,
  /// <summary>
  /// One double root of the curvature equation,
  /// both solutions describe the same tangent line for a tangential intersection.
  /// </summary>
  RepeatedDirection,
  /// <summary>
  /// The quadratic test cannot decide, including higher-order contact or numerical uncertainty.
  /// </summary>
  Inconclusive,
  /// <summary>
  /// Normals, derivatives or parameter calculations are unusable for classification.
  /// </summary>
  Degenerate
}