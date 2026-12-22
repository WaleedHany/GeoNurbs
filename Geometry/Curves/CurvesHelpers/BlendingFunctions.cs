using Math = System.Math;
namespace GeoNurbs.Geometry.Curves.CurvesHelpers;

public static class BlendingFunctions
{
  /// <summary>
  /// Bernstein basis function for Bezier curves.
  /// </summary>
  /// <param name="i">Itteration</param>
  /// <param name="n">Number of control points</param>
  /// <param name="t">Time parameter, between 0 and 1</param>
  /// <returns>  
  /// Bases coefficient for Bezier curves and patch surfaces
  /// </returns>
  public static double BernsteinBasis(int i, int n, double t)
  {
    double coefficient = BinomialCoefficient(n, i);
    return coefficient * Math.Pow(1 - t, n - i) * Math.Pow(t, i);
  }

  public static double BinomialCoefficient(int n, int k) => Factorial(n) / (Factorial(k) * Factorial(n - k));

  public static double Factorial(int value)
  {
    if (value == 0 || value == 1) return 1;
    double result = 1;
    for (int i = 2; i <= value; i++) result *= i;
    return result;
  }
  /// <summary>
  /// Cox De Boor basis function for B-splines, recursively defined.
  /// </summary>
  /// <param name="i">Itteration</param>
  /// <param name="k">Degree</param>
  /// <param name="t">Time parameter, between 0 and 1</param>
  /// <param name="knots">List of knots</param>
  /// <returns>
  /// Bases coefficient for Splinres and NURBS curves of surfaces
  /// </returns>
  /// <remarks>
  /// References: 
  /// The NURBS Book, Piegl & Tiller, 2nd Edition, Section A2.1–A2.3.
  /// 3-D Computer Graphics - A Mathematical Introduction with OpenGL. Section IX.5 The de Boor algorithm
  /// </remarks>
  public static double CoxDeBoorBasisFunction(int i, int k, double t, IReadOnlyList<double> knots)
  {
    if (k == 0) 
      return t >= knots[i] && t < knots[i + 1] ? 1 : 0;
    double denom1 = knots[i + k] - knots[i];
    double denom2 = knots[i + k + 1] - knots[i + 1];
    double term1 = denom1 != 0
        ? (t - knots[i]) / denom1 * CoxDeBoorBasisFunction(i, k - 1, t, knots) : 0;
    double term2 = denom2 != 0
        ? (knots[i + k + 1] - t) / denom2 * CoxDeBoorBasisFunction(i + 1, k - 1, t, knots) : 0;
    return term1 + term2;
  }
}