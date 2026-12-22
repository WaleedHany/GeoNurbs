namespace GeoNurbs.Geometry.Curves.CurvesHelpers;
/// <summary>
/// Finds a B-spline knot span and evaluates its local basis functions and derivatives without recursion.
/// </summary>
/// <remarks>
/// Reference: Les Piegl and Wayne Tiller, The NURBS Book, second edition,
/// Chapter 2, Section 2.5, "Computational Algorithms": 
/// A2.1 (FindSpan), p. 68;
/// A2.2 (BasisFuns), p. 70; 
/// A2.3 (DersBasisFuns), pp. 72-73.
/// These are polynomial B-spline basis values, callers apply control points and rational weights.
/// Usage of these methods must supply valid knot vectors, degrees, spans and buffer sizes,
/// inputs are not validated here.
/// </remarks>
internal static class SplineBasis
{
  /// <summary>
  /// Finds the index i of the knot interval containing the parameter u.
  /// </summary>
  /// <param name="u">Finite parameter u, normally within the active domain [U[p], U[n+1]].</param>
  /// <param name="knots">Valid nondecreasing knot vector U, with n = knots.Count - degree - 2.</param>
  /// <param name="degree">Nonnegative B-spline degree.</param>
  /// <returns>
  /// Span i such that U[i] = u, U[i+1] within the active domain.
  /// At the upper endpoint U[n+1], returns n. Interior repeated knots select the right-hand span.
  /// Outside the domain, returns p or n without changing the supplied parameter.
  /// </returns>
  /// <remarks>
  /// The NURBS Book, second edition, Section 2.5, Algorithm A2.1 (FindSpan), p. 68.
  /// This upper-bound binary search is an adaptation of A2.1. The book handles u == U[n+1];
  /// this implementation also guards values beyond either domain endpoint.
  /// </remarks>
  internal static int FindSpan(double u, IReadOnlyList<double> knots, int degree)
  {
    int last = knots.Count - degree - 2;
    if (u >= knots[last + 1]) return last;
    if (u < knots[degree]) return degree;
    int low = degree, high = last + 1;
    // Upper bound gives the right-hand span at interior repeated knots.
    while (high - low > 1)
    {
      int mid = low + (high - low) / 2;
      if (u < knots[mid]) high = mid;
      else low = mid;
    }
    return low;
  }

  /// <summary>
  /// Divides a recurrence term by a knot interval, returning zero when that interval is zero.
  /// </summary>
  private static double Divide(double value, double interval) => interval == 0 ? 0 : value / interval;

  /// <summary>
  /// Writes the degree + 1 local basis values and their requested parameter derivatives into a flat buffer.
  /// </summary>
  /// <param name="span">Knot span i, normally obtained from FindSpan for this parameter, vector and degree.</param>
  /// <param name="parameter">Finite parameter u at which the basis is evaluated, it is not clamped here.</param>
  /// <param name="knots">Valid nondecreasing knot vector U.</param>
  /// <param name="degree">Nonnegative B-spline degree p.</param>
  /// <param name="order">Highest requested derivative order, at least zero. Zero requests basis values only.</param>
  /// <param name="result">
  /// Writable buffer with at least (order+1)*(degree+1) entries. Entry
  /// result[k * (degree+1)+j] holds the kth derivative of N[span-degree+j,degree](u),
  /// for j from 0 through degree. Row zero holds basis values. Derivative rows above the degree are zero.
  /// The whole supplied buffer is cleared before writing.
  /// </param>
  /// <remarks>
  /// The NURBS Book, Section 2.5: order zero follows Algorithm A2.2 (BasisFuns), p. 70; 
  /// positive orders follow Algorithm A2.3 (DersBasisFuns), pp. 72-73.
  /// A2.3's ders[k][j] and ndu[row][column] are stored as one-dimensional arrays here.
  /// A2.3 assumes the requested order does not exceed p; this implementation computes through
  /// min(order,p) and leaves higher derivative rows zero. Derivatives are with respect to u,
  /// not arc length. At a knot where a derivative is discontinuous, the chosen span determines its side.
  /// </remarks>
  internal static void Evaluate(int span, double parameter, IReadOnlyList<double> knots, int degree,
      int order, Span<double> result)
  {
    int width = degree + 1;
    result.Clear();
    Span<double> left = width <= 32 ? stackalloc double[width] : new double[width];
    Span<double> right = width <= 32 ? stackalloc double[width] : new double[width];
    if (order == 0)
    {
      // A2.2: build the local degree-p basis from the degree-zero value.
      result[0] = 1;
      for (int j = 1; j <= degree; j++)
      {
        left[j] = parameter - knots[span + 1 - j];
        right[j] = knots[span + j] - parameter;
        double saved = 0;
        for (int r = 0; r < j; r++)
        {
          double term = Divide(result[r], right[r + 1] + left[j - r]);
          result[r] = saved + right[r + 1] * term;
          saved = left[j - r] * term;
        }
        result[j] = saved;
      }
      return;
    }
    int derivativeOrder = System.Math.Min(order, degree);
    // A2.3; knot differences below the diagonal, basis values on and above it.
    Span<double> table = width <= 16 ? stackalloc double[width * width] : new double[width * width];
    table[0] = 1;
    for (int j = 1; j <= degree; j++)
    {
      left[j] = parameter - knots[span + 1 - j];
      right[j] = knots[span + j] - parameter;
      double saved = 0;
      for (int r = 0; r < j; r++)
      {
        double interval = right[r + 1] + left[j - r];
        table[j * width + r] = interval;
        double term = Divide(table[r * width + j - 1], interval);
        table[r * width + j] = saved + right[r + 1] * term;
        saved = left[j - r] * term;
      }
      table[j * width + j] = saved;
    }
    // The degree-p column becomes ders[0][j], the basis-value row.
    for (int j = 0; j < width; j++) result[j] = table[j * width + degree];

    Span<double> a = width <= 32 ? stackalloc double[2 * width] : new double[2 * width];
    for (int r = 0; r <= degree; r++)
    {
      int previous = 0, current = width;
      a[0] = 1;
      for (int k = 1; k <= derivativeOrder; k++)
      {
        int rk = r - k, pk = degree - k, row = (pk + 1) * width;
        double derivative = 0;
        if (r >= k)
        {
          a[current] = Divide(a[previous], table[row + rk]);
          derivative = a[current] * table[rk * width + pk];
        }
        int first = rk >= -1 ? 1 : -rk;
        int last = r - 1 <= pk ? k - 1 : degree - r;
        for (int j = first; j <= last; j++)
        {
          a[current + j] = Divide(a[previous + j] - a[previous + j - 1], table[row + rk + j]);
          derivative += a[current + j] * table[(rk + j) * width + pk];
        }
        if (r <= pk)
        {
          a[current + k] = Divide(-a[previous + k - 1], table[row + r]);
          derivative += a[current + k] * table[r * width + pk];
        }
        result[k * width + r] = derivative;
        (previous, current) = (current, previous);
      }
    }
    // A2.3; multiply derivative row k by p!/(p-k)!.
    double factor = degree;
    for (int k = 1; k <= derivativeOrder; k++)
    {
      for (int j = 0; j < width; j++) result[k * width + j] *= factor;
      factor *= degree - k;
    }
  }
}