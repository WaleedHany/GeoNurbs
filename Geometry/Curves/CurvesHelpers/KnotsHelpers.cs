using GeoNurbs.Geometry.Vectors;
namespace GeoNurbs.Geometry.Curves.CurvesHelpers;

public enum Parameterization { Uniform = 0, ChordLength = 1, Centripetal = 2 }

/// <summary>
/// Builds normalized data parameters and averaged, clamped B-spline knot vectors.
/// </summary>
public static class KnotsHelpers
{
  /// <summary>
  /// Uses increments proportional to the Euclidean distance between consecutive points.
  /// </summary>
  public static List<double> ChordLengthParameterization(IReadOnlyList<Vector3D> points)
      => CalculateParameters(points, Parameterization.ChordLength);

  /// <summary>
  /// Returns i/(count-1), independent of point spacing. Empty and singleton inputs return [] and [0].
  /// </summary>
  public static List<double> UniformParameterization(IReadOnlyList<Vector3D> points)
      => CalculateParameters(points, Parameterization.Uniform);

  /// <summary>
  /// Uses increments proportional to sqrt(|P[i]-P[i-1]|), where |.| is Euclidean distance.
  /// </summary>
  /// <remarks>
  /// This is the alpha=1/2 rule: sqrt(distance), not sqrt(squared distance), which would be chord length.
  /// </remarks>
  public static List<double> CentripetalParameterization(IReadOnlyList<Vector3D> points)
      => CalculateParameters(points, Parameterization.Centripetal);

  /// <summary>
  /// Selects data parameterization; the returned values are not yet a full B-spline knot vector.
  /// </summary>
  /// <remarks>
  /// Completely coincident points use uniform parameters,
  /// since no distance-based distribution exists. Repeated adjacent points retain equal parameters;
  /// interpolation callers needing positive intervals must reject those inputs explicitly.
  /// Normalize interval weights before summing to avoid overflow in the total length.
  /// </remarks>
  public static List<double> SetKnots(IReadOnlyList<Vector3D> controlPoints, Parameterization parameterization)
      => CalculateParameters(controlPoints, parameterization);

  private static List<double> CalculateParameters(IReadOnlyList<Vector3D> points, Parameterization parameterization)
  {
    if (points is null) throw new ArgumentNullException(nameof(points));
    if (!Enum.IsDefined(typeof(Parameterization), parameterization)) throw new ArgumentOutOfRangeException(nameof(parameterization));
    if (points.Any(p => !double.IsFinite(p.X) || !double.IsFinite(p.Y) || !double.IsFinite(p.Z)))
      throw new ArgumentException("Parameterization requires finite point coordinates.", nameof(points));
    if (points.Count == 0) return new();
    if (points.Count == 1) return new() { 0 };
    if (parameterization == Parameterization.Uniform)
      return Enumerable.Range(0, points.Count).Select(i => (double)i / (points.Count - 1)).ToList();
    var intervals = new double[points.Count - 1];
    double maximum = 0;
    for (int i = 0; i < intervals.Length; i++)
    {
      var difference = points[i + 1].Subtract(points[i]);
      double scale = Math.Max(Math.Abs(difference.X), Math.Max(Math.Abs(difference.Y), Math.Abs(difference.Z)));
      double distance = scale == 0 ? 0 : scale * Math.Sqrt(Math.Pow(difference.X / scale, 2) + Math.Pow(difference.Y / scale, 2) + Math.Pow(difference.Z / scale, 2));
      if (!double.IsFinite(distance)) throw new ArgumentException("Consecutive point distances must be finite.", nameof(points));
      intervals[i] = parameterization == Parameterization.Centripetal ? Math.Sqrt(distance) : distance;
      maximum = Math.Max(maximum, intervals[i]);
    }
    if (maximum == 0) return UniformParameterization(points);
    double total = intervals.Sum(length => length / maximum), cumulative = 0;
    var result = new List<double>(points.Count) { 0 };
    foreach (double length in intervals) { cumulative += length / maximum; result.Add(cumulative / total); }
    result[^1] = 1;
    return result;
  }

  /// <summary>
  /// Creates degree+1 clamped endpoints and interior knots averaging degree consecutive data parameters.
  /// </summary>
  /// <remarks>
  /// For n+1 points and degree p, U[j+p]=(t[j]+...+t[j+p-1])/p, j=1,...,n-p.
  /// </remarks>
  public static List<double> CreateClampedKnots(IReadOnlyList<double> parameters, int degree)
  {
    if (parameters is null) throw new ArgumentNullException(nameof(parameters));
    if (degree < 1 || degree >= parameters.Count) throw new ArgumentOutOfRangeException(nameof(degree));
    if (parameters[0] != 0 || parameters[^1] != 1 || parameters.Any(t => !double.IsFinite(t) || t < 0 || t > 1)
        || parameters.Zip(parameters.Skip(1)).Any(pair => pair.First > pair.Second))
      throw new ArgumentException("Data parameters must be finite, ordered, and span [0,1].", nameof(parameters));
    var knots = Enumerable.Repeat(0.0, degree + 1).ToList();
    for (int start = 1; start < parameters.Count - degree; start++)
    {
      double sum = 0;
      for (int offset = 0; offset < degree; offset++) sum += parameters[start + offset];
      knots.Add(sum / degree);
    }
    knots.AddRange(Enumerable.Repeat(1.0, degree + 1));
    return knots;
  }

  /// <summary>
  /// Averages normalized row parameters for U, or column parameters for V, of a rectangular [v][u] net.
  /// </summary>
  /// <remarks>
  /// Distance-based modes omit completely collapsed lines; if every line collapses, use uniform parameters.
  /// </remarks>
  public static List<double> GetSurfaceParameters(IReadOnlyList<List<Vector3D>> controlPoints, bool uDirection, Parameterization parameterization)
  {
    if (controlPoints is null) throw new ArgumentNullException(nameof(controlPoints));
    if (controlPoints.Count < 2 || controlPoints[0].Count < 2 || controlPoints.Any(row => row.Count != controlPoints[0].Count))
      throw new ArgumentException("Surface controls must form a rectangular net with at least two rows and columns.", nameof(controlPoints));
    int count = uDirection ? controlPoints[0].Count : controlPoints.Count;
    int lineCount = uDirection ? controlPoints.Count : controlPoints[0].Count;
    var average = new double[count]; int included = 0;
    for (int line = 0; line < lineCount; line++)
    {
      var points = uDirection ? controlPoints[line] : controlPoints.Select(row => row[line]).ToList();
      var parameters = SetKnots(points, parameterization);
      if (parameterization != Parameterization.Uniform && points.All(p => p.Equals(points[0]))) continue;
      for (int i = 0; i < count; i++) average[i] += parameters[i];
      included++;
    }
    if (included == 0) return Enumerable.Range(0, count).Select(i => (double)i / (count - 1)).ToList();
    for (int i = 0; i < count; i++) average[i] /= included;
    average[0] = 0; average[^1] = 1;
    return average.ToList();
  }
}