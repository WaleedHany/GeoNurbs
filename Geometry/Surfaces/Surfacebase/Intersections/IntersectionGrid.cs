using GeoNurbs.Geometry.Vectors;

namespace GeoNurbs.Geometry.Surfaces;

/// <summary>Keeps the two parameter axes with the existing [u][v] sample list.</summary>
internal sealed class IntersectionGrid(double[] u, double[] v) : List<List<Vector3D>>(u.Length)
{
  internal double[] U { get; } = u;
  internal double[] V { get; } = v;

  internal static int LowerIndex(double[]? axis, double parameter, int subdivisions)
  {
    if (axis is null) return (int)Math.Floor(parameter * subdivisions);
    int index = Array.BinarySearch(axis, parameter);
    return index >= 0 ? index : Math.Max(0, ~index - 1);
  }

  /// <summary>Give each span one interval, then fill the largest deficits relative to span width.</summary>
  internal static double[]? Distribute(List<double> knots, int degree, int subdivisions)
  {
    if (subdivisions <= 0) throw new ArgumentOutOfRangeException(nameof(subdivisions));
    var breaks = new List<double> { 0 };
    for (int i = degree + 1; i < knots.Count - degree - 1; i++)
    {
      double knot = knots[i];
      if (!(knot > 0 && knot < 1) || knot < breaks[^1] || knot == knots[i - degree]) return null;
      if (knot != breaks[^1]) breaks.Add(knot);
    }
    breaks.Add(1);
    int spans = breaks.Count - 1;
    var counts = new int[spans];
    Array.Fill(counts, 1);
    for (int remaining = subdivisions - spans; remaining > 0; remaining--)
    {
      int best = 0;
      double largest = double.NegativeInfinity;
      for (int i = 0; i < spans; i++)
      {
        double deficit = (breaks[i + 1] - breaks[i]) * subdivisions - counts[i];
        if (deficit <= largest + 1e-12) continue; // Break numerical ties in knot order.
        largest = deficit;
        best = i;
      }
      counts[best]++;
    }

    var axis = new double[Math.Max(subdivisions, spans) + 1];
    int next = 0;
    for (int i = 0; i < spans; i++)
      for (int j = 0; j < counts[i]; j++)
      {
        double t = breaks[i] + (breaks[i + 1] - breaks[i]) * j / counts[i];
        // Keep coincident uniform samples bit-for-bit, without moving a knot.
        if (j != 0 && Math.Abs(t * subdivisions - Math.Round(t * subdivisions)) < 1e-13)
          t = Math.Round(t * subdivisions) / subdivisions;
        if (t >= breaks[i + 1] || (next > 0 && t <= axis[next - 1])) return null;
        axis[next++] = t;
      }
    axis[next] = 1;
    return axis;
  }
}

