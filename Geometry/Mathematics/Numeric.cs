namespace GeoNurbs.Geometry;

/// <summary>Use native numeric operations wherever the target provides them.</summary>
internal static class Numeric
{
#if NETSTANDARD
  /// <summary>Move one representable value toward positive infinity. Negative values have reversed bit order.</summary>
  internal static double BitIncrement(double value)
  {
    if (double.IsNaN(value) || double.IsPositiveInfinity(value)) return value;
    if (value == 0) return double.Epsilon;
    long bits = BitConverter.DoubleToInt64Bits(value);
    return BitConverter.Int64BitsToDouble(bits + (value < 0 ? -1 : 1));
  }

  internal static double BitDecrement(double value) => -BitIncrement(-value);
#else
  internal static double BitIncrement(double value) => Math.BitIncrement(value);
  internal static double BitDecrement(double value) => Math.BitDecrement(value);
#endif
}
