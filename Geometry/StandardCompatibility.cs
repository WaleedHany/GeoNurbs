#if NET8_0_OR_GREATER
// A library built against a Standard target can run with the .NET 8 assembly.
// Resolve its init-only property signatures to the runtime's marker type.
[assembly: System.Runtime.CompilerServices.TypeForwardedTo(typeof(System.Runtime.CompilerServices.IsExternalInit))]
#endif

#if NETSTANDARD
namespace System.Runtime.CompilerServices
{
  // Compiler marker for records and init-only properties.
  internal static class IsExternalInit { }
}

namespace GeoNurbs.Geometry
{
  internal static class StandardEnumerableExtensions
  {
    internal static IEnumerable<(T First, T Second)> Zip<T>(this IEnumerable<T> first, IEnumerable<T> second)
        => first.Zip(second, (left, right) => (left, right));

    internal static T MinBy<T>(this IReadOnlyList<T> items, Func<T, double> key)
    {
      if (items.Count == 0) throw new InvalidOperationException("The list is empty.");
      T nearest = items[0];
      double minimum = key(nearest);
      for (int i = 1; i < items.Count; i++)
      {
        double candidate = key(items[i]);
        if (candidate.CompareTo(minimum) >= 0) continue;
        nearest = items[i];
        minimum = candidate;
      }
      return nearest;
    }
  }
}
#endif
