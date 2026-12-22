using GeoNurbs.Geometry.Vectors;
using Math = System.Math;

namespace GeoNurbs.Geometry.Surfaces;

public abstract partial class NURBSSurfaceBase
{
  /// <summary>
  /// A rational Bézier patch with homogeneous controls stored as [v, u].
  /// The bounds refer to the original surface domain. Bernstein parameters
  /// run from zero to one along each axis. See The NURBS Book, 2nd ed., §§1.5 and 6.6.
  /// </summary>
  public sealed record RationalBezierPatch(double U0, double U1, double V0, double V1, Vector4D[,] ControlPoints4D);

  /// <summary>
  /// A homogeneous tensor-product polynomial with coefficients stored as [v power, u power].
  /// Both powers use patch-local parameters in [0, 1]. Divide the first three
  /// components by the fourth after evaluation. See The NURBS Book, 2nd ed., §6.6.
  /// </summary>
  public sealed record PowerBasisPatch(double U0, double U1, double V0, double V1, Vector4D[,] Coefficients);

  /// <summary>
  /// Extracts one rational Bézier patch for each nonempty knot rectangle of
  /// this clamped surface. Patches are ordered by ascending U span, then V span.
  /// </summary>
  /// <remarks>
  /// The NURBS Book (Piegl and Tiller, 2nd ed.), §5.3, Algorithm A5.7,
  /// and §6.6, step 1. Decomposes the homogeneous net in U into strips,
  /// then decomposes each strip in V. The returned arrays are independent of the surface.
  /// At a discontinuous knot, each patch stores its own one-sided boundary.
  /// </remarks>
  /// <exception cref="InvalidOperationException">
  /// The surface has an invalid control net or its knot vectors are invalid or unclamped.
  /// </exception>
  public IReadOnlyList<RationalBezierPatch> DecomposeIntoBezierPatches()
  {
    int rows = ControlPoints4D.Count;
    int columns = rows == 0 ? 0 : ControlPoints4D[0].Count;
    ValidateClampedKnots(KnotsU, DegreeU, columns);
    ValidateClampedKnots(KnotsV, DegreeV, rows);
    var controls = new Vector4D[rows, columns];
    for (int v = 0; v < rows; v++)
    {
      if (ControlPoints4D[v].Count != columns)
        throw new InvalidOperationException("The homogeneous control net must be rectangular.");
      for (int u = 0; u < columns; u++)
      {
        var point = ControlPoints4D[v][u];
        if (!IsFiniteHomogeneous(point))
          throw new InvalidOperationException("The homogeneous control net must be finite.");
        controls[v, u] = point;
      }
    }

    var patches = new List<RationalBezierPatch>();
    foreach (var strip in DecomposeBezierStrips(controls, KnotsU, DegreeU))
      foreach (var patch in DecomposeBezierStrips(TransposePatchNet(strip.Net), KnotsV, DegreeV))
        patches.Add(new(strip.Start, strip.End, patch.Start, patch.End, TransposePatchNet(patch.Net)));
    return patches;
  }

  /// <summary>
  /// Splits a rational Bézier patch in U or V and returns its lower- and
  /// upper-parameter children, with their original-domain bounds.
  /// </summary>
  /// <param name="patch">The patch to subdivide.</param>
  /// <param name="inU">True for a U split, false for a V split.</param>
  /// <param name="fraction">The local split parameter, strictly between zero and one.</param>
  /// <remarks>
  /// The NURBS Book (Piegl and Tiller, 2nd ed.), §1.3, Algorithm A1.5,
  /// and §1.5 for tensor-product surfaces. Records the two edges of the
  /// de Casteljau triangle along every homogeneous row or column.
  /// </remarks>
  public static (RationalBezierPatch Lower, RationalBezierPatch Upper) SplitBezierPatch(
      RationalBezierPatch patch, bool inU, double fraction = 0.5)
  {
    if (patch is null) throw new ArgumentNullException(nameof(patch));
    ValidatePatch(patch.ControlPoints4D, patch.U0, patch.U1, patch.V0, patch.V1);
    double start = inU ? patch.U0 : patch.V0;
    double end = inU ? patch.U1 : patch.V1;
    double complement = 1 - fraction;
    double span = end - start;
    double split = double.IsFinite(span) ? start + fraction * span : complement * start + fraction * end;
    if (!(fraction > 0 && fraction < 1 && split > start && split < end))
      throw new ArgumentOutOfRangeException(nameof(fraction), "The split must lie strictly inside the patch.");

    var controls = patch.ControlPoints4D;
    int rows = controls.GetLength(0), columns = controls.GetLength(1);
    var lower = new Vector4D[rows, columns];
    var upper = new Vector4D[rows, columns];
    int controlsPerLine = inU ? columns : rows;
    int lineCount = inU ? rows : columns;
    var work = new Vector4D[controlsPerLine];
    for (int line = 0; line < lineCount; line++)
    {
      for (int i = 0; i < controlsPerLine; i++)
        work[i] = inU ? controls[line, i] : controls[i, line];
      for (int level = 0; level < controlsPerLine; level++)
      {
        int last = controlsPerLine - level - 1;
        if (inU)
        {
          lower[line, level] = work[0];
          upper[line, last] = work[last];
        }
        else
        {
          lower[level, line] = work[0];
          upper[last, line] = work[last];
        }
        for (int i = 0; i < last; i++)
          work[i] = complement * work[i] + fraction * work[i + 1];
      }
    }

    return inU
        ? (patch with { U1 = split, ControlPoints4D = lower },
            patch with { U0 = split, ControlPoints4D = upper })
        : (patch with { V1 = split, ControlPoints4D = lower },
            patch with { V0 = split, ControlPoints4D = upper });
  }

  /// <summary>
  /// Returns the AABB of the projected control points of a positive-weight
  /// rational Bézier patch. The convex-hull property encloses the surface in
  /// exact arithmetic. Add numerical slack when using the box for rejection.
  /// </summary>
  /// <remarks>The NURBS Book (Piegl and Tiller, 2nd ed.), §§1.4–1.5.</remarks>
  public static (Vector3D Min, Vector3D Max) GetBezierPatchBounds(RationalBezierPatch patch)
  {
    if (patch is null) throw new ArgumentNullException(nameof(patch));
    ValidatePatch(patch.ControlPoints4D, patch.U0, patch.U1, patch.V0, patch.V1);
    var min = new Vector3D(double.PositiveInfinity, double.PositiveInfinity, double.PositiveInfinity);
    var max = new Vector3D(double.NegativeInfinity, double.NegativeInfinity, double.NegativeInfinity);
    foreach (var control in patch.ControlPoints4D)
    {
      var point = control.ToVector3D();
      if (!(control.W > 0) || !IsFiniteHomogeneous(control) ||
          !double.IsFinite(point.X) || !double.IsFinite(point.Y) || !double.IsFinite(point.Z))
        throw new ArgumentException("Bounding requires positive weights and finite projected controls.", nameof(patch));
      min = new(Math.Min(min.X, point.X), Math.Min(min.Y, point.Y), Math.Min(min.Z, point.Z));
      max = new(Math.Max(max.X, point.X), Math.Max(max.Y, point.Y), Math.Max(max.Z, point.Z));
    }
    return (min, max);
  }

  /// <summary>
  /// Converts a rational Bézier patch to homogeneous power coefficients in
  /// local parameters s = (u - U0) / (U1 - U0) and t = (v - V0) / (V1 - V0).
  /// </summary>
  /// <remarks>
  /// The NURBS Book (Piegl and Tiller, 2nd ed.), §6.6, Algorithm A6.1 and
  /// Eq. (6.91), using identity reparameterization matrices for the local domain.
  /// </remarks>
  public static PowerBasisPatch ConvertBezierPatchToPowerBasis(RationalBezierPatch patch)
  {
    if (patch is null) throw new ArgumentNullException(nameof(patch));
    var controls = patch.ControlPoints4D;
    ValidatePatch(controls, patch.U0, patch.U1, patch.V0, patch.V1);
    var u = CreateBezierToPowerMatrix(controls.GetLength(1) - 1);
    var v = CreateBezierToPowerMatrix(controls.GetLength(0) - 1);
    return new(patch.U0, patch.U1, patch.V0, patch.V1, ApplyPatchBasis(controls, u, v));
  }

  /// <summary>
  /// Converts a homogeneous local power-basis patch back to rational Bézier
  /// controls, preserving its original-domain bounds.
  /// </summary>
  /// <remarks>The NURBS Book (Piegl and Tiller, 2nd ed.), §6.6, Algorithm A6.2.</remarks>
  public static RationalBezierPatch ConvertPowerBasisPatchToBezier(PowerBasisPatch patch)
  {
    if (patch is null) throw new ArgumentNullException(nameof(patch));
    var coefficients = patch.Coefficients;
    ValidatePatch(coefficients, patch.U0, patch.U1, patch.V0, patch.V1);
    var u = CreatePowerToBezierMatrix(coefficients.GetLength(1) - 1);
    var v = CreatePowerToBezierMatrix(coefficients.GetLength(0) - 1);
    return new(patch.U0, patch.U1, patch.V0, patch.V1, ApplyPatchBasis(coefficients, u, v));
  }

  // A5.7 along the columns. The same alphas apply to every row in a strip.
  private static IEnumerable<(double Start, double End, Vector4D[,] Net)> DecomposeBezierStrips(
      Vector4D[,] controls, List<double> knots, int degree)
  {
    int rows = controls.GetLength(0);
    int lastKnot = knots.Count - 1;
    int left = degree;
    var current = new Vector4D[rows, degree + 1];
    var alphas = new double[degree];
    CopyColumns(controls, 0, current, 0, degree + 1);
    while (left < lastKnot)
    {
      int right = left + 1;
      while (right < lastKnot && knots[right] == knots[right + 1]) right++;
      int multiplicity = right - left;
      int insertions = Math.Max(0, degree - multiplicity);
      var next = right < lastKnot ? new Vector4D[rows, degree + 1] : null;
      double span = knots[right] - knots[left];
      for (int j = degree; j > multiplicity; j--)
        alphas[j - multiplicity - 1] = span / (knots[left + j] - knots[left]);

      for (int insertion = 1; insertion <= insertions; insertion++)
      {
        int first = multiplicity + insertion;
        for (int column = degree; column >= first; column--)
        {
          double alpha = alphas[column - first];
          for (int row = 0; row < rows; row++)
            current[row, column] = alpha * current[row, column] + (1 - alpha) * current[row, column - 1];
        }
        if (next is not null)
          CopyColumns(current, degree, next, insertions - insertion, 1);
      }

      yield return (knots[left], knots[right], current);
      if (next is null) yield break;
      CopyColumns(controls, right - degree + insertions, next, insertions, degree + 1 - insertions);
      current = next;
      left = right;
    }
  }

  private static void CopyColumns(Vector4D[,] source, int sourceColumn, Vector4D[,] target, int targetColumn, int count)
  {
    for (int row = 0; row < target.GetLength(0); row++)
      for (int column = 0; column < count; column++)
        target[row, targetColumn + column] = source[row, sourceColumn + column];
  }

  // Algorithm A6.1, using the closed-form entries in Eq. (6.82).
  private static double[,] CreateBezierToPowerMatrix(int degree)
  {
    var matrix = new double[degree + 1, degree + 1];
    double diagonal = 1;
    for (int column = 0; column <= degree; column++)
    {
      // Generate the binomial terms by recurrence to avoid factorial overflow.
      matrix[column, column] = diagonal;
      for (int row = column + 1; row <= degree; row++)
        matrix[row, column] = matrix[row - 1, column] * (-(degree - row + 1.0) / (row - column));
      diagonal *= (degree - column) / (column + 1.0);
    }
    return matrix;
  }

  // Algorithm A6.2 via the triangular inverse recurrence in Eq. (6.95).
  private static double[,] CreatePowerToBezierMatrix(int degree)
  {
    var forward = CreateBezierToPowerMatrix(degree);
    var inverse = new double[degree + 1, degree + 1];
    for (int column = 0; column <= degree; column++)
    {
      inverse[column, column] = 1 / forward[column, column];
      for (int row = column + 1; row <= degree; row++)
      {
        double sum = 0;
        for (int i = column; i < row; i++) sum += forward[row, i] * inverse[i, column];
        inverse[row, column] = -sum / forward[row, row];
      }
    }
    return inverse;
  }

  private static Vector4D[,] ApplyPatchBasis(Vector4D[,] source, double[,] uBasis, double[,] vBasis)
  {
    int rows = source.GetLength(0), columns = source.GetLength(1);
    var alongU = new Vector4D[rows, columns];
    var result = new Vector4D[rows, columns];
    for (int v = 0; v < rows; v++)
      for (int u = 0; u < columns; u++)
        for (int i = 0; i <= u; i++) alongU[v, u] += source[v, i] * uBasis[u, i];
    for (int v = 0; v < rows; v++)
      for (int u = 0; u < columns; u++)
        for (int i = 0; i <= v; i++) result[v, u] += alongU[i, u] * vBasis[v, i];
    return result;
  }

  private static Vector4D[,] TransposePatchNet(Vector4D[,] net)
  {
    var transposed = new Vector4D[net.GetLength(1), net.GetLength(0)];
    for (int v = 0; v < net.GetLength(0); v++)
      for (int u = 0; u < net.GetLength(1); u++)
        transposed[u, v] = net[v, u];
    return transposed;
  }

  private static void ValidateClampedKnots(List<double> knots, int degree, int controlCount)
  {
    if (degree < 0 || controlCount <= degree || knots.Count != (long)controlCount + degree + 1 ||
        !(knots[degree] < knots[controlCount]))
      throw new InvalidOperationException("The knot vector, degree, and control count do not define a nonempty domain.");
    int multiplicity = 0;
    for (int i = 0; i < knots.Count; i++)
    {
      if (!double.IsFinite(knots[i]) || (i > 0 && knots[i] < knots[i - 1]))
        throw new InvalidOperationException("Knot values must be finite and nondecreasing.");
      multiplicity = i > 0 && knots[i] == knots[i - 1] ? multiplicity + 1 : 1;
      if (multiplicity > degree + 1)
        throw new InvalidOperationException("Knot multiplicity exceeds the degree plus one.");
    }
    if (knots[0] != knots[degree] || knots[controlCount] != knots[^1])
      throw new InvalidOperationException("Bézier decomposition requires clamped knot vectors.");
  }

  private static void ValidatePatch(Vector4D[,] net, double u0, double u1, double v0, double v1)
  {
    if (net is null) throw new ArgumentNullException(nameof(net));
    if (net.Length == 0 || !(u0 < u1 && v0 < v1) ||
        !double.IsFinite(u0) || !double.IsFinite(u1) || !double.IsFinite(v0) || !double.IsFinite(v1))
      throw new ArgumentException("A patch requires a nonempty net and finite, increasing parameter bounds.");
  }

  private static bool IsFiniteHomogeneous(Vector4D point) =>
      double.IsFinite(point.X) && double.IsFinite(point.Y) && double.IsFinite(point.Z) && double.IsFinite(point.W);
}
