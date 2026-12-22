using GeoNurbs.Geometry.Vectors;
using SimdVector = System.Numerics.Vector<double>;
using Simd = System.Numerics.Vector;
namespace GeoNurbs.Geometry.Mathematics;

/// <summary>
/// Provides matrix operations, decomposition, inversion
/// and linear system solving.
/// </summary>
/// <remarks>
/// References:
/// - Golub and Van Loan, Matrix Computations, 4th Edition, 2013.
/// - Higham, Accuracy and Stability of Numerical Algorithms, 2002.
/// - Press et al., Numerical Recipes, 3rd Edition, 2007.
/// - Piegl and Tiller, The NURBS Book, 2nd Edition, 1997.
/// </remarks>
public static class Matrix
{
  private const double RelativeTolerance = 1e-12;
  private const double MachineEpsilon = 2.2204460492503131e-16;
  private const double MinNormalDouble = 2.2250738585072014e-308;
  private const int SimdThreshold = 32;

  /// <summary>
  /// Returns the transpose of a rectangular matrix.
  /// </summary>
  public static T[][] TransposeMatrix<T>(T[][] matrix)
  {
    int columns = ValidateMatrix(matrix, nameof(matrix));
    int rows = matrix.Length;

    var result = new T[columns][];

    for (int column = 0; column < columns; column++)
    {
      var resultRow = new T[rows];

      for (int row = 0; row < rows; row++)
        resultRow[row] = matrix[row][column];

      result[column] = resultRow;
    }

    return result;
  }

  /// <summary>
  /// Multiplies two compatible matrices.
  /// </summary>
  /// <remarks>
  /// Reference: Golub and Van Loan, Matrix Computations.
  /// </remarks>
  public static double[][] MultiplyMatrices(double[][] a, double[][] b)
  {
    int inner = ValidateMatrix(a, nameof(a));
    int columns = ValidateMatrix(b, nameof(b));

    if (inner != b.Length) throw new ArgumentException("Matrix dimensions are incompatible.");

    int rows = a.Length;
    var result = new double[rows][];
    for (int i = 0; i < rows; i++)
    {
      var aRow = a[i];
      var resultRow = new double[columns];
      for (int k = 0; k < inner; k++)
        AddScaledRow(resultRow, b[k], aRow[k], 0, columns);

      result[i] = resultRow;
    }
    return result;
  }

  /// <summary>
  /// Computes the inverse of a square matrix using
  /// Gauss-Jordan elimination with partial pivoting.
  /// Returns null if inversion fails.
  /// </summary>
  /// <remarks>
  /// Reference: Press et al., Numerical Recipes.
  /// </remarks>
  public static double[][]? InverseMatrix(double[][] a)
  {
    int n = ValidateSquareMatrix(a, nameof(a));
    if (!HasFiniteValues(a)) return null;
    int columns = checked(2 * n);
    var augmented = new double[n][];

    // Construct [A | I] directly.
    for (int i = 0; i < n; i++)
    {
      var row = new double[columns];
      Array.Copy(a[i], row, n);
      row[n + i] = 1.0;
      augmented[i] = row;
    }

    for (int i = 0; i < n; i++)
    {
      // Partial pivoting.
      int pivotIndex = FindPivotRow(augmented, i, n);
      double pivot = augmented[pivotIndex][i];
      if (pivot == 0.0 || !IsFinite(pivot)) return null;

      if (pivotIndex != i) SwapRows(augmented, i, pivotIndex);
      var pivotRow = augmented[i];
      // Normalise the pivot row.
      DivideRow(pivotRow, pivot, i + 1, columns);
      pivotRow[i] = 1.0;
      // Eliminate the current column from other rows.
      for (int k = 0; k < n; k++)
      {
        if (k == i) continue;
        var currentRow = augmented[k];
        double factor = currentRow[i];
        if (factor == 0.0) continue;
        SubtractScaledRow(currentRow, pivotRow, factor, i + 1, columns);
        currentRow[i] = 0.0;
      }
    }
    // Extract the inverse matrix.
    var inverse = new double[n][];
    for (int i = 0; i < n; i++)
    {
      var row = new double[n];
      Array.Copy(augmented[i], n, row, 0, n);
      inverse[i] = row;
    }
    return HasFiniteValues(inverse) ? inverse : null;
  }

  /// <summary>
  /// Creates an n-by-n identity matrix.
  /// </summary>
  public static double[][] CreateIdentityMatrix(int n)
  {
    if (n < 0) throw new ArgumentOutOfRangeException(nameof(n));
    var result = new double[n][];
    for (int i = 0; i < n; i++)
    {
      var row = new double[n];
      row[i] = 1.0;
      result[i] = row;
    }
    return result;
  }

  /// <summary>
  /// Horizontally concatenates two matrices having
  /// the same number of rows.
  /// </summary>
  public static double[][] AugmentMatrices(double[][] a, double[][] b)
  {
    int aColumns = ValidateMatrix(a, nameof(a));
    int bColumns = ValidateMatrix(b, nameof(b));

    if (a.Length != b.Length)
      throw new ArgumentException("Matrices must have the same row count.");

    int rows = a.Length;
    int columns = checked(aColumns + bColumns);

    var result = new double[rows][];

    for (int i = 0; i < rows; i++)
    {
      var row = new double[columns];
      Array.Copy(a[i], 0, row, 0, aColumns);
      Array.Copy(b[i], 0, row, aColumns, bColumns);

      result[i] = row;
    }
    return result;
  }

  #region LU Decomposition

  /// <summary>
  /// Decomposes a square matrix without pivoting into lower and upper
  /// triangular matrices such that A = L * U.
  /// </summary>
  /// <exception cref="InvalidOperationException">
  /// A zero pivot or non-finite result prevents unpivoted decomposition.
  /// Use ForwardBackward for solving systems that require pivoting.
  /// </exception>
  /// <remarks>
  /// Reference: Golub and Van Loan, Matrix Computations.
  /// </remarks>
  public static (double[][] L, double[][] U) MatrixLUDecompose(double[][] a)
  {
    int n = ValidateSquareMatrix(a, nameof(a));
    if (!HasFiniteValues(a))
      throw new ArgumentException("Matrix contains non-finite values.", nameof(a));

    var l = AllocateMatrix(n, n);
    var u = AllocateMatrix(n, n);

    for (int i = 0; i < n; i++)
    {
      var aRow = a[i];
      var lRow = l[i];
      var uRow = u[i];

      // Upper triangular matrix.
      for (int k = i; k < n; k++)
      {
        double sum = 0.0;

        for (int j = 0; j < i; j++)
          sum += lRow[j] * u[j][k];

        uRow[k] = aRow[k] - sum;
      }

      // Unit diagonal of L.
      lRow[i] = 1.0;

      double pivot = uRow[i];
      if (pivot == 0.0 || !IsFinite(pivot))
        throw new InvalidOperationException("Unpivoted LU requires finite, nonzero pivots. Use ForwardBackward for a pivoted solve.");

      // Lower triangular matrix.
      for (int k = i + 1; k < n; k++)
      {
        var currentLRow = l[k];

        double sum = 0.0;

        for (int j = 0; j < i; j++)
          sum += currentLRow[j] * u[j][i];

        currentLRow[i] = (a[k][i] - sum) / pivot;
      }
    }

    if (!HasFiniteValues(l) || !HasFiniteValues(u))
      throw new InvalidOperationException("LU decomposition produced non-finite values.");
    return (l, u);
  }

  /// <summary>
  /// Computes an unpivoted Doolittle LU factorisation
  /// using combined lower and upper triangular storage.
  /// </summary>
  private static double[][] DecomposeWithoutPivoting(double[][] a, int n)
  {
    var lu = AllocateMatrix(n, n);

    for (int i = 0; i < n; i++)
    {
      var aRow = a[i];
      var luRow = lu[i];

      // Upper triangular elements.
      for (int k = i; k < n; k++)
      {
        double sum = 0.0;

        for (int j = 0; j < i; j++)
          sum += luRow[j] * lu[j][k];

        luRow[k] = aRow[k] - sum;
      }

      double pivot = luRow[i];
      if (pivot == 0.0 || !IsFinite(pivot))
        throw new InvalidOperationException("Unpivoted LU requires finite, nonzero pivots.");

      // Lower triangular elements.
      for (int k = i + 1; k < n; k++)
      {
        var currentRow = lu[k];

        double sum = 0.0;

        for (int j = 0; j < i; j++)
          sum += currentRow[j] * lu[j][i];

        currentRow[i] = (a[k][i] - sum) / pivot;
      }
    }

    if (!HasFiniteValues(lu))
      throw new InvalidOperationException("LU decomposition produced non-finite values.");
    return lu;
  }

  /// <summary>
  /// Computes a combined LU factorisation with partial
  /// pivoting such that P * A = L * U.
  /// </summary>
  /// <remarks>
  /// Reference: Golub and Van Loan, Matrix Computations.
  /// </remarks>
  private static double[][] DecomposeWithPivoting(double[][] a, out int[] permutation)
  {
    int n = a.Length;

    var lu = CloneMatrix(a);

    permutation = new int[n];

    for (int i = 0; i < n; i++)
      permutation[i] = i;

    for (int k = 0; k < n; k++)
    {
      int pivotIndex = FindPivotRow(lu, k, n);

      double pivot = lu[pivotIndex][k];

      if (pivot == 0.0 || !IsFinite(pivot))
        throw new InvalidOperationException(
            "Matrix is singular or numerically invalid.");

      if (pivotIndex != k)
      {
        SwapRows(lu, k, pivotIndex);

        int temporary = permutation[k];

        permutation[k] = permutation[pivotIndex];
        permutation[pivotIndex] = temporary;
      }

      var pivotRow = lu[k];

      for (int i = k + 1; i < n; i++)
      {
        var row = lu[i];

        double factor = row[k] / pivot;

        row[k] = factor;

        if (factor == 0.0)
          continue;

        SubtractScaledRow(
            row,
            pivotRow,
            factor,
            k + 1,
            n);
      }
    }

    if (!HasFiniteValues(lu))
      throw new InvalidOperationException(
          "LU decomposition produced non-finite values.");

    return lu;
  }

  /// <summary>
  /// Attempts an LU factorisation restricted to the
  /// specified semi-bandwidth.
  /// Returns null when a pivot is unsuitable.
  /// </summary>
  /// <remarks>
  /// Reduces factorisation arithmetic from O(n³)
  /// to O(n * sbw²).
  ///
  /// Reference: Golub and Van Loan, Matrix Computations.
  /// </remarks>
  private static double[][]? TryDecomposeBanded(double[][] a, int n, int sbw)
  {
    var lu = AllocateMatrix(n, n);
    for (int i = 0; i < n; i++)
    {
      var aRow = a[i];
      var luRow = lu[i];

      int start = Math.Max(0, i - sbw);
      int end = BandEnd(i, n, sbw);

      // Upper triangular band.
      for (int k = i; k <= end; k++)
      {
        double sum = 0.0;
        int first = Math.Max(start, k - sbw);

        for (int j = first; j < i; j++) sum += luRow[j] * lu[j][k];

        luRow[k] = aRow[k] - sum;

        if (!IsFinite(luRow[k])) return null;
      }

      double pivot = luRow[i];

      if (pivot == 0.0 || !IsFinite(pivot)) return null;

      // Calculate the local row scale.
      double scale = 0.0;

      for (int j = start; j <= end; j++) scale = Math.Max(scale, Math.Abs(aRow[j]));

      // Reject weak pivots.
      if (Math.Abs(pivot) <= scale * MachineEpsilon * n)
        return null;

      // Lower triangular band.
      for (int k = i + 1; k <= end; k++)
      {
        var currentRow = lu[k];
        double sum = 0.0;
        int first = Math.Max(start, k - sbw);

        for (int j = first; j < i; j++) sum += currentRow[j] * lu[j][i];

        double value = (a[k][i] - sum) / pivot;

        if (!IsFinite(value)) return null;
        currentRow[i] = value;
        // A larger multiplier indicates that partial
        // pivoting would be preferable.
        if (Math.Abs(value) > 1.0)
          return null;
      }
    }
    return lu;
  }

  /// <summary>
  /// Selects a suitable factorisation for a linear system.
  /// Uses dense pivoting if the requested band does not contain the matrix.
  /// Partial systems retain their existing truncated substitution behavior.
  /// </summary>
  private static double[][] FactorForSolve(double[][] a, int q, int sbw, out int[]? permutation, out int solveBandwidth)
  {
    int n = a.Length;
    permutation = null;
    solveBandwidth = Math.Min(sbw, Math.Max(0, q - 1));
    // Preserve legacy behaviour for partial systems.
    if (q != n) return DecomposeWithoutPivoting(a, n);

    if (solveBandwidth < n - 1 && IsBanded(a, n, solveBandwidth))
    {
      var banded = TryDecomposeBanded(a, n, solveBandwidth);
      if (banded != null) return banded;
    }
    // Pivoting can introduce fill-in outside the
    // original bandwidth.
    solveBandwidth = n - 1;
    return DecomposeWithPivoting(a, out permutation);
  }
  #endregion // LU Decomposition

  #region Linear System Solvers

  /// <summary>
  /// Solves a linear system using LU factorisation
  /// and forward and backward substitution.
  /// </summary>
  /// <param name="a">Coefficient matrix.</param>
  /// <param name="q">Number of unknowns.</param>
  /// <param name="sbw">Semi-bandwidth.</param>
  /// <param name="rhs">Right-hand-side values.</param>
  /// <returns>The solution vector.</returns>
  /// <remarks>
  /// Automatically selects banded or dense factorisation.
  /// Uses one array for both substitutions.
  ///
  /// Reference: Golub and Van Loan, Matrix Computations.
  /// </remarks>
  public static double[] ForwardBackward(double[][] a, int q, int sbw, double[] rhs)
  {
    ValidateSolveArguments(a, q, sbw, rhs);

    var solution = new double[q];
    if (q == 0) return solution;
    var lu = FactorForSolve(a, q, sbw, out var permutation, out int bandwidth);
    // Forward substitution: L*y = P*rhs.
    for (int i = 0; i < q; i++)
    {
      var row = lu[i];
      double sum = 0.0;
      int start = Math.Max(0, i - bandwidth);
      for (int j = start; j < i; j++) sum += row[j] * solution[j];
      int rhsIndex = permutation == null ? i : permutation[i];
      // The diagonal of L is implicitly one.
      solution[i] = rhs[rhsIndex] - sum;
    }
    // Backward substitution: U*x = y.
    for (int i = q - 1; i >= 0; i--)
    {
      var row = lu[i];
      double sum = 0.0;
      int end = BandEnd(i, q, bandwidth);
      for (int j = i + 1; j <= end; j++)
        sum += row[j] * solution[j];
      solution[i] = (solution[i] - sum) / row[i];
    }
    return solution;
  }

  /// <summary>
  /// Solves a linear system with three-dimensional
  /// vector right-hand sides.
  /// </summary>
  /// <param name="a">Coefficient matrix.</param>
  /// <param name="q">Number of unknown vectors.</param>
  /// <param name="sbw">Semi-bandwidth.</param>
  /// <param name="rhs">Right-hand-side vectors.</param>
  /// <returns>The solution vectors.</returns>
  /// <remarks>
  /// Performs one factorisation for all three coordinates
  /// and avoids intermediate vector object allocations.
  /// </remarks>
  public static List<Vector3D> ForwardBackwardVector(double[][] a, int q, int sbw, IReadOnlyList<Vector3D> rhs)
  {
    ValidateSolveArguments(a, q, sbw, rhs);
    if (q == 0) return new List<Vector3D>();
    var lu = FactorForSolve(a, q, sbw, out var permutation, out int bandwidth);

    var x = new double[q];
    var y = new double[q];
    var z = new double[q];

    // Forward substitution.
    for (int i = 0; i < q; i++)
    {
      var row = lu[i];

      double sumX = 0.0;
      double sumY = 0.0;
      double sumZ = 0.0;

      int start = Math.Max(0, i - bandwidth);

      for (int j = start; j < i; j++)
      {
        double factor = row[j];
        sumX += x[j] * factor;
        sumY += y[j] * factor;
        sumZ += z[j] * factor;
      }
      int rhsIndex = permutation == null ? i : permutation[i];
      var vector = rhs[rhsIndex];

      x[i] = vector.X - sumX;
      y[i] = vector.Y - sumY;
      z[i] = vector.Z - sumZ;
    }
    // Backward substitution.
    for (int i = q - 1; i >= 0; i--)
    {
      var row = lu[i];
      double sumX = 0.0;
      double sumY = 0.0;
      double sumZ = 0.0;

      int end = BandEnd(i, q, bandwidth);

      for (int j = i + 1; j <= end; j++)
      {
        double factor = row[j];
        sumX += x[j] * factor;
        sumY += y[j] * factor;
        sumZ += z[j] * factor;
      }
      double diagonal = row[i];
      double inverse = 1.0 / diagonal;

      // Use reciprocal multiplication where suitable.
      if (IsFinite(inverse) &&
          Math.Abs(inverse) >= MinNormalDouble)
      {
        x[i] = (x[i] - sumX) * inverse;
        y[i] = (y[i] - sumY) * inverse;
        z[i] = (z[i] - sumZ) * inverse;
      }
      else
      {
        x[i] = (x[i] - sumX) / diagonal;
        y[i] = (y[i] - sumY) / diagonal;
        z[i] = (z[i] - sumZ) / diagonal;
      }
    }
    // Allocate only the final output vectors.
    var solution = new List<Vector3D>(q);
    for (int i = 0; i < q; i++) solution.Add(new Vector3D(x[i], y[i], z[i]));

    return solution;
  }
  /// <summary>Solves A*X=B for three coordinates using compact band storage and Givens QR.</summary>
  /// <param name="band">A[row,column] is stored at [row,column-row+lowerBandwidth]; padding must be zero.</param>
  /// <param name="lowerBandwidth">Number of possible subdiagonals.</param>
  /// <param name="upperBandwidth">Number of possible superdiagonals.</param>
  /// <param name="rhs">One three-coordinate right-hand side per row.</param>
  /// <param name="solution">The solution, or an empty list when numerical checks fail.</param>
  /// <returns>False for a singular, numerically unsafe or inaccurate solve. Inputs are not modified.</returns>
  /// <remarks>
  /// Scale each equation and its RHS together, then eliminate subdiagonal entries with
  /// [c s; -s c]. Apply the same rotations to X,Y,Z RHS values and back-substitute.
  /// QR needs lowerBandwidth extra superdiagonals, not a dense matrix. For fixed
  /// bandwidth the work and storage grow linearly with the row count.
  /// Rotation reference: LAPACK DLARTG (this implementation chooses a nonnegative r).
  /// https://netlib.org/lapack/explore-html/da/dd3/group__lartg_ga86f8f877eaea0386cdc2c3c175d9ea88.html
  /// </remarks>
  public static bool SolveBandedVectorSystem(double[,] band, int lowerBandwidth, int upperBandwidth,
      IReadOnlyList<Vector3D> rhs, out List<Vector3D> solution)
  {
    if (band is null) throw new ArgumentNullException(nameof(band));
    if (rhs is null) throw new ArgumentNullException(nameof(rhs));
    int count = band.GetLength(0);
    if (lowerBandwidth < 0 || lowerBandwidth >= Math.Max(1, count))
      throw new ArgumentOutOfRangeException(nameof(lowerBandwidth));
    if (upperBandwidth < 0 || upperBandwidth >= Math.Max(1, count))
      throw new ArgumentOutOfRangeException(nameof(upperBandwidth));
    int width = checked(lowerBandwidth + upperBandwidth + 1);
    if (band.GetLength(1) != width || rhs.Count != count)
      throw new ArgumentException("Band width and RHS must agree with the matrix dimensions.");
    solution = new();
    var work = new double[count, checked(width + lowerBandwidth)];
    var transformed = new Vector3D[count];
    var scales = new double[count];
    for (int row = 0; row < count; row++)
    {
      double scale = 0;
      for (int slot = 0; slot < width; slot++)
      {
        double value = band[row, slot];
        int column = row + slot - lowerBandwidth;
        if (!IsFinite(value) || (column < 0 || column >= count) && value != 0)
          throw new ArgumentException("Band entries must be finite and padding must be zero.", nameof(band));
        scale = Math.Max(scale, Math.Abs(value));
      }
      if (!IsFinite(rhs[row].X) || !IsFinite(rhs[row].Y) || !IsFinite(rhs[row].Z))
        throw new ArgumentException("Right-hand sides must be finite.", nameof(rhs));
      if (scale == 0) return false;
      scales[row] = scale;
      for (int slot = 0; slot < width; slot++) work[row, slot] = band[row, slot] / scale;
      transformed[row] = new(rhs[row].X / scale, rhs[row].Y / scale, rhs[row].Z / scale);
      if (!IsFinite(transformed[row].X) || !IsFinite(transformed[row].Y) || !IsFinite(transformed[row].Z)) return false;
    }
    int upperFill = checked(lowerBandwidth + upperBandwidth);
    for (int column = 0; column < count; column++)
      for (int row = column + 1; row <= Math.Min(count - 1, column + lowerBandwidth); row++)
      {
        int slot = column - row + lowerBandwidth;
        double below = work[row, slot];
        if (below == 0) continue;
        if (!RotateBandedRows(work, lowerBandwidth, upperFill, column, row, slot, below,
            out double cosine, out double sine)) return false;
        var pivotRhs = transformed[column];
        var rowRhs = transformed[row];
        transformed[column] = pivotRhs.Multiply(cosine).Add(rowRhs.Multiply(sine));
        transformed[row] = rowRhs.Multiply(cosine).Subtract(pivotRhs.Multiply(sine));
      }
    var values = new Vector3D[count];
    for (int row = count - 1; row >= 0; row--)
    {
      double diagonal = work[row, lowerBandwidth];
      double rowScale = Math.Abs(diagonal);
      var value = transformed[row];
      for (int column = row + 1; column <= Math.Min(count - 1, row + upperFill); column++)
      {
        double coefficient = work[row, column - row + lowerBandwidth];
        rowScale = Math.Max(rowScale, Math.Abs(coefficient));
        value = value.Subtract(values[column].Multiply(coefficient));
      }
      if (!IsFinite(diagonal) || diagonal == 0 || Math.Abs(diagonal) <= MachineEpsilon * count * rowScale) return false;
      values[row] = new(value.X / diagonal, value.Y / diagonal, value.Z / diagonal);
      if (!IsFinite(values[row].X) || !IsFinite(values[row].Y) || !IsFinite(values[row].Z)) return false;
    }
    if (!HasAccurateBandedVectorResidual(band, lowerBandwidth, upperBandwidth, rhs, scales, values)) return false;
    solution = values.ToList();
    return true;
  }

  /// <summary>Solves A X = B for all columns of B with one banded QR factorization.</summary>
  /// <remarks>Store A[i,j] in band[i,j-i+lowerBandwidth]. Use zero for slots outside A.
  /// Divide each equation by its largest coefficient, then rotate each pair of rows
  /// in A and B together. The inputs stay unchanged. Returns false if the system
  /// is singular or the solution fails the check against the original equations.</remarks>
  public static bool SolveBandedSystem(double[,] band, int lowerBandwidth, int upperBandwidth,
      double[,] rightHandSide, out double[,] solution)
  {
    if (band is null) throw new ArgumentNullException(nameof(band));
    if (rightHandSide is null) throw new ArgumentNullException(nameof(rightHandSide));
    int count = band.GetLength(0);
    if (lowerBandwidth < 0 || lowerBandwidth >= Math.Max(1, count))
      throw new ArgumentOutOfRangeException(nameof(lowerBandwidth));
    if (upperBandwidth < 0 || upperBandwidth >= Math.Max(1, count))
      throw new ArgumentOutOfRangeException(nameof(upperBandwidth));
    int width = checked(lowerBandwidth + upperBandwidth + 1);
    if (band.GetLength(1) != width || rightHandSide.GetLength(0) != count)
      throw new ArgumentException("Band width and RHS must agree with the matrix dimensions.");
    solution = new double[0, 0];
    var work = new double[count, checked(width + lowerBandwidth)];
    int coordinateCount = rightHandSide.GetLength(1);
    var values = new double[count, coordinateCount];
    var scales = new double[count];
    for (int row = 0; row < count; row++)
    {
      double scale = 0;
      for (int slot = 0; slot < width; slot++)
      {
        double value = band[row, slot];
        int column = row + slot - lowerBandwidth;
        if (!IsFinite(value) || (column < 0 || column >= count) && value != 0)
          throw new ArgumentException("Band entries must be finite and padding must be zero.", nameof(band));
        scale = Math.Max(scale, Math.Abs(value));
      }
      if (scale == 0) return false;
      scales[row] = scale;
      for (int slot = 0; slot < width; slot++) work[row, slot] = band[row, slot] / scale;
      for (int coordinate = 0; coordinate < coordinateCount; coordinate++)
      {
        double value = rightHandSide[row, coordinate];
        if (!IsFinite(value)) throw new ArgumentException("Right-hand sides must be finite.", nameof(rightHandSide));
        values[row, coordinate] = value / scale;
        if (!IsFinite(values[row, coordinate])) return false;
      }
    }
    int upperFill = checked(lowerBandwidth + upperBandwidth);
    for (int column = 0; column < count; column++)
      for (int row = column + 1; row <= Math.Min(count - 1, column + lowerBandwidth); row++)
      {
        int slot = column - row + lowerBandwidth;
        double below = work[row, slot];
        if (below == 0) continue;
        if (!RotateBandedRows(work, lowerBandwidth, upperFill, column, row, slot, below,
            out double cosine, out double sine)) return false;
        for (int coordinate = 0; coordinate < coordinateCount; coordinate++)
        {
          double pivotValue = values[column, coordinate];
          double rowValue = values[row, coordinate];
          values[column, coordinate] = cosine * pivotValue + sine * rowValue;
          values[row, coordinate] = cosine * rowValue - sine * pivotValue;
        }
      }

    // Solve R X = Q^T B from the last row up. Each row now has only one unknown per column.
    for (int row = count - 1; row >= 0; row--)
    {
      double diagonal = work[row, lowerBandwidth];
      double rowScale = Math.Abs(diagonal);
      for (int column = row + 1; column <= Math.Min(count - 1, row + upperFill); column++)
      {
        double coefficient = work[row, column - row + lowerBandwidth];
        rowScale = Math.Max(rowScale, Math.Abs(coefficient));
        for (int coordinate = 0; coordinate < coordinateCount; coordinate++)
          values[row, coordinate] -= coefficient * values[column, coordinate];
      }
      if (!IsFinite(diagonal) || diagonal == 0 || Math.Abs(diagonal) <= MachineEpsilon * count * rowScale) return false;
      for (int coordinate = 0; coordinate < coordinateCount; coordinate++)
      {
        values[row, coordinate] /= diagonal;
        if (!IsFinite(values[row, coordinate])) return false;
      }
    }
    if (!HasAccurateBandedResidual(band, lowerBandwidth, upperBandwidth, rightHandSide, scales, values)) return false;
    solution = values;
    return true;
  }

  /// <summary>Apply [cos sin, -sin cos] to two rows so the entry below the diagonal becomes zero.</summary>
  private static bool RotateBandedRows(double[,] work, int lowerBandwidth, int upperFill,
      int column, int row, int slot, double below, out double cosine, out double sine)
  {
    int count = work.GetLength(0);
    cosine = 0;
    sine = 0;
    double diagonal = work[column, lowerBandwidth];
    double scale = Math.Max(Math.Abs(diagonal), Math.Abs(below));
    double radius = scale * Math.Sqrt(Math.Pow(diagonal / scale, 2) + Math.Pow(below / scale, 2));
    if (!IsFinite(radius) || radius == 0) return false;
    cosine = diagonal / radius;
    sine = below / radius;
    work[column, lowerBandwidth] = radius;
    work[row, slot] = 0;
    for (int next = column + 1; next <= Math.Min(count - 1, column + upperFill); next++)
    {
      int pivotSlot = next - column + lowerBandwidth;
      int rowSlot = next - row + lowerBandwidth;
      double pivotValue = work[column, pivotSlot];
      double rowValue = work[row, rowSlot];
      work[column, pivotSlot] = cosine * pivotValue + sine * rowValue;
      work[row, rowSlot] = -sine * pivotValue + cosine * rowValue;
    }
    return true;
  }

  /// <summary>Check each column using |Ax-b| per row, scaled to avoid overflow for large coordinates.</summary>
  private static bool HasAccurateBandedResidual(double[,] band, int lower, int upper,
      double[,] rightHandSide, double[] scales, double[,] values)
  {
    int count = values.GetLength(0);
    for (int coordinate = 0; coordinate < values.GetLength(1); coordinate++)
    {
      double maxSolution = 0;
      double magnitude = 1;
      for (int row = 0; row < count; row++)
      {
        maxSolution = Math.Max(maxSolution, Math.Abs(values[row, coordinate]));
        magnitude = Math.Max(magnitude, Math.Abs(rightHandSide[row, coordinate] / scales[row]));
      }
      magnitude = Math.Max(magnitude, maxSolution);
      for (int row = 0; row < count; row++)
      {
        double sum = 0;
        double rowMagnitude = 0;
        for (int column = Math.Max(0, row - lower); column <= Math.Min(count - 1, row + upper); column++)
        {
          double coefficient = band[row, column - row + lower] / scales[row];
          sum += coefficient * (values[column, coordinate] / magnitude);
          rowMagnitude += Math.Abs(coefficient);
        }
        double expected = rightHandSide[row, coordinate] / scales[row] / magnitude;
        if (Math.Abs(sum - expected) > RelativeTolerance * (rowMagnitude * (maxSolution / magnitude) + Math.Abs(expected)))
          return false;
      }
    }
    return true;
  }

  /// <summary>Checks each original equation with a row-wise scaled backward error.</summary>
  private static bool HasAccurateBandedVectorResidual(double[,] band, int lower, int upper,
      IReadOnlyList<Vector3D> rhs, double[] scales, Vector3D[] values)
  {
    double magnitude = 1;
    for (int i = 0; i < values.Length; i++)
    {
      magnitude = Math.Max(magnitude, Math.Max(Math.Abs(values[i].X), Math.Max(Math.Abs(values[i].Y), Math.Abs(values[i].Z))));
      magnitude = Math.Max(magnitude, Math.Max(Math.Abs(rhs[i].X / scales[i]), Math.Max(Math.Abs(rhs[i].Y / scales[i]), Math.Abs(rhs[i].Z / scales[i]))));
    }
    double maxX = 0, maxY = 0, maxZ = 0;
    foreach (var value in values)
    {
      maxX = Math.Max(maxX, Math.Abs(value.X / magnitude));
      maxY = Math.Max(maxY, Math.Abs(value.Y / magnitude));
      maxZ = Math.Max(maxZ, Math.Abs(value.Z / magnitude));
    }
    for (int row = 0; row < values.Length; row++)
    {
      double x = 0, y = 0, z = 0, rowMagnitude = 0;
      for (int column = Math.Max(0, row - lower); column <= Math.Min(values.Length - 1, row + upper); column++)
      {
        double coefficient = band[row, column - row + lower] / scales[row];
        double tx = coefficient * (values[column].X / magnitude);
        double ty = coefficient * (values[column].Y / magnitude);
        double tz = coefficient * (values[column].Z / magnitude);
        x += tx; y += ty; z += tz; rowMagnitude += Math.Abs(coefficient);
      }
      double bx = (rhs[row].X / scales[row]) / magnitude;
      double by = (rhs[row].Y / scales[row]) / magnitude;
      double bz = (rhs[row].Z / scales[row]) / magnitude;
      // |r_i| <= tolerance * (||A_i||_1 * ||solution||_infinity + |rhs_i|).
      // A zero component at one control need not have zero relative error;
      // use the solution's coordinate scale rather than that component alone.
      if (Math.Abs(x - bx) > RelativeTolerance * (rowMagnitude * maxX + Math.Abs(bx)) ||
          Math.Abs(y - by) > RelativeTolerance * (rowMagnitude * maxY + Math.Abs(by)) ||
          Math.Abs(z - bz) > RelativeTolerance * (rowMagnitude * maxZ + Math.Abs(bz))) return false;
    }
    return true;
  }
  #endregion // Linear System Solvers

  #region Specialised 2x2 Operations
  /// <summary>
  /// Computes the inverse of a 2-by-2 matrix using
  /// a scale-aware determinant calculation.
  /// Returns null for numerically singular matrices.
  /// </summary>
  /// <remarks>
  /// Retains the original arithmetic for ordinary matrices
  /// and uses normalisation for extreme numerical scales.
  ///
  /// Reference: Higham, Accuracy and Stability of
  /// Numerical Algorithms.
  /// </remarks>
  public static double[][]? InverseMatrix2x2( double[][] matrix)
  {
    Validate2x2Matrix(matrix, nameof(matrix));

    var row0 = matrix[0];
    var row1 = matrix[1];
    double a = row0[0];
    double b = row0[1];
    double c = row1[0];
    double d = row1[1];

    double scale = Math.Max(Math.Max(Math.Abs(a), Math.Abs(b)), Math.Max(Math.Abs(c), Math.Abs(d)));

    if (scale == 0.0 || !IsFinite(scale)) return null;

    // Normalise to avoid determinant overflow and underflow.
    double sa = a / scale;
    double sb = b / scale;
    double sc = c / scale;
    double sd = d / scale;

    double scaledDeterminant = sa * sd - sb * sc;

    if (Math.Abs(scaledDeterminant) <= RelativeTolerance) return null;

    double determinant = a * d - b * c;
    double[][] result;

    // Preserve the original arithmetic when possible.
    if (IsFinite(determinant) &&
        Math.Abs(determinant) >= 1e-6)
    {
      result = new[]
      {
        new[] { d / determinant, -b / determinant },
        new[] {  -c / determinant, a / determinant }
      };
    }
    else
    {
      // Scale-aware fallback.
      result = new[]
      {
        new[]
        {
          (sd / scaledDeterminant) / scale,
          (-sb / scaledDeterminant) / scale
        },
        new[]
        {
          (-sc / scaledDeterminant) / scale,
          (sa / scaledDeterminant) / scale
        }
      };
    }
    return HasFiniteValues(result) ? result : null;
  }

  /// <summary>
  /// Multiplies a 2-by-2 matrix by a two-dimensional vector.
  /// </summary>
  public static Vector2D MultiplyMatrixVector2x2(double[][] matrix, Vector2D vector)
  {
    Validate2x2Matrix(matrix, nameof(matrix));
    var row0 = matrix[0];
    var row1 = matrix[1];
    double x = vector.X;
    double y = vector.Y;
    return new Vector2D(row0[0] * x + row0[1] * y, row1[0] * x + row1[1] * y);
  }

  #endregion Specialised 2x2 Operations

  #region SIMD Row Operations

  /// <summary>
  /// Adds a scaled source row to a destination row.
  /// Uses hardware-accelerated SIMD when available.
  /// </summary>
  private static void AddScaledRow(double[] destination, double[] source, double factor, int start, int end)
  {
    int j = start;
    if (Simd.IsHardwareAccelerated && end - start >= SimdThreshold)
    {
      int width = SimdVector.Count;
      var multiplier = new SimdVector(factor);
      int last = end - width;

      for (; j <= last; j += width)
      {
        var a = new SimdVector(destination, j);
        var b = new SimdVector(source, j);
        var result = a + b * multiplier;
        result.CopyTo(destination, j);
      }
    }
    // Scalar fallback and remaining elements.
    for (; j < end; j++)
      destination[j] += source[j] * factor;
  }

  /// <summary>
  /// Subtracts a scaled source row from a destination row.
  /// Uses hardware-accelerated SIMD when available.
  /// </summary>
  private static void SubtractScaledRow(double[] destination, double[] source, double factor,  int start, int end)
  {
    int j = start;

    if (Simd.IsHardwareAccelerated && end - start >= SimdThreshold)
    {
      int width = SimdVector.Count;
      var multiplier = new SimdVector(factor);
      int last = end - width;

      for (; j <= last; j += width)
      {
        var a = new SimdVector(destination, j);
        var b = new SimdVector(source, j);
        var result = a - b * multiplier;
        result.CopyTo(destination, j);
      }
    }
    // Scalar fallback and remaining elements.
    for (; j < end; j++) destination[j] -= source[j] * factor;
  }

  /// <summary>
  /// Divides part of a matrix row by a scalar using
  /// reciprocal multiplication where appropriate.
  /// </summary>
  private static void DivideRow(double[] row, double commonFactor, int start, int end)
  {
    double inverse = 1.0 / commonFactor;

    // Avoid reciprocal multiplication if the reciprocal
    // is non-finite or subnormal.
    if (!IsFinite(inverse) ||
        Math.Abs(inverse) < MinNormalDouble)
    {
      for (int j = start; j < end; j++) row[j] /= commonFactor;
      return;
    }
    int index = start;

    if (Simd.IsHardwareAccelerated &&
        end - start >= SimdThreshold)
    {
      int width = SimdVector.Count;

      var multiplier = new SimdVector(inverse);

      int last = end - width;

      for (; index <= last; index += width)
      {
        var values = new SimdVector(row, index);
        (values * multiplier).CopyTo(row, index);
      }
    }
    for (; index < end; index++)
      row[index] *= inverse;
  }
  #endregion SIMD Row Operations

  #region Internal Matrix Utilities

  /// <summary>
  /// Allocates a rectangular jagged matrix.
  /// </summary>
  private static double[][] AllocateMatrix(int rows, int columns)
  {
    var result = new double[rows][];

    for (int i = 0; i < rows; i++)
      result[i] = new double[columns];

    return result;
  }

  /// <summary>
  /// Creates an independent copy of a matrix.
  /// </summary>
  private static double[][] CloneMatrix(double[][] matrix)
  {
    int rows = matrix.Length;
    var result = new double[rows][];
    for (int i = 0; i < rows; i++) result[i] = (double[])matrix[i].Clone();
    return result;
  }

  /// <summary>
  /// Swaps two matrix rows in constant time by
  /// exchanging their references.
  /// </summary>
  private static void SwapRows(double[][] matrix, int a, int b)
  {
    var temporary = matrix[a];
    matrix[a] = matrix[b];
    matrix[b] = temporary;
  }

  /// <summary>
  /// Finds the row containing the largest absolute pivot
  /// in the current column.
  /// </summary>
  private static int FindPivotRow(double[][] matrix, int column, int n)
  {
    int pivot = column;
    double maximum = Math.Abs(matrix[column][column]);
    for (int i = column + 1; i < n; i++)
    {
      double value = Math.Abs(matrix[i][column]);
      if (value > maximum)
      {
        maximum = value;
        pivot = i;
      }
    }
    return pivot;
  }

  /// <summary>
  /// Checks whether all elements outside the specified
  /// semi-bandwidth are exactly zero.
  /// </summary>
  private static bool IsBanded(double[][] matrix, int n, int sbw)
  {
    for (int i = 0; i < n; i++)
    {
      var row = matrix[i];
      int start = Math.Max(0, i - sbw);
      int end = BandEnd(i, n, sbw);
      // Elements below the lower band.
      for (int j = 0; j < start; j++)
      {
        if (row[j] != 0.0)
          return false;
      }
      // Elements above the upper band.
      for (int j = end + 1; j < n; j++)
      {
        if (row[j] != 0.0)
          return false;
      }
    }
    return true;
  }

  /// <summary>
  /// Calculates the upper band boundary without
  /// overflowing the integer index.
  /// </summary>
  private static int BandEnd(int index,  int length, int bandwidth) 
    => index + Math.Min(bandwidth, length - 1 - index);

  /// <summary>
  /// Determines whether a double is finite.
  /// Compatible with older .NET versions.
  /// </summary>
  private static bool IsFinite(double value)
  {
    return !double.IsNaN(value) &&
           !double.IsInfinity(value);
  }

  /// <summary>
  /// Determines whether all matrix elements are finite.
  /// </summary>
  private static bool HasFiniteValues(double[][] matrix)
  {
    for (int i = 0; i < matrix.Length; i++)
    {
      var row = matrix[i];

      for (int j = 0; j < row.Length; j++)
      {
        if (!IsFinite(row[j]))
          return false;
      }
    }

    return true;
  }

  #endregion // Internal Matrix Utilities

  #region Validation

  /// <summary>
  /// Validates a non-empty rectangular matrix
  /// and returns its column count.
  /// </summary>
  private static int ValidateMatrix<T>(T[][] matrix, string parameterName)
  {
    if (matrix == null)
      throw new ArgumentNullException(parameterName);

    if (matrix.Length == 0)
      throw new ArgumentException(
          "Matrix cannot be empty.",
          parameterName);

    if (matrix[0] == null ||
        matrix[0].Length == 0)
    {
      throw new ArgumentException(
          "Matrix rows cannot be null or empty.",
          parameterName);
    }

    int columns = matrix[0].Length;

    for (int i = 1; i < matrix.Length; i++)
    {
      if (matrix[i] == null ||
          matrix[i].Length != columns)
      {
        throw new ArgumentException(
            "Matrix must be rectangular.",
            parameterName);
      }
    }

    return columns;
  }

  /// <summary>
  /// Validates a square matrix and returns its dimension.
  /// </summary>
  private static int ValidateSquareMatrix(double[][] matrix, string parameterName)
  {
    int columns = ValidateMatrix(
        matrix,
        parameterName);

    if (matrix.Length != columns)
      throw new ArgumentException(
          "Matrix must be square.",
          parameterName);

    return matrix.Length;
  }

  /// <summary>
  /// Validates a specialised 2-by-2 matrix.
  /// </summary>
  private static void Validate2x2Matrix(double[][] matrix, string parameterName)
  {
    if (matrix == null)
      throw new ArgumentNullException(parameterName);

    if (matrix.Length != 2 ||
        matrix[0] == null ||
        matrix[1] == null ||
        matrix[0].Length != 2 ||
        matrix[1].Length != 2)
    {
      throw new ArgumentException(
          "Matrix must be 2-by-2.",
          parameterName);
    }
  }

  /// <summary>
  /// Validates the coefficient matrix, system dimension,
  /// semi-bandwidth and right-hand-side length.
  /// </summary>
  private static void ValidateSolveArguments<T>(double[][] a, int q, int sbw, IReadOnlyList<T> rhs)
  {
    int n = ValidateSquareMatrix(a, nameof(a));

    if (q < 0 || q > n)
      throw new ArgumentOutOfRangeException(nameof(q));

    if (sbw < 0)
      throw new ArgumentOutOfRangeException(nameof(sbw));

    if (rhs == null)
      throw new ArgumentNullException(nameof(rhs));

    if (rhs.Count < q)
      throw new ArgumentException(
          "The right-hand side contains insufficient values.",
          nameof(rhs));

    if (!HasFiniteValues(a))
      throw new ArgumentException(
          "Matrix contains non-finite values.",
          nameof(a));
  }

  #endregion // Validation
}

//using GeoNurbs.Geometry.Vectors;

//namespace GeoNurbs.Geometry.Mathematics
//{
//  public static class Matrix
//  {
//    public static T[][] TransposeMatrix<T>(T[][] matrix)
//    {
//      int rows = matrix.Length;
//      int columns = matrix[0].Length;

//      var result = new T[columns][];

//      for (int column = 0; column < columns; column++)
//      {
//        result[column] = new T[rows];

//        for (int row = 0; row < rows; row++)
//          result[column][row] = matrix[row][column];
//      }

//      return result;
//    }

//    public static double[][] MultiplyMatrices(double[][] a, double[][] b)
//    {
//      var result = new double[a.Length][];

//      for (int i = 0; i < a.Length; i++)
//        result[i] = new double[b[0].Length];

//      for (int i = 0; i < a.Length; i++)
//        for (int j = 0; j < b[0].Length; j++)
//          for (int k = 0; k < b.Length; k++)
//            result[i][j] += a[i][k] * b[k][j];

//      return result;
//    }

//    public static double[][]? InverseMatrix(double[][] a)
//    {
//      int n = a.Length;
//      var identityMatrix = CreateIdentityMatrix(n);
//      var augmentedMatrix = AugmentMatrices(a, identityMatrix);

//      // Apply Gauss-Jordan elimination.
//      for (int i = 0; i < n; i++)
//      {
//        double diagonalElement = augmentedMatrix[i][i];

//        if (diagonalElement == 0)
//          return null;

//        for (int j = 0; j < 2 * n; j++)
//          augmentedMatrix[i][j] /= diagonalElement;

//        for (int k = 0; k < n; k++)
//        {
//          if (k == i)
//            continue;

//          double factor = augmentedMatrix[k][i];

//          for (int j = 0; j < 2 * n; j++)
//            augmentedMatrix[k][j] -=
//                factor * augmentedMatrix[i][j];
//        }
//      }

//      var inverse = new double[n][];

//      for (int i = 0; i < n; i++)
//      {
//        inverse[i] = new double[n];
//        Array.Copy(augmentedMatrix[i], n, inverse[i], 0, n);
//      }

//      return inverse;
//    }

//    public static double[][] CreateIdentityMatrix(int n)
//    {
//      var identityMatrix = new double[n][];

//      for (int i = 0; i < n; i++)
//      {
//        identityMatrix[i] = new double[n];
//        identityMatrix[i][i] = 1;
//      }

//      return identityMatrix;
//    }

//    public static double[][] AugmentMatrices(double[][] a, double[][] b)
//    {
//      // TODO: Assumes both matrices have the same row count.
//      var result = new double[a.Length][];

//      for (int i = 0; i < a.Length; i++)
//      {
//        result[i] = new double[a[i].Length + b[i].Length];

//        Array.Copy(a[i], 0, result[i], 0, a[i].Length);
//        Array.Copy(b[i], 0, result[i], a[i].Length, b[i].Length);
//      }

//      return result;
//    }

//    public static (double[][] L, double[][] U) MatrixLUDecompose(double[][] a)
//    {
//      int n = a.Length;

//      var l = new double[n][];
//      var u = new double[n][];

//      for (int i = 0; i < n; i++)
//      {
//        l[i] = new double[n];
//        u[i] = new double[n];
//      }

//      // TODO: Assumes a square matrix and performs no pivoting.
//      for (int i = 0; i < n; i++)
//      {
//        // Upper triangular matrix.
//        for (int k = i; k < n; k++)
//        {
//          double sum = 0;

//          for (int j = 0; j < i; j++)
//            sum += l[i][j] * u[j][k];

//          u[i][k] = a[i][k] - sum;
//        }

//        // Lower triangular matrix.
//        for (int k = i; k < n; k++)
//        {
//          if (i == k)
//          {
//            l[i][i] = 1;
//          }
//          else
//          {
//            double sum = 0;

//            for (int j = 0; j < i; j++)
//              sum += l[k][j] * u[j][i];

//            // TODO: A zero pivot produces Infinity or NaN.
//            l[k][i] = (a[k][i] - sum) / u[i][i];
//          }
//        }
//      }

//      return (l, u);
//    }

//    public static double[] ForwardBackward(
//        double[][] a,
//        int q,
//        int sbw,
//        double[] rhs)
//    {
//      var (l, u) = MatrixLUDecompose(a);
//      var solution = new double[q];
//      var y = new double[q];

//      // Forward substitution: L*y = rhs.
//      for (int i = 0; i < q; i++)
//      {
//        double sum = 0;

//        for (int j = Math.Max(0, i - sbw); j < i; j++)
//        {
//          sum += l[i][j] * y[j];
//        }

//        y[i] = (rhs[i] - sum) / l[i][i];
//      }

//      // Backward substitution: U*x = y.
//      for (int i = q - 1; i >= 0; i--)
//      {
//        double sum = 0;

//        for (int j = i + 1; j <= Math.Min(q - 1, i + sbw); j++)
//          sum += u[i][j] * solution[j];

//        solution[i] = (y[i] - sum) / u[i][i];
//      }

//      return solution;
//    }

//    public static List<Vector3D> ForwardBackwardVector(
//        double[][] a,
//        int q,
//        int sbw,
//        IReadOnlyList<Vector3D> rhs)
//    {
//      var (l, u) = MatrixLUDecompose(a);

//      var solution = new Vector3D[q];
//      var y = new Vector3D[q];

//      for (int i = 0; i < q; i++)
//        solution[i] = new Vector3D(0, 0, 0);

//      // Forward substitution: L*y = rhs.
//      for (int i = 0; i < q; i++)
//      {
//        var sum = new Vector3D(0, 0, 0);

//        for (int j = Math.Max(0, i - sbw); j < i; j++)
//          sum = sum.Add(y[j].Multiply(l[i][j]));

//        y[i] = rhs[i].Subtract(sum).Multiply(1 / l[i][i]);
//      }

//      // Backward substitution: U*x = y.
//      for (int i = q - 1; i >= 0; i--)
//      {
//        var sum = new Vector3D(0, 0, 0);

//        for (int j = i + 1; j <= Math.Min(q - 1, i + sbw); j++)
//          sum = sum.Add(solution[j].Multiply(u[i][j]));

//        solution[i] = y[i].Subtract(sum).Multiply(1 / u[i][i]);
//      }

//      return solution.ToList();
//    }

//    public static double[][]? InverseMatrix2x2(double[][] matrix)
//    {
//      double determinant =
//          matrix[0][0] * matrix[1][1] -
//          matrix[0][1] * matrix[1][0];

//      if (Math.Abs(determinant) < 1.0e-6)
//      {
//        return null;
//      }

//      return new[]
//      {
//            new[]
//            {
//                matrix[1][1] / determinant,
//                -matrix[0][1] / determinant
//            },
//            new[]
//            {
//                -matrix[1][0] / determinant,
//                matrix[0][0] / determinant
//            }
//        };
//    }
//    public static Vector2D MultiplyMatrixVector2x2(
//        double[][] matrix,
//        Vector2D vector)
//    {
//      return new Vector2D(
//          matrix[0][0] * vector.X + matrix[0][1] * vector.Y,
//          matrix[1][0] * vector.X + matrix[1][1] * vector.Y);
//    }
//  }
//}
