using GeoNurbs.Geometry.Mathematics;
using GeoNurbs.Geometry.Vectors;

int checks = 0;
var random = new Random(31415);

double[] Apply(double[][] matrix, double[] values) => matrix
    .Select(row => row.Select((value, column) => value * values[column]).Sum()).ToArray();

void Check(double[] actual, double[] expected, string label)
{
  checks++;
  if (actual.Length != expected.Length || actual.Zip(expected).Any(pair =>
      !double.IsFinite(pair.First) || Math.Abs(pair.First - pair.Second) > 1e-8 * Math.Max(1, Math.Abs(pair.Second))))
    throw new Exception(label + ": unexpected numerical result.");
}

void Throws<T>(Action action, string label) where T : Exception
{
  checks++;
  try { action(); }
  catch (T) { return; }
  throw new Exception(label + ": expected " + typeof(T).Name);
}

// Exercise true bands, dense matrices and row lengths that enter the SIMD path.
foreach (int count in new[] { 2, 3, 8, 40, 65 })
foreach (int bandwidth in new[] { 0, 1, count - 1 })
for (int trial = 0; trial < 10; trial++)
{
  var matrix = Enumerable.Range(0, count).Select(row => Enumerable.Range(0, count)
      .Select(column => Math.Abs(row - column) <= bandwidth ? random.NextDouble() - .5 : 0).ToArray()).ToArray();
  for (int row = 0; row < count; row++) matrix[row][row] += count;
  var original = matrix.Select(row => (double[])row.Clone()).ToArray();
  var expected = Enumerable.Range(0, count).Select(_ => random.NextDouble() * 2 - 1).ToArray();
  var rhs = Apply(matrix, expected);
  Check(Matrix.ForwardBackward(matrix, count, bandwidth, rhs), expected, "Scalar solve");
  var vectors = rhs.Select(value => new Vector3D(value, 2 * value, -value)).ToList();
  var solution = Matrix.ForwardBackwardVector(matrix, count, bandwidth, vectors);
  Check(solution.Select(value => value.X).ToArray(), expected, "Vector X");
  Check(solution.Select(value => value.Y / 2).ToArray(), expected, "Vector Y");
  Check(solution.Select(value => -value.Z).ToArray(), expected, "Vector Z");
  for (int row = 0; row < count; row++) Check(matrix[row], original[row], "Input remains unchanged");
  if (trial == 0)
  {
    var inverse = Matrix.InverseMatrix(matrix) ?? throw new Exception("Inverse failed");
    var identity = Matrix.MultiplyMatrices(matrix, inverse);
    var (lower, upper) = Matrix.MatrixLUDecompose(matrix);
    var product = Matrix.MultiplyMatrices(lower, upper);
    for (int row = 0; row < count; row++)
    {
      Check(identity[row], Enumerable.Range(0, count).Select(column => row == column ? 1d : 0d).ToArray(), "Inverse residual");
      Check(product[row], matrix[row], "Unpivoted LU reconstruction");
    }
  }
}

// An understated band must not discard coefficients, even when row swaps are needed.
foreach (var matrix in new[]
{
  new[] { new[] { 2d, 1 }, new[] { 1d, 2 } },
  new[] { new[] { 0d, 1 }, new[] { 1d, 2 } },
  new[] { new[] { .1, 1d, 0 }, new[] { 1d, 2, 1 }, new[] { 0d, 1, 2 } }
})
{
  var expected = Enumerable.Range(1, matrix.Length).Select(value => (double)value).ToArray();
  var rhs = Apply(matrix, expected);
  foreach (int bandwidth in new[] { 0, 1, matrix.Length - 1 })
  {
    var result = Matrix.ForwardBackward(matrix, matrix.Length, bandwidth, rhs);
    Check(result, expected, "Understated band or pivot fallback");
    Check(Apply(matrix, result), rhs, "Original equations satisfied");
    var vectors = Matrix.ForwardBackwardVector(matrix, matrix.Length, bandwidth,
        rhs.Select(value => new Vector3D(value, -value, 3 * value)).ToList());
    Check(vectors.Select(value => value.X).ToArray(), expected, "Fallback X");
    Check(vectors.Select(value => -value.Y).ToArray(), expected, "Fallback Y");
    Check(vectors.Select(value => value.Z / 3).ToArray(), expected, "Fallback Z");
  }
}

Throws<InvalidOperationException>(() => Matrix.MatrixLUDecompose(
    new[] { new[] { 0d, 1 }, new[] { 1d, 2 } }), "Unpivoted zero first pivot");
var singular = new[] { new[] { 1d, 1 }, new[] { 1d, 1 } };
Throws<InvalidOperationException>(() => Matrix.MatrixLUDecompose(singular), "Zero final pivot");
Throws<InvalidOperationException>(() => Matrix.ForwardBackward(singular, 2, 0, new[] { 1d, 1 }), "Singular fallback");
Throws<ArgumentException>(() => Matrix.MatrixLUDecompose(
    new[] { new[] { double.NaN } }), "Non-finite input");
Throws<InvalidOperationException>(() => Matrix.MatrixLUDecompose(
    new[] { new[] { 1d, double.MaxValue }, new[] { double.MaxValue, 1d } }), "Arithmetic overflow");
Throws<InvalidOperationException>(() => Matrix.ForwardBackward(
    new[] { new[] { 0d, 1 }, new[] { 1d, 2 } }, 1, 0, new[] { 1d }), "Partial unpivoted zero pivot");
Check(Matrix.ForwardBackward(new[] { new[] { 2d, 0 }, new[] { 0d, 3 } }, 1, 0, new[] { 4d }),
    new[] { 2d }, "Existing partial-system behavior");
foreach (double scale in new[] { 1e-200, 1e200 })
{
  var matrix = new[] { new[] { 2 * scale, scale }, new[] { scale, 3 * scale } };
  var inverse = Matrix.InverseMatrix2x2(matrix) ?? throw new Exception("Scaled inverse failed");
  var identity = Matrix.MultiplyMatrices(matrix, inverse);
  Check(identity[0], new[] { 1d, 0 }, "Scaled 2x2 inverse");
  Check(identity[1], new[] { 0d, 1 }, "Scaled 2x2 inverse");
}
// Compact QR must solve the original equations, including unequal band widths
// and strongly different row units, without altering either input.
foreach (int count in new[] { 1, 2, 8, 40, 160 })
foreach (var widths in new[] { (0, 0), (0, 2), (2, 0), (1, 2), (2, 1), (3, 3) })
foreach (bool mixedScales in new[] { false, true })
{
  int lower = Math.Min(count - 1, widths.Item1), upper = Math.Min(count - 1, widths.Item2);
  var dense = Enumerable.Range(0, count).Select(_ => new double[count]).ToArray();
  var band = new double[count, lower + upper + 1];
  for (int row = 0; row < count; row++)
  {
    double scale = mixedScales ? Math.Pow(10, (row % 7 - 3) * 40) : 1;
    for (int column = Math.Max(0, row - lower); column <= Math.Min(count - 1, row + upper); column++)
      dense[row][column] = (random.NextDouble() - .5 + (row == column ? 8 : 0)) * scale;
    for (int column = Math.Max(0, row - lower); column <= Math.Min(count - 1, row + upper); column++)
      band[row, column - row + lower] = dense[row][column];
  }
  var expectedX = Enumerable.Range(0, count).Select(i => Math.Sin(i + .2)).ToArray();
  var expectedY = Enumerable.Range(0, count).Select(i => .25 * i - 1).ToArray();
  var expectedZ = Enumerable.Range(0, count).Select(i => Math.Cos(i + .7) / (i + 1)).ToArray();
  var bx = Apply(dense, expectedX); var by = Apply(dense, expectedY); var bz = Apply(dense, expectedZ);
  var rhs = Enumerable.Range(0, count).Select(i => new Vector3D(bx[i], by[i], bz[i])).ToArray();
  var original = (double[,])band.Clone(); var originalRhs = rhs.ToArray();
  if (!Matrix.SolveBandedVectorSystem(band, lower, upper, rhs, out var solved)) throw new Exception("Compact QR failed");
  Check(solved.Select(v => v.X).ToArray(), expectedX, "Compact QR X");
  Check(solved.Select(v => v.Y).ToArray(), expectedY, "Compact QR Y");
  Check(solved.Select(v => v.Z).ToArray(), expectedZ, "Compact QR Z");
  if (!band.Cast<double>().SequenceEqual(original.Cast<double>()) || !rhs.SequenceEqual(originalRhs))
    throw new Exception("Compact QR modified its input");
  checks++;
}
foreach (double scale in new[] { 1e-200, 1d, 1e200 })
{
  // Zero diagonal entries require rotations; upper fill must be retained.
  var dense = new[] { new[] { 0d, scale, 0 }, new[] { 2 * scale, 0, scale }, new[] { 0d, 3 * scale, 4 * scale } };
  var band = new double[3, 3];
  for (int row = 0; row < 3; row++) for (int column = Math.Max(0, row - 1); column <= Math.Min(2, row + 1); column++)
    band[row, column - row + 1] = dense[row][column];
  var expected = new[] { 1d, -2, .75 }; var values = Apply(dense, expected);
  if (!Matrix.SolveBandedVectorSystem(band, 1, 1, values.Select(v => new Vector3D(v, -v, 2 * v)).ToArray(), out var solved))
    throw new Exception("Compact QR failed with a zero diagonal");
  Check(solved.Select(v => v.X).ToArray(), expected, "Compact QR zero diagonal/scaling");
}
if (Matrix.SolveBandedVectorSystem(new double[,] { { 0, 1, 2 }, { 2, 4, 0 } }, 1, 1,
    new[] { new Vector3D(1, 2, 3), new Vector3D(2, 4, 6) }, out _)) throw new Exception("Singular compact system accepted");
checks++;
if (!Matrix.SolveBandedVectorSystem(new double[0, 1], 0, 0, Array.Empty<Vector3D>(), out var empty) || empty.Count != 0)
  throw new Exception("Empty compact system failed");
checks++;
Throws<ArgumentException>(() => Matrix.SolveBandedVectorSystem(new double[,] { { double.NaN } }, 0, 0,
    new[] { Vector3D.Zero }, out _), "Non-finite compact input");
Throws<ArgumentException>(() => Matrix.SolveBandedVectorSystem(new double[,] { { 1, 1 }, { 0, 1 } }, 1, 0,
    new[] { Vector3D.Zero, Vector3D.Zero }, out _), "Nonzero compact padding");
Throws<ArgumentException>(() => Matrix.SolveBandedVectorSystem(new double[2, 1], 0, 0,
    new[] { Vector3D.Zero }, out _), "Compact RHS dimensions");
var sharedBand = new double[,] { { 0, 2, 1 }, { 1, 3, 0 } };
var sharedRightHandSide = new double[,] { { 4, 1, 0 }, { 7, -2, 0 } };
if (!Matrix.SolveBandedSystem(sharedBand, 1, 1, sharedRightHandSide, out var sharedSolution) ||
    Math.Abs(sharedSolution[0, 0] - 1) > 1e-12 || Math.Abs(sharedSolution[1, 0] - 2) > 1e-12 ||
    Math.Abs(sharedSolution[0, 1] - 1) > 1e-12 || Math.Abs(sharedSolution[1, 1] + 1) > 1e-12 ||
    sharedSolution[0, 2] != 0 || sharedSolution[1, 2] != 0 ||
    sharedBand[0, 1] != 2 || sharedRightHandSide[1, 0] != 7)
  throw new Exception("Shared banded solve failed or changed its inputs");
checks++;
if (Matrix.SolveBandedSystem(new double[,] { { 0, 1, 2 }, { 2, 4, 0 } }, 1, 1, sharedRightHandSide, out _))
  throw new Exception("Singular shared system accepted");
checks++;
Throws<ArgumentException>(() => Matrix.SolveBandedSystem(sharedBand, 1, 1,
    new double[,] { { 1, 2 }, { 3, double.NaN } }, out _), "Non-finite shared coordinate");
Console.WriteLine($"{checks} matrix checks passed.");
