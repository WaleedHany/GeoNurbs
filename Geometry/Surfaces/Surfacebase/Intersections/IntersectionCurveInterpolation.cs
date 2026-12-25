using GeoNurbs.Geometry.Curves.CurvesHelpers;
using GeoNurbs.Geometry.Curves.SplineCurves;
using GeoNurbs.Geometry.Mathematics;
using GeoNurbs.Geometry.Vectors;

namespace GeoNurbs.Geometry.Surfaces.Surfacebase.Intersections;

/// <summary>Fits one marching trace in 3D and in the UV plane of each surface.</summary>
internal static class IntersectionCurveInterpolation
{
  private const int Degree = 3;

  /// <summary>Keep the exact boundary curve. Its extracted interval [a,b] uses
  /// t = (boundaryParameter - a) / (b - a). CreateBoundaryOverlapTrace samples
  /// this interval at equal steps, so sample i belongs to t = i / (count - 1).</summary>
  internal static (NURBSCurveBase? First, NURBSCurveBase? Second) FitBoundaryParameters(
      List<MarchingPoint> samples, NURBSCurveBase exactCurve)
  {
    if (samples.Count < 2) return (null, null);
    for (int i = 0; i < samples.Count; i++)
    {
      double parameter = (double)i / (samples.Count - 1);
      if (!(exactCurve.Evaluate(parameter).GetDistance(samples[i].Point) <= Vector3D.Tolerance))
        return (null, null);
    }
    return (CreateBoundaryParameterCurve(samples, exactCurve, true),
        CreateBoundaryParameterCurve(samples, exactCurve, false));
  }

  /// <summary>The boundary on its own surface is a line in UV. On the other surface
  /// the same 3D points may follow a curved path or move at a different speed.</summary>
  private static NURBSCurveBase? CreateBoundaryParameterCurve(List<MarchingPoint> samples,
      NURBSCurveBase exactCurve, bool firstSurface)
  {
    var surface = firstSurface ? samples[0].Surface1 : samples[0].Surface2;
    var positions = new Vector3D[samples.Count];
    int intervals = samples.Count - 1;
    for (int i = 0; i <= intervals; i++)
    {
      var sample = samples[i];
      double u = firstSurface ? sample.U1 : sample.U2;
      double v = firstSurface ? sample.V1 : sample.V2;
      if (!double.IsFinite(u) || !double.IsFinite(v)) return null;
      positions[i] = new(u, v, 0);
    }

    // A closed surface can report either 0 or 1 along the same edge. Use one
    // side only when it gives the same point. Leave the original samples intact.
    for (int i = 1; i <= intervals; i++)
    {
      var previous = positions[i - 1];
      var current = positions[i];
      if (!CrossesParameterSeam(surface, previous.X, previous.Y, current.X, current.Y)) continue;
      double u = Math.Abs(current.X - previous.X) > .5 ? Math.Round(previous.X) : current.X;
      double v = Math.Abs(current.Y - previous.Y) > .5 ? Math.Round(previous.Y) : current.Y;
      if (!(surface.Evaluate(u, v).GetDistance(samples[i].Point) <= Vector3D.Tolerance)) return null;
      positions[i] = new(u, v, 0);
    }

    var displacement = positions[^1] - positions[0];
    bool followsLine = true;
    for (int i = 1; i < intervals; i++)
    {
      var expected = positions[0] + displacement * ((double)i / intervals);
      if (expected.GetDistance(positions[i]) <= 1e-10) continue;
      followsLine = false;
      break;
    }
    if (followsLine)
      return new NURBSCurve(new() { positions[0], positions[^1] }, 1, null, new() { 0, 0, 1, 1 },
          calculateDerivatives: true, initializeSampleCache: false) { Parameterization = Parameterization.Uniform };

    // For each cubic span of width h, the two inner Bezier controls are
    // P0 + h P'0 / 3 and P1 - h P'1 / 3. These preserve the exact curve's t.
    var controls = new List<Vector3D>(3 * intervals + 1) { positions[0] };
    var knots = new List<double> { 0, 0, 0, 0 };
    double step = 1.0 / intervals;
    for (int i = 0; i <= intervals; i++)
    {
      var sample = samples[i];
      double parameter = (double)i / intervals;
      var du = firstSurface ? sample.Du1 : sample.Du2;
      var dv = firstSurface ? sample.Dv1 : sample.Dv2;
      if (!SurfaceBase.GetSurfaceLocalUvDirection(du, dv, exactCurve.CalculateTangent(parameter), out var rate))
        return null;
      if (i == 0 || i == intervals)
      {
        var chord = i == 0 ? positions[1] - positions[0] : positions[^1] - positions[^2];
        rate = LimitEndpointRate(rate, step, chord.X, chord.Y);
      }
      var offset = new Vector3D(rate.X, rate.Y, 0) * (step / 3);
      if (i > 0)
      {
        controls.Add(positions[i] - offset);
        controls.Add(positions[i]);
        for (int repeat = 0; repeat < Degree; repeat++) knots.Add(parameter);
      }
      if (i < intervals) controls.Add(positions[i] + offset);
    }
    knots.Add(1);
    return new NURBSCurve(controls, Degree, null, knots, calculateDerivatives: true, initializeSampleCache: false)
        { Parameterization = Parameterization.Uniform };
  }

  /// <summary>Use t = distance along the sampled 3D chords / total chord length for all three curves.</summary>
  /// <remarks>Each row of A X = B describes one position or derivative at t.
  /// The seven columns of B are X, Y, Z, U1, V1, U2 and V2. Solving once gives
  /// seven control coordinates per row of X, all with the same knots.</remarks>
  internal static (NURBSCurveBase Curve, NURBSCurveBase? Surface1ParameterCurve, NURBSCurveBase? Surface2ParameterCurve)
      Fit(List<MarchingPoint> samples, List<Vector3D> positions, double length)
  {
    bool hasSharpKnot = samples.Exists(point => point.IsSharpKnot);
    var derivatives = SelectInterpolationDerivatives(positions, samples.Select(sample => sample.Tangent).ToList(), length);
    if (derivatives is null && hasSharpKnot) return FitLinear(samples, positions);
    if (derivatives is null) return (GeneralBspLineInterpolationCurve.InterpolatePositions(positions), null, null);
    var parameters = KnotsHelpers.SetKnots(positions, Parameterization.ChordLength);
    for (int i = 1; i < parameters.Count; i++)
      if (!(parameters[i] > parameters[i - 1]))
        return (GeneralBspLineInterpolationCurve.InterpolatePositions(positions), null, null);

    var knots = hasSharpKnot ? CreateCornerKnots(samples, parameters, derivatives)
                             : CreateInterpolationKnots(parameters, derivatives);
    if (knots is null) return FitLinear(samples, positions);
    int count = knots.Count - Degree - 1;
    var spans = new int[samples.Count];
    int bandwidth = GetInterpolationBandwidth(parameters, knots, derivatives, spans);
    var coefficients = new double[count, 2 * bandwidth + 1];
    var coordinates = new double[count, 7];
    if (!FillInterpolationEquations(samples, parameters, derivatives, knots, spans, bandwidth, coefficients, coordinates))
    {
      if (hasSharpKnot) return FitLinear(samples, positions);
      // A singular surface frame cannot give unique UV rates. Keep the original 3D fit.
      try
      {
        return (GeneralBspLineInterpolationCurve.CreateDerivativesDefinedCurve(
            positions, Degree, Parameterization.ChordLength, derivatives, singleSolve: true), null, null);
      }
      catch (InvalidOperationException)
      {
        return (GeneralBspLineInterpolationCurve.InterpolatePositions(positions, maxDegree: 1), null, null);
      }
    }
    if (!Matrix.SolveBandedSystem(coefficients, bandwidth, bandwidth, coordinates, out var controls))
      return hasSharpKnot ? FitLinear(samples, positions)
          : (GeneralBspLineInterpolationCurve.InterpolatePositions(positions, maxDegree: 1), null, null);

    var spatialControls = new List<Vector3D>(count);
    var firstUvControls = new List<Vector3D>(count);
    var secondUvControls = new List<Vector3D>(count);
    for (int row = 0; row < count; row++)
    {
      spatialControls.Add(new(controls[row, 0], controls[row, 1], controls[row, 2]));
      firstUvControls.Add(new(controls[row, 3], controls[row, 4], 0));
      secondUvControls.Add(new(controls[row, 5], controls[row, 6], 0));
    }
    // Clamped ends interpolate their controls. Remove solve roundoff at a
    // shared 3D endpoint without joining the two independent UV endpoints.
    if (positions[0].GetDistance(positions[^1]) == 0)
    {
      spatialControls[0] = positions[0];
      spatialControls[^1] = positions[0];
    }
    var curve = new NURBSCurve(spatialControls, Degree, knots: knots, parameterization: Parameterization.ChordLength);
    if (!MatchesMarchingData(curve, positions, parameters, derivatives))
      return hasSharpKnot ? FitLinear(samples, positions)
          : (GeneralBspLineInterpolationCurve.InterpolatePositions(positions, maxDegree: 1), null, null);
    return (curve, CreateParameterCurve(firstUvControls, knots), CreateParameterCurve(secondUvControls, knots));
  }

  private static (NURBSCurveBase, NURBSCurveBase?, NURBSCurveBase?) FitLinear(
      List<MarchingPoint> samples, List<Vector3D> positions)
  {
    var linear = GeneralBspLineInterpolationCurve.InterpolatePositions(positions, maxDegree: 1,
        parameterization: Parameterization.ChordLength);
    var first = new List<Vector3D>(samples.Count);
    var second = new List<Vector3D>(samples.Count);
    foreach (var sample in samples)
    {
      first.Add(new(sample.U1, sample.V1, 0));
      second.Add(new(sample.U2, sample.V2, 0));
    }
    return (linear, new NURBSCurve(first, 1, null, new(linear.Knots), true, false),
        new NURBSCurve(second, 1, null, new(linear.Knots), true, false));
  }

  /// <summary>Build clamped cubic knot spans on each side of a sharp point.
  /// Share its position row, omit its tangent row and use three knots for C0 continuity.</summary>
  private static List<double>? CreateCornerKnots(List<MarchingPoint> samples,
      List<double> parameters, Vector3D?[] derivatives)
  {
    var knots = new List<double> { 0, 0, 0, 0 };
    var constraints = new List<double>();
    for (int i = 0; i < samples.Count; i++)
    {
      bool corner = i > 0 && i < samples.Count - 1 && samples[i].IsSharpKnot;
      if (corner) derivatives[i] = null;
      constraints.Add(parameters[i]);
      if (derivatives[i].HasValue) constraints.Add(parameters[i]);
      if (!corner && i < samples.Count - 1) continue;

      if (constraints.Count < Degree + 1) return null;
      // For m equations the cubic piece needs m - 4 interior knots.
      // Keep the middle m - 4 constraint parameters so short steps stay local.
      // A position alone gives a simple knot and a tangent adds a second copy.
      for (int j = 2; j < constraints.Count - 2; j++)
        knots.Add(constraints[j]);
      for (int j = 0; j < Degree; j++) knots.Add(parameters[i]);
      constraints.Clear();
      constraints.Add(parameters[i]);
    }
    knots.Add(1);
    return knots;
  }

  /// <summary>Store U and V in X and Y. Each curve owns its knot list and needs no display samples.</summary>
  private static NURBSCurve CreateParameterCurve(List<Vector3D> controls, List<double> knots)
      => new(controls, Degree, null, new List<double>(knots), calculateDerivatives: true, initializeSampleCache: false)
          { Parameterization = Parameterization.ChordLength };

  /// <summary>Keep the original position and tangent error limits after solving.</summary>
  private static bool MatchesMarchingData(NURBSCurve curve, List<Vector3D> positions,
      List<double> parameters, Vector3D?[] derivatives)
  {
    const double tolerance = 1e-8;
    double scale = Math.Max(1, positions.Max(point => point.GetDistance(positions[0])));
    for (int i = 0; i < positions.Count; i++)
    {
      if (!(curve.Evaluate(parameters[i]).GetDistance(positions[i]) <= tolerance * scale)) return false;
      if (derivatives[i] is { } expected &&
          !(curve.CalculateTangent(parameters[i]).GetDistance(expected) <= tolerance * Math.Max(1, expected.Norm())))
        return false;
    }
    return true;
  }

  /// <summary>Repeat t for each tangent equation, then average triples for the interior knots.
  /// At both ends use the midpoint of the first and last intervals, as in The NURBS Book, Eq. (9.23).</summary>
  private static List<double> CreateInterpolationKnots(List<double> parameters, Vector3D?[] derivatives)
  {
    // Keep the arithmetic order of the original all-derivative cubic fit.
    if (parameters.Count > 2 && derivatives.All(value => value.HasValue))
    {
      var cubicKnots = new List<double> { 0, 0, 0, 0, parameters[1] / 2 };
      for (int i = 1; i < parameters.Count - 2; i++)
      {
        cubicKnots.Add((2 * parameters[i] + parameters[i + 1]) / 3);
        cubicKnots.Add((parameters[i] + 2 * parameters[i + 1]) / 3);
      }
      cubicKnots.Add((parameters[^2] + 1) / 2);
      cubicKnots.AddRange(new[] { 1.0, 1.0, 1.0, 1.0 });
      return cubicKnots;
    }
    var constraintParameters = new List<double>(2 * parameters.Count);
    for (int i = 0; i < parameters.Count; i++)
    {
      constraintParameters.Add(parameters[i]);
      if (derivatives[i].HasValue) constraintParameters.Add(parameters[i]);
    }
    var knots = KnotsHelpers.CreateClampedKnots(constraintParameters, Degree);
    if (parameters.Count > 2)
    {
      knots[4] = parameters[1] / 2;
      knots[^5] = (parameters[^2] + 1) / 2;
    }
    return knots;
  }

  /// <summary>Find the largest distance from the diagonal to any of the four active cubic coefficients.</summary>
  private static int GetInterpolationBandwidth(List<double> parameters, List<double> knots,
      Vector3D?[] derivatives, int[] spans)
  {
    int bandwidth = 1;
    int row = 2;
    for (int i = 1; i < parameters.Count - 1; i++)
    {
      int span = SplineBasis.FindSpan(parameters[i], knots, Degree);
      spans[i] = span;
      int lastRow = row + (derivatives[i].HasValue ? 1 : 0);
      bandwidth = Math.Max(bandwidth, Math.Max(lastRow - (span - Degree), span - row));
      row = lastRow + 1;
    }
    return bandwidth;
  }

  /// <summary>For controls P[j], the position row is sum N[j](t) P[j] = C(t).
  /// A selected tangent adds sum N'[j](t) P[j] = C'(t). Both surfaces use the same rows.</summary>
  private static bool FillInterpolationEquations(List<MarchingPoint> samples, List<double> parameters,
      Vector3D?[] derivatives, List<double> knots, int[] spans, int bandwidth, double[,] band, double[,] coordinates)
  {
    Span<double> basis = stackalloc double[8];
    int row = 0;
    for (int i = 0; i < samples.Count; i++)
    {
      var sample = samples[i];
      if (!double.IsFinite(sample.U1) || !double.IsFinite(sample.V1) ||
          !double.IsFinite(sample.U2) || !double.IsFinite(sample.V2)) return false;
      if (i > 0)
      {
        var previous = samples[i - 1];
        if (CrossesParameterSeam(sample.Surface1, previous.U1, previous.V1, sample.U1, sample.V1) ||
            CrossesParameterSeam(sample.Surface2, previous.U2, previous.V2, sample.U2, sample.V2)) return false;
      }
      bool isStart = i == 0;
      bool isEnd = i == samples.Count - 1;
      int positionRow = isEnd ? row + 1 : row;
      int derivativeRow = isEnd ? row : row + 1;
      double derivativeScale = 1;
      if (isStart || isEnd)
      {
        // Clamped cubic ends interpolate their end controls. The adjacent control
        // difference equals C'(t) times the end knot interval divided by three.
        band[positionRow, bandwidth] = 1;
        int firstSlot = isStart ? bandwidth - 1 : bandwidth;
        band[derivativeRow, firstSlot] = -1;
        band[derivativeRow, firstSlot + 1] = 1;
        derivativeScale = (isStart ? knots[4] : 1 - knots[^5]) / Degree;
      }
      else
      {
        SplineBasis.Evaluate(spans[i], parameters[i], knots, Degree, derivatives[i].HasValue ? 1 : 0, basis);
        for (int j = 0; j <= Degree; j++)
        {
          int slot = spans[i] - Degree + j - row + bandwidth;
          band[positionRow, slot] = basis[j];
          if (derivatives[i].HasValue) band[derivativeRow, slot - 1] = basis[4 + j];
        }
      }
      SetCoordinates(coordinates, positionRow, sample.Point, new(sample.U1, sample.V1), new(sample.U2, sample.V2), 1);
      row++;
      if (derivatives[i] is not { } tangent) continue;
      // For each surface solve Su * du/dt + Sv * dv/dt = C'(t) using the stored partial derivatives.
      if (!SurfaceBase.GetSurfaceLocalUvDirection(sample.Du1, sample.Dv1, tangent, out var firstUvRate) ||
          !SurfaceBase.GetSurfaceLocalUvDirection(sample.Du2, sample.Dv2, tangent, out var secondUvRate)) return false;
      if (isStart || isEnd)
      {
        int neighborIndex = isStart ? 1 : i - 1;
        var neighbor = samples[neighborIndex];
        double interval = parameters[neighborIndex] - parameters[i];
        firstUvRate = LimitEndpointRate(firstUvRate, interval, neighbor.U1 - sample.U1, neighbor.V1 - sample.V1);
        secondUvRate = LimitEndpointRate(secondUvRate, interval, neighbor.U2 - sample.U2, neighbor.V2 - sample.V2);
      }
      SetCoordinates(coordinates, derivativeRow, tangent, firstUvRate, secondUvRate, derivativeScale);
      row++;
    }
    return true;
  }

  /// <summary>Near a vanishing surface derivative, the calculated UV rate can be enormous.
  /// If the cubic offset |rate * dt / 3| exceeds the whole UV chord, estimate that rate
  /// from the adjacent samples instead. The signed interval handles either end.</summary>
  private static Vector2D LimitEndpointRate(Vector2D rate, double interval, double deltaU, double deltaV)
  {
    double limit = Degree * Math.Sqrt(deltaU * deltaU + deltaV * deltaV);
    return new(Math.Abs(rate.X * interval) > limit ? deltaU / interval : rate.X,
        Math.Abs(rate.Y * interval) > limit ? deltaV / interval : rate.Y);
  }

  /// <summary>Marching normally stops at boundaries. Avoid fitting through the middle of a closed
  /// surface when two consecutive samples jump between opposite ends of its unit parameter range.</summary>
  private static bool CrossesParameterSeam(SurfaceBase surface, double previousU, double previousV, double u, double v)
      => (Math.Abs(u - previousU) > 0.5 && surface.Evaluate(0, v).GetDistance(surface.Evaluate(1, v)) <= Vector3D.Tolerance)
      || (Math.Abs(v - previousV) > 0.5 && surface.Evaluate(u, 0).GetDistance(surface.Evaluate(u, 1)) <= Vector3D.Tolerance);

  /// <summary>Write one position or scaled derivative in the same column order as the control coordinates.</summary>
  private static void SetCoordinates(double[,] coordinates, int row, Vector3D point, Vector2D firstUv,
      Vector2D secondUv, double scale)
  {
    coordinates[row, 0] = point.X * scale;
    coordinates[row, 1] = point.Y * scale;
    coordinates[row, 2] = point.Z * scale;
    coordinates[row, 3] = firstUv.X * scale;
    coordinates[row, 4] = firstUv.Y * scale;
    coordinates[row, 5] = secondUv.X * scale;
    coordinates[row, 6] = secondUv.Y * scale;
  }

  /// <summary>Orient tangents along the trace and multiply by total length because t runs from zero to one.
  /// Keep derivatives near the ends, sharp turns, uneven steps and curvature changes, plus three neighbors.</summary>
  private static Vector3D?[]? SelectInterpolationDerivatives(List<Vector3D> positions, List<Vector3D> tangents, double length)
  {
    for (int i = 0; i < positions.Count; i++)
    {
      var tangent = tangents[i].Normalize();
      double normSquared = tangent.DistanceSquared();
      if (normSquared == 0 || !double.IsFinite(normSquared))
        return null;
      var chord = positions[Math.Min(i + 1, positions.Count - 1)] - positions[Math.Max(i - 1, 0)];
      tangents[i] = (tangent.DotProduct(chord) < 0 ? -tangent : tangent) * length;
    }
    const double curvatureVariationThreshold = 0.002;
    const int protectedNeighbors = 3;
    var selected = new Vector3D?[positions.Count];
    double minimumDot = Math.Cos(5 * Math.PI / 180) * length * length;
    for (int i = 0; i < selected.Length; i++)
    {
      if (i > 3 && i < selected.Length - 4 &&
          tangents[i].DotProduct(tangents[i - 1]) >= minimumDot &&
          tangents[i].DotProduct(tangents[i + 1]) >= minimumDot)
      {
        double before = positions[i].GetDistance(positions[i - 1]);
        double after = positions[i].GetDistance(positions[i + 1]);
        double previous = positions[i - 1].GetDistance(positions[i - 2]);
        double next = positions[i + 1].GetDistance(positions[i + 2]);
        double shortest = Math.Min(Math.Min(previous, before), Math.Min(after, next));
        double longest = Math.Max(Math.Max(previous, before), Math.Max(after, next));
        if (shortest >= 0.9 * longest)
        {
          // Estimate dT/ds on each side. Divide out the total length because
          // the stored derivatives are unit tangents scaled for normalized chord length.
          var left = (tangents[i] - tangents[i - 1]) * (1 / (length * before));
          var right = (tangents[i + 1] - tangents[i]) * (1 / (length * after));
          // The mean step makes the change in curvature independent of model scale.
          double step = .5 * (before + after);
          if ((right - left).DistanceSquared() * step * step <
              curvatureVariationThreshold * curvatureVariationThreshold) continue;
        }
      }
      for (int k = Math.Max(0, i - protectedNeighbors); k <= Math.Min(selected.Length - 1, i + protectedNeighbors); k++)
        selected[k] = tangents[k];
    }
    return selected;
  }
}
