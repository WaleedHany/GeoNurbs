namespace GeoNurbs.Geometry.Surfaces;

/// <summary>Explicit accuracy and iteration limits for isolated curve/surface intersection refinement.</summary>
public sealed record CurveSurfaceIntersectionSettings
{
    /// <summary>Recompute outward corrections at parameter bounds before trying the original clipped step. False restores the previous correction path.</summary>
    public bool UseBoundAwareCorrection { get; init; } = true;
    /// <summary>Enable bounded distance minimization after other contact recovery fails. Set true to restore this search; disabled for the current experiment.</summary>
    public bool UseDistanceMinimizationFallback { get; init; } = false;
    /// <summary>Try projecting both candidate curve-interval endpoints after positional and tangential correction fail near tangency. Set false to disable this recovery.</summary>
    public bool UseEndpointProjectionRecovery { get; init; } = true;
    /// <summary>Recover failed contacts from a signed-gap or tangent-alignment sign change. Set false to restore the previous recovery flow.</summary>
    public bool UseBracketedContactRecovery { get; init; } = true;
    /// <summary>Maximum safeguarded root-finding steps inside one candidate curve interval.</summary>
    public int MaximumBracketedContactIterations { get; init; } = 64;
    /// <summary>Maximum verified curve/surface gap in model units; retains the legacy 1e-8 default.</summary>
    public double PositionTolerance { get; init; } = 1e-8;
    /// <summary>Positional gap required by tangential recovery, in model units; tighter than the general acceptance tolerance to localize flat contacts.</summary>
    public double TangencyPositionTolerance { get; init; } = 1e-12;
    /// <summary>Maximum separation of returned positions considered duplicates, in model units.</summary>
    public double DuplicatePointTolerance { get; init; } = 1e-6;
    /// <summary>Absolute model-unit padding for candidate bounds; independent of coordinate origin.</summary>
    public double BoundsPadding { get; init; } = 1e-8;
    /// <summary>Maximum |unit curve tangent dot unit surface normal| considered near tangency.</summary>
    public double NearTangencyDotTolerance { get; init; } = .02;
    /// <summary>Maximum tangent/normal dot magnitude accepted by the tangential contact corrector.</summary>
    public double TangencyDotTolerance { get; init; } = 1e-10;
    /// <summary>Maximum correction measured as a fraction of each candidate parameter interval.</summary>
    public double ParameterCorrectionTolerance { get; init; } = 1e-10;
    /// <summary>Minimum perpendicular column norm after QR column normalization; dimensionless rank test.</summary>
    public double RelativeRankTolerance { get; init; } = 1e-12;
    /// <summary>Maximum iterations of ordinary positional correction.</summary>
    public int MaximumPositionIterations { get; init; } = 40;
    /// <summary>Maximum iterations of the augmented tangential correction.</summary>
    public int MaximumTangencyIterations { get; init; } = 30;
    /// <summary>Maximum full/halved correction trials per iteration.</summary>
    public int MaximumBacktrackingAttempts { get; init; } = 11;
    /// <summary>Maximum iterations of the bounded one-dimensional distance search.</summary>
    public int MaximumDistanceSearchIterations { get; init; } = 64;
    /// <summary>Maximum iterations when projecting one curve point onto a bounded surface patch.</summary>
    public int MaximumProjectionIterations { get; init; } = 20;
}
