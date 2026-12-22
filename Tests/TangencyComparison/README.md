Run from the THREE.CAD.Editor solution directory:

```powershell
dotnet run --project Tests/TangencyComparison -c Release
```

This harness compares the active book UV-basis classifier with a frozen copy
of the previous orthonormal-frame classifier. Both use the production geometry
sources. It checks classifications and physical tangent lines, allowing for
direction sign and branch order, across skewed, scaled, reversed and swapped
parameter charts. It also checks marching through tangential and crossing
quadratic graphs and classification of rational tangent cylinders.

Fixed-grid recovery checks use an off-grid NURBS saddle/plane crossing in both
surface orders. They exercise the production cell corrector, control-bound
recovery and branch dispatcher, and the complete non-adaptive solve. They reject
normal matches with a residual position gap and corrections outside a cell pair.

Contact-refinement checks also verify reuse of exact classifications, a single
classification per surface for unchanged contacts and crossing candidates,
corrected UV results, failed-correction isolation, and early exits without a result.
The derivative counter follows the U-second-partial call so it covers both
production derivative-bundle variants. Already-correct contact avoids computing
second derivatives for correction; the initial classification is still reused.
Tracing checks count curvature evaluations to confirm both orientations of each
crossing branch and the no-direction fallback reuse the initial classification.

The timing loop warms both paths, alternates their order and reports the median
of nine batches for analytic graphs and rational cylinders. These measurements
cover classification only, not a complete intersection solve. Use the existing
editor solve timer to compare the same saved scene across versions.

To restore production's orthonormal calculation, uncomment both retained blocks
in `ClassifyTangency` (frame construction and curvature calculation). Comment out
the normal-only setup and the book-method call with its failure return. Leave
the shared scale calculation and subsequent code active.

The book alternative constructs the coefficients in Section 6.4.1,
Equations (6.58)-(6.65). The shared eigenvalue solver still finds the quadratic's
null directions; those UV directions are mapped back into 3D and normalized.
The existing relative coefficient thresholds now operate in surface A's UV
basis, so borderline classifications can depend on parameter scaling. This
experiment does not establish equivalence for every ill-conditioned surface.
