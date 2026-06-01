# Temperature Evolution Convergence Failure Analysis

## Summary

The finite-temperature boson star relaxer **fails to converge at T = 0.006** during temperature-stepping evolution, even though it converges smoothly through T = 0.0055. This document presents the root cause and solutions.

## Failure Point

- **Fails at**: T = 0.006 (step 12 of ~20 to reach T_target = 0.01)
- **Successfully converged through**: T = 0.0055 (8 Newton iterations)
- **Grid configuration**: 200 grid points, 200 interior degrees of freedom

## Root Cause: Large Thermodynamic Source Term

The eta (η) field evolution equation is:

$$\frac{d\eta}{dr} + \frac{2\eta}{r} + \frac{d\alpha/dr}{\alpha}\eta + X_s \sigma F = 0$$

where **F = ∂P/∂σ²** is a thermodynamic conjugate derived from thermal pressure.

### Diagnostic Output at Failure (T = 0.006, Grid Point 174)

At the grid point with maximum residual error (rbar=0.874, r=6.96):

```
Field values:
  sigma = 9.434e-03
  eta = -3.267e-03
  alpha = 9.012e-01
  Xs = 1.0994
  T_local = 6.658e-03
  mu_chem = 9.878e-01

Thermodynamic conjugates:
  F = ∂P/∂σ² = 0.1744  ← LARGE!
  s = entropy = 1.123e-03
  n = particle conjugate = 8.295e-03
  Upsilon = -8.303e-03

Eta equation residual components:
  dη/dr = -1.383e-03
  2η/r = -9.389e-04
  (dα/dr/α)·η = -5.095e-05
  X_s·σ·F = 1.808e-03  ← DOMINANT SOURCE
  ───────────────────
  R.eta = -5.640e-04   ← UNBALANCED!
```

## Physical Interpretation

1. **The source term Xs·σ·F ≈ 1.8e-03** acts as a large, positive "driving" force on eta
2. **The derivative terms (dη/dr + 2η/r) ≈ -2.32e-03** act as a negative damping
3. **The mismatch** R.eta = -5.64e-04 indicates the field profile cannot simultaneously satisfy:
   - The differential equation (at interior points)
   - The boundary condition (η = 0 at infinity)
   - The thermal source term

## Why This Happens at Higher Temperatures

- **Thermal pressure grows as T⁴**, becoming significant for T ≥ 0.005
- **F = ∂P/∂σ² has competing contributions:**
  - Scalar piece: ∂P_scalar/∂σ² (temperature-independent)
  - Thermal piece: ∂P_thermal/∂σ² (temperature-dependent, grows with T)
- **Suppression factor**: Only partially active due to `decay_exponent=100` and the high suppression at grid indices 174+
- **Finite-difference artifacts**: The thermodynamic conjugates are computed via finite differences (step=1e-8), which may introduce numerical noise in the thermal derivatives

## Hypothesis: Grid Resolution Insufficient

The 200-point grid has spacing:
- At rbar=0.874: Δr ≈ 0.06 (interior spacing)
- At rbar=0.87-0.90: Spacing transitions from ~0.2 to ~100s

The large thermal source term requires **finer radial resolution** to resolve the eta field gradient profile accurately.

## Potential Solutions

### 1. **Increase Grid Resolution** (Recommended First Step)
Try `n_gridpoints = 400` or `500`:
- Doubles radial resolution
- More points to resolve steep gradients in eta
- Computational cost increases by ~4x per Newton iteration

### 2. **Reduce Temperature Step Size**
Try `temperature_step = 1e-4` or `2e-4` instead of 5e-4:
- Smaller steps allow Newton solver to better adapt
- More relaxation stages overall
- May allow smoother continuation across the T=0.006 transition

### 3. **Reduce Finite-Difference Step for Conjugates**
Try `jacobian_fd_step = 1e-9` or `1e-10`:
- May reduce noise in thermal derivative computation
- Could improve conditioning of source term

### 4. **Adaptive Temperature Stepping**
Modify the solver to:
- Use smaller steps near the failure temperature
- Adjust step size based on convergence difficulty
- Scale temperature steps by Newton iteration count

### 5. **Alternative: Reformulate Thermal Coupling**
The root issue is the large source term. Consider:
- Analytical derivatives for thermodynamic conjugates (instead of finite-diff)
- Different regularization of eta near boundary
- Modified boundary condition treatment for higher T

## Recommended Test Sequence

1. **Test 1**: Increase `n_gridpoints` to 400 with current parameters
2. **Test 2**: If Test 1 works, try `n_gridpoints = 300` (find minimum)
3. **Test 3**: Try `temperature_step = 1e-4` with original 200 points
4. **Test 4**: Combine: `n_gridpoints = 300` + `temperature_step = 2e-4`

## Implementation Notes

- The diagnostics have been added to the code (see `print_field_diagnostics()` and `print_residual_components()`)
- These are activated when a temperature step fails
- Output goes to stdout with `[DIAG]` prefix for easy filtering

## Files Modified

- `solver.h`: Added diagnostic method declarations
- `solver.cpp`: Added diagnostic implementations and failure-point output calls

## See Also

- `FiniteTempRelaxer.par`: Parameter file with tunable values
- `run_output.log`: Log from initial failure run
- Solver code: `de_dr`, `2η/r`, conjugate calculations in `compute_residuals()`
