# Verification protocol

This file gives the definitions, sampling rules and parameters behind the numbers of Section 3 of the article.
The commands that print each number are listed in the README; their outputs are archived in `results/`.

## 1. Conventions

- **Time step.** Δt is the step actually taken, T/N with N = round(T/dt) (`meta.dtEffective`).
- **Error.** Unless stated otherwise, the maximum of |q_j − q_j^ref| over both components, the grid and the
  stored output times.
- **Output times, split-step solvers.** Every k-th time step, k = max(1, ⌊N/400⌋), and the final time. Every step
  is therefore stored when N < 800.
- **Output times, Caputo solver.** For each of min(N, 400) + 1 equally spaced target times, the first mesh point
  at or after it. The set of output times depends on the level of a convergence study.
- **Under-sampled coefficients.** If β, γ or g departs from its linear interpolation between two outputs by more
  than 5 % of max(1, max|·|), the exact error of the split-step models is taken over every time step, and the run
  says so (`exact.errorSampling`). Example: β = γ = 300 sin 40πt, T = 20, Δt = 0.002. The outputs fall at one phase
  of the coefficients and give 2.5e-11; the maximum over every step is 0.50. The probe uses one interior point per
  interval and is itself an estimate.
- **Observed order.** Computed from unrounded errors of consecutive levels.

## 2. Quadrature of the coefficients

The split-step solver integrates β and g with Simpson's rule on half steps, the nonlinear phase with one
gain-weighted Simpson panel per step, and a time-dependent V(x,t) with one Simpson panel per step. Each run
compares these quadratures with adaptive reference integrals (panels doubled from 4096 until two tables agree to
1e-8) and warns when they differ by more than 1e-6 (`meta.quadrature`). V is checked at 16 grid points and at the
maxima of |V| at t = 0 and T. The reference tables are also compared with a composite 3-point Gauss–Legendre rule,
which detects coefficients aliased on the Simpson nodes. Convergence levels that fail this test are listed in
`convergence.unresolved` and give no order. These checks are estimates, not a certification.

## 3. Validity of the exact references

The exact error measures the time integrator only if the reference solves the same discrete periodic problem.

1. **Periodization.** The classical reference is the soliton periodized over the box, Σ_m p(x + mL, τ), so the
   soliton may cross x = ±L/2. The defect has a scale estimated as 96 η³ sech(2ηL), and its effect on the error as
   that scale times max(1, |τ|). Exact mode is refused when 2 sech(ηL) > 1e-3.
2. **Spatial truncation.** Estimated from the soliton spectrum, π sech(π(k + 2ξ)/(4η)), at the largest grid
   wavenumber πNx/L. It refers to the initial soliton only; the spatial error can grow beyond it with time.
3. **Fractional profiles.** The profile is computed centred at a node. A centre whose shifted profile has a relative
   residual above 1e-9 is moved to the nearest node, and a residual that remains above 1e-9 enters the floor.
4. **Rounding.** About 1e-12 of the peak.

The four contributions, scaled by exp(max G) and max(1, max|τ|) where they grow, form the reference floor
(`exact.refFloorParts`). Orders are omitted where the error is below ten times the floor, and a warning names the
dominant part and the L or Nx that removes it.

## 4. A posteriori test of the orders

For each level the study fits e = C h^p + S to three consecutive levels h_a > h_b > h_c, where p solves
(e_a − e_b)/(e_b − e_c) = (h_a^p − h_b^p)/(h_b^p − h_c^p). An order is withheld when

- the errors do not decrease, or no p > 0 fits them;
- the step-independent part S exceeds 10 % of the error (`convergence.saturated`);
- the error exceeds 10 % of the peak modulus (`convergence.preasymptotic`).

The 10 % thresholds are conventions. With S equal to 10 % of the finer error, a second-order method shows
log2(0.9·4 + 0.1) = 1.89, so the first one limits the distortion of the order to about 0.11.

A study with two levels cannot separate S and publishes no order.

`src/php/tests/sweep.php` applies the test to 636 admitted configurations of `classic-exact` with β = γ = 1,
g = V = 0. In the 360 four-level studies 121 orders are published: 99 lie within 0.05 of 2, 115 within 0.1 and all
within 0.23. The six beyond 0.1 (1.77–1.78) are at the coarsest published level. The 276 two-level studies publish
none.

## 5. Parameters of the convergence runs (Table 3)

| Case | Data |
|---|---|
| `classic-exact` | β = 1 + 0.5 cos 2t, g = 0.05 sin t, γ = β e^{−2G}; η = 0.6, ξ = 0.15, x₀ = 10, c ∝ (1, 0.6 + 0.4i); L = 80, Nx = 512, T = 10 |
| `space-exact` | same β and g; α = 1.5 (also 1.2 and 1.8), η = 0.5, x₀ = 0; L = 80, Nx = 512, T = 10 |
| General coefficients | β = 1 + 0.8 sin 4t, γ = 1 + 0.5 cos t, g = 0.02 sin t, V = −0.01 x² (1 + 0.5 sin t); solitons η = 0.5, ξ = −0.25, x₀ = −8, c ∝ (1, 1) and η = 0.6, ξ = 0.25, x₀ = 8, c = (1, 0); L = 60, Nx = 512, T = 5. Reference: Δt = 7.8125e-4. Errors over the 51 times 0, 0.1, …, 5 |
| `caputo-mms` | ν = 0.6, β = 1 + 0.5 cos 2t, γ = 1 + 0.3 sin t, g = 0.1 cos t, V = 0.05 cos(x/2)(1 + t); ψ the soliton profile with η = 0.25, ξ = −0.25, c ∝ (1, 0.5 − 0.5i); L = 60, Nx = 256, T = 1 |
| Mittag-Leffler, ν = 1/2 | β = 1, γ = g = V = 0, q(x,0) = c e^{ix}; L = 2π, Nx = 64, T = 1/4, r = 3 |

The last self-convergence order of the general case, 2.013, is slightly above 2 because the reference itself
carries an error of order (Δt/8)².

## 6. Additional checks (`src/python/verification_checks.py`)

| Section | Protocol |
|---|---|
| `anderson` | one soliton, polarization ∝ (1, 0.7i), β = γ = 1, g = V = 0, L = 40, Nx = 512, T = 1, automatic r; ν from 0.05 to 0.99, peak amplitude 2η from 0.5 to 4; plain Picard (N = 64) and Anderson depth 10 (N = 64, 256) |
| `corner` | same problem; amplitudes 4 to 10 (N = 64, 256), Anderson depths 0, 2, 5, 10, 20 on the 28 cases with N = 64, and the largest P(t_n)/P(0) of every run. `src/php/tests/corner.php` repeats the amplitude part with the PHP core (`results/corner_php.txt`). At ν = 0.05 rounding decides how close a run comes to the limit of 100 iterations: amplitude 8 with N = 64 takes 98 in PHP and stops in Python; amplitude 10 with N = 256 takes 78 in PHP and 97 in Python. Elsewhere the counts are equal, except for amplitude 6 (49 and 52) and 10 (71 and 70) at ν = 0.05, N = 64 |
| `domain` | stationary fractional solitons (μ = 1), α = 1.2, 1.5, 1.8; L = 40 to 320 at Δx = 0.156 against L = 640, Nx = 4096; Petviashvili tolerances 1e-6 to 1e-12; exact-mode orders on L = 40, 80, 160 |
| `collision` | `space-collision`, T = 25, Δt = 0.01, L = 160 against L = 320 at equal Δx; each run computes its initial profiles on its own domain; difference on \|x\| ≤ 60 |
| `mittag` | q = E_ν(−it^ν) e^{ix} q₀, ν from 0.1 to 0.99, L = 2π, Nx = 16, T = 1/4, normalized q₀; E_ν summed from its power series; maximum over all time nodes |
| `alpha2`, `alpha2limit` | α = 2 against the classical model; α = 1.9 to 1.999 against α = 2 |
| `independent` (b) | uniform data q₀ = 0.8 (1, 0.6i)/\|·\|, γ = 1, g = 0.1, T = 1; fractional Adams–Bashforth–Moulton with 2¹³, 2¹⁴ and 2¹⁵ steps, Richardson-extrapolated with its observed order |
| `independent` (c) | `space-collision` data, α = 1.5, L = 160, T = 10, Δt = 0.0025; Crank–Nicolson with the fractional centred difference through its lattice symbol on the same periodic grid |

"Independent" means written separately, by the same authors, with other formulations. It is not an external
validation. The residual of (c) after extrapolation in Δx includes the time errors of both schemes.

### Power bound of the L1 scheme

For g ≤ 0 and no forcing, ‖uⁿ‖ ≤ ‖u⁰‖ on any mesh, for the exact solution of the implicit step. The step reads
a_nn uⁿ = Σ_{k<n} (a_{n,k+1} − a_{n,k}) u^k + a_{n,1} u⁰ + (terms), the sum over 1 ≤ k ≤ n − 1. In the real part of the
inner product with uⁿ the dispersion, the nonlinearity and the real potential vanish, and g‖uⁿ‖² ≤ 0. The weight
a_{n,k} is the mean of (t_n − s)^{−ν}/Γ(1 − ν) over [t_{k−1}, t_k], so it increases with k, and the coefficients on the
right are positive with sum a_nn. Hence ‖uⁿ‖ ≤ max_{k<n} ‖u^k‖, and the bound follows by induction. It controls the
power; it is not a proof of convergence.

## 7. Cross-check of the PHP and Python implementations

`crosscheck.py` reruns ten cases (the eight presets, plus ν = 0.1 and ν = 1 in the Caputo model) on shortened runs
(T ≤ 10, N ≤ 300). A case passes only if

- the component powers, relative to the initial total power, agree within 1e-12;
- the Hamiltonian, relative to max(1, max|H|), agrees within 5e-12;
- the peak agrees within 1e-8 and the final complex field within 1e-7, the rounding of the exported values;
- the nonlinear solver uses the same number of iterations at every step.

The Python code is a port. The comparison detects translation, language and FFT errors, not errors in the
specification of the schemes.
