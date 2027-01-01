# EulerLagrange.jl

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://JuliaGNI.github.io/EulerLagrange.jl/stable)
[![Latest](https://img.shields.io/badge/docs-latest-blue.svg)](https://JuliaGNI.github.io/EulerLagrange.jl/latest)
[![Build Status](https://github.com/JuliaGNI/EulerLagrange.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/JuliaGNI/EulerLagrange.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Coverage](https://codecov.io/gh/JuliaGNI/EulerLagrange.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/JuliaGNI/EulerLagrange.jl)

*EulerLagrange.jl* symbolically derives Euler–Lagrange equations (for regular and degenerate Lagrangians) and Hamilton's equations via [Symbolics.jl](https://github.com/JuliaSymbolics/Symbolics.jl) and compiles them into callable Julia functions with [RuntimeGeneratedFunctions.jl](https://github.com/SciML/RuntimeGeneratedFunctions.jl). It wraps the generated vector fields, two-forms, constraints, and invariants into [GeometricEquations.jl](https://github.com/JuliaGNI/GeometricEquations.jl) equation and problem types for numerical integration with [GeometricIntegrators.jl](https://github.com/JuliaGNI/GeometricIntegrators.jl).

## Installation

EulerLagrange.jl requires Julia 1.12 or later. Install it with the Julia package manager:

```julia
using Pkg
Pkg.add("EulerLagrange")
```

## Overview and Supported Systems

Every workflow follows the same pipeline:

1. Create symbolic state variables (`lagrangian_variables` or `hamiltonian_variables`).
2. Optionally convert a `NamedTuple` of numeric, array, or tuple parameters into symbolic parameters with `symbolize`.
3. Express the Lagrangian or Hamiltonian in terms of those symbolic variables and parameters.
4. Construct a system object, which differentiates the expression and compiles runtime-generated functions for all equations and auxiliary quantities.
5. Wrap the system in a [GeometricEquations.jl](https://github.com/JuliaGNI/GeometricEquations.jl) equation or problem type and integrate it with [GeometricIntegrators.jl](https://github.com/JuliaGNI/GeometricIntegrators.jl).

| System constructor | Formulation | Derived quantities | Generated types |
|:--|:--|:--|:--|
| `LagrangianSystem(L, t, x, v[, params])` | Regular Lagrangian $L(t, x, v)$ | $\vartheta, f, g$, residual `EL`, $2n \times 2n$ two-form $\omega$, Hessian $M$, constraints $\phi, \psi$ | `LODE`, `LODEProblem` |
| `DegenerateLagrangianSystem(K, H, t, x, v[, params])` | Degenerate Lagrangian $L = K - H$ | $\vartheta, f, g$, $n \times n$ two-form $\omega$, inverse $\sigma$, vector field $\dot{x} = \sigma \nabla H$, constraints $\phi, \psi$, invariant $H$ | `ODE`, `ODEProblem`, `LODE`, `LODEProblem`, `LDAE`, `LDAEProblem` |
| `HamiltonianSystem(H, t, q, p[, params])` | Hamiltonian $H(t, q, p)$ | Vector fields $v, f, \dot{z}$ and residuals `EH`, `EHq`, `EHp` | `HODE`, `HODEProblem` |

## Usage Examples

Both `EulerLagrange` and `GeometricIntegrators` export `LagrangianSystem`, `DegenerateLagrangianSystem`, and `HamiltonianSystem`, so qualify those constructors with `EulerLagrange.` when both packages are loaded with `using`.

### Regular Lagrangian System

For a one-dimensional particle in a quadratic potential $L(x, v) = \frac{1}{2} v \cdot v - \frac{1}{2} x \cdot x$:

```julia
using EulerLagrange
using GeometricIntegrators
using LinearAlgebra

t, x, v = lagrangian_variables(1)
L = v ⋅ v / 2 - x ⋅ x / 2
lag_sys = EulerLagrange.LagrangianSystem(L, t, x, v)

tspan = (0.0, 10.0)
tstep = 0.01
q₀ = [1.0]
p₀ = [0.5]

lprob = LODEProblem(lag_sys, tspan, tstep, q₀, p₀)
sol = integrate(lprob, Gauss(1))
```

### Symbolic Parameters

Use `symbolize` on a `NamedTuple` of reference parameter values (numbers, arrays, or tuples) to build symbolic parameters. Pass the symbolic parameters to the system constructor and concrete values to the problem constructor via `parameters`:

```julia
params = (α = 5.0,)
sparams = symbolize(params)

L = v ⋅ v / 2 - sparams.α * (x ⋅ x) / 2
lag_sys = EulerLagrange.LagrangianSystem(L, t, x, v, sparams)
lprob = LODEProblem(lag_sys, tspan, tstep, q₀, p₀; parameters = params)
sol = integrate(lprob, Gauss(1))
```

### Hamiltonian System

For a harmonic oscillator $H(q, p) = \frac{1}{2} p \cdot p + \frac{1}{2} k \, (q \cdot q)$:

```julia
using EulerLagrange
using GeometricIntegrators
using LinearAlgebra

t, q, p = hamiltonian_variables(1)
params = (k = 0.5,)
sparams = symbolize(params)

H = p ⋅ p / 2 + sparams.k * (q ⋅ q) / 2
ham_sys = EulerLagrange.HamiltonianSystem(H, t, q, p, sparams)

hprob = HODEProblem(ham_sys, (0.0, 10.0), 0.01, [0.5], [0.0]; parameters = params)
sol = integrate(hprob, Gauss(1))
```

### Degenerate Lagrangian System

A degenerate Lagrangian of the form $L(x, v) = K(x, v) - H(x)$ produces `ODEProblem`, `LODEProblem`, and `LDAEProblem` instances with the Hamiltonian $H$ attached as an invariant. For the two-dimensional Lotka–Volterra system:

```julia
using EulerLagrange
using GeometricIntegrators
using LinearAlgebra

t, x, v = lagrangian_variables(2)
params = (a₁ = -1.0, a₂ = -1.0, b₁ = 1.0, b₂ = 2.0)
sparams = symbolize(params)

ϑ(x, p) = [log(x[2]) / x[1] / 2, -log(x[1]) / x[2] / 2]
H(x, p) = p.a₁ * x[1] + p.a₂ * x[2] + p.b₁ * log(x[1]) + p.b₂ * log(x[2])

deg_sys = EulerLagrange.DegenerateLagrangianSystem(ϑ(x, sparams) ⋅ v, H(x, sparams), t, x, v, sparams)

tspan = (0.0, 10.0)
tstep = 0.01
q₀ = [2.0, 1.0]
p₀ = ϑ(q₀, params)
λ₀ = zero(q₀)

oprob = ODEProblem(deg_sys, tspan, tstep, q₀; parameters = params)
lprob = LODEProblem(deg_sys, tspan, tstep, q₀, p₀; parameters = params)
dprob = LDAEProblem(deg_sys, tspan, tstep, q₀, p₀, λ₀; parameters = params)
sol = integrate(lprob, Gauss(1))
```

## Example: Symbolically Derived Double Pendulum

Defining the double-pendulum Hamiltonian $H(\theta_1, \theta_2, p_1, p_2)$ symbolically with
`hamiltonian_variables(2)`, `symbolize(params)`, and `EulerLagrange.HamiltonianSystem` compiles
the equations of motion automatically: wrapping `ham_sys` in `HODEProblem` drives symplectic
`Gauss(2)`, while passing `functions(ham_sys).ż` to `ODEProblem` drives classical `RK4()` with no
hand-derived derivatives:

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="https://juliagni.github.io/GeometricFigures.jl/animations/euler_lagrange/double_pendulum_dark.webp">
  <source media="(prefers-color-scheme: light)" srcset="https://juliagni.github.io/GeometricFigures.jl/animations/euler_lagrange/double_pendulum_light.webp">
  <img alt="Chaotic double pendulum symbolically compiled with EulerLagrange.HamiltonianSystem: symplectic Gauss(2) keeps normalized energy error bounded near 1e-5 with no secular drift, while explicit RK4 drifts steadily upward by orders of magnitude." src="https://juliagni.github.io/GeometricFigures.jl/animations/euler_lagrange/double_pendulum_light.webp" width="100%">
</picture>

Reproduce this animation from the repository root (requiring `img2webp` on `PATH`, or pass
`--keyframes-only` for static PNGs):

```sh
julia --startup-file=no --project=docs -e 'using Pkg; Pkg.instantiate()'
julia --startup-file=no --project=docs scripts/readme_animations.jl --results-dir results
```

## Code Generation Options and Inspection

All three system constructors (`LagrangianSystem`, `DegenerateLagrangianSystem`, `HamiltonianSystem`) accept four keyword arguments controlling symbolic preprocessing and code generation:

- `simplify = false`: apply `Symbolics.simplify` before differentiating (and to $\sigma$ and $\dot{x}$ in `DegenerateLagrangianSystem`). Off by default because simplification typically increases both build and evaluation cost.
- `scalarize = true`: apply `Symbolics.scalarize` to expand array expressions into scalar components.
- `cse = true`: enable common subexpression elimination in `Symbolics.build_function`.
- `nanmath = false`: emit `NaNMath` variants of functions such as `log`, `sqrt`, and `^`. Off by default so out-of-domain inputs throw a `DomainError` rather than propagating `NaN`.

Every system object supports inspection through exported accessors:

- `lagrangian(sys)` or `hamiltonian(sys)`: symbolic Lagrangian or Hamiltonian expression.
- `variables(sys)`: tuple of symbolic variables `(t, x, v)` or `(t, q, p)`.
- `parameters(sys)`: symbolic parameter `NamedTuple`.
- `equations(sys)`: `NamedTuple` of symbolic expressions (such as `L`, `EL`, `ϑ`, `f`, `g`, `ω`, `M`, `ϕ`, `ψ`, or `H`, `EH`, `v`, `f`, `ż`).
- `functions(sys)`: `NamedTuple` of compiled runtime-generated functions for the system's equations, vector fields, two-forms, and constraints.

See the [Caveats](https://JuliaGNI.github.io/EulerLagrange.jl/stable/caveats/) page for guidelines on writing clean symbolic expressions (such as `x ⋅ x` instead of `x' * x` and `α * (x ⋅ x)` instead of `α * x ⋅ x`) and on passing initial-guess vector fields via the `v̄` and `f̄` keyword arguments on `LODE`, `LODEProblem`, `LDAE`, and `LDAEProblem`.

## Documentation

Full documentation is hosted online:

- [Stable documentation](https://JuliaGNI.github.io/EulerLagrange.jl/stable)
- [Latest documentation](https://JuliaGNI.github.io/EulerLagrange.jl/latest)

Topic pages:

- [Hamiltonian Systems](https://JuliaGNI.github.io/EulerLagrange.jl/stable/hamiltonian/)
- [Lagrangian Systems](https://JuliaGNI.github.io/EulerLagrange.jl/stable/lagrangian/)
- [Degenerate Lagrangian Systems](https://JuliaGNI.github.io/EulerLagrange.jl/stable/degenerate_lagrangian/)
- [Caveats](https://JuliaGNI.github.io/EulerLagrange.jl/stable/caveats/)
- [Library](https://JuliaGNI.github.io/EulerLagrange.jl/stable/library/)

## References

If you use EulerLagrange.jl in your work, please consider citing it by

```bibtex
@misc{Kraus:2023:EulerLagrange,
  title={EulerLagrange.jl: Code generation for Euler-Lagrange equations in Julia},
  author={Kraus, Michael},
  year={2023},
  howpublished={\url{https://github.com/JuliaGNI/EulerLagrange.jl}},
  doi={10.5281/zenodo.8241048}
}
```

## Contributing

Contributions are welcome. See [CONTRIBUTING.md](CONTRIBUTING.md) for git-hook setup.
