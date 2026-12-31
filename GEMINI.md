# Project Context & Guidelines (Julia)

## Environment & Execution
- Always activate the local project environment (`--project=.`) when invoking Julia from the shell.
- **Never run `Pkg.test()`** for iterative development—it spawns a fresh process and pays full precompilation overhead. Instead, run individual test files via `include("test/*.jl")` (or `include("test/runtests.jl")` for the full suite) in a persistent/Revise-enabled session or with `julia --project=. -e 'using Pkg; ...'` only when necessary.
- **Do not add or modify dependencies** in `Project.toml` / `Manifest.toml` without explicit approval. Prefer existing dependencies and `Base` / `LinearAlgebra` stdlibs.

## Code Style & Architecture
- Follow the [BlueStyle](https://github.com/JuliaDiff/BlueStyle) convention (4-space indentation, `snake_case` functions/variables, `CamelCase` types/modules, `SCREAMING_SNAKE_CASE` constants).
- Keep functions small, pure, and composable; prefer multiple dispatch over large `if/else` chains or type-checking branches.
- Add concise docstrings (using `"""`) for all exported functions and public structs, including units, coordinate frames, and input/output types where applicable.
- Do not modify `Manifest.toml` directly. Keep experimental scripts out of `src/`.

## Performance & Numerical Discipline
- **Type stability:** Write functions that are type-stable (avoid abstractly typed struct fields, untyped globals, or containers like `Vector{Any}`). Verify hot paths with `@code_warntype` when relevant.
- **Allocations:** Avoid unnecessary allocations inside tight loops or ODE right-hand sides. Use in-place mutating variants (`f!`) for large arrays, and prefer `StaticArrays` (`SVector`/`SMatrix`) or tuples for small fixed-size state vectors (e.g., 3D position/velocity).
- **Automatic Differentiation (`ForwardDiff.jl`):** Do not overly constrain function signatures to `Float64` (e.g., use `Real` or leave numeric types parameterized) so `Dual` numbers propagate cleanly. Avoid allocating `zeros(Float64, ...)` when you mean `zeros(T, ...)` or `similar(...)`.
- **Angles & Numerics:** Use `rem2pi` / `mod2pi` for angle wrapping and standard library routines (`sincos`, `muladd`, `hypot`) rather than manual equivalents where precision matters.

## Verification & Testing
- Every bug fix or new feature must include corresponding unit tests under `test/` using `Test`.
- When modifying numerical algorithms or legacy translations, include regression tests comparing against known analytical solutions or reference outputs with explicit tolerances (`isapprox` / `≈` with justified `atol`/`rtol`).
- Before finishing, report which test files were actually run and whether any checks were skipped.

## Agent Behavior
- Ask before staging, committing, or pushing git changes.
- Keep edits minimal and scoped to the request—do not opportunistically refactor unrelated modules.
- If a test or precompilation fails 3 times consecutively on the same root cause, stop, summarize the error, and ask for direction rather than guessing.

## Benchmarking
Benchmarking should run the following inside a clean Julia session:
```
using OrbitPropagationLibrary
using OrbitPropagationLibrarySOFA
using BenchmarkTools

jd0, _ = datevec2jdate([2020.0, 1, 10, 19, 0, 0])
jdf, _ = datevec2jdate([2020.0, 1, 11, 19, 0, 0])

state0 = build_cartesian_state(
    [33333.0, 22222, -44444, 0.40731, 2.191364, 1.401164],
    jd0,
    :J2000,
)
output = build_base_output(-1.0, [:state], :J2000, jdf)
options = build_numerical_options(
    use_non_spherical = true,
    use_third_body_sun = true,
    use_third_body_moon = true,
    use_solar_radiation_pressure = true,
    area = 1.0,
    mass = 50.0,
    degree = 20,
    order = 20,
)
input = build_numerical_input(state0, options, output)
bench = @benchmark propagate(input).state[1]
avg_time = mean(bench.times)
```

# Conventions
Unless explicitly stated otherwise, coordinate frame rotations are passive.

Absolute time variables should have the time scale (TT, UTC, etc.) included as part of the variable name. Simple duration variables do not need a time scale.

The standard units used are kilometers and seconds.

# Safety
Never modify `src/` when prompted to analyze or plan.
