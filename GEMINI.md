# Project Context & Guidelines (Julia)

## Environment & Execution
- This package targets **Julia 1.12** and later and uses a Pkg workspace (`[workspace] projects = ["test"]` in `Project.toml`).
- Activate `--project=.` when running package code from the shell, and **`--project=test`** when running tests or benchmarks (`Test`, `Aqua`, and `BenchmarkTools` live in `test/Project.toml`, not the root `Project.toml`).
- **Never run `Pkg.test()`** for iterative development—it spawns a fresh process and pays full precompilation overhead. Instead, run the full suite with `julia --project=test test/runtests.jl` (or via Kaimon MCP's `run_tests`), or run individual test files in a persistent/Revise-enabled `--project=test` session. Note that `test/Propagations/Numerical.jl` and `test/Extras/aqua.jl` rely on `test/runtests.jl` for their `using` statements, so load `OrbitPropagationLibrary`, `OrbitPropagationLibrarySOFA`, `Test` (and `Aqua` if needed) before calling `include(...)` on them directly.
- **Kaimon MCP server (when connected):** Check availability with `ping` before falling back to shell `julia`. Prefer Kaimon's persistent Revise-enabled `--project=test` REPL (`ex(e="...", q=false)`), `run_tests` / `check_tests` for full-suite runs, and `manage_repl(command="restart")` whenever `struct` definitions change (since Revise cannot reload redefined structs). Note that the connected REPL session may be bound to `test/`, so pass `path` explicitly to `grep_code`/`search_code` when searching the full repo.
- **Do not add or modify dependencies** in `Project.toml` or `test/Project.toml`, and **do not modify `Manifest.toml` directly**, without explicit approval. Prefer existing dependencies and `Base` / `LinearAlgebra` stdlibs.

## Codebase Overview
- **Companion & core dependencies:**
  - `OrbitPropagationLibrarySOFA`: parametric `JulianDate{T}` / `JDate{T}` / `MJDate{T}`, `datevec2jdate`, `convert_jd`, `juliancentury`, `convert_state`, `convert_posvel`, and IAU-76/FK5 frame rotation matrices (`mod2j200076_matrix`, `tod2mod76_matrix`, `pef2tod76_matrix`, `itrf2pef76_matrix`).
  - `OrbitPropagationLibraryNRLMSIS`: atmospheric density via `getDensity(jd, lat, lon, alt[, ws])` with reusable `OplMsis_Workspace{T}` (`getMsisWorkspace(T)`).
  - Ecosystem & stdlib packages: `OrdinaryDiffEqTsit5` (`ODEProblem`, `solve`, `Tsit5()`), `ForwardDiff` (direct dual-number STM propagation), `StaticArrays`, `DataFrames`, `LinearAlgebra`, `SparseArrays`.
- **Source layout (`src/`):**
  - `OrbitPropagationLibrary.jl`: module root, physical constants (`μ`, `μMOON`, `μSUN`, `AU`, `REarth`, `RSun`, `ω_earth`, `e_earth`), and index constants (`pos_inds`, `vel_inds`).
  - `TypeDefs.jl`: abstract hierarchy (`OplIn`, `InitialState`, `OplOut`), concrete structs, `validFrames` / `validOutputs`, and `build_*` constructors.
  - `Propagation.jl`: exported `propagate` entry points (`TwoBody_OplIn`, `Numerical_OplIn`); includes `UnivKepler.jl`, `Accelerations.jl`, and `Outputs.jl`.
  - `Accelerations.jl`: ODE RHS `force_model(x, p, t)`, EGM2008 non-spherical gravity (`_nonsph_accel`), Sun/Moon ephemerides (Montenbruck & Gill), SRP (`_srpaccel`), and atmospheric drag.
  - `UnivKepler.jl`: exported `universalkepler` two-body solver and Stumpff functions (`_findc2c3`).
  - `OrbitalElements.jl`: anomaly conversions and `_state_to_classical`.
  - `Outputs.jl`: `_constructoutput` assembling the returned `DataFrame` (including 6×6 `:stm` `SMatrix` output, restricted to `:J2000` inputs/outputs).
  - `Utils.jl`: angle wrapping, `Rx`, `_shadowfraction`, `lla`, `JulianDate` helpers (`_as_jdate`, `_offset_jd`), and internal STM seeding/extraction helpers (`_STMTag`, `_seed_stm`, `_strip_stm`, `_extract_stm`).
  - `EGM2008_200.jl`: **40,606-line data file** defining sparse normalized EGM2008 gravity coefficients (`NormGravityModel_C`, `NormGravityModel_S`). **Do not read the full file into context, auto-format it, or edit it directly.**

## Code Style & Architecture
- Follow the [BlueStyle](https://github.com/JuliaDiff/BlueStyle) convention (4-space indentation, `snake_case` functions/variables, `CamelCase` types/modules, `SCREAMING_SNAKE_CASE` constants) for new code, but **preserve existing exported names and signatures** (e.g., `Cart_InitialState`, `TwoBody_OplIn`, `Numerical_OplIn`, `build_*`, and leading-`_` internal helpers) unless explicitly asked to change the API.
- Keep functions small, pure, and composable; prefer multiple dispatch over large `if/else` chains or type-checking branches.
- Add concise docstrings (using `"""`) for all exported functions and public structs, including units, coordinate frames, and input/output types where applicable.
- Keep experimental scripts out of `src/`.

## Performance & Numerical Discipline
- **Type stability:** Write functions that are type-stable (avoid abstractly typed struct fields, untyped globals, or containers like `Vector{Any}`). Verify hot paths with `@code_warntype` when relevant.
- **Allocations:** Avoid unnecessary allocations inside tight loops or ODE right-hand sides. Use in-place mutating variants (`f!`) for large arrays, and prefer `StaticArrays` (`SVector`/`SMatrix`) or tuples for small fixed-size state vectors (e.g., 3D position/velocity). The six-element states in `src/Propagation.jl` use `SVector{6}` and not `f!`.
- **Automatic Differentiation (`ForwardDiff.jl`):** Desired for new feature development—do not overly constrain new function signatures to `Float64` (e.g., use `Real` or leave numeric types parameterized) so `Dual` numbers propagate cleanly. Avoid allocating `zeros(Float64, ...)` when you mean `zeros(T, ...)` or `similar(...)`.
- **Angles & Numerics:** Use `rem2pi` / `mod2pi` for angle wrapping and standard library routines (`sincos`, `muladd`, `hypot`) rather than manual equivalents where precision matters.

## Verification & Testing
- Every bug fix or new feature must include corresponding unit tests under `test/` using `Test`.
- When modifying numerical algorithms or legacy translations, include regression tests comparing against known analytical solutions or reference outputs with explicit tolerances (`isapprox` / `≈` with justified `atol`/`rtol`).
- `test/Extras/aqua.jl` runs `Aqua.test_all(OrbitPropagationLibrary; stale_deps = false, persistent_tasks = false)`; ensure changes do not introduce method ambiguities, unbound type parameters, or undefined exports.
- Before finishing, report which test files were actually run and whether any checks were skipped.
- The tests in `test/Propagations/Numerical.jl` covers STK reference checks.

## Agent Behavior
- Ask before staging, committing, or pushing git changes.
- Keep edits minimal and scoped to the request—do not opportunistically refactor unrelated modules.
- If a test or precompilation fails 3 times consecutively on the same root cause, stop, summarize the error, and ask for direction rather than guessing.

## Benchmarking
Benchmarking should run the following inside a clean Julia session activated with `--project=test`:
```julia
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
med_time = median(bench.times)
allocs = bench.allocs
mem = bench.memory
```

## Conventions
- Absolute time variables should include the time scale (`TT`, `UTC`, `TDB`, etc.) in the variable name for converted or scalar JD values in functions where ambiguity exists (for example, when multiple JD values in different time scales are present). Simple duration variables do not need a time scale.
- The SOFA JulianDate convention holds the JD value in two parts to preserve time resolution. In most cases, before modifications, the first value `epoch[1]` is the whole day part and `epoch[2]` is the fractional day part. Where possible, preserve the two-part SOFA JulianDate arithmetic rather than collapsing `epoch[1] + epoch[2]` into a single value before differencing/offsetting.
- The standard units used are kilometers, seconds, radians, and kilograms. The primary exceptions to that are area (meters squared), the two-part SOFA JulianDate in days, the solar radiation pressure constant `p_srp` is in Newtons per square meter, the density returned from `OrbitPropagationLibraryNRLMSIS.getDensity` is given in kg per meter cubed, and latitude and longitude values given in degrees to match `OrbitPropagationLibraryNRLMSIS.getDensity`.
- Unless explicitly stated otherwise, coordinate frame rotations are passive.
- Propagation is done in the J2000 frame, with propagators rotating initial states into J2000 for propagation then rotating the output into the desired output frame.
  - The SOFA IAU-76/FK-5 rotation chain `P * N * R * W` maps ITRF to J2000 (and `W' * R' * N' * P'` maps J2000 to ITRF).

## Safety
- Never modify `src/` when prompted to analyze or plan.
